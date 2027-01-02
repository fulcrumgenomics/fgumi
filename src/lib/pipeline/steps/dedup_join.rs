//! `DedupJoin`: the serial step of `fgumi dedup`'s half-mapped join, which marks the half-mapped
//! templates that are copies of a fully mapped pair.
//!
//! It sits between the parallel `DedupProcess` step (which assigns each position group's molecules
//! with local ids and marks its duplicates) and `MiAssignDedup`, and sees the position groups in
//! input order. What copies what is decided as in `fgumi group`'s join, by the same code
//! (`crate::half_mapped::copies`).
//!
//! On stamped input (`fgumi zipper`, which stamps by default, then `fgumi sort`), each contig
//! starts with its half-mapped templates (the "first" form of `tc`), then the pairs across contigs
//! whose lower end is on it (the "cross-first" form), then its full pairs in template-coordinate
//! order, then everything keyed by one end. Per contig:
//!
//! 1. **Head.** The templates of a group of half-mapped templates with the "first" `tc` are held
//!    in a `HeldBlock`, all of them, and the rest of the group (its counts, and its pass-throughs)
//!    waits beside them. `DedupProcess` has already split a group keyed by one end into its
//!    "first"-form templates and the rest (`crate::commands::dedup::process_position_group`), so
//!    where the last head templates and the first tail templates of a contig without full pairs
//!    share an end, the head templates are still held apart.
//! 2. **Pairs across contigs.** A group of pairs across contigs in the "cross-first" form does not
//!    end the head. Its lower end is offered to the held templates at once, so it competes with
//!    the groups of pairs on one contig at that end, and it is written at once. Its far end is
//!    kept in `FarEnds` until the stream reaches that position on its far contig, where it is
//!    offered alongside that contig's pairs, just before the held templates at that end resolve;
//!    `fgumi sort` marks the pairs whose far end no half-mapped template has, and theirs is not
//!    kept. A pair across contigs without the form ends the pairs, and neither of its ends is
//!    offered.
//! 3. **Pairs.** Each group of full pairs on one contig resolves the held templates whose end the
//!    stream has passed (`HeldBlock::resolve_through`), is offered to the block, and is written
//!    at once: dedup never holds a full pair. A held template that copies a pair is marked, and so
//!    is one as close to two molecules as to any: it is a copy of one of them. (Under
//!    `--strategy paired` the pair, of either molecule for a tie, must be on its strand.) Those of
//!    an end that copy nothing are deduplicated with each other (`DedupSettings::finish_held`).
//! 4. **Tail.** A group keyed by one end that is not a head group sorts after every pair of its
//!    contig. It resolves the held templates whose end is at or before its position and writes the
//!    finished held groups that sort before it, but does not end the head or the pairs; only a pair
//!    across contigs without the "cross-first" form, a new contig or the end of the input does.
//!    Its half-mapped templates are left where they are, counted `late`, written as unstamped
//!    input is (`mark_late`: a `tc` on their primaries is removed), except a lone mate that kept
//!    the "first" `tc`, which is written with the one-primary form of `tc` at its end, as `group`
//!    writes it (`HeldBlock::settle_lone_mate`), and a template an earlier join resolved, which
//!    is passed through. (Stamped input in any other order, as after a sort by a tool that
//!    ignores `tc`, does not get here: `DedupProcess` requires template-coordinate order.)
//!    A head group of lone mates (`DedupProcess` splits them from the half-mapped templates
//!    that can be marked) is kept back from the finished groups until the tail reaches its end:
//!    the group of fragments there is deduplicated together with it again
//!    (`DedupSettings::merge`), as they would be in one position group without the stamp.
//! 5. **Held groups.** Every record of a held group (secondary and supplementary records included)
//!    gets the one-primary form of `tc`, and once its end is resolved the group is written among
//!    the tail's groups in the sort's order (`TailOrder`), so the output is in template-coordinate
//!    order. Those not written by the end of the contig are written there.
//!
//! **Output order.** `DedupOrder`, downstream, releases a record once no later one can sort before
//! it, which each group's `release_bound` says. A held group is written later than it was read, so
//! while any waits, no bound passes the place of the first (`DedupJoiner::release_bound`).
//!
//! **Earlier joins.** A molecule an earlier `group` join carried to its far contig (the "carried"
//! form) is taken as an ordinary group where it sits, after its far contig's pairs. A half-mapped
//! template an earlier join resolved (the one-primary form) is not offered to the pairs again: it
//! keeps the duplicate flag and the family that join gave it
//! (`crate::commands::dedup::process_position_group`), so `dedup` on its own output marks the same
//! templates. One that `group` joined to a molecule is in the group of its pairs, and is marked
//! there.
//!
//! **Unstamped input.** Each record is joined or not by its own `tc`. Half-mapped templates without
//! a form fgumi writes (input from `fgumi zipper --no-half-mapped-join` or `--skip-tc-tags`, an
//! older fgumi, or another tool) sort after the full pairs of their contig and are deduplicated
//! there as with `--no-half-mapped-join`, counted late; at the end one warning names their count
//! and the fix (re-run `fgumi zipper`, then `fgumi sort --order template-coordinate`). A stream
//! that mixes stamped and unstamped templates of one kind is processed the same way, record by
//! record, after one warning per kind
//! (`crate::grouper::RecordPositionGrouper::warn_mixed_stamping`), to which the end-of-run count
//! then refers. With `--no-half-mapped-join` nothing is marked as a copy, so there is no such
//! warning.
//!
//! **Memory.** Memory never changes what is marked or the output: every head group is held. The
//! join's budget (a quarter of `--max-memory`) is for records: a sixteenth of it for the UMIs of
//! the far ends of pairs across contigs, the rest for the held templates and the finished groups.
//! Past it they are written to disk (`crate::half_mapped::spill`) and read back when needed. The
//! ends of the current contig's held templates, with the distinct UMIs at each, the places of its
//! held groups, and the keys of the far ends stay in memory whatever the budget, as in `group`'s
//! join.
//! Groups to write wait in `ready` until the downstream queue accepts them; while any wait, no
//! input is taken.

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::io;
use std::sync::Arc;

use ahash::AHashMap;
use fgumi_bam_io::GroupKey;
use fgumi_raw_bam::TemplateCoordinateTag;
use noodles::sam::Header;

use crate::commands::dedup::{
    BatchedProcessedDedupGroups, DedupCounts, DedupSettings, HeldOutcome, ProcessedDedupGroup,
    is_rest_template,
};
use crate::half_mapped::block::{HeldBlock, JoinCounts, Resolved};
use crate::half_mapped::far_ends::FarEnds;
use crate::half_mapped::is_lone_mate;
use crate::half_mapped::output::{
    TailKey, TailOrder, cross_contig_tc, is_carried_group, is_cross_first_form, is_first_form,
    is_lone_mate_keyed_first, set_one_primary_tc,
};
use crate::half_mapped::set_aside::set_aside_id;
use crate::half_mapped::spill::{
    Codec, DecodedSize, Parked, RecordSpill, SpillCounts, SpillDir, Weighed,
    decoded_template_heap_bound, decoded_vec_bytes,
};
use crate::pipeline::chains::commands::dedup_order::{GroupOrder, ReleaseBound};
use crate::pipeline::core::Unpushed;
use crate::pipeline::core::held::HeldSlot;
use crate::pipeline::core::outputs::OrderedBytesSingle;
use crate::pipeline::core::queues::QueueSpec;
use crate::pipeline::core::reorder::BranchOrdering;
use crate::pipeline::core::step::{Step, StepCtx, StepKind, StepOutcome, StepProfile};
use crate::pipeline::steps::group::position::DEFAULT_TARGET_BATCH_COUNT;
use crate::pipeline::steps::half_mapped_join::{
    JoinCommand, MAX_BATCHES_PER_CALL, Phase, mark_late, settle_cancellation, warn_late,
};
use crate::template::Template;

/// What became of the half-mapped templates.
#[derive(Default, Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) struct DedupJoinCounts {
    /// One count in `seen` per half-mapped template: see [`JoinCounts`].
    pub(crate) held: JoinCounts,
    /// The held templates marked as copies of a fully mapped pair.
    pub(crate) marked: u64,
    /// Of `marked`, those as close to two molecules as to any. [`JoinCounts::ambiguous`] also has
    /// those of which neither molecule has a pair on their strand, which are not marked.
    pub(crate) marked_tied: u64,
    /// What the join spilled to disk.
    pub(crate) spilled: SpillCounts,
}

impl DedupJoinCounts {
    /// Logs the counts, and warns once for each cause of the templates that came late
    /// ([`warn_late`]; `mixed` when the input also has stamped ones and the run warned about
    /// that).
    pub(crate) fn log(&self, mixed: bool) {
        let held = &self.held;
        log::info!(
            "Half-mapped templates: {} seen, {} marked as copies of a fully mapped pair ({} of \
             them as close to two molecules as to any), {} late",
            held.seen,
            self.marked,
            self.marked_tied,
            held.late,
        );
        warn_late(JoinCommand::Dedup, held, mixed);
        self.spilled.log();
    }
}

/// Where a held group's end is: contig, position, strand, library and cell.
type EndKey = (i32, i32, u8, u16, u64);

fn end_key(key: &GroupKey) -> EndKey {
    (key.ref_id1, key.pos1, key.strand1, key.library_idx, key.cell_hash)
}

/// Where a head group is written: the first of its templates' keys in the tail, then its own
/// number.
type Place = (TailKey, u64);

/// A head group of lone mates.
struct LoneMates {
    id: u64,
    end: EndKey,
    group: Parked<ProcessedDedupGroup>,
}

/// A head group whose templates are held in the block.
struct HeldGroup {
    place: Place,
    /// How many of its templates are held.
    templates: usize,
    /// The group, with only its pass-through templates.
    rest: Parked<ProcessedDedupGroup>,
}

/// A group to write.
enum Ready {
    /// As it came.
    Group(Box<ProcessedDedupGroup>),
    /// A finished head group.
    Held(Parked<ProcessedDedupGroup>),
}

/// A group as the join parks it, templates and counts included; its `order` is set again when it is
/// written.
impl Codec for ProcessedDedupGroup {
    fn encode(&self, out: &mut Vec<u8>) {
        let ProcessedDedupGroup {
            templates,
            family_sizes,
            dedup_counts,
            library_idx,
            input_record_count,
            distinct_mi_count,
            order: _,
            group_key,
            counts_deferred,
        } = self;
        templates.encode(out);
        let mut sizes: Vec<(usize, u64)> = family_sizes.iter().map(|(&k, &v)| (k, v)).collect();
        sizes.sort_unstable();
        sizes.encode(out);
        dedup_counts.to_words().to_vec().encode(out);
        (*library_idx, *input_record_count, *distinct_mi_count).encode(out);
        group_key.encode(out);
        counts_deferred.encode(out);
    }
    fn encoded_len(&self) -> usize {
        let ProcessedDedupGroup {
            templates,
            family_sizes,
            dedup_counts,
            library_idx,
            input_record_count,
            distinct_mi_count,
            order: _,
            group_key,
            counts_deferred,
        } = self;
        templates.encoded_len()
            + family_sizes.len().encoded_len()
            + family_sizes.len() * (0usize, 0u64).encoded_len()
            + dedup_counts.to_words().to_vec().encoded_len()
            + (*library_idx, *input_record_count, *distinct_mi_count).encoded_len()
            + group_key.encoded_len()
            + counts_deferred.encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        let templates = Codec::decode(input)?;
        let sizes: Vec<(usize, u64)> = Codec::decode(input)?;
        let words: Vec<u64> = Codec::decode(input)?;
        let words: [u64; DedupCounts::WORDS] = words.try_into().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "a spilled group's dedup counts")
        })?;
        let dedup_counts = DedupCounts::from_words(&words);
        let (library_idx, input_record_count, distinct_mi_count) = Codec::decode(input)?;
        Ok(ProcessedDedupGroup {
            templates,
            family_sizes: sizes.into_iter().collect::<AHashMap<_, _>>(),
            dedup_counts,
            library_idx,
            input_record_count,
            distinct_mi_count,
            order: None,
            group_key: Codec::decode(input)?,
            counts_deferred: Codec::decode(input)?,
        })
    }
}

impl Weighed for ProcessedDedupGroup {
    fn weight(&self) -> usize {
        self.templates.iter().fold(
            size_of::<Self>()
                .saturating_add(self.templates.capacity().saturating_mul(size_of::<Template>()))
                .saturating_add(family_table_bytes(self.family_sizes.capacity())),
            |bytes, template| bytes.saturating_add(template.heap_size()),
        )
    }
}

/// std's insert-only hash tables use at most twice their advertised capacity in buckets.
/// Include each bucket's control byte, the trailing 16-byte control group and alignment slack.
/// Family-size maps are built only by insertion, never deletion or retention of tombstones.
fn family_table_bytes(capacity: usize) -> usize {
    if capacity == 0 {
        return 0;
    }
    capacity
        .saturating_add(1)
        .saturating_mul(2)
        .saturating_mul(size_of::<(usize, u64)>() + 1)
        .saturating_add(16 + align_of::<(usize, u64)>() - 1)
}

impl DecodedSize for ProcessedDedupGroup {
    fn decoded_bound(encoded: usize) -> usize {
        // Fixed counters/keys own no heap. Vec decoding may double its capacity. Templates
        // consume at least their empty encoding; a family entry consumes two u64 words. The
        // collected insert-only map has capacity below twice its entry count (or the minimum
        // three slots).
        //
        // The bound is for the retained value only. While decoding, the family entries and the
        // counter words are also held in vectors that are dropped before the value is returned
        // (at most about twice their encoded bytes each, plus a minimum capacity); they are not
        // counted here because they are not retained. The terms above each assume that every
        // encoded byte is that kind of content, so their sum has ample slack over any decode.
        let templates = encoded / Template::new().encoded_len();
        let families = encoded / (2 * size_of::<u64>());
        size_of::<Self>()
            .saturating_add(decoded_vec_bytes::<Template>(templates))
            .saturating_add(decoded_template_heap_bound(encoded, templates))
            .saturating_add(family_table_bytes(families.saturating_mul(2).max(3)))
            .saturating_add(encoded)
    }
}

/// The join itself, apart from the pipeline: groups go in through [`DedupJoiner::add`] in input
/// order and come out, in output order, in [`DedupJoiner::take_ready`].
pub(crate) struct DedupJoiner {
    block: HeldBlock,
    contig: Option<i32>,
    phase: Phase,
    /// The far ends of the pairs across contigs read so far, until the stream passes them.
    far_ends: FarEnds,
    /// The UMIs of the far ends.
    far_records: RecordSpill,
    /// The ordinal of the next group offered to the block.
    next_id: u64,
    /// The head groups whose templates are in the block, by their end.
    held: BTreeMap<EndKey, Vec<HeldGroup>>,
    next_held: u64,
    /// The head groups that are finished, by where they are written.
    finished: BTreeMap<Place, Parked<ProcessedDedupGroup>>,
    /// The head groups of lone mates, by their tail key, kept back from `finished` until the tail
    /// reaches their end: the unpaired fragments there (in one position group with the lone mates
    /// without the stamp) are deduplicated together with them.
    lone: BTreeMap<TailKey, LoneMates>,
    /// The places of the head groups not yet written: those in `held`, `finished` and `lone`.
    unwritten: BTreeSet<Place>,
    /// The release bound of the last group read.
    input_bound: ReleaseBound,
    /// Deduplicates the templates of an end again without their copies, and a lone mates' group
    /// together with the fragments' group at its end.
    settings: DedupSettings,
    tail_order: TailOrder,
    /// Groups to write, in output order, each with its release bound.
    ready: VecDeque<(Ready, GroupOrder)>,
    marked: u64,
    /// Of `marked`, the ties ([`DedupJoinCounts::marked_tied`]).
    marked_tied: u64,
    dir: SpillDir,
}

impl DedupJoiner {
    /// A joiner that reads and compares ends as `settings` say, keeps `budget` bytes of records in
    /// memory (spilling under `dir` past it), and orders the held groups as the
    /// template-coordinate sort orders records of `header`.
    pub(crate) fn new(
        budget: usize,
        header: &Header,
        dir: SpillDir,
        settings: DedupSettings,
    ) -> Self {
        let far_budget = budget / 16;
        Self {
            block: HeldBlock::new(settings.end_reader(), &dir, budget - far_budget),
            contig: None,
            phase: Phase::Head,
            far_ends: FarEnds::default(),
            far_records: RecordSpill::new(dir.clone(), far_budget),
            next_id: 0,
            held: BTreeMap::new(),
            next_held: 0,
            finished: BTreeMap::new(),
            lone: BTreeMap::new(),
            unwritten: BTreeSet::new(),
            input_bound: ReleaseBound::Before((0, 0, 0)),
            settings,
            tail_order: TailOrder::new(header),
            ready: VecDeque::new(),
            marked: 0,
            marked_tied: 0,
            dir,
        }
    }

    /// Takes the next position group of the input.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written or read.
    pub(crate) fn add(&mut self, mut group: ProcessedDedupGroup) -> io::Result<()> {
        let order = group
            .order
            .take()
            .ok_or_else(|| io::Error::other("a dedup group came to the join without its order"))?;
        let key = group.group_key;
        // A group whose templates were all filtered out holds nothing: it goes on in its place,
        // for its counts, and changes no contig and no phase, whatever block its form put it in.
        // Its form is lost with its templates: a cross-first group taken for a pair across
        // contigs without a form would end the head.
        if group.templates.is_empty() {
            self.input_bound = order.release_bound;
            self.push(group, order);
            return Ok(());
        }
        // A molecule an earlier `group` join carried to its far contig sits there, after the
        // contig's pairs: it is part of that contig, not a return to its lower one.
        let carried = is_carried_group(&key, &group.templates)
            .then(|| self.tail_order.key(&group.templates[0]));
        self.enter_contig(if carried.is_some() { key.ref_id2 } else { key.ref_id1 })?;
        if let Some(carried) = carried {
            self.add_carried(carried)?;
        } else if key.has_mate_position() {
            self.add_pairs(&group)?;
        } else if self.phase == Phase::Head && group.templates.iter().all(is_head_template) {
            self.input_bound = order.release_bound;
            return self.hold_head(group);
        } else {
            group = self.add_tail(group)?;
        }
        self.input_bound = order.release_bound;
        self.push(group, order);
        Ok(())
    }

    /// Takes a group of pairs, to be written where it comes: resolves the held templates it shows
    /// the stream has passed, and offers it to the others.
    fn add_pairs(&mut self, group: &ProcessedDedupGroup) -> io::Result<()> {
        let key = group.group_key;
        let id = self.next_id;
        self.next_id += 1;
        if key.ref_id2 == key.ref_id1 && self.phase != Phase::Tail {
            self.phase = Phase::Pairs;
            self.resolve_through(key.ref_id1, key.pos1)?;
            self.block.offer_reach(id, &key, &group.templates);
        } else if matches!(self.phase, Phase::Head | Phase::Cross)
            && group.templates.iter().any(is_cross_first_form)
        {
            // A pair across contigs at the head of its lower contig, after the half-mapped
            // templates there and before its pairs on one contig: it does not end the head.
            self.phase = Phase::Cross;
            let id = set_aside_id(id);
            self.block.offer_lower_end(id, &key, &group.templates);
            let none_far = |template: &Template| {
                cross_contig_tc(template)
                    .as_ref()
                    .is_some_and(TemplateCoordinateTag::has_no_half_mapped_far)
            };
            if !group.templates.iter().all(none_far) {
                let reader = self.settings.end_reader();
                let records = &mut self.far_records;
                self.far_ends.insert(records, id, &key, &group.templates, reader)?;
            }
        } else {
            // A pair with its mate on another contig without the "cross-first" form: in
            // template-coordinate order every pair on one contig is behind it. Neither of its
            // ends is offered.
            self.end_pairs()?;
        }
        Ok(())
    }

    /// Takes a group keyed by one end that is not a head group, and returns it to be written: it
    /// sorts after every pair of its contig, but does not end the head or the pairs.
    fn add_tail(&mut self, mut group: ProcessedDedupGroup) -> io::Result<ProcessedDedupGroup> {
        let key = group.group_key;
        if self.phase != Phase::Tail {
            self.resolve_through(key.ref_id1, key.pos1.saturating_add(1))?;
        }
        // Which part of its position group this group is, read before `mark_late` rewrites
        // any `tc`.
        let rest = group.templates.iter().all(is_rest_template);
        // A lone mate (or unmapped lone read) that kept the "first" `tc` here, beside a
        // fragment at its end on a contig without pairs, gets the one-primary form there, as
        // it does held with the head or deferred by `group`; done before the group's tail key
        // is read, which may be its own.
        mark_late(&mut self.block, &key, &mut group.templates)?;
        let (first_key, last_key) = self.tail_keys(&group.templates);
        // The lone mates of the head at this end, if any, are deduplicated with its fragments
        // (the last part of its position group). They are the last ones that sort no later: any
        // before them are apart from this group, as they would be unstamped.
        let lone = self.lone.range(..=last_key).next_back();
        let lone_key = lone.filter(|(_, lone)| lone.end == end_key(&key)).map(|(&key, _)| key);
        if rest && let Some((lone_key, lone)) = lone_key.and_then(|k| self.lone.remove_entry(&k)) {
            self.unwritten.remove(&(lone_key, lone.id));
            let lone = self.block.records().take(lone.group)?;
            group = self.settings.merge(lone, group)?;
        }
        self.flush_lone(|lone| lone < first_key);
        self.write_finished(|key| key <= first_key);
        Ok(group)
    }

    /// Moves the stream to `contig`, the contig of the group read, ending the current one if it
    /// is another.
    fn enter_contig(&mut self, contig: i32) -> io::Result<()> {
        if self.contig == Some(contig) {
            return Ok(());
        }
        self.end_contig()?;
        self.contig = Some(contig);
        // The far ends on the contigs the stream skipped (with no records of their own) match
        // nothing.
        self.far_ends.drop_before(&mut self.far_records, contig)
    }

    /// Takes a group of molecules an earlier `group` join carried to this contig, their far one,
    /// as an ordinary group where it sits: it sorts after the contig's pairs and before its tail,
    /// so it ends the pairs, and the finished held groups that sort before it are written first.
    /// Its copies were joined to it by that join and are in the group.
    fn add_carried(&mut self, limit: TailKey) -> io::Result<()> {
        self.end_pairs()?;
        self.flush_lone(|lone| lone <= limit);
        self.write_finished(|key| key <= limit);
        Ok(())
    }

    /// Ends the input: writes everything still held.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written or read.
    pub(crate) fn finish(&mut self) -> io::Result<()> {
        self.end_contig()?;
        self.contig = None;
        // The far ends on contigs after the last one with records.
        self.far_ends.drop_before(&mut self.far_records, i32::MAX)
    }

    /// The counts so far.
    pub(crate) fn counts(&self) -> DedupJoinCounts {
        DedupJoinCounts {
            held: self.block.counts(),
            marked: self.marked,
            marked_tied: self.marked_tied,
            spilled: self.dir.counts(),
        }
    }

    /// Takes up to `max` groups to write, in output order.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn take_ready(&mut self, max: usize) -> io::Result<Vec<ProcessedDedupGroup>> {
        let count = max.min(self.ready.len());
        let mut groups = Vec::with_capacity(count);
        for (ready, order) in self.ready.drain(..count) {
            let mut group = match ready {
                Ready::Group(group) => *group,
                Ready::Held(group) => self.block.records().take(group)?,
            };
            group.order = Some(order);
            groups.push(group);
        }
        Ok(groups)
    }

    /// Whether groups are waiting to be written.
    pub(crate) fn has_ready(&self) -> bool {
        !self.ready.is_empty()
    }

    /// Writes `group`, read with `order`, after what is written so far.
    fn push(&mut self, group: ProcessedDedupGroup, order: GroupOrder) {
        let order = GroupOrder { release_bound: self.release_bound(), ..order };
        self.ready.push_back((Ready::Group(Box::new(group)), order));
    }

    /// A lower bound on the place of every record written after what is written so far: that of
    /// the input still to come, or of the first head group not yet written if it is before. A cell
    /// barcode can be on some of a group's records only, so the bound is before every cell there.
    fn release_bound(&self) -> ReleaseBound {
        let held = self
            .unwritten
            .first()
            .map(|&((primary, secondary, _), _)| ReleaseBound::Before((primary, secondary, 0)));
        held.map_or(self.input_bound, |held| held.min(self.input_bound))
    }

    /// The first and the last tail key of `templates`, those of one group (not empty). They can
    /// differ: read groups with no `LB` and with `LB:unknown` are one library to the group and two
    /// to the sort.
    fn tail_keys(&self, templates: &[Template]) -> (TailKey, TailKey) {
        let first = self.tail_order.key(&templates[0]);
        templates[1..]
            .iter()
            .map(|template| self.tail_order.key(template))
            .fold((first, first), |(first, last), key| (first.min(key), last.max(key)))
    }

    /// Holds a head group: its templates that have a molecule in the block, or, if they are lone
    /// mates, the group whole.
    fn hold_head(&mut self, mut group: ProcessedDedupGroup) -> io::Result<()> {
        let key = group.group_key;
        let id = self.next_held;
        self.next_held += 1;
        let lone_only = group.templates.iter().all(is_lone_mate);
        for template in &mut group.templates {
            if is_lone_mate(template) {
                // Never matched, and counted late if half-mapped, as both joins count a lone mate
                // keyed "first" (every lone mate of a head group is one).
                debug_assert!(
                    is_lone_mate_keyed_first(template),
                    "a head lone mate is keyed first"
                );
                self.block.count_lone_mate_late(template);
            }
            // The end it is written at, whatever becomes of it.
            set_one_primary_tc(template, &key)?;
        }
        let (tail_key, _) = self.tail_keys(&group.templates);
        let place = (tail_key, id);
        self.unwritten.insert(place);
        if lone_only {
            let group = self.block.records().park(group)?;
            // Kept back for the fragments at its end, if any come. One already there, at the same
            // end, is a group of its own.
            let lone = LoneMates { id, end: end_key(&key), group };
            if let Some(older) = self.lone.insert(tail_key, lone) {
                self.finished.insert((tail_key, older.id), older.group);
            }
            return Ok(());
        }
        let (held, rest): (Vec<Template>, Vec<Template>) =
            std::mem::take(&mut group.templates).into_iter().partition(|t| t.mi.is_assigned());
        group.templates = rest;
        let rest = self.block.records().park(group)?;
        if held.is_empty() {
            self.finished.insert(place, rest);
            return Ok(());
        }
        let templates = held.len();
        for template in held {
            self.block.hold(key.ref_id1, template, &key)?;
        }
        self.held.entry(end_key(&key)).or_default().push(HeldGroup { place, templates, rest });
        Ok(())
    }

    /// Resolves the held templates at every end before `(contig, pos)`, once the far ends of the
    /// pairs across contigs before that position have been offered to them.
    fn resolve_through(&mut self, contig: i32, pos: i32) -> io::Result<()> {
        // The held templates at a far end that no held template has are none, so it is dropped.
        let block = RefCell::new(&mut self.block);
        self.far_ends.pass(
            &mut self.far_records,
            contig,
            pos.saturating_sub(1),
            |key| block.borrow().holds_upper_end(key),
            |id, key, ends| block.borrow_mut().offer_far_end(id, key, ends),
        )?;
        while let Some(resolved) = self.block.resolve_through(contig, pos) {
            self.finish_end(resolved)?;
        }
        Ok(())
    }

    /// Finishes the head groups at one end, whose templates, all of them, are `resolved`, in the
    /// order they were held.
    fn finish_end(&mut self, resolved: Vec<Resolved>) -> io::Result<()> {
        let Some(first) = resolved.first() else { return Ok(()) };
        let groups = self.held.remove(&end_key(&first.key)).unwrap_or_default();
        debug_assert_eq!(
            groups.iter().map(|group| group.templates).sum::<usize>(),
            resolved.len(),
            "the templates of an end are those of its groups"
        );
        let (parked, outcomes): (Vec<_>, Vec<_>) = resolved
            .into_iter()
            .map(|Resolved { template, joined, copies_pair, .. }| {
                let outcome = match joined {
                    _ if !copies_pair => HeldOutcome::NoCopy,
                    Some((group, molecule)) => HeldOutcome::CopyOf(group, molecule),
                    None => HeldOutcome::CopyOfSeveral,
                };
                (template, outcome)
            })
            .unzip();
        for outcome in &outcomes {
            self.marked += u64::from(*outcome != HeldOutcome::NoCopy);
            self.marked_tied += u64::from(*outcome == HeldOutcome::CopyOfSeveral);
        }
        let templates = self.block.records().take_all(parked)?;
        let mut held = templates.into_iter().zip(outcomes);
        for HeldGroup { place, templates, rest } in groups {
            let mut group = self.block.records().take(rest)?;
            self.settings.finish_held(&mut group, held.by_ref().take(templates).collect())?;
            let group = self.block.records().park(group)?;
            self.finished.insert(place, group);
        }
        Ok(())
    }

    /// Moves the lone mates' groups kept back whose tail key `passed` accepts, from the first,
    /// among the finished groups: no fragments of theirs can come any more.
    fn flush_lone(&mut self, passed: impl Fn(TailKey) -> bool) {
        while let Some(first) = self.lone.first_entry().filter(|first| passed(*first.key())) {
            let (tail_key, lone) = first.remove_entry();
            self.finished.insert((tail_key, lone.id), lone.group);
        }
    }

    /// Writes the finished groups whose tail key `passed` accepts, from the first.
    fn write_finished(&mut self, passed: impl Fn(TailKey) -> bool) {
        while let Some(first) = self.finished.first_entry().filter(|first| passed(first.key().0)) {
            let (place, group) = first.remove_entry();
            self.unwritten.remove(&place);
            let release_bound = self.release_bound();
            let order = GroupOrder { release_bound, primary_prefix: None };
            self.ready.push_back((Ready::Held(group), order));
        }
    }

    /// Ends the pairs of the current contig on one contig: resolves every held template that can
    /// be.
    fn end_pairs(&mut self) -> io::Result<()> {
        if self.phase == Phase::Tail {
            return Ok(());
        }
        if let Some(contig) = self.contig {
            self.resolve_through(contig, i32::MAX)?;
        }
        self.phase = Phase::Tail;
        Ok(())
    }

    /// Ends the current contig: resolves everything held, then writes the finished groups.
    fn end_contig(&mut self) -> io::Result<()> {
        if self.contig.is_none() {
            return Ok(());
        }
        self.end_pairs()?;
        while let Some(resolved) = self.block.finish_contig() {
            self.finish_end(resolved)?;
        }
        debug_assert!(self.held.is_empty(), "every held group is finished");
        self.flush_lone(|_| true);
        self.write_finished(|_| true);
        debug_assert!(self.unwritten.is_empty(), "every head group is written");
        self.phase = Phase::Head;
        Ok(())
    }
}

/// Whether `template`, in a group keyed by one end, sorts at the head of its contig: a
/// half-mapped template with the "first" `tc`, or a lone read that kept it (see
/// [`is_lone_mate_keyed_first`]), as `group`'s join reads the head.
fn is_head_template(template: &Template) -> bool {
    is_first_form(template) || is_lone_mate_keyed_first(template)
}

/// The `DedupJoin` step: `Serial`, `ByItemOrdinal`. Feeds each input batch's groups to a
/// [`DedupJoiner`] and emits the groups to write in batches of contiguous ordinals of its own.
pub(crate) struct DedupJoin {
    joiner: DedupJoiner,
    counts: Arc<parking_lot::Mutex<DedupJoinCounts>>,
    next_ordinal: u64,
    held: HeldSlot<Unpushed<BatchedProcessedDedupGroups>>,
    input_done: bool,
    output_byte_limit: u64,
}

impl DedupJoin {
    /// A step around `joiner` that leaves its counts in `counts` when its input drains.
    pub(crate) fn new(
        joiner: DedupJoiner,
        counts: Arc<parking_lot::Mutex<DedupJoinCounts>>,
        output_byte_limit: u64,
    ) -> Self {
        Self {
            joiner,
            counts,
            next_ordinal: 0,
            held: HeldSlot::new(),
            input_done: false,
            output_byte_limit,
        }
    }

    /// Emits one batch of groups; a bounced push waits in `held`.
    fn emit_batch(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let serial = self.next_ordinal;
        self.next_ordinal += 1;
        let groups = self.joiner.take_ready(DEFAULT_TARGET_BATCH_COUNT)?;
        let out = BatchedProcessedDedupGroups { batch_serial: serial, groups };
        if let Err(unpushed) = ctx.outputs.push(out) {
            self.held.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }
}

impl Step for DedupJoin {
    type Input = BatchedProcessedDedupGroups;
    type Outputs = OrderedBytesSingle<BatchedProcessedDedupGroups>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "DedupJoin",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: self.output_byte_limit }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let result = self.run(ctx);
        settle_cancellation(ctx.signal, result)
    }
}

impl DedupJoin {
    /// One dispatch of [`Step::try_run`].
    fn run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        // 1. A bounced batch goes first; until it lands, take no input (back-pressure).
        if let Some(unpushed) = self.held.take()
            && let Err(again) = ctx.outputs.retry(unpushed)
        {
            self.held.put(again);
            return Ok(StepOutcome::Contention);
        }
        // 2. Emit what is ready before taking more input, so `ready` stays bounded.
        if self.joiner.has_ready() {
            return self.emit_batch(ctx);
        }
        // 3. Input batches, emitting what becomes ready, up to a few per call (as `group`'s
        // join step takes them).
        let mut progressed = false;
        for _ in 0..MAX_BATCHES_PER_CALL {
            let Some(batch) = ctx.input.pop() else { break };
            progressed = true;
            for group in batch.groups {
                self.joiner.add(group)?;
            }
            while self.joiner.has_ready() {
                self.emit_batch(ctx)?;
                if self.held.is_held() {
                    return Ok(StepOutcome::Progress);
                }
            }
        }
        if progressed {
            return Ok(StepOutcome::Progress);
        }
        // 4. Input drained: write everything still held, then finish.
        if ctx.input.is_drained() {
            if !self.input_done {
                self.input_done = true;
                self.joiner.finish()?;
                *self.counts.lock() = self.joiner.counts();
            }
            if self.joiner.has_ready() {
                return self.emit_batch(ctx);
            }
            return Ok(StepOutcome::Finished);
        }
        Ok(StepOutcome::NoProgress)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::dedup::is_marked;
    use crate::half_mapped::output::mapped_tc;
    use crate::half_mapped::output::set_tc;
    use crate::half_mapped::tests::{
        cross_pair_template, half_template, half_template_on, pair_template_at, read_on,
    };
    use crate::template::MoleculeId;
    use ahash::AHashMap;
    use fgumi_bam_io::GroupKey;
    use fgumi_raw_bam::SamTag;
    use fgumi_raw_bam::TemplateCoordinateTag;
    use rstest::rstest;

    /// The half-mapped template `h`, R2 mapped reverse with its 5' end at 710, with UMI `umi` and
    /// molecule 1, stamped with the "first" `tc`; in its head group.
    fn head(umi: &str) -> ProcessedDedupGroup {
        head_named("h", umi)
    }

    /// [`head`], its template named `name`.
    fn head_named(name: &str, umi: &str) -> ProcessedDedupGroup {
        let mut template = half_template(name, Some(umi), 700, true, true);
        crate::half_mapped::output::set_tc(
            &mut template,
            &TemplateCoordinateTag::one_primary_first((0, 710, true)),
        )
        .unwrap();
        template.mi = MoleculeId::Single(1);
        group(GroupKey::single(0, 710, 1, 0, 0, 0), vec![template])
    }

    /// The group of one pair named `name` with R1 forward at `lower`, R2 reverse ending at
    /// `upper`, the UMI `umi` and molecule 0.
    fn pair(name: &str, umi: &str, lower: i32, upper: i32) -> ProcessedDedupGroup {
        let template = pair_template_at(name, umi, MoleculeId::Single(0), lower, upper);
        group(GroupKey::paired(0, lower, 0, 0, upper, 1, 0, 0, 0), vec![template])
    }

    /// A one-end group that is not a head group: the half-mapped template `name` mapped forward
    /// at 1-based `pos` with the one-primary `tc`.
    fn tail(name: &str, pos: i32) -> ProcessedDedupGroup {
        tail_on(name, 0, pos)
    }

    /// [`tail`] on contig `contig`.
    fn tail_on(name: &str, contig: i32, pos: i32) -> ProcessedDedupGroup {
        let mut template = half_template_on(name, Some("GGGG"), (contig, pos - 1), false, false);
        crate::half_mapped::output::set_tc(
            &mut template,
            &TemplateCoordinateTag::one_primary((contig, pos, false)),
        )
        .unwrap();
        template.mi = MoleculeId::Single(2);
        group(GroupKey::single(contig, pos, 0, 0, 0, 0), vec![template])
    }

    /// The order a group comes with: any later record may sort anywhere.
    fn input_order() -> GroupOrder {
        GroupOrder { release_bound: ReleaseBound::Before((0, 0, 0)), primary_prefix: None }
    }

    /// A group of `templates` keyed `key`, its counts those of unique templates.
    fn group(key: GroupKey, templates: Vec<Template>) -> ProcessedDedupGroup {
        let reads = templates.iter().map(|t| t.records().len() as u64).sum();
        let dedup_counts = DedupCounts {
            total_templates: templates.len() as u64,
            unique_templates: templates.len() as u64,
            total_reads: reads,
            unique_reads: reads,
            ..DedupCounts::default()
        };
        ProcessedDedupGroup {
            templates,
            family_sizes: AHashMap::new(),
            dedup_counts,
            library_idx: 0,
            input_record_count: reads,
            distinct_mi_count: 1,
            order: Some(input_order()),
            group_key: key,
            counts_deferred: true,
        }
    }

    /// [`pair`] with two family sizes: every field of the group takes some bytes.
    fn pair_with_counts() -> ProcessedDedupGroup {
        let mut group = pair("p", "AAAA", 100, 400);
        group.family_sizes = AHashMap::from_iter([(1, 3), (2, 1)]);
        group
    }

    /// A group's encoded length, which the spill writer is told before it encodes the group, is
    /// the number of bytes it encodes to.
    #[rstest]
    #[case::half_mapped_head(head("ACGT"))]
    #[case::pair(pair("p", "AAAA", 100, 400))]
    #[case::family_sizes(pair_with_counts())]
    fn a_groups_encoded_length_is_the_bytes_encoded(#[case] group: ProcessedDedupGroup) {
        let mut out = Vec::new();
        group.encode(&mut out);
        assert_eq!(group.encoded_len(), out.len());
    }

    /// Independently inventory retained capacities, including std's hash table's
    /// power-of-two buckets and control bytes, rather than calling any ownership estimator.
    fn retained_group_bytes(group: &ProcessedDedupGroup) -> usize {
        let capacity = group.family_sizes.capacity();
        let table = if capacity == 0 {
            0
        } else {
            let buckets = (capacity + 1).next_power_of_two();
            buckets * (size_of::<(usize, u64)>() + 1) + 16
        };
        size_of::<ProcessedDedupGroup>()
            + group.templates.capacity() * size_of::<Template>()
            + group.templates.iter().map(retained_template_heap).sum::<usize>()
            + table
    }

    fn retained_template_heap(template: &Template) -> usize {
        template.records.capacity() * size_of::<fgumi_raw_bam::RawRecord>()
            + template.records.iter().map(fgumi_raw_bam::RawRecord::capacity).sum::<usize>()
    }

    fn size_group(n: usize, records: usize, reserved: bool) -> ProcessedDedupGroup {
        let mut group = group(GroupKey::single(0, 710, 1, 0, 0, 0), Vec::new());
        for i in 0..n {
            let mut template = half_template("h", Some("AAAA-CCCC"), 700, true, true);
            let record = template.records[0].clone();
            template.records.resize(records, record);
            if reserved {
                template.records.reserve(64);
                for record in &mut template.records {
                    record.as_mut_vec().reserve(4096);
                }
            }
            group.templates.push(template);
            group.family_sizes.insert(i, i as u64);
        }
        if reserved {
            group.templates.reserve(1024);
            group.family_sizes.reserve(1024);
        }
        group
    }

    #[rstest]
    #[case::reserved_empty(0, 0)]
    #[case::reserved_nested(1, 2)]
    #[case::reserved_families(15, 2)]
    fn source_group_weight_covers_all_capacities(#[case] n: usize, #[case] records: usize) {
        let group = size_group(n, records, true);
        let actual = retained_group_bytes(&group);
        assert!(group.weight() >= actual, "{} < {actual}", group.weight());
    }

    #[rstest]
    #[case::empty(0, 0)]
    #[case::one(1, 2)]
    #[case::minimum_vector_growth(5, 2)]
    #[case::hash_three(3, 2)]
    #[case::hash_four(4, 2)]
    #[case::hash_seven(7, 2)]
    #[case::hash_eight(8, 2)]
    #[case::hash_fourteen(14, 2)]
    #[case::hash_fifteen(15, 2)]
    #[case::hash_twenty_eight(28, 2)]
    #[case::hash_twenty_nine(29, 2)]
    #[case::template_growth(513, 2)]
    #[case::nested_record_growth(1, 4097)]
    fn decoded_group_bound_covers_observed_capacities(#[case] n: usize, #[case] records: usize) {
        let mut source = size_group(n, records, false);
        source.templates.shrink_to_fit();
        let mut bytes = Vec::new();
        source.encode(&mut bytes);
        let mut input = bytes.as_slice();
        let decoded = ProcessedDedupGroup::decode(&mut input).unwrap();
        assert!(input.is_empty());
        let actual = retained_group_bytes(&decoded);
        let bound = ProcessedDedupGroup::decoded_bound(bytes.len());
        assert!(actual <= bound);
        if n == 513 || records == 4097 {
            assert!(actual > retained_group_bytes(&source), "decoding grows retained capacity");
        }
        let mut after = Vec::new();
        decoded.encode(&mut after);
        assert_eq!(after, bytes, "every encoded field survives");
    }

    #[rstest]
    #[case::templates_overflow(0)]
    #[case::families_overflow(1)]
    #[case::counters_missing(2)]
    #[case::invalid_flag(3)]
    #[case::truncated(4)]
    fn corrupt_group_lengths_and_flags_are_rejected(#[case] damage: u8) {
        let source = pair_with_counts();
        let mut bytes = Vec::new();
        source.encode(&mut bytes);
        let families = source.templates.encoded_len();
        let counters = families + 8 + source.family_sizes.len() * 16;
        match damage {
            0 => bytes[..8].copy_from_slice(&u64::MAX.to_le_bytes()),
            1 => bytes[families..families + 8].copy_from_slice(&u64::MAX.to_le_bytes()),
            2 => bytes[counters..counters + 8].copy_from_slice(&0u64.to_le_bytes()),
            3 => *bytes.last_mut().unwrap() = 2,
            4 => {
                bytes.pop();
            }
            _ => unreachable!(),
        }
        assert_eq!(
            ProcessedDedupGroup::decode(&mut bytes.as_slice()).err().unwrap().kind(),
            io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn decoded_ownership_overflow_saturates() {
        assert_eq!(ProcessedDedupGroup::decoded_bound(usize::MAX), usize::MAX);
    }

    #[rstest]
    #[case::damaged_first(false)]
    #[case::short_first(true)]
    fn parked_group_errors_follow_request_order(#[case] reverse: bool) {
        let mut records = crate::half_mapped::spill::RecordSpill::new(SpillDir::new(Vec::new()), 0);
        records.use_production_read_layout();
        records.roll_each_record();
        let damaged = records.park(pair_with_counts()).unwrap();
        let short = records.park(pair_with_counts()).unwrap();
        records.corrupt_parked(&damaged);
        records.truncate_parked(&short);
        let requests = if reverse { vec![short, damaged] } else { vec![damaged, short] };
        let error = records.take_all(requests).err().unwrap();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert_eq!(
            error.to_string(),
            if reverse {
                "a half-mapped join spill file is shorter than what was written to it"
            } else {
                "a half-mapped join spill file is damaged"
            }
        );
    }

    /// Settings that deduplicate by identical UMIs.
    fn settings(no_umi: bool) -> DedupSettings {
        settings_within(no_umi, 0)
    }

    /// [`settings`] taking candidates within `edits`.
    fn settings_within(no_umi: bool, edits: u32) -> DedupSettings {
        DedupSettings {
            filter_config: crate::template_filter::TemplateFilterConfig::default(),
            strategy: if edits == 0 {
                crate::assigner::Strategy::Identity
            } else {
                crate::assigner::Strategy::Edit
            },
            edits,
            index_threshold: fgumi_umi::IndexThreshold::default(),
            assigner_pool: fgumi_umi::AssignerPool::new(1),
            raw_tag: SamTag::RX,
            min_umi_length: None,
            no_umi,
            passthrough: crate::commands::dedup::DedupPassthrough::default(),
        }
    }

    fn joiner(no_umi: bool, budget: usize) -> DedupJoiner {
        DedupJoiner::new(budget, &Header::default(), SpillDir::new(Vec::new()), settings(no_umi))
    }

    /// Each written template's name and whether it is marked, in output order.
    fn written(joiner: &mut DedupJoiner) -> Vec<(String, bool)> {
        joiner
            .take_ready(usize::MAX)
            .unwrap()
            .iter()
            .flat_map(|g| g.templates.iter())
            .map(|t| (String::from_utf8_lossy(t.name()).into_owned(), is_marked(t)))
            .collect()
    }

    fn h(marked: bool) -> (String, bool) {
        ("h".to_owned(), marked)
    }

    fn p(name: &str) -> (String, bool) {
        (name.to_owned(), false)
    }

    /// A held template is written after the pairs of its end, marked if it copies one of their
    /// molecules (under `--no-umi`, if any pair has its end), with the one-primary `tc` and its
    /// group's counts moved from unique to duplicate.
    #[rstest]
    #[case::copy(false, "AAAA", true)]
    #[case::other_umi(false, "CCCC", false)]
    #[case::no_umi_any_pair(true, "CCCC", true)]
    fn a_held_template_is_written_after_the_pairs_of_its_end(
        #[case] no_umi: bool,
        #[case] pair_umi: &str,
        #[case] marked: bool,
    ) {
        let mut joiner = joiner(no_umi, usize::MAX);
        joiner.add(head("AAAA")).unwrap();
        joiner.add(pair("p", pair_umi, 501, 710)).unwrap();
        joiner.finish().unwrap();
        let groups = joiner.take_ready(usize::MAX).unwrap();
        assert_eq!(groups.len(), 2);
        let held = &groups[1];
        assert_eq!(held.templates[0].name(), b"h");
        assert_eq!(is_marked(&held.templates[0]), marked);
        assert_eq!(
            mapped_tc(&held.templates[0]),
            Some(TemplateCoordinateTag::one_primary((0, 710, true)))
        );
        let counts = &held.dedup_counts;
        assert_eq!(
            (counts.unique_templates, counts.duplicate_templates, counts.duplicate_orphans),
            if marked { (0, 1, 1) } else { (1, 0, 0) }
        );
        assert_eq!(joiner.counts().marked, u64::from(marked));
    }

    /// A head group is held whatever the budget: with none, its templates spill,
    /// and it is marked and written exactly as with room to spare.
    #[rstest]
    #[case::copy("AAAA", true)]
    #[case::other_umi("CCCC", false)]
    fn a_head_group_is_held_whatever_the_budget(#[case] pair_umi: &str, #[case] marked: bool) {
        let run = |budget: usize| {
            let mut joiner = joiner(false, budget);
            joiner.add(head("AAAA")).unwrap();
            assert!(!joiner.has_ready(), "the head group is held");
            joiner.add(pair("p", pair_umi, 501, 710)).unwrap();
            joiner.finish().unwrap();
            let counts = joiner.counts();
            (written(&mut joiner), counts.marked, counts.spilled.any())
        };
        assert_eq!(run(usize::MAX), (vec![p("p"), h(marked)], u64::from(marked), false));
        assert_eq!(run(0), (vec![p("p"), h(marked)], u64::from(marked), true));
    }

    /// A lone mate (its unmapped mate's record missing) that kept the "first" `tc` is never
    /// compared: whatever the pairs at its end, it is never marked, and it is written after
    /// them with the one-primary `tc`, counted late.
    #[rstest]
    #[case::same_umi("AAAA")]
    #[case::other_umi("CCCC")]
    fn a_lone_mate_with_a_first_stamp_is_never_marked(#[case] pair_umi: &str) {
        let mut template =
            Template::from_records(vec![read_on("lone", 0x49, (0, 500), (0, 500), Some("AAAA"))])
                .unwrap();
        set_tc(&mut template, &TemplateCoordinateTag::one_primary_first((0, 501, false))).unwrap();
        template.mi = MoleculeId::Single(1);
        let lone = group(GroupKey::single(0, 501, 0, 0, 0, 0), vec![template]);
        let mut joiner = joiner(false, usize::MAX);
        joiner.add(lone).unwrap();
        joiner.add(pair("p", pair_umi, 501, 710)).unwrap();
        joiner.finish().unwrap();
        let groups = joiner.take_ready(usize::MAX).unwrap();
        let names: Vec<_> = groups.iter().map(|g| g.templates[0].name().to_vec()).collect();
        assert_eq!(names, [b"p".to_vec(), b"lone".to_vec()]);
        let lone = &groups[1].templates[0];
        assert!(!is_marked(lone));
        assert_eq!(mapped_tc(lone), Some(TemplateCoordinateTag::one_primary((0, 501, false))));
        let counts = joiner.counts();
        assert_eq!((counts.marked, counts.held.late), (0, 1));
    }

    /// A lone mate that kept the "first" `tc` is deduplicated together with the unpaired fragments
    /// at its end (one group, as without the stamp, the fragment marked as a copy of the lone
    /// mate for the lower score), and written alone, before the fragments of a later end, when
    /// there are none at its own.
    #[rstest]
    #[case::fragment_at_its_end(501, &[&["frag", "lone"][..]], 1)]
    #[case::fragment_at_a_later_end(601, &[&["lone"][..], &["frag"][..]], 0)]
    fn a_lone_mate_is_deduplicated_with_the_fragments_at_its_end(
        #[case] fragment_pos: i32,
        #[case] expected: &[&[&str]],
        #[case] duplicates: u64,
    ) {
        let mut lone =
            Template::from_records(vec![read_on("lone", 0x49, (0, 500), (0, 500), Some("AAAA"))])
                .unwrap();
        set_tc(&mut lone, &TemplateCoordinateTag::one_primary_first((0, 501, false))).unwrap();
        lone.mi = MoleculeId::Single(0);
        let lone = group(GroupKey::single(0, 501, 0, 0, 0, 0), vec![lone]);
        let mut frag = Template::from_records(vec![read_on(
            "frag",
            0x0,
            (0, fragment_pos - 1),
            (0, 0),
            Some("AAAA"),
        )])
        .unwrap();
        frag.mi = MoleculeId::Single(0);
        let frag = group(GroupKey::single(0, fragment_pos, 0, 0, 0, 0), vec![frag]);
        let mut joiner = joiner(false, usize::MAX);
        joiner.add(lone).unwrap();
        joiner.add(pair("p", "AAAA", 501, 710)).unwrap();
        joiner.add(frag).unwrap();
        joiner.finish().unwrap();
        let groups = joiner.take_ready(usize::MAX).unwrap();
        let names: Vec<Vec<String>> = groups
            .iter()
            .skip(1)
            .map(|g| {
                g.templates.iter().map(|t| String::from_utf8_lossy(t.name()).into_owned()).collect()
            })
            .collect();
        assert_eq!(names, expected);
        let counts: u64 = groups.iter().map(|g| g.dedup_counts.duplicate_templates).sum();
        assert_eq!(counts, duplicates);
    }

    /// Each 500-UMI part is below the parallel floor (500 * 276 < 2^18 probes),
    /// but their serial remerge reaches it (1,000 * 276 > 2^18) and must use the run's pool.
    #[rstest]
    #[case::edit_two_mismatches_default_index(500, 1_000)]
    fn a_lone_mate_fragment_remerge_uses_the_supplied_assigner_pool(
        #[case] per_part: usize,
        #[case] total: usize,
    ) {
        use crate::commands::dedup::process_position_group;
        use crate::grouper::RawPositionGroup;
        use crate::half_mapped::HalfMappedMode;
        use fgumi_bam_io::DecodedRecord;
        use fgumi_umi::AssignerPool;

        // The odd multiplier spreads distinct base-4 words across the eight-base space.
        let umis: Vec<String> = (0..total)
            .map(|i| (0..8).map(|d| char::from(b"ACGT"[((i * 7919) >> (2 * d)) & 3])).collect())
            .collect();
        assert_eq!(umis.iter().collect::<std::collections::BTreeSet<_>>().len(), total);
        let key = GroupKey::single(0, 501, 0, 0, 0, 0);
        let run = |pool: AssignerPool| {
            let settings = DedupSettings {
                strategy: crate::assigner::Strategy::Edit,
                edits: 2,
                assigner_pool: pool.clone(),
                ..settings(false)
            };
            let [lone, fragments] = [true, false].map(|lone| {
                let start = if lone { 0 } else { per_part };
                let records = (start..start + per_part)
                    .map(|i| {
                        let name = format!("{}-{i:04}", if lone { "lone" } else { "frag" });
                        let mut template = Template::from_records(vec![read_on(
                            &name,
                            if lone { 0x49 } else { 0 },
                            (0, 500),
                            (0, 500),
                            Some(&umis[i]),
                        )])
                        .unwrap();
                        if lone {
                            set_tc(
                                &mut template,
                                &TemplateCoordinateTag::one_primary_first((0, 501, false)),
                            )
                            .unwrap();
                        }
                        DecodedRecord::from_raw_bytes(template.into_records().pop().unwrap(), key)
                    })
                    .collect();
                let assigner = settings.new_assigner();
                let mut groups = process_position_group(
                    RawPositionGroup { group_key: key, records, gathered: false },
                    &settings,
                    assigner.as_ref(),
                    HalfMappedMode::Join,
                )
                .unwrap();
                assert_eq!(groups.len(), 1);
                let mut group = groups.pop().unwrap();
                group.order = Some(input_order());
                assert_eq!(group.templates.len(), per_part);
                assert!(!pool.is_built(), "neither initial part should build the supplied pool");
                group
            });
            let mut joiner = DedupJoiner::new(
                usize::MAX,
                &Header::default(),
                SpillDir::new(Vec::new()),
                settings,
            );
            joiner.add(lone).unwrap();
            assert!(!pool.is_built(), "the supplied pool must be unbuilt before serial remerge");
            joiner.add(fragments).unwrap();
            joiner.finish().unwrap();
            let mut groups = joiner.take_ready(usize::MAX).unwrap();
            assert_eq!(groups.len(), 1, "lone mates and fragments must be remerged");
            groups.pop().unwrap()
        };

        let supplied = AssignerPool::new(4);
        let retained = supplied.clone();
        assert!(!retained.is_built());
        let pooled = run(supplied);
        assert!(retained.is_built(), "serial remerge must build the supplied pool");
        let reference = run(AssignerPool::new(1));
        let snapshot = |group: &ProcessedDedupGroup| {
            group
                .templates
                .iter()
                .map(|template| {
                    let records: Vec<_> =
                        template.records().iter().map(|record| record.as_ref().to_vec()).collect();
                    (template.mi, is_marked(template), records)
                })
                .collect::<Vec<_>>()
        };
        assert_eq!(pooled.templates.len(), total);
        assert_eq!(snapshot(&pooled), snapshot(&reference), "records, MI and duplicate flags");
        assert_eq!(pooled.dedup_counts.to_words(), reference.dedup_counts.to_words());
        assert_eq!(pooled.family_sizes, reference.family_sizes);
        assert_eq!(pooled.distinct_mi_count, reference.distinct_mi_count);
        assert_eq!(pooled.input_record_count, u64::try_from(total).unwrap());
        assert!(pooled.dedup_counts.duplicate_templates > 0, "the fixture must contain duplicates");
    }

    /// A one-end group among the pairs neither ends the head nor stops a later pair from
    /// matching; a held group is written in the tail's order, after the one-end groups that sort
    /// before it. Its half-mapped template is late unless it already has the one-primary `tc` of
    /// an earlier join, which marks it resolved.
    #[rstest::rstest]
    #[case::resolved_by_an_earlier_join(true, 0)]
    #[case::unstamped(false, 2)]
    fn a_one_end_group_does_not_end_the_head(#[case] resolved: bool, #[case] late: u64) {
        let one_end = |name: &str, pos: i32| {
            let mut group = tail(name, pos);
            if !resolved {
                for record in group.templates[0].records_mut() {
                    fgumi_raw_bam::remove_tag(record.as_mut_vec(), SamTag::TC);
                }
            }
            group
        };
        let mut joiner = joiner(false, usize::MAX);
        joiner.add(head("AAAA")).unwrap();
        joiner.add(pair("a", "CCCC", 101, 400)).unwrap();
        joiner.add(one_end("t", 300)).unwrap();
        joiner.add(pair("b", "AAAA", 501, 710)).unwrap();
        joiner.add(one_end("u", 800)).unwrap();
        joiner.finish().unwrap();
        assert_eq!(written(&mut joiner), [p("a"), p("t"), p("b"), h(true), p("u")]);
        assert_eq!(joiner.counts().held.late, late);
    }

    /// While a held group waits, no written group's release bound passes the place it will be
    /// written at; once it is written, the bounds are the input's again.
    #[test]
    fn the_release_bound_waits_for_the_held_groups() {
        let mut joiner = joiner(false, usize::MAX);
        let mut held = head("AAAA");
        let place = {
            let mut resolved = held.templates[0].clone();
            set_one_primary_tc(&mut resolved, &held.group_key).unwrap();
            let (primary, secondary, _) = joiner.tail_order.key(&resolved);
            ReleaseBound::Before((primary, secondary, 0))
        };
        let far = ReleaseBound::Before((u64::MAX, 0, 0));
        let bound = |release_bound| Some(GroupOrder { release_bound, primary_prefix: None });
        let start = ReleaseBound::Before((0, 0, 0));
        held.order = bound(start);
        let mut early = pair("a", "CCCC", 101, 400);
        early.order = bound(start);
        let mut copied = pair("b", "AAAA", 501, 710);
        copied.order = bound(far);
        let mut last = tail("u", 800);
        last.order = bound(ReleaseBound::EndOfInput);
        for group in [held, early, copied, last] {
            joiner.add(group).unwrap();
        }
        joiner.finish().unwrap();
        let bounds: Vec<_> = joiner
            .take_ready(usize::MAX)
            .unwrap()
            .iter()
            .map(|g| (g.templates[0].name().to_vec(), g.order.as_ref().unwrap().release_bound))
            .collect();
        assert_eq!(
            bounds,
            [
                (b"a".to_vec(), start),
                (b"b".to_vec(), place),
                (b"h".to_vec(), far),
                (b"u".to_vec(), ReleaseBound::EndOfInput),
            ]
        );
    }

    /// A new contig writes what the last one held.
    #[test]
    fn a_new_contig_writes_the_held_groups() {
        let mut joiner = joiner(false, usize::MAX);
        joiner.add(head("AAAA")).unwrap();
        let mut next = tail("t", 100);
        next.group_key = GroupKey::single(1, 100, 0, 0, 0, 0);
        joiner.add(next).unwrap();
        assert_eq!(written(&mut joiner), [h(false), p("t")]);
    }

    /// The held groups finished at the end of a contig are written a batch at a time and in order;
    /// with no budget they wait on disk until then.
    #[rstest]
    fn finished_groups_are_read_back_as_they_are_written(#[values(usize::MAX, 0)] budget: usize) {
        let mut joiner = joiner(false, budget);
        for i in 0..50 {
            joiner.add(head_named(&format!("h{i:02}"), "AAAA")).unwrap();
        }
        joiner.finish().unwrap();
        assert_eq!(joiner.counts().spilled.records > 0, budget == 0);
        let mut names = Vec::new();
        while joiner.has_ready() {
            let groups = joiner.take_ready(7).unwrap();
            assert!(!groups.is_empty() && groups.len() <= 7);
            names.extend(
                groups.iter().map(|g| String::from_utf8_lossy(g.templates[0].name()).into_owned()),
            );
        }
        let expected: Vec<String> = (0..50).map(|i| format!("h{i:02}")).collect();
        assert_eq!(names, expected);
        assert_eq!(joiner.block.records().bytes_in_memory(), 0, "nothing is left parked");
    }

    /// The head copy `name` of contig `contig` with UMI `umi`: R1 forward with its 5' end at
    /// 1-based `end`, or R2 reverse ending there if `reverse`; stamped with the "first" `tc`.
    fn head_copy(
        name: &str,
        umi: &str,
        contig: i32,
        end: i32,
        reverse: bool,
    ) -> ProcessedDedupGroup {
        let pos = if reverse { end - 10 } else { end - 1 };
        let mut template = half_template_on(name, Some(umi), (contig, pos), reverse, reverse);
        set_tc(&mut template, &TemplateCoordinateTag::one_primary_first((contig, end, reverse)))
            .unwrap();
        template.mi = MoleculeId::Single(0);
        group(GroupKey::single(contig, end, u8::from(reverse), 0, 0, 0), vec![template])
    }

    /// The group of one pair across contigs named `name`, R1 forward at 1-based `lower` on contig
    /// 0, R2 reverse ending at 1-based `far` on contig 1, with UMI `umi`, molecule 0 and the
    /// "cross-first" `tc` (or the "carried" one if `carried`).
    fn cross(name: &str, umi: &str, lower: i32, far: i32, carried: bool) -> ProcessedDedupGroup {
        cross_to(name, umi, lower, (1, far), carried)
    }

    /// [`cross`] with its far end at 1-based `far.1` on contig `far.0`.
    fn cross_to(
        name: &str,
        umi: &str,
        lower: i32,
        (far_tid, far): (i32, i32),
        carried: bool,
    ) -> ProcessedDedupGroup {
        let mut template =
            cross_pair_template(name, umi, MoleculeId::Single(0), (0, lower), (far_tid, far));
        let tc = TemplateCoordinateTag::cross_first((0, lower, false), (far_tid, far, true));
        if carried {
            let values = tc.to_carried_values();
            for record in template.records_mut() {
                fgumi_raw_bam::update_i32_array_tag(record.as_mut_vec(), SamTag::TC, &values)
                    .unwrap();
            }
        } else {
            set_tc(&mut template, &tc).unwrap();
        }
        group(GroupKey::paired(0, lower, 0, far_tid, far, 1, 0, 0, 0), vec![template])
    }

    /// The pair `name` on contig `contig` with R1 forward at `lower`, R2 reverse ending at
    /// `upper`, and UMI `umi`.
    fn pair_on(name: &str, umi: &str, contig: i32, lower: i32, upper: i32) -> ProcessedDedupGroup {
        let mut group = pair(name, umi, lower, upper);
        for record in group.templates[0].records_mut() {
            record.set_ref_id(contig);
            record.set_mate_ref_id(contig);
        }
        group.group_key = GroupKey::paired(contig, lower, 0, contig, upper, 1, 0, 0, 0);
        group
    }

    /// Which end of a pair across contigs a copy shares.
    #[derive(Debug, Clone, Copy)]
    enum End {
        Lower,
        Far,
    }

    /// The copy `c` sharing `end` of the pair across contigs `x` (from 501 on contig 0 to 900 on
    /// contig 1), and the pairs on one contig around it, in input order, with `rival` (UMI and
    /// name) a pair on one contig at the copy's end too.
    fn cross_input(end: End, rival: Option<&str>) -> Vec<ProcessedDedupGroup> {
        let mut groups = Vec::new();
        match end {
            End::Lower => {
                groups.push(head_copy("c", "AAAA", 0, 501, false));
                groups.push(cross("x", "AAAA", 501, 900, false));
                if let Some(umi) = rival {
                    groups.push(pair_on("r", umi, 0, 501, 700));
                }
                groups.push(pair_on("p", "GGGG", 0, 600, 800));
                groups.push(pair_on("q", "GGGG", 1, 100, 300));
            }
            End::Far => {
                groups.push(cross("x", "AAAA", 501, 900, false));
                groups.push(pair_on("p", "GGGG", 0, 600, 800));
                groups.push(head_copy("c", "AAAA", 1, 900, true));
                groups.push(pair_on("q", "GGGG", 1, 100, 300));
                if let Some(umi) = rival {
                    groups.push(pair_on("r", umi, 1, 700, 900));
                }
                groups.push(pair_on("s", "GGGG", 1, 950, 1200));
            }
        }
        groups
    }

    /// Runs a joiner with `budget` over `groups`, returning each written template's name and mark,
    /// the count of copies marked and whether anything spilled.
    fn run_groups(
        groups: Vec<ProcessedDedupGroup>,
        budget: usize,
    ) -> (Vec<(String, bool)>, u64, bool) {
        let mut joiner = joiner(false, budget);
        for group in groups {
            joiner.add(group).unwrap();
        }
        joiner.finish().unwrap();
        let counts = joiner.counts();
        (written(&mut joiner), counts.marked, counts.spilled.any())
    }

    /// A copy of either end of a pair across contigs in the "cross-first" form is marked, the pair
    /// is written where it came and nothing else is marked, whatever the budget.
    #[rstest]
    fn a_copy_of_a_pair_across_contigs_is_marked(
        #[values(End::Lower, End::Far)] end: End,
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        let (written, marked, spilled) = run_groups(cross_input(end, None), budget);
        assert_eq!(marked, 1);
        assert_eq!(spilled, budget == 0);
        let marks: Vec<&str> =
            written.iter().filter(|(_, m)| *m).map(|(n, _)| n.as_str()).collect();
        assert_eq!(marks, ["c"]);
        let names: Vec<&str> = written.iter().map(|(n, _)| n.as_str()).collect();
        let expected: &[&str] = match end {
            End::Lower => &["x", "p", "c", "q"],
            End::Far => &["x", "p", "q", "s", "c"],
        };
        assert_eq!(names, expected);
    }

    /// A copy as close to a pair across contigs as to a pair on one contig of another molecule at
    /// its end, at either end of the pair across contigs, is a copy of one of them: it is marked,
    /// and counted ambiguous. A closer one wins.
    #[rstest]
    #[case::tie_at_the_lower_end(End::Lower, "AAAA", true)]
    #[case::tie_at_the_far_end(End::Far, "AAAA", true)]
    #[case::rival_further_at_the_lower_end(End::Lower, "AAAT", false)]
    #[case::rival_further_at_the_far_end(End::Far, "AAAT", false)]
    fn a_tie_with_a_pair_across_contigs_is_marked(
        #[case] end: End,
        #[case] rival: &str,
        #[case] tied: bool,
    ) {
        let mut joiner = DedupJoiner::new(
            usize::MAX,
            &Header::default(),
            SpillDir::new(Vec::new()),
            settings_within(false, 1),
        );
        for group in cross_input(end, Some(rival)) {
            joiner.add(group).unwrap();
        }
        joiner.finish().unwrap();
        let counts = joiner.counts();
        assert_eq!(counts.marked, 1);
        assert_eq!(counts.held.ambiguous, u64::from(tied));
        assert_eq!(counts.held.joined_cross, u64::from(!tied));
    }

    /// A group of pairs across contigs whose templates were all filtered out, at the head of its
    /// contig, neither ends the head nor changes the contig: the copy after it is still held and
    /// marked against the pair across contigs that follows.
    #[test]
    fn a_filtered_cross_first_group_does_not_end_the_head() {
        let mut empty = cross("z", "AAAA", 501, 900, false);
        empty.templates.clear();
        let groups = vec![
            head_copy("b", "CCCC", 0, 400, false),
            empty,
            head_copy("c", "AAAA", 0, 501, false),
            cross("x", "AAAA", 501, 900, false),
            pair_on("p", "GGGG", 0, 600, 800),
        ];
        let (written, marked, _) = run_groups(groups, usize::MAX);
        assert_eq!(marked, 1);
        assert!(written.contains(&("c".to_owned(), true)), "{written:?}");
    }

    /// Where the stream goes after reading a pair across contigs to contig 2.
    #[derive(Debug, Clone, Copy)]
    enum PastFar {
        /// It skips contig 2, which has no records, for contig 3.
        SkipsToContig3,
        /// It ends on contig 1.
        EndsOnContig1,
    }

    /// The far end of a pair across contigs whose far contig the stream never reaches with records
    /// is dropped: a copy at the same position on a later contig is not marked, nothing panics,
    /// and no far end is left at the end, whatever the budget.
    #[rstest]
    #[case::skips_its_far_contig(PastFar::SkipsToContig3)]
    #[case::ends_before_its_far_contig(PastFar::EndsOnContig1)]
    fn a_far_end_the_stream_never_reaches_is_dropped(
        #[case] past: PastFar,
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        let mut joiner = joiner(false, budget);
        joiner.add(cross_to("x", "AAAA", 501, (2, 900), false)).unwrap();
        joiner.add(pair_on("p", "GGGG", 0, 600, 800)).unwrap();
        match past {
            PastFar::SkipsToContig3 => {
                joiner.add(head_copy("c", "AAAA", 3, 900, true)).unwrap();
                assert!(joiner.far_ends.is_empty(), "the far end on contig 2 is dropped");
                joiner.add(pair_on("q", "GGGG", 3, 100, 300)).unwrap();
            }
            PastFar::EndsOnContig1 => {
                joiner.add(pair_on("q", "GGGG", 1, 100, 300)).unwrap();
                assert!(!joiner.far_ends.is_empty(), "the far end waits for contig 2");
            }
        }
        joiner.finish().unwrap();
        assert!(joiner.far_ends.is_empty(), "every far end is taken");
        assert_eq!(joiner.counts().marked, 0);
        assert!(written(&mut joiner).iter().all(|(_, marked)| !marked));
    }

    /// A molecule an earlier `group` join carried to its far contig is taken as an ordinary group
    /// where it sits, after that contig's pairs: no error, its contig's held copy still resolves,
    /// and it is written in place.
    #[test]
    fn a_carried_molecule_is_an_ordinary_group() {
        let groups = vec![
            pair_on("p", "GGGG", 0, 600, 800),
            head_copy("c", "AAAA", 1, 300, true),
            pair_on("q", "AAAA", 1, 100, 300),
            cross("x", "AAAA", 501, 900, true),
            pair_on("s", "GGGG", 2, 100, 300),
        ];
        let (written, marked, _) = run_groups(groups, usize::MAX);
        assert_eq!(marked, 1);
        let names: Vec<&str> = written.iter().map(|(n, _)| n.as_str()).collect();
        assert_eq!(names, ["p", "q", "x", "c", "s"]);
    }
}

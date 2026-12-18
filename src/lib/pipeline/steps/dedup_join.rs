//! `DedupJoin`: the serial step of `fgumi dedup`'s half-mapped join, which marks the half-mapped
//! templates that are copies of a fully mapped pair.
//!
//! It sits between the parallel `DedupProcess` step (which assigns each position group's molecules
//! with local ids and marks its duplicates) and `MiAssignDedup`, and sees the position groups in
//! input order.
//!
//! On stamped input (`fgumi zipper`, which stamps by default, then `fgumi sort`), each contig
//! starts with its half-mapped templates (the "first" form of `tc`), then the pairs across contigs
//! whose lower end is on it (the "cross-first" form), then its full pairs in template-coordinate
//! order, then everything keyed by one end. Per contig:
//!
//! 1. **Head.** A group of half-mapped templates with the "first" `tc`, before any full pair of
//!    the contig, is held whole. The representative of each of its families (the template not
//!    marked as a duplicate) goes into a `HeldBlock`; the rest of the group waits beside it.
//!    `DedupProcess` has already split a group keyed by one end into its "first"-form templates
//!    and the rest (`crate::commands::dedup::process_position_group`), so where the last head
//!    templates and the first tail templates of a contig without full pairs share an end, the
//!    head templates are still held whole and apart.
//! 2. **Pairs across contigs.** A group of pairs across contigs in the "cross-first" form does not
//!    end the head. Its lower end is offered to the held templates at once, so it competes with
//!    the groups of pairs on one contig at that end, and it is written at once. Its far end (the
//!    UMIs and molecules of its pairs there) is kept in `FarEnds` until the stream reaches that
//!    position on its far contig, where it is offered alongside that contig's pairs, just before
//!    the held templates at that end resolve. A pair across contigs without the form ends the
//!    pairs, and neither of its ends is offered.
//! 3. **Pairs.** Each group of full pairs on one contig resolves the held templates whose end the
//!    stream has passed (`HeldBlock::resolve_through`), is offered to the block, and is written
//!    at once: dedup never holds a full pair. A resolved representative that joins a molecule (or,
//!    under `--no-umi`, had any full pair at its end) is marked, with its group's counts moved
//!    from unique to duplicate; it keeps its own `MI`. One as close to two molecules, at either
//!    end and whichever group they came in, is not marked.
//! 4. **Tail.** A group keyed by one end that is not a head group sorts after every pair of its
//!    contig. It resolves the held templates whose end is at or before its position and writes the
//!    finished held groups that sort before it, but does not end the head or the pairs; only a pair
//!    across contigs without the "cross-first" form, a new contig or the end of the input does.
//!    Its half-mapped templates are left where they are, counted `late`, written as unstamped
//!    input is (`mark_late`: a `tc` on their primaries is removed), except a lone mate that kept
//!    the "first" `tc`, which is written with the one-primary form of `tc` at its end, as `group`
//!    writes it (`HeldBlock::settle_lone_mate`), and a template an earlier join resolved, which
//!    is passed through. A template stamped "first" after a full pair of its contig, or a pair
//!    stamped "cross-first" after a pair on one contig or a group keyed by one end (a stamped
//!    file sorted again by another tool, which ignores `tc`), makes the join fail, telling the
//!    user to sort the input with `fgumi sort`, rather than leave copies unmarked
//!    (`StampedOrder`).
//!    A head group of lone mates only (`DedupProcess` splits them from the half-mapped templates
//!    that can be marked) is kept back from the finished groups until the tail reaches its end:
//!    the group of fragments there is deduplicated together with it again
//!    (`DedupSettings::merge`), as they would be in one position group without the stamp.
//! 5. **Held groups.** Once every representative of a held group is resolved, every record of
//!    every template of the group (secondary and supplementary records included) gets the
//!    one-primary form of `tc`, and the group is written among the tail's groups in the sort's
//!    order (`TailOrder`), so the output is in plain template-coordinate order
//!    (`sort(output) == output`). Those not written by the end of the contig are written there.
//!
//! A molecule an earlier `group` join carried to its far contig (the "carried" form) is taken as an
//! ordinary group where it sits, after its far contig's pairs. A half-mapped template an earlier
//! join resolved (the one-primary form) is not offered to the pairs again: it keeps the duplicate
//! flag that join gave it (`crate::commands::dedup::process_position_group`), so `dedup` on its
//! own output marks the same templates.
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
//! **Memory and order.** Memory never changes what is marked or the output: every head group is
//! held. The join has one budget (a quarter of `--max-memory`): a quarter of it for the held
//! representatives' keys, an eighth for the finished groups waiting for their place in the tail,
//! a sixteenth for the far ends of pairs across contigs, the rest (nine sixteenths) for the held
//! and finished groups themselves (records and counts). Past its share each part spills to disk
//! (`crate::half_mapped::spill`) and is read back when needed. The far ends are the only part kept
//! across contigs, and are kept wholly within their share. Two kinds of record stay in memory and
//! cannot spill: one per held group, until it is finished (its parked handles and room for its
//! representatives: 244 bytes plus 40 per representative on 64-bit targets, `HeldGroup::charge`),
//! and one per group of lone mates kept back for the fragments at its end, until the contig ends
//! (182 bytes, `LONE_CHARGE`). Their count is that of the head groups (positions with stamped
//! half-mapped templates, by library and cell) of the current contig not yet written. They are
//! charged to the records' share, so parked records spill sooner to make room for them, and
//! memory stays within the budget while they fit in that share (a held group's charge is taken
//! after its own parks, so it may pass the share by that one record); past it, every parked record
//! is on disk and they alone grow past the budget. The spill files' own buffers, each sorted
//! part's run floor (the larger of its share and the smaller of a sixteenth of what it has written
//! and `MIN_RUN_BYTES`), and the root nodes of the two maps of records (under 3 KiB each), are
//! fixed allowances outside the budget (`crate::half_mapped::spill`).
//! Groups to write wait in `ready` until the downstream queue accepts them; while any wait, no
//! input is taken.

use std::collections::{BTreeMap, VecDeque};
use std::io;
use std::sync::Arc;

use noodles::sam::Header;

use ahash::AHashMap;

use crate::commands::dedup::{
    BatchedProcessedDedupGroups, DedupCounts, DedupSettings, ProcessedDedupGroup, is_marked,
    is_rest_template, mark_half_mapped_copy,
};
use crate::half_mapped::block::{HeldBlock, JoinCounts, Resolved, cross_id};
use crate::half_mapped::far_ends::FarEnds;
use crate::half_mapped::output::{
    TailKey, TailOrder, is_carried_group, is_cross_first_form, is_first_form,
    is_lone_mate_keyed_first, set_one_primary_tc,
};
use crate::half_mapped::spill::{
    Codec, DecodedSize, Parked, SortedSpill, SpillCounts, SpillDir, Weighed, btree_entry_bound,
    decoded_template_heap_bound, decoded_vec_bytes,
};
use crate::half_mapped::{is_half_mapped, is_lone_mate};
use crate::pipeline::core::Unpushed;
use crate::pipeline::core::held::HeldSlot;
use crate::pipeline::core::outputs::OrderedBytesSingle;
use crate::pipeline::core::queues::QueueSpec;
use crate::pipeline::core::reorder::BranchOrdering;
use crate::pipeline::core::step::{Step, StepCtx, StepKind, StepOutcome, StepProfile};
use crate::pipeline::steps::group::position::DEFAULT_TARGET_BATCH_COUNT;
use crate::pipeline::steps::half_mapped_join::{
    JoinCommand, MAX_BATCHES_PER_CALL, Phase, RESOLVE_CHUNK, StampedOrder, mark_late,
    settle_cancellation, warn_late,
};
use crate::template::Template;

/// Where a held representative comes from: the number of its head group and its index there.
type Tag = (u64, u32);

/// What became of the half-mapped templates.
#[derive(Default, Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) struct DedupJoinCounts {
    /// One count in `seen` per representative held (one per family of a head group) and per
    /// half-mapped template that came late (each one, a family's copies included), the latter
    /// also in `late`: see [`JoinCounts`].
    pub(crate) held: JoinCounts,
    /// The representatives marked as copies of a fully mapped pair.
    pub(crate) marked: u64,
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
            "Half-mapped families held: {}, of which {} marked as copies of a fully mapped pair; \
             half-mapped templates late: {}",
            held.seen - held.late,
            self.marked,
            held.late,
        );
        warn_late(JoinCommand::Dedup, held, mixed);
        self.spilled.log_far_ends();
    }
}

/// A head group being held. The group and its templates are parked (and may spill); this record
/// of them stays in memory until the group is finished. It cannot spill; its bytes
/// ([`HeldGroup::charge`]) are charged to the join's budget, so parked values spill sooner instead.
struct HeldGroup {
    /// The group, with its templates in their order apart from the representatives, which are
    /// held in the block.
    group: Parked<ProcessedDedupGroup>,
    /// The representatives resolved so far: their index in the group, and whether they are
    /// marked.
    returned: Vec<(u32, Parked<Template>, bool)>,
    /// The number of representatives still held.
    pending: usize,
    /// Whether every template is a lone mate.
    lone_only: bool,
    /// The bytes charged to the join's budget for this record ([`HeldGroup::charge`]).
    charged: usize,
}

impl HeldGroup {
    /// The bytes charged to the join's budget for a held group with `representatives` to
    /// resolve: its entry in [`DedupJoiner::held`] ([`btree_entry_bound`], 244 bytes on 64-bit
    /// targets) and room for each resolved representative (40 bytes each), which `returned` holds
    /// from the start.
    fn charge(representatives: usize) -> usize {
        btree_entry_bound::<u64, HeldGroup>()
            + representatives * size_of::<(u32, Parked<Template>, bool)>()
    }
}

/// The bytes charged to the join's budget for the entry of a lone mates' group kept back in
/// [`DedupJoiner::lone`] ([`btree_entry_bound`], 182 bytes on 64-bit targets).
const LONE_CHARGE: usize = btree_entry_bound::<TailKey, (u64, Parked<ProcessedDedupGroup>)>();

/// A group to write, or where finished groups are written.
enum Ready {
    /// A group written as it came.
    Group(Box<ProcessedDedupGroup>),
    /// A finished held group.
    Held(Parked<ProcessedDedupGroup>),
    /// The finished groups of contig `epoch` that sort at or before `limit` (all of them with
    /// `None`), taken from `finished` as they are written.
    Finished { epoch: u64, limit: Option<TailKey> },
}

/// Whether `tail_key` sorts at or before `limit` (any key does with `None`).
fn within(tail_key: &TailKey, limit: Option<TailKey>) -> bool {
    limit.is_none_or(|limit| *tail_key <= limit)
}

/// The finished groups that the [`Ready::Finished`] entries of the current contig in `ready`
/// would take.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Covered {
    /// There is no such entry.
    Nothing,
    /// Those that sort at or before this key.
    Through(TailKey),
    /// Every one.
    Everything,
}

impl Covered {
    /// Whether a group that sorts at `tail_key` would be taken.
    fn covers(self, tail_key: &TailKey) -> bool {
        match self {
            Covered::Nothing => false,
            Covered::Through(limit) => *tail_key <= limit,
            Covered::Everything => true,
        }
    }

    /// What is covered once an entry with `limit` is added.
    fn with(self, limit: Option<TailKey>) -> Self {
        match (self, limit) {
            (Covered::Everything, _) | (_, None) => Covered::Everything,
            (Covered::Nothing, Some(limit)) => Covered::Through(limit),
            (Covered::Through(covered), Some(limit)) => Covered::Through(covered.max(limit)),
        }
    }
}

/// A finished held group, waiting for its place among the tail's groups.
struct Finished(Parked<ProcessedDedupGroup>);

impl Codec for Finished {
    fn encode(&self, out: &mut Vec<u8>) {
        self.0.encode(out);
    }
    fn encoded_len(&self) -> usize {
        self.0.encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        Parked::decode(input).map(Finished)
    }
}

/// A finished group's own bytes: the group is counted where it is parked.
impl Weighed for Finished {
    fn weight(&self) -> usize {
        size_of::<Finished>()
    }
}

/// A group as the join parks it, templates and counts included.
impl Codec for ProcessedDedupGroup {
    fn encode(&self, out: &mut Vec<u8>) {
        let ProcessedDedupGroup {
            templates,
            family_sizes,
            dedup_counts,
            library_idx,
            input_record_count,
            distinct_mi_count,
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
    block: HeldBlock<Tag>,
    /// `--no-umi`: a representative with any full pair at its end is marked.
    no_umi: bool,
    contig: Option<i32>,
    phase: Phase,
    /// What the contig has had so far, to check the input's order.
    order: StampedOrder,
    /// The far ends of the pairs across contigs read so far, until the stream passes them.
    far_ends: FarEnds,
    /// The ordinal of the next group offered to the block.
    next_id: u64,
    /// The head groups being held, by their own number.
    held: BTreeMap<u64, HeldGroup>,
    next_held: u64,
    /// Held groups whose representatives are all resolved, by contig (its `epoch`), then in tail
    /// order, a tie going to the group held first (as the groups of one position group, the
    /// head half-mapped templates and the rest, are written).
    finished: SortedSpill<(u64, TailKey, u64), Finished>,
    /// The finished head groups of lone mates only, by their tail key, kept back from `finished`
    /// until the tail reaches their end: the unpaired fragments there (in one position group with
    /// the lone mates without the stamp) are deduplicated together with them. Each
    /// is a group's own number and the group, parked; the entries cannot spill, are charged to
    /// the join's budget ([`LONE_CHARGE`]) and are all written by the end of the contig.
    lone: BTreeMap<TailKey, (u64, Parked<ProcessedDedupGroup>)>,
    /// Deduplicates a lone mates' group together with the fragments' group at its end.
    settings: DedupSettings,
    /// The number of the current contig, counting from the first.
    epoch: u64,
    /// The number of [`Ready::Finished`] entries of the current contig in `ready`, and what
    /// they would take.
    pending_finished: usize,
    covered: Covered,
    tail_order: TailOrder,
    /// Groups to write, in output order.
    ready: VecDeque<Ready>,
    marked: u64,
    dir: SpillDir,
}

impl DedupJoiner {
    /// A joiner that reads ends and takes candidates within the edits as `settings` say, keeps
    /// within `budget` bytes in memory (spilling under `dir` past it), and orders the held groups
    /// as the template-coordinate sort orders records of `header`.
    pub(crate) fn new(
        budget: usize,
        header: &Header,
        dir: SpillDir,
        settings: DedupSettings,
    ) -> Self {
        let (reader, edits) = (settings.end_reader(), settings.edits);
        let (keys, finished, far_ends) = (budget / 4, budget / 8, budget / 16);
        let records = budget - keys - finished - far_ends;
        Self {
            block: HeldBlock::new(reader, edits, &dir, keys, records),
            no_umi: reader.no_umi,
            contig: None,
            phase: Phase::Head,
            order: StampedOrder::default(),
            far_ends: FarEnds::new(far_ends, dir.clone(), reader),
            next_id: 0,
            held: BTreeMap::new(),
            next_held: 0,
            finished: SortedSpill::new(dir.clone(), finished),
            lone: BTreeMap::new(),
            settings,
            epoch: 0,
            pending_finished: 0,
            covered: Covered::Nothing,
            tail_order: TailOrder::new(header),
            ready: VecDeque::new(),
            marked: 0,
            dir,
        }
    }

    /// Takes the next position group of the input.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written or read, or
    /// [`io::ErrorKind::InvalidData`] if a stamped record is out of the order it was stamped for
    /// (see [`StampedOrder`]).
    pub(crate) fn add(&mut self, mut group: ProcessedDedupGroup) -> io::Result<()> {
        let key = group.group_key;
        // A group whose templates were all filtered out holds nothing: it goes on in its place,
        // for its counts, and changes no contig and no phase, whatever block its form put it in.
        // Its form is lost with its templates: a cross-first group taken for a pair across
        // contigs without a form would end the head.
        if group.templates.is_empty() {
            self.ready.push_back(Ready::Group(Box::new(group)));
            return Ok(());
        }
        // A molecule an earlier `group` join carried to its far contig sits there, after the
        // contig's pairs: it is part of that contig, not a return to its lower one.
        let carried = is_carried_group(&key, &group.templates)
            .then(|| self.tail_order.key(&group.templates[0]));
        self.enter_contig(if carried.is_some() { key.ref_id2 } else { key.ref_id1 })?;
        let (phase, order) = (self.phase, &self.order);
        order.check(JoinCommand::Dedup, phase, &key, &group.templates, carried)?;
        if let Some(carried) = carried {
            return self.add_carried(group, carried);
        }
        // A lone mate that kept its "first" stamp (its unmapped mate was removed after zipper, or
        // its mapped one, the unmapped read kept by `--include-unmapped`) sorts at the head of its
        // contig but is never matched: its group is held without a representative, and so written
        // at its place among the tail groups, as `group` defers it.
        let head = group.templates.iter().all(is_head_template);
        if key.has_mate_position() {
            let id = self.next_id;
            self.next_id += 1;
            if key.ref_id2 == key.ref_id1 && self.phase != Phase::Tail {
                self.phase = Phase::Pairs;
                self.order.saw_pairs();
                self.resolve_through(key.ref_id1, key.pos1)?;
                // The block records the candidates the group gives its held templates.
                self.block.offer_reach(id, &key, &group.templates)?;
            } else if matches!(self.phase, Phase::Head | Phase::Cross)
                && group.templates.iter().any(is_cross_first_form)
            {
                // A pair across contigs at the head of its lower contig, after the half-mapped
                // templates there and before its pairs on one contig: it does not end the head.
                // Its lower end is offered now, with the groups of pairs on one contig there, and
                // its far end once the stream reaches it on its far contig. It is written here.
                self.phase = Phase::Cross;
                let cross = cross_id(id);
                self.block.offer_lower_end(cross, &key, &group.templates)?;
                self.far_ends.insert(cross, &key, &group.templates)?;
            } else {
                // A pair with its mate on another contig without the "cross-first" form: in
                // template-coordinate order every pair on one contig is behind it. Neither of its
                // ends is offered.
                self.end_pairs()?;
            }
            self.ready.push_back(Ready::Group(Box::new(group)));
        } else if self.phase == Phase::Head && head {
            self.hold_head(group)?;
        } else {
            // A group keyed by one end that is not a head group sorts after every pair of its
            // contig, but does not end the head or the pairs.
            self.order.saw_tail();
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
            let tail_key = self.tail_order.key(&group.templates[0]);
            self.flush_lone(Some(tail_key), false)?;
            // The lone mates of the head at this end, if any, are deduplicated with its fragments
            // (the last part of its position group).
            if rest && let Some((_, lone)) = self.lone.remove(&tail_key) {
                self.block.records().release(LONE_CHARGE);
                let lone = self.block.records().take(lone)?;
                group = self.settings.merge(lone, group)?;
            }
            self.write_finished(Some(tail_key));
            self.ready.push_back(Ready::Group(Box::new(group)));
        }
        Ok(())
    }

    /// Moves the stream to `contig`, the contig of the group read, ending the current one if it
    /// is another. A contig before the current one after a molecule carried to the current one
    /// means that molecule sat on its lower contig.
    fn enter_contig(&mut self, contig: i32) -> io::Result<()> {
        if self.contig == Some(contig) {
            return Ok(());
        }
        self.order.check_contig(JoinCommand::Dedup, self.contig, contig)?;
        self.end_contig()?;
        self.contig = Some(contig);
        // The far ends on the contigs the stream skipped (with no records of their own) match
        // nothing.
        self.drop_far_ends_before(contig, i32::MIN)
    }

    /// Takes a group of molecules an earlier `group` join carried to this contig, their far one,
    /// as an ordinary group where it sits: it sorts after the contig's pairs and before its tail,
    /// so it ends the pairs, and the finished held groups that sort before it are written first.
    /// Its copies were joined to it by that join and are in the group.
    fn add_carried(&mut self, group: ProcessedDedupGroup, limit: TailKey) -> io::Result<()> {
        self.end_pairs()?;
        self.order.saw_carried(group.templates[0].name(), limit);
        self.flush_lone(Some(limit), true)?;
        self.write_finished(Some(limit));
        self.ready.push_back(Ready::Group(Box::new(group)));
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
        self.drop_far_ends_before(i32::MAX, i32::MAX)?;
        debug_assert!(self.far_ends.is_empty(), "every far end is taken");
        Ok(())
    }

    /// The counts so far.
    pub(crate) fn counts(&self) -> DedupJoinCounts {
        DedupJoinCounts {
            held: self.block.counts(),
            marked: self.marked,
            spilled: self.dir.counts(),
        }
    }

    /// Takes up to `max` groups to write, in output order.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn take_ready(&mut self, max: usize) -> io::Result<Vec<ProcessedDedupGroup>> {
        let mut groups = Vec::new();
        while groups.len() < max {
            let Some(ready) = self.ready.front() else { break };
            if let &Ready::Finished { epoch, limit } = ready {
                let these = self.pop_finished(epoch, limit, max - groups.len())?;
                if these.is_empty() {
                    self.drop_front_finished(epoch);
                }
                for group in these {
                    groups.push(self.block.records().take(group)?);
                }
                continue;
            }
            groups.push(match self.ready.pop_front().expect("a front entry") {
                Ready::Group(group) => *group,
                Ready::Held(group) => self.block.records().take(group)?,
                Ready::Finished { .. } => unreachable!("handled above"),
            });
        }
        Ok(groups)
    }

    /// Whether groups are waiting to be written.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn has_ready(&mut self) -> io::Result<bool> {
        while let Some(&Ready::Finished { epoch, limit }) = self.ready.front() {
            let first = self.finished.first_key()?;
            if first.is_some_and(|(e, tail_key, _)| e == epoch && within(&tail_key, limit)) {
                return Ok(true);
            }
            self.drop_front_finished(epoch);
        }
        Ok(!self.ready.is_empty())
    }

    /// Takes up to `max` of the finished groups of contig `epoch` that sort at or before
    /// `limit`, in order. Those of earlier contigs have all been taken: a contig ends with a
    /// [`Ready::Finished`] entry without a limit.
    fn pop_finished(
        &mut self,
        epoch: u64,
        limit: Option<TailKey>,
        max: usize,
    ) -> io::Result<Vec<Parked<ProcessedDedupGroup>>> {
        let these = self
            .finished
            .pop_while(|(e, tail_key, _)| *e == epoch && within(tail_key, limit), max)?;
        Ok(these.into_iter().map(|(_, Finished(group))| group).collect())
    }

    /// Removes the [`Ready::Finished`] entry at the front of `ready`, which has nothing left.
    fn drop_front_finished(&mut self, epoch: u64) {
        self.ready.pop_front();
        if epoch == self.epoch {
            self.pending_finished -= 1;
            if self.pending_finished == 0 {
                self.covered = Covered::Nothing;
            }
        }
    }

    /// Replaces every [`Ready::Finished`] entry in `ready` with the groups it stands for, as they
    /// are now. Those of earlier contigs are replaced too, front to back: `finished` is in order of
    /// contig, so an earlier contig's groups still in it would otherwise stop the current
    /// contig's entries from taking theirs.
    fn take_every_finished(&mut self) -> io::Result<()> {
        let mut ready = VecDeque::with_capacity(self.ready.len());
        for entry in std::mem::take(&mut self.ready) {
            let Ready::Finished { epoch, limit } = entry else {
                ready.push_back(entry);
                continue;
            };
            loop {
                let these = self.pop_finished(epoch, limit, RESOLVE_CHUNK)?;
                if these.is_empty() {
                    break;
                }
                ready.extend(these.into_iter().map(Ready::Held));
            }
        }
        self.ready = ready;
        self.pending_finished = 0;
        self.covered = Covered::Nothing;
        Ok(())
    }

    /// Holds a head group, its representatives in the block.
    fn hold_head(&mut self, mut group: ProcessedDedupGroup) -> io::Result<()> {
        let key = group.group_key;
        let id = self.next_held;
        self.next_held += 1;
        let others = group.templates.iter().filter(|t| !is_representative(t)).count();
        let templates = std::mem::replace(&mut group.templates, Vec::with_capacity(others));
        let lone_only = templates.iter().all(is_lone_mate);
        let mut pending = 0;
        for (index, template) in templates.into_iter().enumerate() {
            if is_lone_mate(&template) {
                // Never matched, and counted late if half-mapped, as both joins count a lone mate
                // keyed "first" (every lone mate of a head group is one). Its `tc` is not written
                // here: `finish_held` gives every template of the group the one-primary form.
                debug_assert!(
                    is_lone_mate_keyed_first(&template),
                    "a head lone mate is keyed first"
                );
                self.block.count_lone_mate_late(&template);
            }
            if !is_representative(&template) {
                group.templates.push(template);
                continue;
            }
            let tag = (id, u32::try_from(index).map_err(io::Error::other)?);
            self.block.hold(key.ref_id1, template, &key, tag)?;
            pending += 1;
        }
        let group = self.block.records().park(group)?;
        // Charged after the park succeeded, so every charge has its record, released when the
        // group is finished. This group's own park does not see its charge, so the records' share
        // may be passed by at most this one record; later parks spill sooner to make room for it.
        let charged = HeldGroup::charge(pending);
        self.block.records().charge(charged);
        let returned = Vec::with_capacity(pending);
        let held = HeldGroup { group, returned, pending, lone_only, charged };
        self.held.insert(id, held);
        if pending == 0 {
            self.finish_held(id)?;
        }
        Ok(())
    }

    /// Resolves every held representative whose end is before `(contig, pos)`, a chunk at a time,
    /// once the far ends of the pairs across contigs before that position have been offered to
    /// them.
    fn resolve_through(&mut self, contig: i32, pos: i32) -> io::Result<()> {
        self.offer_far_ends(contig, pos)?;
        loop {
            let resolved = self.block.resolve_through(contig, pos, RESOLVE_CHUNK)?;
            if resolved.is_empty() {
                return Ok(());
            }
            self.place(resolved)?;
        }
    }

    /// Offers the far ends on `contig` before `pos` of the pairs across contigs read so far to the
    /// held representatives there, a chunk at a time, and drops them: a pair whose far end the
    /// stream is about to pass competes with the groups of pairs on one contig at that end. Those
    /// on earlier contigs are dropped unoffered.
    fn offer_far_ends(&mut self, contig: i32, pos: i32) -> io::Result<()> {
        loop {
            let taken = self.far_ends.take_before(contig, pos, RESOLVE_CHUNK)?;
            if taken.is_empty() {
                return Ok(());
            }
            for (id, far) in taken {
                // The far end's index is built only if a held template is at that end.
                if far.key.ref_id2 == contig {
                    self.block.offer_kept_far_end(id, &far)?;
                }
            }
        }
    }

    /// Drops the far ends before `(contig, pos)`, a chunk at a time, without offering them.
    fn drop_far_ends_before(&mut self, contig: i32, pos: i32) -> io::Result<()> {
        while !self.far_ends.take_before(contig, pos, RESOLVE_CHUNK)?.is_empty() {}
        Ok(())
    }

    /// Returns each resolved representative to its group, to be marked if it is a copy.
    fn place(&mut self, resolved: Vec<Resolved<Tag>>) -> io::Result<()> {
        for Resolved { template, joined, tag: (id, index), had_candidates, .. } in resolved {
            let held = self.held.get_mut(&id).expect("its group is held");
            let mark = joined.is_some() || (self.no_umi && had_candidates);
            self.marked += u64::from(mark);
            held.returned.push((index, template, mark));
            held.pending -= 1;
            if held.pending == 0 {
                self.finish_held(id)?;
            }
        }
        Ok(())
    }

    /// Moves a held group whose representatives are all back among the finished groups, with the
    /// copies marked and the one-primary form of `tc` on every record.
    fn finish_held(&mut self, id: u64) -> io::Result<()> {
        let HeldGroup { group, returned, lone_only, charged, .. } =
            self.held.remove(&id).expect("a held group");
        let records = self.block.records();
        records.release(charged);
        let mut group = records.take(group)?;
        let mut representatives = Vec::with_capacity(returned.len());
        for (index, template, mark) in returned {
            let mut template = records.take(template)?;
            if mark {
                mark_half_mapped_copy(&mut template, &mut group.dedup_counts);
            }
            representatives.push((index as usize, template));
        }
        // Each representative back at its index, the other templates in their order around them.
        representatives.sort_unstable_by_key(|(index, _)| *index);
        let others = std::mem::take(&mut group.templates);
        let mut templates = Vec::with_capacity(others.len() + representatives.len());
        let mut others = others.into_iter();
        for (index, template) in representatives {
            templates.extend(others.by_ref().take(index - templates.len()));
            templates.push(template);
        }
        templates.extend(others);
        let key = group.group_key;
        // At the templates' mapped end, the group's key.
        for template in &mut templates {
            set_one_primary_tc(template, &key)?;
        }
        let tail_key = self.tail_order.key(&templates[0]);
        group.templates = templates;
        let group = records.park(group)?;
        if lone_only {
            // Kept back for the fragments at its end, if any come (see `lone`). One already
            // there, at the same end, is a group of its own.
            self.block.records().charge(LONE_CHARGE);
            if let Some((older, group)) = self.lone.insert(tail_key, (id, group)) {
                self.block.records().release(LONE_CHARGE);
                self.insert_finished(tail_key, older, group)?;
            }
            return Ok(());
        }
        self.insert_finished(tail_key, id, group)
    }

    /// Puts the finished group `group`, its own number `id`, among the finished groups at
    /// `tail_key`.
    fn insert_finished(
        &mut self,
        tail_key: TailKey,
        id: u64,
        group: Parked<ProcessedDedupGroup>,
    ) -> io::Result<()> {
        // A group that a [`Ready::Finished`] entry already in `ready` would take, but that was
        // not finished when the entry was made, is written after it: so the entries take what
        // they stand for first.
        if self.covered.covers(&tail_key) {
            self.take_every_finished()?;
        }
        let records = self.block.records();
        let key = (self.epoch, tail_key, id);
        self.finished.insert(key, Finished(group), |finished| records.harden(&mut finished.0))?;
        Ok(())
    }

    /// Moves the lone mates' groups kept back that sort before `limit` (at it too if `inclusive`;
    /// all with `None`) among the finished groups: no fragments of theirs can come any more.
    fn flush_lone(&mut self, limit: Option<TailKey>, inclusive: bool) -> io::Result<()> {
        while let Some(entry) = self.lone.first_entry() {
            let tail_key = *entry.key();
            let flush =
                limit.is_none_or(|limit| tail_key < limit || (inclusive && tail_key == limit));
            if !flush {
                break;
            }
            let (id, group) = entry.remove();
            self.block.records().release(LONE_CHARGE);
            self.insert_finished(tail_key, id, group)?;
        }
        Ok(())
    }

    /// Writes the finished groups that sort at or before `limit` (all with `None`) here. They
    /// are taken from `finished` as `ready` drains to them, not all at once.
    fn write_finished(&mut self, limit: Option<TailKey>) {
        self.ready.push_back(Ready::Finished { epoch: self.epoch, limit });
        self.pending_finished += 1;
        self.covered = self.covered.with(limit);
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
        loop {
            let resolved = self.block.finish_contig(RESOLVE_CHUNK)?;
            if resolved.is_empty() {
                break;
            }
            self.place(resolved)?;
        }
        debug_assert!(self.held.is_empty(), "every held group is finished");
        self.flush_lone(None, true)?;
        self.write_finished(None);
        // The next contig's finished groups sort after this one's.
        self.epoch += 1;
        self.pending_finished = 0;
        self.covered = Covered::Nothing;
        self.phase = Phase::Head;
        self.order.reset();
        Ok(())
    }
}

/// Whether `template`, in a group keyed by one end, sorts at the head of its contig: a
/// half-mapped template with the "first" `tc`, or a lone read that kept it (see
/// [`is_lone_mate_keyed_first`]), as `group`'s join reads the head.
fn is_head_template(template: &Template) -> bool {
    is_first_form(template) || is_lone_mate_keyed_first(template)
}

/// Whether `template` is the representative of a half-mapped family: half-mapped, with a molecule
/// (not a pass-through) and not marked as a duplicate. A lone mate is never one.
fn is_representative(template: &Template) -> bool {
    is_half_mapped(template)
        && !is_lone_mate(template)
        && template.mi.is_assigned()
        && !is_marked(template)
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
        if self.joiner.has_ready()? {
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
            while self.joiner.has_ready()? {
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
            if self.joiner.has_ready()? {
                return self.emit_batch(ctx);
            }
            debug_assert!(self.joiner.finished.is_empty(), "every finished group was written");
            return Ok(StepOutcome::Finished);
        }
        Ok(StepOutcome::NoProgress)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::dedup::DedupCounts;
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
        let finished = Finished(Parked::decode(&mut &[1u8; 24][..]).unwrap());
        let mut out = Vec::new();
        finished.encode(&mut out);
        assert_eq!(finished.encoded_len(), out.len());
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
            strategy: crate::assigner::Strategy::Identity,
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

    /// The charges on a 64-bit target: a held group's entry and the room for one representative,
    /// and a lone mates' group's entry, as the docs give them.
    #[cfg(target_pointer_width = "64")]
    #[test]
    fn the_charges_are_the_documented_sizes() {
        assert_eq!(
            (HeldGroup::charge(0), HeldGroup::charge(1) - HeldGroup::charge(0), LONE_CHARGE),
            (244, 40, 182)
        );
    }

    /// A held group's own record (its parked handles and room for its resolved representatives)
    /// is charged to the join's budget while it is held, as is the entry of a lone mates' group
    /// kept back for the fragments at its end; both are released once the group is written.
    #[rstest]
    #[case::held_group(false)]
    #[case::lone_mates_kept_back(true)]
    fn held_records_are_charged_to_the_budget_while_held(#[case] lone: bool) {
        let mut joiner = joiner(false, usize::MAX);
        if lone {
            let mut template = Template::from_records(vec![read_on(
                "lone",
                0x49,
                (0, 500),
                (0, 500),
                Some("AAAA"),
            )])
            .unwrap();
            set_tc(&mut template, &TemplateCoordinateTag::one_primary_first((0, 501, false)))
                .unwrap();
            template.mi = MoleculeId::Single(1);
            joiner.add(group(GroupKey::single(0, 501, 0, 0, 0, 0), vec![template])).unwrap();
        } else {
            joiner.add(head("AAAA")).unwrap();
        }
        let expected = if lone { LONE_CHARGE } else { HeldGroup::charge(1) };
        assert_eq!(joiner.block.records().charged(), expected, "charged while held");
        joiner.add(pair("p", "AAAA", 501, 710)).unwrap();
        joiner.finish().unwrap();
        written(&mut joiner);
        assert_eq!(joiner.block.records().charged(), 0, "released once written");
    }

    /// A head group is held whatever the budget: with none, its templates and its
    /// representative's key spill, and it is marked and written exactly as with room to spare.
    #[rstest]
    #[case::copy("AAAA", true)]
    #[case::other_umi("CCCC", false)]
    fn a_head_group_is_held_whatever_the_budget(#[case] pair_umi: &str, #[case] marked: bool) {
        let run = |budget: usize| {
            let mut joiner = joiner(false, budget);
            joiner.add(head("AAAA")).unwrap();
            assert!(!joiner.has_ready().unwrap(), "the head group is held");
            joiner.add(pair("p", pair_umi, 501, 710)).unwrap();
            joiner.finish().unwrap();
            let counts = joiner.counts();
            (written(&mut joiner), counts.marked, counts.spilled.any())
        };
        assert_eq!(run(usize::MAX), (vec![p("p"), h(marked)], u64::from(marked), false));
        assert_eq!(run(0), (vec![p("p"), h(marked)], u64::from(marked), true));
    }

    /// A lone mate (its unmapped mate's record missing) that kept the "first" `tc` is held without
    /// a representative: whatever the pairs at its end, it is never marked, and it is written after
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
                    RawPositionGroup { group_key: key, records },
                    &settings,
                    assigner.as_ref(),
                    HalfMappedMode::Join,
                )
                .unwrap();
                assert_eq!(groups.len(), 1);
                let group = groups.pop().unwrap();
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

    /// A head group after a pair of its contig (stamped input sorted again by another tool) is an
    /// error naming the template and how to fix the input.
    #[test]
    fn a_head_group_after_a_pair_fails() {
        let mut joiner = joiner(false, usize::MAX);
        joiner.add(pair("p", "AAAA", 501, 710)).unwrap();
        let error = joiner.add(head("AAAA")).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        let message = error.to_string();
        assert!(message.contains("half-mapped template 'h'"), "{message}");
        assert!(
            message.contains("before 'fgumi dedup', or pass --no-half-mapped-join"),
            "{message}"
        );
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

    /// The held groups finished at the end of a contig are taken from `finished` as they are
    /// written, a batch at a time and in order, not moved to `ready` all at once; with no budget
    /// they wait on disk until then.
    #[rstest]
    fn finished_groups_are_taken_as_they_are_written(#[values(usize::MAX, 0)] budget: usize) {
        let mut joiner = joiner(false, budget);
        for i in 0..50 {
            joiner.add(head_named(&format!("h{i:02}"), "AAAA")).unwrap();
        }
        joiner.finish().unwrap();
        assert_eq!(joiner.ready.len(), 1, "one entry stands for the finished groups");
        assert_eq!(joiner.counts().spilled.runs > 0, budget == 0);
        // The finished groups themselves wait on disk with no budget, not only the held keys.
        assert_eq!(joiner.finished.bytes_written() > 0, budget == 0, "the finished groups spill");
        let mut names = Vec::new();
        while joiner.has_ready().unwrap() {
            let groups = joiner.take_ready(7).unwrap();
            assert!(!groups.is_empty() && groups.len() <= 7);
            names.extend(
                groups.iter().map(|g| String::from_utf8_lossy(g.templates[0].name()).into_owned()),
            );
        }
        let expected: Vec<String> = (0..50).map(|i| format!("h{i:02}")).collect();
        assert_eq!(names, expected);
        assert!(joiner.finished.is_empty(), "every finished group was taken");
    }

    /// A held group finished after an entry for finished groups that would take it is in
    /// `ready` is written after that entry's groups and whatever follows it, as it would be had
    /// the entry taken its groups when it was made.
    #[test]
    fn a_group_finished_after_a_pending_write_is_written_after_it() {
        let mut joiner = joiner(false, usize::MAX);
        joiner.add(head("AAAA")).unwrap();
        joiner.write_finished(None);
        joiner.add(pair("p", "CCCC", 501, 600)).unwrap();
        joiner.finish().unwrap();
        assert_eq!(written(&mut joiner), [p("p"), h(false)]);
    }

    /// Where a held group sorts against an entry's limit, for
    /// [`a_group_finished_against_a_pending_limit_is_written_as_if_taken_at_once`].
    #[derive(Debug, Clone, Copy)]
    enum Limit {
        Below,
        At,
        Above,
    }

    /// A held group that finishes while an entry for the finished groups through a tail key is
    /// pending is written after that entry's groups whenever its key is at or before the limit
    /// (the entry is replaced by its groups first), and the entry is left in place when the key
    /// is past it. Either way the output is what taking the finished groups at once would give.
    #[rstest]
    #[case::below_the_group(Limit::Below, false)]
    #[case::at_the_group(Limit::At, true)]
    #[case::above_the_group(Limit::Above, true)]
    fn a_group_finished_against_a_pending_limit_is_written_as_if_taken_at_once(
        #[case] limit: Limit,
        #[case] covered: bool,
    ) {
        let mut joiner = joiner(false, usize::MAX);
        let held = head("AAAA");
        let mut finished = held.templates[0].clone();
        set_one_primary_tc(&mut finished, &held.group_key).unwrap();
        let at = joiner.tail_order.key(&finished);
        let below = joiner.tail_order.key(&tail("t", 100).templates[0]);
        let above = joiner.tail_order.key(&tail("u", 900).templates[0]);
        assert!(below < at && at < above, "the keys sort around the held group's");
        joiner.add(held).unwrap();
        joiner.write_finished(Some(match limit {
            Limit::Below => below,
            Limit::At => at,
            Limit::Above => above,
        }));
        joiner.add(pair("p", "CCCC", 501, 600)).unwrap();
        joiner.finish().unwrap();
        let kept = matches!(joiner.ready.front(), Some(Ready::Finished { .. }));
        assert_eq!(kept, !covered, "the entry is replaced only if it covers the group");
        assert_eq!(written(&mut joiner), [p("p"), h(false)]);
    }

    /// A group that finishes on a new contig leaves the entries of earlier contigs in place:
    /// their groups are taken from the spill as they are written, not all at once.
    #[test]
    fn a_group_finished_on_a_new_contig_takes_earlier_entries_first() {
        let mut joiner = joiner(false, usize::MAX);
        joiner.add(head_named("h0", "AAAA")).unwrap();
        let mut next = head("AAAA");
        next.group_key = GroupKey::single(1, 710, 1, 0, 0, 0);
        joiner.add(next).unwrap();
        assert!(matches!(joiner.ready.front(), Some(Ready::Finished { epoch: 0, limit: None })));
        joiner.write_finished(None);
        let mut pair_on_one = pair("p", "CCCC", 501, 600);
        pair_on_one.group_key = GroupKey::paired(1, 501, 0, 1, 600, 1, 0, 0, 0);
        joiner.add(pair_on_one).unwrap();
        joiner.finish().unwrap();
        assert!(
            matches!(joiner.ready.front(), Some(Ready::Held(_))),
            "the earlier contig's entry is replaced by its group"
        );
        let names: Vec<String> = written(&mut joiner).into_iter().map(|(name, _)| name).collect();
        assert_eq!(names, ["h0", "p", "h"]);
    }

    /// The head group `name` of contig 1, its template mapped forward at 1-based `pos`.
    fn head_on_contig_1(name: &str, pos: i32) -> ProcessedDedupGroup {
        let mut template = half_template(name, Some("AAAA"), pos - 1, false, false);
        crate::half_mapped::output::set_tc(
            &mut template,
            &TemplateCoordinateTag::one_primary_first((1, pos, false)),
        )
        .unwrap();
        template.mi = MoleculeId::Single(1);
        group(GroupKey::single(1, pos, 0, 0, 0, 0), vec![template])
    }

    /// The pair `name` on contig 1 with R1 forward at `lower` and R2 reverse ending at `upper`.
    fn pair_on_contig_1(name: &str, lower: i32, upper: i32) -> ProcessedDedupGroup {
        let mut group = pair(name, "CCCC", lower, upper);
        group.group_key = GroupKey::paired(1, lower, 0, 1, upper, 1, 0, 0, 0);
        group
    }

    /// A group of the current contig, finished before an entry that would take it was made, is
    /// still taken by that entry when a later group finishes against it, even while a finished
    /// group of the previous contig waits in front: it is written before the groups that came
    /// after the entry.
    #[test]
    fn an_entry_takes_its_groups_while_an_earlier_contig_waits() {
        let mut joiner = joiner(false, usize::MAX);
        joiner.add(head_named("h0", "AAAA")).unwrap();
        joiner.add(head_on_contig_1("a", 600)).unwrap();
        joiner.add(head_on_contig_1("b", 710)).unwrap();
        // Passes `a`, which is finished; `b` is still held.
        joiner.add(pair_on_contig_1("p", 601, 800)).unwrap();
        // The entry takes the finished groups through `b`, keyed as `b` will be once finished.
        let mut b = head_on_contig_1("b", 710);
        set_one_primary_tc(&mut b.templates[0], &b.group_key).unwrap();
        let limit = joiner.tail_order.key(&b.templates[0]);
        joiner.write_finished(Some(limit));
        joiner.add(pair_on_contig_1("q", 650, 900)).unwrap();
        joiner.finish().unwrap();
        let names: Vec<String> = written(&mut joiner).into_iter().map(|(name, _)| name).collect();
        assert_eq!(names, ["h0", "p", "a", "q", "b"]);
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
    /// its end, at either end of the pair across contigs, is not marked; a closer one wins.
    #[rstest]
    #[case::tie_at_the_lower_end(End::Lower, "AAAA", false)]
    #[case::tie_at_the_far_end(End::Far, "AAAA", false)]
    #[case::rival_further_at_the_lower_end(End::Lower, "AAAT", true)]
    #[case::rival_further_at_the_far_end(End::Far, "AAAT", true)]
    fn a_tie_with_a_pair_across_contigs_marks_nothing(
        #[case] end: End,
        #[case] rival: &str,
        #[case] marked: bool,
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
        assert_eq!(counts.marked, u64::from(marked));
        assert_eq!(counts.held.ambiguous, u64::from(!marked));
        assert_eq!(counts.held.joined_cross, u64::from(marked));
    }

    /// The transitions only stamped input out of its order makes, each an error naming the
    /// template: a half-mapped template with the "first" `tc` after a pair across contigs in the
    /// "cross-first" form (in `Phase::Cross`), and a pair in that form after a pair across contigs
    /// without it (which ended the pairs, in `Phase::Tail`).
    #[rstest]
    #[case::first_after_cross_first(
        cross("x", "AAAA", 501, 900, false),
        head_copy("c", "AAAA", 0, 600, false),
        "the half-mapped template 'c'"
    )]
    #[case::cross_first_after_plain_cross(
        group(
            GroupKey::paired(0, 400, 0, 1, 900, 1, 0, 0, 0),
            vec![cross_pair_template("y", "AAAA", MoleculeId::Single(0), (0, 400), (1, 900))],
        ),
        cross("x", "AAAA", 501, 900, false),
        "the pair across contigs 'x'"
    )]
    fn stamped_input_out_of_its_order_fails(
        #[case] first: ProcessedDedupGroup,
        #[case] second: ProcessedDedupGroup,
        #[case] named: &str,
    ) {
        let mut joiner = joiner(false, usize::MAX);
        joiner.add(first).unwrap();
        let error = joiner.add(second).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        let message = error.to_string();
        assert!(message.contains(named), "{message}");
        assert!(message.contains("comes after pairs across contigs of its contig"), "{message}");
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

    /// A pair stamped "cross-first" after a pair on one contig or a group keyed by one end of its
    /// contig (a stamped file sorted again by another tool) fails, naming it.
    #[rstest]
    #[case::after_a_pair(pair_on("p", "GGGG", 0, 300, 800), "full pairs")]
    #[case::after_a_tail_group(tail("t", 300), "reads keyed by one end")]
    fn a_misplaced_cross_first_pair_fails(
        #[case] before: ProcessedDedupGroup,
        #[case] after: &str,
    ) {
        let mut joiner = joiner(false, usize::MAX);
        joiner.add(before).unwrap();
        let error = joiner.add(cross("x", "AAAA", 501, 900, false)).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        let message = error.to_string();
        let named = format!(
            "the pair across contigs 'x', stamped by 'fgumi zipper' to sort first on its \
                 contig, comes after {after}"
        );
        assert!(message.contains(&named), "{message}");
        assert!(
            message.contains("before 'fgumi dedup', or pass --no-half-mapped-join"),
            "{message}"
        );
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

    /// A molecule carried to its far contig (contig 1) that the input has out of the order `group`
    /// wrote it in (a sort by another tool) fails, naming the molecule, where it
    /// is out of place, and the remedies, for `dedup`. The groups `before` are taken without error.
    #[rstest]
    #[case::after_a_group_keyed_by_one_end(
        vec![tail_on("t", 1, 300)],
        cross_to("x", "AAAA", 501, (1, 800), true),
        "after reads keyed by one end of its far contig",
    )]
    #[case::after_a_molecule_that_sorts_after_it(
        vec![cross_to("late", "AAAA", 501, (1, 900), true)],
        cross_to("x", "AAAA", 501, (1, 800), true),
        "after a molecule carried to its far contig that sorts after it",
    )]
    #[case::before_the_pairs_of_its_far_contig(
        vec![cross_to("x", "AAAA", 501, (1, 800), true)],
        pair_on("q", "GGGG", 1, 100, 300),
        "before full pairs or pairs across contigs of its far contig",
    )]
    #[case::before_a_group_of_an_earlier_contig(
        vec![cross_to("x", "AAAA", 501, (1, 800), true)],
        pair_on("q", "GGGG", 0, 100, 300),
        "before reads of an earlier contig",
    )]
    fn a_misplaced_carried_molecule_fails(
        #[case] before: Vec<ProcessedDedupGroup>,
        #[case] misplaced: ProcessedDedupGroup,
        #[case] place: &str,
    ) {
        let mut joiner = joiner(false, usize::MAX);
        for group in before {
            joiner.add(group).unwrap();
        }
        let error = joiner.add(misplaced).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        let message = error.to_string();
        let named = format!(
            "the molecule across contigs 'x', written on its far contig by 'fgumi group' with the \
             carried tc form, comes {place}"
        );
        assert!(message.contains(&named), "{message}");
        assert!(
            message.contains("before 'fgumi dedup', or pass --no-half-mapped-join"),
            "{message}"
        );
    }
}

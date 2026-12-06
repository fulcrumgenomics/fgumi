//! `JoinHalfMapped`: the serial step of `fgumi group`'s half-mapped join that gives half-mapped
//! templates the molecule of a full pair with their end.
//!
//! It sits between the parallel assignment step (`GroupAssign`, which filters each position group
//! and assigns its molecules with local ids, but does not finish it) and the parallel finish step
//! (`GroupFinish`, then `MiAssignGroups`), and sees the position groups in input order.
//!
//! On stamped input (`fgumi zipper`, which stamps by default, then `fgumi sort`), each
//! contig starts with its half-mapped templates (the "first" form of `tc`), then its pairs across
//! contigs whose lower end is on it (the "cross-first" form), then its full pairs on one contig in
//! template-coordinate order, then everything keyed by one end (fragments, and half-mapped
//! templates without the "first" form). Per contig:
//!
//! 1. **Head.** A group of half-mapped templates with the "first" `tc`, before any full pair of
//!    the contig: each is held in a `HeldBlock`. On a contig without pairs, the last head
//!    templates and the first tail group may share an end, and so a position group; its
//!    templates with the "first" `tc` are held all the same, and the rest go on as a tail group
//!    of their own, their molecules assigned again among themselves. A lone mate (a mapped read
//!    whose mate's record is missing) is never held. Zipper stamps only templates with both
//!    reads, so one usually sorts in the tail, where it is written, counted late; one that still
//!    carries the "first" `tc` (its unmapped primary removed after stamping) comes here, and is
//!    deferred to the tail group at its end (`Joiner::defer_lone_mate`) with the one-primary
//!    form of `tc`, counted late once.
//! 2. **Pairs across contigs.** A group of pairs across contigs in the "cross-first" form, after
//!    the head: it does not end the head or the pairs. It is set aside (`SetAside`), leaving an
//!    empty group with its filter counts in its place, and its lower end is offered to the held
//!    templates at once, so it competes with the groups of pairs on one contig at that end. A held
//!    template that joins it is attached to it. (A lone mate whose mate maps to another contig is
//!    unstamped and sorts after the pairs on one contig; it waits with the leftovers and is
//!    written there, in sort order.) The group is
//!    carried to its far contig: there, its far end is offered to the templates held on that
//!    contig as the stream passes its position, alongside the groups of pairs on one contig, and
//!    those that join it are attached too.
//! 3. **Pairs.** Each group of full pairs on one contig resolves the held templates whose end the
//!    stream has passed (`HeldBlock::resolve_through`), is offered to the block, and joins a FIFO
//!    of pending groups. A joined template takes the molecule (`MI`, local to its group) and the
//!    template coordinate (`tc`) of its group and is appended to it before the group is finished.
//!    A group leaves the FIFO, in order, once no held template can still join it.
//! 4. **Carried molecules.** Once the pairs of a contig end, every copy that may join a group set
//!    aside whose far end is on it is resolved, and those groups are written after the pairs, in
//!    the order of their key in the "carried" form of `tc`, which every record of theirs takes
//!    (their copies with the "joined" marker too): after the contig's pairs on one contig and its
//!    pairs across contigs without a form, before its tail. A group keyed by one end ends the
//!    pairs while any such group is kept, since it sorts after them. Groups whose far contig has
//!    no records are written when the stream passes it (a later contig starts, or the input
//!    ends), before the fully unmapped templates. A group the input already has in the "carried"
//!    form (an earlier join's output) is part of its far contig, not a return to its lower one:
//!    it ends the pairs, is written in its place among the groups carried there (in the order of
//!    their key) and joins nothing more, its copies being in it already.
//! 5. **Tail.** A group keyed by one end that is not a head group (a fragment, a half-mapped
//!    template without the "first" `tc`, an unstamped lone mate, a fully unmapped template) sorts
//!    after every pair of its contig, its second slot being `i32::MAX`; a half-mapped template is
//!    keyed at its mapped end whichever of its reads comes first. It resolves the held templates
//!    whose end is at or before its position and writes the leftovers that sort before it, but it does not end the
//!    head or the pairs: on input in another order, held templates whose end is past its position
//!    can still join pairs that come after it (those at or before it were written as leftovers,
//!    ahead of it, and join nothing more). Only a pair across contigs not in the "cross-first" form
//!    (after which no pair on one contig sorts), a new contig or the end of the input ends the
//!    pairs. Its half-mapped templates are left where they are, counted `late`, written as
//!    unstamped input is: a `tc` on their primaries is removed (`Joiner::mark_late`).
//!    Fully unmapped templates sort after every contig, so they arrive as a contig of their own and
//!    pass through.
//! 6. **Leftovers.** Held templates that joined nothing are grouped by end (library and cell too),
//!    given molecules by the same assignment as any group, and written with the one-primary form
//!    of `tc` among the tail's groups in the sort's order (its own library ordinals and cell
//!    hash), so the output stays in template-coordinate order (`sort(output) == output`). Those
//!    not written by the end of the contig are written there. A leftover never shares a molecule
//!    with a fragment or late template at its end, which is in a group of its own.
//!
//! On stamped input, a half-mapped template with the "first" `tc` after a full pair of its contig,
//! or a pair across contigs in the "cross-first" form after a pair on one contig, a pair across
//! contigs not in that form or a group of its contig's tail, means the records are not in the
//! order they were stamped for (a stamped file sorted again by another tool, which ignores
//! `tc`): the step fails at the first such record rather than leave such templates
//! unjoined. So does a group in the "carried" form before a pair (in any form) or a half-mapped
//! template with the "first" `tc` of its far contig, after a group of that contig's tail or a
//! group in the "carried" form that sorts after it, or followed by an earlier contig.
//!
//! A group whose templates were all filtered out goes on in its place, for its filter counts,
//! and changes no contig and no phase: without its templates its form is unknown. It is not used
//! to check the order of stamped input either, so a misplaced template after a pair whose
//! templates were all filtered out is not caught there; the output stays correct.
//!
//! **Memory and order.** Memory never changes what is joined or the output, and neither do the
//! threads. The join has one budget, a quarter of `--max-memory`, split into shares
//! (`JoinShares`) between the held templates' keys and records, the FIFO of pending groups, their
//! copy attachments, decoded readback, the leftovers and the groups set aside; past its share each
//! part spills to disk (`crate::half_mapped::spill`) and is read back when it is needed. Fixed
//! allowances outside the quarter (run floors, index rows, write buffers) are documented where
//! they are defined. A join into a pending group is recorded beside the FIFO and applied when the
//! group leaves it. Groups leave the FIFO only when the downstream step takes them
//! (`Joiner::take_ready_unstamped`), so a full output queue holds back the steps upstream through
//! their byte-bounded queues rather than letting this step grow. They leave unfinished: the
//! parallel step after this one finishes them. Each group's global molecule ids are reserved here
//! when the group is read (or, for a group the join makes, when it is made), so they follow the
//! input order and do not depend on when a group is written. Readback is batched within a byte
//! allowance (`TemplateBatch`), admitting one oversized template alone for progress, and keeps the
//! order of the requests it serves, including the first error among them. The user guide's Memory
//! section describes the budget for users.

use std::io;
use std::sync::Arc;

use ahash::AHashMap;
use fgumi_bam_io::GroupKey;
use fgumi_raw_bam::{RawRecord, TemplateCoordinateTag};
use fgumi_umi::MoleculeId;
use noodles::sam::Header;

use crate::half_mapped::block::{HeldBlock, JoinCounts, Resolved};
use crate::half_mapped::output::{
    TailKey, TailOrder, cross_contig_tc, has_tc, is_cross_first_form, is_first_form,
    is_lone_mate_keyed_first, is_resolved_by_earlier_join, mapped_tc, pair_tc, set_carried_tc,
    set_joined_tc, set_one_primary_tc, set_unstamped_tc,
};
use crate::half_mapped::set_aside::{SetAside, SetAsideGroup, is_set_aside_id};
use crate::half_mapped::spill::{
    Codec, Extent, Parked, PieceReader, PieceWriter, Pieces, RECORD_READ_ERROR_BYTES,
    RecordReadError, SortedSpill, SpillCounts, SpillDir, SpillQueue, Weighed, decoded_vec_bytes,
    is_cancellation, sorted_node_bound,
};
use crate::half_mapped::{is_half_mapped, is_lone_mate};
use crate::pipeline::core::held::HeldSlot;
use crate::pipeline::core::outputs::OrderedBytesSingle;
use crate::pipeline::core::queues::QueueSpec;
use crate::pipeline::core::reorder::BranchOrdering;
use crate::pipeline::core::step::{Step, StepCtx, StepKind, StepOutcome, StepProfile};
use crate::pipeline::core::{PipelineSignal, Unpushed};
use crate::pipeline::steps::group::position::{
    BatchedPendingPositionGroups, DEFAULT_TARGET_BATCH_COUNT,
};
use crate::pipeline::steps::group::processor::{FilteredPositionGroup, GroupProcessor};
use crate::template::Template;

/// Held templates are resolved at most this many at a time, so resolving a whole contig never
/// reads every spilled template back at once.
const RESOLVE_CHUNK: usize = 4096;

/// Bounded attachment metadata alongside the one complete output group being assembled.
const JOIN_CHUNK: usize = 64;

/// A prefix of ordinary templates admitted before decoding. Unlike carried groups, each
/// template is an atomic item. The first may exceed the allowance, but then travels alone.
struct TemplateBatch {
    count: usize,
    heaps: usize,
    bound: usize,
    allowance: usize,
}

impl TemplateBatch {
    fn new(allowance: usize) -> Self {
        Self { count: 0, heaps: 0, bound: 0, allowance }
    }

    /// Charges both source/derived metadata, all `take_all` containers, and tc growth. A record
    /// gains at most 32 bytes of tc; Vec growth retains at most 2(C+32) bytes. Charging 4C+128
    /// also covers old/new buffer coexistence. B bounds all original capacities and at most
    /// `B / size_of::<RawRecord>()` records. Shared encoded I/O buffers remain the stores'
    /// allowance.
    fn admit<M>(&mut self, template: &Parked<Template>) -> io::Result<bool> {
        if self.count == JOIN_CHUNK || (self.count != 0 && self.bound > self.allowance) {
            return Ok(false);
        }
        let b = template.owned_bound();
        let heaps = self.heaps.saturating_add(
            b.saturating_mul(4).saturating_add((b / size_of::<RawRecord>()).saturating_mul(128)),
        );
        let n = self.count + 1;
        let containers = decoded_vec_bytes::<M>(n)
            .saturating_mul(2)
            .saturating_add(decoded_vec_bytes::<Parked<Template>>(n))
            .saturating_add(decoded_vec_bytes::<Option<Template>>(n))
            .saturating_add(decoded_vec_bytes::<(Extent, usize)>(n))
            .saturating_add(decoded_vec_bytes::<Template>(n).saturating_mul(2));
        let bound = heaps.saturating_add(containers).saturating_add(RECORD_READ_ERROR_BYTES);
        if bound == usize::MAX {
            if self.count != 0 {
                return Ok(false);
            }
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "ordinary readback ownership bound overflow",
            ));
        }
        if self.count != 0 && bound > self.allowance {
            return Ok(false);
        }
        self.count = n;
        self.heaps = heaps;
        self.bound = bound;
        Ok(true)
    }
}

/// Decoded templates and their routing metadata, consumed together in request order.
struct TemplateReadback<M> {
    metadata: std::vec::IntoIter<M>,
    templates: std::vec::IntoIter<Template>,
    error: Option<RecordReadError>,
    #[cfg(test)]
    backing: usize,
    #[cfg(test)]
    bound: usize,
}

impl<M> TemplateReadback<M> {
    fn take_next(&mut self) -> io::Result<Option<(M, Template)>> {
        if let Some(template) = self.templates.next() {
            return Ok(Some((
                self.metadata.next().expect("one route per admitted request"),
                template,
            )));
        }
        if let Some(error) = self.error.take() {
            // No variable writer diagnostic is cloned while the prefix backing remains live.
            self.metadata = Vec::new().into_iter();
            self.templates = Vec::new().into_iter();
            return Err(error.into_io_error());
        }
        Ok(None)
    }
}

/// Attachments sort by pending FIFO id, then by their lifetime arrival sequence.
type JoinKey = (u64, u64);

/// Where a contig's stream is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Phase {
    /// No full pair of the contig yet: half-mapped templates with the "first" `tc` are held.
    Head,
    /// Groups of pairs across contigs in the "cross-first" form, which the sort puts after the
    /// contig's half-mapped templates and before its pairs on one contig: no half-mapped template
    /// with the "first" `tc` may follow.
    Cross,
    /// Groups of full pairs on one contig.
    Pairs,
    /// A pair across contigs has been seen: every pair on one contig is behind.
    Tail,
}

/// A group waiting in the FIFO.
struct Pending {
    /// Its ordinal for [`HeldBlock::offer_reach`]; the FIFO's ids are consecutive.
    id: u64,
    group: FilteredPositionGroup,
    /// The position the stream must pass before no held template can join it, or `None` if
    /// none can.
    release_after: Option<i32>,
}

/// A pending group is written with its templates last, a piece ended whenever one is full, so a
/// group far larger than a piece is never encoded or decoded as one block of bytes.
impl Pieces for Pending {
    fn write_pieces(&self, out: &mut PieceWriter<'_>) -> io::Result<()> {
        let Pending { id, group, release_after } = self;
        let FilteredPositionGroup {
            key,
            templates,
            filter_counts,
            input_record_count,
            too_long_to_correct,
            mi_base,
        } = group;
        let head = out.out();
        (*id, *release_after).encode(head);
        key.encode(head);
        filter_counts.to_words().to_vec().encode(head);
        (*input_record_count, *too_long_to_correct).encode(head);
        mi_base.encode(head);
        templates.len().encode(head);
        for template in templates {
            template.encode(out.out());
            out.end_piece_if_full()?;
        }
        Ok(())
    }
    fn read_pieces(input: &mut PieceReader<'_>) -> io::Result<Self> {
        let (id, release_after) = input.decode()?;
        let key = input.decode()?;
        let words: Vec<u64> = input.decode()?;
        let words = words.try_into().map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "a spilled group's filter counts")
        })?;
        let (input_record_count, too_long_to_correct) = input.decode()?;
        let mi_base = input.decode()?;
        let len: usize = input.decode()?;
        let mut templates = Vec::new();
        for _ in 0..len {
            templates.push(input.decode()?);
        }
        let filter_counts = fgumi_metrics::TemplateFilterCounts::from_words(words);
        let group = FilteredPositionGroup {
            key,
            templates,
            filter_counts,
            input_record_count,
            too_long_to_correct,
            mi_base,
        };
        Ok(Pending { id, group, release_after })
    }
}

impl Weighed for Pending {
    fn weight(&self) -> usize {
        self.group.heap_size() + size_of::<Pending>()
    }
}

/// A held template joined to a pending group, applied when the group leaves the FIFO.
struct Join {
    template: Parked<Template>,
    molecule: MoleculeId,
}

impl Codec for Join {
    fn encode(&self, out: &mut Vec<u8>) {
        self.template.encode(out);
        self.molecule.encode(out);
    }

    fn encoded_len(&self) -> usize {
        self.template.encoded_len() + self.molecule.encoded_len()
    }

    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        Ok(Self { template: Codec::decode(input)?, molecule: Codec::decode(input)? })
    }
}

/// Only metadata is charged here; the block's record store owns and budgets the payload.
impl Weighed for Join {
    fn weight(&self) -> usize {
        sorted_node_bound::<JoinKey, Join>()
    }
}

/// A template waiting to be written among the tail's groups: a held template that joined
/// nothing, or a lone mate the sort ahead of the join keyed "first" ([`Joiner::defer_lone_mate`]).
struct Leftover {
    /// The key of the group it came in.
    key: GroupKey,
    template: Parked<Template>,
    /// A lone mate, written in the tail group at its end rather than in a group of leftovers.
    lone: bool,
}

impl Codec for Leftover {
    fn encode(&self, out: &mut Vec<u8>) {
        self.key.encode(out);
        self.template.encode(out);
        self.lone.encode(out);
    }
    fn encoded_len(&self) -> usize {
        self.key.encoded_len() + self.template.encoded_len() + self.lone.encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        Ok(Leftover {
            key: Codec::decode(input)?,
            template: Codec::decode(input)?,
            lone: Codec::decode(input)?,
        })
    }
}

/// A leftover's own bytes: its records are counted where they are parked.
impl Weighed for Leftover {
    fn weight(&self) -> usize {
        size_of::<Leftover>()
    }
}

/// How the join's budget is shared between its parts.
///
/// The FIFO of pending groups and its attachment log together take half. The FIFO holds whole
/// position groups, from the first group a held template may join until the stream passes that
/// template's end, and every group behind
/// it, so it is the part that grows with the input. On the CODEC and SRR inputs it was tuned on,
/// the FIFO's backlog peaked at 2.1 GB and 0.66 GB, against 31 MB and 4 MB for the held keys,
/// 69 MB and 10 MB for the held records, and 22 MB and 3 MB for the leftovers. A backlog larger
/// than the FIFO's share spills only what does not fit, so the other parts keep shares that hold
/// their peaks at the default `--max-memory` with eight threads. Ordinary attachment metadata
/// takes a sixteenth from that half, leaving seven sixteenths plus rounding for the FIFO.
/// The pairs across contigs set aside take an eighth, from the held keys' and records' shares
/// (taken from the FIFO's, it doubled what the FIFO spilled on CODEC): they are a few percent of
/// the pairs on most inputs, but are kept longer than a pending group, until the stream passes
/// their far contig's pairs. A part that writes sorted runs holds up to the larger of its share and
/// its run floor before it writes one: a sixteenth of what it wrote before, at most
/// [`MIN_RUN_BYTES`](crate::half_mapped::spill::MIN_RUN_BYTES). Outside the budget, the set-aside
/// store keeps a handle of a few words for each copy joined to a group it still keeps (see
/// [`SetAside`]); its peak is logged.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct JoinShares {
    /// The held templates' keys and candidate events: an eighth, split equally.
    keys: usize,
    /// The held templates' records: three sixteenths.
    records: usize,
    /// The leftovers waiting for the tail: a sixteenth.
    leftovers: usize,
    /// The groups of pairs across contigs set aside ([`SetAside`]): an eighth.
    set_aside: usize,
    /// Ordinary copy attachments: a sixteenth, taken from the FIFO allowance.
    joins: usize,
    /// Nonconcurrent ordinary/carried decoded readback and their containers: a sixteenth.
    readback: usize,
    /// The FIFO of pending groups: the rest, six sixteenths plus rounding.
    fifo: usize,
}

impl JoinShares {
    fn of(budget: usize) -> Self {
        let (keys, records, leftovers) = (budget / 8, budget / 16 * 3, budget / 16);
        let set_aside = budget / 8;
        let joins = budget / 16;
        let readback = budget / 16;
        Self {
            keys,
            records,
            leftovers,
            set_aside,
            joins,
            readback,
            fifo: budget - keys - records - leftovers - set_aside - joins - readback,
        }
    }
}

/// Where on its contig a stamped record is out of place: what it comes after.
const AFTER_PAIRS: &str = "full pairs";
const AFTER_CROSS: &str = "pairs across contigs";
const AFTER_TAIL: &str = "reads keyed by one end";

/// The error for stamped input not in the order it was stamped for, as after a sort by another
/// tool, which ignores `tc`: `template` (a `what`, stamped by `fgumi zipper`) comes after the
/// `after` of its contig. Joining it anyway would silently leave such templates unjoined.
fn misplaced(what: &str, template: &Template, after: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "the {what} '{name}', stamped by 'fgumi zipper' to sort first on its contig, comes \
             after {after} of its contig: the records are not in the order they were stamped \
             for, as after a sort by another tool (such as samtools or fgbio), which ignores \
             the tc tag. Sort the input with 'fgumi sort --order template-coordinate' before \
             'fgumi group', or pass --no-half-mapped-join (under 'fgumi runall', \
             --group::no-half-mapped-join)",
            name = String::from_utf8_lossy(template.name()),
        ),
    )
}

/// Where on its far contig a molecule carried there is out of place: what it comes before or
/// after.
const BEFORE_PAIRS: &str = "before full pairs or pairs across contigs of its far contig";
const AFTER_FAR_TAIL: &str = "after reads keyed by one end of its far contig";
const BEFORE_LOWER: &str = "before reads of an earlier contig";
const AFTER_LATER_CARRIED: &str = "after a molecule carried to its far contig that sorts after it";

/// The error for input whose molecule carried to its far contig by an earlier `group` join, of
/// which `name` is a read, is not where `group` wrote it (after its far contig's pairs, before
/// its tail): it comes `place`, as after a sort by another tool, which ignores `tc`.
fn misplaced_carried(name: &[u8], place: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "the molecule across contigs '{name}', written on its far contig by 'fgumi group' \
             with the carried tc form, comes {place}: the records are not in the order they \
             were written in, as after a sort by another tool (such as samtools or fgbio), which \
             ignores the tc tag. Sort the input with 'fgumi sort --order template-coordinate' \
             before 'fgumi group', or pass --no-half-mapped-join (under 'fgumi runall', \
             --group::no-half-mapped-join)",
            name = String::from_utf8_lossy(name),
        ),
    )
}

/// The `tc` of each template of `group` ([`cross_contig_tc`]) if it is a group of pairs across
/// contigs, read once for the checks of its form.
fn cross_tcs(group: &FilteredPositionGroup) -> Option<Vec<Option<TemplateCoordinateTag>>> {
    let key = &group.key;
    (key.has_mate_position() && key.ref_id2 != key.ref_id1)
        .then(|| group.templates.iter().map(cross_contig_tc).collect())
}

/// Whether a group whose templates' `tc` are `tcs` ([`cross_tcs`]) is a group of pairs across
/// contigs that an earlier `group` join carried to their far contig (their `tc` in the "carried"
/// form): on input, block 4 of that contig.
fn is_carried_group(tcs: Option<&[Option<TemplateCoordinateTag>]>) -> bool {
    tcs.is_some_and(|tcs| tcs.iter().flatten().any(TemplateCoordinateTag::is_carried))
}

/// A join step's result, with a cancellation turned into the pipeline's own: the pipeline is
/// cancelled and the step reports no progress, so the run ends as cancelled rather than failed
/// (a step's error reaches the command as text, without its source).
pub(crate) fn settle_cancellation(
    signal: &PipelineSignal,
    result: io::Result<StepOutcome>,
) -> io::Result<StepOutcome> {
    match result {
        Err(error) if is_cancellation(&error) => {
            signal.cancel();
            Ok(StepOutcome::NoProgress)
        }
        result => result,
    }
}

/// A group of a batch that the join writes on its far contig, whose records still take the
/// "carried" form of `tc` ([`stamp_carried`]): its index in the batch, and how many of its
/// templates are its own (the rest are the copies joined to it).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct CarriedStamp {
    pub(crate) group: usize,
    pub(crate) own: usize,
}

/// Sets every record of `group`, a group of pairs across contigs written on its far contig, to
/// the "carried" form of `tc` of its key: its first `own` templates, then the copies joined to
/// it with the "joined" marker too.
///
/// # Errors
///
/// Returns an error if a record's aux data cannot be read.
pub(crate) fn stamp_carried(group: &mut FilteredPositionGroup, own: usize) -> io::Result<()> {
    let key = group.key;
    for (i, template) in group.templates.iter_mut().enumerate() {
        set_carried_tc(template, &key, i >= own)?;
    }
    Ok(())
}

/// The join itself, apart from the pipeline: groups go in through [`Joiner::add`] in input order
/// and come out in output order, joined but not finished, through
/// [`Joiner::take_ready_unstamped`].
pub(crate) struct Joiner {
    processor: Arc<GroupProcessor>,
    block: HeldBlock,
    contig: Option<i32>,
    phase: Phase,
    /// The lower position of the last group of pairs on one contig.
    stream_pos: i32,
    /// A group keyed by one end that is not a head group has been seen on the contig: on stamped
    /// input, no pair across contigs in the "cross-first" form may follow.
    tail_seen: bool,
    /// A group of pairs on one contig has been seen on the contig.
    pairs_seen: bool,
    /// The name of a read of the first molecule carried to the contig by an earlier join that
    /// the input has there: no pair and no head template may follow it.
    carried_seen: Option<Vec<u8>>,
    /// The key of the last molecule carried to the contig by an earlier join that the input has
    /// there: the next one must not sort before it.
    last_carried: Option<TailKey>,
    next_id: u64,
    fifo: SpillQueue<Pending>,
    /// Append-only attachments; payload ownership stays in the block's record store.
    joins: SortedSpill<JoinKey, Join>,
    /// Checked lifetime sequence, never reset on a contig change or partial drain.
    next_join: u64,
    #[cfg(test)]
    peak_join_chunk_bytes: usize,
    #[cfg(test)]
    peak_template_batch_owned: usize,
    #[cfg(test)]
    peak_template_batch_count: usize,
    /// Every pending group with a smaller id may leave the FIFO: the pairs of its contig ended.
    released_before: u64,
    /// The number of groups taken from the FIFO, which is the id of the group at its front.
    taken: u64,
    /// Held templates that joined nothing, in tail order, waiting to be written.
    leftovers: SortedSpill<(TailKey, u64), Leftover>,
    /// The groups of pairs across contigs, kept from where they came at the head of their lower
    /// contig until the stream passes the pairs of their far contig, and written there, after
    /// those pairs, in sort order among the leftovers and deferred lone mates.
    set_aside: SetAside,
    /// The FIFO entries that stand for groups set aside, by id: where the groups whose far end is
    /// on a contig at most the first and whose key in the "carried" form sorts at or before the
    /// second (any, with `None`) are written, read from the store only once the entry leaves the
    /// FIFO ([`Joiner::write_set_aside`]).
    carried_marks: AHashMap<u64, (i32, Option<TailKey>)>,
    /// The id of the last such entry.
    last_carried_mark: Option<u64>,
    /// Shared allowance for nonconcurrent ordinary batches or complete carried returns.
    readback_budget: usize,
    #[cfg(test)]
    readback_admissions: usize,
    #[cfg(test)]
    peak_readback_owned: usize,
    #[cfg(test)]
    peak_merge_owned: usize,
    /// The far ends on the contig at positions before this have been offered to the held
    /// templates.
    far_offered_through: i32,
    /// The next global molecule id to reserve.
    next_mi: u64,
    /// Orders the groups written in the tail as the output will be sorted: by the standard keys,
    /// since every half-mapped template written there has the one-primary `tc` or none.
    tail_order: TailOrder,
    next_leftover: u64,
    dir: SpillDir,
}

impl Joiner {
    /// A joiner that assigns leftovers with `processor`, keeps within `budget` bytes in memory
    /// (spilling under `dir` past it), and orders leftovers as the template-coordinate sort orders
    /// records of `header`.
    pub(crate) fn new(
        processor: Arc<GroupProcessor>,
        budget: usize,
        header: &Header,
        dir: SpillDir,
    ) -> Self {
        let shares = JoinShares::of(budget);
        let block = HeldBlock::new(
            processor.end_reader,
            processor.effective_edits,
            &dir,
            shares.keys,
            shares.records,
        );
        let set_aside = SetAside::new(
            u64::try_from(shares.set_aside).unwrap_or(u64::MAX),
            dir.clone(),
            processor.end_reader,
        );
        Self {
            processor,
            block,
            contig: None,
            phase: Phase::Head,
            stream_pos: i32::MIN,
            tail_seen: false,
            pairs_seen: false,
            carried_seen: None,
            last_carried: None,
            next_id: 0,
            fifo: SpillQueue::new(dir.clone(), shares.fifo),
            joins: SortedSpill::new(dir.clone(), shares.joins),
            next_join: 0,
            #[cfg(test)]
            peak_join_chunk_bytes: 0,
            #[cfg(test)]
            peak_template_batch_owned: 0,
            #[cfg(test)]
            peak_template_batch_count: 0,
            released_before: 0,
            taken: 0,
            leftovers: SortedSpill::new(dir.clone(), shares.leftovers),
            set_aside,
            carried_marks: AHashMap::new(),
            last_carried_mark: None,
            readback_budget: shares.readback,
            #[cfg(test)]
            readback_admissions: 0,
            #[cfg(test)]
            peak_readback_owned: 0,
            #[cfg(test)]
            peak_merge_owned: 0,
            far_offered_through: i32::MIN,
            next_mi: 0,
            tail_order: TailOrder::new(header),
            next_leftover: 0,
            dir,
        }
    }

    /// Takes the next position group of the input.
    ///
    /// # Errors
    ///
    /// Returns an error if a group cannot be assigned, or a spill file written or read.
    pub(crate) fn add(&mut self, mut group: FilteredPositionGroup) -> io::Result<()> {
        let key = group.key;
        // A group whose templates were all filtered out (a pair under `--min-map-q`, a template
        // without a usable UMI) holds nothing: it goes on in its place, for its filter counts,
        // and changes no contig and no phase, whatever block its form put it in. Its form is
        // lost with its templates, so it could not be placed: a cross-first or carried group
        // taken for a pair across contigs without a form would end the pairs at the contig head.
        if group.templates.is_empty() {
            let id = self.next_id();
            return self.push(id, group, None);
        }
        // A molecule an earlier join carried to its far contig sits there, after the contig's
        // pairs: it is part of that contig, not a return to its lower one.
        let mut tcs = cross_tcs(&group);
        let carried =
            is_carried_group(tcs.as_deref()).then(|| self.tail_order.key(&group.templates[0]));
        self.enter_contig(if carried.is_some() { key.ref_id2 } else { key.ref_id1 })?;
        self.check_stamped_order(&group, carried)?;
        if let Some(carried) = carried {
            return self.add_carried(group, carried);
        }
        if group.templates.iter().any(is_lone_mate_keyed_first) {
            tcs = None;
            let (lone, rest): (Vec<Template>, Vec<Template>) = std::mem::take(&mut group.templates)
                .into_iter()
                .partition(is_lone_mate_keyed_first);
            group.templates = rest;
            for template in lone {
                self.defer_lone_mate(key, template)?;
            }
            // The molecules (and too-long count) of what is left are those of the group without
            // its lone mates, which are assigned again where they are written. A group left empty
            // holds nothing and changes no phase: stamped input has no group here.
            if group.templates.is_empty() {
                group.too_long_to_correct = 0;
                let id = self.next_id();
                return self.push(id, group, None);
            }
            self.processor.assign_molecules(&mut group, None)?;
        }
        if key.has_mate_position() {
            if key.ref_id2 == key.ref_id1 && self.phase != Phase::Tail {
                self.phase = Phase::Pairs;
                self.pairs_seen = true;
                self.resolve_through(key.ref_id1, key.pos1)?;
                self.stream_pos = self.stream_pos.max(key.pos1);
                let id = self.next_id();
                let release_after = self.block.offer_reach(id, &key, &group.templates)?;
                self.push(id, group, release_after)?;
            } else if matches!(self.phase, Phase::Head | Phase::Cross)
                && match tcs.as_deref() {
                    Some(tcs) => tcs.iter().flatten().any(TemplateCoordinateTag::is_cross_first),
                    None => group.templates.iter().any(is_cross_first_form),
                }
            {
                // A pair across contigs at the head of its lower contig, after the half-mapped
                // templates there and before its pairs on one contig: it does not end the head,
                // and joins nothing.
                self.phase = Phase::Cross;
                let id = self.next_id();
                self.set_aside(id, group)?;
            } else {
                // A pair with its mate on another contig, or a pair on one contig after such a
                // pair (input in another order): in template-coordinate order every pair on one
                // contig is behind it. `end_pairs` has resolved every held template with a
                // readable end; those without one take no candidate and stay held until the
                // contig ends. The molecules carried here that sort before it are written first
                // (none, in sort order: a pair across contigs without a form sorts before them).
                self.end_pairs()?;
                if let Some(first) = group.templates.first() {
                    let limit = self.tail_order.key(first);
                    self.write_set_aside(key.ref_id1, Some(limit))?;
                }
                let id = self.next_id();
                self.push(id, group, None)?;
            }
        } else if self.phase == Phase::Head && group.templates.iter().any(is_first_form) {
            // A head group. On a contig without pairs it may also hold the first tail templates
            // at its end (a fragment, a lone mate): those go on as a tail group of their own, so
            // the held templates resolve as any head template does.
            let (head, rest): (Vec<Template>, Vec<Template>) =
                std::mem::take(&mut group.templates).into_iter().partition(is_first_form);
            group.templates = head;
            self.hold_head(&mut group)?;
            let id = self.next_id();
            self.push(id, group, None)?;
            if !rest.is_empty() {
                let mut tail = FilteredPositionGroup {
                    key,
                    templates: rest,
                    filter_counts: fgumi_metrics::TemplateFilterCounts::new(),
                    input_record_count: 0,
                    too_long_to_correct: 0,
                    mi_base: None,
                };
                self.processor.assign_molecules(&mut tail, None)?;
                self.add_tail(tail)?;
            }
        } else {
            self.add_tail(group)?;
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
        if let (Some(name), Some(current)) = (&self.carried_seen, self.contig)
            && (0..current).contains(&contig)
        {
            return Err(misplaced_carried(name, BEFORE_LOWER));
        }
        self.end_contig()?;
        self.contig = Some(contig);
        // The molecules carried to the contigs the stream skipped (with no records of their own)
        // are written as it passes them; fully unmapped templates (keyed on no contig, or on -1
        // with `--allow-unmapped`) come after every contig.
        let unmapped = contig < 0 || contig == GroupKey::UNKNOWN_REF;
        let through = if unmapped { i32::MAX } else { contig - 1 };
        self.write_set_aside(through, None)
    }

    /// Takes a group keyed by one end that is not a head group: a fragment, a half-mapped template
    /// without the "first" `tc` (unstamped, a lone mate, or a leftover written by an earlier
    /// join), or a fully unmapped template. The template-coordinate sort puts it after every pair
    /// of its contig (its second slot is `i32::MAX`), but it does not end the head or the pairs:
    /// only a pair across contigs, a new contig or the end of the input does. It resolves the held
    /// templates whose end is at or before its own position, so the leftovers among them are
    /// written before it in the sort's order. The deferred lone mates at its end join it, and its
    /// molecules are assigned again with them, as on stamped input. If molecules are carried to
    /// the contig, it ends the pairs: they sort before it.
    fn add_tail(&mut self, mut group: FilteredPositionGroup) -> io::Result<()> {
        let (contig, pos) = (group.key.ref_id1, group.key.pos1);
        self.tail_seen = true;
        let through = pos.saturating_add(1);
        if self.set_aside.next_far_tid()?.is_some_and(|far| far <= contig) {
            // The molecules carried to this contig sort before it, so they are written first,
            // once every copy that may join them is resolved: this ends the pairs. Those carried
            // to later contigs (or kept from an earlier one) do not.
            self.end_pairs()?;
        } else if self.phase != Phase::Tail {
            self.resolve_through(contig, through)?;
            self.stream_pos = self.stream_pos.max(through);
        }
        let tail_key = self.tail_order.key(&group.templates[0]);
        let lone = self.write_leftovers(Some(tail_key))?;
        if !lone.is_empty() {
            group.templates.extend(lone);
            self.tail_order.sort(&mut group.templates);
            self.processor.assign_molecules(&mut group, None)?;
        }
        self.push_tail(group)
    }

    /// Takes a group of molecules an earlier join carried to this contig, their far one: it sorts
    /// after the contig's pairs and before its tail, among the molecules carried here, so it ends
    /// the pairs (every held template is resolved), and the leftovers, deferred lone mates and
    /// molecules carried here that sort before it are written first. It joins nothing more (its
    /// copies were joined to it by that join and are in the group) and is not set aside again.
    ///
    /// A molecule set aside now whose carried key equals this group's is written before it, at
    /// the same [`TailKey`]: the sort orders the two by the lanes after it (MI, then name), and
    /// both are written whole, so the output stays in sort order either way. Being separate
    /// groups, they stay separate molecules, as they were when the new one was set aside.
    fn add_carried(&mut self, group: FilteredPositionGroup, limit: TailKey) -> io::Result<()> {
        self.end_pairs()?;
        let lone = self.write_leftovers(Some(limit))?;
        debug_assert!(lone.is_empty(), "no lone mate shares a carried molecule's key");
        if self.carried_seen.is_none() {
            self.carried_seen = Some(group.templates[0].name().to_vec());
        }
        self.last_carried = Some(limit);
        let id = self.next_id();
        self.push(id, group, None)
    }

    /// Counts the late templates of a group of the tail and pushes it.
    fn push_tail(&mut self, mut group: FilteredPositionGroup) -> io::Result<()> {
        self.mark_late(&mut group)?;
        let id = self.next_id();
        self.push(id, group, None)
    }

    /// Ends the input: everything still held or pending may now be taken.
    ///
    /// # Errors
    ///
    /// Returns an error if a group cannot be assigned, or a spill file written or read.
    pub(crate) fn finish(&mut self) -> io::Result<()> {
        self.end_contig()?;
        self.contig = None;
        // The molecules carried to contigs after the last one with records.
        self.write_set_aside(i32::MAX, None)?;
        debug_assert!(
            self.set_aside.is_empty() || self.set_aside.next_far_tid()?.is_none(),
            "every group set aside is scheduled for output"
        );
        Ok(())
    }

    /// The counts so far.
    pub(crate) fn counts(&self) -> JoinCounts {
        self.block.counts()
    }

    /// The most copies joined to groups set aside that were kept at once.
    pub(crate) fn peak_set_aside_copies(&self) -> usize {
        self.set_aside.peak_copies()
    }

    /// What has been spilled so far.
    pub(crate) fn spilled(&self) -> SpillCounts {
        self.dir.counts()
    }

    /// [`Joiner::take_ready_unstamped`], with the groups written on their far contig stamped.
    #[cfg(test)]
    pub(crate) fn take_ready(&mut self, max: usize) -> io::Result<Vec<FilteredPositionGroup>> {
        let (mut ready, carried) = self.take_ready_unstamped(max)?;
        for CarriedStamp { group, own } in carried {
            stamp_carried(&mut ready[group], own)?;
        }
        Ok(ready)
    }

    /// Takes up to `max` groups from the front of the FIFO, in output order, as long as no held
    /// template can still join them, with the templates that joined each appended to it. The
    /// groups written on their far contig are left to be stamped with the "carried" form of `tc`
    /// ([`stamp_carried`]), as the stamps returned say, off the join's thread.
    ///
    /// The groups not written on their far contig stop at the readback allowance: a group is added
    /// to others only if it and the templates that join it fit, judged before those are read back,
    /// and no group is read back once the allowance is used. One larger than the allowance is
    /// returned alone, so the FIFO always advances.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn take_ready_unstamped(
        &mut self,
        max: usize,
    ) -> io::Result<(Vec<FilteredPositionGroup>, Vec<CarriedStamp>)> {
        let mut ready: Vec<FilteredPositionGroup> = Vec::new();
        let mut carried = Vec::new();
        let mut readback_bytes = 0usize;
        // The weight of the groups in `ready` that are not written on their far contig.
        let mut ordinary_bytes = 0usize;
        while ready.len() < max
            && (ready.is_empty() || !carried.is_empty() || ordinary_bytes < self.readback_budget)
            && self.has_ready()?
        {
            // An entry that stands for groups set aside gives them, a batch at a time.
            if let Some(&(through_tid, limit)) = self.carried_marks.get(&self.taken) {
                if self.joins.first_key()?.is_some_and(|(id, _)| id <= self.taken) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "an ordinary attachment targets a carried FIFO marker",
                    ));
                }
                // Ordinary FIFO ownership has its own allowance. Return it before allocating
                // carried output, so its payload and growing output slots cannot consume or hide
                // this call's carried allowance.
                if !ready.is_empty() && carried.is_empty() {
                    break;
                }
                let Some((count, oversized)) = self.admit_carried(
                    through_tid,
                    limit,
                    max - ready.len(),
                    ready.len(),
                    &mut readback_bytes,
                )?
                else {
                    self.carried_marks.remove(&self.taken);
                    self.fifo.pop_front()?.expect("a ready group");
                    self.taken += 1;
                    continue;
                };
                if count == 0 {
                    break;
                }
                #[cfg(test)]
                {
                    self.readback_admissions += count;
                }
                let taken = self.set_aside.drain(through_tid, limit, count)?;
                Self::append_carried(
                    taken,
                    &mut ready,
                    &mut carried,
                    #[cfg(test)]
                    self,
                );
                if oversized {
                    break;
                }
                continue;
            }
            if !carried.is_empty() {
                break;
            }
            let weight =
                ordinary_bytes.saturating_add(self.fifo.front_weight()?.expect("a ready group"));
            if !ready.is_empty() && !self.front_fits(weight)? {
                break;
            }
            ordinary_bytes = weight;
            let Pending { id, mut group, .. } = self.fifo.pop_front()?.expect("a ready group");
            debug_assert_eq!(id, self.taken, "groups leave the FIFO in order");
            self.taken += 1;
            ordinary_bytes = ordinary_bytes.saturating_add(self.append_joined(id, &mut group)?);
            ready.push(group);
        }
        Ok((ready, carried))
    }

    /// Appends to `group`, taken from the FIFO with the ordinal `id`, the templates that joined it,
    /// read back in batches within the readback allowance. Returns their weight.
    fn append_joined(&mut self, id: u64, group: &mut FilteredPositionGroup) -> io::Result<usize> {
        let mut bytes = 0usize;
        loop {
            let mut batch = TemplateBatch::new(self.readback_budget);
            self.joins.try_visit_prefix(JOIN_CHUNK, |&(pending, _), join| {
                if pending > id {
                    return Ok(false);
                }
                if pending != id {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "an ordinary attachment targets an already emitted FIFO group",
                    ));
                }
                let admitted = batch.admit::<(JoinKey, Join)>(&join.template)?;
                Ok(admitted && batch.bound <= batch.allowance)
            })?;
            let joins = self.joins.pop_while(|&(pending, _)| pending <= id, batch.count)?;
            #[cfg(test)]
            {
                let bytes = joins.capacity() * size_of::<(JoinKey, Join)>();
                assert!(bytes <= JOIN_CHUNK * size_of::<(JoinKey, Join)>());
                self.peak_join_chunk_bytes = self.peak_join_chunk_bytes.max(bytes);
            }
            if joins.is_empty() {
                break;
            }
            let mut decoded =
                self.take_templates(joins, &batch, |(_, join)| (join.molecule, join.template));
            while let Some((molecule, mut template)) = decoded.take_next()? {
                template.mi = molecule;
                set_joined_tc(&mut template, &pair_tc(&group.key))?;
                #[cfg(test)]
                self.observe_templates(&decoded, Some(&template));
                bytes = bytes.saturating_add(template.weight());
                group.templates.push(template);
            }
        }
        Ok(bytes)
    }

    /// Whether the readback allowance holds `weight` bytes, those of the groups taken and of the
    /// group at the front of the FIFO, with the templates that join that group, whose size is
    /// bounded without reading them back.
    fn front_fits(&mut self, weight: usize) -> io::Result<bool> {
        let (id, allowance) = (self.taken, self.readback_budget);
        let mut bytes = weight;
        if bytes <= allowance {
            self.joins.try_visit_prefix(usize::MAX, |&(pending, _), join| {
                if pending > id {
                    return Ok(false);
                }
                bytes = bytes.saturating_add(join.template.owned_bound());
                Ok(bytes <= allowance)
            })?;
        }
        Ok(bytes <= allowance)
    }

    /// Decodes only an admitted batch using the record store's shared coalescer. Batch-row
    /// backing is dropped before `take_all`; routing metadata and returned slots remain until used.
    /// R is reusable here: placement/leftover construction happens only on input, and ordinary
    /// output is returned before carried output (and vice versa). No carried decoded batch or
    /// conversion container is alive on any of these call paths. Complete output groups belong
    /// to their existing caller/FIFO ownership, not to this temporary batch allowance.
    fn take_templates<M, D, F>(
        &mut self,
        rows: Vec<M>,
        batch: &TemplateBatch,
        mut split: F,
    ) -> TemplateReadback<D>
    where
        F: FnMut(M) -> (D, Parked<Template>),
    {
        debug_assert_eq!(rows.len(), batch.count);
        let mut metadata = Vec::new();
        let mut parked = Vec::new();
        #[cfg(test)]
        let source = rows.capacity() * size_of::<M>();
        for row in rows {
            let (destination, template) = split(row);
            metadata.push(destination);
            parked.push(template);
        }
        #[cfg(test)]
        {
            assert!(size_of::<D>() <= size_of::<M>());
            let owned = source
                + metadata.capacity() * size_of::<D>()
                + parked.capacity() * size_of::<Parked<Template>>()
                + parked
                    .iter()
                    .filter_map(|p| match p {
                        Parked::Mem(t, _) => Some(t.weight()),
                        Parked::Disk(_) => None,
                    })
                    .sum::<usize>();
            assert!(owned <= batch.bound, "metadata staging {owned} > {}", batch.bound);
            self.peak_template_batch_owned = self.peak_template_batch_owned.max(owned);
            self.peak_template_batch_count = self.peak_template_batch_count.max(batch.count);
        }
        let (templates, error) = self.block.records().take_prefix(parked).into_parts();
        #[cfg(test)]
        let backing =
            metadata.capacity() * size_of::<D>() + templates.capacity() * size_of::<Template>();
        #[cfg(test)]
        {
            let owned = self.block.records().take_peak_owned + metadata.capacity() * size_of::<D>();
            assert!(owned <= batch.bound, "decode staging {owned} > {}", batch.bound);
            self.peak_template_batch_owned = self.peak_template_batch_owned.max(owned);
        }
        let decoded = TemplateReadback {
            metadata: metadata.into_iter(),
            templates: templates.into_iter(),
            error,
            #[cfg(test)]
            backing,
            #[cfg(test)]
            bound: batch.bound,
        };
        #[cfg(test)]
        self.observe_templates(&decoded, None);
        decoded
    }

    /// Selects a complete prefix before any physical consumption or record decoding. The same
    /// per-group reservations cover shared batch staging, including the returned outer vectors.
    fn admit_carried(
        &mut self,
        through_tid: i32,
        limit: Option<TailKey>,
        max: usize,
        ready: usize,
        bytes: &mut usize,
    ) -> io::Result<Option<(usize, bool)>> {
        let mut count = 0;
        let mut oversized = false;
        let budget = self.readback_budget;
        let eligible = self.set_aside.visit_readback_prefix(through_tid, limit, max, |bound| {
            let groups = ready.saturating_add(count).saturating_add(1);
            let containers = decoded_vec_bytes::<FilteredPositionGroup>(groups)
                .saturating_add(decoded_vec_bytes::<CarriedStamp>(groups));
            let next = bytes.saturating_add(bound);
            let total = next.saturating_add(containers);
            if total == usize::MAX {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "carried readback ownership bound overflow",
                ));
            }
            if groups > 1 && total > budget {
                return Ok(false);
            }
            count += 1;
            *bytes = next;
            oversized = total > budget;
            Ok(!oversized)
        })?;
        Ok(eligible.then_some((count, oversized)))
    }

    /// Converts exactly the admitted payload batch. Unconverted groups and the batch backing
    /// remain owned until their turn; moved record heaps are never duplicated.
    fn append_carried(
        taken: Vec<SetAsideGroup>,
        ready: &mut Vec<FilteredPositionGroup>,
        carried: &mut Vec<CarriedStamp>,
        #[cfg(test)] observer: &mut Self,
    ) {
        #[cfg(test)]
        observer.observe_readback(
            ready,
            ready.capacity(),
            carried.capacity(),
            observer.set_aside.readback_peak_owned,
        );
        #[cfg(test)]
        let backing = taken.capacity() * size_of::<SetAsideGroup>();
        #[cfg(test)]
        let mut remaining = tests::remaining_carried_heap(&taken);
        for next in taken {
            #[cfg(test)]
            let staging = {
                remaining -= tests::remaining_carried_heap(std::slice::from_ref(&next));
                backing + remaining
            };
            let (group, own) = Self::carried_group(
                next,
                #[cfg(test)]
                |t, cap, c, ccap| {
                    let owned = observer.observe_readback(
                        ready,
                        ready.capacity(),
                        carried.capacity(),
                        staging + tests::carried_heap(t, cap, c, ccap),
                    );
                    observer.peak_merge_owned = observer.peak_merge_owned.max(owned);
                },
            );
            carried.push(CarriedStamp { group: ready.len(), own });
            ready.push(group);
            #[cfg(test)]
            observer.observe_readback(ready, ready.capacity(), carried.capacity(), staging);
        }
    }

    /// Whether the group at the front of the FIFO may be taken: the pairs of its contig ended,
    /// or no held template can join it, or the stream has passed every end it was matched at.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn has_ready(&mut self) -> io::Result<bool> {
        let (released_before, stream_pos) = (self.released_before, self.stream_pos);
        Ok(self.fifo.front()?.is_some_and(|front| {
            front.id < released_before || front.release_after.is_none_or(|reach| reach < stream_pos)
        }))
    }

    /// Fails at the first template of `group` that stamped input has out of place: a half-mapped
    /// template with the "first" `tc` after a full pair of its contig (a pair across contigs in the
    /// "cross-first" form included), or a pair across contigs in the "cross-first" form after a
    /// pair on one contig, after a pair across contigs not in that form, or after a group keyed by
    /// one end of its contig; a group in the "carried" form out of place on its far contig
    /// ([`misplaced_carried`]). `carried` is the [`TailKey`] of `group` if it is in the "carried"
    /// form ([`is_carried_group`]).
    fn check_stamped_order(
        &self,
        group: &FilteredPositionGroup,
        carried: Option<TailKey>,
    ) -> io::Result<()> {
        // Molecules carried to the contig by an earlier join come after its pairs and before its
        // tail, in the order of their keys; every pair of the contig (on one contig, cross-first,
        // or across contigs without a form) and every half-mapped template with the "first" `tc`
        // comes before them.
        if let Some(carried) = carried {
            let name = group.templates[0].name();
            if self.tail_seen {
                return Err(misplaced_carried(name, AFTER_FAR_TAIL));
            }
            if self.last_carried.is_some_and(|last| carried < last) {
                return Err(misplaced_carried(name, AFTER_LATER_CARRIED));
            }
        } else if let Some(name) = &self.carried_seen
            && (group.key.has_mate_position() || group.templates.iter().any(is_first_form))
        {
            return Err(misplaced_carried(name, BEFORE_PAIRS));
        }
        // Past the head, the pairs passed are pairs on one contig, or only pairs across contigs.
        let after_pairs = if self.pairs_seen { AFTER_PAIRS } else { AFTER_CROSS };
        if self.phase != Phase::Head
            && let Some(template) = group
                .templates
                .iter()
                .find(|t| is_half_mapped(t) && mapped_tc(t).is_some_and(|tc| tc.is_first()))
        {
            return Err(misplaced("half-mapped template", template, after_pairs));
        }
        // A group keyed by one end ends the pairs when molecules are carried to the contig: past
        // it, a pair across contigs comes after it.
        let after = match self.phase {
            Phase::Pairs => Some(after_pairs),
            Phase::Tail => Some(if self.tail_seen { AFTER_TAIL } else { after_pairs }),
            Phase::Head | Phase::Cross => self.tail_seen.then_some(AFTER_TAIL),
        };
        if let Some(after) = after
            && group.key.has_mate_position()
            && group.key.ref_id2 != group.key.ref_id1
            && let Some(template) = group.templates.iter().find(|t| is_cross_first_form(t))
        {
            return Err(misplaced("pair across contigs", template, after));
        }
        Ok(())
    }

    fn next_id(&mut self) -> u64 {
        let id = self.next_id;
        self.next_id += 1;
        id
    }

    /// Holds every template of a head group, which is left empty.
    fn hold_head(&mut self, group: &mut FilteredPositionGroup) -> io::Result<()> {
        debug_assert_eq!(self.phase, Phase::Head, "only head templates are held");
        let contig = group.key.ref_id1;
        for template in std::mem::take(&mut group.templates) {
            self.block.hold(contig, template, &group.key)?;
        }
        // The held templates that join nothing are counted when they are assigned among the
        // leftovers; one that joins a molecule is matched to it within the edits whatever its
        // UMI's length, so it is not too long to correct.
        group.too_long_to_correct = 0;
        Ok(())
    }

    /// Counts the half-mapped templates of a group of the tail late, leaving them in place; one
    /// whose primary records have a `tc` fgumi does not read (as `fgumi clip` can leave) loses it
    /// ([`set_unstamped_tc`]), and one without stays without (an unstamped template's secondary
    /// and supplementary records, which `fgumi zipper` stamps with the one-primary form, give it
    /// none; `group` drops them before the join in any case). Either way it is written as
    /// unstamped input is, so running `group` again on the output takes it as unstamped again,
    /// with the fragments at its end, as this run did: the one-primary form on its primaries
    /// would read as resolved by an earlier join, passed through apart from them. One that already
    /// has the one-primary form (resolved by an earlier join) is passed through uncounted. Their
    /// molecules are those assigned in their group.
    fn mark_late(&mut self, group: &mut FilteredPositionGroup) -> io::Result<()> {
        let key = group.key;
        for template in &mut group.templates {
            if !is_resolved_by_earlier_join(template) && is_half_mapped(template) {
                self.block.count_late(is_lone_mate(template));
                if template.primary_reads().any(has_tc) {
                    set_unstamped_tc(template, &key)?;
                }
            }
        }
        Ok(())
    }

    /// Resolves every held template whose end is before `(contig, pos)`, a chunk at a time, once
    /// the far ends of the groups set aside before that position have been offered to them.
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

    /// Offers the far ends on `contig` of the groups set aside, at positions before `pos` not yet
    /// offered, to the held templates there: a group whose far end the stream is about to pass
    /// competes with the groups of pairs on one contig at that end. Stops at the first far-end
    /// read or candidate-offer error, without continuing to later groups.
    fn offer_far_ends(&mut self, contig: i32, pos: i32) -> io::Result<()> {
        if pos <= self.far_offered_through {
            return Ok(());
        }
        let lo = self.far_offered_through;
        self.far_offered_through = pos;
        if self.block.is_empty() {
            return Ok(());
        }
        let block = &mut self.block;
        self.set_aside.far_ends_on(contig, lo, pos - 1, |id, key, ends| {
            block.offer_far_end(id, key, ends).map(|_| ())
        })
    }

    /// Ends the pairs of the current contig on one contig: resolves every held template that
    /// can be, and lets every pending group go.
    fn end_pairs(&mut self) -> io::Result<()> {
        if self.phase == Phase::Tail {
            return Ok(());
        }
        if let Some(contig) = self.contig {
            self.resolve_through(contig, i32::MAX)?;
        }
        self.phase = Phase::Tail;
        self.released_before = self.next_id;
        Ok(())
    }

    /// Sets aside `group`, of id `id`, a group of pairs across contigs at the head of its lower
    /// contig: its global molecule ids are reserved now, as for any group read, its lower end is
    /// offered to the held templates now, with the groups of pairs on one contig there, and its
    /// records are kept until it is written on its far contig. Only its filter counts go on in its
    /// place, as an empty group, so the counts are those of the input.
    fn set_aside(&mut self, id: u64, group: FilteredPositionGroup) -> io::Result<()> {
        let FilteredPositionGroup {
            key,
            templates,
            filter_counts,
            input_record_count,
            too_long_to_correct,
            ..
        } = group;
        let aside_id = self.set_aside.new_id();
        self.block.offer_lower_end(aside_id, &key, &templates)?;
        let carried = self.tail_order.carried_key(&templates[0], &pair_tc(&key))?;
        let aside = Self::tail_group(key, templates);
        let mut aside = FilteredPositionGroup { key, too_long_to_correct, ..aside };
        self.reserve_molecule_ids(&mut aside)?;
        self.set_aside.insert(aside_id, aside, carried)?;
        let placeholder = FilteredPositionGroup {
            key,
            templates: Vec::new(),
            filter_counts,
            input_record_count,
            too_long_to_correct: 0,
            mi_base: None,
        };
        self.push(id, placeholder, None)
    }

    /// The last contig whose molecules carried there may be written: the current one once its
    /// pairs ended (every copy that may join them is resolved), else the one before it.
    fn carried_through(&self) -> i32 {
        match self.contig {
            Some(contig) if self.phase == Phase::Tail => contig,
            Some(contig) if contig < 0 => i32::MAX,
            Some(contig) => contig.saturating_sub(1),
            None => i32::MAX,
        }
    }

    /// Writes the groups set aside whose far end is on a contig at most `through_tid` and whose key
    /// in the "carried" form sorts at or before `limit` (all with `None`), in that order: each
    /// record with the "carried" form of `tc`, and the copies joined to it with the "joined" marker
    /// too. They go in the FIFO's order as one entry that stands for them, and are read from the
    /// store only once it leaves the FIFO ([`Joiner::take_ready_unstamped`]), so they never wait in
    /// the FIFO, nor spill there. That entry takes the same groups as reading them now would: every
    /// copy that may join them was resolved before the contig's pairs ended, and a group set aside
    /// later has its far end on a later contig.
    fn write_set_aside(&mut self, through_tid: i32, limit: Option<TailKey>) -> io::Result<()> {
        debug_assert!(
            self.contig.is_none_or(|contig| {
                through_tid < contig || contig < 0 || self.phase == Phase::Tail
            }),
            "molecules carried to a contig are written once its pairs ended"
        );
        if !self.set_aside.schedule_through(through_tid, limit)? {
            return Ok(());
        }
        // An entry that is the newest in the FIFO takes these too, when they come after its own.
        if let Some(last) = self.last_carried_mark
            && last + 1 == self.next_id
            && let Some(mark) = self.carried_marks.get_mut(&last)
            && mark.0 <= through_tid
            && limit.is_none_or(|limit| mark.1.is_some_and(|first| first <= limit))
        {
            *mark = (through_tid, limit);
            return Ok(());
        }
        let id = self.next_id();
        self.carried_marks.insert(id, (through_tid, limit));
        self.last_carried_mark = Some(id);
        let mark = Self::tail_group(GroupKey::default(), Vec::new());
        self.push(id, mark, None)
    }

    /// A group taken back from the store, as it is written on its far contig, with the copies
    /// joined to it after its own templates, and the number of its own: its records still take
    /// the "carried" form of `tc` ([`stamp_carried`]).
    fn carried_group(
        taken: SetAsideGroup,
        #[cfg(test)] mut observe: impl FnMut(&[Template], usize, &[Template], usize),
    ) -> (FilteredPositionGroup, usize) {
        let SetAsideGroup { key, mut templates, too_long_to_correct, mi_base, copies, .. } = taken;
        let own = templates.len();
        #[cfg(test)]
        observe(&templates, templates.capacity(), &copies, copies.capacity());
        templates.reserve(copies.len());
        #[cfg(test)]
        let copy_capacity = copies.capacity();
        let copies = copies.into_iter();
        #[cfg(test)]
        observe(&templates, templates.capacity(), copies.as_slice(), copy_capacity);
        templates.extend(copies);
        #[cfg(test)]
        observe(&templates, templates.capacity(), &[], 0);
        let group = FilteredPositionGroup {
            key,
            templates,
            filter_counts: fgumi_metrics::TemplateFilterCounts::new(),
            input_record_count: 0,
            too_long_to_correct,
            mi_base,
        };
        (group, own)
    }

    /// Reserves the global molecule ids of `group` (as many as its largest local id plus one)
    /// unless they are reserved already: a group's ids are reserved when the join reads it (or
    /// makes it), in that order, not when it is written.
    fn reserve_molecule_ids(&mut self, group: &mut FilteredPositionGroup) -> io::Result<()> {
        if group.mi_base.is_some() {
            return Ok(());
        }
        let count = group.templates.iter().filter_map(|t| t.mi.id()).max().map_or(0, |id| id + 1);
        group.mi_base = Some(self.next_mi);
        self.next_mi = self.next_mi.checked_add(count).ok_or_else(|| {
            io::Error::other("MoleculeId offset overflow: cumulative MI counter exceeded u64::MAX")
        })?;
        Ok(())
    }

    /// Ends the current contig: resolves everything held, then writes the leftovers and the
    /// molecules carried to it.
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
        let lone = self.write_leftovers(None)?;
        debug_assert!(lone.is_empty(), "every lone mate is written at the end of its contig");
        self.released_before = self.next_id;
        self.phase = Phase::Head;
        self.stream_pos = i32::MIN;
        self.tail_seen = false;
        self.pairs_seen = false;
        self.carried_seen = None;
        self.last_carried = None;
        self.far_offered_through = i32::MIN;
        #[cfg(debug_assertions)]
        if let Some(contig) = self.contig {
            let next = self.set_aside.next_far_tid()?;
            debug_assert!(
                next.is_none_or(|far| far > contig),
                "every molecule carried to the contig is written at its end"
            );
        }
        Ok(())
    }

    /// Records each resolved template's join into its pending group, or adds it to the
    /// leftovers.
    fn place(&mut self, resolved: Vec<Resolved>) -> io::Result<()> {
        let mut resolved = resolved.into_iter().peekable();
        while let Some(next) = resolved.peek() {
            if let Some((id, molecule)) = next.joined.filter(|&(id, _)| !is_set_aside_id(id)) {
                let Resolved { template, .. } = resolved.next().expect("peeked above");
                if id < self.taken || id >= self.next_id || self.carried_marks.contains_key(&id) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "an ordinary attachment must target a pending FIFO group",
                    ));
                }
                let sequence = self.next_join;
                self.next_join = sequence.checked_add(1).ok_or_else(|| {
                    io::Error::other("ordinary attachment sequence exceeds u64::MAX")
                })?;
                let records = self.block.records();
                self.joins.insert((id, sequence), Join { template, molecule }, |join| {
                    records.harden(&mut join.template)
                })?;
            } else {
                let mut batch = TemplateBatch::new(self.readback_budget);
                let mut rows = Vec::new();
                while let Some(next) = resolved.peek() {
                    // Ordinary routing is a barrier: retain its sequence/error order without
                    // decoding payload which will only be needed when its FIFO group leaves.
                    if next.joined.is_some_and(|(id, _)| !is_set_aside_id(id))
                        || !batch.admit::<Resolved>(&next.template)?
                    {
                        break;
                    }
                    rows.push(resolved.next().expect("peeked above"));
                }
                let mut decoded =
                    self.take_templates(rows, &batch, |r| ((r.key, r.joined), r.template));
                while let Some(((key, joined), mut template)) = decoded.take_next()? {
                    if let Some((id, molecule)) = joined {
                        debug_assert!(
                            !self.set_aside.was_taken_back(id)?,
                            "a copy joins a group set aside only while it is kept"
                        );
                        template.mi = molecule;
                        #[cfg(test)]
                        self.observe_templates(&decoded, Some(&template));
                        self.set_aside.attach(id, template)?;
                    } else {
                        // The held first-form (or absent) tc becomes the one-primary form.
                        set_one_primary_tc(&mut template, &key)?;
                        #[cfg(test)]
                        self.observe_templates(&decoded, Some(&template));
                        self.insert_leftover(key, template, false)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Defers a lone mate keyed "first" ([`is_lone_mate_keyed_first`], which the caller's partition
    /// guarantees) to the tail group at its end, where it would sort without the stamp, written as
    /// both joins write one ([`HeldBlock::settle_lone_mate`]). Settled before its tail key is
    /// computed; the one-primary form also keeps it from being counted a second time when the
    /// tail is emitted.
    fn defer_lone_mate(&mut self, key: GroupKey, mut template: Template) -> io::Result<()> {
        self.block.settle_lone_mate(&key, &mut template)?;
        self.insert_leftover(key, template, true)
    }

    fn insert_leftover(&mut self, key: GroupKey, template: Template, lone: bool) -> io::Result<()> {
        let seq = self.next_leftover;
        self.next_leftover += 1;
        let tail_key = self.tail_order.key(&template);
        let template = self.block.park(template)?;
        let records = self.block.records();
        self.leftovers.insert((tail_key, seq), Leftover { key, template, lone }, |leftover| {
            records.harden(&mut leftover.template)
        })
    }

    /// Writes the leftovers that sort at or before `limit` (all with `None`), grouped by
    /// [`TailKey`] (end, library and cell), with their molecules assigned among themselves. The
    /// deferred lone mates at an end before `limit` are written after them, in a tail group of
    /// their own; those at `limit` are returned, for the tail group there.
    fn write_leftovers(&mut self, limit: Option<TailKey>) -> io::Result<Vec<Template>> {
        while let Some((first, _)) = self.leftovers.first_key()? {
            if limit.is_some_and(|limit| first > limit) {
                break;
            }
            self.write_set_aside(self.carried_through(), Some(first))?;
            let (mut held, mut lone) = (Vec::new(), Vec::new());
            let (mut held_key, mut lone_key) = (None, None);
            loop {
                let mut batch = TemplateBatch::new(self.readback_budget);
                self.leftovers.try_visit_prefix(JOIN_CHUNK, |&(tail_key, _), leftover| {
                    if tail_key != first {
                        return Ok(false);
                    }
                    let admitted = batch.admit::<((TailKey, u64), Leftover)>(&leftover.template)?;
                    Ok(admitted && batch.bound <= batch.allowance)
                })?;
                if batch.count == 0 {
                    break;
                }
                let these =
                    self.leftovers.pop_while(|&(tail_key, _)| tail_key == first, batch.count)?;
                let mut decoded = self.take_templates(these, &batch, |(_, leftover)| {
                    ((leftover.key, leftover.lone), leftover.template)
                });
                while let Some(((key, is_lone), template)) = decoded.take_next()? {
                    #[cfg(test)]
                    self.observe_templates(&decoded, Some(&template));
                    if is_lone {
                        lone_key.get_or_insert(key);
                        lone.push(template);
                    } else {
                        held_key.get_or_insert(key);
                        held.push(template);
                    }
                }
            }
            if let Some(key) = held_key {
                let mut group = Self::tail_group(key, held);
                self.processor.assign_molecules(&mut group, None)?;
                let id = self.next_id();
                self.push(id, group, None)?;
            }
            if let Some(key) = lone_key {
                if Some(first) == limit {
                    return Ok(lone);
                }
                self.tail_order.sort(&mut lone);
                let mut group = Self::tail_group(key, lone);
                self.processor.assign_molecules(&mut group, None)?;
                self.push_tail(group)?;
            }
        }
        self.write_set_aside(self.carried_through(), limit)?;
        Ok(Vec::new())
    }

    /// A group of the tail written by the join, keyed by `key` without its name.
    fn tail_group(key: GroupKey, templates: Vec<Template>) -> FilteredPositionGroup {
        FilteredPositionGroup {
            key: GroupKey { name_hash: 0, ..key },
            templates,
            filter_counts: fgumi_metrics::TemplateFilterCounts::new(),
            input_record_count: 0,
            too_long_to_correct: 0,
            mi_base: None,
        }
    }

    /// Queues `group` in the FIFO, reserving its global molecule ids if they were not.
    fn push(
        &mut self,
        id: u64,
        mut group: FilteredPositionGroup,
        release_after: Option<i32>,
    ) -> io::Result<()> {
        self.reserve_molecule_ids(&mut group)?;
        self.fifo.push_back(Pending { id, group, release_after })
    }
}

/// The `JoinHalfMapped` step: `Serial`, `ByItemOrdinal`. Feeds each input batch's groups to a
/// [`Joiner`] and emits the joined groups in batches of contiguous ordinals of its own.
pub(crate) struct JoinHalfMapped {
    joiner: Joiner,
    counts: Arc<parking_lot::Mutex<JoinCounts>>,
    next_ordinal: u64,
    held: HeldSlot<Unpushed<BatchedPendingPositionGroups>>,
    input_done: bool,
    output_byte_limit: u64,
}

impl JoinHalfMapped {
    /// A step that joins, assigning leftovers with `processor`, within `budget` bytes of memory
    /// (spilling under `dir` past it), orders leftovers as the sort orders records of `header`, and
    /// leaves its counts in `counts` when its input drains.
    pub(crate) fn new(
        processor: Arc<GroupProcessor>,
        budget: usize,
        header: &Header,
        dir: SpillDir,
        counts: Arc<parking_lot::Mutex<JoinCounts>>,
        output_byte_limit: u64,
    ) -> Self {
        Self {
            joiner: Joiner::new(processor, budget, header, dir),
            counts,
            next_ordinal: 0,
            held: HeldSlot::new(),
            input_done: false,
            output_byte_limit,
        }
    }

    /// Emits one batch of joined groups; a bounced push waits in `held`.
    fn emit_batch(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let serial = self.next_ordinal;
        self.next_ordinal += 1;
        let (groups, carried) = self.joiner.take_ready_unstamped(DEFAULT_TARGET_BATCH_COUNT)?;
        let out = BatchedPendingPositionGroups { batch_serial: serial, groups, carried };
        if let Err(unpushed) = ctx.outputs.push(out) {
            self.held.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }
}

/// Input batches [`JoinHalfMapped`] takes in one dispatch. Taking several per dispatch saves
/// the scheduling round trip on the step that every group passes through in order.
const MAX_BATCHES_PER_CALL: usize = 8;

impl Step for JoinHalfMapped {
    type Input = BatchedPendingPositionGroups;
    type Outputs = OrderedBytesSingle<BatchedPendingPositionGroups>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "JoinHalfMapped",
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

impl JoinHalfMapped {
    /// One dispatch of [`Step::try_run`].
    fn run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        // 1. A bounced batch goes first; until it lands, take no input (back-pressure).
        if let Some(unpushed) = self.held.take()
            && let Err(again) = ctx.outputs.retry(unpushed)
        {
            self.held.put(again);
            return Ok(StepOutcome::Contention);
        }
        // 2. Emit what is ready before taking more input, so ready groups do not pile up.
        if self.joiner.has_ready()? {
            return self.emit_batch(ctx);
        }
        // 3. Input batches, emitting what becomes ready, up to a few per call.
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
        // 4. Input drained: let everything still held or pending go, then finish.
        if ctx.input.is_drained() {
            if !self.input_done {
                self.input_done = true;
                self.joiner.finish()?;
                *self.counts.lock() = self.joiner.counts();
                self.joiner.spilled().log();
                let peak = self.joiner.peak_set_aside_copies();
                if peak > 0 {
                    log::debug!(
                        "Half-mapped join: at most {peak} copies joined to pairs across contigs \
                         were kept at once (a few words each, outside --max-memory)"
                    );
                }
            }
            if self.joiner.has_ready()? {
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
    use crate::assigner::Strategy;
    use crate::grouper::ProcessedPositionGroup;
    use crate::half_mapped::output::{set_cross_first_tc, set_tc};
    use crate::half_mapped::tests::{
        cross_pair_template, half_template, half_template_on, pair_template_at, read, read_on,
    };
    use crate::half_mapped::{EndReader, HalfMappedMode};
    use crate::per_thread_accumulator::PerThreadAccumulator;
    use crate::template::MoleculeId;
    use crate::template_filter::TemplateFilterConfig;
    use fgumi_raw_bam::SamTag;
    use fgumi_umi::IndexThreshold;
    use rstest::rstest;

    fn processor() -> Arc<GroupProcessor> {
        let raw_tag = *SamTag::RX;
        Arc::new(GroupProcessor {
            strategy: Strategy::Identity,
            effective_edits: 0,
            index_threshold: IndexThreshold::Never,
            raw_tag,
            no_umi: false,
            assigner_pool: fgumi_umi::AssignerPool::new(1),
            assign_census: false,
            filter_config: TemplateFilterConfig {
                umi_tag: raw_tag,
                min_mapq: 0,
                include_non_pf: true,
                min_umi_length: None,
                no_umi: false,
                allow_unmapped: false,
            },
            accumulators: PerThreadAccumulator::new(1),
            consensus_metrics: None,
            header: None,
            library_index: None,
            realign_contigs: None,
            half_mapped: HalfMappedMode::Join,
            end_reader: EndReader::new(raw_tag, false, false, true, None),
        })
    }

    /// The half-mapped template `h`, R2 mapped reverse with its 5' end at 710, stamped with the
    /// "first" `tc`, and the key of its head group.
    fn head() -> (GroupKey, Template) {
        let mut template = half_template("h", Some("AAAA"), 700, true, true);
        set_tc(&mut template, &TemplateCoordinateTag::one_primary_first((0, 710, true))).unwrap();
        (GroupKey::single(0, 710, 1, 0, 0, 0), template)
    }

    /// The group of `n` pairs named `{name}{i}` with R1 forward at `lower`, R2 reverse ending at
    /// `upper`, the UMI `umi` and molecule 0.
    fn pairs(name: &str, n: usize, umi: &str, lower: i32, upper: i32) -> FilteredPositionGroup {
        let templates = (0..n)
            .map(|i| {
                pair_template_at(&format!("{name}{i}"), umi, MoleculeId::Single(0), lower, upper)
            })
            .collect();
        group(GroupKey::paired(0, lower, 0, 0, upper, 1, 0, 0, 0), templates)
    }

    fn group(key: GroupKey, templates: Vec<Template>) -> FilteredPositionGroup {
        FilteredPositionGroup {
            key,
            templates,
            filter_counts: fgumi_metrics::TemplateFilterCounts::new(),
            input_record_count: 0,
            too_long_to_correct: 0,
            mi_base: None,
        }
    }

    /// Takes up to `max` ready groups and finishes them, as the step after the join does.
    fn take_finished(joiner: &mut Joiner, max: usize) -> Vec<ProcessedPositionGroup> {
        let processor = processor();
        let mut finished = Vec::new();
        while finished.len() < max {
            let groups = joiner.take_ready(max - finished.len()).unwrap();
            if groups.is_empty() {
                break;
            }
            finished.extend(groups.into_iter().map(|group| processor.finish(group).unwrap()));
        }
        finished
    }

    fn names(joiner: &mut Joiner) -> Vec<String> {
        take_finished(joiner, usize::MAX)
            .iter()
            .flat_map(|g| g.templates.iter())
            .map(|t| String::from_utf8_lossy(t.name()).into_owned())
            .collect()
    }

    fn joiner(budget: usize) -> Joiner {
        Joiner::new(processor(), budget, &Header::default(), SpillDir::new(Vec::new()))
    }

    impl Joiner {
        pub(super) fn observe_templates<M>(
            &mut self,
            decoded: &TemplateReadback<M>,
            current: Option<&Template>,
        ) {
            let owned = decoded.backing
                + RECORD_READ_ERROR_BYTES
                + decoded
                    .templates
                    .as_slice()
                    .iter()
                    .map(|t| t.weight() - size_of::<Template>())
                    .sum::<usize>()
                + current.map_or(0, Template::weight);
            assert!(owned <= decoded.bound, "conversion staging {owned} > {}", decoded.bound);
            self.peak_template_batch_owned = self.peak_template_batch_owned.max(owned);
        }

        pub(super) fn observe_readback(
            &mut self,
            ready: &[FilteredPositionGroup],
            ready_capacity: usize,
            carried_capacity: usize,
            extra: usize,
        ) -> usize {
            let heaps = ready
                .iter()
                .map(|g| {
                    g.templates.capacity() * size_of::<Template>()
                        + g.templates
                            .iter()
                            .map(|t| {
                                t.records.capacity() * size_of::<RawRecord>()
                                    + t.records.iter().map(RawRecord::capacity).sum::<usize>()
                            })
                            .sum::<usize>()
                })
                .sum::<usize>();
            let owned = heaps
                + ready_capacity * size_of::<FilteredPositionGroup>()
                + carried_capacity * size_of::<CarriedStamp>()
                + extra;
            self.peak_readback_owned = self.peak_readback_owned.max(owned);
            owned
        }
    }

    #[rstest]
    #[case::one_span(false, false, false)]
    #[case::one_span_short_first(false, false, true)]
    #[case::files_forward(true, false, false)]
    #[case::files_reversed(true, true, false)]
    #[case::files_forward_short_first(true, false, true)]
    #[case::files_reversed_short_first(true, true, true)]
    fn competing_payload_errors_follow_request_order(
        #[case] separate_files: bool,
        #[case] reverse_files: bool,
        #[case] short_first: bool,
        #[values(0, 1, 2, 3)] path: u8,
        #[values(0, usize::MAX)] allowance: usize,
    ) {
        let mut joiner = joiner(usize::MAX);
        joiner.readback_budget = allowance;
        joiner.block = HeldBlock::new(processor().end_reader, 0, &joiner.dir, usize::MAX, 0);
        joiner.block.records().use_production_read_layout();
        if separate_files {
            joiner.block.records().roll_each_record();
        }
        let key = GroupKey::single(0, 101, 0, 0, 0, 0);
        let id = if path == 1 {
            let id = joiner.set_aside.new_id();
            let (key, t) = across("pair", false);
            joiner.set_aside.insert(id, group(key, vec![t]), (0, 0, 0)).unwrap();
            id
        } else {
            let id = joiner.next_id();
            joiner.push(id, pairs("pair", 0, "AAAA", 101, 111), None).unwrap();
            id
        };
        let mut parked = Vec::new();
        for damaged in if reverse_files { [false, true] } else { [true, false] } {
            let t = half_template(
                if damaged { "damaged" } else { "short" },
                Some("AAAA"),
                100,
                false,
                false,
            );
            parked.push((damaged, joiner.block.park(t).unwrap()));
        }
        for (damaged, template) in &parked {
            if *damaged {
                joiner.block.records().corrupt_parked(template);
            } else {
                joiner.block.records().truncate_parked(template);
            }
        }
        parked.sort_by_key(|(damaged, _)| *damaged == short_first);
        let requests: Vec<Resolved> = parked
            .into_iter()
            .map(|(_, template)| Resolved {
                template,
                key,
                joined: (path < 2).then_some((id, MoleculeId::Single(0))),
            })
            .collect();
        let result = match path {
            0 => {
                joiner.place(requests).unwrap();
                joiner.take_ready(1).map(|_| ())
            }
            3 => {
                let tail =
                    joiner.tail_order.key(&half_template("key", Some("AAAA"), 100, false, false));
                for (seq, r) in requests.into_iter().enumerate() {
                    joiner
                        .leftovers
                        .insert(
                            (tail, u64::try_from(seq).unwrap()),
                            Leftover { key, template: r.template, lone: false },
                            |_| Ok(()),
                        )
                        .unwrap();
                }
                joiner.write_leftovers(None).map(|_| ())
            }
            _ => joiner.place(requests),
        };
        let error = result.unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert_eq!(
            error.to_string(),
            if short_first {
                "a half-mapped join spill file is shorter than what was written to it"
            } else {
                "a half-mapped join spill file is damaged"
            }
        );
    }

    #[rstest]
    #[case::first_file(false)]
    #[case::reversed_files(true)]
    fn transient_read_error_stops_normalization_at_its_request(
        #[case] reverse: bool,
        #[values(false, true)] earlier_good: bool,
        #[values(0, usize::MAX)] allowance: usize,
    ) {
        let mut joiner = joiner(usize::MAX);
        joiner.readback_budget = allowance;
        joiner.block = HeldBlock::new(processor().end_reader, 0, &joiner.dir, usize::MAX, 0);
        joiner.block.records().use_production_read_layout();
        joiner.block.records().roll_each_record();
        let mut parked = std::collections::BTreeMap::new();
        for id in if reverse { [2, 1] } else { [1, 2] } {
            parked.insert(
                id,
                joiner
                    .block
                    .park(half_template(&format!("half{id}"), Some("AAAA"), 100, false, false))
                    .unwrap(),
            );
        }
        joiner.block.records().corrupt_parked(&parked[&2]);
        if earlier_good {
            parked.insert(
                0,
                joiner.block.park(half_template("good", Some("AAAA"), 100, false, false)).unwrap(),
            );
        }
        joiner.block.records().fail_next_parked_read(&parked[&1], 13);
        let key = GroupKey::single(0, 101, 0, 0, 0, 0);
        let requests =
            parked.into_values().map(|template| Resolved { template, key, joined: None }).collect();
        let error = joiner.place(requests).unwrap_err();
        let expected = io::Error::from_raw_os_error(13);
        assert_eq!(
            (error.kind(), error.to_string(), error.raw_os_error(), joiner.next_leftover),
            (
                expected.kind(),
                expected.to_string(),
                expected.raw_os_error(),
                u64::from(earlier_good)
            )
        );
    }

    #[rstest]
    #[case::cross(1)]
    #[case::normalize(2)]
    fn earlier_storage_error_precedes_later_payload_or_bound(
        #[case] path: u8,
        #[values(0, usize::MAX)] allowance: usize,
        #[values(0, 1, 2)] later_error: u8,
    ) {
        let file = tempfile::NamedTempFile::new().unwrap();
        let bad_dir = SpillDir::new(vec![file.path().join("spill")]);
        let run = |later: bool| {
            let mut joiner = joiner(usize::MAX);
            joiner.readback_budget = allowance;
            joiner.block = HeldBlock::new(processor().end_reader, 0, &joiner.dir, usize::MAX, 0);
            joiner.block.records().use_production_read_layout();
            joiner.block.records().roll_each_record();
            let key = GroupKey::single(0, 101, 0, 0, 0, 0);
            let id = if path == 1 {
                let id = joiner.set_aside.new_id();
                let (key, t) = across("pair", false);
                joiner.set_aside.insert(id, group(key, vec![t]), (0, 0, 0)).unwrap();
                joiner.set_aside.fail_copy_writes(bad_dir.clone());
                id
            } else {
                joiner.leftovers = SortedSpill::new(bad_dir.clone(), 0);
                0
            };
            let mut parked = Vec::new();
            // Keep the poisoned writer in an older file: normalizing the earlier request must
            // not itself append to that failed writer before reaching the intended storage error.
            let order = if later && later_error == 2 { [1, 0] } else { [0, 1] };
            for i in order.into_iter().take(if later { 2 } else { 1 }) {
                let t = half_template(&format!("copy{i}"), Some("AAAA"), 100, false, false);
                parked.push((i, joiner.block.park(t).unwrap()));
            }
            for (i, template) in &mut parked {
                if *i == 1 {
                    match later_error {
                        1 => template.saturate_owned_bound(),
                        2 => joiner
                            .block
                            .records()
                            .fail_parked_reads(template, &"later writer diagnostic ".repeat(4096)),
                        _ => joiner.block.records().corrupt_parked(template),
                    }
                }
            }
            parked.sort_by_key(|(i, _)| *i);
            let requests = parked
                .into_iter()
                .map(|(_, template)| Resolved {
                    template,
                    key,
                    joined: (path == 1).then_some((id, MoleculeId::Single(0))),
                })
                .collect();
            joiner.place(requests).unwrap_err()
        };
        let expected = run(false);
        assert_eq!(expected.kind(), io::ErrorKind::Other);
        assert!(expected.to_string().starts_with("half-mapped join temporary directories:"));
        let got = run(true);
        assert_eq!((got.kind(), got.to_string()), (expected.kind(), expected.to_string()));
    }

    #[rstest]
    #[case::ordinary(0)]
    #[case::cross(1)]
    #[case::normalize(2)]
    #[case::leftover(3)]
    fn oversized_template_stops_before_the_next_bound(#[case] path: u8) {
        let mut joiner = joiner(0);
        let id = if path == 1 {
            let id = joiner.set_aside.new_id();
            let (key, t) = across("pair", false);
            joiner.set_aside.insert(id, group(key, vec![t]), (0, 0, 0)).unwrap();
            id
        } else {
            let id = joiner.next_id();
            joiner.push(id, pairs("pair", 0, "AAAA", 101, 111), None).unwrap();
            id
        };
        let mut requests = Vec::new();
        let mut tail = None;
        for i in 0..2 {
            let t = half_template(&format!("copy{i}"), Some("AAAA"), 100, false, false);
            tail = Some(joiner.tail_order.key(&t));
            let mut template = joiner.block.park(t).unwrap();
            if i == 0 {
                joiner.block.records().corrupt_parked(&template);
            } else {
                template.saturate_owned_bound();
            }
            requests.push(Resolved {
                template,
                key: GroupKey::default(),
                joined: (path < 2).then_some((id, MoleculeId::Single(0))),
            });
        }
        let result = match path {
            0 => {
                joiner.place(requests).unwrap();
                joiner.take_ready(1).map(|_| ())
            }
            3 => {
                for (seq, r) in requests.into_iter().enumerate() {
                    joiner
                        .leftovers
                        .insert(
                            (tail.unwrap(), u64::try_from(seq).unwrap()),
                            Leftover { key: r.key, template: r.template, lone: false },
                            |_| Ok(()),
                        )
                        .unwrap();
                }
                joiner.write_leftovers(None).map(|_| ())
            }
            _ => joiner.place(requests),
        };
        let error = result.unwrap_err();
        assert_eq!(
            (error.kind(), error.to_string()),
            (io::ErrorKind::InvalidData, "a half-mapped join spill file is damaged".to_owned())
        );
    }

    #[test]
    fn ordinary_saturated_bound_fails_without_payload_reads() {
        let mut joiner = joiner(0);
        let id = joiner.next_id();
        joiner.push(id, pairs("pair", 0, "AAAA", 101, 111), None).unwrap();
        let mut template =
            joiner.block.park(half_template("copy", Some("AAAA"), 100, false, false)).unwrap();
        template.saturate_owned_bound();
        joiner
            .place(vec![Resolved {
                template,
                key: GroupKey::default(),
                joined: Some((id, MoleculeId::Single(0))),
            }])
            .unwrap();
        let error = joiner.take_ready(1).unwrap_err();
        assert_eq!(
            (error.kind(), error.to_string()),
            (io::ErrorKind::InvalidData, "ordinary readback ownership bound overflow".to_owned())
        );
        assert_eq!(joiner.block.records().take_read_calls, 0);
    }

    #[rstest]
    #[case::exact_three(0, 3)]
    #[case::below_three(1, 2)]
    fn ordinary_byte_quota_precedes_payload_decode(
        #[case] deficit: usize,
        #[case] admitted: usize,
    ) {
        let mut joiner = joiner(usize::MAX);
        joiner.block = HeldBlock::new(processor().end_reader, 0, &joiner.dir, usize::MAX, 0);
        joiner.block.records().use_production_read_layout();
        let id = joiner.next_id();
        joiner.push(id, pairs("pair", 0, "AAAA", 101, 111), None).unwrap();
        let mut b = 0;
        let mut expected = Vec::new();
        for i in 0..6 {
            let mut t = half_template(&format!("h{i}"), Some("AAAA"), 100, false, false);
            let template = joiner.block.park(t.clone()).unwrap();
            b = template.owned_bound();
            t.mi = MoleculeId::PairedB(2);
            set_joined_tc(&mut t, &pair_tc(&GroupKey::paired(0, 101, 0, 0, 111, 1, 0, 0, 0)))
                .unwrap();
            expected.extend(carried_contents(&[t]));
            joiner
                .place(vec![Resolved {
                    template,
                    key: GroupKey::default(),
                    joined: Some((id, MoleculeId::PairedB(2))),
                }])
                .unwrap();
        }
        // For n=3 every vector bound is six slots. This is independent of the admission
        // helper, and includes both metadata vectors and both possible Template backings.
        let slots = 2 * size_of::<(JoinKey, Join)>()
            + size_of::<Parked<Template>>()
            + size_of::<Option<Template>>()
            + size_of::<(Extent, usize)>()
            + 2 * size_of::<Template>();
        let error_reserve = 2 * (size_of::<RecordReadError>() + size_of::<[usize; 8]>() + 128);
        let allowance =
            3 * (4 * b + 128 * (b / size_of::<RawRecord>())) + 6 * slots + error_reserve - deficit;
        joiner.readback_budget = allowance;
        let groups = joiner.take_ready(1).unwrap();
        assert_eq!(carried_contents(&groups[0].templates), expected);
        assert_eq!(joiner.peak_template_batch_count, admitted);
        assert_eq!(joiner.block.records().take_read_calls, if deficit == 0 { 2 } else { 3 });
        assert!(joiner.peak_template_batch_owned <= allowance);
    }

    #[rstest]
    #[case::ordinary(0)]
    #[case::cross(1)]
    #[case::normalize(2)]
    #[case::leftover(3)]
    fn parked_consumer_errors_are_not_partial_success(
        #[case] path: u8,
        #[values(0, usize::MAX)] allowance: usize,
        #[values(false, true)] missing: bool,
    ) {
        let mut joiner = joiner(usize::MAX);
        joiner.readback_budget = allowance;
        joiner.block = HeldBlock::new(processor().end_reader, 0, &joiner.dir, usize::MAX, 0);
        joiner.block.records().use_production_read_layout();
        let key = GroupKey::single(0, 101, 0, 0, 0, 0);
        let id = if path == 1 {
            let id = joiner.set_aside.new_id();
            let (key, t) = across("pair", false);
            joiner.set_aside.insert(id, group(key, vec![t]), (0, 0, 0)).unwrap();
            id
        } else {
            let id = joiner.next_id();
            joiner.push(id, pairs("pair", 0, "AAAA", 101, 111), None).unwrap();
            id
        };
        let mut requests = Vec::new();
        for i in 0..3 {
            let t = half_template(&format!("h{i}"), Some("AAAA"), 100, false, false);
            let template = joiner.block.park(t).unwrap();
            if i == 1 && !missing {
                joiner.block.records().corrupt_parked(&template);
            }
            requests.push(Resolved {
                template,
                key,
                joined: (path < 2).then_some((id, MoleculeId::Single(0))),
            });
        }
        if missing {
            *joiner.block.records() =
                crate::half_mapped::spill::RecordSpill::new(joiner.dir.clone(), 0);
        }
        let result = match path {
            0 => {
                joiner.place(requests).unwrap();
                assert!(joiner.take_ready(0).unwrap().is_empty());
                assert_eq!(joiner.block.records().take_read_calls, 0);
                joiner.take_ready(1).map(|_| ())
            }
            3 => {
                let tail =
                    joiner.tail_order.key(&half_template("key", Some("AAAA"), 100, false, false));
                for (seq, r) in requests.into_iter().enumerate() {
                    joiner
                        .leftovers
                        .insert(
                            (tail, u64::try_from(seq).unwrap()),
                            Leftover { key, template: r.template, lone: false },
                            |_| Ok(()),
                        )
                        .unwrap();
                }
                joiner.write_leftovers(None).map(|_| ())
            }
            _ => joiner.place(requests),
        };
        let error = result.unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert_eq!(
            error.to_string(),
            if missing {
                "a half-mapped join spill file is truncated"
            } else {
                "a half-mapped join spill file is damaged"
            }
        );
    }

    #[rstest]
    #[case::zero(0)]
    #[case::ample(usize::MAX)]
    fn mixed_placement_preserves_each_destination_order(#[case] allowance: usize) {
        let mut joiner = joiner(usize::MAX);
        joiner.readback_budget = allowance;
        joiner.block = HeldBlock::new(processor().end_reader, 0, &joiner.dir, usize::MAX, 0);
        joiner.block.records().use_production_read_layout();
        let ordinary = joiner.next_id();
        let key = GroupKey::single(0, 101, 0, 0, 0, 0);
        joiner.push(ordinary, pairs("pair", 0, "AAAA", 101, 111), None).unwrap();
        let cross = std::array::from_fn::<_, 2, _>(|i| {
            let id = joiner.set_aside.new_id();
            let (key, t) = across(&format!("pair{i}"), false);
            joiner
                .set_aside
                .insert(id, group(key, vec![t]), (u64::try_from(i).unwrap(), 0, 0))
                .unwrap();
            id
        });
        let mut expected: [CarriedContents; 4] = std::array::from_fn(|_| Vec::new());
        let mut requests = Vec::new();
        for i in 0..140 {
            let destination = i % 4;
            let mut t = half_template(&format!("copy{i:03}"), Some("AAAA"), 100, false, false);
            let template = joiner.block.park(t.clone()).unwrap();
            let molecule = if i % 8 < 4 { MoleculeId::PairedA(7) } else { MoleculeId::PairedB(7) };
            let joined = match destination {
                0 => Some((cross[0], molecule)),
                1 => Some((ordinary, molecule)),
                2 => None,
                _ => Some((cross[1], molecule)),
            };
            if let Some((_, molecule)) = joined {
                t.mi = molecule;
            }
            match destination {
                1 => set_joined_tc(
                    &mut t,
                    &pair_tc(&GroupKey::paired(0, 101, 0, 0, 111, 1, 0, 0, 0)),
                )
                .unwrap(),
                2 => {
                    set_one_primary_tc(&mut t, &key).unwrap();
                    t.mi = MoleculeId::Single(0);
                }
                _ => (),
            }
            expected[destination].extend(carried_contents(&[t]));
            requests.push(Resolved { template, key, joined });
        }
        joiner.place(requests).unwrap();
        let groups = joiner.set_aside.drain(1, None, 2).unwrap();
        assert_eq!(groups.iter().map(|g| g.id).collect::<Vec<_>>(), cross);
        assert_eq!(carried_contents(&groups[0].copies), expected[0]);
        assert_eq!(carried_contents(&groups[1].copies), expected[3]);
        assert_eq!(carried_contents(&joiner.take_ready(1).unwrap()[0].templates), expected[1]);
        joiner.write_leftovers(None).unwrap();
        assert_eq!(carried_contents(&joiner.take_ready(1).unwrap()[0].templates), expected[2]);
        assert_eq!(joiner.next_join, 35);
        assert_eq!(joiner.next_leftover, 35);
        assert_eq!(joiner.counts(), JoinCounts::default());
    }

    #[rstest]
    #[case::zero(0)]
    #[case::ample(usize::MAX)]
    fn leftover_prefix_keeps_lone_mates_and_unrequested_payload(#[case] allowance: usize) {
        let mut joiner = joiner(usize::MAX);
        joiner.leftovers = SortedSpill::new(joiner.dir.clone(), 0);
        joiner.leftovers.set_run_floor(1024);
        joiner.readback_budget = allowance;
        joiner.block = HeldBlock::new(processor().end_reader, 0, &joiner.dir, usize::MAX, 0);
        joiner.block.records().use_production_read_layout();
        let key = GroupKey::single(0, 101, 0, 0, 0, 0);
        let mut expected: [CarriedContents; 2] = std::array::from_fn(|_| Vec::new());
        let mut limit = None;
        for i in 0..150 {
            let mut t = half_template(&format!("copy{i:03}"), Some("AAAA"), 100, false, false);
            set_one_primary_tc(&mut t, &key).unwrap();
            limit = Some(joiner.tail_order.key(&t));
            let mut oracle = t.clone();
            let lone = i % 2 == 1;
            if !lone {
                oracle.mi = MoleculeId::Single(0);
            }
            expected[usize::from(lone)].extend(carried_contents(&[oracle]));
            joiner.insert_leftover(key, t, lone).unwrap();
        }
        let later = half_template("later", Some("AAAA"), 200, false, false);
        let tail = joiner.tail_order.key(&later);
        let template = joiner.block.park(later).unwrap();
        joiner.block.records().corrupt_parked(&template);
        joiner
            .leftovers
            .insert((tail, 150), Leftover { key, template, lone: false }, |_| Ok(()))
            .unwrap();
        let lone = joiner.write_leftovers(limit).unwrap();
        assert_eq!(carried_contents(&lone), expected[1]);
        assert_eq!(carried_contents(&joiner.take_ready(1).unwrap()[0].templates), expected[0]);
        assert_eq!(joiner.block.records().take_read_calls, if allowance == 0 { 150 } else { 3 });
        assert_eq!(joiner.leftovers.first_key().unwrap(), Some((tail, 150)));
        let error = joiner.write_leftovers(None).unwrap_err();
        assert_eq!(
            (error.kind(), error.to_string()),
            (io::ErrorKind::InvalidData, "a half-mapped join spill file is damaged".to_owned())
        );
    }

    /// Supporting native generated timing, deliberately excluded from the normal test suite.
    #[rstest]
    #[case::ordinary(0)]
    #[case::cross(1)]
    #[case::normalize(2)]
    #[case::leftover(3)]
    #[ignore = "supporting generated timing, run explicitly"]
    fn parked_consumer_microtiming(#[case] path: u8, #[values(0, usize::MAX)] allowance: usize) {
        parked_consumers_coalesce_in_request_order(path, false, allowance, 4096, 0, false);
    }

    /// Every ready group, over as many calls as the readback allowance splits them into.
    fn take_all_ready(joiner: &mut Joiner) -> Vec<FilteredPositionGroup> {
        let mut groups = Vec::new();
        while joiner.has_ready().unwrap() {
            let ready = joiner.take_ready(2).unwrap();
            assert!(!ready.is_empty(), "a ready group is always taken");
            groups.extend(ready);
        }
        groups
    }

    /// Exercises the consumers, not just the record store's coalescer.
    #[rstest]
    #[case::ordinary(0)]
    #[case::cross(1)]
    #[case::normalize_leftovers(2)]
    #[case::emit_leftovers(3)]
    fn parked_consumers_coalesce_in_request_order(
        #[case] path: u8,
        #[values(false, true)] reverse: bool,
        #[values(0, 1, usize::MAX)] allowance: usize,
        #[values(0, 1, 130)] count: usize,
        #[values(0, 1, 2, 3)] layout: u8,
        #[values(false, true)] huge: bool,
    ) {
        // Layouts: adjacent disk, alternating memory/disk, gaps beyond TAKE_GAP, memory only.
        let mut joiner = joiner(usize::MAX);
        joiner.readback_budget = allowance;
        joiner.block = HeldBlock::new(
            processor().end_reader,
            0,
            &joiner.dir,
            usize::MAX,
            if layout == 1 || layout == 3 { usize::MAX } else { 0 },
        );
        joiner.block.records().use_production_read_layout();
        let key = GroupKey::single(0, 101, 0, 0, 0, 0);
        let pair_key = GroupKey::paired(0, 101, 0, 0, 111, 1, 0, 0, 0);
        let id = if path == 1 {
            let id = joiner.set_aside.new_id();
            let (cross_key, t) = across("original", false);
            joiner.set_aside.insert(id, group(cross_key, vec![t]), (0, 0, 0)).unwrap();
            id
        } else {
            let id = joiner.next_id();
            joiner.push(id, group(pair_key, Vec::new()), None).unwrap();
            id
        };
        let mut requests = Vec::new();
        let mut expected = Vec::new();
        let mut gap_handles = Vec::new();
        let mut segments = Vec::new();
        let mut max_b = 0;
        for i in 0..count {
            let mut t = half_template(&format!("copy{i:04}"), Some("AAAA"), 100, false, false);
            if huge && i == 0 {
                let mut records = t.records;
                let mut secondary = records[0].clone();
                secondary.set_flags(secondary.flags() | fgumi_raw_bam::flags::SECONDARY);
                let mut supplemental = records[1].clone();
                supplemental.set_flags(supplemental.flags() | fgumi_raw_bam::flags::SUPPLEMENTARY);
                records.extend([secondary, supplemental]);
                fgumi_raw_bam::update_string_tag(
                    records[0].as_mut_vec(),
                    b"ZZ",
                    &vec![b'H'; 300_000],
                );
                t = Template::from_records(records).unwrap();
            }
            expected.push((
                t.records.iter().map(|r| r.as_ref().to_vec()).collect::<Vec<_>>(),
                MoleculeId::Single(if path < 2 { u64::try_from(i % 3).unwrap() } else { 0 }),
            ));
            segments.push((
                t.r1,
                t.r2,
                t.r1_secondaries,
                t.r2_secondaries,
                t.r1_supplementals,
                t.r2_supplementals,
            ));
            if path == 3 {
                set_one_primary_tc(&mut t, &key).unwrap();
            }
            let mut template = joiner.block.park(t).unwrap();
            if layout == 1 && i % 2 == 1 {
                joiner.block.records().harden(&mut template).unwrap();
            }
            max_b = max_b.max(template.owned_bound());
            if layout == 2 {
                let mut gap = half_template("gap", Some("AAAA"), 100, false, false);
                fgumi_raw_bam::update_string_tag(
                    gap.records[0].as_mut_vec(),
                    b"ZZ",
                    &vec![b'G'; 20_000],
                );
                gap_handles.push(joiner.block.park(gap).unwrap());
            }
            requests.push(Resolved {
                template,
                key,
                joined: (path < 2)
                    .then_some((id, MoleculeId::Single(u64::try_from(i % 3).unwrap()))),
            });
        }
        if reverse {
            requests.reverse();
            expected.reverse();
            segments.reverse();
        }
        let stamp = match path {
            0 => Some([0, 101, 0, 0, 111, 1 | TemplateCoordinateTag::JOINED]),
            2 | 3 => Some([0, 101, 0, i32::MAX, i32::MAX, 0]),
            _ => None,
        };
        if let Some(stamp) = stamp {
            for (records, _) in &mut expected {
                for record in records {
                    fgumi_raw_bam::update_i32_array_tag(record, SamTag::TC, &stamp).unwrap();
                }
            }
        }
        let disk = match layout {
            1 => count / 2,
            3 => 0,
            _ => count,
        };
        let expected_reads = if allowance < 2 || layout == 2 {
            disk
        } else {
            match layout {
                1 if count == 1 => 0,
                3 => 0,
                _ => count.div_ceil(64) + usize::from(huge && count > 1 && layout == 0),
            }
        };
        let before = joiner.block.records().take_read_calls;
        let got = match path {
            0 => {
                joiner.place(requests).unwrap();
                joiner.take_ready(1).unwrap().remove(0).templates
            }
            1 => {
                joiner.place(requests).unwrap();
                joiner.set_aside.drain(1, None, 1).unwrap().remove(0).copies
            }
            2 => {
                joiner.place(requests).unwrap();
                let reads = joiner.block.records().take_read_calls - before;
                assert_eq!(reads, u64::try_from(expected_reads).unwrap(), "normalization reads");
                joiner.write_leftovers(None).unwrap();
                take_all_ready(&mut joiner).into_iter().skip(1).flat_map(|g| g.templates).collect()
            }
            _ => {
                for (seq, Resolved { template, .. }) in requests.into_iter().enumerate() {
                    // Only setup metadata here; write_leftovers is the consumer being checked.
                    let tail = joiner.tail_order.key(&half_template(
                        "key",
                        Some("AAAA"),
                        100,
                        false,
                        false,
                    ));
                    joiner
                        .leftovers
                        .insert(
                            (tail, u64::try_from(seq).unwrap()),
                            Leftover { key, template, lone: false },
                            |_| Ok(()),
                        )
                        .unwrap();
                }
                joiner.write_leftovers(None).unwrap();
                assert_eq!(
                    joiner.block.records().take_read_calls - before,
                    u64::try_from(expected_reads).unwrap()
                );
                take_all_ready(&mut joiner).into_iter().skip(1).flat_map(|g| g.templates).collect()
            }
        };
        assert_eq!(carried_contents(&got), expected);
        assert_eq!(
            got.iter()
                .map(|t| (
                    t.r1,
                    t.r2,
                    t.r1_secondaries,
                    t.r2_secondaries,
                    t.r1_supplementals,
                    t.r2_supplementals
                ))
                .collect::<Vec<_>>(),
            segments
        );
        if path < 2 {
            assert_eq!(
                joiner.block.records().take_read_calls - before,
                u64::try_from(expected_reads).unwrap()
            );
        }
        assert_eq!(joiner.counts(), JoinCounts::default(), "readback changes no matching counts");
        // Independent one-item envelope, using the widest routing row across these consumers.
        let metadata_width = size_of::<Resolved>()
            .max(size_of::<(JoinKey, Join)>())
            .max(size_of::<((TailKey, u64), Leftover)>());
        let atomic_bound = 4 * max_b
            + 128 * (max_b / size_of::<RawRecord>())
            + 4 * (2 * metadata_width
                + size_of::<Parked<Template>>()
                + size_of::<Option<Template>>()
                + size_of::<(Extent, usize)>()
                + 2 * size_of::<Template>())
            + 2 * (size_of::<RecordReadError>() + size_of::<[usize; 8]>() + 128);
        assert!(joiner.peak_template_batch_owned <= allowance.max(atomic_bound));
        assert!(joiner.peak_template_batch_count <= if allowance < 2 { 1 } else { 64 });
        if allowance > 1 {
            assert!(joiner.peak_template_batch_owned <= allowance);
        }
    }

    /// Groups of pairs on one contig leave the FIFO in batches within the readback allowance, the
    /// templates that join them counted, and one larger than it leaves alone: `allowance` is in
    /// halves of a group's weight, four groups wait, and `copies` templates that weigh more than
    /// a group together join the second. The FIFO is in memory or on disk.
    #[rstest]
    #[case::unlimited(None, 0, &[4])]
    #[case::two_fit(Some(5), 0, &[2, 2])]
    #[case::none_fits(Some(0), 0, &[1, 1, 1, 1])]
    #[case::less_than_one(Some(1), 0, &[1, 1, 1, 1])]
    #[case::attachments_count(Some(5), 8, &[1, 1, 2])]
    fn ordinary_groups_are_taken_within_the_readback_allowance(
        #[case] allowance: Option<usize>,
        #[case] copies: usize,
        #[case] expected: &[usize],
        #[values(0, usize::MAX)] budget: usize,
    ) {
        let mut joiner = joiner(budget);
        let mut ids = Vec::new();
        for (i, lower) in [101, 111, 121, 131].into_iter().enumerate() {
            let id = joiner.next_id();
            joiner.push(id, pairs(&format!("p{i}_"), 4, "AAAA", lower, 400), None).unwrap();
            ids.push(id);
        }
        let weight = joiner.fifo.front().unwrap().unwrap().weight();
        joiner.readback_budget = allowance.map_or(usize::MAX, |halves| weight * halves / 2);
        let key = GroupKey::single(0, 111, 0, 0, 0, 0);
        for i in 0..copies {
            let copy = half_template(&format!("copy{i}"), Some("AAAA"), 110, false, false);
            let template = joiner.block.park(copy).unwrap();
            let joined = Some((ids[1], MoleculeId::Single(0)));
            joiner.place(vec![Resolved { template, key, joined }]).unwrap();
        }
        let mut batches = Vec::new();
        let mut templates = Vec::new();
        while joiner.has_ready().unwrap() {
            let ready = joiner.take_ready(64).unwrap();
            assert!(!ready.is_empty(), "a ready group is always taken");
            let bytes: usize = ready.iter().map(FilteredPositionGroup::heap_size).sum();
            assert!(ready.len() == 1 || bytes <= joiner.readback_budget, "{bytes} bytes");
            batches.push(ready.len());
            templates.extend(ready.iter().map(|group| group.templates.len()));
        }
        assert_eq!(batches, expected);
        assert_eq!(templates, [4, 4 + copies, 4, 4]);
    }

    #[rstest]
    #[case::forward(false)]
    #[case::reverse(true)]
    fn admitted_carried_originals_share_payload_reads(#[case] reverse: bool) {
        let mut joiner = joiner(0);
        joiner.readback_budget = usize::MAX;
        joiner.set_aside.use_production_read_layout();
        let mut expected = Vec::new();
        for i in 0..64 {
            let (key, template) = across(&format!("p{i:02}"), false);
            expected.push(carried_contents(std::slice::from_ref(&template)));
            let id = joiner.set_aside.new_id();
            let order = if reverse { 63 - i } else { i };
            joiner.set_aside.insert(id, group(key, vec![template]), (order, 0, 0)).unwrap();
        }
        if reverse {
            expected.reverse();
        }
        joiner.write_set_aside(1, None).unwrap();
        let (ready, stamps) = joiner.take_ready_unstamped(64).unwrap();
        assert_eq!(
            ready.iter().map(|g| carried_contents(&g.templates)).collect::<Vec<_>>(),
            expected
        );
        assert_eq!(stamps.len(), 64);
        let (reads, _) = joiner.set_aside.readback_operations();
        assert_eq!(reads, 1, "admitted adjacent originals fit one production read span");
    }

    #[rstest]
    #[case::partial(63, 2)]
    #[case::exact(64, 2)]
    #[case::over(65, 3)]
    #[case::many(512, 9)]
    fn completed_carried_contigs_retire_metadata_in_bounded_chunks(
        #[case] count: usize,
        #[case] expected: u64,
    ) {
        let mut joiner = joiner(0);
        joiner.readback_budget = usize::MAX;
        joiner.set_aside.use_production_read_layout();
        for i in 0..count {
            let (key, template) = across(&format!("p{i:02}"), false);
            let id = joiner.set_aside.new_id();
            joiner
                .set_aside
                .insert(id, group(key, vec![template]), (u64::try_from(i).unwrap(), 0, 0))
                .unwrap();
        }
        joiner.write_set_aside(1, None).unwrap();
        assert_eq!(joiner.take_ready_unstamped(count).unwrap().0.len(), count);
        let (_, cleanup) = joiner.set_aside.readback_operations();
        assert_eq!(cleanup, expected, "bounded cleanup chunks and their terminating check");
    }

    pub(super) fn remaining_carried_heap(groups: &[SetAsideGroup]) -> usize {
        groups
            .iter()
            .map(|g| {
                carried_heap(&g.templates, g.templates.capacity(), &g.copies, g.copies.capacity())
            })
            .sum()
    }

    pub(super) fn carried_heap(
        templates: &[Template],
        capacity: usize,
        copies: &[Template],
        copy_capacity: usize,
    ) -> usize {
        (capacity + copy_capacity) * size_of::<Template>()
            + templates
                .iter()
                .chain(copies)
                .map(|t| {
                    t.records.capacity() * size_of::<RawRecord>()
                        + t.records.iter().map(RawRecord::capacity).sum::<usize>()
                })
                .sum::<usize>()
    }

    #[test]
    fn carried_merge_counts_remaining_batch_and_returned_groups() {
        let mut joiner = joiner(usize::MAX);
        let mut expected = Vec::new();
        for i in 0..3 {
            let (key, original) = across(&format!("original{i:02}"), false);
            let id = joiner.set_aside.new_id();
            expected.push(carried_contents(std::slice::from_ref(&original)));
            joiner.set_aside.insert(id, group(key, vec![original]), (i, 0, 0)).unwrap();
            for j in 0..20 {
                let t =
                    half_template(&format!("copy{i:02}_{j:02}"), Some("AAAA"), 500, false, false);
                expected.last_mut().unwrap().extend(carried_contents(std::slice::from_ref(&t)));
                joiner.set_aside.attach(id, t).unwrap();
            }
        }
        joiner.write_set_aside(1, None).unwrap();
        let reservation = joiner.set_aside.front_readback_bound(1, None).unwrap().unwrap() * 3
            + decoded_vec_bytes::<FilteredPositionGroup>(3)
            + decoded_vec_bytes::<CarriedStamp>(3);
        let (ready, stamps) = joiner.take_ready_unstamped(3).unwrap();
        assert_eq!(
            ready.iter().map(|g| carried_contents(&g.templates)).collect::<Vec<_>>(),
            expected
        );
        let returned = ready
            .iter()
            .map(|g| carried_heap(&g.templates, g.templates.capacity(), &[], 0))
            .sum::<usize>()
            + ready.capacity() * size_of::<FilteredPositionGroup>()
            + stamps.capacity() * size_of::<CarriedStamp>();
        // Exact-size copy collection retains 20 slots; the admitted outer batch reserves 3.
        let required = returned + 20 * size_of::<Template>() + 3 * size_of::<SetAsideGroup>();
        assert_eq!(joiner.peak_merge_owned, required);
        assert!(joiner.peak_readback_owned >= required);
        assert!(joiner.peak_readback_owned <= reservation);
        assert_eq!(joiner.readback_admissions, 3);
    }

    #[rstest]
    #[case::small(3)]
    #[case::many(20)]
    fn carried_merge_observes_both_live_backings(#[case] count: usize) {
        let mut joiner = joiner(usize::MAX);
        let (key, original) = across("original", false);
        let mut expected = carried_contents(std::slice::from_ref(&original));
        let id = joiner.set_aside.new_id();
        joiner.set_aside.insert(id, group(key, vec![original]), (0, 0, 0)).unwrap();
        for i in 0..count {
            let t = half_template(&format!("copy{i}"), Some("AAAA"), 500, false, false);
            expected.extend(carried_contents(std::slice::from_ref(&t)));
            joiner.set_aside.attach(id, t).unwrap();
        }
        let reservation = joiner.set_aside.front_readback_bound(1, None).unwrap().unwrap();
        let taken = joiner.set_aside.drain(1, None, 1).unwrap().pop().unwrap();
        assert_eq!(taken.templates.len(), taken.templates.capacity());
        let before = carried_heap(
            &taken.templates,
            taken.templates.capacity(),
            &taken.copies,
            taken.copies.capacity(),
        );
        let copy_capacity = taken.copies.capacity();
        let mut observed = 0;
        let (g, own) = Joiner::carried_group(taken, |t, cap, c, ccap| {
            observed = observed.max(carried_heap(t, cap, c, ccap));
        });
        let after = carried_heap(&g.templates, g.templates.capacity(), &[], 0);
        let overlap = after + copy_capacity * size_of::<Template>();
        assert!(overlap > before.max(after), "destination growth retains the copy backing too");
        assert_eq!(
            observed, overlap,
            "observe the actual enlarged destination alongside the copy iterator"
        );
        assert!(observed <= reservation);
        assert_eq!(own, 1);
        assert_eq!(carried_contents(&g.templates), expected);
    }

    type CarriedContents = Vec<(Vec<Vec<u8>>, MoleculeId)>;

    fn carried_contents(templates: &[Template]) -> CarriedContents {
        templates
            .iter()
            .map(|t| (t.records.iter().map(|r| r.as_ref().to_vec()).collect(), t.mi))
            .collect()
    }

    fn parked_carried(budget: usize, count: i32) -> (Joiner, Vec<CarriedContents>) {
        let (mut joiner, expected) = parked_carried_unmarked(budget, count);
        joiner.write_set_aside(1, None).unwrap();
        (joiner, expected)
    }

    fn parked_carried_unmarked(budget: usize, count: i32) -> (Joiner, Vec<CarriedContents>) {
        let mut joiner = joiner(budget);
        let mut expected = Vec::new();
        for i in 0..count {
            let templates: Vec<Template> = (0..12)
                .map(|j| {
                    let mut t = cross_pair_template(
                        &format!("original{i}_{j}"),
                        "AAAA",
                        MoleculeId::Single(0),
                        (0, 501 + i),
                        (1, 900 + i),
                    );
                    for r in &mut t.records {
                        fgumi_raw_bam::update_string_tag(r.as_mut_vec(), b"ZZ", &vec![b'A'; 4096]);
                    }
                    t
                })
                .collect();
            expected.push(carried_contents(&templates));
            let id = joiner.set_aside.new_id();
            let mut original =
                group(GroupKey::paired(0, 501 + i, 0, 1, 900 + i, 1, 0, 0, 0), templates);
            original.mi_base = Some(u64::try_from(i).unwrap());
            joiner.set_aside.insert(id, original, (u64::try_from(i).unwrap(), 0, 0)).unwrap();
            for j in 0..4 {
                let mut t = half_template(&format!("copy{i}_{j}"), Some("AAAA"), 500, false, false);
                for r in &mut t.records {
                    fgumi_raw_bam::update_string_tag(r.as_mut_vec(), b"ZZ", &vec![b'C'; 4096]);
                }
                expected.last_mut().unwrap().extend(carried_contents(std::slice::from_ref(&t)));
                joiner.set_aside.attach(id, t).unwrap();
            }
        }
        (joiner, expected)
    }

    #[rstest]
    #[case::no_demand(0)]
    #[case::one_group(1)]
    #[case::small_prefix(3)]
    fn carried_readback_does_not_materialize_beyond_demand(#[case] demand: usize) {
        let (mut joiner, expected) = parked_carried(0, 48);
        let (ready, _) = joiner.take_ready_unstamped(demand).unwrap();
        assert_eq!(joiner.readback_admissions, ready.len(), "no unrequested decoded group");
        assert_eq!(ready.len(), usize::from(demand != 0), "one oversized group at zero bytes");
        assert!(
            joiner.peak_readback_owned < 150_000,
            "actual retained capacities, not a size estimate"
        );
        assert!(ready.len() <= demand);
        assert!(!joiner.set_aside.is_empty(), "unrequested payload stays physically parked");
        assert_eq!(
            ready.iter().map(|g| carried_contents(&g.templates)).collect::<Vec<_>>(),
            expected[..ready.len()]
        );
    }

    #[rstest]
    #[case::zero_bytes(0, 1)]
    #[case::tiny_bytes(1, 1)]
    #[case::ample_bytes(usize::MAX, 3)]
    fn carried_byte_pauses_preserve_records_markers_and_membership(
        #[case] allowance: usize,
        #[case] first_count: usize,
        #[values(0, usize::MAX)] parking: usize,
    ) {
        let (mut joiner, expected) = parked_carried(parking, 8);
        joiner.readback_budget = allowance;
        let mark = joiner.taken;
        let counts = joiner.counts();
        let mut seen = 0;
        while seen < expected.len() {
            let (ready, carried) = joiner.take_ready_unstamped(3).unwrap();
            assert_eq!(ready.len(), first_count.min(expected.len() - seen));
            assert_eq!(carried.len(), ready.len());
            for (offset, (g, stamp)) in ready.iter().zip(&carried).enumerate() {
                assert_eq!(carried_contents(&g.templates), expected[seen + offset]);
                assert_eq!((stamp.group, stamp.own), (offset, 12));
                assert_eq!(g.mi_base, Some(u64::try_from(seen + offset).unwrap()));
                assert_eq!(g.input_record_count, 0);
                assert_eq!(g.too_long_to_correct, 0);
            }
            seen += ready.len();
            assert_eq!(joiner.readback_admissions, seen);
            if seen < expected.len() {
                assert_eq!(joiner.taken, mark, "a pause cannot consume the marker");
                assert!(joiner.carried_marks.contains_key(&mark));
            }
            let mut candidates = Vec::new();
            joiner
                .set_aside
                .far_ends_on(1, i32::MIN, i32::MAX, |id, _, _| {
                    candidates.push(id);
                    Ok(())
                })
                .unwrap();
            candidates.sort_unstable();
            assert_eq!(
                candidates,
                (seen..8).map(|i| (1u64 << 63) | u64::try_from(i).unwrap()).collect::<Vec<_>>()
            );
            assert_eq!(joiner.counts(), counts);
        }
        assert!(joiner.take_ready_unstamped(3).unwrap().0.is_empty());
        assert!(joiner.carried_marks.is_empty());
        assert_eq!(joiner.taken, mark + 1);
        if allowance <= 1 {
            assert!(joiner.peak_readback_owned < if parking == 0 { 150_000 } else { 300_000 });
        }
    }

    #[rstest]
    #[case::one_at_limit(1, 0, 1)]
    #[case::one_oversized(1, 1, 1)]
    #[case::two_at_limit(2, 0, 2)]
    #[case::two_below_limit(2, 1, 1)]
    #[case::three_at_limit(3, 0, 3)]
    fn carried_admission_counts_output_capacity_at_the_byte_boundary(
        #[case] groups: usize,
        #[case] deficit: usize,
        #[case] expected_count: usize,
        #[values(0, usize::MAX)] parking: usize,
    ) {
        let (mut joiner, _) = parked_carried(parking, 3);
        let bound = joiner.set_aside.front_readback_bound(1, None).unwrap().unwrap();
        let containers = decoded_vec_bytes::<FilteredPositionGroup>(groups)
            + decoded_vec_bytes::<CarriedStamp>(groups);
        joiner.readback_budget = bound * groups + containers - deficit;
        let ready = joiner.take_ready_unstamped(3).unwrap().0;
        assert_eq!(ready.len(), expected_count);
        assert_eq!(joiner.readback_admissions, expected_count);
        assert!(joiner.peak_readback_owned <= bound * groups + containers);
    }

    #[rstest]
    #[case::single(1)]
    #[case::small(3)]
    #[case::all(usize::MAX)]
    fn carried_partial_markers_keep_fifo_identity_and_ordinary_order(
        #[case] demand: usize,
        #[values(0, usize::MAX)] allowance: usize,
    ) {
        let (mut joiner, original) = parked_carried_unmarked(0, 4);
        joiner.readback_budget = allowance;
        joiner.write_set_aside(1, Some((1, 0, 0))).unwrap();
        let ordinary_id = joiner.next_id();
        let ordinary = pairs("ordinary", 1, "GGGG", 1000, 1100);
        let ordinary_expected = carried_contents(&ordinary.templates);
        joiner.push(ordinary_id, ordinary, None).unwrap();
        joiner.write_set_aside(1, None).unwrap();
        let tail_id = joiner.next_id();
        let tail = group(
            GroupKey::default(),
            vec![Template::from_records(vec![read("unmapped", 4, -1, -1, None)]).unwrap()],
        );
        let tail_expected = carried_contents(&tail.templates);
        joiner.push(tail_id, tail, None).unwrap();
        let mut expected = original[..2].to_vec();
        expected.push(ordinary_expected);
        expected.extend_from_slice(&original[2..]);
        expected.push(tail_expected);
        let mut actual = Vec::new();
        while joiner.has_ready().unwrap() {
            let (ready, stamps) = joiner.take_ready_unstamped(demand).unwrap();
            for (i, g) in ready.iter().enumerate() {
                let carried = stamps.iter().find(|s| s.group == i).map(|s| s.own);
                let offset = actual.len();
                assert_eq!(carried, if offset == 2 || offset == 5 { None } else { Some(12) });
                actual.push(carried_contents(&g.templates));
            }
        }
        assert_eq!(actual, expected);
        assert_eq!(joiner.taken, 4);
        assert!(joiner.carried_marks.is_empty());
        assert_eq!(joiner.readback_admissions, 4);
    }

    #[test]
    fn carried_output_refusal_stops_further_readback_until_retry() {
        use crate::pipeline::core::step::InputHandle;
        use fgumi_pipeline_core::testing::StepProbe;

        let (joiner, expected) = parked_carried(0, 4);
        let mut step = JoinHalfMapped {
            joiner,
            counts: Arc::new(parking_lot::Mutex::new(JoinCounts::default())),
            next_ordinal: 0,
            held: HeldSlot::new(),
            input_done: false,
            output_byte_limit: 1,
        };
        let mut probe = StepProbe::new(&step);
        let output = probe.take_output::<BatchedPendingPositionGroups>(0);
        probe.close_input();
        assert_eq!(probe.try_run(&mut step).unwrap(), StepOutcome::Progress);
        assert_eq!(probe.try_run(&mut step).unwrap(), StepOutcome::Progress);
        assert!(step.held.is_held());
        assert_eq!(step.joiner.readback_admissions, 2);
        assert_eq!(probe.try_run(&mut step).unwrap(), StepOutcome::Contention);
        assert_eq!(step.joiner.readback_admissions, 2, "refusal cannot prefetch another family");
        let mut actual = Vec::new();
        let mut serials = Vec::new();
        let mut finished = false;
        for _ in 0..16 {
            while let Some(batch) = output.pop() {
                serials.push(batch.batch_serial);
                actual.extend(batch.groups.iter().map(|g| carried_contents(&g.templates)));
            }
            if probe.try_run(&mut step).unwrap() == StepOutcome::Finished {
                finished = true;
                break;
            }
        }
        assert!(finished);
        assert_eq!(actual, expected);
        assert_eq!(serials, (0..u64::try_from(serials.len()).unwrap()).collect::<Vec<_>>());
        assert_eq!(step.joiner.readback_admissions, 4);
        assert!(!step.held.is_held());
        assert!(step.joiner.carried_marks.is_empty());
    }

    #[rstest]
    #[case::caller_pause(usize::MAX, 1)]
    #[case::byte_pause(0, 3)]
    fn an_unrequested_corrupt_carried_copy_is_not_decoded(
        #[case] allowance: usize,
        #[case] demand: usize,
    ) {
        let (mut joiner, expected) = parked_carried(0, 3);
        joiner.readback_budget = allowance;
        joiner.set_aside.corrupt_copy((1 << 63) | 1);
        let (first, _) = joiner.take_ready_unstamped(demand).unwrap();
        assert_eq!(first.len(), 1);
        assert_eq!(carried_contents(&first[0].templates), expected[0]);
        assert_eq!(joiner.readback_admissions, 1);
        assert_eq!(
            joiner.take_ready_unstamped(demand).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(joiner.readback_admissions, 2);
    }

    #[rstest]
    #[case::zero_allowance(0)]
    #[case::largest_allowance(usize::MAX)]
    fn saturated_carried_bounds_never_use_the_progress_exception(#[case] allowance: usize) {
        let (mut joiner, _) = parked_carried(0, 3);
        joiner.readback_budget = allowance;
        joiner.set_aside.saturate_copy_bound(1 << 63);
        let first = joiner.set_aside.front_readback_bound(1, None).unwrap();
        assert_eq!(first, Some(usize::MAX));
        assert!(joiner.take_ready_unstamped(0).unwrap().0.is_empty());
        assert_eq!(joiner.take_ready_unstamped(1).unwrap_err().kind(), io::ErrorKind::InvalidData);
        assert_eq!(joiner.readback_admissions, 0);
        assert_eq!(joiner.set_aside.front_readback_bound(1, None).unwrap(), first);
        assert!(!joiner.set_aside.is_empty());
        assert!(joiner.carried_marks.contains_key(&joiner.taken));
    }

    /// A half-mapped template `name` with R1 mapped forward at 0-based `pos`, stamped with the
    /// "first" `tc`.
    fn head_at(name: &str, umi: &str, pos: i32) -> Template {
        let mut template = half_template(name, Some(umi), pos, false, false);
        set_tc(&mut template, &TemplateCoordinateTag::one_primary_first((0, pos + 1, false)))
            .unwrap();
        template
    }

    /// Whether every record of `groups`, in order, keys at or after the one before it as
    /// `fgumi sort --order template-coordinate` keys them: the output is in that order.
    fn in_sort_order(groups: &[ProcessedPositionGroup]) -> bool {
        let (lookup, hasher) =
            (fgumi_sort::LibraryLookup::from_header(&Header::default()), fgumi_sort::cb_hasher());
        let keys: Vec<fgumi_sort::TemplateKey> = groups
            .iter()
            .flat_map(|g| g.templates.iter().flat_map(Template::records))
            .map(|r| {
                fgumi_sort::extract_template_key_inline(
                    r.as_ref(),
                    &lookup,
                    None,
                    &hasher,
                    fgumi_sort::TidLayout::Narrow,
                )
            })
            .collect();
        keys.windows(2).all(|w| w[0].core_cmp(&w[1]) != std::cmp::Ordering::Greater)
    }

    /// On a contig without pairs, the last head template and a fragment at its end form one
    /// position group. The head template is held all the same, resolves unjoined and is written
    /// as a leftover ahead of the fragment, in a group of its own, so the output stays in
    /// template-coordinate order and nothing is counted late.
    #[rstest]
    fn a_head_template_sharing_its_end_with_a_fragment_is_held(
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        let mut joiner = joiner(budget);
        let h0 = head_at("h0", "AAAA", 50);
        joiner.add(group(GroupKey::single(0, 51, 0, 0, 0, 0), vec![h0])).unwrap();
        let h = head_at("h", "AAAA", 100);
        let f = Template::from_records(vec![read("f", 0, 100, -1, Some("AAAA"))]).unwrap();
        joiner.add(group(GroupKey::single(0, 101, 0, 0, 0, 0), vec![h, f])).unwrap();
        joiner.finish().unwrap();
        let ready = take_finished(&mut joiner, usize::MAX);
        let groups: Vec<Vec<String>> = ready
            .iter()
            .filter(|g| !g.templates.is_empty())
            .map(|g| {
                g.templates.iter().map(|t| String::from_utf8_lossy(t.name()).into_owned()).collect()
            })
            .collect();
        assert_eq!(groups, [vec!["h0"], vec!["h"], vec!["f"]]);
        assert!(in_sort_order(&ready));
        let counts = joiner.counts();
        assert_eq!((counts.seen, counts.no_match, counts.late), (2, 2, 0));
    }

    /// A lone read stamped "first" that is not half-mapped (the unmapped read of a template whose
    /// mapped read was removed after stamping, kept by `--allow-unmapped`) sorts among the head
    /// groups. It is deferred to the tail as a lone mate rather than taken as a tail group, so the
    /// head goes on: the held template before it still joins the pair after it. Not being
    /// half-mapped, it is not counted.
    #[rstest]
    fn a_lone_unmapped_read_stamped_first_does_not_end_the_head(
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        let mut joiner = joiner(budget);
        let h = head_at("h", "AAAA", 500);
        joiner.add(group(GroupKey::single(0, 501, 0, 0, 0, 0), vec![h])).unwrap();
        let mut lone =
            Template::from_records(vec![read("lone", 0x85, 599, 599, Some("CCCC"))]).unwrap();
        set_tc(&mut lone, &TemplateCoordinateTag::one_primary_first((0, 600, false))).unwrap();
        joiner.add(group(GroupKey::single(0, 600, 0, 0, 0, 0), vec![lone])).unwrap();
        joiner.add(pairs("p", 1, "AAAA", 501, 701)).unwrap();
        joiner.finish().unwrap();
        let ready = take_finished(&mut joiner, usize::MAX);
        let written: Vec<String> = ready
            .iter()
            .flat_map(|g| g.templates.iter())
            .map(|t| String::from_utf8_lossy(t.name()).into_owned())
            .collect();
        // `h` in the molecule of `p0`, ordered by name there.
        assert_eq!(written, ["h", "p0", "lone"]);
        let counts = joiner.counts();
        assert_eq!((counts.seen, counts.joined_lower, counts.late), (1, 1, 0), "{counts:?}");
    }

    /// A held template left over takes the one-primary `tc` of its mapped read's end, read from
    /// the template, not from the key of the group it came in (position 0 here).
    #[test]
    fn a_leftover_takes_the_tc_of_its_mapped_end() {
        let mut joiner = joiner(usize::MAX);
        let mut template = half_template("h", Some("AAAA"), 700, true, false);
        for record in template.records_mut() {
            fgumi_raw_bam::remove_tag(record.as_mut_vec(), SamTag::MC);
        }
        set_tc(&mut template, &TemplateCoordinateTag::one_primary_first((0, 710, true))).unwrap();
        joiner.add(group(GroupKey::single(0, 0, 0, 0, 0, 0), vec![template])).unwrap();
        joiner.finish().unwrap();
        let ready = take_finished(&mut joiner, usize::MAX);
        let h = ready.iter().flat_map(|g| g.templates.iter()).next().expect("written");
        let expected = TemplateCoordinateTag::one_primary((0, 710, true)).to_values();
        for record in h.records() {
            let got =
                fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::aux_data_slice(record));
            assert_eq!(got, Some(expected));
        }
    }

    /// A group of pairs whose upper end a held template matches is kept until the stream passes
    /// that end, then written with the template in it. Each row of `ready` is what is written
    /// after one more group (head, `p`, `q`, `r`) and then after the end of the input, as names
    /// separated by spaces. With no memory to spare, every part spills and the output is the
    /// same.
    #[rstest]
    fn an_upper_end_match_holds_its_group(#[values(usize::MAX, 0)] budget: usize) {
        let mut joiner = joiner(budget);
        let (key, template) = head();
        let mut got = Vec::new();
        for group in [
            group(key, vec![template]),
            pairs("p", 4, "AAAA", 501, 710),
            pairs("q", 1, "CCCC", 600, 800),
            pairs("r", 1, "GGGG", 711, 900),
        ] {
            joiner.add(group).unwrap();
            got.push(names(&mut joiner));
        }
        joiner.finish().unwrap();
        got.push(names(&mut joiner));
        let expected: Vec<Vec<String>> = ["", "", "", "h p0 p1 p2 p3 q0 r0", ""]
            .iter()
            .map(|names| names.split_whitespace().map(str::to_owned).collect())
            .collect();
        assert_eq!(got, expected);
        assert_eq!(joiner.counts().joined_upper, 1);
        assert_eq!(joiner.spilled().any(), budget == 0);
    }

    /// A joined template takes its group's molecule and the "joined" form of its two-primary `tc`;
    /// a leftover takes the one-primary (`i32::MAX`) form of its end.
    #[rstest]
    #[case::joined("AAAA", [0, 501, 0, 0, 710, 1 | TemplateCoordinateTag::JOINED])]
    #[case::leftover("TTTT", TemplateCoordinateTag::one_primary((0, 710, true)).to_values())]
    fn a_resolved_template_takes_its_tc(
        #[case] umi: &str,
        #[case] tc: [i32; 6],
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        let mut joiner = joiner(budget);
        let (key, template) = head();
        joiner.add(group(key, vec![template])).unwrap();
        joiner.add(pairs("p", 1, umi, 501, 710)).unwrap();
        joiner.finish().unwrap();
        let ready = take_finished(&mut joiner, usize::MAX);
        let find = |name: &[u8]| {
            ready
                .iter()
                .enumerate()
                .find_map(|(i, g)| g.templates.iter().find(|t| t.name() == name).map(|t| (i, t)))
                .expect("written")
        };
        let ((h_group, h), (p_group, p)) = (find("h".as_bytes()), find("p0".as_bytes()));
        for record in h.records() {
            let got =
                fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::aux_data_slice(record));
            assert_eq!(got, Some(tc));
        }
        let joined = umi == "AAAA";
        assert_eq!(h_group == p_group, joined);
        if joined {
            assert_eq!(h.mi, p.mi);
        }
    }

    /// `hold_head` holds every template of a head group and clears the group's count of UMIs too
    /// long to correct: the held templates are counted where they are written.
    #[test]
    fn hold_head_holds_every_template_and_clears_too_long() {
        let mut joiner = joiner(usize::MAX);
        let (key, template) = head();
        let mut head_group = group(key, vec![template]);
        head_group.too_long_to_correct = 5;
        joiner.hold_head(&mut head_group).unwrap();
        assert_eq!((head_group.templates.len(), head_group.too_long_to_correct), (0, 0));
    }

    /// Many groups and held templates over several contigs give the same output, group by group,
    /// whatever the budget: with none, every part (held keys and records, pending groups,
    /// leftovers) spills.
    #[test]
    fn the_output_does_not_depend_on_the_budget() {
        fn content(template: &Template) -> Vec<Vec<u8>> {
            template
                .records()
                .iter()
                .map(|record| {
                    let mut bytes = record.as_ref().to_vec();
                    fgumi_raw_bam::remove_tag(&mut bytes, SamTag::MI);
                    fgumi_raw_bam::remove_tag(&mut bytes, SamTag::TC);
                    bytes
                })
                .collect()
        }
        let run = |budget: usize| {
            let mut expected = Vec::new();
            let mut emitted = Vec::new();
            let mut joiner = joiner(budget);
            let mut out: Vec<Vec<(String, MoleculeId)>> = Vec::new();
            let take = |joiner: &mut Joiner,
                        out: &mut Vec<Vec<(String, MoleculeId)>>,
                        emitted: &mut Vec<Vec<u8>>| {
                let groups = take_finished(joiner, 3);
                for group in &groups {
                    emitted.extend(group.templates.iter().flat_map(content));
                    out.push(
                        group
                            .templates
                            .iter()
                            .map(|t| (String::from_utf8_lossy(t.name()).into_owned(), t.mi))
                            .collect(),
                    );
                }
                groups.len()
            };
            for contig in 0..2 {
                let mut heads = Vec::new();
                for i in 0..60 {
                    let pos = 700 + 5 * i32::try_from(i % 12).unwrap();
                    let umi = ["AAAA", "CCCC", "GGGG"][i % 3];
                    let mut template =
                        half_template(&format!("h{contig}.{i}"), Some(umi), pos, true, true);
                    set_tc(
                        &mut template,
                        &TemplateCoordinateTag::one_primary_first((contig, pos + 10, true)),
                    )
                    .unwrap();
                    expected.extend(content(&template));
                    heads.push((GroupKey::single(contig, pos + 10, 1, 0, 0, 0), template));
                }
                heads.sort_by_key(|(key, _)| key.pos1);
                for (key, template) in heads {
                    joiner.add(group(key, vec![template])).unwrap();
                    take(&mut joiner, &mut out, &mut emitted);
                }
                for i in 0..40 {
                    let lower = 500 + 5 * i;
                    let upper = if i < 12 { 710 + 5 * i } else { 900 + i };
                    let umi = ["AAAA", "CCCC", "TTTT"][usize::try_from(i % 3).unwrap()];
                    let mut g = pairs(&format!("p{contig}.{i}."), 2, umi, lower, upper);
                    g.key.ref_id1 = contig;
                    g.key.ref_id2 = contig;
                    expected.extend(g.templates.iter().flat_map(content));
                    joiner.add(g).unwrap();
                    take(&mut joiner, &mut out, &mut emitted);
                }
            }
            joiner.finish().unwrap();
            while take(&mut joiner, &mut out, &mut emitted) > 0 {}
            expected.sort();
            emitted.sort();
            assert_eq!(emitted, expected, "budget {budget}");
            (out, joiner.counts(), joiner.spilled())
        };
        let (in_memory, counts, spilled) = run(usize::MAX);
        assert!(!spilled.any());
        assert!(counts.joined_upper > 0, "{counts:?}");
        let (on_disk, disk_counts, spilled) = run(0);
        assert!(spilled.records > 0 && spilled.queued > 0 && spilled.runs > 0, "{spilled:?}");
        assert_eq!((on_disk, disk_counts), (in_memory, counts));
    }

    /// A distant upper-end match blocks the FIFO while later groups accumulate resolved copies.
    #[rstest]
    #[case::groups_32(32)]
    #[case::groups_256(256)]
    fn ordinary_attachments_stay_bounded_behind_a_blocked_fifo(#[case] n: i32) {
        const RUN_FLOOR: usize = 256;
        fn content(template: &Template) -> Vec<Vec<u8>> {
            template
                .records()
                .iter()
                .map(|r| {
                    let mut bytes = r.as_ref().to_vec();
                    fgumi_raw_bam::remove_tag(&mut bytes, SamTag::MI);
                    fgumi_raw_bam::remove_tag(&mut bytes, SamTag::TC);
                    bytes
                })
                .collect()
        }

        let mut joiner = joiner(0);
        joiner.joins.set_run_floor(RUN_FLOOR);
        let far = 1000 + n * 20;
        let mut expected = std::collections::BTreeMap::new();
        let mut heads = Vec::new();
        for i in 0..n {
            let lower = 101 + i * 20;
            for suffix in ["a", "b"] {
                let name = format!("h{i}{suffix}");
                let template = head_at(&name, "AAAA", lower - 1);
                expected.insert(name, content(&template));
                heads.push((GroupKey::single(0, lower, 0, 0, 0, 0), template));
            }
            let name = format!("h{i}u");
            let mut template = half_template(&name, Some("AAAA"), lower, true, true);
            set_tc(&mut template, &TemplateCoordinateTag::one_primary_first((0, lower + 10, true)))
                .unwrap();
            expected.insert(name, content(&template));
            heads.push((GroupKey::single(0, lower + 10, 1, 0, 0, 0), template));
        }
        let mut blocked = half_template("blocked-copy", Some("CCCC"), far - 10, true, true);
        set_tc(&mut blocked, &TemplateCoordinateTag::one_primary_first((0, far, true))).unwrap();
        expected.insert("blocked-copy".to_owned(), content(&blocked));
        heads.push((GroupKey::single(0, far, 1, 0, 0, 0), blocked));
        for (key, template) in heads {
            joiner.add(group(key, vec![template])).unwrap();
            assert!(joiner.take_ready(1).unwrap().iter().all(|g| g.templates.is_empty()));
        }
        let first = pairs("blocked-pair", 1, "CCCC", 11, far);
        expected.insert("blocked-pair0".to_owned(), content(&first.templates[0]));
        joiner.add(first).unwrap();
        let mut peak = 0;
        for i in 0..=n {
            let lower = 101 + i * 20;
            let pair = pairs(&format!("p{i}."), 1, "AAAA", lower, lower + 10);
            expected.insert(format!("p{i}.0"), content(&pair.templates[0]));
            joiner.add(pair).unwrap();
            assert!(joiner.take_ready(1).unwrap().is_empty(), "the distant head still blocks");
            let bytes = joiner.joins.peak_tree_bytes();
            peak = peak.max(bytes);
        }
        assert_eq!(joiner.peak_set_aside_copies(), 0);
        assert_eq!(
            joiner.counts(),
            JoinCounts {
                seen: (3 * n + 1).try_into().unwrap(),
                joined_lower: (2 * n).try_into().unwrap(),
                joined_upper: n.try_into().unwrap(),
                ..JoinCounts::default()
            }
        );
        assert!(
            peak <= RUN_FLOOR + 3 * sorted_node_bound::<JoinKey, Join>(),
            "ordinary metadata grows behind the blocked FIFO: {peak}"
        );
        let before = joiner.joins.entries_read();
        joiner.finish().unwrap();
        let mut actual = std::collections::BTreeMap::new();
        let mut order = Vec::new();
        loop {
            let ready = joiner.take_ready(3).unwrap();
            if ready.is_empty() {
                break;
            }
            for group in ready {
                if group.templates.is_empty() {
                    continue;
                }
                let names: Vec<_> = group
                    .templates
                    .iter()
                    .map(|t| String::from_utf8_lossy(t.name()).into_owned())
                    .collect();
                let ordinal = i32::try_from(order.len()).unwrap();
                let lower = if ordinal == 0 { 11 } else { 101 + (ordinal - 1) * 20 };
                let upper = if ordinal == 0 { far } else { lower + 10 };
                assert_eq!(group.key, GroupKey::paired(0, lower, 0, 0, upper, 1, 0, 0, 0));
                assert_eq!(group.mi_base, Some(u64::try_from(ordinal).unwrap()));
                order.push(names);
                let molecule = group.templates[0].mi;
                for (i, template) in group.templates.iter().enumerate() {
                    assert_eq!(template.mi, molecule);
                    if i > 0 {
                        let expected_tc =
                            [0, lower, 0, 0, upper, 1 | TemplateCoordinateTag::JOINED];
                        for record in template.records() {
                            assert_eq!(
                                fgumi_raw_bam::read_tc_template_coordinate(
                                    fgumi_raw_bam::aux_data_slice(record)
                                ),
                                Some(expected_tc)
                            );
                        }
                    }
                    assert!(
                        actual
                            .insert(
                                String::from_utf8_lossy(template.name()).into_owned(),
                                content(template)
                            )
                            .is_none()
                    );
                }
            }
        }
        let mut expected_order = vec![vec!["blocked-pair0".to_owned(), "blocked-copy".to_owned()]];
        expected_order.extend((0..n).map(|i| {
            vec![format!("p{i}.0"), format!("h{i}a"), format!("h{i}b"), format!("h{i}u")]
        }));
        expected_order.push(vec![format!("p{n}.0")]);
        assert_eq!(order, expected_order);
        assert_eq!(actual, expected, "complete independently generated record content inventory");
        assert_eq!(
            actual.values().map(Vec::len).sum::<usize>(),
            usize::try_from(8 * n + 6).unwrap()
        );
        assert!(joiner.joins.is_empty());
        assert_eq!(joiner.joins.merge_width(), 8);
        let reads = joiner.joins.entries_read() - before;
        // Measured over the final drain, after the runs are written. Each `pop_while` rebuilds
        // its heap by reading the head of every live run and reads about two entries for each
        // entry it pops. That is 43.3 reads per group at 32 groups and 43.2 at 256, flat across
        // the sizes; the bound is 56 per group. A probe that re-reads the whole attachment
        // history for each chunk reads about 1,585 per group at 256 groups and fails it.
        assert!(
            reads <= u64::try_from(n).unwrap() * 56,
            "sequential consumption, not history rescans: {reads}"
        );
        assert_eq!(
            joiner.counts(),
            JoinCounts {
                seen: (3 * n + 1).try_into().unwrap(),
                joined_lower: (2 * n).try_into().unwrap(),
                joined_upper: (n + 1).try_into().unwrap(),
                ..JoinCounts::default()
            }
        );
    }

    /// A later retirement lookup must not replace an earlier failure while offering a candidate.
    #[rstest]
    #[case::both_faults(
        true, true, Some((io::ErrorKind::InvalidData, "a half-mapped join spill file is damaged")),
        0,
    )]
    #[case::candidate_only(
        true, false, Some((io::ErrorKind::InvalidData, "a half-mapped join spill file is damaged")),
        0,
    )]
    #[case::retirement_only(false, true, Some((io::ErrorKind::Other, "retirement read failed")), 1)]
    #[case::normal(false, false, None, 2)]
    fn far_end_offers_preserve_the_first_io_error(
        #[case] candidate_fault: bool,
        #[case] retirement_fault: bool,
        #[case] expected_error: Option<(io::ErrorKind, &str)>,
        #[case] expected_retirement_reads: u64,
    ) {
        let mut joiner = joiner(0);
        let mut later = Vec::new();
        for i in 0..11 {
            // Ids 0 and 2 remain live on contig 4. Eight intervening ids retire on contig 2,
            // merging into an id range that contains 2 but excludes 0. Id 10 keeps contig 2 open.
            let (tid, pos) = match i {
                0 => (4, 900),
                2 => (4, 910),
                _ => (2, 500),
            };
            let template = cross_pair_template(
                &format!("p{i}"),
                "AAAA",
                MoleculeId::Single(0),
                (0, 100 + i),
                (tid, pos),
            );
            let id = joiner.set_aside.new_id();
            if tid == 4 {
                later.push(id);
            }
            joiner
                .set_aside
                .insert(
                    id,
                    group(GroupKey::paired(0, 100 + i, 0, tid, pos, 1, 0, 0, 0), vec![template]),
                    (u64::try_from(i).unwrap(), 0, 0),
                )
                .unwrap();
        }
        assert!(joiner.set_aside.schedule_through(2, None).unwrap());
        assert_eq!(joiner.set_aside.drain(2, None, 8).unwrap().len(), 8);
        let retirement_reads_before = joiner.set_aside.retirement_entries_read();
        for pos in [900, 910] {
            let template =
                half_template_on(&format!("h{pos}"), Some("AAAA"), (4, pos - 10), true, true);
            joiner.block.hold(4, template, &GroupKey::single(4, pos, 1, 0, 0, 0)).unwrap();
        }
        if candidate_fault {
            joiner.block.corrupt_held_keys();
        }
        if retirement_fault {
            joiner.set_aside.fail_retirement_reads("retirement read failed");
        }
        let held_reads_before = joiner.block.held_key_entries_read();
        let result = joiner.offer_far_ends(4, 911);
        assert_eq!(
            result.as_ref().err().map(|error| (error.kind(), error.to_string())),
            expected_error.map(|(kind, message)| (kind, message.to_owned())),
        );
        assert_eq!(
            joiner.set_aside.retirement_entries_read() - retirement_reads_before,
            expected_retirement_reads
        );
        if candidate_fault {
            assert_eq!(
                joiner.block.held_key_entries_read() - held_reads_before,
                1,
                "only the first offer is attempted"
            );
        }
        if expected_error.is_none() {
            let resolved = joiner.block.finish_contig(2).unwrap();
            assert_eq!(
                resolved.iter().map(|r| r.joined).collect::<Vec<_>>(),
                later.into_iter().map(|id| Some((id, MoleculeId::Single(0)))).collect::<Vec<_>>(),
            );
        }
    }

    /// Nonmonotone target ids retain each target's arrival order across bounded drain chunks.
    #[rstest]
    #[case::disk(0)]
    #[case::memory(usize::MAX)]
    fn ordinary_attachment_order_survives_chunks_and_empty_gaps(#[case] budget: usize) {
        let mut joiner = joiner(usize::MAX);
        joiner.joins = SortedSpill::new(joiner.dir.clone(), budget);
        joiner.joins.set_run_floor(1024);
        for i in 0..5 {
            let id = joiner.next_id();
            joiner
                .push(
                    id,
                    pairs(&format!("p{i}."), 1, "AAAA", 101 + i * 20, 111 + i * 20),
                    Some(1000),
                )
                .unwrap();
        }
        for sequence in 0..205 {
            for id in [3, 1] {
                let template = head_at(&format!("c{id}.{sequence}"), "AAAA", 100);
                let template = joiner.block.park(template).unwrap();
                assert!(!template.is_on_disk(), "metadata spilling must harden resident records");
                let molecule =
                    if sequence % 2 == 0 { MoleculeId::PairedA(7) } else { MoleculeId::PairedB(7) };
                joiner
                    .place(vec![Resolved {
                        template,
                        key: GroupKey::default(),
                        joined: Some((id, molecule)),
                    }])
                    .unwrap();
            }
        }
        assert!(joiner.take_ready(1).unwrap().is_empty());
        joiner.released_before = joiner.next_id;
        for id in 0..5 {
            let ready = joiner.take_ready(1).unwrap();
            assert_eq!(ready.len(), 1);
            let templates = &ready[0].templates;
            let mut expected = vec![format!("p{id}.0")];
            if id == 1 || id == 3 {
                expected.extend((0..205).map(|s| format!("c{id}.{s}")));
            }
            assert_eq!(
                templates
                    .iter()
                    .map(|t| String::from_utf8_lossy(t.name()).into_owned())
                    .collect::<Vec<_>>(),
                expected
            );
            for (i, template) in templates.iter().enumerate().skip(1) {
                let molecule =
                    if i % 2 == 1 { MoleculeId::PairedA(7) } else { MoleculeId::PairedB(7) };
                assert_eq!(template.mi, molecule);
                for record in template.records() {
                    assert_eq!(
                        fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::aux_data_slice(
                            record
                        )),
                        Some([
                            0,
                            101 + id * 20,
                            0,
                            0,
                            111 + id * 20,
                            1 | TemplateCoordinateTag::JOINED
                        ])
                    );
                }
            }
        }
        assert!(joiner.take_ready(1).unwrap().is_empty());
        assert!(joiner.joins.is_empty());
        assert_eq!(joiner.next_join, 410);
        assert_eq!(joiner.peak_join_chunk_bytes, JOIN_CHUNK * size_of::<(JoinKey, Join)>());
    }

    /// Empty carried markers consume FIFO ids without consuming the next ordinary attachment.
    #[rstest]
    #[case::disk(0)]
    #[case::memory(usize::MAX)]
    fn ordinary_attachments_survive_adjacent_carried_markers(#[case] budget: usize) {
        let mut joiner = joiner(budget);
        for id in 0..5 {
            assert_eq!(joiner.next_id(), id);
            let group = if id == 1 || id == 2 {
                joiner.carried_marks.insert(id, (i32::try_from(id).unwrap(), None));
                group(GroupKey::default(), Vec::new())
            } else {
                pairs(&format!("p{id}."), 1, "AAAA", 101, 111)
            };
            joiner.push(id, group, None).unwrap();
        }
        for id in [3, 0] {
            let template = joiner.block.park(head_at(&format!("h{id}"), "AAAA", 100)).unwrap();
            joiner
                .place(vec![Resolved {
                    template,
                    key: GroupKey::default(),
                    joined: Some((id, MoleculeId::Single(id))),
                }])
                .unwrap();
        }
        for (id, expected) in [(0, vec!["p0.0", "h0"]), (3, vec!["p3.0", "h3"]), (4, vec!["p4.0"])]
        {
            let ready = joiner.take_ready(1).unwrap();
            assert_eq!(ready.len(), 1);
            assert_eq!(
                ready[0]
                    .templates
                    .iter()
                    .map(|t| String::from_utf8_lossy(t.name()).into_owned())
                    .collect::<Vec<_>>(),
                expected
            );
            assert_eq!(joiner.taken, id + 1);
            assert_eq!(ready[0].mi_base, Some(if id == 0 { 0 } else { id - 2 }));
        }
        assert!(joiner.take_ready(1).unwrap().is_empty());
        assert!(joiner.joins.is_empty());
        assert!(joiner.carried_marks.is_empty());
    }

    #[rstest]
    #[case::emitted(0, 1, 2)]
    #[case::not_reserved(2, 0, 2)]
    fn ordinary_attachments_reject_nonpending_ids(
        #[case] id: u64,
        #[case] taken: u64,
        #[case] next: u64,
    ) {
        let mut joiner = joiner(0);
        joiner.taken = taken;
        joiner.next_id = next;
        let template = joiner.block.park(head_at("h", "AAAA", 100)).unwrap();
        let error = joiner
            .place(vec![Resolved {
                template,
                key: GroupKey::default(),
                joined: Some((id, MoleculeId::Single(0))),
            }])
            .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(joiner.joins.is_empty());
    }

    #[test]
    fn ordinary_attachment_sequence_overflow_fails_before_append() {
        let mut joiner = joiner(0);
        joiner.next_id();
        joiner.next_join = u64::MAX;
        let template = joiner.block.park(head_at("h", "AAAA", 100)).unwrap();
        let error = joiner
            .place(vec![Resolved {
                template,
                key: GroupKey::default(),
                joined: Some((0, MoleculeId::Single(0))),
            }])
            .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::Other);
        assert!(error.to_string().contains("attachment sequence"));
        assert_eq!(joiner.next_join, u64::MAX);
        assert!(joiner.joins.is_empty());
    }

    #[rstest]
    #[case::metadata_append(false)]
    #[case::payload_harden(true)]
    fn ordinary_attachment_write_errors_reach_the_caller(#[case] harden: bool) {
        let mut joiner = joiner(usize::MAX);
        joiner.next_id();
        let file = tempfile::NamedTempFile::new().unwrap();
        let bad_dir = SpillDir::new(vec![file.path().join("spill")]);
        if harden {
            *joiner.block.records() =
                crate::half_mapped::spill::RecordSpill::new(bad_dir, usize::MAX);
            joiner.joins = SortedSpill::new(joiner.dir.clone(), 0);
        } else {
            joiner.joins = SortedSpill::new(bad_dir, 0);
        }
        let template = joiner.block.park(head_at("h", "AAAA", 100)).unwrap();
        assert!(!template.is_on_disk(), "spilling metadata must harden resident payloads");
        let error = joiner
            .place(vec![Resolved {
                template,
                key: GroupKey::default(),
                joined: Some((0, MoleculeId::Single(0))),
            }])
            .unwrap_err();
        assert!(matches!(error.kind(), io::ErrorKind::NotADirectory | io::ErrorKind::Other));
    }

    #[rstest]
    #[case::metadata_read(true)]
    #[case::payload_read(false)]
    fn ordinary_attachment_read_errors_reach_the_caller(#[case] metadata: bool) {
        let mut joiner = joiner(0);
        let id = joiner.next_id();
        joiner.push(id, pairs("p", 1, "AAAA", 101, 111), None).unwrap();
        let template = joiner.block.park(head_at("h", "AAAA", 100)).unwrap();
        joiner
            .place(vec![Resolved {
                template,
                key: GroupKey::default(),
                joined: Some((id, MoleculeId::Single(0))),
            }])
            .unwrap();
        if metadata {
            joiner.joins.fail_run_reads("attachment read failed");
        } else {
            *joiner.block.records() =
                crate::half_mapped::spill::RecordSpill::new(joiner.dir.clone(), 0);
        }
        let error = joiner.take_ready(1).expect_err("attachment reads are fallible");
        if metadata {
            assert_eq!(error.to_string(), "attachment read failed");
        } else {
            assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        }
    }

    #[rstest]
    #[case::stale(1, false)]
    #[case::carried_marker(0, true)]
    fn ordinary_attachment_events_cannot_be_silently_skipped(
        #[case] front: u64,
        #[case] marker: bool,
    ) {
        let mut joiner = joiner(0);
        joiner.taken = front;
        joiner.push(front, pairs("p", 1, "AAAA", 101, 111), None).unwrap();
        if marker {
            joiner.carried_marks.insert(front, (0, None));
        }
        let template = joiner.block.park(head_at("h", "AAAA", 100)).unwrap();
        joiner
            .joins
            .insert((0, 0), Join { template, molecule: MoleculeId::Single(0) }, |_| Ok(()))
            .unwrap();
        let error = joiner.take_ready(1).expect_err("invalid attachment target");
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
    }

    #[rstest]
    #[case::zero(0)]
    #[case::one_mebibyte(1 << 20)]
    fn ordinary_attachment_capacity_includes_production_allowances(#[case] budget: usize) {
        let share = JoinShares::of(budget).joins;
        let bound = SortedSpill::<JoinKey, Join>::candidate_capacity_bound(share, 1 << 20, 1 << 20)
            + JOIN_CHUNK * size_of::<(JoinKey, Join)>();
        assert!(bound < 27 * (1 << 20));
    }

    /// Cross-first groups accumulate candidates without attaching copies until ordinary pairs
    /// have passed their positions, even when the caller continuously drains ready output.
    #[rstest]
    #[case::slots_32(32)]
    #[case::slots_256(256)]
    fn candidate_storage_is_bounded_before_cross_copies_attach(#[case] n: u32) {
        const RUN_FLOOR: usize = 256;
        fn inventory(template: &Template) -> Vec<Vec<u8>> {
            template
                .records()
                .iter()
                .map(|r| {
                    let mut record = r.as_ref().to_vec();
                    fgumi_raw_bam::remove_tag(&mut record, SamTag::MI);
                    fgumi_raw_bam::remove_tag(&mut record, SamTag::TC);
                    record
                })
                .collect()
        }

        let mut joiner = joiner(0);
        joiner.block.candidate_run_floor(RUN_FLOOR);
        let mut expected = Vec::new();
        let mut actual = Vec::new();
        for i in 0..n {
            let pos = 501 + i32::try_from(i).unwrap();
            let template = head_at(&format!("h{i}"), "AAAA", pos - 1);
            expected.extend(inventory(&template));
            joiner.add(group(GroupKey::single(0, pos, 0, 0, 0, 0), vec![template])).unwrap();
            assert!(take_finished(&mut joiner, 1).iter().all(|g| g.templates.is_empty()));
        }
        for i in 0..n {
            let pos = 501 + i32::try_from(i).unwrap();
            let key = GroupKey::paired(0, pos, 0, 1, pos + 100, 1, 0, 0, 0);
            let mut template = cross_pair_template(
                &format!("p{i}"),
                "AAAA",
                MoleculeId::Single(0),
                (0, pos),
                (1, pos + 100),
            );
            set_tc(
                &mut template,
                &TemplateCoordinateTag::cross_first((0, pos, false), (1, pos + 100, true)),
            )
            .unwrap();
            expected.extend(inventory(&template));
            joiner.add(group(key, vec![template])).unwrap();
            assert!(take_finished(&mut joiner, 1).iter().all(|g| g.templates.is_empty()));
        }
        assert_eq!(joiner.peak_set_aside_copies(), 0, "no attachment handles at measurement");
        let tree_peak = joiner.block.candidate_tree_peak();
        assert!(
            tree_peak <= HeldBlock::candidate_tree_allowance(RUN_FLOOR),
            "candidate metadata grows with held slots: {tree_peak}"
        );
        joiner.finish().unwrap();
        let mut molecules = std::collections::BTreeMap::new();
        loop {
            let ready = take_finished(&mut joiner, 3);
            if ready.is_empty() {
                break;
            }
            assert!(in_sort_order(&ready));
            for group in ready {
                for template in group.templates {
                    assert!(
                        molecules
                            .insert(
                                String::from_utf8_lossy(template.name()).into_owned(),
                                template.mi
                            )
                            .is_none()
                    );
                    actual.extend(inventory(&template));
                }
            }
        }
        expected.sort();
        actual.sort();
        assert_eq!(actual, expected, "complete input-derived record inventory");
        assert_eq!(actual.len(), usize::try_from(n).unwrap() * 4);
        for i in 0..n {
            assert_eq!(molecules[&format!("h{i}")], molecules[&format!("p{i}")]);
        }
        assert_eq!(
            joiner.counts(),
            JoinCounts {
                seen: u64::from(n),
                joined_lower: u64::from(n),
                joined_cross: u64::from(n),
                ..JoinCounts::default()
            }
        );
    }

    /// A pair on one contig after a pair across contigs (input in another order) neither panics
    /// nor joins: the cross-contig pair ended the pairs, resolving the held template unjoined.
    #[test]
    fn a_pair_after_a_pair_across_contigs_joins_nothing() {
        let mut joiner = joiner(usize::MAX);
        let (key, template) = head();
        joiner.add(group(key, vec![template])).unwrap();
        let (key, across) = across("x0", false);
        joiner.add(group(key, vec![across])).unwrap();
        joiner.add(pairs("p", 1, "AAAA", 501, 710)).unwrap();
        joiner.finish().unwrap();
        let counts = joiner.counts();
        assert_eq!((counts.seen, counts.joined_upper, counts.no_match), (1, 0, 1));
        assert_eq!(names(&mut joiner), ["x0", "p0", "h"]);
    }

    /// The parts of the join's budget add up to the whole budget, each its share of it (the FIFO
    /// taking what the rounding leaves).
    #[rstest]
    #[case::zero(0, [0, 0, 0, 0, 0, 0, 0])]
    #[case::smaller_than_a_sixteenth(15, [1, 0, 0, 1, 0, 0, 13])]
    #[case::one_mebibyte(1 << 20, [131_072, 196_608, 65_536, 131_072, 65_536, 65_536, 393_216])]
    #[case::odd(1_000_003, [125_000, 187_500, 62_500, 125_000, 62_500, 62_500, 375_003])]
    #[case::the_largest(usize::MAX, [
        usize::MAX / 8, usize::MAX / 16 * 3, usize::MAX / 16, usize::MAX / 8, usize::MAX / 16,
        usize::MAX / 16,
        usize::MAX - usize::MAX / 8 - usize::MAX / 16 * 3 - usize::MAX / 16 - usize::MAX / 8
            - usize::MAX / 16 * 2,
    ])]
    fn the_join_shares_add_up_to_the_budget(#[case] budget: usize, #[case] parts: [usize; 7]) {
        let shares = JoinShares::of(budget);
        let got = [
            shares.keys,
            shares.records,
            shares.leftovers,
            shares.set_aside,
            shares.joins,
            shares.readback,
            shares.fifo,
        ];
        assert_eq!(got, parts);
        assert_eq!(got.iter().try_fold(0usize, |sum, part| sum.checked_add(*part)), Some(budget));
    }

    /// The group key of a pair across contigs from 501 on contig 0 to 900 on contig 1, and the
    /// pair `name`, stamped with the "cross-first" `tc` if `stamp`.
    fn across(name: &str, stamp: bool) -> (GroupKey, Template) {
        let mut template =
            cross_pair_template(name, "AAAA", MoleculeId::Single(0), (0, 501), (1, 900));
        if stamp {
            set_tc(
                &mut template,
                &TemplateCoordinateTag::cross_first((0, 501, false), (1, 900, true)),
            )
            .unwrap();
        }
        (GroupKey::paired(0, 501, 0, 1, 900, 1, 0, 0, 0), template)
    }

    /// A pair across contigs in the "cross-first" form, between the head and the pairs on one
    /// contig, ends neither: the held template still joins the pair after it.
    #[test]
    fn a_cross_first_pair_does_not_end_the_pairs() {
        let mut joiner = joiner(usize::MAX);
        let (key, template) = head();
        joiner.add(group(key, vec![template])).unwrap();
        let (key, template) = across("x0", true);
        joiner.add(group(key, vec![template])).unwrap();
        joiner.add(pairs("p", 1, "AAAA", 501, 710)).unwrap();
        joiner.finish().unwrap();
        let counts = joiner.counts();
        assert_eq!((counts.seen, counts.joined_upper, counts.no_match), (1, 1, 0));
        // The joined template is written in the pair's group, ordered among its templates; the
        // pair across contigs is set aside and written after the pairs on one contig.
        assert_eq!(names(&mut joiner), ["h", "p0", "x0"]);
    }

    /// A held template at the lower end of a pair across contigs joins it, competing with the
    /// pairs on one contig at that end: it is written in the set-aside group, which is carried to
    /// its far contig, with the group's molecule; or, when a pair on one contig there is as close,
    /// it is left over at the end of its own contig, before the carried group. The same whatever
    /// the budget, and in sort order.
    #[rstest]
    #[case::joined("GGGG", &["p0", "c", "x0"], (1, 0))]
    #[case::tie_with_a_pair_on_one_contig("AAAA", &["p0", "c", "x0"], (0, 1))]
    fn a_copy_at_the_lower_end_of_a_pair_across_contigs_joins_it(
        #[case] pair_umi: &str,
        #[case] expected: &[&str],
        #[case] (joined_lower, ambiguous): (u64, u64),
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        let mut joiner = joiner(budget);
        let copy = head_at("c", "AAAA", 500);
        joiner.add(group(GroupKey::single(0, 501, 0, 0, 0, 0), vec![copy])).unwrap();
        let (key, cross) = across("x0", true);
        joiner.add(group(key, vec![cross])).unwrap();
        joiner.add(pairs("p", 1, pair_umi, 501, 600)).unwrap();
        joiner.finish().unwrap();
        let ready = take_finished(&mut joiner, usize::MAX);
        let names: Vec<String> = ready
            .iter()
            .flat_map(|g| g.templates.iter())
            .map(|t| String::from_utf8_lossy(t.name()).into_owned())
            .collect();
        assert_eq!(names, expected);
        assert!(in_sort_order(&ready));
        let counts = joiner.counts();
        assert_eq!((counts.joined_lower, counts.ambiguous), (joined_lower, ambiguous));
        assert_eq!(counts.joined_cross, joined_lower);
        let group_of = |name: &str| {
            ready.iter().position(|g| g.templates.iter().any(|t| t.name() == name.as_bytes()))
        };
        assert_eq!(group_of("c") == group_of("x0"), joined_lower == 1);
        assert_eq!(joiner.spilled().any(), budget == 0);
    }

    /// A half-mapped template named `name` on contig `contig` whose R2 is mapped reverse with its
    /// 5' end at 1-based `end`, stamped with the "first" `tc`, and the key of its head group.
    fn head_on(name: &str, umi: &str, contig: i32, end: i32) -> (GroupKey, Template) {
        let mut template = half_template_on(name, Some(umi), (contig, end - 10), true, true);
        set_tc(&mut template, &TemplateCoordinateTag::one_primary_first((contig, end, true)))
            .unwrap();
        (GroupKey::single(contig, end, 1, 0, 0, 0), template)
    }

    /// The group of one pair named `name` on contig `contig`, R1 forward at 1-based `lower` and
    /// R2 reverse ending at `upper`, with the UMI `umi` and molecule 0.
    fn pair_on(
        name: &str,
        umi: &str,
        contig: i32,
        lower: i32,
        upper: i32,
    ) -> FilteredPositionGroup {
        let template =
            cross_pair_template(name, umi, MoleculeId::Single(0), (contig, lower), (contig, upper));
        group(GroupKey::paired(contig, lower, 0, contig, upper, 1, 0, 0, 0), vec![template])
    }

    /// The group of the pair across contigs `name` from 1-based `lower` on contig `lower.0` to
    /// `far` on contig `far.0`, with the UMI `umi`, stamped with the "cross-first" `tc` if
    /// `stamp`.
    fn across_on(
        name: &str,
        umi: &str,
        lower: (i32, i32),
        far: (i32, i32),
        stamp: bool,
    ) -> FilteredPositionGroup {
        let mut template = cross_pair_template(name, umi, MoleculeId::Single(0), lower, far);
        let key = GroupKey::paired(lower.0, lower.1, 0, far.0, far.1, 1, 0, 0, 0);
        if stamp {
            set_cross_first_tc(&mut template, &key).unwrap();
        }
        group(key, vec![template])
    }

    /// The `tc` values of every record of the template `name` in `groups`, and the index of its
    /// group.
    fn tc_and_group(groups: &[ProcessedPositionGroup], name: &str) -> (Vec<[i32; 6]>, usize) {
        groups
            .iter()
            .enumerate()
            .find_map(|(i, g)| {
                let t = g.templates.iter().find(|t| t.name() == name.as_bytes())?;
                let tcs = t
                    .records()
                    .iter()
                    .map(|r| {
                        let aux = fgumi_raw_bam::aux_data_slice(r);
                        fgumi_raw_bam::read_tc_template_coordinate(aux).expect("a tc")
                    })
                    .collect();
                Some((tcs, i))
            })
            .expect("written")
    }

    /// A copy held on the far contig of a pair across contigs, at its far end, joins it as the
    /// stream passes that end, competing with the pairs on one contig there: the molecule is
    /// written on its far contig after that contig's pairs, with the copy in it, every record in
    /// the "carried" form of `tc` (the copy's with the "joined" marker too). A pair on one contig
    /// as close at that end leaves the copy unjoined. The same whatever the budget, and in sort
    /// order.
    #[rstest]
    #[case::joined("GGGG", &["p0", "q0", "f", "x0"], (1, 1, 0))]
    #[case::tie_with_a_pair_on_one_contig("AAAA", &["p0", "q0", "x0", "f"], (0, 0, 1))]
    fn a_copy_at_the_far_end_of_a_pair_across_contigs_joins_it(
        #[case] pair_umi: &str,
        #[case] expected: &[&str],
        #[case] (joined_upper, joined_cross, ambiguous): (u64, u64, u64),
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        let mut joiner = joiner(budget);
        joiner.add(across_on("x0", "AAAA", (0, 501), (1, 900), true)).unwrap();
        let (key, copy) = head_on("f", "AAAA", 1, 900);
        joiner.add(group(key, vec![copy])).unwrap();
        joiner.add(pair_on("p0", pair_umi, 1, 800, 900)).unwrap();
        joiner.add(pair_on("q0", "TTTT", 1, 950, 1_200)).unwrap();
        joiner.finish().unwrap();
        let ready = take_finished(&mut joiner, usize::MAX);
        assert!(in_sort_order(&ready));
        let order: Vec<String> = ready
            .iter()
            .flat_map(|g| g.templates.iter())
            .map(|t| String::from_utf8_lossy(t.name()).into_owned())
            .collect();
        let joined = joined_upper == 1;
        assert_eq!(order, expected);
        let counts = joiner.counts();
        assert_eq!(
            (counts.joined_upper, counts.joined_cross, counts.ambiguous),
            (joined_upper, joined_cross, ambiguous)
        );
        let carried = TemplateCoordinateTag::from_primaries((0, 501, false), (1, 900, true))
            .to_carried_values();
        let (x_tcs, x_group) = tc_and_group(&ready, "x0");
        assert!(x_tcs.iter().all(|tc| *tc == carried), "{x_tcs:?}");
        let (f_tcs, f_group) = tc_and_group(&ready, "f");
        if joined {
            let mut joined_carried = carried;
            joined_carried[5] |= TemplateCoordinateTag::JOINED;
            assert!(f_tcs.iter().all(|tc| *tc == joined_carried), "{f_tcs:?}");
            assert_eq!(f_group, x_group);
        } else {
            let one_primary = TemplateCoordinateTag::one_primary((1, 900, true)).to_values();
            assert!(f_tcs.iter().all(|tc| *tc == one_primary), "{f_tcs:?}");
        }
        assert_eq!(joiner.spilled().any(), budget == 0);
    }

    /// Scheduling a skipped contig's carried groups must not change later matches or records,
    /// whether output is consumed immediately or waits behind the rest of an input batch.
    #[rstest]
    #[case::standard_cross_pair(
        false, vec![vec!["x0"], vec!["y0"], vec!["h"]], 6, (0, 1, 0)
    )]
    #[case::fragment_before_pair(
        true, vec![vec!["x0"], vec!["f"], vec!["h", "p0"]], 7, (1, 0, 0)
    )]
    fn lazy_drain_preserves_later_groups(
        #[case] fragment_before_pair: bool,
        #[case] expected_molecules: Vec<Vec<&str>>,
        #[case] expected_records: usize,
        #[case] expected_counts: (u64, u64, u64),
        #[values(true, false)] drain: bool,
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        let mut joiner = joiner(budget);
        joiner.add(across_on("x0", "CCCC", (0, 501), (1, 900), true)).unwrap();
        let (key, head) = head_on("h", "AAAA", 2, 710);
        joiner.add(group(key, vec![head])).unwrap();
        let mut output = Vec::new();
        if drain {
            output.extend(take_finished(&mut joiner, usize::MAX));
        }
        if fragment_before_pair {
            let fragment =
                Template::from_records(vec![read_on("f", 0, (2, 100), (2, -1), Some("GGGG"))])
                    .unwrap();
            joiner.add(group(GroupKey::single(2, 101, 0, 0, 0, 0), vec![fragment])).unwrap();
            joiner.add(pair_on("p0", "AAAA", 2, 501, 710)).unwrap();
        } else {
            joiner.add(across_on("y0", "GGGG", (2, 501), (3, 900), false)).unwrap();
        }
        joiner.finish().unwrap();
        output.extend(take_finished(&mut joiner, usize::MAX));
        let molecules: Vec<Vec<String>> = output
            .iter()
            .filter(|g| !g.templates.is_empty())
            .map(|g| {
                let mut names: Vec<_> = g
                    .templates
                    .iter()
                    .map(|t| String::from_utf8_lossy(t.name()).into_owned())
                    .collect();
                names.sort();
                names
            })
            .collect();
        assert_eq!(molecules, expected_molecules);
        let records: usize =
            output.iter().flat_map(|g| &g.templates).map(|t| t.records().len()).sum();
        assert_eq!(records, expected_records);
        let counts = joiner.counts();
        assert_eq!((counts.joined_upper, counts.no_match, counts.late), expected_counts);
    }

    /// A molecule carried to a later contig does not end the pairs of a contig in between: on
    /// input in another order, a fragment ahead of that contig's pairs leaves its held template
    /// free to join the pair after the fragment. The molecule is written on its far contig.
    #[rstest]
    fn a_molecule_carried_past_a_contig_does_not_end_its_pairs(
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        let mut joiner = joiner(budget);
        joiner.add(across_on("x0", "CCCC", (0, 501), (2, 900), true)).unwrap();
        let (key, head) = head_on("h", "AAAA", 1, 710);
        joiner.add(group(key, vec![head])).unwrap();
        let fragment =
            Template::from_records(vec![read_on("f", 0, (1, 100), (1, -1), Some("GGGG"))]).unwrap();
        joiner.add(group(GroupKey::single(1, 101, 0, 0, 0, 0), vec![fragment])).unwrap();
        joiner.add(pair_on("p0", "AAAA", 1, 501, 710)).unwrap();
        joiner.finish().unwrap();
        let counts = joiner.counts();
        assert_eq!((counts.joined_upper, counts.no_match, counts.late), (1, 0, 0));
        assert_eq!(names(&mut joiner), ["f", "h", "p0", "x0"]);
    }

    /// On its far contig, a carried molecule is written after the contig's pairs across contigs
    /// without a form (a lone cross-contig mate, or a pair zipper did not stamp), which sort
    /// before it, and after the pairs on one contig; so the output stays in sort order. A pair
    /// across contigs in the "cross-first" form there is carried on in turn.
    #[rstest]
    fn a_carried_molecule_follows_the_far_contigs_unstamped_pairs_across_contigs(
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        let mut joiner = joiner(budget);
        joiner.add(across_on("x0", "AAAA", (0, 501), (1, 900), true)).unwrap();
        joiner.add(across_on("z0", "CCCC", (1, 50), (2, 300), true)).unwrap();
        joiner.add(pair_on("p0", "GGGG", 1, 100, 300)).unwrap();
        joiner.add(across_on("y0", "TTTT", (1, 200), (2, 50), false)).unwrap();
        joiner.finish().unwrap();
        let ready = take_finished(&mut joiner, usize::MAX);
        assert!(in_sort_order(&ready));
        let order: Vec<String> = ready
            .iter()
            .flat_map(|g| g.templates.iter())
            .map(|t| String::from_utf8_lossy(t.name()).into_owned())
            .collect();
        assert_eq!(order, ["p0", "y0", "x0", "z0"]);
    }

    /// The secondary and supplementary records of a molecule across contigs (the grouping step
    /// drops them before the join, but the join does not) are carried with it to its far contig:
    /// they stay in its template, take the "carried" form of `tc`, and the output stays in sort
    /// order.
    #[rstest]
    fn a_carried_molecule_keeps_its_secondary_and_supplementary_records(
        #[values(usize::MAX, 0)] budget: usize,
    ) {
        use fgumi_raw_bam::flags::{
            FIRST_SEGMENT, LAST_SEGMENT, MATE_REVERSE, PAIRED, REVERSE, SECONDARY, SUPPLEMENTARY,
        };
        let mut joiner = joiner(budget);
        let mut x0 = across_on("x0", "AAAA", (0, 501), (1, 900), true);
        let template = x0.templates.pop().expect("one template");
        let mut records = template.records().to_vec();
        let (lower, far) = ((0, 500), (1, 890));
        let supplementary = PAIRED | FIRST_SEGMENT | MATE_REVERSE | SUPPLEMENTARY;
        records.push(read_on("x0", supplementary, (2, 300), far, Some("AAAA")));
        let secondary = PAIRED | LAST_SEGMENT | REVERSE | SECONDARY;
        records.push(read_on("x0", secondary, (0, 700), lower, Some("AAAA")));
        let mut template = Template::from_records(records).unwrap();
        template.mi = MoleculeId::Single(0);
        set_cross_first_tc(&mut template, &x0.key).unwrap();
        x0.templates.push(template);
        joiner.add(x0).unwrap();
        joiner.add(pair_on("p0", "GGGG", 1, 100, 300)).unwrap();
        joiner.finish().unwrap();
        let ready = take_finished(&mut joiner, usize::MAX);
        assert!(in_sort_order(&ready));
        let (tcs, _) = tc_and_group(&ready, "x0");
        let carried = TemplateCoordinateTag::from_primaries((0, 501, false), (1, 900, true))
            .to_carried_values();
        assert_eq!(tcs, vec![carried; 4]);
        let order: Vec<String> = ready
            .iter()
            .flat_map(|g| g.templates.iter())
            .map(|t| String::from_utf8_lossy(t.name()).into_owned())
            .collect();
        assert_eq!(order, ["p0", "x0"]);
    }

    /// Where a misplaced stamped record comes in [`a_misplaced_stamped_record_fails`].
    #[derive(Debug, Clone, Copy)]
    enum Misplaced {
        /// A cross-first pair after a pair on one contig.
        CrossAfterPair,
        /// A cross-first pair after a fragment of its contig.
        CrossAfterTail,
        /// A cross-first pair after a pair across contigs without `tc`.
        CrossAfterPlainCross,
        /// A half-mapped template with the "first" `tc` after a cross-first pair.
        FirstAfterCross,
    }

    /// On stamped input, a pair across contigs in the "cross-first" form anywhere but between the
    /// head and the pairs on one contig of its contig, or a half-mapped template with the "first"
    /// `tc` after it, fails naming the template and the remedies.
    #[rstest]
    #[case::cross_after_pair(Misplaced::CrossAfterPair, "x0", "full pairs")]
    #[case::cross_after_tail(Misplaced::CrossAfterTail, "x0", "reads keyed by one end")]
    #[case::cross_after_plain_cross(Misplaced::CrossAfterPlainCross, "x0", "pairs across contigs")]
    #[case::first_after_cross(Misplaced::FirstAfterCross, "h", "pairs across contigs")]
    fn a_misplaced_stamped_record_fails(
        #[case] how: Misplaced,
        #[case] name: &str,
        #[case] after: &str,
    ) {
        let mut joiner = joiner(usize::MAX);
        let (head_key, head) = head();
        let (cross_key, cross) = across("x0", true);
        let mut groups = match how {
            Misplaced::CrossAfterPair => vec![pairs("p", 1, "AAAA", 501, 710)],
            Misplaced::CrossAfterTail => {
                let f = Template::from_records(vec![read("f", 0, 100, -1, Some("AAAA"))]).unwrap();
                vec![group(GroupKey::single(0, 101, 0, 0, 0, 0), vec![f])]
            }
            Misplaced::CrossAfterPlainCross => {
                let (key, plain) = across("y0", false);
                vec![group(key, vec![plain])]
            }
            Misplaced::FirstAfterCross => vec![group(cross_key, vec![cross.clone()])],
        };
        groups.push(match how {
            Misplaced::FirstAfterCross => group(head_key, vec![head]),
            _ => group(cross_key, vec![cross]),
        });
        let mut result = Ok(());
        for g in groups {
            result = joiner.add(g);
            if result.is_err() {
                break;
            }
        }
        let message = result.unwrap_err().to_string();
        assert!(message.contains(&format!("'{name}'")), "{message}");
        assert!(message.contains(&format!("comes after {after} of its contig")), "{message}");
        assert!(message.contains("'fgumi sort --order template-coordinate'"), "{message}");
        assert!(
            message.ends_with(
                "or pass --no-half-mapped-join (under 'fgumi runall', --group::no-half-mapped-join)"
            ),
            "{message}"
        );
    }

    /// Where [`a_carried_molecule_on_input_is_an_ordinary_group`] reads a carried group whose
    /// templates were all filtered out.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    enum FilteredCarried {
        /// Nowhere.
        None,
        /// On its far contig, after that contig's pairs.
        OnFar,
        /// While the stream is still on its lower contig.
        OnLower,
    }

    /// A group of pairs across contigs whose templates were all filtered out (as a chimera under
    /// `--min-map-q`), read at the head of the lower contig before a cross-first group at the
    /// same end, does not end the head: it is no misplaced record, the next group is set aside,
    /// and the head copy joins it.
    #[rstest]
    fn a_filtered_cross_first_group_does_not_end_the_head(#[values(usize::MAX, 0)] budget: usize) {
        let mut joiner = joiner(budget);
        let copy = head_at("c", "AAAA", 500);
        joiner.add(group(GroupKey::single(0, 501, 0, 0, 0, 0), vec![copy])).unwrap();
        let (key, _) = across("z0", true);
        joiner.add(group(key, Vec::new())).unwrap();
        let (key, cross) = across("x0", true);
        joiner.add(group(key, vec![cross])).unwrap();
        joiner.add(pairs("p", 1, "GGGG", 501, 600)).unwrap();
        joiner.finish().unwrap();
        let counts = joiner.counts();
        assert_eq!((counts.joined_lower, counts.joined_cross, counts.late), (1, 1, 0));
        let ready = take_finished(&mut joiner, usize::MAX);
        assert!(in_sort_order(&ready));
        let (x0, x0_group) = tc_and_group(&ready, "x0");
        assert!(x0.iter().all(|tc| tc[5] & TemplateCoordinateTag::CARRIED != 0), "{x0:?}");
        assert_eq!(tc_and_group(&ready, "c").1, x0_group, "c joins x0");
        let p0_group =
            ready.iter().position(|g| g.templates.iter().any(|t| t.name() == "p0".as_bytes()));
        assert!(p0_group.is_some_and(|p0| p0 < x0_group), "x0 is carried past contig 0's pairs");
    }

    /// A group of pairs on contig 1 whose templates were all filtered out, read after a
    /// cross-first group from contig 0 to contig 1 and before contig 1's other pairs, changes no
    /// contig: the head copy that joins nothing and its leftovers come out before contig 1's
    /// records, the molecule carried to contig 1 (with the copy that joins it) after its pairs,
    /// in sort order, with the same molecule ids as without the empty group.
    #[rstest]
    fn a_filtered_pair_on_the_far_contig_changes_no_contig(#[values(usize::MAX, 0)] budget: usize) {
        let run = |with_empty: bool| -> Vec<ProcessedPositionGroup> {
            let mut joiner = joiner(budget);
            let left = head_at("l", "TTTT", 300);
            joiner.add(group(GroupKey::single(0, 301, 0, 0, 0, 0), vec![left])).unwrap();
            let copy = head_at("c", "AAAA", 500);
            joiner.add(group(GroupKey::single(0, 501, 0, 0, 0, 0), vec![copy])).unwrap();
            let (key, cross) = across("x0", true);
            joiner.add(group(key, vec![cross])).unwrap();
            if with_empty {
                joiner
                    .add(FilteredPositionGroup {
                        templates: Vec::new(),
                        ..pair_on("e0", "CCCC", 1, 100, 300)
                    })
                    .unwrap();
            }
            joiner.add(pair_on("q0", "GGGG", 1, 200, 400)).unwrap();
            joiner.finish().unwrap();
            let counts = joiner.counts();
            assert_eq!((counts.joined_lower, counts.no_match, counts.late), (1, 1, 0));
            take_finished(&mut joiner, usize::MAX)
        };
        let ready = run(true);
        assert!(in_sort_order(&ready));
        let group_of = |name: &str| {
            ready
                .iter()
                .position(|g| g.templates.iter().any(|t| t.name() == name.as_bytes()))
                .expect("written")
        };
        assert!(group_of("l") < group_of("q0"), "the leftover comes before contig 1's records");
        assert!(group_of("q0") < group_of("x0"), "x0 is carried past contig 1's pairs");
        assert_eq!(group_of("c"), group_of("x0"), "c joins x0");
        let molecule_ids = |groups: &[ProcessedPositionGroup]| -> Vec<(Vec<u8>, Option<u64>)> {
            groups
                .iter()
                .flat_map(|g| {
                    g.templates.iter().map(move |t| {
                        (t.name().to_vec(), g.mi_base.zip(t.mi.id()).map(|(b, id)| b + id))
                    })
                })
                .collect()
        };
        assert_eq!(molecule_ids(&ready), molecule_ids(&run(false)));
    }

    /// The group of a molecule from contig 0 at `lower` to contig 1 at `far`, written by an
    /// earlier join on contig 1 with the "carried" `tc`.
    fn carried_on(name: &str, lower: i32, far: i32) -> FilteredPositionGroup {
        let mut g = across_on(name, "CCCC", (0, lower), (1, far), false);
        let key = g.key;
        set_carried_tc(&mut g.templates[0], &key, false).unwrap();
        g
    }

    /// Where a misplaced carried molecule comes in [`a_misplaced_carried_molecule_fails`].
    #[derive(Debug, Clone, Copy)]
    enum MisplacedCarried {
        /// Before a pair on one contig of its far contig.
        BeforePair,
        /// Before a cross-first pair of its far contig.
        BeforeCross,
        /// After a fragment of its far contig.
        AfterTail,
        /// On its lower contig, among that contig's pairs.
        OnLowerContig,
        /// Before a pair across contigs without a form whose lower end is on its far contig.
        BeforePlainCross,
        /// After a molecule carried to the same contig whose key sorts after it.
        OutOfKeyOrder,
    }

    /// A molecule carried to its far contig by an earlier join anywhere but
    /// after that contig's pairs and before its tail fails naming the molecule's read and the
    /// remedies; in place, it is read as an ordinary group.
    #[rstest]
    #[case::before_pair(MisplacedCarried::BeforePair, "before full pairs")]
    #[case::before_cross(MisplacedCarried::BeforeCross, "before full pairs")]
    #[case::after_tail(MisplacedCarried::AfterTail, "after reads keyed by one end")]
    #[case::on_lower_contig(MisplacedCarried::OnLowerContig, "before reads of an earlier contig")]
    #[case::before_plain_cross(MisplacedCarried::BeforePlainCross, "before full pairs")]
    #[case::out_of_key_order(
        MisplacedCarried::OutOfKeyOrder,
        "after a molecule carried to its far contig that sorts after it"
    )]
    fn a_misplaced_carried_molecule_fails(#[case] how: MisplacedCarried, #[case] place: &str) {
        let mut joiner = joiner(usize::MAX);
        let groups = match how {
            MisplacedCarried::BeforePair => {
                vec![carried_on("c0", 501, 900), pair_on("p0", "AAAA", 1, 1_000, 1_200)]
            }
            MisplacedCarried::BeforeCross => {
                vec![carried_on("c0", 501, 900), across_on("x0", "AAAA", (1, 100), (2, 300), true)]
            }
            MisplacedCarried::AfterTail => {
                let f =
                    Template::from_records(vec![read_on("f", 0, (1, 100), (1, -1), Some("GG"))])
                        .unwrap();
                vec![
                    group(GroupKey::single(1, 101, 0, 0, 0, 0), vec![f]),
                    carried_on("c0", 501, 900),
                ]
            }
            MisplacedCarried::OnLowerContig => vec![
                pair_on("p0", "AAAA", 0, 100, 300),
                carried_on("c0", 501, 900),
                pair_on("p1", "AAAA", 0, 1_000, 1_200),
            ],
            MisplacedCarried::BeforePlainCross => {
                vec![carried_on("c0", 501, 900), across_on("y0", "AAAA", (1, 100), (2, 300), false)]
            }
            MisplacedCarried::OutOfKeyOrder => {
                vec![carried_on("c1", 600, 950), carried_on("c0", 501, 900)]
            }
        };
        let mut result = Ok(());
        for g in groups {
            result = joiner.add(g);
            if result.is_err() {
                break;
            }
        }
        let message = result.unwrap_err().to_string();
        assert!(message.contains("'c0'"), "{message}");
        assert!(message.contains(&format!("comes {place}")), "{message}");
        assert!(message.contains("'fgumi sort --order template-coordinate'"), "{message}");
        assert!(
            message.ends_with(
                "or pass --no-half-mapped-join (under 'fgumi runall', --group::no-half-mapped-join)"
            ),
            "{message}"
        );
    }

    /// A molecule carried to contig 1 by an earlier join, after contig 1's pairs
    /// and before its tail, is an ordinary group there: it does not end contig 1 (the fragment
    /// after it is written after it), takes no copy and keeps its `tc`, and a molecule set aside
    /// now whose carried key sorts after it is written after it, with its copy at the far end.
    /// A carried group whose templates were all filtered out (`filtered`), read while the
    /// stream is on its lower contig or on its far one, changes nothing either.
    #[rstest]
    fn a_carried_molecule_on_input_is_an_ordinary_group(
        #[values(usize::MAX, 0)] budget: usize,
        #[values(FilteredCarried::None, FilteredCarried::OnFar, FilteredCarried::OnLower)]
        filtered: FilteredCarried,
    ) {
        let empty_carried =
            || FilteredPositionGroup { templates: Vec::new(), ..carried_on("c9", 100, 900) };
        let mut joiner = joiner(budget);
        joiner.add(across_on("x0", "AAAA", (0, 800), (1, 710), true)).unwrap();
        if filtered == FilteredCarried::OnLower {
            joiner.add(empty_carried()).unwrap();
        }
        let (key, head) = head_on("h", "AAAA", 1, 710);
        joiner.add(group(key, vec![head])).unwrap();
        joiner.add(pair_on("p0", "GGGG", 1, 100, 300)).unwrap();
        if filtered == FilteredCarried::OnFar {
            joiner.add(empty_carried()).unwrap();
        }
        joiner.add(carried_on("c0", 501, 900)).unwrap();
        let fragment =
            Template::from_records(vec![read_on("f", 0, (1, 2_000), (1, -1), Some("TTTT"))])
                .unwrap();
        joiner.add(group(GroupKey::single(1, 2_001, 0, 0, 0, 0), vec![fragment])).unwrap();
        joiner.finish().unwrap();
        let counts = joiner.counts();
        assert_eq!((counts.joined_upper, counts.joined_cross, counts.late), (1, 1, 0));
        let ready = take_finished(&mut joiner, usize::MAX);
        let order: Vec<String> = ready
            .iter()
            .flat_map(|g| g.templates.iter())
            .map(|t| String::from_utf8_lossy(t.name()).into_owned())
            .collect();
        assert_eq!(order, ["p0", "c0", "h", "x0", "f"]);
        assert_eq!(tc_and_group(&ready, "h").1, tc_and_group(&ready, "x0").1, "h joins x0");
        let (c0, _) = tc_and_group(&ready, "c0");
        assert!(c0.iter().all(|tc| tc[5] & TemplateCoordinateTag::CARRIED != 0), "{c0:?}");
    }

    /// A cancellation from the join cancels the pipeline and reports no progress; any other
    /// result passes through, leaving the pipeline running.
    #[test]
    fn a_cancellation_cancels_the_pipeline() {
        let signal = PipelineSignal::new();
        let cancelled = io::Error::new(io::ErrorKind::Interrupted, crate::termination::Cancelled);
        assert_eq!(settle_cancellation(&signal, Err(cancelled)).unwrap(), StepOutcome::NoProgress);
        assert!(signal.is_cancelled());
        let other = PipelineSignal::new();
        let error = settle_cancellation(&other, Err(io::Error::other("boom"))).unwrap_err();
        assert_eq!(error.to_string(), "boom");
        assert_eq!(
            settle_cancellation(&other, Ok(StepOutcome::Progress)).unwrap(),
            StepOutcome::Progress
        );
        assert!(!other.is_cancelled());
    }
}

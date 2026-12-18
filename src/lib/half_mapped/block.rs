//! Holding a contig's half-mapped templates until every full pair that could share their end has
//! been seen.
//!
//! On stamped input (`fgumi zipper`, then `fgumi sort`), each contig's half-mapped templates arrive
//! before its full pairs, whose position groups then follow in template-coordinate order (lower end
//! ascending). A held template's end can be a full pair's lower end or its upper end. Once the
//! stream's lower position is past the held template's end, every full pair with that end at either
//! position has been offered, so the template's molecule can be decided.
//!
//! Memory decides only where things are kept, never what is written. The held keys are kept in
//! position order in a [`SortedSpill`], which writes sorted runs to disk past its share of the
//! budget, and the templates' records in a [`RecordSpill`], which writes them out past its share.
//! A template is held, offered and resolved the same way wherever it is kept, so the molecules
//! given and the counts are the same for any budget.

use std::io;

use fgumi_bam_io::GroupKey;
use fgumi_raw_bam::RawRecord;
use fgumi_umi::MoleculeId;

use super::far_ends::FarEnd;
use super::output::{is_lone_mate_keyed_first, set_one_primary_tc};
use super::spill::{
    Codec, NoTag, Parked, RecordSpill, SortedSpill, SpillDir, Weighed, sorted_node_bound,
};
use super::{Distance, EndReader, GroupEnds, HalfMapped, is_half_mapped};
use crate::template::Template;

/// Where a held template sorts: contig, position and strand of its end, library and cell, and the
/// order it arrived in (so templates with the same end coexist and keep their arrival order).
type Slot = (i32, i32, u8, u16, u64, u64);

/// Candidate events sort by held slot, then by the order in which they were offered.
type EventKey = (Slot, u64);

/// A fixed-size reduction batch, independent of the number of candidates for one slot.
const EVENT_CHUNK: usize = 64;

/// The closest candidates one offered position group gave a held template: one record per group,
/// however many of its pairs are candidates.
#[derive(Debug, Clone, Copy)]
struct Offered {
    /// The ordinal of the group.
    ordinal: u64,
    /// Whether the template's end is the group's upper end (`false` for the lower end).
    via_upper_end: bool,
    /// How far the group's closest candidates are.
    distance: Distance,
    /// The molecule (with the strand suffix the template takes) of the group's closest
    /// candidates, or `None` if they are of two molecules.
    molecule: Option<MoleculeId>,
}

impl Codec for Offered {
    fn encode(&self, out: &mut Vec<u8>) {
        (
            self.ordinal,
            self.via_upper_end,
            self.distance.segment,
            self.distance.whole,
            self.molecule,
        )
            .encode(out);
    }

    fn encoded_len(&self) -> usize {
        self.ordinal.encoded_len()
            + self.via_upper_end.encoded_len()
            + self.distance.segment.encoded_len()
            + self.distance.whole.encoded_len()
            + self.molecule.encoded_len()
    }

    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        let (ordinal, via_upper_end, segment, whole, molecule) = Codec::decode(input)?;
        Ok(Self { ordinal, via_upper_end, distance: Distance { segment, whole }, molecule })
    }
}

impl Weighed for Offered {
    fn weight(&self) -> usize {
        // Charge a whole internal `BTreeMap` node per event (`sorted_node_bound`), including
        // header/alignment slack. Nonempty nodes cannot outnumber events; one retained empty root
        // is a separate fixed allowance.
        sorted_node_bound::<EventKey, Offered>()
    }
}

/// The closest of the groups offered to a held template so far, and whether another group was as
/// close: all [`HeldBlock::resolve`] needs, whatever the number of groups offered.
#[derive(Debug, Clone, Copy)]
struct Best {
    /// The first group offered at the closest distance.
    offered: Offered,
    /// Whether a later group was as close.
    tied: bool,
}

impl Best {
    /// Takes in a group offered after those already seen.
    fn add(&mut self, offered: Offered) {
        if offered.distance < self.offered.distance {
            *self = Self { offered, tied: false };
        } else if offered.distance == self.offered.distance {
            self.tied = true;
        }
    }
}

/// One held template: what matching needs, its tag (see [`HeldBlock::hold`]), and its records,
/// parked.
struct Held<T> {
    /// The key of the position group it was held from: its end, library and cell.
    key: GroupKey,
    /// Its end and UMI, or `None` if [`EndReader::read_half`] cannot read it (no UMI, or one with
    /// a character other than A, C, G, T): it is held all the same and resolves unjoined.
    half: Option<HalfMapped>,
    tag: T,
    template: Parked<Template>,
}

impl<T: Codec> Codec for Held<T> {
    fn encode(&self, out: &mut Vec<u8>) {
        let Held { key, half, tag, template } = self;
        key.encode(out);
        half.encode(out);
        tag.encode(out);
        template.encode(out);
    }
    fn encoded_len(&self) -> usize {
        let Held { key, half, tag, template } = self;
        key.encoded_len() + half.encoded_len() + tag.encoded_len() + template.encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        Ok(Held {
            key: Codec::decode(input)?,
            half: Codec::decode(input)?,
            tag: Codec::decode(input)?,
            template: Codec::decode(input)?,
        })
    }
}

/// A held template's own bytes: its records are counted where they are parked.
impl<T> Weighed for Held<T> {
    fn weight(&self) -> usize {
        size_of::<Self>() + self.half.as_ref().map_or(0, |half| half.umi.len())
    }
}

/// A held template whose molecule has been decided.
pub(crate) struct Resolved<T = NoTag> {
    /// The half-mapped template, its `MI` and `tc` not yet rewritten, parked: take it back with
    /// [`RecordSpill::take_all`] (through [`HeldBlock::records`]).
    pub(crate) template: Parked<Template>,
    /// The key of the position group it was held from (see [`HeldBlock::hold`]).
    pub(crate) key: GroupKey,
    /// The ordinal of the offered group the template joins and the molecule (with the strand
    /// suffix the template takes) it joins there, or `None` if it joins nothing.
    pub(crate) joined: Option<(u64, MoleculeId)>,
    /// The tag it was held with.
    pub(crate) tag: T,
    /// Whether the template had a candidate, whether or not it joined (`false` for a template
    /// counted `no_match`).
    pub(crate) had_candidates: bool,
}

/// The bit of the id a group of pairs across contigs is offered to a [`HeldBlock`] with: the block
/// counts a template joined to such a group in `joined_cross`. The ordinal of any other group has
/// it clear.
const CROSS_BIT: u64 = 1 << 63;

/// Whether `id` is a [`cross_id`], the id of a group of pairs across contigs, rather than the
/// ordinal of another group.
pub(crate) fn is_cross_id(id: u64) -> bool {
    id & CROSS_BIT != 0
}

/// The id a group of pairs across contigs, numbered `ordinal` among its kind, is offered with.
pub(crate) fn cross_id(ordinal: u64) -> u64 {
    debug_assert!(!is_cross_id(ordinal), "an ordinal has its top bit clear");
    CROSS_BIT | ordinal
}

/// What became of the half-mapped templates, summed over every contig.
///
/// Every [`HeldBlock::hold`] and [`HeldBlock::count_late`] call counts once in `seen` and, once
/// resolved (at once for `count_late`), once in exactly one of `joined_lower`, `joined_upper`,
/// `ambiguous`, `no_match` and `late`, so `seen` is their sum when nothing is held. `joined_cross`
/// counts again some of those joined.
#[derive(Default, Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) struct JoinCounts {
    /// Every template passed to [`HeldBlock::hold`] or counted by [`HeldBlock::count_late`].
    pub(crate) seen: u64,
    /// Joined to a group whose lower end is the template's end.
    pub(crate) joined_lower: u64,
    /// Joined to a group whose upper end is the template's end.
    pub(crate) joined_upper: u64,
    /// Had candidates, but entries of two molecules (or of two groups) were the closest.
    pub(crate) ambiguous: u64,
    /// Had no candidate (no group with its end, no UMI within the edits, an unreadable UMI).
    pub(crate) no_match: u64,
    /// Counted by [`HeldBlock::count_late`]: never held (unstamped, a lone mate, one deferred from
    /// the head included, or otherwise not at the head of its contig).
    pub(crate) late: u64,
    /// Of `late`, the lone mates (a mapped read whose other primary read is missing), which no
    /// stamping would let a join match. The rest of `late` are unstamped. Not a metric.
    pub(crate) late_lone: u64,
    /// Of `joined_lower` and `joined_upper`, those joined to a group of pairs across contigs (one
    /// offered with a [`cross_id`]).
    pub(crate) joined_cross: u64,
}

/// One contig's half-mapped templates, held until the input passes their end.
///
/// What it holds never depends on memory. A held template's key (what matching reads) is kept in
/// a [`SortedSpill`] and its records are parked in a [`RecordSpill`]; past their budgets both go
/// to disk and are read back when needed, so a smaller budget changes only where they are. The
/// candidate events share the key budget, spilling as sorted runs too. They are reduced in
/// arrival order only when the template resolves, keeping one [`Best`] and a bounded batch.
///
/// Each held template carries a tag of type `T` that the caller gets back with it once resolved
/// (`group` needs none).
pub(crate) struct HeldBlock<T = NoTag> {
    reader: EndReader,
    edits: u32,
    keys: SortedSpill<Slot, Held<T>>,
    records: RecordSpill,
    /// Append-only candidates; no resident slot-to-events locator is needed.
    offers: SortedSpill<EventKey, Offered>,
    /// Checked lifetime sequence; never reused, including after a contig is drained.
    next_offer: u64,
    /// The arrival number of the next held template.
    next_arrival: u64,
    counts: JoinCounts,
}

impl<T: Codec> HeldBlock<T> {
    /// A block that reads ends with `reader` and takes candidates within `edits` of a held
    /// template's whole UMI. Its keys and candidate events each receive half of `key_budget`
    /// (keys take the rounding remainder); records receive `record_budget`. Each sorted store
    /// also has the fixed run/index allowances documented by [`SortedSpill`].
    pub(crate) fn new(
        reader: EndReader,
        edits: u32,
        dir: &SpillDir,
        key_budget: usize,
        record_budget: usize,
    ) -> Self {
        Self {
            reader,
            edits,
            keys: SortedSpill::new(dir.clone(), key_budget - key_budget / 2),
            records: RecordSpill::new(dir.clone(), record_budget),
            offers: SortedSpill::new(dir.clone(), key_budget / 2),
            next_offer: 0,
            next_arrival: 0,
            counts: JoinCounts::default(),
        }
    }

    /// Counts a half-mapped template the caller writes unjoined, without holding it: one that did
    /// not arrive at the head of its contig, or a lone mate deferred from there to the tail. It is
    /// counted in `seen` and `late`, and in `late_lone` if it is a lone mate.
    pub(crate) fn count_late(&mut self, lone: bool) {
        self.counts.seen += 1;
        self.counts.late += 1;
        self.counts.late_lone += u64::from(lone);
    }

    /// Writes `template`, a lone mate keyed "first" ([`is_lone_mate_keyed_first`]), as both joins
    /// write one wherever it sits (deferred by `group`, or in a group of the tail beside
    /// fragments at its end; `dedup` counts one held with a head group late the same way, and
    /// writes it with the one-primary form when it finishes the group): with the one-primary form
    /// of `tc` at `key`, its end, which sorts it there, and counted late once
    /// ([`Self::count_lone_mate_late`]) if it is half-mapped. An unmapped lone read is not
    /// half-mapped, so it is not counted, as without the stamp. The one-primary form also makes it resolved by an earlier join, so neither this run
    /// nor a later one on the output counts it again.
    ///
    /// # Errors
    ///
    /// Returns an error if a record's `tc` cannot be rewritten.
    pub(crate) fn settle_lone_mate(
        &mut self,
        key: &GroupKey,
        template: &mut Template,
    ) -> io::Result<()> {
        debug_assert!(is_lone_mate_keyed_first(template), "only lone mates keyed first");
        self.count_lone_mate_late(template);
        set_one_primary_tc(template, key)
    }

    /// Counts `template`, a lone mate keyed "first", late ([`Self::count_late`], as a lone mate)
    /// if it is half-mapped; an unmapped lone read is not, so it is not counted. The one place
    /// this rule lives, for [`Self::settle_lone_mate`] and a joiner that holds the lone mate with
    /// its head group and writes its `tc` later.
    pub(crate) fn count_lone_mate_late(&mut self, template: &Template) {
        if is_half_mapped(template) {
            self.count_late(true);
        }
    }

    /// Holds a half-mapped template of `contig`, of the position group keyed `key` (which gives its
    /// library and cell), with `tag`, which [`Resolved::tag`] gives back. Counts it in `seen`. The
    /// caller holds only templates at the head of their contig, before any full-pair group of it
    /// is offered; one found later is counted with [`HeldBlock::count_late`] instead.
    ///
    /// The template is held at its mapped read's end, read from the template, which is also the end
    /// its key records once resolved: the group's key is that end too, but the template is the
    /// authority. A template whose UMI cannot be read is held and resolves unjoined.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written.
    pub(crate) fn hold(
        &mut self,
        contig: i32,
        template: Template,
        key: &GroupKey,
        tag: T,
    ) -> io::Result<()> {
        self.counts.seen += 1;
        let half = self.reader.read_half(&template, key);
        let (pos, strand) = match &half {
            Some(half) => (half.pos, u8::from(half.is_reverse())),
            None => mapped_end(&template),
        };
        let key =
            if pos == i32::MAX { *key } else { GroupKey { pos1: pos, strand1: strand, ..*key } };
        let slot = (contig, pos, strand, key.library_idx, key.cell_hash, self.next_arrival);
        self.next_arrival += 1;
        let template = self.records.park(template)?;
        let records = &mut self.records;
        self.keys.insert(slot, Held { key, half, tag, template }, |held| {
            records.harden(&mut held.template)
        })
    }

    /// Offers a full-pair position group keyed `key`, of ordinal `ordinal`, made of `templates`
    /// with their molecules assigned.
    ///
    /// The group is checked at both ends: every held template of the group's library and cell
    /// whose end (contig, position, strand) is the group's lower end or its upper end records the
    /// group's candidates for it ([`GroupEnds`]), tagged with `ordinal`. A group whose two ends
    /// are on different contigs, or that has no mate position, records nothing.
    ///
    /// Returns the position of the farthest end of the group that gave a held template a
    /// candidate (its upper end's position for an upper-end match, else its lower end's), or
    /// `None` when it gave none (no held end matches, or none within the edits), so the group may
    /// be written at once. Otherwise the template may join it, so the caller must keep the
    /// group's output until [`HeldBlock::resolve_through`] is called with a position past it.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read or written, or the offer sequence overflows.
    pub(crate) fn offer_reach(
        &mut self,
        ordinal: u64,
        key: &GroupKey,
        templates: &[Template],
    ) -> io::Result<Option<i32>> {
        if !key.has_mate_position() || key.ref_id1 != key.ref_id2 || self.keys.is_empty() {
            return Ok(None);
        }
        let (reader, edits) = (self.reader, self.edits);
        let lower = (key.ref_id1, key.pos1, key.strand1);
        let upper = (key.ref_id2, key.pos2, key.strand2);
        let ends: &[((i32, i32, u8), bool)] =
            if upper == lower { &[(lower, false)] } else { &[(lower, false), (upper, true)] };
        let mut reach = None;
        // The group's ends are read once, the first time a held template is at one of them.
        let mut read = None;
        let mut group_ends = Ends::Unread { templates, reader, edits, read: &mut read };
        for &(end, via_upper_end) in ends {
            if self.offer_end(ordinal, key, end, via_upper_end, &mut group_ends)? {
                reach = reach.max(Some(end.1));
            }
        }
        Ok(reach)
    }

    /// Offers the lower end of `templates`, a group of pairs across contigs keyed `key`, of
    /// ordinal `ordinal`: every held template of the group's library and cell whose end is the
    /// group's lower end records the group's candidates for it, as [`HeldBlock::offer_reach`] does
    /// for a group of pairs on one contig, so the group competes with the groups of pairs on one
    /// contig at that end. Returns whether any held template took a candidate.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read or written, or the offer sequence overflows.
    pub(crate) fn offer_lower_end(
        &mut self,
        ordinal: u64,
        key: &GroupKey,
        templates: &[Template],
    ) -> io::Result<bool> {
        if !key.has_mate_position() || self.keys.is_empty() {
            return Ok(false);
        }
        let (reader, edits) = (self.reader, self.edits);
        let mut read = None;
        let mut ends = Ends::Unread { templates, reader, edits, read: &mut read };
        self.offer_end(ordinal, key, (key.ref_id1, key.pos1, key.strand1), false, &mut ends)
    }

    /// Offers the far end of a group of pairs across contigs keyed `key`, of ordinal `ordinal`,
    /// whose ends are `ends`, as [`HeldBlock::offer_lower_end`] offers its lower end. Returns
    /// whether any held template took a candidate.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read or written, or the offer sequence overflows.
    pub(crate) fn offer_far_end(
        &mut self,
        ordinal: u64,
        key: &GroupKey,
        ends: &GroupEnds,
    ) -> io::Result<bool> {
        if !key.has_mate_position() || self.keys.is_empty() {
            return Ok(false);
        }
        self.offer_end(
            ordinal,
            key,
            (key.ref_id2, key.pos2, key.strand2),
            true,
            &mut Ends::Read(ends),
        )
    }

    /// Offers the far end `far`, kept of a group of pairs across contigs of ordinal `ordinal`, as
    /// [`HeldBlock::offer_far_end`] does, building its matching index only if a held template is
    /// at that end. Returns whether any held template took a candidate.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn offer_kept_far_end(&mut self, ordinal: u64, far: &FarEnd) -> io::Result<bool> {
        let key = &far.key;
        if !key.has_mate_position() || self.keys.is_empty() {
            return Ok(false);
        }
        let (reader, edits) = (self.reader, self.edits);
        let mut read = None;
        let mut ends = Ends::Kept { far, reader, edits, read: &mut read };
        self.offer_end(ordinal, key, (key.ref_id2, key.pos2, key.strand2), true, &mut ends)
    }

    /// Records the candidates of the group keyed `key`, of ordinal `ordinal`, for every held
    /// template of its library and cell at `end` (contig, position and strand: one of `key`'s
    /// ends, its upper one if `via_upper_end`), reading the group's ends from `ends` the first
    /// time one is needed. Returns whether any held template took a candidate.
    fn offer_end(
        &mut self,
        ordinal: u64,
        key: &GroupKey,
        (contig, pos, strand): (i32, i32, u8),
        via_upper_end: bool,
        ends: &mut Ends<'_>,
    ) -> io::Result<bool> {
        let (library, cell) = (key.library_idx, key.cell_hash);
        let first = (contig, pos, strand, library, cell, 0);
        let last = (contig, pos, strand, library, cell, u64::MAX);
        let (offers, next_offer) = (&mut self.offers, &mut self.next_offer);
        let mut any = false;
        self.keys.try_visit_range(&first, &last, |slot, held| {
            let Some(half) = held.half.as_ref() else { return Ok(()) };
            let Some((distance, molecule)) = ends.get(key).closest_candidate(key, half) else {
                return Ok(());
            };
            let sequence = *next_offer;
            *next_offer = sequence.checked_add(1).ok_or_else(|| {
                io::Error::other("half-mapped candidate offer sequence exceeds its 64-bit limit")
            })?;
            let offered = Offered { ordinal, via_upper_end, distance, molecule };
            offers.insert((*slot, sequence), offered, |_| Ok(()))?;
            any = true;
            Ok(())
        })?;
        Ok(any)
    }

    /// Resolves up to `max` held templates whose end is strictly before `(contig, lower_pos)`, in
    /// the order of their end (position, strand, library, cell), then of arrival; call it again
    /// until it resolves none. Call it with the lower position of each new position group before
    /// offering it: every full pair with an end before that position at either end has then been
    /// offered.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn resolve_through(
        &mut self,
        contig: i32,
        lower_pos: i32,
        max: usize,
    ) -> io::Result<Vec<Resolved<T>>> {
        let bound = (contig, lower_pos, 0, 0, 0, 0);
        let done = self.keys.pop_while(|slot| *slot < bound, max)?;
        done.into_iter().map(|(slot, held)| self.resolve(&slot, held)).collect()
    }

    /// Resolves up to `max` of the templates still held, in the order of
    /// [`HeldBlock::resolve_through`], so unjoined templates come out grouped by end and in
    /// arrival order within one; call it again until it resolves none. Once none is left, the
    /// block is ready for the next contig; the counts carry on.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn finish_contig(&mut self, max: usize) -> io::Result<Vec<Resolved<T>>> {
        debug_assert!(max > 0, "a chunk of at least one template");
        let done = self.keys.pop_while(|_| true, max)?;
        let resolved: Vec<Resolved<T>> = done
            .into_iter()
            .map(|(slot, held)| self.resolve(&slot, held))
            .collect::<io::Result<_>>()?;
        if resolved.is_empty() {
            debug_assert!(self.offers.is_empty(), "every recorded candidate is dropped");
        }
        Ok(resolved)
    }

    /// Parks `template` with the block's held records, to take back through
    /// [`HeldBlock::records`].
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written.
    pub(crate) fn park(&mut self, template: Template) -> io::Result<Parked<Template>> {
        self.records.park(template)
    }

    /// The block's parked records, for the caller's own parked values.
    pub(crate) fn records(&mut self) -> &mut RecordSpill {
        &mut self.records
    }

    /// Whether no template is held.
    pub(crate) fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }

    /// The counts so far, over every contig.
    pub(crate) fn counts(&self) -> JoinCounts {
        self.counts
    }

    /// Decides `held`'s molecule: that of the closest candidate, unless candidates of another
    /// molecule or of another group are as close. Molecule ids are compared only within one group,
    /// since each group numbers its molecules on its own.
    fn resolve(&mut self, slot: &Slot, held: Held<T>) -> io::Result<Resolved<T>> {
        let mut best: Option<Best> = None;
        loop {
            let events = self.offers.pop_while(|(held_slot, _)| held_slot <= slot, EVENT_CHUNK)?;
            debug_assert!(events.capacity() <= EVENT_CHUNK, "one bounded chunk of events");
            if events.is_empty() {
                break;
            }
            for ((held_slot, _), offered) in events {
                debug_assert_eq!(held_slot, *slot, "events are consumed with their held slot");
                match &mut best {
                    Some(best) => best.add(offered),
                    None => best = Some(Best { offered, tied: false }),
                }
            }
        }
        // A group gives a template one record, so another as close is another group.
        let joined = best.filter(|best| !best.tied).and_then(|Best { offered, .. }| {
            offered.molecule.map(|molecule| (offered.ordinal, molecule, offered.via_upper_end))
        });
        let counter = match joined {
            Some((_, _, false)) => &mut self.counts.joined_lower,
            Some((_, _, true)) => &mut self.counts.joined_upper,
            None if best.is_none() => &mut self.counts.no_match,
            None => &mut self.counts.ambiguous,
        };
        *counter += 1;
        if joined.is_some_and(|(ordinal, _, _)| is_cross_id(ordinal)) {
            self.counts.joined_cross += 1;
        }
        Ok(Resolved {
            template: held.template,
            key: held.key,
            joined: joined.map(|(ordinal, molecule, _)| (ordinal, molecule)),
            tag: held.tag,
            had_candidates: best.is_some(),
        })
    }
}

/// The ends of a group offered to the held templates: read already, or read from its templates
/// (or from a kept far end) the first time a held template is at one of them.
enum Ends<'a> {
    Read(&'a GroupEnds),
    Unread {
        templates: &'a [Template],
        reader: EndReader,
        edits: u32,
        read: &'a mut Option<GroupEnds>,
    },
    Kept {
        far: &'a FarEnd,
        reader: EndReader,
        edits: u32,
        read: &'a mut Option<GroupEnds>,
    },
}

impl Ends<'_> {
    /// The ends of the group keyed `key`, read now if they were not.
    fn get(&mut self, key: &GroupKey) -> &GroupEnds {
        match self {
            Ends::Read(ends) => ends,
            Ends::Unread { templates, reader, edits, read } => {
                read.get_or_insert_with(|| GroupEnds::new(templates, key, *reader, *edits))
            }
            Ends::Kept { far, reader, edits, read } => {
                read.get_or_insert_with(|| far.group_ends(*reader, *edits))
            }
        }
    }
}

/// The position and strand of the mapped primary read of `template`, for one whose UMI cannot be
/// read; `(i32::MAX, 0)` if it has no mapped primary read, so it resolves only at the end of the
/// contig.
fn mapped_end(template: &Template) -> (i32, u8) {
    template.r1().into_iter().chain(template.r2()).find(|read| !read.is_unmapped()).map_or(
        (i32::MAX, 0),
        |read: &RawRecord| {
            (fgumi_raw_bam::unclipped_5prime_from_raw_bam(read), u8::from(read.is_reverse()))
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    impl<T: Codec> HeldBlock<T> {
        pub(crate) fn corrupt_held_keys(&mut self) {
            self.keys.corrupt_run_data();
        }

        pub(crate) fn held_key_entries_read(&self) -> u64 {
            self.keys.entries_read()
        }

        pub(crate) fn candidate_run_floor(&mut self, bytes: usize) {
            self.offers.set_run_floor(bytes);
        }

        pub(crate) fn candidate_tree_peak(&self) -> usize {
            self.offers.peak_tree_bytes()
        }

        /// The most tree bytes that a run floor of `floor` allows to be resident at once.
        pub(crate) fn candidate_tree_allowance(floor: usize) -> usize {
            floor + 3 * sorted_node_bound::<EventKey, Offered>()
        }
    }
    /// The tag the tests hold templates with: a group and an index in it, as `dedup` uses.
    type Tag = (u64, u32);
    use crate::assigner::Strategy;
    use crate::half_mapped::tests::{
        cross_pair_template, half_template, half_template_on, pair_template_at, reader_under,
    };
    use fgumi_raw_bam::SamTag;
    use rstest::rstest;

    use MoleculeId::Single;

    /// One call on the block and what it should give.
    enum Step {
        /// `hold` on contig 0.
        Hold(Template),
        /// `offer_reach` of a group with ordinal, key and templates; whether it found a candidate.
        Offer(u64, GroupKey, Vec<Template>, bool),
        /// `resolve_through(0, lower_pos)`; the templates it resolves.
        Through(i32, Vec<Outcome>),
        /// `finish_contig`; the templates it resolves.
        Finish(Vec<Outcome>),
    }

    /// A resolved template: its name and the group and molecule it joins (whether at the lower
    /// or the upper end, the counts say).
    type Outcome = (&'static str, Option<(u64, MoleculeId)>);

    /// An [`Outcome`] with the name owned, as read off a [`Resolved`].
    type Got = (String, Option<(u64, MoleculeId)>);

    use Step::{Finish, Hold, Offer, Through};

    /// How much the block may keep in memory.
    #[derive(Debug, Clone, Copy)]
    enum Budget {
        /// Everything in memory.
        Unlimited,
        /// Keys in memory, every template's records on disk.
        RecordsOnDisk,
        /// Every key and every template's records on disk.
        AllOnDisk,
    }

    /// A half-mapped template `name` with R1 mapped forward at 501.
    fn at_501(name: &str, umi: Option<&str>) -> Template {
        half_template(name, umi, 500, false, false)
    }

    /// A half-mapped template `name` with R2 mapped reverse with its 5' end at 710.
    fn at_710(name: &str, umi: Option<&str>) -> Template {
        half_template(name, umi, 700, true, true)
    }

    /// The key of the group of pairs with R1 forward at `lower` and R2 reverse ending at `upper`.
    fn group(lower: i32, upper: i32) -> GroupKey {
        GroupKey::paired(0, lower, 0, 0, upper, 1, 0, 0, 0)
    }

    /// A pair of that group with UMI `umi` and molecule `mi`.
    fn pair(name: &str, umi: &str, mi: MoleculeId, lower: i32, upper: i32) -> Template {
        pair_template_at(name, umi, mi, lower, upper)
    }

    fn block_with(reader: EndReader, edits: u32, budget: Budget) -> HeldBlock<Tag> {
        let (keys, records) = match budget {
            Budget::Unlimited => (usize::MAX, usize::MAX),
            Budget::RecordsOnDisk => (usize::MAX, 0),
            Budget::AllOnDisk => (0, 0),
        };
        HeldBlock::new(reader, edits, &SpillDir::new(Vec::new()), keys, records)
    }

    fn block(edits: u32, budget: Budget) -> HeldBlock<Tag> {
        block_with(reader_under(Strategy::Adjacency), edits, budget)
    }

    /// The counts `[seen, joined_lower, joined_upper, ambiguous, no_match, late]`.
    fn counts(values: [u64; 6]) -> JoinCounts {
        let [seen, joined_lower, joined_upper, ambiguous, no_match, late] = values;
        JoinCounts {
            seen,
            joined_lower,
            joined_upper,
            ambiguous,
            no_match,
            late,
            joined_cross: 0,
            late_lone: 0,
        }
    }

    /// Holds `template` with no tag.
    fn hold(block: &mut HeldBlock<Tag>, contig: i32, template: Template, key: &GroupKey) {
        block.hold(contig, template, key, (0, 0)).unwrap();
    }

    /// The names and joins of `resolved`, reading each template back.
    fn outcomes(block: &mut HeldBlock<Tag>, resolved: Vec<Resolved<Tag>>) -> Vec<Got> {
        resolved
            .into_iter()
            .map(|r| {
                let template = block.records().take(r.template).unwrap();
                (String::from_utf8_lossy(template.name()).into_owned(), r.joined)
            })
            .collect()
    }

    /// Every template still held, resolved.
    fn finish(block: &mut HeldBlock<Tag>) -> Vec<Resolved<Tag>> {
        let mut all = Vec::new();
        loop {
            let resolved = block.finish_contig(2).unwrap();
            if resolved.is_empty() {
                return all;
            }
            all.extend(resolved);
        }
    }

    /// Every template resolved through `lower_pos`.
    fn through(block: &mut HeldBlock<Tag>, lower_pos: i32) -> Vec<Resolved<Tag>> {
        let mut all = Vec::new();
        loop {
            let resolved = block.resolve_through(0, lower_pos, 2).unwrap();
            if resolved.is_empty() {
                return all;
            }
            all.extend(resolved);
        }
    }

    fn expected(outcomes: &[Outcome]) -> Vec<Got> {
        outcomes.iter().map(|&(name, joined)| (name.to_owned(), joined)).collect()
    }

    /// Runs `script` on a block, checking each step, then checks the counts; the same whether
    /// the block keeps everything in memory or spills it.
    #[rstest]
    #[case::lower_end(1, vec![
        Hold(at_501("h", Some("AAA-CCG"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], true),
        Through(502, vec![("h", Some((1, Single(7))))]),
    ], counts([1, 1, 0, 0, 0, 0]))]
    #[case::upper_end(1, vec![
        Hold(at_710("h", Some("AAA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], true),
        Through(600, vec![]),
        Through(711, vec![("h", Some((1, Single(7))))]),
    ], counts([1, 0, 1, 0, 0, 0]))]
    #[case::lower_and_upper_end_of_one_group(1, vec![
        Hold(at_710("u", Some("AAA-CCC"))),
        Hold(at_501("l", Some("AAA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], true),
        Through(502, vec![("l", Some((1, Single(7))))]),
        Through(711, vec![("u", Some((1, Single(7))))]),
    ], counts([2, 1, 1, 0, 0, 0]))]
    #[case::two_groups_same_end_tie(1, vec![
        Hold(at_710("h", Some("AAA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(1), 501, 710)], true),
        Offer(2, group(520, 710), vec![pair("b", "AAA-CCC", Single(2), 520, 710)], true),
        Through(711, vec![("h", None)]),
    ], counts([1, 0, 0, 1, 0, 0]))]
    #[case::two_groups_tie_with_the_same_local_id(1, vec![
        Hold(at_710("h", Some("AAA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(0), 501, 710)], true),
        Offer(2, group(520, 710), vec![pair("b", "AAA-CCC", Single(0), 520, 710)], true),
        Through(711, vec![("h", None)]),
    ], counts([1, 0, 0, 1, 0, 0]))]
    #[case::two_groups_closer_wins(1, vec![
        Hold(at_710("h", Some("AAA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAT-CCC", Single(1), 501, 710)], true),
        Offer(2, group(520, 710), vec![pair("b", "AAA-CCC", Single(2), 520, 710)], true),
        Through(711, vec![("h", Some((2, Single(2))))]),
    ], counts([1, 0, 1, 0, 0, 0]))]
    #[case::out_of_edits(1, vec![
        Hold(at_501("h", Some("AGG-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], false),
        Through(502, vec![("h", None)]),
    ], counts([1, 0, 0, 0, 1, 0]))]
    #[case::two_contig_pair_ignored(1, vec![
        Hold(at_501("h", Some("AAA-CCC"))),
        Offer(
            1,
            GroupKey::paired(0, 501, 0, 1, 710, 1, 0, 0, 0),
            vec![pair("a", "AAA-CCC", Single(7), 501, 710)],
            false,
        ),
        Finish(vec![("h", None)]),
    ], counts([1, 0, 0, 0, 1, 0]))]
    #[case::other_lane_ignored(1, vec![
        Hold(at_501("h", Some("AAA-CCC"))),
        Offer(
            1,
            GroupKey::paired(0, 501, 0, 0, 710, 1, 1, 0, 0),
            vec![pair("a", "AAA-CCC", Single(7), 501, 710)],
            false,
        ),
        Through(502, vec![("h", None)]),
    ], counts([1, 0, 0, 0, 1, 0]))]
    #[case::missing_umi(4, vec![
        Hold(at_501("h", None)),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], false),
        Through(502, vec![("h", None)]),
    ], counts([1, 0, 0, 0, 1, 0]))]
    #[case::n_in_umi(4, vec![
        Hold(at_501("h", Some("ANA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], false),
        Through(502, vec![("h", None)]),
    ], counts([1, 0, 0, 0, 1, 0]))]
    #[case::finish_in_position_then_arrival_order(1, vec![
        Hold(at_710("x", Some("AAA-CCC"))),
        Hold(at_501("y", Some("AAA-CCC"))),
        Hold(at_501("z", None)),
        Hold(at_710("w", Some("AAA-CCC"))),
        Hold(at_501("v", Some("AAA-CCC"))),
        Finish(vec![("y", None), ("z", None), ("v", None), ("x", None), ("w", None)]),
    ], counts([5, 0, 0, 0, 5, 0]))]
    fn runs_script(
        #[case] edits: u32,
        #[case] steps: Vec<Step>,
        #[case] expected_counts: JoinCounts,
        #[values(Budget::Unlimited, Budget::RecordsOnDisk, Budget::AllOnDisk)] budget: Budget,
    ) {
        run(block(edits, budget), steps, expected_counts);
    }

    /// Runs `steps` on `block`, checking each, then checks the counts.
    fn run(mut block: HeldBlock<Tag>, steps: Vec<Step>, expected_counts: JoinCounts) {
        let half_key = GroupKey::single(0, 0, 0, 0, 0, 0);
        for (i, step) in steps.into_iter().enumerate() {
            match step {
                Hold(template) => hold(&mut block, 0, template, &half_key),
                Offer(ordinal, key, templates, kept) => {
                    let reach = block.offer_reach(ordinal, &key, &templates).unwrap();
                    assert_eq!(reach.is_some(), kept, "step {i}");
                }
                Through(lower_pos, want) => {
                    let got = through(&mut block, lower_pos);
                    assert_eq!(outcomes(&mut block, got), expected(&want), "step {i}");
                }
                Finish(want) => {
                    let got = finish(&mut block);
                    assert_eq!(outcomes(&mut block, got), expected(&want), "step {i}");
                }
            }
        }
        assert_eq!(block.counts(), expected_counts);
    }

    /// Across groups as within one, a copy joins under `paired` the molecule closer in the segment
    /// of its end, then in the whole UMI, and under any other strategy the one closer in the whole
    /// UMI, one as close leaving it unjoined. The copy reads `CCC-AAA` at 710 (R2 there); group 1's
    /// molecule is (1, 1) from it, and group 2's (0, 2) or (0, 1).
    #[rstest]
    #[case::paired_segment_closer_wins(
        Strategy::Paired,
        "AGG-CCC",
        Some((2, Single(2))),
        [1, 0, 1, 0, 0, 0]
    )]
    #[case::edit_whole_closer_wins(
        Strategy::Edit,
        "AGG-CCC",
        Some((1, Single(1))),
        [1, 0, 1, 0, 0, 0]
    )]
    #[case::adjacency_whole_closer_wins(
        Strategy::Adjacency,
        "AGG-CCC",
        Some((1, Single(1))),
        [1, 0, 1, 0, 0, 0]
    )]
    #[case::paired_same_whole_segment_closer_wins(
        Strategy::Paired,
        "AAG-CCC",
        Some((2, Single(2))),
        [1, 0, 1, 0, 0, 0]
    )]
    #[case::edit_same_whole_unjoined(Strategy::Edit, "AAG-CCC", None, [1, 0, 0, 1, 0, 0])]
    #[case::adjacency_same_whole_unjoined(Strategy::Adjacency, "AAG-CCC", None, [1, 0, 0, 1, 0, 0])]
    fn two_groups_rank_by_the_end_segment_only_under_paired(
        #[case] strategy: Strategy,
        #[case] second: &str,
        #[case] joined: Option<(u64, MoleculeId)>,
        #[case] expected_counts: [u64; 6],
        #[values(Budget::Unlimited, Budget::RecordsOnDisk, Budget::AllOnDisk)] budget: Budget,
    ) {
        let steps = vec![
            Hold(at_710("h", Some("AAA-CCC"))),
            Offer(1, group(501, 710), vec![pair("a", "AAA-CCT", Single(1), 501, 710)], true),
            Offer(2, group(520, 710), vec![pair("b", second, Single(2), 520, 710)], true),
            Through(711, vec![("h", joined)]),
        ];
        run(block_with(reader_under(strategy), 2, budget), steps, counts(expected_counts));
    }

    /// Resolving the end of a contig empties the block and starts a new contig; the counts carry
    /// on.
    #[rstest]
    fn counts_carry_across_contigs(#[values(Budget::Unlimited, Budget::AllOnDisk)] budget: Budget) {
        let mut block = block(1, budget);
        let key = GroupKey::single(0, 0, 0, 0, 0, 0);
        hold(&mut block, 0, at_501("a", Some("AAA-CCC")), &key);
        assert_eq!(block.offer_reach(1, &group(900, 950), &[]).unwrap(), None);
        assert_eq!(finish(&mut block).len(), 1);
        hold(&mut block, 1, at_501("b", Some("AAA-CCC")), &key);
        assert_eq!(finish(&mut block).len(), 1);
        assert_eq!(block.counts(), counts([2, 0, 0, 0, 2, 0]));
    }

    /// `offer_reach` gives the position of the farthest end of the group with a candidate, which
    /// is how long the group's output must be kept; and a resolved template carries the key it
    /// was held with, at its mapped end, its tag, and its records unchanged.
    #[rstest]
    #[case::lower_end(vec![at_501("l", Some("AAA-CCC"))], Some(501))]
    #[case::upper_end(vec![at_710("u", Some("AAA-CCC"))], Some(710))]
    #[case::both_ends(vec![at_501("l", Some("AAA-CCC")), at_710("u", Some("AAA-CCC"))], Some(710))]
    #[case::no_candidate(vec![at_501("l", Some("GGG-CCC"))], None)]
    fn offer_reach_is_the_farthest_matched_end(
        #[case] held: Vec<Template>,
        #[case] expected: Option<i32>,
        #[values(Budget::Unlimited, Budget::AllOnDisk)] budget: Budget,
    ) {
        let key = GroupKey::single(0, 501, 0, 0, 0, 7);
        let mut block = block(1, budget);
        let records: Vec<Vec<Vec<u8>>> = held
            .iter()
            .map(|t| t.records().iter().map(|r| r.as_ref().to_vec()).collect())
            .collect();
        for (i, template) in held.into_iter().enumerate() {
            block.hold(0, template, &key, (9, u32::try_from(i).unwrap())).unwrap();
        }
        let pairs = [pair("p", "AAA-CCC", Single(7), 501, 710)];
        assert_eq!(block.offer_reach(1, &group(501, 710), &pairs).unwrap(), expected);
        for resolved in finish(&mut block) {
            assert_eq!(resolved.tag.0, 9);
            let template = block.records().take(resolved.template).unwrap();
            let (pos, strand) = mapped_end(&template);
            assert_eq!(resolved.key, GroupKey { pos1: pos, strand1: strand, ..key });
            let got: Vec<Vec<u8>> =
                template.records().iter().map(|r| r.as_ref().to_vec()).collect();
            assert_eq!(got, records[resolved.tag.1 as usize], "the records come back unchanged");
        }
    }

    /// A group of pairs across contigs is offered at its lower end and at its far end, each to
    /// the templates held on that end's contig; a template joins it at either end.
    #[rstest]
    fn a_pair_across_contigs_is_offered_at_either_end(
        #[values(Budget::Unlimited, Budget::AllOnDisk)] budget: Budget,
    ) {
        let key = GroupKey::paired(0, 501, 0, 2, 710, 1, 0, 0, 0);
        let pairs = [cross_pair_template("a", "AAA-CCC", Single(7), (0, 501), (2, 710))];
        let mut block = block(1, budget);
        hold(&mut block, 0, at_501("l", Some("AAA-CCC")), &GroupKey::single(0, 501, 0, 0, 0, 7));
        let far = half_template_on("f", Some("AAA-CCC"), (2, 700), true, true);
        hold(&mut block, 2, far, &GroupKey::single(2, 710, 1, 0, 0, 7));
        hold(&mut block, 0, at_710("o", Some("AAA-CCC")), &GroupKey::single(0, 710, 1, 0, 0, 7));
        assert!(block.offer_lower_end(1, &key, &pairs).unwrap());
        let ends = GroupEnds::new(&pairs, &key, block.reader, block.edits);
        assert!(block.offer_far_end(1, &key, &ends).unwrap());
        let resolved = finish(&mut block);
        let got = outcomes(&mut block, resolved);
        let joined = Some((1, Single(7)));
        assert_eq!(got, expected(&[("l", joined), ("o", None), ("f", joined)]));
        assert_eq!(block.counts(), counts([3, 1, 1, 0, 1, 0]));
    }

    /// The resolved template carries whether any full pair gave it a candidate (all `--no-umi`
    /// needs to mark it).
    #[rstest]
    #[case::candidate(false, Some("AAA-CCC"), true)]
    #[case::umi_beyond_the_edits(false, Some("GGG-CCC"), false)]
    #[case::no_umi_any_pair(true, Some("GGG-CCC"), true)]
    #[case::no_pair_at_its_end(false, None, false)]
    fn resolved_carries_tag_and_candidates(
        #[case] no_umi: bool,
        #[case] pair_umi: Option<&str>,
        #[case] expected: bool,
    ) {
        let key = GroupKey::single(0, 501, 0, 0, 0, 7);
        let reader = EndReader::new(*SamTag::RX, no_umi, !no_umi, false, None);
        let mut block = block_with(reader, 1, Budget::Unlimited);
        block.hold(0, at_501("a", Some("AAA-CCC")), &key, (0, 0)).unwrap();
        block.hold(0, at_710("b", Some("TTT-CCC")), &key, (0, 1)).unwrap();
        if let Some(umi) = pair_umi {
            block.offer_reach(1, &group(501, 900), &[pair("p", umi, Single(7), 501, 900)]).unwrap();
        }
        let got: Vec<(Tag, bool)> =
            finish(&mut block).iter().map(|r| (r.tag, r.had_candidates)).collect();
        // The template at 710 has no pair at its end.
        assert_eq!(got, vec![((0, 0), expected), ((0, 1), false)]);
    }

    /// A group records one candidate record for a held template, however many of its pairs are
    /// candidates (here every pair, each its own molecule, under `--no-umi`).
    #[test]
    fn a_group_records_one_candidate_per_held_template() {
        let key = GroupKey::single(0, 501, 0, 0, 0, 7);
        let reader = EndReader::new(
            *SamTag::RX,
            true,  // no_umi
            false, // by_segment
            false, // segment_first
            None,
        );
        let mut block = block_with(reader, 0, Budget::Unlimited);
        hold(&mut block, 0, at_501("h", Some("AAA-CCC")), &key);
        let pairs: Vec<Template> =
            (0..100).map(|id| pair(&format!("p{id}"), "AAA-CCC", Single(id), 501, 710)).collect();
        assert!(block.offer_reach(1, &group(501, 710), &pairs).unwrap().is_some());
        assert_eq!(block.next_offer, 1);
        assert_eq!(finish(&mut block)[0].joined, None, "100 molecules are as close");
        assert_eq!(block.counts(), counts([1, 0, 0, 1, 0, 0]));
        assert!(block.offers.is_empty());
    }

    /// The copy `AAA-CCC` (R1 mapped at 501) is offered a molecule of each of several groups in
    /// turn; it joins the closest, and two groups as close leave it unjoined. Under `paired`,
    /// `AAA-CCT` (0, 1) is closer than `AAT-CCC` (1, 1); under any other strategy the two are as
    /// close.
    #[rstest]
    #[case::tie_then_better(
        Strategy::Adjacency,
        &["AAT-CCC", "AAT-CCC", "AAA-CCC"],
        Some((2, Single(9))),
        [1, 1, 0, 0, 0, 0],
    )]
    #[case::better_then_tie(
        Strategy::Adjacency,
        &["AAA-CCC", "AAT-CCC", "AAA-CCC"],
        None,
        [1, 0, 0, 1, 0, 0],
    )]
    #[case::first_best_survives(
        Strategy::Adjacency,
        &["AAA-CCC", "AAT-CCC", "AAA-CCT"],
        Some((0, Single(9))),
        [1, 1, 0, 0, 0, 0],
    )]
    #[case::paired_segment_before_whole(
        Strategy::Paired,
        &["AAT-CCC", "AAA-CCT"],
        Some((1, Single(9))),
        [1, 1, 0, 0, 0, 0],
    )]
    #[case::adjacency_whole_only_tie(
        Strategy::Adjacency,
        &["AAT-CCC", "AAA-CCT"],
        None,
        [1, 0, 0, 1, 0, 0],
    )]
    fn candidate_arrival_order_is_reduced_exactly(
        #[case] strategy: Strategy,
        #[case] umis: &[&str],
        #[case] expected: Option<(u64, MoleculeId)>,
        #[case] expected_counts: [u64; 6],
        #[values(0, 256, 8192, usize::MAX)] budget: usize,
    ) {
        let dir = SpillDir::new(Vec::new());
        let mut block = HeldBlock::new(reader_under(strategy), 1, &dir, budget, budget);
        block.offers.set_run_floor(0);
        let template = at_501("h", Some("AAA-CCC"));
        let records: Vec<_> = template.records().iter().map(|r| r.as_ref().to_vec()).collect();
        hold(&mut block, 0, template, &GroupKey::single(0, 501, 0, 0, 0, 0));
        for (i, umi) in umis.iter().enumerate() {
            let pairs = [pair("p", umi, Single(9), 501, 710)];
            assert!(
                block
                    .offer_reach(u64::try_from(i).unwrap(), &group(501, 710), &pairs)
                    .unwrap()
                    .is_some()
            );
        }
        // Four events exceed the event half of an 8192-byte key budget but fit the whole
        // budget. This both checks the split and puts every competitor in one disk run.
        for ordinal in umis.len()..4 {
            let pairs = [pair("p", "AAT-CCC", Single(9), 501, 710)];
            block.offer_reach(u64::try_from(ordinal).unwrap(), &group(501, 710), &pairs).unwrap();
        }
        if budget == 8192 {
            assert_eq!(dir.counts().runs, 1, "all competitors share one spilled run");
        }
        let mut done = block.finish_contig(1).unwrap();
        assert_eq!(done.len(), 1);
        let resolved = done.pop().unwrap();
        assert_eq!(resolved.joined, expected);
        let template = block.records().take(resolved.template).unwrap();
        assert_eq!(
            template.records().iter().map(|r| r.as_ref().to_vec()).collect::<Vec<_>>(),
            records
        );
        assert!(block.finish_contig(1).unwrap().is_empty());
        assert!(block.offers.is_empty());
        assert_eq!(block.counts(), counts(expected_counts));
    }

    #[rstest]
    #[case::reach(0)]
    #[case::lower(1)]
    #[case::far(2)]
    #[case::kept_far(3)]
    fn candidate_spill_errors_reach_the_matching_caller(#[case] end: u8) {
        let mut block = block(0, Budget::Unlimited);
        let template =
            if end >= 2 { at_710("h", Some("AAA-CCC")) } else { at_501("h", Some("AAA-CCC")) };
        hold(&mut block, 0, template, &GroupKey::single(0, 501, 0, 0, 0, 0));
        let not_a_directory = tempfile::NamedTempFile::new().unwrap();
        block.offers =
            SortedSpill::new(SpillDir::new(vec![not_a_directory.path().join("spill")]), 0);
        let key = group(501, 710);
        let pairs = [pair("p", "AAA-CCC", Single(7), 501, 710)];
        let error = match end {
            0 => block.offer_reach(0, &key, &pairs).unwrap_err(),
            1 => block.offer_lower_end(0, &key, &pairs).unwrap_err(),
            2 => {
                let ends = GroupEnds::new(&pairs, &key, block.reader, block.edits);
                block.offer_far_end(0, &key, &ends).unwrap_err()
            }
            _ => {
                let far = FarEnd::read(&pairs, &key, block.reader);
                block.offer_kept_far_end(0, &far).unwrap_err()
            }
        };
        assert!(matches!(error.kind(), io::ErrorKind::NotADirectory | io::ErrorKind::Other));
        assert_eq!(block.counts(), counts([1, 0, 0, 0, 0, 0]));
    }

    #[test]
    fn kept_far_end_stops_at_first_candidate_write_error() {
        let mut block = block(0, Budget::Unlimited);
        let key = group(501, 710);
        for name in ["first", "second"] {
            hold(&mut block, 0, at_710(name, Some("AAA-CCC")), &key);
        }
        let not_a_directory = tempfile::NamedTempFile::new().unwrap();
        block.offers =
            SortedSpill::new(SpillDir::new(vec![not_a_directory.path().join("spill")]), 0);
        // If the visitor continues after the failed write, the next offer instead overflows.
        block.next_offer = u64::MAX - 1;
        let pairs = [pair("p", "AAA-CCC", Single(7), 501, 710)];
        let far = FarEnd::read(&pairs, &key, block.reader);
        let error = block.offer_kept_far_end(0, &far).unwrap_err();
        assert!(!error.to_string().contains("offer sequence"));
        assert!(matches!(error.kind(), io::ErrorKind::NotADirectory | io::ErrorKind::Other));
        assert_eq!(block.next_offer, u64::MAX);
        assert_eq!(block.counts(), counts([2, 0, 0, 0, 0, 0]));
    }

    #[test]
    fn candidate_sequence_overflow_fails_before_appending() {
        let mut block = block(0, Budget::Unlimited);
        hold(&mut block, 0, at_501("h", Some("AAA-CCC")), &GroupKey::single(0, 501, 0, 0, 0, 0));
        block.next_offer = u64::MAX;
        let pairs = [pair("p", "AAA-CCC", Single(7), 501, 710)];
        let error = block.offer_reach(0, &group(501, 710), &pairs).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::Other);
        assert!(error.to_string().contains("offer sequence"));
        assert_eq!(block.next_offer, u64::MAX);
        assert!(block.offers.is_empty());
        assert_eq!(finish(&mut block)[0].joined, None);
        assert_eq!(block.counts(), counts([1, 0, 0, 0, 1, 0]));
    }

    #[rstest]
    #[case::one_run(usize::MAX)]
    #[case::many_runs(0)]
    fn one_slot_reduces_many_candidates_without_materializing_them(#[case] budget: usize) {
        const OFFERS: u64 = 1024;
        let mut block = HeldBlock::new(
            reader_under(Strategy::Adjacency),
            1,
            &SpillDir::new(Vec::new()),
            budget,
            0,
        );
        block.offers.set_run_floor(1024);
        hold(&mut block, 0, at_501("h", Some("AAA-CCC")), &GroupKey::single(0, 501, 0, 0, 0, 0));
        let worse = [pair("p", "AAT-CCC", Single(7), 501, 710)];
        for ordinal in 0..OFFERS {
            assert!(block.offer_reach(ordinal, &group(501, 710), &worse).unwrap().is_some());
        }
        let better = [pair("p", "AAA-CCC", Single(8), 501, 710)];
        block.offer_reach(OFFERS, &group(501, 710), &better).unwrap();
        let before = block.offers.entries_read();
        let done = finish(&mut block);
        assert_eq!(done.len(), 1);
        assert_eq!(done[0].joined, Some((OFFERS, Single(8))));
        assert!(block.offers.is_empty());
        let reads = block.offers.entries_read() - before;
        // Measured after the runs are written: 2,088 reads for 1,025 events, about two per event,
        // the bound being 3 per event. Re-reading the slot's events for each batch (a probe) reads
        // 10,809 here, and a batch-by-batch rescan of the history would read about
        // OFFERS^2 / (2 * EVENT_CHUNK), about 8,200; either is above the bound.
        assert!(
            reads < 3 * (OFFERS + 1),
            "bounded batches do not rescan candidate history: {reads}"
        );
        assert_eq!(block.counts(), counts([1, 1, 0, 0, 0, 0]));
    }

    /// The capacity bound of the candidate events, with the production run floor and file
    /// staging (1 MiB each), stays under its fixed allowance, 25 MiB beyond the larger of half the
    /// key budget and the run floor, after every possible run level is occupied. A budget whose
    /// half is under the run floor costs the floor; a larger one adds what its half exceeds it by.
    /// The file staging is charged: the bound with 1 MiB of it exceeds the bound with none by at
    /// least the staging buffers the spill keeps (at least three of them).
    #[rstest]
    #[case::zero(0)]
    #[case::one_mebibyte(1 << 20)]
    #[case::eight_mebibytes(8 << 20)]
    fn event_capacity_bound_includes_production_allowances(#[case] key_budget: usize) {
        const MIB: usize = 1 << 20;
        let bound_staged = |key_budget: usize, staging: usize| {
            SortedSpill::<EventKey, Offered>::candidate_capacity_bound(key_budget / 2, MIB, staging)
                + EVENT_CHUNK * size_of::<(EventKey, Offered)>()
                + size_of::<Best>()
        };
        let bound = |key_budget: usize| bound_staged(key_budget, MIB);
        let budget = key_budget / 2;
        assert!(bound(key_budget) < budget.max(MIB) + 25 * MIB, "{}", bound(key_budget));
        assert_eq!(bound(key_budget) - bound(0), budget.saturating_sub(MIB));
        let staging = bound(key_budget) - bound_staged(key_budget, 0);
        assert!(staging >= 3 * MIB, "the file staging is charged: {staging}");
    }

    #[rstest]
    #[case::slots_32(32)]
    #[case::slots_256(256)]
    fn singleton_candidates_have_bounded_resident_storage(#[case] n: u32) {
        const RUN_FLOOR: usize = 1024;
        let mut block = block(0, Budget::AllOnDisk);
        block.offers.set_run_floor(RUN_FLOOR);
        let key = GroupKey::single(0, 0, 0, 0, 0, 0);
        let mut inventory = Vec::new();
        for i in 0..n {
            let pos = 501 + i32::try_from(i).unwrap();
            let template = half_template(&format!("h{i}"), Some("AAA-CCC"), pos - 1, false, false);
            inventory
                .push(template.records().iter().map(|r| r.as_ref().to_vec()).collect::<Vec<_>>());
            hold(&mut block, 0, template, &key);
        }
        let mut peak = 0;
        for i in 0..n {
            let pos = 501 + i32::try_from(i).unwrap();
            let key = GroupKey::paired(0, pos, 0, 2, pos + 100, 1, 0, 0, 0);
            let pairs = [cross_pair_template("p", "AAA-CCC", Single(7), (0, pos), (2, pos + 100))];
            assert!(block.offer_lower_end(u64::from(i), &key, &pairs).unwrap());
            assert!(block.resolve_through(0, 501, 1).unwrap().is_empty());
            peak = peak.max(block.offers.resident_tree_bytes());
        }
        // Run read buffers hold at most what a run holds, so total resident capacity follows the
        // data written at these sizes and cannot be bounded independently of it; the tree and
        // batch bounds below are the ones that do not depend on the number of slots.
        assert!(
            block.offers.peak_tree_bytes()
                <= RUN_FLOOR + 3 * sorted_node_bound::<EventKey, Offered>(),
            "candidate tree grows with held slots: {}",
            block.offers.peak_tree_bytes()
        );
        assert!(
            peak <= RUN_FLOOR + 3 * sorted_node_bound::<EventKey, Offered>(),
            "candidate storage grows with held slots: {peak}"
        );
        assert_eq!(block.offers.merge_width(), 8);
        let reads_before = block.offers.entries_read();
        for (i, expected) in inventory.into_iter().enumerate() {
            let mut done = block.finish_contig(1).unwrap();
            assert_eq!(done.len(), 1);
            let resolved = done.pop().unwrap();
            assert_eq!(resolved.joined, Some((u64::try_from(i).unwrap(), Single(7))));
            let template = block.records().take(resolved.template).unwrap();
            assert_eq!(
                template.records().iter().map(|r| r.as_ref().to_vec()).collect::<Vec<_>>(),
                expected
            );
        }
        assert!(block.finish_contig(1).unwrap().is_empty());
        assert_eq!(block.counts(), counts([u64::from(n), u64::from(n), 0, 0, 0, 0]));
        let reads = block.offers.entries_read() - reads_before;
        // Measured over the reduction, after the runs are written. Each `pop_while` rebuilds its
        // heap by reading the head of every live run, and reads about two entries for each entry
        // it pops. That is 6.8 reads per slot at 32 slots and 7.0 at 256, flat across the sizes;
        // the bound is 10 per slot. A probe that re-reads the whole event history for each batch
        // reads 38 per slot at 32 slots and 263 at 256, and fails it.
        assert!(reads < u64::from(n) * 10, "no full-history scan per slot: {reads}");
    }

    /// With every key and record on disk, many templates at many ends (enough to merge runs of
    /// keys) resolve exactly as in memory: same joins, same order, same records.
    #[test]
    fn many_spilled_templates_resolve_as_in_memory() {
        let key = GroupKey::single(0, 0, 0, 0, 0, 0);
        let script = |budget: Budget| {
            let mut block = block(1, budget);
            // Arrival order is not end order: the ends cycle over 40 positions.
            for i in 0..600u32 {
                let pos = 500 + i32::try_from(i * 7 % 40).unwrap();
                let umi = ["AAA-CCC", "GGG-TTT", "ACG-TGC"][(i % 3) as usize];
                let name = format!("h{i}");
                let template = if i % 2 == 0 {
                    half_template(&name, Some(umi), pos, false, false)
                } else {
                    half_template(&name, Some(umi), pos - 9, true, true)
                };
                hold(&mut block, 0, template, &key);
            }
            let mut got = Vec::new();
            for lower in 501..560 {
                let resolved = through(&mut block, lower);
                got.extend(outcomes(&mut block, resolved));
                let pairs = [pair("p", "AAA-CCC", Single(1), lower, lower + 9)];
                block
                    .offer_reach(u64::try_from(lower).unwrap(), &group(lower, lower + 9), &pairs)
                    .unwrap();
            }
            let resolved = finish(&mut block);
            got.extend(outcomes(&mut block, resolved));
            (got, block.counts())
        };
        let (in_memory, counts) = script(Budget::Unlimited);
        assert_eq!(in_memory.len(), 600);
        assert!(counts.joined_lower > 0 && counts.joined_upper > 0, "{counts:?}");
        assert_eq!(script(Budget::RecordsOnDisk), (in_memory.clone(), counts));
        assert_eq!(script(Budget::AllOnDisk), (in_memory, counts));
    }
}

//! Pairs across contigs kept aside from the stream until their copies have been matched.
//!
//! On stamped input (`fgumi zipper`, then `fgumi sort`), the pairs across contigs whose lower end
//! is on a contig come at its head, after its half-mapped templates and before its pairs on one
//! contig. A half-mapped copy may share either end of such a pair: its lower end, on that contig,
//! or its far end, on a later one. So `fgumi group`'s join does not write such a group where it
//! comes: it offers its lower end to the copies held there, keeps the group here, attaches the
//! copies that join it ([`SetAside::attach`]), offers its far end to the copies held on its far
//! contig ([`SetAside::far_ends_on`]), attaches those that join it there too, and takes it back
//! once the stream has passed that contig's pairs, in the order it is written there
//! ([`SetAside::drain`]): by the key it sorts at with the "carried" form of `tc`, which places it
//! after the far contig's pairs on one contig (and its pairs across contigs without a form) and
//! before its tail.
//!
//! Memory decides only where a group is kept, never what is written. The store's budget is
//! shared, and each part spills to disk past its share:
//!
//! - the groups' records (templates and attached copies), parked in a [`RecordSpill`]: the rest of
//!   the budget, twelve sixteenths plus rounding;
//! - the groups' keys, in a [`SortedSpill`] in the order they are taken back (far contig,
//!   template-coordinate key in the "carried" form, id): a sixteenth;
//! - the UMIs of the groups' far ends ([`EndEntries`]), in a [`SortedSpill`] by far end: an
//!   eighth. The matching index ([`GroupEnds`]) is rebuilt from them when it is needed.
//! - the ids physically taken back on the partially drained far contig, in a [`SortedSpill`]:
//!   a sixteenth, with a conservative full B-tree node charged per id.
//!
//! What stays in memory outside the budget is a few words for each copy attached and not yet
//! written (the handle of its parked records, by group: about 48 bytes), so it grows with the
//! copies joined to groups still kept, not with the groups kept; it is at most one handle per
//! half-mapped template of the contigs between a group's lower and far contig, and its peak is
//! logged ([`SetAside::peak_copies`]). Retired ids spill independently of records and are dropped
//! with the completed far contig's far ends, not retained for the lifetime of the stream.

use std::io;

use ahash::AHashMap;
use fgumi_bam_io::GroupKey;

use super::output::TailKey;
use super::spill::{
    Codec, DecodedSize, Extent, Parked, RECORD_READ_ERROR_BYTES, RecordSpill, SortedSpill,
    SpillDir, Weighed, decoded_template_heap_bound, decoded_vec_bytes, sorted_node_bound,
};
use super::{EndEntries, EndReader, GroupEnds};
use crate::pipeline::steps::group::processor::FilteredPositionGroup;
use crate::template::Template;

/// The id of a group set aside, from [`SetAside::new_id`]: unique, and never the ordinal of a
/// group that is not set aside (its top bit is set).
pub(crate) type GroupId = u64;

/// The bit every [`GroupId`] has set.
const SET_ASIDE_BIT: u64 = 1 << 63;

/// Retirement work is independent of payload demand; disk values are discarded without decoding.
const RETIRE_CHUNK: usize = 64;

/// Whether `id` is the id of a group set aside rather than the ordinal of another group.
pub(crate) fn is_set_aside_id(id: u64) -> bool {
    id & SET_ASIDE_BIT != 0
}

/// Where a group sorts in the store, which is the order it is taken back in: the contig of its far
/// end, its template-coordinate key with the "carried" form of `tc` (as it is written on its far
/// contig, so it compares with the keys of that contig's records), then its id.
type Slot = (i32, TailKey, GroupId);

/// Where a group's far end sorts in the far-end index: contig, position, then id.
type FarSlot = (i32, i32, GroupId);

/// A physically retired id needs no value beyond its presence in the sorted store.
struct Retired;

impl Codec for Retired {
    fn encode(&self, _: &mut Vec<u8>) {}
    fn encoded_len(&self) -> usize {
        0
    }
    fn decode(_: &mut &[u8]) -> io::Result<Self> {
        Ok(Self)
    }
}

impl Weighed for Retired {
    fn weight(&self) -> usize {
        sorted_node_bound::<GroupId, Self>()
    }
}

/// Physical prefix drainage leaves indexed retired ids on at most one far contig.
struct Retirement {
    tid: i32,
    ids: SortedSpill<GroupId, Retired>,
}

impl Retirement {
    /// Looks up an exact id, including spilled ids, without collecting a range.
    fn contains(&mut self, id: GroupId) -> io::Result<bool> {
        let mut found = false;
        self.ids.visit_range(&id, &id, |_, _| found = true)?;
        Ok(found)
    }
}

/// A group kept aside, as it is parked: what is written of it.
struct Aside {
    key: GroupKey,
    templates: Vec<Template>,
    too_long_to_correct: u64,
    mi_base: Option<u64>,
}

impl Codec for Aside {
    fn encode(&self, out: &mut Vec<u8>) {
        self.key.encode(out);
        self.templates.encode(out);
        self.too_long_to_correct.encode(out);
        self.mi_base.encode(out);
    }
    fn encoded_len(&self) -> usize {
        self.key.encoded_len()
            + self.templates.encoded_len()
            + self.too_long_to_correct.encoded_len()
            + self.mi_base.encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        Ok(Aside {
            key: Codec::decode(input)?,
            templates: Codec::decode(input)?,
            too_long_to_correct: Codec::decode(input)?,
            mi_base: Codec::decode(input)?,
        })
    }
}

impl Weighed for Aside {
    fn weight(&self) -> usize {
        self.templates.iter().fold(
            size_of::<Aside>()
                .saturating_add(self.templates.capacity().saturating_mul(size_of::<Template>())),
            |bytes, template| bytes.saturating_add(template.heap_size()),
        )
    }
}

impl DecodedSize for Aside {
    fn decoded_bound(encoded: usize) -> usize {
        // An empty Template is the shortest encoding: record count, six absent ranges, MI and
        // absent cached UMI position. Every template consumes at least that many bytes, even if
        // it has no records. The key, counters and MI base own no heap allocations.
        let templates = encoded / Template::new().encoded_len();
        size_of::<Aside>()
            .saturating_add(decoded_vec_bytes::<Template>(templates))
            .saturating_add(decoded_template_heap_bound(encoded, templates))
    }
}

/// A key's value in the store: the group, parked.
struct Stored(Parked<Aside>);

impl Codec for Stored {
    fn encode(&self, out: &mut Vec<u8>) {
        self.0.encode(out);
    }
    fn encoded_len(&self) -> usize {
        self.0.encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        Ok(Stored(Codec::decode(input)?))
    }
}

/// A stored key's own bytes: its group is counted where it is parked.
impl Weighed for Stored {
    fn weight(&self) -> usize {
        size_of::<Stored>()
    }
}

/// The far end of a group kept aside: its key, and the UMIs of its pairs at that end.
struct FarEnds {
    key: GroupKey,
    ends: EndEntries,
}

impl Codec for FarEnds {
    fn encode(&self, out: &mut Vec<u8>) {
        self.key.encode(out);
        self.ends.encode(out);
    }
    fn encoded_len(&self) -> usize {
        self.key.encoded_len() + self.ends.encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        Ok(FarEnds { key: Codec::decode(input)?, ends: Codec::decode(input)? })
    }
}

impl Weighed for FarEnds {
    fn weight(&self) -> usize {
        size_of::<FarEnds>() + self.ends.heap_size()
    }
}

/// A group taken back from the store ([`SetAside::drain`]).
pub(crate) struct SetAsideGroup {
    /// The id it was set aside with.
    pub(crate) id: GroupId,
    /// The key of its position group.
    pub(crate) key: GroupKey,
    /// Its templates, with the molecules (local to the group) they were given.
    pub(crate) templates: Vec<Template>,
    /// Its count of UMIs too long to correct.
    pub(crate) too_long_to_correct: u64,
    /// The first global molecule id reserved for its molecules when it was set aside.
    pub(crate) mi_base: Option<u64>,
    /// The copies attached to it, in the order they were attached, each with its molecule.
    pub(crate) copies: Vec<Template>,
}

/// The groups of pairs across contigs set aside, until they are written.
pub(crate) struct SetAside {
    keys: SortedSpill<Slot, Stored>,
    /// Inclusive end of the prefix already assigned to output markers. Its records remain in
    /// `keys` until drained, but cannot be scheduled again or end a later contig's pairs.
    scheduled_through: Option<Slot>,
    far_ends: SortedSpill<FarSlot, FarEnds>,
    records: RecordSpill,
    /// The copies attached to each group that has any.
    copies: AHashMap<GroupId, Vec<Parked<Template>>>,
    /// The copies in `copies`, and the most there were at once.
    copies_held: usize,
    peak_copies: usize,
    next_id: u64,
    reader: EndReader,
    edits: u32,
    dir: SpillDir,
    /// The groups taken back whose far ends are still indexed (their far contig has groups kept):
    /// [`SetAside::far_ends_on`] skips them.
    taken_back: Option<Retirement>,
    retirement_budget: usize,
    #[cfg(test)]
    pub(crate) readback_peak_owned: usize,
}

impl SetAside {
    /// A store that keeps within `budget` bytes in memory (shared as the module docs say), spills
    /// under `dir` past it, and reads and matches the groups' far ends as `reader` reads them,
    /// within `edits`.
    pub(crate) fn new(budget: u64, dir: SpillDir, reader: EndReader, edits: u32) -> Self {
        let budget = usize::try_from(budget).unwrap_or(usize::MAX);
        let (keys, far_ends, retirement_budget) = (budget / 16, budget / 8, budget / 16);
        Self {
            keys: SortedSpill::new(dir.clone(), keys),
            scheduled_through: None,
            far_ends: SortedSpill::new(dir.clone(), far_ends),
            records: RecordSpill::new(dir.clone(), budget - keys - far_ends - retirement_budget),
            copies: AHashMap::new(),
            copies_held: 0,
            peak_copies: 0,
            next_id: 0,
            reader,
            edits,
            dir,
            taken_back: None,
            retirement_budget,
            #[cfg(test)]
            readback_peak_owned: 0,
        }
    }

    /// A new id for a group about to be set aside.
    pub(crate) fn new_id(&mut self) -> GroupId {
        let id = SET_ASIDE_BIT | self.next_id;
        self.next_id += 1;
        id
    }

    /// Whether no group is kept.
    pub(crate) fn is_empty(&self) -> bool {
        self.keys.is_empty()
    }

    /// Reserves the next prefix for an output marker, returning whether it contains any new
    /// groups. `limit` must sort on `through_tid` or a later contig; every earlier contig is
    /// included. Future inserts must have far contigs beyond `through_tid`. The records stay
    /// available to [`SetAside::drain`] until the marker is consumed.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn schedule_through(
        &mut self,
        through_tid: i32,
        limit: Option<TailKey>,
    ) -> io::Result<bool> {
        let Some((far_tid, carried, _)) = self.first_unscheduled()? else {
            return Ok(false);
        };
        if far_tid > through_tid || limit.is_some_and(|limit| carried > limit) {
            return Ok(false);
        }
        self.scheduled_through =
            Some((through_tid, limit.unwrap_or((u64::MAX, u64::MAX, u64::MAX)), GroupId::MAX));
        Ok(true)
    }

    /// The first group not yet assigned to an output marker, regardless of drainage.
    fn first_unscheduled(&mut self) -> io::Result<Option<Slot>> {
        match self.scheduled_through {
            Some(after) => self.keys.first_key_after(&after),
            None => self.keys.first_key(),
        }
    }

    /// The contig of the far end of the first group not yet scheduled for output, if any.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn next_far_tid(&mut self) -> io::Result<Option<i32>> {
        Ok(self.first_unscheduled()?.map(|(far_tid, _, _)| far_tid))
    }

    /// The most copies attached to groups not yet taken back at once.
    pub(crate) fn peak_copies(&self) -> usize {
        self.peak_copies
    }

    /// Whether the group `id` has been taken back while its far contig still has groups kept (a
    /// group taken back longer ago is no longer recorded).
    ///
    /// # Errors
    ///
    /// Returns an error if the retired-id store cannot be read.
    pub(crate) fn was_taken_back(&mut self, id: GroupId) -> io::Result<bool> {
        self.taken_back.as_mut().map_or(Ok(false), |retired| retired.contains(id))
    }

    /// Sets aside `group`, a group of pairs across contigs, with id `id` (from
    /// [`SetAside::new_id`]) and `carried`, its template-coordinate key with the "carried" form of
    /// `tc`. Its filter counts and input record count are not kept: the caller writes them where
    /// the group came. Its far contig must not precede a partially drained far contig. The join
    /// inserts only at a contig's head, with far contigs beyond it; physical drains consume older
    /// output markers, whose far contigs are at or before that input contig.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written or the far contig precedes the
    /// partially drained contig.
    pub(crate) fn insert(
        &mut self,
        id: GroupId,
        group: FilteredPositionGroup,
        carried: TailKey,
    ) -> io::Result<()> {
        debug_assert!(is_set_aside_id(id), "a set-aside group's id comes from new_id");
        let FilteredPositionGroup { key, templates, too_long_to_correct, mi_base, .. } = group;
        if self.taken_back.as_ref().is_some_and(|retired| key.ref_id2 < retired.tid) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "a set-aside group precedes a partially drained far contig",
            ));
        }
        let ends = EndEntries::read(&templates, &key, self.reader, true);
        let (records, dir) = (&mut self.records, &self.dir);
        self.far_ends.insert((key.ref_id2, key.pos2, id), FarEnds { key, ends }, |_| Ok(()))?;
        let aside = records.park(Aside { key, templates, too_long_to_correct, mi_base })?;
        if aside.is_on_disk() {
            dir.count_set_aside();
        }
        self.keys.insert((key.ref_id2, carried, id), Stored(aside), |stored| {
            if !stored.0.is_on_disk() {
                records.harden(&mut stored.0)?;
                dir.count_set_aside();
            }
            Ok(())
        })
    }

    /// Calls `visit` with the id, key and far-end index of every group kept whose far end is on
    /// contig `tid` at a position in `lo..=hi`, in no particular order (a group already taken back
    /// is skipped).
    ///
    /// # Errors
    ///
    /// Returns the first spill-read or visitor error, without visiting later groups.
    pub(crate) fn far_ends_on(
        &mut self,
        tid: i32,
        lo: i32,
        hi: i32,
        mut visit: impl FnMut(GroupId, &GroupKey, &GroupEnds) -> io::Result<()>,
    ) -> io::Result<()> {
        let (reader, edits, taken_back) = (self.reader, self.edits, &mut self.taken_back);
        let (first, last) = ((tid, lo, GroupId::MIN), (tid, hi, GroupId::MAX));
        self.far_ends.try_visit_range(&first, &last, |&(_, _, id), FarEnds { key, ends }| {
            let retired = taken_back.as_mut().map_or(Ok(false), |retired| retired.contains(id))?;
            if !retired {
                visit(id, key, &GroupEnds::from_entries(ends, reader, edits))?;
            }
            Ok(())
        })
    }

    /// Attaches `copy`, with the molecule it takes in the group, to the group `id`, which must be
    /// kept.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read or written, or the id is retired.
    pub(crate) fn attach(&mut self, id: GroupId, copy: Template) -> io::Result<()> {
        debug_assert!(is_set_aside_id(id), "group {id} is set aside");
        if self.was_taken_back(id)? {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "a copy joins a retired group",
            ));
        }
        let copy = self.records.park(copy)?;
        self.copies.entry(id).or_default().push(copy);
        self.copies_held += 1;
        self.peak_copies = self.peak_copies.max(self.copies_held);
        Ok(())
    }

    /// Inspects a bounded eligible prefix without consuming keys or payloads. The callback
    /// receives each complete group's ownership/conversion reservation and decides when to stop.
    /// Returns whether any eligible front was seen, even if the caller could not admit it.
    pub(crate) fn visit_readback_prefix(
        &mut self,
        through_tid: i32,
        limit: Option<TailKey>,
        max: usize,
        mut admit: impl FnMut(usize) -> io::Result<bool>,
    ) -> io::Result<bool> {
        let copies = &self.copies;
        let mut eligible = false;
        self.keys.try_visit_prefix(max, |&(far_tid, carried, id), Stored(aside)| {
            if far_tid > through_tid || limit.is_some_and(|limit| carried > limit) {
                return Ok(false);
            }
            eligible = true;
            let attached = copies.get(&id);
            let capacity = attached.map_or(0, Vec::capacity);
            let copies = attached.map_or(&[][..], Vec::as_slice);
            admit(Self::readback_bound(aside, copies, capacity))
        })?;
        Ok(eligible)
    }

    /// Complete group reservation. Per-group vector bounds are subadditive: summing them also
    /// covers a multi-group drain's shared staging arrays and flattened attached-copy vectors.
    fn readback_bound(
        aside: &Parked<Aside>,
        copies: &[Parked<Template>],
        capacity: usize,
    ) -> usize {
        let original = aside.owned_bound();
        let handle_capacity = capacity.saturating_mul(size_of::<Parked<Template>>());
        let n = copies.len();
        // Template inline slots belong to the vectors below, not to their moved heaps.
        let heaps = copies.iter().fold(original, |bytes, copy| {
            let bound = copy.owned_bound();
            if bound == usize::MAX {
                usize::MAX
            } else {
                bytes.saturating_add(bound.saturating_sub(size_of::<Template>()))
            }
        });
        let containers = decoded_vec_bytes::<Parked<Template>>(n)
            .saturating_add(handle_capacity)
            .saturating_add(decoded_vec_bytes::<Option<Template>>(n))
            .saturating_add(decoded_vec_bytes::<(Extent, usize)>(n))
            .saturating_add(decoded_vec_bytes::<Template>(n).saturating_mul(2));
        // The original's bound covers its template slots even on the memory path. Vec::extend
        // can double those slots, or reserve enough for the copies, including its small floor.
        let merge =
            decoded_vec_bytes::<Template>((original / size_of::<Template>()).saturating_add(n));
        let fixed = decoded_vec_bytes::<(Slot, Stored)>(1)
            .saturating_add(decoded_vec_bytes::<GroupId>(1))
            .saturating_add(decoded_vec_bytes::<Parked<Aside>>(1))
            .saturating_add(decoded_vec_bytes::<Option<Aside>>(1))
            .saturating_add(decoded_vec_bytes::<Aside>(1))
            .saturating_add(decoded_vec_bytes::<(Extent, usize)>(1))
            .saturating_add(decoded_vec_bytes::<usize>(1))
            .saturating_add(decoded_vec_bytes::<SetAsideGroup>(1));
        heaps
            .saturating_add(containers)
            .saturating_add(merge)
            .saturating_add(fixed)
            .saturating_add(RECORD_READ_ERROR_BYTES)
    }

    #[cfg(test)]
    pub(crate) fn front_readback_bound(
        &mut self,
        through_tid: i32,
        limit: Option<TailKey>,
    ) -> io::Result<Option<usize>> {
        let mut bound = None;
        self.visit_readback_prefix(through_tid, limit, 1, |bytes| {
            bound = Some(bytes);
            Ok(false)
        })?;
        Ok(bound)
    }

    /// Takes back up to `max` groups from the front of the store, with their copies, while their
    /// far end is on a contig at most `through_tid` and their "carried" key is at most `limit`
    /// (any, with `None`): by far contig, then that key, then id. Call it until it takes none.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read or retired ids cannot be written.
    pub(crate) fn drain(
        &mut self,
        through_tid: i32,
        limit: Option<TailKey>,
        max: usize,
    ) -> io::Result<Vec<SetAsideGroup>> {
        let popped = self.keys.pop_while(
            |&(far_tid, carried, _)| {
                far_tid <= through_tid && limit.is_none_or(|limit| carried <= limit)
            },
            max,
        )?;
        // The groups' records, and then their copies, are each taken back in one go, so that
        // those written near each other are read together.
        let (ids, asides): (Vec<GroupId>, Vec<Parked<Aside>>) =
            popped.into_iter().map(|((_, _, id), Stored(aside))| (id, aside)).unzip();
        let asides = self.records.take_all(asides)?;
        #[cfg(test)]
        let originals_owned = asides.capacity() * size_of::<Aside>()
            + asides
                .iter()
                .map(|a| template_vec_heap(a.templates.capacity(), &a.templates))
                .sum::<usize>();
        #[cfg(test)]
        {
            self.readback_peak_owned =
                self.records.take_peak_owned + ids.capacity() * size_of::<GroupId>();
        }
        let mut copy_counts = Vec::with_capacity(ids.len());
        let mut parked_copies = Vec::new();
        for id in &ids {
            let copies = self.copies.remove(id).unwrap_or_default();
            copy_counts.push(copies.len());
            parked_copies.extend(copies);
        }
        let decoded_copies = self.records.take_all(parked_copies)?;
        #[cfg(test)]
        let copy_slots = decoded_copies.capacity() * size_of::<Template>();
        let mut copies = decoded_copies.into_iter();
        #[cfg(test)]
        {
            self.readback_peak_owned = self.readback_peak_owned.max(
                originals_owned
                    + self.records.take_peak_owned
                    + ids.capacity() * size_of::<GroupId>()
                    + copy_counts.capacity() * size_of::<usize>(),
            );
        }
        let mut taken = Vec::with_capacity(ids.len());
        #[cfg(test)]
        let slots = ids.capacity() * size_of::<GroupId>()
            + asides.capacity() * size_of::<Aside>()
            + copy_counts.capacity() * size_of::<usize>()
            + copy_slots;
        let mut asides = asides.into_iter();
        for (id, n) in ids.into_iter().zip(copy_counts) {
            let Aside { key, templates, too_long_to_correct, mi_base } =
                asides.next().expect("one original per id");
            let attached: Vec<Template> = copies.by_ref().take(n).collect();
            self.copies_held -= attached.len();
            taken.push(SetAsideGroup {
                id,
                key,
                templates,
                too_long_to_correct,
                mi_base,
                copies: attached,
            });
            #[cfg(test)]
            {
                let bytes = slots
                    + assembly_heap(&taken, taken.capacity(), asides.as_slice(), copies.as_slice());
                self.readback_peak_owned = self.readback_peak_owned.max(bytes);
            }
        }
        // The far ends of the far contigs whose groups have all been taken back, and with them the
        // record of those groups.
        let next_far = self.keys.first_key()?.map(|(far_tid, _, _)| far_tid);
        loop {
            let retired = self.far_ends.discard_while(
                |&(far_tid, _, _)| next_far.is_none_or(|next| far_tid < next),
                RETIRE_CHUNK,
            )?;
            if retired == 0 {
                break;
            }
        }
        // Prefix consumption removes physical entries, not the logical scheduled prefix. Every
        // drained group before next_far has lost its far-end entry; only next_far can retain
        // retired ids. Inserts cannot add an earlier far contig (checked above), including while
        // markers wait.
        if self.taken_back.as_ref().is_some_and(|retired| Some(retired.tid) != next_far) {
            self.taken_back = None;
        }
        for group in &taken {
            if Some(group.key.ref_id2) == next_far {
                let retired = self.taken_back.get_or_insert_with(|| Retirement {
                    tid: group.key.ref_id2,
                    ids: SortedSpill::new(self.dir.clone(), self.retirement_budget),
                });
                retired.ids.insert(group.id, Retired, |_| Ok(()))?;
            }
        }
        Ok(taken)
    }
}

#[cfg(test)]
fn assembly_heap(
    taken: &[SetAsideGroup],
    capacity: usize,
    asides: &[Aside],
    copies: &[Template],
) -> usize {
    capacity * size_of::<SetAsideGroup>()
        + taken
            .iter()
            .map(|g| {
                template_vec_heap(g.templates.capacity(), &g.templates)
                    + template_vec_heap(g.copies.capacity(), &g.copies)
            })
            .sum::<usize>()
        + asides
            .iter()
            .map(|a| template_vec_heap(a.templates.capacity(), &a.templates))
            .sum::<usize>()
        + copies.iter().map(template_heap).sum::<usize>()
}

#[cfg(test)]
fn template_heap(t: &Template) -> usize {
    t.records.capacity() * size_of::<fgumi_raw_bam::RawRecord>()
        + t.records.iter().map(fgumi_raw_bam::RawRecord::capacity).sum::<usize>()
}

#[cfg(test)]
fn template_vec_heap(capacity: usize, templates: &[Template]) -> usize {
    capacity * size_of::<Template>() + templates.iter().map(template_heap).sum::<usize>()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::half_mapped::tests::{cross_pair_template, half, half_template};
    use crate::half_mapped::{Candidate, choose};
    use fgumi_umi::MoleculeId;
    use rstest::rstest;

    impl SetAside {
        pub(crate) fn use_production_read_layout(&mut self) {
            self.records.use_production_read_layout();
        }

        pub(crate) fn readback_operations(&self) -> (u64, u64) {
            (self.records.take_read_calls, self.far_ends.head_builds)
        }

        pub(crate) fn fail_copy_writes(&mut self, dir: SpillDir) {
            self.records = RecordSpill::new(dir, 0);
        }

        pub(crate) fn corrupt_copy(&mut self, id: GroupId) {
            self.records.corrupt_parked(&self.copies[&id][0]);
        }

        pub(crate) fn saturate_copy_bound(&mut self, id: GroupId) {
            self.copies.get_mut(&id).unwrap()[0].saturate_owned_bound();
        }

        pub(crate) fn fail_retirement_reads(&mut self, message: &str) {
            self.taken_back.as_mut().expect("a partial far contig").ids.fail_run_reads(message);
        }

        pub(crate) fn retirement_entries_read(&self) -> u64 {
            self.taken_back.as_ref().map_or(0, |retired| retired.ids.entries_read())
        }
    }

    fn reader() -> EndReader {
        crate::half_mapped::tests::reader_under(crate::assigner::Strategy::Adjacency)
    }

    fn store(budget: u64, dir: &SpillDir) -> SetAside {
        SetAside::new(budget, dir.clone(), reader(), 1)
    }

    /// A group of `n` pairs named `{name}{i}` from `lower` on contig 0 to `far` on contig
    /// `far_tid`, with the UMI `umi`.
    fn group(name: &str, n: usize, lower: i32, far_tid: i32, far: i32) -> FilteredPositionGroup {
        let templates = (0..n)
            .map(|i| {
                let mi = MoleculeId::Single(u64::try_from(i).unwrap());
                cross_pair_template(
                    &format!("{name}{i}"),
                    "AAAA-CCCC",
                    mi,
                    (0, lower),
                    (far_tid, far),
                )
            })
            .collect();
        FilteredPositionGroup {
            key: GroupKey::paired(0, lower, 0, far_tid, far, 1, 0, 0, 0),
            templates,
            filter_counts: fgumi_metrics::TemplateFilterCounts::new(),
            input_record_count: 0,
            too_long_to_correct: 3,
            mi_base: Some(u64::try_from(lower).unwrap()),
        }
    }

    /// Sets aside `group`, with "carried" key `carried`; returns its id.
    fn insert(store: &mut SetAside, group: FilteredPositionGroup, carried: u64) -> GroupId {
        let id = store.new_id();
        store.insert(id, group, (carried, 0, 0)).unwrap();
        id
    }

    /// The records and molecule of each template of `templates`.
    fn contents(templates: &[Template]) -> Vec<(Vec<Vec<u8>>, MoleculeId)> {
        templates
            .iter()
            .map(|t| (t.records().iter().map(|r| r.as_ref().to_vec()).collect(), t.mi))
            .collect()
    }

    /// The ids of `groups`, less the bit every set-aside id has.
    fn seqs(groups: &[SetAsideGroup]) -> Vec<u64> {
        groups.iter().map(|g| g.id & !SET_ASIDE_BIT).collect()
    }

    /// Everything left, one group at a time (as many chunks as groups).
    fn drain_all(store: &mut SetAside, through_tid: i32, limit: Option<TailKey>) -> Vec<u64> {
        let mut got = Vec::new();
        loop {
            let chunk = store.drain(through_tid, limit, 1).unwrap();
            if chunk.is_empty() {
                return got;
            }
            got.extend(seqs(&chunk));
        }
    }

    #[rstest]
    #[case::empty(0)]
    #[case::single(1)]
    #[case::many(400)]
    fn parked_group_bound_covers_nested_capacity(
        #[case] count: usize,
        #[values(0, usize::MAX)] budget: usize,
        #[values(false, true)] spare: bool,
    ) {
        let mut g = group("p", count, 100, 1, 5000);
        if spare {
            g.templates.reserve(1000);
            for template in &mut g.templates {
                template.records.reserve(16);
                for record in &mut template.records {
                    record.as_mut_vec().reserve(1024);
                }
            }
        }
        let aside = Aside {
            key: g.key,
            templates: g.templates,
            too_long_to_correct: g.too_long_to_correct,
            mi_base: g.mi_base,
        };
        let expected = contents(&aside.templates);
        let mut records = RecordSpill::new(SpillDir::new(Vec::new()), budget);
        let mut parked = records.park(aside).unwrap();
        let bound = parked.owned_bound();
        if parked.is_on_disk() {
            let mut encoded = Vec::new();
            Stored(parked).encode(&mut encoded);
            let decoded = Stored::decode(&mut encoded.as_slice()).unwrap();
            parked = decoded.0;
            assert_eq!(parked.owned_bound(), bound);
        }
        let decoded = records.take(parked).unwrap();
        let actual = size_of::<Aside>()
            + decoded.templates.capacity() * size_of::<Template>()
            + decoded
                .templates
                .iter()
                .map(|t| {
                    t.records.capacity() * size_of::<fgumi_raw_bam::RawRecord>()
                        + t.records.iter().map(fgumi_raw_bam::RawRecord::capacity).sum::<usize>()
                })
                .sum::<usize>();
        assert_eq!(contents(&decoded.templates), expected);
        assert!(bound >= actual, "bound={bound} actual={actual}");
    }

    #[rstest]
    #[case::no_copies(0)]
    #[case::one_copy(1)]
    #[case::many_copies(17)]
    fn parked_bounds_include_originals_and_attached_copies(
        #[case] count: usize,
        #[values(0, u64::MAX)] budget: u64,
    ) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        let mut g = group("original", 3, 100, 1, 5000);
        for template in &mut g.templates {
            for record in &mut template.records {
                let bytes = record.as_mut_vec();
                bytes.extend_from_slice(b"ZZZ");
                bytes.extend_from_slice(&vec![b'A'; 32_000]);
                bytes.push(0);
                bytes.reserve(1000);
            }
        }
        let expected_originals = contents(&g.templates);
        let id = insert(&mut store, g, 0);
        let mut expected_copies = Vec::new();
        for i in 0..count {
            let mut copy = half_template(&format!("copy{i}"), Some("AAAA-CCCC"), 100, false, false);
            copy.mi = MoleculeId::Single(u64::try_from(i).unwrap());
            expected_copies.extend(contents(std::slice::from_ref(&copy)));
            store.attach(id, copy).unwrap();
        }
        let mut bound = 0usize;
        store
            .keys
            .visit_range(&(1, (0, 0, 0), id), &(1, (0, 0, 0), id), |_, stored| {
                bound = stored.0.owned_bound();
            })
            .unwrap();
        bound += store
            .copies
            .get(&id)
            .map_or(0, |copies| copies.iter().map(Parked::owned_bound).sum::<usize>());
        let mut taken = store.drain(1, None, 1).unwrap();
        assert_eq!(taken.len(), 1);
        let taken = taken.pop().unwrap();
        let actual = size_of::<Aside>()
            + taken.templates.capacity() * size_of::<Template>()
            + taken
                .templates
                .iter()
                .chain(&taken.copies)
                .map(|t| {
                    t.records.capacity() * size_of::<fgumi_raw_bam::RawRecord>()
                        + t.records.iter().map(fgumi_raw_bam::RawRecord::capacity).sum::<usize>()
                })
                .sum::<usize>()
            + taken.copies.len() * size_of::<Template>();
        assert!(bound >= actual, "bound={bound} actual={actual}");
        assert_eq!(contents(&taken.templates), expected_originals);
        assert_eq!(contents(&taken.copies), expected_copies);
        assert_eq!(taken.key, GroupKey::paired(0, 100, 0, 1, 5000, 1, 0, 0, 0));
        assert_eq!(taken.too_long_to_correct, 3);
        assert_eq!(taken.mi_base, Some(100));
        assert!(store.is_empty());
    }

    #[rstest]
    #[case::largest_encoding(usize::MAX)]
    #[case::large_encoding(usize::MAX / 2)]
    fn parked_group_bound_saturates(#[case] encoded: usize) {
        assert_eq!(Aside::decoded_bound(encoded), usize::MAX);
    }

    /// The groups come back by far contig, then by "carried" key (the order they are written in on
    /// that contig), not by far position or the order they were set aside in; a drain stops at the
    /// far contig and at the natural key given. The same whether the store keeps everything in
    /// memory or spills it all.
    #[rstest]
    fn drained_groups_come_in_their_far_contig_order(#[values(u64::MAX, 0)] budget: u64) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        assert_eq!(store.next_far_tid().unwrap(), None);
        insert(&mut store, group("a", 1, 100, 2, 900), 5);
        insert(&mut store, group("b", 1, 300, 2, 800), 9);
        insert(&mut store, group("c", 1, 500, 2, 1_000), 1);
        insert(&mut store, group("d", 1, 700, 3, 100), 0);
        insert(&mut store, group("e", 1, 900, 1, 5_000), 7);
        assert_eq!(store.next_far_tid().unwrap(), Some(1));
        assert_eq!(drain_all(&mut store, 2, Some((7, 0, 0))), [4, 2, 0]);
        assert_eq!(drain_all(&mut store, 2, None), [1]);
        assert!(!store.is_empty());
        assert_eq!(drain_all(&mut store, 3, None), [3]);
        assert!(store.is_empty());
    }

    #[rstest]
    #[case::same_prefix(1, Some((10, 0, 0)), false, Some(1))]
    #[case::later_key(1, Some((20, 0, 0)), true, Some(3))]
    #[case::whole_contig(1, None, true, Some(3))]
    #[case::skipped_contig(2, None, true, Some(3))]
    #[case::all_contigs(3, None, true, None)]
    fn scheduled_groups_stay_drainable_but_are_not_scheduled_twice(
        #[case] through: i32,
        #[case] limit: Option<TailKey>,
        #[case] scheduled: bool,
        #[case] next_far: Option<i32>,
        #[values(u64::MAX, 0)] budget: u64,
        #[values(false, true)] drain_first: bool,
    ) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        insert(&mut store, group("a", 1, 100, 1, 900), 10);
        insert(&mut store, group("b", 1, 300, 1, 800), 20);
        insert(&mut store, group("c", 1, 500, 3, 1_000), 30);
        assert!(store.schedule_through(1, Some((10, 0, 0))).unwrap());
        let mut drained = Vec::new();
        if drain_first {
            drained.extend(drain_all(&mut store, 1, Some((10, 0, 0))));
        }
        assert_eq!(store.schedule_through(through, limit).unwrap(), scheduled);
        assert_eq!(store.next_far_tid().unwrap(), next_far);
        drained.extend(drain_all(&mut store, i32::MAX, None));
        assert_eq!(drained, [0, 1, 2]);
    }

    /// Past a 1 KiB budget the groups spill to disk (each counted once as set aside on disk), and
    /// come back exactly as they were set aside: their key, templates, molecules and count of UMIs
    /// too long to correct.
    #[test]
    fn spills_past_budget_and_returns_identical_groups() {
        let dir = SpillDir::new(Vec::new());
        let mut store = store(1024, &dir);
        let mut expected = Vec::new();
        for i in 0..20 {
            let g = group(&format!("g{i}."), 4, 100 + 10 * i, 1, 5_000 + i);
            expected.push((g.key, contents(&g.templates)));
            insert(&mut store, g, u64::try_from(i).unwrap());
        }
        let spilled = dir.counts();
        assert!(spilled.records > 0 && spilled.runs > 0, "{spilled:?}");
        assert!(spilled.set_aside > 0 && spilled.set_aside <= 20, "{spilled:?}");
        let mut got = Vec::new();
        loop {
            let chunk = store.drain(1, None, 3).unwrap();
            if chunk.is_empty() {
                break;
            }
            for g in chunk {
                assert_eq!(g.too_long_to_correct, 3);
                assert_eq!(g.mi_base, Some(u64::try_from(g.key.pos1).unwrap()));
                got.push((g.key, contents(&g.templates)));
            }
        }
        assert_eq!(got, expected);
        assert!(store.is_empty());
    }

    /// A copy attached to a group whose records are on disk comes back with it, unchanged.
    #[test]
    fn attach_after_spill_keeps_the_copy() {
        let dir = SpillDir::new(Vec::new());
        let mut store = store(0, &dir);
        let id = insert(&mut store, group("p", 2, 100, 1, 5_000), 0);
        assert_eq!(dir.counts().set_aside, 1, "the group is on disk");
        let mut copy = half_template("h", Some("AAAA-CCCC"), 99, false, false);
        copy.mi = MoleculeId::Single(1);
        let expected = contents(std::slice::from_ref(&copy));
        store.attach(id, copy).unwrap();
        assert_eq!(store.peak_copies(), 1);
        let taken = store.drain(1, None, usize::MAX).unwrap();
        assert_eq!(taken.iter().map(|g| g.id).collect::<Vec<_>>(), [id]);
        assert_eq!(contents(&taken[0].copies), expected);
        assert_eq!(store.peak_copies(), 1);
    }

    /// After a drain that takes back only some groups of a far contig, the far ends of those
    /// taken back are no longer found (in every build), and the record of them goes once the
    /// contig's last group is taken back and its far ends with it.
    #[rstest]
    fn far_ends_of_groups_taken_back_are_skipped(#[values(u64::MAX, 0)] budget: u64) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        let a = insert(&mut store, group("a", 1, 100, 2, 900), 0);
        let b = insert(&mut store, group("b", 1, 200, 2, 800), 1);
        let on_2 = |store: &mut SetAside| {
            let mut ids = Vec::new();
            store
                .far_ends_on(2, i32::MIN, i32::MAX, |id, _, _| {
                    ids.push(id);
                    Ok(())
                })
                .unwrap();
            ids.sort_unstable();
            ids
        };
        assert_eq!(on_2(&mut store), vec![a, b]);
        assert_eq!(seqs(&store.drain(2, Some((0, 0, 0)), usize::MAX).unwrap()), [0]);
        assert!(store.was_taken_back(a).unwrap());
        assert_eq!(on_2(&mut store), vec![b]);
        assert_eq!(seqs(&store.drain(2, None, usize::MAX).unwrap()), [1]);
        assert!(!store.was_taken_back(a).unwrap() && !store.was_taken_back(b).unwrap());
        assert_eq!(on_2(&mut store), Vec::<GroupId>::new());
    }

    #[rstest]
    #[case::zero(0, [0, 0, 0, 0])]
    #[case::rounding(15, [0, 1, 0, 14])]
    #[case::odd(101, [6, 12, 6, 77])]
    #[case::mebibyte(1 << 20, [65_536, 131_072, 65_536, 786_432])]
    #[case::largest(
        u64::MAX,
        [
            usize::MAX / 16,
            usize::MAX / 8,
            usize::MAX / 16,
            usize::MAX - 2 * (usize::MAX / 16) - usize::MAX / 8,
        ],
    )]
    fn set_aside_shares_cover_the_budget(#[case] budget: u64, #[case] want: [usize; 4]) {
        let store = store(budget, &SpillDir::new(Vec::new()));
        let got = [
            store.keys.memory_budget(),
            store.far_ends.memory_budget(),
            store.retirement_budget,
            store.records.memory_budget(),
        ];
        assert_eq!(got, want);
        assert_eq!(got.iter().sum::<usize>(), usize::try_from(budget).unwrap());
    }

    #[rstest]
    #[case::zero(0)]
    #[case::mebibyte(1 << 20)]
    fn retirement_capacity_has_a_fixed_production_allowance(#[case] budget: usize) {
        let bound = SortedSpill::<GroupId, Retired>::candidate_capacity_bound(
            budget / 16,
            1 << 20,
            1 << 20,
        );
        assert!(bound < (32 << 20) + budget / 16);
    }

    #[rstest]
    #[case::memory(u64::MAX)]
    #[case::disk(0)]
    fn far_end_visitors_stop_at_the_first_error_and_can_be_retried(#[case] budget: u64) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        let a = insert(&mut store, group("a", 1, 100, 2, 900), 0);
        let b = insert(&mut store, group("b", 1, 200, 2, 910), 1);
        let mut visited = Vec::new();
        let error = store
            .far_ends_on(2, 900, 910, |id, _, _| {
                visited.push(id);
                Err(io::Error::new(io::ErrorKind::PermissionDenied, "candidate visitor failed"))
            })
            .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::PermissionDenied);
        assert_eq!(error.to_string(), "candidate visitor failed");
        assert_eq!(visited.len(), 1);
        let mut retried = Vec::new();
        store
            .far_ends_on(2, 900, 910, |id, _, _| {
                retried.push(id);
                Ok(())
            })
            .unwrap();
        retried.sort_unstable();
        assert_eq!(retried, [a, b]);
    }

    #[rstest]
    #[case::membership(0)]
    #[case::candidates(1)]
    #[case::attachment(2)]
    fn retirement_read_failures_are_returned(
        #[case] operation: u8,
        #[values(false, true)] corrupt: bool,
    ) {
        let mut store = store(0, &SpillDir::new(Vec::new()));
        let retired = insert(&mut store, group("retired", 1, 100, 2, 900), 0);
        insert(&mut store, group("live", 1, 100, 2, 900), 1);
        assert_eq!(seqs(&store.drain(2, None, 1).unwrap()), [0]);
        let ids = &mut store.taken_back.as_mut().unwrap().ids;
        if corrupt {
            ids.corrupt_run_data();
        } else {
            ids.fail_run_reads("retired-id read failed");
        }
        let mut offered = Vec::new();
        let result = match operation {
            0 => store.was_taken_back(retired).map(|_| ()),
            1 => store.far_ends_on(2, 900, 900, |id, _, _| {
                offered.push(id);
                Ok(())
            }),
            2 => store.attach(retired, half_template("copy", Some("AAAA-CCCC"), 99, false, false)),
            _ => unreachable!(),
        };
        let error = result.expect_err("retirement lookup must fail");
        assert!(!offered.contains(&retired));
        assert!(store.copies.is_empty());
        if corrupt {
            assert_eq!(error.kind(), io::ErrorKind::InvalidData);
            assert_eq!(error.to_string(), "a half-mapped join spill file is damaged");
        } else {
            assert_eq!(error.kind(), io::ErrorKind::Other);
            assert_eq!(error.to_string(), "retired-id read failed");
        }
    }

    #[rstest]
    #[case::retired_attachment(false)]
    #[case::earlier_contig_insertion(true)]
    fn a_partially_drained_contig_rejects_invalid_updates(#[case] insert_earlier: bool) {
        let mut store = store(0, &SpillDir::new(Vec::new()));
        let retired = insert(&mut store, group("retired", 1, 100, 2, 900), 0);
        let live = insert(&mut store, group("live", 1, 100, 2, 900), 1);
        store.drain(2, None, 1).unwrap();
        let error = if insert_earlier {
            let id = store.new_id();
            store.insert(id, group("earlier", 1, 100, 1, 900), (0, 0, 0)).unwrap_err()
        } else {
            store
                .attach(retired, half_template("copy", Some("AAAA-CCCC"), 99, false, false))
                .unwrap_err()
        };
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
        assert!(store.copies.is_empty());
        assert!(store.was_taken_back(retired).unwrap());
        let mut candidates = Vec::new();
        store
            .far_ends_on(2, 900, 900, |id, _, _| {
                candidates.push(id);
                Ok(())
            })
            .unwrap();
        assert_eq!(candidates, [live]);
    }

    #[test]
    fn retirement_entry_overflow_is_returned_by_drain() {
        let mut store = store(0, &SpillDir::new(Vec::new()));
        for i in 0..3 {
            insert(&mut store, group("p", 1, 100, 2, 900), i);
        }
        store.drain(2, None, 1).unwrap();
        store.taken_back.as_mut().unwrap().ids.exhaust_entry_count();
        let error = store.drain(2, None, 1).err().expect("entry count overflow");
        assert_eq!(error.kind(), io::ErrorKind::Other);
        assert!(error.to_string().contains("64-bit entry or byte limit"));
    }

    #[test]
    fn retirement_append_failure_is_returned_by_drain() {
        let mut store = store(u64::MAX, &SpillDir::new(Vec::new()));
        for i in 0..2 {
            insert(&mut store, group("p", 1, 100, 2, 900), i);
        }
        // Only the newly created retired-id store uses this directory; payload and key stores
        // remain resident, so the failure cannot come from reading or writing those stores.
        let file = tempfile::NamedTempFile::new().unwrap();
        store.dir = SpillDir::new(vec![file.path().to_path_buf()]);
        store.retirement_budget = 0;
        let error = store.drain(2, None, 1).err().expect("retired-id append fails");
        assert_eq!(error.kind(), io::ErrorKind::Other);
        assert!(error.to_string().contains("temporary directories"), "{error}");
    }

    /// Completing a far contig discards its retired-id files without decoding their history.
    #[rstest]
    #[case::cross_to_partial(2, vec![1, 2], true)]
    #[case::flush_all(3, vec![1, 2, 3], false)]
    fn completed_retirement_is_dropped_without_reads(
        #[case] max: usize,
        #[case] want: Vec<u64>,
        #[case] partial: bool,
    ) {
        let mut store = store(0, &SpillDir::new(Vec::new()));
        let a = insert(&mut store, group("a", 1, 100, 2, 900), 0);
        insert(&mut store, group("b", 1, 100, 2, 900), 1);
        let c = insert(&mut store, group("c", 1, 100, 4, 900), 0);
        let d = insert(&mut store, group("d", 1, 100, 4, 900), 1);
        store.drain(2, None, 1).unwrap();
        store.taken_back.as_mut().unwrap().ids.fail_run_reads("discarded retirement is unreadable");
        assert_eq!(seqs(&store.drain(4, None, max).unwrap()), want);
        assert!(!store.was_taken_back(a).unwrap());
        assert_eq!(store.was_taken_back(c).unwrap(), partial);
        assert!(!store.was_taken_back(d).unwrap());
        assert_eq!(store.taken_back.is_some(), partial);
        drain_all(&mut store, i32::MAX, None);
        assert!(!store.was_taken_back(c).unwrap());
    }

    /// Scheduling is not retirement, and a drain crossing contigs forgets completed contigs only.
    #[rstest]
    fn retirement_follows_physical_drains(#[values(0, u64::MAX)] budget: u64) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        let a = insert(&mut store, group("a", 1, 100, 2, 900), 30);
        let b = insert(&mut store, group("b", 1, 100, 2, 900), 10);
        let c = insert(&mut store, group("c", 1, 100, 4, 900), 20);
        let d = insert(&mut store, group("d", 1, 100, 4, 900), 10);
        assert!(store.schedule_through(2, None).unwrap());
        assert!(store.schedule_through(4, None).unwrap());
        assert!(store.drain(4, None, 0).unwrap().is_empty());
        for id in [a, b, c, d] {
            assert!(!store.was_taken_back(id).unwrap());
        }
        let mut live = Vec::new();
        store
            .far_ends_on(2, 900, 900, |id, _, _| {
                live.push(id);
                Ok(())
            })
            .unwrap();
        live.sort_unstable();
        assert_eq!(live, [a, b]);
        assert_eq!(seqs(&store.drain(4, None, 3).unwrap()), [1, 0, 3]);
        assert!(!store.was_taken_back(a).unwrap());
        assert!(!store.was_taken_back(b).unwrap());
        assert!(!store.was_taken_back(c).unwrap());
        assert!(store.was_taken_back(d).unwrap());
        let e = insert(&mut store, group("e", 1, 100, 5, 900), 0);
        let copy = half_template("copy", Some("AAAA-CCCC"), 99, false, false);
        let want_copy = contents(std::slice::from_ref(&copy));
        store.attach(c, copy).unwrap();
        let last = store.drain(4, None, 1).unwrap();
        assert_eq!(seqs(&last), [2]);
        assert_eq!(contents(&last[0].copies), want_copy);
        for id in [a, b, c, d, e] {
            assert!(!store.was_taken_back(id).unwrap());
        }
        assert_eq!(drain_all(&mut store, i32::MAX, None), [4]);
        assert!(store.is_empty());
    }

    /// An insertion with an earlier carried key on the same partially drained far contig is live.
    #[rstest]
    fn retirement_uses_identity_not_carried_or_creation_order(#[values(0, u64::MAX)] budget: u64) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        let a = insert(&mut store, group("a", 1, 100, 2, 900), 30);
        let b = insert(&mut store, group("b", 1, 100, 2, 900), 10);
        assert_eq!(seqs(&store.drain(2, None, 1).unwrap()), [1]);
        let c = insert(&mut store, group("c", 1, 100, 2, 900), 0);
        let mut live = Vec::new();
        store
            .far_ends_on(2, 900, 900, |id, _, _| {
                live.push(id);
                Ok(())
            })
            .unwrap();
        live.sort_unstable();
        assert_eq!(live, [a, c]);
        assert!(store.was_taken_back(b).unwrap());
        assert!(!store.was_taken_back(a).unwrap());
        assert!(!store.was_taken_back(c).unwrap());
        assert_eq!(drain_all(&mut store, 2, None), [2, 0]);
        assert!(!store.was_taken_back(b).unwrap());
    }

    /// Retiring a long prefix on one far contig must not retain one resident id per group.
    #[rstest]
    #[case::n_32(32)]
    #[case::n_256(256)]
    fn retirement_metadata_stays_bounded(#[case] n: i32, #[values(0, 1024)] budget: u64) {
        const RUN_FLOOR: usize = 256;
        let dir = SpillDir::new(Vec::new());
        let mut store = store(budget, &dir);
        store.keys.set_run_floor(RUN_FLOOR);
        store.far_ends.set_run_floor(RUN_FLOOR);
        let mut expected = std::collections::BTreeMap::new();
        let mut ids = Vec::new();
        for i in 0..n {
            let g = group(&format!("p{i}."), 1, 100 + i, 2, 900);
            let want = (g.key, contents(&g.templates), g.too_long_to_correct, g.mi_base);
            let id = insert(&mut store, g, u64::try_from(n - i).unwrap());
            expected.insert(id, want);
            ids.push(id);
        }
        let live_group = group("live", 1, 100, 2, 900);
        let want_live = (
            live_group.key,
            contents(&live_group.templates),
            live_group.too_long_to_correct,
            live_group.mi_base,
        );
        let live = insert(&mut store, live_group, u64::MAX);
        let mut emitted = Vec::new();
        let mut membership_reads = 0;
        let mut peak = 0;
        loop {
            let chunk = store.drain(2, Some((u64::MAX - 1, 0, 0)), 17).unwrap();
            if chunk.is_empty() {
                break;
            }
            let before = store.taken_back.as_ref().unwrap().ids.entries_read();
            for g in chunk {
                assert_eq!(
                    (g.key, contents(&g.templates), g.too_long_to_correct, g.mi_base),
                    expected.remove(&g.id).unwrap()
                );
                assert!(g.copies.is_empty());
                assert!(store.was_taken_back(g.id).unwrap());
                emitted.push(g.id);
            }
            let retired = &mut store.taken_back.as_mut().unwrap().ids;
            membership_reads += retired.entries_read() - before;
            retired.set_run_floor(RUN_FLOOR);
            retired.observe_lookup_memory();
            peak = peak.max(retired.peak_tree_bytes());
        }
        assert!(
            peak <= RUN_FLOOR + 3 * sorted_node_bound::<GroupId, Retired>(),
            "resident retirement metadata grows with input: {peak}"
        );
        ids.reverse();
        assert_eq!(emitted, ids);
        assert!(expected.is_empty());
        assert!(store.copies.is_empty());
        assert_eq!(store.peak_copies(), 0);
        assert!(store.schedule_through(2, None).unwrap());
        let mut candidates = Vec::new();
        let before = store.taken_back.as_ref().unwrap().ids.entries_read();
        store
            .far_ends_on(2, 900, 900, |id, _, _| {
                candidates.push(id);
                Ok(())
            })
            .unwrap();
        assert_eq!(candidates, [live]);
        let retired = &mut store.taken_back.as_mut().unwrap().ids;
        retired.observe_lookup_memory();
        let reads = retired.entries_read() - before;
        assert!(retired.merge_width() >= 8);
        // Reads scale with n, since every retired id is looked up once per far end and once as its
        // group is drained, but the cost per id is flat across the sizes. Observed: 2.0 reads
        // per far-end lookup (bound 4) and 4.3 to 5.2 per drained group (bound 8). Re-reading the
        // whole retired history for each lookup (probes) reads 1,228 and 74,364 in total for the
        // lookups at 32 and 256 ids, and 934 and 36,040 in total for membership; all fail the
        // bounds.
        assert!(reads <= u64::try_from(n + 1).unwrap() * 4, "lookup reads per id: {reads}");
        assert!(
            membership_reads <= u64::try_from(n).unwrap() * 8,
            "membership reads per id: {membership_reads}"
        );
        assert!(!store.was_taken_back(live).unwrap());
        let last = store.drain(i32::MAX, None, 1).unwrap();
        assert_eq!(last.iter().map(|g| g.id).collect::<Vec<_>>(), [live]);
        let g = &last[0];
        assert_eq!((g.key, contents(&g.templates), g.too_long_to_correct, g.mi_base), want_live);
        assert!(g.copies.is_empty());
        assert!(store.taken_back.is_none());
        assert!(emitted.iter().all(|&id| !store.was_taken_back(id).unwrap()));
        assert!(!store.was_taken_back(live).unwrap());
        assert!(store.is_empty());
    }

    /// The far ends of the groups kept are found by far contig and position, and match a copy at
    /// that end as the group's own ends do; those of a far contig whose groups were all taken back
    /// are gone.
    #[rstest]
    fn far_ends_are_found_by_far_position(#[values(u64::MAX, 0)] budget: u64) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        let a = insert(&mut store, group("a", 1, 100, 2, 900), 0);
        let b = insert(&mut store, group("b", 1, 100, 3, 800), 1);
        let c = insert(&mut store, group("c", 1, 200, 2, 700), 2);
        let on = |store: &mut SetAside, tid, lo, hi| {
            let mut ids = Vec::new();
            store
                .far_ends_on(tid, lo, hi, |id, _, _| {
                    ids.push(id);
                    Ok(())
                })
                .unwrap();
            ids.sort_unstable();
            ids
        };
        assert_eq!(on(&mut store, 2, i32::MIN, i32::MAX), vec![a, c]);
        assert_eq!(on(&mut store, 2, 700, 899), vec![c]);
        assert_eq!(on(&mut store, 3, 800, 800), vec![b]);
        // A copy whose R2 end is the far end of `a` (R2 reverse, 5' end at 900 on contig 2).
        let copy = half(2, 900, true, "AAAA-CCCC", true);
        let mut molecules = Vec::new();
        store
            .far_ends_on(2, 900, 900, |_, key, ends| {
                let found: Vec<Candidate> = ends.candidates(key, &copy);
                molecules.push(choose(&found));
                Ok(())
            })
            .unwrap();
        assert_eq!(molecules, vec![Some(MoleculeId::Single(0))]);
        assert_eq!(drain_all(&mut store, 2, None).len(), 2);
        assert_eq!(on(&mut store, 2, i32::MIN, i32::MAX), Vec::<GroupId>::new());
        assert_eq!(on(&mut store, 3, i32::MIN, i32::MAX), vec![b]);
    }
}

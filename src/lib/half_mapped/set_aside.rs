//! Pairs across contigs kept aside from the stream until their copies have been matched.
//!
//! On stamped input (`fgumi zipper`, then `fgumi sort`), the pairs across contigs whose lower end
//! is on a contig come at its head, after its half-mapped templates and before its pairs on one
//! contig. A half-mapped copy may share either end of such a pair: its lower end, on that contig,
//! or its far end, on a later one. So `fgumi group`'s join does not write such a group where it
//! comes: it offers its lower end to the copies held there, keeps the group here, attaches the
//! copies that join it ([`SetAside::attach`]), offers its far end to the copies held on its far
//! contig ([`SetAside::pass_far_ends`]), attaches those that join it there too, and takes it back
//! once the stream has passed that contig's pairs, in the order it is written there
//! ([`SetAside::drain`]): by the key it sorts at with the "carried" form of `tc`, which places it
//! after the far contig's pairs on one contig (and its pairs across contigs without a form) and
//! before its tail.
//!
//! The groups' keys, the places of their far ends and a handle for each copy attached are kept in
//! memory, whatever the budget; the groups' records, their attached copies and the UMIs of their
//! far ends ([`EndEntries`]) are parked in a [`RecordSpill`], which writes them to disk past its
//! budget. So memory decides only where a group is kept, never what is written. A far end's UMIs
//! are read back only if a held template is at that end, and go once the stream has passed it.

use std::collections::BTreeMap;
use std::io;
use std::ops::Bound;

use ahash::AHashMap;
use fgumi_bam_io::GroupKey;

use super::output::TailKey;
use super::spill::{
    Codec, DecodedSize, Extent, Parked, RECORD_READ_ERROR_BYTES, RecordSpill, SpillDir, Weighed,
    decoded_template_heap_bound, decoded_vec_bytes,
};
use super::{EndEntries, EndReader};
use crate::pipeline::steps::group::processor::FilteredPositionGroup;
use crate::template::Template;

/// The id of a group set aside, from [`SetAside::new_id`]: unique, and never the ordinal of a
/// group that is not set aside (its top bit is set).
pub(crate) type GroupId = u64;

/// The bit every [`GroupId`] has set.
const SET_ASIDE_BIT: u64 = 1 << 63;

/// Whether `id` is the id of a group set aside rather than the ordinal of another group.
pub(crate) fn is_set_aside_id(id: u64) -> bool {
    id & SET_ASIDE_BIT != 0
}

/// Where a group sorts in the store, which is the order it is taken back in: the contig of its far
/// end, its template-coordinate key with the "carried" form of `tc` (as it is written on its far
/// contig, so it compares with the keys of that contig's records), then its id.
type Slot = (i32, TailKey, GroupId);

/// Where a group's far end sorts among the far ends kept: contig, position, then id.
type FarSlot = (i32, i32, GroupId);

/// Where the far end of the group `id`, keyed `key`, sorts.
fn far_slot(key: &GroupKey, id: GroupId) -> FarSlot {
    (key.ref_id2, key.pos2, id)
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

/// The far end of a group kept aside: its key, and the UMIs of its pairs at that end, parked.
struct FarEnd {
    key: GroupKey,
    ends: Parked<EndEntries>,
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
    keys: BTreeMap<Slot, Parked<Aside>>,
    /// Inclusive end of the prefix already assigned to output markers. Its records remain in
    /// `keys` until drained, but cannot be scheduled again or end a later contig's pairs.
    scheduled_through: Option<Slot>,
    /// The far ends the stream has not passed yet.
    far_ends: BTreeMap<FarSlot, FarEnd>,
    records: RecordSpill,
    /// The copies attached to each group that has any.
    copies: AHashMap<GroupId, Vec<Parked<Template>>>,
    /// The copies in `copies`, and the most there were at once.
    copies_held: usize,
    peak_copies: usize,
    next_id: u64,
    reader: EndReader,
    dir: SpillDir,
    #[cfg(test)]
    pub(crate) readback_peak_owned: usize,
}

impl SetAside {
    /// A store that keeps at most `budget` bytes of records in memory (see the module docs), spills
    /// under `dir` past it, and reads the groups' far ends as `reader` reads them.
    pub(crate) fn new(budget: usize, dir: SpillDir, reader: EndReader) -> Self {
        Self {
            keys: BTreeMap::new(),
            scheduled_through: None,
            far_ends: BTreeMap::new(),
            records: RecordSpill::new(dir.clone(), budget),
            copies: AHashMap::new(),
            copies_held: 0,
            peak_copies: 0,
            next_id: 0,
            reader,
            dir,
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

    /// Whether no group is kept, nor a copy attached to one.
    pub(crate) fn is_empty(&self) -> bool {
        self.keys.is_empty() && self.copies.is_empty()
    }

    /// Reserves the next prefix for an output marker, returning whether it contains any new
    /// groups. `limit` must sort on `through_tid` or a later contig; every earlier contig is
    /// included. Future inserts must have far contigs beyond `through_tid`. The records stay
    /// available to [`SetAside::drain`] until the marker is consumed.
    pub(crate) fn schedule_through(&mut self, through_tid: i32, limit: Option<TailKey>) -> bool {
        let Some((far_tid, carried, _)) = self.first_unscheduled() else { return false };
        if far_tid > through_tid || limit.is_some_and(|limit| carried > limit) {
            return false;
        }
        self.scheduled_through =
            Some((through_tid, limit.unwrap_or((u64::MAX, u64::MAX, u64::MAX)), GroupId::MAX));
        true
    }

    /// The first group not yet assigned to an output marker, whether or not those before it have
    /// been taken back.
    fn first_unscheduled(&self) -> Option<Slot> {
        let after = self.scheduled_through.map_or(Bound::Unbounded, Bound::Excluded);
        self.keys.range((after, Bound::Unbounded)).next().map(|(&slot, _)| slot)
    }

    /// The contig of the far end of the first group not yet scheduled for output, if any.
    pub(crate) fn next_far_tid(&self) -> Option<i32> {
        self.first_unscheduled().map(|(far_tid, _, _)| far_tid)
    }

    /// The most copies attached to groups not yet taken back at once.
    pub(crate) fn peak_copies(&self) -> usize {
        self.peak_copies
    }

    /// Sets aside `group`, a group of pairs across contigs, with id `id` (from
    /// [`SetAside::new_id`]) and `carried`, its template-coordinate key with the "carried" form of
    /// `tc`. Its filter counts and input record count are not kept: the caller writes them where
    /// the group came.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written.
    pub(crate) fn insert(
        &mut self,
        id: GroupId,
        group: FilteredPositionGroup,
        carried: TailKey,
    ) -> io::Result<()> {
        debug_assert!(is_set_aside_id(id), "a set-aside group's id comes from new_id");
        let FilteredPositionGroup { key, templates, too_long_to_correct, mi_base, .. } = group;
        let ends = EndEntries::read(&templates, &key, self.reader, true);
        let ends = self.records.park(ends)?;
        self.far_ends.insert(far_slot(&key, id), FarEnd { key, ends });
        let aside = self.records.park(Aside { key, templates, too_long_to_correct, mi_base })?;
        if aside.is_on_disk() {
            self.dir.count_set_aside();
        }
        self.keys.insert((key.ref_id2, carried, id), aside);
        Ok(())
    }

    /// Takes the far ends on contig `tid` at positions up to `through`, each once, and calls
    /// `offer` with the id, key and far-end UMIs of each group whose key `wanted` accepts. Those of
    /// the others are dropped without being read back.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn pass_far_ends(
        &mut self,
        tid: i32,
        through: i32,
        wanted: impl Fn(&GroupKey) -> bool,
        mut offer: impl FnMut(GroupId, &GroupKey, &EndEntries),
    ) -> io::Result<()> {
        let (first, last) = ((tid, i32::MIN, GroupId::MIN), (tid, through, GroupId::MAX));
        while let Some((&slot, _)) = self.far_ends.range(first..=last).next() {
            let FarEnd { key, ends } = self.far_ends.remove(&slot).expect("found above");
            let (_, _, id) = slot;
            if wanted(&key) {
                for ends in self.records.take_all(vec![ends])? {
                    offer(id, &key, &ends);
                }
            } else {
                self.records.discard(&ends)?;
            }
        }
        Ok(())
    }

    /// Attaches `copy`, with the molecule it takes in the group, to the group `id`, which must be
    /// kept.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written.
    pub(crate) fn attach(&mut self, id: GroupId, copy: Template) -> io::Result<()> {
        debug_assert!(is_set_aside_id(id), "group {id} is set aside");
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
        for (&(far_tid, carried, id), aside) in self.keys.iter().take(max) {
            if far_tid > through_tid || limit.is_some_and(|limit| carried > limit) {
                break;
            }
            eligible = true;
            let attached = copies.get(&id);
            let capacity = attached.map_or(0, Vec::capacity);
            let copies = attached.map_or(&[][..], Vec::as_slice);
            if !admit(Self::readback_bound(aside, copies, capacity))? {
                break;
            }
        }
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
        let fixed = decoded_vec_bytes::<(Slot, Parked<Aside>)>(1)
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
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn drain(
        &mut self,
        through_tid: i32,
        limit: Option<TailKey>,
        max: usize,
    ) -> io::Result<Vec<SetAsideGroup>> {
        let (mut ids, mut asides) = (Vec::new(), Vec::new());
        while ids.len() < max
            && let Some(first) = self.keys.first_entry()
            && let &(far_tid, carried, id) = first.key()
            && far_tid <= through_tid
            && limit.is_none_or(|limit| carried <= limit)
        {
            ids.push(id);
            asides.push(first.remove());
        }
        // The groups' records, and then their copies, are each taken back in one go, so that
        // those written near each other are read together.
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
        // The stream passed their far ends, unless their far contig had no records.
        for group in &taken {
            if let Some(far) = self.far_ends.remove(&far_slot(&group.key, group.id)) {
                self.records.discard(&far.ends)?;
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
    use crate::half_mapped::tests::{cross_pair_template, half_template};
    use fgumi_umi::MoleculeId;
    use rstest::rstest;

    impl SetAside {
        pub(crate) fn use_production_read_layout(&mut self) {
            self.records.use_production_read_layout();
        }

        /// The ids of the groups kept, in order.
        pub(crate) fn kept(&self) -> Vec<GroupId> {
            let mut ids: Vec<GroupId> = self.keys.keys().map(|slot| slot.2).collect();
            ids.sort_unstable();
            ids
        }

        pub(crate) fn readback_calls(&self) -> u64 {
            self.records.take_read_calls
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
    }

    fn reader() -> EndReader {
        crate::half_mapped::tests::reader_under(crate::assigner::Strategy::Adjacency)
    }

    fn store(budget: usize, dir: &SpillDir) -> SetAside {
        SetAside::new(budget, dir.clone(), reader())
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
            mixed_order: true,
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
        let parked = records.park(aside).unwrap();
        let bound = parked.owned_bound();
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
        #[values(0, usize::MAX)] budget: usize,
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
        let mut bound = store.keys[&(1, (0, 0, 0), id)].owned_bound();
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
    fn drained_groups_come_in_their_far_contig_order(#[values(usize::MAX, 0)] budget: usize) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        assert_eq!(store.next_far_tid(), None);
        insert(&mut store, group("a", 1, 100, 2, 900), 5);
        insert(&mut store, group("b", 1, 300, 2, 800), 9);
        insert(&mut store, group("c", 1, 500, 2, 1_000), 1);
        insert(&mut store, group("d", 1, 700, 3, 100), 0);
        insert(&mut store, group("e", 1, 900, 1, 5_000), 7);
        assert_eq!(store.next_far_tid(), Some(1));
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
        #[values(usize::MAX, 0)] budget: usize,
        #[values(false, true)] drain_first: bool,
    ) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        insert(&mut store, group("a", 1, 100, 1, 900), 10);
        insert(&mut store, group("b", 1, 300, 1, 800), 20);
        insert(&mut store, group("c", 1, 500, 3, 1_000), 30);
        assert!(store.schedule_through(1, Some((10, 0, 0))));
        let mut drained = Vec::new();
        if drain_first {
            drained.extend(drain_all(&mut store, 1, Some((10, 0, 0))));
        }
        assert_eq!(store.schedule_through(through, limit), scheduled);
        assert_eq!(store.next_far_tid(), next_far);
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
        assert!(spilled.records > 0, "{spilled:?}");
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

    /// The far ends on a contig are taken once each, as the stream passes their position: those
    /// wanted are given with their UMIs, the others are dropped, and those of a group taken back
    /// before the stream reached them are gone. Nothing is left of any of them in the end.
    #[rstest]
    fn far_ends_are_taken_as_the_stream_passes_them(#[values(usize::MAX, 0)] budget: usize) {
        let mut store = store(budget, &SpillDir::new(Vec::new()));
        let a = insert(&mut store, group("a", 1, 100, 2, 900), 0);
        let b = insert(&mut store, group("b", 1, 100, 3, 800), 1);
        let c = insert(&mut store, group("c", 1, 200, 2, 700), 2);
        insert(&mut store, group("d", 1, 300, 2, 600), 3);
        let e = insert(&mut store, group("e", 1, 400, 5, 600), 4);
        let pass = |store: &mut SetAside, tid, through| {
            let mut got = Vec::new();
            store
                .pass_far_ends(
                    tid,
                    through,
                    |key| key.pos2 != 600,
                    |id, key, ends| got.push((id, key.pos2, ends.clone())),
                )
                .unwrap();
            got
        };
        let expected = |name: &str, lower, tid, far| {
            let g = group(name, 1, lower, tid, far);
            EndEntries::read(&g.templates, &g.key, reader(), true)
        };
        assert_eq!(pass(&mut store, 2, 899), [(c, 700, expected("c", 200, 2, 700))]);
        assert_eq!(pass(&mut store, 2, i32::MAX), [(a, 900, expected("a", 100, 2, 900))]);
        assert_eq!(pass(&mut store, 2, i32::MAX), []);
        // The stream has no records on contigs 3 and 5: their far ends go with their groups.
        assert_eq!(store.far_ends.keys().map(|slot| slot.2).collect::<Vec<_>>(), [b, e]);
        assert_eq!(drain_all(&mut store, i32::MAX, None).len(), 5);
        assert!(store.far_ends.is_empty() && store.is_empty());
        assert_eq!(store.records.bytes_in_memory(), 0);
    }

    /// Far ends written to disk that cannot be read back are an error, not a group no copy joins.
    #[test]
    fn a_damaged_far_end_is_an_error() {
        let mut store = store(0, &SpillDir::new(Vec::new()));
        insert(&mut store, group("a", 1, 100, 2, 900), 0);
        let FarEnd { ends, .. } = store.far_ends.values().next().unwrap();
        store.records.corrupt_parked(ends);
        let error = store.pass_far_ends(2, 900, |_| true, |_, _, _| ()).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
    }
}

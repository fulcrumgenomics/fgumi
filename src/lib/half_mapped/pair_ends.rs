//! Finds the fully mapped pairs with the same end as a half-mapped template.
//!
//! Template-coordinate order compares `tid1`, `tid2`, then `pos1`. A half-mapped template sorts
//! by the alignment start of its mapped read, after the pairs on its contig that start there (or,
//! in the order of other tools and earlier versions, after every pair with an end on its contig).
//! One pass over the input is then enough: [`PairEnds`] collects the ends of the pairs as they go
//! by, and releases a contig's ends once the input has moved past that contig.

use std::ops::RangeInclusive;

use ahash::AHashMap;
use fgumi_bam_io::GroupKey;

use super::{Distance, EndReader, HalfMapped, Lane, Umi, UmiCode, UmiTolerance, side, unpack};
use crate::template::Template;

/// Fewest entries allocated for one chunk of a contig's ends.
const MIN_CHUNK_ENTRIES: usize = 1 << 6;

/// Most entries held in one chunk of a contig's ends.
const MAX_CHUNK_ENTRIES: usize = 1 << 16;

/// Most times a chunk is searched before it is sorted, while ends may still be added to it.
const MAX_UNSORTED_SEARCHES: u32 = 64;

/// How far past its lower end an upper end can be and still be kept with the ends nearly in input
/// order, whose chunks then span few positions. Ends further away, or on another contig, are kept
/// apart.
const NEAR: i32 = 1 << 14;

/// Set in a [`UmiCode`] when the other bits index a list of texts.
const TEXT_UMI: UmiCode = 1 << 31;

/// In place of the other segment of a UMI: the UMI is whole.
const WHOLE: UmiCode = 0;

/// An end of a fully mapped pair, placed by its group's key.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct PairEnd {
    /// The second position of the group key rather than the first.
    second: bool,
    is_r2: bool,
    umi: UmiCode,
    /// The UMI segment read with the other read, or [`WHOLE`].
    other: UmiCode,
    /// The molecule's id in its position group.
    molecule: u64,
}

/// The ends of the fully mapped pairs in a batch of position groups.
#[derive(Debug, Default)]
pub(crate) struct PairEndBuffer {
    /// The distinct ends of each of `groups` in turn.
    ends: Vec<PairEnd>,
    /// The keys of the groups that have pair ends, their indices, and how many.
    groups: Vec<(GroupKey, usize, usize)>,
    texts: Vec<Box<[u8]>>,
}

impl PairEndBuffer {
    /// Adds the ends of the pairs among `templates`, of the group at `index` of its batch, that
    /// have both primary reads mapped.
    pub(crate) fn add_group(
        &mut self,
        reader: EndReader,
        key: &GroupKey,
        index: usize,
        templates: &[Template],
    ) {
        if !key.has_mate_position() || key.ref_id1 < 0 {
            return;
        }
        let start = self.ends.len();
        for template in templates {
            self.add_pair(reader, key, template);
        }
        if self.ends.len() - start > 2 {
            self.ends[start..].sort_unstable();
            let mut unique = start + 1;
            for next in start + 1..self.ends.len() {
                if self.ends[next] != self.ends[unique - 1] {
                    self.ends[unique] = self.ends[next];
                    unique += 1;
                }
            }
            self.ends.truncate(unique);
        }
        if self.ends.len() > start {
            self.groups.push((*key, index, self.ends.len() - start));
        }
    }

    fn add_pair(&mut self, reader: EndReader, key: &GroupKey, template: &Template) {
        let Some(molecule) = template.mi.id() else { return };
        for (umi, second, is_r2) in reader.pair_ends(template, key).into_iter().flatten() {
            let other = umi.other.as_deref().map_or(WHOLE, |other| self.code(super::umi_of(other)));
            let umi = self.code(umi.packed.ok_or_else(|| umi.text()));
            self.ends.push(PairEnd { second, is_r2, umi, other, molecule });
        }
    }

    fn code(&mut self, umi: Umi) -> UmiCode {
        umi.unwrap_or_else(|text| {
            self.texts.push(text);
            TEXT_UMI | u32::try_from(self.texts.len() - 1).expect("too many UMIs in a batch")
        })
    }

    /// Reads the ends from the first group on.
    pub(crate) fn reader(&self) -> PairEndReader<'_> {
        PairEndReader { ends: &self.ends, groups: &self.groups, texts: &self.texts }
    }

    pub(crate) fn heap_size(&self) -> usize {
        self.ends.capacity() * std::mem::size_of::<PairEnd>()
            + self.groups.capacity() * std::mem::size_of::<(GroupKey, usize, usize)>()
            + self.texts.iter().map(|text| text.len()).sum::<usize>()
            + self.texts.capacity() * std::mem::size_of::<Box<[u8]>>()
    }
}

/// The ends in a [`PairEndBuffer`] that have not been added to a [`PairEnds`].
pub(crate) struct PairEndReader<'a> {
    ends: &'a [PairEnd],
    groups: &'a [(GroupKey, usize, usize)],
    texts: &'a [Box<[u8]>],
}

/// One pair end in 16 bytes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Entry {
    pos: i32,
    lane_and_side: u32,
    umi: UmiCode,
    other: UmiCode,
}

impl Entry {
    fn is_at(&self, place: u64, exact: Option<UmiCode>) -> bool {
        self.place() == place && exact.is_none_or(|umi| umi == self.umi)
    }

    fn place(&self) -> u64 {
        place(self.pos, self.lane_and_side)
    }
}

#[allow(clippy::cast_sign_loss)]
fn place(pos: i32, lane_and_side: u32) -> u64 {
    u64::from(pos as u32) << 32 | u64::from(lane_and_side)
}

/// Ends that were added one after another.
#[derive(Debug)]
struct Chunk {
    entries: Vec<Entry>,
    /// The molecule of each entry less `base`, unless molecules are not kept.
    molecules: Vec<u32>,
    base: u64,
    /// The lowest and highest position.
    range: RangeInclusive<i32>,
    /// Whether the entries are in order of position.
    is_sorted: bool,
    /// How many times the chunk was searched.
    searches: u32,
}

impl Chunk {
    fn new(capacity: usize, base: Option<u64>) -> Self {
        let molecules = if base.is_some() { Vec::with_capacity(capacity) } else { Vec::new() };
        Self {
            entries: Vec::with_capacity(capacity),
            molecules,
            base: base.unwrap_or(0),
            range: RangeInclusive::new(i32::MAX, i32::MIN),
            is_sorted: true,
            searches: 0,
        }
    }

    /// The molecule `id` as it is kept, if it fits.
    fn offset(&self, id: u64) -> Option<u32> {
        id.checked_sub(self.base).and_then(|offset| u32::try_from(offset).ok())
    }

    /// Whether an end at `pos` of the molecule `id` can be added, which must not be before the
    /// chunk's positions by more than [`NEAR`] if `in_order`.
    fn has_room(&self, pos: i32, id: Option<u64>, in_order: bool) -> bool {
        self.entries.len() < self.entries.capacity()
            && id.is_none_or(|id| self.offset(id).is_some())
            && (!in_order || self.range.is_empty() || pos.saturating_add(NEAR) >= *self.range.end())
    }

    fn push(&mut self, entry: Entry, id: Option<u64>) {
        let pos = entry.pos;
        self.is_sorted &= self.entries.last().is_none_or(|last| last.pos <= pos);
        self.range = (*self.range.start()).min(pos)..=(*self.range.end()).max(pos);
        self.entries.push(entry);
        if let Some(offset) = id.and_then(|id| self.offset(id)) {
            self.molecules.push(offset);
        }
    }

    fn molecule(&self, index: usize) -> Option<u64> {
        self.molecules.get(index).map(|&offset| self.base + u64::from(offset))
    }

    /// Counts a search, and sorts the entries by position once there have been enough searches for
    /// that to pay. Ends added later in order of position keep them sorted.
    fn prepare(&mut self) {
        self.searches += 1;
        if self.is_sorted || self.searches <= MAX_UNSORTED_SEARCHES {
            return;
        }
        let mut order: Vec<(i32, u32)> =
            self.entries.iter().zip(0..).map(|(entry, index)| (entry.pos, index)).collect();
        order.sort_unstable();
        let index = |&(_, index): &(i32, u32)| index as usize;
        self.entries = order.iter().map(|key| self.entries[index(key)]).collect();
        if !self.molecules.is_empty() {
            self.molecules = order.iter().map(|key| self.molecules[index(key)]).collect();
        }
        self.is_sorted = true;
    }

    /// The indices of the entries at `place` with the UMI `exact`, if any, or else with any UMI.
    fn at(&self, pos: i32, place: u64, exact: Option<UmiCode>) -> impl Iterator<Item = usize> + '_ {
        let indices = if self.is_sorted {
            let start = self.entries.partition_point(|entry| entry.pos < pos);
            let len = self.entries[start..].partition_point(|entry| entry.pos == pos);
            start..start + len
        } else {
            0..self.entries.len()
        };
        indices.filter(move |&index| self.entries[index].is_at(place, exact))
    }

    fn heap_size(&self) -> usize {
        self.entries.capacity() * std::mem::size_of::<Entry>()
            + self.molecules.capacity() * std::mem::size_of::<u32>()
    }
}

/// Chunks of ends, and the order of all but the last by their lowest position.
#[derive(Debug, Default)]
struct Chunks {
    list: Vec<Chunk>,
    /// The lowest position and index of each chunk but the last, in order.
    by_start: Vec<(i32, usize)>,
    /// The highest position of each chunk in `by_start` and those before it.
    max_end: Vec<i32>,
}

impl Chunks {
    /// Adds the chunks other than the last to the order, which no more ends are added to.
    fn index(&mut self) {
        let closed = self.list.len().saturating_sub(1);
        if self.by_start.len() == closed {
            return;
        }
        let ranges = self.list[..closed].iter().map(|chunk| *chunk.range.start());
        self.by_start = ranges.zip(0..).collect();
        self.by_start.sort_unstable();
        let ends = self.by_start.iter().map(|&(_, index)| *self.list[index].range.end());
        self.max_end = ends
            .scan(i32::MIN, |max, end| {
                *max = end.max(*max);
                Some(*max)
            })
            .collect();
    }

    /// The indices of the chunks whose range contains `pos`, once indexed.
    fn containing(&self, pos: i32) -> impl Iterator<Item = usize> + '_ {
        let before = self.by_start.partition_point(|&(start, _)| start <= pos);
        let closed = (0..before).rev().take_while(move |&at| self.max_end[at] >= pos);
        let last = self.list.len().checked_sub(1);
        (closed.map(|at| self.by_start[at].1))
            .chain(last)
            .filter(move |&index| self.list[index].range.contains(&pos))
    }
}

/// Which of the chunks of a contig an end is kept in.
#[derive(Debug, Clone, Copy)]
enum Kept {
    /// The lower ends of pairs, in input order and so in order of position.
    Lower = 0,
    /// The upper ends no further than [`NEAR`] past their lower end, nearly in order.
    Upper = 1,
    /// The other upper ends, and the ends of pairs from earlier contigs.
    Apart = 2,
}

/// The distinct ends of the fully mapped pairs on one contig.
#[derive(Debug)]
struct ContigEnds {
    /// The chunks of each kind of end ([`Kept`]).
    chunks: [Chunks; 3],
    /// The chunks searched for the last end, by kind and index.
    searched: Vec<(usize, usize)>,
    lanes: AHashMap<Lane, u32>,
    last_lane: Option<(Lane, u32)>,
    texts: Vec<Box<[u8]>>,
    text_codes: AHashMap<Box<[u8]>, UmiCode>,
    /// The memory held for the chunks and texts.
    held: usize,
}

impl ContigEnds {
    fn new() -> Self {
        Self {
            chunks: Default::default(),
            searched: Vec::new(),
            lanes: AHashMap::new(),
            last_lane: None,
            texts: Vec::new(),
            text_codes: AHashMap::new(),
            held: 0,
        }
    }

    /// Adds an end of the molecule `id` of the group whose ids start at `base`, if molecules are
    /// kept. False if it does not fit.
    fn insert(&mut self, kept: Kept, entry: Entry, id: Option<(u64, u64)>) -> bool {
        let chunks = &mut self.chunks[kept as usize].list;
        let in_order = !matches!(kept, Kept::Apart);
        let (pos, molecule) = (entry.pos, id.map(|(id, _)| id));
        if chunks.last().is_none_or(|chunk| !chunk.has_room(pos, molecule, in_order)) {
            let last = chunks.last().map_or(0, |chunk| chunk.entries.capacity());
            let capacity = (2 * last).clamp(MIN_CHUNK_ENTRIES, MAX_CHUNK_ENTRIES);
            let chunk = Chunk::new(capacity, id.map(|(_, base)| base));
            if !chunk.has_room(pos, molecule, in_order) {
                return false;
            }
            self.held += chunk.heap_size() + std::mem::size_of::<Chunk>();
            chunks.push(chunk);
        }
        chunks.last_mut().expect("a chunk with room").push(entry, molecule);
        true
    }

    /// The number of `lane`, shifted to leave room for an end's side.
    fn lane_number(&mut self, lane: Lane) -> Option<u32> {
        if let Some((last, number)) = self.last_lane
            && last == lane
        {
            return Some(number);
        }
        let next = u32::try_from(self.lanes.len()).ok().filter(|&n| n < 1 << 30)?;
        let number = *self.lanes.entry(lane).or_insert(next << 2);
        self.last_lane = Some((lane, number));
        Some(number)
    }

    fn text_code(&mut self, text: &[u8]) -> Option<UmiCode> {
        if let Some(&code) = self.text_codes.get(text) {
            return Some(code);
        }
        let code = TEXT_UMI | u32::try_from(self.texts.len()).ok().filter(|&n| n < TEXT_UMI)?;
        self.texts.push(text.into());
        self.text_codes.insert(text.into(), code);
        self.held += 2 * text.len();
        Some(code)
    }

    /// The ends that are the same as that of `half`, with a UMI within `edits` of it, how far
    /// apart the UMIs are, and their molecules if kept.
    fn matches<'a>(
        &'a mut self,
        half: &'a HalfMapped,
        edits: u32,
    ) -> impl Iterator<Item = (Distance, Option<u64>)> + 'a {
        let pos = half.pos;
        self.searched.clear();
        for (kind, chunks) in self.chunks.iter_mut().enumerate() {
            chunks.index();
            self.searched.extend(chunks.containing(pos).map(|index| (kind, index)));
        }
        for &(kind, index) in &self.searched {
            let chunk = &mut self.chunks[kind].list[index];
            let before = chunk.heap_size();
            chunk.prepare();
            self.held = self.held + chunk.heap_size() - before;
        }
        let place = self.lanes.get(&half.lane).map(|lane| place(pos, lane | half.side));
        let tolerance = UmiTolerance { edits, truncate: half.truncate };
        let exact = half.umi.as_ref().ok().copied().filter(|_| edits == 0 && !half.truncate);
        let ends: &'a Self = self;
        place.into_iter().flat_map(move |place| {
            let chunks = ends.searched.iter().map(|&(kind, index)| &ends.chunks[kind].list[index]);
            let found = chunks.flat_map(move |chunk| {
                chunk.at(pos, place, exact).map(move |index| (chunk, index))
            });
            found.filter_map(move |(chunk, index)| {
                let entry = &chunk.entries[index];
                let end = ends.umi_distance(&half.umi, entry.umi, tolerance)?;
                let other = match (&half.other, entry.other) {
                    (None, WHOLE) => 0,
                    (Some(other), known) if known != WHOLE => {
                        ends.umi_distance(other, known, tolerance.rest(end))?
                    }
                    _ => return None,
                };
                Some(((end, end + other), chunk.molecule(index)))
            })
        })
    }

    /// How many bases of two UMIs differ, if they match.
    fn umi_distance(&self, umi: &Umi, known: UmiCode, tolerance: UmiTolerance) -> Option<u32> {
        let known_text =
            (known & TEXT_UMI != 0).then(|| self.texts[(known & !TEXT_UMI) as usize].as_ref());
        match (umi, known_text) {
            (Ok(packed), None) => tolerance.packed_distance(*packed, known),
            (Ok(packed), Some(known)) => {
                let (bases, len) = unpack(*packed);
                tolerance.text_distance(&bases[..len], known)
            }
            (Err(text), None) => {
                let (bases, len) = unpack(known);
                tolerance.text_distance(text, &bases[..len])
            }
            (Err(text), Some(known)) => tolerance.text_distance(text, known),
        }
    }

    fn heap_size(&self) -> usize {
        self.held
            + self.texts.capacity() * std::mem::size_of::<Box<[u8]>>()
            + self.lanes.capacity() * std::mem::size_of::<(Lane, u32)>()
            + (self.chunks.iter())
                .map(|chunks| {
                    chunks.by_start.capacity() * (std::mem::size_of::<(i32, usize)>() + 4)
                })
                .sum::<usize>()
            + self.text_codes.capacity() * std::mem::size_of::<(Box<[u8]>, UmiCode)>()
    }
}

/// The ends of the fully mapped pairs seen so far, by contig.
///
/// Must see every batch in input order.
#[derive(Debug)]
pub(crate) struct PairEnds {
    contigs: Vec<(i32, ContigEnds)>,
    /// The index in `contigs` of each contig.
    index: AHashMap<i32, usize>,
    /// The contig looked up last.
    last: Option<(i32, usize)>,
    /// The [`contig_rank`] the input has reached.
    rank: u16,
    /// Whether ends keep their molecule, to tell apart molecules with the same end and UMI.
    molecules: bool,
    /// Ends that could not be kept.
    dropped: u64,
    peak_heap_size: usize,
}

impl PairEnds {
    /// Keeps the molecules of ends if `molecules`, which is needed unless every UMI is the same.
    pub(crate) fn new(molecules: bool) -> Self {
        Self {
            contigs: Vec::new(),
            index: AHashMap::new(),
            last: None,
            rank: 0,
            molecules,
            dropped: 0,
            peak_heap_size: 0,
        }
    }

    fn contig(&mut self, contig: i32) -> &mut ContigEnds {
        let index = match self.last {
            Some((last, index)) if last == contig => index,
            _ => *self.index.entry(contig).or_insert_with(|| {
                self.contigs.push((contig, ContigEnds::new()));
                self.contigs.len() - 1
            }),
        };
        self.last = Some((contig, index));
        &mut self.contigs[index].1
    }

    /// Adds the ends of a batch's groups. `base` is the first molecule id of the group at an index.
    pub(crate) fn add(&mut self, unread: &PairEndReader<'_>, base: impl Fn(usize) -> u64) {
        let mut ends = unread.ends;
        for (key, group, count) in unread.groups {
            let (group_ends, rest) = ends.split_at(*count);
            ends = rest;
            let base = base(*group);
            let lane = (key.library_idx, key.cell_hash);
            let near = key.ref_id2 == key.ref_id1 && key.pos2.saturating_sub(key.pos1) <= NEAR;
            let upper = if near { Kept::Upper } else { Kept::Apart };
            for (second, contig, pos, strand, kept) in [
                (false, key.ref_id1, key.pos1, key.strand1, Kept::Lower),
                (true, key.ref_id2, key.pos2, key.strand2, upper),
            ] {
                let molecules = self.molecules;
                let known = self.contig(contig);
                let ends = group_ends.iter().filter(|end| end.second == second);
                let Some(lane) = known.lane_number(lane) else {
                    self.dropped += ends.count() as u64;
                    continue;
                };
                let mut dropped = 0;
                for end in ends {
                    let mut code = |umi: UmiCode| {
                        if umi & TEXT_UMI == 0 {
                            Some(umi)
                        } else {
                            known.text_code(&unread.texts[(umi & !TEXT_UMI) as usize])
                        }
                    };
                    let kept = code(end.umi).zip(code(end.other)).is_some_and(|(umi, other)| {
                        let lane_and_side = lane | side(strand != 0, end.is_r2);
                        let entry = Entry { pos, lane_and_side, umi, other };
                        let id = molecules.then_some((base + end.molecule, base));
                        known.insert(kept, entry, id)
                    });
                    dropped += u64::from(!kept);
                }
                self.dropped += dropped;
            }
        }
        self.peak_heap_size = self.peak_heap_size.max(self.heap_size());
    }

    /// Releases the contigs before `contig`, the last of a batch, once the batch's half-mapped
    /// templates have been looked up.
    pub(crate) fn release(&mut self, contig: Option<i32>) {
        let Some(contig) = contig else { return };
        let rank = contig_rank(contig);
        if rank != self.rank {
            self.rank = rank;
            self.contigs.retain(|(contig, _)| contig_rank(*contig) >= rank);
            let indices = self.contigs.iter().enumerate();
            self.index = indices.map(|(index, (contig, _))| (*contig, index)).collect();
            self.last = None;
        }
    }

    /// Whether `half` is a copy of a fully mapped pair: the same end and a UMI within `edits`,
    /// closer to one molecule than to any other if molecules are kept.
    pub(crate) fn is_copy(&mut self, half: &HalfMapped, edits: u32) -> bool {
        if self.molecules {
            self.closest(half, edits).is_some()
        } else {
            self.contig(half.contig).matches(half, edits).next().is_some()
        }
    }

    /// The molecule with the same end as `half` whose UMI is within `edits` of it, and closest in
    /// the segment of that end, then in all. `None` if several molecules are as close.
    fn closest(&mut self, half: &HalfMapped, edits: u32) -> Option<u64> {
        let (mut closest, mut tied) = (None, false);
        for (distance, molecule) in self.contig(half.contig).matches(half, edits) {
            match closest {
                Some((best, _)) if distance > best => {}
                Some((best, known)) if distance == best => tied |= known != molecule,
                _ => (closest, tied) = (Some((distance, molecule)), false),
            }
        }
        closest.filter(|_| !tied).and_then(|(_, molecule)| molecule)
    }

    pub(crate) fn heap_size(&self) -> usize {
        self.contigs.iter().map(|(_, ends)| ends.heap_size()).sum::<usize>()
            + self.contigs.capacity() * std::mem::size_of::<(i32, ContigEnds)>()
    }

    /// The most memory held at once.
    pub(crate) fn peak_heap_size(&self) -> usize {
        self.peak_heap_size
    }

    /// The ends that could not be kept, so that copies of them were not found.
    pub(crate) fn dropped(&self) -> u64 {
        self.dropped
    }
}

/// The contig's place in template-coordinate order, whose key keeps the low 16 bits.
#[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
fn contig_rank(contig: i32) -> u16 {
    contig as u16
}

#[cfg(test)]
mod tests {
    use super::super::pack;
    use super::*;
    use rstest::rstest;

    fn pair_key(ref_id1: i32, pos1: i32, ref_id2: i32, pos2: i32) -> GroupKey {
        GroupKey::paired(ref_id1, pos1, 0, ref_id2, pos2, 1, 0, 0, 0)
    }

    fn end(second: bool, umi: &[u8], molecule: u64) -> PairEnd {
        let umi = pack(umi).expect("a packable UMI");
        PairEnd { second, is_r2: false, umi, other: WHOLE, molecule }
    }

    fn half(contig: i32, pos: i32, reverse: bool, umi: &[u8]) -> HalfMapped {
        HalfMapped {
            lane: (0, 0),
            contig,
            pos,
            side: side(reverse, false),
            is_r2: false,
            umi: pack(umi).ok_or_else(|| umi.into()),
            other: None,
            truncate: false,
        }
    }

    /// A batch of one group whose pairs have the UMI `ACGT` at the first end of `key` and `TTTT`
    /// at the second.
    fn batch(key: GroupKey) -> PairEndBuffer {
        let ends = vec![end(false, b"ACGT", 0), end(true, b"TTTT", 0)];
        PairEndBuffer { ends, groups: vec![(key, 0, 2)], texts: Vec::new() }
    }

    fn add(known: &mut PairEnds, buffer: &PairEndBuffer) {
        known.add(&buffer.reader(), |_| 0);
    }

    fn contains(known: &mut PairEnds, half: &HalfMapped, edits: u32) -> bool {
        known.contig(half.contig).matches(half, edits).next().is_some()
    }

    #[rstest]
    #[case::empty(b"")]
    #[case::all_bases(b"ACGT")]
    #[case::leading_a(b"AAC")]
    #[case::longest(b"TGCATGCATGCATGC")]
    fn packed_umis_unpack(#[case] umi: &[u8]) {
        let (bases, len) = unpack(pack(umi).unwrap());
        assert_eq!(&bases[..len], umi);
    }

    #[rstest]
    #[case::too_long(b"ACGTACGTACGTACGT")]
    #[case::not_a_base(b"ACRT")]
    fn other_umis_do_not_pack(#[case] umi: &[u8]) {
        assert_eq!(pack(umi), None);
    }

    /// Packed and text comparisons agree, whichever of the two a UMI is held as.
    #[rstest]
    #[case::same(b"ACGT", b"ACGT", 0, false, true)]
    #[case::every_base_differs(b"AAAA", b"TTTT", 3, false, false)]
    #[case::within_edits(b"AAAA", b"CATA", 2, false, true)]
    #[case::beyond_edits(b"AAAA", b"CATA", 1, false, false)]
    #[case::longer(b"ACG", b"ACGA", 1, false, false)]
    #[case::truncated(b"ACG", b"ACGA", 0, true, true)]
    #[case::truncated_mismatch(b"ACT", b"ACGA", 0, true, false)]
    #[case::leading_a_counts(b"AACG", b"ACG", 0, false, false)]
    fn umis_match(
        #[case] a: &[u8],
        #[case] b: &[u8],
        #[case] edits: u32,
        #[case] truncate: bool,
        #[case] expected: bool,
    ) {
        let tolerance = UmiTolerance { edits, truncate };
        let (packed_a, packed_b) = (pack(a).unwrap(), pack(b).unwrap());
        assert_eq!(tolerance.packed_distance(packed_a, packed_b).is_some(), expected);
        assert_eq!(tolerance.packed_distance(packed_b, packed_a).is_some(), expected);
        assert_eq!(tolerance.text_distance(a, b).is_some(), expected);
        assert_eq!(tolerance.text_distance(b, a).is_some(), expected);
    }

    #[rstest]
    fn ends_are_found_in_every_chunk(#[values(false, true)] molecules: bool) {
        let mut known = PairEnds::new(molecules);
        let count = i32::try_from(3 * MAX_CHUNK_ENTRIES / 2).unwrap();
        for pos in 0..count {
            add(&mut known, &batch(pair_key(0, pos, 0, pos + 1_000_000)));
        }
        assert!(known.contig(0).chunks[Kept::Lower as usize].list.len() > 2);
        for edits in [0, 1] {
            for pos in 0..count {
                assert!(contains(&mut known, &half(0, pos, false, b"ACGT"), edits));
                assert!(contains(&mut known, &half(0, pos + 1_000_000, true, b"TTTT"), edits));
                assert!(!contains(&mut known, &half(0, pos, true, b"ACGT"), edits));
                assert!(!contains(&mut known, &half(0, pos, false, b"TTTT"), edits));
                for lane in [(1, 0), (0, 1)] {
                    let half = HalfMapped { lane, ..half(0, pos, false, b"ACGT") };
                    assert!(!contains(&mut known, &half, edits));
                }
            }
            assert!(!contains(&mut known, &half(0, count, false, b"ACGT"), edits));
        }
    }

    /// Distant ends are kept apart, so the chunks of the ends in input order span few positions.
    #[test]
    fn distant_ends_do_not_widen_the_chunks_in_order() {
        let mut known = PairEnds::new(true);
        let count = i32::try_from(4 * MAX_CHUNK_ENTRIES).unwrap();
        for pos in 0..count {
            let upper = if pos % 50 == 0 { 100_000_000 - pos } else { pos + 300 };
            add(&mut known, &batch(pair_key(0, pos, 0, upper)));
        }
        let ends = known.contig(0);
        let [lower, upper, apart] = ends.chunks.each_ref().map(|chunks| &chunks.list);
        assert!(lower.len() > 4 && upper.len() > 4);
        for chunk in lower.iter().chain(upper) {
            let span = chunk.range.end() - chunk.range.start();
            assert!(span < i32::try_from(2 * MAX_CHUNK_ENTRIES).unwrap(), "{:?}", chunk.range);
        }
        assert_eq!(apart.iter().map(|chunk| chunk.entries.len()).sum::<usize>(), 5_243);
        assert!(lower.iter().all(|chunk| chunk.is_sorted));
        assert!(contains(&mut known, &half(0, 100_000_000 - 50, true, b"TTTT"), 0));
        assert!(contains(&mut known, &half(0, 351, true, b"TTTT"), 0));
        assert!(!contains(&mut known, &half(0, 350, true, b"TTTT"), 0));
    }

    /// Positions go back when the input moves to pairs with their other end on the next contig.
    #[test]
    fn ends_in_order_start_a_chunk_where_positions_go_back() {
        let mut known = PairEnds::new(true);
        for (contig2, pos) in [(0, 1_000_000), (0, 2_000_000), (1, 500), (1, 900)] {
            add(&mut known, &batch(pair_key(0, pos, contig2, pos + 300)));
        }
        let lower = &known.contig(0).chunks[Kept::Lower as usize].list;
        let ranges: Vec<_> = lower.iter().map(|chunk| chunk.range.clone()).collect();
        assert_eq!(ranges, [1_000_000..=2_000_000, 500..=900]);
    }

    #[test]
    fn a_contig_is_released_once_the_input_has_moved_past_it() {
        let mut known = PairEnds::new(true);
        for key in [pair_key(0, 100, 0, 300), pair_key(0, 100, 2, 300)] {
            add(&mut known, &batch(key));
            known.release(Some(key.ref_id1));
        }
        assert!(contains(&mut known, &half(0, 100, false, b"ACGT"), 0));

        let next = batch(pair_key(1, 100, 1, 300));
        add(&mut known, &next);
        assert!(contains(&mut known, &half(0, 100, false, b"ACGT"), 0), "until it is released");
        known.release(Some(1));
        let mut contigs: Vec<_> = known.contigs.iter().map(|(contig, _)| *contig).collect();
        contigs.sort_unstable();
        assert_eq!(contigs, [1, 2]);
        assert!(contains(&mut known, &half(2, 300, true, b"TTTT"), 0));
    }

    /// Batches of unmapped templates release every contig.
    #[test]
    fn the_unmapped_tail_releases_every_contig() {
        let mut known = PairEnds::new(true);
        add(&mut known, &batch(pair_key(0, 100, 3, 300)));
        assert!(known.heap_size() > 0);
        known.release(Some(GroupKey::UNKNOWN_REF));
        assert!(known.contigs.is_empty());
        assert!(known.peak_heap_size() > 0);
    }

    /// The sort key keeps 16 bits of a contig index, so contigs that share them are interleaved.
    #[test]
    fn contigs_that_sort_together_are_released_together() {
        let mut known = PairEnds::new(true);
        let halves = || [half(0, 100, false, b"ACGT"), half(1 << 16, 200, false, b"ACGT")];
        for half in halves() {
            add(&mut known, &batch(pair_key(half.contig, half.pos, half.contig, 300)));
            known.release(Some(half.contig));
        }
        for half in halves() {
            assert!(contains(&mut known, &half, 0));
            let elsewhere = HalfMapped { contig: (1 << 16) - half.contig, ..half };
            assert!(!contains(&mut known, &elsewhere, 0));
        }

        known.release(Some(1));
        assert!(known.contigs.iter().all(|(contig, _)| *contig == 1));
    }

    /// Half-mapped templates are interleaved with the pairs of their contig.
    #[test]
    fn ends_after_a_contigs_half_mapped_templates_are_found() {
        let mut known = PairEnds::new(true);
        assert!(!contains(&mut known, &half(0, 100, false, b"ACGT"), 0));
        add(&mut known, &batch(pair_key(0, 100, 0, 300)));
        assert!(contains(&mut known, &half(0, 100, false, b"ACGT"), 0));
        for _ in 0..=MAX_UNSORTED_SEARCHES {
            assert!(!contains(&mut known, &half(0, 200, false, b"ACGT"), 0));
        }
        add(&mut known, &batch(pair_key(0, 150, 0, 300)));
        assert!(contains(&mut known, &half(0, 150, false, b"ACGT"), 0));
        assert!(contains(&mut known, &half(0, 100, false, b"ACGT"), 0));
    }

    /// Each end is at position 100 of contig 1 and the first end of its molecule, or the second.
    fn molecules(ends: &[(u64, bool, &str)]) -> PairEnds {
        let mut known = PairEnds::new(true);
        for (index, &(id, second, umi)) in ends.iter().enumerate() {
            let key = if second {
                GroupKey::paired(0, 50, 0, 1, 100, 0, 0, 0, 0)
            } else {
                GroupKey::paired(1, 100, 0, 2, 50, 0, 0, 0, 0)
            };
            // The group's ids start below the molecule's.
            let buffer = PairEndBuffer {
                ends: vec![end(second, umi.as_bytes(), 3)],
                groups: vec![(key, index, 1)],
                texts: vec![],
            };
            known.add(&buffer.reader(), |group| {
                assert_eq!(group, index);
                id - 3
            });
        }
        known
    }

    #[rstest]
    #[case::none(&[], None)]
    #[case::one(&[(7, false, "ACGT")], Some(7))]
    #[case::second_end(&[(7, true, "ACGT")], Some(7))]
    #[case::far_ids(&[(7, true, "AAAA"), ((1 << 40) + 3, false, "ACGT")], Some((1 << 40) + 3))]
    #[case::far_ids_tied(&[(7, true, "ACGT"), ((1 << 40) + 3, false, "ACGT")], None)]
    #[case::closer_first(&[(7, false, "ACGT"), (8, false, "ACGA")], Some(7))]
    #[case::closer_last(&[(7, false, "ACGA"), (8, false, "ACGT")], Some(8))]
    #[case::one_mismatch(&[(7, false, "ACGA")], Some(7))]
    #[case::two_mismatches(&[(7, false, "ACAA")], None)]
    #[case::tie(&[(7, false, "ACGA"), (8, true, "ACGC")], None)]
    #[case::same_molecule_twice(&[(7, false, "ACGA"), (7, false, "ACGC")], Some(7))]
    #[case::tie_beyond_the_closest(
        &[(7, false, "ACGA"), (8, false, "ACGC"), (9, false, "ACGT")],
        Some(9)
    )]
    fn the_closest_molecule_is_found(
        #[case] ends: &[(u64, bool, &str)],
        #[case] expected: Option<u64>,
    ) {
        let mut known = molecules(ends);
        assert_eq!(known.closest(&half(1, 100, false, b"ACGT"), 1), expected);
        assert_eq!(known.dropped(), 0);
    }

    /// Without molecules, any end with a UMI within the edits makes a copy.
    #[rstest]
    #[case::none(&[], false)]
    #[case::one(&[(7, false, "ACGT")], true)]
    #[case::tie(&[(7, false, "ACGA"), (8, true, "ACGC")], true)]
    #[case::two_mismatches(&[(7, false, "ACAA")], false)]
    fn without_molecules_any_end_is_copied(
        #[case] ends: &[(u64, bool, &str)],
        #[case] expected: bool,
    ) {
        let mut known = molecules(ends);
        known.molecules = false;
        assert_eq!(known.is_copy(&half(1, 100, false, b"ACGT"), 1), expected);
    }

    /// A molecule is closest first in the UMI segment of the end, then in the whole UMI. Each end
    /// is the first of its molecule, with a two-segment UMI.
    #[rstest]
    #[case::closer_end_over_closer_whole(&[(7, "ACGT", "CCTT"), (8, "ACGA", "CCCC")], Some(7))]
    #[case::closer_whole(&[(7, "ACGT", "CCTT"), (8, "ACGT", "CCCT")], Some(8))]
    #[case::as_close_in_all(&[(7, "ACGT", "CCCT"), (8, "ACGT", "CCCG")], None)]
    #[case::beyond_the_edits_in_all(&[(7, "ACGA", "CCTT")], None)]
    #[case::other_segment_length(&[(7, "ACGT", "CCCCC")], None)]
    #[case::whole(&[(7, "ACGT", "")], None)]
    fn the_whole_umi_breaks_ties(
        #[case] ends: &[(u64, &str, &str)],
        #[case] expected: Option<u64>,
    ) {
        let mut known = PairEnds::new(true);
        for (index, &(id, umi, other)) in ends.iter().enumerate() {
            let key = GroupKey::paired(1, 100, 0, 2, 50, 0, 0, 0, 0);
            let other = if other.is_empty() { WHOLE } else { pack(other.as_bytes()).unwrap() };
            let umi = pack(umi.as_bytes()).unwrap();
            let end = PairEnd { second: false, is_r2: false, umi, other, molecule: 0 };
            let buffer =
                PairEndBuffer { ends: vec![end], groups: vec![(key, index, 1)], texts: vec![] };
            known.add(&buffer.reader(), |_| id);
        }
        let half =
            HalfMapped { other: Some(Ok(pack(b"CCCC").unwrap())), ..half(1, 100, false, b"ACGT") };
        assert_eq!(known.closest(&half, 2), expected);
    }

    /// A chunk whose ends are out of order is searched whole until it is sorted, and each end keeps
    /// its molecule through the sort.
    #[rstest]
    fn an_unsorted_chunk_is_searched_whole_until_sorted(
        #[values(None, Some(10))] base: Option<u64>,
    ) {
        let mut chunk = Chunk::new(4, base);
        for (pos, id) in [(200, 12), (100, 11), (200, 13)] {
            let entry = Entry { pos, lane_and_side: 0, umi: 0, other: WHOLE };
            chunk.push(entry, base.map(|_| id));
        }
        let found = |chunk: &Chunk| -> Vec<_> {
            chunk.at(200, place(200, 0), None).map(|index| chunk.molecule(index)).collect()
        };
        let expected = vec![base.map(|_| 12), base.map(|_| 13)];
        assert!(!chunk.is_sorted);
        assert_eq!(found(&chunk), expected);
        chunk.prepare(true);
        assert!(chunk.is_sorted);
        assert_eq!(found(&chunk), expected);
    }

    /// A UMI that does not pack is compared base by base with one that does.
    #[rstest]
    #[case::text_end(b"ACNT", b"ACGT")]
    #[case::text_half(b"ACGT", b"ACNT")]
    fn packed_and_text_umis_are_compared(#[case] known: &[u8], #[case] umi: &[u8]) {
        let mut buffer = PairEndBuffer::default();
        let code = buffer.code(super::super::umi_of(known));
        buffer.ends.push(PairEnd {
            second: false,
            is_r2: false,
            umi: code,
            other: WHOLE,
            molecule: 0,
        });
        buffer.groups.push((pair_key(0, 100, 0, 300), 0, 1));
        let mut ends = PairEnds::new(false);
        add(&mut ends, &buffer);
        assert!(!contains(&mut ends, &half(0, 100, false, umi), 0));
        assert!(contains(&mut ends, &half(0, 100, false, umi), 1));
    }

    /// A template whose reads are not both mapped primaries has no pair ends.
    #[test]
    fn only_fully_mapped_pairs_have_pair_ends() {
        use fgumi_raw_bam::{SamBuilder, flags};
        let record = |flags: u16| {
            let mut builder = SamBuilder::new();
            builder.read_name(b"q").sequence(b"ACGT").qualities(&[30; 4]).flags(flags);
            builder.add_string_tag(*b"RX", b"ACGT-TTTT");
            builder.build()
        };
        let reader = super::super::EndReader::new(*b"RX", false, false, None);
        let key = pair_key(0, 100, 0, 300);
        let paired = flags::PAIRED;
        let half_mapped = Template::from_records(vec![
            record(paired | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED),
            record(paired | flags::LAST_SEGMENT | flags::UNMAPPED),
        ])
        .unwrap();
        let no_primary =
            Template::from_records(vec![record(paired | flags::FIRST_SEGMENT | flags::SECONDARY)])
                .unwrap();
        for template in [half_mapped, no_primary] {
            assert!(reader.pair_ends(&template, &key).iter().all(Option::is_none));
        }
    }

    /// An end whose molecule does not fit is dropped and counted.
    #[test]
    fn ends_that_do_not_fit_are_counted() {
        let mut known = PairEnds::new(true);
        let ends = vec![end(false, b"ACGT", 1 << 32), end(false, b"ACGT", 1)];
        let key = pair_key(0, 100, 0, 300);
        known
            .add(&PairEndBuffer { ends, groups: vec![(key, 0, 2)], texts: vec![] }.reader(), |_| 0);
        assert_eq!(known.dropped(), 1);
        assert_eq!(known.closest(&half(0, 100, false, b"ACGT"), 0), Some(1));
    }
}

//! Finds the molecule of a half-mapped template among the groups of pairs held before writing.
//!
//! A half-mapped template sorts by the alignment start of its mapped read. Every pair with an end
//! where that read is mapped, within a bounded span, is read before it or soon after, so `fgumi
//! group` looks for its molecule only among the groups of pairs it has not yet written. The groups
//! are found by their ends ([`EndIndex`]), and the ends of a group's pairs are read off its
//! templates the first time a template may join it.

use ahash::AHashMap;
use fgumi_bam_io::GroupKey;
use fgumi_umi::MoleculeId;

use super::{Distance, EndReader, HalfMapped, MappedEnd, Umi, UmiTolerance, side, umi_of};
use crate::template::Template;

/// An end of a fully mapped pair of a group, once per molecule, strand and UMI.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct PairEnd {
    second: bool,
    side: u32,
    umi: Umi,
    other: Option<Umi>,
    /// Whether the end is of R2, whether or not ends are matched by segment.
    is_r2: bool,
    id: u64,
    /// The strand suffix of the molecule of the template the end was read from: 0 for none, 1
    /// for `/A`, 2 for `/B`.
    strand: u8,
}

impl PairEnd {
    /// The molecule of a half-mapped template with this end, whose read is R2 if `is_r2`: of this
    /// end's strand if it is the same segment, else of the other.
    fn molecule(&self, is_r2: bool) -> MoleculeId {
        let strand = if self.is_r2 == is_r2 { self.strand } else { super::opposite(self.strand) };
        match strand {
            1 => MoleculeId::PairedA(self.id),
            2 => MoleculeId::PairedB(self.id),
            _ => MoleculeId::Single(self.id),
        }
    }
}

/// Where half-mapped templates may join a group of pairs, and the ends of its pairs once read.
#[derive(Debug)]
pub(crate) struct GroupEnds {
    key: GroupKey,
    /// Whether half-mapped templates may join at the second position of the key.
    upper: bool,
    ends: Option<Vec<PairEnd>>,
}

impl GroupEnds {
    pub(crate) fn new(key: GroupKey, upper: bool) -> Self {
        Self { key, upper, ends: None }
    }

    /// The upper end half-mapped templates may join the group at, if any.
    pub(crate) fn upper(&self) -> Option<MappedEnd> {
        let key = &self.key;
        self.upper.then_some((
            key.library_idx,
            key.cell_hash,
            key.ref_id2,
            key.pos2,
            key.strand2 != 0,
        ))
    }

    /// The ends half-mapped templates may join the group at.
    pub(crate) fn joinable(&self) -> impl Iterator<Item = MappedEnd> + '_ {
        let key = &self.key;
        let lower = (key.ref_id1, key.pos1, key.strand1);
        let upper = self.upper.then_some((key.ref_id2, key.pos2, key.strand2));
        [Some(lower), upper]
            .into_iter()
            .flatten()
            .map(|(contig, pos, strand)| (key.library_idx, key.cell_hash, contig, pos, strand != 0))
    }

    /// Offers `closest` the molecules of `templates`, the group's, at `index`, with the same end as
    /// `half` whose UMI is within `edits`.
    pub(crate) fn offer(
        &mut self,
        half: &HalfMapped,
        templates: &[Template],
        reader: EndReader,
        edits: u32,
        index: usize,
        closest: &mut Closest,
    ) {
        let tolerance = UmiTolerance { edits, truncate: half.truncate };
        let key = self.key;
        let at = |second: bool| {
            let (contig, pos, strand) = if second {
                (key.ref_id2, key.pos2, key.strand2)
            } else {
                (key.ref_id1, key.pos1, key.strand1)
            };
            (contig, pos, strand != 0) == (half.contig, half.pos, half.side & 1 != 0)
                && (key.library_idx, key.cell_hash) == half.lane
                && (!second || self.upper)
        };
        let (first, second) = (at(false), at(true));
        let own = (&half.umi, half.other.as_ref());
        let ends = self.ends.get_or_insert_with(|| read_ends(&key, templates, reader));
        let ends = ends.iter().filter(|end| end.side == half.side);
        let ends = ends.filter(|end| if end.second { second } else { first });
        for end in ends {
            if let Some(distance) = tolerance.distance(own, (&end.umi, end.other.as_ref())) {
                closest.offer(distance, index, end.molecule(half.is_r2));
            }
        }
    }
}

/// The ends of the fully mapped pairs among `templates`, keyed `key`, once per molecule, strand
/// and UMI.
fn read_ends(key: &GroupKey, templates: &[Template], reader: EndReader) -> Vec<PairEnd> {
    let segments = EndReader { by_segment: true, ..reader };
    let mut ends = Vec::new();
    let mut seen: ahash::AHashSet<(usize, &[u8])> = ahash::AHashSet::new();
    for template in templates {
        let (id, strand) = match template.mi {
            MoleculeId::Single(id) => (id, 0),
            MoleculeId::PairedA(id) => (id, 1),
            MoleculeId::PairedB(id) => (id, 2),
            MoleculeId::None => continue,
        };
        let umi = reader.raw_umi(template).unwrap_or_default();
        let family = template.mi.to_vec_index().unwrap_or(0);
        if seen.contains(&(family, umi)) {
            continue;
        }
        let pair = segments.pair_ends(template, key);
        if pair.iter().any(Option::is_some) {
            seen.insert((family, umi));
        }
        for (umi, second, is_r2) in pair.into_iter().flatten() {
            let end_strand = if second { key.strand2 } else { key.strand1 };
            ends.push(PairEnd {
                second,
                side: side(end_strand != 0, reader.by_segment && is_r2),
                is_r2,
                other: umi.other.as_deref().map(umi_of),
                umi: umi.packed.ok_or_else(|| umi.text()),
                id,
                strand,
            });
        }
    }
    ends.sort_unstable();
    ends.dedup();
    ends.shrink_to_fit();
    ends
}

/// The held groups of pairs by the ends half-mapped templates may join them at, each group by a
/// number that grows in input order. Most ends have one group, kept without an allocation.
#[derive(Debug, Default)]
pub(crate) struct EndIndex {
    groups: AHashMap<MappedEnd, (u64, Vec<u64>)>,
}

impl EndIndex {
    pub(crate) fn insert(&mut self, end: MappedEnd, group: u64) {
        match self.groups.entry(end) {
            std::collections::hash_map::Entry::Occupied(mut known) => known.get_mut().1.push(group),
            std::collections::hash_map::Entry::Vacant(new) => {
                new.insert((group, Vec::new()));
            }
        }
    }

    pub(crate) fn remove(&mut self, end: &MappedEnd, group: u64) {
        let Some((first, rest)) = self.groups.get_mut(end) else { return };
        if *first == group {
            if rest.is_empty() {
                self.groups.remove(end);
            } else {
                *first = rest.remove(0);
            }
        } else {
            rest.retain(|&known| known != group);
        }
    }

    /// The groups with the end `end`.
    pub(crate) fn get(&self, end: &MappedEnd) -> impl Iterator<Item = u64> + '_ {
        let groups = self.groups.get(end);
        let first = groups.map(|(first, _)| *first);
        first.into_iter().chain(groups.into_iter().flat_map(|(_, rest)| rest.iter().copied()))
    }

    #[cfg(test)]
    fn len(&self) -> usize {
        self.groups.len()
    }
}

/// The molecule closest to a half-mapped template among those offered, first in the segment of its
/// end, then in all, with the index of its group; none if several molecules are as close.
#[derive(Debug, Default)]
pub(crate) struct Closest {
    best: Option<(Distance, usize, MoleculeId)>,
    tied: bool,
}

impl Closest {
    pub(crate) fn offer(&mut self, distance: Distance, index: usize, molecule: MoleculeId) {
        match self.best {
            Some((best, ..)) if distance > best => {}
            Some((best, _, known)) if distance == best => self.tied |= known.id() != molecule.id(),
            _ => (self.best, self.tied) = (Some((distance, index, molecule)), false),
        }
    }

    pub(crate) fn get(&self) -> Option<(usize, MoleculeId)> {
        self.best.filter(|_| !self.tied).map(|(_, index, molecule)| (index, molecule))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::half_mapped::tests::{half, pair_template};

    fn group(templates: &[Template], key: GroupKey, upper: bool) -> GroupEnds {
        let mut ends = GroupEnds::new(key, upper);
        ends.ends = Some(read_ends(&key, templates, reader()));
        ends
    }

    fn closest(
        ends: &mut GroupEnds,
        templates: &[Template],
        half: &HalfMapped,
    ) -> Option<(usize, MoleculeId)> {
        let mut closest = Closest::default();
        ends.offer(half, templates, reader(), 0, 0, &mut closest);
        closest.get()
    }

    #[test]
    fn as_close_molecules_tie() {
        let mut closest = Closest::default();
        closest.offer((1, 1), 0, MoleculeId::Single(3));
        closest.offer((0, 1), 1, MoleculeId::PairedA(4));
        closest.offer((0, 1), 2, MoleculeId::PairedB(4));
        assert_eq!(closest.get(), Some((1, MoleculeId::PairedA(4))));
        closest.offer((0, 1), 3, MoleculeId::Single(5));
        assert_eq!(closest.get(), None);
        closest.offer((0, 0), 4, MoleculeId::Single(6));
        assert_eq!(closest.get(), Some((4, MoleculeId::Single(6))));
    }

    fn reader() -> EndReader {
        EndReader::new(*fgumi_raw_bam::SamTag::RX, false, true, None)
    }

    fn key() -> GroupKey {
        GroupKey::paired(0, 101, 0, 0, 400, 1, 0, 0, 0)
    }

    #[test]
    fn ends_are_kept_once_per_molecule_and_umi() {
        let templates: Vec<Template> = (0..5)
            .map(|i| pair_template(&format!("t{i}"), "AAAA-CCCC", MoleculeId::PairedA(3)))
            .collect();
        let ends = read_ends(&key(), &templates, reader());
        assert_eq!(ends.len(), 2, "{ends:?}");
    }

    #[test]
    fn joinable_ends_are_the_lower_and_the_upper_if_allowed() {
        let ends: Vec<_> = GroupEnds::new(key(), true).joinable().collect();
        assert_eq!(ends, [(0, 0, 0, 101, false), (0, 0, 0, 400, true)]);
        let ends: Vec<_> = GroupEnds::new(key(), false).joinable().collect();
        assert_eq!(ends, [(0, 0, 0, 101, false)]);
    }

    /// The copy takes the molecule and strand suffix of the template it matches.
    #[test]
    fn the_matched_template_gives_the_strand_suffix() {
        let templates = [pair_template("p", "AAAA-CCCC", MoleculeId::PairedB(7))];
        let mut ends = group(&templates, key(), true);
        let found = closest(&mut ends, &templates, &half(0, 101, false, "AAAA-CCCC", false));
        assert_eq!(found, Some((0, MoleculeId::PairedB(7))));
    }

    #[test]
    fn an_upper_end_is_not_joined_unless_allowed() {
        let templates = [pair_template("p", "AAAA-CCCC", MoleculeId::Single(7))];
        let half = half(0, 400, true, "AAAA-CCCC", true);
        for (upper, expected) in [(true, Some((0, MoleculeId::Single(7)))), (false, None)] {
            let mut ends = group(&templates, key(), upper);
            assert_eq!(closest(&mut ends, &templates, &half), expected);
        }
    }

    #[test]
    fn the_index_finds_groups_by_end() {
        let mut index = EndIndex::default();
        let end = (0, 0, 0, 101, false);
        index.insert(end, 3);
        index.insert(end, 5);
        index.insert(end, 7);
        assert_eq!(index.get(&end).collect::<Vec<_>>(), [3, 5, 7]);
        index.remove(&end, 5);
        assert_eq!(index.get(&end).collect::<Vec<_>>(), [3, 7]);
        index.remove(&end, 3);
        assert_eq!(index.get(&end).collect::<Vec<_>>(), [7]);
        index.remove(&end, 7);
        assert_eq!(index.len(), 0);
        assert_eq!(index.get(&(0, 0, 0, 102, false)).count(), 0);
    }
}

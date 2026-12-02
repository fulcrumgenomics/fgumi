//! Finds the molecule of a half-mapped template among the groups of pairs held before writing.
//!
//! A half-mapped template sorts by the alignment start of its mapped read. Every pair with an end
//! where that read is mapped, within a bounded span, is read before it or soon after, so `fgumi
//! group` looks for its molecule only among the groups of pairs it has not yet written. The ends
//! of a group are read off its templates the first time a template may join it.

use fgumi_bam_io::GroupKey;

use super::{Distance, EndReader, HalfMapped, Umi, UmiTolerance, side, umi_of};
use crate::template::Template;

/// An end of a fully mapped pair of a group.
#[derive(Debug)]
struct PairEnd {
    second: bool,
    side: u32,
    umi: Umi,
    other: Option<Umi>,
    molecule: u64,
}

/// Where half-mapped templates may join a group of pairs, and the ends of its pairs once read.
#[derive(Debug)]
pub(crate) struct GroupEnds {
    key: GroupKey,
    /// Whether half-mapped templates may join at the second position of the key.
    upper: bool,
    ends: Option<Vec<PairEnd>>,
}

/// A molecule that a half-mapped template copies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Molecule {
    pub(crate) id: u64,
    /// Whether the template's end is the second position of the molecule's key.
    pub(crate) second: bool,
}

impl GroupEnds {
    pub(crate) fn new(key: GroupKey, upper: bool) -> Self {
        Self { key, upper, ends: None }
    }

    /// Whether `half` is at the first position of the key, or at the second if `upper`.
    fn at(&self, half: &HalfMapped, second: bool) -> bool {
        let key = &self.key;
        let (contig, pos, strand) = if second {
            (key.ref_id2, key.pos2, key.strand2)
        } else {
            (key.ref_id1, key.pos1, key.strand1)
        };
        (contig, pos, strand != 0) == (half.contig, half.pos, half.side & 1 != 0)
            && (key.library_idx, key.cell_hash) == half.lane
            && (!second || self.upper)
    }

    /// The molecules of `templates`, the group's, with the same end as `half` whose UMI is within
    /// the tolerance, and how far.
    fn matches(
        &mut self,
        half: &HalfMapped,
        templates: &[Template],
        reader: EndReader,
        tolerance: UmiTolerance,
    ) -> Vec<(Distance, Molecule)> {
        if !self.at(half, false) && !self.at(half, true) {
            return Vec::new();
        }
        let key = self.key;
        let (first, second) = (self.at(half, false), self.at(half, true));
        let own = (&half.umi, half.other.as_ref());
        let ends = self.ends.get_or_insert_with(|| read_ends(&key, templates, reader));
        let ends = ends.iter().filter(|end| end.side == half.side);
        let ends = ends.filter(|end| if end.second { second } else { first });
        ends.filter_map(|end| {
            let distance = tolerance.distance(own, (&end.umi, end.other.as_ref()))?;
            Some((distance, Molecule { id: end.molecule, second: end.second }))
        })
        .collect()
    }
}

/// The ends of the fully mapped pairs among `templates`, keyed `key`, with their molecule ids.
fn read_ends(key: &GroupKey, templates: &[Template], reader: EndReader) -> Vec<PairEnd> {
    let mut ends = Vec::new();
    for template in templates {
        let Some(molecule) = template.mi.id() else { continue };
        for (umi, second, is_r2) in reader.pair_ends(template, key).into_iter().flatten() {
            let strand = if second { key.strand2 } else { key.strand1 };
            ends.push(PairEnd {
                second,
                side: side(strand != 0, is_r2),
                other: umi.other.as_deref().map(umi_of),
                umi: umi.packed.ok_or_else(|| umi.text()),
                molecule,
            });
        }
    }
    ends
}

/// Among `groups`, the molecule with the same end as `half` whose UMI is within `edits` of it, and
/// closest in the segment of that end, then in all, with the index of its group. `None` if several
/// molecules are as close.
pub(crate) fn closest<'a>(
    groups: impl Iterator<Item = (usize, &'a mut GroupEnds, &'a [Template])>,
    half: &HalfMapped,
    reader: EndReader,
    edits: u32,
) -> Option<(usize, Molecule)> {
    let tolerance = UmiTolerance { edits, truncate: half.truncate };
    let (mut closest, mut tied): (Option<(Distance, usize, Molecule)>, bool) = (None, false);
    for (index, group, templates) in groups {
        for (distance, molecule) in group.matches(half, templates, reader, tolerance) {
            match closest {
                Some((best, ..)) if distance > best => {}
                Some((best, _, known)) if distance == best => tied |= known.id != molecule.id,
                _ => (closest, tied) = (Some((distance, index, molecule)), false),
            }
        }
    }
    closest.filter(|_| !tied).map(|(_, index, molecule)| (index, molecule))
}

//! The far ends of pairs across contigs, kept until the stream reaches their contig.
//!
//! A pair whose mates map to two contigs has a lower end, on the contig whose head it is read at,
//! and a far end, on a later contig. A half-mapped copy may share either. `fgumi dedup` writes
//! such a pair where it comes and keeps only what matching a copy at its far end needs: the far
//! end (contig, position, strand, library and cell, in the key of the pair's position group) and
//! the UMIs and molecules of the pairs at that end ([`EndEntries`]). [`FarEnds`] keeps them in
//! the order of their far end, and gives them back as the stream passes that position on the far
//! contig, so they compete with that contig's pairs at the same end. `fgumi group`'s join keeps
//! the same [`FarEnd`] for the groups it sets aside ([`super::set_aside`]).
//!
//! Memory decides only where the far ends are kept, never what is matched: past their share of
//! the join's budget they are written to disk in sorted runs ([`SortedSpill`]) and read back as
//! the stream reaches them. Nothing of them is kept outside the budget.

use std::io;

use fgumi_bam_io::GroupKey;

use super::spill::{Codec, SortedSpill, SpillDir, Weighed};
use super::{EndEntries, EndReader, GroupEnds};
use crate::template::Template;

/// The far end of a group of pairs across contigs: the key of its position group (whose second
/// position is the far end), and the UMIs and molecules of its pairs at that end.
pub(crate) struct FarEnd {
    pub(crate) key: GroupKey,
    pub(crate) ends: EndEntries,
}

impl FarEnd {
    /// The far end of `templates`, a group of pairs across contigs keyed `key`, read with
    /// `reader`. Templates without a molecule are skipped.
    pub(crate) fn read(templates: &[Template], key: &GroupKey, reader: EndReader) -> Self {
        Self { key: *key, ends: EndEntries::read(templates, key, reader, true) }
    }

    /// The far end's index for matching, its UMIs matched within `edits` as `reader` reads them.
    pub(crate) fn group_ends(&self, reader: EndReader, edits: u32) -> GroupEnds {
        GroupEnds::from_entries(&self.ends, reader, edits)
    }
}

impl Codec for FarEnd {
    fn encode(&self, out: &mut Vec<u8>) {
        self.key.encode(out);
        self.ends.encode(out);
    }
    fn encoded_len(&self) -> usize {
        self.key.encoded_len() + self.ends.encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        Ok(FarEnd { key: Codec::decode(input)?, ends: Codec::decode(input)? })
    }
}

impl Weighed for FarEnd {
    fn weight(&self) -> usize {
        size_of::<FarEnd>() + self.ends.heap_size()
    }
}

/// Where a far end sorts: its contig, its position, then the id it was kept with.
type Slot = (i32, i32, u64);

/// The far ends of the groups of pairs across contigs read so far whose far contig the stream
/// has not passed, in the order of their far end.
pub(crate) struct FarEnds {
    ends: SortedSpill<Slot, FarEnd>,
    reader: EndReader,
    dir: SpillDir,
}

impl FarEnds {
    /// A store that keeps within `budget` bytes in memory, writing sorted runs under `dir` past
    /// it, and reads ends with `reader`.
    pub(crate) fn new(budget: usize, dir: SpillDir, reader: EndReader) -> Self {
        Self { ends: SortedSpill::new(dir.clone(), budget), reader, dir }
    }

    /// Keeps the far end of `templates`, a group of pairs across contigs keyed `key`, with `id`,
    /// which must be unique.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written.
    pub(crate) fn insert(
        &mut self,
        id: u64,
        key: &GroupKey,
        templates: &[Template],
    ) -> io::Result<()> {
        let far = FarEnd::read(templates, key, self.reader);
        let dir = &self.dir;
        self.ends.insert((key.ref_id2, key.pos2, id), far, |_| {
            dir.count_far_end();
            Ok(())
        })
    }

    /// Takes up to `max` of the far ends before `(tid, pos)` (on an earlier contig, or on `tid`
    /// at an earlier position), in the order of their far end, then of id, each with its id. Call
    /// it again until it takes none.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn take_before(
        &mut self,
        tid: i32,
        pos: i32,
        max: usize,
    ) -> io::Result<Vec<(u64, FarEnd)>> {
        let popped = self.ends.pop_while(|&(t, p, _)| (t, p) < (tid, pos), max)?;
        Ok(popped.into_iter().map(|((_, _, id), far)| (id, far)).collect())
    }

    /// Whether no far end is kept.
    pub(crate) fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::half_mapped::tests::{cross_pair_template, half};
    use crate::half_mapped::{choose, is_half_mapped};
    use fgumi_raw_bam::SamTag;
    use fgumi_umi::MoleculeId;
    use rstest::rstest;

    fn reader() -> EndReader {
        EndReader::new(*SamTag::RX, false, true, false, None)
    }

    /// The group of one pair across contigs named `name`, from 1-based 501 on contig 0 to its
    /// far end at 1-based `far.1` on contig `far.0`, with the UMI `umi` and molecule `mi`.
    fn group(name: &str, umi: &str, mi: u64, far: (i32, i32)) -> (GroupKey, Vec<Template>) {
        let template = cross_pair_template(name, umi, MoleculeId::Single(mi), (0, 501), far);
        assert!(!is_half_mapped(&template));
        (GroupKey::paired(0, 501, 0, far.0, far.1, 1, 0, 0, 0), vec![template])
    }

    /// The far end of a group of pairs across contigs keeps only the ends at the group's second
    /// position: one entry per pair (its read at the far end), not its read at the group's lower
    /// end, so the far end held is that end's alone.
    #[test]
    fn a_far_end_keeps_only_the_ends_at_the_far_position() {
        let (key, mut templates) = group("x", "AAAA-CCCC", 0, (1, 900));
        templates.extend(group("y", "GGGG-TTTT", 1, (1, 900)).1);
        let far = FarEnd::read(&templates, &key, reader());
        assert_eq!(far.ends.entries.len(), 2, "{:?}", far.ends);
        assert!(far.ends.entries.iter().all(|(second, ..)| *second), "{:?}", far.ends);
    }

    /// Far ends come back in the order of their far end, before the position asked for, the
    /// same with or without a budget; what a copy at a far end matches is that end's molecule.
    #[rstest]
    fn far_ends_come_back_in_order(#[values(usize::MAX, 0)] budget: usize) {
        let dir = SpillDir::new(Vec::new());
        let mut store = FarEnds::new(budget, dir.clone(), reader());
        for (id, far) in [(0, (2, 300)), (1, (1, 900)), (2, (1, 400)), (3, (1, 900))] {
            let (key, templates) = group("x", "AAAA-CCCC", id, far);
            store.insert(id, &key, &templates).unwrap();
        }
        assert_eq!(dir.counts().far_ends > 0, budget == 0, "only a budget of 0 spills");
        let take = |store: &mut FarEnds, tid, pos| -> Vec<u64> {
            store.take_before(tid, pos, usize::MAX).unwrap().into_iter().map(|(id, _)| id).collect()
        };
        assert_eq!(take(&mut store, 1, 400), Vec::<u64>::new());
        assert_eq!(take(&mut store, 1, 401), [2]);
        let far = store.take_before(1, 901, 1).unwrap();
        assert_eq!(far.iter().map(|(id, _)| *id).collect::<Vec<_>>(), [1]);
        let ends = far[0].1.group_ends(reader(), 1);
        let copy = half(1, 900, true, "AAAA-CCCC", true);
        assert_eq!(choose(&ends.candidates(&far[0].1.key, &copy)), Some(MoleculeId::Single(1)));
        assert_eq!(take(&mut store, 3, 0), [3, 0]);
        assert!(store.is_empty());
    }
}

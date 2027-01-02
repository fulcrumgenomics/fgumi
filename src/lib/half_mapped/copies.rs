//! Which molecule the half-mapped templates at one end are copies of.
//!
//! [`EndCopies`] holds the distinct UMIs of the half-mapped templates at one end, each with the
//! number of templates that carry it. The molecules of the fully mapped pairs with that end are
//! fixed before; half-mapped templates never change them. A UMI is decided in rounds:
//!
//! 1. against the UMIs of the pairs at the end ([`EndCopies::offer`]): it takes the molecule of
//!    the closest one that links it ([`Tolerance::links`]: within the edits and, under
//!    `adjacency` and `paired`, by the assigner's own count test, the pairs that carry it in
//!    that molecule being the parent);
//! 2. and later ([`EndCopies::decide`]): against the half-mapped UMIs decided in the round
//!    before, in the same way, the templates that carry each being the parent. So a chain of
//!    small UMI errors is followed as the assigner follows it among pairs.
//!
//! When the closest are of two molecules, the UMI is ambiguous, and so is one reached only through
//! an ambiguous UMI. A UMI no round reaches copies nothing at the end. The result depends only on
//! the UMIs and their counts, not on the order in which templates or groups come: every template
//! with the same UMI (and read number, where read numbers are kept apart) gets the same one.

use fgumi_umi::MoleculeId;

use super::matcher::{Distance, EndUmis, Match, Tolerance};
use super::{EndReader, HalfMapped, PairEnd, molecule, opposite};

/// A molecule of an offered group.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Target {
    /// The group's ordinal: molecule ids are local to a group.
    ordinal: u64,
    /// Whether the end is the group's upper end (`false` for the lower end).
    via_upper_end: bool,
    id: u64,
    /// The strand suffix a template whose R1 is at the end takes (see [`molecule`]).
    r1_strand: u8,
}

impl Target {
    fn same_molecule(&self, other: &Self) -> bool {
        (self.ordinal, self.id) == (other.ordinal, other.id)
    }
}

/// The closest a UMI has been reached from, and the molecule there: `None` when two molecules, or
/// an ambiguous UMI, are as close.
#[derive(Debug, Clone, Copy)]
struct Nearest {
    distance: Distance,
    target: Option<Target>,
    /// Whether a molecule as close as any has a pair on the strand of a template whose read at the
    /// end is R1, and on that of one whose read there is R2 ([`PairEnd::strands_with_pairs`]).
    paired_strands: [bool; 2],
}

impl Nearest {
    /// The closer of the two, or both as one if they are as close. The order does not matter.
    fn merge(into: &mut Option<Self>, other: Self) {
        match into {
            Some(best) if best.distance < other.distance => {}
            Some(best) if best.distance == other.distance => {
                let same = best.target.zip(other.target).is_some_and(|(a, b)| a.same_molecule(&b));
                if !same {
                    best.target = None;
                }
                for (best, other) in best.paired_strands.iter_mut().zip(other.paired_strands) {
                    *best |= other;
                }
            }
            _ => *into = Some(other),
        }
    }
}

/// A distinct UMI of the half-mapped templates at the end.
#[derive(Debug)]
struct CopyUmi {
    /// The whole UMI as the mapped read reads it ([`super::matcher::write_whole`]).
    umi: Box<[u8]>,
    /// Which of the pairs' tables it is matched in ([`EndReader::table`]).
    table: usize,
    /// The half-mapped templates that carry it.
    count: usize,
    nearest: Option<Nearest>,
    /// Whether it was reached through another half-mapped UMI rather than a pair's.
    chained: bool,
}

impl CopyUmi {
    fn key(&self) -> (usize, &[u8]) {
        (self.table, &self.umi)
    }
}

/// What became of one half-mapped template.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Outcome {
    /// It is a copy of `molecule` (with the strand suffix it takes) of the group offered as
    /// `ordinal`, whose upper end is its end if `via_upper_end`.
    Joined {
        ordinal: u64,
        via_upper_end: bool,
        molecule: MoleculeId,
        /// Whether it was reached through another half-mapped template's UMI.
        chained: bool,
        /// Whether the molecule has a pair on the template's strand. Always, unless the molecules
        /// have strands (`--strategy paired`) and every pair of this one at the end is on the
        /// other.
        strand_has_pair: bool,
    },
    /// It is a copy, but as close to two molecules as to any.
    Ambiguous {
        /// Whether one of them has a pair on the template's strand, as for [`Self::Joined`].
        strand_has_pair: bool,
    },
    /// It copies nothing at the end, or its UMI cannot be read.
    NoMatch,
}

/// The half-mapped templates at one end (library, cell, contig, position and strand), as the
/// module documentation says. Add every template first ([`Self::push`]), then offer the groups of
/// pairs with the end ([`Self::offer`]), then take the outcomes ([`Self::decide`]).
#[derive(Debug)]
pub(crate) struct EndCopies {
    reader: EndReader,
    /// Distinct, in the order of [`CopyUmi::key`], once sealed; one per template before.
    umis: Vec<CopyUmi>,
    /// For each template pushed, its UMI's index in `umis` and whether its mapped read is R2;
    /// `None` if its UMI cannot be read.
    members: Vec<Option<(u32, bool)>>,
    sealed: bool,
}

impl EndCopies {
    pub(crate) fn new(reader: EndReader) -> Self {
        // Most ends hold one template.
        Self { reader, umis: Vec::with_capacity(1), members: Vec::with_capacity(1), sealed: false }
    }

    /// Adds a template with this end: `half` as [`EndReader::read_half`] reads it. Returns about
    /// the bytes that takes in memory.
    pub(crate) fn push(&mut self, half: Option<&HalfMapped>) -> usize {
        debug_assert!(!self.sealed, "every template is added before a group is offered");
        self.members.push(half.map(|half| {
            let index = u32::try_from(self.umis.len()).expect("fewer than 2^32 UMIs at one end");
            self.umis.push(CopyUmi {
                umi: half.umi.clone(),
                table: self.reader.table(half.is_r2),
                count: 1,
                nearest: None,
                chained: false,
            });
            (index, half.is_r2)
        }));
        size_of::<Option<(u32, bool)>>()
            + half.map_or(0, |half| size_of::<CopyUmi>() + half.umi.len())
    }

    fn tolerance(&self) -> Tolerance {
        self.reader.tolerance
    }

    /// Merges the UMIs pushed into one entry each, with its count.
    fn seal(&mut self) {
        if std::mem::replace(&mut self.sealed, true) || self.umis.len() < 2 {
            return;
        }
        let mut umis: Vec<(usize, CopyUmi)> =
            std::mem::take(&mut self.umis).into_iter().enumerate().collect();
        umis.sort_unstable_by(|(_, a), (_, b)| a.key().cmp(&b.key()));
        let mut place = vec![0u32; umis.len()];
        for (pushed, umi) in umis {
            match self.umis.last_mut() {
                Some(last) if last.key() == umi.key() => last.count += umi.count,
                _ => self.umis.push(umi),
            }
            place[pushed] = u32::try_from(self.umis.len() - 1).expect("no more than were pushed");
        }
        for (index, _) in self.members.iter_mut().flatten() {
            *index = place[*index as usize];
        }
    }

    /// Offers `pairs`, the UMIs at this end of the group of ordinal `ordinal`, its upper end if
    /// `via_upper_end`. Returns whether any of them links a template here, which may then join
    /// the group.
    pub(crate) fn offer(&mut self, pairs: &PairEnd, ordinal: u64, via_upper_end: bool) -> bool {
        self.seal();
        let tolerance = self.tolerance();
        let (mut matches, mut scratch) = (Vec::new(), Vec::new());
        let mut any = false;
        for copy in &mut self.umis {
            matches.clear();
            pairs.table(copy.table).matches(&copy.umi, &mut matches, &mut scratch);
            for &Match { distance, payload: (id, r1_strand), count } in &matches {
                if tolerance.links(distance, count, copy.count) {
                    let paired_strands = pairs.strands_with_pairs((id, r1_strand));
                    let target = Target { ordinal, via_upper_end, id, r1_strand };
                    let nearest = Nearest { distance, target: Some(target), paired_strands };
                    Nearest::merge(&mut copy.nearest, nearest);
                    any = true;
                }
            }
        }
        any
    }

    /// Runs the rounds after the first, and gives each template's outcome, in the order they were
    /// pushed.
    pub(crate) fn decide(mut self) -> impl Iterator<Item = Outcome> {
        self.seal();
        self.follow_chains();
        let Self { umis, members, .. } = self;
        members.into_iter().map(move |member| {
            let Some((index, is_r2)) = member else { return Outcome::NoMatch };
            let umi = &umis[index as usize];
            let Some(Nearest { target, paired_strands, .. }) = umi.nearest else {
                return Outcome::NoMatch;
            };
            let strand_has_pair = paired_strands[usize::from(is_r2)];
            match target {
                None => Outcome::Ambiguous { strand_has_pair },
                Some(Target { ordinal, via_upper_end, id, r1_strand }) => {
                    // The strand is that of the template's own read number in the molecule,
                    // whatever UMI it was reached through.
                    let strand = if is_r2 { opposite(r1_strand) } else { r1_strand };
                    let molecule = molecule(id, strand);
                    Outcome::Joined {
                        ordinal,
                        via_upper_end,
                        molecule,
                        chained: umi.chained,
                        strand_has_pair,
                    }
                }
            }
        })
    }

    /// Rounds 2 and later: decides the UMIs linked by one decided in the round before, until a
    /// round decides none.
    fn follow_chains(&mut self) {
        let index_of = |i: usize| u32::try_from(i).expect("fewer than 2^32 UMIs at one end");
        let mut decided: Vec<usize> =
            (0..self.umis.len()).filter(|&i| self.umis[i].nearest.is_some()).collect();
        if decided.is_empty() || decided.len() == self.umis.len() {
            return;
        }
        let tolerance = self.tolerance();
        let mut open = [EndUmis::new(tolerance), EndUmis::new(tolerance)];
        for (i, umi) in self.umis.iter().enumerate().filter(|(_, umi)| umi.nearest.is_none()) {
            open[umi.table].push(&umi.umi, index_of(i));
        }
        open.iter_mut().for_each(EndUmis::finish);
        let (mut matches, mut scratch) = (Vec::new(), Vec::new());
        // What this round reached each UMI from, kept apart until the round ends.
        let mut reached: Vec<Option<Nearest>> = vec![None; self.umis.len()];
        while !decided.is_empty() {
            let mut next = Vec::new();
            for parent in decided {
                let parent = &self.umis[parent];
                let Some(from) = parent.nearest else { continue };
                matches.clear();
                open[parent.table].matches(&parent.umi, &mut matches, &mut scratch);
                for &Match { distance, payload, .. } in &matches {
                    let child = payload as usize;
                    if self.umis[child].nearest.is_none()
                        && tolerance.links(distance, parent.count, self.umis[child].count)
                    {
                        if reached[child].is_none() {
                            next.push(child);
                        }
                        Nearest::merge(&mut reached[child], Nearest { distance, ..from });
                    }
                }
            }
            for &child in &next {
                self.umis[child].nearest = reached[child].take();
                self.umis[child].chained = true;
            }
            decided = next;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assigner::Strategy;
    use crate::half_mapped::EndEntries;
    use crate::half_mapped::tests::{half, reader_within};
    use fgumi_raw_bam::SamTag;
    use rstest::rstest;

    use Got::{Ambiguous, Chained, Joined, NoMatch};
    use MoleculeId::{PairedA, PairedB, Single};
    use Strategy::{Adjacency, Edit, Identity, Paired};

    /// An [`Outcome`] without where the group was offered.
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    enum Got {
        Joined(MoleculeId),
        /// Joined through another half-mapped UMI.
        Chained(MoleculeId),
        Ambiguous,
        NoMatch,
    }

    /// A UMI of the pairs at the end: its tag value read by R1, its molecule, and how many of the
    /// molecule's pairs carry it. Every pair has R1 at the end.
    type PairUmi<'a> = (&'a str, MoleculeId, usize);

    /// A UMI of the half-mapped templates at the end: its tag value, whether R2 is the mapped
    /// read, and how many carry it.
    type HalfUmi<'a> = (&'a str, bool, usize);

    fn entries(pairs: &[PairUmi]) -> EndEntries {
        let entry = |&(umi, mi, count): &PairUmi| {
            let (id, strand) = super::super::id_and_strand(mi).unwrap();
            vec![(false, half(0, 1, false, umi, false).umi, id, strand); count]
        };
        EndEntries { entries: pairs.iter().flat_map(entry).collect() }
    }

    /// What each of `halves` gets when `groups` are offered in turn.
    fn resolve(groups: &[&[PairUmi]], halves: &[HalfUmi], reader: EndReader) -> Vec<Got> {
        let mut copies = EndCopies::new(reader);
        for &(umi, is_r2, count) in halves {
            for _ in 0..count {
                copies.push(Some(&half(0, 1, false, umi, is_r2)));
            }
        }
        for (ordinal, pairs) in (0..).zip(groups) {
            copies.offer(&PairEnd::from_entries(&entries(pairs), reader), ordinal, false);
        }
        let got: Vec<Got> = copies
            .decide()
            .map(|outcome| match outcome {
                Outcome::Joined { molecule, chained: false, .. } => Joined(molecule),
                Outcome::Joined { molecule, chained: true, .. } => Chained(molecule),
                Outcome::Ambiguous { .. } => Ambiguous,
                Outcome::NoMatch => NoMatch,
            })
            .collect();
        // Every template with the same UMI gets the same outcome.
        let mut rest = got.as_slice();
        halves
            .iter()
            .map(|&(umi, _, count)| {
                let (these, after) = rest.split_at(count);
                rest = after;
                assert!(these.iter().all(|got| *got == these[0]), "{umi}: {these:?}");
                these[0]
            })
            .collect()
    }

    /// The definition, case by case, at one end with one group of pairs.
    #[rstest]
    #[case::exact(Identity, 0, &[("AAAA", Single(1), 1)], &[("AAAA", false, 1)], &[Joined(Single(1))])]
    #[case::exact_ignores_counts(
        Adjacency, 1, &[("AAAA", Single(1), 1)], &[("AAAA", false, 40)], &[Joined(Single(1))]
    )]
    #[case::identity_links_nothing_else(
        Identity, 0, &[("AAAA", Single(1), 9)], &[("AAAT", false, 1)], &[NoMatch]
    )]
    #[case::one_edit(
        Adjacency, 1, &[("AAAA", Single(1), 1)], &[("AAAT", false, 1)], &[Joined(Single(1))]
    )]
    #[case::outnumbering_its_parent(
        Adjacency, 1, &[("AAAA", Single(1), 1)], &[("AAAT", false, 2)], &[NoMatch]
    )]
    #[case::outnumbering_under_edit(
        Edit, 1, &[("AAAA", Single(1), 1)], &[("AAAT", false, 2)], &[Joined(Single(1))]
    )]
    #[case::enough_pairs(
        Adjacency, 1, &[("AAAA", Single(1), 3)], &[("AAAT", false, 2)], &[Joined(Single(1))]
    )]
    #[case::counts_are_per_umi_not_per_molecule(
        Adjacency, 1,
        &[("AAAA", Single(1), 1), ("CAAA", Single(1), 1)], &[("AAAT", false, 2)], &[NoMatch]
    )]
    #[case::chain_of_two(
        Adjacency, 1,
        &[("AAAA", Single(1), 1)], &[("AATT", false, 1), ("AAAT", false, 1)],
        &[Chained(Single(1)), Joined(Single(1))]
    )]
    #[case::chain_of_three(
        Edit, 1,
        &[("AAAA", Single(1), 1)],
        &[("ATTT", false, 1), ("AATT", false, 1), ("AAAT", false, 1)],
        &[Chained(Single(1)), Chained(Single(1)), Joined(Single(1))]
    )]
    #[case::chain_stops_where_the_child_is_larger(
        Adjacency, 1,
        &[("AAAA", Single(1), 1)], &[("AATT", false, 3), ("AAAT", false, 1)],
        &[NoMatch, Joined(Single(1))]
    )]
    #[case::copies_of_the_pair_umi_are_parents(
        Adjacency, 1,
        &[("AAAA", Single(1), 1)], &[("AAAA", false, 40), ("AAAT", false, 3)],
        &[Joined(Single(1)), Chained(Single(1))]
    )]
    #[case::tie(
        Adjacency, 1,
        &[("AAAA", Single(1), 1), ("AATT", Single(2), 1)], &[("AAAT", false, 1)], &[Ambiguous]
    )]
    #[case::closer_wins(
        Adjacency, 2,
        &[("AAAA", Single(1), 1), ("ATTT", Single(2), 1)], &[("AAAT", false, 1)],
        &[Joined(Single(1))]
    )]
    #[case::two_umis_of_one_molecule_do_not_tie(
        Adjacency, 1,
        &[("AAAA", Single(1), 1), ("AATT", Single(1), 1)], &[("AAAT", false, 1)],
        &[Joined(Single(1))]
    )]
    #[case::reached_only_through_an_ambiguous_umi(
        Adjacency, 1,
        &[("AAAA", Single(1), 1), ("AATT", Single(2), 1)],
        &[("AAAT", false, 1), ("CAAT", false, 1)], &[Ambiguous, Ambiguous]
    )]
    #[case::chains_of_two_molecules_meet(
        Adjacency, 1,
        &[("AAAA", Single(1), 1), ("TTTA", Single(2), 1)],
        &[("CAAA", false, 1), ("CTTA", false, 1), ("CATA", false, 1)],
        &[Joined(Single(1)), Joined(Single(2)), Ambiguous]
    )]
    #[case::a_tie_stands_beside_a_closer_chain(
        Edit, 2,
        &[("AAAA", Single(1), 1), ("TTTT", Single(2), 1)],
        &[("AATT", false, 1), ("AAAT", false, 1)], &[Ambiguous, Joined(Single(1))]
    )]
    #[case::by_read_number(
        Adjacency, 1,
        &[("AAAA", Single(1), 1)], &[("AAAA", true, 1), ("AAAT", false, 1)],
        &[NoMatch, Joined(Single(1))]
    )]
    #[case::paired_same_strand(
        Paired, 1, &[("AA-CC", PairedA(1), 1)], &[("AA-CC", false, 1)], &[Joined(PairedA(1))]
    )]
    #[case::paired_other_strand(
        Paired, 1, &[("AA-CC", PairedA(1), 1)], &[("CC-AA", true, 1)], &[Joined(PairedB(1))]
    )]
    #[case::paired_other_strand_through_a_chain(
        Paired, 1,
        &[("AA-CC", PairedA(1), 1)], &[("GC-AT", true, 1), ("AT-CC", false, 1)],
        &[Chained(PairedB(1)), Joined(PairedA(1))]
    )]
    #[case::three_segments(
        Adjacency, 1,
        &[("AA-CC-GG", Single(1), 1)], &[("AA-CC-GT", false, 1), ("AAC-C-GG", false, 1)],
        &[Joined(Single(1)), NoMatch]
    )]
    #[case::other_length(
        Adjacency, 1, &[("AAAAA", Single(1), 9)], &[("AAAA", false, 1)], &[NoMatch]
    )]
    fn definition(
        #[case] strategy: Strategy,
        #[case] edits: u32,
        #[case] pairs: &[PairUmi],
        #[case] halves: &[HalfUmi],
        #[case] expected: &[Got],
    ) {
        assert_eq!(resolve(&[pairs], halves, reader_within(strategy, edits)), expected);
    }

    /// Under `--min-umi-length` UMIs of different lengths are compared over the shorter.
    #[rstest]
    #[case::exact_over_the_shorter("ACGTAC", "ACGT", Joined(Single(1)))]
    #[case::one_edit("ACGTAC", "ACGA", Joined(Single(1)))]
    #[case::two_edits("ACGTAC", "ACCA", NoMatch)]
    fn lengths_may_differ_with_a_minimum(
        #[case] pair: &str,
        #[case] copy: &str,
        #[case] expected: Got,
    ) {
        let reader = EndReader::for_strategy(*SamTag::RX, false, Adjacency, 1, Some(4));
        assert_eq!(resolve(&[&[(pair, Single(1), 1)]], &[(copy, false, 1)], reader), [expected]);
    }

    /// Molecule ids are local to a group: the same id in two groups is two molecules, unless
    /// one is closer.
    #[rstest]
    #[case::as_close("AAAA", "AAAA", Ambiguous)]
    #[case::first_closer("AAAA", "AAAT", Joined(Single(1)))]
    #[case::second_closer("AAAT", "AAAA", Joined(Single(1)))]
    fn ids_are_local_to_a_group(#[case] first: &str, #[case] second: &str, #[case] expected: Got) {
        let groups: [&[PairUmi]; 2] = [&[(first, Single(1), 1)], &[(second, Single(1), 1)]];
        let got = resolve(&groups, &[("AAAA", false, 1)], reader_within(Adjacency, 1));
        assert_eq!(got, [expected]);
    }

    /// A small generator, the same on every run.
    struct Random(u64);

    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 33) as usize % n
        }

        /// `seed` with up to `edits` bases changed.
        fn near(&mut self, seed: &str, edits: usize) -> String {
            let mut umi = seed.as_bytes().to_vec();
            for _ in 0..self.below(edits + 1) {
                let at = self.below(umi.len());
                umi[at] = b"ACGT"[self.below(4)];
            }
            String::from_utf8(umi).unwrap()
        }

        fn shuffle<T>(&mut self, items: &mut [T]) {
            for i in (1..items.len()).rev() {
                items.swap(i, self.below(i + 1));
            }
        }
    }

    /// At random ends with two or three molecules within a few edits, a template's outcome is the
    /// same whatever the order of the templates and of the groups.
    #[rstest]
    fn order_changes_nothing(
        #[values(Identity, Edit, Adjacency)] strategy: Strategy,
        #[values(1, 2)] edits: u32,
    ) {
        let reader = reader_within(strategy, if strategy == Identity { 0 } else { edits });
        let mut random = Random(u64::from(edits) + 5);
        let (mut joined, mut chained) = (0, 0);
        for _ in 0..200 {
            let molecules = 2 + random.below(2);
            let mut groups: Vec<(u64, EndEntries)> = (0..molecules)
                .map(|ordinal| {
                    let umi = random.near("AAAAAA", 6);
                    let count = 1 + random.below(4);
                    let pairs = [(umi.as_str(), Single(3), count)];
                    (u64::try_from(ordinal).unwrap(), entries(&pairs))
                })
                .collect();
            let mut halves: Vec<String> = (0..12).map(|_| random.near("AAAAAA", 6)).collect();
            let mut runs = Vec::new();
            for _ in 0..3 {
                let mut copies = EndCopies::new(reader);
                for umi in &halves {
                    copies.push(Some(&half(0, 1, false, umi, false)));
                }
                for (ordinal, pairs) in &groups {
                    copies.offer(&PairEnd::from_entries(pairs, reader), *ordinal, false);
                }
                let outcomes: Vec<Outcome> = copies.decide().collect();
                for outcome in &outcomes {
                    joined += usize::from(matches!(outcome, Outcome::Joined { .. }));
                    chained +=
                        usize::from(matches!(outcome, Outcome::Joined { chained: true, .. }));
                }
                let mut run: Vec<_> = halves
                    .iter()
                    .cloned()
                    .zip(outcomes.iter().map(|outcome| format!("{outcome:?}")))
                    .collect();
                run.sort_unstable();
                runs.push(run);
                random.shuffle(&mut halves);
                random.shuffle(&mut groups);
            }
            assert!(runs.windows(2).all(|pair| pair[0] == pair[1]), "{runs:?}");
        }
        assert!(joined > 0);
        assert_eq!(chained > 0, strategy != Identity);
    }

    /// If the half-mapped templates at an end were pairs, the assigner would put in the molecule of
    /// its most abundant UMI exactly those the definition calls its copies.
    #[rstest]
    fn copies_are_what_the_assigner_would_group(
        #[values(Identity, Edit, Adjacency)] strategy: Strategy,
        #[values(1, 2)] edits: u32,
    ) {
        let edits = if strategy == Identity { 0 } else { edits };
        let reader = reader_within(strategy, edits);
        let mut random = Random(u64::from(edits) + 11);
        let mut copied = 0;
        for _ in 0..300 {
            let seed = "ACGTAC";
            // More pairs than all the others together, so every chain starts from their UMI.
            let pairs = 30;
            let halves: Vec<String> = (0..12).map(|_| random.near(seed, 5)).collect();
            let halves_with_count: Vec<HalfUmi> =
                halves.iter().map(|umi| (umi.as_str(), false, 1)).collect();
            let got = resolve(&[&[(seed, Single(1), pairs)]], &halves_with_count, reader);
            let mut umis = vec![seed.to_owned(); pairs];
            umis.extend(halves.iter().cloned());
            let assigned = strategy.new_assigner(edits).assign(&umis).unwrap();
            for (i, got) in got.iter().enumerate() {
                let copy = matches!(got, Joined(_) | Chained(_));
                assert_eq!(copy, assigned[pairs + i] == assigned[0], "{}: {halves:?}", halves[i]);
                copied += usize::from(copy);
            }
        }
        assert!(copied > 0);
    }

    /// Offered only the group its members joined, with those members in it, an end gives every one
    /// of them its molecule again: `group` run on its own output changes nothing.
    #[rstest]
    fn a_rerun_on_the_joined_group_changes_nothing(#[values(Edit, Adjacency)] strategy: Strategy) {
        let reader = reader_within(strategy, 1);
        let mut random = Random(29);
        let mut kept = 0;
        for _ in 0..200 {
            let groups: Vec<(String, usize)> =
                (0..2).map(|_| (random.near("AAAAAA", 6), 1 + random.below(3))).collect();
            let halves: Vec<String> = (0..12).map(|_| random.near("AAAAAA", 6)).collect();
            let decide = |offered: &[(u64, &(String, usize))], halves: &[&String]| {
                let mut copies = EndCopies::new(reader);
                for umi in halves {
                    copies.push(Some(&half(0, 1, false, umi, false)));
                }
                for (ordinal, (umi, count)) in offered {
                    let pairs = entries(&[(umi.as_str(), Single(1), *count)]);
                    copies.offer(&PairEnd::from_entries(&pairs, reader), *ordinal, false);
                }
                copies.decide().collect::<Vec<Outcome>>()
            };
            let offered: Vec<(u64, &(String, usize))> = (0..).zip(&groups).collect();
            let all: Vec<&String> = halves.iter().collect();
            let first = decide(&offered, &all);
            for one in &offered {
                let joined = |outcome: &Outcome| matches!(outcome, Outcome::Joined { ordinal, .. } if *ordinal == one.0);
                let (mine, before): (Vec<&String>, Vec<Outcome>) = all
                    .iter()
                    .zip(&first)
                    .filter(|(_, o)| joined(o))
                    .map(|(&u, &o)| (u, o))
                    .unzip();
                assert_eq!(decide(&[*one], &mine), before);
                kept += mine.len();
            }
        }
        assert!(kept > 0);
    }
}

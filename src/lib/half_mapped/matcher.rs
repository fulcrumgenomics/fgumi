//! The rule that matches a half-mapped template to the ends of fully mapped pairs.
//!
//! A UMI is compared whole, the way the read at an end reads it ([`write_whole`]): a two-segment
//! UMI is the segment read with that read, a dash, then the other segment. Two ends match when
//! their whole UMIs are within `--edits` of each other ([`Tolerance::distance`]). Of two matches,
//! the closer under `--strategy paired` is the one closer in the segment of the end, then in the
//! whole UMI; under any other strategy it is the one closer in the whole UMI, since only `paired`
//! says the segments are those read with R1 and R2 ([`Distance`]). A match links a template to
//! what it matches if it also passes the assigner's count test, where the strategy has one
//! ([`Tolerance::links`]). [`EndUmis`] holds the distinct UMIs at one end, each with its count, and
//! finds those that match a UMI; the half-mapped join finds its matches through it.
//!
//! An end with many UMIs is indexed, so that a lookup compares only the UMIs that can match. With
//! `k` edits, each UMI is cut into `k + 1` pieces: two UMIs within `k` edits differ in at most `k`
//! pieces, so they are equal in at least one. A lookup compares only the UMIs that share a piece
//! with it (and those too short to cut), and finds exactly the UMIs that comparing every one would.
//!
//! The assigners' own index of this kind (`fgumi_umi::assigner::NgramIndex`) is not used: it
//! takes UMIs of A, C, G and T only, all of one length and at most 16 bases a piece, where a whole
//! UMI here has its dashes, may be longer, and under `--min-umi-length` varies in length.

use fgumi_umi::assigner::max_child_count;

/// Fewest UMIs at an end for it to be indexed; fewer are compared one by one.
const MIN_INDEXED: usize = 32;

/// How far apart the UMIs of two ends are, closer first in the order of the fields: the bases that
/// differ in the segment of the end (the segment read with the end's read), then in the whole UMI.
/// The segment is counted only under `--strategy paired` ([`Tolerance::segment_first`]). Under any
/// other strategy, and for a UMI that is not of two segments (one, three or more, or read whole
/// under `--min-umi-length`), the segment is the whole UMI, so the two are equal and only the
/// whole UMI ranks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct Distance {
    /// The bases that differ in the segment of the end.
    pub(crate) segment: u32,
    /// The bases that differ in the whole UMI, the segment of the end included.
    pub(crate) whole: u32,
}

/// How the whole UMIs of two ends are compared (`--edits`, `--min-umi-length`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Tolerance {
    /// The most bases that may differ.
    pub(crate) edits: u32,
    /// `--min-umi-length`: the UMIs are whole, without dashes, and compared over the length of the
    /// shorter one.
    pub(crate) min_len: Option<usize>,
    /// Whether the segment of the end ranks first (`--strategy paired`, whose UMI segments are
    /// read with R1 and R2); otherwise a [`Distance`]'s segment is its whole UMI.
    pub(crate) segment_first: bool,
    /// Whether a UMI links another only if it is enough more abundant (`--strategy adjacency` and
    /// `paired`).
    pub(crate) counted: bool,
}

impl Tolerance {
    /// Whether a UMI seen `parent` times links one seen `child` times, `distance` from it: always
    /// if they are equal, and otherwise, under a strategy that counts, if the assigner would make
    /// the second a child of the first ([`max_child_count`]).
    pub(crate) fn links(self, distance: Distance, parent: usize, child: usize) -> bool {
        distance.whole == 0 || !self.counted || child <= max_child_count(parent)
    }

    /// How far apart two whole UMIs are, as [`write_whole`] writes them, if their whole UMIs differ
    /// by no more than the edits. Their dashes must be in the same places, and they must be of the
    /// same length unless under `--min-umi-length`, when only as many bases as the shorter has are
    /// compared. With [`Self::segment_first`], the segment of the end is the bases before the dash
    /// of a UMI with one dash, and any other UMI is its own segment; without it, every UMI is its
    /// own segment.
    pub(crate) fn distance(self, a: &[u8], b: &[u8]) -> Option<Distance> {
        if a.len() != b.len() && self.min_len.is_none() {
            return None;
        }
        let mut whole = 0u32;
        let mut segment = None;
        let mut dashes = 0usize;
        for (x, y) in a.iter().zip(b) {
            if *x == b'-' && *y == b'-' {
                segment.get_or_insert(whole);
                dashes += 1;
            } else if x != y {
                if *x == b'-' || *y == b'-' || whole == self.edits {
                    return None;
                }
                whole += 1;
            }
        }
        let segment = segment.filter(|_| self.segment_first && dashes == 1).unwrap_or(whole);
        Some(Distance { segment, whole })
    }

    /// The number of pieces a UMI is cut into: one more than the edits.
    fn pieces(self) -> usize {
        usize::try_from(self.edits).map_or(usize::MAX, |edits| edits.saturating_add(1))
    }

    /// The bases of `umi` that are cut into pieces: all of them, or under `--min-umi-length` the
    /// first `min_len`, which any two UMIs compared both have. `None` if `umi` is shorter than
    /// that, or than the number of pieces.
    fn cut(self, umi: &[u8]) -> Option<&[u8]> {
        let len = self.min_len.unwrap_or(umi.len());
        (umi.len() >= len && len >= self.pieces()).then(|| &umi[..len])
    }

    /// The key of each piece of `umi`, or `None` if it is not cut: a hash of the length that was
    /// cut, the number of the piece and its bases. Two UMIs within the edits have a key in common,
    /// if both are cut. Keys of pieces that differ may collide; that only costs a comparison, and
    /// the keys never reach the output.
    fn piece_keys(self, umi: &[u8]) -> Option<impl Iterator<Item = u64> + '_> {
        let cut = self.cut(umi)?;
        let pieces = self.pieces();
        let state = crate::hashing::deterministic_state();
        Some((0..pieces).map(move |piece| {
            let (start, end) = (piece * cut.len() / pieces, (piece + 1) * cut.len() / pieces);
            state.hash_one((cut.len(), piece, &cut[start..end]))
        }))
    }
}

/// Writes the whole UMI of an end, uppercase, to `out`: `own`, the segment read with the end's
/// read (or the whole UMI), then a dash and `other`, the segment read with the other read, if the
/// UMI has two segments.
pub(crate) fn write_whole(own: &[u8], other: Option<&[u8]>, out: &mut Vec<u8>) {
    out.extend(own.iter().map(u8::to_ascii_uppercase));
    if let Some(other) = other {
        out.push(b'-');
        out.extend(other.iter().map(u8::to_ascii_uppercase));
    }
}

/// A UMI at one end, and what it was read from.
#[derive(Debug)]
struct Entry<P> {
    /// Where its bases are in [`EndUmis::bytes`].
    start: u32,
    len: u32,
    payload: P,
    /// How many times it was added with this payload.
    count: usize,
}

impl<P> Entry<P> {
    fn umi<'a>(&self, bytes: &'a [u8]) -> &'a [u8] {
        &bytes[self.start as usize..(self.start + self.len) as usize]
    }
}

/// A UMI [`EndUmis::matches`] finds: how far it is, its payload and its count.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Match<P> {
    pub(crate) distance: Distance,
    pub(crate) payload: P,
    pub(crate) count: usize,
}

/// The distinct whole UMIs at one end, each with a payload (the molecule it was read from) and the
/// number of times it was added.
///
/// Add them with [`EndUmis::push`], then call [`EndUmis::finish`] once before
/// [`EndUmis::matches`]. [`EndUmis::finish`] indexes them if there are many (see the module
/// documentation).
#[derive(Debug)]
pub(crate) struct EndUmis<P> {
    tolerance: Tolerance,
    /// The UMIs' bases, one after another.
    bytes: Vec<u8>,
    /// Each UMI and payload; in that order, and distinct, once finished.
    entries: Vec<Entry<P>>,
    /// Whether the UMIs are indexed.
    indexed: bool,
    /// The key of each piece of each UMI that is cut, and the UMI's index in `entries`, in order.
    keys: Vec<(u64, u32)>,
    /// The indices of the UMIs too short to cut, compared with every UMI looked up.
    uncut: Vec<u32>,
}

impl<P: Copy + Ord> EndUmis<P> {
    pub(crate) fn new(tolerance: Tolerance) -> Self {
        Self {
            tolerance,
            bytes: Vec::new(),
            entries: Vec::new(),
            indexed: false,
            keys: Vec::new(),
            uncut: Vec::new(),
        }
    }

    /// Adds `umi`, a whole UMI as [`write_whole`] writes it, with `payload`.
    pub(crate) fn push(&mut self, umi: &[u8], payload: P) {
        let start = u32::try_from(self.bytes.len()).expect("UMIs at one end fit in 4 GiB");
        let len = u32::try_from(umi.len()).expect("a UMI fits in 4 GiB");
        self.bytes.extend_from_slice(umi);
        self.entries.push(Entry { start, len, payload, count: 1 });
    }

    /// Counts and keeps one of each UMI and payload, and indexes them if there are many.
    pub(crate) fn finish(&mut self) {
        let bytes = &self.bytes;
        self.entries.sort_unstable_by(|a, b| {
            a.umi(bytes).cmp(b.umi(bytes)).then(a.payload.cmp(&b.payload))
        });
        self.entries.dedup_by(|next, kept| {
            let same = next.payload == kept.payload && next.umi(bytes) == kept.umi(bytes);
            if same {
                kept.count += next.count;
            }
            same
        });
        let mut compact = Vec::with_capacity(self.entries.iter().map(|e| e.len as usize).sum());
        for entry in &mut self.entries {
            let start = compact.len();
            compact.extend_from_slice(entry.umi(bytes));
            entry.start = u32::try_from(start).expect("UMIs at one end fit in 4 GiB");
        }
        self.bytes = compact;
        if self.entries.len() >= MIN_INDEXED {
            self.index();
        }
    }

    fn index(&mut self) {
        let mut keys = Vec::new();
        let mut uncut = Vec::new();
        for index in 0..self.entries.len() {
            let position = u32::try_from(index).expect("UMIs at one end fit in 4 GiB");
            match self.tolerance.piece_keys(self.umi(index)) {
                Some(pieces) => keys.extend(pieces.map(|key| (key, position))),
                None => uncut.push(position),
            }
        }
        keys.sort_unstable();
        (self.keys, self.uncut, self.indexed) = (keys, uncut, true);
    }

    fn umi(&self, index: usize) -> &[u8] {
        self.entries[index].umi(&self.bytes)
    }

    /// Adds to `found` each UMI within the edits of `umi`, in the order of the UMIs. `scratch` is working space, reused across calls.
    pub(crate) fn matches(&self, umi: &[u8], found: &mut Vec<Match<P>>, scratch: &mut Vec<u32>) {
        let mut compare = |index: usize| {
            if let Some(distance) = self.tolerance.distance(umi, self.umi(index)) {
                let Entry { payload, count, .. } = self.entries[index];
                found.push(Match { distance, payload, count });
            }
        };
        let Some(pieces) = self.tolerance.piece_keys(umi).filter(|_| self.indexed) else {
            (0..self.entries.len()).for_each(compare);
            return;
        };
        scratch.clear();
        scratch.extend_from_slice(&self.uncut);
        for key in pieces {
            let start = self.keys.partition_point(|&(other, _)| other < key);
            let same = self.keys[start..].iter().take_while(|&&(other, _)| other == key);
            scratch.extend(same.map(|&(_, index)| index));
        }
        scratch.sort_unstable();
        scratch.dedup();
        for &index in scratch.iter() {
            compare(index as usize);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;
    use std::cmp::Ordering;

    /// Whole UMIs are compared base by base, with their dashes in the same places. Under `paired`
    /// (segment first), the segment of the end is the bases before the dash of a two-segment UMI,
    /// and otherwise the whole UMI.
    #[rstest]
    #[case::same(b"ACGT", b"ACGT", 0, None, Some((0, 0)))]
    #[case::every_base_differs(b"AAAA", b"TTTT", 3, None, None)]
    #[case::within_edits(b"AAAA", b"CATA", 2, None, Some((2, 2)))]
    #[case::beyond_edits(b"AAAA", b"CATA", 1, None, None)]
    #[case::longer(b"ACG", b"ACGA", 1, None, None)]
    #[case::truncated(b"ACG", b"ACGA", 0, Some(3), Some((0, 0)))]
    #[case::truncated_mismatch(b"ACT", b"ACGA", 0, Some(3), None)]
    #[case::truncated_segment_is_whole(b"AAACCC", b"AATCCGA", 2, Some(6), Some((2, 2)))]
    #[case::two_segments(b"AAA-CCC", b"AAT-CCG", 2, None, Some((1, 2)))]
    #[case::two_segments_end_segment_only(b"AAA-CCC", b"ATT-CCC", 2, None, Some((2, 2)))]
    #[case::two_segments_other_segment_only(b"AAA-CCC", b"AAA-GCG", 2, None, Some((0, 2)))]
    #[case::two_segments_beyond_edits(b"AAA-CCC", b"AAT-CGG", 2, None, None)]
    #[case::three_segments(b"AA-CC-GG", b"AT-CC-GT", 2, None, Some((2, 2)))]
    #[case::dash_moved(b"AAA-CCCC", b"AAAC-CCC", 4, None, None)]
    #[case::unbounded(b"AAAA", b"TTTT", u32::MAX, None, Some((4, 4)))]
    fn distance_cases(
        #[case] a: &[u8],
        #[case] b: &[u8],
        #[case] edits: u32,
        #[case] min_len: Option<usize>,
        #[case] expected: Option<(u32, u32)>,
    ) {
        let tolerance = Tolerance { edits, min_len, segment_first: true, counted: false };
        let expected = expected.map(|(segment, whole)| Distance { segment, whole });
        assert_eq!(tolerance.distance(a, b), expected);
        assert_eq!(tolerance.distance(b, a), expected, "symmetric");
    }

    /// The segment of the end counts only under `paired`: under any other strategy its distance is
    /// that of the whole UMI, whose matches are the same.
    #[rstest]
    #[case::paired_end_segment_differs(true, b"AAA-CCC", b"AAT-CCG", Some((1, 2)))]
    #[case::paired_other_segment_differs(true, b"AAA-CCC", b"AAA-GCG", Some((0, 2)))]
    #[case::edit_end_segment_differs(false, b"AAA-CCC", b"AAT-CCG", Some((2, 2)))]
    #[case::edit_other_segment_differs(false, b"AAA-CCC", b"AAA-GCG", Some((2, 2)))]
    #[case::edit_beyond_edits(false, b"AAA-CCC", b"AAT-CGG", None)]
    #[case::edit_one_segment(false, b"AAAC", b"AATC", Some((1, 1)))]
    fn the_segment_counts_only_under_paired(
        #[case] segment_first: bool,
        #[case] a: &[u8],
        #[case] b: &[u8],
        #[case] expected: Option<(u32, u32)>,
    ) {
        let tolerance = Tolerance { edits: 2, min_len: None, segment_first, counted: false };
        let expected = expected.map(|(segment, whole)| Distance { segment, whole });
        assert_eq!(tolerance.distance(a, b), expected);
        assert_eq!(tolerance.distance(b, a), expected, "symmetric");
    }

    /// Of two UMIs within the edits of `umi`, which is closer to it: under `paired` the one closer
    /// in the segment of the end, then in the whole UMI; under any other strategy the one closer
    /// in the whole UMI, so that one as close in the whole UMI is a tie. `near` is a distance of
    /// (0, 2) or (0, 1) from `umi`, `far` one of (1, 1).
    #[rstest]
    #[case::segment_against_whole_paired(true, b"AAA-CCC", b"AAA-GGC", b"AAT-CCC", Ordering::Less)]
    #[case::segment_against_whole_edit(
        false,
        b"AAA-CCC",
        b"AAA-GGC",
        b"AAT-CCC",
        Ordering::Greater
    )]
    #[case::same_whole_paired(true, b"AAA-CCC", b"AAA-CCG", b"AAT-CCC", Ordering::Less)]
    #[case::same_whole_edit(false, b"AAA-CCC", b"AAA-CCG", b"AAT-CCC", Ordering::Equal)]
    fn the_closer_of_two_matches(
        #[case] segment_first: bool,
        #[case] umi: &[u8],
        #[case] near: &[u8],
        #[case] far: &[u8],
        #[case] expected: Ordering,
    ) {
        let tolerance = Tolerance { edits: 2, min_len: None, segment_first, counted: false };
        let distance = |other| tolerance.distance(umi, other).expect("within the edits");
        assert_eq!(distance(near).cmp(&distance(far)), expected);
    }

    /// Distances order by the segment of the end first, then by the whole UMI.
    #[rstest]
    #[case::segment_first((0, 2), (1, 1))]
    #[case::then_whole((0, 1), (0, 2))]
    fn distances_order_by_segment_then_whole(
        #[case] closer: (u32, u32),
        #[case] farther: (u32, u32),
    ) {
        let distance = |(segment, whole)| Distance { segment, whole };
        assert!(distance(closer) < distance(farther));
    }

    #[rstest]
    #[case::one_segment(b"acgt", None, b"ACGT")]
    #[case::two_segments(b"ACG", Some(b"tta".as_slice()), b"ACG-TTA")]
    #[case::empty(b"", None, b"")]
    fn write_whole_cases(
        #[case] own: &[u8],
        #[case] other: Option<&[u8]>,
        #[case] expected: &[u8],
    ) {
        let mut out = Vec::new();
        write_whole(own, other, &mut out);
        assert_eq!(out, expected);
    }

    /// A small generator of UMIs, the same on every run.
    struct Umis(u64);

    impl Umis {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 33) as usize % n
        }

        fn bases(&mut self, len: usize) -> Vec<u8> {
            (0..len).map(|_| b"ACGT"[self.below(4)]).collect()
        }

        /// One of `seeds` with up to three bases changed, and a dash after `dash` bases if any, so
        /// that many UMIs are within a few edits of each other.
        fn near(&mut self, seeds: &[Vec<u8>], dash: Option<usize>) -> Vec<u8> {
            let mut umi = seeds[self.below(seeds.len())].clone();
            for _ in 0..self.below(4) {
                let at = self.below(umi.len());
                umi[at] = b"ACGT"[self.below(4)];
            }
            if let Some(dash) = dash {
                umi.insert(dash, b'-');
            }
            umi
        }
    }

    /// An indexed end finds exactly the UMIs that comparing every one finds, in the same order.
    #[rstest]
    fn the_index_finds_what_comparing_every_umi_finds(
        #[values(0, 1, 2, 3, 12)] edits: u32,
        #[values(None, Some(6))] min_len: Option<usize>,
        #[values(None, Some(5))] dash: Option<usize>,
    ) {
        let tolerance = Tolerance { edits, min_len, segment_first: true, counted: false };
        let dash = dash.filter(|_| min_len.is_none());
        let mut umis = Umis(u64::from(edits) + 17);
        let seeds: Vec<Vec<u8>> = (0..3).map(|_| umis.bases(10)).collect();
        let mut ends = EndUmis::new(tolerance);
        for molecule in 0..400 {
            let mut umi = umis.near(&seeds, dash);
            if min_len.is_some() {
                umi.truncate(6 + umis.below(5));
            }
            ends.push(&umi, molecule % 50);
        }
        ends.push(b"ACG", 1);
        ends.finish();
        assert!(ends.indexed);
        let mut matched = 0;
        for _ in 0..200 {
            let mut umi = umis.near(&seeds, dash);
            if min_len.is_some() {
                umi.truncate(4 + umis.below(7));
            }
            let (mut found, mut expected) = (Vec::new(), Vec::new());
            ends.matches(&umi, &mut found, &mut Vec::new());
            ends.indexed = false;
            ends.matches(&umi, &mut expected, &mut Vec::new());
            ends.indexed = true;
            assert_eq!(found, expected, "{}", String::from_utf8_lossy(&umi));
            matched += found.len();
        }
        assert!(matched > 0);
    }

    /// A UMI links an equal one whatever the counts, and any other within the edits only as the
    /// assigner's count test allows, under a strategy that counts.
    #[rstest]
    #[case::equal(true, 0, 1, 40, true)]
    #[case::one_and_one(true, 1, 1, 1, true)]
    #[case::one_and_two(true, 1, 1, 2, false)]
    #[case::three_and_two(true, 1, 3, 2, true)]
    #[case::three_and_three(true, 1, 3, 3, false)]
    #[case::four_and_three(true, 2, 4, 3, true)]
    #[case::uncounted(false, 1, 1, 40, true)]
    fn links_cases(
        #[case] counted: bool,
        #[case] whole: u32,
        #[case] parent: usize,
        #[case] child: usize,
        #[case] expected: bool,
    ) {
        let tolerance = Tolerance { edits: 2, min_len: None, segment_first: false, counted };
        let distance = Distance { segment: whole, whole };
        assert_eq!(tolerance.links(distance, parent, child), expected);
    }

    /// Equal UMIs of one payload are kept once with their count; matches come in the order of the
    /// UMIs, then payloads.
    #[test]
    fn matches_are_distinct_and_in_order() {
        let tolerance = Tolerance { edits: 1, min_len: None, segment_first: true, counted: false };
        let mut ends = EndUmis::new(tolerance);
        for (umi, payload) in [("ACGT", 2), ("ACGA", 1), ("ACGT", 2), ("ACGT", 1), ("TTTT", 1)] {
            ends.push(umi.as_bytes(), payload);
        }
        ends.finish();
        assert_eq!(ends.entries.len(), 4);
        let mut found = Vec::new();
        ends.matches(b"ACGT", &mut found, &mut Vec::new());
        let exact = Distance { segment: 0, whole: 0 };
        let one_off = Distance { segment: 1, whole: 1 };
        let expected = [(one_off, 1, 1), (exact, 1, 1), (exact, 2, 2)]
            .map(|(distance, payload, count)| Match { distance, payload, count });
        assert_eq!(found, expected);
    }
}

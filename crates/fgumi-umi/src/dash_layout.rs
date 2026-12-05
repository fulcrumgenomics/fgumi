//! Where a UMI's dashes fall.
//!
//! The edit and adjacency assigners compare a non-paired UMI only with UMIs that have the same
//! [`DashLayout`]: the same length, with dashes at the same positions. That is the same as having
//! the same dash-delimited segment lengths, empty segments counted (the rule of
//! fulcrumgenomics/fgbio#1185, which released fgbio does not apply yet), so bases are never
//! compared across a segment boundary. UMIs with different layouts are never compared.
//!
//! The `BitEnc` encoding used for fast neighbour search drops dashes, so it cannot tell `ACG-TA`
//! from `ACGT-A`. A [`DashLayout`] records exactly what `BitEnc` drops (the string length and the
//! positions of the dashes). Within one layout the dashes sit at the same positions in every UMI,
//! so the bases alone identify a UMI and its string Hamming distance to another equals the
//! Hamming distance of their bases: `BitEnc` comparison is exact. A pool that mixes layouts is
//! assigned one layout at a time by the assigners (`assigner::assign_per_layout`).
//!
//! This module depends on nothing else in the crate; the assigners depend on it.

use fgumi_dna::BitEnc;

/// The string length of a UMI and the positions of its dashes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct DashLayout {
    /// Bit `i` is set iff byte `i` of the UMI is `-`.
    dashes: u64,
    /// The UMI's length in bytes.
    len: u8,
}

impl DashLayout {
    /// The longest UMI, in bytes, that has a layout.
    pub const MAX_LEN: usize = 64;

    /// The layout of `umi`, or `None` if it is longer than 64 bytes.
    ///
    /// Only `-` bytes are inspected, so the layout is the same for any case of `umi`. Bases are
    /// not validated.
    #[must_use]
    pub(crate) fn of(umi: &str) -> Option<Self> {
        let len = u8::try_from(umi.len()).ok().filter(|&len| usize::from(len) <= Self::MAX_LEN)?;
        let dashes = umi
            .bytes()
            .enumerate()
            .filter(|&(_, byte)| byte == b'-')
            .fold(0u64, |mask, (i, _)| mask | (1 << i));
        Some(Self { dashes, len })
    }
}

/// The encoding the edit and adjacency assigners group a non-paired UMI by, or `None` if they
/// cannot encode it and so group it only with identical UMIs: it holds a character other than a
/// base or `-`, more than [`BitEnc::MAX_BASES`] bases, or more than [`DashLayout::MAX_LEN`]
/// characters. Every edit/adjacency assigner decides encodability here, so the scan and the
/// pooled neighbour search cannot disagree on it.
#[must_use]
pub fn encode_single_umi(umi: &str) -> Option<BitEnc> {
    if umi.len() > DashLayout::MAX_LEN { None } else { BitEnc::from_umi_str(umi) }
}

/// Whether a sequence of encodable UMIs shares one [`DashLayout`], checked in O(dashes) per UMI
/// without building a layout for each.
///
/// This is a deliberate fast path, equivalent to comparing every UMI's [`DashLayout`] with the
/// first's: it allocates only once, for the first UMI's dash positions, and nothing per later
/// UMI, so single-layout pools (every real UMI kit) pay almost nothing for the check.
///
/// An encodable UMI holds only bases and dashes, so its dash count is its length minus its base
/// count. Two UMIs of the same length and dash count have the same layout iff every dash of the
/// first is a dash in the second. Only the first UMI's dash positions are recorded; each later
/// UMI is checked at those positions.
#[derive(Debug, Clone)]
pub(crate) struct UniformLayout {
    first: Option<(usize, Vec<usize>)>,
    uniform: bool,
}

impl Default for UniformLayout {
    fn default() -> Self {
        Self { first: None, uniform: true }
    }
}

impl UniformLayout {
    /// Record `umi`, an encodable UMI (as accepted by [`encode_single_umi`]) in either case.
    ///
    /// `bases` must be the number of bytes of `umi` that are not `-` (its `BitEnc` length). That
    /// is the caller's precondition, checked only in debug builds; the layout is not re-derived
    /// from `umi`, so a later UMI with a wrong `bases` and a dash where the first UMI has a base
    /// can be reported uniform. A `bases` that cannot be right (larger than `umi`, or not
    /// matching the first UMI's own dash count) makes the pool non-uniform.
    pub(crate) fn observe(&mut self, umi: &[u8], bases: usize) {
        debug_assert_eq!(
            bases,
            umi.iter().filter(|&&b| b != b'-').count(),
            "`bases` must be the UMI's non-`-` byte count"
        );
        if !self.uniform {
            return;
        }
        if self.first.is_none() {
            let dashes = umi.iter().enumerate().filter(|&(_, &b)| b == b'-').map(|(i, _)| i);
            self.first = Some((umi.len(), dashes.collect()));
        }
        if let Some(first) = &self.first {
            self.uniform = Self::fits(first, umi, bases);
        }
    }

    /// Whether `umi`, with `bases` bases, has the layout `first` (the first UMI's length and dash
    /// positions). A base count larger than the UMI, or not matching the dash count (a caller
    /// error), reads as not fitting. Separate from [`Self::observe`] so these guards can be
    /// tested in debug builds, where `observe`'s precondition check panics first.
    fn fits((len, dashes): &(usize, Vec<usize>), umi: &[u8], bases: usize) -> bool {
        umi.len() == *len
            && umi.len().checked_sub(bases) == Some(dashes.len())
            && dashes.iter().all(|&i| umi[i] == b'-')
    }

    /// Whether every UMI observed so far has the same layout.
    #[must_use]
    pub(crate) fn is_uniform(&self) -> bool {
        self.uniform
    }
}

/// Whether encodable UMIs, given as `(umi, bases)` pairs, all share one [`DashLayout`]: a fold
/// of [`UniformLayout::observe`] that stops at the first UMI out of layout.
///
/// Each `umi` may be in either case (only its length and `-` bytes are read), and `bases` must
/// be its base count, as from [`encode_single_umi`].
#[must_use]
pub(crate) fn has_uniform_dash_layout<'a, I>(umis: I) -> bool
where
    I: IntoIterator<Item = (&'a [u8], usize)>,
{
    let mut layout = UniformLayout::default();
    for (umi, bases) in umis {
        layout.observe(umi, bases);
        if !layout.is_uniform() {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::{DashLayout, UniformLayout, has_uniform_dash_layout};
    use rstest::rstest;

    /// `(umi, bases)` pairs with the true base count, as the assigners pass them.
    fn with_bases<'a>(umis: &'a [&'a str]) -> impl Iterator<Item = (&'a [u8], usize)> {
        umis.iter().map(|umi| (umi.as_bytes(), umi.bytes().filter(|&b| b != b'-').count()))
    }

    #[rstest]
    #[case::no_dash("ACGT", 4, 0b0000)]
    #[case::middle("AC-GT", 5, 0b00100)]
    #[case::trailing("ACGT-", 5, 0b10000)]
    #[case::all_dashes("---", 3, 0b111)]
    #[case::lowercase("ac-gt", 5, 0b00100)]
    fn of_records_length_and_dashes(#[case] umi: &str, #[case] len: usize, #[case] dashes: u64) {
        let layout = DashLayout::of(umi).expect("fits");
        assert_eq!(usize::from(layout.len), len);
        assert_eq!(layout.dashes, dashes);
    }

    #[rstest]
    #[case::at_limit(64, true)]
    #[case::over_limit(65, false)]
    fn of_limits_length(#[case] len: usize, #[case] fits: bool) {
        assert_eq!(DashLayout::of(&"-".repeat(len)).is_some(), fits);
    }

    /// A `bases` inconsistent with the UMI breaks the caller's precondition: debug builds panic,
    /// and release builds report the pool non-uniform rather than trusting it, whether the
    /// inconsistent UMI is the first or a later one.
    #[rstest]
    #[case::first_call_count_too_high(&[("AC-", 3), ("AC-", 2)])]
    #[case::first_call_count_too_low(&[("ACG", 2), ("ACG", 3)])]
    #[case::later_call_impossible_count(&[("AC", 2), ("AC", 3)])]
    #[cfg_attr(debug_assertions, should_panic(expected = "non-`-` byte count"))]
    fn uniform_layout_rejects_an_inconsistent_base_count(#[case] observed: &[(&str, usize)]) {
        let mut check = UniformLayout::default();
        for &(umi, bases) in observed {
            check.observe(umi.as_bytes(), bases);
        }
        assert!(!check.is_uniform());
    }

    /// The guards behind the release-build half of
    /// `uniform_layout_rejects_an_inconsistent_base_count`, run directly so debug builds (CI)
    /// exercise them too.
    #[rstest]
    #[case::first_call_count_too_high("AC-", 3, false)]
    #[case::first_call_count_too_low("ACG", 2, false)]
    #[case::impossible_count("AC", 3, false)]
    #[case::consistent("AC-", 2, true)]
    fn fits_rejects_an_inconsistent_base_count(
        #[case] umi: &str,
        #[case] bases: usize,
        #[case] expected: bool,
    ) {
        let first = (
            umi.len(),
            umi.bytes().enumerate().filter(|&(_, b)| b == b'-').map(|(i, _)| i).collect(),
        );
        assert_eq!(UniformLayout::fits(&first, umi.as_bytes(), bases), expected);
    }

    /// [`UniformLayout`] and [`has_uniform_dash_layout`] report whether encodable UMIs share one
    /// dash layout.
    #[rstest]
    #[case::empty(&[], true)]
    #[case::one(&["AC-GT"], true)]
    #[case::same_layout(&["AC-GT", "TT-AA", "GG-CC"], true)]
    #[case::no_dashes(&["ACGT", "TTAA"], true)]
    #[case::either_case(&["ac-gt", "TT-AA"], true)]
    #[case::dash_moves(&["AC-GT", "ACG-T"], false)]
    #[case::dash_vs_base(&["ACGT-A", "ACGTAA"], false)]
    #[case::extra_dash(&["A-C-GT", "AC-GTT"], false)]
    #[case::extra_dash_later(&["---A", "----"], false)]
    #[case::length_differs(&["AC-GT", "AC-GTA"], false)]
    #[case::differs_late(&["AC-GT", "TT-AA", "GGC-C"], false)]
    fn uniform_layout_agrees(#[case] umis: &[&str], #[case] expected: bool) {
        let mut check = UniformLayout::default();
        for (umi, bases) in with_bases(umis) {
            check.observe(umi, bases);
        }
        assert_eq!(check.is_uniform(), expected);
        assert_eq!(has_uniform_dash_layout(with_bases(umis)), expected);
    }

    /// A pool whose UMIs differ in base count is never uniform, so the length error can only
    /// arise on an assigner's mixed-layout path, in
    /// [`assign_per_layout`](crate::assigner::assign_per_layout).
    #[rstest]
    #[case::plain(&["AAAA", "AAA"])]
    #[case::dash_vs_base(&["ACGT-A", "ACGTAA"])]
    #[case::zero_and_one_base(&["----", "---A"])]
    #[case::longer(&["AC-GT", "AC-GTA"])]
    #[case::extra_dash(&["AC-GT", "A--GT"])]
    fn pools_with_two_base_counts_are_not_uniform(#[case] umis: &[&str]) {
        assert!(!has_uniform_dash_layout(with_bases(umis)));
    }
}

//! UMI (Unique Molecular Identifier) utilities
//!
//! This module re-exports functionality from the `fgumi-umi` crate.

// Re-export the assigner module and top-level items from fgumi-umi
pub use fgumi_umi::{
    MoleculeId, TagInfo, TagSets, UmiValidation, assigner, extract_mi_base, validate_umi,
};

// Re-export commonly used items from the assigner module for convenience
pub use fgumi_umi::assigner::{
    AdjacencyUmiAssigner, IdentityUmiAssigner, PairedUmiAssigner, SimpleErrorUmiAssigner, Strategy,
    Umi, UmiAssigner,
};

pub(crate) mod census;
pub mod parallel_assigner;
pub mod read_name;

use anyhow::{Result, bail};
use fgumi_dna::bitenc::BitEnc;
use fgumi_umi::dash_layout::{DashLayout, encode_single_umi};
use std::collections::BTreeMap;

/// Prefix of the error `group` and `dedup` report when UMI assignment fails for a
/// position group (e.g. mixed UMI lengths, or an unparseable UMI for the strategy).
pub(crate) const ASSIGN_UMI_GROUPS_ERROR: &str = "Failed to assign UMI groups";

/// Wraps a UMI-assignment failure as the `io::Error` `group` and `dedup` return from
/// their pipeline steps, keeping the full cause chain (`{e:#}`).
pub(crate) fn assign_umi_groups_error(e: &anyhow::Error) -> std::io::Error {
    std::io::Error::new(
        std::io::ErrorKind::InvalidData,
        format!("{ASSIGN_UMI_GROUPS_ERROR}: {e:#}"),
    )
}

/// Checks `--min-umi-length` for `group` and `dedup`: it must be at least 1, and the paired
/// strategy rejects it.
///
/// # Errors
///
/// Returns an error if `min_umi_length` is `Some(0)`, or is set with [`Strategy::Paired`].
pub(crate) fn validate_min_umi_length(
    min_umi_length: Option<usize>,
    strategy: Strategy,
) -> Result<()> {
    match min_umi_length {
        Some(_) if matches!(strategy, Strategy::Paired) => {
            bail!("Paired strategy cannot be used with --min-umi-length")
        }
        Some(0) => bail!("--min-umi-length must be at least 1"),
        _ => Ok(()),
    }
}

/// Whether `b` is kept when comparing UMIs under `--min-umi-length`: `A`, `C`, `G`, `T` or `N`
/// in either case, like fgbio's `basesOnly` (which keeps upper-case `ACGTN` of an upper-cased
/// UMI). `N` cannot reach here from the CLI, since the template filter discards UMIs with one.
const fn is_umi_base(b: u8) -> bool {
    matches!(b, b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't' | b'N' | b'n')
}

/// Removes every character that is not a UMI base (see [`is_umi_base`]), e.g. the `-` between
/// UMI segments, in place. Does nothing, and scans `umi` only once, when it holds only bases.
fn remove_non_bases(umi: &mut String) {
    if !umi.bytes().all(is_umi_base) {
        umi.retain(|c| u8::try_from(c).is_ok_and(is_umi_base));
    }
}

/// Removes non-bases from every UMI (see [`remove_non_bases`]) and checks that each has at
/// least `min_len` bases.
///
/// # Errors
///
/// Returns an error if any UMI has fewer than `min_len` bases. The template filter normally
/// discards such reads before this point.
fn remove_non_bases_and_check_length(umis: &mut [String], min_len: usize) -> Result<()> {
    for umi in umis.iter_mut() {
        remove_non_bases(umi);
    }
    if let Some(shortest) = umis.iter().map(String::len).min()
        && shortest < min_len
    {
        bail!("UMI found that had shorter length than expected ({shortest} < {min_len})");
    }
    Ok(())
}

/// Truncates bases-only UMIs to the length of the shortest one.
fn truncate_to_shortest(umis: &mut [String]) {
    if let Some(shortest) = umis.iter().map(String::len).min() {
        // Bases are ASCII, so every byte offset is a char boundary.
        for umi in umis.iter_mut() {
            umi.truncate(shortest);
        }
    }
}

/// Truncates a set of UMIs to a common length for `--min-umi-length`.
///
/// With `None` the UMIs are returned unchanged. With `Some(min_len)`, every character that is
/// not a base (e.g. `-`) is removed and every UMI is truncated to the number of bases in the
/// SHORTEST UMI in `umis`, matching fgbio's `GroupReadsByUmi.truncateUmis` (as of
/// fulcrumgenomics/fgbio#1185). `min_len` only bounds that length from below. Removing the
/// non-bases means the bases of a multi-segment UMI (e.g. `ACG-TACGT`) are compared as one
/// sequence, wherever its dash falls.
///
/// # Errors
///
/// Returns an error if any UMI has fewer than `min_len` bases.
pub(crate) fn truncate_umis(
    mut umis: Vec<String>,
    min_umi_length: Option<usize>,
) -> Result<Vec<String>> {
    let Some(min_len) = min_umi_length else { return Ok(umis) };
    remove_non_bases_and_check_length(&mut umis, min_len)?;
    truncate_to_shortest(&mut umis);
    Ok(umis)
}

/// Whether `s` holds only `A`, `C`, `G`, `T` (either case) and `-`: the characters
/// [`BitEnc::from_umi_str`] accepts, so a UMI made of them fails to encode only by length.
fn is_bases_and_dashes(s: &str) -> bool {
    s.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't' | b'-'))
}

/// Whether the strategy can match `umi` only exactly because it is too long to encode:
/// [`BitEnc::from_umi_str`], which the assigners match through, rejects it although it holds
/// only bases and `-`, i.e. it has over [`BitEnc::MAX_BASES`] bases, or (edit and adjacency)
/// it is over 64 characters, too long for a [`DashLayout`]. The UMIs are checked after
/// `--min-umi-length` has removed their dashes, so the 64-character limit applies only without
/// that option. For the paired strategy
/// (`paired`), each half is checked after its orientation prefix (`aa:`, up to the last `:`,
/// as the paired assigners strip it) is removed. UMIs with any other character are not
/// counted: they cannot be encoded at any length.
fn is_too_long_to_correct(umi: &str, paired: bool) -> bool {
    let too_long = |s: &str| BitEnc::from_umi_str(s).is_none();
    if paired {
        // The orientation prefix ends at the last `:`, as the paired assigners strip it.
        fn strip(half: &str) -> &str {
            half.rsplit_once(':').map_or(half, |(_, bases)| bases)
        }
        umi.split_once('-').is_some_and(|(left, right)| {
            let (left, right) = (strip(left), strip(right));
            is_bases_and_dashes(left)
                && is_bases_and_dashes(right)
                && (too_long(left) || too_long(right))
        })
    } else {
        // Edit and adjacency also cannot encode a UMI over 64 characters (too long for a
        // `DashLayout`), whatever its base count.
        is_bases_and_dashes(umi) && encode_single_umi(umi).is_none()
    }
}

/// Counts the UMIs in `umis` that `assigner` should error-correct but can match only exactly
/// because they are too long to encode (see [`is_too_long_to_correct`]). Each such UMI gets
/// its own molecule unless another UMI is identical to it. Always zero for an assigner that
/// groups only identical UMIs (identity, or edit and adjacency with `--edits 0`).
fn count_too_long_to_correct(assigner: &dyn UmiAssigner, umis: &[String]) -> u64 {
    if assigner.groups_identical_umis_only() {
        return 0;
    }
    // Only the paired assigners keep both pair orientations in one group (they tell the strands
    // apart by the UMI halves instead), so this identifies the paired strategy and its
    // orientation-prefixed `aa:ACGT-bb:TTTT` keys.
    let paired = !assigner.split_templates_by_pair_orientation();
    // A UMI of at most `BitEnc::MAX_BASES` bytes cannot hold more bases, so nearly every UMI
    // is ruled out without scanning it.
    umis.iter()
        .filter(|umi| umi.len() > BitEnc::MAX_BASES && is_too_long_to_correct(umi, paired))
        .count() as u64
}

/// Logs the warning `group` and `dedup` print at the end of a run when `count` templates had
/// a UMI too long to error-correct (see [`count_too_long_to_correct`]). Logs nothing when
/// `count` is zero.
pub(crate) fn warn_too_long_to_correct(count: u64) {
    if let Some(message) = too_long_to_correct_message(count) {
        log::warn!("{message}");
    }
}

/// The text of [`warn_too_long_to_correct`]'s warning, or `None` when `count` is zero.
fn too_long_to_correct_message(count: u64) -> Option<String> {
    let templates = match count {
        0 => return None,
        1 => "1 template",
        _ => &format!("{count} templates"),
    };
    Some(format!(
        "{templates} had a UMI longer than {} bases (each half, for the \
         paired strategy) or, for edit and adjacency without --min-umi-length, over {} \
         characters. UMIs that long cannot be error-corrected, so each was grouped only with \
         identical UMIs.",
        BitEnc::MAX_BASES,
        DashLayout::MAX_LEN
    ))
}

/// Molecule ids from [`assign_umis`], with the number of UMIs it could match only exactly
/// because they are too long to error-correct.
#[derive(Debug)]
pub(crate) struct AssignedUmis {
    /// One molecule id per input UMI, in input order.
    pub(crate) ids: Vec<MoleculeId>,
    /// UMIs the strategy should error-correct but could match only exactly because they are
    /// too long to encode.
    pub(crate) too_long_to_correct: u64,
}

/// Assigns molecule ids to one position (and orientation) subgroup's UMIs, applying
/// `--min-umi-length` the way fgbio's `GroupReadsByUmi.assignUmiGroups` does, and counts the
/// UMIs too long to error-correct (counted after `--min-umi-length` truncation).
///
/// `umis` must already be normalized for the strategy (upper-cased, or prefixed for the
/// paired strategy). With `None` they are assigned as given. With `Some(min_len)`:
///
/// - if the assigner groups only identical UMIs (identity, or `--edits 0`), the UMIs are first
///   split by their first `min_len` bases, and each split is truncated to its own shortest UMI
///   and assigned separately, so the result does not depend on the order of the input;
/// - otherwise the whole set is truncated to its shortest UMI (see [`truncate_umis`]).
///
/// Splits are assigned in ascending key order, so molecule ids are deterministic.
///
/// # Errors
///
/// Returns an error if any UMI has fewer than `min_len` bases, or if the assigner fails.
pub(crate) fn assign_umis(
    assigner: &dyn UmiAssigner,
    umis: Vec<String>,
    min_umi_length: Option<usize>,
) -> Result<AssignedUmis> {
    assign_umis_with_census(assigner, umis, min_umi_length, None)
}

/// [`assign_umis`], also appending one [`census::AssignCall`] to `census` for every
/// [`UmiAssigner::assign`] call, counted on the UMIs that call receives (after
/// `--min-umi-length` truncation, one per prefix split) and timing only that call.
///
/// # Errors
///
/// As [`assign_umis`].
pub(crate) fn assign_umis_with_census(
    assigner: &dyn UmiAssigner,
    mut umis: Vec<String>,
    min_umi_length: Option<usize>,
    mut census: Option<&mut Vec<census::AssignCall>>,
) -> Result<AssignedUmis> {
    let mut assign = |umis: &[String]| -> Result<Vec<MoleculeId>> {
        let Some(census) = census.as_deref_mut() else { return assigner.assign(umis) };
        let call = census::AssignCall::count(umis);
        let start = std::time::Instant::now();
        let ids = assigner.assign(umis)?;
        census.push(call.with_assign(start.elapsed()));
        Ok(ids)
    };
    // Past the second return the assigner groups only identical UMIs, for which
    // `count_too_long_to_correct` is always zero, so those returns do not count.
    let mut assign_and_count = |umis: &[String]| -> Result<AssignedUmis> {
        Ok(AssignedUmis {
            ids: assign(umis)?,
            too_long_to_correct: count_too_long_to_correct(assigner, umis),
        })
    };
    let Some(min_len) = min_umi_length else { return assign_and_count(&umis) };
    if !assigner.groups_identical_umis_only() {
        return assign_and_count(&truncate_umis(umis, min_umi_length)?);
    }

    remove_non_bases_and_check_length(&mut umis, min_len)?;
    let Some(splits) = split_by_prefix(&umis, min_len) else {
        truncate_to_shortest(&mut umis);
        return Ok(AssignedUmis { ids: assign(&umis)?, too_long_to_correct: 0 });
    };

    let mut assignments = vec![MoleculeId::None; umis.len()];
    for indices in splits {
        let mut split: Vec<String> =
            indices.iter().map(|&i| std::mem::take(&mut umis[i])).collect();
        truncate_to_shortest(&mut split);
        for (i, id) in indices.into_iter().zip(assign(&split)?) {
            assignments[i] = id;
        }
    }
    Ok(AssignedUmis { ids: assignments, too_long_to_correct: 0 })
}

/// Splits the indices of bases-only `umis`, each at least `len` bases long, by their first
/// `len` bases, in ascending key order. Returns `None`, without allocating, when every UMI
/// shares the same first `len` bases (one split).
fn split_by_prefix(umis: &[String], len: usize) -> Option<Vec<Vec<usize>>> {
    let first = &umis.first()?[..len];
    if umis.iter().all(|u| &u[..len] == first) {
        return None;
    }
    let mut by_prefix: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for (i, umi) in umis.iter().enumerate() {
        by_prefix.entry(&umi[..len]).or_default().push(i);
    }
    Some(by_prefix.into_values().collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;
    use std::collections::BTreeSet;

    fn strings(umis: &[&str]) -> Vec<String> {
        umis.iter().map(|s| (*s).to_string()).collect()
    }

    #[rstest]
    #[case::none(&["ACGTACGT", "ACG"], None, &["ACGTACGT", "ACG"])]
    #[case::none_keeps_dashes(&["ACG-TACGT", "ACG"], None, &["ACG-TACGT", "ACG"])]
    #[case::empty(&[], Some(4), &[])]
    #[case::to_option_when_shortest_equals_it(&["ACGTAC", "ACGTACGT"], Some(6), &["ACGTAC", "ACGTAC"])]
    // fgbio semantics: truncate to the shortest UMI (8), not to the option value (6).
    #[case::to_shortest_not_option(&["ACGTACGTAA", "ACGTACGT"], Some(6), &["ACGTACGT", "ACGTACGT"])]
    #[case::all_longer_than_option(&["ACGTACGT", "ACGTACGA"], Some(6), &["ACGTACGT", "ACGTACGA"])]
    // Lengths are counted in bases and dashes are removed: `ACGTACGT-A` has 9 bases.
    #[case::dash_removed(&["ACGTACGT-A", "ACGTACGTAC"], Some(8), &["ACGTACGTA", "ACGTACGTA"])]
    // Where the dash falls does not matter: both are the bases `ACGTACGTA...`.
    #[case::interleaved_dash(&["ACGTACGTA-T", "ACG-TACGTA"], Some(8), &["ACGTACGTA", "ACGTACGTA"])]
    // Every non-base character is removed, like fgbio's `basesOnly`.
    #[case::other_characters_removed(&["AC+GT.AC", "ACGTACGT"], Some(4), &["ACGTAC", "ACGTAC"])]
    #[case::lowercase_counts(&["acgtac", "ACGTACGT"], Some(4), &["acgtac", "ACGTAC"])]
    fn test_truncate_umis(
        #[case] umis: &[&str],
        #[case] min_len: Option<usize>,
        #[case] expected: &[&str],
    ) {
        let got = truncate_umis(strings(umis), min_len).expect("truncation should succeed");
        assert_eq!(got, strings(expected));
    }

    #[rstest]
    #[case::bytes(&["ACGTACGT", "ACGTAC"], 8, "(6 < 8)")]
    // `ACG-TACG` is 8 characters but 7 bases.
    #[case::dash_not_a_base(&["ACGTACGT", "ACG-TACG"], 8, "(7 < 8)")]
    fn test_truncate_umis_too_short(
        #[case] umis: &[&str],
        #[case] min_len: usize,
        #[case] detail: &str,
    ) {
        let err = truncate_umis(strings(umis), Some(min_len)).expect_err("too short must fail");
        assert!(err.to_string().ends_with(detail), "unexpected error: {err}");
    }

    #[rstest]
    #[case::unset_identity(None, Strategy::Identity, None)]
    #[case::unset_paired(None, Strategy::Paired, None)]
    #[case::one(Some(1), Strategy::Adjacency, None)]
    // fgbio#1185: `--min-umi-length` must be at least 1.
    #[case::zero(Some(0), Strategy::Identity, Some("--min-umi-length must be at least 1"))]
    #[case::paired(
        Some(4),
        Strategy::Paired,
        Some("Paired strategy cannot be used with --min-umi-length")
    )]
    fn test_validate_min_umi_length(
        #[case] min_umi_length: Option<usize>,
        #[case] strategy: Strategy,
        #[case] expected_error: Option<&str>,
    ) {
        let result = validate_min_umi_length(min_umi_length, strategy);
        assert_eq!(result.err().map(|e| e.to_string()).as_deref(), expected_error);
    }

    /// The assigners [`assign_umis`] is exercised with: every strategy as `Strategy` builds it,
    /// and pooled: on a 2-thread [`AssignerPool`] that every discovery is sent to, with
    /// neighbour-hash forced (identity has neither, so `PooledIdentity` is its plain assigner).
    ///
    /// These are small-input wiring checks: the discovery probe is private to `fgumi-umi`, whose
    /// `assigner::tests::pooled` tests assert that the pool ran. Pooled edit stays sequential
    /// here, as it does for any pool of at most 64 distinct UMIs per layout.
    #[derive(Debug, Clone, Copy)]
    enum TestAssigner {
        Identity,
        PooledIdentity,
        Edit(u32),
        PooledEdit(u32),
        Adjacency(u32),
        PooledAdjacency(u32),
        Paired(u32),
        PooledPaired(u32),
    }

    impl TestAssigner {
        fn build(self) -> Box<dyn UmiAssigner> {
            use fgumi_umi::assigner::{NeighbourHash, ParallelDiscovery};
            use fgumi_umi::{AssignerPool, DEFAULT_INDEX_THRESHOLD};
            let pool = || AssignerPool::new(2);
            match self {
                Self::Identity => Strategy::Identity.new_assigner(0),
                Self::PooledIdentity => {
                    Strategy::Identity.new_assigner_with_pool(0, DEFAULT_INDEX_THRESHOLD, pool())
                }
                Self::Edit(edits) => Strategy::Edit.new_assigner(edits),
                Self::PooledEdit(edits) => Box::new(
                    SimpleErrorUmiAssigner::new(edits)
                        .with_neighbour_hash(NeighbourHash::Always)
                        .with_parallel_discovery(ParallelDiscovery::Always)
                        .with_pool(pool()),
                ),
                Self::Adjacency(edits) => Strategy::Adjacency.new_assigner(edits),
                Self::PooledAdjacency(edits) => Box::new(
                    AdjacencyUmiAssigner::new(edits, DEFAULT_INDEX_THRESHOLD)
                        .with_neighbour_hash(NeighbourHash::Always)
                        .with_parallel_discovery(ParallelDiscovery::Always)
                        .with_pool(pool()),
                ),
                Self::Paired(edits) => Strategy::Paired.new_assigner(edits),
                Self::PooledPaired(edits) => Box::new(
                    PairedUmiAssigner::new(edits)
                        .with_neighbour_hash(NeighbourHash::Always)
                        .with_parallel_discovery(ParallelDiscovery::Always)
                        .with_pool(pool()),
                ),
            }
        }
    }

    /// Runs [`assign_umis`] and returns the partition it induces, as sets of input indices.
    fn partition(
        assigner: TestAssigner,
        umis: &[&str],
        min_len: usize,
    ) -> BTreeSet<BTreeSet<usize>> {
        let ids = assign_umis(assigner.build().as_ref(), strings(umis), Some(min_len))
            .expect("assignment should succeed")
            .ids;
        assert!(ids.iter().all(|id| *id != MoleculeId::None), "every UMI must be assigned");
        let mut by_id: BTreeMap<Option<usize>, BTreeSet<usize>> = BTreeMap::new();
        for (i, id) in ids.iter().enumerate() {
            by_id.entry(id.to_vec_index()).or_default().insert(i);
        }
        by_id.into_values().collect()
    }

    fn sets(groups: &[Vec<usize>]) -> BTreeSet<BTreeSet<usize>> {
        groups.iter().map(|g| g.iter().copied().collect()).collect()
    }

    /// Ports of fgbio#1185's identity / `--edits 0` tests (`GroupReadsByUmiTest.scala`, "... with
    /// the $strategy strategy, edits=$edits and $sortOrder input"): UMIs are split by their first
    /// `--min-umi-length` bases and each split is truncated to its own shortest UMI, so the result
    /// is the same for every input order. Each case is checked in the given and reversed order.
    #[rstest]
    // "truncate UMIs without dashes to the shortest UMI sharing their first bases": TTTT does not
    // share ACGT, so its length does not shorten ACGTA/ACGTC to ACGT.
    #[case::shortest_sharing_prefix(&["ACGTA", "ACGTC", "TTTT"], 4, vec![vec![0], vec![1], vec![2]])]
    // "compare only the bases of UMIs containing dashes when truncating": among the ACGTACGT split
    // the shortest UMI has nine bases, so 0 and 3 are identical wherever their dashes fall.
    #[case::dashed(
        &["ACG-TACGTA", "ACG-TACGTC", "ACG-TACGA", "ACGT-ACGTA"],
        8,
        vec![vec![0, 3], vec![1], vec![2]]
    )]
    // "truncate UMIs without dashes to the minimum UMI length".
    #[case::to_minimum(
        &["ACGTACGTA", "ACGTACGTC", "ACGTACGA", "ACGTACGT"],
        8,
        vec![vec![0, 1, 3], vec![2]]
    )]
    fn test_assign_umis_splits_identical_only_assigners_by_prefix(
        #[values(
            TestAssigner::Identity,
            TestAssigner::PooledIdentity,
            TestAssigner::Edit(0),
            TestAssigner::PooledEdit(0),
            TestAssigner::Adjacency(0),
            TestAssigner::PooledAdjacency(0)
        )]
        assigner: TestAssigner,
        #[case] umis: &[&str],
        #[case] min_len: usize,
        #[case] expected: Vec<Vec<usize>>,
    ) {
        assert_eq!(partition(assigner, umis, min_len), sets(&expected), "given order");

        let reversed: Vec<&str> = umis.iter().rev().copied().collect();
        let last = umis.len() - 1;
        let expected_reversed: Vec<Vec<usize>> =
            expected.iter().map(|g| g.iter().map(|i| last - i).collect()).collect();
        assert_eq!(
            partition(assigner, &reversed, min_len),
            sets(&expected_reversed),
            "reversed order"
        );
    }

    /// Ports of fgbio#1185's "compare only the bases of UMIs containing dashes when truncating
    /// with the $strategy strategy" (edit and adjacency, `--edits 1`). With edits, the whole set
    /// is truncated to its shortest UMI, and dashes are removed first.
    #[rstest]
    // ACGTT vs ACGTA: one mismatch. Comparing characters ("AC-GTT" vs "ACGTA-") would give four.
    #[case::one_mismatch(&["AC-GTT", "ACGTA-T"], 5, vec![vec![0, 1]])]
    #[case::one_mismatch_trailing_dash(&["ACGTAC-", "TCGTACG-TT"], 6, vec![vec![0, 1]])]
    // The shortest UMI has six bases, more than `--min-umi-length`: ACGTTA vs ACGTAC is two
    // mismatches, so they stay apart. Truncating to five bases (ACGTT vs ACGTA) would merge them.
    #[case::shortest_longer_than_option(&["AC-GTTA", "ACGTA-C"], 5, vec![vec![0], vec![1]])]
    fn test_assign_umis_compares_bases_with_edits(
        #[values(
            TestAssigner::Edit(1),
            TestAssigner::PooledEdit(1),
            TestAssigner::Adjacency(1),
            TestAssigner::PooledAdjacency(1)
        )]
        assigner: TestAssigner,
        #[case] umis: &[&str],
        #[case] min_len: usize,
        #[case] expected: Vec<Vec<usize>>,
    ) {
        assert_eq!(partition(assigner, umis, min_len), sets(&expected));
    }

    /// With edits, UMIs are not split by prefix: `ACGTA`/`ACGTC`/`TTTT` with `--min-umi-length 4`
    /// truncate together to `ACGT`, `ACGT` and `TTTT`.
    #[rstest]
    fn test_assign_umis_does_not_split_with_edits(
        #[values(TestAssigner::Edit(1), TestAssigner::PooledEdit(1))] assigner: TestAssigner,
    ) {
        assert_eq!(
            partition(assigner, &["ACGTA", "ACGTC", "TTTT"], 4),
            sets(&[vec![0, 1], vec![2]])
        );
    }

    #[test]
    fn test_assign_umis_without_min_length_assigns_as_given() {
        let assigner = Strategy::Identity.new_assigner(0);
        let ids = assign_umis(assigner.as_ref(), strings(&["ACGTA", "ACGTC"]), None)
            .expect("assignment should succeed")
            .ids;
        assert_ne!(ids[0], ids[1]);
    }

    /// `n` copies of `A`.
    fn a(n: usize) -> String {
        "A".repeat(n)
    }

    #[rstest]
    #[case::single_32(a(32), false, false)]
    #[case::single_33(a(33), false, true)]
    #[case::single_lowercase_33(a(33).to_lowercase(), false, true)]
    // The dash is not a base: 16 + 17 bases is 33.
    #[case::dashed_33(format!("{}-{}", a(16), a(17)), false, true)]
    #[case::dashed_32(format!("{}-{}", a(16), a(16)), false, false)]
    // A UMI with a non-base cannot be encoded at any length, so it is not counted.
    #[case::single_with_n_33(format!("{}N", a(32)), false, false)]
    #[case::paired_halves_32(format!("aa:{}-bb:{}", a(32), a(32)), true, false)]
    #[case::paired_left_half_33(format!("aa:{}-bb:{}", a(33), a(4)), true, true)]
    #[case::paired_right_half_33(format!("bb:{}-aa:{}", a(4), a(33)), true, true)]
    #[case::paired_unprefixed_half_33(format!("{}-{}", a(4), a(33)), true, true)]
    // The prefix ends at the last `:`, as the paired assigners strip it: 33 bases follow it.
    #[case::paired_half_33_after_inner_colon(format!("aa:ACGT:{}-bb:GGGG", a(33)), true, true)]
    #[case::paired_half_33_other_with_n(format!("aa:{}-bb:ACGN", a(33)), true, false)]
    // Edit and adjacency also cannot encode a UMI over 64 characters (too long for a
    // `DashLayout`), even with few bases; the paired assigners encode each half's bases, so total
    // length does not count.
    #[case::single_65_chars_4_bases(format!("ACGT{}", "-".repeat(61)), false, true)]
    #[case::single_64_chars_4_bases(format!("ACGT{}", "-".repeat(60)), false, false)]
    #[case::paired_over_64_chars_total(format!("aa:{}-bb:{}", a(31), a(31)), true, false)]
    fn test_is_too_long_to_correct(
        #[case] umi: String,
        #[case] paired: bool,
        #[case] expected: bool,
    ) {
        assert_eq!(is_too_long_to_correct(&umi, paired), expected);
    }

    /// Two 33-base UMIs that differ by one base and one 8-base UMI: the error-correcting
    /// strategies count the two long ones, and those that group only identical UMIs count none.
    #[rstest]
    #[case::identity(TestAssigner::Identity, 0)]
    #[case::pooled_identity(TestAssigner::PooledIdentity, 0)]
    #[case::edit_0(TestAssigner::Edit(0), 0)]
    #[case::edit_1(TestAssigner::Edit(1), 2)]
    #[case::pooled_edit_1(TestAssigner::PooledEdit(1), 2)]
    #[case::adjacency_1(TestAssigner::Adjacency(1), 2)]
    #[case::pooled_adjacency_1(TestAssigner::PooledAdjacency(1), 2)]
    fn test_assign_umis_counts_too_long_to_correct(
        #[case] assigner: TestAssigner,
        #[case] expected: u64,
    ) {
        let long = a(33);
        let near = format!("{}C", a(32));
        let assignment = assign_umis(
            assigner.build().as_ref(),
            vec![long.clone(), near, "ACGTACGT".to_string()],
            None,
        );
        // Mixed lengths are not checked for UMIs too long to encode, so this succeeds.
        let assignment = assignment.expect("assignment should succeed");
        assert_eq!(assignment.too_long_to_correct, expected);
    }

    /// The paired strategy counts a UMI with a half over 32 bases, even with `--edits 0`: it
    /// still pairs `A-B` with `B-A`, which it cannot do for a UMI it cannot encode.
    #[rstest]
    fn test_assign_umis_counts_too_long_paired(
        #[values(
            TestAssigner::Paired(0),
            TestAssigner::Paired(1),
            TestAssigner::PooledPaired(0),
            TestAssigner::PooledPaired(1)
        )]
        assigner: TestAssigner,
    ) {
        let umis = vec![
            format!("aa:{}-bb:ACGT", a(33)),
            format!("bb:ACGT-aa:{}", a(33)),
            "aa:ACGT-bb:TTTT".to_string(),
        ];
        let assignment =
            assign_umis(assigner.build().as_ref(), umis, None).expect("assignment should succeed");
        assert_eq!(assignment.too_long_to_correct, 2);
    }

    /// UMIs are counted after `--min-umi-length` truncates them: a 40-base UMI truncated to the
    /// 30 bases of the shortest UMI can be error-corrected.
    #[test]
    fn test_assign_umis_counts_after_truncation() {
        let assigner = TestAssigner::Edit(1).build();
        let assignment = assign_umis(assigner.as_ref(), vec![a(40), a(30)], Some(8))
            .expect("assignment should succeed");
        assert_eq!(assignment.too_long_to_correct, 0);
        assert_eq!(assignment.ids[0], assignment.ids[1], "both truncate to the same 30 bases");
    }

    /// The 64-character limit applies only while dashes are kept: `--min-umi-length` removes
    /// them, so a 65-character dashed UMI with 4 bases is error-corrected and not counted.
    #[rstest]
    #[case::without_min_umi_length(None, 1, false)]
    #[case::with_min_umi_length(Some(4), 0, true)]
    fn test_assign_umis_64_character_limit_only_with_dashes(
        #[case] min_umi_length: Option<usize>,
        #[case] too_long: u64,
        #[case] grouped: bool,
        #[values(TestAssigner::Edit(1), TestAssigner::PooledAdjacency(1))] assigner: TestAssigner,
    ) {
        let umis = vec![format!("ACGT{}", "-".repeat(61)), "ACGA".to_string()];
        let assignment = assign_umis(assigner.build().as_ref(), umis, min_umi_length);
        let assignment = assignment.expect("assignment should succeed");
        assert_eq!(assignment.too_long_to_correct, too_long);
        assert_eq!(assignment.ids[0] == assignment.ids[1], grouped);
    }

    #[rstest]
    #[case::none(0, None)]
    #[case::one(1, Some("1 template had"))]
    #[case::many(3, Some("3 templates had"))]
    fn test_too_long_to_correct_message(#[case] count: u64, #[case] expected: Option<&str>) {
        let tail = " a UMI longer than 32 bases (each half, for the paired strategy) or, for \
                    edit and adjacency without --min-umi-length, over 64 characters. UMIs that \
                    long cannot be error-corrected, so each was grouped only with identical UMIs.";
        assert_eq!(
            too_long_to_correct_message(count),
            expected.map(|head| format!("{head}{tail}"))
        );
    }

    #[test]
    fn test_assign_umis_rejects_too_short() {
        let assigner = Strategy::Identity.new_assigner(0);
        let err = assign_umis(assigner.as_ref(), strings(&["ACG-TA", "ACGTAC"]), Some(6))
            .expect_err("a five-base UMI is shorter than 6");
        assert!(err.to_string().ends_with("(5 < 6)"), "unexpected error: {err}");
    }

    #[test]
    fn test_assign_umi_groups_error_keeps_cause_chain() {
        let e = anyhow::anyhow!("Multiple UMI lengths: 3, 4").context("outer");
        let io = assign_umi_groups_error(&e);
        assert_eq!(io.kind(), std::io::ErrorKind::InvalidData);
        assert_eq!(
            io.to_string(),
            "Failed to assign UMI groups: outer: Multiple UMI lengths: 3, 4"
        );
    }
}

//! Derivation of a spill-file consolidation limit from the process's file
//! descriptor budget.
//!
//! The external sort consolidates spilled runs once their on-disk count reaches
//! a limit, merging the oldest half into one. That limit exists to bound the
//! number of descriptors held open at once: the final k-way merge opens *every*
//! remaining spill file simultaneously, and consolidation itself opens half the
//! limit. Consolidation is otherwise pure overhead — it rewrites data that is
//! already sorted — so the limit should be as high as the process's descriptor
//! budget genuinely allows, and no higher.
//!
//! This module is a **helper a caller opts into**: deciding to derive the
//! limit from the environment belongs to whoever owns the command line.
//! `fgumi sort` makes that decision, so its default is derived.
//!
//! Nothing here *raises* the descriptor limit. A process may raise its own soft
//! limit to the hard limit without privileges, but `fgumi-sort` is a library and
//! mutating a process-global resource limit is a side effect its host did not
//! ask for.

/// Limit used when the process descriptor limit cannot be read, or on a
/// non-Unix target.
///
/// Matches samtools' implementation, which is where fgumi's original hardcoded
/// default came from.
pub const FALLBACK_MAX_TEMP_FILES: usize = 64;

/// Descriptors reserved for everything the sort holds open besides spill files.
///
/// At peak that is stdio (3), the input BAM, the output BAM and the optional
/// index writer — roughly 7. Nothing scales with `--threads`: the input is
/// read through one handle, spill files are written one at a time, and the
/// temp-directory allocator holds paths rather than descriptors. 32 leaves
/// substantial headroom over the observed peak.
pub const FD_RESERVE: u64 = 32;

/// Smallest limit worth consolidating at.
///
/// Not the smallest value the consolidation path *accepts* (that is 2) but the
/// smallest at which it still amortizes. At a limit of 2 every spill takes the
/// run count to 2 and immediately merges both, rewriting the entire accumulated
/// output once per spill — quadratic in the number of runs. A host whose
/// descriptor budget cannot cover this floor cannot usefully sort a spilling
/// BAM, and is better served by a loud `EMFILE` than by a silent hundredfold
/// slowdown.
const MIN_TEMP_FILES: usize = 16;

// The floor must stay clear of the degenerate regime described above; a limit of
// 2 or 3 merges on essentially every spill.
const _: () = assert!(MIN_TEMP_FILES > 3, "floor must not sit in the quadratic regime");

/// Ceiling on the derived limit.
///
/// Set from a measured sweep of `--max-temp-files` against spilled-run counts of
/// 86 / 173 / 346 / 692 on a 780M-record WGS BAM (8 threads, coordinate order),
/// obtained by shrinking the total memory budget from 4 GiB to 512 MiB:
///
/// | spilled runs | consolidating (limit 64) | never consolidating | speedup |
/// | --- | --- | --- | --- |
/// | 86 | 789.8s | 596.4s | 1.32x |
/// | 173 | 1540.8s | 607.1s | 2.54x |
/// | 346 | 3026.1s | 619.7s | 4.88x |
///
/// Consolidation cost grows steeply because the number of passes is about
/// `(runs - limit) / (limit / 2)` and each pass rewrites the whole accumulated
/// output: at 346 runs it consumed 2440s of a 3026s sort, 80% of wall clock.
/// A ceiling of 256 would cap the derived limit below the run count in the two
/// deepest cells and re-impose exactly that cost, so it is set above the
/// measured range rather than at it.
///
/// The competing cost is that each spill file open at the final merge holds
/// read-ahead. The merge sizes it as one total budget derived from
/// `--max-memory` and divided across the open files (a few hot files get a deep
/// allowance, every other file an even share that never drops below one
/// storage IOP), so a wider merge spreads the same budget thinner instead of
/// adding a per-file constant. Only the IOP floor grows with the file count,
/// which is why this is a ceiling rather than no cap at all: at 1024 files the
/// floor alone is 256 MiB of compressed read-ahead.
const MAX_DERIVED_TEMP_FILES: usize = 1024;

const _: () = assert!(MIN_TEMP_FILES <= MAX_DERIVED_TEMP_FILES);

/// The process's soft `RLIMIT_NOFILE`, or `None` on a non-Unix target.
///
/// Exposed so a caller that derives its own limit can report which budget the
/// number came from.
#[must_use]
pub fn soft_nofile() -> Option<u64> {
    #[cfg(unix)]
    {
        // `getrlimit` is infallible for a valid resource. A `None` current value
        // means no soft limit is enforced, which we treat as an enormous one and
        // let the ceiling clamp.
        let limit = rustix::process::getrlimit(rustix::process::Resource::Nofile);
        Some(limit.current.unwrap_or(u64::MAX))
    }
    #[cfg(not(unix))]
    {
        None
    }
}

/// Clamp a soft `RLIMIT_NOFILE` value to a usable consolidation limit.
///
/// Split from [`temp_file_limit_from_nofile`] so the arithmetic is testable
/// without touching the process's real limits. Saturating throughout: a soft
/// limit below the reserve yields the floor rather than underflowing, and
/// `RLIM_INFINITY` (`u64::MAX`) yields the ceiling rather than overflowing.
fn temp_file_limit_from_soft_nofile(soft: u64) -> usize {
    let budget = usize::try_from(soft.saturating_sub(FD_RESERVE)).unwrap_or(usize::MAX);
    budget.clamp(MIN_TEMP_FILES, MAX_DERIVED_TEMP_FILES)
}

/// A consolidation limit derived from an already-taken [`soft_nofile`] reading.
///
/// Takes the snapshot rather than reading the limit itself, because a caller
/// generally needs more than one answer about the same budget — the limit to
/// hand the sorter, the budget to name in a log line, and whether the limit
/// fits. Reading `RLIMIT_NOFILE` once per question lets those answers disagree
/// if the limit changes in between, so the caller reads it once and derives
/// all three from that one value.
#[must_use]
pub fn temp_file_limit_from_nofile(soft: Option<u64>) -> usize {
    soft.map_or(FALLBACK_MAX_TEMP_FILES, temp_file_limit_from_soft_nofile)
}

/// Whether `limit` open files fit within the descriptor budget `soft` describes.
///
/// Deliberately independent of where `limit` came from: an explicitly requested
/// limit can overrun the budget just as a derived one can, and in practice it is
/// more likely to — [`temp_file_limit_from_nofile`] clamps to the budget, while
/// a hardcoded value cannot. A caller that only checked derived limits would
/// therefore skip the case most likely to fail.
///
/// Takes a [`soft_nofile`] snapshot for the reason given on
/// [`temp_file_limit_from_nofile`]: the limit being judged here was derived
/// from a budget, and judging it against a second, independently-read budget is
/// how the two come to disagree.
///
/// Always true when `soft` is `None`, i.e. on a target where the limit cannot
/// be read.
#[must_use]
pub fn fits_nofile_budget(soft: Option<u64>, limit: usize) -> bool {
    let Some(soft) = soft else { return true };
    u64::try_from(limit).is_ok_and(|limit| limit <= soft.saturating_sub(FD_RESERVE))
}

/// The consolidation limits of the sorts of one chain that share one
/// descriptor budget: `main` for the upstream sort (when there is one),
/// `downstream` for each of the sorts fed by it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SharedTempFileLimits {
    /// The upstream sort's limit, `None` when the chain has no upstream sort.
    pub main: Option<usize>,
    /// Each downstream sort's limit.
    pub downstream: usize,
}

/// Split the descriptors left of `soft` after `reserve` between one optional
/// upstream sort and `downstream` (at least 1) sorts.
///
/// The budget `D` is `soft − reserve` (saturating; [`FALLBACK_MAX_TEMP_FILES`]
/// when `soft` is `None`). With an upstream sort it takes `D / 2` and the
/// downstream sorts share the other half equally; without one they share all
/// of `D`. Each share is clamped to the same floor and ceiling as
/// [`temp_file_limit_from_nofile`], so a share raised to the floor can exceed
/// its part of the budget (see [`shared_temp_file_peak`]).
#[must_use]
pub fn shared_temp_file_limits(
    soft: Option<u64>,
    reserve: u64,
    has_main: bool,
    downstream: usize,
) -> SharedTempFileLimits {
    let budget = soft.map_or(FALLBACK_MAX_TEMP_FILES, |soft| {
        usize::try_from(soft.saturating_sub(reserve)).unwrap_or(usize::MAX)
    });
    let clamp = |n: usize| n.clamp(MIN_TEMP_FILES, MAX_DERIVED_TEMP_FILES);
    let downstream = downstream.max(1);
    if has_main {
        let half = budget / 2;
        SharedTempFileLimits { main: Some(clamp(half)), downstream: clamp(half / downstream) }
    } else {
        SharedTempFileLimits { main: None, downstream: clamp(budget / downstream) }
    }
}

impl SharedTempFileLimits {
    /// The descriptors the chain's sorts need at peak with these limits and
    /// `downstream` downstream sorts: the larger of the peak during the
    /// upstream sort's merge (all of its runs open, plus a consolidation's
    /// half of each downstream limit) and the peak after it (every downstream
    /// sort's runs open). A share raised to the floor can make this exceed
    /// the budget the limits were split from.
    #[must_use]
    pub fn peak(&self, downstream: usize) -> usize {
        let main = self.main.unwrap_or(0);
        let during_main_merge =
            main.saturating_add(self.downstream.div_ceil(2).saturating_mul(downstream));
        during_main_merge.max(self.downstream.saturating_mul(downstream))
    }
}

/// The descriptors a chain's sorts need at peak when each uses `limit`: the
/// larger of the peak during the upstream sort's merge (all of its runs open,
/// plus a consolidation's half of the limit in each of the `downstream`
/// sorts) and the peak after it (every downstream sort's runs open).
/// `has_main` is whether the chain has an upstream sort.
#[must_use]
pub fn shared_temp_file_peak(limit: usize, has_main: bool, downstream: usize) -> usize {
    SharedTempFileLimits { main: has_main.then_some(limit), downstream: limit }.peak(downstream)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    /// The clamp is the whole contract: saturate at both ends, and never return
    /// a value outside `[MIN_TEMP_FILES, MAX_DERIVED_TEMP_FILES]`.
    #[rstest]
    // A budget smaller than the reserve saturates to zero, then clamps up.
    #[case::zero(0, MIN_TEMP_FILES)]
    #[case::exactly_reserve(FD_RESERVE, MIN_TEMP_FILES)]
    // Lower-clamp boundary: the first soft limit that clears the floor on its
    // own merit, and the first that exceeds it.
    #[case::at_floor(FD_RESERVE + MIN_TEMP_FILES as u64, MIN_TEMP_FILES)]
    #[case::just_above_floor(FD_RESERVE + MIN_TEMP_FILES as u64 + 1, MIN_TEMP_FILES + 1)]
    // A soft limit below the legacy hardcoded 64: the derived limit goes *down*,
    // which is the safety half of deriving it at all.
    #[case::below_legacy_default(64, 32)]
    // The historical macOS default.
    #[case::macos_default(256, 224)]
    // A typical Linux container: below the ceiling, so it passes through.
    #[case::linux_container(1024, 992)]
    // The limit actually observed on the AWS Batch hosts these run on, which is
    // well above the ceiling and therefore clamps.
    #[case::batch_host(65_536, MAX_DERIVED_TEMP_FILES)]
    // `RLIM_INFINITY` clamps rather than overflowing.
    #[case::rlim_infinity(u64::MAX, MAX_DERIVED_TEMP_FILES)]
    fn test_temp_file_limit_from_soft_nofile(#[case] soft: u64, #[case] expected: usize) {
        assert_eq!(temp_file_limit_from_soft_nofile(soft), expected);
    }

    /// Whatever this host's `ulimit -n` happens to be, the resolved limit must
    /// land in a range the consolidation path can act on.
    ///
    /// The expected range depends on whether the budget is readable at all, so
    /// it is picked up front rather than folded into one disjunction: an
    /// `||` whose right side never runs on a Unix host would leave the fallback
    /// arm silently unasserted.
    #[test]
    fn test_temp_file_limit_from_this_hosts_budget_is_in_range() {
        let limit = temp_file_limit_from_nofile(soft_nofile());
        let expected = if soft_nofile().is_some() {
            MIN_TEMP_FILES..=MAX_DERIVED_TEMP_FILES
        } else {
            FALLBACK_MAX_TEMP_FILES..=FALLBACK_MAX_TEMP_FILES
        };
        assert!(expected.contains(&limit), "resolved limit {limit} out of range {expected:?}");
    }

    /// A derived limit fits its own budget by construction, *except* when the
    /// budget was too small to reach the floor — which is exactly the case the
    /// caller must warn about.
    ///
    /// Unix-only: there is no budget to derive from, or fit inside, elsewhere.
    #[test]
    #[cfg(unix)]
    fn test_resolved_limit_fits_unless_budget_is_below_the_floor() {
        let soft = soft_nofile().expect("a Unix host always reports a soft limit");
        let expected = soft.saturating_sub(FD_RESERVE) >= MIN_TEMP_FILES as u64;
        assert_eq!(
            fits_nofile_budget(Some(soft), temp_file_limit_from_soft_nofile(soft)),
            expected
        );
    }

    /// `fits_nofile_budget` judges any count against the budget:
    /// - an explicit limit on the same terms as a derived one (callers that pin a large limit
    ///   are the ones who can overrun the budget);
    /// - the merge path's input-file count, where a handful of inputs must pass or every
    ///   ordinary `fgumi merge` would warn;
    /// - with no readable budget, everything, so a non-Unix host never warns.
    #[rstest]
    #[case::oversized_explicit_limit(Some(1024), usize::MAX, false)]
    #[case::ordinary_merge_width(Some(1024), 8, true)]
    #[case::no_budget(None, usize::MAX, true)]
    fn test_fits_nofile_budget(
        #[case] soft: Option<u64>,
        #[case] limit: usize,
        #[case] fits: bool,
    ) {
        assert_eq!(fits_nofile_budget(soft, limit), fits);
    }

    /// An unreadable budget yields the portable fallback rather than a derived
    /// number, which is the whole non-Unix contract.
    #[test]
    fn test_temp_file_limit_from_nofile_falls_back_without_a_budget() {
        assert_eq!(temp_file_limit_from_nofile(None), FALLBACK_MAX_TEMP_FILES);
    }

    /// The reserve the shared-budget tests split around (a fused chain's).
    const CHAIN_RESERVE: u64 = 64;

    /// The split: main takes half of what the reserve leaves and the
    /// downstream sorts share the other half, or all of it with no main sort;
    /// every share is clamped to the floor and the ceiling.
    #[rstest]
    #[case::linux_default_side_only(Some(1024), true, 1, Some(480), 480)]
    #[case::linux_default_side_and_trailing(Some(1024), true, 2, Some(480), 240)]
    #[case::macos_default_side_only(Some(256), true, 1, Some(96), 96)]
    #[case::macos_default_side_and_trailing(Some(256), true, 2, Some(96), 48)]
    #[case::no_main_two_downstream(Some(1024), false, 2, None, 480)]
    #[case::no_main_one_downstream(Some(1024), false, 1, None, 960)]
    #[case::below_the_floor(Some(80), true, 1, Some(16), 16)]
    #[case::unlimited(Some(u64::MAX), true, 1, Some(1024), 1024)]
    #[case::soft_below_the_reserve(Some(10), true, 2, Some(16), 16)]
    #[case::no_soft_limit_read(None, true, 1, Some(32), 32)]
    fn shared_limits_follow_the_rule(
        #[case] soft: Option<u64>,
        #[case] has_main: bool,
        #[case] downstream: usize,
        #[case] main: Option<usize>,
        #[case] each_downstream: usize,
    ) {
        assert_eq!(
            shared_temp_file_limits(soft, CHAIN_RESERVE, has_main, downstream),
            SharedTempFileLimits { main, downstream: each_downstream }
        );
    }

    /// The peak: during main's merge, all of main's runs plus a
    /// consolidation's half of each downstream limit; afterwards every
    /// downstream run.
    #[rstest]
    #[case::side_only(480, true, 1, 720)]
    #[case::side_and_trailing(240, true, 2, 480)]
    #[case::no_main(480, false, 2, 960)]
    #[case::even_tie(100, true, 2, 200)]
    #[case::odd_limit_rounds_the_half_up(101, true, 1, 152)]
    #[case::floor(16, true, 1, 24)]
    fn shared_peak_follows_the_rule(
        #[case] limit: usize,
        #[case] has_main: bool,
        #[case] downstream: usize,
        #[case] peak: usize,
    ) {
        assert_eq!(shared_temp_file_peak(limit, has_main, downstream), peak);
    }

    /// The peak of split limits, including the floored shares that overrun
    /// a small budget (`ulimit -n 80` leaves 16: main 16 + 2 x 8 during its
    /// merge).
    #[rstest]
    #[case::side_only(Some(480), 480, 1, 720)]
    #[case::side_and_trailing(Some(480), 240, 2, 720)]
    #[case::floored_side_and_trailing(Some(16), 16, 2, 32)]
    #[case::no_main(None, 480, 2, 960)]
    fn split_peak_follows_the_rule(
        #[case] main: Option<usize>,
        #[case] each: usize,
        #[case] downstream: usize,
        #[case] peak: usize,
    ) {
        assert_eq!(SharedTempFileLimits { main, downstream: each }.peak(downstream), peak);
    }

    /// Whatever the rule returns fits the budget at both peaks, computed from
    /// each sort's own limit, unless a share was raised to the floor.
    #[rstest]
    fn auto_limits_fit_their_budget(
        #[values(256, 1024, 4096)] soft: u64,
        #[values(1, 2)] downstream: usize,
        #[values(true, false)] has_main: bool,
    ) {
        let limits = shared_temp_file_limits(Some(soft), CHAIN_RESERVE, has_main, downstream);
        let main = limits.main.unwrap_or(0);
        assert_eq!(limits.main.is_some(), has_main);
        let raised =
            limits.main.is_some_and(|m| m == MIN_TEMP_FILES) || limits.downstream == MIN_TEMP_FILES;
        let during_main_merge = main + limits.downstream.div_ceil(2) * downstream;
        let after_main_merge = limits.downstream * downstream;
        assert_eq!(limits.peak(downstream), during_main_merge.max(after_main_merge));
        let budget = usize::try_from(soft - CHAIN_RESERVE).unwrap();
        assert!(
            raised || limits.peak(downstream) <= budget,
            "{limits:?}: peaks {during_main_merge} / {after_main_merge} over {budget}"
        );
    }
}

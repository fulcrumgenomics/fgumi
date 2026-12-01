//! One [`UmiAssigner::assign`](fgumi_umi::assigner::UmiAssigner::assign) call, as recorded
//! by [`assign_umis_with_census`](super::assign_umis_with_census) for the hidden
//! `fgumi group --assign-census` option.
//!
//! The calls are aggregated and written by `crate::commands::group_census`.

use std::time::{Duration, Instant};

use ahash::AHashSet;

/// One `assign` call, as seen by the census.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct AssignCall {
    /// UMIs (one per template) passed to the call.
    templates: usize,
    /// Distinct UMI strings among them.
    distinct_umis: usize,
    /// Time spent in the call.
    assign: Duration,
    /// Time the census itself spent on this call (counting distinct UMIs), which is
    /// subtracted from the position group's processing time.
    overhead: Duration,
}

impl AssignCall {
    /// Counts the distinct UMIs in `umis`, timing the count as census overhead. The
    /// assign time is filled in by [`Self::with_assign`].
    pub(crate) fn count(umis: &[String]) -> Self {
        let start = Instant::now();
        let distinct_umis = umis.iter().collect::<AHashSet<&String>>().len();
        Self {
            templates: umis.len(),
            distinct_umis,
            assign: Duration::ZERO,
            overhead: start.elapsed(),
        }
    }

    /// Returns this call with its assign time set.
    #[must_use]
    pub(crate) fn with_assign(self, assign: Duration) -> Self {
        Self { assign, ..self }
    }

    /// A call with the given counts and times, for tests of the census aggregation.
    #[cfg(test)]
    pub(crate) fn from_parts(
        templates: usize,
        distinct_umis: usize,
        assign: Duration,
        overhead: Duration,
    ) -> Self {
        Self { templates, distinct_umis, assign, overhead }
    }

    /// UMIs (one per template) passed to the call.
    pub(crate) fn templates(&self) -> usize {
        self.templates
    }

    /// Distinct UMI strings among them, compared as given (no case folding).
    pub(crate) fn distinct_umis(&self) -> usize {
        self.distinct_umis
    }

    /// Time spent in the call.
    pub(crate) fn assign(&self) -> Duration {
        self.assign
    }

    /// Time the census spent counting this call's distinct UMIs.
    pub(crate) fn overhead(&self) -> Duration {
        self.overhead
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    #[rstest]
    #[case::empty(&[], 0, 0)]
    #[case::all_distinct(&["AAAA", "CCCC", "GGGG"], 3, 3)]
    #[case::duplicates(&["AAAA", "AAAA", "CCCC", "AAAA"], 4, 2)]
    #[case::swapped_paired_halves_counted_as_given(&["aa:AC-bb:GT", "bb:GT-aa:AC"], 2, 2)]
    #[case::case_sensitive_as_given(&["ACGT", "acgt"], 2, 2)]
    fn count_counts_templates_and_distinct_strings(
        #[case] umis: &[&str],
        #[case] templates: usize,
        #[case] distinct_umis: usize,
    ) {
        let umis: Vec<String> = umis.iter().map(|u| (*u).to_string()).collect();
        let counted = AssignCall::count(&umis);
        assert_eq!((counted.templates(), counted.distinct_umis()), (templates, distinct_umis));
        assert_eq!(counted.assign(), Duration::ZERO);
    }

    #[test]
    fn with_assign_sets_only_the_assign_time() {
        let umis = vec!["AAAA".to_string(), "AAAA".to_string()];
        let counted = AssignCall::count(&umis);
        let timed = counted.with_assign(Duration::from_nanos(42));
        assert_eq!(timed.assign(), Duration::from_nanos(42));
        assert_eq!(
            (timed.templates(), timed.distinct_umis(), timed.overhead()),
            (counted.templates(), counted.distinct_umis(), counted.overhead())
        );
    }
}

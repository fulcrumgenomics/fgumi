//! Census of the UMI assignment calls `fgumi group` makes, for sizing the assigners.
//!
//! Assignment cost follows the number of distinct UMIs handed to one
//! [`UmiAssigner::assign`](fgumi_umi::assigner::UmiAssigner::assign) call. `group`
//! makes one call per pair-orientation subgroup of a position group (one per group for
//! the paired strategy), after template filtering. `--metrics`' `position_group_sizes.txt`
//! cannot show that: it counts the UMI families each position group produced (summed over
//! its orientation subgroups, after assignment), so it counts neither templates nor the
//! distinct UMIs an `assign` call receives. This census records what each call actually
//! received and how long it took, inside a real run, so it covers every filter, the
//! orientation split, `--allow-unmapped` and `--min-umi-length` (counted after truncation,
//! one call per prefix split for an identity-only assigner) exactly as `group` applies
//! them.
//!
//! Enabled by the hidden `fgumi group --assign-census PREFIX` option, which writes:
//!
//! - `PREFIX.assign_calls.txt`: one row per distinct `(templates, distinct_umis)` pair
//!   of an `assign` call, with the number of such calls and their summed assign time.
//! - `PREFIX.position_groups.txt`: one row per distinct `(templates,
//!   max_distinct_umis)` pair of a position group, with the number of such groups,
//!   their summed assign time and their summed processing time, so assignment's share
//!   of the group step can be read off per group size. A position group none of whose
//!   templates pass filtering makes no `assign` call and is not recorded.
//!
//! Times are wall-clock nanoseconds on the worker thread.
//!
//! - `assign_ns` covers only the `assign` calls, never assigner construction. It is
//!   therefore comparable to the `umi_assigner_threshold` bench's `parallel_reused/t<N>`
//!   arm (reset + assign on an assigner built once), not to its `parallel/t<N>` arm
//!   (construct + assign).
//! - `process_ns` covers one position group's work in the group step
//!   (`build_group_process_step`): building templates, filtering, assigner construction
//!   when the assigner is built per group, `assigner.reset()`, UMI extraction,
//!   assignment, the MI sort, the `--realign-window` windows when requested, and family
//!   counting, minus the census's own distinct-UMI counting. The assigner is built per
//!   group only for `--strategy paired` under `--parallel-group-min-templates` without
//!   `--allow-unmapped`; a parallel assigner then builds its own rayon pool inside each
//!   group's time. In every other case one assigner is built per batch, before the
//!   per-group loop, and that construction is not covered; nor is dropping a per-group
//!   assigner (its pool's teardown), which happens after the group's time is taken.
//!   Serialization and compression run in later pipeline steps and are not covered.
//! - The run's shared assigner pool (`edit` and `adjacency` at `--edits 2` or more) is
//!   built lazily, inside the first `assign` call routed to it, so that call's
//!   `assign_ns` and its group's `process_ns` also carry the pool's one-time thread spawn.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::time::Duration;

use anyhow::Result;
use serde::{Deserialize, Serialize};

use crate::commands::common::append_suffix;
use crate::umi::census::AssignCall;

/// File suffix (after `PREFIX.`) of the per-call census.
const ASSIGN_CALLS_SUFFIX: &str = "assign_calls.txt";
/// File suffix (after `PREFIX.`) of the per-position-group census.
const POSITION_GROUPS_SUFFIX: &str = "position_groups.txt";

/// The files `--assign-census PREFIX` writes: the per-call and the per-position-group
/// census.
///
/// # Errors
///
/// Returns an error if `prefix` does not name a file (see [`append_suffix`]).
pub(crate) fn census_paths(prefix: &Path) -> Result<[PathBuf; 2]> {
    Ok([
        append_suffix(prefix, ASSIGN_CALLS_SUFFIX)?,
        append_suffix(prefix, POSITION_GROUPS_SUFFIX)?,
    ])
}

/// A row of `PREFIX.assign_calls.txt`.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
struct AssignCallCensusRow {
    /// UMIs (one per template) passed to each call.
    templates: u64,
    /// Distinct UMI strings among them.
    distinct_umis: u64,
    /// Number of calls with this `(templates, distinct_umis)`.
    calls: u64,
    /// Summed time in those calls, in nanoseconds.
    assign_ns: u64,
}

/// A row of `PREFIX.position_groups.txt`.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
struct PositionGroupCensusRow {
    /// Templates in each position group that passed filtering.
    templates: u64,
    /// The largest `distinct_umis` of any one `assign` call for the group.
    max_distinct_umis: u64,
    /// Number of position groups with this `(templates, max_distinct_umis)`.
    groups: u64,
    /// Summed number of `assign` calls those groups made.
    calls: u64,
    /// Summed time in those calls, in nanoseconds.
    assign_ns: u64,
    /// Summed time processing those groups in the group step, in nanoseconds.
    process_ns: u64,
}

/// Accumulated census, one per pipeline worker, merged at the end of the run.
///
/// Keyed histograms rather than one row per call, so memory stays bounded by the number
/// of distinct sizes, not by the number of position groups. Each map holds the output row
/// itself under its key columns, so the rows come out already in key order.
#[derive(Debug, Default)]
pub(crate) struct AssignCensus {
    calls: BTreeMap<(u64, u64), AssignCallCensusRow>,
    groups: BTreeMap<(u64, u64), PositionGroupCensusRow>,
}

/// Saturating nanoseconds of `d`, so a pathological duration cannot panic the run.
fn nanos(d: Duration) -> u64 {
    u64::try_from(d.as_nanos()).unwrap_or(u64::MAX)
}

impl AssignCensus {
    /// The per-call row for `(templates, distinct_umis)`, inserted empty if absent.
    fn call_row(&mut self, templates: u64, distinct_umis: u64) -> &mut AssignCallCensusRow {
        self.calls.entry((templates, distinct_umis)).or_insert_with(|| AssignCallCensusRow {
            templates,
            distinct_umis,
            ..AssignCallCensusRow::default()
        })
    }

    /// The per-group row for `(templates, max_distinct_umis)`, inserted empty if absent.
    fn group_row(&mut self, templates: u64, max_distinct_umis: u64) -> &mut PositionGroupCensusRow {
        self.groups.entry((templates, max_distinct_umis)).or_insert_with(|| {
            PositionGroupCensusRow {
                templates,
                max_distinct_umis,
                ..PositionGroupCensusRow::default()
            }
        })
    }

    /// Records one position group of `templates` filtered templates that made `calls`
    /// and took `elapsed` in the group step, census bookkeeping included.
    pub(crate) fn record_group(
        &mut self,
        templates: usize,
        calls: &[AssignCall],
        elapsed: Duration,
    ) {
        let mut max_distinct = 0;
        let mut assign = Duration::ZERO;
        let mut overhead = Duration::ZERO;
        for call in calls {
            let distinct = call.distinct_umis() as u64;
            let row = self.call_row(call.templates() as u64, distinct);
            row.calls += 1;
            row.assign_ns = row.assign_ns.saturating_add(nanos(call.assign()));
            max_distinct = max_distinct.max(distinct);
            assign += call.assign();
            overhead += call.overhead();
        }
        let row = self.group_row(templates as u64, max_distinct);
        row.groups += 1;
        row.calls += calls.len() as u64;
        row.assign_ns = row.assign_ns.saturating_add(nanos(assign));
        row.process_ns = row.process_ns.saturating_add(nanos(elapsed.saturating_sub(overhead)));
    }

    /// Adds `other`'s counts into this census.
    pub(crate) fn merge(&mut self, other: &Self) {
        for theirs in other.calls.values() {
            let ours = self.call_row(theirs.templates, theirs.distinct_umis);
            ours.calls += theirs.calls;
            ours.assign_ns = ours.assign_ns.saturating_add(theirs.assign_ns);
        }
        for theirs in other.groups.values() {
            let ours = self.group_row(theirs.templates, theirs.max_distinct_umis);
            ours.groups += theirs.groups;
            ours.calls += theirs.calls;
            ours.assign_ns = ours.assign_ns.saturating_add(theirs.assign_ns);
            ours.process_ns = ours.process_ns.saturating_add(theirs.process_ns);
        }
    }

    /// Per-call rows, in `(templates, distinct_umis)` order.
    fn call_rows(&self) -> Vec<AssignCallCensusRow> {
        self.calls.values().cloned().collect()
    }

    /// Per-position-group rows, in `(templates, max_distinct_umis)` order.
    fn group_rows(&self) -> Vec<PositionGroupCensusRow> {
        self.groups.values().cloned().collect()
    }

    /// Writes `PREFIX.assign_calls.txt` and `PREFIX.position_groups.txt`.
    ///
    /// # Errors
    ///
    /// Returns an error if `prefix` does not name a file or a file cannot be written.
    pub(crate) fn write(&self, prefix: &Path) -> Result<()> {
        let [calls_path, groups_path] = census_paths(prefix)?;
        crate::metrics::writer::write_metrics(
            &calls_path,
            &self.call_rows(),
            "assign-call census",
        )?;
        crate::metrics::writer::write_metrics(
            &groups_path,
            &self.group_rows(),
            "position-group census",
        )?;
        log::info!("Wrote assign census to {} and {}", calls_path.display(), groups_path.display());
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call(
        templates: usize,
        distinct_umis: usize,
        assign_ns: u64,
        overhead_ns: u64,
    ) -> AssignCall {
        AssignCall::from_parts(
            templates,
            distinct_umis,
            Duration::from_nanos(assign_ns),
            Duration::from_nanos(overhead_ns),
        )
    }

    #[test]
    fn record_group_builds_both_histograms_and_subtracts_overhead() {
        let mut census = AssignCensus::default();
        // An FR/RF-split group: two calls, the larger has 7 distinct UMIs.
        census.record_group(
            15,
            &[call(10, 7, 100, 5), call(5, 3, 40, 5)],
            Duration::from_nanos(900),
        );
        // A second group with the same shape, and one with a single call.
        census.record_group(
            15,
            &[call(10, 7, 60, 0), call(5, 3, 20, 0)],
            Duration::from_nanos(500),
        );
        census.record_group(4, &[call(4, 1, 10, 0)], Duration::from_nanos(50));

        assert_eq!(
            census.call_rows(),
            vec![
                AssignCallCensusRow { templates: 4, distinct_umis: 1, calls: 1, assign_ns: 10 },
                AssignCallCensusRow { templates: 5, distinct_umis: 3, calls: 2, assign_ns: 60 },
                AssignCallCensusRow { templates: 10, distinct_umis: 7, calls: 2, assign_ns: 160 },
            ]
        );
        assert_eq!(
            census.group_rows(),
            vec![
                PositionGroupCensusRow {
                    templates: 4,
                    max_distinct_umis: 1,
                    groups: 1,
                    calls: 1,
                    assign_ns: 10,
                    process_ns: 50,
                },
                PositionGroupCensusRow {
                    templates: 15,
                    max_distinct_umis: 7,
                    groups: 2,
                    calls: 4,
                    assign_ns: 220,
                    // 900 - (5 + 5) overhead, plus 500.
                    process_ns: 1_390,
                },
            ]
        );
    }

    #[test]
    fn merge_matches_recording_into_one_census() {
        let groups: [(usize, Vec<AssignCall>, u64); 3] = [
            (15, vec![call(10, 7, 100, 5), call(5, 3, 40, 5)], 900),
            (15, vec![call(10, 7, 60, 0), call(5, 3, 20, 0)], 500),
            (4, vec![call(4, 1, 10, 0)], 50),
        ];
        let mut single = AssignCensus::default();
        let (mut left, mut right) = (AssignCensus::default(), AssignCensus::default());
        for (i, (templates, calls, elapsed)) in groups.iter().enumerate() {
            let elapsed = Duration::from_nanos(*elapsed);
            single.record_group(*templates, calls, elapsed);
            let half = if i % 2 == 0 { &mut left } else { &mut right };
            half.record_group(*templates, calls, elapsed);
        }
        left.merge(&right);
        assert_eq!(left.call_rows(), single.call_rows());
        assert_eq!(left.group_rows(), single.group_rows());
    }

    #[test]
    fn write_emits_header_only_files_when_empty_and_rows_otherwise() -> Result<()> {
        use fgoxide::io::DelimFile;

        let dir = tempfile::tempdir()?;
        let empty = dir.path().join("empty");
        AssignCensus::default().write(&empty)?;
        assert_eq!(
            std::fs::read_to_string(append_suffix(&empty, ASSIGN_CALLS_SUFFIX)?)?,
            "templates\tdistinct_umis\tcalls\tassign_ns\n"
        );
        assert_eq!(
            std::fs::read_to_string(append_suffix(&empty, POSITION_GROUPS_SUFFIX)?)?,
            "templates\tmax_distinct_umis\tgroups\tcalls\tassign_ns\tprocess_ns\n"
        );

        let mut census = AssignCensus::default();
        census.record_group(4, &[call(4, 1, 10, 0)], Duration::from_nanos(50));
        let prefix = dir.path().join("run");
        census.write(&prefix)?;
        let calls: Vec<AssignCallCensusRow> =
            DelimFile::default().read_tsv(&append_suffix(&prefix, ASSIGN_CALLS_SUFFIX)?)?;
        assert_eq!(calls, census.call_rows());
        let groups: Vec<PositionGroupCensusRow> =
            DelimFile::default().read_tsv(&append_suffix(&prefix, POSITION_GROUPS_SUFFIX)?)?;
        assert_eq!(groups, census.group_rows());
        Ok(())
    }
}

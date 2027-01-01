//! Chain builder for `Stage::Group`.
//!
//! Phase 2 (T2.17) held the full ~500-LOC chain construction here.
//! Phase 3 (T3a.7) lifts that logic into
//! [`crate::pipeline::chains::builder::ChainBuilder`]; this module
//! now holds the group-specific types and step factories that the builder
//! imports: `GroupFinalizeHook`, `GroupMetricsFinalizeHook` and the step-factory
//! functions used by `ChainBuilder::add_group`.
//!
//! Mirrors the dedup (6423252), filter (8eead93), clip (8e95428) reference
//! migrations.

use std::io;
use std::sync::Arc;

use anyhow::Result;

use crate::commands::group::{
    GroupMetricsAccumulator, build_grouping_metrics, write_metrics_for_chain,
};
use crate::grouper::ProcessedPositionGroup;
use crate::half_mapped::block::JoinCounts;
use crate::logging::OperationTimer;
use crate::per_thread_accumulator::PerThreadAccumulator;
use crate::pipeline::chains::FinalizeHook;
use crate::pipeline::steps::group::join::{CarriedStamp, stamp_carried};
use crate::pipeline::steps::group::position::{
    BatchedPendingPositionGroups, BatchedProcessedPositionGroups, BatchedRawPositionGroups,
};
use crate::pipeline::steps::group::processor::GroupProcessor;
use crate::pipeline::steps::half_mapped_join::{JoinCommand, warn_late};
use crate::pipeline::steps::process::{
    MiAssign, ProcessOrdered, ProcessWithWorkerState, mi_assign, process_ordered,
};
use crate::pipeline::steps::serialize_processed::{
    SerializeState, build_serialize_processed_groups_step,
};
use crate::pipeline::steps::types::DecompressedBlock;

// ─────────────────────────────────────────────────────────────────────────────
// Finalize hooks
// ─────────────────────────────────────────────────────────────────────────────

/// Sum the per-thread group counters. Reads without draining, so both group finalize hooks
/// can reduce the same accumulators.
fn reduce_group_metrics(
    accumulators: &PerThreadAccumulator<GroupMetricsAccumulator>,
) -> GroupMetricsAccumulator {
    let mut totals = GroupMetricsAccumulator::default();
    for slot in accumulators.slots() {
        totals.merge(&slot.lock());
    }
    totals
}

/// Always-run finalize hook for group: logs the UMI grouping summary, which covers only the
/// records processed so far when the run failed. Files and completion lines belong to the
/// success-only [`GroupMetricsFinalizeHook`].
///
/// `pub(crate)` so `ChainBuilder` can construct and register it in
/// `add_group`.
pub(crate) struct GroupFinalizeHook {
    pub(crate) accumulators: Arc<PerThreadAccumulator<GroupMetricsAccumulator>>,
}

impl FinalizeHook for GroupFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        let totals = reduce_group_metrics(&self.accumulators);
        let metrics = build_grouping_metrics(&totals.filter_counts, &totals.family_sizes);
        crate::logging::log_umi_grouping_summary(&metrics);
        crate::umi::warn_too_long_to_correct(totals.too_long_to_correct);
        Ok(())
    }
}

/// Success-only finalize hook for group: writes the optional metrics files (family-size
/// histogram, grouping metrics, the `--metrics PREFIX` outputs and the assign census) and
/// logs completion. A failed run never reaches it, so it leaves no partial counts on disk.
///
/// `pub(crate)` so `ChainBuilder` can construct and register it in
/// `add_group`.
pub(crate) struct GroupMetricsFinalizeHook {
    pub(crate) accumulators: Arc<PerThreadAccumulator<GroupMetricsAccumulator>>,
    pub(crate) output_path: std::path::PathBuf,
    pub(crate) family_size_histogram: Option<std::path::PathBuf>,
    pub(crate) grouping_metrics: Option<std::path::PathBuf>,
    pub(crate) metrics_prefix: Option<std::path::PathBuf>,
    /// Output prefix of the hidden `--assign-census`; `None` when it is off.
    pub(crate) assign_census: Option<std::path::PathBuf>,
    /// The `--group::output` side output, when the chain writes one.
    pub(crate) side_output: Option<std::path::PathBuf>,
    pub(crate) timer: OperationTimer,
    /// With the half-mapped join: what became of the half-mapped templates, filled in by the
    /// `JoinHalfMapped` step when its input drains. `None` without it.
    pub(crate) half_mapped: Option<Arc<parking_lot::Mutex<JoinCounts>>>,
    /// Set when the run warned about input that mixes stamped and unstamped half-mapped
    /// templates, so the end-of-run count of unstamped ones refers to that warning.
    pub(crate) mixed_half_mapped_warned: Arc<std::sync::atomic::AtomicBool>,
}

impl FinalizeHook for GroupMetricsFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        use log::info;

        let GroupMetricsFinalizeHook {
            accumulators,
            output_path,
            family_size_histogram,
            grouping_metrics,
            metrics_prefix,
            assign_census,
            side_output,
            timer,
            half_mapped,
            mixed_half_mapped_warned,
        } = *self;

        let totals = reduce_group_metrics(&accumulators);
        let metrics = build_grouping_metrics(&totals.filter_counts, &totals.family_sizes);

        // Logged here, not in the always-run hook: the join fills in its counts only once its
        // input drains, so those of a failed run could be zeros.
        let half_mapped = half_mapped.map(|counts| *counts.lock());
        if let Some(counts) = &half_mapped {
            log_half_mapped_counts(
                counts,
                mixed_half_mapped_warned.load(std::sync::atomic::Ordering::Relaxed),
            );
        }

        // Write individual flag outputs and --metrics prefix outputs when any
        // output path was requested.
        if family_size_histogram.is_some() || grouping_metrics.is_some() || metrics_prefix.is_some()
        {
            write_metrics_for_chain(
                &metrics,
                &totals.family_sizes,
                &totals.position_group_sizes,
                family_size_histogram.as_deref(),
                grouping_metrics.as_deref(),
                metrics_prefix.as_deref(),
                half_mapped.as_ref(),
            )?;
        }

        if let Some(prefix) = &assign_census {
            totals.census.write(prefix)?;
        }

        timer.log_completion(metrics.accepted_records);

        info!("Wrote output to {}", output_path.display());
        if let Some(path) = &side_output {
            info!("Grouped reads also written to {}", path.display());
        }
        info!("group completed successfully");
        info!("Records accepted by group: {}", metrics.accepted_records);

        Ok(())
    }
}

/// Logs what became of the half-mapped templates under the half-mapped join, and warns once for
/// each cause of those not joined because they came late ([`warn_late`]; `mixed` when the input
/// also has stamped ones and the run warned about that).
fn log_half_mapped_counts(counts: &JoinCounts, mixed: bool) {
    log::info!(
        "Half-mapped templates: {} seen, {} joined at a lower end, {} joined at an upper end, \
         {} ambiguous, {} with no match, {} late; {} of those joined were joined to a pair across \
         contigs, and {} through another half-mapped template",
        counts.seen,
        counts.joined_lower,
        counts.joined_upper,
        counts.ambiguous,
        counts.no_match,
        counts.late,
        counts.joined_cross,
        counts.joined_chained,
    );
    warn_late(JoinCommand::Group, counts, mixed);
}

// ─────────────────────────────────────────────────────────────────────────────
// Step factories — extracted from build_group_chain (T3a.7).
//
// Each factory receives its captured state as plain arguments and returns the
// concrete step type. Returning `impl Step<...>` is blocked here because the
// closure types embed in opaque-return position and cannot name themselves, so
// we return the concrete `Process*` structs directly (the same pattern used by
// the dedup factories in `chains::commands::dedup`).
// ─────────────────────────────────────────────────────────────────────────────

/// Build the `GroupProcess` step: parallel, `ByItemOrdinal`. Filters
/// templates, assigns UMI groups, tracks per-thread family-size and filter
/// metrics, and emits [`BatchedProcessedPositionGroups`].
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_group`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_group_process_step(
    limit_bytes: u64,
    processor: Arc<GroupProcessor>,
) -> ProcessOrdered<
    BatchedRawPositionGroups,
    BatchedProcessedPositionGroups,
    impl Fn(BatchedRawPositionGroups) -> io::Result<BatchedProcessedPositionGroups>
    + Send
    + Sync
    + 'static,
> {
    process_ordered::<BatchedRawPositionGroups, BatchedProcessedPositionGroups, _>(
        "GroupProcess",
        limit_bytes,
        move |item: BatchedRawPositionGroups| -> io::Result<BatchedProcessedPositionGroups> {
            let BatchedRawPositionGroups { batch_serial, groups, .. } = item;
            let batch_assigner = processor.batch_assigner();
            let mut processed_batch: Vec<ProcessedPositionGroup> = Vec::with_capacity(groups.len());
            for group in groups {
                let group = processor.assign(group, Some(batch_assigner.as_ref()))?;
                processed_batch.push(processor.finish(group)?);
            }
            Ok(BatchedProcessedPositionGroups::new(batch_serial, processed_batch))
        },
    )
}

/// Build the `GroupAssign` step used with the half-mapped join: parallel, `ByItemOrdinal`.
/// Filters templates and assigns UMI groups like [`build_group_process_step`], but leaves each
/// group unfinished ([`BatchedPendingPositionGroups`]) for the serial `JoinHalfMapped` step;
/// [`build_group_finish_step`] finishes it once half-mapped templates have joined it.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_group`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_group_assign_step(
    limit_bytes: u64,
    processor: Arc<GroupProcessor>,
) -> ProcessOrdered<
    BatchedRawPositionGroups,
    BatchedPendingPositionGroups,
    impl Fn(BatchedRawPositionGroups) -> io::Result<BatchedPendingPositionGroups>
    + Send
    + Sync
    + 'static,
> {
    process_ordered::<BatchedRawPositionGroups, BatchedPendingPositionGroups, _>(
        "GroupAssign",
        limit_bytes,
        move |item: BatchedRawPositionGroups| -> io::Result<BatchedPendingPositionGroups> {
            let BatchedRawPositionGroups { batch_serial, groups, .. } = item;
            let batch_assigner = processor.batch_assigner();
            let groups = groups
                .into_iter()
                .map(|group| processor.assign(group, Some(batch_assigner.as_ref())))
                .collect::<io::Result<Vec<_>>>()?;
            Ok(BatchedPendingPositionGroups { batch_serial, groups, carried: Vec::new() })
        },
    )
}

/// Build the `GroupFinish` step used with the half-mapped join: parallel, `ByItemOrdinal`.
/// Finishes each group the serial `JoinHalfMapped` step lets go ([`GroupProcessor::finish`]),
/// as [`build_group_process_step`] does without the join.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_group`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_group_finish_step(
    limit_bytes: u64,
    processor: Arc<GroupProcessor>,
) -> ProcessOrdered<
    BatchedPendingPositionGroups,
    BatchedProcessedPositionGroups,
    impl Fn(BatchedPendingPositionGroups) -> io::Result<BatchedProcessedPositionGroups>
    + Send
    + Sync
    + 'static,
> {
    process_ordered::<BatchedPendingPositionGroups, BatchedProcessedPositionGroups, _>(
        "GroupFinish",
        limit_bytes,
        move |item: BatchedPendingPositionGroups| -> io::Result<BatchedProcessedPositionGroups> {
            let BatchedPendingPositionGroups { batch_serial, mut groups, carried } = item;
            for CarriedStamp { group, own } in carried {
                stamp_carried(&mut groups[group], own)?;
            }
            let groups = groups
                .into_iter()
                .map(|group| processor.finish(group))
                .collect::<io::Result<Vec<_>>>()?;
            Ok(BatchedProcessedPositionGroups::new(batch_serial, groups))
        },
    )
}

/// Build the `MiAssignGroups` step: serial, `ByItemOrdinal`. Assigns
/// monotonically increasing MI offsets to each batch of processed position
/// groups.
///
/// Group uses [`BatchedProcessedPositionGroups`] (not the dedup-specific
/// `BatchedProcessedDedupGroups`), so this factory is distinct from
/// `chains::commands::dedup::build_mi_assign_step`.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_group`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_group_mi_assign_step(
    limit_bytes: u64,
) -> MiAssign<
    BatchedProcessedPositionGroups,
    BatchedProcessedPositionGroups,
    impl Fn(&mut u64, BatchedProcessedPositionGroups) -> io::Result<BatchedProcessedPositionGroups>
    + Send
    + Sync
    + 'static,
> {
    mi_assign::<BatchedProcessedPositionGroups, BatchedProcessedPositionGroups, _>(
        "MiAssignGroups",
        limit_bytes,
        move |next_mi: &mut u64, mut item: BatchedProcessedPositionGroups| {
            assign_mi_offsets(next_mi, &mut item)?;
            Ok(item)
        },
    )
}

/// Assign global `MoleculeId` offsets to every template in `item`, advancing the
/// running `next_mi` counter by each group's `distinct_mi_count`.
///
/// Each group reserves a contiguous block `[base, base + distinct_mi_count)`
/// from the global counter and shifts its templates' local MI ids by `base`.
/// A group whose block was reserved when it was read (`mi_base`, set by the
/// half-mapped join in input order) is shifted by that base instead, and the
/// counter is left as it is.
///
/// # Errors
///
/// Returns an [`io::Error`] if the cumulative MI counter would exceed
/// [`u64::MAX`].
fn assign_mi_offsets(
    next_mi: &mut u64,
    item: &mut BatchedProcessedPositionGroups,
) -> io::Result<()> {
    for processed in &mut item.groups {
        let base = if let Some(base) = processed.mi_base {
            base
        } else {
            let base = *next_mi;
            *next_mi = next_mi.checked_add(processed.distinct_mi_count).ok_or_else(|| {
                io::Error::other(
                    "MoleculeId offset overflow: cumulative MI counter \
                     exceeded u64::MAX",
                )
            })?;
            base
        };
        for template in &mut processed.templates {
            template.mi = template.mi.with_offset(base);
        }
        if let Some(windows) = &mut processed.windows {
            windows.rebase(base);
        }
    }
    Ok(())
}

/// Build the `SerializeGroups` step for group: parallel, `ByItemOrdinal`.
/// Serializes each [`BatchedProcessedPositionGroups`] to raw BAM bytes
/// ([`DecompressedBlock`]).
///
/// Delegates to the shared
/// [`build_serialize_processed_groups_step`][`crate::pipeline::steps::serialize_processed::build_serialize_processed_groups_step`]
/// used by both the standalone `fgumi group` chain and the runall
/// `--stop-after group` fused path.
///
/// Only included in the chain when the stage is
/// [`StagePosition::Terminal`][`crate::pipeline::chains::builder::StagePosition`];
/// for `Intermediate` the chain tail stays as [`BatchedProcessedPositionGroups`]
/// for the next stage's input.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_group`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_group_serialize_step(
    limit_bytes: u64,
    assign_tag_bytes: [u8; 2],
    progress_counter: Arc<std::sync::atomic::AtomicU64>,
) -> ProcessWithWorkerState<
    BatchedProcessedPositionGroups,
    DecompressedBlock,
    impl Fn(&mut SerializeState, BatchedProcessedPositionGroups) -> io::Result<DecompressedBlock>
    + Send
    + Sync
    + 'static,
    SerializeState,
    impl Fn() -> SerializeState + Send + Sync + 'static,
> {
    build_serialize_processed_groups_step(limit_bytes, assign_tag_bytes, progress_counter)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::grouper::ProcessedPositionGroup;
    use crate::template::Template;
    use ahash::AHashMap;
    use fgumi_metrics::TemplateFilterCounts;
    use fgumi_umi::MoleculeId;

    /// Build a [`ProcessedPositionGroup`] carrying `distinct_mi_count` and the
    /// given local-id templates (each as a `MoleculeId::Single`).
    fn make_group(distinct_mi_count: u64, local_ids: &[u64]) -> ProcessedPositionGroup {
        let templates = local_ids
            .iter()
            .map(|&id| {
                let mut template = Template::new();
                template.mi = MoleculeId::Single(id);
                template
            })
            .collect();
        ProcessedPositionGroup {
            templates,
            family_sizes: AHashMap::default(),
            filter_counts: TemplateFilterCounts::default(),
            input_record_count: 0,
            distinct_mi_count,
            mi_base: None,
            windows: None,
            order_keys: None,
        }
    }

    #[test]
    fn assign_mi_offsets_advances_counter_and_shifts_local_ids() {
        // Two groups; the second must be offset past the first's block.
        let mut item = BatchedProcessedPositionGroups::new(
            0,
            vec![make_group(2, &[0, 1]), make_group(3, &[0, 1, 2])],
        );
        let mut next_mi = 10;

        assign_mi_offsets(&mut next_mi, &mut item).expect("no overflow");

        // Counter advanced by 2 + 3 over the starting value of 10.
        assert_eq!(next_mi, 15);
        // First group offset by base 10.
        assert_eq!(item.groups[0].templates[0].mi, MoleculeId::Single(10));
        assert_eq!(item.groups[0].templates[1].mi, MoleculeId::Single(11));
        // Second group offset by base 12 (10 + first group's count of 2).
        assert_eq!(item.groups[1].templates[0].mi, MoleculeId::Single(12));
        assert_eq!(item.groups[1].templates[2].mi, MoleculeId::Single(14));
    }

    /// A group whose molecule ids were reserved when it was read is shifted by its own base and
    /// leaves the counter alone; the others take theirs from the counter, in order.
    #[test]
    fn assign_mi_offsets_keeps_a_base_reserved_when_the_group_was_read() {
        let reserved = ProcessedPositionGroup { mi_base: Some(3), ..make_group(2, &[0, 1]) };
        let mut item = BatchedProcessedPositionGroups::new(0, vec![reserved, make_group(1, &[0])]);
        let mut next_mi = 10;
        assign_mi_offsets(&mut next_mi, &mut item).expect("no overflow");
        assert_eq!(next_mi, 11);
        assert_eq!(item.groups[0].templates[1].mi, MoleculeId::Single(4));
        assert_eq!(item.groups[1].templates[0].mi, MoleculeId::Single(10));
    }

    #[test]
    fn assign_mi_offsets_errors_on_counter_overflow() {
        // A non-zero starting counter plus a u64::MAX block overflows.
        let mut item = BatchedProcessedPositionGroups::new(0, vec![make_group(u64::MAX, &[])]);
        let mut next_mi = 1;

        let err = assign_mi_offsets(&mut next_mi, &mut item)
            .expect_err("cumulative MI counter should overflow");
        assert_eq!(err.kind(), io::ErrorKind::Other);
        assert!(err.to_string().contains("MoleculeId offset overflow"));
    }

    /// The metrics hook writes every requested file, summed over all worker slots, after the
    /// summary hook has read the same accumulators; with no paths set it writes nothing.
    #[rstest::rstest]
    #[case::every_path(true)]
    #[case::no_paths(false)]
    fn metrics_hook_writes_the_requested_files(#[case] requested: bool) {
        use std::time::Duration;

        let dir = tempfile::tempdir().unwrap();
        let path = |name: &str| requested.then(|| dir.path().join(name));
        let accumulators = PerThreadAccumulator::<GroupMetricsAccumulator>::new(2);
        for slot in accumulators.slots() {
            let mut counts = TemplateFilterCounts::new();
            counts.record_accepted(1);
            counts.record_accepted(1);
            let mut acc = slot.lock();
            // One family of two templates per slot.
            acc.record_group([(2, 1)].into_iter().collect(), &counts);
            acc.census.record_group(2, &[], Duration::from_nanos(1));
        }

        Box::new(GroupFinalizeHook { accumulators: Arc::clone(&accumulators) }).finalize().unwrap();
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);

        Box::new(GroupMetricsFinalizeHook {
            accumulators,
            output_path: dir.path().join("out.bam"),
            family_size_histogram: path("sizes.txt"),
            grouping_metrics: path("grouping.txt"),
            metrics_prefix: path("prefix"),
            assign_census: path("census"),
            side_output: None,
            timer: OperationTimer::new("test"),
            half_mapped: None,
            mixed_half_mapped_warned: Arc::default(),
        })
        .finalize()
        .unwrap();

        let mut written: Vec<_> = std::fs::read_dir(dir.path())
            .unwrap()
            .map(|entry| entry.unwrap().file_name().into_string().unwrap())
            .collect();
        written.sort_unstable();
        let expected: &[&str] = if requested {
            &[
                "census.assign_calls.txt",
                "census.position_groups.txt",
                "grouping.txt",
                "prefix.family_sizes.txt",
                "prefix.grouping_metrics.txt",
                "prefix.position_group_sizes.txt",
                "sizes.txt",
            ]
        } else {
            &[]
        };
        assert_eq!(written, expected);
        if requested {
            let sizes = std::fs::read_to_string(dir.path().join("sizes.txt")).unwrap();
            let row: Vec<_> = sizes.lines().nth(1).unwrap().split('\t').take(2).collect();
            assert_eq!(row, ["2", "2"], "families of size 2, one from each slot: {sizes}");
            let census =
                std::fs::read_to_string(dir.path().join("census.position_groups.txt")).unwrap();
            let groups = census.lines().nth(1).unwrap().split('\t').nth(2);
            assert_eq!(groups, Some("2"), "one position group from each slot: {census}");
        }
    }
}

//! Chain builder for `Stage::Group`.
//!
//! Phase 2 (T2.17) held the full ~500-LOC chain construction here.
//! Phase 3 (T3a.7) lifts that logic into
//! [`crate::pipeline::chains::builder::ChainBuilder`]; this module
//! now holds the group-specific types and step factories that the builder
//! imports: `GroupFinalizeHook` and the step-factory functions used by
//! `ChainBuilder::add_group`.
//!
//! Mirrors the dedup (6423252), filter (8eead93), clip (8e95428) reference
//! migrations.

use std::io;
use std::sync::Arc;

use ahash::AHashMap;
use anyhow::Result;
use fgumi_metrics::TemplateFilterCounts;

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
use crate::pipeline::steps::process::{
    MiAssign, ProcessOrdered, ProcessWithWorkerState, mi_assign, process_ordered,
};
use crate::pipeline::steps::serialize_processed::{
    SerializeState, build_serialize_processed_groups_step,
};
use crate::pipeline::steps::types::DecompressedBlock;

// ─────────────────────────────────────────────────────────────────────────────
// GroupFinalizeHook
// ─────────────────────────────────────────────────────────────────────────────

/// Post-pipeline finalize hook for group. Reduces per-thread metric
/// accumulators, writes the optional metrics files (family-size histogram,
/// grouping-metrics, position-group-size histogram, and `--metrics PREFIX`
/// outputs), logs the UMI grouping summary banner, and calls
/// `timer.log_completion`.
///
/// `pub(crate)` so `ChainBuilder` can construct and register it in
/// `add_group`.
pub(crate) struct GroupFinalizeHook {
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

impl FinalizeHook for GroupFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        use crate::logging::log_umi_grouping_summary;
        use log::info;

        let GroupFinalizeHook {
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

        // Reduce per-thread accumulators.
        let mut family_size_counter: AHashMap<usize, u64> = AHashMap::new();
        let mut position_group_size_counter: AHashMap<usize, u64> = AHashMap::new();
        let mut total_filter_counts = TemplateFilterCounts::new();
        let mut too_long_to_correct = 0;
        let mut census = crate::commands::group_census::AssignCensus::default();
        for slot in accumulators.slots() {
            let acc = slot.lock();
            too_long_to_correct += acc.too_long_to_correct;
            census.merge(&acc.census);
            for (&size, &count) in &acc.family_sizes {
                *family_size_counter.entry(size).or_insert(0) += count;
            }
            for (&size, &count) in &acc.position_group_sizes {
                *position_group_size_counter.entry(size).or_insert(0) += count;
            }
            total_filter_counts.merge(&acc.filter_counts);
        }

        let metrics = build_grouping_metrics(&total_filter_counts, &family_size_counter);

        // Log summary banner (verbatim from the original execute).
        log_umi_grouping_summary(&metrics);
        crate::umi::warn_too_long_to_correct(too_long_to_correct);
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
                &family_size_counter,
                &position_group_size_counter,
                family_size_histogram.as_deref(),
                grouping_metrics.as_deref(),
                metrics_prefix.as_deref(),
                half_mapped.as_ref(),
            )?;
        }

        if let Some(prefix) = &assign_census {
            census.write(prefix)?;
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
/// each cause of those not joined because they came late: lone mates, and unstamped templates
/// (see [`unstamped_input_warning`]; `mixed` when the input also has stamped ones and the run
/// warned about that), each with its own count.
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
    let lone = counts.late_lone;
    if lone > 0 {
        log::warn!(
            "{lone} half-mapped templates came too late to be joined (column half_mapped_late): \
             lone mates, whose other primary read is missing, are never joined"
        );
    }
    let unstamped = counts.late - lone;
    if unstamped > 0 {
        log::warn!("{}", unstamped_input_warning("group", unstamped, mixed));
    }
}

/// The one warning `command` (`group`, the only command that joins) gives for `late` half-mapped
/// templates that are not lone mates: they carry no stamp, so they were processed as with
/// `--no-half-mapped-join`. When the input is `mixed` (the run already warned that it mixes stamped
/// and unstamped half-mapped templates, with the causes and the remedy), it gives the count and
/// refers to that warning.
pub(crate) fn unstamped_input_warning(command: &str, late: u64, mixed: bool) -> String {
    if mixed {
        return format!(
            "{late} half-mapped templates were not joined (column half_mapped_late): they are the \
             unstamped ones \
             of the input that mixes stamped and unstamped half-mapped templates (see the \
             warning above), so '{command}' processed them as with --no-half-mapped-join"
        );
    }
    format!(
        "{late} half-mapped templates were not joined (column half_mapped_late): they are not \
         stamped (no tc form from 'fgumi zipper' on them, as in output of 'fgumi zipper \
         --no-half-mapped-join' or '--skip-tc-tags', an older fgumi, or another tool), so \
         '{command}' processed them as with --no-half-mapped-join. To join them, re-run \
         'fgumi zipper' (without those options), then 'fgumi sort --order template-coordinate'"
    )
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
    use fgumi_umi::MoleculeId;
    use rstest::rstest;

    /// The end-of-run warning for unstamped half-mapped templates gives the count (and `group`'s
    /// column) and, unless the run already warned that the input mixes stamping, the causes and
    /// the fix; after that warning it refers to it instead of repeating them.
    #[rstest]
    #[case::group(
        "group",
        false,
        "3 half-mapped templates were not joined (column half_mapped_late): they are not stamped \
         (no tc form from 'fgumi zipper' on them, as in output of 'fgumi zipper \
         --no-half-mapped-join' or '--skip-tc-tags', an older fgumi, or another tool), so 'group' \
         processed them as with --no-half-mapped-join. To join them, re-run 'fgumi zipper' \
         (without those options), then 'fgumi sort --order template-coordinate'"
    )]
    #[case::group_mixed(
        "group",
        true,
        "3 half-mapped templates were not joined (column half_mapped_late): they are the \
         unstamped ones of the input that mixes stamped and unstamped half-mapped templates (see \
         the warning above), so 'group' processed them as with --no-half-mapped-join"
    )]
    fn unstamped_input_warning_text(
        #[case] command: &str,
        #[case] mixed: bool,
        #[case] expected: &str,
    ) {
        assert_eq!(unstamped_input_warning(command, 3, mixed), expected);
    }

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
}

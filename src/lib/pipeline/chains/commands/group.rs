//! Chain builder for `Stage::Group`.
//!
//! Phase 2 (T2.17) held the full ~500-LOC chain construction here.
//! Phase 3 (T3a.7) lifts that logic into
//! [`crate::pipeline::chains::builder::ChainBuilder`]; this module
//! now holds the group-specific types and step factories that the builder
//! imports: `GroupFinalizeHook` and the three step-factory functions used
//! by `ChainBuilder::add_group`.
//!
//! Mirrors the dedup (6423252), filter (8eead93), clip (8e95428) reference
//! migrations.

use std::io;
use std::sync::Arc;

use ahash::AHashMap;
use anyhow::Result;

use crate::assigner::Strategy;
use crate::commands::group::{
    GroupMetricsAccumulator, ParallelMinTemplates, assign_umi_groups_impl, build_grouping_metrics,
    create_umi_assigner, has_parallel_assigner, should_use_parallel, write_metrics_for_chain,
};
use crate::grouper::{ProcessedPositionGroup, build_templates_from_records};
use crate::logging::OperationTimer;
use crate::per_thread_accumulator::PerThreadAccumulator;
use crate::pipeline::chains::FinalizeHook;
use crate::pipeline::steps::group::position::{
    BatchedProcessedPositionGroups, BatchedRawPositionGroups,
};
use crate::pipeline::steps::process::{
    MiAssign, ProcessOrdered, ProcessWithWorkerState, mi_assign, process_ordered,
};
use crate::pipeline::steps::serialize_processed::{
    SerializeState, build_serialize_processed_groups_step,
};
use crate::pipeline::steps::types::DecompressedBlock;
use crate::template::Template;
use crate::template_filter::{TemplateFilterConfig, filter_template};
use fgumi_metrics::TemplateFilterCounts;
use fgumi_umi::AssignerPool;
use fgumi_umi::IndexThreshold;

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
    pub(crate) timer: OperationTimer,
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
            timer,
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
            )?;
        }

        if let Some(prefix) = &assign_census {
            census.write(prefix)?;
        }

        timer.log_completion(metrics.accepted_records);

        info!("Wrote output to {}", output_path.display());
        info!("group completed successfully");
        info!("Records accepted by group: {}", metrics.accepted_records);

        Ok(())
    }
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
#[allow(clippy::type_complexity, clippy::too_many_arguments, clippy::too_many_lines)]
pub(crate) fn build_group_process_step(
    limit_bytes: u64,
    strategy: Strategy,
    effective_edits: u32,
    index_threshold: IndexThreshold,
    raw_tag: [u8; 2],
    no_umi: bool,
    allow_unmapped: bool,
    parallel_group_min_templates: Option<ParallelMinTemplates>,
    num_threads: usize,
    // The run's one `--threads`-sized pool, shared by every batch's assigner.
    assigner_pool: AssignerPool,
    filter_config: TemplateFilterConfig,
    accumulators: Arc<PerThreadAccumulator<GroupMetricsAccumulator>>,
    consensus_metrics: Option<Arc<crate::inline_metrics_collector::ConsensusMetricsCaptures>>,
    // `Some` exactly when `consensus_metrics` is `Some` — both are built together
    // in `add_group` only when a downstream consensus stage requested metrics.
    // `None` on the default (metrics-off) path, so nothing is cloned or retained.
    header: Option<Arc<noodles::sam::Header>>,
    library_index: Option<Arc<fgumi_bam_io::LibraryIndex>>,
    // `Some` exactly when `--realign-window` is set: the header used to name each
    // segment window's contig. `None` leaves every code path untouched.
    realign_window_header: Option<Arc<noodles::sam::Header>>,
    // `true` under the hidden `--assign-census`: record every `assign` call and each
    // position group's processing time into the accumulators (see
    // `crate::commands::group_census`).
    assign_census: bool,
) -> ProcessOrdered<
    BatchedRawPositionGroups,
    BatchedProcessedPositionGroups,
    impl Fn(BatchedRawPositionGroups) -> io::Result<BatchedProcessedPositionGroups>
    + Send
    + Sync
    + 'static,
> {
    // Name the contigs once for the whole run, not once per batch.
    let realign_contigs = realign_window_header
        .map(|h| Arc::new(crate::realign::window_group::ContigNames::from_header(&h)));
    process_ordered::<BatchedRawPositionGroups, BatchedProcessedPositionGroups, _>(
        "GroupProcess",
        limit_bytes,
        move |item: BatchedRawPositionGroups| -> io::Result<BatchedProcessedPositionGroups> {
            let BatchedRawPositionGroups { batch_serial, groups } = item;
            let mut processed_batch: Vec<ProcessedPositionGroup> = Vec::with_capacity(groups.len());

            // Every strategy but a flagged `Paired` builds one assigner for the
            // whole batch, on the run's shared pool, and reuses it across every
            // group. `--allow-unmapped` / `--parallel-group-min-templates` route
            // only `Paired`: with `--allow-unmapped` it builds one (parallel)
            // batch assigner, while the per-group threshold must decide per group
            // (template counts vary), so it builds inside the loop below. See
            // `should_use_parallel` / `create_umi_assigner` in `commands::group`.
            let paired_flagged = has_parallel_assigner(strategy)
                && (allow_unmapped || parallel_group_min_templates.is_some());
            let batch_assigner: Option<Box<dyn crate::assigner::UmiAssigner>> = if !paired_flagged {
                Some(strategy.new_assigner_with_pool(
                    effective_edits,
                    index_threshold,
                    assigner_pool.clone(),
                ))
            } else if allow_unmapped {
                Some(create_umi_assigner(
                    strategy,
                    effective_edits,
                    index_threshold,
                    num_threads,
                    true,
                ))
            } else {
                None
            };

            for group in groups {
                let census_start = assign_census.then(std::time::Instant::now);
                let mut census_calls: Vec<crate::umi::census::AssignCall> = Vec::new();
                let mut filter_counts = TemplateFilterCounts::new();
                let all_templates =
                    build_templates_from_records(group.records).map_err(io::Error::other)?;
                let input_record_count: u64 =
                    all_templates.iter().map(|t| t.read_count() as u64).sum();

                let filtered_templates: Vec<Template> = all_templates
                    .into_iter()
                    .filter(|t| filter_template(t, &filter_config, &mut filter_counts))
                    .collect();

                if filtered_templates.is_empty() {
                    accumulators.with_slot(|acc| {
                        acc.record_group(AHashMap::new(), &filter_counts);
                    });
                    processed_batch.push(ProcessedPositionGroup {
                        templates: Vec::new(),
                        family_sizes: AHashMap::new(),
                        filter_counts,
                        input_record_count,
                        distinct_mi_count: 0,
                        windows: None,
                    });
                    continue;
                }

                // Pick the assigner for this group: reuse the batch-wide one, or
                // build a per-group one for `Paired` under the threshold flag (the
                // decision depends on this group's size).
                let per_group_assigner;
                let assigner: &dyn crate::assigner::UmiAssigner =
                    if let Some(batch) = &batch_assigner {
                        batch.as_ref()
                    } else {
                        let use_parallel = should_use_parallel(
                            allow_unmapped,
                            filtered_templates.len(),
                            strategy,
                            parallel_group_min_templates.as_ref(),
                        );
                        per_group_assigner = create_umi_assigner(
                            strategy,
                            effective_edits,
                            index_threshold,
                            num_threads,
                            use_parallel,
                        );
                        per_group_assigner.as_ref()
                    };

                assigner.reset();

                let mut templates = filtered_templates;
                let too_long_to_correct = match assign_umi_groups_impl(
                    &mut templates,
                    assigner,
                    raw_tag,
                    filter_config.min_umi_length,
                    no_umi,
                    census_start.is_some().then_some(&mut census_calls),
                ) {
                    Ok(count) => count,
                    Err(e) => {
                        // A failed assignment means this position group's reads cannot be
                        // grouped at all — an unparseable UMI for the chosen strategy, a
                        // missing `RX` tag, mixed UMI lengths. Substituting an empty group
                        // would silently drop every read in it and still exit 0, so fail
                        // the run and let the user fix the input or the strategy. (Matches
                        // the non-chain `Group::execute` path.)
                        return Err(crate::umi::assign_umi_groups_error(&e));
                    }
                };

                let distinct_mi_count: u64 =
                    templates.iter().filter_map(|t| t.mi.id()).max().map_or(0, |max_id| max_id + 1);

                templates.sort_by(|a, b| {
                    let a_idx = a.mi.to_vec_index();
                    let b_idx = b.mi.to_vec_index();
                    a_idx.cmp(&b_idx).then_with(|| a.name().cmp(b.name()))
                });

                let windows = realign_contigs
                    .as_ref()
                    .map(|c| crate::realign::window_group::compute_segment_windows(&templates, c))
                    .transpose()
                    .map_err(io::Error::other)?;

                let mut family_sizes: AHashMap<usize, u64> = AHashMap::with_capacity(50);
                if !templates.is_empty() {
                    let mut current_mi = templates[0].mi.to_vec_index();
                    let mut current_count = 1usize;
                    for template in templates.iter().skip(1) {
                        let mi = template.mi.to_vec_index();
                        if mi == current_mi {
                            current_count += 1;
                        } else {
                            if current_mi.is_some() {
                                *family_sizes.entry(current_count).or_insert(0) += 1;
                            }
                            current_mi = mi;
                            current_count = 1;
                        }
                    }
                    if current_mi.is_some() {
                        *family_sizes.entry(current_count).or_insert(0) += 1;
                    }
                }
                let census_elapsed = census_start.map(|start| start.elapsed());
                accumulators.with_slot(|acc| {
                    acc.record_group(family_sizes.clone(), &filter_counts);
                    acc.record_too_long_to_correct(too_long_to_correct);
                    if let Some(elapsed) = census_elapsed {
                        acc.census.record_group(templates.len(), &census_calls, elapsed);
                    }
                });

                // T1 fused inline-metrics tap: when a downstream consensus
                // stage in this chain requested `--metrics`, record this
                // position group's templates into the shared accumulator now,
                // reusing the already-decoded `Template`s (no second BAM read).
                // `header`/`library_index` are `Some` exactly when
                // `consensus_metrics` is (built together in `add_group`), so the
                // three-way match both drives the tap and unwraps the metrics
                // header/library index without a separate expect.
                if let (Some(consensus_metrics), Some(header), Some(library_index)) =
                    (&consensus_metrics, &header, &library_index)
                {
                    let infos =
                        crate::inline_metrics_collector::coordinate_group_from_processed_position(
                            &templates,
                            header,
                            library_index,
                        )
                        .map_err(io::Error::other)?;
                    consensus_metrics
                        .accumulator
                        .with_slot(|slot| {
                            slot.acc.record_coordinate_group(&infos, &consensus_metrics.intervals)
                        })
                        .map_err(io::Error::other)?;
                }

                processed_batch.push(ProcessedPositionGroup {
                    templates,
                    family_sizes,
                    filter_counts,
                    input_record_count,
                    distinct_mi_count,
                    windows,
                });
            }

            Ok(BatchedProcessedPositionGroups::new(batch_serial, processed_batch))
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
        let count = processed.distinct_mi_count;
        let base = *next_mi;
        *next_mi = next_mi.checked_add(count).ok_or_else(|| {
            io::Error::other(
                "MoleculeId offset overflow: cumulative MI counter \
                 exceeded u64::MAX",
            )
        })?;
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
            windows: None,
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

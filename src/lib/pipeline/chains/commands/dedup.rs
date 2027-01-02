//! Chain builder for `Stage::Dedup`.
//!
//! Phase 2 (T2.12) held the full ~500-LOC chain construction here.
//! Phase 3 (T3a.3) lifts that logic into
//! [`crate::pipeline::chains::builder::ChainBuilder`]; this module
//! now holds the dedup-specific types and step factories that the builder
//! imports: `DedupSerializeState`, `DedupFinalizeHook`,
//! `DedupMetricsFinalizeHook`, and the three step-factory functions used by
//! `ChainBuilder::add_dedup`.

use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use ahash::AHashMap;
use anyhow::{Result, bail};

use crate::commands::dedup::{
    BatchedProcessedDedupGroups, CollectedDedupMetrics, DedupCounts, DedupSettings,
    DuplicationLadderRecorder, ProcessedDedupGroup, library_display_name, process_position_group,
    write_dedup_metrics, write_duplication_ladder, write_family_size_histogram,
};
use crate::grouper::RawPositionGroup;
use crate::half_mapped::HalfMappedMode;
use crate::logging::OperationTimer;
use crate::per_thread_accumulator::PerThreadAccumulator;
use crate::pipeline::chains::FinalizeHook;
use crate::pipeline::chains::commands::dedup_order::{
    DedupSerializedBatch, GroupOrder, OrderKeys, OrderPrefix, ReleaseBound, assigned_mi_lane,
    is_primary,
};
use crate::pipeline::steps::dedup_join::DedupJoinCounts;
use crate::pipeline::steps::group::position::{BatchedRawPositionGroups, NextGroupStart};
use crate::pipeline::steps::process::{
    MiAssign, ProcessOrdered, ProcessWithWorkerState, mi_assign, process_ordered,
    process_with_worker_state,
};
use fgumi_bam_io::LibraryIndex;
use fgumi_raw_bam::RawRecordView;

/// Serialize worker state for the dedup pipeline's output step.
///
/// Defined at module level (not inside a function body) to avoid the
/// `clippy::items_after_statements` lint that fires when a struct is defined
/// after executable statements in a function body.
///
/// `pub(crate)` so `ChainBuilder` can reference it when constructing the
/// dedup step sequence in `add_dedup`.
pub(crate) struct DedupSerializeState {
    scratch: Vec<u8>,
    mi_buf: String,
}

impl DedupSerializeState {
    pub(crate) fn new() -> Self {
        Self { scratch: Vec::with_capacity(512), mi_buf: String::with_capacity(16) }
    }

    pub(crate) fn mi_buf_mut(&mut self) -> &mut String {
        &mut self.mi_buf
    }

    /// Load `raw` into scratch, update the MI tag in-place, and return the
    /// resulting bytes. Encapsulates the split-borrow needed to update both
    /// `scratch` and use `mi_buf` as the new tag value.
    pub(crate) fn apply_mi_tag(&mut self, raw: &[u8], assign_tag_bytes: [u8; 2]) -> &[u8] {
        self.scratch.clear();
        self.scratch.extend_from_slice(raw);
        fgumi_raw_bam::update_string_tag(
            &mut self.scratch,
            assign_tag_bytes,
            self.mi_buf.as_bytes(),
        );
        &self.scratch
    }
}

impl crate::pipeline::core::item::HeapSize for DedupSerializeState {}

/// Sums the per-thread counts by library. Reads without draining, so both dedup
/// finalize hooks can reduce the same accumulators.
fn reduce_counts_by_library(
    accumulators: &PerThreadAccumulator<CollectedDedupMetrics>,
) -> AHashMap<u16, DedupCounts> {
    let mut by_library: AHashMap<u16, DedupCounts> = AHashMap::new();
    for slot in accumulators.slots() {
        for (&library_idx, counts) in &slot.lock().dedup_counts_by_library {
            by_library.entry(library_idx).or_default().merge(counts);
        }
    }
    by_library
}

/// The counts of every library together.
fn total_counts(by_library: &AHashMap<u16, DedupCounts>) -> DedupCounts {
    let mut total = DedupCounts::default();
    for counts in by_library.values() {
        total.merge(counts);
    }
    total
}

/// Always-run finalize hook for dedup: logs the counts and warnings, which cover
/// only the records processed so far when the run failed, then fails the command
/// when any secondary or supplementary read had no `tc` tag.
///
/// On the always-run list so the check comes before every success-only hook of
/// the chain: a run that fails it writes no metrics files. After a failed run
/// the run's own error is the one reported.
///
/// `pub(crate)` so `ChainBuilder` can construct and register it in
/// `add_dedup`.
pub(crate) struct DedupFinalizeHook {
    pub(crate) accumulators: Arc<PerThreadAccumulator<CollectedDedupMetrics>>,
    /// Names the libraries in the `tc` error, as in [`DedupMetricsFinalizeHook`].
    pub(crate) library_index: LibraryIndex,
    pub(crate) runtime_header: Option<RuntimeHeader>,
}

impl FinalizeHook for DedupFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        let DedupFinalizeHook { accumulators, library_index, runtime_header } = *self;
        let by_library = reduce_counts_by_library(&accumulators);
        let total = total_counts(&by_library);

        log::info!(
            "Deduplication: {} templates ({} unique, {} duplicates, {:.2}% duplicate rate)",
            total.total_templates,
            total.unique_templates,
            total.duplicate_templates,
            total.duplicate_rate() * 100.0
        );
        crate::umi::warn_too_long_to_correct(total.too_long_to_correct);
        // Shared with the non-chain path, so the two cannot drift.
        crate::commands::dedup::log_filtered_templates(&total.filter_counts);
        crate::commands::dedup::log_passthrough_templates(&total);

        let missing_tc_tag = total.missing_tc_tag;
        if missing_tc_tag > 0 {
            let library_index = resolve_library_index(library_index, runtime_header.as_ref())?;
            let mut libraries: Vec<String> = by_library
                .iter()
                .filter(|(_, counts)| counts.missing_tc_tag > 0)
                .map(|(&idx, counts)| {
                    let name = library_display_name(idx, &library_index);
                    format!("{name} ({})", counts.missing_tc_tag)
                })
                .collect();
            libraries.sort_unstable();
            let libraries = libraries.join(", ");
            bail!(
                "{missing_tc_tag} secondary/supplementary reads are missing the `tc` tag.\n\n\
                Reads missing it, by library: {libraries}\n\n\
                The `tc` tag is required for correct UMI-aware deduplication of \
                secondary and supplementary alignments. This tag is added by \
                `fgumi zipper` during the merge of unmapped and mapped BAMs.\n\n\
                To fix this, re-run your pipeline starting from `fgumi zipper`:\n  \
                fgumi zipper -i aligned.bam --unmapped unmapped.bam -r reference.fa -o merged.bam\n  \
                fgumi sort -i merged.bam -o sorted.bam --order template-coordinate\n  \
                fgumi dedup -i sorted.bam -o deduped.bam"
            );
        }
        Ok(())
    }
}

/// Success-only finalize hook for dedup. Reduces per-thread metrics, writes
/// the optional metrics file, family-size histogram and duplication ladder,
/// and logs completion. Neither a failed run nor one
/// that fails [`DedupFinalizeHook`]'s `tc` check reaches it.
///
/// `pub(crate)` so `ChainBuilder` can construct and register it in
/// `add_dedup`.
pub(crate) struct DedupMetricsFinalizeHook {
    pub(crate) accumulators: Arc<PerThreadAccumulator<CollectedDedupMetrics>>,
    pub(crate) metrics_path: Option<std::path::PathBuf>,
    pub(crate) family_size_histogram_path: Option<std::path::PathBuf>,
    /// `--duplication-ladder` output path paired with the recorder accumulated
    /// by the serial MI-assign step; `Some` exactly when the flag is set. A
    /// single `Option<(path, recorder)>` (rather than two coupled `Option`s)
    /// makes the "both or neither" invariant unrepresentable-when-broken, so
    /// finalize needs no runtime assert. The recorder is held behind an `Arc`
    /// shared with the MI-assign step, so the ladder is read here **through the
    /// lock** rather than by `Arc::try_unwrap` — the step's clone may still be
    /// alive when finalize hooks run.
    pub(crate) duplication_ladder:
        Option<(std::path::PathBuf, Arc<parking_lot::Mutex<DuplicationLadderRecorder>>)>,
    /// Library index resolved from the input header, needed for the per-library
    /// metrics rows.
    pub(crate) library_index: LibraryIndex,
    /// Metrics `sample` value (resolved from `--sample` or the read groups of
    /// the header the chain was built with).
    pub(crate) sample: String,
    /// On a fused align chain, resolve the library index and sample from the
    /// same completed header used to decode the per-record library IDs.
    pub(crate) runtime_header: Option<RuntimeHeader>,
    /// What the half-mapped join reports at the end, if it is on.
    pub(crate) half_mapped: Option<Arc<parking_lot::Mutex<DedupJoinCounts>>>,
    /// Set when the run warned about input that mixes stamped and unstamped half-mapped
    /// templates, so the end-of-run count of unstamped ones refers to that warning.
    pub(crate) mixed_half_mapped_warned: Arc<std::sync::atomic::AtomicBool>,
    pub(crate) timer: OperationTimer,
}

/// The run-time output header the dedup finalize hooks consult to resolve
/// library IDs in the same order as decode and to resolve the metrics sample.
#[derive(Clone)]
pub(crate) struct RuntimeHeader {
    pub(crate) handle: crate::pipeline::core::header::HeaderHandle,
    /// `--dedup::sample`, which wins over the read groups.
    pub(crate) sample_override: Option<String>,
}

impl RuntimeHeader {
    /// The metrics `sample` from the resolved run-time header (`fallback` if
    /// it never resolved).
    fn resolve_sample(&self, fallback: String) -> String {
        let Some(Ok(header)) = self.handle.try_get() else {
            return fallback;
        };
        crate::commands::dedup::resolve_sample(header, self.sample_override.as_deref())
    }
}

/// The library index of the resolved run-time header, or `planned` without one.
fn resolve_library_index(
    planned: LibraryIndex,
    runtime_header: Option<&RuntimeHeader>,
) -> Result<LibraryIndex> {
    match runtime_header.and_then(|h| h.handle.try_get()) {
        Some(header) => LibraryIndex::from_header(header?),
        None => Ok(planned),
    }
}

impl FinalizeHook for DedupMetricsFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        let DedupMetricsFinalizeHook {
            accumulators,
            metrics_path,
            family_size_histogram_path,
            duplication_ladder,
            library_index,
            sample,
            runtime_header,
            half_mapped,
            mixed_half_mapped_warned,
            timer,
        } = *self;
        let library_index = resolve_library_index(library_index, runtime_header.as_ref())?;
        let sample = match &runtime_header {
            Some(runtime) => runtime.resolve_sample(sample),
            None => sample,
        };

        // Per-library counts, and the total for the metrics file's "All Reads" row.
        let final_counts_by_library = reduce_counts_by_library(&accumulators);
        let final_counts = total_counts(&final_counts_by_library);
        let mut final_family_sizes: AHashMap<usize, u64> = AHashMap::new();
        for slot in accumulators.slots() {
            for (&size, &count) in &slot.lock().family_sizes {
                *final_family_sizes.entry(size).or_insert(0) += count;
            }
        }

        // Write metrics file if requested (per-library rows + aggregate).
        if let Some(ref path) = metrics_path {
            write_dedup_metrics(
                &final_counts_by_library,
                &final_counts,
                &library_index,
                &sample,
                path,
            )?;
        }

        // Write family-size histogram if requested.
        if let Some(ref path) = family_size_histogram_path {
            write_family_size_histogram(&final_family_sizes, path)?;
        }

        // Write the duplication ladder if requested. Accessed through
        // the lock (not `Arc::try_unwrap`): the serial MI-assign step holds a
        // clone of this `Arc` that may still be alive here.
        if let Some((path, recorder)) = duplication_ladder {
            let mut guard = recorder.lock();
            guard.finish();
            write_duplication_ladder(&guard, &library_index, &path)?;
        }

        // `DedupFinalizeHook` has already logged the other counts. The join fills these only
        // once its input drains, so a failed run has none to log.
        if let Some(counts) = &half_mapped {
            counts.lock().log(mixed_half_mapped_warned.load(std::sync::atomic::Ordering::Relaxed));
        }
        log::info!("Deduplication complete");
        timer.log_completion(final_counts.total_reads);

        Ok(())
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Step factories — extracted from ChainBuilder::add_dedup (T3a.3 review M2).
//
// Each factory receives its captured state as plain arguments and returns the
// concrete step type (via the constructor's return type). Returning
// `impl Step<...>` is blocked here because the closure types embed in
// opaque-return position and cannot name themselves, so we return the concrete
// `Process*` structs directly (the same pattern used by the correct-step
// factories in `steps::correct`).
// ─────────────────────────────────────────────────────────────────────────────

/// Build the `DedupProcess` step: parallel, `ByItemOrdinal`, processes each
/// position group through [`process_position_group`] and accumulates per-thread
/// metrics, except those of groups whose half-mapped templates the half-mapped join
/// may still mark (`ProcessedDedupGroup::counts_deferred`), which `MiAssignDedup`
/// accumulates.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_dedup`.
pub(crate) fn build_process_step(
    limit_bytes: u64,
    settings: DedupSettings,
    half_mapped: HalfMappedMode,
    accumulators: Arc<PerThreadAccumulator<CollectedDedupMetrics>>,
    order_keys: Arc<OrderKeys>,
) -> ProcessOrdered<
    BatchedRawPositionGroups,
    BatchedProcessedDedupGroups,
    impl Fn(BatchedRawPositionGroups) -> std::io::Result<BatchedProcessedDedupGroups>
    + Send
    + Sync
    + 'static,
> {
    process_ordered::<BatchedRawPositionGroups, BatchedProcessedDedupGroups, _>(
        "DedupProcess",
        limit_bytes,
        move |item: BatchedRawPositionGroups| -> std::io::Result<BatchedProcessedDedupGroups> {
            let BatchedRawPositionGroups { batch_serial, groups, next_group_start } = item;
            let orders = group_orders(&groups, &next_group_start, &order_keys)?;
            let mut processed_batch: Vec<ProcessedDedupGroup> = Vec::with_capacity(groups.len());
            let assigner = settings.new_assigner();
            for (group, order) in groups.into_iter().zip(orders) {
                assigner.reset();
                // Where the group starts, needed only if it is split.
                let start = (!group.group_key.has_mate_position())
                    .then(|| order_keys.prefix(group.records[0].raw_bytes()))
                    .transpose()?;
                let mut parts =
                    process_position_group(group, &settings, assigner.as_ref(), half_mapped)?;
                let last = parts.len() - 1;
                for (i, processed) in parts.iter_mut().enumerate() {
                    // The parts of a split group are written one after another, each perhaps
                    // where the group starts.
                    processed.order = Some(match start {
                        Some(start) if i < last => {
                            GroupOrder { release_bound: ReleaseBound::Before(start), ..order }
                        }
                        _ => order,
                    });
                }
                for processed in parts {
                    if !processed.counts_deferred {
                        accumulators.with_slot(|acc| acc.record(&processed));
                    }
                    processed_batch.push(processed);
                }
            }
            Ok(BatchedProcessedDedupGroups { batch_serial, groups: processed_batch })
        },
    )
}

/// Each group's [`GroupOrder`], extracting one key per group where possible.
///
/// # Errors
/// Returns [`std::io::ErrorKind::InvalidData`] if a group, or the one after the
/// batch, lies before the group it follows. Every pair of neighbouring groups is
/// checked, so the input's positions never go backwards past this step.
fn group_orders(
    groups: &[RawPositionGroup],
    next_group_start: &NextGroupStart,
    keys: &OrderKeys,
) -> std::io::Result<Vec<GroupOrder>> {
    let last = match next_group_start {
        NextGroupStart::Record(raw) => {
            let prefix = keys.prefix(raw)?;
            if let Some(first) = groups.last().and_then(|group| group.records.first()) {
                check_position_order(
                    keys,
                    first.raw_bytes(),
                    keys.prefix(first.raw_bytes())?,
                    raw,
                    prefix,
                )?;
            }
            ReleaseBound::Before(prefix)
        }
        NextGroupStart::EndOfInput => ReleaseBound::EndOfInput,
        NextGroupStart::Untracked => {
            return Err(std::io::Error::other(
                "dedup position groups arrived without their next-group boundary",
            ));
        }
    };
    let mut orders: Vec<GroupOrder> = Vec::with_capacity(groups.len());
    let mut previous_first: Option<(&[u8], OrderPrefix)> = None;
    for group in groups {
        let first = group
            .records
            .first()
            .ok_or_else(|| std::io::Error::other("dedup received an empty position group"))?;
        let first_prefix = keys.prefix(first.raw_bytes())?;
        if let Some((raw, prefix)) = previous_first.replace((first.raw_bytes(), first_prefix)) {
            check_position_order(keys, raw, prefix, first.raw_bytes(), first_prefix)?;
        }
        if let Some(previous) = orders.last_mut() {
            previous.release_bound = ReleaseBound::Before(first_prefix);
        }
        let primary_prefix = if !keys.shares_prefix(&group.records)? {
            None
        } else if is_primary(first.raw_bytes()) {
            Some(first_prefix)
        } else {
            let primary = group.records.iter().find(|record| is_primary(record.raw_bytes()));
            primary.map(|record| keys.prefix(record.raw_bytes())).transpose()?
        };
        // The next group's first record, or the batch's boundary, sets this.
        orders.push(GroupOrder { release_bound: last, primary_prefix });
    }
    Ok(orders)
}

/// Reject a group that starts at an earlier position than the group before it.
///
/// Only the positions of the template's two ends are compared. Tools disagree on
/// the order of strands, libraries and cell barcodes at one position, and dedup
/// does not depend on it.
fn check_position_order(
    keys: &OrderKeys,
    previous: &[u8],
    previous_prefix: OrderPrefix,
    next: &[u8],
    next_prefix: OrderPrefix,
) -> std::io::Result<()> {
    if keys.position(previous_prefix)? <= keys.position(next_prefix)? {
        return Ok(());
    }
    let name = |raw| String::from_utf8_lossy(fgumi_raw_bam::read_name(raw)).into_owned();
    Err(std::io::Error::new(
        std::io::ErrorKind::InvalidData,
        format!(
            "input is not in template-coordinate sort order, although its header says so: record \
             '{}' sorts before the earlier record '{}'. Sort the input first with \
             `fgumi sort --order template-coordinate`.",
            name(next),
            name(previous),
        ),
    ))
}

/// Build the `MiAssignDedup` step: serial, `ByItemOrdinal`, assigns
/// monotonically increasing MI offsets to each batch, and accumulates the metrics
/// `DedupProcess` deferred to the half-mapped join.
///
/// When `ladder_recorder` is `Some`, this step also records the
/// `--duplication-ladder` — per position group, in this
/// serial/coordinate-order seam, **not** in the parallel serialize step.
/// `MiAssign` is `Serial` + `ByItemOrdinal`, so batches reach this closure in
/// input-record order and the groups within a batch are in coordinate order —
/// see the ordering note on
/// [`crate::commands::dedup::DuplicationLadderRecorder`].
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_dedup`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_mi_assign_step(
    limit_bytes: u64,
    accumulators: Arc<PerThreadAccumulator<CollectedDedupMetrics>>,
    ladder_recorder: Option<Arc<parking_lot::Mutex<DuplicationLadderRecorder>>>,
) -> MiAssign<
    BatchedProcessedDedupGroups,
    BatchedProcessedDedupGroups,
    impl Fn(&mut u64, BatchedProcessedDedupGroups) -> std::io::Result<BatchedProcessedDedupGroups>
    + Send
    + Sync
    + 'static,
> {
    mi_assign::<BatchedProcessedDedupGroups, BatchedProcessedDedupGroups, _>(
        "MiAssignDedup",
        limit_bytes,
        move |next_mi: &mut u64, mut item: BatchedProcessedDedupGroups| {
            assign_mi_offsets(next_mi, &mut item)?;
            for processed in item.groups.iter().filter(|group| group.counts_deferred) {
                accumulators.with_slot(|acc| acc.record(processed));
            }
            if let Some(recorder) = &ladder_recorder {
                let mut guard = recorder.lock();
                for processed in &item.groups {
                    guard.record(processed.library_idx, &processed.dedup_counts);
                }
            }
            Ok(item)
        },
    )
}

/// Assign global `MoleculeId` offsets to every template in `item`, advancing the
/// running `next_mi` counter by each group's `distinct_mi_count`.
///
/// Each group reserves a contiguous block `[base, base + distinct_mi_count)`
/// from the global counter and shifts its templates' local MI ids by `base`.
/// Mirrors `chains::commands::group::assign_mi_offsets` (which operates on
/// `BatchedProcessedPositionGroups`); the two are kept in step by design.
///
/// # Errors
///
/// Returns an `io::Error` if the cumulative MI counter would exceed
/// [`u64::MAX`].
fn assign_mi_offsets(
    next_mi: &mut u64,
    item: &mut BatchedProcessedDedupGroups,
) -> std::io::Result<()> {
    for processed in &mut item.groups {
        let count = processed.distinct_mi_count;
        let base = *next_mi;
        *next_mi = next_mi.checked_add(count).ok_or_else(|| {
            std::io::Error::other(
                "MoleculeId offset overflow: cumulative MI counter \
                 exceeded u64::MAX",
            )
        })?;
        for template in &mut processed.templates {
            template.mi = template.mi.with_offset(base);
        }
    }
    Ok(())
}

/// Build the `DedupSerialize` step: parallel, `ByItemOrdinal`, serializes
/// each processed batch to raw BAM bytes with MI tags applied, keying each
/// record and ordering each group's records for the `DedupOrder` step that
/// follows (see [`dedup_order`](super::dedup_order)). Only included
/// in the chain when the stage is `StagePosition::Terminal`; for
/// `StagePosition::Intermediate` the chain tail stays as
/// [`BatchedProcessedDedupGroups`] for the next stage's input.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_dedup`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_serialize_step(
    limit_bytes: u64,
    remove_duplicates: bool,
    assign_tag_bytes: [u8; 2],
    progress: Arc<AtomicU64>,
    order_keys: Arc<OrderKeys>,
) -> ProcessWithWorkerState<
    BatchedProcessedDedupGroups,
    DedupSerializedBatch,
    impl Fn(
        &mut DedupSerializeState,
        BatchedProcessedDedupGroups,
    ) -> std::io::Result<DedupSerializedBatch>
    + Send
    + Sync
    + 'static,
    DedupSerializeState,
    fn() -> DedupSerializeState,
> {
    use crate::commands::dedup::DUPLICATE_FLAG;

    process_with_worker_state::<
        BatchedProcessedDedupGroups,
        DedupSerializedBatch,
        _,
        DedupSerializeState,
        _,
    >(
        "DedupSerialize",
        limit_bytes,
        DedupSerializeState::new,
        move |state: &mut DedupSerializeState,
              item: BatchedProcessedDedupGroups|
              -> std::io::Result<DedupSerializedBatch> {
            let BatchedProcessedDedupGroups { batch_serial, groups } = item;
            let total_records: usize = groups
                .iter()
                .map(|g| g.templates.iter().map(|t| t.records().len()).sum::<usize>())
                .sum();
            let mut output =
                DedupSerializedBatch::new(batch_serial, total_records * 800, total_records);
            let mut total_input_records: u64 = 0;
            for processed in &groups {
                total_input_records += processed.input_record_count;
                let order = processed.order.ok_or_else(|| {
                    std::io::Error::other("dedup position group arrived without its output order")
                })?;
                for template in &processed.templates {
                    let mi = template.mi;
                    let has_mi = mi.is_assigned();
                    if has_mi {
                        mi.write_with_offset(0, state.mi_buf_mut());
                    }
                    let primary_key = order.primary_prefix.zip(assigned_mi_lane(mi));
                    for raw in template.records() {
                        if remove_duplicates
                            && (RawRecordView::new(raw).flags() & DUPLICATE_FLAG) != 0
                        {
                            continue;
                        }
                        let known = primary_key.filter(|_| is_primary(raw));
                        if has_mi {
                            // `apply_mi_tag` clears scratch, writes raw,
                            // and applies the MI tag — encapsulates the
                            // split-borrow needed for scratch + mi_buf.
                            let tagged = state.apply_mi_tag(raw, assign_tag_bytes);
                            output.push_record(tagged, known, &order_keys)?;
                        } else {
                            output.push_record(raw, known, &order_keys)?;
                        }
                    }
                }
                output.finish_group(order.release_bound);
            }

            let prev = progress.fetch_add(total_input_records, Ordering::Relaxed);
            if (prev + total_input_records) / 1_000_000 > prev / 1_000_000 {
                log::info!("Processed {} records", prev + total_input_records);
            }

            Ok(output)
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::chains::commands::dedup_order::tests::{
        M20, R1, R2, decoded, header_with_libraries,
    };
    use crate::template::Template;
    use fgumi_umi::MoleculeId;

    /// A header with one `@RG` per `(id, sample)`.
    fn header_with_read_groups(groups: &[(&str, &str)]) -> noodles::sam::Header {
        use noodles::sam::header::record::value::map::read_group::tag;
        use noodles::sam::header::record::value::{Map, map::ReadGroup};
        groups
            .iter()
            .fold(noodles::sam::Header::builder(), |b, (id, sample)| {
                let rg = Map::<ReadGroup>::builder()
                    .insert(tag::SAMPLE, *sample)
                    .build()
                    .expect("read group");
                b.add_read_group(*id, rg)
            })
            .build()
    }

    /// The metrics sample comes from the run-time header once it resolves
    /// (`--dedup::sample` still wins), and from the build-time fallback while
    /// it has not.
    #[rstest::rstest]
    #[case::resolved_runtime_header(true, None, "S2")]
    #[case::override_wins(true, Some("mine"), "mine")]
    #[case::unresolved_keeps_fallback(false, None, "fallback")]
    fn runtime_header_resolves_the_sample(
        #[case] resolved: bool,
        #[case] sample_override: Option<&str>,
        #[case] expected: &str,
    ) {
        let handle = crate::pipeline::core::header::HeaderHandle::new();
        if resolved {
            handle.set(header_with_read_groups(&[("rg2", "S2")])).expect("set once");
        }
        let runtime =
            RuntimeHeader { handle, sample_override: sample_override.map(str::to_string) };
        assert_eq!(runtime.resolve_sample("fallback".to_string()), expected);
    }

    /// Build a [`ProcessedDedupGroup`] carrying `distinct_mi_count` and the
    /// given local-id templates (each as a `MoleculeId::Single`).
    fn make_group(distinct_mi_count: u64, local_ids: &[u64]) -> ProcessedDedupGroup {
        let templates = local_ids
            .iter()
            .map(|&id| {
                let mut template = Template::new();
                template.mi = MoleculeId::Single(id);
                template
            })
            .collect();
        ProcessedDedupGroup {
            templates,
            family_sizes: AHashMap::default(),
            dedup_counts: DedupCounts::default(),
            library_idx: 0,
            input_record_count: 0,
            distinct_mi_count,
            order: None,
            group_key: fgumi_bam_io::GroupKey::default(),
            counts_deferred: false,
        }
    }

    /// Each group is bounded by the next group's first record, in the next batch
    /// for the last one, and a group led by a supplementary record takes its
    /// shared prefix from a primary.
    #[test]
    fn group_orders_reads_bounds_and_shared_prefixes() {
        use crate::pipeline::core::header::HeaderHandle;

        let header = header_with_libraries(&[("a", None)]);
        let keys = OrderKeys::new(HeaderHandle::from_header(header.clone()));
        let record = |flag: u16, cell: &[u8]| decoded(&header, flag, M20, cell, b"a");
        let supplementary = R1 | fgumi_raw_bam::flags::SUPPLEMENTARY;
        let groups = [
            vec![record(supplementary, b"TT"), record(R1, b"AC"), record(R2, b"AC")],
            vec![record(R1, b"GGT"), record(R2, b"")],
        ]
        .map(|records| RawPositionGroup { group_key: records[0].key, records });
        let prefix = |group: usize, record: usize| {
            keys.prefix(groups[group].records[record].raw_bytes()).unwrap()
        };
        assert_ne!(prefix(0, 0), prefix(0, 1), "the supplementary sorts on its own key");

        let next_batch = record(R1, b"TTT").raw_bytes().to_vec();
        let next_prefix = keys.prefix(&next_batch).unwrap();
        for (next, last_bound) in [
            (NextGroupStart::Record(next_batch), ReleaseBound::Before(next_prefix)),
            (NextGroupStart::EndOfInput, ReleaseBound::EndOfInput),
        ] {
            assert_eq!(
                group_orders(&groups, &next, &keys).unwrap(),
                [
                    GroupOrder {
                        release_bound: ReleaseBound::Before(prefix(1, 0)),
                        primary_prefix: Some(prefix(0, 1)),
                    },
                    GroupOrder { release_bound: last_bound, primary_prefix: None },
                ]
            );
        }
        assert!(group_orders(&groups, &NextGroupStart::Untracked, &keys).is_err());
    }

    /// A test read's flags, CIGAR, read group and cell barcode.
    type KeyedRead = (u16, &'static [u32], &'static str, &'static str);

    /// `5S20M`: five bases to the left of `M20` at the same alignment start.
    const CLIPPED: &[u32] = &[(5 << 4) | 4, 20 << 4];
    /// `20M5S`: a reverse read's 5' end is five bases to the right of `M20`'s.
    const END_CLIPPED: &[u32] = &[20 << 4, (5 << 4) | 4];

    /// `19S1M`: on the reverse strand, its 5' end is where `M20`'s is on the forward one.
    const SAME_END: &[u32] = &[(19 << 4) | 4, 1 << 4];
    const R1_REVERSE: u16 = R1 | fgumi_raw_bam::flags::REVERSE;

    /// Group positions may not go backwards, within a batch or into the next one.
    /// Strands, libraries and cell barcodes at one position may, since other tools order
    /// them differently.
    #[rstest::rstest]
    #[case::ascending(((R1, CLIPPED, "a", "AC"), (R1, M20, "a", "AC")), true)]
    #[case::first_end_goes_back(((R1, M20, "a", "AC"), (R1, CLIPPED, "a", "AC")), false)]
    #[case::second_end_goes_back(((R2, END_CLIPPED, "a", "AC"), (R2, M20, "a", "AC")), false)]
    #[case::cells(((R1, M20, "a", "AC"), (R1, M20, "a", "GT")), true)]
    #[case::cells_swapped(((R1, M20, "a", "GT"), (R1, M20, "a", "AC")), true)]
    #[case::strands_swapped(((R1, M20, "a", "AC"), (R1_REVERSE, SAME_END, "a", "AC")), true)]
    #[case::libraries_swapped(((R1, M20, "b", "AC"), (R1, M20, "a", "AC")), true)]
    fn group_orders_rejects_positions_that_go_back(
        #[case] reads: (KeyedRead, KeyedRead),
        #[case] accepted: bool,
        #[values(false, true)] next_batch: bool,
        // Past 16,383 references the sort key packs positions differently.
        #[values(1, 65_536)] references: usize,
    ) {
        use crate::pipeline::core::header::HeaderHandle;
        use noodles::sam::header::record::value::{Map, map::ReferenceSequence};

        let mut header = header_with_libraries(&[("a", Some("x")), ("b", Some("y"))]);
        let length = std::num::NonZero::new(1000).unwrap();
        for i in 0..references {
            let reference = Map::<ReferenceSequence>::new(length);
            header.reference_sequences_mut().insert(format!("c{i}").into(), reference);
        }
        let keys = OrderKeys::new(HeaderHandle::from_header(header.clone()));
        let group = |(flag, cigar, rg, cell): KeyedRead| {
            let record = decoded(&header, flag, cigar, cell.as_bytes(), rg.as_bytes());
            RawPositionGroup { group_key: record.key, records: vec![record] }
        };
        let mut groups = vec![group(reads.0), group(reads.1)];
        let next = if next_batch {
            NextGroupStart::Record(groups.pop().unwrap().records[0].raw_bytes().to_vec())
        } else {
            NextGroupStart::EndOfInput
        };

        let orders = group_orders(&groups, &next, &keys);
        assert_eq!(orders.is_ok(), accepted, "{orders:?}");
        if let Err(error) = orders {
            assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
        }
    }

    #[test]
    fn assign_mi_offsets_advances_counter_and_shifts_local_ids() {
        // Two groups; the second must be offset past the first's block.
        let mut item = BatchedProcessedDedupGroups {
            batch_serial: 0,
            groups: vec![make_group(2, &[0, 1]), make_group(3, &[0, 1, 2])],
        };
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
        let mut item = BatchedProcessedDedupGroups {
            batch_serial: 0,
            groups: vec![make_group(u64::MAX, &[])],
        };
        let mut next_mi = 1;

        let err = assign_mi_offsets(&mut next_mi, &mut item)
            .expect_err("cumulative MI counter should overflow");
        assert_eq!(err.kind(), std::io::ErrorKind::Other);
        assert!(err.to_string().contains("MoleculeId offset overflow"));
    }

    /// One accumulator slot per element of `slots`, each holding
    /// `(library_idx, counts)` entries.
    fn accumulators(
        slots: Vec<Vec<(u16, DedupCounts)>>,
    ) -> Arc<PerThreadAccumulator<CollectedDedupMetrics>> {
        let accumulators = PerThreadAccumulator::<CollectedDedupMetrics>::new(slots.len());
        for (slot, counts) in accumulators.slots().iter().zip(slots) {
            let mut acc = slot.lock();
            acc.dedup_counts_by_library = counts.into_iter().collect();
            acc.family_sizes.insert(2, 1);
        }
        accumulators
    }

    /// The `tc` check counts every slot and library, and reports the total and
    /// each affected library.
    #[rstest::rstest]
    #[case::none(vec![vec![(0, 0)], vec![(1, 0)]], None)]
    #[case::one_slot(vec![vec![(0, 3)], vec![]], Some((3, "Unknown Library (3)")))]
    #[case::split_across_slots(vec![vec![(1, 1)], vec![(1, 2)]], Some((3, "x (3)")))]
    #[case::split_across_libraries(
        vec![vec![(2, 1), (1, 4), (0, 0)]],
        Some((5, "x (4), y (1)"))
    )]
    fn finalize_hook_rejects_missing_tc_tags(
        #[case] missing: Vec<Vec<(u16, u64)>>,
        #[case] expected: Option<(u64, &str)>,
    ) {
        let counts = |(library, missing_tc_tag): (u16, u64)| {
            (library, DedupCounts { missing_tc_tag, ..Default::default() })
        };
        let slots =
            missing.into_iter().map(|slot| slot.into_iter().map(counts).collect()).collect();
        let header = header_with_libraries(&[("a", Some("x")), ("b", Some("y"))]);
        let result = Box::new(DedupFinalizeHook {
            accumulators: accumulators(slots),
            library_index: LibraryIndex::from_header(&header).unwrap(),
            runtime_header: None,
        })
        .finalize();
        let expected = expected.map(|(n, libraries)| {
            format!(
                "{n} secondary/supplementary reads are missing the `tc` tag.

Reads missing it, by library: {libraries}

The `tc` tag is required for correct UMI-aware deduplication of secondary and supplementary \
alignments. This tag is added by `fgumi zipper` during the merge of unmapped and mapped BAMs.

To fix this, re-run your pipeline starting from `fgumi zipper`:
  fgumi zipper -i aligned.bam --unmapped unmapped.bam -r reference.fa -o merged.bam
  fgumi sort -i merged.bam -o sorted.bam --order template-coordinate
  fgumi dedup -i sorted.bam -o deduped.bam"
            )
        });
        assert_eq!(result.err().map(|e| e.to_string()), expected);
    }

    /// The metrics hook writes every requested file, summed over all worker
    /// slots; with no paths set it writes nothing.
    #[rstest::rstest]
    #[case::every_path(true)]
    #[case::no_paths(false)]
    fn metrics_hook_writes_the_requested_files(#[case] requested: bool) {
        let dir = tempfile::tempdir().unwrap();
        let path = |name: &str| requested.then(|| dir.path().join(name));
        let counts =
            || DedupCounts { total_templates: 2, unique_templates: 1, ..Default::default() };
        let mut ladder = DuplicationLadderRecorder::new(1);
        ladder.record(0, &counts());
        Box::new(DedupMetricsFinalizeHook {
            accumulators: accumulators(vec![vec![(0, counts())], vec![(0, counts())]]),
            metrics_path: path("metrics.txt"),
            family_size_histogram_path: path("sizes.txt"),
            duplication_ladder: path("ladder.txt")
                .map(|path| (path, Arc::new(parking_lot::Mutex::new(ladder)))),
            library_index: LibraryIndex::from_header(&header_with_read_groups(&[("rg1", "S1")]))
                .unwrap(),
            sample: "S1".to_string(),
            runtime_header: None,
            half_mapped: None,
            mixed_half_mapped_warned: Arc::default(),
            timer: OperationTimer::new("test"),
        })
        .finalize()
        .unwrap();

        let mut written: Vec<_> = std::fs::read_dir(dir.path())
            .unwrap()
            .map(|entry| entry.unwrap().file_name().into_string().unwrap())
            .collect();
        written.sort_unstable();
        let expected: &[&str] =
            if requested { &["ladder.txt", "metrics.txt", "sizes.txt"] } else { &[] };
        assert_eq!(written, expected);
        if requested {
            let sizes = std::fs::read_to_string(dir.path().join("sizes.txt")).unwrap();
            let row: Vec<_> = sizes.lines().nth(1).unwrap().split('\t').take(2).collect();
            assert_eq!(row, ["2", "2"], "families of size 2, one from each slot: {sizes}");
            let metrics = std::fs::read_to_string(dir.path().join("metrics.txt")).unwrap();
            let rows: Vec<Vec<_>> =
                metrics.lines().map(|line| line.split('\t').collect()).collect();
            let column = rows[0].iter().position(|name| *name == "total_templates").unwrap();
            assert_eq!(rows.last().unwrap()[column], "4", "two templates per slot: {metrics}");
        }
    }
}

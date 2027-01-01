//! Chain builder for `Stage::Codec`.
//!
//! Phase 2 (T2.20) held the full ~490-LOC chain construction here.
//! Phase 3 (T3a.10) lifts that logic into
//! [`crate::pipeline::chains::builder::ChainBuilder`]; this module
//! now holds the codec-specific types and step factory that the builder
//! imports: `CodecFinalizeHook`, `CodecStatsFinalizeHook` and the `build_codec_consensus_step_with_rejects` / `build_codec_consensus_step_kept_only` factories, used
//! by `ChainBuilder::add_codec`.
//!
//! Mirrors duplex (2dc8bd8). Codec's chain is structurally the same with a
//! different consensus caller and no MI-tag transform, overlapping consensus,
//! or methylation mode — matching fgbio's `CallCodecConsensusReads` behaviour.
//!
//! This is the chain-builder construction path for the codec stage, consumed via
//! `ChainBuilder` / [`crate::pipeline::chains::build::build_for`]. It is the
//! sole path for `Codec::execute` (via `execute_chain`), with or without
//! `--threads` — absent `--threads` runs the chain at a single worker.

use std::io;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use anyhow::Result;
use log::info;

use crate::commands::consensus_runner::ConsensusStatsOps;
use crate::consensus::codec_caller::{
    CodecConsensusCaller, CodecConsensusOptions, CodecConsensusStats,
};
use crate::consensus_caller::ConsensusOutput;
use crate::logging::OperationTimer;
use crate::mi_group::MiGroup;
use crate::per_thread_accumulator::PerThreadAccumulator;
use crate::pipeline::chains::FinalizeHook;
use crate::pipeline::chains::commands::output_sizer::OutputSizer;
use crate::pipeline::core::outputs::OrderedBytesTuple2;
use crate::pipeline::core::step::Step;
use crate::pipeline::steps::group::mi::BatchedMiGroups;
use crate::pipeline::steps::process::{
    Process2Output, ProcessWithWorkerState, process_with_worker_state, process2_with_worker_state,
};
use crate::pipeline::steps::types::DecompressedBlock;

// ─────────────────────────────────────────────────────────────────────────────
// CollectedCodecMetrics
// ─────────────────────────────────────────────────────────────────────────────

/// Per-thread accumulator for codec consensus metrics.
///
/// Merged into final aggregates after the pipeline completes; one instance
/// per worker slot (see [`PerThreadAccumulator`]).
///
/// `pub(crate)` so `ChainBuilder` can construct it in `add_codec`.
#[derive(Default)]
pub(crate) struct CollectedCodecMetrics {
    /// CODEC consensus calling statistics.
    pub(crate) stats: CodecConsensusStats,
    /// Number of MI groups processed.
    pub(crate) groups_processed: u64,
}

// ─────────────────────────────────────────────────────────────────────────────
// CodecState
// ─────────────────────────────────────────────────────────────────────────────

/// Per-worker state for the codec consensus step.
///
/// Defined at module level (not inside a function body) to avoid the
/// `clippy::items_after_statements` lint that fires when a struct is defined
/// after executable statements in a function body.
pub(crate) struct CodecState {
    pub(crate) caller: CodecConsensusCaller,
    /// Input header + library index for the inline-metrics T2 path (Task 11);
    /// `Some` only on the metrics-on path and read only by the metrics-on batch
    /// body — the metrics-off default builds and carries neither.
    pub(crate) header: Option<Arc<noodles::sam::Header>>,
    pub(crate) library_index: Option<Arc<fgumi_bam_io::LibraryIndex>>,
    /// Per-worker estimate of this step's output/input byte ratio, used to
    /// reserve each batch's output buffer once (see [`OutputSizer`]).
    pub(crate) sizer: OutputSizer,
}

impl crate::pipeline::core::item::HeapSize for CodecState {}

// ─────────────────────────────────────────────────────────────────────────────
// Finalize hooks
// ─────────────────────────────────────────────────────────────────────────────

/// The consensus statistics summed over every worker slot. Reads without draining, so both
/// codec finalize hooks can reduce the same accumulators.
fn reduce_consensus_metrics(
    accumulators: &PerThreadAccumulator<CollectedCodecMetrics>,
) -> fgumi_metrics::ConsensusMetrics {
    let mut stats = CodecConsensusStats::default();
    for slot in accumulators.slots() {
        stats.merge(&slot.lock().stats);
    }
    stats.to_metrics()
}

/// Always-run finalize hook for codec: logs the MI-group count and the consensus
/// summary, which cover only the records processed so far when the run failed. The stats file
/// and completion lines belong to the success-only [`CodecStatsFinalizeHook`].
///
/// Rejects are emitted on the consensus step's second output branch and closed by that
/// branch's own sink, so no hook finishes them.
///
/// `pub(crate)` so `ChainBuilder` can construct and register it in
/// `add_codec`.
pub(crate) struct CodecFinalizeHook {
    pub(crate) accumulators: Arc<PerThreadAccumulator<CollectedCodecMetrics>>,
}

impl FinalizeHook for CodecFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        let total_groups: u64 =
            self.accumulators.slots().iter().map(|slot| slot.lock().groups_processed).sum();
        info!("Total MI groups processed: {total_groups}");
        crate::logging::log_consensus_summary(&reduce_consensus_metrics(&self.accumulators));
        Ok(())
    }
}

/// Success-only finalize hook for codec: writes the optional `--stats` file and logs
/// completion. A failed run never reaches it, so it leaves no partial counts on disk.
///
/// `pub(crate)` so `ChainBuilder` can construct and register it in
/// `add_codec`.
pub(crate) struct CodecStatsFinalizeHook {
    pub(crate) accumulators: Arc<PerThreadAccumulator<CollectedCodecMetrics>>,
    pub(crate) stats_path: Option<std::path::PathBuf>,
    pub(crate) timer: OperationTimer,
}

impl FinalizeHook for CodecStatsFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        let CodecStatsFinalizeHook { accumulators, stats_path, timer } = *self;

        let metrics = reduce_consensus_metrics(&accumulators);
        let consensus_count = metrics.consensus_reads;

        info!("CODEC consensus calling complete");

        if let Some(ref stats_path) = stats_path {
            use fgoxide::io::DelimFile;
            // Write the key-value stats format, matching the sibling
            // simplex/duplex chain hooks; the wide-table `[metrics]` form
            // diverged from both.
            let kv_metrics = metrics.to_kv_metrics(fgumi_metrics::ConsensusCallerKind::Codec);
            DelimFile::default().write_tsv(stats_path, kv_metrics).map_err(|e| {
                anyhow::anyhow!("Failed to write statistics: {}: {e}", stats_path.display())
            })?;
            info!("Wrote statistics to: {}", stats_path.display());
        }

        info!("Wrote {consensus_count} CODEC consensus reads");

        timer.log_completion(consensus_count);

        Ok(())
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Step factory — extracted from build_codec_chain (T3a.10).
//
// Returns the concrete `ProcessWithWorkerState` type directly (the same
// pattern used by duplex and simplex in this module family). Returning
// `impl Step<...>` is blocked here because the closure types embed in
// opaque-return position and cannot name themselves.
// ─────────────────────────────────────────────────────────────────────────────

/// Maps `CodecOptions` (the resolved options-bag entry `add_codec` receives)
/// into the `CodecConsensusOptions` the per-worker consensus caller is built
/// from.
///
/// Extracted out of `ChainBuilder::add_codec` so this mapping is
/// unit-testable on its own: the `test_codec_chain_matches_single_threaded`
/// parity tests compare two chain runs (single- vs multi-worker) that BOTH go
/// through this same mapping, so a field dropped or swapped inside it would
/// make the two sides agree with each other and still pass. See
/// `codec_consensus_options_carries_every_tuning_flag` below, which mirrors
/// `to_codec_options_carries_every_tuning_flag`'s non-default-everywhere
/// discipline for the other half of the CLI-args -> `CodecOptions` ->
/// `CodecConsensusOptions` pipeline.
pub(crate) fn codec_consensus_options(
    codec: &crate::commands::codec::CodecOptions,
    cell_tag: noodles::sam::alignment::record::data::field::Tag,
) -> CodecConsensusOptions {
    let consensus = codec.consensus();
    CodecConsensusOptions {
        min_input_base_quality: consensus.min_input_base_quality,
        error_rate_pre_umi: consensus.error_rate_pre_umi,
        error_rate_post_umi: consensus.error_rate_post_umi,
        min_reads_per_strand: codec.min_reads,
        max_reads_per_strand: codec.max_reads,
        min_duplex_length: codec.min_duplex_length,
        single_strand_qual: codec.single_strand_qual,
        outer_bases_qual: codec.outer_bases_qual,
        outer_bases_length: codec.outer_bases_length,
        max_duplex_disagreements: codec.max_duplex_disagreements.unwrap_or(usize::MAX),
        max_duplex_disagreement_rate: codec.max_duplex_disagreement_rate,
        legacy_overlap_window: codec.legacy_overlap_window,
        cell_tag: Some(cell_tag),
        produce_per_base_tags: consensus.output_per_base_tags,
        // `codec.tie_rule` is already the resolved `TieRule` on `CodecOptions`.
        tie_rule: codec.tie_rule,
    }
}

/// Captures passed into [`build_codec_consensus_step_with_rejects`] / [`build_codec_consensus_step_kept_only`] from `add_codec`.
///
/// Bundles all the cloned scalars and Arcs the closure needs so `add_codec`
/// can prepare them once and hand them off cleanly.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_codec` and
/// [`build_codec_consensus_step_with_rejects`] / [`build_codec_consensus_step_kept_only`].
pub(crate) struct CodecConsensusCaptures {
    pub(crate) track_rejects: bool,
    pub(crate) read_name_prefix: String,
    pub(crate) read_group_id: String,
    pub(crate) consensus_options: CodecConsensusOptions,
    pub(crate) accumulators: Arc<PerThreadAccumulator<CollectedCodecMetrics>>,
    pub(crate) progress: Arc<AtomicU64>,
    /// Threaded onto every `CodecState`; `Some` only on the metrics-on path,
    /// where the metrics-on variants read them. The metrics-off default carries
    /// neither.
    pub(crate) header: Option<Arc<noodles::sam::Header>>,
    pub(crate) library_index: Option<Arc<fgumi_bam_io::LibraryIndex>>,
    /// QC captures for the metrics-ON T2 path; `None` on metrics-off/T1
    /// builds.
    pub(crate) qc_metrics: Option<Arc<crate::inline_metrics_collector::ConsensusMetricsCaptures>>,
}

/// Per-worker init: build the `CodecConsensusCaller` once, reused across
/// batches. Shared by both step variants.
fn make_codec_consensus_init(
    read_name_prefix: String,
    read_group_id: String,
    consensus_options: CodecConsensusOptions,
    track_rejects: bool,
    header: Option<Arc<noodles::sam::Header>>,
    library_index: Option<Arc<fgumi_bam_io::LibraryIndex>>,
    output_ceiling: usize,
) -> impl Fn() -> CodecState + Send + Sync + 'static {
    move || {
        let caller = CodecConsensusCaller::new_with_rejects_tracking(
            read_name_prefix.clone(),
            read_group_id.clone(),
            consensus_options.clone(),
            track_rejects,
        );
        CodecState {
            caller,
            header: header.clone(),
            library_index: library_index.clone(),
            sizer: OutputSizer::new(output_ceiling),
        }
    }
}

/// Per-batch CODEC consensus body, shared by both step variants.
///
/// Returns the consensus `DecompressedBlock` (branch 0) and, when
/// `track_rejects` is set and any record was rejected, a rejects
/// `DecompressedBlock` (branch 1) of `[len][record]`-framed raw-input records
/// in input order — the PR #332 fan-out contract (rejects flow through the
/// ordered serialize/compress stages, not a mutex side-channel; the rejects
/// writer is configured with the input header by `add_codec`).
fn run_codec_consensus_batch(
    state: &mut CodecState,
    item: BatchedMiGroups,
    track_rejects: bool,
    accumulators: &Arc<PerThreadAccumulator<CollectedCodecMetrics>>,
    progress: &Arc<AtomicU64>,
) -> io::Result<(DecompressedBlock, Option<DecompressedBlock>)> {
    let BatchedMiGroups { batch_serial, groups } = item;
    let groups_count = groups.len() as u64;

    let input_len =
        super::framed_len(groups.iter().flat_map(|g| g.records.iter()).map(AsRef::as_ref));
    let mut all_output = ConsensusOutput::default();
    state.sizer.reserve(&mut all_output.data, input_len);
    let mut batch_stats = CodecConsensusStats::default();
    let mut rejects_bytes: Vec<u8> = Vec::new();

    let mut total_input_records: u64 = 0;
    for MiGroup { mi, mut records } in groups {
        state.caller.clear();
        crate::commands::common::drop_unmapped_ends(&mut records);
        total_input_records += records.len() as u64;

        // Use the typed entry point so recoverable "duplex disagreement" errors
        // are classified by the `CodecConsensusError::is_duplex_disagreement()`
        // predicate. The generic `consensus_reads` erases the typed variant
        // into `anyhow::Error`, which would force a fragile substring match on
        // the Display text.
        let result = state.caller.consensus_reads_typed(records);
        match result {
            Ok(group_output) => {
                all_output.merge(group_output);
                batch_stats.merge(state.caller.statistics());
                if track_rejects {
                    for raw in &state.caller.take_rejected_reads() {
                        super::append_framed_bytes(&mut rejects_bytes, raw)?;
                    }
                }
            }
            Err(e) => {
                // A "duplex disagreement" error isn't fatal — preserve stats +
                // rejects and move on. Anything else is hard.
                if e.is_duplex_disagreement() {
                    batch_stats.merge(state.caller.statistics());
                    if track_rejects {
                        for raw in &state.caller.take_rejected_reads() {
                            super::append_framed_bytes(&mut rejects_bytes, raw)?;
                        }
                    }
                } else {
                    // `{:#}` on the anyhow view preserves the nested cause chain,
                    // matching the context group.rs keeps for an equivalent failure.
                    let err = anyhow::Error::from(e);
                    return Err(io::Error::other(format!(
                        "CODEC consensus error for MI {mi}: {err:#}"
                    )));
                }
            }
        }
    }

    // Merge per-batch metrics into this worker's slot.
    accumulators.with_slot(|m| {
        m.stats.merge(&batch_stats);
        m.groups_processed += groups_count;
    });

    // Progress logging at million-record boundaries.
    let prev = progress.fetch_add(total_input_records, Ordering::Relaxed);
    if (prev + total_input_records) / 1_000_000 > prev / 1_000_000 {
        info!("Processed {} records", prev + total_input_records);
    }

    state.sizer.finish(&mut all_output.data, input_len);
    let consensus = DecompressedBlock { batch_serial, bytes: all_output.data };
    let rejects = if rejects_bytes.is_empty() {
        None
    } else {
        Some(DecompressedBlock { batch_serial, bytes: rejects_bytes })
    };
    Ok((consensus, rejects))
}

/// Metrics-on variant of the per-batch codec body. Collects one
/// `(TemplateInfo, ReadInfoKey)` entry per qualifying template across **every**
/// family in the batch — done before `run_codec_consensus_batch` consumes the
/// groups, so families the `min_reads` threshold later rejects are still
/// counted — then splits those entries into maximal same-key runs
/// (`split_into_runs`) and classifies each run as an interior (whole,
/// complete-within-this-batch) coordinate group or a batch-boundary run
/// needing cross-batch reassembly (`classify_batch_runs`). Interior runs are
/// recorded directly into this worker's `ConsensusMetricsSlot` under one
/// `with_slot` lock acquisition per batch; boundary runs are submitted to the
/// shared `BoundaryReorder`, which closes coordinate groups incrementally as
/// the batch-serial prefix becomes contiguous, and whichever groups that
/// submission closes are recorded into this worker's slot under a second
/// `with_slot` acquisition, taken after the reorder's own mutex is released
/// (H3 design §6.3 — no lock-order cycle). This mirrors duplex's
/// `run_duplex_consensus_batch_with_metrics`: metrics recording happens inline
/// in the consensus worker body, so the step's Outputs shape is unchanged from
/// the metrics-off variant. Delegates the unchanged consensus calling to
/// `run_codec_consensus_batch`. Selected at chain-build time only when this
/// stage's `metrics` field is set (`add_codec`); the metrics-off build calls
/// `run_codec_consensus_batch` directly, so there is no runtime metrics work
/// on that path (spec §7.1).
fn run_codec_consensus_batch_with_metrics(
    state: &mut CodecState,
    item: BatchedMiGroups,
    track_rejects: bool,
    accumulators: &Arc<PerThreadAccumulator<CollectedCodecMetrics>>,
    progress: &Arc<AtomicU64>,
    qc: &Arc<crate::inline_metrics_collector::ConsensusMetricsCaptures>,
) -> io::Result<(DecompressedBlock, Option<DecompressedBlock>)> {
    // This body runs only on the metrics-on path (it requires `qc`), so the
    // header/library index are always present here.
    let header = state.header.as_ref().expect("metrics-on state carries the header");
    let library_index =
        state.library_index.as_ref().expect("metrics-on state carries the library index");
    // Interior/boundary recording is shared with the other consensus modes and
    // the standalone `MetricsSink`; see `record_batch_metrics`.
    crate::inline_metrics_collector::record_batch_metrics(
        qc,
        header,
        library_index,
        item.batch_serial,
        &item.groups,
    )?;

    run_codec_consensus_batch(state, item, track_rejects, accumulators, progress)
}

/// Build the 2-output `CodecConsensus` step (used when BOTH `--rejects` and
/// `--metrics` are set): branch 0 = consensus, branch 1 = rejects. Same
/// Outputs shape as [`build_codec_consensus_step_with_rejects`] — metrics are
/// recorded inline into `cap.qc_metrics`'s per-thread accumulator rather than
/// via an extra output branch. Parallel, `ByItemOrdinal`.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_codec`.
///
/// # Panics
///
/// Panics if `cap.qc_metrics` is `None`. Unreachable in practice: `ChainBuilder::add_codec`
/// selects this metrics-ON builder only when `--metrics` is set, in which case `qc_metrics`
/// is always `Some`.
pub(crate) fn build_codec_consensus_step_with_rejects_and_metrics(
    limit_bytes: u64,
    cap: CodecConsensusCaptures,
) -> impl Step<Input = BatchedMiGroups, Outputs = OrderedBytesTuple2<DecompressedBlock, DecompressedBlock>>
{
    let CodecConsensusCaptures {
        track_rejects,
        read_name_prefix,
        read_group_id,
        consensus_options,
        accumulators,
        progress,
        header,
        library_index,
        qc_metrics,
    } = cap;
    let qc = qc_metrics
        .expect("build_codec_consensus_step_with_rejects_and_metrics requires qc_metrics");

    let init = make_codec_consensus_init(
        read_name_prefix,
        read_group_id,
        consensus_options,
        track_rejects,
        header,
        library_index,
        usize::try_from(limit_bytes).unwrap_or(usize::MAX),
    );
    let body = move |state: &mut CodecState,
                     item: BatchedMiGroups|
          -> io::Result<Process2Output<DecompressedBlock, DecompressedBlock>> {
        let (consensus, rejects) = run_codec_consensus_batch_with_metrics(
            state,
            item,
            track_rejects,
            &accumulators,
            &progress,
            &qc,
        )?;
        // X5-001 dense-serial rule: emit a (zero-byte) rejects block on an
        // all-clean batch so the rejects branch's reorder stage sees a dense
        // serial sequence, exactly as the metrics-off rejects builder does.
        let rejects = rejects.unwrap_or(DecompressedBlock {
            batch_serial: consensus.batch_serial,
            bytes: Vec::new(),
        });
        Ok(Process2Output::both(consensus, rejects))
    };

    process2_with_worker_state::<
        BatchedMiGroups,
        DecompressedBlock,
        DecompressedBlock,
        CodecState,
        _,
        _,
    >("CodecConsensus", limit_bytes, limit_bytes, init, body)
}

/// Build the 1-output (kept-only) `CodecConsensus` step (used when
/// `--metrics` is set but `--rejects` is not): same Outputs shape as
/// [`build_codec_consensus_step_kept_only`] — metrics are recorded inline
/// into `cap.qc_metrics`'s per-thread accumulator rather than via an extra
/// output branch.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_codec`.
///
/// # Panics
///
/// Panics if `cap.qc_metrics` is `None`. Unreachable in practice: `ChainBuilder::add_codec`
/// selects this metrics-ON builder only when `--metrics` is set, in which case `qc_metrics`
/// is always `Some`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_codec_consensus_step_metrics(
    limit_bytes: u64,
    cap: CodecConsensusCaptures,
) -> ProcessWithWorkerState<
    BatchedMiGroups,
    DecompressedBlock,
    impl Fn(&mut CodecState, BatchedMiGroups) -> io::Result<DecompressedBlock> + Send + Sync + 'static,
    CodecState,
    impl Fn() -> CodecState + Send + Sync + 'static,
> {
    let CodecConsensusCaptures {
        track_rejects,
        read_name_prefix,
        read_group_id,
        consensus_options,
        accumulators,
        progress,
        header,
        library_index,
        qc_metrics,
    } = cap;
    let qc = qc_metrics.expect("build_codec_consensus_step_metrics requires qc_metrics");

    let init = make_codec_consensus_init(
        read_name_prefix,
        read_group_id,
        consensus_options,
        track_rejects,
        header,
        library_index,
        usize::try_from(limit_bytes).unwrap_or(usize::MAX),
    );
    let body =
        move |state: &mut CodecState, item: BatchedMiGroups| -> io::Result<DecompressedBlock> {
            let (consensus, _rejects) = run_codec_consensus_batch_with_metrics(
                state,
                item,
                track_rejects,
                &accumulators,
                &progress,
                &qc,
            )?;
            Ok(consensus)
        };

    process_with_worker_state::<BatchedMiGroups, DecompressedBlock, _, CodecState, _>(
        "CodecConsensus",
        limit_bytes,
        init,
        body,
    )
}

/// Build the 2-output `CodecConsensus` step (used when `--rejects` is set):
/// branch 0 = consensus, branch 1 = rejects.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_codec`.
pub(crate) fn build_codec_consensus_step_with_rejects(
    limit_bytes: u64,
    cap: CodecConsensusCaptures,
) -> impl Step<Input = BatchedMiGroups, Outputs = OrderedBytesTuple2<DecompressedBlock, DecompressedBlock>>
{
    let CodecConsensusCaptures {
        track_rejects,
        read_name_prefix,
        read_group_id,
        consensus_options,
        accumulators,
        progress,
        header,
        library_index,
        qc_metrics: _,
    } = cap;

    let init = make_codec_consensus_init(
        read_name_prefix,
        read_group_id,
        consensus_options,
        track_rejects,
        header,
        library_index,
        usize::try_from(limit_bytes).unwrap_or(usize::MAX),
    );
    let body = move |state: &mut CodecState,
                     item: BatchedMiGroups|
          -> io::Result<Process2Output<DecompressedBlock, DecompressedBlock>> {
        let (consensus, rejects) =
            run_codec_consensus_batch(state, item, track_rejects, &accumulators, &progress)?;
        if let Some(r) = rejects {
            Ok(Process2Output::both(consensus, r))
        } else {
            // X5-001: an all-clean batch must still emit a (zero-byte) rejects
            // block so the rejects branch's `ByItemOrdinal` reorder stage sees a
            // dense serial sequence; pushing nothing (`only_a`) leaves a gap at
            // this serial that wedges the rejects sink. The empty `Vec` does not
            // allocate and produces no physical BGZF block.
            let batch_serial = consensus.batch_serial;
            Ok(Process2Output::both(
                consensus,
                DecompressedBlock { batch_serial, bytes: Vec::new() },
            ))
        }
    };

    process2_with_worker_state::<
        BatchedMiGroups,
        DecompressedBlock,
        DecompressedBlock,
        CodecState,
        _,
        _,
    >("CodecConsensus", limit_bytes, limit_bytes, init, body)
}

/// Build the 1-output kept-only `CodecConsensus` step (used when `--rejects`
/// is unset). The framework has no public discard sink, so omitting the rejects
/// branch requires this single-output variant.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_codec`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_codec_consensus_step_kept_only(
    limit_bytes: u64,
    cap: CodecConsensusCaptures,
) -> ProcessWithWorkerState<
    BatchedMiGroups,
    DecompressedBlock,
    impl Fn(&mut CodecState, BatchedMiGroups) -> io::Result<DecompressedBlock> + Send + Sync + 'static,
    CodecState,
    impl Fn() -> CodecState + Send + Sync + 'static,
> {
    let CodecConsensusCaptures {
        track_rejects,
        read_name_prefix,
        read_group_id,
        consensus_options,
        accumulators,
        progress,
        header,
        library_index,
        qc_metrics: _,
    } = cap;

    let init = make_codec_consensus_init(
        read_name_prefix,
        read_group_id,
        consensus_options,
        track_rejects,
        header,
        library_index,
        usize::try_from(limit_bytes).unwrap_or(usize::MAX),
    );
    let body =
        move |state: &mut CodecState, item: BatchedMiGroups| -> io::Result<DecompressedBlock> {
            let (consensus, _rejects) =
                run_codec_consensus_batch(state, item, track_rejects, &accumulators, &progress)?;
            Ok(consensus)
        };

    process_with_worker_state::<BatchedMiGroups, DecompressedBlock, _, CodecState, _>(
        "CodecConsensus",
        limit_bytes,
        init,
        body,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::codec::Codec;
    use clap::Parser;

    /// The `CodecOptions -> CodecConsensusOptions` mapping inside `add_codec`
    /// must carry every tuning flag. The
    /// `test_codec_chain_matches_single_threaded` parity tests compare two
    /// chain runs that BOTH go through this mapping, so they cannot catch a
    /// field dropped or swapped inside it; this test exercises the mapping
    /// directly, driven through `try_parse_from` + `to_codec_options()` (not
    /// a hand-built `CodecOptions` literal) with every value non-default, so
    /// a field read from the wrong source fails rather than coincidentally
    /// matching a default. Mirrors `to_codec_options_carries_every_tuning_flag`
    /// in `commands::codec`, which covers the other half of the pipeline
    /// (CLI args -> `CodecOptions`).
    #[test]
    fn codec_consensus_options_carries_every_tuning_flag() {
        let cmd = Codec::try_parse_from([
            "codec",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--error-rate-pre-umi",
            "42",
            "--error-rate-post-umi",
            "37",
            "--min-input-base-quality",
            "16",
            "--output-per-base-tags=false",
            "--tie-rule",
            "ulp-relative",
            "--min-reads",
            "4",
            "--max-reads",
            "88",
            "--min-duplex-length",
            "9",
            "--legacy-overlap-window",
            "--single-strand-qual",
            "12",
            "--outer-bases-qual",
            "15",
            "--outer-bases-length",
            "7",
            "--max-duplex-disagreement-rate",
            "0.25",
            "--max-duplex-disagreements",
            "6",
        ])
        .expect("parses");
        let codec_options = cmd.to_codec_options();

        let cell_tag =
            noodles::sam::alignment::record::data::field::Tag::from(crate::sam::SamTag::CB);
        let opts = codec_consensus_options(&codec_options, cell_tag);

        assert_eq!(opts.min_input_base_quality, 16);
        assert_eq!(opts.error_rate_pre_umi, 42);
        assert_eq!(opts.error_rate_post_umi, 37);
        assert_eq!(opts.min_reads_per_strand, 4);
        assert_eq!(opts.max_reads_per_strand, Some(88));
        assert_eq!(opts.min_duplex_length, 9);
        assert_eq!(opts.single_strand_qual, Some(12));
        assert_eq!(opts.outer_bases_qual, Some(15));
        assert_eq!(opts.outer_bases_length, 7);
        assert_eq!(opts.max_duplex_disagreements, 6);
        assert!((opts.max_duplex_disagreement_rate - 0.25).abs() < f64::EPSILON);
        assert!(opts.legacy_overlap_window, "--legacy-overlap-window must reach the mapping");
        assert_eq!(opts.cell_tag, Some(cell_tag));
        assert!(!opts.produce_per_base_tags, "an explicit false must not be lost");
        assert_eq!(
            opts.tie_rule,
            fgumi_consensus::TieRule::UlpRelative,
            "--tie-rule must reach the mapping"
        );
    }

    /// Output sizing (see the simplex counterpart): the second of two identical
    /// batches is reserved from the observed first batch, fits, and is not
    /// over-reserved; the fixture produces CODEC consensus.
    #[test]
    fn codec_output_is_reserved_from_the_observed_ratio() {
        use crate::pipeline::chains::commands::consensus_fixtures::{
            assert_sized_from_the_previous_batch, codec_groups_for_test,
        };
        let init = make_codec_consensus_init(
            "p".into(),
            "A".into(),
            CodecConsensusOptions::default(),
            false,
            None,
            None,
            usize::MAX,
        );
        let mut state = init();
        let groups = codec_groups_for_test(40);
        let accumulators = PerThreadAccumulator::new(1);
        let progress = Arc::new(AtomicU64::new(0));
        let batch = |state: &mut CodecState, serial, groups| {
            run_codec_consensus_batch(
                state,
                BatchedMiGroups::new(serial, groups),
                false,
                &accumulators,
                &progress,
            )
            .expect("codec batch")
            .0
        };
        let first = batch(&mut state, 0, groups.clone());
        let second = batch(&mut state, 1, groups);
        assert_sized_from_the_previous_batch(&first, &second, state.sizer.last_reserved);
    }

    /// The stats hook writes `--stats`, summed over all worker slots, after the summary hook
    /// has read the same accumulators; without `--stats` it writes nothing.
    #[rstest::rstest]
    #[case::with_stats(true)]
    #[case::without_stats(false)]
    fn stats_hook_writes_the_requested_file(#[case] requested: bool) {
        let dir = tempfile::tempdir().unwrap();
        let stats_path = dir.path().join("stats.txt");
        let accumulators = PerThreadAccumulator::<CollectedCodecMetrics>::new(2);
        for slot in accumulators.slots() {
            slot.lock().stats.consensus_reads_generated = 3;
        }

        Box::new(CodecFinalizeHook { accumulators: Arc::clone(&accumulators) }).finalize().unwrap();
        assert!(!stats_path.exists());

        Box::new(CodecStatsFinalizeHook {
            accumulators,
            stats_path: requested.then(|| stats_path.clone()),
            timer: OperationTimer::new("test"),
        })
        .finalize()
        .unwrap();

        assert_eq!(stats_path.exists(), requested);
        if requested {
            let stats = std::fs::read_to_string(&stats_path).unwrap();
            let consensus_reads = stats
                .lines()
                .find_map(|line| line.strip_prefix("consensus_reads_emitted\t"))
                .and_then(|rest| rest.split('\t').next());
            assert_eq!(consensus_reads, Some("6"), "{stats}");
        }
    }
}

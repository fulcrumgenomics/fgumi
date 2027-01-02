//! Chain builder support for `Stage::Retag`.
//!
//! Holds the retag-specific finalize hooks and the process-step factories that
//! `ChainBuilder::add_retag` imports. retag is a pure per-record transform (no
//! grouping preamble, no rejects), so it mirrors filter's
//! `build_filter_step_single_no_rejects` shape. Two builders share the per-record
//! `retag_one_record` / per-batch `finalize_retag_batch` bodies: the owned
//! `build_retag_process_step` (`DecodedRecordBatch → DecompressedBlock`, for a
//! SAM source) and the borrowed decode-free `build_retag_process_step_raw`
//! (`RecordBatch → DecompressedBlock`, for a BAM source).
//!
//! The per-operation counters (`Vec<OpCounts>`, positionally indexed by op), the
//! per-record apply engine (`apply_op`), and the row-building
//! (`RetagMetric::from_counts`) all live in `commands::retag` and are reused
//! verbatim here, so the metrics rows are defined in exactly one place.
//! `sum_slot_counts` reduces the chain's per-thread accumulator into that shared
//! `Vec<OpCounts>`.

use std::io;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use anyhow::Result;
use log::{info, warn};

use crate::commands::retag::{
    OpCounts, RetagMetric, RetagOp, RetagProcessCaptures, apply_op, sum_slot_counts,
};
use crate::logging::OperationTimer;
use crate::per_thread_accumulator::PerThreadAccumulator;
use crate::pipeline::chains::FinalizeHook;
use fgumi_raw_bam::RawRecord;

use crate::pipeline::steps::process::{ProcessOrdered, process_ordered};
use crate::pipeline::steps::types::{DecodedRecordBatch, DecompressedBlock, RecordBatch};

// ─────────────────────────────────────────────────────────────────────────────
// Finalize hooks
// ─────────────────────────────────────────────────────────────────────────────

/// Always-run finalize hook: logs the `=== Summary ===` banner. Registered on
/// the always-run `finalize` list, so it reports even on a failed/partial run —
/// the summary counts what was processed before the failure rather than being
/// suppressed by an early `?`. The completion line belongs to the success-only
/// [`RetagMetricsFinalizeHook`].
///
/// `record_count` comes from the shared `progress` counter (the process step
/// increments it once per record), NOT from summing `records_applied` across ops
/// — that would undercount whenever an op's source tag is absent on some records.
pub(crate) struct RetagFinalizeHook {
    pub(crate) accumulators: Arc<PerThreadAccumulator<Vec<OpCounts>>>,
    pub(crate) operations: Vec<RetagOp>,
    pub(crate) progress: Arc<AtomicU64>,
}

impl FinalizeHook for RetagFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        let RetagFinalizeHook { accumulators, operations, progress } = *self;
        let record_count = progress.load(Ordering::Relaxed);
        let counts = sum_slot_counts(&accumulators, operations.len());

        info!("=== Summary ===");
        info!("Records processed: {record_count}");
        for (op, op_counts) in operations.iter().zip(&counts) {
            info!(
                "{op}: applied={} overwritten={} missing={}",
                op_counts.records_applied, op_counts.dst_overwritten, op_counts.src_missing
            );
        }

        Ok(())
    }
}

/// Success-only finalize hook: the warn-on-zero-match loop, the `--metrics` TSV
/// write and the completion line. Registered on `finalize_on_success` (not the
/// always-run list) so a failed/partial run publishes none of them — each is
/// only meaningful once every record was processed.
pub(crate) struct RetagMetricsFinalizeHook {
    pub(crate) accumulators: Arc<PerThreadAccumulator<Vec<OpCounts>>>,
    pub(crate) operations: Vec<RetagOp>,
    pub(crate) metrics: Option<PathBuf>,
    pub(crate) progress: Arc<AtomicU64>,
    pub(crate) timer: OperationTimer,
}

impl FinalizeHook for RetagMetricsFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        let RetagMetricsFinalizeHook { accumulators, operations, metrics, progress, timer } = *self;
        let counts = sum_slot_counts(&accumulators, operations.len());

        // Warn on operations that never matched — the usual sign of a mistyped
        // source tag.
        for (op, op_counts) in operations.iter().zip(&counts) {
            if op_counts.records_applied == 0 {
                warn!("{}", zero_match_warning(*op));
            }
        }

        if let Some(path) = &metrics {
            let rows: Vec<RetagMetric> = operations
                .iter()
                .zip(&counts)
                .map(|(op, c)| RetagMetric::from_counts(*op, c))
                .collect();
            fgumi_metrics::write_metrics(path, &rows, "retag")?;
            info!("Wrote metrics to: {}", path.display());
        }

        timer.log_completion(progress.load(Ordering::Relaxed));
        Ok(())
    }
}

/// The warning logged for an operation that matched zero records — the usual sign of a
/// mistyped source tag. Single-source wording is pinned verbatim by the cutover parity
/// test; a multi-source op (`pair`) names every source it needed.
fn zero_match_warning(op: RetagOp) -> String {
    let sources: Vec<String> = op.sources().iter().map(ToString::to_string).collect();
    let noun = if sources.len() == 1 { "the source tag" } else { "all of the source tags" };
    format!(
        "operation '{op}' matched zero records: no record carried {noun} '{}'",
        sources.join(",")
    )
}

// ─────────────────────────────────────────────────────────────────────────────
// Process-step factory
// ─────────────────────────────────────────────────────────────────────────────

/// Apply every retag op to one record and write it framed to `bytes`, folding
/// per-op counts into the batch-local `batch_counts` (positionally indexed by
/// op, same length as `captures.operations`).
///
/// The single per-record body shared by the owned (`DecodedRecordBatch`) and
/// borrowed (`RecordBatch`) retag builders, so the apply engine, counting, and
/// framing cannot drift between the decode path and the decode-free fast path.
fn retag_one_record(
    record: &mut RawRecord,
    captures: &RetagProcessCaptures,
    batch_counts: &mut [OpCounts],
    bytes: &mut Vec<u8>,
) -> io::Result<()> {
    for (op, op_counts) in captures.operations.iter().zip(batch_counts.iter_mut()) {
        apply_op(record, *op, op_counts).map_err(io::Error::other)?;
    }
    fgumi_raw_bam::write_framed_record(bytes, record.as_ref())?;
    Ok(())
}

/// Build the retag process step: `DecodedRecordBatch → DecompressedBlock`,
/// parallel, `ByItemOrdinal` (input order preserved). Applies every op to each
/// record via the shared [`retag_one_record`], folding per-op counts into this
/// worker's accumulator slot, then serialises every record (retag keeps all
/// records — no rejects, no filtering).
///
/// Returns the concrete `ProcessOrdered` (not `impl Step`) — the closure type is
/// opaque-return and cannot name itself, matching the filter/dedup factories.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_retag`.
#[allow(clippy::type_complexity)]
pub(crate) fn build_retag_process_step(
    limit_bytes: u64,
    captures: RetagProcessCaptures,
    accumulators: Arc<PerThreadAccumulator<Vec<OpCounts>>>,
) -> ProcessOrdered<
    DecodedRecordBatch,
    DecompressedBlock,
    impl Fn(DecodedRecordBatch) -> io::Result<DecompressedBlock> + Send + Sync + 'static,
> {
    let n_ops = captures.operations.len();
    process_ordered::<DecodedRecordBatch, DecompressedBlock, _>(
        "RetagProcess",
        limit_bytes,
        move |item: DecodedRecordBatch| -> io::Result<DecompressedBlock> {
            let batch_serial = item.batch_serial();
            let records = item.into_records();
            let total_records = records.len() as u64;
            let mut bytes: Vec<u8> = Vec::new();

            // Accumulate per-op counts into a batch-local vector, then merge into
            // the shared per-thread slot with a SINGLE lock at batch end (mirrors
            // filter's `record_batch_metrics`), rather than locking per record.
            let mut batch_counts = vec![OpCounts::default(); n_ops];
            for decoded in records {
                let mut record = decoded.into_raw_bytes();
                retag_one_record(&mut record, &captures, &mut batch_counts, &mut bytes)?;
            }
            finalize_retag_batch(&accumulators, &captures, n_ops, &batch_counts, total_records);

            Ok(DecompressedBlock { batch_serial, bytes })
        },
    )
}

/// Fold a batch's per-op counts into the shared per-thread accumulator slot with
/// a single lock, then bump the aggregate record-count / heartbeat. Shared by
/// the owned and borrowed retag builders so the metric merge cannot drift.
fn finalize_retag_batch(
    accumulators: &PerThreadAccumulator<Vec<OpCounts>>,
    captures: &RetagProcessCaptures,
    n_ops: usize,
    batch_counts: &[OpCounts],
    total_records: u64,
) {
    accumulators.with_slot(|slot: &mut Vec<OpCounts>| {
        // Lazily size the slot to the operation count on first use (mirrors the
        // pre-cutover run_threaded process closure).
        if slot.is_empty() {
            slot.resize(n_ops, OpCounts::default());
        }
        for (agg, part) in slot.iter_mut().zip(batch_counts.iter()) {
            agg.records_applied += part.records_applied;
            agg.dst_overwritten += part.dst_overwritten;
            agg.src_missing += part.src_missing;
        }
    });

    // Heartbeat + record-count source for RetagFinalizeHook: a shared
    // `Arc<AtomicU64>` that doubles as the aggregate record count the finalize
    // hook reads at drain, trivially shared across the parallel workers.
    let prev = captures.progress.fetch_add(total_records, Ordering::Relaxed);
    if (prev + total_records) / 1_000_000 > prev / 1_000_000 {
        info!("Processed {} records", prev + total_records);
    }
}

/// Build the retag process step on the decode-free `RecordBatch` fast path.
///
/// `RecordBatch → DecompressedBlock`. Behavior identical to
/// [`build_retag_process_step`] — same [`retag_one_record`] per record and
/// [`finalize_retag_batch`] per batch — but iterates borrowed record byte-ranges
/// via [`for_each_raw_record`](crate::pipeline::chains::commands::for_each_raw_record)
/// with one reused scratch `RawRecord`, skipping the per-record `DecodedRecord`
/// allocation and the dead `GroupKey` of the decode path.
///
/// `pub(crate)` — consumed only by `ChainBuilder::add_retag` on a BAM source.
#[allow(clippy::type_complexity)]
pub(crate) fn build_retag_process_step_raw(
    limit_bytes: u64,
    captures: RetagProcessCaptures,
    accumulators: Arc<PerThreadAccumulator<Vec<OpCounts>>>,
) -> ProcessOrdered<
    RecordBatch,
    DecompressedBlock,
    impl Fn(RecordBatch) -> io::Result<DecompressedBlock> + Send + Sync + 'static,
> {
    let n_ops = captures.operations.len();
    process_ordered::<RecordBatch, DecompressedBlock, _>(
        "RetagProcess",
        limit_bytes,
        move |item: RecordBatch| -> io::Result<DecompressedBlock> {
            let batch_serial = item.batch_serial();
            let total_records = item.len() as u64;
            let mut bytes: Vec<u8> = Vec::new();
            let mut batch_counts = vec![OpCounts::default(); n_ops];
            let mut scratch = RawRecord::new();

            crate::pipeline::chains::commands::for_each_raw_record(
                &item,
                &mut scratch,
                |record| retag_one_record(record, &captures, &mut batch_counts, &mut bytes),
            )?;

            finalize_retag_batch(&accumulators, &captures, n_ops, &batch_counts, total_records);

            Ok(DecompressedBlock { batch_serial, bytes })
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    #[rstest]
    #[case::single_source(
        "ZZ::delete",
        "operation 'ZZ::delete' matched zero records: no record carried the source tag 'ZZ'"
    )]
    #[case::pair(
        "rb,mb::pair::RX",
        "operation 'rb,mb::pair::RX' matched zero records: \
         no record carried all of the source tags 'rb,mb'"
    )]
    fn zero_match_warning_names_every_source(#[case] op: &str, #[case] expected: &str) {
        let op: RetagOp = op.parse().expect("valid op");
        assert_eq!(zero_match_warning(op), expected);
    }
}

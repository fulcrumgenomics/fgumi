//! `SortBuffer` — the record-input phase-1 front (`SortBuffer` → `SpillGather`
//! → `SpillBlockCompress` → `SpillWrite` → merge supply → `SortMerge`).
//!
//! `SortBuffer` (`Serial`) ingests `RecordBatch`es into an in-memory arena via
//! the order-erased `ChunkSorter` (each variant drives the same per-order
//! [`ArenaSortStrategy`] the record-input front was built around),
//! sorts each filled arena, and emits the sorted records as a [`SortChunkEvent`]
//! — **without touching disk**. Mid-stream spill
//! chunks (`Spill { seq, .. }`) and the final residual (`Residual`) flow to the
//! spill steps, which compress + write spills and pass the residual through.
//! When the merge will run in range mode (see
//! [`SortBuffer::with_range_eligibility`]) the final run is emitted as one
//! more `Spill` instead, so the merge holds no residual. The upstream sort
//! of a chain with a memory hand-off gate
//! ([`SortBuffer::with_memory_gate_main`]) spills it too, unindexed, whenever
//! a run is already on disk.
//!
//! Spill chunks are emitted **as the buffer fills** (not accumulated to the
//! end), and `try_run` drains the staged-events queue before popping the next
//! input batch, so staged chunks never accumulate *across* batches. Within a
//! single batch, `ingest_one_batch` seals one chunk each time the arena reaches
//! the run's limit. In production this fires at most once per batch — each input
//! `RecordBatch` is block-bounded (`ParseBamRecords` emits one batch per
//! decompressed BGZF block, orders of magnitude below the 512 MB default
//! `memory_limit`) — so peak memory stays at ~one spill chunk plus the live
//! buffer. If `memory_limit` is configured far below the batch size (as some
//! tests do to force spilling), a single batch may seal several chunks into
//! `pending` in one `ingest_one_batch` call; this only raises transient peak
//! memory — every sealed chunk is still emitted in order and no records are
//! dropped.
//!
//! A run's limit is the configured `memory_limit`, unless the buffer is a
//! downstream sort of a chain with a memory hand-off gate
//! ([`SortBuffer::with_memory_gate_reader`]): then each run reads its limit
//! from the gate when it starts (after each mid-stream seal, and at the top of a batch
//! while the run is empty), at most `memory_limit`, and keeps it until it
//! seals.
//!
//! All four sort orders (coordinate, template-coordinate, queryname lex +
//! natural) route through this step via the `ChunkSorter` order enum.

use std::collections::VecDeque;
use std::io;
use std::sync::Arc;

use anyhow::{Result, anyhow};
use fgumi_bam_io::ProgressTracker;
use fgumi_raw_bam::SamTag;
use fgumi_sort::{
    HalfMappedEnds, KeyTypesSpec, PooledSegmentedBuf, QnLex, QnNatural, QnSortState,
    QuerynameComparator, SegmentedBuf, SortOrder, SpillKeyKind, TemplateArenaAccumulator,
};
use noodles::sam::Header;

use crate::sort::memory_gate::{GateMain, GateReader};
use crate::sort::merge_mode::{RangeEligibility, RunIndexPolicy, SpillEstimate};
use crate::sort::protocol::{MemoryChunkErased, SortChunkEvent};
use crate::sort::{ArenaSortStrategy, CoordinateStrategy, QuerynameStrategy, TemplateStrategy};
use crate::types::RecordBatch;
use fgumi_pipeline_core::{
    HeldRetry, PhaseCap, Unpushed,
    held::HeldSlot,
    outputs::Single,
    queues::QueueSpec,
    reorder::BranchOrdering,
    step::{Affinity, Step, StepCtx, StepKind, StepOutcome, StepProfile},
};

/// Max staged events flushed to the output per `try_run` invocation.
const MAX_EVENTS_PER_LOCK: usize = 8;

/// Record-input arena accumulator: copies each pushed record into a growing
/// [`SegmentedBuf`] and drives an [`ArenaSortStrategy`] over the arena refs, so
/// the record-input (SAM / fused) path seals the same arena-backed chunks as the
/// block-input arena front (the split front in [`arena_split`](crate::sort::arena_split)).
/// At seal the filled arena is wrapped in an `Arc` and handed to the strategy (no
/// further record copies), and a fresh arena starts the next run.
struct ArenaAccum<S: ArenaSortStrategy> {
    strategy: S,
    arena: SegmentedBuf,
    /// The open run's limit: the configured `memory_limit`, or, with a gate
    /// reader, the limit read from the gate when the run started.
    memory_limit: usize,
    /// The configured `memory_limit`: a gated run's limit never exceeds it.
    ceiling: usize,
    /// The hand-off gate a downstream sort sizes each run from (`None`: every
    /// run's limit is `ceiling`).
    gate: Option<GateReader>,
    memory_used: usize,
    /// The current run's largest record (bytes, no length prefix).
    run_max_record: usize,
    total_records: u64,
    sort_threads: usize,
    /// Phase-1 cap the per-run sort takes whole (`None` = uncapped);
    /// see [`seal_under_cap`](crate::sort::arena_ingest::seal_under_cap).
    cap: Option<Arc<PhaseCap>>,
}

impl<S: ArenaSortStrategy> ArenaAccum<S> {
    fn new(strategy: S, memory_limit: usize, sort_threads: usize) -> Self {
        Self {
            strategy,
            arena: SegmentedBuf::new(),
            memory_limit,
            ceiling: memory_limit,
            gate: None,
            memory_used: 0,
            run_max_record: 0,
            total_records: 0,
            sort_threads,
            cap: None,
        }
    }

    /// Copy one record into the arena and accumulate its sort ref. Returns `true`
    /// once the run's limit (`memory_limit`) is reached.
    #[allow(clippy::cast_possible_truncation)] // offset/len fit usize on all supported (64-bit) targets
    fn push(&mut self, bam_bytes: &[u8]) -> Result<bool> {
        let len =
            u32::try_from(bam_bytes.len()).map_err(|_| anyhow!("record length exceeds u32"))?;
        let offset = self.arena.extend_from_slice(bam_bytes) as u64;
        let body = self.arena.slice(offset as usize, len as usize);
        // The strategy reads `body` to extract the sort key and stores only
        // `(key, offset, len)`; it does not retain `body`, so the arena may grow
        // (and this slice's borrow end) freely afterwards.
        self.strategy.push_record(body, offset, len).map_err(|e| anyhow!("{e:#}"))?;
        // Each record is charged its bytes plus its sort ref, so a run's records
        // and refs together fit the budget; template order charges the widest
        // ref until its first record chooses the lanes. Boundaries only, never
        // output: every order's sort is stable.
        let ref_width = self
            .strategy
            .ref_width()
            .unwrap_or_else(|| fgumi_sort::TemplateKeyVariant::WIDEST.ref_width());
        self.memory_used += bam_bytes.len() + ref_width;
        self.run_max_record = self.run_max_record.max(bam_bytes.len());
        self.total_records += 1;
        Ok(self.memory_used >= self.memory_limit)
    }

    /// Seal the current run: wrap the filled arena in an `Arc`, sort + materialize
    /// via the strategy, and reset for the next run. Empty if nothing was pushed
    /// since the last seal.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Interrupted`] if the run was cancelled while the
    /// seal waited for the phase cap; the run is then not sorted.
    fn take_sorted_chunk(&mut self) -> io::Result<MemoryChunkErased> {
        let arena = std::mem::replace(&mut self.arena, SegmentedBuf::new());
        self.memory_used = 0;
        self.run_max_record = 0;
        let arc = Arc::new(PooledSegmentedBuf::unpooled(arena));
        crate::sort::arena_ingest::seal_under_cap(
            &mut self.strategy,
            self.cap.as_deref(),
            arc,
            self.sort_threads,
        )
    }

    /// Seal the final run of a sort that spilled as `pieces` pre-sorted chunks
    /// (see [`ArenaSortStrategy::seal_pieces`]), under the whole phase cap.
    ///
    /// # Errors
    ///
    /// As [`Self::take_sorted_chunk`].
    fn take_sorted_pieces(&mut self, pieces: usize) -> io::Result<Vec<MemoryChunkErased>> {
        let arena = std::mem::replace(&mut self.arena, SegmentedBuf::new());
        self.memory_used = 0;
        self.run_max_record = 0;
        let arc = Arc::new(PooledSegmentedBuf::unpooled(arena));
        crate::sort::arena_ingest::seal_pieces_under_cap(
            &mut self.strategy,
            self.cap.as_deref(),
            arc,
            self.sort_threads,
            pieces,
        )
    }

    /// Start a run: with a gate reader, read the run's limit from the gate
    /// (at most `ceiling`); fixed until the run seals. Without one the limit
    /// stays `ceiling`.
    fn start_run(&mut self) {
        if let Some(reader) = self.gate.as_mut() {
            self.memory_limit = reader.run_limit(self.ceiling);
        }
    }

    /// [`Self::start_run`] if nothing was pushed since the last seal.
    fn start_run_if_empty(&mut self) {
        if self.memory_used == 0 {
            self.start_run();
        }
    }

    fn total_records(&self) -> u64 {
        self.total_records
    }

    /// Record bytes buffered for the current run.
    fn run_bytes(&self) -> u64 {
        self.arena.len() as u64
    }

    /// The current run's largest record (no length prefix); 0 when empty.
    fn run_max_record(&self) -> u64 {
        self.run_max_record as u64
    }
}

/// Everything a [`SortBuffer`] reads to provision its arena sorter — and
/// nothing else, so a caller cannot set a knob here that the buffer ignores.
#[derive(Debug, Clone, Copy)]
pub struct SortBufferConfig {
    /// The order to sort into.
    pub sort_order: SortOrder,
    /// In-memory budget, in bytes, before a sorted run is emitted. Under a
    /// memory hand-off gate ([`SortBuffer::with_memory_gate_reader`]) it is
    /// the ceiling of each run's limit.
    pub memory_limit: usize,
    /// Phase-1 (in-memory sort) worker count.
    pub sort_threads: usize,
    /// Cell barcode tag for template-coordinate order.
    pub cell_tag: Option<SamTag>,
    /// Template-coordinate key-lane spec.
    pub key_types: KeyTypesSpec,
}

/// Order-erased record-input arena sorter. Each variant pairs an [`ArenaAccum`]
/// with the concrete [`ArenaSortStrategy`] for its order; each seals the same
/// chunk type, through the same sort, as the block-input split front.
enum ChunkSorter {
    Coordinate(ArenaAccum<CoordinateStrategy>),
    Template(ArenaAccum<TemplateStrategy>),
    QuerynameLex(ArenaAccum<QuerynameStrategy<QnLex>>),
    QuerynameNatural(ArenaAccum<QuerynameStrategy<QnNatural>>),
}

impl ChunkSorter {
    /// Build the arena sorter matching `config.sort_order`, provisioning each
    /// order's strategy exactly as the block-input arena front does.
    fn new(config: SortBufferConfig, header: &Header) -> Result<Self> {
        let SortBufferConfig { sort_order, memory_limit, sort_threads, cell_tag, key_types } =
            config;
        Ok(match sort_order {
            SortOrder::Coordinate => {
                let n_ref = u32::try_from(header.reference_sequences().len())
                    .map_err(|_| anyhow!("reference sequence count overflows u32"))?;
                Self::Coordinate(ArenaAccum::new(
                    CoordinateStrategy::new(n_ref),
                    memory_limit,
                    sort_threads,
                ))
            }
            SortOrder::TemplateCoordinate => {
                let acc = TemplateArenaAccumulator::from_header(header, cell_tag, key_types);
                Self::Template(ArenaAccum::new(
                    TemplateStrategy::new(acc),
                    memory_limit,
                    sort_threads,
                ))
            }
            SortOrder::Queryname(QuerynameComparator::Lexicographic) => {
                Self::QuerynameLex(ArenaAccum::new(
                    QuerynameStrategy::new(QnSortState::new(false)),
                    memory_limit,
                    sort_threads,
                ))
            }
            SortOrder::Queryname(QuerynameComparator::Natural) => {
                Self::QuerynameNatural(ArenaAccum::new(
                    QuerynameStrategy::new(QnSortState::new(false)),
                    memory_limit,
                    sort_threads,
                ))
            }
        })
    }

    /// Share the sort's queryname key state (a no-op for the other orders).
    fn set_queryname_keys(&mut self, keys: QnSortState) {
        match self {
            Self::QuerynameLex(s) => s.strategy.set_keys(keys),
            Self::QuerynameNatural(s) => s.strategy.set_keys(keys),
            Self::Coordinate(_) | Self::Template(_) => {}
        }
    }

    /// Collect the sort's half-mapped templates' ends in `ends` (a no-op for the other orders).
    fn set_half_mapped_ends(&mut self, ends: &Arc<HalfMappedEnds>) {
        if let Self::Template(s) = self {
            s.strategy.set_half_mapped_ends(Arc::clone(ends));
        }
    }

    /// Make every run that sorts in parallel take the whole of `cap` (see
    /// [`seal_under_cap`](crate::sort::arena_ingest::seal_under_cap)).
    fn set_phase_cap(&mut self, cap: Option<Arc<PhaseCap>>) {
        let slot = match self {
            Self::Coordinate(s) => &mut s.cap,
            Self::Template(s) => &mut s.cap,
            Self::QuerynameLex(s) => &mut s.cap,
            Self::QuerynameNatural(s) => &mut s.cap,
        };
        *slot = cap;
    }

    /// Size every run from `reader` (see [`ArenaAccum::start_run`]); `None`
    /// keeps the configured limit.
    fn set_gate_reader(&mut self, reader: Option<GateReader>) {
        let slot = match self {
            Self::Coordinate(s) => &mut s.gate,
            Self::Template(s) => &mut s.gate,
            Self::QuerynameLex(s) => &mut s.gate,
            Self::QuerynameNatural(s) => &mut s.gate,
        };
        *slot = reader;
    }

    /// Read the run's limit from the gate if the open run is still empty
    /// (a publish between batches is seen by the next run to start).
    fn start_run_if_empty(&mut self) {
        match self {
            Self::Coordinate(s) => s.start_run_if_empty(),
            Self::Template(s) => s.start_run_if_empty(),
            Self::QuerynameLex(s) => s.start_run_if_empty(),
            Self::QuerynameNatural(s) => s.start_run_if_empty(),
        }
    }

    /// Push one record; `true` once the run hits its limit.
    fn push(&mut self, bam_bytes: &[u8]) -> Result<bool> {
        match self {
            Self::Coordinate(s) => s.push(bam_bytes),
            Self::Template(s) => s.push(bam_bytes),
            Self::QuerynameLex(s) => s.push(bam_bytes),
            Self::QuerynameNatural(s) => s.push(bam_bytes),
        }
    }

    /// Seal + materialize the current run into one erased chunk (empty if nothing
    /// was pushed), resetting for the next run. Fails with
    /// [`io::ErrorKind::Interrupted`] if the run was cancelled while waiting for
    /// the phase cap.
    fn take_sorted_chunk(&mut self) -> io::Result<MemoryChunkErased> {
        match self {
            Self::Coordinate(s) => s.take_sorted_chunk(),
            Self::Template(s) => s.take_sorted_chunk(),
            Self::QuerynameLex(s) => s.take_sorted_chunk(),
            Self::QuerynameNatural(s) => s.take_sorted_chunk(),
        }
    }

    /// Take the final residual. Without spills it is zero or one chunk (one
    /// globally-sorted chunk keeps the merge's single-chunk fast path). After a
    /// spill, at more than one sort thread, an order that splits its final run
    /// (`ArenaSortStrategy::SPLITS_FINAL_RUN`; every order but coordinate) seals
    /// it as `sort_threads` pre-sorted pieces over contiguous input ranges: the
    /// k-way merge that follows anyway does the final interleave, and the
    /// pieces sort in parallel. Ties stay stable: the merge orders memory
    /// pieces after the spills and in push order.
    ///
    /// An empty residual is normally dropped. The one EXCEPTION is
    /// template-coordinate when there were prior spills: the empty chunk still
    /// carries the chosen `--key-types` narrow-lane variant, which is the only
    /// signal `SortMerge`'s `build_driver` has to pick the spill files' key width.
    /// Without it, a run whose records all spilled (empty final residual) would
    /// leave the merge to default to the full 40-byte key and misread the
    /// narrow-key spills. Coordinate and queryname have a fixed key type, so their
    /// empty residual is dropped as before; with no spills there is nothing to
    /// disambiguate, so the fast path (single non-empty chunk) is preserved.
    fn take_residual_chunks(&mut self, had_spills: bool) -> io::Result<Vec<MemoryChunkErased>> {
        let pieces = self.sort_threads();
        if !had_spills || pieces <= 1 || !self.splits_final_run() {
            return Ok(residual_chunks_for(self.take_sorted_chunk()?, had_spills));
        }
        let mut chunks = match self {
            Self::Coordinate(s) => s.take_sorted_pieces(pieces),
            Self::Template(s) => s.take_sorted_pieces(pieces),
            Self::QuerynameLex(s) => s.take_sorted_pieces(pieces),
            Self::QuerynameNatural(s) => s.take_sorted_pieces(pieces),
        }?;
        if chunks.len() == 1 {
            let chunk = chunks.pop().expect("one chunk");
            return Ok(residual_chunks_for(chunk, had_spills));
        }
        Ok(chunks)
    }

    /// Whether this order seals the final run of a spilled sort as pieces.
    fn splits_final_run(&self) -> bool {
        match self {
            Self::Coordinate(_) => CoordinateStrategy::SPLITS_FINAL_RUN,
            Self::Template(_) => TemplateStrategy::SPLITS_FINAL_RUN,
            Self::QuerynameLex(_) => QuerynameStrategy::<QnLex>::SPLITS_FINAL_RUN,
            Self::QuerynameNatural(_) => QuerynameStrategy::<QnNatural>::SPLITS_FINAL_RUN,
        }
    }

    /// The phase-1 width the sorter seals at.
    fn sort_threads(&self) -> usize {
        match self {
            Self::Coordinate(s) => s.sort_threads,
            Self::Template(s) => s.sort_threads,
            Self::QuerynameLex(s) => s.sort_threads,
            Self::QuerynameNatural(s) => s.sort_threads,
        }
    }

    fn total_records(&self) -> u64 {
        match self {
            Self::Coordinate(s) => s.total_records(),
            Self::Template(s) => s.total_records(),
            Self::QuerynameLex(s) => s.total_records(),
            Self::QuerynameNatural(s) => s.total_records(),
        }
    }

    /// Record bytes buffered for the current run.
    fn run_bytes(&self) -> u64 {
        match self {
            Self::Coordinate(s) => s.run_bytes(),
            Self::Template(s) => s.run_bytes(),
            Self::QuerynameLex(s) => s.run_bytes(),
            Self::QuerynameNatural(s) => s.run_bytes(),
        }
    }

    /// The current run's largest record (no length prefix); 0 when empty.
    fn run_max_record(&self) -> u64 {
        match self {
            Self::Coordinate(s) => s.run_max_record(),
            Self::Template(s) => s.run_max_record(),
            Self::QuerynameLex(s) => s.run_max_record(),
            Self::QuerynameNatural(s) => s.run_max_record(),
        }
    }
}

/// Decide whether a run's final (residual) chunk is emitted.
///
/// Split out of `ChunkSorter::take_residual_chunks` so the rule can be tested
/// without constructing a whole accumulator: the interesting behaviour is a pure
/// function of the chunk and whether the run spilled.
///
/// An empty residual is normally dropped. The one EXCEPTION is
/// template-coordinate when there were prior spills: the empty chunk is the only
/// carrier of the chosen `--key-types` narrow-lane variant, which is the only
/// signal `SortMerge`'s `build_driver` has to pick the spill files' key width.
/// Dropping it leaves the merge defaulting to the full 40-byte key and misreading
/// the narrow-key spills — wrong output, not a crash.
fn residual_chunks_for(chunk: MemoryChunkErased, had_spills: bool) -> Vec<MemoryChunkErased> {
    let keep_empty_for_variant =
        had_spills && matches!(chunk, MemoryChunkErased::TemplateCoordinate(_));
    if chunk.is_empty() && !keep_empty_for_variant { Vec::new() } else { vec![chunk] }
}

/// What the mid-stream spills of a [`SortBuffer`] have written so far, counted
/// as they are sealed (so a function of the input alone): the run-index
/// policy's inputs.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct SpilledTotals {
    /// Record bytes of every spilled run.
    raw_bytes: u64,
    /// Records of every spilled run.
    records: u64,
    /// The largest record of every spilled run (no length prefix).
    max_record: u64,
    /// The spill runs' key kind; `None` before a spill.
    key_kind: Option<SpillKeyKind>,
}

impl SpilledTotals {
    /// These runs plus a run of `bytes` record bytes over `records` records
    /// whose largest record is `max_record` (bytes without length prefix),
    /// framed for the spill key kind, every largest record known.
    fn estimate_with(&self, bytes: u64, records: u64, max_record: u64) -> SpillEstimate {
        let kind = self.key_kind;
        let prefix = kind.map_or(0, |k| k.serialized_key_bytes() as u64);
        let framed = |b: u64, r: u64| SpillEstimate::framed_bytes(kind, b + 4 * r, r);
        let max = self.max_record.max(max_record);
        SpillEstimate {
            framed: framed(self.raw_bytes, self.records) + framed(bytes, records),
            max_record: (max > 0).then_some(max + 4 + prefix),
            unbounded: 0,
        }
    }
}

/// Push every record in `batch` into `sorter`, staging a sealed `Spill` chunk
/// into `pending` (and bumping `next_seq` and `spilled`) each time the arena
/// fills. Each `Spill` carries the run's index stride from `policy`; at each
/// seal the policy decides the next run's stride (from the spilled runs plus
/// the next run estimated at the sealed run's size). The sorter's budget is
/// the serial sort's whatever the stride: the indexes wait in the runs'
/// footers until the merge. Returns the number of records traversed and the
/// first push failure, if any.
///
/// The sorter is BORROWED, so a failure cannot leave the caller's sorter slot
/// empty — a state that would be indistinguishable from "finalized". The error
/// is returned rather than propagated with `?` so the caller can record it and
/// still account for the records it already consumed.
///
/// Ingest stops at the first failing record: the pushes that preceded it are
/// retained (they are already in the arena), but continuing would ingest records
/// *after* a rejected one and quietly sort a subset of the input.
fn ingest_batch_records(
    sorter: &mut ChunkSorter,
    batch: &RecordBatch,
    pending: &mut VecDeque<SortChunkEvent>,
    next_seq: &mut u32,
    spilled: &mut SpilledTotals,
    policy: &mut RunIndexPolicy,
) -> (u64, Option<io::Error>) {
    let mut batch_records = 0u64;
    for record in batch.iter_record_bytes() {
        batch_records += 1;
        let buffer_full = match sorter.push(record) {
            Ok(full) => full,
            Err(e) => {
                return (
                    batch_records,
                    Some(io::Error::other(format!("SortBuffer: push failed: {e:#}"))),
                );
            }
        };
        if buffer_full {
            // Seal the filled arena and stage it. We keep draining the rest
            // of the batch rather than stopping early — breaking here would
            // strand the batch's remaining records. Staging multiple chunks
            // per batch is correct (each is emitted in order downstream); in
            // production a block-bounded `RecordBatch` is far below
            // `memory_limit`, so this fires at most once per batch (see the
            // module docs).
            let run_bytes = sorter.run_bytes();
            let run_max = sorter.run_max_record();
            let chunk = match sorter.take_sorted_chunk() {
                Ok(chunk) => chunk,
                // Cancelled while the seal waited for the phase cap: the run
                // was not sorted, so nothing is staged.
                Err(e) => return (batch_records, Some(e)),
            };
            // The next run starts here, mid-stream: a gated run reads its
            // limit now. A seal at `finalize` starts no run, so reads nothing.
            sorter.start_run_if_empty();
            if !chunk.is_empty() {
                let run_records = chunk.len() as u64;
                spilled.raw_bytes += run_bytes;
                spilled.records += run_records;
                spilled.max_record = spilled.max_record.max(run_max);
                spilled.key_kind = Some(chunk.key_kind());
                pending.push_back(SortChunkEvent::Spill {
                    seq: *next_seq,
                    chunk,
                    records_ingested_so_far: sorter.total_records(),
                    index_stride: policy.stride(),
                });
                *next_seq += 1;
                // The next run makes `next_seq + 1` runs, estimated at the size
                // of the run just sealed, its largest record unknown.
                let estimate = spilled.estimate_with(0, 0, 0);
                let next = SpillEstimate::framed_bytes(
                    spilled.key_kind,
                    run_bytes + 4 * run_records,
                    run_records,
                );
                policy.at_run(
                    *next_seq as usize + 1,
                    spilled.key_kind,
                    SpillEstimate { unbounded: next, ..estimate },
                );
            }
        }
    }
    (batch_records, None)
}

/// `Serial` step that buffers, sorts, and emits sorted chunks for the spill steps.
pub struct SortBuffer {
    /// In-memory buffering sorter. `Some` while ingesting; `None` after the
    /// residual has been taken (finalized).
    sorter: Option<ChunkSorter>,
    /// Rebuild the template-library lookup before ingesting any records from an aligner.
    runtime_header: Option<(fgumi_pipeline_core::header::HeaderHandle, SortBufferConfig)>,
    /// Kept for the sorter a runtime header builds (see [`Self::with_half_mapped_ends`]).
    half_mapped_ends: Option<Arc<HalfMappedEnds>>,
    /// Sorted chunks awaiting output (spill chunks during ingest; the residual +
    /// `AllAnnounced` after finalize). Drained before the next batch is ingested.
    pending: VecDeque<SortChunkEvent>,
    /// Monotonic spill index. Each `Spill` event's `seq` (= the eventual slot
    /// `file_id`) makes the merge tie-break order independent of which
    /// worker compresses which block. Also the final `slot_count`.
    next_seq: u32,
    /// First ingest failure, if any. Once set the step is poisoned and every
    /// later `try_run` re-raises instead of ingesting or finalizing — a step
    /// that failed must never go on to report `Finished`, which downstream
    /// would read as a complete sort (see `try_run`). Holds the message rather
    /// than the `io::Error` because `io::Error` is not `Clone`.
    failed: Option<String>,
    held: HeldSlot<Unpushed<SortChunkEvent>>,
    output_byte_limit: u64,
    /// Whether the output queue is fixed-limit
    /// ([`Self::with_fixed_output_limit`]). Default `false`.
    fixed_output_limit: bool,
    affinity: Affinity,
    /// Read+ingest progress, logged every 1M records (mirrors the legacy
    /// "Read records" tracker) so the ingest rate over time is visible under
    /// `RUST_LOG=info` — distinguishes a slow read path from a stalled one.
    ingest_progress: ProgressTracker,
    /// Phase-1 cap the per-run sort takes whole, reported by
    /// `step_cap()` (`None` = uncapped).
    cap: Option<Arc<PhaseCap>>,
    /// The run-index policy: each run's index stride, and whether the final
    /// run spills.
    policy: RunIndexPolicy,
    /// What the mid-stream spills have written (the policy's inputs).
    spilled: SpilledTotals,
    /// The hand-off gate this sort sizes its runs from, as a downstream
    /// sort; installed in the sorter, and again in one rebuilt for a
    /// runtime header.
    gate_reader: Option<GateReader>,
    /// Spill the final run even when the policy's EOF rule keeps it
    /// resident, once a run is on disk: set for the upstream sort of a chain
    /// with a memory hand-off gate ([`Self::with_memory_gate_main`]).
    spill_final_run: bool,
}

impl SortBuffer {
    /// Build a `SortBuffer` from exactly the configuration it reads (see
    /// [`SortBufferConfig`]), writing sorted chunks bounded by
    /// `output_byte_limit` bytes.
    ///
    /// # Errors
    ///
    /// Returns an error if the header's reference-sequence count does not fit in
    /// a `u32` (the coordinate key's reference field).
    pub fn new(config: SortBufferConfig, header: &Header, output_byte_limit: u64) -> Result<Self> {
        let chunk_sorter = ChunkSorter::new(config, header)?;
        Ok(Self {
            sorter: Some(chunk_sorter),
            runtime_header: None,
            half_mapped_ends: None,
            pending: VecDeque::new(),
            next_seq: 0,
            failed: None,
            held: HeldSlot::new(),
            output_byte_limit,
            fixed_output_limit: false,
            affinity: Affinity::None,
            ingest_progress: ProgressTracker::new("Sort ingest records").with_interval(1_000_000),
            cap: None,
            policy: RunIndexPolicy::new(None),
            spilled: SpilledTotals::default(),
            gate_reader: None,
            spill_final_run: false,
        })
    }

    /// Resolve template-coordinate library ordering from the aligner's completed
    /// header on the first runtime dispatch, never during pipeline construction.
    /// Other orders do not depend on read groups and retain their eager sorter.
    /// Call before the step runs, with the same config passed to `new`.
    #[must_use]
    pub fn with_runtime_header(
        mut self,
        header: fgumi_pipeline_core::header::HeaderHandle,
        config: SortBufferConfig,
    ) -> Self {
        if config.sort_order == SortOrder::TemplateCoordinate {
            self.runtime_header = Some((header, config));
        }
        self
    }

    /// Make each run that sorts in parallel take the whole phase-1 cap the
    /// pool steps share (see `seal_under_cap`), so sort + ingest stay within
    /// `--sort-threads`. `None` leaves it uncapped.
    #[must_use]
    pub fn with_phase_cap(mut self, cap: Option<Arc<PhaseCap>>) -> Self {
        if let Some(sorter) = self.sorter.as_mut() {
            sorter.set_phase_cap(cap.clone());
        }
        self.cap = cap;
        self
    }

    /// Size each run from `reader` instead of the fixed `memory_limit`, which
    /// becomes the ceiling: the run's limit is read from the hand-off gate
    /// when the run starts (after each mid-stream seal, and at the top of a batch while
    /// the run is empty) and fixed until it seals. For a downstream sort of a
    /// chain whose upstream sort publishes to the gate. Call before the step
    /// runs.
    #[must_use]
    pub fn with_memory_gate_reader(mut self, reader: GateReader) -> Self {
        debug_assert!(!self.spill_final_run, "a sort is the gate's main or its reader, not both");
        if let Some(sorter) = self.sorter.as_mut() {
            sorter.set_gate_reader(Some(reader.clone()));
        }
        self.gate_reader = Some(reader);
        self
    }

    /// Make this the upstream (main) sort of a chain with a memory hand-off
    /// gate: when a run is already on disk, the final run is spilled too,
    /// unindexed (stride 0) when the policy's EOF rule would keep it
    /// resident, so the serial merge reads every run from disk and holds no
    /// sort buffer while the downstream sorts grow. A sort of one run keeps
    /// it in memory. Takes the handle the sort's merge publishes through
    /// (`SortMerge::with_memory_gate_main`), so a front cannot spill for a
    /// gate its merge does not publish to. Call before the step runs.
    #[must_use]
    pub fn with_memory_gate_main(mut self, _main: &GateMain) -> Self {
        debug_assert!(
            self.gate_reader.is_none(),
            "a sort is the gate's main or its reader, not both"
        );
        self.spill_final_run = true;
        self
    }

    /// Share the sort's queryname key state — its class table and counters —
    /// with this front, so the merge and the stats line see the same table. A
    /// no-op for the other orders. Call before the step runs.
    #[must_use]
    pub fn with_queryname_keys(mut self, keys: QnSortState) -> Self {
        if let Some(sorter) = self.sorter.as_mut() {
            sorter.set_queryname_keys(keys);
        }
        self
    }

    /// Collect the ends of the sort's half-mapped templates in `ends`, for its merge
    /// ([`SortMerge::with_half_mapped_ends`](crate::sort::SortMerge::with_half_mapped_ends)). A
    /// no-op for the other orders. Call before the step runs.
    #[must_use]
    pub fn with_half_mapped_ends(mut self, ends: Arc<HalfMappedEnds>) -> Self {
        if let Some(sorter) = self.sorter.as_mut() {
            sorter.set_half_mapped_ends(&ends);
        }
        self.half_mapped_ends = Some(ends);
        self
    }

    /// Index the spill runs at the stride the shared run-index policy
    /// decides (`RunIndexPolicy`, the same rule as
    /// `ReadBlocks`), and spill the final run when the merge will run in range
    /// mode over the spilled runs plus it (`Self::final_run_stride`). Without
    /// an eligibility nothing is indexed and the final run is always the
    /// residual.
    #[must_use]
    pub fn with_range_eligibility(mut self, elig: RangeEligibility) -> Self {
        self.policy = RunIndexPolicy::new(Some(elig));
        self
    }

    /// The final run's index stride when it spills (making `k` runs with a
    /// run of `run_bytes` record bytes over `run_records` records, the largest
    /// `run_max_record`), `None`
    /// when it stays the residual: the shared policy's EOF rule
    /// ([`RunIndexPolicy::final_stride`]) over the buffer's own tally of the
    /// spilled runs plus the final run. Every input is counted here as runs
    /// are sealed, so the decision is a function of the input alone. The
    /// planner confirms on the exact figures, failing closed to serial.
    fn final_run_stride(
        &self,
        k: u32,
        run_bytes: u64,
        run_records: u64,
        run_max_record: u64,
    ) -> Option<u32> {
        let estimate = self.spilled.estimate_with(run_bytes, run_records, run_max_record);
        self.policy.final_stride(k as usize, self.spilled.key_kind, estimate)
    }

    /// Override the affinity hint.
    #[must_use]
    pub fn with_affinity(mut self, affinity: Affinity) -> Self {
        self.affinity = affinity;
        self
    }

    /// Whether the output queue is [`QueueSpec::FixedByteBounded`]: outside
    /// the run's queue budget and never rebalanced. Default `false`
    /// (budgeted); `true` only on a side sort (a stage tee's sorted output).
    #[must_use]
    pub fn with_fixed_output_limit(mut self, fixed: bool) -> Self {
        self.fixed_output_limit = fixed;
        self
    }

    /// Re-raise the first ingest failure once the step has been poisoned.
    ///
    /// # Errors
    ///
    /// Returns an error naming the original failure if `failed` is set.
    fn check_not_failed(&self) -> io::Result<()> {
        match &self.failed {
            None => Ok(()),
            Some(message) => Err(io::Error::other(format!(
                "SortBuffer: refusing to continue after an earlier failure: {message}"
            ))),
        }
    }

    fn flush_held(&mut self, ctx: &mut StepCtx<'_, Self>) -> bool {
        // `true` once the slot is clear (was empty, or the held event flushed);
        // `false` while it's still held under backpressure. Uses the canonical
        // re-hold helper so the put-back-on-reject invariant lives in one place.
        !matches!(ctx.outputs.retry_held(&mut self.held), HeldRetry::StillHeld)
    }

    /// Push up to `MAX_EVENTS_PER_LOCK` staged events to the output, parking the
    /// first that can't be pushed in `held`. Caller guarantees `held` is empty.
    fn emit_pending(&mut self, ctx: &mut StepCtx<'_, Self>) -> StepOutcome {
        let mut emitted = 0usize;
        while emitted < MAX_EVENTS_PER_LOCK {
            let Some(event) = self.pending.pop_front() else { break };
            if let Err(unpushed) = ctx.outputs.push(event) {
                self.held.put(unpushed);
                return StepOutcome::Progress;
            }
            emitted += 1;
        }
        if emitted > 0 { StepOutcome::Progress } else { StepOutcome::NoProgress }
    }

    /// Pop one input batch (if any) and push its records into the sorter, staging
    /// a `Spill` chunk into `pending` whenever the buffer fills. Returns `true`
    /// if a batch was consumed.
    ///
    /// # Errors
    ///
    /// Returns the first `ChunkSorter::push` failure, after poisoning the step so
    /// no later `try_run` can finalize (see the `failed` field).
    ///
    /// # Panics
    ///
    /// Panics if called after finalize (`self.sorter` is `None`).
    fn ingest_one_batch(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<bool> {
        let Some(batch) = ctx.input.pop() else {
            return Ok(false);
        };
        // Borrow the sorter rather than taking it: an error path that left
        // `self.sorter` as `None` would be indistinguishable from "finalized".
        // `pending` / `next_seq` / `spilled` are passed alongside as disjoint
        // borrows.
        let sorter = self.sorter.as_mut().expect("ingest_one_batch after finalize");
        // A gated run reads its limit when it starts: a publish since the
        // last seal is seen by a run that has not taken a record yet.
        sorter.start_run_if_empty();
        let (batch_records, push_error) = ingest_batch_records(
            sorter,
            &batch,
            &mut self.pending,
            &mut self.next_seq,
            &mut self.spilled,
            &mut self.policy,
        );
        // Log ingest progress (every 1M records) so the read+ingest rate over
        // wall time is visible — a steady rate means the read path is the cost;
        // a bursty/stalling rate means downstream backpressure.
        self.ingest_progress.log_if_needed(batch_records);
        if let Some(error) = push_error {
            self.failed = Some(error.to_string());
            return Err(error);
        }
        Ok(true)
    }

    /// Take the residual chunk and enqueue it (if non-empty) followed by the
    /// terminal `AllAnnounced` — or, when the final run spills
    /// ([`Self::final_run_stride`], or at stride 0 for a gated upstream sort
    /// with a run on disk, [`Self::with_memory_gate_main`]), enqueue it as
    /// one more `Spill` (none if it is empty) and announce every run with no
    /// residual chunk. Consumes
    /// the sorter (`self.sorter` becomes `None`), freeing the buffer + rayon
    /// pool.
    ///
    /// # Panics
    ///
    /// Panics if called twice (`self.sorter` already `None`).
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::Interrupted`] if the run was cancelled while the
    /// residual seal waited for the phase cap; nothing is published and the step
    /// is poisoned.
    fn finalize(&mut self) -> io::Result<()> {
        let mut sorter = self.sorter.take().expect("finalize called twice");
        let total_records = sorter.total_records();
        let run_bytes = sorter.run_bytes();
        let run_records = total_records.saturating_sub(self.spilled.records);
        let k = self.next_seq + u32::from(run_bytes > 0);
        let run_max = sorter.run_max_record();
        // A gated main sort with a run on disk spills the final run whatever
        // the EOF rule says; unindexed, since the rule just found no fit.
        let stride = self
            .final_run_stride(k, run_bytes, run_records, run_max)
            .or_else(|| (self.spill_final_run && self.next_seq > 0).then_some(0));
        if let Some(index_stride) = stride {
            if run_bytes > 0 {
                let chunk = match sorter.take_sorted_chunk() {
                    Ok(chunk) => chunk,
                    Err(e) => {
                        // As below: cancelled while the seal waited.
                        self.failed = Some(e.to_string());
                        return Err(e);
                    }
                };
                self.pending.push_back(SortChunkEvent::Spill {
                    seq: self.next_seq,
                    chunk,
                    records_ingested_so_far: total_records,
                    index_stride,
                });
                self.next_seq += 1;
            }
            self.pending.push_back(SortChunkEvent::AllAnnounced {
                slot_count: self.next_seq,
                memory_chunk_count: 0,
                total_records,
                index_stride,
            });
            return Ok(());
        }
        // `had_spills` keeps an EMPTY template-coordinate residual alive: it is
        // the only carrier of the `--key-types` narrowed-lane variant, without
        // which `SortMerge` falls back to the full 40-byte key and misreads the
        // spills. See `take_residual_chunks` for the authoritative rule.
        let residual_chunks = match sorter.take_residual_chunks(self.next_seq > 0) {
            Ok(chunks) => chunks,
            Err(e) => {
                // Cancelled while the residual seal waited: nothing is
                // published, and the step is poisoned so it cannot finalize.
                self.failed = Some(e.to_string());
                return Err(e);
            }
        };
        let memory_chunk_count =
            u32::try_from(residual_chunks.len()).expect("residual chunk count fits u32");
        for chunk in residual_chunks {
            self.pending.push_back(SortChunkEvent::Residual {
                chunk,
                records_ingested_so_far: total_records,
            });
        }
        // The policy's last decision (made at the last seal, which no `Spill`
        // carries when the final run stays resident): `SpillWrite` follows it,
        // so a decision to stop indexing still drops the spilled runs' indexes.
        self.pending.push_back(SortChunkEvent::AllAnnounced {
            slot_count: self.next_seq,
            memory_chunk_count,
            total_records,
            index_stride: self.policy.stride(),
        });
        // `sorter` dropped here (releases the buffer + private rayon pool).
        Ok(())
    }
}

impl Step for SortBuffer {
    type Input = RecordBatch;
    type Outputs = Single<SortChunkEvent>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "SortBuffer",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![QueueSpec::byte_bounded(
                self.output_byte_limit,
                self.fixed_output_limit,
            )],
            branch_ordering: vec![BranchOrdering::None],
        }
    }

    fn affinity(&self) -> Affinity {
        self.affinity
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        // Fail closed. Today both runtimes stop dispatching a step that returned
        // `Err` (`record_error` marks the pipeline done), so this is unreachable
        // — but a scheduler that re-dispatched instead would otherwise fall
        // through to `finalize()` and publish a residual + `AllAnnounced` for a
        // sort that never ingested the rest of its input: a truncated result
        // that is structurally indistinguishable from a complete one.
        self.check_not_failed()?;

        if let Some((handle, config)) = &self.runtime_header {
            let Some(header) = handle.try_get() else {
                if ctx.input.is_drained() {
                    return Err(io::Error::other("sort input drained before its header resolved"));
                }
                return Ok(StepOutcome::NoProgress);
            };
            let mut sorter = ChunkSorter::new(*config, header?).map_err(io::Error::other)?;
            sorter.set_phase_cap(self.cap.clone());
            sorter.set_gate_reader(self.gate_reader.clone());
            if let Some(ends) = &self.half_mapped_ends {
                sorter.set_half_mapped_ends(ends);
            }
            self.sorter = Some(sorter);
            self.runtime_header = None;
        }

        if !self.flush_held(ctx) {
            return Ok(StepOutcome::Contention);
        }

        // Drain staged events before ingesting more — keeps peak memory bounded
        // to ~one spill chunk plus the live buffer.
        if !self.pending.is_empty() {
            return Ok(self.emit_pending(ctx));
        }

        if self.sorter.is_some() {
            if self.ingest_one_batch(ctx)? {
                // Emit anything the batch just staged.
                if !self.pending.is_empty() {
                    return Ok(self.emit_pending(ctx));
                }
                return Ok(StepOutcome::Progress);
            }
            // No batch available right now.
            if !ctx.input.is_drained() {
                return Ok(StepOutcome::NoProgress);
            }
            // Input fully drained — produce the residual + AllAnnounced.
            self.finalize()?;
            return Ok(self.emit_pending(ctx));
        }

        // Finalized and all events drained.
        Ok(StepOutcome::Finished)
    }

    fn step_cap(&self) -> Option<fgumi_pipeline_core::StepCapRef<'_>> {
        self.cap.as_deref().map(fgumi_pipeline_core::StepCapRef::Fixed)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sort::tests::record_with_mi;
    use crate::types::RecordBatchBuilder;
    use fgumi_sort::{
        InMemoryChunk, KeyTypesSpec, RawCoordinateKey, TemplateKey24, TemplateMemChunk,
    };
    use rstest::rstest;

    fn coordinate(payloads: Vec<Vec<u8>>) -> MemoryChunkErased {
        MemoryChunkErased::Coordinate(InMemoryChunk::from_owned_records(
            payloads.into_iter().map(|b| (RawCoordinateKey::default(), b)).collect(),
        ))
    }

    fn template(payloads: Vec<Vec<u8>>) -> MemoryChunkErased {
        MemoryChunkErased::TemplateCoordinate(TemplateMemChunk::K24(
            InMemoryChunk::from_owned_records(
                payloads.into_iter().map(|b| (TemplateKey24::default(), b)).collect(),
            ),
        ))
    }

    /// The empty template-coordinate residual must survive `had_spills`, because
    /// it is the only carrier of the narrowed-lane variant. Every other empty
    /// residual is dropped, and every non-empty residual is kept.
    #[rstest]
    #[case::empty_coordinate_no_spills(coordinate(vec![]), false, 0)]
    #[case::empty_coordinate_with_spills(coordinate(vec![]), true, 0)]
    #[case::empty_template_no_spills(template(vec![]), false, 0)]
    // The exception: kept purely to carry the key-width variant to the merge.
    #[case::empty_template_with_spills(template(vec![]), true, 1)]
    #[case::nonempty_coordinate_no_spills(coordinate(vec![vec![1u8; 8]]), false, 1)]
    #[case::nonempty_coordinate_with_spills(coordinate(vec![vec![1u8; 8]]), true, 1)]
    #[case::nonempty_template_no_spills(template(vec![vec![1u8; 8]]), false, 1)]
    #[case::nonempty_template_with_spills(template(vec![vec![1u8; 8]]), true, 1)]
    fn residual_chunk_emission_rule(
        #[case] chunk: MemoryChunkErased,
        #[case] had_spills: bool,
        #[case] expected_len: usize,
    ) {
        assert_eq!(residual_chunks_for(chunk, had_spills).len(), expected_len);
    }

    #[rstest]
    #[case::waiting(false, false, None)]
    #[case::drained_without_header(true, false, Some("sort input drained"))]
    #[case::poisoned_header(false, true, Some("aligner failed"))]
    fn runtime_template_header_readiness(
        #[case] drained: bool,
        #[case] poisoned: bool,
        #[case] error: Option<&str>,
    ) {
        let handle = fgumi_pipeline_core::header::HeaderHandle::new();
        let config = SortBufferConfig {
            sort_order: SortOrder::TemplateCoordinate,
            memory_limit: 1024,
            sort_threads: 1,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        let mut step = SortBuffer::new(config, &Header::default(), 1024)
            .unwrap()
            .with_runtime_header(handle.clone(), config);
        let probe = fgumi_pipeline_core::testing::StepProbe::new(&step);
        if drained {
            probe.close_input();
        }
        if poisoned {
            handle.poison(io::Error::other("aligner failed")).unwrap();
        }
        if let Some(message) = error {
            assert!(probe.try_run(&mut step).unwrap_err().to_string().contains(message));
        } else {
            assert_eq!(probe.try_run(&mut step).unwrap(), StepOutcome::NoProgress);
            handle.set(Header::default()).unwrap();
            probe.close_input();
            assert_eq!(probe.try_run(&mut step).unwrap(), StepOutcome::Progress);
        }
    }

    /// A coordinate run is charged each record's bytes plus its 24-byte ref:
    /// with fixed-size records it seals after `memory_limit / (len + 24)`
    /// records, ± 1.
    #[test]
    fn sort_buffer_charges_the_strategy_ref_width() {
        let body =
            fgumi_raw_bam::testutil::make_bam_bytes(0, 100, 0, b"rd_1", &[], 20, -1, -1, &[]);
        let memory_limit = 1000 * (body.len() + 24);
        let mut acc = ArenaAccum::new(crate::sort::CoordinateStrategy::new(1), memory_limit, 1);
        let mut pushed = 0usize;
        while !acc.push(&body).unwrap() {
            pushed += 1;
            assert!(pushed < 10_000, "the run never sealed");
        }
        let want = memory_limit / (body.len() + 24);
        assert!(
            (pushed + 1).abs_diff(want) <= 1,
            "sealed after {} records, want {want}",
            pushed + 1
        );
    }

    /// After a spill, the record-input front seals its final run as
    /// `sort_threads` pieces for an order that splits it; without one it keeps
    /// a single chunk (the merge's fast path), at one sort thread it never
    /// splits, and coordinate (whose whole-run radix is already parallel)
    /// never splits.
    #[rstest]
    #[case::queryname_spilled_t4(SortOrder::Queryname(QuerynameComparator::Natural), 4, true, 4)]
    #[case::queryname_unspilled_t4(SortOrder::Queryname(QuerynameComparator::Natural), 4, false, 1)]
    #[case::queryname_spilled_t1(SortOrder::Queryname(QuerynameComparator::Natural), 1, true, 1)]
    #[case::template_spilled_t4(SortOrder::TemplateCoordinate, 4, true, 4)]
    #[case::coordinate_spilled_t4(SortOrder::Coordinate, 4, true, 1)]
    #[case::coordinate_unspilled_t4(SortOrder::Coordinate, 4, false, 1)]
    fn residual_pieces_follow_the_spill_rule(
        #[case] sort_order: SortOrder,
        #[case] sort_threads: usize,
        #[case] had_spills: bool,
        #[case] pieces: usize,
    ) {
        let config = SortBufferConfig {
            sort_order,
            memory_limit: 1 << 30,
            sort_threads,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        let mut sorter = ChunkSorter::new(config, &Header::default()).unwrap();
        for i in 0..1000 {
            let body = fgumi_raw_bam::testutil::make_bam_bytes(
                0,
                1000 - i,
                0,
                format!("rd_{i}").as_bytes(),
                &[],
                20,
                -1,
                -1,
                &[],
            );
            sorter.push(&body).unwrap();
        }
        let chunks = sorter.take_residual_chunks(had_spills).unwrap();
        assert_eq!(chunks.len(), pieces);
        assert_eq!(chunks.iter().map(MemoryChunkErased::len).sum::<usize>(), 1000);
    }

    /// An empty template residual after a spill is still announced — one empty
    /// chunk carrying the narrowed-lane variant — even at several sort threads.
    #[test]
    fn empty_template_residual_still_carries_the_variant() {
        let config = SortBufferConfig {
            sort_order: SortOrder::TemplateCoordinate,
            memory_limit: 1 << 20,
            sort_threads: 4,
            cell_tag: None,
            key_types: KeyTypesSpec::None,
        };
        let mut sorter = ChunkSorter::new(config, &Header::default()).unwrap();
        sorter.push(&record_with_mi(10, b"rd_1", 1)).unwrap();
        let spilled = sorter.take_sorted_chunk().unwrap();
        assert_eq!(spilled.len(), 1);
        let residual = sorter.take_residual_chunks(true).unwrap();
        assert_eq!(residual.len(), 1);
        assert!(residual[0].is_empty());
        assert!(matches!(
            residual[0],
            MemoryChunkErased::TemplateCoordinate(TemplateMemChunk::K24(_))
        ));
    }

    // ── Ingest failure handling ─────────────────────────────────────────────

    fn batch_of(records: &[Vec<u8>]) -> RecordBatch {
        let total: usize = records.iter().map(Vec::len).sum();
        let mut builder = RecordBatchBuilder::with_capacity(0, total, records.len());
        for record in records {
            builder.push_record_bytes(record);
        }
        builder.build()
    }

    /// Template-coordinate sorter with every optional lane dropped
    /// (`--key-types none`), so the first record fixes the narrowed variant and
    /// any later record whose MI differs is rejected — the one reachable
    /// `ChunkSorter::push` failure.
    fn template_sorter_dropping_mi(memory_limit: usize) -> ChunkSorter {
        let config = SortBufferConfig {
            sort_order: SortOrder::TemplateCoordinate,
            memory_limit,
            sort_threads: 1,
            cell_tag: None,
            key_types: KeyTypesSpec::None,
        };
        ChunkSorter::new(config, &Header::default()).expect("build template chunk sorter")
    }

    /// A push failure must stop ingest at the offending record and leave the
    /// caller's sorter intact. `SortBuffer` distinguishes "ingesting" from
    /// "finalized" solely by `sorter.is_some()`, so a failure that consumed the
    /// sorter would let a later `try_run` report `Finished` — a truncated sort
    /// that looks complete.
    #[test]
    fn ingest_batch_records_stops_at_the_failure_and_keeps_the_sorter() {
        let mut sorter = template_sorter_dropping_mi(256 * 1024 * 1024);
        let mut pending = VecDeque::new();
        let mut next_seq = 0u32;
        let mut spilled = SpilledTotals::default();
        let records = vec![
            record_with_mi(10, b"r1", 1),
            record_with_mi(20, b"r2", 2), // differing MI — rejected
            record_with_mi(30, b"r3", 1),
        ];

        let (traversed, error) = ingest_batch_records(
            &mut sorter,
            &batch_of(&records),
            &mut pending,
            &mut next_seq,
            &mut spilled,
            &mut RunIndexPolicy::new(None),
        );

        let message =
            error.expect("a differing MI under --key-types none must be rejected").to_string();
        assert!(message.starts_with("SortBuffer: push failed"), "unexpected message: {message}");
        assert_eq!(traversed, 2, "ingest stops at the offending record, not after the batch");
        assert_eq!(sorter.total_records(), 1, "only the accepted record reached the arena");
        // Borrowed, never moved out: the sorter is still usable afterwards.
        assert_eq!(sorter.take_sorted_chunk().unwrap().len(), 1);
        assert!(pending.is_empty());
        assert_eq!(next_seq, 0);
    }

    /// The clean path: each time the arena reaches `memory_limit` the sealed
    /// chunk is staged and `next_seq` advances. A 1-byte limit seals per record.
    #[test]
    fn ingest_batch_records_stages_a_spill_chunk_each_time_the_arena_fills() {
        let mut sorter = template_sorter_dropping_mi(1);
        let mut pending = VecDeque::new();
        let mut next_seq = 0u32;
        let mut spilled = SpilledTotals::default();
        let records = vec![record_with_mi(10, b"r1", 1), record_with_mi(20, b"r2", 1)];

        let (traversed, error) = ingest_batch_records(
            &mut sorter,
            &batch_of(&records),
            &mut pending,
            &mut next_seq,
            &mut spilled,
            &mut RunIndexPolicy::new(None),
        );

        assert!(error.is_none(), "constant MI is not a dropped-lane violation");
        assert_eq!(traversed, 2);
        assert_eq!(pending.len(), 2, "one staged spill chunk per seal");
        assert_eq!(next_seq, 2);
        // Each seal tallies its run's record bytes and records and the
        // template K24 key kind (`--key-types none` drops every optional lane).
        let raw = (records[0].len() + records[1].len()) as u64;
        assert_eq!(
            spilled,
            SpilledTotals {
                raw_bytes: raw,
                records: 2,
                max_record: records[0].len().max(records[1].len()) as u64,
                key_kind: Some(SpillKeyKind::TemplateK24)
            }
        );
    }

    /// A poisoned step re-raises on every later `try_run` instead of falling
    /// through to `finalize()`, and names the original failure so the re-raise
    /// is not mistaken for a second, unrelated error.
    #[rstest]
    #[case::clean(None, None)]
    #[case::poisoned(
        Some("SortBuffer: push failed: dropped lane MI"),
        Some(
            "refusing to continue after an earlier failure: SortBuffer: push failed: dropped lane MI"
        )
    )]
    fn check_not_failed_re_raises_the_original_failure(
        #[case] failed: Option<&str>,
        #[case] expected_message: Option<&str>,
    ) {
        let config = SortBufferConfig {
            sort_order: SortOrder::Coordinate,
            memory_limit: 1 << 20,
            sort_threads: 1,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        let mut step =
            SortBuffer::new(config, &Header::default(), 1 << 20).expect("build SortBuffer");
        step.failed = failed.map(str::to_string);

        match expected_message {
            None => step.check_not_failed().expect("a step that never failed continues"),
            Some(expected) => {
                let err = step.check_not_failed().expect_err("a poisoned step must re-raise");
                assert!(err.to_string().contains(expected), "unexpected error: {err}");
            }
        }
    }

    /// `with_fixed_output_limit` moves the output queue out of the queue
    /// budget; the default keeps today's budgeted queue, and nothing else in
    /// the profile moves.
    #[rstest]
    #[case::budgeted(false, QueueSpec::ByteBounded { limit_bytes: 4096 })]
    #[case::fixed(true, QueueSpec::FixedByteBounded { limit_bytes: 4096 })]
    fn with_fixed_output_limit_sets_the_output_queues(
        #[case] fixed: bool,
        #[case] expected: QueueSpec,
    ) {
        let config = SortBufferConfig {
            sort_order: SortOrder::Coordinate,
            memory_limit: 1 << 20,
            sort_threads: 1,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        let build = || SortBuffer::new(config, &Header::default(), 4096).expect("SortBuffer");
        let step = build().with_fixed_output_limit(fixed);
        let (profile, default) = (step.profile(), build().profile());
        assert_eq!(profile.output_queues, vec![expected]);
        assert_eq!(
            (profile.name, profile.kind, profile.sticky, profile.branch_ordering),
            (default.name, default.kind, default.sticky, default.branch_ordering)
        );
    }

    // ── Final run disposition ───────────────────────────────────────────────

    /// Seven coordinate records, and a buffer that seals every three: two
    /// spilled runs and a one-record final run.
    fn three_record_runs() -> (SortBuffer, Vec<Vec<u8>>) {
        three_record_runs_in(SortOrder::Coordinate, 24)
    }

    /// [`three_record_runs`] in `sort_order`, whose refs are `ref_width`
    /// bytes (template order under `--key-types auto` charges the widest).
    fn three_record_runs_in(sort_order: SortOrder, ref_width: usize) -> (SortBuffer, Vec<Vec<u8>>) {
        let records: Vec<Vec<u8>> = (0..7)
            .map(|i| {
                fgumi_raw_bam::testutil::make_bam_bytes(
                    0,
                    100 - i,
                    0,
                    // Long names: three records fill the run budget.
                    format!("rd_{i}_{}", "x".repeat(200)).as_bytes(),
                    &[],
                    20,
                    -1,
                    -1,
                    &[],
                )
            })
            .collect();
        let config = SortBufferConfig {
            sort_order,
            memory_limit: 3 * (records[0].len() + ref_width),
            sort_threads: 4,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        (SortBuffer::new(config, &Header::default(), 1 << 30).expect("SortBuffer"), records)
    }

    /// An eligibility that fits any tiny test sort.
    fn eligible() -> crate::sort::RangeEligibility {
        crate::sort::RangeEligibility::for_test(8, 1 << 30, 64 << 20)
    }

    /// Run `step` over one batch of `records` to completion; every event.
    fn drive(step: &mut SortBuffer, records: &[Vec<u8>]) -> Vec<SortChunkEvent> {
        use fgumi_pipeline_core::step::InputHandle as _;
        use fgumi_pipeline_core::testing::StepProbe;
        let mut probe = StepProbe::new(&*step);
        let out = probe.take_output::<SortChunkEvent>(0);
        probe.push_input(batch_of(records));
        probe.close_input();
        let mut events = Vec::new();
        for _ in 0..100 {
            let outcome = probe.try_run(step).expect("try_run");
            events.extend(std::iter::from_fn(|| out.pop()));
            if outcome == StepOutcome::Finished {
                return events;
            }
        }
        panic!("SortBuffer never finished");
    }

    /// `(kind, seq or chunk count, records)` per event, for assertions.
    fn shape(events: &[SortChunkEvent]) -> Vec<(&'static str, u32, u64)> {
        events
            .iter()
            .map(|e| match e {
                SortChunkEvent::Spill { seq, chunk, .. } => ("spill", *seq, chunk.len() as u64),
                SortChunkEvent::Residual { chunk, .. } => ("residual", 0, chunk.len() as u64),
                SortChunkEvent::AllAnnounced {
                    slot_count,
                    memory_chunk_count,
                    total_records,
                    ..
                } => {
                    assert_eq!(*memory_chunk_count, 0, "no residual chunk");
                    ("announced", *slot_count, *total_records)
                }
            })
            .collect()
    }

    /// Eligible for range mode after a spill: the final run is spilled as
    /// one more `Spill`, then `AllAnnounced` names it with no residual chunk.
    /// Template order (whose residual final run would be split into pieces)
    /// spills it whole too; its budget is sized for the widest ref, so its
    /// first run holds four records. Columns: order, ref width the budget is
    /// sized for, expected events.
    #[rstest::rstest]
    #[case::coordinate(
        SortOrder::Coordinate,
        24,
        vec![("spill", 0, 3), ("spill", 1, 3), ("spill", 2, 1), ("announced", 3, 7)]
    )]
    #[case::template_coordinate(
        SortOrder::TemplateCoordinate,
        56,
        vec![("spill", 0, 4), ("spill", 1, 3), ("announced", 2, 7)]
    )]
    fn sort_buffer_spills_the_final_run_when_eligible(
        #[case] order: SortOrder,
        #[case] ref_width: usize,
        #[case] expected: Vec<(&'static str, u32, u64)>,
    ) {
        let (step, records) = three_record_runs_in(order, ref_width);
        let mut step = step.with_range_eligibility(eligible());
        let events = drive(&mut step, &records);
        assert_eq!(shape(&events), expected);
    }

    /// Ineligible (here: a forced serial merge), the final run stays the
    /// in-memory residual.
    #[test]
    fn sort_buffer_keeps_the_residual_when_ineligible() {
        let (step, records) = three_record_runs();
        let elig = crate::sort::RangeEligibility { force_serial: true, ..eligible() };
        let mut step = step.with_range_eligibility(elig);
        let events = drive(&mut step, &records);
        assert_eq!(events.len(), 4);
        assert!(matches!(events[0], SortChunkEvent::Spill { seq: 0, .. }));
        assert!(matches!(events[1], SortChunkEvent::Spill { seq: 1, .. }));
        assert!(matches!(&events[2], SortChunkEvent::Residual { chunk, .. } if chunk.len() == 1));
        assert!(matches!(
            events[3],
            SortChunkEvent::AllAnnounced {
                slot_count: 2,
                memory_chunk_count: 1,
                total_records: 7,
                index_stride: 0
            }
        ));
    }

    /// A final run left empty by a seal on the last record adds no run: the
    /// eligible sort announces its spills with no chunk at all.
    #[test]
    fn sort_buffer_announces_no_empty_final_run_when_eligible() {
        let (step, mut records) = three_record_runs();
        records.truncate(6);
        let mut step = step.with_range_eligibility(eligible());
        let events = drive(&mut step, &records);
        assert_eq!(shape(&events), vec![("spill", 0, 3), ("spill", 1, 3), ("announced", 2, 6)]);
    }

    /// The decision is a function of the input alone: the buffer's own tally
    /// of the spilled runs (record bytes and key width) and the final run,
    /// the same at every sort thread count. Each case seals runs of three
    /// records over seven records, with a merge memory chosen around the
    /// estimate. Columns: sort order, merge memory, whether the final run
    /// spills.
    #[rstest]
    #[case::fits(SortOrder::Coordinate, 1 << 30, true)]
    // 3 runs at 8 workers need 3 MiB of cursors alone at window 8.
    #[case::does_not_fit(SortOrder::Coordinate, 2 << 20, false)]
    // Queryname runs carry no index (no key width): never spilled.
    #[case::unindexed_order(SortOrder::Queryname(QuerynameComparator::Natural), 1 << 30, false)]
    fn sort_buffer_final_run_decision_is_deterministic(
        #[case] sort_order: SortOrder,
        #[case] merge_memory: u64,
        #[case] spills: bool,
    ) {
        let decide = |sort_threads: usize| {
            let (_, records) = three_record_runs();
            let ref_width = if matches!(sort_order, SortOrder::Coordinate) { 24 } else { 40 };
            let config = SortBufferConfig {
                sort_order,
                memory_limit: 3 * (records[0].len() + ref_width),
                sort_threads,
                cell_tag: None,
                key_types: KeyTypesSpec::Auto,
            };
            let elig = crate::sort::RangeEligibility {
                merge_memory,
                serial_r: merge_memory.min(1 << 20),
                ..eligible()
            };
            let mut step = SortBuffer::new(config, &Header::default(), 1 << 30)
                .expect("SortBuffer")
                .with_range_eligibility(elig);
            let events = drive(&mut step, &records);
            assert_eq!(step.spilled.raw_bytes, 6 * records[0].len() as u64);
            match events.last() {
                Some(SortChunkEvent::AllAnnounced { slot_count, memory_chunk_count, .. }) => {
                    (*slot_count, *memory_chunk_count)
                }
                _ => panic!("the last event is the announcement"),
            }
        };
        let first = decide(1);
        assert_eq!(first, if spills { (3, 0) } else { (2, 1) });
        for threads in [2, 4, 8] {
            assert_eq!(decide(threads), first, "same input at {threads} threads");
        }
    }

    /// Coordinate records of one size, `n` of them, in descending position.
    fn same_size_records(n: usize) -> Vec<Vec<u8>> {
        (0..n)
            .map(|i| {
                let pos = i32::try_from(1_000_000 - i).unwrap();
                fgumi_raw_bam::testutil::make_bam_bytes(0, pos, 0, b"rd", &[], 20, -1, -1, &[])
            })
            .collect()
    }

    /// The `Spill` events' `(records, index_stride)`.
    fn spills(events: &[SortChunkEvent]) -> Vec<(usize, u32)> {
        events
            .iter()
            .filter_map(|e| match e {
                SortChunkEvent::Spill { chunk, index_stride, .. } => {
                    Some((chunk.len(), *index_stride))
                }
                _ => None,
            })
            .collect()
    }

    /// `SortBuffer` seals every run at its budget whatever the run-index
    /// policy decides: the indexes live in the runs' footers, not in the
    /// buffer. 65-byte records charge 89 bytes each (their 24-byte ref)
    /// against a 356,000-byte budget, so every run holds 4,000 records, at
    /// stride 1 when the sort can merge by range and 0 without a policy.
    /// Columns: eligibility, expected `(records, stride)` of the first runs.
    #[rstest]
    #[case::indexed(Some(eligible()), vec![(4_000, 1), (4_000, 1)])]
    #[case::without_a_policy(None, vec![(4_000, 0), (4_000, 0)])]
    fn sort_buffer_seals_at_the_budget_whatever_the_policy(
        #[case] elig: Option<crate::sort::RangeEligibility>,
        #[case] expected: Vec<(usize, u32)>,
    ) {
        let records = same_size_records(20_000);
        assert_eq!(records[0].len(), 65);
        let config = SortBufferConfig {
            sort_order: SortOrder::Coordinate,
            memory_limit: 356_000,
            sort_threads: 1,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        let step = SortBuffer::new(config, &Header::default(), 1 << 30).expect("SortBuffer");
        let mut step = match elig {
            Some(elig) => step.with_range_eligibility(elig),
            None => step,
        };
        let events = drive(&mut step, &records);
        assert_eq!(spills(&events)[..2], expected[..]);
    }

    /// Every `Spill` carries the policy's stride and `AllAnnounced` carries
    /// its last decision, which no `Spill` carries when the final run stays
    /// resident: a fit that first fails at the final run (three runs at 8
    /// workers need about 31.5 MiB at the bound, two about 29 MiB, of a 30
    /// MiB budget) announces stride 0, so the writer drops the spilled runs'
    /// indexes. Seven records seal runs of three; six leave an empty final
    /// run after the last seal turned indexing off. Columns: records,
    /// eligibility, expected `(records, stride)` per spill, expected
    /// announced `(slots, residual chunks, stride)`.
    #[rstest]
    #[case::fits(7, eligible(), vec![(3, 1), (3, 1), (1, 1)], (3, 0, 1))]
    #[case::fit_fails_at_the_final_run(7, budget(30 << 20), vec![(3, 1), (3, 1)], (2, 1, 0))]
    #[case::fit_fails_at_the_last_seal(6, budget(30 << 20), vec![(3, 1), (3, 1)], (2, 0, 0))]
    #[case::forced_serial(7, crate::sort::RangeEligibility { force_serial: true, ..eligible() }, vec![(3, 0), (3, 0)], (2, 1, 0))]
    fn sort_buffer_announces_the_last_stride(
        #[case] n: usize,
        #[case] elig: crate::sort::RangeEligibility,
        #[case] expected_spills: Vec<(usize, u32)>,
        #[case] expected_announced: (u32, u32, u32),
    ) {
        let (step, mut records) = three_record_runs();
        records.truncate(n);
        let mut step = step.with_range_eligibility(elig);
        let events = drive(&mut step, &records);
        assert_eq!(spills(&events), expected_spills);
        let Some(SortChunkEvent::AllAnnounced {
            slot_count, memory_chunk_count, index_stride, ..
        }) = events.last()
        else {
            panic!("the last event is the announcement");
        };
        assert_eq!((*slot_count, *memory_chunk_count, *index_stride), expected_announced);
    }

    /// [`eligible`] with a merge memory of `bytes` and a 1 MiB `R` floor.
    fn budget(bytes: u64) -> crate::sort::RangeEligibility {
        crate::sort::RangeEligibility { merge_memory: bytes, serial_r: 1 << 20, ..eligible() }
    }

    // ── The hand-off gate ───────────────────────────────────────────────────

    /// One step of a [`drive_script`].
    #[derive(Clone, Copy, Debug)]
    enum Act {
        /// Push the next `k` records as one batch, then run the step until
        /// the batch is ingested and every staged event is emitted.
        Push(usize),
        /// Main's merge publishes a hold of this many bytes.
        Publish(u64),
        /// Main's merge releases.
        Release,
    }

    /// Drive `step` through `script` with one [`StepProbe`], acting on `gate`
    /// between dispatches, then close the input and run it to the end; every
    /// event, in order.
    ///
    /// [`StepProbe`]: fgumi_pipeline_core::testing::StepProbe
    fn drive_script(
        step: &mut SortBuffer,
        gate: &crate::sort::MemoryGate,
        records: &[Vec<u8>],
        script: &[Act],
    ) -> Vec<SortChunkEvent> {
        use fgumi_pipeline_core::step::InputHandle as _;
        use fgumi_pipeline_core::testing::StepProbe;
        let mut probe = StepProbe::new(&*step);
        let out = probe.take_output::<SortChunkEvent>(0);
        let mut events = Vec::new();
        let mut next = 0usize;
        for act in script {
            match *act {
                Act::Push(k) => {
                    probe.push_input(batch_of(&records[next..next + k]));
                    next += k;
                    for _ in 0..1000 {
                        let outcome = probe.try_run(step).expect("try_run");
                        events.extend(std::iter::from_fn(|| out.pop()));
                        if probe.input_is_empty() && outcome == StepOutcome::NoProgress {
                            break;
                        }
                    }
                }
                Act::Publish(bytes) => {
                    gate.publish(bytes);
                }
                Act::Release => {
                    gate.publish(0);
                }
            }
        }
        assert_eq!(next, records.len(), "the script pushes every record");
        probe.close_input();
        for _ in 0..1000 {
            let outcome = probe.try_run(step).expect("try_run");
            events.extend(std::iter::from_fn(|| out.pop()));
            if outcome == StepOutcome::Finished {
                return events;
            }
        }
        panic!("SortBuffer never finished");
    }

    /// The record count of each `Residual` event.
    fn residuals(events: &[SortChunkEvent]) -> Vec<usize> {
        events
            .iter()
            .filter_map(|e| match e {
                SortChunkEvent::Residual { chunk, .. } => Some(chunk.len()),
                _ => None,
            })
            .collect()
    }

    /// A gated `SortBuffer` sizes each run from the gate when the run starts:
    /// after each mid-stream seal, and at the top of a batch while the run is empty. A
    /// publish mid-run waits for the next run. 65-byte coordinate records
    /// charge 89 bytes each (their 24-byte ref); the gate's budget is
    /// `89 × 1_200 = 106_800` and `E = 89 × 100 = 8_900`, so main holding
    /// everything gives 100-record runs, a publish of 17,800 leaves
    /// `106_800 − 17_800 = 89_000` (1,000 records), and a release the whole
    /// budget (1,200 records; 600 for each of two downstream sorts). Columns:
    /// downstream sorts, the sort's own `memory_limit` (in records), the
    /// script, the records of each spill, the residual's records.
    #[rstest]
    #[case::never_published(1, 1_200, vec![Act::Push(250)], vec![100, 100], 50)]
    #[case::released_before_the_first_batch(
        1, 1_200, vec![Act::Release, Act::Push(2_500)], vec![1_200, 1_200], 100
    )]
    #[case::published_before_the_first_batch(
        1, 1_200, vec![Act::Publish(17_800), Act::Push(2_100)], vec![1_000, 1_000], 100
    )]
    #[case::publish_mid_run_waits_for_the_next_run(
        1, 1_200, vec![Act::Push(50), Act::Publish(17_800), Act::Push(1_100)], vec![100, 1_000], 50
    )]
    #[case::publish_at_a_run_boundary_is_seen_by_the_next_batch(
        1, 1_200, vec![Act::Push(100), Act::Publish(17_800), Act::Push(1_050)], vec![100, 1_000], 50
    )]
    #[case::release_mid_run(
        1,
        1_200,
        vec![Act::Publish(17_800), Act::Push(500), Act::Release, Act::Push(1_800)],
        vec![1_000, 1_200],
        100
    )]
    #[case::one_batch_seals_several_runs(1, 1_200, vec![Act::Push(350)], vec![100, 100, 100], 50)]
    #[case::two_downstream_sorts_early(2, 1_200, vec![Act::Push(250)], vec![100, 100], 50)]
    // 106_800 / 2 = 53_400: 600 records.
    #[case::two_downstream_sorts_released(
        2, 1_200, vec![Act::Release, Act::Push(1_300)], vec![600, 600], 100
    )]
    #[case::the_sorts_own_limit_is_the_ceiling(
        1, 300, vec![Act::Release, Act::Push(700)], vec![300, 300], 100
    )]
    fn gated_sort_buffer_reads_the_gate_at_each_run_start(
        #[case] downstream: u32,
        #[case] limit_records: usize,
        #[case] script: Vec<Act>,
        #[case] expected_spills: Vec<usize>,
        #[case] expected_residual: usize,
    ) {
        const CHARGE: usize = 89;
        let total: usize = script.iter().map(|a| if let Act::Push(k) = a { *k } else { 0 }).sum();
        let records = same_size_records(total);
        assert_eq!(records[0].len() + 24, CHARGE);
        let gate = crate::sort::MemoryGate::new((CHARGE * 1_200) as u64);
        let reader = crate::sort::GateReader::new(
            &gate,
            std::num::NonZeroU32::new(downstream).unwrap(),
            (CHARGE * 100) as u64,
            "test",
        );
        let config = SortBufferConfig {
            sort_order: SortOrder::Coordinate,
            memory_limit: CHARGE * limit_records,
            sort_threads: 1,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        let mut step = SortBuffer::new(config, &Header::default(), 1 << 30)
            .expect("SortBuffer")
            .with_memory_gate_reader(reader.clone());
        let events = drive_script(&mut step, &gate, &records, &script);
        let spilled: Vec<usize> = spills(&events).iter().map(|&(n, _)| n).collect();
        assert_eq!(spilled, expected_spills);
        assert_eq!(residuals(&events), vec![expected_residual]);
        let reads = reader.reads_for_test();
        assert!(!reads.is_empty());
        assert!(reads.windows(2).all(|w| w[0].1 <= w[1].1), "limits fell: {reads:?}");
    }

    /// A gated `SortBuffer` reads the gate only when a run starts: at the top
    /// of a batch while the run is empty, and after a mid-stream seal, never
    /// at `finalize`, whose seal starts no run. Records and limits as in
    /// [`gated_sort_buffer_reads_the_gate_at_each_run_start`] (100-record
    /// runs while main holds everything). Columns: the script, the expected
    /// reads.
    #[rstest]
    // The first batch's top, then the seals at 100 and 200; the final 50
    // records' seal reads nothing.
    #[case::one_batch_and_a_residual(vec![Act::Push(250)], 3)]
    // The first batch's top (the second batch's run is not empty), then the
    // seal at 100; the empty final run reads nothing.
    #[case::two_batches_filling_one_run(vec![Act::Push(50), Act::Push(50)], 2)]
    fn finalize_reads_nothing(#[case] script: Vec<Act>, #[case] expected_reads: usize) {
        const CHARGE: u64 = 89;
        let total: usize = script.iter().map(|a| if let Act::Push(k) = a { *k } else { 0 }).sum();
        let records = same_size_records(total);
        let gate = crate::sort::MemoryGate::new(CHARGE * 1_200);
        let reader = crate::sort::GateReader::new(
            &gate,
            std::num::NonZeroU32::new(1).unwrap(),
            CHARGE * 100,
            "test",
        );
        let config = SortBufferConfig {
            sort_order: SortOrder::Coordinate,
            memory_limit: usize::try_from(CHARGE * 1_200).unwrap(),
            sort_threads: 1,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        let mut step = SortBuffer::new(config, &Header::default(), 1 << 30)
            .expect("SortBuffer")
            .with_memory_gate_reader(reader.clone());
        drive_script(&mut step, &gate, &records, &script);
        assert_eq!(reader.reads_for_test(), vec![(CHARGE * 1_200, CHARGE * 100); expected_reads]);
    }

    /// The run-index policy's decisions replayed over a gated sort's sealed
    /// runs, as `ingest_batch_records` and `finalize` make them: each sealed
    /// run's stride, the final run's stride when it spills (`None`:
    /// resident), and the policy's last stride (the one a resident final
    /// run's `AllAnnounced` carries). `sealed` are `(record bytes, records, largest record)` of the
    /// sealed runs, then of the final run.
    fn replay_policy(
        elig: crate::sort::RangeEligibility,
        kind: SpillKeyKind,
        sealed: &[(u64, u64, u64)],
        last: (u64, u64, u64),
    ) -> (Vec<u32>, Option<u32>, u32) {
        let mut policy = RunIndexPolicy::new(Some(elig));
        let mut spilled = SpilledTotals::default();
        let mut strides = Vec::new();
        for (seq, &(bytes, records, max)) in sealed.iter().enumerate() {
            strides.push(policy.stride());
            spilled.raw_bytes += bytes;
            spilled.records += records;
            spilled.max_record = spilled.max_record.max(max);
            spilled.key_kind = Some(kind);
            let estimate = spilled.estimate_with(0, 0, 0);
            let next = SpillEstimate::framed_bytes(Some(kind), bytes + 4 * records, records);
            policy.at_run(seq + 2, Some(kind), SpillEstimate { unbounded: next, ..estimate });
        }
        let (bytes, records, max) = last;
        let k = sealed.len() + usize::from(bytes > 0);
        let fin = policy.final_stride(k, Some(kind), spilled.estimate_with(bytes, records, max));
        (strides, fin, policy.stride())
    }

    /// The gate changes a run's size and nothing else the run-index policy
    /// sees: a run that jumps from 100 records (main holding everything) to
    /// 1,200 (main released) costs the policy at most the one estimate it
    /// made at the last small run's size. Every `Spill`'s stride, the final
    /// run's disposition and the announced stride equal a replay of the
    /// policy over the runs' real sizes. Runs: 100, 100, 100 (the third
    /// spans the release), 1,200, 1,200, and a final 50 (89 bytes charged
    /// per 65-byte record, as in
    /// [`gated_sort_buffer_reads_the_gate_at_each_run_start`]). Columns:
    /// eligibility, the final run spills.
    #[rstest]
    #[case::roomy(eligible(), true)]
    // At 8 workers the fit is bound by the run count (cursors), not by these
    // runs' bytes: replaying the policy over these runs at a 1 MiB `R`
    // floor, `k = 6` fits from 52 MiB of merge memory, `k = 5` from 43 MiB
    // and `k = 4` from 35 MiB. At 48 MiB the five sealed runs are indexed
    // and the final run (the sixth) does not fit, so it stays resident.
    #[case::tight(budget(48 << 20), false)]
    fn a_jump_in_run_size_costs_the_index_policy_one_estimate(
        #[case] elig: crate::sort::RangeEligibility,
        #[case] final_spills: bool,
    ) {
        const CHARGE: usize = 89;
        let records = same_size_records(2_750);
        let len = records[0].len() as u64;
        let gate = crate::sort::MemoryGate::new((CHARGE * 1_200) as u64);
        let reader = crate::sort::GateReader::new(
            &gate,
            std::num::NonZeroU32::new(1).unwrap(),
            (CHARGE * 100) as u64,
            "test",
        );
        let config = SortBufferConfig {
            sort_order: SortOrder::Coordinate,
            memory_limit: CHARGE * 1_200,
            sort_threads: 1,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        let mut step = SortBuffer::new(config, &Header::default(), 1 << 30)
            .expect("SortBuffer")
            .with_range_eligibility(elig)
            .with_memory_gate_reader(reader);
        let events = drive_script(
            &mut step,
            &gate,
            &records,
            &[Act::Push(250), Act::Release, Act::Push(2_500)],
        );
        let sealed: Vec<(u64, u64, u64)> =
            [100u64, 100, 100, 1_200, 1_200].iter().map(|&n| (n * len, n, len)).collect();
        let (strides, final_stride, last_stride) =
            replay_policy(elig, SpillKeyKind::Coordinate, &sealed, (50 * len, 50, len));
        let mut expected: Vec<(usize, u32)> = sealed
            .iter()
            .zip(&strides)
            .map(|(&(_, n, _), &s)| (usize::try_from(n).unwrap(), s))
            .collect();
        if let Some(stride) = final_stride {
            expected.push((50, stride));
        }
        assert_eq!(spills(&events), expected);
        assert_eq!(final_stride.is_some(), final_spills);
        let Some(SortChunkEvent::AllAnnounced { memory_chunk_count, index_stride, .. }) =
            events.last()
        else {
            panic!("the last event is the announcement");
        };
        assert_eq!(*memory_chunk_count, u32::from(!final_spills));
        assert_eq!(*index_stride, final_stride.unwrap_or(last_stride));
        if final_spills {
            assert!(expected.iter().all(|&(_, stride)| stride == 1), "{expected:?}");
            assert_eq!(*memory_chunk_count, 0);
        }
    }

    /// A sorter rebuilt for a runtime header (template-coordinate from an
    /// aligner) keeps the gate reader: its first run seals at the early
    /// limit, exactly where an ungated buffer whose `memory_limit` is that
    /// limit seals, not at the sort's own `memory_limit`.
    #[test]
    fn a_runtime_header_sorter_keeps_the_reader() {
        let records: Vec<Vec<u8>> =
            (0..200).map(|i| record_with_mi(1_000 - i, format!("rd_{i}").as_bytes(), 1)).collect();
        let early = 20 * (records[0].len() + 56);
        let config = |memory_limit: usize| SortBufferConfig {
            sort_order: SortOrder::TemplateCoordinate,
            memory_limit,
            sort_threads: 1,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        let first_spill = |events: &[SortChunkEvent]| {
            spills(events).first().map(|&(n, _)| n).expect("a run spilled")
        };
        let mut ungated = SortBuffer::new(config(early), &Header::default(), 1 << 30).unwrap();
        let want = first_spill(&drive(&mut ungated, &records));
        assert!(want < records.len());

        let gate = crate::sort::MemoryGate::new(1 << 20);
        let reader = crate::sort::GateReader::new(
            &gate,
            std::num::NonZeroU32::new(1).unwrap(),
            early as u64,
            "test",
        );
        let handle = fgumi_pipeline_core::header::HeaderHandle::new();
        let mut step = SortBuffer::new(config(1 << 20), &Header::default(), 1 << 30)
            .unwrap()
            .with_runtime_header(handle.clone(), config(1 << 20))
            .with_memory_gate_reader(reader.clone());
        handle.set(Header::default()).unwrap();
        assert_eq!(first_spill(&drive(&mut step, &records)), want);
        assert_eq!(reader.reads_for_test().first(), Some(&(1 << 20, early as u64)));
    }

    /// `n` coordinate-shaped records with long names, as
    /// [`three_record_runs_in`] makes seven of them.
    fn long_name_records(n: usize) -> Vec<Vec<u8>> {
        (0..n)
            .map(|i| {
                fgumi_raw_bam::testutil::make_bam_bytes(
                    0,
                    100 - i32::try_from(i).unwrap(),
                    0,
                    format!("rd_{i}_{}", "x".repeat(200)).as_bytes(),
                    &[],
                    20,
                    -1,
                    -1,
                    &[],
                )
            })
            .collect()
    }

    /// A gated main sort's buffer spills its final run, unindexed, whenever a
    /// run is already on disk and the policy's EOF rule would keep it
    /// resident, so the serial merge reads every run from disk; a run that
    /// fits the range rule keeps its stride, a single-run sort stays in
    /// memory, and an empty final run adds no chunk. Seven or eight records,
    /// runs of three (four for template order, whose budget is sized for the
    /// widest ref). Columns: records, order, ref width the budget is sized
    /// for, eligibility, expected `(records, stride)` per spill, expected
    /// announced `(slots, residual chunks, stride)`.
    #[rstest]
    #[case::forced_serial(
        7, SortOrder::Coordinate, 24,
        crate::sort::RangeEligibility { force_serial: true, ..eligible() },
        vec![(3, 0), (3, 0), (1, 0)], (3, 0, 0)
    )]
    #[case::no_policy(7, SortOrder::Coordinate, 24, None, vec![(3, 0), (3, 0), (1, 0)], (3, 0, 0))]
    #[case::fit_fails_at_the_final_run(
        7, SortOrder::Coordinate, 24, budget(30 << 20), vec![(3, 1), (3, 1), (1, 0)], (3, 0, 0)
    )]
    #[case::fit_fails_at_the_last_seal(
        6, SortOrder::Coordinate, 24, budget(30 << 20), vec![(3, 1), (3, 1)], (2, 0, 0)
    )]
    #[case::range_fits_is_unchanged(
        7, SortOrder::Coordinate, 24, eligible(), vec![(3, 1), (3, 1), (1, 1)], (3, 0, 1)
    )]
    #[case::a_single_run_stays_resident(
        2, SortOrder::Coordinate, 24,
        crate::sort::RangeEligibility { force_serial: true, ..eligible() },
        vec![], (0, 1, 0)
    )]
    #[case::template_order_spills_it_whole(
        7, SortOrder::TemplateCoordinate, 56,
        crate::sort::RangeEligibility { force_serial: true, ..eligible() },
        vec![(4, 0), (3, 0)], (2, 0, 0)
    )]
    #[case::empty_final_run_announces_no_chunk(
        8, SortOrder::TemplateCoordinate, 56,
        crate::sort::RangeEligibility { force_serial: true, ..eligible() },
        vec![(4, 0), (4, 0)], (2, 0, 0)
    )]
    fn a_gated_main_buffer_spills_its_last_run_when_one_is_on_disk(
        #[case] n: usize,
        #[case] order: SortOrder,
        #[case] ref_width: usize,
        #[case] elig: impl Into<Option<crate::sort::RangeEligibility>>,
        #[case] expected_spills: Vec<(usize, u32)>,
        #[case] expected_announced: (u32, u32, u32),
    ) {
        let records = long_name_records(n);
        let config = SortBufferConfig {
            sort_order: order,
            memory_limit: 3 * (records[0].len() + ref_width),
            sort_threads: 4,
            cell_tag: None,
            key_types: KeyTypesSpec::Auto,
        };
        let gate = crate::sort::MemoryGate::new(1 << 30);
        let main = crate::sort::GateMain::new(&gate, 1 << 30);
        let step = SortBuffer::new(config, &Header::default(), 1 << 30)
            .expect("SortBuffer")
            .with_memory_gate_main(&main);
        let mut step = match elig.into() {
            Some(elig) => step.with_range_eligibility(elig),
            None => step,
        };
        let events = drive(&mut step, &records);
        assert_eq!(spills(&events), expected_spills);
        let Some(SortChunkEvent::AllAnnounced {
            slot_count, memory_chunk_count, index_stride, ..
        }) = events.last()
        else {
            panic!("the last event is the announcement");
        };
        assert_eq!((*slot_count, *memory_chunk_count, *index_stride), expected_announced);
        assert!(gate.published_for_test().is_empty(), "the front never publishes");
    }
}

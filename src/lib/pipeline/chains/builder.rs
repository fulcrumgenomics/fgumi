//! Stage-by-stage chain builder.
//!
//! The principled endpoint sketched in
//! `docs/design/refactor/2026-05-20-unified-chain-builder-design.md`
//! and implemented in Phase 3: `build_for` constructs a `ChainBuilder`,
//! calls `add_source`, walks `spec.stages` calling `add_stage` per
//! variant, calls `add_sink`, then `build()`s the final `BuiltPipeline`.
//!
//! Each `add_<stage>` method:
//!   1. Reads `self.spec.stage_opts.<stage>` (already validated present).
//!   2. Pushes the stage's canonical step sequence onto `self.pipeline`
//!      via [`PipelineBuilder::append_source`] /
//!      [`PipelineBuilder::append_step`].
//!   3. Pushes any `FinalizeHook` impl(s) onto `self.finalize` (always run) or
//!      `self.finalize_on_success`.
//!
//! ## Type-erasure compatibility note
//!
//! `PipelineBuilder::append_source` / `append_step` bypass the typed
//! `Chain<'b, O>` API. Type correctness is NOT checked at `build()` time —
//! `PipelineBuilder::build()` only validates that every output is wired
//! (there is no `Step<Input=A>` consuming an output of `Step<Output=B>`
//! check at compile time or at `build()` time). A type mismatch panics in
//! `TypedStep::resolve_input` at the first dispatch with "input handle
//! downcast failed — chain topology invariant" once `Pipeline::run` begins.
//! The panic is loud and immediate but it is a runtime check, not a
//! compile-time or build-time one.
//!
//! `ChainBuilder`'s callers are constrained: each `add_<stage>` method
//! pushes a known-typed step sequence onto the chain, and the sequencing
//! is verified by the unit tests that drive the builder end-to-end.
//! `ChainBuilder` is `pub` deliberately as the chains layer's declarative
//! entry surface; [`super::build::build_for`] is the live dispatch that
//! drives it stage-by-stage.

use std::sync::Arc;
use std::sync::atomic::AtomicU64;

use anyhow::{Result, anyhow, bail, ensure};
use noodles::sam::Header;

use crate::pipeline::chains::{
    BuiltPipeline, ChainSpec, FinalizeHook, PipelineStatsFinalizeHook, SinkSpec, SourceSpec, Stage,
    StageTimingFinalizeHook, build_pipeline_config_for_chain,
};
use crate::pipeline::core::builder::PipelineBuilder;
// Only the `consensus`-gated `FuseState` implements `HeapSize` in this module.
#[cfg(feature = "consensus")]
use crate::pipeline::core::item::HeapSize;
use crate::pipeline::core::topology::{BranchIdx, StepIdx};
use crate::pipeline::refill::RefillHint;
use crate::pipeline::steps::half_mapped_join::JoinCommand;
use crate::pipeline::steps::source::spliced_alignment::input_lane::{
    self, InputLane, InputLaneSteps,
};
use crate::pipeline::steps::tuning::BamPipelineTuning;

/// The order of the sort after `Realign` (`runall --realign`'s trailing sort),
/// whatever order the bag's sort options carry for the raw-read sort.
pub(crate) const SORT_ORDER_AFTER_REALIGN: crate::commands::sort::SortOrderArg =
    crate::commands::sort::SortOrderArg::Coordinate;

/// Where a BAM-record preamble reads from (see `ChainBuilder::append_record_front`).
enum RecordFront {
    /// A BGZF BAM byte stream, header included.
    Bgzf(Box<dyn std::io::Read + Send>),
    /// A CRAM reader positioned after its header (feature `cram`), and the
    /// input's name for error messages.
    #[cfg(feature = "cram")]
    Cram(fgumi_htslib::CramReader, String),
}

/// An opened input's preamble front: framed BAM records (BAM or CRAM, see
/// [`RecordFront`]), or SAM text for the text-parse preamble.
enum InputFront {
    Records(RecordFront, Header),
    Sam(noodles::sam::io::Reader<Box<dyn std::io::BufRead + Send>>, Header),
}

impl InputFront {
    fn of(input: crate::pipeline::steps::source::InputSource) -> Result<Self> {
        use crate::pipeline::steps::source::InputSource;
        Ok(match input {
            InputSource::Bam { reader, header } => {
                InputFront::Records(RecordFront::Bgzf(reader), header)
            }
            #[cfg(feature = "cram")]
            InputSource::Cram { reader, header, label } => {
                InputFront::Records(RecordFront::Cram(reader, label), header)
            }
            InputSource::Sam { reader, header } => InputFront::Sam(reader, header),
            InputSource::SplicedBam { .. } => {
                bail!(
                    "multiple alignment inputs are supported only by a chain that starts by sorting"
                )
            }
        })
    }
}

/// Nominal decompressed size of one BGZF block, used to turn the
/// `blocks_per_batch` tuning knob into the byte target of a queryname-cut batch
/// (see `ChainBuilder::queryname_min_emit_bytes`).
pub(crate) const DECOMPRESSED_BLOCK_BYTES: usize = 64 * 1024;

// ─────────────────────────────────────────────────────────────────────────────
// PendingSource — opened input held between new() and add_source().
// ─────────────────────────────────────────────────────────────────────────────

/// Holds the opened input(s) between [`ChainBuilder::new`] (which opens them)
/// and [`ChainBuilder::add_source`] (which consumes them to push the source
/// preamble onto the pipeline). The variant matches the [`SourceSpec`] the
/// spec carries; each variant carries enough state to construct the source
/// step sequence.
///
/// `add_source` matches on `PendingSource` and routes each variant to the
/// correct preamble: `Single` → BAM/SAM decode, `Paired` → zipper's dual-input
/// merge, `Fastq` → the FASTQ read preamble.
///
/// All variants that carry large structs box them to prevent
/// `clippy::large_enum_variant` from flagging this enum.
pub(crate) enum PendingSource {
    /// `SourceSpec::Bam` or `SourceSpec::Sam` — a single open
    /// [`InputSource`](crate::pipeline::steps::source::InputSource).
    /// Boxed to keep enum size comparable to the smaller variants.
    Single(Box<crate::pipeline::steps::source::InputSource>),

    /// `SourceSpec::RecordStream` — a generator's channel, read by
    /// `RecordStreamSource`.
    RecordStream(crossbeam_channel::Receiver<fgumi_pipeline_io::source::RecordStreamItem>),

    /// `SourceSpec::PairedBams` — zipper's two-input form: mapped BAM +
    /// unmapped BAM + reference path, consumed by `add_source` to build both
    /// source preambles for the zipper merge.
    Paired {
        mapped: Box<crate::pipeline::steps::source::InputSource>,
        unmapped: Box<crate::pipeline::steps::source::InputSource>,
        reference: std::path::PathBuf,
    },

    /// `SourceSpec::Fastqs` / `SourceSpec::InterleavedFastq` — extract's input
    /// form. `open_source` opens the decompressed readers and detects the quality
    /// encoding (so both live here, not in the path-only `SourceSpec`);
    /// `add_source` consumes the readers to build the FASTQ read preamble
    /// (per-stream reader → unified K-stream join
    /// `ZipRawFastqK`/`WrapRawFastq1 → ParseAndZipFastqN`). Read structures are
    /// read from `self.spec.source` by `add_extract`, not carried here.
    Fastq {
        /// Opened, decompressed FASTQ readers — one per stream (two for an
        /// interleaved source, already de-interleaved).
        readers: Vec<Box<dyn std::io::BufRead + Send>>,
        /// Quality encoding detected from the input heads; applied by
        /// `add_extract` (overrides the placeholder in `ExtractOptions`).
        encoding: crate::commands::extract::QualityEncoding,
        /// `true` for an interleaved source (its two halves are de-interleaved
        /// from one physical stream, whose de-interleaver caps how far the two
        /// may diverge before erroring). Historically this selected a
        /// drift-bounded round-robin read topology that bounded that divergence
        /// to `batch_records` per cycle. The interleaved case is now served by
        /// the same unified per-stream-reader path as every K; divergence is
        /// bounded instead by each reader's own `ByteBounded` output-queue
        /// backpressure (`per_step_byte_limit`), which stays well under the
        /// de-interleaver's `MAX_PENDING_RECORDS` cap at the default limit. So
        /// this flag no longer selects a distinct topology; retained as
        /// provenance for the interleaved source.
        force_round_robin: bool,
        /// `Some(paths)` when **every** input stream is a reopenable,
        /// non-stdin, BGZF-compressed file (and the source is not interleaved):
        /// the per-stream raw file paths for the parallel block-decode front
        /// (`ReadFastqBlocks → FastqDecompress → FindFastqBoundaries` → unified
        /// K-stream join), which
        /// re-opens each file raw and fans decode across the pool. `None`
        /// (plain gzip, uncompressed, stdin, interleaved, or any detect
        /// failure) keeps the fused single-per-stream `ReadFastqInputs` path,
        /// which handles every format — plain gzip cannot be block-parallel
        /// decoded (one continuous DEFLATE stream). Paths line up 1:1 with
        /// `readers` by stream index.
        bgzf_paths: Option<Vec<std::path::PathBuf>>,
        /// CRC32 policy for the BGZF split (`bgzf_paths`), resolved in
        /// `open_fastq_source` from the same extract options the fused readers
        /// use, so the two FASTQ decode fronts cannot disagree.
        split_verify_crc: bool,
        /// Whether the BGZF split wraps each re-opened file in an async
        /// prefetch reader — the extract options' `async_reader`, which the
        /// fused readers also honor.
        split_async_reader: bool,
    },
}

// ─────────────────────────────────────────────────────────────────────────────
// StagePosition — terminal vs intermediate position in the chain.
// ─────────────────────────────────────────────────────────────────────────────

/// Whether a stage is the last step before the output sink (`Terminal`) or is
/// followed by at least one more stage (`Intermediate`).
///
/// Each `add_<stage>` method receives a `StagePosition` argument. For
/// `Terminal`, the stage appends its serialise-to-bytes step so the chain tail
/// is [`DecompressedBlock`] ready for `BgzfCompress → WriteBgzfFile`. For
/// `Intermediate`, the stage leaves its native typed output on the chain tail
/// (e.g., `BatchedProcessedDedupGroups` for dedup) so the next stage can
/// consume it directly without a round-trip through bytes.
///
/// [`build_for`][`crate::pipeline::chains::build_for`] computes the
/// position for each stage from the spec's stage list:
///
/// ```text
/// let last_idx = spec.stages.len() - 1;
/// for (i, stage) in spec.stages.iter().enumerate() {
///     let position = if i == last_idx { StagePosition::Terminal }
///                    else             { StagePosition::Intermediate };
///     chain.add_stage(*stage, position)?;
/// }
/// ```
///
/// Single-stage chains always pass `Terminal`. Multi-stage chains (Phase 3b
/// runall fused paths) pass `Intermediate` for every stage except the last.
///
/// [`DecompressedBlock`]: crate::pipeline::steps::types::DecompressedBlock
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StagePosition {
    /// This stage is the last before the output sink. Append any
    /// serialise-to-bytes step needed to feed `BgzfCompress`.
    Terminal,
    /// This stage is followed by at least one more stage. Leave the native
    /// typed output on the chain tail for the next stage to consume.
    Intermediate,
}

// ─────────────────────────────────────────────────────────────────────────────
// ChainTailKind — tracks what type the current chain tail produces.
// ─────────────────────────────────────────────────────────────────────────────

/// Tracks the logical output type of the chain tail at each point in
/// construction. Used by multi-stage `add_<stage>` methods to decide how to
/// wire their preamble steps: the source preamble, or the previous stage's
/// output, may produce different types depending on the chain layout.
///
/// ## Why this is needed
///
/// `ChainBuilder` erases types after each `append_step` call (there is no
/// compile-time check that a downstream step's `Input` matches the upstream
/// step's `Output`). For most stages the source preamble always ends at
/// [`DecodedRecordBatch`] and the stages are type-compatible. However, two
/// multi-stage fused patterns need a different preamble:
///
/// 1. **Sort intermediate** — Sort consumes `RecordBatch`. When Sort is the
///    first stage, `add_source` emits `RecordBatch` via `ParseBamRecords`.
///    When Sort follows Align/Zipper/Correct (which emit `BamTemplateBatch`),
///    `add_sort` prepends `TemplatesToRecordBatch`. After Sort's three-step
///    chain, the tail is `DecodedRecordBatch` again.
///
/// 2. **Group→Consensus** — Consensus stages normally receive `DecodedRecordBatch`
///    and prepend `GroupByMi`. When Group runs as an intermediate stage,
///    the tail is `BatchedProcessedPositionGroups` after `MiAssign`. The
///    consensus stages must then prepend `TemplatesToMiGroups` instead of
///    `GroupByMi` to bridge the two types.
///
/// [`DecodedRecordBatch`]: crate::pipeline::steps::types::DecodedRecordBatch
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ChainTailKind {
    /// The chain tail produces [`DecodedRecordBatch`]. This is the default
    /// after the source preamble (`DecodeRecords`) and after Sort (via
    /// `DecodeFromRecords`).
    ///
    /// [`DecodedRecordBatch`]: crate::pipeline::steps::types::DecodedRecordBatch
    DecodedRecordBatch {
        /// Whether every emitted batch is closed under queryname: no queryname
        /// run straddles a batch boundary. Set by the source preamble when the
        /// first stage groups by queryname (the [`BatchCut::Queryname`] cut in
        /// `FindBamBoundaries` / `ReadSamChunks`), by an intermediate
        /// consensus stage (closed by construction: one block per batch, molecule
        /// names never split), and by an intermediate filter whose input was
        /// closed or which filtered whole templates. When `true`, the queryname grouper is the parallel
        /// `AssembleTemplates` map; when `false`, the serial `GroupByQueryname`.
        ///
        /// [`BatchCut::Queryname`]: crate::pipeline::steps::boundaries::state::BatchCut::Queryname
        closed_under_queryname: bool,
    },

    /// The chain tail produces a borrowed [`RecordBatch`] (a flat backing buffer
    /// with record byte ranges, no per-record `DecodedRecord`/`GroupKey`). Set by
    /// `add_source`'s BAM arm when the first stage is a per-record transform that
    /// reads no key (see
    /// [`ChainBuilder::first_stage_uses_raw_record_fast_path`]); the source
    /// preamble ends in `ParseBamRecords` rather than `DecodeRecords`. Consumed
    /// by the fast-path per-record transform steps (`Retag`, `CopyUmi`, and
    /// single-record `Filter`).
    ///
    /// [`RecordBatch`]: crate::pipeline::steps::types::RecordBatch
    RecordBatch,

    /// The chain tail produces serialized BGZF-ready bytes
    /// ([`DecompressedBlock`]) after a Terminal serialize step
    /// (`SerializeBamRecords` / `SerializeGroups`, or the record-aligned block
    /// emitted by a terminal consensus stage). No stage downstream of a
    /// Terminal stage reads `chain_tail_kind`, so this is a terminal-only
    /// marker; it exists so the kind is never a lie. `add_sink` wires
    /// `BgzfCompress → WriteBgzfFile` for it.
    ///
    /// [`DecompressedBlock`]: crate::pipeline::steps::types::DecompressedBlock
    SerializedBytes,

    /// The chain's output writer is already wired: a terminal sort wires its
    /// own (`wire_sort_sink`), so `add_sink` adds no step and only creates
    /// its file.
    Written,

    /// The chain tail produces [`BamTemplateBatch`]. Set by `add_align`
    /// (Intermediate) and `add_correct` (Intermediate).
    ///
    /// [`BamTemplateBatch`]: crate::pipeline::steps::types::BamTemplateBatch
    BamTemplateBatch,

    /// The chain tail produces `BgzfBlock` (raw compressed BGZF blocks, NOT yet
    /// decompressed), with an arena-backed front waiting for the parallel-inflate
    /// sort ingest steps. Set by `add_source` when the first stage is a sort over
    /// a BAM source (all four orders): `ReadBgzfBlocks` is emitted but
    /// `BgzfDecompress` is NOT — the arena front (`ReadBlocks` → `InflateToArena`
    /// → the order's split front) handles decompression, boundary-find, key
    /// extraction and sort inline.
    ///
    /// `add_sort` consumes this tail for every BAM sort order.
    BgzfBlockArena,

    /// The chain tail produces [`BatchedProcessedPositionGroups`]. Set by
    /// `add_group` (Intermediate) — after `GroupByPosition → ProcessOrdered
    /// → MiAssign` but before `SerializeBamRecords`.
    ///
    /// [`BatchedProcessedPositionGroups`]: crate::pipeline::steps::group::position::BatchedProcessedPositionGroups
    BatchedProcessedPositionGroups,

    /// The chain tail produces
    /// [`FastqTemplateBatch`]. Set by `add_source` on the `Fastqs` arm,
    /// after the unified K-stream FASTQ join
    /// (`ZipRawFastqK`/`WrapRawFastq1 → ParseAndZipFastqN`). The only consumer
    /// is `add_extract`, which converts it to `BamTemplateBatch`.
    ///
    /// [`FastqTemplateBatch`]: crate::pipeline::steps::source::fastq_zip::FastqTemplateBatch
    FastqTemplateBatch,
}

// ─────────────────────────────────────────────────────────────────────────────
// ChainBuilder
// ─────────────────────────────────────────────────────────────────────────────

/// Per-worker scratch state for the `templates_to_mi_step` bridge: a reusable
/// byte buffer, an MI-key string buffer, and an `rw` value buffer, reset per
/// template / record.
#[cfg(feature = "consensus")]
pub(crate) struct FuseState {
    scratch: Vec<u8>,
    mi_buf: String,
    rw_buf: Vec<u8>,
}

#[cfg(feature = "consensus")]
impl HeapSize for FuseState {}

/// Build the `TemplatesToMiGroups` bridge step that fuses an intermediate
/// `add_group` (which emits `BatchedProcessedPositionGroups`) into a consensus
/// stage (which consumes `BatchedMiGroups`). For each template it splices the
/// assigned molecular identifier into the `MI` tag and runs the records into
/// per-MI groups in a single pass. This is the in-builder successor of the
/// former `runall.rs` `templates_to_mi_step` (folded into the chain builder).
///
/// Grouping on the MI alone (without a cell-barcode partition) is exactly
/// equivalent to the non-fused `GroupByMi::with_cell_tag(Some(CB))` path
/// (S5b1-003): MI values are globally unique across cell barcodes. The cell
/// barcode is part of the upstream `GroupByPosition` key (so reads from
/// different cells land in different position groups), and `assign_mi_offsets`
/// shifts every group's local MI ids by a single global monotonic counter, so
/// every distinct molecule receives a unique integer MI regardless of cell.
/// Two templates with the same MI but different CB therefore cannot exist, so
/// the bridge needs no cell-tag partition.
///
/// `duplex_strip_strand` controls whether the `/A` `/B` strand suffix is
/// stripped from the MI key so both strands of a duplex molecule group
/// together (`true` for duplex; `false` for simplex and codec).
///
/// `record_filter` is an optional per-record predicate applied to each emitted
/// `r1()`/`r2()` raw record; records for which it returns `false` are dropped.
/// All three consensus stages pass
/// [`consensus_pregroup_keep_raw`](crate::commands::common::consensus_pregroup_keep_raw)`(raw, allow_unmapped)`
/// here so the fused group→consensus path applies the **same** canonical
/// pre-group filter the non-fused `GroupByMi::with_record_filter` path and the
/// standalone consensus commands apply — dropping secondary/supplementary
/// always, and (unless `--allow-unmapped`) dropping unmapped primary records
/// even when their mate is mapped (fgbio#1168). Keeping the two orchestrations
/// on the one shared predicate is what stops them drifting.
#[cfg(feature = "consensus")]
fn templates_to_mi_step(
    limit_bytes: u64,
    duplex_strip_strand: bool,
    allow_unmapped: bool,
) -> impl crate::pipeline::core::step::Step<
    Input = crate::pipeline::steps::group::position::BatchedProcessedPositionGroups,
    Outputs = crate::pipeline::core::outputs::OrderedBytesSingle<
        crate::pipeline::steps::group::mi::BatchedMiGroups,
    >,
> {
    use crate::commands::common::consensus_pregroup_keep_raw;
    use crate::mi_group::MiGroup;
    use crate::pipeline::steps::group::mi::BatchedMiGroups;
    use crate::pipeline::steps::group::position::BatchedProcessedPositionGroups;
    use crate::pipeline::steps::process::process_with_worker_state;
    use crate::sam::SamTag;
    use fgumi_raw_bam::RawRecord;
    use std::io;

    // The assign tag is always `MI` (== [b'M', b'I']), matching `add_group`.
    let assign_tag_bytes: [u8; 2] = *SamTag::MI;

    process_with_worker_state::<BatchedProcessedPositionGroups, BatchedMiGroups, _, FuseState, _>(
        "TemplatesToMiGroups",
        limit_bytes,
        || FuseState {
            scratch: Vec::with_capacity(512),
            mi_buf: String::with_capacity(16),
            rw_buf: Vec::new(),
        },
        move |state: &mut FuseState,
              item: BatchedProcessedPositionGroups|
              -> io::Result<BatchedMiGroups> {
            let BatchedProcessedPositionGroups { batch_serial, groups } = item;
            let mut mi_groups: Vec<MiGroup> = Vec::new();
            for processed in &groups {
                let mut current_mi: Option<String> = None;
                let mut current_records: Vec<RawRecord> = Vec::new();
                for template in &processed.templates {
                    if !template.mi.is_assigned() {
                        continue;
                    }
                    // Write the full strand-suffixed MI into `mi_buf` for the
                    // per-record `MI` tag exactly once. On the strip path the
                    // grouping key is the strand-stripped base id (so both
                    // strands group together); on the non-strip path the full
                    // MI is also the grouping key (reuse `mi_buf`).
                    template.mi.write_with_offset(0, &mut state.mi_buf);
                    let mi_key = if duplex_strip_strand {
                        template.mi.id().unwrap().to_string()
                    } else {
                        state.mi_buf.clone()
                    };
                    match &current_mi {
                        Some(curr) if curr != &mi_key => {
                            if !current_records.is_empty() {
                                mi_groups.push(MiGroup::new(
                                    std::mem::take(&mut current_mi).unwrap(),
                                    std::mem::take(&mut current_records),
                                ));
                            }
                            current_mi = Some(mi_key);
                        }
                        None => {
                            current_mi = Some(mi_key);
                        }
                        Some(_) => {}
                    }
                    for raw in [template.r1(), template.r2()].into_iter().flatten() {
                        // Apply the same per-record filter the non-fused
                        // `GroupByMi::with_record_filter` would, so the fused
                        // bridge drops the same records (NEW-002).
                        if !consensus_pregroup_keep_raw(raw, allow_unmapped) {
                            continue;
                        }
                        state.scratch.clear();
                        state.scratch.extend_from_slice(raw);
                        fgumi_raw_bam::update_string_tag(
                            &mut state.scratch,
                            assign_tag_bytes,
                            state.mi_buf.as_bytes(),
                        );
                        // `--realign-window`: stamp the segment's raw-read window
                        // (`rw`) through the same `stamp_rw` the terminal
                        // `SerializeGroups` uses, so the consensus caller copies it
                        // onto the consensus read on the fused path too.
                        if let Some(windows) = &processed.windows {
                            windows.stamp_rw(
                                template.mi,
                                raw,
                                &mut state.scratch,
                                &mut state.rw_buf,
                            );
                        }
                        // Move the tagged bytes into the record instead of
                        // cloning them (no per-record copy of the payload). This
                        // hands the buffer off, so a fresh scratch Vec is
                        // allocated for the next record — pre-sized to the same
                        // capacity so filling it does not repeatedly grow/realloc
                        // mid-record.
                        let cap = state.scratch.capacity();
                        let record = std::mem::replace(&mut state.scratch, Vec::with_capacity(cap));
                        current_records.push(RawRecord::from(record));
                    }
                }
                if !current_records.is_empty()
                    && let Some(mi) = current_mi.take()
                {
                    mi_groups.push(MiGroup::new(mi, current_records));
                }
            }
            Ok(BatchedMiGroups::new(batch_serial, mi_groups))
        },
    )
}

/// Build the shared T1 (fused) inline-consensus-metrics captures: an interval
/// list parsed from `intervals_path` (empty when unset), a per-thread
/// accumulator seeded via `new_accumulator`, and the output prefix. Constructed
/// by `add_group` when a downstream consensus stage in the same chain requested
/// `--metrics`, so both the T1 tap closure and that stage's `FinalizeHook`
/// share one accumulator `Arc` (Task 11, Part D).
#[cfg(feature = "consensus")]
fn build_consensus_metrics_captures(
    metrics_prefix: &std::path::Path,
    intervals_path: Option<&std::path::PathBuf>,
    num_threads: usize,
    new_accumulator: impl Fn() -> crate::inline_metrics_collector::ConsensusMetricsSlot
    + Send
    + Sync
    + 'static,
) -> Result<crate::inline_metrics_collector::ConsensusMetricsCaptures> {
    let intervals = match intervals_path {
        Some(path) => crate::commands::shared_metrics::parse_intervals(path)?,
        None => Vec::new(),
    };
    Ok(crate::inline_metrics_collector::ConsensusMetricsCaptures {
        accumulator: crate::per_thread_accumulator::PerThreadAccumulator::new_with(
            num_threads,
            new_accumulator,
        ),
        intervals,
        output_prefix: metrics_prefix.to_path_buf(),
        reorder: Arc::new(crate::inline_metrics_collector::BoundaryReorder::new()),
    })
}

/// How a side writer (a rejects file, or a stage tee's copy) is wired by
/// [`ChainBuilder::wire_side_writer`].
struct SideWriter<'a> {
    path: &'a std::path::Path,
    /// Eager for every rejects file; a stage tee's copy takes the aligner's
    /// runtime header (with the transform pending at its boundary) when an
    /// aligner runs upstream.
    header: fgumi_pipeline_io::sink::write_bgzf::SinkHeader,
    /// BGZF level of this file (CRAM ignores it).
    compression_level: u32,
    /// The flag that set `compression_level`, named by the warning a `.cram`
    /// file gives for a non-default level.
    #[cfg_attr(not(feature = "cram"), allow(dead_code))]
    level_flag: &'static str,
    /// Names the file in the creation error: `creating {description} {path}: {e}`.
    description: String,
    /// A stage tee's writer: fixed-limit queues and a non-sticky sink.
    /// `false` for rejects (today's behaviour).
    stage_tee: bool,
}

/// `transform` applied after `prev` (when there is one), as one runtime
/// header transform. Stores nothing: [`ChainBuilder::apply_output_header_transform`]
/// keeps the result as the chain's pending transform, and a side sort
/// ([`ChainBuilder::wire_side_sort`]) uses it for its own output only.
fn compose_header_transform<F>(
    prev: Option<fgumi_pipeline_io::sink::write_bgzf::ResolvedHeaderTransform>,
    transform: F,
) -> fgumi_pipeline_io::sink::write_bgzf::ResolvedHeaderTransform
where
    F: Fn(noodles::sam::Header) -> std::io::Result<noodles::sam::Header> + Send + Sync + 'static,
{
    Arc::new(move |header| match &prev {
        Some(prev) => transform(prev(header)?),
        None => transform(header),
    })
}

/// `--max-temp-files` as one sort resolves it: `auto` against the host's
/// `RLIMIT_NOFILE` (one snapshot, [`chain_soft_nofile`]) less the `reserved`
/// handles its inputs hold, matching the standalone
/// `Sort::resolved_max_temp_files`.
fn resolved_max_temp_files(limit: crate::commands::common::MaxTempFiles, reserved: u64) -> usize {
    match limit {
        crate::commands::common::MaxTempFiles::Auto => {
            let available = chain_soft_nofile().map(|soft| soft.saturating_sub(reserved));
            fgumi_sort::temp_file_limit_from_nofile(available)
        }
        crate::commands::common::MaxTempFiles::Fixed(n) => n,
    }
}

/// The process's soft `RLIMIT_NOFILE` (`fgumi_sort::soft_nofile`), or in a
/// unit test the value `step_settings::with_soft_nofile` injects.
fn chain_soft_nofile() -> Option<u64> {
    #[cfg(test)]
    if let Some(soft) = step_settings::soft_nofile_override() {
        return Some(soft);
    }
    fgumi_sort::soft_nofile()
}

/// Descriptors a chain with overlapping sorts keeps back from
/// its sorts' temp files: the chain's input, main output and its index, the
/// side output and its index, rejects files, metrics and stats files, the
/// aligner's pipes and the spill writers' and readers' transient files, with
/// room to spare. `FD_RESERVE` (32) is the lone sort's figure. The widest
/// chain's count is checked by the integration test
/// `the_widest_chain_fits_the_descriptor_reserve`, which samples a run's
/// descriptors from outside the process.
pub(crate) const CHAIN_FD_RESERVE: u64 = 64;

/// The info line of the temp-file limits the sorts of a chain share: each
/// sort's limit, the soft open-file limit they were shared from, and the
/// reserve; with a soft limit under 1024, a hint to raise it.
fn shared_temp_file_line(
    roles: SortRoles,
    main: Option<usize>,
    each: usize,
    soft: Option<u64>,
    reserve: u64,
) -> String {
    let mut sorts = Vec::new();
    if let Some(main) = main {
        sorts.push(format!("sort {main}"));
    }
    if roles.side {
        sorts.push(format!("group-output-sort {each}"));
    }
    if roles.trailing {
        sorts.push(format!("realign-sort {each}"));
    }
    let soft_text = soft.map_or_else(|| "unknown".to_string(), |soft| soft.to_string());
    let mut line = format!(
        "Max temp files: {} (shared from the open-file limit {soft_text}, {reserve} \
         reserved)",
        sorts.join(", ")
    );
    if soft.is_some_and(|soft| soft < 1024) {
        line.push_str("; raise \"ulimit -n\" to consolidate less");
    }
    line
}

/// The warning for `--sort::max-temp-files auto` limits whose peak (see
/// [`fgumi_sort::SharedTempFileLimits::peak`]) exceeds what the open-file
/// limit `soft` leaves after `reserve`, as when a small budget
/// raises every share to the floor; `None` when it fits or `soft` is unknown.
fn auto_temp_file_overrun(
    limits: fgumi_sort::SharedTempFileLimits,
    downstream: usize,
    soft: Option<u64>,
    reserve: u64,
) -> Option<String> {
    let soft = soft?;
    let budget = soft.saturating_sub(reserve);
    let peak = limits.peak(downstream);
    (peak as u64 > budget).then(|| {
        format!(
            "The chain's sorts can hold {peak} temp files open at once, more than the {budget} \
             the open-file limit leaves ({soft}, {reserve} reserved); raise the open \
             file limit with `ulimit -n` if the run fails with \"Too many open files\"."
        )
    })
}

/// The creation-error description of a stage's rejects file.
fn rejects_description(label: &str) -> String {
    format!("{label} rejects BAM")
}

/// In-progress chain builder. Constructed by
/// [`crate::pipeline::chains::build_for`] (or by a per-command
/// builder during Phase 3a).
///
/// Owns the resolved output header, an accumulating `PipelineBuilder`, and a
/// growing `Vec<Box<dyn FinalizeHook>>` populated by `add_<stage>`
/// methods. Per-stage methods are private — callers drive the chain
/// via the public `add_source` / `add_stage(Stage, StagePosition)` /
/// `add_sink` / `build()` flow.
///
/// ## Type erasure
///
/// The framework's `Chain<'b, O>` provides compile-time step-compatibility
/// enforcement but cannot span method boundaries on `&mut self`. Instead,
/// `ChainBuilder` tracks the chain tail as `(StepIdx, BranchIdx)` and uses
/// `PipelineBuilder::append_source` / `append_step`, which bypass the
/// typed-chain API. See the module-level type-erasure note for the runtime
/// behaviour when a type mismatch is introduced.
pub struct ChainBuilder<'a> {
    spec: &'a ChainSpec,
    tuning: BamPipelineTuning,

    /// Output header (with `@PG` record injected). Populated by `new()`,
    /// consumed by the main output's writer ([`Self::main_output_dest`], from
    /// `add_sink` or a terminal sort's sink) and by `add_source()` (SAM parse
    /// step uses it).
    header: Header,

    /// The raw source header exactly as read from the input, **before** this
    /// chain's `@PG` record is injected. Populated by `new()`. Used where a
    /// stage must advertise the *unmodified* input header rather than the
    /// chain's output header — specifically the consensus commands' `--rejects`
    /// sink, whose records are raw-input records in input order (the PR #332
    /// contract) and so must carry the input's `@PG`/`@RG`/`@HD` verbatim,
    /// un-augmented.
    raw_source_header: Header,

    /// In-progress chain state. `None` before the first step (before
    /// `add_source` runs); `Some((producer, branch))` after. Updated
    /// by every `add_source` / `add_<stage>` / `add_sink` call.
    current_tail: Option<(StepIdx, BranchIdx)>,

    /// Accumulating pipeline. Steps are registered via
    /// `append_source` / `append_step` in `add_*` methods.
    pipeline: PipelineBuilder,

    /// Post-pipeline cleanup hooks. Populated by `add_<stage>` methods.
    /// Always drained, even when the run fails (see [`BuiltPipeline::run`]),
    /// so these may log partial counts but must not write a file.
    finalize: Vec<Box<dyn FinalizeHook>>,

    /// Post-pipeline hooks that run **only on a fully successful run**.
    /// Populated by `add_<stage>` methods. Metrics files and lines saying that
    /// a stage completed or wrote something go here: a failed run leaves a
    /// partial BAM, so either would be wrong. The `.bai` sidecar for
    /// `SinkSpec::BamWithIndex` is NOT one of these — it is written inline by
    /// the `WriteBgzfFile` sink itself (see `add_sink`), not by a finalize hook.
    finalize_on_success: Vec<Box<dyn FinalizeHook>>,

    /// Shared progress counter threaded through source + stage steps for
    /// progress logging. `Arc` so the stage step and the finalize hook can
    /// both reference it.
    #[allow(dead_code)] // populated by add_<stage>; used by finalize hooks
    progress_records: Arc<AtomicU64>,

    /// The opened input source(s), held here until `add_source` consumes them.
    /// `None` after `add_source` has been called.
    pending_source: Option<PendingSource>,

    /// Second source chain tail for zipper's `PairedBams` path.
    ///
    /// Set by `add_source` when the pending source is
    /// [`PendingSource::Paired`]: `current_tail` holds the unmapped
    /// source chain tail and `paired_tail` holds the mapped source
    /// chain tail. `add_zipper` consumes both to build
    /// `ZipperZipStep` via `PipelineBuilder::append_step2`.
    /// `None` for all single-source stages.
    paired_tail: Option<(
        crate::pipeline::core::topology::StepIdx,
        crate::pipeline::core::topology::BranchIdx,
    )>,

    /// Override for `PipelineConfig::threads` applied in [`Self::build`].
    ///
    /// `None` (the default) leaves `config.threads` set to
    /// `spec.threading.num_threads()`. `Some(n)` forces it to `n`.
    ///
    /// Set by stages whose framework thread count differs from the requested
    /// `--threads` (e.g. [`Self::add_zipper`] / [`Self::add_align`], which
    /// reserve a driver thread for an external aligner process). Sort no longer
    /// sets it: standalone sort streams through the normal multi-step pipeline
    /// and uses the requested thread count like every other stage.
    override_pipeline_threads: Option<usize>,
    /// The input when the sort reads it chain-natively
    /// (`PlanInputReads → PreadInputSlices → FrameBgzfBlocks`), decided once
    /// in [`Self::new`] by [`Self::native_input_path`]; `None` for every other
    /// source.
    native_input: Option<NativeInput>,
    /// Bytes of [`ChainSpec::read_buffer`] the source is actually read through
    /// ([`Self::source_read_buffer`]); `add_sort` takes them out of the sort's
    /// in-memory budget.
    read_buffer: usize,
    /// The resolved `--read-streams` policy, created by the first stage that
    /// needs it and shared by the input and spill read planners.
    read_streams_policy: Option<Arc<fgumi_bam_io::pread::ReadStreamsPolicy>>,
    /// The native input path's request-size histogram; `Some` only under
    /// `--sort-stats`.
    input_slice_hist: Option<Arc<fgumi_pipeline_io::pread::RequestSizeHist>>,
    /// The `PreadInputSlices` clone count the native input path was sized for
    /// (test support).
    #[cfg(test)]
    input_eligible_clones: Option<usize>,
    /// The read-stream policy the spill planner adopted (test support).
    #[cfg(test)]
    spill_read_streams: Option<Arc<fgumi_bam_io::pread::ReadStreamsPolicy>>,
    /// The spill planner's outstanding-slice cap (test support).
    #[cfg(test)]
    spill_inflight_slices: Option<u32>,
    /// The `PreadSpillSlices` clone count the spill reads were sized for
    /// (test support).
    #[cfg(test)]
    spill_eligible_clones: Option<usize>,
    /// Whether the sort indexes its spill runs: the main compressor, its
    /// spill runs and the consolidation compressor (test support).
    #[cfg(test)]
    spill_run_index: Option<bool>,

    /// Set for a chain whose drain-bound shape benefits from downstream-first
    /// dispatch. [`Self::build`] reads it to select the
    /// [`DrainFirstScheduler`](crate::pipeline::core::runtime::DrainFirstScheduler)
    /// in place of the default upstream-first scheduler (or, when the chain
    /// carries refill hints, as the `Reverse` base of the refill-drain
    /// scheduler — see [`Self::refill_hints`]). Two shapes set it:
    ///
    /// - A BAM sort source wired through the parallel-inflate arena front
    ///   (`ReadBlocks → InflateToArena →` the split front), for any sort
    ///   order — set in [`Self::add_sort`]. This opts the ENTIRE sort-first
    ///   pipeline (including fused `Sort → Group/Simplex/Duplex/Codec` chains)
    ///   in, so the sort's serial boundary/key scan overlaps the parallel inflate
    ///   (drained ahead of production) instead of starving behind it on the pool.
    /// - A group-, dedup-, or clip-terminated chain (standalone `group`/`dedup`/
    ///   `clip`, or `sort→group` / `correct→group`) — set in [`Self::add_group`]
    ///   (Terminal only), [`Self::add_dedup`], and [`Self::add_clip`] (both always
    ///   terminal). Its serial grouping spine (`GroupByPosition`/`GroupBam` →
    ///   process → … → Serialize), which must see a template's records together,
    ///   is fed by the parallel decompress front — the same drain-bound shape as
    ///   the sort front.
    ///
    /// Absent a sort source, production-bound chains keep the default
    /// upstream-first scheduler, where downstream-first dispatch can hurt: a
    /// group fused into a consensus stage (Intermediate), and the standalone
    /// consensus/correct/filter chains (terminal `clip`, like terminal
    /// group/dedup, is drain-first per the first bullet). A sort source, however, opts the
    /// whole pipeline in per the first bullet — so `sort→group→consensus` runs
    /// drain-first even though its group is Intermediate, because the flag is
    /// only ever set, never cleared.
    use_drain_first_scheduler: bool,
    /// The chain's refill hints, one per stage that supplies one, tagged with
    /// the stage that added it (see [`Self::add_refill_hint`]). Under
    /// `--pool-scheduler auto`, [`Self::build`] installs
    /// [`RefillDrainScheduler`](crate::pipeline::core::runtime::RefillDrainScheduler)
    /// over the hints that apply (see [`choose_pool_scheduler`]): the in-process
    /// aligner's input refill (only when drain-first was chosen) and the sort
    /// merge's spill-starvation hint (under either base direction).
    refill_hints: Vec<(RefillHint, &'static str)>,
    /// Per sort stage, the sort's queryname class table and the one its
    /// `SortMerge` holds (test support).
    #[cfg(test)]
    merge_class_tables: Vec<(Arc<fgumi_sort::QnClassTable>, Option<Arc<fgumi_sort::QnClassTable>>)>,
    /// The class table the sort's `ConsolidateRuns` holds (test support).
    #[cfg(test)]
    consolidation_class_table: Option<Arc<fgumi_sort::QnClassTable>>,
    /// A standalone sort's summary-counts slot, handed to [`BuiltPipeline`].
    sort_stats_slot: Option<crate::pipeline::chains::finalize::SortStatsSlot>,
    /// The sort's phase caps, `[phase1, phase2]` (test support).
    #[cfg(test)]
    sort_caps: [Option<Arc<fgumi_pipeline_core::PhaseCap>>; 2],
    /// Per sort sink, its output-depth gates (test support).
    #[cfg(test)]
    sort_sink_depths: Vec<SinkDepths>,
    /// The output-depth gate the last output writer's first step was built
    /// with, until its sort sink takes it (test support).
    #[cfg(test)]
    output_writer_depth: Option<Arc<fgumi_pipeline_io::output_compress::OutputDepth>>,
    /// The owner of the sort whose spill writer (and sink writer, if any)
    /// runs on the `sort-io` driver (`SortSettings::io_detached`), once one
    /// is wired; there may be only one (checked in debug builds only, so
    /// release builds carry no such field).
    #[cfg(debug_assertions)]
    sort_io_owner: Option<&'static str>,
    /// The coordinate side sort's memory hand-off gate, and the descriptor
    /// split for any overlapping sorts (see [`SideSortState`]).
    side_sort: SideSortState,

    /// `HeaderHandle` stashed by [`Self::add_align`] for consumption by the
    /// main output's writer ([`Self::main_output_dest`], from
    /// [`Self::add_sink`] or a terminal sort's sink).
    ///
    /// The align backend resolves the final merged header (the subprocess
    /// backend at runtime, after the aligner emits its own `@PG`/`@RG`/`@CO`
    /// lines; the in-process backend at wire time). The downstream
    /// [`WriteBgzfFile`] must therefore be constructed with
    /// [`WriteBgzfFile::new_with_handle`], which blocks until the handle
    /// is resolved before writing the BAM header bytes.
    ///
    /// `add_align` sets this; `main_output_dest` takes it, and the writer
    /// dispatches to `new_with_handle` when it is `Some`, falling back to the
    /// usual `new` path when `None` (all other stages).
    ///
    /// [`WriteBgzfFile`]: crate::pipeline::steps::sink::write_bgzf::WriteBgzfFile
    /// [`WriteBgzfFile::new_with_handle`]: crate::pipeline::steps::sink::write_bgzf::WriteBgzfFile::new_with_handle
    pending_header_handle: Option<crate::pipeline::core::header::HeaderHandle>,

    /// Unmapped @PG IDs that zipper's output header renames, recorded by
    /// [`Self::add_source`] for a `PairedBams` source while both input headers are at
    /// hand, and consumed by [`Self::add_zipper`] so unmapped reads' `PG` tags (copied
    /// onto merged reads or on unmapped-only reads) follow them.
    zipper_pg_renames: Arc<crate::commands::zipper::ProgramIdRenames>,

    /// Side-output sinks added mid-build whose files are not created yet, each
    /// with the stage that owns it. Opened by [`Self::open_deferred_outputs`] as
    /// the last step of [`Self::build`], so a stage that fails to build creates
    /// no side output.
    deferred_outputs: Vec<(String, crate::pipeline::steps::sink::write_bgzf::DeferredOpen)>,

    /// Explicit sort diagnostic overrides for every sort this builder wires,
    /// in place of the process environment's, so a test's wiring does not
    /// depend on the environment it runs in.
    #[cfg(test)]
    sort_diagnostics_override: Option<SortDiagnostics>,

    /// The BAM files of the output writers `wire_output_writer` wired, not
    /// created yet: [`Self::add_sink`] creates them (`open_wired_outputs`),
    /// after the chain build's post-stage termination check.
    unopened_outputs: Vec<UnopenedOutput>,

    /// When an aligner `HeaderHandle` is pending, this accumulates the header
    /// changes made by later stages that *modify* the header (sort-order rewrite,
    /// clip) so they are re-applied to the aligner's runtime-resolved header at
    /// sink time — preserving the aligner `@PG`/`@RG`/`@CO` — instead of being
    /// discarded. Taken with the handle by `main_output_dest` and forwarded to
    /// `WriteBgzfFile::new_with_handle` (or the CRAM writer's deferred header).
    pending_header_transform: Option<fgumi_pipeline_io::sink::write_bgzf::ResolvedHeaderTransform>,

    /// Set by [`Self::add_realign`]: a `Sort` after it is the `runall --realign`
    /// trailing sort, which sorts by coordinate (see [`Self::add_sort`]).
    realign_added: bool,

    /// The reference FASTAs loaded so far, shared by the stages that read the
    /// same one (a methylation-aware consensus caller, realign, clip).
    references: crate::reference::ReferenceCache,

    /// The chain's one in-process bwa-mem3 index, shared by every in-process
    /// align-like stage it wires (`Align` and `Realign`), so a chain holding
    /// both loads the index once (see [`SharedIndex`]) when both align with the
    /// same index. For duplex consensus under `--methylation-mode` (em-seq or
    /// taps), `Align` loads the `--meth` dual index and `Realign` the plain one, so both are
    /// resident for the whole run.
    ///
    /// [`SharedIndex`]: crate::pipeline::steps::align::SharedIndex
    #[cfg(feature = "aligner-bwa-mem3")]
    align_index: Arc<
        crate::pipeline::steps::align::SharedIndex<
            crate::pipeline::steps::align::inproc::engine::BwaIndex,
        >,
    >,

    /// Tracks the logical output type of the current chain tail. Updated by
    /// `add_source` and each `add_<stage>` method. See [`ChainTailKind`]
    /// for the full enumeration and rationale.
    ///
    /// Default is [`ChainTailKind::DecodedRecordBatch`], set by `add_source`
    /// on the normal BAM/SAM source path. Changes:
    ///
    /// - `add_source` sets `BgzfBlockArena` when Sort is the first stage over a
    ///   BAM source (leaves raw BGZF blocks for the parallel-inflate arena front
    ///   instead of `DecodeRecords`; SAM sort-first input is rejected).
    /// - `add_correct(Intermediate)` sets `BamTemplateBatch`.
    /// - `add_align(Intermediate)` sets `BamTemplateBatch`.
    /// - `add_sort` reads the kind to decide its preamble, then sets
    ///   `DecodedRecordBatch` after `DecodeFromRecords` (Intermediate) or
    ///   `Written` after its own output writer (Terminal).
    /// - `add_group(Intermediate)` sets `BatchedProcessedPositionGroups`.
    /// - Consensus stages read the kind to decide their grouping preamble
    ///   (`GroupByMi` for `DecodedRecordBatch`, `TemplatesToMiGroups` for
    ///   `BatchedProcessedPositionGroups`).
    chain_tail_kind: ChainTailKind,

    /// The sort's per-phase counts and caps, resolved once by
    /// [`Self::sort_plan`] — by `add_source` when a SAM source's parse step is
    /// sort ingest (sort-first), otherwise by `add_sort` — so every phase-1 step
    /// shares one counter and nothing resolves the counts twice.
    sort_plan: Option<SortPlan>,
    /// The sort's resolved `--max-memory` (see [`Self::sort_memory`]).
    sort_memory: Option<usize>,
    /// What a multi-input sort that converts inputs or renames their IDs spends of
    /// its budget on doing so while it reads; `0` for every other chain.
    input_lane_memory: usize,

    /// The queue budget left once the half-mapped join has taken its share out of `--max-memory`
    /// (see [`half_mapped_budgets`]); `None` leaves the queues the whole total.
    half_mapped_queue_budget: Option<u64>,

    /// Spill-run accounting of the standalone sort (runs written, consolidations,
    /// merge fan-in), shared by `add_sort`'s `SpillWrite` with the sort summary
    /// and the `=== Sort Phase Timing ===` roll-up. `None` for every other chain.
    sort_spill_stats: Option<std::sync::Arc<crate::pipeline::steps::sort::SpillRunStats>>,

    /// Quality encoding detected by `open_source` for a FASTQ source, pulled out
    /// of [`PendingSource::Fastq`] in `new()`. `add_extract` overrides the
    /// placeholder `ExtractOptions::quality_encoding` with this so the chain
    /// applies the same source-detected encoding the serial oracle does. `None`
    /// for non-FASTQ sources.
    fastq_encoding: Option<crate::commands::extract::QualityEncoding>,

    /// Set by `add_group` when a downstream consensus stage's `metrics`
    /// field is present (fused/T1 case), so `add_simplex`/`add_duplex`/
    /// `add_codec` reuse the SAME accumulator `Arc` the T1 closure already
    /// writes into, rather than constructing a second, disconnected one.
    /// `None` in the standalone case (no `Group` stage in this chain) — those
    /// stages instead build their own per-thread `ConsensusMetricsCaptures`
    /// (T2) and record inline in the consensus worker body via
    /// `split_into_runs`/`classify_batch_runs`, with no separate collector
    /// step or extra output branch.
    #[allow(dead_code)]
    // set by add_group (Task 11); read by add_simplex/add_duplex/add_codec (Task 11)
    consensus_metrics_captures:
        Option<Arc<crate::inline_metrics_collector::ConsensusMetricsCaptures>>,

    /// The correct stage's known-UMI set, resolved and validated by `new()`
    /// before the input is opened (`None` when the chain has no correct
    /// stage). `add_correct` takes it, so the set is read once and is not kept
    /// alive past the build.
    correct_umi_set: Option<crate::commands::correct::ResolvedUmiSet>,

    /// Every output file this build has created. Removed if the builder is
    /// dropped before [`Self::build`] succeeds, so a failed build leaves no
    /// header-only output behind. Declared last so it drops after `pipeline`,
    /// whose sinks flush their buffered header bytes on drop.
    created_outputs: CreatedOutputs,
}

/// The `--max-temp-files` consolidation tail's shared state, present only when
/// the resolved limit can trigger
/// ([`consolidation_can_trigger`](fgumi_pipeline_io::sort::consolidation_can_trigger)).
struct ConsolidationTail {
    /// `WriteConsolidatedRun` reports job completion here; `SpillWrite` waits on it.
    registry: Arc<fgumi_pipeline_io::sort::ConsolidationRegistry>,
    /// The consolidation merge's demand (awaited and predicted slots).
    demand: Arc<fgumi_sort::MergeDemand>,
    /// Set by the planner at `AllAnnounced`: no consolidation can start after it.
    all_announced: Arc<std::sync::atomic::AtomicBool>,
    /// The supply steps' cap: phase 1 while consolidation can run, phase 2 after.
    phased: Option<Arc<fgumi_pipeline_core::PhasedCap>>,
}

/// The output files a chain build has created, removed on drop unless the
/// build succeeded ([`Self::keep`]).
///
/// Only regular files are removed: stdout, FIFOs and devices are never
/// touched, and `-` is never recorded. A file the build created by truncating
/// an existing one is removed too — the truncation already destroyed it.
#[derive(Default)]
struct CreatedOutputs {
    paths: Vec<std::path::PathBuf>,
    keep: bool,
    /// Called with each recorded path, so a test can act (say, request
    /// termination) between one output's creation and the next.
    #[cfg(test)]
    on_record: Option<fn(&std::path::Path)>,
}

impl CreatedOutputs {
    /// Record that the build created `path`.
    fn record(&mut self, path: &std::path::Path) {
        #[cfg(test)]
        if let Some(on_record) = self.on_record {
            on_record(path);
        }
        if !fgumi_bam_io::is_stdout_path(path) {
            self.paths.push(path.to_path_buf());
        }
    }

    /// The build succeeded: leave every recorded file in place.
    fn keep(&mut self) {
        self.keep = true;
    }
}

impl Drop for CreatedOutputs {
    fn drop(&mut self) {
        if self.keep {
            return;
        }
        for path in &self.paths {
            if std::fs::symlink_metadata(path).is_ok_and(|m| m.file_type().is_file()) {
                match std::fs::remove_file(path) {
                    Ok(()) => log::debug!("removed {} after a failed chain build", path.display()),
                    Err(e) => log::warn!(
                        "could not remove {} after a failed chain build: {e}",
                        path.display()
                    ),
                }
            }
        }
    }
}

impl<'a> ChainBuilder<'a> {
    /// Construct a `ChainBuilder` from a validated [`ChainSpec`].
    ///
    /// Opens the input source (for BAM/SAM specs) to resolve the header
    /// and stores the reader in `pending_source` for [`Self::add_source`]
    /// to consume. Applies `@PG` injection; stores the output header.
    ///
    /// When the chain runs the correct stage, first resolves and validates its
    /// known-UMI set (reading each `umi_files` path once), so a bad set is
    /// reported before the input is opened; `add_correct` then uses that set.
    ///
    /// # Errors
    ///
    /// Returns a correct-stage option or UMI-set error, or I/O errors from input
    /// file open or header parsing.
    pub fn new(spec: &'a ChainSpec) -> Result<Self> {
        let num_threads = spec.threading.num_threads();
        // Validate the thread count up front, before `add_sink` opens (and
        // truncates) the output file. `build()` also rejects `threads == 0`
        // (via `calculate_memory_limit`), but that runs after the sink is
        // already created — so a degenerate `--threads 0` would otherwise
        // destroy an existing output before erroring. Checking here keeps it
        // check-then-truncate.
        crate::pipeline::chains::validate::validate_thread_count(num_threads)?;
        let tuning = BamPipelineTuning::auto_tuned(num_threads)
            .with_compression_level(spec.compression.compression_level);

        // Resolve the correct stage's UMI set before the source is opened, so
        // a bad set is reported regardless of the input's contents.
        let correct_umi_set =
            crate::pipeline::chains::commands::correct::resolve_chain_umi_set(spec)?;

        // Every chain — including the sole-`[Stage::Sort]` chain — opens its
        // source exactly once here (header read; the reader continues in
        // `add_source` for the body, which is the single-open contract stdin
        // relies on). The former sort-terminal skip (where `SortBamFile` opened
        // the input itself) is gone: standalone sort now streams through the
        // normal source path, so `@PG` injection applies to it too.
        let native_input = Self::native_input_path(spec);
        // One decision whether the source is read through the read buffer: the
        // bytes `add_sort` takes out of its budget are the bytes the source uses.
        let read_buffer = Self::source_read_buffer(spec);
        let (raw_header, pending_source) =
            Self::open_source(spec, native_input.as_ref(), read_buffer)?;
        // A FASTQ source detects the input quality encoding while opening its
        // readers; pull it out here so `add_extract` can override the placeholder
        // in `ExtractOptions`. Non-FASTQ sources leave this `None`.
        let fastq_encoding = match &pending_source {
            Some(PendingSource::Fastq { encoding, .. }) => Some(*encoding),
            _ => None,
        };
        // Synthesize @HD VN:1.6 SO:unsorted when the input lacks one (match fgbio,
        // which never passes a header-less BAM straight through). Every legacy
        // command's execute() does this before add_pg_record; ChainBuilder must
        // match the same order so @HD lands before @PG is appended.
        let raw_header = crate::commands::common::ensure_hd_record(raw_header)?;
        // Retain the raw source header (post-`@HD`, pre-`@PG`) so stages that
        // must advertise the unmodified input header (the consensus `--rejects`
        // sink) can use it verbatim; see `raw_source_header`. This matches the
        // legacy simplex/codec `execute()`, which likewise synthesizes `@HD`
        // before writing rejects but never stamps `@PG` on the rejects header.
        let raw_source_header = raw_header.clone();
        // A generator's records keep the generator's header: no `@PG` of a
        // command that read nothing.
        let header = if matches!(spec.source, SourceSpec::RecordStream { .. }) {
            raw_header
        } else {
            crate::commands::common::add_pg_record(raw_header, &spec.command_line)?
        };

        Ok(Self {
            spec,
            tuning,
            header,
            raw_source_header,
            current_tail: None,
            pipeline: PipelineBuilder::new(),
            finalize: Vec::new(),
            finalize_on_success: Vec::new(),
            progress_records: Arc::new(AtomicU64::new(0)),
            pending_source,
            paired_tail: None,
            override_pipeline_threads: None,
            native_input,
            read_buffer,
            read_streams_policy: None,
            input_slice_hist: None,
            #[cfg(test)]
            input_eligible_clones: None,
            #[cfg(test)]
            spill_read_streams: None,
            #[cfg(test)]
            spill_inflight_slices: None,
            #[cfg(test)]
            spill_eligible_clones: None,
            #[cfg(test)]
            spill_run_index: None,
            use_drain_first_scheduler: false,
            refill_hints: Vec::new(),
            #[cfg(test)]
            merge_class_tables: Vec::new(),
            #[cfg(test)]
            consolidation_class_table: None,
            sort_stats_slot: None,
            #[cfg(test)]
            sort_caps: [None, None],
            #[cfg(test)]
            sort_sink_depths: Vec::new(),
            #[cfg(test)]
            output_writer_depth: None,
            #[cfg(debug_assertions)]
            sort_io_owner: None,
            side_sort: SideSortState::default(),
            pending_header_handle: None,
            zipper_pg_renames: Arc::default(),
            deferred_outputs: Vec::new(),
            unopened_outputs: Vec::new(),
            #[cfg(test)]
            sort_diagnostics_override: None,
            pending_header_transform: None,
            realign_added: false,
            references: crate::reference::ReferenceCache::default(),
            #[cfg(feature = "aligner-bwa-mem3")]
            align_index: Arc::new(crate::pipeline::steps::align::SharedIndex::new()),
            // Initialise to the default; add_source will set the correct kind
            // based on whether sort is the first intermediate stage.
            chain_tail_kind: ChainTailKind::DecodedRecordBatch { closed_under_queryname: false },
            sort_plan: None,
            sort_memory: None,
            input_lane_memory: 0,
            half_mapped_queue_budget: None,
            sort_spill_stats: None,
            created_outputs: CreatedOutputs::default(),
            fastq_encoding,
            consensus_metrics_captures: None,
            correct_umi_set,
        })
    }

    /// Whether the retained, already-classified alignment source is CRAM, or
    /// has a CRAM among its inputs. Called before `add_source` consumes the pending reader.
    pub(crate) fn source_is_cram(&self) -> bool {
        self.pending_source.as_ref().is_some_and(|source| {
            #[cfg(feature = "cram")]
            if let PendingSource::Single(input) = source {
                use crate::pipeline::steps::source::InputSource;
                return matches!(
                    input.as_ref(),
                    InputSource::Cram { .. } | InputSource::SplicedBam { has_cram: true, .. }
                );
            }
            let _ = source;
            false
        })
    }

    /// The input when a sort-first chain reads it chain-natively: the spec
    /// asks for concurrent reads (`--read-streams` other than `1`), and the
    /// source is a regular file (decided by `stat` before it is opened — an
    /// open blocks on a FIFO with no writer) whose content is BGZF. The file is
    /// opened once here; the header parse and the positional reads both use
    /// that open file, so they cannot come from two different files.
    ///
    /// Everything else — multiple inputs, stdin, FIFOs, SAM, plain gzip — keeps the sequential
    /// reader, and this is the one place that says so: an explicit
    /// `Fixed(n>1)` it cannot honour warns here (`Auto` falls back silently).
    /// A missing or unreadable file is left to [`Self::open_source`] to report.
    fn native_input_path(spec: &ChainSpec) -> Option<NativeInput> {
        if spec.read_streams == fgumi_bam_io::ReadStreams::Fixed(1)
            || !matches!(spec.stages.as_slice(), [Stage::Sort, ..])
        {
            return None;
        }
        if matches!(spec.source, SourceSpec::AlignmentFiles { .. }) {
            if let fgumi_bam_io::ReadStreams::Fixed(n) = spec.read_streams
                && n > 1
            {
                log::warn!(
                    "--read-streams={n} is not supported for multiple alignment inputs; \
                     reading the inputs sequentially (the setting still applies to spill reads)"
                );
            }
            return None;
        }
        let (SourceSpec::Bam(path) | SourceSpec::Sam(path)) = &spec.source else {
            return None;
        };
        let unavailable = |subject: &str, reason: &str| {
            if let fgumi_bam_io::ReadStreams::Fixed(n) = spec.read_streams
                && n > 1
            {
                log::warn!(
                    "--read-streams={n} applies only to seekable BGZF input, and {subject} \
                     {reason}; reading the input sequentially"
                );
            }
        };
        match fgumi_bam_io::pread::open_seekable_bgzf(path).ok()? {
            fgumi_bam_io::pread::SeekableInput::Bgzf { file, len } => {
                Some(NativeInput { file: Arc::new(file), len })
            }
            fgumi_bam_io::pread::SeekableInput::Sequential(reason) => {
                let subject = if fgumi_bam_io::is_stdin_path(path) {
                    "stdin".to_owned()
                } else {
                    path.display().to_string()
                };
                unavailable(&subject, reason);
                None
            }
        }
    }

    /// The read buffer the alignment source is read through: the spec's
    /// [`ChainSpec::read_buffer`] when any alignment input is a stream
    /// ([`fgumi_bam_io::is_stream_input`]: stdin, a FIFO), and `0` when all are
    /// regular files (which no writer waits on) or for any other source.
    fn source_read_buffer(spec: &ChainSpec) -> usize {
        match &spec.source {
            SourceSpec::Bam(path) | SourceSpec::Sam(path)
                if spec.read_buffer > 0 && fgumi_bam_io::is_stream_input(path) =>
            {
                spec.read_buffer
            }
            SourceSpec::AlignmentFiles { paths }
                if paths.iter().any(fgumi_bam_io::is_stream_input) =>
            {
                spec.read_buffer
            }
            _ => 0,
        }
    }

    /// Open the input source and extract the header. For `Bam`/`Sam` specs,
    /// opens the file and wraps it in [`PendingSource::Single`]. For
    /// `AlignmentFiles`, prepares a reconciled header and a tagged block source
    /// ([`InputSource::SplicedBam`](crate::pipeline::steps::source::InputSource::SplicedBam)),
    /// also wrapped in [`PendingSource::Single`]. For
    /// `PairedBams`, opens both inputs, resolves the dict path, builds the
    /// merged output header via `build_output_header`, and wraps them in
    /// [`PendingSource::Paired`]. For `Fastqs`, builds the FASTQ header from the
    /// extract options and wraps the paths in [`PendingSource::Fastq`].
    ///
    /// `native_input` (see [`Self::native_input_path`]): the body will be read
    /// positionally from that open file, so the header is parsed from the same
    /// open file (a duplicate handle; positional reads ignore its offset) and
    /// without the async prefetch thread (`--async-reader` would spawn it only
    /// for it to be dropped).
    ///
    /// `read_buffer` ([`Self::source_read_buffer`]): the bytes of read buffer a
    /// streamed BAM/SAM source is read through; `0` reads it directly.
    fn open_source(
        spec: &ChainSpec,
        native_input: Option<&NativeInput>,
        read_buffer: usize,
    ) -> Result<(Header, Option<PendingSource>)> {
        use crate::pipeline::steps::source::InputSource;

        match &spec.source {
            SourceSpec::Bam(path) | SourceSpec::Sam(path) => {
                // Validate the file exists before opening (stdin exempt).
                if !fgumi_bam_io::is_stdin_path(path) {
                    crate::validation::validate_file_exists(path, "input BAM/SAM file")?;
                }
                let input = if let Some(native) = native_input {
                    if spec.async_reader {
                        log::debug!(
                            "--async-reader ignored: the native input path reads positionally"
                        );
                    }
                    native.file.try_clone().and_then(|f| InputSource::open_bgzf_file(f, path))
                } else {
                    InputSource::open_with_read_buffer(
                        path,
                        fgumi_bam_io::PipelineReaderOpts {
                            async_reader: spec.async_reader,
                            ..Default::default()
                        },
                        read_buffer,
                    )
                };
                let input = input.map_err(|e| anyhow!("open input: {e}"))?;
                let header = input.header().clone();
                Ok((header, Some(PendingSource::Single(Box::new(input)))))
            }
            SourceSpec::AlignmentFiles { paths } => {
                Self::open_alignment_sources(paths, spec.verify_crc, read_buffer, spec.async_reader)
            }
            SourceSpec::PairedBams { unmapped, mapped, reference } => {
                // Validate inputs exist (stdin exempt for both).
                if !fgumi_bam_io::is_stdin_path(unmapped) {
                    crate::validation::validate_file_exists(unmapped, "unmapped BAM file")?;
                }
                if !fgumi_bam_io::is_stdin_path(mapped) {
                    crate::validation::validate_file_exists(mapped, "mapped BAM file")?;
                }
                crate::validation::validate_file_exists(reference, "reference FASTA file")?;

                let dict_path = crate::reference::find_dict_path(reference)
                    .ok_or_else(|| dict_not_found_error(reference))?;

                // Unmapped source must be BAM (fgumi extract always produces BAM).
                let unmapped_input = InputSource::open_with_opts(
                    unmapped,
                    fgumi_bam_io::PipelineReaderOpts {
                        async_reader: spec.async_reader,
                        ..Default::default()
                    },
                )
                .map_err(|e| anyhow!("open unmapped: {e}"))?;
                if matches!(unmapped_input, InputSource::Sam { .. }) {
                    bail!(
                        "SAM input is not supported for --unmapped \
                        (expected `fgumi extract` BAM output)"
                    );
                }
                let unmapped_header = unmapped_input.header().clone();

                // Mapped source: BAM or SAM (SAM from aligner is preferred).
                let mapped_input = InputSource::open_with_opts(
                    mapped,
                    fgumi_bam_io::PipelineReaderOpts {
                        async_reader: spec.async_reader,
                        ..Default::default()
                    },
                )
                .map_err(|e| anyhow!("open mapped: {e}"))?;
                let mapped_header = mapped_input.header().clone();

                // Build the merged output header from the two inputs + dict.
                // `new()` will apply `add_pg_record` on top of this.
                let output_header = crate::commands::zipper::build_output_header(
                    &unmapped_header,
                    &mapped_header,
                    &dict_path,
                )?;

                Ok((
                    output_header,
                    Some(PendingSource::Paired {
                        mapped: Box::new(mapped_input),
                        unmapped: Box::new(unmapped_input),
                        reference: reference.clone(),
                    }),
                ))
            }
            SourceSpec::Fastqs { paths, read_structures: _ } => {
                let (header, pending) = Self::open_fastq_source(spec, paths, false)?;
                Ok((header, Some(pending)))
            }
            SourceSpec::InterleavedFastq { path, read_structures: _ } => {
                let (header, pending) =
                    Self::open_fastq_source(spec, std::slice::from_ref(path), true)?;
                Ok((header, Some(pending)))
            }
            SourceSpec::RecordStream { header, stream } => {
                let rx = stream.lock().take().ok_or_else(|| {
                    anyhow!("a record-stream source can be built once; its receiver was taken")
                })?;
                Ok(((**header).clone(), Some(PendingSource::RecordStream(rx))))
            }
        }
    }

    /// Prepare independent alignment inputs as one stream of BGZF blocks tagged
    /// by input
    /// ([`InputSource::SplicedBam`](crate::pipeline::steps::source::InputSource::SplicedBam)).
    /// It feeds the same arena ingest as a single BAM; the tags let the boundary
    /// scan require each input to end on a record boundary. `async_reader`
    /// prefetches the input being read, unless `read_buffer` buffers it.
    fn open_alignment_sources(
        paths: &[std::path::PathBuf],
        verify_crc: bool,
        read_buffer: usize,
        async_reader: bool,
    ) -> Result<(Header, Option<PendingSource>)> {
        let input = crate::pipeline::steps::source::spliced_alignment::PreparedInputs::new(
            paths,
            verify_crc,
            read_buffer,
        )?
        .with_async_reader(async_reader)
        .into_source()?;
        let header = input.header().clone();
        Ok((header, Some(PendingSource::Single(Box::new(input)))))
    }

    /// Open the decompressed FASTQ readers and detect the input quality encoding
    /// for a `Fastqs` / `InterleavedFastq` source, then build the unmapped-BAM
    /// header. Shared by both FASTQ arms of [`Self::open_source`].
    ///
    /// The chain opens its own readers here (the conformant "chain owns its
    /// source" shape) through the same helper the serial oracle uses, so both see
    /// identical readers and encoding. `interleaved` de-interleaves the sole input
    /// into the R1/R2 pair and selects the drift-bounded round-robin read topology
    /// (carried downstream as `PendingSource::Fastq::force_round_robin`).
    fn open_fastq_source(
        spec: &ChainSpec,
        inputs: &[std::path::PathBuf],
        interleaved: bool,
    ) -> Result<(Header, PendingSource)> {
        let extract_opts =
            spec.stage_opts.extract.as_ref().ok_or_else(|| {
                anyhow!("a FASTQ source requires extract options in StageOptionsBag")
            })?;
        // Parallel block-decode eligibility: only when NOT interleaved (the two
        // halves share one physical stream, so there are no separate files to
        // block-read) and EVERY input is a reopenable, non-stdin BGZF file.
        // Plain gzip is a single DEFLATE stream — no blocks to parallelize — so a
        // mixed or all-gzip set falls back to the fused readers, which handle
        // every format. `readers` and `bgzf_paths` line up 1:1 by stream index.
        // Decided before the readers open (it only sniffs the files) so the
        // split case can skip their prefetch wrap below.
        let bgzf_paths = if !interleaved
            && !inputs.is_empty()
            && inputs.iter().all(|p| crate::commands::extract::is_bgzf_fastq_file(p))
        {
            Some(inputs.to_vec())
        } else {
            None
        };
        // On the split the fused readers only serve encoding detection and are
        // then dropped; the split re-opens each file and applies its own
        // prefetch (`split_async_reader`). Wrapping them too would spawn a
        // second, unread prefetch thread per file.
        let (readers, encoding) = crate::commands::extract::detect_encoding_and_open_fastq_readers(
            inputs,
            interleaved,
            spec.threading.num_threads(),
            extract_opts.async_reader && bgzf_paths.is_none(),
            extract_opts.check_crc,
            extract_opts.no_check_crc,
        )?;
        let header = crate::pipeline::chains::commands::extract::build_fastq_header(extract_opts)?;

        // The split's CRC policy, from the same extract options the fused
        // readers above used — NOT `spec.verify_crc`, which is the BAM/SAM
        // source's knob (a command that left it hardcoded, as runall did, made
        // the split ignore `--no-check-crc`). The eligibility gate guarantees
        // every split path is a non-stdin BGZF file, so the first input's
        // resolution (flag, else verify-a-file) holds for every stream; the
        // value is unused when `bgzf_paths` is `None`.
        let split_verify_crc = inputs.first().is_some_and(|first| {
            crate::commands::common::resolve_check_crc(
                extract_opts.check_crc,
                extract_opts.no_check_crc,
                first,
            )
        });

        Ok((
            header,
            PendingSource::Fastq {
                readers,
                encoding,
                force_round_robin: interleaved,
                bgzf_paths,
                split_verify_crc,
                split_async_reader: extract_opts.async_reader,
            },
        ))
    }

    /// Build the parallel BGZF FASTQ decode front for `paths` (one reopenable,
    /// non-stdin BGZF file per stream) and return the chain tail
    /// (`FastqTemplateBatch`), matching the fused path's output contract.
    ///
    /// Per stream: `ReadFastqBlocks` (Serial, raw block read, pinned to a
    /// distinct worker) → `FastqDecompress` (Parallel, pooled inflate) →
    /// `FindFastqBoundaries` (Serial, 4-line record-seam framing, minting the
    /// stream's OWN dense per-edge ordinal). The K per-stream tails then
    /// converge on the unified join: `ZipRawFastqK → ParseAndZipFastqN` for
    /// `K >= 2`, or `WrapRawFastq1 → ParseAndZipFastqN` for `K == 1`.
    ///
    /// Reached for ANY-K all-BGZF source (the eligibility gate in
    /// `open_fastq_source` rejects only interleaved / non-BGZF / stdin inputs).
    /// The raw files are opened fresh: the decoder-wrapped `readers` were
    /// consumed only for encoding detection.
    ///
    /// # Errors
    ///
    /// Returns an error if a raw file cannot be opened.
    fn build_bgzf_fastq_split(
        &mut self,
        paths: &[std::path::PathBuf],
        verify_crc: bool,
        async_reader: bool,
        num_threads: usize,
        batch_records: usize,
        byte_limit: u64,
    ) -> Result<(
        crate::pipeline::core::topology::StepIdx,
        crate::pipeline::core::topology::BranchIdx,
    )> {
        use crate::pipeline::core::step::Affinity;
        use crate::pipeline::steps::source::fastq_bgzf::{FastqDecompress, ReadFastqBlocks};
        use crate::pipeline::steps::source::find_fastq_boundaries::FindFastqBoundaries;
        use crate::pipeline::steps::source::read_fastq::FastqOrdinalSequence;

        // `verify_crc` is resolved by `open_fastq_source` (see `split_verify_crc`).
        // Honor --async-reader here too: the split re-opens each file raw, so
        // (unlike the fused path, which wraps in `open_fastq_reader`) it must
        // apply the prefetch wrap itself, or the flag would be a silent no-op
        // for the common all-bgzip case. `async_reader` comes from the extract
        // options (see `split_async_reader`), as the fused path's does —
        // `spec.async_reader` is the BAM/SAM source's knob, and a command that
        // set only one of the two left the other FASTQ path ignoring it. The
        // prefetch reads raw compressed bytes — decode-agnostic — so wrapping
        // the raw file before `read_raw_blocks` frames it is correct.

        // Build one stream's 3-step split sub-chain, returning its tail
        // (emitting FastqRawChunk). Each stream is its OWN edge into
        // `ZipRawFastqK`/`WrapRawFastq1`, and each such edge is declared
        // `ByItemOrdinal`, so each stream mints from its OWN
        // `FastqOrdinalSequence` to keep that per-edge ordinal stream dense
        // (0, 1, 2, …). Cross-stream row alignment is by `chunk_serial`, not by
        // a shared ordinal. `stream_idx` is the global 0-based index; the reader
        // is pinned to a distinct worker (correctness: two Serial sources on one
        // worker race the source-drain path), clamped so a low `--threads` count
        // never requests a non-existent worker.
        let build_stream =
            |this: &mut Self, path: &std::path::Path, stream_idx: usize| -> Result<_> {
                let worker = (num_threads - 1).min(stream_idx);
                let file = std::fs::File::open(path)
                    .map_err(|e| anyhow!("open FASTQ {}: {e}", path.display()))?;
                // Mirror `open_fastq_reader`'s async wrap (only a real `File`
                // carries the kernel hints `PrefetchReader` issues).
                let reader: Box<dyn std::io::Read + Send> = if async_reader {
                    fgumi_bam_io::os_hints::advise_sequential(&file);
                    log::info!(
                        "async FASTQ reader enabled on the BGZF split: spawning fgumi-prefetch \
                         thread for {}",
                        path.display()
                    );
                    Box::new(fgumi_bam_io::prefetch_reader::PrefetchReader::from_file(file))
                } else {
                    Box::new(file)
                };
                let read_tail = this.pipeline.append_source(ReadFastqBlocks::new(
                    reader,
                    stream_idx,
                    Affinity::Worker(worker),
                    byte_limit,
                ));
                let decomp_tail = this
                    .pipeline
                    .append_step(FastqDecompress::new(byte_limit, verify_crc), read_tail);
                Ok(this.pipeline.append_step(
                    FindFastqBoundaries::new(
                        stream_idx,
                        batch_records,
                        FastqOrdinalSequence::new(),
                        byte_limit,
                    ),
                    decomp_tail,
                ))
            };

        // Build the K per-stream decode sub-chains; collect their tails.
        let mut tails = Vec::with_capacity(paths.len());
        for (stream_idx, path) in paths.iter().enumerate() {
            tails.push(build_stream(self, path, stream_idx)?);
        }

        let tail = self.append_unified_fastq_join(&tails, byte_limit);
        Ok(tail)
    }

    /// Append the unified K-stream FASTQ join onto `tails` (one per stream, each
    /// emitting `FastqRawChunk`) and return the tail emitting `FastqTemplateBatch`.
    ///
    /// `K >= 2`: `append_step_k(ZipRawFastqK::new(K, …), &tails)` (Serial
    /// lockstep aligner, mints a dense ordinal) → `ParseAndZipFastqN` (Parallel
    /// parse + template build, reordered by that ordinal).
    /// `K == 1`: `WrapRawFastq1` (single-input adapter minting a dense ordinal) →
    /// `ParseAndZipFastqN`. `ZipRawFastqK` rejects `k == 1`, so the lone-stream
    /// case needs the single-input shim.
    ///
    /// # Panics
    ///
    /// Panics if `tails` is empty — every FASTQ source has at least one stream.
    fn append_unified_fastq_join(
        &mut self,
        tails: &[(
            crate::pipeline::core::topology::StepIdx,
            crate::pipeline::core::topology::BranchIdx,
        )],
        byte_limit: u64,
    ) -> (crate::pipeline::core::topology::StepIdx, crate::pipeline::core::topology::BranchIdx)
    {
        use crate::pipeline::steps::source::parse_zip_fastq::ParseAndZipFastqN;
        use crate::pipeline::steps::source::zip_raw_fastq_k::{WrapRawFastq1, ZipRawFastqK};

        let k = tails.len();
        assert!(k >= 1, "append_unified_fastq_join: at least one stream required, got {k}");
        let raw_tail = if k == 1 {
            self.pipeline.append_step(WrapRawFastq1::new(byte_limit), tails[0])
        } else {
            self.pipeline.append_step_k(ZipRawFastqK::new(k, byte_limit), tails)
        };
        self.pipeline.append_step(ParseAndZipFastqN::new(byte_limit), raw_tail)
    }

    /// Add the input source step(s) to the pipeline.
    ///
    /// Consumes the `PendingSource` stored by `new()`.
    /// - `PendingSource::Single` with a BAM reader: 4-step preamble
    ///   (`ReadBgzfBlocks → BgzfDecompress → FindBamBoundaries → DecodeRecords`).
    /// - `PendingSource::Single` with a SAM reader: 2-step preamble
    ///   (`ReadSamChunks → ParseSamChunk`).
    /// - `PendingSource::Paired`: Builds both source preambles for zipper's
    ///   dual-input path. `current_tail` = unmapped chain tail;
    ///   `paired_tail` = mapped chain tail. No standard single-output tail is
    ///   set — `add_zipper` consumes both tails to assemble `ZipperZipStep`.
    ///   Note that both preamble chains end at `GroupByQueryname` so their
    ///   output type is `OrderedBytesSingle<BamTemplateBatch>`, matching
    ///   `ZipperZipStep: Step2<InputA = BamTemplateBatch, InputB = BamTemplateBatch>`.
    ///   The reference path is stashed in `PendingSource::Paired`; the merge
    ///   itself never opens the FASTA.
    /// - `PendingSource::Fastq`: builds the FASTQ read preamble — one
    ///   per-stream reader/decode sub-chain feeding the unified K-stream join
    ///   (`ZipRawFastqK`/`WrapRawFastq1 → ParseAndZipFastqN`) for any K.
    ///
    /// # Errors
    ///
    /// Returns errors from step construction or from unsupported source variants.
    ///
    /// # Panics
    ///
    /// Panics if called twice (after `pending_source` is already consumed).
    #[allow(clippy::too_many_lines)]
    pub fn add_source(&mut self) -> Result<()> {
        use crate::pipeline::steps::source::InputSource;
        use crate::pipeline::steps::source::read_bam::read_bam_from_reader;
        use crate::pipeline::steps::source::spliced_alignment::SplicedInput;
        use crate::sam::check_sort;

        let source = self.pending_source.take().expect("add_source called twice");

        // Detect whether Sort is the FIRST stage (whether or not it is the
        // only one). When it is over a BAM source, the preamble stops at the
        // raw `ReadBgzfBlocks` step (tail = `ChainTailKind::BgzfBlockArena`)
        // instead of `DecodeRecords → DecodedRecordBatch`, so `add_sort`'s
        // parallel-inflate arena front (`ReadBlocks → InflateToArena →` the
        // split front) can consume it directly without an extra
        // round-trip. SAM sort-first is supported too (see the `Sam` arm
        // below): it decodes through the same `ParseSamChunk` preamble as
        // every other SAM ingest, and `add_sort` bridges the resulting
        // `DecodedRecordBatch` to the sort ingest's `RecordBatch` shape via
        // `DecodedRecordBatchToRecordBatch`; only the BAM path gets the
        // arena-backed front described above. `SortBuffer` is only reached by
        // the non-arena path in
        // `add_sort`, where sort is *not* first (a fused earlier stage feeds it
        // `DecodedRecordBatch` / `BamTemplateBatch`). This covers both the
        // sole-`[Sort]` chain (standalone `fgumi sort`) and
        // sort-as-first-intermediate (`--start-from sort --stop-after
        // {group,consensus}`); the former used to be special-cased out of
        // `add_source` entirely.
        let sort_is_first_intermediate = matches!(self.spec.stages.as_slice(), [Stage::Sort, ..]);

        match source {
            PendingSource::Single(boxed_input) => {
                let input = *boxed_input;
                // GroupKeyConfig: used by DecodeRecords (BAM) and ParseSamChunk (SAM).
                // Queryname-grouping first stages (correct) skip cell-barcode
                // extraction — see `source_group_key_config`.
                let group_key_config = self.source_group_key_config()?;

                match input {
                    InputSource::Bam { reader, .. } => {
                        if sort_is_first_intermediate {
                            // All four sort orders use the arena-backed
                            // parallel-inflate front (raw BGZF blocks only — no
                            // BgzfDecompress); ReadBlocks → InflateToArena →
                            // the order's split front are wired in add_sort. Leave the BgzfBlock tail for
                            // that front. SAM / fused inputs still use SortBuffer.
                            if let Some(native) = self.native_input.clone() {
                                // The header is parsed; the raw stream is re-read
                                // from byte 0 (the header blocks are stripped
                                // downstream, as for `read_bam`).
                                drop(reader);
                                self.add_native_input(&native);
                            } else {
                                let (read_step, _) = read_bam_from_reader(
                                    reader,
                                    self.header.clone(),
                                    self.tuning.blocks_per_batch,
                                    self.tuning.per_step_byte_limit,
                                );
                                let tail = self.pipeline.append_source(read_step);
                                self.current_tail = Some(tail);
                            }
                            self.chain_tail_kind = ChainTailKind::BgzfBlockArena;
                        } else {
                            self.append_record_preamble(
                                RecordFront::Bgzf(reader),
                                group_key_config,
                            );
                        }
                    }
                    InputSource::SplicedBam { blocks, has_cram, .. } => {
                        // Validated to start with a sort, whose arena front's
                        // boundary scan checks each input's end by block tag.
                        ensure!(
                            sort_is_first_intermediate,
                            "multiple alignment inputs are supported only by a chain that starts \
                             by sorting"
                        );
                        let tail = match blocks {
                            SplicedInput::Blocks(blocks) => self.pipeline.append_source(
                                fgumi_pipeline_io::ReadBgzfBlocks::from_block_source(
                                    blocks,
                                    self.tuning.blocks_per_batch,
                                    self.tuning.per_step_byte_limit,
                                ),
                            ),
                            SplicedInput::Lane(lane) => self.append_input_lane(*lane, has_cram)?,
                        };
                        self.current_tail = Some(tail);
                        self.chain_tail_kind = ChainTailKind::BgzfBlockArena;
                    }
                    #[cfg(feature = "cram")]
                    InputSource::Cram { reader, label, .. } => {
                        // CRAM slices decode on the pool into record-aligned
                        // batches of framed BAM records (see
                        // `append_record_front`). A sort-first chain takes the
                        // record-input sort front, since the arena front
                        // inflates raw BGZF blocks: `ParseBamRecords` feeds
                        // `add_sort` a `RecordBatch` directly, with no
                        // `DecodedRecord` round trip.
                        let front = RecordFront::Cram(reader, label);
                        if sort_is_first_intermediate {
                            // Decoding and parsing are sort ingest here, so
                            // both share the sort's phase-1 cap
                            // (`--sort-threads`), as the BAM arena front and
                            // the SAM parse do.
                            let ingest_cap = self.sort_plan().and_then(|plan| plan.caps.phase1);
                            let tail = self.build_bam_record_batch_preamble(
                                front,
                                self.header.clone(),
                                ingest_cap,
                            );
                            self.current_tail = Some(tail);
                            self.chain_tail_kind = ChainTailKind::RecordBatch;
                        } else {
                            self.append_record_preamble(front, group_key_config);
                        }
                    }
                    InputSource::Sam { reader: sam_reader, .. } => {
                        // Sort-as-first-stage over SAM decodes through the same
                        // `ParseSamChunk` preamble as every other SAM ingest
                        // (`DecodedRecordBatch`); `add_sort` bridges that to the
                        // sort ingest's `RecordBatch` shape via
                        // `DecodedRecordBatchToRecordBatch` when
                        // `chain_tail_kind == DecodedRecordBatch`. The retired
                        // standalone engine accepted SAM input directly, and
                        // `test_input_source_matrix`'s `CONTRACTS` table declares
                        // `sam: Required` for `sort` — so SAM-first is a binding
                        // contract, not an optional extra.
                        let buf = sam_reader.into_inner();
                        let cut = self.source_batch_cut();
                        // Sort-first: parsing is sort ingest, so it shares the
                        // sort's phase-1 cap (`--sort-threads`).
                        let parse_cap = if sort_is_first_intermediate {
                            self.sort_plan().and_then(|plan| plan.caps.phase1)
                        } else {
                            None
                        };
                        let tail = self.build_sam_parse_preamble(
                            buf,
                            self.header.clone(),
                            group_key_config,
                            cut,
                            parse_cap,
                        );
                        self.current_tail = Some(tail);
                        self.chain_tail_kind = ChainTailKind::DecodedRecordBatch {
                            closed_under_queryname: cut
                                == crate::pipeline::steps::boundaries::state::BatchCut::Queryname,
                        };
                    }
                }
            }
            PendingSource::RecordStream(rx) => {
                // Generated records feed the record-input sort front
                // (`SortBuffer`), as a SAM source's do.
                let step = fgumi_pipeline_io::source::RecordStreamSource::new(
                    rx,
                    self.tuning.per_step_byte_limit,
                );
                let tail = self.pipeline.append_source(step);
                self.current_tail = Some(tail);
                self.chain_tail_kind = ChainTailKind::RecordBatch;
            }
            PendingSource::Paired { mapped: boxed_mapped, unmapped: boxed_unmapped, reference } => {
                // Zipper's two-input preamble. Both chains end at GroupByQueryname
                // so their output type is OrderedBytesSingle<BamTemplateBatch>,
                // matching ZipperZipStep's InputA / InputB.
                //
                // The reference path is carried in PendingSource::Paired but
                // add_zipper reads it directly from self.spec.source, which is
                // always SourceSpec::PairedBams for zipper. Dropping `reference`
                // here is intentional.

                let mapped = *boxed_mapped;
                let unmapped = *boxed_unmapped;
                let _ = reference; // consumed by add_zipper via self.spec.source

                let unmapped_header = unmapped.header().clone();
                let mapped_header = mapped.header().clone();

                // Resolve paths for check_sort log messages (stdin → "<stdin>").
                let (unmapped_path, mapped_path) = match &self.spec.source {
                    SourceSpec::PairedBams { unmapped: u, mapped: m, .. } => (u.clone(), m.clone()),
                    _ => unreachable!("PendingSource::Paired with non-PairedBams spec"),
                };

                check_sort(&unmapped_header, &unmapped_path, "unmapped");
                check_sort(&mapped_header, &mapped_path, "mapped");

                self.zipper_pg_renames = Arc::new(crate::commands::zipper::program_id_renames(
                    &unmapped_header,
                    &mapped_header,
                ));

                // Warn if mapped input is BAM (SAM from aligner is the fast path).
                if matches!(mapped, InputSource::Bam { .. }) {
                    log::warn!(
                        "BAM input detected for --input. For best performance, pipe SAM directly \
                         from the aligner (e.g. bwa mem ... | fgumi zipper ...)."
                    );
                }

                // GroupKeyConfig used by DecodeRecords (BAM) and ParseSamChunk (SAM).
                let group_key_config = self.bam_group_key_config()?;

                // Zipper groups both input chains by queryname before the merge,
                // so both preambles use the queryname cut and their grouper is the
                // parallel `AssembleTemplates` map. `append_queryname_grouper`
                // reads `chain_tail_kind`, so mark it closed before each call.
                let closed_tail =
                    ChainTailKind::DecodedRecordBatch { closed_under_queryname: true };

                // Unmapped preamble: always BAM or CRAM (guaranteed by open_source).
                let queryname = crate::pipeline::steps::boundaries::state::BatchCut::Queryname;
                let unmapped_decoded = match InputFront::of(unmapped)? {
                    InputFront::Records(front, header) => self.build_bam_decode_preamble(
                        front,
                        header,
                        group_key_config.clone(),
                        queryname,
                    ),
                    InputFront::Sam(..) => {
                        // Guarded in open_source; belt-and-suspenders.
                        bail!(
                            "SAM input is not supported for --unmapped \
                            (expected `fgumi extract` BAM output)"
                        );
                    }
                };
                self.chain_tail_kind = closed_tail;
                let unmapped_tail = self.append_queryname_grouper(unmapped_decoded);

                // Mapped preamble: BAM, CRAM or SAM.
                let mapped_decoded = match InputFront::of(mapped)? {
                    InputFront::Records(front, header) => {
                        self.build_bam_decode_preamble(front, header, group_key_config, queryname)
                    }
                    InputFront::Sam(rdr, hdr) => self.build_sam_parse_preamble(
                        rdr.into_inner(),
                        hdr,
                        group_key_config,
                        queryname,
                        None,
                    ),
                };
                self.chain_tail_kind = closed_tail;
                let mapped_tail = self.append_queryname_grouper(mapped_decoded);

                // Store both tails. current_tail = unmapped; paired_tail = mapped.
                // add_zipper will consume both via PipelineBuilder::append_step2.
                self.current_tail = Some(unmapped_tail);
                self.paired_tail = Some(mapped_tail);
            }
            PendingSource::Fastq {
                readers,
                encoding: _,
                force_round_robin,
                bgzf_paths,
                split_verify_crc,
                split_async_reader,
            } => {
                use crate::pipeline::core::step::Affinity;
                use crate::pipeline::steps::source::read_fastq::{
                    FastqOrdinalSequence, ReadFastqInputs,
                };

                // Readers were opened by `open_source` — one per stream, or the
                // de-interleaved R1/R2 pair for an interleaved source — using the
                // run's thread count and CRC policy, with BGZF/gzip/plain
                // detection and optional async prefetch already applied. Consume
                // them directly; the detected quality encoding is applied by
                // `add_extract` via `self.fastq_encoding`.
                let n_streams = readers.len();
                // batch_record_count — same default as the legacy pipeline.
                let batch_records = 400usize;
                let byte_limit = self.tuning.per_step_byte_limit;
                // Worker count the pipeline will actually run with. Used to
                // pin per-stream readers to distinct, in-range workers.
                let num_threads = self.spec.threading.num_threads().max(1);

                // gzip decompression is the FASTQ bottleneck. The framework
                // runs distinct `Serial` steps on distinct workers concurrently
                // (Serial = per-step mutex, not global), so we instantiate one
                // reader PER stream — each stream's gzip decoder then runs on
                // its own worker at once.
                //
                // Unified topology for ALL K (all arms produce a
                // `FastqTemplateBatch`-yielding tail):
                //   per stream i: ReadFastqInputs::new_single(i) → FastqRawChunk
                //   K >= 2: append_step_k(ZipRawFastqK(K)) — Serial lockstep
                //           aligner, mints a dense ordinal — → ParseAndZipFastqN
                //           (Parallel: parse every stream's bytes AND build
                //           templates, reordered by that ordinal).
                //   K == 1: WrapRawFastq1 (single-input adapter, mints a dense
                //           ordinal) → ParseAndZipFastqN. `ZipRawFastqK` rejects
                //           k == 1, so the lone stream needs the shim.
                //
                // For an interleaved (`force_round_robin`) source the two logical
                // streams are de-interleaved from one physical stream, whose
                // `DeinterleaverCore` buffers whichever side is read ahead and
                // errors past `MAX_PENDING_RECORDS`. The old round-robin reader
                // bounded that drift to `batch_records` per cycle; the unified
                // path bounds it instead through backpressure — each per-stream
                // reader stalls once its OWN `ByteBounded` output queue
                // (`per_step_byte_limit`, 4 MiB by default) fills, so one half
                // can read at most ~one queue's worth of records ahead of the
                // other, orders of magnitude below `MAX_PENDING_RECORDS`. (NB
                // this bound is the reader's output-queue backpressure, NOT
                // `ZipRawFastqK`'s lockstep pull — the join only orders its own
                // output; it does not throttle an upstream reader.) So
                // `force_round_robin` no longer selects a distinct topology; it
                // is intentionally unused here.
                //
                // Each per-stream reader is pinned to a DISTINCT worker via
                // `Affinity::Worker`. Two `Serial` sources sharing a mutex
                // dispatched by more than one worker each would race on the
                // runtime's `try_lock`-after-`Finished` source-drain path, so
                // disjoint single-worker affinities (never `Affinity::None`)
                // are required for correctness — not just throughput. The
                // worker index is clamped to `num_threads - 1` so a low
                // `--threads` count can never request a non-existent worker
                // (which would deadlock).
                //
                // Parallel BGZF block-decode front (bgzip'd files only, set by
                // `open_fastq_source`). Each stream gets its own 3-step split —
                // `ReadFastqBlocks` (Serial, raw block read, pinned to a distinct
                // worker) → `FastqDecompress` (Parallel, decode fans across the
                // whole pool) → `FindFastqBoundaries` (Serial, cut on 4-line
                // record seams, mint the stream's own dense ordinal) — then the
                // same `ZipRawFastqK`/`WrapRawFastq1` → `ParseAndZipFastqN`
                // unified join. `readers` are dropped unused on this branch: the
                // split re-opens each file raw (the readers were decoder-wrapped
                // for encoding detection, which already happened). Plain gzip
                // never reaches here (`bgzf_paths` is `None`), so the fused
                // readers remain the only path for a format that cannot be
                // block-parallel decoded.
                let _ = force_round_robin; // per-stream output-queue backpressure bounds drift for all K
                let tail = if let Some(paths) = bgzf_paths {
                    self.build_bgzf_fastq_split(
                        &paths,
                        split_verify_crc,
                        split_async_reader,
                        num_threads,
                        batch_records,
                        byte_limit,
                    )?
                } else {
                    // Fused path: build one single-stream reader per stream, each
                    // with its OWN FastqOrdinalSequence (each is its own edge into
                    // the K-way join, and those edges are ByItemOrdinal so their
                    // per-edge ordinals must be dense). Cross-stream row alignment
                    // is by `chunk_serial`, not by a shared ordinal.
                    let mut tails = Vec::with_capacity(n_streams);
                    for (stream_idx, reader) in readers.into_iter().enumerate() {
                        let worker = (num_threads - 1).min(stream_idx);
                        let read_step = ReadFastqInputs::new_single(
                            reader,
                            stream_idx,
                            FastqOrdinalSequence::new(),
                            Affinity::Worker(worker),
                            batch_records,
                            byte_limit,
                        );
                        tails.push(self.pipeline.append_source(read_step));
                    }
                    self.append_unified_fastq_join(&tails, byte_limit)
                };

                self.current_tail = Some(tail);
                // Every arm's tail emits FastqTemplateBatch; the only
                // consumer is add_extract.
                self.chain_tail_kind = ChainTailKind::FastqTemplateBatch;
            }
        }

        Ok(())
    }

    /// Resolve the input path used for log messages. For `PairedBams`,
    /// returns the mapped path (the user-facing "main" input). For
    /// `Fastqs`, returns the first path (R1); for `AlignmentFiles`, a description
    /// naming the input count rather than one file. The result is for display only, and
    /// need not be a path: the source is opened, and its files' existence checked, by
    /// [`Self::open_source`] from the full [`SourceSpec`].
    ///
    /// Lets per-stage methods (`add_group`, `add_simplex`, `add_duplex`,
    /// `add_codec`, `add_clip`, `add_filter`, `add_correct`) accept all
    /// `SourceSpec` variants for logging without having to bail on
    /// fused-chain compositions where their upstream is a multi-input source.
    fn resolve_log_input_path(&self) -> std::path::PathBuf {
        match &self.spec.source {
            SourceSpec::Bam(p) | SourceSpec::Sam(p) => p.clone(),
            SourceSpec::AlignmentFiles { paths } => {
                std::path::PathBuf::from(format!("<{} alignment inputs>", paths.len()))
            }
            SourceSpec::PairedBams { mapped, .. } => mapped.clone(),
            SourceSpec::Fastqs { paths, .. } => paths.first().cloned().unwrap_or_default(),
            SourceSpec::InterleavedFastq { path, .. } => path.clone(),
            SourceSpec::RecordStream { .. } => std::path::PathBuf::from("<record stream>"),
        }
    }

    /// Build a [`GroupKeyConfig`] from the **current** `self.header`.
    ///
    /// Reads the library index (from `@RG` `LB` fields) and the cell-barcode
    /// tag. Callers must invoke this at the point in chain construction where
    /// `self.header` already reflects the records being decoded: `add_source`
    /// calls it before any stage replaces the header; the consensus stages call
    /// it *after* `self.header` has been replaced with the consensus output
    /// header (the records being decoded are consensus output records). Do not
    /// hoist a call above a `self.header = …` reassignment. After a fused align,
    /// this is only a build-time fallback: the sort's `DecodeFromRecords` must
    /// resolve its library index from `pending_header_handle` at runtime.
    ///
    /// [`GroupKeyConfig`]: fgumi_bam_io::GroupKeyConfig
    fn bam_group_key_config(&self) -> Result<fgumi_bam_io::GroupKeyConfig> {
        use crate::sam::SamTag;
        use noodles::sam::alignment::record::data::field::Tag;
        let cell_tag = Tag::from(SamTag::CB);
        let library_index = fgumi_bam_io::LibraryIndex::from_header(&self.header)?;
        let config = fgumi_bam_io::GroupKeyConfig::new(library_index, cell_tag);
        // When a Group or Dedup stage is in the chain, cache the UMI (RX) value
        // position during decode so the per-template UMI-assignment lookup
        // (`fgumi group`'s and `fgumi dedup`'s) can slice it without re-scanning
        // aux data (#334). Both stages' UMI tag is fixed to RX (see `add_group`'s
        // and `add_dedup`'s `raw_tag`), and both consume the cache through the
        // same `Template::cached_umi()` fallback path, so enabling it changes only
        // how the RX position is found, never the grouping/dedup result. Chains
        // with neither stage skip the cache to avoid the extra per-record aux
        // scan. Extracted into `stages_want_umi_cache` so the gate is unit
        // testable without constructing a full `ChainBuilder`.
        //
        // `--no-umi` additionally suppresses the cache even when Group/Dedup is
        // present: no UMI grouping happens under `--no-umi` (both stages force
        // identity/position-only grouping and never call `cached_umi()`), so the
        // non-chain paths (`GroupReadsByUmi::execute`, `MarkDuplicates::execute`)
        // deliberately skip `with_umi_tag` in that mode too. Without this the
        // chain would pay a per-record decode-time RX aux-scan to populate a
        // cache nothing ever reads under `--no-umi` — output-neutral, but a
        // wasted-work regression the non-chain path doesn't have. `no_umi` is
        // threaded in through `umi_cache_enabled` (rather than into
        // `stages_want_umi_cache`, which stays a pure function of `stages` alone)
        // since only this call site has `self.spec.stage_opts` in scope.
        if umi_cache_enabled(&self.spec.stages, self.stage_no_umi()) {
            Ok(config.with_umi_tag(*SamTag::RX))
        } else {
            Ok(config)
        }
    }

    /// Whether the chain's `Group` or `Dedup` stage options request `--no-umi`.
    ///
    /// Used only to gate the UMI-position cache in [`Self::bam_group_key_config`]
    /// (see its doc comment); a chain has at most one of `Group`/`Dedup` in
    /// practice (runall's dedup branch replaces group), but checking both keeps
    /// this correct if that ever changes.
    fn stage_no_umi(&self) -> bool {
        self.spec.stage_opts.group.as_ref().is_some_and(|g| g.no_umi)
            || self.spec.stage_opts.dedup.as_ref().is_some_and(|d| d.no_umi)
    }

    /// Group-key config for the **source preamble's** `DecodeRecords`.
    ///
    /// A first stage that groups by queryname (correct's `GroupByQueryname`;
    /// filter's own `GroupByQueryname` in filter-by-template mode; clip's
    /// `GroupBam`/`TemplateGrouper`) reads only `key.name_hash` and discards
    /// the rest of the `GroupKey`; a sort first stage discards the `GroupKey`
    /// *entirely* (it computes its own sort keys straight off the raw record
    /// bytes — see `DecodedRecordBatchToRecordBatch`); copy-umi/retag/
    /// single-record-mode filter are per-record transforms that never build
    /// or consume a `GroupKey` at all; the terminal BAM→FASTQ encode (`fastq`)
    /// reads only the raw record (name, flags, SEQ, QUAL, and — under
    /// `--umi-header` — the UMI tag read straight off the record) and touches no
    /// `GroupKey` field, not even `name_hash`. The consensus callers
    /// (`simplex`/`duplex`/`codec`) and the standalone consensus-metrics stage
    /// (`simplex-metrics`/`duplex-metrics`) are fed by `GroupByMi`, which groups
    /// on the `MI` tag read off the raw record and discards the decoded key
    /// unread. All of these except `fastq`, the consensus callers and the
    /// metrics stage therefore use
    /// [`fgumi_bam_io::GroupKeyConfig::name_hash_only`]; those three use the
    /// strictly-cheaper
    /// [`fgumi_bam_io::GroupKeyConfig::no_key`] (no key at all — not even the
    /// name hash). Both skip the CIGAR 5′-position walk and
    /// the RG/CB/MC aux-tag extraction
    /// pass entirely; for a SAM-first sort that pass runs once per record in
    /// `ParseSamChunk` and would otherwise be pure waste. This changes only the
    /// discarded key, never the record bytes, so output is unchanged.
    /// (The full-key config `new_raw_no_cell` still pays the combined aux pass;
    /// name-hash-only is strictly less work.) All other first stages
    /// (group/dedup) need the full position/cell key, so they fall through to
    /// [`Self::bam_group_key_config`].
    ///
    /// Every arm below uses a DEFAULT `LibraryIndex`, never `from_header`:
    /// neither `name_hash_only` nor `no_key` reads `library_index` (see
    /// `fgumi_bam_io::key_and_umi_for_mode`, which the decode
    /// consumers — `DecodeRecords`, `DecodeFromRecords`, and
    /// `parse_sam_chunk_into_decoded` — call, and which for those modes never
    /// touches `library_index`), so resolving it from the header is pure waste
    /// for these stages — and `LibraryIndex::from_header` errors on a header
    /// with more than 65,535 distinct `@RG` libraries, a needless failure this
    /// avoids.
    fn source_group_key_config(&self) -> Result<fgumi_bam_io::GroupKeyConfig> {
        match self.spec.stages.first() {
            // The terminal BAM→FASTQ encode reads only the raw record and
            // touches no `GroupKey` field (not even `name_hash`), so it computes
            // no key at all — the cheapest decode. In the `fgumi fastq | aligner`
            // pipe every CPU-second saved here goes to the aligner. The
            // `GroupByMi` that feeds the consensus callers and the standalone
            // metrics stage likewise reads only the raw record (the `MI` tag),
            // so a full key — a CIGAR walk plus an RG/CB/MC aux-tag scan per
            // record — would be computed and thrown away.
            Some(Stage::Fastq | Stage::Simplex | Stage::Duplex | Stage::Codec | Stage::Metrics) => {
                Ok(fgumi_bam_io::GroupKeyConfig::no_key(fgumi_bam_io::LibraryIndex::default()))
            }
            Some(
                Stage::Correct
                | Stage::Sort
                | Stage::CopyUmi
                | Stage::Retag
                | Stage::Filter
                | Stage::Clip,
            ) => Ok(fgumi_bam_io::GroupKeyConfig::name_hash_only(
                fgumi_bam_io::LibraryIndex::default(),
            )),
            _ => self.bam_group_key_config(),
        }
    }

    /// Select the source-preamble batch cut ([`BatchCut`]) for the first stage.
    ///
    /// Returns [`BatchCut::Queryname`] when the first stage feeds a queryname
    /// grouper, so the cutter (`FindBamBoundaries` / `ReadSamChunks`) emits
    /// batches closed under queryname and the downstream grouper runs as the
    /// parallel [`AssembleTemplates`] map. Otherwise [`BatchCut::Record`], the
    /// default (one BGZF block / SAM chunk per batch, split only at record
    /// boundaries).
    ///
    /// Queryname-cut stages:
    /// - `Correct` — always groups by queryname before the correct step.
    /// - `Align` — always groups by queryname before the align-and-merge step.
    /// - `Realign` — likewise, before its align backend.
    /// - `Filter` in `--filter-by-template` mode — inserts a `GroupByQueryname`;
    ///   the per-record filter mode does not, so it stays `Record`.
    ///
    /// Zipper's paired-BAM source is cut in `add_source`'s `Paired` arm directly
    /// (both input chains group by queryname), not here — this helper only sees
    /// the single-source path.
    ///
    /// Note this is deliberately narrower than [`Self::source_group_key_config`]:
    /// `Sort`/`CopyUmi`/`Retag`/`Clip` use the cheap name-hash-only key and
    /// `Fastq` computes no key at all, but none group by queryname (sort computes
    /// its own keys, copy-umi/retag are per-record, clip uses its own template
    /// grouper, fastq is a per-record encode), so they keep the `Record` cut.
    ///
    /// [`BatchCut`]: crate::pipeline::steps::boundaries::state::BatchCut
    /// [`BatchCut::Queryname`]: crate::pipeline::steps::boundaries::state::BatchCut::Queryname
    /// [`BatchCut::Record`]: crate::pipeline::steps::boundaries::state::BatchCut::Record
    /// [`AssembleTemplates`]: crate::pipeline::steps::group::assemble::AssembleTemplates
    fn source_batch_cut(&self) -> crate::pipeline::steps::boundaries::state::BatchCut {
        use crate::pipeline::steps::boundaries::state::BatchCut;
        match self.spec.stages.first() {
            Some(Stage::Correct | Stage::Align | Stage::Realign) => BatchCut::Queryname,
            Some(Stage::Filter) => {
                let by_template =
                    self.spec.stage_opts.filter.as_ref().is_some_and(|f| f.filter_by_template);
                if by_template { BatchCut::Queryname } else { BatchCut::Record }
            }
            _ => BatchCut::Record,
        }
    }

    /// Coalescing target (bytes) for a [`BatchCut::Queryname`] source: absorb up
    /// to `blocks_per_batch` BGZF blocks (~64 KiB decompressed each) into one
    /// emitted batch before cutting at the next queryname boundary. This gives
    /// the `blocks_per_batch` tuning knob the batch geometry its name implies —
    /// without it a 1:1 cut would emit batches ~`blocks_per_batch`× smaller than
    /// the `Record` path. Shared by the BAM and SAM preambles.
    ///
    /// [`BatchCut::Queryname`]: crate::pipeline::steps::boundaries::state::BatchCut::Queryname
    fn queryname_min_emit_bytes(&self) -> usize {
        self.tuning.blocks_per_batch.saturating_mul(DECOMPRESSED_BLOCK_BYTES)
    }

    /// Finish a consensus stage's chain tail.
    ///
    /// The consensus step emits a record-aligned [`DecompressedBlock`]. For a
    /// [`StagePosition::Terminal`] consensus stage, that block IS the chain tail
    /// (`add_sink` wires `BgzfCompress → Write`); `chain_tail_kind` is set to
    /// [`ChainTailKind::SerializedBytes`] (the honest marker for "serialized
    /// bytes ready for sink"; nothing downstream of a terminal consensus reads
    /// it). For a
    /// [`StagePosition::Intermediate`] consensus stage, a downstream stage
    /// (e.g. filter) consumes records, so append the existing [`DecodeRecords`]
    /// step — consensus output is already record-aligned, so no
    /// `FindBamBoundaries`/`ParseBamRecords` is needed — yielding
    /// [`DecodedRecordBatch`].
    ///
    /// With a `--consensus::output` side output, an intermediate consensus
    /// stage first gets a `TeeConsensus` byte tee
    /// ([`build_tee_consensus_step`](crate::pipeline::steps::tee::build_tee_consensus_step))
    /// on the consensus step's branch 0, before `DecodeRecords`: the main
    /// branch passes the consensus block on unchanged, the side branch writes a
    /// copy of its bytes ([`Self::wire_stage_tee`]). That adds one budgeted
    /// edge to the main path, fixed-limit side queues (two for a BAM side
    /// output: the tee's branch B and `BgzfCompress`; three for CRAM: branch B,
    /// `CramPack` and `CramEncode`), and one copy of each in-flight consensus
    /// block. A terminal consensus stage never gets a tee:
    /// its output is `--output` (the validator rejects that side output).
    ///
    /// [`DecompressedBlock`]: crate::pipeline::steps::types::DecompressedBlock
    /// [`DecodedRecordBatch`]: crate::pipeline::steps::types::DecodedRecordBatch
    /// [`DecodeRecords`]: crate::pipeline::steps::parse::decode::DecodeRecords
    #[cfg(feature = "consensus")]
    fn finish_consensus_tail(
        &mut self,
        tail: (
            crate::pipeline::core::topology::StepIdx,
            crate::pipeline::core::topology::BranchIdx,
        ),
        position: StagePosition,
    ) -> Result<(
        crate::pipeline::core::topology::StepIdx,
        crate::pipeline::core::topology::BranchIdx,
    )> {
        match position {
            // terminal: tail is DecompressedBlock (serialized bytes) → SerializedBytes.
            StagePosition::Terminal => {
                self.chain_tail_kind = ChainTailKind::SerializedBytes;
                Ok(tail)
            }
            StagePosition::Intermediate => {
                use crate::pipeline::steps::parse::decode::DecodeRecords;
                use crate::pipeline::steps::tee::build_tee_consensus_step;
                let group_key_config = self.bam_group_key_config()?;
                // `--consensus::output`: tee the consensus blocks to the side
                // writer before they are decoded for the next stage.
                let spec: &ChainSpec = self.spec;
                let side_output =
                    spec.side_output(crate::pipeline::chains::SideBoundary::Consensus);
                let tail = match side_output {
                    Some(side) => {
                        // The side file takes `self.header` eagerly: the
                        // consensus caller installed its own header
                        // (`replace_header`) before finishing its tail, which
                        // also dropped any aligner handle.
                        debug_assert!(
                            self.pending_header_handle.is_none(),
                            "a consensus stage replaces the header before its tail is finished"
                        );
                        let tee = build_tee_consensus_step(self.tuning.per_step_byte_limit);
                        self.wire_stage_tee(tee, tail, side)?
                    }
                    None => tail,
                };
                // Consensus output is closed under queryname by construction: one
                // block per batch, molecule names (`<prefix>:<MI>`) never split
                // across blocks. Mark the decoded batches closed so a downstream
                // queryname grouper (e.g. filter --filter-by-template) can run as
                // the parallel `AssembleTemplates` map. The runtime flag must match
                // the `chain_tail_kind` claim below or `AssembleTemplates` fails
                // closed.
                let tail = self.pipeline.append_step(
                    DecodeRecords::new(group_key_config, self.tuning.per_step_byte_limit)
                        .with_closed_batches(true),
                    tail,
                );
                self.chain_tail_kind =
                    ChainTailKind::DecodedRecordBatch { closed_under_queryname: true };
                Ok(tail)
            }
        }
    }

    /// Wire the rejects fan-out branch (branch 1) of a 2-output consensus step
    /// to its writer ([`Self::wire_side_writer`]) with the **input** header,
    /// in input order — the PR #332 fan-out contract (rejects flow through the ordered
    /// serialize/compress stages, not a mutex side-channel).
    ///
    /// `consensus_pt` is the just-appended consensus step (branch 0 is its kept
    /// output, consumed by the caller); `label` names the command for error
    /// context. Shared by `add_simplex`/`add_duplex`/`add_codec`, whose
    /// rejects wiring is otherwise identical — only the consensus step's type
    /// (built inline by the caller) differs.
    #[cfg(feature = "consensus")]
    fn wire_consensus_rejects_branch(
        &mut self,
        consensus_pt: (StepIdx, BranchIdx),
        rejects_path: Option<&std::path::Path>,
        input_header: &Header,
        label: &'static str,
    ) -> Result<()> {
        let rejects_path = rejects_path
            .ok_or_else(|| anyhow!("rejects path unexpectedly None when track_rejects is set"))?;
        let writer = self.rejects_writer(rejects_path, input_header.clone(), label);
        self.wire_side_writer((consensus_pt.0, BranchIdx(1)), writer);
        Ok(())
    }

    /// The [`SideWriter`] of a rejects file: the eager `header`, the run's
    /// compression level, today's budgeted queues and sticky sink, and the
    /// error text `creating {label} rejects BAM {path}`.
    fn rejects_writer<'p>(
        &self,
        path: &'p std::path::Path,
        header: Header,
        label: &str,
    ) -> SideWriter<'p> {
        SideWriter {
            path,
            header: fgumi_pipeline_io::sink::write_bgzf::SinkHeader::Eager(Box::new(header)),
            compression_level: self.tuning.compression_level,
            level_flag: "--compression-level",
            description: rejects_description(label),
            stage_tee: false,
        }
    }

    /// Wire a side-output branch (rejects, or a stage tee's copy written as
    /// produced; a coordinate-sorted copy goes through [`Self::wire_side_sort`]
    /// instead) to its writer: `BgzfCompress → WriteBgzfFile` for a BAM name,
    /// created with the other side outputs at the end of the build (see
    /// [`Self::defer_output`]).
    /// With the `cram` feature, a `.cram` name gets the CRAM writer chain
    /// instead (`CramPack → CramEncode → CramWrite`, as `add_cram_sink` wires
    /// the primary output), so a `.cram` side output never holds BAM bytes.
    /// Either way the records arrive in input order with the writer's header.
    ///
    /// A stage tee's writer (`writer.stage_tee`) declares its queues
    /// [`FixedByteBounded`](crate::pipeline::core::queues::QueueSpec::FixedByteBounded)
    /// (outside the queue budget, each at `per_step_byte_limit`) and its
    /// writer non-sticky, so it takes no share of the budget and does not take
    /// the main output writer's sticky slot.
    fn wire_side_writer(&mut self, branch: (StepIdx, BranchIdx), writer: SideWriter<'_>) {
        use crate::pipeline::steps::bgzf::compress::BgzfCompress;
        use crate::pipeline::steps::sink::write_bgzf::WriteBgzfFile;

        #[cfg(feature = "cram")]
        if fgumi_bam_io::is_cram_path(writer.path) {
            self.wire_cram_side_writer(branch, writer);
            return;
        }
        let SideWriter { path, header, compression_level, level_flag: _, description, stage_tee } =
            writer;
        let (write, open) =
            WriteBgzfFile::deferred_from(path.to_path_buf(), header, compression_level);
        self.defer_output(description, open);
        let compress = BgzfCompress::new(compression_level, self.tuning.per_step_byte_limit, false)
            .with_fixed_output_limit(stage_tee);
        let compress_tail = self.pipeline.append_step(compress, branch);
        self.pipeline.append_step(write.with_sticky(!stage_tee), compress_tail);
    }

    /// Append a stage tee (`tee_step`, a two-output step) after `tail`: its
    /// branch 1 goes to a side writer for `side`, its branch 0 is returned as
    /// the new tail for the next stage. Used at the group boundary
    /// (`--group::output`, `TeeGroups`) and the consensus boundary
    /// (`--consensus::output`, `TeeConsensus`).
    ///
    /// The side output's header is the one `add_sink` would write if the chain
    /// stopped here: the aligner's runtime header with the transform pending
    /// at this boundary when an aligner runs upstream, else the build-time
    /// header. Both builder fields are cloned, never taken, so the main sink
    /// still gets them. A consensus tee always takes the build-time header:
    /// the consensus caller has replaced it, and dropped any aligner handle,
    /// by then.
    ///
    /// A coordinate-sorted side output (`side.order` is
    /// [`SideOrder::Coordinate`](crate::pipeline::chains::SideOrder::Coordinate),
    /// the grouped BAM only) goes through a side sort instead
    /// ([`Self::wire_side_sort`]), whose writer takes the same header with the
    /// coordinate sort-order rewrite.
    ///
    /// The side branch (the tee's branch 1 and everything after it) is
    /// outside the queue budget, but the tee's branch 0 is an ordinary
    /// budgeted edge: the main path gains one budgeted queue, so each
    /// main-path queue's share of `queue_memory_total` is slightly smaller
    /// than without the tee.
    ///
    /// # Errors
    ///
    /// As [`Self::wire_side_sort`] for a coordinate-sorted side output.
    fn wire_stage_tee<S: crate::pipeline::core::step::Step>(
        &mut self,
        tee_step: S,
        tail: (StepIdx, BranchIdx),
        side: &crate::pipeline::chains::SideOutput,
    ) -> Result<(StepIdx, BranchIdx)> {
        use crate::pipeline::chains::SideOrder;
        use fgumi_pipeline_io::sink::write_bgzf::SinkHeader;
        let description = format!("{} ({})", side.boundary.output_noun(), side.flag);
        let tee = self.pipeline.append_step(tee_step, tail);
        if side.order == SideOrder::Coordinate {
            log::info!(
                "Writing {description} to {}, coordinate-sorted{}",
                side.path.display(),
                match side.index() {
                    Some((_, sidecar)) => format!(", indexed at {}", sidecar.display()),
                    None => String::new(),
                }
            );
            self.wire_side_sort((tee.0, BranchIdx(1)), side, description)?;
            return Ok((tee.0, BranchIdx(0)));
        }
        log::info!("Writing {description} to {}", side.path.display());
        let header = match &self.pending_header_handle {
            Some(handle) => SinkHeader::Deferred {
                handle: handle.clone(),
                transform: self.pending_header_transform.clone(),
            },
            None => SinkHeader::Eager(Box::new(self.header.clone())),
        };
        let writer = SideWriter {
            path: &side.path,
            header,
            compression_level: side.compression_level,
            level_flag: side.level_flag,
            description,
            stage_tee: true,
        };
        self.wire_side_writer((tee.0, BranchIdx(1)), writer);
        Ok((tee.0, BranchIdx(0)))
    }

    /// The header of a coordinate-sorted side output: the one a stage tee
    /// would write here (the aligner's pending handle with its pending
    /// transform, both cloned, or the build-time header) with the coordinate
    /// sort-order rewrite composed on. A snapshot: the builder's header and
    /// pending transform are left as they are for the main path.
    ///
    /// # Errors
    ///
    /// When the eager rewrite fails.
    fn side_sort_header(&self) -> Result<OutputHeader> {
        let order = fgumi_sort::SortOrder::Coordinate;
        let rewrite = move |header: Header| -> std::io::Result<Header> {
            Ok(fgumi_sort::create_output_header(order, &header))
        };
        Ok(match &self.pending_header_handle {
            Some(handle) => OutputHeader::Pending {
                handle: handle.clone(),
                transform: Some(compose_header_transform(
                    self.pending_header_transform.clone(),
                    rewrite,
                )),
            },
            None => OutputHeader::Eager(Box::new(rewrite(self.header.clone())?)),
        })
    }

    /// The side sort of a coordinate-sorted side output: `branch` (a stage
    /// tee's copy of the serialized records) → `ParseBamRecords` → the sort
    /// core ([`Self::wire_sort_core`]) → its own sort sink
    /// ([`Self::wire_sort_sink`]) writing `side`, under the owner
    /// `group-output-sort`.
    ///
    /// The sort reads the bag's sort options (codec, spill level, temp
    /// directories, `--sort-stats`, `--max-temp-files`) and the chain's
    /// [`SortPlan`] and budget, sorts by coordinate, and declares every queue
    /// fixed-limit, its writer non-sticky and pool-scheduled. Its output is
    /// created with the other side outputs at the end of the build, indexed
    /// when `side` asks, at `side`'s compression level; its header is the one
    /// the tee would write (the aligner's pending header and transform,
    /// cloned, or the build-time header) with the coordinate sort-order
    /// rewrite composed on locally.
    ///
    /// It folds nothing into the builder: no refill hint, no drain-first
    /// flag, no stats slot, no header change. So the main path's scheduler,
    /// sticky owner, refill hints, header and queue limits are those of the
    /// same chain without it.
    ///
    /// # Errors
    ///
    /// When the chain has no sort options (the validator refuses such a spec
    /// first), the budget cannot be resolved, or the core or the writer cannot
    /// be built.
    fn wire_side_sort(
        &mut self,
        branch: (StepIdx, BranchIdx),
        side: &crate::pipeline::chains::SideOutput,
        description: String,
    ) -> Result<()> {
        use crate::pipeline::steps::parse::bam::ParseBamRecords;
        use fgumi_sort::SortOrder;

        let sort = self.spec.stage_opts.sort.clone().ok_or_else(|| {
            anyhow!(
                "{} with --group::output-order coordinate: the side sort needs sort options \
                 (--sort::*), and the chain has none",
                side.flag
            )
        })?;
        let plan = self.sort_plan().expect("the chain has sort options");
        let memory = self.sort_memory()?;
        let budget = self.sort_budget(memory)?;
        // A downstream sort of the chain's memory gate when another sort
        // shares the chain; else alone, with the full budget.
        let (gate, budget) = self.sort_gate_role(true, memory, budget);
        let order = SortOrder::Coordinate;
        let settings = SortSettings {
            owner: "group-output-sort",
            order,
            cell_tag: None,
            key_types: fgumi_sort::KeyTypesSpec::default(),
            temp_codec: sort.temp_codec,
            temp_compression: sort.temp_compression,
            max_temp_files: self.sort_temp_file_limit(sort.max_temp_files, true)?,
            tmp_dirs: sort.tmp_dirs.clone(),
            sort_stats: sort.sort_stats,
            budget,
            plan: plan.clone(),
            threads: self.spec.threading.num_threads(),
            io_detached: false,
            summary: false,
            spill_reads: self.spill_read_policy(),
            verify_crc: self.spec.verify_crc,
            byte_limit: self.tuning.per_step_byte_limit,
            diagnostics: self.sort_diagnostics(),
            fixed_queues: true,
            input_labels: None,
            gate,
            merge_notice: Some(format!(
                "Writing the coordinate-sorted {} {}: merging now that the group stage has \
                 finished",
                side.boundary.output_noun(),
                side.path.display()
            )),
        };
        #[cfg(test)]
        self.side_sort.probes.push(SortRoleProbe::of(&settings));
        self.note_io_detached(&settings);

        let parse = ParseBamRecords::new(settings.byte_limit)
            .with_phase_cap(plan.caps.phase1.clone())
            .with_fixed_output_limit(true);
        let tail = self.pipeline.append_step(parse, branch);
        let input = SortInput {
            tail,
            kind: ChainTailKind::RecordBatch,
            header: &self.header,
            runtime_header: self.pending_header_handle.clone(),
        };
        let core = Self::wire_sort_core(&self.pipeline, &input, &settings)?;

        let header = self.side_sort_header()?;
        let dest = OutputDest {
            path: side.path.clone(),
            cram_name: fgumi_bam_io::is_cram_path(&side.path).then(|| side.path.clone()),
            index: side.index(),
            header,
            compression_level: side.compression_level,
            level_flag: side.level_flag,
            creation: OutputCreation::Deferred { description },
        };
        // Fold nothing of the core into the builder: its refill hint,
        // drain-first flag and stats handles are dropped with it, and the
        // sink's tail is a leaf.
        self.wire_sort_sink(core, &settings, dest)?;
        Ok(())
    }

    /// The CRAM arm of [`Self::wire_side_writer`]. Like the primary CRAM
    /// sink, the file is created when the first block reaches `CramPack` (or
    /// its input drains), not at build time, so it is not in
    /// `created_outputs`: a build failure, or a run that fails before any
    /// record reaches the writer, leaves a
    /// pre-existing file of that name alone. A run that fails before the side
    /// branch drains leaves the file without its EOF container, which readers
    /// refuse as truncated; `CramWrite` finishes the file when its input
    /// drains, so a run that fails after that (downstream of the tee) can
    /// leave a complete file.
    #[cfg(feature = "cram")]
    fn wire_cram_side_writer(&mut self, branch: (StepIdx, BranchIdx), writer: SideWriter<'_>) {
        use fgumi_pipeline_io::sink::write_cram::{
            CramEncode, CramHeader, CramPack, CramSetup, CramWrite, FinisherSlot,
        };
        use fgumi_pipeline_io::types::DecompressedBlock;

        let SideWriter { path, header, compression_level, level_flag, description: _, stage_tee } =
            writer;
        // A runtime header can acquire mapped reads when its aligner runs, as
        // in `add_cram_sink`.
        let may_be_mapped = match &header {
            CramHeader::Eager(header) => !header.reference_sequences().is_empty(),
            CramHeader::Deferred { .. } => true,
        };
        let policy = fgumi_bam_io::CramOutputPolicy::with_level_flag(
            path,
            may_be_mapped,
            compression_level,
            level_flag,
        );
        let setup = CramSetup {
            path: path.to_path_buf(),
            display: path.to_path_buf(),
            header,
            reference: policy.reference,
            no_ref: policy.no_ref,
            file_id: policy.file_id,
            crai: None,
        };
        let finisher: FinisherSlot = Arc::default();
        let limit = self.tuning.per_step_byte_limit;
        let pack = CramPack::<DecompressedBlock>::new(setup, Arc::clone(&finisher), limit)
            .with_fixed_output_limit(stage_tee);
        let encode = CramEncode::new(limit).with_fixed_output_limit(stage_tee);
        let write = CramWrite::new(finisher).with_sticky(!stage_tee);
        let tail = self.pipeline.append_step(pack, branch);
        let tail = self.pipeline.append_step(encode, tail);
        self.pipeline.append_step(write, tail);
    }

    /// Whether the first stage is a per-record transform that reads no
    /// `GroupKey` field, so a BAM source can feed it the borrowed [`RecordBatch`]
    /// fast path (`ParseBamRecords`) instead of the owned `DecodedRecordBatch`
    /// decode (`DecodeRecords`), skipping the per-record heap allocation and the
    /// dead key computation.
    ///
    /// `Retag`, `CopyUmi`, and single-record `Filter` qualify.
    /// `--filter-by-template` is excluded: it inserts a `GroupByQueryname`
    /// grouper that reads `name_hash`, so it must keep the `DecodedRecordBatch`
    /// tail. Consulted only inside the BAM arm of [`Self::add_source`]; SAM
    /// source always keeps the `DecodedRecordBatch` path (its `ParseSamChunk`
    /// re-encode is a different, non-hot ingest).
    ///
    /// [`RecordBatch`]: crate::pipeline::steps::types::RecordBatch
    fn first_stage_uses_raw_record_fast_path(&self) -> bool {
        match self.spec.stages.first() {
            // `Retag` and `CopyUmi` are unconditionally per-record (no template mode).
            Some(Stage::Retag | Stage::CopyUmi) => true,
            Some(Stage::Filter) => {
                self.spec.stage_opts.filter.as_ref().is_some_and(|f| !f.filter_by_template)
            }
            _ => false,
        }
    }

    /// A BAM-record source's preamble after its front: the decode-free fast
    /// path when the first stage is a per-record transform that reads no
    /// `GroupKey` (ending at `ParseBamRecords`'s borrowed `RecordBatch`,
    /// skipping the per-record `DecodedRecord` allocation and the dead key
    /// computation), else the decode preamble. A sort-first chain is never on
    /// the fast path (`first_stage_uses_raw_record_fast_path` is false for it).
    fn append_record_preamble(
        &mut self,
        front: RecordFront,
        group_key_config: fgumi_bam_io::GroupKeyConfig,
    ) {
        if self.first_stage_uses_raw_record_fast_path() {
            // `group_key_config` is unused here (no `DecodeRecords`).
            let _ = group_key_config;
            let tail = self.build_bam_record_batch_preamble(front, self.header.clone(), None);
            self.current_tail = Some(tail);
            self.chain_tail_kind = ChainTailKind::RecordBatch;
        } else {
            let cut = self.source_batch_cut();
            let tail =
                self.build_bam_decode_preamble(front, self.header.clone(), group_key_config, cut);
            self.current_tail = Some(tail);
            self.chain_tail_kind = ChainTailKind::DecodedRecordBatch {
                closed_under_queryname: cut
                    == crate::pipeline::steps::boundaries::state::BatchCut::Queryname,
            };
        }
    }

    /// The start of a BAM-record preamble: record-aligned batches of framed BAM
    /// records, in order, as `DecompressedBlock`s cut by `cut`. BGZF input is
    /// `ReadBgzfBlocks → BgzfDecompress → FindBamBoundaries` (the boundary step
    /// strips the BAM header and re-cuts blocks at record ends). CRAM input
    /// (feature `cram`) is `ReadCramSlices → DecodeCramSlices`, decoded on the
    /// pool: each slice decodes to whole records with consecutive serials and no
    /// header, so it is already a record-aligned batch, and `FindBamBoundaries`
    /// is added only to coalesce under [`BatchCut::Queryname`].
    ///
    /// `decode_cap` caps `DecodeCramSlices` (a sort-first chain passes the
    /// sort's phase-1 cap); `None` leaves decoding unrestricted. A BGZF front
    /// ignores it: a sort-first BAM source takes the arena front instead.
    ///
    /// [`BatchCut::Queryname`]: crate::pipeline::steps::boundaries::state::BatchCut::Queryname
    fn append_record_front(
        &mut self,
        front: RecordFront,
        header: Header,
        cut: crate::pipeline::steps::boundaries::state::BatchCut,
        decode_cap: Option<Arc<fgumi_pipeline_core::PhaseCap>>,
    ) -> (crate::pipeline::core::topology::StepIdx, crate::pipeline::core::topology::BranchIdx)
    {
        use crate::pipeline::steps::bgzf::decompress::BgzfDecompress;
        use crate::pipeline::steps::boundaries::bam::FindBamBoundaries;
        use crate::pipeline::steps::source::read_bam::read_bam_from_reader;

        // Only the CRAM decode takes a cap.
        #[cfg(not(feature = "cram"))]
        drop(decode_cap);
        let limit = self.tuning.per_step_byte_limit;
        let (tail, boundaries) = match front {
            RecordFront::Bgzf(reader) => {
                let (read_step, _) =
                    read_bam_from_reader(reader, header, self.tuning.blocks_per_batch, limit);
                let tail = self.pipeline.append_source(read_step);
                // Honor the command's CRC-verification policy (`--check-crc` /
                // `--no-check-crc`, via `effective_check_crc`) so the chain's BAM
                // decode matches the non-chain path rather than always verifying.
                let tail = self
                    .pipeline
                    .append_step(BgzfDecompress::new_with_crc(limit, self.spec.verify_crc), tail);
                (tail, FindBamBoundaries::new(limit))
            }
            #[cfg(feature = "cram")]
            RecordFront::Cram(reader, label) => {
                use crate::pipeline::steps::boundaries::state::BatchCut;
                use fgumi_pipeline_io::source::read_cram::{
                    CramErrorContext, DecodeCramSlices, ReadCramSlices,
                };
                let _ = header;
                let context = CramErrorContext::from_global(&label);
                let read = ReadCramSlices::new(reader, limit, context.clone());
                let tail = self.pipeline.append_source(read);
                let decode = DecodeCramSlices::new(limit, context).with_phase_cap(decode_cap);
                let tail = self.pipeline.append_step(decode, tail);
                if cut == BatchCut::Record {
                    return tail;
                }
                (tail, FindBamBoundaries::new_no_header(limit))
            }
        };
        let boundaries = boundaries.with_cut(cut, self.queryname_min_emit_bytes());
        self.pipeline.append_step(boundaries, tail)
    }

    /// Append the BAM decode preamble: the record front
    /// ([`Self::append_record_front`], e.g.
    /// `ReadBgzfBlocks → BgzfDecompress → FindBamBoundaries`), then `DecodeRecords`.
    ///
    /// `cut` selects the boundary policy: [`BatchCut::Record`] (one block per
    /// batch, record-aligned) or [`BatchCut::Queryname`] (batches closed under
    /// queryname, coalesced to [`Self::queryname_min_emit_bytes`]). Under the
    /// queryname cut the emitted `DecodedRecordBatch` is marked closed
    /// (`DecodeRecords::with_closed_batches`), which lets the downstream grouper
    /// run as the parallel [`AssembleTemplates`] map. The caller is responsible
    /// for setting `chain_tail_kind`'s `closed_under_queryname` flag to match.
    ///
    /// [`BatchCut::Record`]: crate::pipeline::steps::boundaries::state::BatchCut::Record
    /// [`BatchCut::Queryname`]: crate::pipeline::steps::boundaries::state::BatchCut::Queryname
    /// [`AssembleTemplates`]: crate::pipeline::steps::group::assemble::AssembleTemplates
    fn build_bam_decode_preamble(
        &mut self,
        front: RecordFront,
        header: Header,
        group_key_config: fgumi_bam_io::GroupKeyConfig,
        cut: crate::pipeline::steps::boundaries::state::BatchCut,
    ) -> (crate::pipeline::core::topology::StepIdx, crate::pipeline::core::topology::BranchIdx)
    {
        use crate::pipeline::steps::boundaries::state::BatchCut;
        use crate::pipeline::steps::parse::decode::DecodeRecords;

        let tail = self.append_record_front(front, header, cut, None);
        self.pipeline.append_step(
            DecodeRecords::new(group_key_config, self.tuning.per_step_byte_limit)
                .with_closed_batches(cut == BatchCut::Queryname),
            tail,
        )
    }

    /// The decode-free BAM preamble: the record front
    /// ([`Self::append_record_front`], record cut), then `ParseBamRecords`,
    /// yielding a borrowed [`RecordBatch`] tail (no per-record `DecodedRecord`
    /// allocation, no `GroupKey`). Mirrors [`Self::build_bam_decode_preamble`]
    /// but ends in `ParseBamRecords` instead of `DecodeRecords`; used when
    /// [`Self::first_stage_uses_raw_record_fast_path`] holds, and for a CRAM
    /// source feeding a sort-first chain's record-input front.
    ///
    /// `ingest_cap` caps `ParseBamRecords` for either front and, for a CRAM
    /// front, `DecodeCramSlices` too (a sort-first chain passes the sort's
    /// phase-1 cap); `None` leaves both unrestricted. A BGZF front's
    /// `BgzfDecompress` is never capped here: a sort-first BAM source takes the
    /// arena front instead, so only `None` reaches this with a BGZF front.
    ///
    /// [`RecordBatch`]: crate::pipeline::steps::types::RecordBatch
    fn build_bam_record_batch_preamble(
        &mut self,
        front: RecordFront,
        header: Header,
        ingest_cap: Option<Arc<fgumi_pipeline_core::PhaseCap>>,
    ) -> (crate::pipeline::core::topology::StepIdx, crate::pipeline::core::topology::BranchIdx)
    {
        use crate::pipeline::steps::boundaries::state::BatchCut;
        use crate::pipeline::steps::parse::bam::ParseBamRecords;

        debug_assert!(
            ingest_cap.is_none() || !matches!(front, RecordFront::Bgzf(_)),
            "a capped BGZF front would leave BgzfDecompress uncapped"
        );
        // The parse is the same ingest as the decode, so it takes the same cap.
        let parse = ParseBamRecords::new(self.tuning.per_step_byte_limit)
            .with_phase_cap(ingest_cap.clone());
        let tail = self.append_record_front(front, header, BatchCut::Record, ingest_cap);
        self.pipeline.append_step(parse, tail)
    }

    /// Append the sort's chain-native input reads over `path`:
    /// `PlanInputReads` (the planner, reader-affine) → `PreadInputSlices` (the
    /// reads, on every pool worker but the reader's, under the phase-1 cap when
    /// `--sort-threads` was given) → `FrameBgzfBlocks` (the framer). Slices per
    /// fill are bounded by the clones that can read at once: the
    /// `ExcludeReader` hosts in the pool, within the phase-1 thread count.
    fn add_native_input(&mut self, native: &NativeInput) {
        use fgumi_pipeline_core::PoolPlacement;
        use fgumi_pipeline_io::pread::{InputLedger, PreadSlices, RequestSizeHist};
        use fgumi_pipeline_io::source::{FrameBgzfBlocks, PlanInputReads};

        let policy = Arc::clone(self.read_streams_policy.get_or_insert_with(|| {
            fgumi_bam_io::pread::ReadStreamsPolicy::from_flag(self.spec.read_streams)
        }));
        let SortPlan { pool, phases, caps } =
            self.sort_plan().expect("the native input path is chosen only for a sort-first chain");
        // A sort-first chain has no stage before the sort to raise the pool,
        // and the stages after it raise no floor, so the pool is final here.
        let num_threads = self.spec.threading.num_threads();
        debug_assert_eq!(
            pool,
            self.override_pipeline_threads.map_or(num_threads, |t| t.max(num_threads)),
            "the native input path is sized from the pool the chain runs"
        );
        // The runtime's `ExcludeReader` rule for this chain: the reader-affine
        // planner and framer are pinned to worker 0 (`Affinity::Reader`), and
        // the source runs on the pool, not a driver. Pinned against the built
        // pipeline's own placement plan by
        // `native_input_eligible_clones_match_the_planned_placement`.
        let eligible = fgumi_pipeline_core::runtime::parallel_hosts(
            PoolPlacement::ExcludeReader,
            Some(0),
            pool,
            None,
        )
        .clone_count()
        .min(phases.phase1);
        #[cfg(test)]
        {
            self.input_eligible_clones = Some(eligible);
        }
        let sort_stats = self.spec.stage_opts.sort.as_ref().is_some_and(|s| s.sort_stats);
        let hist = sort_stats.then(|| Arc::new(RequestSizeHist::default()));
        self.input_slice_hist.clone_from(&hist);
        let byte_limit = self.tuning.per_step_byte_limit;
        let ledger = Arc::new(InputLedger::default());
        let plan = PlanInputReads::from_source(
            Arc::clone(&native.file) as Arc<dyn fgumi_bam_io::pread::PositionalSource>,
            native.len,
            policy,
            Arc::clone(&ledger),
            eligible,
            byte_limit,
        );
        let mut pread = PreadSlices::input(
            fgumi_bam_io::pread::SliceBufferPool::new(2 * pool + 8),
            Arc::clone(&ledger),
            byte_limit,
        )
        .with_step_cap(caps.phase1.map(fgumi_pipeline_core::StepCap::from));
        if let Some(h) = hist {
            pread = pread.with_hist(h);
        }
        let t = self.pipeline.append_source(plan);
        let t = self.pipeline.append_step(pread, t);
        let t = self.pipeline.append_step(FrameBgzfBlocks::new(ledger, byte_limit), t);
        self.current_tail = Some(t);
    }

    /// Append the steps that convert a multi-input sort's records and rename their
    /// IDs on the pool, up to the tagged blocks its arena front reads. They are sort ingest, so the
    /// parallel ones share the phase-1 cap, and their memory comes out of the
    /// sort's budget ([`Self::input_lane_memory`]).
    fn append_input_lane(
        &mut self,
        lane: InputLane,
        has_cram: bool,
    ) -> Result<(StepIdx, BranchIdx)> {
        let budget = sort_budget_net_of_read_buffer(self.sort_memory()?, self.read_buffer)?;
        let memory = input_lane::lane_memory(budget, has_cram);
        self.input_lane_memory = memory;
        let cap = self.sort_plan().and_then(|plan| plan.caps.phase1);
        log::info!(
            "Converting inputs or renaming their IDs takes {} of the sort's memory while reading, \
             leaving {} for the sort buffer",
            bytesize::ByteSize(memory as u64),
            bytesize::ByteSize((budget - memory) as u64)
        );
        // An upper bound, so that a corrupt length is refused before its bytes
        // are gathered. The arena front makes the final decision.
        let max_record = fgumi_pipeline_io::sort::arena_segment_size(budget - memory);
        let InputLaneSteps { read, decode, cut, frame, emit } =
            lane.into_steps(memory, max_record, self.tuning.per_step_byte_limit, cap.as_ref());
        let tail = self.pipeline.append_source(read);
        let tail = self.pipeline.append_step(decode, tail);
        let tail = self.pipeline.append_step(cut, tail);
        let tail = self.pipeline.append_step(frame, tail);
        Ok(self.pipeline.append_step(emit, tail))
    }

    /// The sort's `--max-memory`, resolved once: reading the host's memory is not
    /// free, and an `auto` budget may warn.
    fn sort_memory(&mut self) -> Result<usize> {
        if let Some(bytes) = self.sort_memory {
            return Ok(bytes);
        }
        let threads = self
            .sort_plan()
            .ok_or_else(|| anyhow!("the chain has no sort stage"))?
            .phases
            .memory_budget_threads();
        let sort = self.spec.stage_opts.sort.as_ref().expect("sort_plan checked the options");
        let bytes = crate::commands::common::resolve_memory_budget(
            sort.max_memory,
            sort.memory_reserve,
            threads,
            sort.memory_per_thread,
        )?;
        self.sort_memory = Some(bytes);
        Ok(bytes)
    }

    /// The sort's per-phase counts and caps, resolved once from the spec —
    /// `--threads`, the chain's worker floor ([`chain_worker_floor`]) and the
    /// sort overrides — and cached, so a step wired before `add_sort` (the
    /// sort-first SAM parse) and the steps `add_sort` wires share the same
    /// counters. A cap exists only for an explicit override (`--sort-threads`
    /// for phase 1, `--merge-threads` for phase 2); an unset flag creates none,
    /// so no step is capped, none reports a cap, and nothing takes a permit.
    /// `None` when the chain has no sort options (a sort stage, or a
    /// coordinate-sorted side output's side sort, needs them).
    fn sort_plan(&mut self) -> Option<SortPlan> {
        if self.sort_plan.is_none() {
            let sort = self.spec.stage_opts.sort.as_ref()?;
            let threads = self.spec.threading.num_threads();
            let pool = threads.max(chain_worker_floor(&self.spec.stages, self.chain_aligner()));
            let phases = crate::commands::common::PhaseThreads::resolve_in_pool(
                threads,
                pool,
                sort.sort_threads,
                sort.merge_threads,
            );
            let caps = SortCaps {
                phase1: sort
                    .sort_threads
                    .is_some()
                    .then(|| fgumi_pipeline_core::PhaseCap::new("sort-phase1", phases.phase1)),
                phase2: sort
                    .merge_threads
                    .is_some()
                    .then(|| fgumi_pipeline_core::PhaseCap::new("sort-phase2", phases.phase2)),
            };
            self.sort_plan = Some(SortPlan { pool, phases, caps });
        }
        self.sort_plan.clone()
    }

    /// Append the 2-step SAM parse preamble:
    /// `ReadSamChunks → ParseSamChunk`.
    ///
    /// `cut` selects the boundary policy (see [`Self::build_bam_decode_preamble`]).
    /// Under [`BatchCut::Queryname`] the chunker is
    /// [`ReadSamChunks::new_queryname_cut`] and `ParseSamChunk` marks its output
    /// closed.
    ///
    /// [`BatchCut::Queryname`]: crate::pipeline::steps::boundaries::state::BatchCut::Queryname
    /// [`ReadSamChunks::new_queryname_cut`]: crate::pipeline::steps::source::read_sam_chunks::ReadSamChunks::new_queryname_cut
    fn build_sam_parse_preamble(
        &mut self,
        buf: Box<dyn std::io::BufRead + Send>,
        header: Header,
        group_key_config: fgumi_bam_io::GroupKeyConfig,
        cut: crate::pipeline::steps::boundaries::state::BatchCut,
        parse_cap: Option<Arc<fgumi_pipeline_core::PhaseCap>>,
    ) -> (crate::pipeline::core::topology::StepIdx, crate::pipeline::core::topology::BranchIdx)
    {
        use crate::pipeline::steps::boundaries::state::BatchCut;
        use crate::pipeline::steps::parse::sam::ParseSamChunk;
        use crate::pipeline::steps::source::read_sam_chunks::{
            DEFAULT_SAM_CHUNK_BYTES, ReadSamChunks,
        };

        let closed = cut == BatchCut::Queryname;
        let read_step = if closed {
            ReadSamChunks::new_queryname_cut(
                buf,
                DEFAULT_SAM_CHUNK_BYTES,
                self.tuning.per_step_byte_limit,
                self.queryname_min_emit_bytes(),
            )
        } else {
            ReadSamChunks::new(buf, DEFAULT_SAM_CHUNK_BYTES, self.tuning.per_step_byte_limit)
        };
        // Capped only when this parse is sort ingest (sort-first chain) under
        // an explicit `--sort-threads`.
        let parse_step =
            ParseSamChunk::new(Arc::new(header), group_key_config, self.tuning.per_step_byte_limit)
                .with_closed_batches(closed)
                .with_phase_cap(parse_cap);
        let tail = self.pipeline.append_source(read_step);
        self.pipeline.append_step(parse_step, tail)
    }

    /// Append the queryname grouper for a `DecodedRecordBatch` tail, choosing the
    /// implementation from the tail's closure flag:
    ///
    /// - closed under queryname → [`AssembleTemplates`] (a `Parallel` map, one
    ///   `BamTemplateBatch` per input batch; no serial feeder);
    /// - not closed → the serial [`GroupByQueryname`], pinned to a single worker
    ///   (`Affinity::Worker(1)`, clamped for `--threads 1`) so the surplus
    ///   workers skip probing it every idle pass (the Layer-1 oversubscription
    ///   fix). Worker 1 avoids worker 0, which hosts the sticky reader source.
    ///
    /// Both emit `OrderedBytesSingle<BamTemplateBatch>`, so downstream wiring is
    /// identical. The caller must have already set `chain_tail_kind` to a
    /// `DecodedRecordBatch` variant; the returned tail is `BamTemplateBatch` and
    /// the caller updates `chain_tail_kind` accordingly.
    ///
    /// [`AssembleTemplates`]: crate::pipeline::steps::group::assemble::AssembleTemplates
    /// [`GroupByQueryname`]: crate::pipeline::steps::group::queryname::GroupByQueryname
    fn append_queryname_grouper(
        &mut self,
        tail: (
            crate::pipeline::core::topology::StepIdx,
            crate::pipeline::core::topology::BranchIdx,
        ),
    ) -> (crate::pipeline::core::topology::StepIdx, crate::pipeline::core::topology::BranchIdx)
    {
        let closed = matches!(
            self.chain_tail_kind,
            ChainTailKind::DecodedRecordBatch { closed_under_queryname: true }
        );
        if closed {
            use crate::pipeline::steps::group::assemble::AssembleTemplates;
            self.pipeline.append_step(AssembleTemplates::new(self.tuning.per_step_byte_limit), tail)
        } else {
            use crate::pipeline::core::step::Affinity;
            use crate::pipeline::steps::group::queryname::GroupByQueryname;
            let num_threads = self.spec.threading.num_threads();
            let pin = Affinity::Worker(1.min(num_threads.saturating_sub(1)));
            self.pipeline.append_step(
                GroupByQueryname::new(self.tuning.per_step_byte_limit).with_affinity(pin),
                tail,
            )
        }
    }

    /// Dispatch by `Stage` variant to the per-stage internal builder.
    ///
    /// `position` controls whether the stage appends a serialise-to-bytes step
    /// (Terminal) or leaves its native typed output on the chain tail
    /// (Intermediate). See [`StagePosition`] for the contract.
    ///
    /// # Errors
    ///
    /// Returns errors from step construction or pipeline building.
    pub fn add_stage(&mut self, stage: Stage, position: StagePosition) -> Result<()> {
        match stage {
            Stage::Dedup => self.add_dedup(position),
            Stage::Filter => self.add_filter(position),
            Stage::Retag => self.add_retag(position),
            Stage::Clip => self.add_clip(position),
            Stage::Sort => self.add_sort(position),
            Stage::Group => self.add_group(position),
            Stage::Simplex => self.add_simplex(position),
            Stage::Duplex => self.add_duplex(position),
            Stage::Codec => self.add_codec(position),
            Stage::CopyUmi => self.add_copy_umi(position),
            Stage::Correct => self.add_correct(position),
            Stage::Zipper => self.add_zipper(position),
            Stage::Align => self.add_align(position),
            Stage::Realign => self.add_realign(position),
            Stage::Extract => self.add_extract(position),
            Stage::Fastq => self.add_fastq(position),
            Stage::Metrics => self.add_metrics(position),
            Stage::Downsample => {
                Err(anyhow!("Stage::Downsample is out of scope — not on the typed-step pipeline"))
            }
        }
    }

    /// Add the terminal BAM → FASTQ encode stage.
    ///
    /// Consumes the `DecodedRecordBatch` tail from the BAM source preamble.
    /// For a single-output sink, appends the `Parallel` FASTQ-encode step
    /// (pool-spread), leaving a `DecompressedBlock` byte tail for `add_sink`
    /// to route to a raw writer (optionally through `BgzfCompress` for
    /// `.gz`/`.bgz` output). For a `SinkSpec::FastqPaired` sink, appends the
    /// 3-output `Process3` encode step and wires branch b (R2) to `out2` and
    /// branch c (other) to `out0`/stdout in-method (mirroring how
    /// `add_filter`/`wire_consensus_rejects_branch` wire secondary branches),
    /// leaving branch a (R1) as `current_tail` for `add_sink` to route to
    /// `out1`.
    fn add_fastq(&mut self, position: StagePosition) -> Result<()> {
        use std::sync::atomic::AtomicU64;

        use crate::commands::fastq::UnalignedReadFormat;
        use crate::logging::OperationTimer;
        use crate::pipeline::chains::commands::fastq::{
            FastqFinalizeHook, build_fastq_encode_step, build_fastq_paired_encode_step,
        };
        use crate::pipeline::core::topology::BranchIdx;

        debug_assert_eq!(position, StagePosition::Terminal, "Stage::Fastq is always terminal");

        let opts = self
            .spec
            .stage_opts
            .fastq
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Fastq options missing from StageOptionsBag"))?;

        let tail = self.current_tail.expect("add_fastq called before add_source");
        if matches!(self.spec.sink, SinkSpec::FastqPaired { .. })
            && opts.format == UnalignedReadFormat::Sam
        {
            bail!("unaligned SAM output does not support split R1/R2/other outputs");
        }
        let timer = OperationTimer::new(&format!("Converting BAM to {}", opts.format.label()));
        let records_written = Arc::new(AtomicU64::new(0));

        if let SinkSpec::FastqPaired { out2, out0, .. } = &self.spec.sink {
            let out2 = out2.clone();
            let out0 = out0.clone();
            let step = build_fastq_paired_encode_step(
                Arc::new(opts.clone()),
                self.tuning.per_step_byte_limit,
                Arc::clone(&records_written),
            );
            let process_tail = self.pipeline.append_step(step, tail);
            // Branch 1 = R2 → out2; branch 2 = "other" → out0 (or stdout via `-`).
            self.wire_fastq_output((process_tail.0, BranchIdx(1)), &out2)?;
            let out0_path = out0.unwrap_or_else(|| std::path::PathBuf::from("-"));
            self.wire_fastq_output((process_tail.0, BranchIdx(2)), &out0_path)?;
            // Branch 0 = R1 → current_tail for add_sink → out1.
            self.current_tail = Some(process_tail);
        } else {
            let step = build_fastq_encode_step(
                Arc::new(opts.clone()),
                self.tuning.per_step_byte_limit,
                Arc::clone(&records_written),
            );
            self.current_tail = Some(self.pipeline.append_step(step, tail));
        }
        self.chain_tail_kind = ChainTailKind::SerializedBytes;

        let format = opts.format;
        // Success-only: the hook logs that the stage completed.
        self.finalize_on_success.push(Box::new(FastqFinalizeHook {
            records_written,
            timer,
            format,
        }));
        Ok(())
    }

    /// Queue a side-output sink's file creation for [`Self::open_deferred_outputs`].
    /// `description` names the file in the error if it cannot be created
    /// (`creating {description} {path}: ...`).
    fn defer_output(
        &mut self,
        description: String,
        open: crate::pipeline::steps::sink::write_bgzf::DeferredOpen,
    ) {
        self.deferred_outputs.push((description, open));
    }

    /// Create every side output queued while stages were added, recording
    /// each in `created_outputs` so a later failure removes it along with the
    /// main output.
    ///
    /// # Errors
    ///
    /// Returns the first file that cannot be created, naming it by its
    /// description and path.
    ///
    /// Takes the two fields rather than `&mut self` because [`Self::build`]
    /// calls it after moving `pipeline` out of the builder.
    fn open_deferred_outputs(
        deferred: &mut Vec<(String, crate::pipeline::steps::sink::write_bgzf::DeferredOpen)>,
        created: &mut CreatedOutputs,
    ) -> Result<()> {
        for (description, open) in std::mem::take(deferred) {
            // Each open creates (truncates) its file: stop at a termination
            // request that arrived during an earlier one.
            crate::termination::check()?;
            let path = open.path().to_path_buf();
            // Record the file as soon as it exists, before its header is
            // written, so a failed header write still removes it; a file that
            // could not be created is never recorded, so a pre-existing one of
            // that name is left alone.
            open.open_then(|p| created.record(p))
                .map_err(|e| anyhow!("creating {description} {}: {e}", path.display()))?;
        }
        Ok(())
    }

    /// Wire the CRAM sink (`CramPack → CramEncode → CramWrite`) after `tail`,
    /// writing `dest`, fed by `feed` and placed as `placement` says (with
    /// `placement.fixed_queues`, `CramPack` and `CramEncode` declare
    /// fixed-limit queues; `placement.sticky` is `CramWrite`'s). Returns the
    /// writer's tail. `dest.creation` changes nothing here: `CramPack` creates
    /// the file when its first block arrives (or its input drains), for the
    /// main output and a side output alike.
    #[cfg(feature = "cram")]
    fn add_cram_sink(
        &mut self,
        tail: (StepIdx, BranchIdx),
        feed: WriterFeed,
        placement: WriterPlacement,
        dest: OutputDest,
    ) -> (StepIdx, BranchIdx) {
        use fgumi_pipeline_io::output_compress::OutputBlock;
        use fgumi_pipeline_io::sink::write_cram::{
            CramEncode, CramHeader, CramPack, CramSetup, CramWrite, FinisherSlot,
        };
        use fgumi_pipeline_io::types::DecompressedBlock;

        let OutputDest {
            path: output_path,
            cram_name,
            index,
            header,
            compression_level,
            level_flag,
            creation: _,
        } = dest;
        // The name the user asked for: `output_path` may be a staged temporary.
        let shown_path = cram_name.expect("add_cram_sink on a CRAM sink");
        // A deferred header can acquire mapped reads when its aligner runs.
        let may_be_mapped = match &header {
            OutputHeader::Pending { .. } => true,
            OutputHeader::Eager(header) => !header.reference_sequences().is_empty(),
        };
        let policy = fgumi_bam_io::CramOutputPolicy::with_level_flag(
            &shown_path,
            may_be_mapped,
            compression_level,
            level_flag,
        );
        let header = match header {
            OutputHeader::Pending { handle, transform } => {
                CramHeader::Deferred { handle, transform }
            }
            OutputHeader::Eager(header) => CramHeader::Eager(header),
        };
        let crai = index.map(|(_, sidecar)| sidecar);
        #[cfg(test)]
        step_settings::record("CramPack", || {
            format!(
                "level={compression_level} may_be_mapped={may_be_mapped} crai={} detached={}",
                crai.is_some(),
                placement.detached
            )
        });
        let setup = CramSetup {
            path: output_path,
            display: shown_path,
            header,
            reference: policy.reference,
            no_ref: policy.no_ref,
            file_id: policy.file_id,
            crai,
        };
        let finisher: FinisherSlot = Arc::default();
        let limit = self.tuning.per_step_byte_limit;
        let cap = placement.phase_cap;

        let tail = match feed {
            WriterFeed::SortBlocks { depth, .. } => {
                // A sort's merge compresses no block for a CRAM output
                // (`OutputDest::merge_compression`), so every block arrives raw.
                let pack = CramPack::<OutputBlock>::new(setup, Arc::clone(&finisher), limit)
                    .with_output_depth(depth)
                    .with_fixed_output_limit(placement.fixed_queues);
                #[cfg(test)]
                {
                    self.output_writer_depth = pack.output_depth_for_test().cloned();
                }
                self.pipeline.append_step(pack, tail)
            }
            WriterFeed::Bytes => {
                let pack = CramPack::<DecompressedBlock>::new(setup, Arc::clone(&finisher), limit)
                    .with_fixed_output_limit(placement.fixed_queues);
                self.pipeline.append_step(pack, tail)
            }
        };
        let encode = CramEncode::new(limit)
            .with_phase_cap(cap)
            .with_fixed_output_limit(placement.fixed_queues);
        let tail = self.pipeline.append_step(encode, tail);
        // Not recorded in `created_outputs`: unlike the BAM sink, nothing is
        // created at build time (`CramPack` creates the file when its first
        // block arrives or its input drains), so
        // a build failure must not remove a pre-existing file of that name.
        let write = CramWrite::new(finisher).with_sticky(placement.sticky);
        let write = if placement.detached {
            use crate::pipeline::core::step::DetachedGroup;
            use crate::pipeline::steps::sort::SORT_IO_GROUP;
            write.with_detached(DetachedGroup::Shared(SORT_IO_GROUP))
        } else {
            write
        };
        self.pipeline.append_step(write, tail)
    }

    /// Refuse a `.bai` the output header cannot be indexed into (a reference
    /// longer than 2^29 bp) as soon as the header is known, before any stage
    /// creates state (a sort's temp directories) or the sink creates the
    /// output.
    ///
    /// Only for a chain whose sink writes the source header carried through:
    /// the standalone sort ([`ChainSpec::is_sort_terminal`]), which changes only
    /// `@HD SO` and `@PG`, with an eager header. Any other chain may replace its
    /// header (a consensus stage drops `@SQ`) or resolve it at run time (an
    /// aligner), so its source header is not the one indexed; it is left to
    /// the sink, which checks the header it writes when the index is
    /// requested of it ([`Self::wire_output_writer`]).
    ///
    /// # Errors
    ///
    /// [`fgumi_bam_io::BaiReferenceTooLong`] for such a header.
    pub(crate) fn check_bai_addressable(&self) -> Result<()> {
        let carries_source_header =
            self.spec.is_sort_terminal() && self.pending_header_handle.is_none();
        if carries_source_header
            && let Some((crate::pipeline::chains::sink_spec::IndexKind::Bai, _)) =
                self.spec.sink.index()
        {
            fgumi_bam_io::ensure_bai_addressable(&self.header, self.spec.sink.output_path())?;
        }
        Ok(())
    }

    /// Add the output sink step(s) to the pipeline.
    ///
    /// Appends `BgzfCompress` + `WriteBgzfFile` (or the CRAM chain) through
    /// `wire_output_writer`, fed serialized bytes (`WriterFeed::Bytes`), with
    /// no phase cap and a pool-scheduled writer, writing the chain's main
    /// output (`main_output_dest`: `spec.sink`'s path and the output
    /// header from `self.header`, or the aligner's pending header). A chain
    /// that ends in a terminal sort has its writer already (the sort sink,
    /// `wire_sort_sink`), so `add_sink` adds no step after it
    /// (`ChainTailKind::Written`). Either way it then creates the BAM file of
    /// every writer wired (`open_wired_outputs`): a writer creates no file
    /// when wired, so a terminal sort leaves an existing output alone until
    /// the chain build's post-stage termination check has passed. FASTQ and
    /// no-output sinks have their own
    /// paths. For `SinkSpec::BamWithIndex`, also builds `BgzfCompress` with inline
    /// indexing enabled and requests
    /// [`WriteBgzfFile::with_bai_index_from_header`](crate::pipeline::steps::sink::write_bgzf::WriteBgzfFile::with_bai_index_from_header)
    /// on the sink, so the `.bai` sidecar is produced as the BAM is written
    /// rather than by a post-pipeline re-read.
    ///
    /// # Errors
    ///
    /// Returns errors from sink step construction (e.g., cannot create output
    /// file), or if `SinkSpec::BamWithIndex` targets stdout or a chain with a
    /// deferred (not-yet-resolved) header — inline indexing requires an eager
    /// header, since it needs a fixed starting compressed-byte offset.
    ///
    /// # Panics
    ///
    /// Panics if called before [`Self::add_source`].
    pub fn add_sink(&mut self) -> Result<()> {
        // FASTQ sinks write raw bytes (no BAM header, no BGZF EOF) via a
        // dedicated writer, optionally through `BgzfCompress` for `.gz`/`.bgz`.
        if let SinkSpec::Fastq(path) = &self.spec.sink {
            let path = path.clone();
            return self.add_fastq_sink(&path);
        }
        if let SinkSpec::FastqPaired { out1, .. } = &self.spec.sink {
            let out1 = out1.clone();
            // Branches b (R2) and c (other) were wired in add_fastq; branch a
            // (R1) is current_tail here.
            let tail = self.current_tail.expect("add_sink called before add_source");
            return self.wire_fastq_output(tail, &out1);
        }

        // A no-output chain (the metrics stage) terminates at its own
        // `Outputs = ()` sink step, so there is nothing to wire here. The
        // cross-stage validator guarantees `SinkSpec::None` only pairs with a
        // `Stage::Metrics` terminal.
        if matches!(self.spec.sink, SinkSpec::None) {
            return Ok(());
        }

        // A terminal sort wired its own writer (`wire_sort_sink`): create
        // its file now.
        if self.chain_tail_kind == ChainTailKind::Written {
            return self.open_wired_outputs();
        }

        let tail = self.current_tail.expect("add_sink called before add_source");
        let dest = self.main_output_dest();
        let tail = self.wire_output_writer(
            tail,
            WriterFeed::Bytes,
            WriterPlacement::main_on_pool(),
            dest,
        )?;
        self.current_tail = Some(tail);
        self.open_wired_outputs()
    }

    /// Create (truncate) the BAM file of every output writer wired so far
    /// (`wire_output_writer`), in wiring order, writing each eager header (and
    /// starting each inline `.bai` after it), and record each in
    /// `created_outputs` as soon as it exists, before its header is written,
    /// so a later build failure, or an open that fails after creating the file
    /// (a header write, or an inline index whose sidecar turns out to be the
    /// file), removes it.
    ///
    /// # Errors
    ///
    /// A termination request pending before a file is created (that file and
    /// every later one stay untouched), or the first file that cannot be
    /// created, whose header cannot be written, or whose inline index is
    /// refused at the open, prefixed with the constructor that used to open it
    /// (`WriteBgzfFile::new`, or `WriteBgzfFile::new_with_handle` for a
    /// runtime header).
    fn open_wired_outputs(&mut self) -> Result<()> {
        for UnopenedOutput { open, constructor } in std::mem::take(&mut self.unopened_outputs) {
            // Each open creates (truncates) its file: stop at a termination
            // request that arrived during an earlier one.
            crate::termination::check()?;
            // Record the file as soon as it exists, before its header is
            // written, so a failed open still removes it.
            let created = &mut self.created_outputs;
            open.open_then(|p| created.record(p)).map_err(|e| anyhow!("{constructor}: {e}"))?;
        }
        Ok(())
    }

    /// The diagnostic environment overrides a sort is wired with: the
    /// process environment's, as it is now (in test builds, unless the test
    /// set `sort_diagnostics_override`).
    // Only test builds read `self` (the override).
    #[cfg_attr(not(test), allow(clippy::unused_self))]
    fn sort_diagnostics(&self) -> SortDiagnostics {
        #[cfg(test)]
        if let Some(diagnostics) = &self.sort_diagnostics_override {
            return diagnostics.clone();
        }
        SortDiagnostics::from_env()
    }

    /// The chain's main output: `spec.sink`'s path, CRAM name and index, the
    /// run's compression level, and the aligner's pending header and header
    /// transform (taken) or else the build-time header `self.header`.
    fn main_output_dest(&mut self) -> OutputDest {
        let header = match self.pending_header_handle.take() {
            Some(handle) => {
                OutputHeader::Pending { handle, transform: self.pending_header_transform.take() }
            }
            None => OutputHeader::Eager(Box::new(self.header.clone())),
        };
        OutputDest {
            path: self.spec.sink.output_path().clone(),
            cram_name: self.spec.sink.cram_name().map(std::path::Path::to_path_buf),
            index: self.spec.sink.index(),
            header,
            compression_level: self.tuning.compression_level,
            level_flag: "--compression-level",
            creation: OutputCreation::Now,
        }
    }

    /// Wire an output writer after `tail` and return its tail: `BgzfCompress
    /// → WriteBgzfFile` (with the inline BAI indexer when `dest` has a `.bai`
    /// index), or the CRAM chain when `dest` is a CRAM output. `feed` says what
    /// reaches it (serialized bytes, or a terminal sort's output blocks with
    /// the compression settings its merge used), `placement` the compressor's
    /// phase cap, whether the writer runs on the sort's I/O driver, whether it
    /// is sticky and whether its queues are fixed-limit, and `dest` the file,
    /// its index, its header, the compression level and when the file is
    /// created. Reads nothing of `spec.sink` or the builder's header state.
    ///
    /// [`OutputCreation::Now`] (the main output) queues the BAM for
    /// [`Self::add_sink`] to create (`open_wired_outputs`), after the chain
    /// build's post-stage termination check, and requests its index with
    /// `WriteBgzfFile::with_bai_index_from_header` on a resolved header.
    /// [`OutputCreation::Deferred`] (a side output) queues the file's
    /// creation with the other side outputs ([`Self::defer_output`]) and
    /// requests its index with `WriteBgzfFile::with_bai_index_from_header`,
    /// which also takes a header that resolves at run time.
    ///
    /// # Errors
    ///
    /// As [`Self::add_sink`]; also when a sort's output blocks arrive with
    /// compression settings other than `dest`'s
    /// ([`OutputDest::merge_compression`]), or at the BAM writer without any,
    /// or when a deferred output cannot carry its index (stdout, a non-regular
    /// file, a sidecar that is the output).
    // The `step_settings` records (test builds only) take it past the limit.
    #[allow(clippy::too_many_lines)]
    fn wire_output_writer(
        &mut self,
        tail: (StepIdx, BranchIdx),
        feed: WriterFeed,
        placement: WriterPlacement,
        dest: OutputDest,
    ) -> Result<(StepIdx, BranchIdx)> {
        use crate::pipeline::steps::bgzf::compress::BgzfCompress;
        use crate::pipeline::steps::sink::write_bgzf::WriteBgzfFile;
        use fgumi_pipeline_io::output_compress::OutputBlock;
        use fgumi_pipeline_io::sink::write_bgzf::SinkHeader;

        let output_path = dest.path.as_path();

        // A sort's merge passes through the blocks it compressed itself: they
        // must be compressed as this output's own compressor would (its level,
        // with the `.bai` manifests when it is indexed), and not at all for
        // CRAM, which packs raw records.
        if let WriterFeed::SortBlocks { compression, .. } = &feed {
            let wanted = dest.merge_compression();
            ensure!(
                *compression == wanted,
                "a sort's merge compresses its output blocks with {compression:?}, but {} \
                 needs {wanted:?}",
                output_path.display()
            );
        }

        // `SinkSpec::BamWithIndex` selects the inline BAI indexer: `BgzfCompress`
        // emits a `BamIndexManifest` alongside each block it produces, and
        // `WriteBgzfFile::with_bai_index_from_header` joins those manifests against its own
        // cumulative compressed offset as it writes, building the `.bai`
        // in-band rather than re-reading the finished BAM afterward.
        let index = dest.index.clone();
        let want_index = index.is_some();
        if let Some((kind, _)) = &index {
            let index_kind = kind.name();
            ensure!(
                !fgumi_bam_io::is_stdout_path(output_path),
                "--write-index cannot target stdout"
            );
            // A deferred output's index reads the header when it resolves
            // (`with_bai_index_from_header`); CRAM's `.crai` is built by
            // `CramWrite` from the header `CramPack` resolves.
            ensure!(
                matches!(dest.creation, OutputCreation::Deferred { .. })
                    || matches!(dest.header, OutputHeader::Eager(_)),
                "inline {index_kind} indexing requires a resolved (non-deferred) header"
            );
            // The inline BAI indexer (`WriteBgzfFile::with_bai_index_from_header`) position-bins
            // records purely by arrival order and does not itself verify sort order
            // — see that method's doc. Coordinate-only is already enforced above us:
            // `validate_cross_stage_constraints` (Rule 3) rejects a non-coordinate
            // terminal sort under `BamWithIndex` unconditionally (release included),
            // and the command layer rejects `--write-index` for a non-coordinate
            // `--order`. This `debug_assert!` is a complementary developer-only
            // guardrail on the *produced* @HD SO header tag, catching a future
            // producer that advertises the wrong order despite passing spec
            // validation; it is not the release-mode enforcement point. A
            // pending header (a side sort's) resolves at run time, with the
            // coordinate rewrite in its transform, so only an eager one is
            // checked here.
            debug_assert!(
                matches!(&dest.header, OutputHeader::Pending { .. })
                    || matches!(&dest.header, OutputHeader::Eager(header) if header
                    .header()
                    .and_then(|hd| {
                        hd.other_fields().get(
                            &noodles::sam::header::record::value::map::header::tag::SORT_ORDER,
                        )
                    })
                    .is_some_and(|so| {
                        AsRef::<[u8]>::as_ref(so)
                            == noodles::sam::header::record::value::map::header::sort_order::COORDINATE
                    })),
                "inline {index_kind} indexing requires an @HD SO:coordinate header"
            );
        }

        // A `.cram` output is written as CRAM (feature `cram`): packed,
        // container-compressed on the pool and written by htslib instead of
        // `BgzfCompress → WriteBgzfFile`. `CramWithIndex` writes a `.crai`.
        // A detached `placement` (the standalone sort's) runs `CramWrite` on
        // the sort's I/O thread, as it does `WriteBgzfFile`.
        #[cfg(feature = "cram")]
        if dest.cram_name.is_some() {
            // The `.crai` is refused, as the `.bai` is below, when it names a
            // file the chain reads: the CRAM writer writes it over that file.
            if let Some((kind, sidecar)) = &dest.index {
                self.reject_index_naming_an_input(*kind, sidecar)?;
            }
            return Ok(self.add_cram_sink(tail, feed, placement, dest));
        }
        // Name the user's destination, not the staged temp the sort writes.
        #[cfg(not(feature = "cram"))]
        if let Some(name) = &dest.cram_name {
            bail!("{}", crate::pipeline::chains::validate::cram_requires_feature(name));
        }

        // Standalone-sort terminal: the output compressor shares the merge
        // phase's cap. `placement.phase_cap` is `None` for every other chain.
        let cap = placement.phase_cap;
        let (level, limit) = (dest.compression_level, self.tuning.per_step_byte_limit);
        let tail = match feed {
            WriterFeed::SortBlocks { compression, depth } => {
                // The terminal sort's merge may hand blocks it compressed itself:
                // build this compressor from the settings the sort gave the
                // merge, so the two match by construction, and pass those through.
                let Some(settings) = compression else {
                    bail!(
                        "a terminal sort's output reached its output writer without its compression settings"
                    );
                };
                #[cfg(test)]
                step_settings::record("BgzfCompress<OutputBlock>", || {
                    format!(
                        "level={} index={} capped={}",
                        settings.level,
                        settings.index_bam,
                        cap.is_some()
                    )
                });
                let step = BgzfCompress::<OutputBlock>::for_input(
                    settings.level,
                    limit,
                    settings.index_bam,
                )
                .with_output_depth(depth)
                .with_fixed_output_limit(placement.fixed_queues);
                #[cfg(test)]
                {
                    self.output_writer_depth = step.output_depth_for_test().cloned();
                }
                self.pipeline.append_step(step.with_phase_cap(cap), tail)
            }
            WriterFeed::Bytes => {
                #[cfg(test)]
                step_settings::record("BgzfCompress", || {
                    format!("level={level} index={want_index} capped={}", cap.is_some())
                });
                let step = BgzfCompress::new(level, limit, want_index)
                    .with_fixed_output_limit(placement.fixed_queues);
                self.pipeline.append_step(step.with_phase_cap(cap), tail)
            }
        };

        // A side output: created with the other side outputs at the end of
        // the build, its index (if any) attached from the header it opens with.
        if let OutputCreation::Deferred { description } = dest.creation {
            use fgumi_pipeline_io::sink::write_bgzf::SinkHeader;
            let header = match dest.header {
                OutputHeader::Pending { handle, transform } => {
                    SinkHeader::Deferred { handle, transform }
                }
                OutputHeader::Eager(header) => SinkHeader::Eager(header),
            };
            let (write_step, open) =
                WriteBgzfFile::deferred_from(output_path.to_path_buf(), header, level);
            #[cfg(test)]
            step_settings::record("WriteBgzfFile", || {
                format!("level={level} bai={} detached={}", index.is_some(), placement.detached)
            });
            let write_step = match index {
                Some((kind, sidecar)) => {
                    self.reject_index_naming_an_input(kind, &sidecar)?;
                    write_step
                        .with_bai_index_from_header(sidecar)
                        .map_err(|e| anyhow!("{description} {}: {e}", output_path.display()))?
                }
                None => write_step,
            };
            self.defer_output(description, open);
            debug_assert!(!placement.detached, "a deferred output runs on the pool");
            return Ok(self.pipeline.append_step(write_step.with_sticky(placement.sticky), tail));
        }

        // When Stage::Align is in the chain, the merged output header is
        // resolved at pipeline-run time (the aligner contributes @PG/@RG/@CO
        // lines that aren't known until it emits its SAM/BAM header). The
        // `HeaderHandle` stashed by `add_align` must be forwarded here so the
        // writer blocks until the handle is resolved before emitting any bytes.
        //
        // The file is not created here: `add_sink` opens it
        // (`open_wired_outputs`), after the chain build's last termination
        // check, so a terminal sort that wires its writer mid-build leaves an
        // existing output alone until then.
        let (header, constructor) = match dest.header {
            OutputHeader::Pending { handle, transform } => {
                (SinkHeader::Deferred { handle, transform }, "WriteBgzfFile::new_with_handle")
            }
            OutputHeader::Eager(header) => (SinkHeader::Eager(header), "WriteBgzfFile::new"),
        };
        let (write_step, open) = WriteBgzfFile::deferred_from(dest.path.clone(), header, level);
        self.unopened_outputs.push(UnopenedOutput { open, constructor });
        #[cfg(test)]
        step_settings::record("WriteBgzfFile", || {
            format!("level={level} bai={} detached={}", index.is_some(), placement.detached)
        });
        // `want_index` is only ever true on the eager-header branch above (the
        // `ensure!` on an eager `dest.header` guarantees it). The sink is not
        // created yet, so the index is requested on it
        // (`with_bai_index_from_header`, counting the eager header's
        // references) and attached when `add_sink` opens it, its offsets
        // starting after the header written then.
        let write_step = if let Some((kind, bai_path)) = index {
            // The derived `.bai` sidecar's collision with the BAM or a rejects
            // branch is rejected up front by `validate_cross_stage_constraints`
            // (before any sink opens and truncates a file), not here. Its
            // collision with an input is refused here, before the request.
            self.reject_index_naming_an_input(kind, &bai_path)?;
            write_step
                .with_bai_index_from_header(bai_path)
                .map_err(|e| anyhow!("WriteBgzfFile::with_bai_index_from_header: {e}"))?
        } else {
            write_step
        };
        let write_step = write_step.with_sticky(placement.sticky);
        // Lever 2: on the standalone-sort terminal only, run the writer on the
        // sort's I/O driver thread (legacy "N + 2"), sharing it with the phase-1
        // `SpillWrite`. Every other chain keeps the pool-scheduled Serial +
        // Affinity::Writer writer.
        let write_step = if placement.detached {
            use crate::pipeline::core::step::DetachedGroup;
            use crate::pipeline::steps::sort::SORT_IO_GROUP;
            write_step.with_detached(DetachedGroup::Shared(SORT_IO_GROUP))
        } else {
            write_step
        };
        Ok(self.pipeline.append_step(write_step, tail))
    }

    /// Refuse an index `sidecar` of `kind` that is one of the files the chain
    /// reads (by device and inode, so a hard link or symlink is caught): an
    /// indexed BAM sink removes an old sidecar when it opens, and the CRAM
    /// writer writes its `.crai` over the path, neither of which may touch a
    /// file the chain reads. A direct chain caller has no command-layer check.
    fn reject_index_naming_an_input(
        &self,
        kind: crate::pipeline::chains::sink_spec::IndexKind,
        sidecar: &std::path::Path,
    ) -> Result<()> {
        use crate::pipeline::chains::sink_spec::IndexKind;
        let label = match kind {
            IndexKind::Bai => "the .bai index",
            IndexKind::Crai => "the .crai index",
        };
        let read_paths = Self::read_paths(self.spec);
        let inputs: Vec<(&std::path::Path, &str)> =
            read_paths.iter().map(|(path, label)| (path.as_path(), *label)).collect();
        crate::commands::common::reject_writes_aliasing_inputs(&inputs, &[(sidecar, label)])
    }

    /// Every file the chain reads, labelled for an error: the source's
    /// inputs, and each file a stage option names for reading (the correct
    /// stage's UMI lists, the references, including the consensus callers'
    /// methylation references, and the metrics intervals), then the files read
    /// beside the references, as the readers find them: each reference's FASTA
    /// index (`find_fai_path`), the sequence dictionary of each reference that
    /// needs one (the zipper's and the aligners', `find_dict_path`), and the
    /// aligners' index files (`AlignerOptions::index_files`).
    fn read_paths(spec: &ChainSpec) -> Vec<(std::path::PathBuf, &'static str)> {
        let opts = &spec.stage_opts;
        let mut paths: Vec<(std::path::PathBuf, &'static str)> = spec
            .source
            .input_paths()
            .into_iter()
            .map(|path| (path.to_path_buf(), "the chain input"))
            .collect();
        if let Some(correct) = opts.correct.as_ref() {
            paths.extend(correct.umi_files.iter().map(|path| (path.clone(), "the UMI list")));
        }
        #[cfg_attr(not(feature = "consensus"), allow(unused_mut))]
        let mut references = vec![
            opts.aligner.as_ref().map(|o| o.reference.as_path()),
            opts.realign.as_ref().map(|o| o.align.reference.as_path()),
            opts.filter.as_ref().and_then(|o| o.reference.as_deref()),
            opts.clip.as_ref().map(|o| o.reference.as_path()),
        ];
        #[cfg(feature = "consensus")]
        references.extend([
            opts.simplex.as_ref().and_then(|o| o.reference.as_deref()),
            opts.duplex.as_ref().and_then(|o| o.reference.as_deref()),
        ]);
        paths.extend(references.iter().flatten().map(|path| (path.to_path_buf(), "the reference")));
        #[cfg(feature = "consensus")]
        {
            let intervals = [
                opts.simplex.as_ref().and_then(|o| o.intervals.as_deref()),
                opts.duplex.as_ref().and_then(|o| o.intervals.as_deref()),
                opts.codec.as_ref().and_then(|o| o.intervals.as_deref()),
                opts.simplex_metrics.as_ref().and_then(|o| o.intervals.as_deref()),
                opts.duplex_metrics.as_ref().and_then(|o| o.intervals.as_deref()),
            ];
            paths.extend(
                intervals
                    .into_iter()
                    .flatten()
                    .map(|path| (path.to_path_buf(), "the intervals file")),
            );
        }
        let zipper_reference = match &spec.source {
            SourceSpec::PairedBams { reference, .. } => Some(reference.as_path()),
            _ => None,
        };
        paths.extend(
            std::iter::once(zipper_reference)
                .chain(references)
                .flatten()
                .filter_map(crate::reference::find_fai_path)
                .map(|fai| (fai, "the reference index")),
        );
        let dict_references = [
            zipper_reference,
            opts.aligner.as_ref().map(|o| o.reference.as_path()),
            opts.realign.as_ref().map(|o| o.align.reference.as_path()),
        ];
        paths.extend(
            dict_references
                .into_iter()
                .flatten()
                .filter_map(crate::reference::find_dict_path)
                .map(|dict| (dict, "the sequence dictionary")),
        );
        let aligners = [opts.aligner.as_ref(), opts.realign.as_ref().map(|o| &o.align)];
        paths.extend(
            aligners
                .into_iter()
                .flatten()
                .flat_map(|o| o.aligner.index_files(&o.reference))
                .map(|file| (file, "the aligner index")),
        );
        paths
    }

    /// Route the FASTQ byte tail to a single (interleaved) raw writer.
    fn add_fastq_sink(&mut self, path: &std::path::Path) -> Result<()> {
        use crate::commands::fastq::{UNALIGNED_SAM_HEADER, UnalignedReadFormat};

        let tail = self.current_tail.expect("add_sink called before add_source");
        // Unaligned SAM opens with its `@HD` line, written by the sink so it
        // appears even when no record reaches the output.
        let leader: &[u8] = match self.spec.stage_opts.fastq.as_ref().map(|o| o.format) {
            Some(UnalignedReadFormat::Sam) => UNALIGNED_SAM_HEADER,
            Some(UnalignedReadFormat::Fastq) | None => b"",
        };
        self.wire_fastq_output_with_leader(tail, path, leader)?;
        // add_fastq_sink terminates the chain; no downstream tail.
        Ok(())
    }

    /// Wire one FASTQ byte branch (`tail`) to its own writer: a `.gz`/`.bgz`
    /// `path` is compressed via the shared-pool `BgzfCompress` step first
    /// (appending the BGZF EOF marker so the stream is a complete BGZF file);
    /// otherwise the bytes are written verbatim (file, or stdout via `-`).
    fn wire_fastq_output(
        &mut self,
        tail: (StepIdx, BranchIdx),
        path: &std::path::Path,
    ) -> Result<()> {
        self.wire_fastq_output_with_leader(tail, path, b"")
    }

    /// [`Self::wire_fastq_output`], writing `leader` (uncompressed text) to the
    /// output before any block: as is for plain output, as its own BGZF block
    /// for a `.gz`/`.bgz` path. An empty `leader` writes nothing.
    fn wire_fastq_output_with_leader(
        &mut self,
        tail: (StepIdx, BranchIdx),
        path: &std::path::Path,
        leader: &[u8],
    ) -> Result<()> {
        use crate::commands::fastq::path_is_gzip;
        use crate::pipeline::steps::bgzf::compress::BgzfCompress;
        use crate::pipeline::steps::sink::write_raw::WriteRawFile;
        use crate::pipeline::steps::types::{BgzfBlock, DecompressedBlock};

        // `WriteRawFile::new` creates (truncates) `path`: each branch checks
        // for a pending termination request immediately before it, as an
        // interrupted build must leave existing outputs alone.
        if path_is_gzip(path) {
            let compressed_leader = if leader.is_empty() {
                Vec::new()
            } else {
                fgumi_bgzf::compress_to_vec(leader, self.tuning.compression_level)?
            };
            let compress = BgzfCompress::new(
                self.tuning.compression_level,
                self.tuning.per_step_byte_limit,
                false,
            );
            let compress_tail = self.pipeline.append_step(compress, tail);
            crate::termination::check()?;
            let writer = WriteRawFile::<BgzfBlock>::new(path, &fgumi_bgzf::BGZF_EOF)
                .map(|w| w.with_leader(&compressed_leader))
                .map_err(|e| anyhow!("WriteRawFile: {e}"))?;
            self.pipeline.append_step(writer, compress_tail);
        } else {
            crate::termination::check()?;
            let writer = WriteRawFile::<DecompressedBlock>::new(path, b"")
                .map(|w| w.with_leader(leader))
                .map_err(|e| anyhow!("WriteRawFile: {e}"))?;
            self.pipeline.append_step(writer, tail);
        }
        self.created_outputs.record(path);
        Ok(())
    }

    /// Replace `self.header` with `header`, invalidating any pending
    /// [`HeaderHandle`] stashed by [`Self::add_align`].
    ///
    /// `add_align` stashes a `HeaderHandle` so `add_sink` can block on the
    /// aligner's runtime-resolved mapped-read header. When a *later* stage
    /// (e.g. an intermediate `add_align` followed by sort, consensus, or clip)
    /// builds a new output header, that stale handle would otherwise win in
    /// `add_sink` and the wrong header (the aligner's, missing the downstream
    /// stage's `@HD`/`@PG`/`@CO` updates) would be written. Routing every
    /// post-construction `self.header` reassignment through this helper drops
    /// the stale handle so `add_sink` falls back to the up-to-date
    /// `self.header`. Stages that leave the header unchanged (e.g. `add_group`)
    /// do not call this, preserving the handle for `align → group` chains.
    ///
    /// [`HeaderHandle`]: crate::pipeline::core::header::HeaderHandle
    fn replace_header(&mut self, header: noodles::sam::Header) {
        self.header = header;
        // A from-scratch header carries no aligner provenance, so drop BOTH the pending
        // handle and any transform composed for it. Clearing only the handle would leave a
        // stale transform that a later `add_align` handle would wrongly re-apply at sink time.
        self.pending_header_handle = None;
        self.pending_header_transform = None;
    }

    /// Apply a header transform for a post-`Align` stage that *modifies* the
    /// header (e.g. a sort-order rewrite or clip's `@HD` annotation).
    ///
    /// Updates the build-time `self.header` immediately (so downstream stage
    /// construction and static checks see the change), and — when an aligner
    /// `HeaderHandle` is still pending — composes the transform into
    /// `self.pending_header_transform` so the same change is re-applied to the
    /// aligner's runtime-resolved header at sink time, preserving its
    /// `@PG`/`@RG`/`@CO`. When no handle is pending, `self.header` is
    /// authoritative and no transform is retained.
    ///
    /// Prefer this over [`Self::replace_header`] for post-`Align` header
    /// *modifications*. Stages that intentionally build a *fresh* header (e.g.
    /// consensus, which emits an unmapped header with a single collapsed read
    /// group and its own `@PG`) still use `replace_header`: there is no aligner
    /// provenance to carry into a from-scratch header.
    fn apply_output_header_transform<F>(&mut self, transform: F) -> Result<()>
    where
        F: Fn(noodles::sam::Header) -> std::io::Result<noodles::sam::Header>
            + Send
            + Sync
            + 'static,
    {
        // Build-time: reflect the change now for downstream stages / static checks.
        self.header = transform(self.header.clone())?;
        // Runtime: compose onto the pending aligner-header transform chain so it
        // re-runs on the resolved header at sink time.
        if self.pending_header_handle.is_some() {
            self.pending_header_transform =
                Some(compose_header_transform(self.pending_header_transform.clone(), transform));
        }
        Ok(())
    }

    /// Add a stage's refill hint, tagged with the stage (`owner`) that adds it.
    /// Several stages may each add one (an in-process aligner and a sort, in
    /// one `runall` chain); their signals are not raised at the same time. The
    /// same stage adding a second is a construction bug.
    ///
    /// # Errors
    ///
    /// Returns an error if `owner` already added a hint.
    fn add_refill_hint(&mut self, hint: RefillHint, owner: &'static str) -> Result<()> {
        if self.refill_hints.iter().any(|(_, o)| *o == owner) {
            bail!("the {owner} stage added a refill hint twice");
        }
        self.refill_hints.push((hint, owner));
        Ok(())
    }

    /// Build the final [`BuiltPipeline`] from the accumulated state.
    ///
    /// Prepends a chain-level [`StageTimingFinalizeHook`] whose `Instant` is
    /// captured here — at the moment `build()` is called — so the reported
    /// wall time covers the full pipeline run, not the chain-construction
    /// phase. The label is derived from `spec.stages` formatted as
    /// `"dedup"` (single stage) or `"group→simplex"` (multi-stage), making
    /// the log line unambiguous for fused chains.
    ///
    /// Also calls `build_pipeline_config_for_chain` for shared threading /
    /// deadlock-timeout / queue-memory wiring. Registers
    /// [`PipelineStatsFinalizeHook`] if the user requested stats.
    ///
    /// # Errors
    ///
    /// Returns errors from pipeline configuration, memory-limit calculation,
    /// or if the pipeline has unwired output branches (indicates a programming
    /// error in an `add_*` method).
    pub fn build(mut self) -> Result<BuiltPipeline> {
        let num_threads = self.spec.threading.num_threads();
        // Format with Display (`{e}`), not Debug: `BuildError` carries a
        // hand-written, user-facing Display impl that a `{e:?}` variant dump
        // would discard (matches the `BuiltPipeline::run` error formatting).
        let pipeline = self.pipeline.build().map_err(|e| anyhow!("Pipeline::build: {e}"))?;
        let (mut config, pipeline_stats) = build_pipeline_config_for_chain(
            &pipeline,
            num_threads,
            &self.spec.scheduler,
            &self.spec.queue_memory,
        )?;
        // The half-mapped join holds its templates within `--max-memory`, so the queues get what
        // is left.
        if let Some(queues) = self.half_mapped_queue_budget {
            config.queue_memory_total = config.queue_memory_total.map(|total| total.min(queues));
        }
        // Apply per-stage thread override, if set (currently only sort).
        if let Some(t) = self.override_pipeline_threads {
            config.threads = t;
        }
        // Every stage is wired, so the sort's predicted pool (`add_sort`'s
        // `sort_plan`, which runall's warning also predicts) is now the built pool.
        if let Some(plan) = &self.sort_plan {
            debug_assert_eq!(
                plan.pool,
                self.override_pipeline_threads.map_or(num_threads, |t| t.max(num_threads)),
                "chain_worker_floor (used by runall's warning) disagrees with the built pool"
            );
        }
        // Opt drain-bound chains into downstream-first dispatch: a sort source
        // (flag set in add_sort, so the arena front's serial scan overlaps the
        // parallel inflate), or a terminal group/dedup/clip chain (set in
        // add_group/add_dedup/add_clip, so the serial grouping spine overlaps the
        // parallel decompress front). Production-bound chains keep the default
        // upstream-first scheduler. The hidden `--pool-scheduler` override can
        // force either direction for A/B benchmarking; warn when it does so a
        // benchmark records that a non-default scheduler ran.
        let pool_override = self.spec.scheduler.pool_scheduler();
        if let Some(warning) =
            pool_scheduler_override_warning(pool_override, self.use_drain_first_scheduler)
        {
            log::warn!("{warning}");
        }
        // An explicit `--pool-scheduler` keeps the pure policy for A/B runs;
        // the automatic choice refines the chain's direction with the stages'
        // refill hints when any apply.
        config = match choose_pool_scheduler(
            pool_override,
            self.use_drain_first_scheduler,
            &self.refill_hints,
        ) {
            PoolSchedulerChoice::RefillDrain { base, active } => {
                let sources =
                    active.iter().map(|&i| self.refill_hints[i].0.source.clone()).collect();
                config.with_scheduler(Arc::new(
                    crate::pipeline::core::runtime::RefillDrainScheduler::new(base, sources),
                ))
            }
            PoolSchedulerChoice::DrainFirst => {
                config.with_scheduler(Arc::new(crate::pipeline::core::runtime::DrainFirstScheduler))
            }
            PoolSchedulerChoice::ChainOrder => config,
        };
        // DIAGNOSTIC: the stats `Arc` already exists whenever the deadlock
        // monitor is on (default), so allow `FGUMI_PIPELINE_STATS=1` to dump the
        // per-step timing report even on paths (e.g. standalone `fgumi sort`)
        // that do not flatten `--pipeline-stats`.
        // `--pipeline-trace` (any instrumentation level above Off) also produces a
        // stats `Arc` in `build_pipeline_config_for_chain`; without this clause a
        // trace-only run would collect edge metrics but never emit the end-of-run
        // report, since neither `collect_stats()` nor the env var is set.
        let user_wants_stats = self.spec.scheduler.collect_stats()
            || super::build_helpers::env_flag_enabled("FGUMI_PIPELINE_STATS");
        if user_wants_stats && let Some(s) = pipeline_stats {
            // Re-derive the `=== Sort Phase Timing ===` per-phase breakdown from
            // the same stats snapshot. This restores the diagnostic the retired
            // owned engine printed (see `commands::sort::SortPhaseTimingFinalizeHook`);
            // it reads the already-collected per-step timings, so it adds nothing
            // to the default (stats-off) sort path. Registered before the generic
            // stats table so the phase roll-up reads as a focused summary above
            // the full per-step dump.
            //
            // Gated on a sole-`[Stage::Sort]` chain (`is_sort_terminal`), matching
            // how `add_sort` scopes `SortSummaryFinalizeHook`. In a fused chain
            // (an intermediate sort, e.g. `runall`'s sort→group→…) the six phase
            // step names do NOT cleanly bound the sort's work: the terminal
            // `BgzfCompress`/`WriteBgzfFile` sink serializes the *final* stage's
            // output, not the sort's, and the intermediate `DecodeFromRecords` /
            // `ParseBamRecords` adapters around the sort are unclassified — so a
            // phase block there would misattribute the shared sink and drop
            // adapter time. A faithful fused-chain breakdown needs step-index
            // scoping, which is out of scope here.
            if self.spec.is_sort_terminal() {
                self.finalize.push(Box::new(
                    crate::pipeline::chains::commands::sort::SortPhaseTimingFinalizeHook {
                        stats: std::sync::Arc::clone(&s),
                    },
                ));
            }
            self.finalize.push(Box::new(PipelineStatsFinalizeHook { stats: s }));
        }

        // Prepend a single chain-level timing hook. Capturing Instant::now()
        // here (at build() time, not at add_<stage>() time) means the timer
        // starts just before Pipeline::run() is called, so elapsed ≈ pipeline
        // wall time. For multi-stage chains (e.g. [Group, Simplex]) we get
        // one timing line ("Pipeline `group→simplex` ran in Xs") rather than
        // one per stage — each showing the full pipeline duration.
        let chain_label = self
            .spec
            .stages
            .iter()
            .map(|s| format!("{s:?}").to_lowercase())
            .collect::<Vec<_>>()
            .join("→");
        // Box<dyn FinalizeHook> is not Clone, so we prepend by inserting at 0.
        // The timing hook fires first (before per-stage hooks like DedupFinalize).
        self.finalize.insert(0, Box::new(StageTimingFinalizeHook::new_with_label(chain_label)));

        // Every fallible construction step is done: only now create the
        // rejects files, then keep everything this build created. Not if a
        // termination request arrived during the build: creating them would
        // truncate an existing file the interrupted run must leave alone.
        crate::termination::check()?;
        Self::open_deferred_outputs(&mut self.deferred_outputs, &mut self.created_outputs)?;
        self.created_outputs.keep();

        let termination_scope = crate::termination::scope();
        super::finalize::cancel_on_termination(&termination_scope, &pipeline);
        Ok(BuiltPipeline {
            pipeline,
            config,
            finalize: self.finalize,
            finalize_on_success: self.finalize_on_success,
            sort_stats_slot: self.sort_stats_slot,
            #[cfg(test)]
            merge_class_tables: self.merge_class_tables,
            #[cfg(test)]
            consolidation_class_table: self.consolidation_class_table,
            #[cfg(test)]
            sort_caps: self.sort_caps,
            #[cfg(test)]
            spill_eligible_clones: self.spill_eligible_clones,
            termination_scope,
        })
    }

    // -- private per-stage methods, one per Stage variant --
    // Each method's body fills in starting in 3a.3 (dedup) and is
    // mechanically extended for the other 9 stages in 3a.4-3a.12.

    /// Extract-specific step sequence:
    ///
    /// ```text
    /// (source: per-stream reader → ZipRawFastqK/WrapRawFastq1 → ParseAndZipFastqN)
    ///     ↓ FastqTemplateBatch
    /// ExtractStep (Parallel) — via build_extract_step
    ///     ↓ BamTemplateBatch
    /// (Terminal) SerializeBamRecords
    ///     ↓ DecompressedBlock
    /// ```
    ///
    /// For [`StagePosition::Terminal`], `SerializeBamRecords` is appended and
    /// the chain tail is `DecompressedBlock` (bytes ready for
    /// `BgzfCompress → WriteBgzfFile`).
    ///
    /// For [`StagePosition::Intermediate`], the tail is left as
    /// `BamTemplateBatch` so the next stage can consume it directly.
    ///
    /// Registers a success-only [`ExtractFinalizeHook`] for record count +
    /// timer logging.
    ///
    /// # Errors
    ///
    /// Returns errors if extract options are missing from the spec bag,
    /// if validation fails, or if the source is not `SourceSpec::Fastqs`.
    ///
    /// [`ExtractFinalizeHook`]: crate::pipeline::chains::commands::extract::ExtractFinalizeHook
    fn add_extract(&mut self, position: StagePosition) -> Result<()> {
        use std::sync::atomic::AtomicU64;

        use crate::logging::OperationTimer;
        use crate::pipeline::chains::commands::extract::ExtractFinalizeHook;
        use crate::pipeline::steps::extract::build_extract_step;
        use crate::pipeline::steps::serialize::SerializeBamRecords;

        let extract_opts = self
            .spec
            .stage_opts
            .extract
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Extract options missing from StageOptionsBag"))?;

        extract_opts.validate()?;

        let tail = self.current_tail.expect("add_extract called before add_source");

        let output_path = self.spec.sink.output_path().clone();

        let timer = OperationTimer::new("Extracting UMIs");

        let read_structures = match &self.spec.source {
            SourceSpec::Fastqs { read_structures, .. }
            | SourceSpec::InterleavedFastq { read_structures, .. } => {
                Arc::new(read_structures.clone())
            }
            other => bail!("add_extract requires a FASTQ source, got {other:?}"),
        };

        // Enforce the same read-structure guard the standalone `Extract` command
        // applies (1-2 template reads total): the chain/runall path previously
        // skipped it and would silently emit malformed BAM templates.
        crate::commands::extract::validate_template_count(read_structures.as_slice())?;

        let input_path = self.resolve_log_input_path();
        log::info!("Starting Extract");
        log::info!("Input: {}", input_path.display());
        log::info!("Output: {}", output_path.display());

        let records_emitted = Arc::new(AtomicU64::new(0));

        // Apply the source-detected quality encoding over the placeholder in the
        // projected options: `open_source` detected it while opening the FASTQ
        // readers and stashed it in `self.fastq_encoding`, so the chain applies
        // the same encoding the serial oracle does. `None` only for a
        // (non-existent) non-FASTQ extract source, where the placeholder stands.
        let mut extract_opts = extract_opts.clone();
        if let Some(encoding) = self.fastq_encoding {
            extract_opts.quality_encoding = encoding;
        }

        let step = build_extract_step(
            read_structures,
            Arc::new(extract_opts),
            Arc::clone(&records_emitted),
            self.tuning.per_step_byte_limit,
        );
        let tail = self.pipeline.append_step(step, tail);

        if position == StagePosition::Terminal {
            let tail = self
                .pipeline
                .append_step(SerializeBamRecords::new(self.tuning.per_step_byte_limit), tail);
            self.current_tail = Some(tail);
            // SerializeBamRecords emits DecompressedBlock (serialized bytes), not
            // DecodedRecordBatch. Mark the tail honestly as SerializedBytes, matching
            // every other terminal serialize path (e.g. add_dedup); nothing downstream
            // of a Terminal stage reads this, but the kind must never lie.
            self.chain_tail_kind = ChainTailKind::SerializedBytes;
        } else {
            self.current_tail = Some(tail);
            self.chain_tail_kind = ChainTailKind::BamTemplateBatch;
        }

        // Success-only: the hook logs that the stage completed, and takes a zero
        // count to mean empty input, which a failed run would make false.
        self.finalize_on_success.push(Box::new(ExtractFinalizeHook { records_emitted, timer }));

        Ok(())
    }

    /// Correct-specific step sequence:
    ///
    /// `GroupByQueryname` →
    /// `correct_step_kept_only` (single output → `BamTemplateBatch`) OR
    /// `correct_step_with_rejects` (two outputs: branch 0 kept `BamTemplateBatch`,
    /// branch 1 rejects `DecompressedBlock`) →
    /// `SerializeBamRecords` — **Terminal only** (on branch 0 / kept branch).
    ///
    /// For [`StagePosition::Terminal`], `SerializeBamRecords` is appended and
    /// the chain tail is [`DecompressedBlock`] (bytes ready for `BgzfCompress`).
    ///
    /// For [`StagePosition::Intermediate`], `SerializeBamRecords` is **not**
    /// appended: the chain tail is left as `BamTemplateBatch` so the next stage
    /// (`add_align` → the align backend) can consume the correct step's kept
    /// output (branch 0) directly; `add_align` skips `GroupByQueryname` on an
    /// incoming `BamTemplateBatch`. This is the correct→align fused path.
    ///
    /// When `--rejects` is set, branch 1 of the correct step carries pre-framed
    /// `DecompressedBlock` bytes and is wired here directly to its own
    /// `BgzfCompress → WriteBgzfFile` sink (same dual-sink pattern as
    /// `add_filter`, T3a.4). Branch 0 (kept `BamTemplateBatch`) becomes
    /// `current_tail` for the `SerializeBamRecords` step and, after that, for
    /// `add_sink`.
    ///
    /// Takes the UMI set that [`Self::new`] resolved before opening the input
    /// (which also ran `CorrectOptions::validate`), logs it, and encodes it into
    /// [`EncodedUmiSet`]; the set is neither re-validated nor re-read. Only a
    /// direct caller that adds the correct stage to a spec whose `stages` omit
    /// it reaches here without a resolved set, and the set is resolved here
    /// instead. The step config and metrics hook keep only the encoded set, not
    /// a second copy of the sequences.
    ///
    /// The `rejects_header` is the **input header verbatim** (PR #332 contract:
    /// rejects are raw-input records, so they carry the input's `@HD` sort
    /// fields + RG/PG — not the consensus/output header). For `correct`,
    /// `self.header` is the input header (correct preserves input order and does
    /// not replace `self.header` with a consensus header), so it is used as-is.
    ///
    /// Registers two finalize hooks. Always-run: [`CorrectFinalizeHook`]
    /// (per-thread counter reduce → summary → warn banners). Success-only:
    /// [`CorrectMetricsFinalizeHook`], which writes the `--metrics` TSV FIRST,
    /// then, only when `--min-corrected` was given, enforces the ratio gate, and
    /// logs completion last. Writing the TSV before the gate matches fgbio:
    /// `CorrectUmis` writes its metrics before checking the
    /// `--min-corrected` ratio, so a ratio-below-floor failure is not treated
    /// as a processing failure and still leaves the metrics file in place. A
    /// genuine pipeline processing failure skips `finalize_on_success`
    /// entirely, withholding the metrics write (and thus the gate never runs).
    /// A gate failure still fails the command, so the success-only hooks of the
    /// stages after correct, registered later, do not run.
    /// The chain-level [`StageTimingFinalizeHook`] is registered by
    /// [`Self::build`] (not here), so it captures the correct `Instant`.
    ///
    /// # Errors
    ///
    /// Returns errors if correct options are missing from the spec bag or if the
    /// fallback UMI-set resolution fails.
    ///
    /// [`EncodedUmiSet`]: crate::commands::correct::EncodedUmiSet
    /// [`DecompressedBlock`]: crate::pipeline::steps::types::DecompressedBlock
    /// [`CorrectFinalizeHook`]: crate::pipeline::chains::commands::correct::CorrectFinalizeHook
    /// [`CorrectMetricsFinalizeHook`]: crate::pipeline::chains::commands::correct::CorrectMetricsFinalizeHook
    #[allow(clippy::too_many_lines)]
    fn add_correct(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::warn_unwired_pipeline_flags;
        use crate::commands::correct::{CollectedCorrectMetrics, EncodedUmiSet};
        use crate::logging::OperationTimer;
        use crate::per_thread_accumulator::PerThreadAccumulator;
        use crate::pipeline::chains::commands::correct::{
            CorrectFinalizeHook, CorrectMetricsFinalizeHook,
        };
        use crate::pipeline::steps::correct::{
            CorrectStepConfig, correct_step_kept_only, correct_step_with_rejects,
        };
        use crate::pipeline::steps::serialize::SerializeBamRecords;
        use log::info;

        // `Intermediate` is used when correct feeds into align-and-merge
        // (the `--start-from correct --stop-after ≥ zipper` fused chain).
        // In that case we skip `SerializeBamRecords` and leave the tail at
        // the correct step's `BamTemplateBatch` output (branch 0) so
        // `add_align` can wire the align backend directly next.

        let correct_opts = self
            .spec
            .stage_opts
            .correct
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Correct options missing from StageOptionsBag"))?;

        // `new()` resolved (and validated) the set for every spec whose stages
        // include correct; resolve here only for a spec that omits it.
        let umi_set = match self.correct_umi_set.take() {
            Some(umi_set) => umi_set,
            None => correct_opts.resolve_umi_set()?,
        };

        let tail = self.current_tail.expect("add_correct called before add_source");

        // Resolve source path for log messages only.
        let input_path = self.resolve_log_input_path();
        let output_path = self.spec.sink.output_path().clone();

        let timer = OperationTimer::new("Correcting UMIs (new pipeline)");

        info!("{}", crate::commands::correct::NEW_PIPELINE_START_LOG);
        info!("Input: {}", input_path.display());
        info!("Output: {}", output_path.display());

        let umi_length = umi_set.umi_length();
        info!("Loaded {} UMI sequences of length {}", umi_set.sequences().len(), umi_length);
        let encoded_umi_set = Arc::new(EncodedUmiSet::new(umi_set.sequences()));
        correct_opts.check_umi_distances(umi_set.sequences());
        // The encoded set is all the run needs; free the sequences now.
        drop(umi_set);
        let unmatched_umi = "N".repeat(umi_length);

        let num_threads = self.spec.threading.num_threads();

        // Build per-thread metrics accumulators and records-emitted counter.
        // Note: PerThreadAccumulator::new() already returns Arc<Self>.
        let metrics_slots = num_threads.max(1);
        let metrics = PerThreadAccumulator::<CollectedCorrectMetrics>::new(metrics_slots);
        let records_emitted = Arc::new(std::sync::atomic::AtomicU64::new(0));

        // Observed-sequence tag to read/write, derived from the correction target
        // (RX for umi, BC for barcode), matching the non-chain correct path
        // (`correct.rs`'s `self.target.sequence_tag().into()`).
        let umi_tag_bytes: [u8; 2] = correct_opts.target.sequence_tag().into();
        // Original-sequence stash tag, derived from the correction target (RX→OX
        // for umi, BC→ob for barcode), matching the non-chain correct path.
        let original_tag_bytes: [u8; 2] = correct_opts.target.original_tag().into();
        let cfg = CorrectStepConfig {
            encoded_umi_set: Arc::clone(&encoded_umi_set),
            umi_length,
            umi_tag: umi_tag_bytes,
            original_tag: original_tag_bytes,
            opts: correct_opts.clone(),
            metrics: Arc::clone(&metrics),
            records_emitted: Arc::clone(&records_emitted),
            output_byte_limit: self.tuning.per_step_byte_limit,
            unmatched_umi: unmatched_umi.clone(),
        };

        let track_rejects = correct_opts.rejects_path.is_some();

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        // Wire the queryname grouper before the correct step — but only when the
        // upstream stage emits `DecodedRecordBatch` (the normal source-preamble
        // path). When `chain_tail_kind == BamTemplateBatch`, an upstream stage
        // (e.g. Extract) has already grouped records into templates, which is
        // exactly the input the correct step consumes. Skip the grouper in that
        // case to avoid a `DecodedRecordBatch → BamTemplateBatch` type mismatch
        // (mirrors `add_align`).
        //
        // `append_queryname_grouper` picks the parallel `AssembleTemplates` map
        // when the source cut left the batches closed under queryname, else the
        // serial `GroupByQueryname` pinned to one worker (the Layer-1
        // oversubscription fix).
        let tail = if self.chain_tail_kind == ChainTailKind::BamTemplateBatch {
            tail
        } else {
            self.append_queryname_grouper(tail)
        };

        // Dispatch on rejects presence: either a 2-output or a 1-output step.
        let process_tail = if track_rejects {
            use crate::pipeline::core::topology::BranchIdx;

            let rejects_path = correct_opts.rejects_path.as_ref().ok_or_else(|| {
                anyhow!("rejects_path unexpectedly None (build_for dispatch bug)")
            })?;
            let step = correct_step_with_rejects(cfg);
            let pt = self.pipeline.append_step(step, tail);

            // Branch 1 = pre-framed rejects bytes. PR #332 contract: rejects carry
            // the INPUT header verbatim (raw-input records, input order). For
            // correct, `self.header` IS the input header.
            let writer = self.rejects_writer(rejects_path, self.header.clone(), "correct");
            self.wire_side_writer((pt.0, BranchIdx(1)), writer);

            // Branch 0 = kept BamTemplateBatch (needs SerializeBamRecords).
            pt
        } else {
            let step = correct_step_kept_only(cfg);
            self.pipeline.append_step(step, tail)
        };
        // process_tail = (process_step_idx, BranchIdx(0)) = kept BamTemplateBatch.

        if position == StagePosition::Terminal {
            // Append SerializeBamRecords on the Terminal path so the tail is
            // DecompressedBlock, ready for BgzfCompress → WriteBgzfFile.
            let tail = self.pipeline.append_step(
                SerializeBamRecords::new(self.tuning.per_step_byte_limit),
                process_tail,
            );
            self.current_tail = Some(tail);
            // tail is DecompressedBlock (serialized bytes) → SerializedBytes.
            self.chain_tail_kind = ChainTailKind::SerializedBytes;
        } else {
            // Intermediate: leave the tail as BamTemplateBatch so the next
            // stage (add_align → the align backend, skipping GroupByQueryname)
            // can consume it directly.
            self.current_tail = Some(process_tail);
            self.chain_tail_kind = ChainTailKind::BamTemplateBatch;
        }

        // Register the correct finalize hooks.
        // The chain-level StageTimingFinalizeHook is inserted at index 0 by
        // build() after all stages have been added — that way a single timer
        // covers the full pipeline run regardless of how many stages there are.

        // Success-only: writes the --metrics TSV, THEN (only when
        // --min-corrected was given) enforces the ratio gate, THEN logs
        // completion -- in that exact order, within one hook. This matches
        // fgbio: a ratio-below-floor failure is not a processing failure, so
        // the metrics file must already be on disk by the time the gate can
        // error. Skipped
        // entirely on a genuine pipeline failure, since finalize_on_success
        // does not run at all in that case.
        self.finalize_on_success.push(Box::new(CorrectMetricsFinalizeHook {
            metrics: Arc::clone(&metrics),
            records_emitted: Arc::clone(&records_emitted),
            encoded_umi_set,
            unmatched_umi,
            correct: correct_opts.clone(),
            timer,
        }));
        // Always-run: summary + warn banners.
        self.finalize.push(Box::new(CorrectFinalizeHook { metrics, records_emitted }));

        Ok(())
    }

    /// Where the half-mapped join spills: the chain's sort's temporary directories (runall's
    /// `--sort::tmp-dir`), else `FGUMI_TMP_DIRS`, as the sort resolves them, spread across them as
    /// the sort spreads its own files.
    fn half_mapped_spill_dir(&self) -> crate::half_mapped::spill::SpillDir {
        let cli = self.spec.stage_opts.sort.as_ref().map_or(&[][..], |sort| &sort.tmp_dirs[..]);
        let env = std::env::var(crate::commands::sort::TMP_DIRS_ENV).ok();
        crate::half_mapped::spill::SpillDir::new(crate::commands::sort::resolve_tmp_dirs(
            cli,
            env.as_deref(),
        ))
    }

    /// The options of this chain's zipper merge (a `Zipper` stage, or the merge of a fused
    /// `Align` stage): the bag's, or the defaults when it has none. Unless
    /// `--zipper::no-half-mapped-join` or `--zipper::skip-tc-tags` turns it off, the merge stamps
    /// half-mapped templates "first", so the chain's own sort places them ahead of their contig's
    /// full pairs and `add_group` / `add_dedup` join them. Without the stamping, the chain's group
    /// or dedup stage joins none of them. A group or dedup stage that opts out of the join
    /// (`--group::no-half-mapped-join`, `--dedup::no-half-mapped-join`) turns the stamping off
    /// too, as `--zipper::no-half-mapped-join` does.
    fn chain_zipper_options(&self) -> crate::commands::zipper::ZipperOptions {
        use crate::half_mapped::HalfMappedMode::Separate;
        let mut opts = self.spec.stage_opts.zipper.clone().unwrap_or_default();
        let stage_opts = &self.spec.stage_opts;
        if stage_opts.group.as_ref().is_some_and(|g| g.half_mapped_mode() == Separate)
            || stage_opts.dedup.as_ref().is_some_and(|d| d.half_mapped_mode() == Separate)
        {
            opts.no_half_mapped_join = true;
        }
        opts
    }

    /// The zipper merge rules for `add_align`'s fused align-and-merge.
    ///
    /// They come from the bag's zipper options, which runall fills from
    /// `--zipper::*` on every chain that aligns (Align and Zipper never share a
    /// chain); a spec without them merges with the defaults, as standalone
    /// zipper does with no flags. `exclude_missing_reads` has nothing to act on
    /// here — a template the aligner drops fails the run — so it only warns.
    fn fused_merge_rules(&self) -> Result<crate::commands::zipper::ZipperMergeRules> {
        let zipper_opts = self.chain_zipper_options();
        if zipper_opts.exclude_missing_reads {
            log::warn!(
                "--zipper::exclude-missing-reads has no effect on a fused align stage: every \
                 template sent to the aligner must come back, or the run fails, so no read can \
                 be missing"
            );
        }
        zipper_opts.merge_rules()
    }

    /// AlignAndMerge-specific step sequence:
    ///
    /// ```text
    /// (source preamble: ReadBgzfBlocks → BgzfDecompress → FindBamBoundaries → DecodeRecords)
    ///     ↓
    /// GroupByQueryname  ← appended here (skipped when the upstream tail is BamTemplateBatch)
    ///     ↓
    /// <AlignBackend::wire steps> ← appended here: `SubprocessAlignStep`
    ///     ↓                          (spawns the aligner subprocess) followed by
    ///     ↓                          the shared `MergeAlignedStep`, or the
    ///     ↓                          in-process bwa-mem3 steps (which merge in
    ///     ↓                          pair/emit)
    /// (Terminal) SerializeBamRecords  ← appended only when Terminal
    ///     ↓
    /// (next stage consumes BamTemplateBatch — Intermediate only)
    /// ```
    ///
    /// Both [`StagePosition::Terminal`] and [`StagePosition::Intermediate`]
    /// are supported:
    ///
    /// - **Terminal** — `SerializeBamRecords` is appended after the merged
    ///   align output so the chain tail is `DecompressedBlock` ready for
    ///   `BgzfCompress → WriteBgzfFile`. This is the `--stop-after zipper`
    ///   path when `--start-from align-and-merge`: the merged BAM is
    ///   written directly to the output file.
    /// - **Intermediate** — the tail is left as `BamTemplateBatch` so the
    ///   next stage (Sort, Group, Consensus) can wire the correct preamble.
    ///
    /// ## Header handling
    ///
    /// The aligner contributes `@PG`/`@RG`/`@CO` lines to the output
    /// BAM header. The align backend resolves a [`HeaderHandle`] with the
    /// merged header — the subprocess backend at runtime, once the aligner
    /// emits its SAM/BAM header; the in-process backend at wire time, from a
    /// header synthesized from the index contigs. The downstream
    /// [`WriteBgzfFile`] (added by [`Self::add_sink`]) blocks on the handle
    /// before writing any record bytes.
    ///
    /// To prepare the correct partial header (dict-derived `@SQ` +
    /// unmapped-BAM headers + fgumi `@PG`) for the backend and the shared
    /// `MergeConfig`, `add_align` calls [`build_output_header`] with the
    /// current `self.header` (which was built from the unmapped BAM by
    /// `ChainBuilder::new`) and the reference FASTA's `.dict` path.
    /// The result replaces `self.header` so downstream stages and
    /// `add_sink` see the dict-derived `@SQ` table.
    ///
    /// The `HeaderHandle` is stashed in `self.pending_header_handle` for
    /// `add_sink` to consume.
    ///
    /// ## Thread floor
    ///
    /// The backend reports its worker floor in `AlignWired::min_workers`, and
    /// `fold_align_wired_scheduling` raises `override_pipeline_threads` to
    /// `num_threads.max(min_workers)` so `build()` forwards the correct value
    /// to `PipelineConfig::threads`. The subprocess backend needs 4 (it spawns
    /// two daemon threads plus the aligner subprocess); the in-process
    /// bwa-mem3 backend needs 1, which keeps `--threads 1` eligible for the
    /// fused single-thread runtime.
    ///
    /// ## Errors
    ///
    /// Returns errors if:
    /// - align options are missing from the spec bag,
    /// - the reference `.dict` file cannot be found,
    /// - `SubprocessAlignStep::new` fails to spawn the aligner subprocess,
    /// - the in-process backend fails to load the bwa-mem3 index, or its
    ///   synthesized `@SQ` table disagrees with the reference dict.
    ///
    /// [`HeaderHandle`]: crate::pipeline::core::header::HeaderHandle
    /// [`WriteBgzfFile`]: crate::pipeline::steps::sink::write_bgzf::WriteBgzfFile
    /// [`build_output_header`]: crate::commands::zipper::build_output_header
    fn add_align(&mut self, position: StagePosition) -> Result<()> {
        use std::sync::atomic::AtomicU64;

        use crate::commands::zipper::ZipperMergeRules;
        use crate::logging::OperationTimer;
        use crate::pipeline::chains::commands::align::AlignFinalizeHook;
        use crate::pipeline::steps::align::merge::MergeConfig;
        use crate::sam::check_sort;
        use log::info;

        let align_opts = self
            .spec
            .stage_opts
            .aligner
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Align options missing from StageOptionsBag"))?;

        let num_threads = self.spec.threading.num_threads();

        // Resolve the aligner command. This validates the option combination
        // (preset vs command, index files, binary path) before spawning.
        let resolved = align_opts.aligner.clone().resolve(
            &align_opts.reference,
            num_threads,
            align_opts.aligner_bin.as_deref(),
        )?;

        info!(
            "AlignAndMerge: mode = {:?}, chunk_size = {}, threads = {:?}",
            resolved.mode, resolved.chunk_size, resolved.threads,
        );

        // The floor comes from the same `stage_worker_floor` runall predicts
        // with; `finish_align_like_stage` checks it against the backend's own.
        let align_floor = stage_worker_floor(Stage::Align, Some(align_opts));
        let reference = align_opts.reference.clone();

        // Validate the unmapped BAM source has queryname sort order — but only
        // when Align reads directly from the chain source (a file). When an
        // upstream stage already produced `BamTemplateBatch` (extract → align,
        // correct → align), Align's input is that in-pipeline tail — wired below
        // via `align_input_tail` — not `spec.source`. In that case `spec.source`
        // is the chain's *original* start input (e.g. `Fastqs` for
        // `--start-from extract`), which is neither a Bam/Sam file to sort-check
        // nor Align's actual input, so the check must be skipped. The upstream
        // stage's output is queryname-grouped by construction. This mirrors the
        // `chain_tail_kind == BamTemplateBatch` distinction used for
        // `align_input_tail` just below.
        if self.chain_tail_kind != ChainTailKind::BamTemplateBatch {
            let input_path = match &self.spec.source {
                SourceSpec::Bam(p) | SourceSpec::Sam(p) => p.clone(),
                other => {
                    bail!("Stage::Align requires SourceSpec::Bam (unmapped BAM); got {other:?}")
                }
            };
            check_sort(&self.header, &input_path, "unmapped");
        }

        let partial_header = self.align_partial_header(&reference)?;
        let records_emitted = std::sync::Arc::new(AtomicU64::new(0));
        let align_input_tail = self.align_input_tail("add_align");

        // The zipper merge every aligned template goes through, run by the
        // backend (the subprocess backend's shared `Parallel` merge step, or the
        // in-process pair/emit step).
        let ZipperMergeRules { tag_info, tc_stamping, keep_aligner_qc_fail } =
            self.fused_merge_rules()?;
        let merge_config = std::sync::Arc::new(MergeConfig {
            tag_info,
            tc_stamping,
            keep_aligner_qc_fail,
            lone_mates: false,
            records_emitted: std::sync::Arc::clone(&records_emitted),
            output_byte_limit: self.tuning.per_step_byte_limit,
        });
        let (wired, header_handle) = self.wire_align_backend(
            resolved,
            align_input_tail,
            &partial_header,
            merge_config,
            "AlignAndMerge",
        )?;
        let aam_tail = wired.tail;
        self.finish_align_like_stage(
            aam_tail,
            position,
            header_handle,
            align_floor,
            wired,
            "align",
        )?;

        let timer = OperationTimer::new("AlignAndMerge");
        // Success-only: the hook logs "pipeline completed successfully" and
        // records completion timing, which must not fire on a failed run.
        self.finalize_on_success.push(Box::new(AlignFinalizeHook { records_emitted, timer }));

        Ok(())
    }

    /// Build the align-like stage's partial output header — dict-derived `@SQ` +
    /// the input BAM's `@HD`/`@CO`/`@RG`/`@PG` + fgumi `@PG` — and make it
    /// `self.header`, so downstream stages and `add_sink` see the dict's `@SQ`.
    ///
    /// `self.header` already has `add_pg_record` applied, so the fgumi `@PG` is
    /// present; `build_output_header` merges the input header's PG/RG/CO lines
    /// with the dict `@SQ` and leaves the aligner's runtime contributions to be
    /// folded in via the backend's `HeaderHandle`.
    fn align_partial_header(&mut self, reference: &std::path::Path) -> Result<Arc<Header>> {
        use crate::commands::zipper::build_output_header;
        use crate::reference::find_dict_path;

        let dict_path = find_dict_path(reference).ok_or_else(|| dict_not_found_error(reference))?;
        let partial_header = Arc::new(build_output_header(
            &self.header,
            &noodles::sam::Header::default(),
            &dict_path,
        )?);
        self.header = partial_header.as_ref().clone();
        Ok(partial_header)
    }

    /// The queryname-grouped `BamTemplateBatch` tail an align backend consumes.
    ///
    /// When `chain_tail_kind == BamTemplateBatch`, an upstream stage (e.g.
    /// Correct) has already grouped records into templates, exactly the input
    /// the backend expects, so the tail is used as is (grouping again would be a
    /// `DecodedRecordBatch`→`BamTemplateBatch` type mismatch). Otherwise the
    /// upstream emits `DecodedRecordBatch` (the source preamble, or an
    /// intermediate consensus/filter) and is grouped by queryname — the parallel
    /// `AssembleTemplates` map when its batches are closed under queryname, else
    /// the serial `GroupByQueryname`.
    fn align_input_tail(&mut self, caller: &str) -> (StepIdx, BranchIdx) {
        let tail = self.current_tail.unwrap_or_else(|| panic!("{caller} called before add_source"));
        if self.chain_tail_kind == ChainTailKind::BamTemplateBatch {
            tail
        } else {
            self.append_queryname_grouper(tail)
        }
    }

    /// Construct the align backend `resolved` selects (subprocess, or — behind
    /// `aligner-bwa-mem3` — in-process bwa-mem3) behind the `AlignBackend`
    /// trait and wire it after `input`, merging with `merge`. Returns the
    /// backend's wiring result (merged `BamTemplateBatch` tail plus scheduling
    /// facts) and the `HeaderHandle` it resolves with the merged header.
    fn wire_align_backend(
        &mut self,
        resolved: crate::aligner::ResolvedAligner,
        input: (StepIdx, BranchIdx),
        partial_header: &Arc<Header>,
        merge: Arc<crate::pipeline::steps::align::merge::MergeConfig>,
        label: &str,
    ) -> Result<(
        crate::pipeline::steps::align::AlignWired,
        crate::pipeline::core::header::HeaderHandle,
    )> {
        use crate::pipeline::core::header::HeaderHandle;
        use crate::pipeline::steps::align::{AlignBackend, AlignWiringCtx, backend_for};

        let backend: Box<dyn AlignBackend> = backend_for(resolved);
        log::info!("{label} backend: {}", backend.describe());
        let header_handle = HeaderHandle::new();
        let wiring_ctx = AlignWiringCtx {
            partial_output_header: Arc::clone(partial_header),
            header_handle: header_handle.clone(),
            per_step_byte_limit: self.tuning.per_step_byte_limit,
            num_threads: self.spec.threading.num_threads(),
            merge,
            #[cfg(feature = "aligner-bwa-mem3")]
            index: Arc::clone(&self.align_index),
        };
        let wired = backend.wire(&self.pipeline, input, &wiring_ctx)?;
        Ok((wired, header_handle))
    }

    /// Finish an align-like stage (`Align`, `Realign`) whose merged templates
    /// end at `tail`:
    ///
    /// - **Terminal**: append `SerializeBamRecords` so the chain tail is
    ///   `DecompressedBlock` ready for `BgzfCompress → WriteBgzfFile` in
    ///   `add_sink`. **Intermediate**: leave the `BamTemplateBatch` tail for the
    ///   next stage (Sort, Group, Consensus), which wires its own preamble.
    /// - Stash `header_handle` for `add_sink`. This is a fresh aligner, so any
    ///   transform composed for a *previous* aligner's handle is stale — drop it
    ///   so it cannot be re-applied to this aligner's runtime-resolved header.
    /// - Raise the pool floor to the backend's `min_workers` (the subprocess
    ///   backend needs 4: two daemon threads + the aligner subprocess; the
    ///   in-process backend needs 1, which keeps `--threads 1` eligible for the
    ///   fused/inline path — the `n_threads == 1` precondition of
    ///   fgumi-pipeline-core's `should_fuse_single_thread`), fold its scheduler
    ///   preference in (only ever set true; the subprocess backend leaves it
    ///   false), and add its refill hint. See `fold_align_wired_scheduling`.
    ///   `floor` is `stage_worker_floor`'s prediction, which runall also uses;
    ///   it must agree with what the backend reports.
    fn finish_align_like_stage(
        &mut self,
        tail: (StepIdx, BranchIdx),
        position: StagePosition,
        header_handle: crate::pipeline::core::header::HeaderHandle,
        floor: usize,
        wired: crate::pipeline::steps::align::AlignWired,
        owner: &'static str,
    ) -> Result<()> {
        use crate::pipeline::steps::serialize::SerializeBamRecords;

        if position == StagePosition::Terminal {
            let tail = self
                .pipeline
                .append_step(SerializeBamRecords::new(self.tuning.per_step_byte_limit), tail);
            self.current_tail = Some(tail);
            self.chain_tail_kind = ChainTailKind::SerializedBytes;
        } else {
            self.current_tail = Some(tail);
            self.chain_tail_kind = ChainTailKind::BamTemplateBatch;
        }

        self.pending_header_transform = None;
        self.pending_header_handle = Some(header_handle);

        debug_assert_eq!(
            floor, wired.min_workers,
            "stage_worker_floor disagrees with the {owner} backend's min_workers"
        );
        fold_align_wired_scheduling(
            self.spec.threading.num_threads(),
            floor.max(wired.min_workers),
            wired.prefers_drain_first,
            &mut self.override_pipeline_threads,
            &mut self.use_drain_first_scheduler,
        );
        if let Some(hint) = wired.refill {
            self.add_refill_hint(hint, owner)?;
        }
        Ok(())
    }

    /// The aligner options the chain's worker floor is predicted from: the
    /// align stage's, else the realign stage's (`runall` gives both the same
    /// `--aligner::*` selection).
    fn chain_aligner(&self) -> Option<&crate::pipeline::chains::options_bag::AlignOptions> {
        let bag = &self.spec.stage_opts;
        bag.aligner.as_ref().or(bag.realign.as_ref().map(|r| &r.align))
    }

    /// Realign-specific step sequence: re-align the chain's consensus reads and
    /// choose each end's primary inside the molecule's raw-read window (`rw`).
    ///
    /// ```text
    /// (DecodedRecordBatch tail: source preamble, or an upstream consensus/filter)
    ///     ↓
    /// queryname grouper            ← skipped when the tail is already BamTemplateBatch
    ///     ↓
    /// RealignWindowProbe           ← fails an input never window-grouped (no `rw`);
    ///     ↓                          gives each lone mate a placeholder mate
    /// <AlignBackend::wire steps>   ← a second instance of the align stage's backend,
    ///     ↓                          with bwa's `-h` set from `--xa-max-hits`
    /// RealignSelectPrimary         ← `select_primary` per template; strips `rw`
    ///     ↓
    /// (Terminal) SerializeBamRecords
    /// ```
    ///
    /// The wiring is the align stage's (`add_align`): the same backend selection
    /// (`AlignerOptions::resolve` → `backend_for`), the same dict-derived partial
    /// output header, the same runtime-resolved [`HeaderHandle`] for the sink,
    /// and the same worker-floor/scheduler folding. Two things differ: the merge
    /// reverses/reverse-complements the per-base consensus tags on reverse-strand
    /// records (`zipper --tags-to-reverse Consensus --tags-to-revcomp
    /// Consensus`), which `select_primary`'s strand flip relies on; and the
    /// raw-read `--zipper::*` rules, which belong to the align stage, are not
    /// read. Output is in input order.
    ///
    /// # Errors
    ///
    /// Returns errors if the realign options are missing, the tail is not
    /// records or templates, the `.dict` or reference cannot be read, or the
    /// backend fails to wire (see `add_align`).
    ///
    /// [`HeaderHandle`]: crate::pipeline::core::header::HeaderHandle
    fn add_realign(&mut self, position: StagePosition) -> Result<()> {
        use crate::logging::OperationTimer;
        use crate::per_thread_accumulator::PerThreadAccumulator;
        use crate::pipeline::chains::commands::realign::{
            RealignFinalizeHook, SelectPrimaryCaptures, WindowProbeStep, build_select_primary_step,
            resolve_realign_aligner,
        };
        use crate::pipeline::steps::align::merge::MergeConfig;
        use crate::realign::select::RealignCounts;
        use crate::umi::TagInfo;
        use log::info;
        use std::sync::atomic::AtomicU64;

        let realign_opts = self
            .spec
            .stage_opts
            .realign
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Realign options missing from StageOptionsBag"))?;
        ensure!(
            matches!(
                self.chain_tail_kind,
                ChainTailKind::DecodedRecordBatch { .. } | ChainTailKind::BamTemplateBatch
            ),
            "Stage::Realign requires a record or template tail; got {:?}",
            self.chain_tail_kind
        );
        let align_opts = &realign_opts.align;
        let num_threads = self.spec.threading.num_threads();
        let resolved = resolve_realign_aligner(realign_opts, num_threads)?;
        info!(
            "Realign: mode = {:?}, chunk_size = {}, threads = {:?}, xa-max-hits = {}",
            resolved.mode,
            resolved.chunk_size,
            resolved.threads,
            realign_opts
                .xa_max_hits
                .map_or_else(|| "aligner default".to_string(), |x| x.to_string()),
        );
        let scoring = crate::pipeline::steps::align::bwa_scoring_for(&resolved)?;
        info!("Realign: rescoring promoted alignments with {scoring:?}");
        let floor = stage_worker_floor(Stage::Realign, Some(align_opts));
        let reference_path = align_opts.reference.clone();

        let partial_header = self.align_partial_header(&reference_path)?;
        let reference =
            self.realign_reference(&reference_path, realign_opts.in_memory_reference)?;

        let grouped = self.align_input_tail("add_realign");
        let checked = self
            .pipeline
            .append_step(WindowProbeStep::new(self.tuning.per_step_byte_limit), grouped);

        // `zipper --tags-to-reverse Consensus --tags-to-revcomp Consensus`:
        // `select_primary`'s strand flip assumes the per-base consensus tags of a
        // reverse-strand record are already reversed.
        let consensus = || vec!["Consensus".to_string()];
        let merge_config = Arc::new(MergeConfig {
            tag_info: Arc::new(TagInfo::new(vec![], consensus(), consensus())),
            tc_stamping: crate::template::TcStamping::Standard,
            keep_aligner_qc_fail: realign_opts.keep_aligner_qc_fail,
            lone_mates: true,
            records_emitted: Arc::new(AtomicU64::new(0)),
            output_byte_limit: self.tuning.per_step_byte_limit,
        });
        let (wired, header_handle) =
            self.wire_align_backend(resolved, checked, &partial_header, merge_config, "Realign")?;

        let counts = PerThreadAccumulator::<RealignCounts>::new(num_threads);
        let select = build_select_primary_step(
            self.tuning.per_step_byte_limit,
            SelectPrimaryCaptures {
                reference,
                header: partial_header,
                scoring,
                counts: Arc::clone(&counts),
            },
        );
        let selected = self.pipeline.append_step(select, wired.tail);
        self.finish_align_like_stage(selected, position, header_handle, floor, wired, "realign")?;
        self.realign_added = true;

        let timer = OperationTimer::new("Realign");
        self.finalize_on_success.push(Box::new(RealignFinalizeHook { counts, timer }));
        Ok(())
    }

    /// The reference realign rescores promoted alignments against.
    ///
    /// By default a reader that holds only the `.fai` index and reads each
    /// region on demand, unless an earlier stage (a methylation-aware consensus
    /// caller) already holds the FASTA in memory, which realign then shares at no
    /// extra cost. A FASTA that cannot be read on demand (compressed, or without
    /// a `.fai`) is loaded into memory instead (a compressed one decompressed),
    /// with a warning naming why, the cost, and what would avoid it. With
    /// `in_memory` the FASTA is loaded into memory (or shared from the chain's
    /// cache) unconditionally.
    ///
    /// # Errors
    ///
    /// Returns an error if the FASTA cannot be opened or loaded.
    fn realign_reference(
        &mut self,
        path: &std::path::Path,
        in_memory: bool,
    ) -> Result<crate::reference::ReferenceSource> {
        use crate::reference::{IndexedReferenceReader, ReferenceSource, Unavailable};
        if in_memory {
            log::info!(
                "Realign: in-memory reference requested: holding {} in memory",
                path.display()
            );
            return Ok(ReferenceSource::InMemory(self.references.load(path)?));
        }
        if let Some(shared) = self.references.get(path) {
            log::info!(
                "Realign: an earlier stage holds {} in memory; realign shares it",
                path.display()
            );
            return Ok(ReferenceSource::InMemory(shared));
        }
        match IndexedReferenceReader::open(path)? {
            Ok(reader) => {
                log::info!("Realign: reading {} on demand through its .fai index", path.display());
                Ok(ReferenceSource::Indexed(reader))
            }
            Err(why) => {
                let loaded = match why {
                    Unavailable::Compressed(_) => "decompressed and loaded into memory instead",
                    Unavailable::NotRegular(_) | Unavailable::NoIndex(_) => {
                        "loaded into memory instead"
                    }
                };
                log::warn!(
                    "Realign: cannot read the reference on demand ({why}), so the whole FASTA is \
                     {loaded}, costing about its uncompressed size (some 3 GB for a human \
                     reference); {} to avoid this",
                    why.advice()
                );
                Ok(ReferenceSource::InMemory(self.references.load(path)?))
            }
        }
    }

    /// Zipper-specific step sequence (dual-input):
    ///
    /// Precondition: `add_source` has already been called with a
    /// `PendingSource::Paired` spec, which set `current_tail` to the
    /// unmapped source chain tail and `paired_tail` to the mapped
    /// source chain tail. Both chains end at `GroupByQueryname`, so
    /// their output type is `OrderedBytesSingle<BamTemplateBatch>`,
    /// matching `ZipperZipStep: Step2<InputA = BamTemplateBatch,
    /// InputB = BamTemplateBatch>`.
    ///
    /// Appends `ZipperZipStep` (via `PipelineBuilder::append_step2`, which wires
    /// the two tails into input slots 0 and 1) followed by the Parallel
    /// `ZipperMerge`, then — for `Terminal` — appends `SerializeBamRecords` so
    /// the chain tail is `DecompressedBlock` ready for `BgzfCompress →
    /// WriteBgzfFile`.
    ///
    /// Applies the thread floor: the zipper chain runs on at least 4 workers.
    /// This is a performance floor, not a hard requirement — the chain runs at
    /// 1-3 workers too, but the merge fan-out only pays with enough of them.
    /// `override_pipeline_threads` is set to
    /// `spec.threading.num_threads().max(4)` so `build()` forwards it to
    /// `PipelineConfig::threads`.
    ///
    /// Registers a success-only [`ZipperFinalizeHook`] for the missing-reads summary,
    /// "zipper completed successfully" log, and `timer.log_completion`.
    /// The chain-level [`StageTimingFinalizeHook`] is registered by
    /// [`Self::build`], so a single timer covers the full pipeline run.
    ///
    /// # Errors
    ///
    /// Returns errors if zipper options are missing from the spec bag, or if
    /// `add_source` has not been called with a `PairedBams` spec (missing
    /// `paired_tail`). Both `Terminal` and `Intermediate` positions are
    /// supported (Intermediate leaves the `BamTemplateBatch` tail for the next
    /// stage, e.g. `zipper → sort`).
    ///
    /// [`ZipperFinalizeHook`]: crate::pipeline::chains::commands::zipper::ZipperFinalizeHook
    fn add_zipper(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::warn_unwired_pipeline_flags;
        use crate::commands::zipper::NEW_PIPELINE_START_LOG;
        use crate::commands::zipper::merge_step::{ZipperMerge, ZipperZipStep};
        use crate::logging::OperationTimer;
        use crate::pipeline::chains::commands::zipper::{
            ZipperFinalizeHook, ZipperMergeCaptures, build_zipper_merge_config,
        };
        use crate::pipeline::steps::serialize::SerializeBamRecords;
        use log::info;

        if self.spec.stage_opts.zipper.is_none() {
            bail!("Stage::Zipper options missing from StageOptionsBag");
        }
        let zipper_opts = self.chain_zipper_options();

        // Consume both source tails set by add_source for PairedBams.
        let unmapped_tail =
            self.current_tail.expect("add_zipper called before add_source (Paired)");
        let mapped_tail = self
            .paired_tail
            .take()
            .ok_or_else(|| anyhow!("add_zipper: paired_tail missing — spec must be PairedBams"))?;

        // The source is always SourceSpec::PairedBams for zipper — validated by the
        // cross-stage validator.
        if !matches!(&self.spec.source, SourceSpec::PairedBams { .. }) {
            bail!("Stage::Zipper requires SourceSpec::PairedBams, got {:?}", self.spec.source);
        }

        // Give the zipper chain at least 4 workers. This is a performance floor,
        // not a hard requirement — the chain runs at 1-3 workers too, but the
        // per-template merge fan-out only pays with enough of them (measured on a
        // 32-core box: a floored 4-worker pool beats a genuine 1/2/3-worker chain,
        // and a 1-worker chain loses to the serial process_raw path outright).
        let raw_threads = self.spec.threading.num_threads();
        let num_threads = raw_threads.max(stage_worker_floor(Stage::Zipper, None));

        // Recompute tuning with the floored thread count so that batch-sizing
        // parameters (template_batch_size, per_step_byte_limit) are consistent
        // with the actual concurrency. This replaces self.tuning (which was
        // built from raw_threads in new()).
        let floored_tuning = BamPipelineTuning::auto_tuned(num_threads)
            .with_compression_level(self.spec.compression.compression_level);

        // Emit the start log and pipeline-info lines (mirrors build_zipper_chain).
        info!("{NEW_PIPELINE_START_LOG}");
        warn_unwired_pipeline_flags(&self.spec.scheduler);
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        let timer = OperationTimer::new("Zipping BAMs (new pipeline)");

        let missing_count = Arc::new(std::sync::atomic::AtomicU64::new(0));
        let records_emitted = Arc::new(std::sync::atomic::AtomicU64::new(0));

        let merge_cfg = build_zipper_merge_config(ZipperMergeCaptures {
            zipper_opts: zipper_opts.clone(),
            pg_renames: Arc::clone(&self.zipper_pg_renames),
            tuning: floored_tuning,
            missing_count: Arc::clone(&missing_count),
            records_emitted: Arc::clone(&records_emitted),
        })?;

        // Split zipper-merge: a Serial ZipperZipStep pairs the unmapped/mapped
        // streams into ZippedBatches, then a Parallel ZipperMerge runs the
        // per-template merge across workers (issue #972). Byte-identical to the
        // former single ZipperMergeStep (proven in chain_tests), but the merge
        // fans out instead of being pinned to one core.
        let zip_tail = self.pipeline.append_step2(
            ZipperZipStep::new(merge_cfg.clone()),
            unmapped_tail,
            mapped_tail,
        );
        let merge_tail = self.pipeline.append_step(ZipperMerge::new(merge_cfg), zip_tail);

        // Gate SerializeBamRecords on Terminal position. For Intermediate
        // (e.g., zipper → sort → ...), the chain tail stays at ZipperMerge's
        // BamTemplateBatch output, ready for the next stage to consume.
        if position == StagePosition::Terminal {
            let tail = self.pipeline.append_step(
                SerializeBamRecords::new(floored_tuning.per_step_byte_limit),
                merge_tail,
            );
            self.current_tail = Some(tail);
            // tail is DecompressedBlock (serialized bytes) after SerializeBamRecords
            // → SerializedBytes.
            self.chain_tail_kind = ChainTailKind::SerializedBytes;
        } else {
            self.current_tail = Some(merge_tail);
            // Intermediate: ZipperMerge emits BamTemplateBatch so the
            // next stage (typically add_sort) prepends TemplatesToRecordBatch.
            self.chain_tail_kind = ChainTailKind::BamTemplateBatch;
        }

        // Set the thread override to the floored count so build() forwards it
        // to PipelineConfig::threads. Take the max with any prior override (e.g.
        // a preceding align stage) so we never lower an earlier stage's floor
        // (S5b1-004).
        if let Some(prev) = self.override_pipeline_threads {
            self.override_pipeline_threads = Some(prev.max(num_threads));
        } else {
            self.override_pipeline_threads = Some(num_threads);
        }

        // Register ZipperFinalizeHook, success-only because it logs "zipper
        // completed successfully".
        // The chain-level StageTimingFinalizeHook is inserted at index 0 by
        // build() after all stages have been added — that way a single timer
        // covers the full pipeline run regardless of how many stages there are.
        self.finalize_on_success.push(Box::new(ZipperFinalizeHook {
            missing_count,
            records_emitted,
            exclude_missing_reads: zipper_opts.exclude_missing_reads,
            timer,
        }));

        Ok(())
    }

    /// Wire a sort stage: resolve its settings from the spec and the builder,
    /// build the sort core ([`Self::wire_sort_core`]) and one finisher — the
    /// sort stage ([`Self::wire_sort_stage`]) for an intermediate sort, the
    /// sort sink ([`Self::wire_sort_sink`], writing the chain's main output)
    /// for a terminal one — and fold what they return into the builder.
    ///
    /// Resolves, in order: the sort options (one bag slot shared by every sort
    /// in the chain) and the coordinate order of the sort after `Realign`;
    /// whether this is the standalone sort (a sole-`[Sort]` chain, whose
    /// terminal writers run on the sort's I/O driver); the chain's
    /// [`SortPlan`]; the memory budget, net of the source's read buffer and the
    /// input lane's allowance; the order, cell tag and `--max-temp-files`; the
    /// spill reads' read-stream policy. Folds in: the refill hint (under `"sort"`, or `"realign-sort"`
    /// after `Realign`), the drain-first flag, the standalone sort's stats slot,
    /// spill accounting and summary hook, the test probes, the new tail, and
    /// (intermediate only) the sort-order header rewrite, applied after the
    /// finisher so the sort's keys see the header it read; the sort sink
    /// applies it itself, before its writer reads the header.
    ///
    /// A terminal sort's tail is its own output writer
    /// ([`ChainTailKind::Written`]), so `add_sink` adds no step (it only
    /// creates the file). For a
    /// `SinkSpec::BamWithIndex` that writer carries the inline BAI indexer; no
    /// finalize hook is involved. `--sort::max-memory=auto` is only honoured
    /// for a sole-`[Sort]` chain (it owns the whole budget); a fused chain must
    /// pass a fixed value.
    ///
    /// The chain-level [`StageTimingFinalizeHook`] (registered by [`Self::build`])
    /// covers the wall time; sort does not register a per-stage timing hook.
    ///
    /// # Errors
    ///
    /// Returns errors if sort options are missing from the spec bag, if
    /// `--sort::max-memory=auto` is requested in a fused multi-stage pipeline,
    /// or if the budget, the core or the group-key configuration cannot be
    /// built.
    #[allow(clippy::too_many_lines)]
    fn add_sort(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::MemoryLimit;
        use fgumi_sort::SortOrder;

        let mut sort = self
            .spec
            .stage_opts
            .sort
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Sort options missing from StageOptionsBag"))?
            .clone();

        // The sort after `Realign` (`runall --realign`'s trailing sort) sorts the
        // re-aligned consensus reads by coordinate, whatever order the bag's sort
        // options carry for the raw-read sort earlier in the same chain. The
        // validator allows a `Sort` after `Realign` only as the chain's last stage.
        let after_realign = self.realign_added;
        if after_realign {
            sort.order = SORT_ORDER_AFTER_REALIGN;
        }

        // `auto` is honorable only for a sole-`[Sort]` chain (standalone
        // sort): it owns the whole budget. In a fused chain sort shares the
        // budget with the other stages, so `auto` can't be split — require
        // a fixed value there.
        // Single-sourced from the spec classifier (sole-`[Sort]` layout).
        let is_standalone_sort = self.spec.is_sort_terminal();

        // Lever 2: on the standalone-sort terminal, run the output writer on
        // its own dedicated thread (legacy "N + 2"). Gated to the standalone
        // sort terminal ONLY — any intermediate sort, or a sort inside a
        // fused runall chain, keeps the pool-scheduled writer so no streaming
        // command's terminal is affected. The same flag runs the phase-1
        // `SpillWrite` on that driver (`SortSettings::io_detached`).
        let io_detached = is_standalone_sort && matches!(position, StagePosition::Terminal);
        if matches!(sort.max_memory, MemoryLimit::Auto) && !is_standalone_sort {
            bail!(
                "--sort::max-memory=auto is not supported in a fused multi-stage pipeline \
                 (sort is not standalone); pass a fixed value (e.g. --sort::max-memory 768M)"
            );
        }
        let num_threads = self.spec.threading.num_threads();
        // The per-phase contract (`PhaseThreads`), resolved once for the
        // chain (`sort_plan`): the pool is the ceiling, each override is a
        // cap within it, the budget follows the effective sort-phase count
        // (never widened by the floor alone). Warnings are the command
        // layer's job (`Sort::execute_sort`, runall's `Stage::Sort` arm);
        // here we only report the split.
        let plan = self.sort_plan().expect("add_sort runs only on a chain with a sort stage");
        let SortPlan { pool, phases, ref caps } = plan;
        // The plan predicts the pool from the spec; the pool this chain
        // actually runs is `--threads` raised by the zipper / subprocess
        // aligner floors. A floor-raising stage after this sort (the
        // `Realign` after a `runall --realign` chain's raw-read sort) has
        // not raised `override_pipeline_threads` yet, so here the plan is
        // only at least the pool so far; `build` checks they agree once
        // every stage is wired.
        debug_assert!(
            pool >= self.override_pipeline_threads.map_or(num_threads, |t| t.max(num_threads)),
            "chain_worker_floor (used by runall's warning) is below the built pool"
        );
        if sort.sort_threads.is_some() || sort.merge_threads.is_some() || pool > num_threads {
            log::debug!(
                "streaming sort: per-phase thread split (phase1={}, phase2={}) within a \
                 {pool}-worker pool (--threads {num_threads}); an explicit --sort-threads \
                 caps inflate/spill-compress and the per-run sort, an explicit \
                 --merge-threads caps decompress/output-compress and the in-memory \
                 fast-path gather; memory budget x{}",
                phases.phase1,
                phases.phase2,
                phases.memory_budget_threads()
            );
        }
        let memory = self.sort_memory()?;
        let mut budget = self.sort_budget(memory)?;
        if !after_realign {
            // The input lane's allowance is in use while the inputs are read.
            budget.total -= self.input_lane_memory;
        }
        // With a coordinate-sorted side output sharing the chain, the sort
        // before group is the memory gate's main and the sort after realign
        // one of its readers (`sort_gate_role`); otherwise neither.
        let (gate, budget) = self.sort_gate_role(after_realign, memory, budget);
        // One shared cap per phase, and only for an explicit override: at
        // most `phase1` workers inside ANY phase-1 step at once (likewise
        // phase 2), and the phase's off-pool parallel work — the per-run
        // sort — takes the whole cap while it runs (see `seal_under_cap`);
        // the fast-path gather runs as `MergeWork` under the phase-2 cap
        // like `BgzfCompress`. The phases can overlap —
        // `SortSpillDecompress` pre-fills slots of spills already written
        // while phase 1 is still ingesting — and that is fine: the caps are
        // separate counters. An unset flag creates no cap at all: no step is
        // capped, none reports a cap on the DAG or in the summary.
        let SortCaps { phase1: phase1_cap, phase2: phase2_cap } = caps.clone();
        #[cfg(test)]
        {
            self.sort_caps = [phase1_cap.clone(), phase2_cap.clone()];
        }

        // Honor the requested order (standalone sort can request any of the
        // four; runall always passes `TemplateCoordinate`). The cell tag is
        // only meaningful for cell-grouped orders — `parse_cell_tag` returns
        // `Some(CB)` for template-coordinate and `None` otherwise — so it is
        // applied conditionally rather than hardcoded.
        let sort_order: SortOrder = sort.order.into();
        let cell_tag = crate::commands::sort::parse_cell_tag(sort.order)?;

        // Resolve `--max-temp-files` (`sort_temp_file_limit`: shared with a
        // side sort or trailing realign sort, else `resolved_max_temp_files`).
        // `SpillWrite` enforces it (`with_consolidation` in the core) on every
        // Phase-1 head.
        let resolved_max_temp_files =
            self.sort_temp_file_limit(sort.max_temp_files, after_realign)?;

        let spill_policy = self.spill_read_policy();
        #[cfg(test)]
        {
            self.spill_read_streams = Some(Arc::clone(&spill_policy));
        }

        let settings = SortSettings {
            owner: if after_realign { "realign-sort" } else { "sort" },
            order: sort_order,
            cell_tag,
            key_types: sort.key_types.unwrap_or_default(),
            temp_codec: sort.temp_codec,
            temp_compression: sort.temp_compression,
            max_temp_files: resolved_max_temp_files,
            tmp_dirs: sort.tmp_dirs.clone(),
            sort_stats: sort.sort_stats,
            budget,
            plan: plan.clone(),
            threads: num_threads,
            io_detached,
            summary: is_standalone_sort,
            spill_reads: spill_policy,
            verify_crc: self.spec.verify_crc,
            byte_limit: self.tuning.per_step_byte_limit,
            diagnostics: self.sort_diagnostics(),
            input_labels: match &self.spec.source {
                SourceSpec::AlignmentFiles { paths } => Some(
                    paths
                        .iter()
                        .enumerate()
                        .map(|(i, path)| {
                            crate::pipeline::steps::source::spliced_alignment::input_label(i, path)
                        })
                        .collect(),
                ),
                _ => None,
            },
            fixed_queues: false,
            gate,
            merge_notice: None,
        };
        #[cfg(test)]
        self.side_sort.probes.push(SortRoleProbe::of(&settings));
        self.note_io_detached(&settings);
        let input = SortInput {
            tail: self.current_tail.expect("streaming sort called before add_source"),
            kind: self.chain_tail_kind,
            header: &self.header,
            runtime_header: self.pending_header_handle.clone(),
        };
        let core = Self::wire_sort_core(&self.pipeline, &input, &settings)?;

        // Fold the core into the builder.
        if core.drain_first {
            self.use_drain_first_scheduler = true;
        }
        self.sort_stats_slot.clone_from(&core.stats_slot);
        if let Some(spill_stats) = &core.spill_stats {
            self.sort_spill_stats = Some(Arc::clone(spill_stats));
        }
        #[cfg(test)]
        {
            self.spill_inflight_slices = Some(core.probes.spill_inflight_slices);
            self.spill_eligible_clones = Some(core.probes.spill_eligible_clones);
            self.spill_run_index = Some(core.probes.spill_run_index);
            if let Some(table) = core.probes.consolidation_class_table.clone() {
                self.consolidation_class_table = table;
            }
        }
        self.add_refill_hint(core.refill.clone(), settings.owner)?;

        if position == StagePosition::Terminal {
            let (stats_slot, qn_keys) = (core.stats_slot.clone(), core.qn_keys.clone());
            // The sort sink: the merge and the chain's main output writer,
            // whose header is rewritten to the sort order first; `add_sink`
            // adds no step after it and creates its file.
            let dest = self.main_sort_dest(sort_order)?;
            let sink = self.wire_sort_sink(core, &settings, dest)?;
            #[cfg(test)]
            {
                self.merge_class_tables.push(sink.merge_class_tables);
                self.sort_sink_depths.push(sink.depths);
            }
            self.current_tail = Some(sink.tail);
            self.chain_tail_kind = ChainTailKind::Written;

            // Standalone sort: log the `=== Summary ===` block from the
            // SortMerge stats slot. Success-gated (`finalize_on_success`), NOT
            // always-run: the always-run `finalize` hooks drain even on the
            // error path, and the stats slot is unset (default zeros) whenever
            // SortMerge never reached `Done`, so an always-run summary would
            // report a bogus "Records processed: 0 ... completed" line on a
            // failed run.
            //
            // A `SinkSpec::BamWithIndex` request needs no finalize hook here:
            // the sort sink wires the inline BAI indexer directly onto the
            // `WriteBgzfFile` sink (`with_bai_index_from_header`), so the `.bai` is
            // produced as part of the sink's own drained-finish, not by a
            // post-pipeline re-read step queued from this branch.
            if let Some(slot) = stats_slot {
                self.finalize_on_success.push(Box::new(
                    crate::pipeline::chains::commands::sort::SortSummaryFinalizeHook {
                        stats_slot: slot,
                        spill_stats: self.sort_spill_stats.clone(),
                        timer: crate::logging::OperationTimer::new("Sorting BAM"),
                        phase_caps: phase1_cap.iter().chain(&phase2_cap).cloned().collect(),
                        input_fetch: self
                            .input_slice_hist
                            .clone()
                            .zip(self.read_streams_policy.clone())
                            .map(|(hist, policy)| {
                                crate::pipeline::chains::commands::sort::InputFetchReport {
                                    hist,
                                    policy,
                                }
                            }),
                        queryname_keys: matches!(sort_order, SortOrder::Queryname(_))
                            .then(|| qn_keys.clone()),
                        sort_stats: sort.sort_stats,
                    },
                ));
            }
        } else {
            // Route the decode through `bam_group_key_config` so a
            // `[Sort, Group]` chain still caches the UMI (RX) value position
            // during it — otherwise group would re-scan aux per template and
            // lose the #334/#343 optimization on the sort→group path.
            let group_key_config = self.bam_group_key_config()?;
            let stage = Self::wire_sort_stage(
                &self.pipeline,
                core,
                &settings,
                group_key_config,
                self.pending_header_handle.clone(),
            );
            #[cfg(test)]
            self.merge_class_tables.push(stage.merge_class_tables);
            self.current_tail = Some(stage.tail);
            self.chain_tail_kind =
                ChainTailKind::DecodedRecordBatch { closed_under_queryname: false };

            // Update self.header to reflect the sort order so downstream
            // add_group's sort-order header check passes. Applied as a
            // header *transform* so that, when Align is upstream, the sort-order
            // rewrite is re-applied to the aligner's runtime-resolved header at
            // sink time (preserving its @PG/@RG/@CO) instead of dropping it.
            // (A terminal sort applies the same rewrite in `main_sort_dest`,
            // before its writer reads the header.)
            self.apply_output_header_transform(move |header| {
                Ok(fgumi_sort::create_output_header(sort_order, &header))
            })?;
        }

        // Streaming sort does NOT register a SortFinalizeHook
        // (no output-path stats to log; the overall chain timing hook
        // registered by build() covers the full pipeline wall time).

        Ok(())
    }

    /// One sort's memory budget from the chain's `--max-memory`
    /// ([`Self::sort_memory`]): net of the source's read buffer for phase 1
    /// (`total`), and for the merge (`merge`) the same budget less at most one
    /// read-buffer chunk.
    ///
    /// # Errors
    ///
    /// When the read buffer leaves none.
    fn sort_budget(&self, max_memory: usize) -> Result<SortBudget> {
        // The source's read buffer (`sort --read-buffer`, already sized by the
        // command to a fraction of this budget) comes out of the budget, so
        // `--max-memory` stays the total.
        let total = sort_budget_net_of_read_buffer(max_memory, self.read_buffer)?;
        // The final merge starts after the input has been read to its end,
        // and from then on the read buffer holds at most the chunk being
        // served (it frees drained chunks once the stream ends), so the
        // merge's read-ahead gets the budget back but for one chunk.
        // Everything sized during phase 1 (the run buffer, consolidation)
        // keeps the reduced budget: the buffer is live then.
        let merge = max_memory
            .saturating_sub(self.read_buffer.min(fgumi_bam_io::read_buffer::MAX_CHUNK_SIZE));
        Ok(SortBudget { total, merge })
    }

    /// The read-stream policy of a sort's spill reads: the input's (the
    /// native input path's ratchet); with no native input, an explicit
    /// `--read-streams N` still applies to the spills (always seekable) and
    /// `auto` is one stream.
    fn spill_read_policy(&self) -> Arc<fgumi_bam_io::pread::ReadStreamsPolicy> {
        self.read_streams_policy.clone().unwrap_or_else(|| match self.spec.read_streams {
            fgumi_bam_io::ReadStreams::Auto => fgumi_bam_io::pread::ReadStreamsPolicy::fixed(1),
            fgumi_bam_io::ReadStreams::Fixed(n) => fgumi_bam_io::pread::ReadStreamsPolicy::fixed(n),
        })
    }

    /// The sorts of a chain with a coordinate-sorted grouped output, from the
    /// spec alone: whether a sort runs before `group` (the main sort) and
    /// whether one runs after `realign` (the trailing sort). `None` without a
    /// coordinate-sorted grouped output.
    fn side_sort_roles(&self) -> Option<SortRoles> {
        use crate::pipeline::chains::{SideBoundary, SideOrder};
        let coordinate = self.spec.side_outputs.iter().any(|side| {
            side.boundary == SideBoundary::Group && side.order == SideOrder::Coordinate
        });
        if !coordinate {
            return None;
        }
        let stages = &self.spec.stages;
        let after = |stage: Stage| stages.iter().position(|s| *s == stage);
        Some(SortRoles {
            has_main: after(Stage::Group).is_some_and(|g| stages[..g].contains(&Stage::Sort)),
            side: true,
            trailing: after(Stage::Realign).is_some_and(|r| stages[r..].contains(&Stage::Sort)),
        })
    }

    /// Sorts that share a descriptor budget. A coordinate side sort shares
    /// with any other sort; without one, the raw-read sort's merge can overlap
    /// the trailing sort's ingest and consolidation through the streaming
    /// consensus and realign stages. A lone trailing sort keeps its own budget.
    /// This does not create a memory gate for realign-only chains.
    fn temp_file_sort_roles(&self) -> Option<SortRoles> {
        if let Some(roles) = self.side_sort_roles().filter(|roles| roles.shared()) {
            return Some(roles);
        }
        let stages = &self.spec.stages;
        let realign = stages.iter().position(|s| *s == Stage::Realign)?;
        (stages[..realign].contains(&Stage::Sort) && stages[realign..].contains(&Stage::Sort))
            .then_some(SortRoles { has_main: true, side: false, trailing: true })
    }

    /// The chain's memory hand-off gate over `budget` bytes, created by the
    /// first sort that asks: only in a chain whose side sort shares it with
    /// another sort ([`SortRoles::shared`]). With no main sort the gate is
    /// created already released (`held = 0`), so the downstream sorts split
    /// the whole budget.
    fn chain_sort_gate(
        &mut self,
        budget: usize,
    ) -> Option<Arc<fgumi_pipeline_io::sort::MemoryGate>> {
        let roles = self.side_sort_roles().filter(|roles| roles.shared())?;
        let gate = self.side_sort.gate.get_or_insert_with(|| {
            let gate = fgumi_pipeline_io::sort::MemoryGate::new(budget as u64);
            if !roles.has_main {
                gate.publish(0);
            }
            gate
        });
        Some(Arc::clone(gate))
    }

    /// A sort's role on the chain's gate and its budget: the upstream sort
    /// (`downstream_sort` false) keeps `budget` and becomes the gate's main;
    /// a downstream sort becomes one of the gate's readers, its runs capped
    /// at `budget.total` and its merge at `M / n`. Without a gate
    /// ([`Self::chain_sort_gate`]) every sort keeps `budget` and no role.
    fn sort_gate_role(
        &mut self,
        downstream_sort: bool,
        memory: usize,
        budget: SortBudget,
    ) -> (SortGate, SortBudget) {
        let (Some(roles), Some(gate)) = (self.side_sort_roles(), self.chain_sort_gate(memory))
        else {
            return (SortGate::None, budget);
        };
        if !downstream_sort {
            return (SortGate::Main(gate), budget);
        }
        let downstream = roles.downstream();
        let merge = memory / downstream.get() as usize;
        (SortGate::Reader { gate, downstream }, SortBudget { total: budget.total, merge })
    }

    /// One sort's `--max-temp-files`. When sorts overlap
    /// ([`Self::temp_file_sort_roles`]) they split the open-file budget, `D` =
    /// the soft `RLIMIT_NOFILE` less [`CHAIN_FD_RESERVE`] and the handles
    /// several stream inputs hold: `auto` gives the main sort `D / 2` and each
    /// downstream sort an equal share of the rest (or of all of `D` with no
    /// main sort), each clamped to the derived range
    /// ([`fgumi_sort::shared_temp_file_limits`]); an explicit `N` is every
    /// sort's limit and must fit `D` at the chain's peak
    /// ([`fgumi_sort::shared_temp_file_peak`]). The split is logged once per
    /// chain. Otherwise the sort resolves its own limit
    /// ([`resolved_max_temp_files`]).
    ///
    /// # Errors
    ///
    /// When an explicit limit does not fit the open-file budget.
    fn sort_temp_file_limit(
        &mut self,
        limit: crate::commands::common::MaxTempFiles,
        downstream_sort: bool,
    ) -> Result<usize> {
        use crate::commands::common::MaxTempFiles;
        let stream_handles = match &self.spec.source {
            SourceSpec::AlignmentFiles { paths } => {
                crate::pipeline::steps::source::spliced_alignment::stream_handle_reservation(paths)
            }
            _ => 0,
        };
        let Some(roles) = self.temp_file_sort_roles() else {
            return Ok(resolved_max_temp_files(limit, stream_handles));
        };
        let soft = chain_soft_nofile();
        let reserve = CHAIN_FD_RESERVE + stream_handles;
        let n = roles.downstream().get() as usize;
        let (main, each) = match limit {
            MaxTempFiles::Auto => {
                let limits = fgumi_sort::shared_temp_file_limits(soft, reserve, roles.has_main, n);
                if !self.side_sort.limits_logged
                    && let Some(warning) = auto_temp_file_overrun(limits, n, soft, reserve)
                {
                    log::warn!("{warning}");
                }
                (limits.main, limits.downstream)
            }
            MaxTempFiles::Fixed(limit) => {
                if let Some(soft) = soft {
                    let budget = soft.saturating_sub(reserve);
                    let peak = fgumi_sort::shared_temp_file_peak(limit, roles.has_main, n);
                    ensure!(
                        peak as u64 <= budget,
                        "--sort::max-temp-files {limit}: the chain's {} sorts can hold {peak} \
                         temp files open at once, more than the {budget} the open-file limit \
                         leaves ({soft}, {reserve} reserved); lower \
                         --sort::max-temp-files or raise \"ulimit -n\"",
                        n + usize::from(roles.has_main)
                    );
                }
                (roles.has_main.then_some(limit), limit)
            }
        };
        if !self.side_sort.limits_logged {
            self.side_sort.limits_logged = true;
            log::info!("{}", shared_temp_file_line(roles, main, each, soft, reserve));
        }
        Ok(if downstream_sort {
            each
        } else {
            main.ok_or_else(|| anyhow!("a sort before group with no main-sort role"))?
        })
    }

    /// Claims the `sort-io` driver for `s` when it runs its spill writer
    /// (and its sink writer, if any) there (`SortSettings::io_detached`).
    /// Called before [`Self::wire_sort_core`] for every sort; at most one
    /// sort per chain may claim it (checked in debug builds), since every
    /// `io_detached` writer shares the one driver thread.
    fn note_io_detached(&mut self, s: &SortSettings) {
        #[cfg(debug_assertions)]
        if s.io_detached {
            assert!(
                self.sort_io_owner.is_none(),
                "{} and {} both run their writers on the sort-io driver \
                 (SortSettings::io_detached)",
                self.sort_io_owner.unwrap_or_default(),
                s.owner
            );
            self.sort_io_owner = Some(s.owner);
        }
        #[cfg(not(debug_assertions))]
        let _ = (self, s);
    }

    /// The sort core: input flatteners → phase-1 front → spill → merge supply
    /// → consolidation tail, appended to `pipeline` after `input.tail`. Reads
    /// only its arguments (and the `FGUMI_SORT_SERIAL_MERGE`,
    /// `FGUMI_SORT_RANGE_CLAIM` and `FGUMI_SORT_EXTRACT_ALL_WORKERS`
    /// diagnostics), never the builder's state; returns what a finisher's merge
    /// needs and what the caller folds into the builder (the refill hint, the
    /// drain-first flag, the standalone sort's stats handles, test probes).
    ///
    /// Every sort — including a sole-`[Stage::Sort]` standalone sort — runs
    /// through the streaming source → arena sort ingest → `SpillGather` →
    /// `SpillBlockCompress` → `SpillWrite` → `SortSpillDecompress` →
    /// `SortMerge` pipeline. `add_source` always runs first (even for `[Sort]`).
    ///
    /// ```text
    /// [BamTemplateBatch, DecodedRecordBatch, or RecordBatch at input.tail]
    ///     ↓ (TemplatesToRecordBatch if BamTemplateBatch;
    ///        DecodedRecordBatchToRecordBatch if DecodedRecordBatch — SAM source)
    /// RecordBatch (SAM, or fused non-Align/Correct upstream) │ BgzfBlockArena (BAM)
    ///     ↓ arena sort ingest:
    ///        RecordBatch → SortBuffer (Serial)
    ///        BAM → ReadBlocks → InflateToArena → Find*Boundaries →
    ///              Extract*Keys (Parallel) → Sort*Run
    ///     ↓ SpillGather (Serial) → SpillBlockCompress (Parallel) → SpillWrite (Serial)
    /// SortPhase1Event
    ///     ↓ SpillReadPlanner: branch 0 → PreadSpillSlices → SortSpillDecompress
    ///                         branch 1 → the merge (`SortCore::merge_input`)
    ///                         branch 2 → ConsolidateRuns → … │ NoConsolidation
    /// ```
    ///
    /// The finishers append the merge: `SortMerge<RecordBatchOutput>` →
    /// `DecodeFromRecords` ([`Self::wire_sort_stage`]), or
    /// `SortMerge<CompressibleBlockOutput>` emitting `OutputBlock`s
    /// ([`Self::wire_sort_blocks`]).
    ///
    /// With `s.fixed_queues` (a side sort's) every output queue of the sort's
    /// steps (and the finishers' merge) is
    /// [`FixedByteBounded`](crate::pipeline::core::queues::QueueSpec::FixedByteBounded),
    /// outside the run's queue budget; otherwise every one is budgeted.
    ///
    /// # Errors
    ///
    /// Returns an error if the spill directories cannot be created, the
    /// header's reference count overflows `u32`, or `SortBuffer` cannot be
    /// built.
    #[allow(clippy::too_many_lines)]
    fn wire_sort_core(
        pipeline: &PipelineBuilder,
        input: &SortInput<'_>,
        s: &SortSettings,
    ) -> Result<SortCore> {
        use crate::pipeline::core::step::Affinity;
        use crate::pipeline::steps::sort::{
            SortBuffer, SortSpillDecompress, SpillBlockCompress, SpillGather, SpillReadPlanner,
            SpillRunStats, SpillSupply, SpillWrite, SupplyDiagnostics,
        };
        use fgumi_sort::SortOrder;

        let SortPlan { pool, phases, caps } = s.plan.clone();
        let SortCaps { phase1: phase1_cap, phase2: phase2_cap } = caps;
        let SortBudget { total: total_memory, merge: merge_memory } = s.budget;
        let sort_order = s.order;
        let cell_tag = s.cell_tag;
        let resolved_max_temp_files = s.max_temp_files;
        // What the record-input `SortBuffer` reads — exactly its inputs, so
        // no knob can be set here and silently ignored (the chain once
        // configured it through the whole retired standalone sorter, whose
        // `max_temp_files` it never read back: #991). Everything else comes
        // straight from the settings: the spill codec and compression, the
        // Phase-2 thread count, `--max-temp-files`, and the output
        // compression (the finisher's). `--key-types` (template-coordinate
        // only) provisions the arena accumulator's dropped-lane variant, which
        // validates that dropped lanes are constant.
        let buffer_config = fgumi_pipeline_io::sort::SortBufferConfig {
            sort_order,
            memory_limit: total_memory,
            sort_threads: phases.phase1,
            cell_tag,
            key_types: s.key_types,
        };

        // NOTE: the legacy `build_sort_step` clamped the sorter's *initial*
        // in-memory capacity (768 MiB/thread) for standalone `--max-memory
        // auto`, relying on the retired standalone sorter's lazy buffer growth.
        // That knob does not carry over to the arena front used below
        // (`ReadBlocks`): it sizes its arena segment to the FULL budget, and
        // each run's cap leaves room in that budget for the run's sort refs
        // (`run_cap_for`), so a run whose records and refs fit `--max-memory`
        // sorts in memory with zero spills (see `ReadBlocks::new`). Capping the
        // segment would cap the run and force premature spills — the exact
        // wall-clock regression that doc warns against — so there is no
        // separate initial-capacity clamp here.

        let affinity = if s.threads >= 3 { Affinity::Worker(1) } else { Affinity::Reader };

        // One merge-wide demand and supply ledger per sort, shared by the
        // supply (`notify_delivered` after each delivery; the ledger's
        // outstanding-read bound) and the merge (`await_slot` on a stall;
        // the thread the delivery unparks). `SpillSupply` hands every
        // participant the same pair.
        let supply = SpillSupply::new();
        let merge_demand = Arc::clone(&supply.demand);
        // `--max-temp-files` consolidation runs through its own tail
        // (planner branch 2 → `ConsolidateRuns` → a second
        // `SpillBlockCompress` → `WriteConsolidatedRun`), present only when
        // the resolved limit can trigger. The CLI limit is always at least 2,
        // so every CLI sort has it; only `SortOptions` with a limit of 1 omit
        // it. Consolidation reads, decompression and compression are phase-1
        // work: the supply steps admit through a phased cap that the planner
        // switches to the phase-2 cap at `AllAnnounced` (no job can be in
        // flight then).
        let consolidation = fgumi_pipeline_io::sort::consolidation_can_trigger(
            resolved_max_temp_files,
        )
        .then(|| ConsolidationTail {
            registry: fgumi_pipeline_io::sort::ConsolidationRegistry::new(),
            demand: Arc::new(fgumi_sort::MergeDemand::new()),
            all_announced: Arc::new(std::sync::atomic::AtomicBool::new(false)),
            phased: fgumi_pipeline_core::PhasedCap::new(phase1_cap.clone(), phase2_cap.clone()),
        });
        // The cap the three planner-fed supply steps admit through.
        let supply_cap: Option<fgumi_pipeline_core::StepCap> = match &consolidation {
            Some(tail) => tail.phased.clone().map(fgumi_pipeline_core::StepCap::Phased),
            None => phase2_cap.clone().map(fgumi_pipeline_core::StepCap::Fixed),
        };
        // The merge supply: `SpillReadPlanner` (pool Serial) plans byte-range
        // reads of the spill files from the merge's demand and a read-ahead
        // budget derived from `--max-memory`; `PreadSpillSlices` performs
        // them on the pool; `SortSpillDecompress` parses the slices into
        // each slot's raw stash and decompresses its blocks. The spill reads
        // adopt the input's read-stream policy (the native input path's
        // ratchet); with no native input, an explicit `--read-streams N`
        // still applies to the spills (always seekable) and `auto` is one
        // stream (resolved by the caller, `SortSettings::spill_reads`).
        let spill_policy = Arc::clone(&s.spill_reads);
        // The runtime's `AllWorkers` rule: one `PreadSpillSlices` clone per
        // pool worker. Pinned against the built pipeline's own placement
        // plan by `spill_eligible_clones_match_the_planned_placement`.
        let spill_eligible = fgumi_pipeline_core::runtime::parallel_hosts(
            fgumi_pipeline_core::PoolPlacement::AllWorkers,
            None,
            pool,
            None,
        )
        .clone_count()
        .min(phases.phase2);
        let spill_slices = fgumi_bam_io::pread::SliceBufferPool::new(2 * pool + 8);
        let spill_hist =
            s.sort_stats.then(|| Arc::new(fgumi_pipeline_io::pread::RequestSizeHist::default()));
        let supply_diagnostics = spill_hist.as_ref().map(|hist| SupplyDiagnostics {
            ledger: Arc::clone(&supply.ledger),
            pool: Arc::clone(&spill_slices),
            hist: Arc::clone(hist),
            policy: Arc::clone(&spill_policy),
        });
        // Index each zstd coordinate / template-coordinate run's frames as
        // it is written or consolidated (the merge partitions runs by them),
        // at the stride the phase-1 front stamps on the run. The policy
        // (which orders and codecs index, and the budget floor) is
        // `fgumi-pipeline-io`'s; every indexing step follows its
        // `can_range()`.
        let range_eligibility = fgumi_pipeline_io::sort::RangeEligibility::for_sort(
            sort_order,
            s.temp_codec,
            phases.phase2,
            // `MergeWork` runs one clone per pool worker
            // (`AllWorkers`, pinned by `sort_chain_dag_has_merge_work`),
            // and each clone keeps at most one range job in progress.
            pool,
            serial_merge_from_env(s.diagnostics.serial_merge.as_deref()),
            merge_memory as u64,
        );
        // Who may claim range mode's jobs: the hidden A/B diagnostic,
        // resolved here like `FGUMI_SORT_SERIAL_MERGE` above.
        let claim_policy = fgumi_pipeline_io::sort::ClaimPolicy::from_env_value(
            s.diagnostics.range_claim.as_deref(),
        );
        #[cfg(test)]
        step_settings::record("SpillReadPlanner", || {
            format!(
                "total={total_memory} merge={merge_memory} phase2={} range={}",
                phases.phase2,
                range_eligibility.can_range()
            )
        });
        let planner = SpillReadPlanner::new(
            total_memory as u64,
            phases.phase2,
            spill_eligible,
            s.byte_limit,
            &supply,
            Arc::clone(&spill_slices),
        )
        .with_read_streams(Arc::clone(&spill_policy))
        .with_merge_memory(merge_memory as u64)
        .with_sort_stats(s.sort_stats)
        .with_phase1_threads(phases.phase1)
        .with_range_eligibility(range_eligibility)
        .with_fixed_output_limit(s.fixed_queues);
        // The gate's main publishes the hold of the merge the planner sizes:
        // both read the one `merge_memory` above.
        let gate_main = match &s.gate {
            SortGate::Main(gate) => {
                #[cfg(test)]
                step_settings::record("GateMain", || {
                    format!("owner={} merge={merge_memory}", s.owner)
                });
                Some(fgumi_pipeline_io::sort::GateMain::new(gate, merge_memory as u64))
            }
            SortGate::None | SortGate::Reader { .. } => None,
        };
        let planner = match &consolidation {
            Some(tail) => planner.with_consolidation(
                Arc::clone(&tail.demand),
                Arc::clone(&tail.all_announced),
                tail.phased.clone(),
            ),
            None => planner,
        };
        #[cfg(test)]
        let spill_inflight_slices = planner.merge_max_inflight_slices();
        // Phase-2 cap (`--merge-threads`): bounds concurrent spill reads and
        // decompression together with the terminal output compressor.
        let mut pread =
            fgumi_pipeline_io::pread::PreadSlices::spill(Arc::clone(&spill_slices), s.byte_limit)
                .with_fixed_output_limit(s.fixed_queues);
        if let Some(cap) = &supply_cap {
            pread = pread.with_step_cap(cap.clone());
        }
        if let Some(h) = &spill_hist {
            pread = pread.with_hist(Arc::clone(h));
        }
        let mut decompress = SortSpillDecompress::new(s.byte_limit, &supply);
        if let Some(cap) = &supply_cap {
            decompress = decompress.with_step_cap(cap.clone());
        }
        if let Some(tail) = &consolidation {
            decompress = decompress.with_consolidation_demand(
                Arc::clone(&tail.demand),
                Arc::clone(&tail.all_announced),
            );
        }
        // Standalone sort gets an end-of-run summary (records processed /
        // written / temporary chunks); the fused runall path does not (the
        // chain-level timing hook covers it). The slot is filled by
        // `SortMerge` on completion and read by `SortSummaryFinalizeHook`.
        let sort_stats_slot =
            s.summary.then(|| Arc::new(parking_lot::Mutex::new(None::<fgumi_sort::SortStats>)));
        // `SortMerge` is constructed by the finisher, not here, because its
        // output-framing strategy differs by position:
        //
        // - Terminal (`wire_sort_blocks`): `SortMerge<CompressibleBlockOutput>` frames each merged record as
        //   `[u32 LE block_size][body]` directly into a `DecompressedBlock`,
        //   wired straight to `BgzfCompress` — the former
        //   `SortMerge → SerializeRecordBatch → BgzfCompress` triple folded to
        //   `SortMerge → BgzfCompress` (lever 1: one fewer pool step, one
        //   fewer reorder stage, one fewer memcpy per record). The framing is
        //   byte-for-byte identical to the removed `SerializeRecordBatch`.
        // - Intermediate (`wire_sort_stage`): `SortMerge<RecordBatchOutput>` (the default) emits
        //   `RecordBatch` for the downstream `DecodeFromRecords`.

        let tail = input.tail;

        // If the upstream stage produced BamTemplateBatch (from Align or
        // Correct), flatten it to RecordBatch before feeding the sort ingest.
        // If it produced DecodedRecordBatch (a SAM source: `add_source`'s SAM
        // arm always decodes through `ParseSamChunk`, sort-first or not),
        // flatten that instead — `SortBuffer::Input = RecordBatch`, and a SAM
        // source never reaches the BAM-only arena front (`BgzfBlockArena`),
        // so this is the only path a SAM-sourced sort takes.
        let tail = if input.kind == ChainTailKind::BamTemplateBatch {
            use crate::pipeline::steps::templates_to_records::TemplatesToRecordBatch;
            pipeline.append_step(
                TemplatesToRecordBatch::new(s.byte_limit).with_phase_cap(phase1_cap.clone()),
                tail,
            )
        } else if matches!(input.kind, ChainTailKind::DecodedRecordBatch { .. }) {
            use crate::pipeline::steps::decoded_to_records::DecodedRecordBatchToRecordBatch;
            pipeline.append_step(
                DecodedRecordBatchToRecordBatch::new(s.byte_limit)
                    .with_phase_cap(phase1_cap.clone()),
                tail,
            )
        } else {
            // chain_tail_kind == RecordBatch (from ParseBamRecords in add_source);
            // anything else would be a bug caught at runtime.
            tail
        };

        // Phase-1 head — the block-parallel spill-write split for ALL sort
        // orders: `SortBuffer` (Serial: ingest + par-sort + emit sorted
        // chunks) → `SpillGather` (Serial: fan each chunk into raw blocks,
        // mint a dense ordinal) → `SpillBlockCompress` (Parallel + ByItemOrdinal:
        // compress blocks across the work-stealing pool) → `SpillWrite`
        // (Serial + Writer: demux blocks to per-file spill files, emit
        // `SortPhase1Event`). This mirrors the output BAM tail
        // (Serialize → BgzfCompress → WriteBgzfFile) so a single spill's
        // compression saturates cores instead of pinning one worker, while
        // keeping `SortBuffer` Serial (no N² rayon oversubscription). The head
        // emits `SortPhase1Event`, so `SortSpillDecompress`/`SortMerge` are
        // identical downstream regardless of order.
        //
        // A queryname sort shares one class table and one set of key
        // counters across its front and its summary.
        let qn_keys = fgumi_sort::QnSortState::new(s.sort_stats);
        // A template-coordinate sort collects its half-mapped templates' ends in
        // its front, and its merge says on each pair across contigs whether one
        // is at the pair's far end.
        let half_mapped_ends = Arc::<fgumi_sort::HalfMappedEnds>::default();
        // A sort leaves mimalloc's purge delay alone, as v0.7.0 did: on a
        // production-sized sort, align's retained 60 s delay cost 3–5 GiB of
        // peak RSS for no speed gain. Report it, since an align stage in the same
        // process may have raised it.
        log::debug!("sort: mimalloc purge delay {} ms", fgumi_sort::mi_purge_delay_ms());
        // Set by the arena front (below); the standalone sort's spill
        // accounting (`summary`).
        let mut drain_first = false;
        let mut summary_spill_stats = None;
        #[cfg(test)]
        let spill_stats_probe: Arc<SpillRunStats>;
        let phase1_tail = {
            let (temp_dirs, alloc) = fgumi_sort::create_sort_temp_dirs(&s.tmp_dirs)
                .map_err(|e| anyhow!("create spill temp dirs: {e}"))?;
            let temp_codec = s.temp_codec;
            let temp_compression = s.temp_compression;
            let temp_dirs = Arc::new(temp_dirs);
            let alloc = Arc::new(parking_lot::Mutex::new(alloc));
            let byte_limit = s.byte_limit;
            // Sort head: two cases depending on the source tail kind.
            // BgzfBlockArena (BAM): use the parallel-inflate front
            // (ReadBlocks → InflateToArena → the order's arena steps).
            // Else (RecordBatch from SAM or upstream stage): use SortBuffer.
            let head_tail = if input.kind == ChainTailKind::BgzfBlockArena {
                // BAM sort through the parallel-inflate arena front
                // (ReadBlocks → InflateToArena → …). Every order runs on the
                // split front (boundaries → key extraction → run sort).
                use fgumi_pipeline_io::sort::{
                    ArenaKeyExtractor, CoordinateKeys, InflateToArena, QuerynameKeys, ReadBlocks,
                    RunLedger, TemplateKeys,
                };
                use fgumi_sort::QuerynameComparator;
                let n_ref = u32::try_from(input.header.reference_sequences().len())
                    .map_err(|_| anyhow!("reference sequence count overflows u32"))?;
                // `total_memory` is the full in-memory budget (--max-memory ×
                // the effective sort-phase thread count, less the source's read
                // buffer and the input lane's allowance). ReadBlocks sizes its
                // arena segment to hold one full-budget run, so data that fits
                // the budget sorts entirely in memory with zero spills —
                // matching legacy.
                //
                // That budget holds a run's records AND its sort refs: one
                // ledger per sort sizes each run's arena cap from the previous
                // run's exact totals (`run_cap_for`). The ref width is known up
                // front except for template order under `--key-types auto`,
                // whose boundary step publishes it once the first record
                // chooses the lanes.
                let mut template_seed =
                    fgumi_sort::TemplateKeySeed::from_header(input.header, cell_tag, s.key_types);
                template_seed.set_half_mapped_ends(Arc::clone(&half_mapped_ends));
                let known_width = match sort_order {
                    SortOrder::Coordinate => CoordinateKeys::known_ref_width(&n_ref),
                    SortOrder::Queryname(_) => {
                        QuerynameKeys::<fgumi_sort::QnLex>::known_ref_width(&qn_keys)
                    }
                    SortOrder::TemplateCoordinate => TemplateKeys::known_ref_width(&template_seed),
                };
                let ledger = RunLedger::new(known_width);
                // The final run spills (and the arena is freed) when the merge
                // will run in range mode.
                #[cfg(test)]
                step_settings::record("ReadBlocks", || format!("total={total_memory}"));
                let read_blocks = ReadBlocks::new(total_memory, byte_limit, Arc::clone(&ledger))
                    .with_sort_stats(s.sort_stats)
                    .with_range_eligibility(range_eligibility);
                let read_blocks = match (&s.gate, &gate_main) {
                    (SortGate::Main(_), Some(main)) => read_blocks.with_memory_gate_main(main),
                    (SortGate::Reader { .. }, _) => bail!(
                        "{}: a downstream sort reads records, not BGZF blocks: it cannot take \
                         the arena front",
                        s.owner
                    ),
                    _ => read_blocks,
                };
                // The arena front is the only decode path standalone sort
                // takes, so the chain's CRC policy has to reach it here --
                // `BgzfDecompress` (which also honors `spec.verify_crc`) is
                // never on this path.
                let inflate = InflateToArena::new_with_crc(byte_limit, s.verify_crc)
                    .with_phase_cap(phase1_cap.clone())
                    .with_input_labels(s.input_labels.clone());
                // Phase-1 count sizes the per-run radix / comparator rayon
                // pools (`bounded_sort_pool`, `qname-sort`,
                // `sort_coordinate_refs`).
                let sort_threads = phases.phase1;
                // Diagnostic knob for the reader-exclusion measurement: let key
                // extraction run on the reader worker too. Read once, here.
                let extract_placement =
                    extract_placement_from_env(s.diagnostics.extract_all_workers.as_deref());
                let split_front = || SplitFront {
                    sort_threads,
                    byte_limit,
                    sort_stats: s.sort_stats,
                    cap: phase1_cap.clone(),
                    placement: extract_placement,
                    ledger: Arc::clone(&ledger),
                    memory_limit: total_memory,
                    input_labels: s.input_labels.clone(),
                };
                let t = pipeline.append_step(read_blocks, tail);
                let t = pipeline.append_step(inflate, t);
                let out = match sort_order {
                    SortOrder::TemplateCoordinate => {
                        // Template-coordinate: the split front. The seed carries
                        // the library / cell-barcode / `--key-types` machinery;
                        // the sort's first record chooses the key lanes.
                        append_split::<TemplateKeys>(pipeline, t, template_seed, split_front())
                    }
                    SortOrder::Queryname(QuerynameComparator::Lexicographic) => {
                        // Queryname: the read name IS the key, embedded in the
                        // record; runs sort 40-byte arena refs. The key state
                        // (class table, counters) is shared with the merge.
                        append_split::<fgumi_pipeline_io::sort::QuerynameKeys<fgumi_sort::QnLex>>(
                            pipeline,
                            t,
                            qn_keys.clone(),
                            split_front(),
                        )
                    }
                    SortOrder::Queryname(QuerynameComparator::Natural) => {
                        append_split::<fgumi_pipeline_io::sort::QuerynameKeys<fgumi_sort::QnNatural>>(
                            pipeline,
                            t,
                            qn_keys.clone(),
                            split_front(),
                        )
                    }
                    SortOrder::Coordinate => {
                        append_split::<fgumi_pipeline_io::sort::CoordinateKeys>(
                            pipeline,
                            t,
                            n_ref,
                            split_front(),
                        )
                    }
                };
                // The serial `sort-coord` driver (boundary scan, run sort, range
                // planning) is the phase-1 bottleneck; dispatch downstream-first
                // so its outputs drain.
                drain_first = true;
                out
            } else {
                #[cfg(test)]
                step_settings::record("SortBuffer", || {
                    format!(
                        "memory_limit={} sort_threads={}",
                        buffer_config.memory_limit, buffer_config.sort_threads
                    )
                });
                let mut sort_buffer = SortBuffer::new(buffer_config, input.header, byte_limit)
                    .map_err(|e| anyhow!("SortBuffer::new: {e}"))?
                    .with_affinity(affinity)
                    .with_queryname_keys(qn_keys.clone())
                    .with_half_mapped_ends(Arc::clone(&half_mapped_ends));
                if let Some(header) = &input.runtime_header {
                    sort_buffer = sort_buffer.with_runtime_header(header.clone(), buffer_config);
                }
                sort_buffer = sort_buffer
                    .with_phase_cap(phase1_cap.clone())
                    .with_range_eligibility(range_eligibility)
                    .with_fixed_output_limit(s.fixed_queues);
                sort_buffer = match (&s.gate, &gate_main) {
                    (SortGate::Main(_), Some(main)) => sort_buffer.with_memory_gate_main(main),
                    (SortGate::Reader { gate, downstream }, _) => {
                        use fgumi_pipeline_io::sort::{GateReader, MemoryGate};
                        let early = MemoryGate::default_early_limit(gate.budget());
                        sort_buffer.with_memory_gate_reader(
                            GateReader::new(gate, *downstream, early, s.owner)
                                .with_sort_stats(s.sort_stats),
                        )
                    }
                    _ => sort_buffer,
                };
                pipeline.append_step(sort_buffer, tail)
            };
            // `SpillGather` runs on the off-pool coordination driver
            // (`StepKind::Detached`, group `sort-coord`) alongside the sort
            // head, so it never contends a pool worker — the driver frames the
            // just-sorted chunk into blocks while the pool inflates/compresses.
            let serialize = SpillGather::new(byte_limit).with_fixed_output_limit(s.fixed_queues);
            // Compressed spill-block buffers circulate compress -> write ->
            // compress instead of being allocated per block.
            let spill_bufs = fgumi_pipeline_io::sort::SpillBufPool::new();
            // Index the runs the range merge can read (see
            // `range_eligibility`). Only a sort that can merge by range
            // indexes its runs: a forced-serial or too-few-threads sort
            // builds no frames and writes no index footers, so its runs
            // match the unindexed configuration.
            let indexable = range_eligibility.can_range();
            #[cfg(test)]
            step_settings::record("SpillBlockCompress", || {
                format!("codec={temp_codec:?} level={temp_compression} index={indexable}")
            });
            let compress = SpillBlockCompress::new(temp_codec, temp_compression, byte_limit)
                .with_step_cap(phase1_cap.clone().map(fgumi_pipeline_core::StepCap::from))
                .with_buf_pool(Arc::clone(&spill_bufs))
                .with_run_index(indexable)
                .with_fixed_output_limit(s.fixed_queues);
            // `--max-temp-files` bounds the live spill runs: `SpillWrite`
            // consolidates runs (at the spill compression level) whenever the
            // limit would be exceeded, so the merge never opens more files than
            // the resolved limit allows.
            let spill_stats = Arc::new(SpillRunStats::default());
            if s.summary {
                summary_spill_stats = Some(Arc::clone(&spill_stats));
            }
            #[cfg(test)]
            {
                spill_stats_probe = Arc::clone(&spill_stats);
            }
            // The phase-1 front (`ReadBlocks` / `SortBuffer`) owns the index
            // policy: the writer sparsifies or drops the runs' indexes as the
            // stride the front stamps on each run's blocks says.
            let write = SpillWrite::new(alloc, temp_codec, byte_limit, temp_dirs)
                .with_stats(spill_stats)
                .with_buf_pool(spill_bufs)
                .with_fixed_output_limit(s.fixed_queues);
            #[cfg(test)]
            step_settings::record("SpillWrite", || {
                // The limit reaches the writer only with consolidation.
                let limit = match &consolidation {
                    Some(_) => step_settings::max_temp_files(resolved_max_temp_files),
                    None => "none".to_string(),
                };
                format!("codec={temp_codec:?} max_temp_files={limit} detached={}", s.io_detached)
            });
            let write = match &consolidation {
                Some(tail) => {
                    write.with_consolidation(resolved_max_temp_files, Arc::clone(&tail.registry))
                }
                None => write,
            };
            // Lever 2, Phase-1 analogue: on the standalone-sort terminal,
            // detach the spill writer onto its own dedicated thread as well,
            // so the single serial spill-write stream stops occupying a pool
            // worker that could be running the compression-bound
            // `SpillBlockCompress`. One persistent writer thread for the whole run
            // (not one per spill chunk). Same gate as the terminal output
            // writer set above; every other chain keeps the pool-scheduled
            // `Serial + Affinity::Writer` spill writer.
            let write = if s.io_detached { write.with_detached() } else { write };
            let tail = pipeline.append_step(serialize, head_tail);
            let tail = pipeline.append_step(compress, tail);
            pipeline.append_step(write, tail)
        };
        // Fan-out (as for a rejects branch): the planner's read requests
        // (branch 0) feed `PreadSpillSlices → SortSpillDecompress`, a leaf;
        // its phase events (branch 1) go straight to `SortMerge`.
        let planner_tail = pipeline.append_step(planner, phase1_tail);
        let pread_tail = pipeline.append_step(pread, planner_tail);
        let decompress_tail = pipeline.append_step(decompress, pread_tail);
        let merge_input = (planner_tail.0, BranchIdx(1));
        // Branch 2: the consolidation tail, or a sink that refuses a job
        // when the limit cannot trigger (`SpillWrite` then starts none).
        let jobs = (planner_tail.0, BranchIdx(2));
        #[cfg(test)]
        let mut consolidation_class_table = None;
        match &consolidation {
            Some(tail) => {
                use fgumi_pipeline_io::sort::{ConsolidateRuns, WriteConsolidatedRun};
                let byte_limit = s.byte_limit;
                // One buffer pool for the tail: raw blocks go
                // `ConsolidateRuns` → compressor → pool, compressed ones
                // compressor → writer → pool (the phase-1 spill path's
                // pattern), so neither is allocated per block.
                let tail_bufs = fgumi_pipeline_io::sort::SpillBufPool::new();
                let consolidate = ConsolidateRuns::new(fgumi_bgzf::BGZF_MAX_BLOCK_SIZE, byte_limit)
                    .with_buf_pool(Arc::clone(&tail_bufs))
                    .with_merge_demand(Arc::clone(&tail.demand))
                    .with_supply_ledger(Arc::clone(&supply.ledger))
                    .with_class_table(Arc::clone(&qn_keys.table))
                    .with_fixed_output_limit(s.fixed_queues);
                #[cfg(test)]
                {
                    consolidation_class_table = Some(consolidate.class_table_for_test().cloned());
                }
                let mut compress =
                    SpillBlockCompress::new(s.temp_codec, s.temp_compression, byte_limit)
                        .named("SpillBlockCompressConsolidation")
                        .with_buf_pool(Arc::clone(&tail_bufs))
                        // Index the merged runs too, so consolidation keeps
                        // the range merge. The merged run's index replaces
                        // its inputs' indexes, which the phase-1 front
                        // already charged; the merge decision counts it in
                        // its `index_bytes`.
                        .with_run_index(range_eligibility.can_range())
                        .with_fixed_output_limit(s.fixed_queues);
                if let Some(p) = &tail.phased {
                    compress =
                        compress.with_step_cap(fgumi_pipeline_core::StepCap::Phased(Arc::clone(p)));
                }
                #[cfg(test)]
                step_settings::record("SpillBlockCompressConsolidation", || {
                    format!(
                        "codec={:?} level={} index={}",
                        s.temp_codec,
                        s.temp_compression,
                        range_eligibility.can_range()
                    )
                });
                #[cfg(test)]
                step_settings::record("WriteConsolidatedRun", || {
                    format!("codec={:?}", s.temp_codec)
                });
                let t = pipeline.append_step(consolidate, jobs);
                let t = pipeline.append_step(compress, t);
                pipeline.append_step(
                    WriteConsolidatedRun::new(s.temp_codec, Arc::clone(&tail.registry))
                        .with_buf_pool(tail_bufs),
                    t,
                );
            }
            None => {
                pipeline.append_step(fgumi_pipeline_io::sort::NoConsolidation, jobs);
            }
        }
        // While the merge is starved, pool workers walk the spill supply
        // (`SortSpillDecompress` and the steps before it) before the steps
        // after it, such as the output compressor — the merge parks on a
        // block only decompression can deliver. `cap_bytes = MAX`: this
        // step's output edge carries only setup events in the merge phase,
        // so its depth says nothing about demand. Applies under either base
        // walk direction, so a `SortBuffer`-fed sort (chain order) flips too.
        // The caller registers it under the sort's owner.
        let refill =
            RefillHint::new(merge_demand.starved_signal(), decompress_tail, u64::MAX, false);

        Ok(SortCore {
            merge_input,
            supply,
            supply_diagnostics,
            qn_keys,
            half_mapped_ends,
            claim_policy,
            refill,
            drain_first,
            stats_slot: sort_stats_slot,
            spill_stats: summary_spill_stats,
            gate_main,
            #[cfg(test)]
            probes: SortProbes {
                spill_inflight_slices,
                spill_eligible_clones: spill_eligible,
                spill_run_index: range_eligibility.can_range(),
                consolidation_class_table,
                spill_stats: spill_stats_probe,
            },
        })
    }

    /// The sort stage finisher: `SortMerge<RecordBatchOutput>` on `core`'s
    /// merge input, with its pooled-gather `MergeWork` on branch 1, then
    /// `DecodeFromRecords` (with `group_key_config`, and the aligner's
    /// `runtime_header` when one is pending). Returns the decoded-batch tail.
    /// Reads only its arguments.
    ///
    /// The merge-loop diagnostic honors `--sort-stats` as the terminal merge
    /// does; an intermediate sort is never standalone, so it has no stats slot.
    fn wire_sort_stage(
        pipeline: &PipelineBuilder,
        core: SortCore,
        s: &SortSettings,
        group_key_config: fgumi_bam_io::GroupKeyConfig,
        runtime_header: Option<crate::pipeline::core::header::HeaderHandle>,
    ) -> SortStageWired {
        use crate::pipeline::steps::parse::decode::DecodeFromRecords;
        use crate::pipeline::steps::sort::{RecordBatchOutput, SortMerge};

        let SortCore {
            merge_input,
            supply,
            supply_diagnostics,
            qn_keys,
            half_mapped_ends,
            claim_policy,
            gate_main,
            ..
        } = core;
        let (mut merge, merge_work) = SortMerge::<RecordBatchOutput>::new(s.order, s.byte_limit)
            .with_sort_stats(s.sort_stats)
            .with_claim_policy(claim_policy)
            .with_fixed_output_limit(s.fixed_queues)
            // Same pooled fast-path gather as the terminal merge (see
            // `wire_sort_blocks`): a large in-memory intermediate sort feeding
            // group/consensus gathers its single sorted chunk on the pool
            // rather than serially on the detached thread. Window sized
            // from the effective phase-2 count (`--merge-threads` within
            // `--threads`).
            .with_pooled_gather(s.plan.phases.phase2, s.plan.caps.phase2.clone());
        merge = merge
            .with_spill_supply(&supply)
            .with_supply_diagnostics(supply_diagnostics)
            .with_class_table(Arc::clone(&qn_keys.table));
        if s.order == fgumi_sort::SortOrder::TemplateCoordinate {
            merge = merge.with_half_mapped_ends(half_mapped_ends);
        }
        if let Some(main) = gate_main {
            merge = merge.with_memory_gate_main(main);
        }
        #[cfg(test)]
        let merge_class_tables =
            (Arc::clone(&qn_keys.table), merge.class_table_for_test().cloned());
        let merge_tail = pipeline.append_step(merge, merge_input);
        // Branch 1: the gather jobs (see `wire_sort_blocks`).
        pipeline.append_step(merge_work, (merge_tail.0, BranchIdx(1)));
        let mut decode = DecodeFromRecords::new(group_key_config, s.byte_limit);
        if let Some(header) = runtime_header {
            decode = decode.with_runtime_header(header);
        }
        let tail = pipeline.append_step(decode, merge_tail);
        SortStageWired {
            tail,
            #[cfg(test)]
            merge_class_tables,
        }
    }

    /// The main output of a chain that ends in a sort into `order`: the
    /// sort-order rewrite of the builder's output header
    /// ([`Self::apply_output_header_transform`]), then
    /// [`Self::main_output_dest`], which reads the rewritten header.
    ///
    /// # Errors
    ///
    /// When `spec.sink` is not a BAM or CRAM output (the validator rejects
    /// such a spec first), or the header rewrite fails.
    fn main_sort_dest(&mut self, order: fgumi_sort::SortOrder) -> Result<OutputDest> {
        ensure!(
            matches!(
                self.spec.sink,
                SinkSpec::Bam(_)
                    | SinkSpec::BamWithIndex(_)
                    | SinkSpec::Cram { .. }
                    | SinkSpec::CramWithIndex { .. }
            ),
            "a terminal sort writes BAM or CRAM, not {}",
            self.spec.sink.name()
        );
        self.apply_output_header_transform(move |header| {
            Ok(fgumi_sort::create_output_header(order, &header))
        })?;
        Ok(self.main_output_dest())
    }

    /// The sort sink: a terminal sort's merge ([`Self::wire_sort_blocks`])
    /// and its own output writer, writing `dest`. In this order: the merge,
    /// which may compress the blocks its output refuses with the settings
    /// derived from `dest` ([`OutputDest::merge_compression`]: its level and
    /// whether it is indexed, none for CRAM); then the writer
    /// (`wire_output_writer`), fed the merge's output blocks with those
    /// settings and its output-depth gate. When `s.io_detached` the writer
    /// runs on the sort's I/O driver and its compressor shares the phase-2
    /// cap; otherwise neither. A side sort's sink (`s.fixed_queues`) declares
    /// the writer's queues fixed-limit and its writer non-sticky, like every
    /// other step of that sort. No file is created here: the writer's `dest`
    /// says when (`OutputDest::creation`).
    ///
    /// `dest` is resolved by the caller before the sink is wired, header
    /// included: the sink rewrites no header. The chain's main output is
    /// [`Self::main_sort_dest`]; a coordinate-sorted side output's is built by
    /// [`Self::wire_side_sort`].
    ///
    /// # Errors
    ///
    /// As `wire_output_writer`.
    fn wire_sort_sink(
        &mut self,
        core: SortCore,
        s: &SortSettings,
        dest: OutputDest,
    ) -> Result<SortSinkWired> {
        let compression = dest.merge_compression();
        let blocks = Self::wire_sort_blocks(&self.pipeline, core, s, compression);
        let feed = WriterFeed::SortBlocks { compression, depth: Some(blocks.depth) };
        let placement = WriterPlacement {
            phase_cap: if s.io_detached { s.plan.caps.phase2.clone() } else { None },
            detached: s.io_detached,
            sticky: !s.fixed_queues,
            fixed_queues: s.fixed_queues,
        };
        let tail = self.wire_output_writer(blocks.tail, feed, placement, dest)?;
        Ok(SortSinkWired {
            tail,
            #[cfg(test)]
            merge_class_tables: blocks.merge_class_tables,
            #[cfg(test)]
            depths: (blocks.merge_depth, self.output_writer_depth.take()),
        })
    }

    /// The terminal merge: `SortMerge<CompressibleBlockOutput>` on `core`'s
    /// merge input, with its pooled-gather `MergeWork` on branch 1. Its range
    /// merge may compress the blocks its output refuses with `compression`
    /// (`None` for a CRAM output, which packs raw records itself), the
    /// settings the output compressor must be built with to pass those
    /// through. Returns the output-block tail and the output-depth gate the
    /// compressor counts its pops on. Reads only its arguments.
    ///
    /// The merge frames merged records directly into `OutputBlock::Raw`
    /// blocks (lever 1): no `SerializeRecordBatch` step (and so no extra
    /// reorder stage) — the framing is byte-for-byte identical to what that
    /// step produced, but emitted on the already-in-order `Detached` merge
    /// thread, dropping one pool step and one memcpy per record.
    fn wire_sort_blocks(
        pipeline: &PipelineBuilder,
        core: SortCore,
        s: &SortSettings,
        compression: Option<fgumi_pipeline_io::sort::OutputCompression>,
    ) -> SortBlocksWired {
        use crate::pipeline::steps::sort::{CompressibleBlockOutput, SortMerge};

        let SortCore {
            merge_input,
            supply,
            supply_diagnostics,
            qn_keys,
            half_mapped_ends,
            claim_policy,
            stats_slot,
            spill_stats,
            gate_main,
            ..
        } = core;
        let depth = Arc::<fgumi_pipeline_io::output_compress::OutputDepth>::default();
        let merge_builder = SortMerge::<CompressibleBlockOutput>::new(s.order, s.byte_limit)
            .with_sort_stats(s.sort_stats)
            .with_claim_policy(claim_policy)
            // The range merge's thread may compress the blocks its output
            // refuses, with the settings the output compressor is built
            // from, for `BgzfCompress` to pass through.
            .with_output_depth(Arc::clone(&depth))
            .with_fixed_output_limit(s.fixed_queues);
        #[cfg(test)]
        step_settings::record("SortMerge<CompressibleBlockOutput>", || {
            format!("output_compression={compression:?}")
        });
        let merge_builder = match compression {
            Some(settings) => merge_builder.with_output_compression(settings),
            None => merge_builder,
        };
        let (mut merge, merge_work) = merge_builder
            // Fan the in-memory fast-path gather across the phase-2
            // (merge) thread budget: the single already-sorted chunk
            // is gathered into output blocks by `MergeWork` on the
            // pool instead of on the lone detached thread, removing
            // the flat serial gather that otherwise floors the
            // in-memory sort's wall clock. The window is sized from
            // the effective phase-2 count (`--merge-threads` within
            // `--threads`).
            // `with_pooled_gather` creates the inbox and returns the
            // matching `MergeWork` step, wired on branch 1 below.
            .with_pooled_gather(s.plan.phases.phase2, s.plan.caps.phase2.clone());
        if let Some(slot) = &stats_slot {
            merge = merge.with_stats_slot(Arc::clone(slot));
        }
        if let Some(spill_stats) = &spill_stats {
            merge = merge.with_spill_stats(Arc::clone(spill_stats));
        }
        merge = merge
            .with_spill_supply(&supply)
            .with_supply_diagnostics(supply_diagnostics)
            .with_class_table(Arc::clone(&qn_keys.table));
        if s.order == fgumi_sort::SortOrder::TemplateCoordinate {
            merge = merge.with_half_mapped_ends(half_mapped_ends);
        }
        if let Some(main) = gate_main {
            merge = merge.with_memory_gate_main(main);
        }
        if let Some(notice) = &s.merge_notice {
            merge = merge.with_start_notice(notice.clone());
        }
        #[cfg(test)]
        let merge_class_tables =
            (Arc::clone(&qn_keys.table), merge.class_table_for_test().cloned());
        #[cfg(test)]
        let merge_depth = merge.output_depth_for_test().cloned();
        let merge_tail = pipeline.append_step(merge, merge_input);
        // Branch 1: the gather jobs, run on the pool under the phase-2
        // cap (like the output compressor). Appended before the writer's
        // steps, so the drain-first walk visits compression first.
        pipeline.append_step(merge_work, (merge_tail.0, BranchIdx(1)));
        SortBlocksWired {
            tail: merge_tail,
            depth,
            #[cfg(test)]
            merge_class_tables,
            #[cfg(test)]
            merge_depth,
        }
    }

    /// Template-coordinate order keys for grouped output, resolved against the
    /// same header decode uses.
    fn output_order_keys(&self) -> crate::pipeline::chains::commands::dedup_order::OrderKeys {
        use crate::pipeline::core::header::HeaderHandle;
        crate::pipeline::chains::commands::dedup_order::OrderKeys::new(
            self.pending_header_handle
                .clone()
                .unwrap_or_else(|| HeaderHandle::from_header(self.header.clone())),
        )
    }

    /// Group-specific step sequence:
    ///
    /// `GroupByPosition` →
    /// `ProcessOrdered` (filter + UMI assign + metrics accumulation) →
    /// `MiAssign` (serial MI counter) →
    /// `ProcessWithWorkerState` (serialize records with MI tags) — **Terminal only**.
    ///
    /// For [`StagePosition::Terminal`], all four steps are appended and the
    /// chain tail is [`DecompressedBlock`] (bytes ready for `BgzfCompress`).
    ///
    /// For [`StagePosition::Intermediate`], only the first three steps are
    /// appended; the chain tail stays as [`BatchedProcessedPositionGroups`] so
    /// the consensus stages (`add_simplex`/`add_duplex`/`add_codec`) can prepend
    /// `templates_to_mi_step` and consume it. This is the fused group→consensus
    /// path.
    ///
    /// Accepts both template-coordinate-sorted and (with `--allow-unmapped`)
    /// queryname-sorted inputs, matching `GroupReadsByUmi::execute`'s validation.
    ///
    /// Registers an always-run `GroupFinalizeHook` for the summary banner, and a
    /// success-only `GroupMetricsFinalizeHook` for the metrics files and timer.
    /// The chain-level [`StageTimingFinalizeHook`] is registered by
    /// [`Self::build`] (not here), so it captures the correct `Instant`.
    ///
    /// # Errors
    ///
    /// Returns errors if the sort order is wrong or if the group options are
    /// missing from the spec bag.
    ///
    /// [`BatchedProcessedPositionGroups`]: crate::pipeline::steps::group::position::BatchedProcessedPositionGroups
    /// [`DecompressedBlock`]: crate::pipeline::steps::types::DecompressedBlock
    #[allow(clippy::too_many_lines)]
    fn add_group(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::{InputOrdering, warn_unwired_pipeline_flags};
        use crate::half_mapped::HalfMappedMode;
        use crate::logging::OperationTimer;
        use crate::per_thread_accumulator::PerThreadAccumulator;
        use crate::pipeline::chains::commands::group::{
            GroupFinalizeHook, GroupMetricsFinalizeHook, build_group_assign_step,
            build_group_finish_step, build_group_mi_assign_step, build_group_process_step,
            build_group_serialize_step,
        };
        use crate::pipeline::steps::group::join::JoinHalfMapped;
        use crate::pipeline::steps::group::position::GroupByPosition;
        use crate::pipeline::steps::group::processor::GroupProcessor;
        use crate::sam::SamTag;
        use log::{info, warn};

        let group = self
            .spec
            .stage_opts
            .group
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Group options missing from StageOptionsBag"))?;

        // Reject the same incompatible flag combinations that standalone
        // `fgumi group` rejects up front, so the runall path enforces them too
        // (S5c2-003). These read the user-supplied `strategy`/`no_umi`/
        // `min_umi_length` (not the derived `effective_*`), matching
        // `GroupReadsByUmi::execute`.
        crate::pipeline::chains::validate::validate_group_arguments(group)?;

        // Resolve source path for log messages only.
        let input_path = self.resolve_log_input_path();
        let output_path = self.spec.sink.output_path().clone();

        let timer = OperationTimer::new("Grouping reads by UMI");

        info!("Starting group");
        info!("Input: {}", input_path.display());
        info!("Output: {}", output_path.display());
        info!("Strategy: {:?}", group.effective_strategy);
        info!("Edits: {}", group.effective_edits);
        if group.no_umi {
            info!("No-UMI mode: grouping by position only");
        }
        crate::commands::common::log_index_threshold(
            group.effective_strategy,
            group.effective_edits,
            group.index_threshold,
        );
        if group.allow_unmapped {
            info!("Allow unmapped: enabled (unmapped templates will be grouped by UMI only)");
            warn!(
                "WARNING: All unmapped reads are placed in a single position group. \
                 Reads with identical/similar UMIs will be grouped together even if they \
                 originate from different genomic locations."
            );
            if matches!(
                group.strategy,
                crate::assigner::Strategy::Edit
                    | crate::assigner::Strategy::Adjacency
                    | crate::assigner::Strategy::Paired
            ) {
                warn!(
                    "WARNING: For paired UMIs (e.g., ACGT-TGCA), edit distance is computed \
                     on the concatenated sequence with dashes removed. With --edits {}, \
                     only {} mismatch(es) allowed across ALL bases.",
                    group.edits, group.edits
                );
            }
        }

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        let num_threads = self.spec.threading.num_threads();
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        // Record-ordering precondition + info/warn logging
        // (`require_group_input_ordering`). `group`'s legacy non-chain call
        // site was retired in the C4 cutover, so the chain is now the only
        // path that reaches this helper — kept as its own function (rather
        // than inlined here) so a future second caller cannot drift on
        // accepted orders, error text, or logging.
        let ordering = crate::commands::common::require_group_input_ordering(
            &self.header,
            group.allow_unmapped,
        )?;

        // The half-mapped join streams the input as it is sorted. It joins the half-mapped
        // templates `fgumi zipper` stamped "first" (its default), deciding per record from `tc`;
        // unstamped ones are left where they are, as `--no-half-mapped-join` leaves them. It keeps
        // a quarter of `--max-memory` and the queues the rest (see `half_mapped_budgets`),
        // spilling to disk past its share. Query-grouped input (`--allow-unmapped`) is not in the
        // order the join streams, stamped or not, so nothing is joined on it.
        let mut half_mapped = group.half_mapped_mode();
        if half_mapped == HalfMappedMode::Join && ordering == InputOrdering::QueryGroupedUnmapped {
            info!(
                "Input is query-grouped, not template-coordinate sorted: half-mapped pairs are \
                 grouped as with --no-half-mapped-join"
            );
            half_mapped = HalfMappedMode::Separate;
        }
        let join = half_mapped == HalfMappedMode::Join;
        let join_budget = if join {
            let budgets =
                half_mapped_budgets(self.spec.queue_memory.calculate_memory_limit(num_threads)?);
            self.half_mapped_queue_budget = Some(budgets.queues);
            budgets.join
        } else {
            0
        };
        let tail = self.current_tail.expect("add_group called before add_source");

        // Tag constants per SAM specification.
        let raw_tag: [u8; 2] = *SamTag::RX;
        let assign_tag_bytes: [u8; 2] = *SamTag::MI;

        // Build filter configuration from GroupOptions fields (mirrors
        // GroupReadsByUmi::execute's construction of filter_config).
        let filter_config = crate::template_filter::TemplateFilterConfig {
            umi_tag: raw_tag,
            min_mapq: group.min_map_q,
            include_non_pf: group.include_non_pf_reads,
            min_umi_length: group.min_umi_length,
            no_umi: group.no_umi,
            allow_unmapped: group.allow_unmapped,
        };

        // Per-thread metric accumulators.
        let accumulators =
            PerThreadAccumulator::<crate::commands::group::GroupMetricsAccumulator>::new(
                num_threads,
            );
        let accumulators_for_process = Arc::clone(&accumulators);

        // If a downstream consensus stage in THIS chain requested `--metrics`,
        // construct the shared T1 captures now (before that stage's own
        // add_simplex/add_duplex/add_codec runs) so both the T1 tap closure in
        // build_group_process_step and that stage's FinalizeHook share one
        // accumulator Arc. `self.spec.stage_opts.{simplex,duplex,codec}` are
        // themselves consensus-feature-gated, so the whole peek is gated. The
        // header/library index are built below, only when metrics are on.
        #[cfg(feature = "consensus")]
        let consensus_metrics: Option<
            Arc<crate::inline_metrics_collector::ConsensusMetricsCaptures>,
        > = if let Some(simplex) = self
            .spec
            .stages
            .contains(&Stage::Simplex)
            .then_some(self.spec.stage_opts.simplex.as_ref())
            .flatten()
            .filter(|s| s.metrics.is_some())
        {
            Some(Arc::new(build_consensus_metrics_captures(
                simplex.metrics.as_ref().unwrap(),
                simplex.intervals.as_ref(),
                num_threads,
                crate::inline_metrics_collector::ConsensusMetricsSlot::new_simplex,
            )?))
        } else if let Some(duplex) = self
            .spec
            .stages
            .contains(&Stage::Duplex)
            .then_some(self.spec.stage_opts.duplex.as_ref())
            .flatten()
            .filter(|d| d.metrics.is_some())
        {
            Some(Arc::new(build_consensus_metrics_captures(
                duplex.metrics.as_ref().unwrap(),
                duplex.intervals.as_ref(),
                num_threads,
                || crate::inline_metrics_collector::ConsensusMetricsSlot::new_duplex(false),
            )?))
        } else if let Some(codec) = self
            .spec
            .stages
            .contains(&Stage::Codec)
            .then_some(self.spec.stage_opts.codec.as_ref())
            .flatten()
            .filter(|c| c.metrics.is_some())
        {
            Some(Arc::new(build_consensus_metrics_captures(
                codec.metrics.as_ref().unwrap(),
                codec.intervals.as_ref(),
                num_threads,
                || crate::inline_metrics_collector::ConsensusMetricsSlot::new_duplex(false),
            )?))
        } else {
            None
        };
        #[cfg(not(feature = "consensus"))]
        let consensus_metrics: Option<
            Arc<crate::inline_metrics_collector::ConsensusMetricsCaptures>,
        > = None;

        self.consensus_metrics_captures.clone_from(&consensus_metrics);

        // Only `build_group_process_step`'s T1 metrics tap reads these, and that
        // tap fires only when a downstream consensus stage requested metrics
        // (i.e. `consensus_metrics` is `Some`). Build them solely in that case so
        // a metrics-off chain (the default) pays neither the header clone nor the
        // `LibraryIndex::from_header` construction, and retains neither.
        let (header_arc, library_index_arc) = if consensus_metrics.is_some() {
            (
                Some(Arc::new(self.header.clone())),
                Some(Arc::new(fgumi_bam_io::LibraryIndex::from_header(&self.header)?)),
            )
        } else {
            (None, None)
        };

        let assigner_pool = stage_assigner_pool(num_threads);

        // Groups are written here or by the side output; a fused consensus stage
        // reads templates, not records, and needs no record order. Query-grouped
        // input has no template-coordinate order to keep.
        let writes_groups = position == StagePosition::Terminal
            || self.spec.side_output(crate::pipeline::chains::SideBoundary::Group).is_some();
        let order_keys = (writes_groups && crate::sam::is_template_coordinate_sorted(&self.header))
            .then(|| Arc::new(self.output_order_keys()));

        // ── Step factories (see chains::commands::group) ──────────────────
        let processor = Arc::new(GroupProcessor {
            strategy: group.effective_strategy,
            effective_edits: group.effective_edits,
            index_threshold: group.index_threshold,
            raw_tag,
            no_umi: group.no_umi,
            assigner_pool,
            filter_config,
            accumulators: accumulators_for_process,
            consensus_metrics,
            order_keys,
            assign_census: group.assign_census.is_some(),
            header: header_arc,
            library_index: library_index_arc,
            realign_contigs: group.realign_window.then(|| {
                Arc::new(crate::realign::window_group::ContigNames::from_header(&self.header))
            }),
            half_mapped,
            end_reader: crate::half_mapped::EndReader::for_strategy(
                raw_tag,
                group.no_umi,
                group.effective_strategy,
                group.effective_edits,
                group.min_umi_length,
            ),
        });
        let mi_assign_step = build_group_mi_assign_step(self.tuning.per_step_byte_limit);

        // Wire GroupByPosition → ProcessOrdered → MiAssign (always appended).
        // With --verify, the position grouper strictly checks template-coordinate
        // order as records stream through the serial step. When it joins, it warns on input that
        // mixes stamped and unstamped half-mapped templates or pairs across contigs (without the
        // join nothing is joined, so the mix changes nothing).
        let mixed_half_mapped_warned = Arc::new(std::sync::atomic::AtomicBool::new(false));
        let mut group_by_position = GroupByPosition::new(self.tuning.per_step_byte_limit)
            .with_cross_placement_boundaries(join);
        if join {
            group_by_position = group_by_position.warning_on_mixed_stamping(
                JoinCommand::Group,
                Arc::clone(&mixed_half_mapped_warned),
            );
        }
        if !group.allow_unmapped {
            group_by_position = group_by_position.splitting_unmapped();
        }
        if group.verify {
            group_by_position = match &self.pending_header_handle {
                Some(header) => group_by_position.verifying_runtime(header.clone()),
                None => group_by_position.verifying(&self.header),
            };
        }
        let tail = self.pipeline.append_step(group_by_position, tail);
        let half_mapped_counts = if join {
            // The half-mapped join: assign each group in parallel, then join the half-mapped
            // templates to their molecules in input order, then finish the groups in parallel.
            let budget = usize::try_from(join_budget).unwrap_or(usize::MAX);
            let counts =
                Arc::new(parking_lot::Mutex::new(crate::half_mapped::block::JoinCounts::default()));
            let assign_step =
                build_group_assign_step(self.tuning.per_step_byte_limit, Arc::clone(&processor));
            let finish_step =
                build_group_finish_step(self.tuning.per_step_byte_limit, Arc::clone(&processor));
            let join_step = JoinHalfMapped::new(
                processor,
                budget,
                &self.header,
                self.half_mapped_spill_dir(),
                Arc::clone(&counts),
                self.tuning.per_step_byte_limit,
            );
            let tail = self.pipeline.append_step(assign_step, tail);
            let tail = self.pipeline.append_step(join_step, tail);
            let tail = self.pipeline.append_step(finish_step, tail);
            self.current_tail = Some(tail);
            Some(counts)
        } else {
            let process_step = build_group_process_step(self.tuning.per_step_byte_limit, processor);
            let tail = self.pipeline.append_step(process_step, tail);
            self.current_tail = Some(tail);
            None
        };
        let tail = self.current_tail.expect("set above");
        let tail = self.pipeline.append_step(mi_assign_step, tail);

        // `--group::output`: tee the MI-assigned batches to the side writer.
        // Only an intermediate group carries one (the validator rejects a
        // side output on a terminal group, whose output is `--output`, and a
        // second side output at this boundary).
        let spec: &ChainSpec = self.spec;
        let side_output = spec.side_output(crate::pipeline::chains::SideBoundary::Group);
        let side_output_path = side_output.map(|side| side.path.clone());

        if position == StagePosition::Terminal {
            // Terminal: append SerializeGroups so the chain tail is DecompressedBlock,
            // ready for BgzfCompress → WriteBgzfFile.
            let serialize_step = build_group_serialize_step(
                self.tuning.per_step_byte_limit,
                assign_tag_bytes,
                Arc::clone(&self.progress_records),
            );
            let tail = self.pipeline.append_step(serialize_step, tail);
            self.current_tail = Some(tail);
            // tail is DecompressedBlock (serialized bytes) after SerializeGroups
            // → SerializedBytes.
            self.chain_tail_kind = ChainTailKind::SerializedBytes;
        } else {
            // Intermediate: leave tail as BatchedProcessedPositionGroups so the
            // next stage (add_simplex / add_duplex / add_codec) can wire
            // TemplatesToMiGroups instead of GroupByMi.
            let tail = match side_output {
                Some(side) => {
                    use crate::pipeline::steps::serialize_processed::build_tee_processed_groups_step;
                    let tee = build_tee_processed_groups_step(
                        self.tuning.per_step_byte_limit,
                        assign_tag_bytes,
                    );
                    self.wire_stage_tee(tee, tail, side)?
                }
                None => tail,
            };
            self.current_tail = Some(tail);
            self.chain_tail_kind = ChainTailKind::BatchedProcessedPositionGroups;
        }

        // A terminal `group` (standalone, or `sort→group` / `correct→group`) is
        // drain-bound: the serial `GroupByPosition → process → MiAssign →
        // SerializeGroups` spine is fed by the N-way parallel decompress front.
        // Under the default upstream-first scheduler the workers pile onto the
        // spine's mutex and park on the OS condvar (profiler-confirmed contention
        // in `OutputHandles::retry` / `TypedStep::try_run_erased`), which cost
        // threaded `group` ~7–11% vs the pre-chain-builder runtime. Opt this shape
        // into the downstream-first `DrainFirstScheduler`. A group fused into a
        // consensus stage (Intermediate) is production-bound and does not qualify
        // — see `grouping_stage_wants_drain_first`. Only ever set the flag true,
        // never clear it: a sort source may already have set it in `add_sort`.
        if grouping_stage_wants_drain_first(Stage::Group, position) {
            self.use_drain_first_scheduler = true;
        }

        // The assign tag is always `MI` (`assign_tag_bytes == *SamTag::MI`, a
        // pub const). On the Terminal path it was passed to the serialize step
        // above; on the Intermediate (fused group→consensus) path the consensus
        // stages re-derive it from `*SamTag::MI` directly (see
        // `templates_to_mi_step`), so it is not carried on `ChainBuilder`.

        // Register the group finalize hooks: the summary always, the metrics files
        // and completion lines only after a successful run.
        // The chain-level StageTimingFinalizeHook is inserted at index 0 by
        // build() after all stages have been added — that way a single timer
        // covers the full pipeline run regardless of how many stages there are.
        self.finalize.push(Box::new(GroupFinalizeHook { accumulators: Arc::clone(&accumulators) }));
        self.finalize_on_success.push(Box::new(GroupMetricsFinalizeHook {
            accumulators,
            output_path,
            family_size_histogram: group.family_size_histogram.clone(),
            grouping_metrics: group.grouping_metrics.clone(),
            metrics_prefix: group.metrics_prefix.clone(),
            assign_census: group.assign_census.clone(),
            side_output: side_output_path,
            timer,
            half_mapped: half_mapped_counts,
            mixed_half_mapped_warned,
        }));

        Ok(())
    }

    // ----------------------------------------------------------------------
    // Consensus stages (simplex / duplex / codec).
    //
    // The full method bodies below are compiled only with the `consensus`
    // feature, which gates the consensus command modules and their option
    // types. When the crate is built without `consensus`, the consensus CLI
    // commands and option-bag slots are compiled out, so these stages are
    // unreachable — but `add_stage`'s match must still resolve all three
    // `Stage` variants. These stubs provide that resolution and fail loudly
    // if ever reached.
    // ----------------------------------------------------------------------
    // `&mut self` matches the consensus-enabled signatures so the call sites are
    // identical; the stub bails before touching any field, hence `unused_self`.
    #[cfg(not(feature = "consensus"))]
    #[allow(clippy::unused_self)]
    fn add_simplex(&mut self, _position: StagePosition) -> Result<()> {
        bail!("fgumi was built without consensus support; rebuild with `--features consensus`")
    }

    #[cfg(not(feature = "consensus"))]
    #[allow(clippy::unused_self)]
    fn add_duplex(&mut self, _position: StagePosition) -> Result<()> {
        bail!("fgumi was built without consensus support; rebuild with `--features consensus`")
    }

    #[cfg(not(feature = "consensus"))]
    #[allow(clippy::unused_self)]
    fn add_codec(&mut self, _position: StagePosition) -> Result<()> {
        bail!("fgumi was built without consensus support; rebuild with `--features consensus`")
    }

    #[cfg(not(feature = "consensus"))]
    #[allow(clippy::unused_self)]
    fn add_metrics(&mut self, _position: StagePosition) -> Result<()> {
        bail!("fgumi was built without consensus support; rebuild with `--features consensus`")
    }

    /// Metrics-only terminal stage (`simplex-metrics` / `duplex-metrics`):
    ///
    /// `GroupByMi` → [`MetricsSink`] (a `Parallel`, `Outputs = ()` sink).
    ///
    /// Reuses the parallel BAM decode + MI-grouping front end the consensus
    /// stages use, then records each batch's coordinate-group metrics into a
    /// per-thread [`ConsensusMetricsCaptures`] accumulator via the SAME
    /// `push_mi_group_entries` → `split_into_runs` → `classify_batch_runs` →
    /// `BoundaryReorder::submit` machinery as the consensus metrics-on path —
    /// minus the consensus calling. No BAM is written (`SinkSpec::None`); the
    /// registered [`ConsensusMetricsFinalizeHook`] merges the per-thread slots
    /// and writes the byte-identical TSVs and QC PDF after the pipeline drains.
    ///
    /// Standalone-only and always terminal: `validate_stage_progression` rejects
    /// any multi-stage chain containing `Stage::Metrics`, so the tail here is
    /// always the source's `DecodedRecordBatch`. Simplex vs duplex is chosen by
    /// which metrics options slot is filled (`simplex_metrics` vs
    /// `duplex_metrics`); the two differ only in the accumulator mode, the yield
    /// thresholds, and whether `GroupByMi` strips the `/A` `/B` strand suffix so
    /// both strands of a duplex co-group.
    ///
    /// [`MetricsSink`]: crate::pipeline::steps::sink::metrics::MetricsSink
    /// [`ConsensusMetricsCaptures`]: crate::inline_metrics_collector::ConsensusMetricsCaptures
    /// [`ConsensusMetricsFinalizeHook`]: crate::inline_metrics_collector::ConsensusMetricsFinalizeHook
    #[cfg(feature = "consensus")]
    #[allow(clippy::items_after_statements, clippy::too_many_lines)]
    fn add_metrics(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::{consensus_pregroup_keep_raw, warn_unwired_pipeline_flags};
        use crate::inline_metrics_collector::{
            ConsensusMetricsFinalizeHook, ConsensusMetricsSlot, MetricsThresholds,
        };
        use crate::pipeline::steps::group::mi::GroupByMi;
        use crate::pipeline::steps::sink::metrics::MetricsSink;
        use crate::sam::SamTag;
        use fgumi_umi::extract_mi_base;
        use log::info;

        debug_assert_eq!(position, StagePosition::Terminal, "Stage::Metrics is always terminal");

        // Per-mode parameters resolved from whichever metrics slot is filled.
        // Simplex and duplex share everything else (front end, sink, finalize
        // wiring); they differ only in these fields.
        struct MetricsStageParams<'a> {
            output: &'a std::path::Path,
            intervals_path: Option<&'a std::path::PathBuf>,
            new_slot: fn() -> ConsensusMetricsSlot,
            thresholds: MetricsThresholds,
            /// Strip the `/A` `/B` MI suffix so both duplex strands co-group.
            strip_strand: bool,
            banner: &'static str,
            /// The QC PDF titles' sample description, when the user gave one.
            description: &'a Option<String>,
        }

        // At most one metrics slot is filled — the cross-stage validator rejects a
        // both-filled bag before build, so the `duplex`-first selection below is
        // unambiguous.
        let params = if let Some(duplex) = self.spec.stage_opts.duplex_metrics.as_ref() {
            MetricsStageParams {
                output: &duplex.output,
                intervals_path: duplex.intervals.as_ref(),
                // Non-capturing, so each arm coerces to the same `fn` pointer.
                new_slot: if duplex.duplex_umi_counts {
                    || ConsensusMetricsSlot::new_duplex(true)
                } else {
                    || ConsensusMetricsSlot::new_duplex(false)
                },
                thresholds: MetricsThresholds::Duplex {
                    min_ab_reads: duplex.min_ab_reads,
                    min_ba_reads: duplex.min_ba_reads,
                },
                strip_strand: true,
                banner: "DuplexMetrics",
                description: &duplex.description,
            }
        } else if let Some(simplex) = self.spec.stage_opts.simplex_metrics.as_ref() {
            MetricsStageParams {
                output: &simplex.output,
                intervals_path: simplex.intervals.as_ref(),
                new_slot: ConsensusMetricsSlot::new_simplex,
                thresholds: MetricsThresholds::Simplex { min_reads: simplex.min_reads },
                strip_strand: false,
                banner: "SimplexMetrics",
                description: &simplex.description,
            }
        } else {
            bail!(
                "Stage::Metrics options missing from StageOptionsBag (simplex_metrics/duplex_metrics)"
            );
        };
        let MetricsStageParams {
            output,
            intervals_path,
            new_slot,
            thresholds,
            strip_strand,
            banner,
            description,
        } = params;
        let pdf_description = description
            .as_deref()
            .unwrap_or(crate::inline_metrics_collector::DEFAULT_PDF_DESCRIPTION)
            .to_string();

        let input_path = self.resolve_log_input_path();

        // NB: unlike the consensus stages, the metrics path does NOT enforce a
        // template-coordinate sort-order header guard. The serial
        // `process_templates_from_bam` path this replaces accepts any header and
        // simply assumes the input is already consecutively grouped by
        // coordinate/MI (exactly as `GroupByMi` does here) — so guarding the
        // header would reject inputs the serial path accepts, breaking byte
        // parity. Metrics is a lenient QC tool; mis-sorted input yields wrong
        // counts, not corruption, matching the serial path's behavior.

        info!("Starting {banner}");
        info!("Input: {}", input_path.display());
        info!("Output prefix: {}", output.display());

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        let num_threads = self.spec.threading.num_threads();
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        let tail = self.current_tail.expect("add_metrics called before add_source");

        // Shared per-thread accumulator + boundary reorder + parsed intervals +
        // output prefix. `build_consensus_metrics_captures` is the exact recipe
        // the consensus T2 path uses.
        let captures = Arc::new(build_consensus_metrics_captures(
            output,
            intervals_path,
            num_threads,
            new_slot,
        )?);

        // The metrics recorder reads INPUT records grouped by MI, whose ref ids
        // index the input header — the same header the source decoded against.
        let header_arc = Arc::new(self.header.clone());
        let library_index_arc = Arc::new(fgumi_bam_io::LibraryIndex::from_header(&self.header)?);

        // DecodedRecordBatch → GroupByMi → BatchedMiGroups. The metrics R1/R2
        // filter (paired + both mapped + primary) matches
        // `consensus_pregroup_keep_raw(_, false)`, and `pair_records_by_read_name`
        // re-applies it, so pre-filtering here only trims work — it cannot change
        // the counted set. Duplex strips the `/A` `/B` MI suffix so both strands
        // of a molecule land in the same MI group (matching `add_duplex`); the
        // grouping key the metrics recorder ultimately uses is the coordinate
        // `ReadInfoKey`, which is identical across both strands regardless.
        let mut group_mi_step = GroupByMi::new(*SamTag::MI, self.tuning.per_step_byte_limit)
            .with_cell_tag(Some(*SamTag::CB))
            .with_record_filter(move |raw| consensus_pregroup_keep_raw(raw, false));
        if strip_strand {
            group_mi_step = group_mi_step.with_mi_transform(|mi_bytes: &[u8]| {
                extract_mi_base(&String::from_utf8_lossy(mi_bytes)).to_string()
            });
        }
        let tail = self.pipeline.append_step(group_mi_step, tail);

        // Terminal metrics sink: records into the per-thread accumulator and
        // emits nothing. This terminates the chain (add_sink is a no-op for
        // SinkSpec::None).
        let sink = MetricsSink::new(
            Arc::clone(&captures),
            Arc::clone(&header_arc),
            library_index_arc,
            Arc::new(input_path.clone()),
        );
        let tail = self.pipeline.append_step(sink, tail);
        self.current_tail = Some(tail);
        self.chain_tail_kind = ChainTailKind::SerializedBytes;

        // Write the metrics files and QC PDF only on a fully successful run (matches
        // the consensus metrics path: a partial run must not publish metrics files). The hook
        // merges the per-thread slots, closes the final open boundary group, and
        // writes the byte-identical simplex/duplex TSVs and QC PDF.
        self.finalize_on_success.push(Box::new(ConsensusMetricsFinalizeHook {
            pdf_description: Some(pdf_description),
            accumulators: Arc::clone(&captures.accumulator),
            output_prefix: captures.output_prefix.clone(),
            intervals: captures.intervals.clone(),
            reorder: Arc::clone(&captures.reorder),
            thresholds,
        }));

        // Pipeline wall time is logged by the chain-level `StageTimingFinalizeHook`
        // that `build()` prepends, so no per-stage timer hook is needed here.

        Ok(())
    }

    /// Simplex-specific step sequence:
    ///
    /// `GroupByMi` →
    /// `ProcessWithWorkerState` (consensus calling + rejects streaming + metrics).
    ///
    /// For [`StagePosition::Terminal`], the chain tail is [`DecompressedBlock`]
    /// (bytes ready for `BgzfCompress`).
    ///
    /// For [`StagePosition::Intermediate`] (e.g. fused `consensus → filter`),
    /// [`Self::finish_consensus_tail`] appends a [`DecodeRecords`] step so the
    /// chain tail is [`DecodedRecordBatch`] for the next stage — consensus
    /// output is already record-aligned, so no boundary/parse step is needed.
    ///
    /// Applies the M5 fix: enforces that `--ref` requires `--methylation-mode`
    /// to be set (mirrors the same check in `Simplex::execute`'s CLI
    /// pre-flight).
    ///
    /// Registers an always-run `SimplexFinalizeHook` for the overlapping-consensus
    /// stats and summary banner, and a success-only `SimplexStatsFinalizeHook` for
    /// the stats file and timer.
    /// The chain-level [`StageTimingFinalizeHook`] is registered by
    /// [`Self::build`] (not here), so it captures the correct `Instant`.
    ///
    /// # Errors
    ///
    /// Returns errors if simplex options are missing from the spec bag, or if
    /// `--ref` is set without `--methylation-mode`.
    ///
    /// [`BatchedMiGroups`]: crate::pipeline::steps::group::mi::BatchedMiGroups
    /// [`DecompressedBlock`]: crate::pipeline::steps::types::DecompressedBlock
    /// [`DecodedRecordBatch`]: crate::pipeline::steps::types::DecodedRecordBatch
    /// [`DecodeRecords`]: crate::pipeline::steps::parse::decode::DecodeRecords
    #[cfg(feature = "consensus")]
    #[allow(clippy::too_many_lines)]
    fn add_simplex(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::{
            MethylationRef, consensus_pregroup_keep_raw, load_methylation_reference,
            warn_unwired_pipeline_flags,
        };
        use crate::commands::consensus_runner::create_unmapped_consensus_header;
        use crate::logging::OperationTimer;
        use crate::per_thread_accumulator::PerThreadAccumulator;
        use crate::pipeline::chains::commands::simplex::{
            CollectedSimplexMetrics, SimplexConsensusCaptures, SimplexFinalizeHook,
            SimplexStatsFinalizeHook, build_simplex_consensus_step_kept_only,
            build_simplex_consensus_step_metrics, build_simplex_consensus_step_with_rejects,
            build_simplex_consensus_step_with_rejects_and_metrics, simplex_consensus_options,
        };
        use crate::pipeline::steps::group::mi::GroupByMi;
        use crate::sam::SamTag;
        use log::info;
        use noodles::sam::alignment::record::data::field::Tag;

        let simplex = self
            .spec
            .stage_opts
            .simplex
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Simplex options missing from StageOptionsBag"))?;

        // M5 fix: mirrors the same check in Simplex::execute's CLI pre-flight.
        // Enforced here so runall's execute_consensus_only path also rejects
        // --ref without --methylation-mode.
        crate::pipeline::chains::validate::validate_reference_has_methylation_mode(
            simplex.reference.as_deref(),
            simplex.methylation_mode,
        )?;

        // V5 fix: runall never calls Simplex::execute, so mirror its
        // --min-reads / --max-reads range and --min-consensus-base-quality
        // floor checks here. Without this, runall silently accepts degenerate
        // configs (`--simplex::min-reads 0`, `--simplex::max-reads <
        // --simplex::min-reads`, a floor outside 2..=93) the standalone command
        // rejects, breaking the "same as standalone" contract.
        simplex.validate()?;

        // Resolve source path for log messages and the sort-order guard below.
        let input_path = self.resolve_log_input_path();

        // Both legacy simplex paths call `check_consensus_sort_order` right
        // after opening the reader; reproduce that guard here so a mis-sorted
        // input is rejected instead of silently mis-grouped by `GroupByMi`
        // (which has no out-of-order/duplicate detection of its own). Guard only
        // when simplex consumes the raw source directly (the standalone
        // `[Stage::Simplex]` chain): in a fused runall chain (e.g.
        // group -> simplex) an upstream stage already orders/produces the records
        // simplex groups, and `self.header` is the pre-upstream source header
        // whose order simplex no longer depends on -- guarding it there would
        // reject inputs the upstream stage (with its own guard) legitimately
        // accepts.
        if self.spec.stages.first() == Some(&Stage::Simplex) {
            crate::commands::common::check_consensus_sort_order(
                &self.header,
                &input_path.display().to_string(),
            )?;
        }

        let tail = self.current_tail.expect("add_simplex called before add_source");

        let output_path = self.spec.sink.output_path().clone();

        let timer = OperationTimer::new("Calling simplex consensus");

        info!("Starting Simplex");
        info!("Input: {}", input_path.display());
        info!("Output: {}", output_path.display());
        info!("Min reads: {}", simplex.min_reads);
        if let Some(max) = simplex.max_reads {
            info!("Max reads: {max}");
        }
        // Reconstruct the shared option structs from the inlined SimplexOptions
        // flat fields.
        let consensus = simplex.consensus();
        let overlapping = simplex.overlapping();
        info!("Error rate pre-UMI: Q{}", consensus.error_rate_pre_umi);
        info!("Error rate post-UMI: Q{}", consensus.error_rate_post_umi);

        let overlapping_enabled = overlapping.is_enabled();
        if overlapping_enabled {
            info!("Overlapping consensus calling enabled");
        }

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        let num_threads = self.spec.threading.num_threads();
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        info!("Processing reads and calling consensus (streaming)...");

        // Resolve methylation mode and load reference if needed.
        let methylation_mode = simplex.methylation_mode;
        let methylation_ref: MethylationRef = load_methylation_reference(
            methylation_mode,
            simplex.reference.as_ref(),
            &self.header,
            &mut self.references,
        )?;

        // create_unmapped_consensus_header already inserts the @PG record via
        // add_pg_to_builder, so no second add_pg_record call is needed here.
        // We pass self.header (the input header with @PG) for reference
        // sequence lines, RG, etc.
        let output_header = create_unmapped_consensus_header(
            &self.header,
            &simplex.read_group.read_group_id,
            "Read group",
            &self.spec.command_line,
        )?;

        // Derive read_name_prefix from the *input* header (before replacing
        // self.header) so the prefix is consistent with the original input
        // read groups — mirrors what the old build_simplex_chain did, where
        // `prefix_or_from_header` was called on `input_header` (not on the
        // freshly constructed output_header). If the input has no read groups,
        // make_prefix_from_header returns "" which is the correct empty prefix.
        let read_name_prefix = simplex.read_group.prefix_or_from_header(&self.header);

        // The rejects branch is written with the raw-input header verbatim
        // (raw-input RG/PG + @HD sort fields), per the PR #332 rejects contract:
        // rejects are raw-input records in input order. Select that header
        // stage-aware, mirroring the `check_consensus_sort_order` guard above:
        // when simplex consumes the raw source directly (the standalone
        // `[Stage::Simplex]` chain), it is `raw_source_header` (the header before
        // this chain's `@PG` injection), so rejects carry the un-augmented input
        // header. In a fused chain (e.g. `sort -> simplex`)
        // an upstream stage rewrote `self.header`; the rejects must then advertise
        // that stage-input header, not the original source — so use `self.header`,
        // which is still the stage input here (`replace_header` below has not yet
        // run). Reachable only once a multi-stage builder lands; single_stage
        // chains always take the first arm today.
        let input_header = if self.spec.stages.first() == Some(&Stage::Simplex) {
            self.raw_source_header.clone()
        } else {
            self.header.clone()
        };

        // Replace self.header with the consensus output header so add_sink()
        // uses the correct header for WriteBgzfFile.
        self.replace_header(output_header);

        let track_rejects = simplex.rejects_opts.is_enabled();

        // Per-thread metrics accumulator.
        let accumulators = PerThreadAccumulator::<CollectedSimplexMetrics>::new(num_threads);
        let accumulators_for_step = Arc::clone(&accumulators);

        // Tag constants.
        let cell_tag = Tag::from(SamTag::CB);

        let read_group_id = simplex.read_group.read_group_id.clone();
        // The `SimplexOptions -> VanillaUmiConsensusOptions` mapping is
        // extracted into `simplex_consensus_options` (see its doc comment for
        // why) so it has its own direct unit test independent of this parity
        // comparison.
        let consensus_options = simplex_consensus_options(simplex, cell_tag);

        let progress_records = Arc::clone(&self.progress_records);

        // ── Step factories (see chains::commands::simplex) ────────────────

        // Inline consensus metrics wiring. Two independent paths:
        //  - T1 (fused): add_group already built the shared captures and its
        //    tap closure fills the accumulator. Register the FinalizeHook that
        //    merges + writes; the consensus step here stays the existing
        //    metrics-OFF variant (T1 never touches an extra branch).
        //  - T2 (standalone): no upstream group tap, but this stage's own
        //    `--metrics` is set. Build a per-thread `ConsensusMetricsCaptures`
        //    (parallel T2) so the consensus step's own worker body records
        //    directly into a per-worker slot — via `split_into_runs` +
        //    `classify_batch_runs` — instead of fanning out to a serial
        //    `MetricsCollectorStep`. The T2 consensus step therefore has the
        //    SAME Outputs shape/step count as the metrics-OFF variant; the
        //    finalize hook reassembles cross-batch boundary runs and writes
        //    the metrics files.
        let t1_captures = self.consensus_metrics_captures.take();
        if let Some(existing) = &t1_captures {
            self.finalize_on_success.push(Box::new(
                crate::inline_metrics_collector::ConsensusMetricsFinalizeHook::inline(
                    existing,
                    &input_header,
                    crate::inline_metrics_collector::MetricsThresholds::Simplex {
                        min_reads: simplex.min_reads,
                    },
                ),
            ));
        }
        let metrics_on = t1_captures.is_none() && simplex.metrics.is_some();

        // The consensus step's worker state reads these ONLY on the metrics-ON
        // path (the T2 in-worker recorder), so build them solely when
        // `metrics_on`; the metrics-off default retains neither. The metrics
        // header/library index come from `input_header` (the consensus step
        // reads INPUT records grouped by MI, whose ref IDs index the input
        // header), not the now-replaced consensus output `self.header`.
        let (header_arc, library_index_arc) = if metrics_on {
            (
                Some(Arc::new(input_header.clone())),
                Some(Arc::new(fgumi_bam_io::LibraryIndex::from_header(&input_header)?)),
            )
        } else {
            (None, None)
        };

        // Build the T2 captures once (only when metrics_on); cloned into
        // `consensus_cap.qc_metrics` below and shared with the
        // `ConsensusMetricsFinalizeHook` registered here.
        let t2_qc = if metrics_on {
            let captures = Arc::new(build_consensus_metrics_captures(
                simplex.metrics.as_ref().unwrap(),
                simplex.intervals.as_ref(),
                num_threads,
                crate::inline_metrics_collector::ConsensusMetricsSlot::new_simplex,
            )?);
            self.finalize_on_success.push(Box::new(
                crate::inline_metrics_collector::ConsensusMetricsFinalizeHook::inline(
                    &captures,
                    &input_header,
                    crate::inline_metrics_collector::MetricsThresholds::Simplex {
                        min_reads: simplex.min_reads,
                    },
                ),
            ));
            Some(captures)
        } else {
            None
        };

        let consensus_cap = SimplexConsensusCaptures {
            track_rejects,
            overlapping_enabled,
            consensus_options,
            read_name_prefix,
            read_group_id,
            methylation_ref,
            accumulators: accumulators_for_step,
            min_reads: simplex.min_reads,
            progress: progress_records,
            header: header_arc,
            library_index: library_index_arc,
            qc_metrics: t2_qc.clone(),
        };

        // ── Group-MI preamble: two paths depending on the incoming tail type ──
        //
        // Path 1 (normal): tail is DecodedRecordBatch → prepend GroupByMi.
        // Path 2 (fused group→simplex): tail is BatchedProcessedPositionGroups
        //   (from add_group(Intermediate)) → prepend the `templates_to_mi_step`
        //   bridge. Simplex passes `duplex_strip_strand = false` (no /A /B
        //   suffixes).
        // Canonical pre-group record filter, honoring `--allow-unmapped`, applied
        // on BOTH the fused and non-fused paths so the chain matches standalone
        // `fgumi simplex` (`consensus_pregroup_keep_raw`): drop
        // secondary/supplementary always, and (unless `--allow-unmapped`) drop
        // unmapped primary records even when the mate is mapped (fgbio#1168).
        let allow_unmapped = simplex.allow_unmapped.enabled;
        let tail = if self.chain_tail_kind == ChainTailKind::BatchedProcessedPositionGroups {
            // simplex: no `/A` `/B` strand stripping; apply the canonical filter.
            self.pipeline.append_step(
                templates_to_mi_step(self.tuning.per_step_byte_limit, false, allow_unmapped),
                tail,
            )
        } else {
            // Normal path: DecodedRecordBatch → GroupByMi → BatchedMiGroups.
            // The cell-tag partition is defensive/redundant given MI uniqueness
            // (see `templates_to_mi_step` doc, S5b1-003): MI is globally unique
            // across cell barcodes, so MI-only grouping is already cell-correct.
            let group_mi_step = GroupByMi::new(*SamTag::MI, self.tuning.per_step_byte_limit)
                .with_cell_tag(Some(*SamTag::CB))
                .with_record_filter(move |raw| consensus_pregroup_keep_raw(raw, allow_unmapped));
            self.pipeline.append_step(group_mi_step, tail)
        };

        // Wire the simplex consensus step. Selects one of four monomorphized
        // variants on the (rejects, metrics) axes; the metrics-OFF variants are
        // the existing, unmodified builders (spec §7.1 zero-overhead-when-off).
        // The metrics-ON variants now have the SAME Outputs shape as their
        // metrics-OFF siblings — metrics collection happens inside the
        // consensus worker body, so no extra branch or collector step is
        // wired here.
        let limit = self.tuning.per_step_byte_limit;
        let rejects_path = simplex.rejects_opts.rejects.as_deref();
        let consensus_branch0 = match (track_rejects, metrics_on) {
            (true, false) => {
                let step = build_simplex_consensus_step_with_rejects(limit, consensus_cap);
                let pt = self.pipeline.append_step(step, tail);
                self.wire_consensus_rejects_branch(pt, rejects_path, &input_header, "simplex")?;
                pt
            }
            (false, false) => {
                let step = build_simplex_consensus_step_kept_only(limit, consensus_cap);
                self.pipeline.append_step(step, tail)
            }
            (true, true) => {
                let step =
                    build_simplex_consensus_step_with_rejects_and_metrics(limit, consensus_cap);
                let pt = self.pipeline.append_step(step, tail);
                self.wire_consensus_rejects_branch(pt, rejects_path, &input_header, "simplex")?;
                pt
            }
            (false, true) => {
                let step = build_simplex_consensus_step_metrics(limit, consensus_cap);
                self.pipeline.append_step(step, tail)
            }
        };
        // Branch 0 = consensus DecompressedBlock. For an Intermediate consensus
        // stage finish_consensus_tail appends DecodeRecords; Terminal leaves the
        // DecompressedBlock for add_sink.
        let tail = self.finish_consensus_tail(consensus_branch0, position)?;
        self.current_tail = Some(tail);

        // Register the simplex finalize hooks: the summary always, the stats file and
        // completion lines only after a successful run.
        // The chain-level StageTimingFinalizeHook is inserted at index 0 by
        // build() after all stages have been added — that way a single timer
        // covers the full pipeline run regardless of how many stages there are.
        self.finalize.push(Box::new(SimplexFinalizeHook {
            accumulators: Arc::clone(&accumulators),
            overlapping_enabled,
        }));
        self.finalize_on_success.push(Box::new(SimplexStatsFinalizeHook {
            accumulators,
            stats_path: simplex.stats_opts.stats.clone(),
            timer,
        }));

        Ok(())
    }

    /// Duplex-specific step sequence:
    ///
    /// `GroupByMi` (with record filter + MI transform) →
    /// `ProcessWithWorkerState` (duplex consensus calling + rejects streaming + metrics).
    ///
    /// For [`StagePosition::Terminal`], the chain tail is [`DecompressedBlock`]
    /// (bytes ready for `BgzfCompress`).
    ///
    /// For [`StagePosition::Intermediate`] (e.g. fused `consensus → filter`),
    /// [`Self::finish_consensus_tail`] appends a [`DecodeRecords`] step so the
    /// chain tail is [`DecodedRecordBatch`] for the next stage.
    ///
    /// The record filter skips secondary/supplementary reads and requires each
    /// record to be mapped or have a mapped mate. The MI transform strips `/A`
    /// and `/B` suffixes so both strands group into the same `MiGroup`.
    ///
    /// Applies the read_name_prefix-from-input-header fix: derives the prefix
    /// from `self.header` (the input header, before it is replaced with the
    /// consensus output header) so the prefix is consistent with the original
    /// input read groups — mirrors the Phase 2 behaviour in `build_duplex_chain`
    /// where `prefix_or_from_header` was called on `input_header`.
    ///
    /// Applies the M5 fix: enforces that `--ref` requires `--methylation-mode`
    /// to be set (mirrors the same check in `Duplex::execute`'s CLI
    /// pre-flight).
    ///
    /// Registers an always-run `DuplexFinalizeHook` for the overlapping-consensus
    /// stats and summary banner, and a success-only `DuplexStatsFinalizeHook` for
    /// the stats file and timer.
    /// The chain-level [`StageTimingFinalizeHook`] is registered by
    /// [`Self::build`] (not here), so it captures the correct `Instant`.
    ///
    /// # Errors
    ///
    /// Returns errors if duplex options are missing from the spec bag, or if
    /// `--ref` is set without `--methylation-mode`.
    ///
    /// [`BatchedMiGroups`]: crate::pipeline::steps::group::mi::BatchedMiGroups
    /// [`DecompressedBlock`]: crate::pipeline::steps::types::DecompressedBlock
    /// [`DecodedRecordBatch`]: crate::pipeline::steps::types::DecodedRecordBatch
    /// [`DecodeRecords`]: crate::pipeline::steps::parse::decode::DecodeRecords
    #[cfg(feature = "consensus")]
    #[allow(clippy::too_many_lines)]
    fn add_duplex(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::{
            consensus_pregroup_keep_raw, load_methylation_reference, warn_unwired_pipeline_flags,
        };
        use crate::commands::consensus_runner::create_unmapped_consensus_header;
        use crate::logging::OperationTimer;
        use crate::per_thread_accumulator::PerThreadAccumulator;
        use crate::pipeline::chains::commands::duplex::{
            CollectedDuplexMetrics, DuplexConsensusCaptures, DuplexFinalizeHook,
            DuplexStatsFinalizeHook, build_duplex_consensus_step_kept_only,
            build_duplex_consensus_step_metrics, build_duplex_consensus_step_with_rejects,
            build_duplex_consensus_step_with_rejects_and_metrics, duplex_consensus_tuning,
        };
        use crate::pipeline::steps::group::mi::GroupByMi;
        use crate::sam::SamTag;
        use crate::umi::extract_mi_base;
        use log::info;
        use noodles::sam::alignment::record::data::field::Tag;

        let duplex = self
            .spec
            .stage_opts
            .duplex
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Duplex options missing from StageOptionsBag"))?;

        // M5 fix: mirrors the same check in Duplex::execute's CLI pre-flight.
        // Enforced here so runall's execute_consensus_only path also rejects
        // --ref without --methylation-mode.
        crate::pipeline::chains::validate::validate_reference_has_methylation_mode(
            duplex.reference.as_deref(),
            duplex.methylation_mode,
        )?;

        // Validate the numeric options UP FRONT via the same
        // `DuplexOptions::validate_numeric` Duplex::execute's CLI pre-flight runs,
        // so `add_duplex` is self-guarding for a caller that builds a
        // `StageOptionsBag` directly. The per-worker init closure builds
        // DuplexConsensusCaller with `.expect()`, so an invalid `--min-reads`
        // ordering (e.g. `--duplex::min-reads 1 5`) would otherwise panic inside a
        // worker thread — likely wedging the pipeline — and an out-of-range Phred
        // value would reach the caller unchecked.
        duplex.validate_numeric()?;

        // Resolve source path for log messages and the sort-order guard below.
        let input_path = self.resolve_log_input_path();

        // Both legacy duplex paths call `check_consensus_sort_order` right
        // after opening the reader; reproduce that guard here so a mis-sorted
        // input is rejected instead of silently mis-grouped by `GroupByMi`
        // (which has no out-of-order/duplicate detection of its own). Guard only
        // when duplex consumes the raw source directly (the standalone
        // `[Stage::Duplex]` chain): in a fused runall chain (e.g.
        // group -> duplex) an upstream stage already orders/produces the records
        // duplex groups, and `self.header` is the pre-upstream source header
        // whose order duplex no longer depends on -- guarding it there would
        // reject inputs the upstream stage (with its own guard) legitimately
        // accepts.
        //
        // The false branch (duplex not the first stage) is not exercised by a
        // test yet: `ChainSpec` only exposes `single_stage`, so no command can
        // construct a fused `group -> duplex` chain through `build_for` today —
        // that branch becomes reachable (and testable end to end) once the
        // runall multi-stage builder lands. The guard is written conditionally
        // now so that wiring does not have to revisit it.
        if self.spec.stages.first() == Some(&Stage::Duplex) {
            crate::commands::common::check_consensus_sort_order(
                &self.header,
                &input_path.display().to_string(),
            )?;
        }

        let tail = self.current_tail.expect("add_duplex called before add_source");

        let output_path = self.spec.sink.output_path().clone();

        let timer = OperationTimer::new("Calling duplex consensus");

        // Reconstruct the shared option structs from the inlined DuplexOptions
        // flat fields.
        let consensus = duplex.consensus();
        let overlapping = duplex.overlapping();

        info!("Starting Duplex");
        info!("Input: {}", input_path.display());
        info!("Output: {}", output_path.display());
        info!("Min reads: {:?}", duplex.min_reads);
        info!("Min base quality: {}", consensus.min_input_base_quality);
        info!("Output per-base tags: {}", consensus.output_per_base_tags);
        info!("Trim reads: {}", duplex.trim);
        info!("Max reads per strand: {:?}", duplex.max_reads_per_strand);
        info!("Consensus call overlapping bases: {}", overlapping.consensus_call_overlapping_bases);

        let overlapping_enabled = overlapping.consensus_call_overlapping_bases;
        if overlapping_enabled {
            info!("Overlapping consensus calling enabled");
        }

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        let num_threads = self.spec.threading.num_threads();
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        info!("Processing reads and calling duplex consensus (streaming)...");
        info!("Reading input");

        // The `DuplexOptions -> DuplexConsensusCaptures` scalar-tuning mapping
        // is extracted into `duplex_consensus_tuning` (see its doc comment for
        // why) so it has its own direct unit test independent of this parity
        // comparison.
        let tuning = duplex_consensus_tuning(duplex);

        // Resolve methylation mode and load reference if needed.
        let methylation_ref = load_methylation_reference(
            tuning.methylation_mode,
            duplex.reference.as_ref(),
            &self.header,
            &mut self.references,
        )?;

        // create_unmapped_consensus_header already inserts the @PG record via
        // add_pg_to_builder, so no second add_pg_record call is needed here.
        // We pass self.header (the input header with @PG) for reference
        // sequence lines, RG, etc.
        let output_header = create_unmapped_consensus_header(
            &self.header,
            &duplex.read_group.read_group_id,
            "Read group",
            &self.spec.command_line,
        )?;

        // Derive read_name_prefix from the *input* header (before replacing
        // self.header) so the prefix is consistent with the original input
        // read groups — mirrors what the old build_duplex_chain did, where
        // `prefix_or_from_header` was called on `input_header` (not on the
        // freshly constructed output_header). If the input has no read groups,
        // make_prefix_from_header returns "" which is the correct empty prefix.
        let read_name_prefix = duplex.read_group.prefix_or_from_header(&self.header);

        // Capture the input header BEFORE replacing self.header with the
        // consensus output header — the rejects branch is written with the
        // input header verbatim (PR #332 contract).
        let input_header = self.header.clone();

        // Replace self.header with the consensus output header so add_sink()
        // uses the correct header for WriteBgzfFile.
        self.replace_header(output_header);

        let track_rejects = duplex.rejects_opts.is_enabled();

        // Per-thread metrics accumulator.
        let accumulators = PerThreadAccumulator::<CollectedDuplexMetrics>::new(num_threads);
        let accumulators_for_step = Arc::clone(&accumulators);

        // Tag constants.
        let cell_tag = Tag::from(SamTag::CB);

        let read_group_id = duplex.read_group.read_group_id.clone();

        let progress_records = Arc::clone(&self.progress_records);

        // ── Step factories (see chains::commands::duplex) ────────────────────

        // Inline consensus metrics wiring (Task 11) — see add_simplex for the
        // T1/T2 split. Duplex thresholds: the BA (smaller-strand) threshold is
        // `min_yx_reads_for`; the AB (larger-strand) threshold is the inline
        // `min_reads.get(1).unwrap_or(last)` one-liner the caller uses (never
        // raw `min_reads[1]`/`[2]`). `validate_numeric` (which runs
        // `validate_min_reads`) ran above, so both `.expect(...)`s are infallible here.
        let last_min_read =
            *duplex.min_reads.last().expect("validated non-empty by validate_min_reads");
        let min_ab_reads = duplex.min_reads.get(1).copied().unwrap_or(last_min_read);
        let min_ba_reads =
            fgumi_consensus::DuplexConsensusCaller::min_yx_reads_for(&duplex.min_reads)
                .expect("validated non-empty by validate_min_reads");

        let t1_captures = self.consensus_metrics_captures.take();
        if let Some(existing) = &t1_captures {
            self.finalize_on_success.push(Box::new(
                crate::inline_metrics_collector::ConsensusMetricsFinalizeHook::inline(
                    existing,
                    &input_header,
                    crate::inline_metrics_collector::MetricsThresholds::Duplex {
                        min_ab_reads,
                        min_ba_reads,
                    },
                ),
            ));
        }
        let metrics_on = t1_captures.is_none() && duplex.metrics.is_some();

        // Metrics header/library index from the INPUT header (see add_simplex),
        // built only on the metrics-on path so the metrics-off default retains
        // neither.
        let (header_arc, library_index_arc) = if metrics_on {
            (
                Some(Arc::new(input_header.clone())),
                Some(Arc::new(fgumi_bam_io::LibraryIndex::from_header(&input_header)?)),
            )
        } else {
            (None, None)
        };

        // Build the T2 captures once (only when metrics_on); cloned into
        // `consensus_cap.qc_metrics` below and shared with the
        // `ConsensusMetricsFinalizeHook` registered here.
        let t2_qc = if metrics_on {
            let captures = Arc::new(build_consensus_metrics_captures(
                duplex.metrics.as_ref().unwrap(),
                duplex.intervals.as_ref(),
                num_threads,
                || crate::inline_metrics_collector::ConsensusMetricsSlot::new_duplex(false),
            )?);
            self.finalize_on_success.push(Box::new(
                crate::inline_metrics_collector::ConsensusMetricsFinalizeHook::inline(
                    &captures,
                    &input_header,
                    crate::inline_metrics_collector::MetricsThresholds::Duplex {
                        min_ab_reads,
                        min_ba_reads,
                    },
                ),
            ));
            Some(captures)
        } else {
            None
        };

        let consensus_cap = DuplexConsensusCaptures {
            track_rejects,
            overlapping_enabled,
            methylation_ref,
            methylation_mode: tuning.methylation_mode,
            read_name_prefix,
            read_group_id,
            min_reads: tuning.min_reads,
            min_input_base_quality: tuning.min_input_base_quality,
            output_per_base_tags: tuning.output_per_base_tags,
            trim: tuning.trim,
            max_reads_per_strand: tuning.max_reads_per_strand,
            error_rate_pre_umi: tuning.error_rate_pre_umi,
            error_rate_post_umi: tuning.error_rate_post_umi,
            tie_rule: tuning.tie_rule,
            cell_tag,
            accumulators: accumulators_for_step,
            progress: progress_records,
            header: header_arc,
            library_index: library_index_arc,
            qc_metrics: t2_qc.clone(),
        };

        // ── Group-MI preamble: two paths depending on the incoming tail type ──
        //
        // Path 1 (normal): tail is DecodedRecordBatch → prepend GroupByMi with
        //   record filter (skip secondary/supplementary) + MI transform (strip /A /B).
        // Path 2 (fused group→duplex): tail is BatchedProcessedPositionGroups
        //   (from add_group(Intermediate)) → prepend TemplatesToMiGroups bridge
        //   with duplex_strip_strand = true.
        // Canonical pre-group record filter, honoring `--allow-unmapped`, applied
        // on BOTH the fused and non-fused paths so the chain matches standalone
        // `fgumi duplex` (`consensus_pregroup_keep_raw`): drop
        // secondary/supplementary always, and (unless `--allow-unmapped`) drop
        // unmapped primary records even when the mate is mapped (fgbio#1168).
        let allow_unmapped = duplex.allow_unmapped.enabled;
        let tail = if self.chain_tail_kind == ChainTailKind::BatchedProcessedPositionGroups {
            // duplex: strip `/A` `/B` so both strands group together, and apply
            // the same canonical per-record filter the non-fused path applies.
            self.pipeline.append_step(
                templates_to_mi_step(self.tuning.per_step_byte_limit, true, allow_unmapped),
                tail,
            )
        } else {
            // Normal path: DecodedRecordBatch → GroupByMi → BatchedMiGroups.
            // Record filter: the canonical `consensus_pregroup_keep_raw` shared
            // with the fused bridge above and standalone duplex.
            // MI transform: strip /A and /B so both strands group together.
            let mi_transform = |mi_bytes: &[u8]| -> String {
                // Match the oracle's `MiGroupIterator` transform: decode with
                // `from_utf8_lossy` (not `from_utf8().unwrap_or("")`) so malformed
                // MI bytes group identically on both paths.
                let mi_str = String::from_utf8_lossy(mi_bytes);
                extract_mi_base(&mi_str).to_string()
            };
            // `with_cell_tag` is defensive/redundant given MI uniqueness
            // (S5b1-003); `with_record_filter` is the load-bearing duplex filter.
            let group_mi_step = GroupByMi::new(*SamTag::MI, self.tuning.per_step_byte_limit)
                .with_cell_tag(Some(*SamTag::CB))
                .with_record_filter(move |raw| consensus_pregroup_keep_raw(raw, allow_unmapped))
                .with_mi_transform(mi_transform);
            self.pipeline.append_step(group_mi_step, tail)
        };

        // Wire the duplex consensus step. Selects one of four monomorphized
        // variants on the (rejects, metrics) axes; the metrics-OFF variants are
        // the existing, unmodified builders (spec §7.1 zero-overhead-when-off).
        // The metrics-ON variants now have the SAME Outputs shape as their
        // metrics-OFF siblings — metrics collection happens inside the
        // consensus worker body, so no extra branch or collector step is
        // wired here.
        let limit = self.tuning.per_step_byte_limit;
        let rejects_path = duplex.rejects_opts.rejects.as_deref();
        let consensus_branch0 = match (track_rejects, metrics_on) {
            (true, false) => {
                let step = build_duplex_consensus_step_with_rejects(limit, consensus_cap);
                let pt = self.pipeline.append_step(step, tail);
                self.wire_consensus_rejects_branch(pt, rejects_path, &input_header, "duplex")?;
                pt
            }
            (false, false) => {
                let step = build_duplex_consensus_step_kept_only(limit, consensus_cap);
                self.pipeline.append_step(step, tail)
            }
            (true, true) => {
                let step =
                    build_duplex_consensus_step_with_rejects_and_metrics(limit, consensus_cap);
                let pt = self.pipeline.append_step(step, tail);
                self.wire_consensus_rejects_branch(pt, rejects_path, &input_header, "duplex")?;
                pt
            }
            (false, true) => {
                let step = build_duplex_consensus_step_metrics(limit, consensus_cap);
                self.pipeline.append_step(step, tail)
            }
        };
        // Branch 0 = consensus DecompressedBlock. Intermediate appends
        // DecodeRecords; Terminal leaves the DecompressedBlock for add_sink.
        let tail = self.finish_consensus_tail(consensus_branch0, position)?;
        self.current_tail = Some(tail);

        // Register the duplex finalize hooks: the summary always, the stats file and
        // completion lines only after a successful run.
        // The chain-level StageTimingFinalizeHook is inserted at index 0 by
        // build() after all stages have been added — that way a single timer
        // covers the full pipeline run regardless of how many stages there are.
        self.finalize.push(Box::new(DuplexFinalizeHook {
            accumulators: Arc::clone(&accumulators),
            overlapping_enabled,
        }));
        self.finalize_on_success.push(Box::new(DuplexStatsFinalizeHook {
            accumulators,
            stats_path: duplex.stats_opts.stats.clone(),
            timer,
        }));

        Ok(())
    }

    /// Codec-specific step sequence:
    ///
    /// `GroupByMi` →
    /// `ProcessWithWorkerState` (codec consensus calling + rejects streaming + metrics).
    ///
    /// For [`StagePosition::Terminal`], the chain tail is [`DecompressedBlock`]
    /// (bytes ready for `BgzfCompress`).
    ///
    /// For [`StagePosition::Intermediate`] (e.g. fused `consensus → filter`),
    /// [`Self::finish_consensus_tail`] appends a [`DecodeRecords`] step so the
    /// chain tail is [`DecodedRecordBatch`] for the next stage.
    ///
    /// Codec applies the same canonical `consensus_pregroup_keep_raw` pre-group
    /// filter as simplex/duplex (honoring `--allow-unmapped`), but — unlike
    /// duplex — applies **no** MI-tag `/A` `/B` strand transform, and no
    /// overlapping consensus or methylation mode, matching fgbio's
    /// `CallCodecConsensusReads` behaviour.
    ///
    /// Applies the read_name_prefix-from-input-header fix: derives the prefix
    /// from `self.header` (the input header, before it is replaced with the
    /// consensus output header) so the prefix is consistent with the original
    /// input read groups — mirrors the Phase 2 behaviour in `build_codec_chain`
    /// where `prefix_or_from_header` was called on `input_header`.
    ///
    /// Registers an always-run `CodecFinalizeHook` for the summary banner, and a
    /// success-only `CodecStatsFinalizeHook` for the stats file and timer.
    /// The chain-level [`StageTimingFinalizeHook`] is registered by
    /// [`Self::build`] (not here), so it captures the correct `Instant`.
    ///
    /// # Errors
    ///
    /// Returns errors if codec options are missing from the spec bag, if the
    /// disagreement-rate or fixed-quality-override knobs are out of range (see
    /// the validation block below), or if the source is coordinate-sorted
    /// rather than template-coordinate-sorted.
    ///
    /// [`BatchedMiGroups`]: crate::pipeline::steps::group::mi::BatchedMiGroups
    /// [`DecompressedBlock`]: crate::pipeline::steps::types::DecompressedBlock
    /// [`DecodedRecordBatch`]: crate::pipeline::steps::types::DecodedRecordBatch
    /// [`DecodeRecords`]: crate::pipeline::steps::parse::decode::DecodeRecords
    #[cfg(feature = "consensus")]
    #[allow(clippy::too_many_lines)]
    fn add_codec(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::{consensus_pregroup_keep_raw, warn_unwired_pipeline_flags};
        use crate::commands::consensus_runner::create_unmapped_consensus_header;
        use crate::logging::OperationTimer;
        use crate::per_thread_accumulator::PerThreadAccumulator;
        use crate::pipeline::chains::commands::codec::{
            CodecConsensusCaptures, CodecFinalizeHook, CodecStatsFinalizeHook,
            CollectedCodecMetrics, build_codec_consensus_step_kept_only,
            build_codec_consensus_step_metrics, build_codec_consensus_step_with_rejects,
            build_codec_consensus_step_with_rejects_and_metrics, codec_consensus_options,
        };
        use crate::pipeline::steps::group::mi::GroupByMi;
        use crate::sam::SamTag;
        use log::info;
        use noodles::sam::alignment::record::data::field::Tag;

        let codec = self
            .spec
            .stage_opts
            .codec
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Codec options missing from StageOptionsBag"))?;

        // Defense-in-depth builder hardening (Task 2A): validate the full set of
        // codec parameter bounds via the shared `CodecOptions::validate()` — the
        // SAME function `Codec::validate()` now delegates to — so `add_codec` is
        // fully self-guarding as a reusable API and the two paths cannot drift.
        // This is NOT a fix for a currently-exploitable bug: `Codec::execute()`
        // already calls `self.validate()` unconditionally before ever dispatching
        // to `execute_chain`/`add_codec`. It guards a future caller that
        // constructs a `StageOptionsBag { codec: .. }` directly (e.g. a fused
        // `group -> codec` runall chain), which would bypass that top-level check.
        codec.validate()?;

        // Resolve source path for log messages and the sort-order guard below.
        let input_path = self.resolve_log_input_path();

        // Both legacy codec paths call `check_consensus_sort_order` right after
        // opening the reader; reproduce that guard here so a mis-sorted input is
        // rejected instead of silently mis-grouped by `GroupByMi` (which has no
        // out-of-order/duplicate detection of its own). Guard only when codec
        // consumes the raw source directly (the standalone `[Stage::Codec]`
        // chain): in a fused runall chain (e.g. group -> codec) an upstream stage
        // already orders/produces the records codec groups, and `self.header` is
        // the pre-upstream source header whose order codec no longer depends on
        // -- guarding it there would reject inputs the upstream stage (with its
        // own guard) legitimately accepts.
        if self.spec.stages.first() == Some(&Stage::Codec) {
            crate::commands::common::check_consensus_sort_order(
                &self.header,
                &input_path.display().to_string(),
            )?;
        }

        let tail = self.current_tail.expect("add_codec called before add_source");

        let output_path = self.spec.sink.output_path().clone();

        let timer = OperationTimer::new("Calling CODEC consensus");

        // Reconstruct the shared ConsensusCallingOptions from the inlined
        // CodecOptions flat fields.
        let consensus = codec.consensus();

        info!("Starting CODEC consensus calling");
        info!("Input: {}", input_path.display());
        info!("Output: {}", output_path.display());
        info!("Min reads: {}", codec.min_reads);
        if let Some(max) = codec.max_reads {
            info!("Max reads: {max}");
        }
        info!("Error rate pre-UMI: Q{}", consensus.error_rate_pre_umi);
        info!("Error rate post-UMI: Q{}", consensus.error_rate_post_umi);
        info!("Min duplex length: {}", codec.min_duplex_length);

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        let num_threads = self.spec.threading.num_threads();
        info!("Worker threads: {num_threads}");
        info!("Reader threads: {num_threads}");
        info!("Processing reads and calling consensus (streaming)...");
        info!("Reading input");

        // create_unmapped_consensus_header already inserts the @PG record via
        // add_pg_to_builder, so no second add_pg_record call is needed here.
        // We pass self.header (the input header with @PG) for reference
        // sequence lines, RG, etc.
        let output_header = create_unmapped_consensus_header(
            &self.header,
            &codec.read_group.read_group_id,
            "Read group",
            &self.spec.command_line,
        )?;

        // Derive read_name_prefix from the *input* header (before replacing
        // self.header) so the prefix is consistent with the original input
        // read groups — mirrors what the old build_codec_chain did, where
        // `prefix_or_from_header` was called on `input_header` (not on the
        // freshly constructed output_header). If the input has no read groups,
        // make_prefix_from_header returns "" which is the correct empty prefix.
        let read_name_prefix = codec.read_group.prefix_or_from_header(&self.header);

        // The rejects branch is written with the raw source header verbatim
        // (raw-input RG/PG + @HD sort fields), per the PR #332 rejects contract:
        // rejects are raw-input records in input order. Use `raw_source_header`
        // (the header before this chain's `@PG` injection), NOT `self.header`,
        // so rejects carry the un-augmented input header. In a future
        // fused chain (e.g. `group -> codec`) an upstream stage rewrote
        // `self.header`; the rejects must then advertise that stage-input header,
        // not the original source — so gate on codec being the source stage
        // (mirrors `add_simplex`). `replace_header` below has not yet run, so
        // `self.header` is still the stage input here. Reachable only once a
        // multi-stage builder lands; single_stage chains always take the first arm.
        let input_header = if self.spec.stages.first() == Some(&Stage::Codec) {
            self.raw_source_header.clone()
        } else {
            self.header.clone()
        };

        // Replace self.header with the consensus output header so add_sink()
        // uses the correct header for WriteBgzfFile.
        self.replace_header(output_header);

        let track_rejects = codec.rejects_opts.is_enabled();

        // Per-thread metrics accumulator.
        let accumulators = PerThreadAccumulator::<CollectedCodecMetrics>::new(num_threads);
        let accumulators_for_step = Arc::clone(&accumulators);

        // Tag constants.
        let cell_tag = Tag::from(SamTag::CB);

        let read_group_id = codec.read_group.read_group_id.clone();
        // The `CodecOptions -> CodecConsensusOptions` mapping is extracted
        // into `codec_consensus_options` (see its doc comment for why) so it
        // has its own direct unit test independent of this parity comparison.
        let consensus_options = codec_consensus_options(codec, cell_tag);

        let progress_records = Arc::clone(&self.progress_records);

        // ── Step factories (see chains::commands::codec) ─────────────────────

        // ── Group-MI preamble: two paths depending on the incoming tail type ──
        //
        // Path 1 (normal): tail is DecodedRecordBatch → prepend GroupByMi.
        //   Codec: no record filter, no MI transform.
        // Path 2 (fused group→codec): tail is BatchedProcessedPositionGroups
        //   (from add_group(Intermediate)) → prepend TemplatesToMiGroups bridge.
        //   duplex_strip_strand = false (codec does not use /A /B suffixes).
        // Canonical pre-group record filter, honoring `--allow-unmapped`, applied
        // on BOTH the fused and non-fused paths so the chain matches standalone
        // `fgumi codec` (`consensus_pregroup_keep_raw`): drop
        // secondary/supplementary always, and (unless `--allow-unmapped`) drop
        // unmapped primary records even when the mate is mapped (fgbio#1168).
        // (codec's caller further requires a mapped primary FR pair, but that is
        // a downstream decision — the pre-group admission filter still matches.)
        let allow_unmapped = codec.allow_unmapped.enabled;
        let tail = if self.chain_tail_kind == ChainTailKind::BatchedProcessedPositionGroups {
            // codec: no `/A` `/B` strand stripping; apply the canonical filter.
            self.pipeline.append_step(
                templates_to_mi_step(self.tuning.per_step_byte_limit, false, allow_unmapped),
                tail,
            )
        } else {
            // Normal path: DecodedRecordBatch → GroupByMi → BatchedMiGroups.
            // Codec: canonical pre-group filter, no MI transform. The cell-tag
            // partition is defensive/redundant given MI uniqueness (S5b1-003).
            let group_mi_step = GroupByMi::new(*SamTag::MI, self.tuning.per_step_byte_limit)
                .with_cell_tag(Some(*SamTag::CB))
                .with_record_filter(move |raw| consensus_pregroup_keep_raw(raw, allow_unmapped));
            self.pipeline.append_step(group_mi_step, tail)
        };

        // Inline consensus metrics wiring (Task 11) — see add_simplex for the
        // T1/T2 split. Codec's caller has a single symmetric min_reads_per_strand
        // (verified codec_caller.rs, checked identically against both strands),
        // so the duplex-shaped thresholds collapse to AB == BA == codec.min_reads.
        let min_reads = codec.min_reads;

        let t1_captures = self.consensus_metrics_captures.take();
        if let Some(existing) = &t1_captures {
            self.finalize_on_success.push(Box::new(
                crate::inline_metrics_collector::ConsensusMetricsFinalizeHook::inline(
                    existing,
                    &input_header,
                    crate::inline_metrics_collector::MetricsThresholds::Duplex {
                        min_ab_reads: min_reads,
                        min_ba_reads: min_reads,
                    },
                ),
            ));
        }
        let metrics_on = t1_captures.is_none() && codec.metrics.is_some();

        // Metrics header/library index from the INPUT header (see add_simplex),
        // built only on the metrics-on path so the metrics-off default retains
        // neither.
        let (header_arc, library_index_arc) = if metrics_on {
            (
                Some(Arc::new(input_header.clone())),
                Some(Arc::new(fgumi_bam_io::LibraryIndex::from_header(&input_header)?)),
            )
        } else {
            (None, None)
        };

        // Build the T2 captures once (only when metrics_on); cloned into
        // `consensus_cap.qc_metrics` below and shared with the
        // `ConsensusMetricsFinalizeHook` registered here.
        let t2_qc = if metrics_on {
            let captures = Arc::new(build_consensus_metrics_captures(
                codec.metrics.as_ref().unwrap(),
                codec.intervals.as_ref(),
                num_threads,
                || crate::inline_metrics_collector::ConsensusMetricsSlot::new_duplex(false),
            )?);
            self.finalize_on_success.push(Box::new(
                crate::inline_metrics_collector::ConsensusMetricsFinalizeHook::inline(
                    &captures,
                    &input_header,
                    crate::inline_metrics_collector::MetricsThresholds::Duplex {
                        min_ab_reads: min_reads,
                        min_ba_reads: min_reads,
                    },
                ),
            ));
            Some(captures)
        } else {
            None
        };

        let consensus_cap = CodecConsensusCaptures {
            track_rejects,
            read_name_prefix,
            read_group_id,
            consensus_options,
            accumulators: accumulators_for_step,
            progress: progress_records,
            header: header_arc,
            library_index: library_index_arc,
            qc_metrics: t2_qc.clone(),
        };

        // Wire the codec consensus step: one of four monomorphized variants on
        // the (rejects, metrics) axes; the metrics-OFF variants are the
        // existing, unmodified builders (spec §7.1 zero-overhead-when-off).
        // The metrics-ON variants now have the SAME Outputs shape as their
        // metrics-OFF siblings — metrics collection happens inside the
        // consensus worker body, so no extra branch or collector step is
        // wired here.
        let limit = self.tuning.per_step_byte_limit;
        let rejects_path = codec.rejects_opts.rejects.as_deref();
        let consensus_branch0 = match (track_rejects, metrics_on) {
            (true, false) => {
                let step = build_codec_consensus_step_with_rejects(limit, consensus_cap);
                let pt = self.pipeline.append_step(step, tail);
                self.wire_consensus_rejects_branch(pt, rejects_path, &input_header, "codec")?;
                pt
            }
            (false, false) => {
                let step = build_codec_consensus_step_kept_only(limit, consensus_cap);
                self.pipeline.append_step(step, tail)
            }
            (true, true) => {
                let step =
                    build_codec_consensus_step_with_rejects_and_metrics(limit, consensus_cap);
                let pt = self.pipeline.append_step(step, tail);
                self.wire_consensus_rejects_branch(pt, rejects_path, &input_header, "codec")?;
                pt
            }
            (false, true) => {
                let step = build_codec_consensus_step_metrics(limit, consensus_cap);
                self.pipeline.append_step(step, tail)
            }
        };
        // Branch 0 = consensus DecompressedBlock. Intermediate appends
        // DecodeRecords; Terminal leaves the DecompressedBlock for add_sink.
        let tail = self.finish_consensus_tail(consensus_branch0, position)?;
        self.current_tail = Some(tail);

        // Register the codec finalize hooks: the summary always, the stats file and
        // completion lines only after a successful run.
        // The chain-level StageTimingFinalizeHook is inserted at index 0 by
        // build() after all stages have been added — that way a single timer
        // covers the full pipeline run regardless of how many stages there are.
        self.finalize.push(Box::new(CodecFinalizeHook { accumulators: Arc::clone(&accumulators) }));
        self.finalize_on_success.push(Box::new(CodecStatsFinalizeHook {
            accumulators,
            stats_path: codec.stats_opts.stats.clone(),
            timer,
        }));

        Ok(())
    }

    /// Clip-specific step sequence:
    ///
    /// `GroupBam` →
    /// `ProcessOrdered` (clip templates + metrics accumulation) →
    /// `SerializeBamRecords` — **Terminal only**.
    ///
    /// For [`StagePosition::Terminal`], all three steps are appended and the
    /// chain tail is [`DecompressedBlock`] (bytes ready for `BgzfCompress`).
    ///
    /// For [`StagePosition::Intermediate`], only the first two steps are
    /// appended; the chain tail stays as [`BamTemplateBatch`] for the next
    /// stage to consume. Intermediate clip is not yet needed by any Phase 3
    /// runall combination; calling `add_clip` with `Intermediate` returns
    /// `Err` as a guard until a concrete fused path requires it.
    ///
    /// The output BAM carries the input header verbatim (clip preserves the
    /// query-grouped order it requires on input), matching `main`'s non-chain
    /// clip, which writes `&header` unchanged.
    ///
    /// Registers a `ClipFinalizeHook` for summary banner + timer, and — when
    /// `--metrics` is set — a success-only `ClipMetricsFinalizeHook` that reduces
    /// the per-thread detailed `ClippingMetricsCollection` accumulator and writes
    /// the metrics TSV. The chain-level [`StageTimingFinalizeHook`] is registered
    /// by [`Self::build`] (not here), so it captures the correct `Instant`.
    ///
    /// # Errors
    ///
    /// Returns errors if clip options are missing from the spec bag, if the
    /// reference FASTA is absent, if no clipping operation is requested, or if
    /// `position` is `Intermediate` (not yet implemented).
    ///
    /// [`DecompressedBlock`]: crate::pipeline::steps::types::DecompressedBlock
    /// [`BamTemplateBatch`]: crate::pipeline::steps::types::BamTemplateBatch
    #[allow(clippy::too_many_lines)]
    fn add_clip(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::warn_unwired_pipeline_flags;
        use crate::logging::OperationTimer;
        use crate::metrics::clip::ClippingMetricsCollection;
        use crate::per_thread_accumulator::PerThreadAccumulator;
        use crate::pipeline::chains::commands::clip::{
            ClipAtomicMetrics, ClipFinalizeHook, ClipMetricsFinalizeHook, ClipProcessCaptures,
            build_clip_process_step, build_clip_serialize_step,
        };
        use crate::pipeline::steps::group::bam::GroupBam;
        use log::info;

        if position == StagePosition::Intermediate {
            bail!(
                "intermediate clip not implemented; clip is typically terminal \
                (no Phase 3 runall combination requires it as an intermediate stage)"
            );
        }

        // Clip groups the record stream internally (GroupBam), so it consumes a
        // DecodedRecordBatch tail. If an upstream stage left a different tail type
        // (e.g. an intermediate Group emits BatchedProcessedPositionGroups), the
        // type-erased pipeline would build but panic at dispatch — reject it here
        // with a clear error.
        if !matches!(self.chain_tail_kind, ChainTailKind::DecodedRecordBatch { .. }) {
            bail!(
                "Stage::Clip requires a record-stream input (DecodedRecordBatch), but the chain \
                 tail is {:?}; clip cannot follow a stage that emits grouped templates or \
                 serialized bytes.",
                self.chain_tail_kind
            );
        }

        let clip = self
            .spec
            .stage_opts
            .clip
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Clip options missing from StageOptionsBag"))?;

        let tail = self.current_tail.expect("add_clip called before add_source");

        // Resolve source path for log messages only.
        let input_path = self.resolve_log_input_path();
        let output_path = self.spec.sink.output_path().clone();

        // Reference is always required for clip.
        crate::validation::validate_file_exists(&clip.reference, "Reference FASTA")?;

        // Validate that at least one clipping operation is requested.
        if !clip.upgrade_clipping
            && !clip.clip_overlapping_reads
            && !clip.clip_extending_past_mate
            && clip.read_one_five_prime == 0
            && clip.read_one_three_prime == 0
            && clip.read_two_five_prime == 0
            && clip.read_two_three_prime == 0
        {
            bail!("At least one clipping option is required");
        }

        let num_threads = self.spec.threading.num_threads();

        // fgbio's ClipBam requires query-grouped input (a template's reads must be
        // adjacent). The chain is clip's only execution path, so it must enforce this
        // via `require_query_grouped`; otherwise coordinate-sorted input would be
        // silently mis-clipped (mates scatter, so pair clip / overlap / mate-fix
        // no-op). Gated on Clip being the source stage: a future fused
        // group→clip chain has an upstream stage that orders the records, so this
        // guard must not reject that. `ChainSpec` exposes only `single_stage` today,
        // so clip is always the source stage and the guard always fires.
        if self.spec.stages.first() == Some(&Stage::Clip) {
            crate::commands::common::require_query_grouped(
                &self.header,
                &input_path.display().to_string(),
            )?;
        }

        let timer = OperationTimer::new("Clipping reads");

        info!("Clip");
        info!("  Input: {}", input_path.display());
        info!("  Output: {}", output_path.display());
        info!("  Clipping mode: {}", clip.clipping_mode);
        info!("  Clip overlapping reads: {}", clip.clip_overlapping_reads);
        info!("  Clip extending past mate: {}", clip.clip_extending_past_mate);
        info!("  {}", self.spec.threading.log_message());

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        // No output-header sort-order rewrite: `main`'s clip writes the input
        // header verbatim (clip preserves the query-grouped order it requires on
        // input), so the chain matches that rather than re-annotating `SO`.

        // Load reference (always required for clip).
        let reference = Arc::new(self.references.load(&clip.reference)?);

        // Shared atomic metric counters.
        let metrics = Arc::new(ClipAtomicMetrics::default());
        let progress_counter = Arc::new(std::sync::atomic::AtomicU64::new(0));

        // Per-thread detailed `--metrics` accumulator, bundled with the metrics
        // path in one `Option` — built only when `--metrics` is requested, one
        // slot per worker thread, merged by `ClipMetricsFinalizeHook` (success-only).
        // Bundling means the "accumulator and path are both Some or both None"
        // invariant is structural (a single `Option`, not two kept in sync), so
        // the finalize-hook registration below never needs to prove it via `.expect()`.
        let metrics_target: Option<(
            Arc<PerThreadAccumulator<ClippingMetricsCollection>>,
            std::path::PathBuf,
        )> = clip.metrics.clone().map(|path| {
            (PerThreadAccumulator::<ClippingMetricsCollection>::new(num_threads.max(1)), path)
        });

        // ── Step factories (see chains::commands::clip) ──────────────────
        let process_step = build_clip_process_step(
            self.tuning.per_step_byte_limit,
            ClipProcessCaptures {
                clipping_mode: clip.clipping_mode,
                auto_clip_attributes: clip.auto_clip_attributes,
                params: crate::commands::clip::ClipParams::from_clip(clip),
                header: self.header.clone(),
                reference: Arc::clone(&reference),
                metrics: Arc::clone(&metrics),
                progress: Arc::clone(&progress_counter),
                metrics_accumulator: metrics_target.as_ref().map(|(acc, _)| Arc::clone(acc)),
            },
        );
        let serialize_step = build_clip_serialize_step(self.tuning.per_step_byte_limit);

        // Wire the clip-specific steps.
        let tail = self.pipeline.append_step(
            GroupBam::new(self.tuning.template_batch_size, self.tuning.per_step_byte_limit),
            tail,
        );
        let tail = self.pipeline.append_step(process_step, tail);
        let tail = self.pipeline.append_step(serialize_step, tail);
        self.current_tail = Some(tail);

        // Clip has the same drain-bound shape as terminal group/dedup: the serial
        // GroupBam template-assembly spine (a template's reads must be gathered
        // together) is fed by the parallel decompress front, with light
        // per-template work (overlap trim + tag regen). Benchmarked ~7% faster
        // under downstream-first dispatch, output positionally identical. Clip is
        // always terminal (Intermediate bails above), so this is unconditional.
        // Only ever set the flag true, never clear it.
        if grouping_stage_wants_drain_first(Stage::Clip, position) {
            self.use_drain_first_scheduler = true;
        }

        // Register the clip finalize hooks: the counts always, the `--metrics` TSV
        // and the completion lines only after success.
        // The chain-level StageTimingFinalizeHook is inserted at index 0 by
        // build() after all stages have been added — that way a single timer
        // covers the full pipeline run regardless of how many stages there are.
        self.finalize.push(Box::new(ClipFinalizeHook { metrics }));
        self.finalize_on_success.push(Box::new(ClipMetricsFinalizeHook {
            metrics_target,
            progress_counter,
            timer,
        }));

        Ok(())
    }

    /// Add the copy-umi stage (`Stage::CopyUmi`).
    ///
    /// A pure per-record transform that copies the read-name UMI into `RX`.
    /// Mirrors filter's single-no-rejects shape (no template grouping, no
    /// rejects, no sort-order guard). The header is `self.header` — already
    /// `ensure_hd`'d + `add_pg`'d in `ChainBuilder::new` — and is not reassigned
    /// (a pure transform leaves the header shape unchanged). `CopyUmi::execute`
    /// always runs through this chain — there is no other execution path.
    fn add_copy_umi(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::warn_unwired_pipeline_flags;
        use crate::logging::OperationTimer;
        use crate::pipeline::chains::commands::copy_umi::{
            CopyUmiFinalizeHook, CopyUmiMetricsFinalizeHook, build_copy_umi_process_step,
            build_copy_umi_process_step_raw,
        };
        use log::info;

        if position == StagePosition::Intermediate {
            bail!(
                "intermediate copy-umi not implemented; copy-umi is a terminal, \
                standalone per-record transform"
            );
        }

        // Copy-umi consumes a record stream: the owned `DecodedRecordBatch` (SAM
        // source) or the borrowed `RecordBatch` decode-free fast path (BAM — see
        // `first_stage_uses_raw_record_fast_path`). Reject any other upstream tail.
        if !matches!(
            self.chain_tail_kind,
            ChainTailKind::DecodedRecordBatch { .. } | ChainTailKind::RecordBatch
        ) {
            bail!(
                "Stage::CopyUmi requires a record-stream input (DecodedRecordBatch or RecordBatch), \
                 but the chain tail is {:?}; copy-umi cannot follow a stage that emits grouped \
                 templates or serialized bytes.",
                self.chain_tail_kind
            );
        }

        let copy_umi = self
            .spec
            .stage_opts
            .copy_umi
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::CopyUmi options missing from StageOptionsBag"))?;

        let tail = self.current_tail.expect("add_copy_umi called before add_source");

        let input_path = self.resolve_log_input_path();

        let timer = OperationTimer::new("Copying UMIs from read names");
        let output_path = self.spec.sink.output_path().clone();
        info!("Starting copy-umi");
        info!("Input: {}", input_path.display());
        info!("Output: {}", output_path.display());

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        let num_threads = self.spec.threading.num_threads();
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        let setup = copy_umi.setup_pipeline(num_threads);
        let accumulators = Arc::clone(&setup.collected_metrics);

        let captures = copy_umi.process_captures(&setup)?;
        // On the decode-free fast path the step consumes a borrowed `RecordBatch`;
        // otherwise the owned `DecodedRecordBatch` (SAM source).
        let process_tail = if self.chain_tail_kind == ChainTailKind::RecordBatch {
            let step = build_copy_umi_process_step_raw(
                self.tuning.per_step_byte_limit,
                captures,
                Arc::clone(&accumulators),
            );
            self.pipeline.append_step(step, tail)
        } else {
            let step = build_copy_umi_process_step(
                self.tuning.per_step_byte_limit,
                captures,
                Arc::clone(&accumulators),
            );
            self.pipeline.append_step(step, tail)
        };
        self.current_tail = Some(process_tail);

        // Register the finalize hooks — BOTH on `finalize_on_success` (not the
        // always-run `finalize`): a bad record aborts the run before the pipeline
        // drains, so an always-run summary hook would log a partial summary on a
        // fail-fast error. The chain-level StageTimingFinalizeHook is inserted at
        // index 0 by `build()`.
        //
        // Order matters: the SUMMARY hook is registered BEFORE the metrics hook so
        // it runs first (`warn_and_log_copy_umi_summary` then
        // `write_copy_umi_metrics`) — the summary + completion-timer are logged
        // before a `--metrics` write failure, rather than being swallowed.
        self.finalize_on_success
            .push(Box::new(CopyUmiFinalizeHook { accumulators: Arc::clone(&accumulators), timer }));
        if let Some(metrics_path) = copy_umi.metrics.clone() {
            self.finalize_on_success
                .push(Box::new(CopyUmiMetricsFinalizeHook { accumulators, metrics_path }));
        }

        Ok(())
    }

    /// Filter-specific step sequence:
    ///
    /// - If `filter.filter_by_template`: `GroupByQueryname` inserted before the process step.
    /// - No-rejects path: `ProcessOrdered` (single output → `DecompressedBlock`).
    /// - With-rejects path: `Process2Ordered` (two outputs: branch 0 kept, branch 1 rejects).
    ///   Branch 1 is wired here to its own `BgzfCompress → WriteBgzfFile` sink; branch 0
    ///   becomes `current_tail` for `add_sink` to wire the primary output.
    ///
    /// [`StagePosition::Terminal`]: branch 0 is the chain's output. An
    /// [`StagePosition::Intermediate`] filter must be followed by `Realign`
    /// (`runall … filter --realign`): a `DecodeRecords` step turns the kept bytes
    /// back into a `DecodedRecordBatch` tail for realign's queryname grouper. The
    /// filter itself (records kept, rejects, metrics, reference, template mode) is
    /// the same in both positions.
    ///
    /// Registers a `FilterFinalizeHook` for metrics reduction + summary banner.
    /// The chain-level [`StageTimingFinalizeHook`] is registered by
    /// [`Self::build`] (not here), so it captures the correct `Instant`.
    ///
    /// # Errors
    ///
    /// Returns errors if filter options are missing from the spec bag, if the
    /// rejects path is missing when rejects is enabled, or if `position` is
    /// `Intermediate` and the next stage is not `Realign`.
    #[allow(clippy::too_many_lines)]
    fn add_filter(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::warn_unwired_pipeline_flags;
        use crate::logging::OperationTimer;
        use crate::pipeline::chains::commands::filter::{
            FilterFinalizeHook, FilterStatsFinalizeHook, build_filter_step_single_no_rejects,
            build_filter_step_single_no_rejects_raw, build_filter_step_single_with_rejects,
            build_filter_step_single_with_rejects_raw, build_filter_step_template_no_rejects,
            build_filter_step_template_with_rejects,
        };
        use crate::validation::validate_file_exists;
        use log::info;

        // An intermediate filter feeds only realign (`runall … filter --realign`):
        // its kept records are decoded back into a record stream, which realign
        // groups by queryname. No other stage may follow filter.
        if position == StagePosition::Intermediate {
            let next = self
                .spec
                .stages
                .iter()
                .position(|s| *s == Stage::Filter)
                .and_then(|i| self.spec.stages.get(i + 1));
            if next != Some(&Stage::Realign) {
                bail!(
                    "an intermediate filter stage can only be followed by realign \
                     (`runall … --stop-after filter --realign`); got {next:?} after filter"
                );
            }
        }

        // Filter consumes a record stream (either a GroupByQueryname step in
        // filter-by-template mode or a single-record filter step), so it needs a
        // DecodedRecordBatch tail — the same requirement as clip/dedup. If an upstream
        // stage left a different tail type (e.g. an intermediate Group emits
        // BatchedProcessedPositionGroups), the type-erased pipeline would build but
        // panic at dispatch — reject it here.
        // Filter consumes a record stream: the owned `DecodedRecordBatch` (SAM
        // source, or `--filter-by-template`) or the borrowed `RecordBatch`
        // decode-free fast path (BAM single-record filter — see
        // `first_stage_uses_raw_record_fast_path`).
        if !matches!(
            self.chain_tail_kind,
            ChainTailKind::DecodedRecordBatch { .. } | ChainTailKind::RecordBatch
        ) {
            bail!(
                "Stage::Filter requires a record-stream input (DecodedRecordBatch or RecordBatch), \
                 but the chain tail is {:?}; filter cannot follow a stage that emits grouped \
                 templates or serialized bytes.",
                self.chain_tail_kind
            );
        }

        let filter = self
            .spec
            .stage_opts
            .filter
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Filter options missing from StageOptionsBag"))?;

        let tail = self.current_tail.expect("add_filter called before add_source");

        let input_path = self.resolve_log_input_path();

        if let Some(ref reference) = filter.reference {
            validate_file_exists(reference, "Reference FASTA")?;
        }

        // Validate parameter counts (1-3 values for duplex support).
        filter.validate_parameters()?;

        // FILT3-02: filtering is template-based, so coordinate-sorted input
        // silently scatters mates and corrupts the both-primaries-pass logic.
        // Reject it on the chain — the only filter execution path — so filter
        // rejects mis-ordered input before any record is processed (mirrors
        // `add_group`'s `require_group_input_ordering` call, shared verbatim
        // with `Group::execute`).
        crate::commands::common::require_query_grouped(
            &self.header,
            &input_path.display().to_string(),
        )?;

        let timer = OperationTimer::new("Filtering consensus reads");

        // Resolve output path for log.
        let output_path = self.spec.sink.output_path().clone();

        info!("Starting Filter");
        info!("Input: {}", input_path.display());
        info!("Output: {}", output_path.display());
        match &filter.reference {
            Some(r) => info!("Reference: {}", r.display()),
            None => info!("Reference: <none> (tag regeneration disabled)"),
        }
        info!("Min reads: {:?}", filter.min_reads);
        info!("Max read error rate: {:?}", filter.max_read_error_rate);
        info!("Max base error rate: {:?}", filter.max_base_error_rate);
        if let Some(q) = filter.min_base_quality {
            info!("Min base quality: {q}");
        }
        if let Some(q) = filter.min_mean_base_quality {
            info!("Min mean base quality: {q}");
        }
        info!("Max no-call fraction: {}", filter.max_no_call_fraction);
        if !filter.min_methylation_depth.is_empty() {
            info!("Min methylation depth: {:?}", filter.min_methylation_depth);
        }
        if filter.require_strand_methylation_agreement {
            info!("Require strand methylation agreement: true");
        }
        if let Some(frac) = filter.min_conversion_fraction {
            info!("Min conversion fraction: {frac}");
        }
        if filter.methylation_mode != fgumi_consensus::MethylationMode::Disabled {
            info!("Methylation mode: {:?}", filter.methylation_mode);
        }

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        let num_threads = self.spec.threading.num_threads();
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        // Build shared FilterPipelineSetup (config, reference, accumulators, progress).
        let setup = filter.setup_pipeline(num_threads)?;
        let accumulators = Arc::clone(&setup.collected_metrics);

        let filter_by_template = filter.filter_by_template;
        let track_rejects = filter.rejects.is_some();

        // The borrowed `RecordBatch` fast path is single-record only; the
        // template grouper needs the owned `DecodedRecordBatch`.
        // `first_stage_uses_raw_record_fast_path` already excludes
        // `--filter-by-template`, so this pairing is unreachable — assert it
        // rather than silently mis-wire a `GroupByQueryname` onto a RecordBatch.
        let on_fast_path = self.chain_tail_kind == ChainTailKind::RecordBatch;
        if on_fast_path && filter_by_template {
            bail!(
                "internal error: --filter-by-template reached the decode-free RecordBatch fast \
                 path, which cannot feed the template grouper"
            );
        }

        // If template-aware, insert the queryname grouper before process — the
        // parallel `AssembleTemplates` map when the source cut left batches closed
        // under queryname (filter-by-template first stage), else the serial
        // `GroupByQueryname`.
        let tail = if filter_by_template { self.append_queryname_grouper(tail) } else { tail };

        // Select and append the process step (kept-only or kept+rejects). On the
        // decode-free fast path (`on_fast_path`) the single-record steps consume
        // a borrowed `RecordBatch`; otherwise the owned `DecodedRecordBatch`.
        let process_tail = match (filter_by_template, track_rejects) {
            (false, false) => {
                let captures = filter.process_captures(&setup, &self.header);
                if on_fast_path {
                    let step = build_filter_step_single_no_rejects_raw(
                        self.tuning.per_step_byte_limit,
                        captures,
                        Arc::clone(&accumulators),
                    );
                    self.pipeline.append_step(step, tail)
                } else {
                    let step = build_filter_step_single_no_rejects(
                        self.tuning.per_step_byte_limit,
                        captures,
                        Arc::clone(&accumulators),
                    );
                    self.pipeline.append_step(step, tail)
                }
            }
            (false, true) => {
                let captures = filter.process_captures(&setup, &self.header);
                if on_fast_path {
                    let step = build_filter_step_single_with_rejects_raw(
                        self.tuning.per_step_byte_limit,
                        captures,
                        Arc::clone(&accumulators),
                    );
                    self.pipeline.append_step(step, tail)
                } else {
                    let step = build_filter_step_single_with_rejects(
                        self.tuning.per_step_byte_limit,
                        captures,
                        Arc::clone(&accumulators),
                    );
                    self.pipeline.append_step(step, tail)
                }
            }
            (true, false) => {
                let captures = filter.process_captures(&setup, &self.header);
                let step = build_filter_step_template_no_rejects(
                    self.tuning.per_step_byte_limit,
                    captures,
                    Arc::clone(&accumulators),
                );
                self.pipeline.append_step(step, tail)
            }
            (true, true) => {
                let captures = filter.process_captures(&setup, &self.header);
                let step = build_filter_step_template_with_rejects(
                    self.tuning.per_step_byte_limit,
                    captures,
                    Arc::clone(&accumulators),
                );
                self.pipeline.append_step(step, tail)
            }
        };
        // process_tail = (process_step_idx, BranchIdx(0)) = kept branch.

        // Wire the rejects branch (branch 1) to its own compress+write sink, when present.
        if track_rejects {
            let rejects_path = filter
                .rejects
                .as_ref()
                .ok_or_else(|| anyhow!("rejects path missing (build_for dispatch bug)"))?;
            // Branch 1 of process_tail is the rejects output.
            let writer = self.rejects_writer(rejects_path, self.header.clone(), "filter");
            self.wire_side_writer((process_tail.0, BranchIdx(1)), writer);
        }

        match position {
            // Branch 0 of process_tail (kept) becomes current_tail for add_sink.
            StagePosition::Terminal => self.current_tail = Some(process_tail),
            // Intermediate (before realign): decode the kept records, which the
            // step serialized record-aligned, back into a record stream, as an
            // intermediate consensus stage does (`finish_consensus_tail`). Its
            // batches are closed under queryname when the filter's were (a
            // queryname-cut or consensus input), and always in template mode,
            // where every batch holds whole templates; then realign's queryname
            // grouper runs as the parallel `AssembleTemplates`. Realign reads only
            // the queryname hash from the key.
            StagePosition::Intermediate => {
                use crate::pipeline::steps::parse::decode::DecodeRecords;
                let closed = filter_by_template
                    || matches!(
                        self.chain_tail_kind,
                        ChainTailKind::DecodedRecordBatch { closed_under_queryname: true }
                    );
                let decoded = self.pipeline.append_step(
                    DecodeRecords::new(
                        fgumi_bam_io::GroupKeyConfig::name_hash_only(
                            fgumi_bam_io::LibraryIndex::default(),
                        ),
                        self.tuning.per_step_byte_limit,
                    )
                    .with_closed_batches(closed),
                    process_tail,
                );
                self.current_tail = Some(decoded);
                self.chain_tail_kind =
                    ChainTailKind::DecodedRecordBatch { closed_under_queryname: closed };
            }
        }

        // Register the filter finalize hooks. The stats file and the completion
        // lines come from a success-only hook so a failed/partial run never
        // publishes counts or claims to have finished; the summary banner stays on
        // the always-run hook so it reports even after a failure.
        // The chain-level StageTimingFinalizeHook is inserted at index 0 by
        // build() after all stages have been added — that way a single timer
        // covers the full pipeline run regardless of how many stages there are.
        self.finalize_on_success.push(Box::new(FilterStatsFinalizeHook {
            accumulators: Arc::clone(&accumulators),
            stats_path: filter.stats.clone(),
            has_rejects: track_rejects,
            timer,
        }));
        self.finalize.push(Box::new(FilterFinalizeHook {
            accumulators,
            methylation_skips: Arc::clone(&setup.methylation_skips),
        }));

        Ok(())
    }

    /// Retag-specific step: a single per-record `ProcessOrdered` transform.
    ///
    /// retag is a pure per-record tag rewriter (no grouping, no rejects), so this
    /// mirrors `add_filter`'s `(false, false)` branch: consume the record-stream
    /// tail (owned `DecodedRecordBatch` for a SAM source, or the borrowed
    /// `RecordBatch` decode-free fast path for a BAM source — see
    /// `first_stage_uses_raw_record_fast_path`), apply the ops, serialise every
    /// record. The
    /// `OperationTimer` + `Starting Retag` banner are constructed here (matching
    /// `add_filter`/`add_dedup` — the builder owns the banner, not the command's
    /// `execute_chain`), and the timer is moved into `RetagMetricsFinalizeHook`.
    /// Two finalize hooks are registered: a success-only
    /// `RetagMetricsFinalizeHook` (warn-on-zero + `--metrics` TSV + timer
    /// completion, so a failed run publishes none of them) and an always-run
    /// `RetagFinalizeHook` (summary banner).
    ///
    /// # Errors
    /// Returns an error if `position` is `Intermediate`, if the chain tail is not
    /// a record stream, or if the retag options are missing from the bag.
    fn add_retag(&mut self, position: StagePosition) -> Result<()> {
        use crate::commands::common::warn_unwired_pipeline_flags;
        use crate::logging::OperationTimer;
        use crate::pipeline::chains::commands::retag::{
            RetagFinalizeHook, RetagMetricsFinalizeHook, build_retag_process_step,
            build_retag_process_step_raw,
        };
        use log::info;

        if position == StagePosition::Intermediate {
            bail!(
                "intermediate retag not implemented; retag is a standalone terminal transform \
                 (no runall combination requires it as an intermediate stage)"
            );
        }

        // retag consumes a record stream: the owned `DecodedRecordBatch` (SAM
        // source) or the borrowed `RecordBatch` decode-free fast path (BAM — see
        // `first_stage_uses_raw_record_fast_path`), like filter/copy-umi.
        if !matches!(
            self.chain_tail_kind,
            ChainTailKind::DecodedRecordBatch { .. } | ChainTailKind::RecordBatch
        ) {
            bail!(
                "Stage::Retag requires a record-stream input (DecodedRecordBatch or RecordBatch), \
                 but the chain tail is {:?}; retag cannot follow a stage that emits grouped \
                 templates or serialized bytes.",
                self.chain_tail_kind
            );
        }

        let retag = self
            .spec
            .stage_opts
            .retag
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Retag options missing from StageOptionsBag"))?;

        let tail = self.current_tail.expect("add_retag called before add_source");

        let input_path = self.resolve_log_input_path();

        let timer = OperationTimer::new("Rewriting tags");
        let output_path = self.spec.sink.output_path().clone();
        info!("Starting Retag");
        info!("Input: {}", input_path.display());
        info!("Output: {}", output_path.display());
        for op in &retag.operations {
            info!("Operation: {op}");
        }

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        let num_threads = self.spec.threading.num_threads();
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        let setup = retag.setup_pipeline(num_threads);
        let accumulators = Arc::clone(&setup.collected_metrics);

        let captures = retag.process_captures(&setup);
        // On the decode-free fast path the step consumes a borrowed `RecordBatch`;
        // otherwise the owned `DecodedRecordBatch` (SAM source).
        let process_tail = if self.chain_tail_kind == ChainTailKind::RecordBatch {
            let step = build_retag_process_step_raw(
                self.tuning.per_step_byte_limit,
                captures,
                Arc::clone(&accumulators),
            );
            self.pipeline.append_step(step, tail)
        } else {
            let step = build_retag_process_step(
                self.tuning.per_step_byte_limit,
                captures,
                Arc::clone(&accumulators),
            );
            self.pipeline.append_step(step, tail)
        };
        self.current_tail = Some(process_tail);

        // Success-only: warn-on-zero + metrics TSV + timer completion.
        self.finalize_on_success.push(Box::new(RetagMetricsFinalizeHook {
            accumulators: Arc::clone(&accumulators),
            operations: retag.operations.clone(),
            metrics: retag.metrics.clone(),
            progress: Arc::clone(&setup.progress_counter),
            timer,
        }));
        // Always-run: summary banner.
        self.finalize.push(Box::new(RetagFinalizeHook {
            accumulators,
            operations: retag.operations.clone(),
            progress: Arc::clone(&setup.progress_counter),
        }));

        Ok(())
    }

    /// Dedup-specific step sequence:
    ///
    /// `GroupByPosition::with_secondary_supplementary` →
    /// `ProcessOrdered` (dedup + metrics accumulation) →
    /// `MiAssign` (serial MI counter) →
    /// `ProcessWithWorkerState` (serialize records with MI tags) →
    /// `DedupOrder` (template-coordinate output order) — **both Terminal only**.
    ///
    /// For [`StagePosition::Terminal`], all five steps are appended and the
    /// chain tail is [`DecompressedBlock`] (bytes ready for `BgzfCompress`).
    ///
    /// For [`StagePosition::Intermediate`], only the first three steps are
    /// appended; the chain tail stays as [`BatchedProcessedDedupGroups`] for
    /// the next stage to consume. Dedup is always terminal (standalone `fgumi
    /// dedup`, or runall's `… → sort → dedup`, where it consumes the
    /// intermediate sort's decoded records); calling `add_dedup` with
    /// `Intermediate` returns `Err` as a guard until a concrete fused path
    /// requires it.
    ///
    /// Registers an always-run `DedupFinalizeHook` for the missing-`tc`-tag check,
    /// and a success-only `DedupMetricsFinalizeHook` for the metrics files, summary
    /// and timer.
    /// The chain-level [`StageTimingFinalizeHook`] is registered by
    /// [`Self::build`] (not here), so it captures the correct `Instant`.
    ///
    /// # Errors
    ///
    /// Returns errors if the input is not template-coordinate sorted, if the
    /// dedup options are missing from the spec bag, or if `position` is
    /// `Intermediate` (not yet implemented).
    ///
    /// [`DecompressedBlock`]: crate::pipeline::steps::types::DecompressedBlock
    /// [`BatchedProcessedDedupGroups`]: crate::commands::dedup::BatchedProcessedDedupGroups
    #[allow(clippy::too_many_lines)]
    fn add_dedup(&mut self, position: StagePosition) -> Result<()> {
        use crate::assigner::Strategy;
        use crate::commands::common::warn_unwired_pipeline_flags;
        use crate::logging::OperationTimer;
        use crate::per_thread_accumulator::PerThreadAccumulator;
        use crate::pipeline::chains::commands::dedup::{
            DedupFinalizeHook, DedupMetricsFinalizeHook, build_mi_assign_step, build_process_step,
            build_serialize_step,
        };
        use crate::pipeline::chains::commands::dedup_order::DedupOrder;
        use crate::pipeline::steps::dedup_join::{DedupJoin, DedupJoinCounts, DedupJoiner};
        use crate::pipeline::steps::group::position::GroupByPosition;
        use crate::sam::SamTag;
        use crate::sam::is_template_coordinate_sorted;
        use log::info;

        if position == StagePosition::Intermediate {
            bail!(
                "intermediate dedup not implemented; dedup is typically terminal \
                (no Phase 3 runall combination requires it as an intermediate stage)"
            );
        }

        // Dedup groups the record stream internally (GroupByPosition), so it
        // consumes a DecodedRecordBatch tail. Reject an incompatible upstream
        // tail (e.g. an intermediate Group's BatchedProcessedPositionGroups) here
        // rather than dispatch-panicking in the type-erased pipeline.
        if !matches!(self.chain_tail_kind, ChainTailKind::DecodedRecordBatch { .. }) {
            bail!(
                "Stage::Dedup requires a record-stream input (DecodedRecordBatch), but the chain \
                 tail is {:?}; dedup cannot follow a stage that emits grouped templates or \
                 serialized bytes.",
                self.chain_tail_kind
            );
        }

        let dedup = self
            .spec
            .stage_opts
            .dedup
            .as_ref()
            .ok_or_else(|| anyhow!("Stage::Dedup options missing from StageOptionsBag"))?;

        // Same `--min-umi-length` checks as standalone `fgumi dedup`.
        crate::umi::validate_min_umi_length(dedup.min_umi_length, dedup.strategy)?;

        let tail = self.current_tail.expect("add_dedup called before add_source");

        // Validate template-coordinate sort order.
        if !is_template_coordinate_sorted(&self.header) {
            bail!(
                "Input BAM must be template-coordinate sorted (header must advertise \
                 SO:unsorted, GO:query, and SS:template-coordinate).\n\n\
                 To prepare your BAM file, run:\n  \
                 fgumi zipper -i mapped.bam -u unmapped.bam -r reference.fa -o merged.bam\n  \
                 fgumi sort -i merged.bam -o sorted.bam --order template-coordinate"
            );
        }
        info!("Template-coordinate sorted");

        let timer = OperationTimer::new("Marking duplicates");

        // Resolve source path for log messages only (mirrors `add_group`).
        let input_path = self.resolve_log_input_path();
        let output_path = self.spec.sink.output_path().clone();

        info!("Starting dedup");
        info!("Input: {}", input_path.display());
        info!("Output: {}", output_path.display());

        // Handle --no-umi mode: force identity strategy (and identity forces zero edits).
        if dedup.no_umi && !matches!(dedup.strategy, Strategy::Identity) {
            info!("--no-umi mode: overriding strategy to identity");
        }
        let (effective_strategy, effective_edits) = dedup.effective_strategy_and_edits();

        info!("Strategy: {effective_strategy:?}");

        let min_mapq: u8 = dedup.min_map_q;

        info!("Edits: {effective_edits}");
        info!("Remove duplicates: {}", dedup.remove_duplicates);
        if dedup.no_umi {
            info!("No-UMI mode: deduplicating by position only");
        }
        crate::commands::common::log_index_threshold(
            effective_strategy,
            effective_edits,
            dedup.index_threshold,
        );

        warn_unwired_pipeline_flags(&self.spec.scheduler);
        let num_threads = self.spec.threading.num_threads();
        info!("{}", self.spec.threading.log_message());
        info!("Using pipeline with {num_threads} threads");

        let raw_tag = SamTag::RX;
        let assign_tag_bytes: [u8; 2] = *SamTag::MI;
        let filter_config = crate::template_filter::TemplateFilterConfig {
            umi_tag: *raw_tag,
            min_mapq,
            include_non_pf: dedup.include_non_pf_reads,
            min_umi_length: dedup.min_umi_length,
            no_umi: dedup.no_umi,
            // Always false: `--include-unmapped` splits no-mapped-read templates
            // off *before* the filter runs, so an unmapped template reaching the
            // filter is always a rejection (matches the non-chain dedup path).
            // `--include-invalid-umis` likewise leaves this config untouched: its
            // pass-throughs are split off before the filter by a predicate that
            // runs the filter with this config and with the UMI checks off.
            allow_unmapped: false,
        };

        let accumulators =
            PerThreadAccumulator::<crate::commands::dedup::CollectedDedupMetrics>::new(num_threads);
        let accumulators_for_process = Arc::clone(&accumulators);

        let assigner_pool = stage_assigner_pool(num_threads);
        // Output-order keys, resolved against the same header decode uses.
        let order_keys = Arc::new(self.output_order_keys());

        // The half-mapped join (unless `--no-half-mapped-join`): a serial join step holds the
        // half-mapped templates `fgumi zipper` stamped "first" (its default) until the pairs of
        // their contig have passed, deciding per record from `tc`; unstamped ones are left where
        // they are, as `--no-half-mapped-join` leaves them. It keeps a quarter of `--max-memory`
        // and the queues the rest (see `half_mapped_budgets`), spilling to disk past its share.
        let half_mapped_mode = dedup.half_mapped_mode();
        let join = half_mapped_mode == crate::half_mapped::HalfMappedMode::Join;
        // What deduplicates each position group, and what the join deduplicates lone mates and
        // fragments again with.
        let dedup_settings = crate::commands::dedup::DedupSettings {
            filter_config,
            strategy: effective_strategy,
            edits: effective_edits,
            index_threshold: dedup.index_threshold,
            assigner_pool,
            raw_tag,
            min_umi_length: dedup.min_umi_length,
            no_umi: dedup.no_umi,
            passthrough: crate::commands::dedup::DedupPassthrough {
                include_unmapped: dedup.include_unmapped,
                include_invalid_umis: dedup.include_invalid_umis,
            },
        };

        // ── Step factories (see chains::commands::dedup) ──────────────────
        let process_step = build_process_step(
            self.tuning.per_step_byte_limit,
            dedup_settings.clone(),
            half_mapped_mode,
            accumulators_for_process,
            Arc::clone(&order_keys),
        );
        // Duplication ladder recorder (`--duplication-ladder`).
        // `Some` only when the flag is set; shared (via `Arc`) between the serial
        // MI-assign step, which accumulates it in coordinate order, and the
        // finalize hook, which writes it. `None` means the MI-assign step does
        // zero extra work.
        let ladder_recorder = dedup.duplication_ladder.as_ref().map(|_| {
            Arc::new(parking_lot::Mutex::new(
                crate::commands::dedup::DuplicationLadderRecorder::new(dedup.ladder_interval),
            ))
        });
        let mi_assign_step = build_mi_assign_step(
            self.tuning.per_step_byte_limit,
            Arc::clone(&accumulators),
            ladder_recorder.clone(),
        );
        let serialize_step = build_serialize_step(
            self.tuning.per_step_byte_limit,
            dedup.remove_duplicates,
            assign_tag_bytes,
            Arc::clone(&self.progress_records),
            order_keys,
        );

        // Wire the dedup-specific steps. With --verify, the position grouper
        // strictly checks template-coordinate order as records stream through the
        // serial step. When it joins, it warns on input that mixes stamped and unstamped
        // half-mapped templates or pairs across contigs (without the join nothing is marked as a
        // copy, so the mix changes nothing).
        let mixed_half_mapped_warned = Arc::new(std::sync::atomic::AtomicBool::new(false));
        let mut group_by_position =
            GroupByPosition::with_secondary_supplementary(self.tuning.per_step_byte_limit)
                .tracking_next_group_start()
                .with_cross_placement_boundaries(join);
        if join {
            group_by_position = group_by_position.warning_on_mixed_stamping(
                JoinCommand::Dedup,
                Arc::clone(&mixed_half_mapped_warned),
            );
        }
        if !dedup.include_unmapped {
            group_by_position = group_by_position.splitting_unmapped();
        }
        if dedup.verify {
            group_by_position = match &self.pending_header_handle {
                Some(header) => group_by_position.verifying_runtime(header.clone()),
                None => group_by_position.verifying(&self.header),
            };
        }
        let tail = self.pipeline.append_step(group_by_position, tail);
        let tail = self.pipeline.append_step(process_step, tail);
        let (tail, half_mapped_report) = if join {
            let budgets =
                half_mapped_budgets(self.spec.queue_memory.calculate_memory_limit(num_threads)?);
            self.half_mapped_queue_budget = Some(budgets.queues);
            let budget = usize::try_from(budgets.join).unwrap_or(usize::MAX);
            let counts = Arc::new(parking_lot::Mutex::new(DedupJoinCounts::default()));
            let joiner = DedupJoiner::new(
                budget,
                &self.header,
                self.half_mapped_spill_dir(),
                dedup_settings,
            );
            let join_step =
                DedupJoin::new(joiner, Arc::clone(&counts), self.tuning.per_step_byte_limit);
            let tail = self.pipeline.append_step(join_step, tail);
            (tail, Some(counts))
        } else {
            (tail, None)
        };
        let tail = self.pipeline.append_step(mi_assign_step, tail);
        let tail = self.pipeline.append_step(serialize_step, tail);
        let tail =
            self.pipeline.append_step(DedupOrder::new(self.tuning.per_step_byte_limit), tail);
        self.current_tail = Some(tail);

        // Dedup has the same drain-bound shape as terminal `group` (a serial
        // grouping spine fed by the parallel decompress front) and is always
        // terminal (Intermediate bails above), so it opts into the downstream-first
        // `DrainFirstScheduler` — see `grouping_stage_wants_drain_first`. Only ever
        // set the flag true, never clear it.
        if grouping_stage_wants_drain_first(Stage::Dedup, position) {
            self.use_drain_first_scheduler = true;
        }

        // Register the dedup finalize hooks: the counts and the `tc` check always,
        // the metrics files and completion lines only after a run that succeeds and
        // passes it.
        // The chain-level StageTimingFinalizeHook is inserted at index 0 by
        // build() after all stages have been added — that way a single timer
        // covers the full pipeline run regardless of how many stages there are.
        let library_index = fgumi_bam_io::LibraryIndex::from_header(&self.header)?;
        let runtime_header = self.pending_header_handle.clone().map(|handle| {
            crate::pipeline::chains::commands::dedup::RuntimeHeader {
                handle,
                sample_override: dedup.sample.clone(),
            }
        });
        self.finalize.push(Box::new(DedupFinalizeHook {
            accumulators: Arc::clone(&accumulators),
            library_index: library_index.clone(),
            runtime_header: runtime_header.clone(),
        }));
        self.finalize_on_success.push(Box::new(DedupMetricsFinalizeHook {
            accumulators,
            metrics_path: dedup.metrics.clone(),
            family_size_histogram_path: dedup.family_size_histogram.clone(),
            // Pair the path with its recorder: both are derived from
            // `dedup.duplication_ladder`, so `zip` yields `Some` exactly when the
            // flag is set — the invariant is now in the type, not an assert.
            duplication_ladder: dedup.duplication_ladder.clone().zip(ladder_recorder),
            library_index,
            sample: crate::commands::dedup::resolve_sample(&self.header, dedup.sample.as_deref()),
            runtime_header,
            half_mapped: half_mapped_report,
            mixed_half_mapped_warned,
            timer,
        }));

        Ok(())
    }
}

/// Whether `stages` should have the Decode step cache the UMI (RX) value
/// position (see [`ChainBuilder::bam_group_key_config`]).
///
/// `Group` and `Dedup` both key their per-template UMI-assignment lookup on a
/// fixed RX tag and consume the cache through the same
/// `Template::cached_umi()` fallback path (see `bam_group_key_config`'s doc
/// comment for the full rationale), so both enable it. Extracted as a free
/// function so the gate can be unit tested without constructing a full
/// `ChainBuilder` (which requires an opened BAM/SAM/FASTQ source).
///
/// [`ChainBuilder::bam_group_key_config`]: ChainBuilder::bam_group_key_config
fn stages_want_umi_cache(stages: &[Stage]) -> bool {
    stages.iter().any(|s| matches!(s, Stage::Group | Stage::Dedup))
}

/// Whether the Decode step should actually cache the UMI (RX) value position,
/// combining [`stages_want_umi_cache`] with the `--no-umi` override.
///
/// `--no-umi` forces identity/position-only grouping on both `Group` and
/// `Dedup` (see their `no_umi` handling in `src/lib/commands/{group,dedup}.rs`),
/// so neither ever calls `Template::cached_umi()` in that mode — the non-chain
/// paths (`GroupReadsByUmi::execute`, `MarkDuplicates::execute`) already skip
/// `GroupKeyConfig::with_umi_tag` under `--no-umi` for exactly this reason. This
/// keeps `stages_want_umi_cache` a pure function of `stages` alone (so its
/// existing tests need no `no_umi` parameter) while still gating the combined
/// decision on it; `no_umi` is threaded in here, at
/// [`ChainBuilder::bam_group_key_config`]'s call site, rather than folded into
/// `stages_want_umi_cache` itself.
///
/// [`ChainBuilder::bam_group_key_config`]: ChainBuilder::bam_group_key_config
fn umi_cache_enabled(stages: &[Stage], no_umi: bool) -> bool {
    stages_want_umi_cache(stages) && !no_umi
}

/// Whether a `Group`, `Dedup`, or `Clip` stage at this position makes the chain
/// drain-bound, so [`ChainBuilder::add_group`]/[`ChainBuilder::add_dedup`]/
/// [`ChainBuilder::add_clip`] opt it into the downstream-first
/// [`DrainFirstScheduler`](crate::pipeline::core::runtime::DrainFirstScheduler)
/// in place of the default upstream-first scheduler.
///
/// A *terminal* `Group`, `Dedup`, or `Clip` is drain-bound: a serial grouping
/// spine (`GroupByPosition`/`GroupBam` → process → … → Serialize) that must see
/// a template's records together is fed by the N-way parallel decompress front,
/// so one worker should drain the spine while the rest keep producing. A `Group`
/// fused into a consensus stage (Intermediate) is production-bound downstream,
/// where downstream-first dispatch can hurt, so it does not qualify. `Dedup` and
/// `Clip` are always terminal (their Intermediate forms are rejected in
/// [`ChainBuilder::add_dedup`]/[`ChainBuilder::add_clip`]), so only the Terminal
/// arm is ever reachable for them.
///
/// This gate is deliberately narrow. An empirical scheduler sweep (via the
/// hidden `--pool-scheduler` override) found drain-first modestly helps several
/// other commands (retag ~5%, simplex/codec ~3%) but *catastrophically* hurts
/// `extract` (~5.6× slower — its FASTQ source is the bottleneck and
/// downstream-first starves it), so nothing is enabled here without a measured,
/// output-verified win. Group/dedup/clip are the confirmed strong, zero-output-
/// change winners; the others stay on the default pending their own decision.
///
/// This governs only the group/dedup opt-in. A BAM **sort source** opts the
/// whole sort-first pipeline in separately, in [`ChainBuilder::add_sort`], keyed
/// on runtime source information this predicate does not see — so a
/// `sort→group→consensus` chain still runs drain-first even though its group is
/// Intermediate here (the flag, once set, is never cleared). Extracted as a free
/// function so the gate can be unit tested without constructing a full
/// `ChainBuilder` (which requires an opened source).
fn grouping_stage_wants_drain_first(stage: Stage, position: StagePosition) -> bool {
    matches!(
        (stage, position),
        (Stage::Group | Stage::Dedup | Stage::Clip, StagePosition::Terminal)
    )
}

/// A sort-first chain's input read chain-natively (see
/// `ChainBuilder::native_input_path`): one open file, shared by the header
/// parse and the positional reads.
#[derive(Clone, Debug)]
struct NativeInput {
    /// The open file.
    file: Arc<std::fs::File>,
    /// Its length when opened.
    len: u64,
}

/// The sort's resolved per-phase counts and caps (see `ChainBuilder::sort_plan`).
#[derive(Clone)]
struct SortPlan {
    /// The worker pool the counts were resolved in.
    pool: usize,
    phases: crate::commands::common::PhaseThreads,
    caps: SortCaps,
}

/// The sort's two shared admission caps; each exists only for an explicit
/// override of its phase.
#[derive(Clone)]
struct SortCaps {
    phase1: Option<Arc<fgumi_pipeline_core::PhaseCap>>,
    phase2: Option<Arc<fgumi_pipeline_core::PhaseCap>>,
}

/// A sort's place on the chain's memory hand-off gate
/// ([`MemoryGate`](fgumi_pipeline_io::sort::MemoryGate)).
#[derive(Clone)]
enum SortGate {
    /// No gate: the sort sizes its runs from its own budget. Every sort of a
    /// chain without a coordinate-sorted side output, and a side sort that is
    /// its chain's only sort.
    None,
    /// The upstream sort: its front spills its last run whenever a run is on
    /// disk, and its merge publishes what it holds.
    Main(Arc<fgumi_pipeline_io::sort::MemoryGate>),
    /// A downstream sort, one of `downstream` sharing what the upstream sort
    /// leaves of the budget.
    Reader { gate: Arc<fgumi_pipeline_io::sort::MemoryGate>, downstream: std::num::NonZeroU32 },
}

/// The sorts sharing a descriptor budget ([`ChainBuilder::temp_file_sort_roles`])
/// or a memory gate ([`ChainBuilder::side_sort_roles`]). At least one downstream
/// sort is present; a memory gate additionally requires a coordinate side sort.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct SortRoles {
    /// The upstream (main) sort, before group or consensus.
    has_main: bool,
    /// A coordinate-sorted grouped output: a downstream sort.
    side: bool,
    /// A sort after `realign` (`--realign`'s trailing sort): a downstream sort.
    trailing: bool,
}

impl SortRoles {
    /// The downstream sorts: the side sort and/or the trailing sort.
    fn downstream(self) -> std::num::NonZeroU32 {
        debug_assert!(self.side || self.trailing);
        if self.side && self.trailing {
            std::num::NonZeroU32::MIN.saturating_add(1)
        } else {
            std::num::NonZeroU32::MIN
        }
    }

    /// Whether more than one sort shares the budget.
    fn shared(self) -> bool {
        self.has_main || (self.side && self.trailing)
    }
}

/// The builder's state for a coordinate side sort's memory gate and any
/// overlapping sorts' descriptor limits.
#[derive(Default)]
struct SideSortState {
    /// The chain's memory hand-off gate, created by the first sort that needs
    /// it ([`ChainBuilder::chain_sort_gate`]).
    gate: Option<Arc<fgumi_pipeline_io::sort::MemoryGate>>,
    /// The shared temp-file limits have been logged.
    limits_logged: bool,
    /// Each sort's role, budget and temp-file limit, in wiring order (test
    /// support).
    #[cfg(test)]
    probes: Vec<SortRoleProbe>,
}

/// One sort's role, budget and temp-file limit as its caller resolved them
/// (test support).
#[cfg(test)]
#[derive(Debug, Clone, PartialEq, Eq)]
struct SortRoleProbe {
    owner: &'static str,
    /// `none`, `main budget=M` or `reader n=N early=E`.
    gate: String,
    total: usize,
    merge: usize,
    max_temp_files: usize,
}

#[cfg(test)]
impl SortRoleProbe {
    fn of(s: &SortSettings) -> Self {
        let gate = match &s.gate {
            SortGate::None => "none".to_string(),
            SortGate::Main(gate) => format!("main budget={}", gate.budget()),
            SortGate::Reader { gate, downstream } => format!(
                "reader n={downstream} early={}",
                fgumi_pipeline_io::sort::MemoryGate::default_early_limit(gate.budget())
            ),
        };
        Self {
            owner: s.owner,
            gate,
            total: s.budget.total,
            merge: s.budget.merge,
            max_temp_files: s.max_temp_files,
        }
    }
}

/// What a sort reads besides its input edge, resolved by its caller
/// (`ChainBuilder::add_sort`, or `ChainBuilder::wire_side_sort` for a side
/// sort) from the sort options, the spec and the builder. The sort's wiring
/// reads these and nothing of the builder's state.
#[allow(clippy::struct_excessive_bools)] // independent switches, not a state machine
struct SortSettings {
    /// Who owns the sort: its refill hint is registered under this label
    /// (`"sort"`, or `"realign-sort"` for the sort after `Realign`).
    owner: &'static str,
    /// The order to sort into.
    order: fgumi_sort::SortOrder,
    /// The cell-barcode tag (template-coordinate order only).
    cell_tag: Option<crate::sam::SamTag>,
    /// `--key-types`, resolved to its default when unset.
    key_types: fgumi_sort::KeyTypesSpec,
    /// The spill codec.
    temp_codec: fgumi_sort::SpillCodec,
    /// The spill compression level.
    temp_compression: u32,
    /// `--max-temp-files`, resolved (`auto` against `RLIMIT_NOFILE`).
    max_temp_files: usize,
    /// Where spill runs are written.
    tmp_dirs: Vec<std::path::PathBuf>,
    /// `--sort-stats`.
    sort_stats: bool,
    /// The in-memory budget.
    budget: SortBudget,
    /// The chain's per-phase thread counts and caps (one per chain, shared by
    /// every sort in it).
    plan: SortPlan,
    /// `--threads`: places `SortBuffer` off the reader worker when there are
    /// at least three.
    threads: usize,
    /// Run the spill writer (and a sort sink's output writer) on the sort's
    /// I/O driver (`sort-io`) instead of the pool. At most one sort per chain
    /// may set it (`note_io_detached` checks in debug builds): every
    /// `io_detached` writer shares the one `sort-io` driver thread and its
    /// compressor the chain's one phase-2 cap. Production sets it only for a
    /// standalone sort's terminal sort.
    io_detached: bool,
    /// Keep the run's counts and spill accounting for the standalone sort's
    /// end-of-run summary.
    summary: bool,
    /// The read-stream policy of the spill reads.
    spill_reads: Arc<fgumi_bam_io::pread::ReadStreamsPolicy>,
    /// Verify BGZF CRCs on the arena front's inflate.
    verify_crc: bool,
    /// Byte bound of each step's output queue.
    byte_limit: u64,
    /// The sort's diagnostic environment overrides.
    diagnostics: SortDiagnostics,
    /// The inputs of a multi-input sort, named (by source index) in the
    /// inflate and boundary scan's errors; `None` for a single input.
    input_labels: Option<Arc<[String]>>,
    /// Declare every output queue of the sort's steps (and of a sort sink's
    /// writer) [`FixedByteBounded`](crate::pipeline::core::queues::QueueSpec::FixedByteBounded):
    /// outside the run's queue budget and never rebalanced, so the sort takes
    /// no share of the main path's queues. Set only for a side sort (a stage
    /// tee's coordinate-sorted output); `false` keeps every queue budgeted.
    fixed_queues: bool,
    /// The sort's role on the chain's memory hand-off gate.
    gate: SortGate,
    /// Logged once at `info` when the sort's merge starts
    /// (`SortMerge::with_start_notice`): a side sort's, saying its output is
    /// being written now. `None` for every other sort.
    merge_notice: Option<String>,
}

/// The raw values of the sort's diagnostic environment overrides, read when
/// the sort is wired ([`Self::from_env`]) and interpreted where they apply,
/// so a test can wire a sort with explicit values instead of the process
/// environment.
#[derive(Clone, Debug, Default)]
struct SortDiagnostics {
    /// `FGUMI_SORT_SERIAL_MERGE` (see `serial_merge_from_env`).
    serial_merge: Option<String>,
    /// `FGUMI_SORT_EXTRACT_ALL_WORKERS` (see `extract_placement_from_env`).
    extract_all_workers: Option<String>,
    /// `FGUMI_SORT_RANGE_CLAIM` (see `ClaimPolicy::from_env_value`).
    range_claim: Option<String>,
}

impl SortDiagnostics {
    /// The overrides as the process environment sets them.
    fn from_env() -> Self {
        Self {
            serial_merge: std::env::var("FGUMI_SORT_SERIAL_MERGE").ok(),
            extract_all_workers: std::env::var("FGUMI_SORT_EXTRACT_ALL_WORKERS").ok(),
            range_claim: std::env::var("FGUMI_SORT_RANGE_CLAIM").ok(),
        }
    }
}

/// A sort's memory budget: `total` bounds phase 1 (net of the source's read
/// buffer), `merge` the final merge's read-ahead.
#[derive(Clone, Copy)]
struct SortBudget {
    total: usize,
    merge: usize,
}

/// The edge a sort reads, and the header its keys are built from.
struct SortInput<'h> {
    /// The producer step and branch the sort's first step reads.
    tail: (StepIdx, BranchIdx),
    /// What that edge carries.
    kind: ChainTailKind,
    /// The build-time header, before the sort-order rewrite.
    header: &'h Header,
    /// The aligner's runtime header, when one is pending.
    runtime_header: Option<crate::pipeline::core::header::HeaderHandle>,
}

/// What `ChainBuilder::wire_sort_core` built: the merge's input and the
/// shared state a finisher's merge is wired with, plus what the caller folds
/// into the builder.
struct SortCore {
    /// The planner's phase-event branch, which the merge reads.
    merge_input: (StepIdx, BranchIdx),
    /// The merge supply's demand and ledger.
    supply: crate::pipeline::steps::sort::SpillSupply,
    /// The spill supply's `--sort-stats` diagnostics.
    supply_diagnostics: Option<crate::pipeline::steps::sort::SupplyDiagnostics>,
    /// The queryname class table and counters, shared by front and merge.
    qn_keys: fgumi_sort::QnSortState,
    /// The ends of the half-mapped templates, collected by the front for the merge.
    half_mapped_ends: Arc<fgumi_sort::HalfMappedEnds>,
    /// Who may claim the range merge's jobs.
    claim_policy: fgumi_pipeline_io::sort::ClaimPolicy,
    /// The refill hint the sort's caller registers under its owner.
    refill: RefillHint,
    /// The arena front wants downstream-first dispatch.
    drain_first: bool,
    /// The standalone sort's stats slot (`summary` only).
    stats_slot: Option<crate::pipeline::chains::finalize::SortStatsSlot>,
    /// The standalone sort's spill accounting (`summary` only).
    spill_stats: Option<Arc<crate::pipeline::steps::sort::SpillRunStats>>,
    /// The gate's main handle when the sort is the chain's upstream sort
    /// ([`SortGate::Main`]): its front already holds it; the finisher's merge
    /// publishes through it.
    gate_main: Option<fgumi_pipeline_io::sort::GateMain>,
    /// Values the builder's unit tests read.
    #[cfg(test)]
    probes: SortProbes,
}

/// The test probes a sort's wiring reports (see the builder's fields of the
/// same names).
#[cfg(test)]
struct SortProbes {
    spill_inflight_slices: u32,
    spill_eligible_clones: usize,
    spill_run_index: bool,
    /// `Some` when the sort has a consolidation tail: that tail's class table
    /// (itself optional), which the caller stores; `None` leaves the builder's
    /// probe as it was.
    #[allow(clippy::option_option)]
    consolidation_class_table: Option<Option<Arc<fgumi_sort::QnClassTable>>>,
    /// The spill writer's run accounting, kept whether or not `summary` is.
    spill_stats: Arc<crate::pipeline::steps::sort::SpillRunStats>,
}

/// A merge's class-table probe: the sort's table and the one its merge holds.
#[cfg(test)]
type MergeClassTables = (Arc<fgumi_sort::QnClassTable>, Option<Arc<fgumi_sort::QnClassTable>>);

/// What `ChainBuilder::wire_sort_stage` built.
struct SortStageWired {
    /// `DecodeFromRecords`' output: decoded record batches.
    tail: (StepIdx, BranchIdx),
    #[cfg(test)]
    merge_class_tables: MergeClassTables,
}

/// What `ChainBuilder::wire_sort_blocks` built.
struct SortBlocksWired {
    /// The merge's output-block edge.
    tail: (StepIdx, BranchIdx),
    /// The output compressor's queue depth, counted by the merge's pushes.
    depth: Arc<fgumi_pipeline_io::output_compress::OutputDepth>,
    #[cfg(test)]
    merge_class_tables: MergeClassTables,
    /// The output-depth gate the merge holds.
    #[cfg(test)]
    merge_depth: Option<Arc<fgumi_pipeline_io::output_compress::OutputDepth>>,
}

/// What feeds an output writer.
enum WriterFeed {
    /// Serialized record bytes: every chain that does not end in a sort.
    Bytes,
    /// A terminal sort's `OutputBlock`s, some already compressed by its merge
    /// with `compression` (`None` for a CRAM output); `depth` is the gate the
    /// merge counts its pushes on.
    SortBlocks {
        compression: Option<fgumi_pipeline_io::sort::OutputCompression>,
        depth: Option<Arc<fgumi_pipeline_io::output_compress::OutputDepth>>,
    },
}

/// The header an output writer starts from.
enum OutputHeader {
    /// Known at build time.
    Eager(Box<Header>),
    /// Resolved when the aligner emits its header, then rewritten by
    /// `transform` (the header changes later stages made at build time).
    Pending {
        handle: crate::pipeline::core::header::HeaderHandle,
        transform: Option<fgumi_pipeline_io::sink::write_bgzf::ResolvedHeaderTransform>,
    },
}

/// When an output writer's file is created.
enum OutputCreation {
    /// By [`ChainBuilder::add_sink`] (`open_wired_outputs`), after the chain
    /// build's post-stage termination check: the chain's main output.
    Now,
    /// With the other side outputs at the end of the build
    /// ([`ChainBuilder::defer_output`]); `description` names the file in the
    /// error when it cannot be created (`creating {description} {path}`).
    Deferred { description: String },
}

/// Where an output writer writes.
struct OutputDest {
    /// The file the writer creates (may be a staged temporary).
    path: std::path::PathBuf,
    /// The name the user gave, when the output is CRAM.
    cram_name: Option<std::path::PathBuf>,
    /// The index to write beside it, as `SinkSpec::index` (or
    /// `SideOutput::index`) returns it.
    index: Option<(crate::pipeline::chains::sink_spec::IndexKind, std::path::PathBuf)>,
    /// The header the output starts from.
    header: OutputHeader,
    /// The output's compression level.
    compression_level: u32,
    /// The flag that set `compression_level`, named by the warning a CRAM
    /// output gives for a non-default level (`--compression-level`, or
    /// `--group::compression-level` for the grouped BAM).
    #[cfg_attr(not(feature = "cram"), allow(dead_code))]
    level_flag: &'static str,
    /// When the file is created.
    creation: OutputCreation,
}

impl OutputDest {
    /// The BGZF settings a sort's merge may compress this output's blocks
    /// with, which its `BgzfCompress<OutputBlock>` is built from: the
    /// output's level, indexing when it has a `.bai`; `None` for a CRAM
    /// output, which packs raw records itself.
    fn merge_compression(&self) -> Option<fgumi_pipeline_io::sort::OutputCompression> {
        self.cram_name.is_none().then(|| fgumi_pipeline_io::sort::OutputCompression {
            level: self.compression_level,
            index_bam: self.index.is_some(),
        })
    }
}

/// An output writer's BAM file, wired but not created yet.
struct UnopenedOutput {
    /// Creates the file and writes its header.
    open: crate::pipeline::steps::sink::write_bgzf::DeferredOpen,
    /// The constructor named in an error opening it (`WriteBgzfFile::new`
    /// or `WriteBgzfFile::new_with_handle`).
    constructor: &'static str,
}

/// What `ChainBuilder::wire_sort_sink` built.
struct SortSinkWired {
    /// The output writer's tail.
    tail: (StepIdx, BranchIdx),
    #[cfg(test)]
    merge_class_tables: MergeClassTables,
    /// The output-depth gates the merge and the output's first step hold.
    #[cfg(test)]
    depths: SinkDepths,
}

/// A sort sink's output-depth gates: the merge's (it counts pushes) and the
/// output compressor's or `CramPack`'s (it counts pops).
#[cfg(test)]
type SinkDepths = (
    Option<Arc<fgumi_pipeline_io::output_compress::OutputDepth>>,
    Option<Arc<fgumi_pipeline_io::output_compress::OutputDepth>>,
);

/// Where an output writer's steps run, and how they declare their queues.
struct WriterPlacement {
    /// The output compressor's phase cap (the standalone sort's phase-2 cap).
    phase_cap: Option<Arc<fgumi_pipeline_core::PhaseCap>>,
    /// Run the writer on the sort's I/O driver (`sort-io`) instead of the pool.
    detached: bool,
    /// The pool-scheduled writer is sticky (it may take its worker's sticky
    /// slot). `false` for a side output's writer, which must not take the
    /// main output writer's slot.
    sticky: bool,
    /// The compressor's (or `CramPack`'s and `CramEncode`'s) output queue is
    /// [`FixedByteBounded`](crate::pipeline::core::queues::QueueSpec::FixedByteBounded),
    /// outside the queue budget: a side output's.
    fixed_queues: bool,
}

impl WriterPlacement {
    /// The main output's writer on the pool: no phase cap, sticky, budgeted.
    fn main_on_pool() -> Self {
        Self { phase_cap: None, detached: false, sticky: true, fixed_queues: false }
    }
}

/// Pool-worker floor `add_zipper` applies: the per-template merge fan-out
/// only pays with at least this many workers (see `add_zipper`).
pub(crate) const ZIPPER_MIN_WORKERS: usize = 4;

/// The pool-worker floor one stage imposes on `--threads`: the zipper's
/// [`ZIPPER_MIN_WORKERS`], the align backend's
/// ([`min_workers_for`](crate::pipeline::steps::align::min_workers_for)),
/// or 1. The single source of truth for the floor: `add_zipper` and
/// `add_align` raise `override_pipeline_threads` through it, and
/// [`chain_worker_floor`] predicts the whole chain's floor from it, so runall's
/// clamp warning and the built pool cannot disagree.
pub(crate) fn stage_worker_floor(
    stage: Stage,
    aligner: Option<&crate::pipeline::chains::options_bag::AlignOptions>,
) -> usize {
    match stage {
        Stage::Zipper => ZIPPER_MIN_WORKERS,
        Stage::Align | Stage::Realign => aligner.map_or(
            crate::pipeline::steps::align::subprocess::SubprocessBackend::MIN_WORKERS,
            |align| crate::pipeline::steps::align::min_workers_for(&align.aligner),
        ),
        _ => 1,
    }
}

/// The pool-worker floor a chain's stages impose on `--threads` (the largest
/// [`stage_worker_floor`]); 1 when no stage raises it. Lets `runall` resolve
/// (and warn about) the sort's phase caps against the pool the chain will
/// really run before the chain exists.
pub(crate) fn chain_worker_floor(
    stages: &[Stage],
    aligner: Option<&crate::pipeline::chains::options_bag::AlignOptions>,
) -> usize {
    stages.iter().map(|&stage| stage_worker_floor(stage, aligner)).max().unwrap_or(1)
}

/// Folds an align backend's wiring result (`AlignWired::min_workers`,
/// `AlignWired::prefers_drain_first`) into the chain-wide
/// thread floor and the accumulated drain-first flag.
///
/// `num_threads.max(wired_min_workers)` raises the floor to whichever is
/// larger, and never lowers a floor a previous stage already raised (mirrors
/// `add_sort`/`add_zipper`'s existing "max, don't overwrite" thread-override
/// discipline). `wired_prefers_drain_first` only ever sets the flag `true`,
/// never clears it — a previous stage's opt-in survives a later stage that
/// itself does not need drain-first, matching `grouping_stage_wants_drain_first`.
///
/// The subprocess backend's floor of 4 forces `n_threads >= 4` for any align
/// chain, which forecloses the `n_threads == 1` precondition of
/// `should_fuse_single_thread` (fgumi-pipeline-core) regardless of the
/// user's `--threads` request. The in-process bwa-mem3 backend's floor of 1
/// does not, which is what keeps `--threads 1` eligible for the fused/inline
/// path (the chain still needs `is_fusible_chain` to hold over its concrete
/// steps to actually fuse; that is exercised with a real backend by the
/// env-gated `--threads 1` cases in `tests/align_inproc_parity.rs`, not here).
///
/// Extracted as a free function, taking primitives rather than `&AlignWired`,
/// so the fold is unit-testable without constructing a real align backend:
/// `AlignBackend::wire()` needs either a spawnable aligner subprocess or, for
/// the in-process backend, a loaded bwa-mem3 index.
fn fold_align_wired_scheduling(
    num_threads: usize,
    wired_min_workers: usize,
    wired_prefers_drain_first: bool,
    override_pipeline_threads: &mut Option<usize>,
    use_drain_first_scheduler: &mut bool,
) {
    let effective = num_threads.max(wired_min_workers);
    *override_pipeline_threads =
        Some(override_pipeline_threads.map_or(effective, |prev| prev.max(effective)));
    if wired_prefers_drain_first {
        *use_drain_first_scheduler = true;
    }
}

/// Resolve the effective drain-first choice from the hidden `--pool-scheduler`
/// override and the automatic per-chain decision.
///
/// `Auto` defers to `auto_wants_drain_first` (the value the `add_*` methods
/// accumulated); the explicit variants force the choice regardless, so the
/// drain-first vs upstream-first tuning can be A/B-benchmarked on any command
/// from a single binary. Pure (no logging) so it can be unit tested; `build`
/// emits the override warning at the call site.
fn resolve_use_drain_first(
    pool_override: crate::commands::common::PoolScheduler,
    auto_wants_drain_first: bool,
) -> bool {
    use crate::commands::common::PoolScheduler;
    match pool_override {
        PoolScheduler::Auto => auto_wants_drain_first,
        PoolScheduler::DrainFirst => true,
        PoolScheduler::ChainOrder => false,
    }
}

/// The pool scheduler `build` installs.
#[derive(Debug, Clone, PartialEq, Eq)]
enum PoolSchedulerChoice {
    /// The runtime's default upstream-first dispatch.
    ChainOrder,
    /// Pure downstream-first dispatch (`DrainFirstScheduler`).
    DrainFirst,
    /// The chain's own direction `base` (`Forward` or `Reverse`), refined by
    /// the refill hints at indices `active` (`RefillDrainScheduler`).
    RefillDrain { base: crate::pipeline::core::runtime::WalkDirection, active: Vec<usize> },
}

/// Select the pool scheduler from the `--pool-scheduler` override, the
/// accumulated automatic drain-first choice, and the chain's refill hints.
///
/// An explicit `--pool-scheduler` (`drain-first` / `chain-order`) ignores the
/// hints, so A/B runs compare the pure policies. Under `Auto` the hints that
/// apply are those that do not require drain-first, plus — when drain-first was
/// chosen — those that do; with none, the choice is plain `DrainFirst` /
/// `ChainOrder` exactly as without hints, and with some it is `RefillDrain`
/// over them with the chain's own direction (`Reverse` where drain-first was
/// chosen, `Forward` otherwise) as the base. A chain with only the in-process
/// aligner's hint is therefore `RefillDrain` over a `Reverse` base when
/// drain-first was chosen and `ChainOrder` otherwise. Pure so it can be unit
/// tested.
fn choose_pool_scheduler(
    pool_override: crate::commands::common::PoolScheduler,
    auto_wants_drain_first: bool,
    hints: &[(RefillHint, &'static str)],
) -> PoolSchedulerChoice {
    use crate::pipeline::core::runtime::WalkDirection;
    let drain_first = resolve_use_drain_first(pool_override, auto_wants_drain_first);
    let plain =
        if drain_first { PoolSchedulerChoice::DrainFirst } else { PoolSchedulerChoice::ChainOrder };
    if pool_override != crate::commands::common::PoolScheduler::Auto {
        return plain;
    }
    let active: Vec<usize> = hints
        .iter()
        .enumerate()
        .filter(|(_, (hint, _))| !hint.requires_drain_first || drain_first)
        .map(|(i, _)| i)
        .collect();
    if active.is_empty() {
        return plain;
    }
    let base = if drain_first { WalkDirection::Reverse } else { WalkDirection::Forward };
    PoolSchedulerChoice::RefillDrain { base, active }
}

/// The warning `build` should log when the hidden `--pool-scheduler` override
/// forces a dispatch direction *opposite* the automatic per-chain choice, or
/// `None` when the override defers to (or already agrees with) that choice.
///
/// Pure (no logging) so the message selection is unit-testable; `build` logs the
/// returned message at the call site, mirroring `resolve_use_drain_first`. The
/// warning exists so a benchmark's log records that a non-default scheduler ran.
fn pool_scheduler_override_warning(
    pool_override: crate::commands::common::PoolScheduler,
    auto_wants_drain_first: bool,
) -> Option<&'static str> {
    use crate::commands::common::PoolScheduler;
    match pool_override {
        PoolScheduler::DrainFirst if !auto_wants_drain_first => Some(
            "--pool-scheduler drain-first: forcing downstream-first dispatch \
             (diagnostic override of the automatic per-chain choice)",
        ),
        PoolScheduler::ChainOrder if auto_wants_drain_first => Some(
            "--pool-scheduler chain-order: forcing upstream-first dispatch \
             (diagnostic override of the automatic per-chain choice)",
        ),
        _ => None,
    }
}

/// Uniform "reference dictionary not found" error, shared by the zipper source
/// open (`open_source`) and `add_align`, so both dict-resolution sites report
/// the same actionable message (which paths were tried + the `samtools dict`
/// remedy) rather than two divergent wordings for the same condition.
fn dict_not_found_error(reference: &std::path::Path) -> anyhow::Error {
    anyhow!(
        "Reference dictionary file not found. Tried:\n  \
            - {}\n  \
            - {}.dict\n\
            Please run: samtools dict {} -o {}",
        reference.with_extension("dict").display(),
        reference.display(),
        reference.display(),
        reference.with_extension("dict").display()
    )
}

/// Where the split front's key extraction runs, from the diagnostic
/// `FGUMI_SORT_EXTRACT_ALL_WORKERS` value: `"1"` lets it run on the reader
/// worker too (logged); anything else keeps it off the reader worker.
fn extract_placement_from_env(value: Option<&str>) -> fgumi_pipeline_core::PoolPlacement {
    if value == Some("1") {
        log::info!("FGUMI_SORT_EXTRACT_ALL_WORKERS=1: key extraction may run on the reader worker");
        fgumi_pipeline_core::PoolPlacement::AllWorkers
    } else {
        fgumi_pipeline_core::PoolPlacement::ExcludeReader
    }
}

/// Whether the sort's final merge is forced serial, from the diagnostic
/// `FGUMI_SORT_SERIAL_MERGE` value: `"1"` forces it; unset lets the planner
/// choose; any other value (`true`, `0`, empty) also lets the planner choose,
/// with a warning that it was ignored.
fn serial_merge_from_env(value: Option<&str>) -> bool {
    match value {
        None => false,
        Some("1") => true,
        Some(other) => {
            log::warn!(
                "FGUMI_SORT_SERIAL_MERGE={other:?} is ignored: set it to 1 to force the serial \
                 merge"
            );
            false
        }
    }
}

/// The configuration of a split arena front (see [`append_split`]).
struct SplitFront {
    /// The resolved phase-1 width (`PhaseThreads::phase1`): sizes the run sort.
    sort_threads: usize,
    /// Byte bound of each step's output queue.
    byte_limit: u64,
    /// `--sort-stats`: the overlap census at `info`.
    sort_stats: bool,
    /// The phase-1 cap — present only for an explicit `--sort-threads`. Key
    /// extraction is admitted by it; the run sort reserves all of it.
    cap: Option<Arc<fgumi_pipeline_core::PhaseCap>>,
    /// Where key extraction runs.
    placement: fgumi_pipeline_core::PoolPlacement,
    /// The sort's run ledger, shared with `ReadBlocks`: the boundary step
    /// publishes the ref width, the run sort each run's totals.
    ledger: Arc<fgumi_pipeline_io::sort::RunLedger>,
    /// The in-memory budget a run's records and refs share.
    memory_limit: usize,
    /// The inputs of a multi-input sort, by source index, named in the boundary
    /// scan's errors; `None` for a single input.
    input_labels: Option<Arc<[String]>>,
}

/// Append the split arena front for the order `X` after `InflateToArena`:
/// `FindRecordBoundaries<X>` → `ExtractKeys<X>` → `SortRun<X>`. Returns the run
/// sort's output tail.
fn append_split<X: fgumi_pipeline_io::sort::ArenaKeyExtractor>(
    pipeline: &PipelineBuilder,
    tail: (StepIdx, BranchIdx),
    seed: X::Seed,
    front: SplitFront,
) -> (StepIdx, BranchIdx) {
    use fgumi_pipeline_io::sort::{ExtractKeys, FindRecordBoundaries, SortRun};
    let SplitFront {
        sort_threads,
        byte_limit,
        sort_stats,
        cap,
        placement,
        ledger,
        memory_limit,
        input_labels,
    } = front;
    let boundaries = FindRecordBoundaries::<X>::new(seed, byte_limit)
        .with_run_ledger(Arc::clone(&ledger))
        .with_input_labels(input_labels);
    let t = pipeline.append_step(boundaries, tail);
    let t = pipeline.append_step(
        ExtractKeys::<X>::new(byte_limit).with_phase_cap(cap.clone()).with_placement(placement),
        t,
    );
    pipeline.append_step(
        SortRun::<X>::new(sort_threads, byte_limit)
            .with_phase_cap(cap)
            .with_sort_stats(sort_stats)
            .with_run_ledger(ledger, memory_limit),
        t,
    )
}

/// How the half-mapped join splits the resolved `--max-memory` total between the join and the
/// queues between the pipeline's steps, so the two together stay within the total.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct HalfMappedBudgets {
    /// The bytes the join keeps in memory before it spills to disk: a quarter.
    join: u64,
    /// What is left for the queues between the pipeline's steps.
    queues: u64,
}

/// Splits `total` (the resolved `--max-memory`) for the half-mapped join.
fn half_mapped_budgets(total: u64) -> HalfMappedBudgets {
    let join = total / 4;
    HalfMappedBudgets { join, queues: total - join }
}

/// The sort's in-memory budget once the source's read buffer
/// ([`ChainSpec::read_buffer`], as applied by [`ChainBuilder::source_read_buffer`])
/// is taken out of `max_memory`.
///
/// The buffer is sized before the sort's budget is resolved, and it fills to
/// its full size whatever the sort is left with, so a buffer that takes the
/// whole budget is rejected: deducting it with a saturating subtraction would
/// leave the sort no budget while resident memory still exceeded
/// `--max-memory`. `sort --read-buffer` caps the buffer well below the budget;
/// this guards other callers that set the field directly.
fn sort_budget_net_of_read_buffer(max_memory: usize, read_buffer: usize) -> Result<usize> {
    if read_buffer >= max_memory {
        bail!(
            "the read buffer ({read_buffer} bytes) must be smaller than the sort's memory \
             budget ({max_memory} bytes), out of which it is taken"
        );
    }
    Ok(max_memory - read_buffer)
}

/// The one `--threads`-sized assigner pool of a group or dedup stage: built lazily, on the
/// first position that routes discovery to it, and shared by every batch's assigner.
fn stage_assigner_pool(num_threads: usize) -> fgumi_umi::AssignerPool {
    let pool = fgumi_umi::AssignerPool::new(num_threads);
    #[cfg(test)]
    assigner_pool_probe::record(&pool);
    pool
}

/// Test-only record of the pool [`stage_assigner_pool`] last made on this thread, so a test
/// can run a whole group or dedup chain and then check that its steps used that pool.
#[cfg(test)]
pub(crate) mod assigner_pool_probe {
    use std::cell::RefCell;

    thread_local! {
        static LAST: RefCell<Option<fgumi_umi::AssignerPool>> = const { RefCell::new(None) };
    }

    pub(super) fn record(pool: &fgumi_umi::AssignerPool) {
        LAST.with(|last| *last.borrow_mut() = Some(pool.clone()));
    }

    /// The pool the last chain built on this thread made, clearing the record.
    pub(crate) fn take() -> Option<fgumi_umi::AssignerPool> {
        LAST.with(|last| last.borrow_mut().take())
    }
}

#[cfg(test)]
mod sort_graph_snapshots;

/// The settings the sort and output-writer steps are built with, recorded
/// where each step is constructed while a test captures them
/// ([`step_settings::capture`]). The sort graph snapshots render them, so a
/// refactor that changes a level, an index flag, a codec or a budget shows
/// up there although the step graph is unchanged.
#[cfg(test)]
mod step_settings {
    use std::cell::RefCell;

    thread_local! {
        static LINES: RefCell<Option<Vec<String>>> = const { RefCell::new(None) };
        static SOFT_NOFILE: std::cell::Cell<Option<u64>> = const { std::cell::Cell::new(None) };
    }

    /// The soft open-file limit `with_soft_nofile` injects on this thread,
    /// if any (`chain_soft_nofile` reads it before the process's).
    pub(super) fn soft_nofile_override() -> Option<u64> {
        SOFT_NOFILE.with(std::cell::Cell::get)
    }

    /// Runs `f` with `soft` as the chain's soft open-file limit on this
    /// thread, so a test does not touch the process limit.
    /// The override is cleared when `f` returns or panics.
    pub(super) fn with_soft_nofile<R>(soft: u64, f: impl FnOnce() -> R) -> R {
        /// Clears the override on drop, so a panic in `f` cannot leak it.
        struct Reset;
        impl Drop for Reset {
            fn drop(&mut self) {
                SOFT_NOFILE.with(|cell| cell.set(None));
            }
        }
        SOFT_NOFILE.with(|cell| cell.set(Some(soft)));
        let _reset = Reset;
        f()
    }

    /// Records `step`'s settings, `line()`, when a capture is open on this
    /// thread.
    pub(super) fn record(step: &str, line: impl FnOnce() -> String) {
        LINES.with(|lines| {
            if let Some(lines) = lines.borrow_mut().as_mut() {
                lines.push(format!("{step}: {}", line()));
            }
        });
    }

    /// `--max-temp-files` as resolved, `nofile` when it is the host's
    /// `RLIMIT_NOFILE`-derived limit (`auto`), which differs between hosts.
    pub(super) fn max_temp_files(resolved: usize) -> String {
        if resolved == fgumi_sort::temp_file_limit_from_nofile(fgumi_sort::soft_nofile()) {
            "nofile".to_string()
        } else {
            resolved.to_string()
        }
    }

    /// Runs `f` with a capture open; returns its result and the settings
    /// recorded, in construction order.
    pub(super) fn capture<R>(f: impl FnOnce() -> R) -> (R, Vec<String>) {
        LINES.with(|lines| *lines.borrow_mut() = Some(Vec::new()));
        let result = f();
        let recorded = LINES.with(|lines| lines.borrow_mut().take()).unwrap_or_default();
        (result, recorded)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::commands::common::PoolScheduler;
    use crate::commands::sort::SortOrderArg;
    use crate::pipeline::chains::{SideBoundary, SideOrder};
    use crate::pipeline::core::runtime::WalkDirection;
    use crate::pipeline::steps::align::subprocess::SubprocessBackend;

    /// A group or dedup stage's assigner pool is sized by `--threads`, unbuilt until a
    /// position routes discovery to it, and recorded for the chain-level wiring test
    /// (`commands::group`'s `chain_steps_use_the_runs_assigner_pool`).
    #[rstest::rstest]
    #[case::single(1)]
    #[case::four(4)]
    #[case::eight(8)]
    fn stage_assigner_pool_is_sized_by_threads(#[case] threads: usize) {
        assigner_pool_probe::take();
        let pool = stage_assigner_pool(threads);
        assert_eq!(pool.threads(), threads);
        assert!(!pool.is_built(), "the pool is built lazily, on first use");
        let recorded = assigner_pool_probe::take().expect("the pool is recorded");
        assert_eq!(recorded.threads(), threads);
    }

    /// A `ChainSpec` with the given stages and every other field at its
    /// simplest valid default. Mirrors `validate::tests::empty_spec` — kept as
    /// a separate copy (not shared) since each module's tests exercise a
    /// different pure function over `ChainSpec` and neither depends on the
    /// other's test scaffolding.
    fn empty_spec(stages: Vec<Stage>) -> ChainSpec {
        use crate::commands::common::{
            CompressionOptions, QueueMemoryOptions, SchedulerOptions, ThreadingOptions,
        };
        use crate::pipeline::chains::{SinkSpec, StageOptionsBag};
        use std::path::PathBuf;
        ChainSpec {
            stages,
            source: SourceSpec::Bam(PathBuf::from("in.bam")),
            sink: SinkSpec::Bam(PathBuf::from("out.bam")),
            stage_opts: StageOptionsBag::default(),
            threading: ThreadingOptions { threads: None },
            compression: CompressionOptions::default(),
            scheduler: SchedulerOptions::default(),
            queue_memory: QueueMemoryOptions::default(),
            async_reader: false,
            read_buffer: 0,
            read_streams: fgumi_bam_io::ReadStreams::Fixed(1),
            verify_crc: true,
            command_line: String::new(),
            side_outputs: Vec::new(),
        }
    }

    /// Construct a `ChainBuilder` directly (bypassing `ChainBuilder::new`'s
    /// source-open I/O) so `source_group_key_config`'s pure stage-routing
    /// logic can be unit-tested without a real BAM file on disk. Every field
    /// gets the same placeholder `new()` would produce before `add_source`
    /// runs; `source_group_key_config` only reads `spec.stages.first()`
    /// (never `header`, for the `name_hash_only` arms), so the placeholder
    /// header is inert for the cases this helper is used to test.
    fn chain_builder_for_stages(spec: &ChainSpec) -> ChainBuilder<'_> {
        ChainBuilder {
            spec,
            tuning: BamPipelineTuning::auto_tuned(1),
            header: Header::default(),
            raw_source_header: Header::default(),
            current_tail: None,
            pipeline: PipelineBuilder::new(),
            finalize: Vec::new(),
            finalize_on_success: Vec::new(),
            progress_records: Arc::new(AtomicU64::new(0)),
            pending_source: None,
            paired_tail: None,
            override_pipeline_threads: None,
            native_input: None,
            read_buffer: 0,
            read_streams_policy: None,
            input_slice_hist: None,
            input_eligible_clones: None,
            spill_read_streams: None,
            spill_inflight_slices: None,
            spill_eligible_clones: None,
            spill_run_index: None,
            use_drain_first_scheduler: false,
            refill_hints: Vec::new(),
            #[cfg(test)]
            merge_class_tables: Vec::new(),
            #[cfg(test)]
            consolidation_class_table: None,
            sort_stats_slot: None,
            #[cfg(test)]
            sort_caps: [None, None],
            #[cfg(test)]
            sort_sink_depths: Vec::new(),
            #[cfg(test)]
            output_writer_depth: None,
            #[cfg(debug_assertions)]
            sort_io_owner: None,
            side_sort: SideSortState::default(),
            pending_header_handle: None,
            zipper_pg_renames: Arc::default(),
            deferred_outputs: Vec::new(),
            unopened_outputs: Vec::new(),
            #[cfg(test)]
            sort_diagnostics_override: None,
            pending_header_transform: None,
            realign_added: false,
            references: crate::reference::ReferenceCache::default(),
            #[cfg(feature = "aligner-bwa-mem3")]
            align_index: Arc::new(crate::pipeline::steps::align::SharedIndex::new()),
            chain_tail_kind: ChainTailKind::DecodedRecordBatch { closed_under_queryname: false },
            sort_plan: None,
            sort_memory: None,
            input_lane_memory: 0,
            half_mapped_queue_budget: None,
            sort_spill_stats: None,
            created_outputs: CreatedOutputs::default(),
            fastq_encoding: None,
            consensus_metrics_captures: None,
            correct_umi_set: None,
        }
    }

    /// When termination is requested for opening the wired output writers'
    /// files: before the first open, from the first open's creation (between
    /// the two opens), or never.
    #[derive(Clone, Copy, Debug)]
    enum CancelAt {
        BeforeOpening,
        AfterFirstCreated,
        Never,
    }

    /// Opening the wired output writers' files stops at a termination request,
    /// including one accepted during an earlier open, leaving every existing
    /// file of a later output untouched; with none pending, every file is
    /// created.
    #[rstest::rstest]
    #[case::before_opening(CancelAt::BeforeOpening, [false, false])]
    #[case::between_opens(CancelAt::AfterFirstCreated, [true, false])]
    #[case::not_cancelled(CancelAt::Never, [true, true])]
    fn open_wired_outputs_stops_at_a_termination_request(
        #[case] cancel_at: CancelAt,
        #[case] truncated: [bool; 2],
    ) {
        use crate::pipeline::steps::sink::write_bgzf::WriteBgzfFile;
        const OLD: &[u8] = b"an earlier run's output";
        let dir = tempfile::tempdir().unwrap();
        let paths = [dir.path().join("first.bam"), dir.path().join("second.bam")];
        let spec = empty_spec(vec![]);
        let mut builder = chain_builder_for_stages(&spec);
        let mut sinks = Vec::new();
        for path in &paths {
            std::fs::write(path, OLD).unwrap();
            let (sink, open) = WriteBgzfFile::deferred(path.clone(), Header::default(), 1);
            sinks.push(sink);
            builder.unopened_outputs.push(UnopenedOutput { open, constructor: "test" });
        }
        match cancel_at {
            CancelAt::BeforeOpening => crate::termination::set_test_request_on_this_thread(true),
            CancelAt::AfterFirstCreated => {
                builder.created_outputs.on_record =
                    Some(|_| crate::termination::set_test_request_on_this_thread(true));
            }
            CancelAt::Never => {}
        }
        let result = builder.open_wired_outputs();
        crate::termination::set_test_request_on_this_thread(false);
        let cancelled = !matches!(cancel_at, CancelAt::Never);
        assert_eq!(result.is_err(), cancelled, "{result:?}");
        builder.created_outputs.keep();
        for (path, truncated) in paths.iter().zip(truncated) {
            assert_eq!(std::fs::read(path).unwrap() != OLD, truncated, "{}", path.display());
        }
    }

    /// The rejects files' creation error keeps today's text for every stage
    /// that writes one: `creating {label} rejects BAM {path}: ...`.
    #[rstest::rstest]
    #[case::simplex("simplex", "creating simplex rejects BAM ")]
    #[case::duplex("duplex", "creating duplex rejects BAM ")]
    #[case::codec("codec", "creating codec rejects BAM ")]
    #[case::correct("correct", "creating correct rejects BAM ")]
    #[case::filter("filter", "creating filter rejects BAM ")]
    fn rejects_writer_error_text_is_unchanged(#[case] label: &str, #[case] expected_prefix: &str) {
        use crate::pipeline::steps::sink::write_bgzf::WriteBgzfFile;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("missing").join("rejects.bam");
        let (_sink, open) = WriteBgzfFile::deferred(path.clone(), Header::default(), 1);
        let mut deferred = vec![(rejects_description(label), open)];
        let mut created = CreatedOutputs::default();
        let err = ChainBuilder::open_deferred_outputs(&mut deferred, &mut created)
            .expect_err("the directory does not exist");
        let message = err.to_string();
        let expected = format!("{expected_prefix}{}: ", path.display());
        assert!(message.starts_with(&expected), "{message}");
    }

    /// What the build leaves at an indexed deferred output's BAM path.
    #[derive(Clone, Copy, Debug)]
    enum SideBam {
        /// The earlier run's file, untouched.
        Sentinel,
        /// Removed by the failed build's cleanup.
        Absent,
        /// The header only (the sink never ran).
        HeaderOnly,
        /// Still the FIFO the test made.
        Fifo,
    }

    /// What the build leaves at that output's sidecar path.
    #[derive(Clone, Copy, Debug)]
    enum SideBai {
        Sentinel,
        Absent,
    }

    /// What happens to the build after it queues the indexed output.
    #[derive(Clone, Copy, Debug)]
    enum IndexedOutputCase {
        TerminationPending,
        OpenedThenBuildFails,
        OpenedAndKept,
        RefusedTarget,
        SecondOutputFails,
    }

    /// How the build's open of its deferred outputs ends.
    #[derive(Clone, Copy, Debug)]
    enum OpenResult {
        Ok,
        Cancelled,
        /// The whole error text, with `{path}` the indexed output's path.
        Refused(&'static str),
        /// An error whose text starts with the second output's description and path.
        SecondFails,
    }

    /// Resets the thread's test termination request on drop, so a failing
    /// assertion cannot leak it into another test on this thread.
    struct ResetTestRequest;
    impl Drop for ResetTestRequest {
        fn drop(&mut self) {
            crate::termination::set_test_request_on_this_thread(false);
        }
    }

    /// An indexed deferred output (`deferred_from` + `with_bai_index_from_header`)
    /// follows the build's creation rules: nothing is created or removed while a
    /// termination request is pending; a failed build removes the BAM it created
    /// and leaves no sidecar; a kept build keeps the BAM, with the old sidecar
    /// gone; a refused target is left as it was and reported with its
    /// description.
    #[rstest::rstest]
    #[case::termination_pending(
        IndexedOutputCase::TerminationPending,
        OpenResult::Cancelled,
        SideBam::Sentinel,
        SideBai::Sentinel
    )]
    #[case::opened_then_build_fails(
        IndexedOutputCase::OpenedThenBuildFails,
        OpenResult::Ok,
        SideBam::Absent,
        SideBai::Absent
    )]
    #[case::opened_and_kept(
        IndexedOutputCase::OpenedAndKept,
        OpenResult::Ok,
        SideBam::HeaderOnly,
        SideBai::Absent
    )]
    #[case::refused_target(
        IndexedOutputCase::RefusedTarget,
        OpenResult::Refused(
            "creating grouped BAM (--group::output) {path}: an inline BAI index needs a regular \
             file, but {path} is not one"
        ),
        SideBam::Fifo,
        SideBai::Sentinel
    )]
    #[case::second_output_fails(
        IndexedOutputCase::SecondOutputFails,
        OpenResult::SecondFails,
        SideBam::Absent,
        SideBai::Absent
    )]
    fn indexed_deferred_output_follows_the_builds_creation_rules(
        #[case] case: IndexedOutputCase,
        #[case] result: OpenResult,
        #[case] side_bam: SideBam,
        #[case] side_bai: SideBai,
    ) {
        use fgumi_pipeline_io::sink::write_bgzf::{SinkHeader, WriteBgzfFile};
        const BAM_SENTINEL: &[u8] = b"an earlier run's BAM";
        const BAI_SENTINEL: &[u8] = b"an earlier run's index";
        const DESCRIPTION: &str = "grouped BAM (--group::output)";
        const SECOND: &str = "consensus BAM (--consensus::output)";

        let dir = tempfile::tempdir().unwrap();
        let bam = dir.path().join("side.bam");
        let bai = dir.path().join("side.bam.bai");
        std::fs::write(&bai, BAI_SENTINEL).unwrap();
        if !matches!(case, IndexedOutputCase::RefusedTarget) {
            std::fs::write(&bam, BAM_SENTINEL).unwrap();
        }
        let header = SinkHeader::Eager(Box::default());
        let (sink, open) = WriteBgzfFile::deferred_from(bam.clone(), header, 1);
        let sink = sink.with_bai_index_from_header(bai.clone()).expect("the request is accepted");
        if matches!(case, IndexedOutputCase::RefusedTarget) {
            // A FIFO is refused at the request; one that appears after it is
            // refused by the build's open, which re-checks the target.
            let status = std::process::Command::new("mkfifo").arg(&bam).status().unwrap();
            assert!(status.success(), "mkfifo");
        }
        let mut deferred = vec![(DESCRIPTION.to_string(), open)];
        let second = dir.path().join("missing").join("consensus.bam");
        let second_sink = matches!(case, IndexedOutputCase::SecondOutputFails).then(|| {
            let (sink, open) = WriteBgzfFile::deferred(second.clone(), Header::default(), 1);
            deferred.push((SECOND.to_string(), open));
            sink
        });

        // The opens run on a worker thread that owns both sinks, under a
        // deadline: were the FIFO re-check to regress, the open would block
        // waiting for a reader (holding the sink's state lock, which its
        // `Drop` takes), and the test must fail rather than hang.
        let (tx, rx) = std::sync::mpsc::channel();
        let pending = matches!(case, IndexedOutputCase::TerminationPending);
        std::thread::spawn(move || {
            let mut created = CreatedOutputs::default();
            let outcome = {
                let _reset = ResetTestRequest;
                if pending {
                    crate::termination::set_test_request_on_this_thread(true);
                }
                ChainBuilder::open_deferred_outputs(&mut deferred, &mut created)
            };
            let _ = tx.send((outcome, created, sink, second_sink));
        });
        let (outcome, mut created, sink, _second_sink) =
            match rx.recv_timeout(std::time::Duration::from_secs(10)) {
                Ok(opened) => opened,
                Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => {
                    panic!("{case:?}: the opens' worker panicked")
                }
                Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
                    // Release the blocked open with a reader, on its own
                    // thread (it could block too, were the worker stuck
                    // elsewhere).
                    let fifo = bam.clone();
                    std::thread::spawn(move || drop(std::fs::File::open(fifo)));
                    panic!("{case:?}: the open blocked on {} instead of refusing it", bam.display())
                }
            };
        match (result, &outcome) {
            (OpenResult::Ok, Ok(())) => {}
            (OpenResult::Cancelled, Err(e)) => {
                assert!(crate::termination::is_cancellation(e), "{case:?}: {e:?}");
            }
            (OpenResult::Refused(template), Err(e)) => {
                let expected = template.replace("{path}", &bam.display().to_string());
                assert_eq!(e.to_string(), expected, "{case:?}");
            }
            (OpenResult::SecondFails, Err(e)) => {
                let prefix = format!("creating {SECOND} {}: ", second.display());
                assert!(e.to_string().starts_with(&prefix), "{case:?}: {e}");
            }
            (expected, got) => panic!("{case:?}: expected {expected:?}, got {got:?}"),
        }
        if matches!(case, IndexedOutputCase::OpenedAndKept) {
            created.keep();
        }
        drop(created);
        drop(sink);

        match side_bam {
            SideBam::Sentinel => assert_eq!(std::fs::read(&bam).unwrap(), BAM_SENTINEL),
            SideBam::Absent => assert!(!bam.exists(), "{case:?}: the BAM was removed"),
            SideBam::HeaderOnly => {
                let bytes = std::fs::read(&bam).unwrap();
                let eof = fgumi_bgzf::BGZF_EOF;
                assert!(!bytes.ends_with(&eof), "{case:?}: no EOF on an unrun sink");
                let mut reader = noodles::bam::io::Reader::new(std::fs::File::open(&bam).unwrap());
                assert_eq!(reader.read_header().unwrap(), Header::default(), "{case:?}");
            }
            SideBam::Fifo => {
                use std::os::unix::fs::FileTypeExt as _;
                let kind = std::fs::symlink_metadata(&bam).unwrap().file_type();
                assert!(kind.is_fifo(), "{case:?}: still a FIFO");
            }
        }
        match side_bai {
            SideBai::Sentinel => assert_eq!(std::fs::read(&bai).unwrap(), BAI_SENTINEL),
            SideBai::Absent => assert!(!bai.exists(), "{case:?}: no sidecar"),
        }
    }

    /// A rejects branch keeps today's queues and writer: its `BgzfCompress`
    /// output is budgeted (`ByteBounded`) and its `WriteBgzfFile` is sticky.
    #[test]
    fn rejects_writer_declares_budgeted_queues_and_a_sticky_sink() {
        use crate::commands::simplex::SimplexOptions;
        use crate::pipeline::core::queues::QueueSpec;
        let tmp = tempfile::tempdir().unwrap();
        let mut spec = empty_spec(vec![Stage::Simplex]);
        spec.command_line = "fgumi simplex".to_string();
        spec.source = SourceSpec::Bam(template_coordinate_input(tmp.path()));
        spec.sink = crate::pipeline::chains::SinkSpec::Bam(tmp.path().join("out.bam"));
        let mut simplex = SimplexOptions::default();
        simplex.rejects_opts.rejects = Some(tmp.path().join("rejects.bam"));
        spec.stage_opts.simplex = Some(simplex);
        let built = crate::pipeline::chains::build_for(spec).expect("chain builds");
        let profiles = built.pipeline.step_profiles();
        let compress: Vec<_> = profiles.iter().filter(|p| p.name == "BgzfCompress").collect();
        let writers: Vec<_> = profiles.iter().filter(|p| p.name == "WriteBgzfFile").collect();
        assert_eq!(compress.len(), 2, "main and rejects compressors: {profiles:?}");
        assert_eq!(writers.len(), 2, "main and rejects writers: {profiles:?}");
        for p in compress {
            assert!(matches!(p.output_queues.as_slice(), [QueueSpec::ByteBounded { .. }]), "{p:?}");
        }
        for p in writers {
            assert!(p.sticky, "{p:?}");
        }
    }

    /// A `group → simplex` chain over a header-only template-coordinate BAM
    /// in `dir`, with `side` as its `--group::output` and `rejects` as the
    /// simplex rejects file.
    fn group_simplex_spec(
        dir: &std::path::Path,
        side: Option<std::path::PathBuf>,
        rejects: Option<std::path::PathBuf>,
    ) -> ChainSpec {
        use crate::pipeline::chains::SideBoundary;
        let sides = side.into_iter().map(|path| (SideBoundary::Group, path)).collect();
        stage_chain_spec(dir, vec![Stage::Group, Stage::Simplex], sides, rejects)
    }

    /// A chain of `stages` over a header-only template-coordinate BAM in
    /// `dir`, writing `out.bam`, with one side output per `sides` entry (its
    /// boundary's `runall` flag) and `rejects` as the consensus stage's rejects
    /// file. Every stage the chain may hold gets default options (group with
    /// the paired strategy when a duplex stage follows).
    fn stage_chain_spec(
        dir: &std::path::Path,
        stages: Vec<Stage>,
        sides: Vec<(crate::pipeline::chains::SideBoundary, std::path::PathBuf)>,
        rejects: Option<std::path::PathBuf>,
    ) -> ChainSpec {
        use crate::commands::codec::CodecOptions;
        use crate::commands::duplex::DuplexOptions;
        use crate::commands::simplex::SimplexOptions;
        use crate::pipeline::chains::{SideBoundary, SideOutput};
        let duplex = stages.contains(&Stage::Duplex);
        let mut spec = empty_spec(stages);
        spec.command_line = "fgumi runall <stage tee test>".to_string();
        spec.source = SourceSpec::Bam(template_coordinate_input(dir));
        spec.sink = crate::pipeline::chains::SinkSpec::Bam(dir.join("out.bam"));
        let mut group = crate::commands::group::GroupOptions::default();
        if duplex {
            group.strategy = crate::assigner::Strategy::Paired;
        }
        spec.stage_opts.group = Some(group);
        let mut simplex = SimplexOptions::default();
        simplex.rejects_opts.rejects.clone_from(&rejects);
        spec.stage_opts.simplex = Some(simplex);
        let mut duplex = DuplexOptions::default();
        duplex.rejects_opts.rejects.clone_from(&rejects);
        spec.stage_opts.duplex = Some(duplex);
        let mut codec = CodecOptions::default();
        codec.rejects_opts.rejects = rejects;
        spec.stage_opts.codec = Some(codec);
        spec.stage_opts.filter = Some(crate::commands::filter::FilterOptions::default());
        spec.side_outputs = sides
            .into_iter()
            .map(|(boundary, path)| SideOutput {
                boundary,
                path,
                compression_level: 1,
                flag: match boundary {
                    SideBoundary::Group => "--group::output",
                    SideBoundary::Consensus => "--consensus::output",
                },
                level_flag: "--compression-level",
                order: crate::pipeline::chains::SideOrder::AsProduced,
                write_index: false,
            })
            .collect();
        spec
    }

    /// The step names of a built chain, in chain order.
    fn step_names(built: &BuiltPipeline) -> Vec<&'static str> {
        built.pipeline.step_profiles().iter().map(|p| p.name).collect()
    }

    /// With no side output the `group → simplex` chain is exactly what it was
    /// before stage tees existed: no `TeeGroups`, and the same steps.
    #[test]
    fn group_tee_is_absent_without_a_side_output() {
        let tmp = tempfile::tempdir().unwrap();
        let built = crate::pipeline::chains::build_for(group_simplex_spec(tmp.path(), None, None))
            .expect("chain builds");
        assert_eq!(step_names(&built), GROUP_SIMPLEX_STEPS);
    }

    /// With no side output the `group → simplex → filter` chain is exactly
    /// what it was before the consensus tee existed: no `TeeConsensus`, and
    /// the same steps.
    #[test]
    fn consensus_tee_is_absent_without_a_side_output() {
        let tmp = tempfile::tempdir().unwrap();
        let spec = stage_chain_spec(
            tmp.path(),
            vec![Stage::Group, Stage::Simplex, Stage::Filter],
            Vec::new(),
            None,
        );
        let built = crate::pipeline::chains::build_for(spec).expect("chain builds");
        assert_eq!(step_names(&built), GROUP_SIMPLEX_FILTER_STEPS);
    }

    /// Wiring the tee clones the pending aligner header handle and transform;
    /// both stay on the builder for the main sink (`add_sink`).
    #[test]
    fn group_tee_keeps_the_pending_header_for_the_main_sink() {
        let tmp = tempfile::tempdir().unwrap();
        let spec = group_simplex_spec(tmp.path(), Some(tmp.path().join("grouped.bam")), None);
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        chain.pending_header_handle = Some(crate::pipeline::core::header::HeaderHandle::new());
        chain.pending_header_transform = Some(Arc::new(Ok::<Header, std::io::Error>));
        chain.add_stage(Stage::Group, StagePosition::Intermediate).unwrap();
        assert!(chain.pending_header_handle.is_some(), "the handle is cloned, not taken");
        assert!(chain.pending_header_transform.is_some(), "the transform is cloned, not taken");
        assert_eq!(chain.deferred_outputs.len(), 1, "the side output is queued for creation");
    }

    /// The side output is created only once the whole chain has built: not by
    /// the stage that tees it (`add_group`, or the consensus caller), and not
    /// at all if its creation fails, in which case the build fails naming it
    /// and leaves neither `--output` nor the rejects file behind.
    #[rstest::rstest]
    #[case::created(SideBoundary::Group, false, "grouped BAM (--group::output)")]
    #[case::missing_directory(SideBoundary::Group, true, "grouped BAM (--group::output)")]
    #[case::consensus_created(
        SideBoundary::Consensus,
        false,
        "unfiltered consensus BAM (--consensus::output)"
    )]
    #[case::consensus_missing_directory(
        SideBoundary::Consensus,
        true,
        "unfiltered consensus BAM (--consensus::output)"
    )]
    fn side_output_is_created_only_at_the_end_of_build(
        #[case] boundary: SideBoundary,
        #[case] missing_directory: bool,
        #[case] description: &str,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let side = if missing_directory {
            tmp.path().join("missing").join("side.bam")
        } else {
            tmp.path().join("side.bam")
        };
        let rejects = tmp.path().join("rejects.bam");
        let stages = match boundary {
            SideBoundary::Group => vec![Stage::Group, Stage::Simplex],
            SideBoundary::Consensus => vec![Stage::Group, Stage::Simplex, Stage::Filter],
        };
        let spec = stage_chain_spec(
            tmp.path(),
            stages.clone(),
            vec![(boundary, side.clone())],
            Some(rejects.clone()),
        );
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        let (last, intermediate) = stages.split_last().unwrap();
        for stage in intermediate {
            chain.add_stage(*stage, StagePosition::Intermediate).unwrap();
            assert!(!side.exists(), "{stage:?} must not create the side output");
        }
        chain.add_stage(*last, StagePosition::Terminal).unwrap();
        chain.add_sink().unwrap();
        let result = chain.build();
        if missing_directory {
            let message = format!("{:#}", result.err().expect("the side output cannot be created"));
            let expected = format!("creating {description} {}", side.display());
            assert!(message.starts_with(&expected), "{message}");
            assert!(!tmp.path().join("out.bam").exists(), "--output is removed");
            assert!(!rejects.exists(), "the rejects file is removed or never created");
        } else {
            drop(result.expect("chain builds"));
            assert!(side.exists(), "build creates the side output");
        }
    }

    /// The side branch's queues are outside the queue budget and its writer is
    /// not sticky; each tee's main branch is budgeted, so the chain has exactly
    /// one more budgeted queue per tee than without the side outputs; and
    /// every other step declares the same queues and stickiness as in the
    /// chain without them.
    #[rstest::rstest]
    #[case::group(&[SideBoundary::Group], &["TeeGroups"])]
    #[case::consensus(&[SideBoundary::Consensus], &["TeeConsensus"])]
    #[case::both(&[SideBoundary::Group, SideBoundary::Consensus], &["TeeGroups", "TeeConsensus"])]
    fn stage_tee_side_steps_are_fixed_and_non_sticky(
        #[case] boundaries: &[SideBoundary],
        #[case] tees: &[&str],
    ) {
        use crate::pipeline::core::queues::QueueSpec;
        let tmp = tempfile::tempdir().unwrap();
        let stages = vec![Stage::Group, Stage::Simplex, Stage::Filter];
        let without = crate::pipeline::chains::build_for(stage_chain_spec(
            tmp.path(),
            stages.clone(),
            Vec::new(),
            None,
        ))
        .expect("chain builds")
        .pipeline
        .step_profiles();
        let sides = boundaries
            .iter()
            .enumerate()
            .map(|(i, boundary)| (*boundary, tmp.path().join(format!("side{i}.bam"))))
            .collect();
        let mut with =
            crate::pipeline::chains::build_for(stage_chain_spec(tmp.path(), stages, sides, None))
                .expect("chain builds")
                .pipeline
                .step_profiles();
        let budgeted = |profiles: &[crate::pipeline::core::step::StepProfile]| {
            profiles.iter().flat_map(|p| &p.output_queues).filter(|q| q.is_budgeted()).count()
        };
        assert_eq!(
            budgeted(&with),
            budgeted(&without) + tees.len(),
            "each tee adds one budgeted edge"
        );
        for name in tees {
            let tee = with.iter().position(|p| p.name == *name).expect("the tee is wired");
            let side_steps: Vec<_> = with.drain(tee..tee + 3).collect();
            assert!(
                matches!(
                    side_steps[0].output_queues.as_slice(),
                    [QueueSpec::ByteBounded { .. }, QueueSpec::FixedByteBounded { .. }]
                ),
                "{:?}",
                side_steps[0]
            );
            assert_eq!(side_steps[1].name, "BgzfCompress");
            assert!(
                matches!(
                    side_steps[1].output_queues.as_slice(),
                    [QueueSpec::FixedByteBounded { .. }]
                ),
                "{:?}",
                side_steps[1]
            );
            assert_eq!(side_steps[2].name, "WriteBgzfFile");
            assert!(!side_steps[2].sticky, "the side writer must not take the sticky slot");
        }
        let shape = |profiles: &[crate::pipeline::core::step::StepProfile]| {
            profiles.iter().map(|p| (p.name, p.sticky, p.output_queues.clone())).collect::<Vec<_>>()
        };
        assert_eq!(shape(&with), shape(&without));
    }

    /// With a consensus side output, the step names are the no-side chain's
    /// with exactly `TeeConsensus → BgzfCompress → WriteBgzfFile` inserted
    /// after the consensus step, before the `DecodeRecords` feeding filter,
    /// for each of the three callers.
    #[rstest::rstest]
    #[case::simplex(Stage::Simplex, "SimplexConsensus")]
    #[case::duplex(Stage::Duplex, "DuplexConsensus")]
    #[case::codec(Stage::Codec, "CodecConsensus")]
    fn consensus_tee_sits_between_the_caller_and_decode(
        #[case] caller: Stage,
        #[case] consensus_step: &str,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let stages = vec![Stage::Group, caller, Stage::Filter];
        let without = step_names(
            &crate::pipeline::chains::build_for(stage_chain_spec(
                tmp.path(),
                stages.clone(),
                Vec::new(),
                None,
            ))
            .expect("chain builds"),
        );
        let with = step_names(
            &crate::pipeline::chains::build_for(stage_chain_spec(
                tmp.path(),
                stages,
                vec![(SideBoundary::Consensus, tmp.path().join("consensus.bam"))],
                None,
            ))
            .expect("chain builds"),
        );
        let at = without.iter().position(|n| *n == consensus_step).expect("consensus step") + 1;
        assert_eq!(without[at], "DecodeRecords", "{without:?}");
        let mut expected = without.clone();
        expected.splice(at..at, ["TeeConsensus", "BgzfCompress", "WriteBgzfFile"]);
        assert_eq!(with, expected);
    }

    /// A consensus stage with `--rejects` and a consensus side output wires
    /// both: the rejects pair keeps its budgeted queue and sticky writer, the
    /// tee's side pair is fixed-limit and non-sticky, and both files are
    /// queued for creation.
    #[test]
    fn consensus_tee_and_rejects_coexist() {
        use crate::pipeline::core::queues::QueueSpec;
        let tmp = tempfile::tempdir().unwrap();
        let spec = stage_chain_spec(
            tmp.path(),
            vec![Stage::Group, Stage::Simplex, Stage::Filter],
            vec![(SideBoundary::Consensus, tmp.path().join("consensus.bam"))],
            Some(tmp.path().join("rejects.bam")),
        );
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        chain.add_stage(Stage::Group, StagePosition::Intermediate).unwrap();
        chain.add_stage(Stage::Simplex, StagePosition::Intermediate).unwrap();
        assert_eq!(chain.deferred_outputs.len(), 2, "rejects and side output are queued");
        chain.add_stage(Stage::Filter, StagePosition::Terminal).unwrap();
        chain.add_sink().unwrap();
        let profiles = chain.build().expect("chain builds").pipeline.step_profiles();
        let names: Vec<_> = profiles.iter().map(|p| p.name).collect();
        let consensus = names.iter().position(|n| *n == "SimplexConsensus").unwrap();
        // Rejects (branch 1 of the consensus step) are wired first, then the tee.
        assert_eq!(
            &names[consensus + 1..consensus + 6],
            ["BgzfCompress", "WriteBgzfFile", "TeeConsensus", "BgzfCompress", "WriteBgzfFile"],
            "{names:?}"
        );
        let (rejects_compress, rejects_write) =
            (&profiles[consensus + 1], &profiles[consensus + 2]);
        assert!(
            matches!(rejects_compress.output_queues.as_slice(), [QueueSpec::ByteBounded { .. }]),
            "{rejects_compress:?}"
        );
        assert!(rejects_write.sticky, "the rejects writer keeps the sticky slot");
        let (side_compress, side_write) = (&profiles[consensus + 4], &profiles[consensus + 5]);
        assert!(
            matches!(side_compress.output_queues.as_slice(), [QueueSpec::FixedByteBounded { .. }]),
            "{side_compress:?}"
        );
        assert!(!side_write.sticky, "the side writer must not take the sticky slot");
    }

    /// A terminal consensus stage never gets a tee, even when the spec
    /// (bypassing the validator, which rejects it) carries a consensus side
    /// output: the tail is returned unchanged and nothing is queued.
    #[test]
    fn consensus_tee_on_a_terminal_consensus_is_not_wired() {
        use crate::pipeline::core::topology::{BranchIdx, StepIdx};
        let tmp = tempfile::tempdir().unwrap();
        let spec = stage_chain_spec(
            tmp.path(),
            vec![Stage::Group, Stage::Simplex],
            vec![(SideBoundary::Consensus, tmp.path().join("consensus.bam"))],
            None,
        );
        let mut chain = chain_builder_for_stages(&spec);
        let tail = (StepIdx(3), BranchIdx(0));
        let out = chain.finish_consensus_tail(tail, StagePosition::Terminal).unwrap();
        assert_eq!(out, tail);
        assert!(chain.deferred_outputs.is_empty(), "no side writer is queued");
        assert_eq!(chain.chain_tail_kind, ChainTailKind::SerializedBytes);
    }

    /// The chains a side sort is tested on: a sort-first chain (whose main
    /// sort shares the drivers with the side sort), a group-first chain (the
    /// side sort is its only sort), and that chain behind an aligner (a
    /// stand-in pending header handle and transform, as `add_align` leaves).
    #[derive(Debug, Clone, Copy, PartialEq, Eq)]
    enum SideSortChain {
        SortGroupSimplex,
        GroupSimplex,
        Align,
    }

    /// `chain`'s spec writing the grouped side output `dir/name` in `order`,
    /// indexed when `index`, with the sort options a sort chain gets
    /// ([`sort_chain_spec`]'s) in the bag, at `--threads 4`.
    fn side_sort_spec(
        dir: &std::path::Path,
        chain: SideSortChain,
        name: &str,
        order: crate::pipeline::chains::SideOrder,
        index: bool,
    ) -> ChainSpec {
        let stages = match chain {
            SideSortChain::SortGroupSimplex => vec![Stage::Sort, Stage::Group, Stage::Simplex],
            SideSortChain::GroupSimplex | SideSortChain::Align => {
                vec![Stage::Group, Stage::Simplex]
            }
        };
        let mut spec =
            stage_chain_spec(dir, stages, vec![(SideBoundary::Group, dir.join(name))], None);
        let sort = sort_chain_spec(dir, template_coordinate_input(dir), vec![Stage::Sort]);
        spec.stage_opts.sort = sort.stage_opts.sort;
        spec.threading = sort.threading;
        let side = &mut spec.side_outputs[0];
        side.order = order;
        side.write_index = index;
        spec
    }

    /// What a side-sort test reads from a chain wired by hand: the refill
    /// hints' owners, the drain-first flag, whether the pending header handle
    /// and transform survived `add_group`, and the built pipeline.
    struct WiredSideSort {
        hint_owners: Vec<&'static str>,
        drain_first: bool,
        pending_after_group: (bool, bool),
        built: BuiltPipeline,
    }

    /// Wire `spec`'s stages and sink by hand (with the stand-in aligner
    /// header for [`SideSortChain::Align`]) and build.
    fn wire_side_sort_chain(spec: &ChainSpec, chain: SideSortChain) -> WiredSideSort {
        let mut builder = ChainBuilder::new(spec).unwrap();
        builder.add_source().unwrap();
        if chain == SideSortChain::Align {
            builder.pending_header_handle =
                Some(crate::pipeline::core::header::HeaderHandle::new());
            builder.pending_header_transform = Some(Arc::new(Ok::<Header, std::io::Error>));
        }
        let mut pending_after_group = (false, false);
        let stages = spec.stages.clone();
        let (last, intermediate) = stages.split_last().unwrap();
        for stage in intermediate {
            builder.add_stage(*stage, StagePosition::Intermediate).unwrap();
            if *stage == Stage::Group {
                pending_after_group = (
                    builder.pending_header_handle.is_some(),
                    builder.pending_header_transform.is_some(),
                );
            }
        }
        builder.add_stage(*last, StagePosition::Terminal).unwrap();
        builder.add_sink().unwrap();
        let hint_owners = builder.refill_hints.iter().map(|(_, owner)| *owner).collect();
        let drain_first = builder.use_drain_first_scheduler;
        WiredSideSort {
            hint_owners,
            drain_first,
            pending_after_group,
            built: builder.build().expect("chain builds"),
        }
    }

    /// The profiles of `profiles` split at the grouped side output's tee:
    /// the side branch (the steps appended after `TeeGroups` before the main
    /// path continues, `side_len` of them) and the rest of the chain.
    fn split_side_branch(
        profiles: &[crate::pipeline::core::step::StepProfile],
        side_len: usize,
    ) -> (
        Vec<crate::pipeline::core::step::StepProfile>,
        Vec<crate::pipeline::core::step::StepProfile>,
    ) {
        let tee = profiles.iter().position(|p| p.name == "TeeGroups").expect("the tee is wired");
        let mut main = profiles.to_vec();
        let side: Vec<_> = main.drain(tee + 1..tee + 1 + side_len).collect();
        (side, main)
    }

    /// The side branch of a chain whose as-produced twin has `as_produced`
    /// steps (the twin's side branch is `BgzfCompress → WriteBgzfFile`).
    fn side_branch_len(with: usize, as_produced: usize) -> usize {
        with - as_produced + 2
    }

    /// A coordinate-sorted grouped output is a side sort on the tee's branch
    /// 1: `ParseBamRecords` into the record front, the spill path, the merge
    /// and its own writer, every queue fixed-limit (the tee's side edge too),
    /// the writer not sticky while the main writer keeps its slot, and the
    /// detached steps on the shared `sort-coord` / `sort-io` drivers. The
    /// failure message reports the side edges' count and total bytes.
    #[rstest::rstest]
    fn side_sort_sink_shape(
        #[values(
            SideSortChain::SortGroupSimplex,
            SideSortChain::GroupSimplex,
            SideSortChain::Align
        )]
        chain: SideSortChain,
        #[values(false, true)] index: bool,
    ) {
        use crate::pipeline::core::queues::QueueSpec;
        let tmp = tempfile::tempdir().unwrap();
        let coordinate = wire_side_sort_chain(
            &side_sort_spec(tmp.path(), chain, "side.bam", SideOrder::Coordinate, index),
            chain,
        );
        let as_produced = wire_side_sort_chain(
            &side_sort_spec(tmp.path(), chain, "side.bam", SideOrder::AsProduced, false),
            chain,
        );
        let profiles = coordinate.built.pipeline.step_profiles();
        let twin = as_produced.built.pipeline.step_profiles();
        let (side, main) =
            split_side_branch(&profiles, side_branch_len(profiles.len(), twin.len()));
        let names: Vec<_> = side.iter().map(|p| p.name).collect();

        let expected = [
            "ParseBamRecords",
            "SortBuffer",
            "SpillGather",
            "SpillBlockCompress",
            "SpillWrite",
            "SpillReadPlanner",
            "SortMerge",
            "BgzfCompress",
            "WriteBgzfFile",
        ];
        let mut rest = names.iter();
        for want in expected {
            assert!(rest.any(|name| *name == want), "{want} out of order in {names:?}");
        }
        assert!(!names.contains(&"ReadBlocks"), "{names:?}");
        assert_eq!(names.last(), Some(&"WriteBgzfFile"), "{names:?}");

        let tee = profiles.iter().find(|p| p.name == "TeeGroups").unwrap();
        let edges: Vec<QueueSpec> = tee.output_queues[1..]
            .iter()
            .chain(side.iter().flat_map(|p| &p.output_queues))
            .copied()
            .collect();
        let total: u64 = edges
            .iter()
            .map(|q| match q {
                QueueSpec::FixedByteBounded { limit_bytes } => *limit_bytes,
                other => panic!("a side edge is not fixed-limit: {other:?} in {side:?}"),
            })
            .sum();
        assert!(
            !edges.is_empty() && total > 0,
            "side edges: {} totalling {total} bytes",
            edges.len()
        );

        assert!(!side.last().unwrap().sticky, "the side writer must not take the sticky slot");
        let main_writer = main.last().unwrap();
        assert_eq!(main_writer.name, "WriteBgzfFile");
        assert!(main_writer.sticky, "the main writer keeps its sticky slot");

        let labels = |built: &BuiltPipeline| {
            built
                .pipeline
                .detached_drivers()
                .into_iter()
                .map(|(_, label)| label)
                .collect::<std::collections::BTreeSet<_>>()
        };
        let with = labels(&coordinate.built);
        match chain {
            SideSortChain::SortGroupSimplex => assert_eq!(with, labels(&as_produced.built)),
            SideSortChain::GroupSimplex | SideSortChain::Align => {
                assert_eq!(with, ["sort-coord", "sort-io"].into_iter().collect());
            }
        }
    }

    /// The side sort folds nothing into the builder: against the same chain
    /// writing its grouped output as produced, the refill hints, the
    /// drain-first flag, the main path's steps and their queues and
    /// stickiness are the same, and the aligner's pending header handle and
    /// transform are still there after `add_group`.
    #[rstest::rstest]
    fn side_sort_leaves_the_main_chain_alone(
        #[values(
            SideSortChain::SortGroupSimplex,
            SideSortChain::GroupSimplex,
            SideSortChain::Align
        )]
        chain: SideSortChain,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let coordinate = wire_side_sort_chain(
            &side_sort_spec(tmp.path(), chain, "side.bam", SideOrder::Coordinate, true),
            chain,
        );
        let as_produced = wire_side_sort_chain(
            &side_sort_spec(tmp.path(), chain, "side.bam", SideOrder::AsProduced, false),
            chain,
        );
        assert_eq!(coordinate.hint_owners, as_produced.hint_owners);
        assert_eq!(coordinate.drain_first, as_produced.drain_first);
        assert_eq!(coordinate.pending_after_group, as_produced.pending_after_group);
        if chain == SideSortChain::Align {
            assert_eq!(coordinate.pending_after_group, (true, true));
        }
        let profiles = coordinate.built.pipeline.step_profiles();
        let twin = as_produced.built.pipeline.step_profiles();
        let (_, main) = split_side_branch(&profiles, side_branch_len(profiles.len(), twin.len()));
        let (_, twin_main) = split_side_branch(&twin, 2);
        let shape = |profiles: &[crate::pipeline::core::step::StepProfile]| {
            profiles
                .iter()
                .map(|p| (p.name, p.kind, p.sticky, p.output_queues.clone()))
                .collect::<Vec<_>>()
        };
        assert_eq!(shape(&main), shape(&twin_main));
    }

    /// A coordinate-sorted, indexed side output whose derived `.bai` is a
    /// file the chain reads (a hard link to its input, or to a UMI list the
    /// correct stage reads) is refused when the side sort is wired, so the
    /// build never removes that file as a stale sidecar.
    #[rstest::rstest]
    #[case::the_chain_input(false, "the chain input")]
    #[case::a_umi_list(true, "the UMI list")]
    fn side_sort_index_naming_a_read_file_is_refused(#[case] umi_list: bool, #[case] label: &str) {
        use crate::pipeline::chains::SideOrder;
        let tmp = tempfile::tempdir().unwrap();
        let sidecar = tmp.path().join("side.bam.bai");
        let mut spec = side_sort_spec(
            tmp.path(),
            SideSortChain::GroupSimplex,
            "side.bam",
            SideOrder::Coordinate,
            true,
        );
        let read = if umi_list {
            let umis = tmp.path().join("umis.txt");
            std::fs::write(&umis, b"AAAAAA\nCCCCCC\n").unwrap();
            spec.stages.insert(0, Stage::Correct);
            spec.stage_opts.correct = Some(crate::commands::correct::CorrectOptions {
                umis: Vec::new(),
                umi_files: vec![umis.clone()],
                ..correct_opts()
            });
            umis
        } else {
            spec.source.input_paths()[0].to_path_buf()
        };
        std::fs::hard_link(&read, &sidecar).unwrap();
        let before = std::fs::read(&read).unwrap();
        let mut chain = ChainBuilder::new(&spec).unwrap();
        let built = (|| -> Result<()> {
            chain.add_source()?;
            if umi_list {
                chain.add_stage(Stage::Correct, StagePosition::Intermediate)?;
            }
            chain.add_stage(Stage::Group, StagePosition::Intermediate)?;
            chain.add_stage(Stage::Simplex, StagePosition::Terminal)?;
            chain.add_sink()
        })();
        let err = built.expect_err("the side output's index is a file the chain reads");
        let expected = format!(
            "the .bai index '{}' is the same file as {label} '{}'; choose a different path",
            sidecar.display(),
            read.display()
        );
        assert_eq!(err.to_string(), expected);
        assert_eq!(std::fs::read(&read).unwrap(), before, "the read file is untouched");
        assert!(sidecar.exists(), "the read file's name at the sidecar path is not removed");
    }

    /// The side sort's output is created with the other side outputs at the
    /// end of the build, not while stages are added (its creation and index
    /// are queued); and a build that fails, at the main output or at a side
    /// output created after it, leaves neither the side BAM nor its sidecar.
    #[rstest::rstest]
    #[case::created(None, None)]
    #[case::main_output_fails(Some("missing/out.bam"), None)]
    #[case::later_side_output_fails(None, Some("missing/rejects.bam"))]
    fn side_sort_output_is_created_at_the_end_of_build(
        #[case] output: Option<&str>,
        #[case] rejects: Option<&str>,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let side = tmp.path().join("side.bam");
        let sidecar = tmp.path().join("side.bam.bai");
        let mut spec = side_sort_spec(
            tmp.path(),
            SideSortChain::GroupSimplex,
            "side.bam",
            SideOrder::Coordinate,
            true,
        );
        if let Some(output) = output {
            spec.sink = SinkSpec::Bam(tmp.path().join(output));
        }
        if let Some(rejects) = rejects {
            let mut simplex = crate::commands::simplex::SimplexOptions::default();
            simplex.rejects_opts.rejects = Some(tmp.path().join(rejects));
            spec.stage_opts.simplex = Some(simplex);
        }
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        chain.add_stage(Stage::Group, StagePosition::Intermediate).unwrap();
        assert!(!side.exists(), "add_group must not create the side output");
        let [(_, open)] = chain.deferred_outputs.as_slice() else {
            panic!("one deferred output: {}", chain.deferred_outputs.len());
        };
        assert_eq!(open.path(), side.as_path());
        assert_eq!(open.index_path(), Some(sidecar.clone()));
        chain.add_stage(Stage::Simplex, StagePosition::Terminal).unwrap();
        assert!(!side.exists(), "add_simplex must not create the side output");
        let result = chain.add_sink().and_then(|()| chain.build());
        if output.is_none() && rejects.is_none() {
            drop(result.expect("chain builds"));
            assert!(side.exists(), "build creates the side output");
        } else {
            assert!(result.is_err(), "the build fails");
            assert!(!side.exists(), "the side output is removed or never created");
        }
        assert!(!sidecar.exists(), "no sidecar is written at build time");
    }

    /// The side sort's header is the tee's with the coordinate rewrite
    /// (`SO:coordinate`, no `GO`/`SS`): eagerly, or as the pending transform
    /// applied to the aligner's resolved header. The builder's own header and
    /// pending transform still say template-coordinate.
    #[rstest::rstest]
    #[case::eager(false)]
    #[case::pending(true)]
    fn side_sort_header_is_coordinate(#[case] pending: bool) {
        use noodles::sam::header::record::value::map::header::tag::{GROUP_ORDER, SUBSORT_ORDER};
        let tmp = tempfile::tempdir().unwrap();
        let spec = side_sort_spec(
            tmp.path(),
            SideSortChain::GroupSimplex,
            "side.bam",
            SideOrder::Coordinate,
            false,
        );
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        let resolved: Header =
            "@HD\tVN:1.6\tSO:unsorted\tGO:query\tSS:template-coordinate\n@SQ\tSN:chr1\tLN:1000\n"
                .parse()
                .unwrap();
        if pending {
            chain.pending_header_handle = Some(crate::pipeline::core::header::HeaderHandle::new());
            chain.pending_header_transform = Some(Arc::new(Ok::<Header, std::io::Error>));
        }
        let header = match chain.side_sort_header().unwrap() {
            OutputHeader::Eager(header) => {
                assert!(!pending);
                *header
            }
            OutputHeader::Pending { transform, .. } => {
                assert!(pending);
                transform.expect("a coordinate rewrite")(resolved.clone()).unwrap()
            }
        };
        let fields = |header: &Header| header.header().unwrap().other_fields().clone();
        assert_eq!(sort_order_of(&header).as_deref(), Some("coordinate"));
        assert!(!fields(&header).contains_key(&GROUP_ORDER), "{header:?}");
        assert!(!fields(&header).contains_key(&SUBSORT_ORDER), "{header:?}");

        let own = match &chain.pending_header_transform {
            Some(transform) => transform(resolved).unwrap(),
            None => chain.header.clone(),
        };
        assert_eq!(
            fields(&own).get(&SUBSORT_ORDER).map(ToString::to_string).as_deref(),
            Some("template-coordinate"),
            "the builder's header is untouched"
        );
    }

    /// The side sort's writer and merge carry the side output's level and
    /// index; its spill compressor carries the sort options' codec and level,
    /// whatever the side level is.
    #[rstest::rstest]
    #[case::level_0_indexed(0, true)]
    #[case::level_9(9, false)]
    fn side_sort_settings(#[case] level: u32, #[case] index: bool) {
        let tmp = tempfile::tempdir().unwrap();
        let mut spec = side_sort_spec(
            tmp.path(),
            SideSortChain::GroupSimplex,
            "side.bam",
            SideOrder::Coordinate,
            index,
        );
        spec.compression.compression_level = 5;
        spec.side_outputs[0].compression_level = level;
        let (_, settings) =
            step_settings::capture(|| wire_side_sort_chain(&spec, SideSortChain::GroupSimplex));
        let has = |prefix: &str| settings.iter().any(|line| line.starts_with(prefix));
        for want in [
            format!(
                "SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression {{ level: {level}, index_bam: {index} }})"
            ),
            format!("BgzfCompress<OutputBlock>: level={level} index={index}"),
            format!("WriteBgzfFile: level={level} bai={index}"),
            "SpillBlockCompress: codec=Zstd level=1".to_string(),
            "BgzfCompress: level=5 index=false".to_string(),
        ] {
            assert!(has(&want), "{want} not in {settings:#?}");
        }
    }

    /// A `.cram` coordinate-sorted grouped output ends in the CRAM writer
    /// (`CramPack → CramEncode → CramWrite`), fixed-limit and non-sticky,
    /// with a `.crai` as requested; the merge compresses nothing for it.
    #[cfg(feature = "cram")]
    #[rstest::rstest]
    fn side_sort_cram_shape(#[values(false, true)] index: bool) {
        use crate::pipeline::core::queues::QueueSpec;
        let tmp = tempfile::tempdir().unwrap();
        let chain = SideSortChain::GroupSimplex;
        let spec = side_sort_spec(tmp.path(), chain, "side.cram", SideOrder::Coordinate, index);
        let (wired, settings) = step_settings::capture(|| wire_side_sort_chain(&spec, chain));
        let twin = wire_side_sort_chain(
            &side_sort_spec(tmp.path(), chain, "side.cram", SideOrder::AsProduced, false),
            chain,
        );
        let profiles = wired.built.pipeline.step_profiles();
        // The as-produced CRAM side branch is three steps, not two.
        let twin_len = twin.built.pipeline.step_profiles().len() - 1;
        let (side, _) = split_side_branch(&profiles, side_branch_len(profiles.len(), twin_len));
        let names: Vec<_> = side.iter().map(|p| p.name).collect();
        assert_eq!(names[names.len() - 3..], ["CramPack", "CramEncode", "CramWrite"], "{names:?}");
        for p in &side {
            for q in &p.output_queues {
                assert!(matches!(q, QueueSpec::FixedByteBounded { .. }), "{p:?}");
            }
        }
        assert!(!side.last().unwrap().sticky);
        for want in [
            "SortMerge<CompressibleBlockOutput>: output_compression=None".to_string(),
            format!("CramPack: level=1 may_be_mapped=true crai={index} detached=false"),
        ] {
            assert!(settings.contains(&want), "{want} not in {settings:#?}");
        }
    }

    /// A coordinate-sorted grouped side output's derived index (a `.bai`, or
    /// with feature `cram` a `.crai`) that is a hard link to the chain's
    /// input is refused before its writer is built, so the build never
    /// removes the input as a stale sidecar or writes an index over it.
    #[rstest::rstest]
    #[case::bai("side.bam", "the .bai index")]
    #[cfg_attr(feature = "cram", case::crai("side.cram", "the .crai index"))]
    fn side_output_index_naming_the_input_is_refused(#[case] name: &str, #[case] label: &str) {
        let tmp = tempfile::tempdir().unwrap();
        let chain = SideSortChain::GroupSimplex;
        let spec = side_sort_spec(tmp.path(), chain, name, SideOrder::Coordinate, true);
        let input = spec.source.input_paths()[0].to_path_buf();
        let before = std::fs::read(&input).unwrap();
        let (_, sidecar) = spec.side_outputs[0].index().expect("an indexed side output");
        std::fs::hard_link(&input, &sidecar).unwrap();
        let mut builder = ChainBuilder::new(&spec).unwrap();
        let built = (|| -> Result<()> {
            builder.add_source()?;
            let (last, intermediate) = spec.stages.split_last().unwrap();
            for stage in intermediate {
                builder.add_stage(*stage, StagePosition::Intermediate)?;
            }
            builder.add_stage(*last, StagePosition::Terminal)?;
            builder.add_sink()
        })();
        let err = built.expect_err("the side output's index is the input").to_string();
        let expected = format!(
            "{label} '{}' is the same file as the chain input '{}'; choose a different path",
            sidecar.display(),
            input.display()
        );
        assert_eq!(err, expected);
        assert_eq!(std::fs::read(&input).unwrap(), before, "the input is untouched");
        assert!(sidecar.exists(), "the input's name at the sidecar path is not removed");
    }

    /// A chain for the gate and descriptor tests: `stages` over a header-only
    /// SAM (`sam`, the `SortBuffer` front) or a template-coordinate BAM (the
    /// arena front), with a grouped side output in `side` order (none when
    /// `None`). A `Realign` stage stands in as `add_realign` would leave the
    /// builder, without an aligner.
    struct GateChain {
        stages: Vec<Stage>,
        sam: bool,
        side: Option<crate::pipeline::chains::SideOrder>,
    }

    /// What the gate and descriptor tests read from a wired chain.
    struct WiredGateChain {
        probes: Vec<SortRoleProbe>,
        gate: Option<Arc<fgumi_pipeline_io::sort::MemoryGate>>,
        settings: Vec<String>,
    }

    /// Wire `case` by hand at `--threads 4`, with `edit` applied to the sort
    /// options, and build it.
    fn wire_gate_chain(
        dir: &std::path::Path,
        case: &GateChain,
        edit: impl FnOnce(&mut crate::commands::sort::SortOptions),
    ) -> Result<WiredGateChain> {
        let sides =
            case.side.map(|_| (SideBoundary::Group, dir.join("side.bam"))).into_iter().collect();
        let mut spec = stage_chain_spec(dir, case.stages.clone(), sides, None);
        if let (Some(order), Some(side)) = (case.side, spec.side_outputs.first_mut()) {
            side.order = order;
        }
        if case.sam {
            spec.source = SourceSpec::Bam(header_only_input(dir, true));
        }
        let sort = sort_chain_spec(dir, template_coordinate_input(dir), vec![Stage::Sort]);
        spec.stage_opts.sort = sort.stage_opts.sort;
        spec.threading = sort.threading;
        edit(spec.stage_opts.sort.as_mut().unwrap());
        let (wired, settings) = step_settings::capture(|| {
            let mut chain = ChainBuilder::new(&spec)?;
            chain.add_source()?;
            let last = case.stages.len() - 1;
            for (i, &stage) in case.stages.iter().enumerate() {
                if stage == Stage::Realign {
                    chain.realign_added = true;
                    chain.pending_header_handle =
                        Some(crate::pipeline::core::header::HeaderHandle::new());
                    continue;
                }
                let position =
                    if i == last { StagePosition::Terminal } else { StagePosition::Intermediate };
                chain.add_stage(stage, position)?;
            }
            chain.add_sink()?;
            let probes = chain.side_sort.probes.clone();
            let gate = chain.side_sort.gate.clone();
            anyhow::Ok((probes, gate, chain.build()?))
        });
        let (probes, gate, built) = wired?;
        drop(built);
        Ok(WiredGateChain { probes, gate, settings })
    }

    /// `[Sort, Group, Simplex]` over SAM (or a BAM with `sam` false).
    fn sort_group_simplex(
        sam: bool,
        side: Option<crate::pipeline::chains::SideOrder>,
    ) -> GateChain {
        GateChain { stages: vec![Stage::Sort, Stage::Group, Stage::Simplex], sam, side }
    }

    /// `[Sort?, Group, Duplex, Filter, Realign, Sort]` over SAM.
    fn realign_chain(main: bool, side: Option<crate::pipeline::chains::SideOrder>) -> GateChain {
        let mut stages =
            vec![Stage::Group, Stage::Duplex, Stage::Filter, Stage::Realign, Stage::Sort];
        if main {
            stages.insert(0, Stage::Sort);
        }
        GateChain { stages, sam: main, side }
    }

    /// `[Group, Simplex]` writing a coordinate-sorted grouped output.
    fn side_sort_only() -> GateChain {
        GateChain {
            stages: vec![Stage::Group, Stage::Simplex],
            sam: false,
            side: Some(crate::pipeline::chains::SideOrder::Coordinate),
        }
    }

    /// Each sort takes its role on the chain's memory gate, and only a chain
    /// whose coordinate-sorted grouped output shares it with another sort has
    /// a gate: the sort before group is its main, keeping its budget; the
    /// side sort and the trailing sort are its readers, each merging in
    /// `M / n`. With no main sort the gate starts released.
    #[rstest::rstest]
    #[case::no_side_output(sort_group_simplex(true, None), &[("sort", "none")])]
    #[case::as_produced_side_output(
        sort_group_simplex(true, Some(SideOrder::AsProduced)),
        &[("sort", "none")]
    )]
    #[case::side_sort(
        sort_group_simplex(true, Some(SideOrder::Coordinate)),
        &[("sort", "main"), ("group-output-sort", "reader n=1")]
    )]
    #[case::side_sort_bam_front(
        sort_group_simplex(false, Some(SideOrder::Coordinate)),
        &[("sort", "main"), ("group-output-sort", "reader n=1")]
    )]
    #[case::side_sort_only(side_sort_only(), &[("group-output-sort", "none")])]
    #[case::realign_no_side(realign_chain(true, None), &[("sort", "none"), ("realign-sort", "none")])]
    #[case::realign_side_sort(
        realign_chain(true, Some(SideOrder::Coordinate)),
        &[("sort", "main"), ("group-output-sort", "reader n=2"), ("realign-sort", "reader n=2")]
    )]
    #[case::realign_side_sort_no_main(
        realign_chain(false, Some(SideOrder::Coordinate)),
        &[("group-output-sort", "reader n=2"), ("realign-sort", "reader n=2")]
    )]
    fn sorts_take_their_gate_roles(#[case] case: GateChain, #[case] expected: &[(&str, &str)]) {
        let tmp = tempfile::tempdir().unwrap();
        let wired = wire_gate_chain(tmp.path(), &case, |_| {}).expect("chain builds");
        let roles: Vec<_> = wired
            .probes
            .iter()
            .map(|p| {
                (p.owner, p.gate.split(" early=").next().unwrap().split(" budget=").next().unwrap())
            })
            .collect();
        assert_eq!(roles, expected, "{:?}", wired.probes);
        // The budget the sorts share: every sort resolves the same options.
        let memory = wired.probes[0].total;
        assert!(wired.probes.iter().all(|p| p.total == memory), "{:?}", wired.probes);
        for probe in &wired.probes {
            let merge = match probe.gate.strip_prefix("reader n=") {
                Some(rest) => memory / rest[..1].parse::<usize>().unwrap(),
                None => memory,
            };
            assert_eq!(probe.merge, merge, "{probe:?}");
        }
        let has_main = expected.iter().any(|(_, role)| *role == "main");
        let has_reader = expected.iter().any(|(_, role)| role.starts_with("reader"));
        assert_eq!(wired.gate.is_some(), has_reader, "a gate only with a reader");
        if let Some(gate) = &wired.gate {
            assert_eq!(gate.budget(), memory as u64);
            if !has_main {
                assert_eq!(gate.held(), 0, "with no main sort the gate starts released");
            }
        }
        let gate_main =
            wired.settings.iter().filter(|l| l.starts_with("GateMain: owner=sort")).count();
        assert_eq!(gate_main, usize::from(has_main), "{:#?}", wired.settings);
        let side = case.side == Some(SideOrder::Coordinate);
        if side && case.stages[0] == Stage::Sort && !case.sam {
            assert!(wired.settings.iter().any(|l| l.starts_with("ReadBlocks:")), "the arena front");
        }
    }

    /// The gate's main publishes the hold of the merge its planner sizes, from
    /// one merge-memory value, and the gate's budget is the sorts' `M`.
    #[rstest::rstest]
    fn gate_main_and_planner_share_one_merge_memory(
        #[values(
            sort_group_simplex(true, Some(SideOrder::Coordinate)),
            sort_group_simplex(false, Some(SideOrder::Coordinate)),
            realign_chain(true, Some(SideOrder::Coordinate))
        )]
        case: GateChain,
        #[values(768, 100)] max_memory_mib: usize,
    ) {
        use crate::commands::common::MemoryLimit;
        let tmp = tempfile::tempdir().unwrap();
        let wired = wire_gate_chain(tmp.path(), &case, |sort| {
            sort.max_memory = MemoryLimit::Fixed(max_memory_mib << 20);
        })
        .expect("chain builds");
        let value = |prefix: &str, key: &str| {
            let line = wired
                .settings
                .iter()
                .find(|l| l.starts_with(prefix))
                .unwrap_or_else(|| panic!("{prefix} in {:#?}", wired.settings));
            let at = line.find(key).unwrap() + key.len();
            line[at..].split(' ').next().unwrap().parse::<usize>().unwrap()
        };
        let gate_main = value("GateMain: owner=sort", "merge=");
        // The main sort is wired first, so the first planner is its.
        let planner = value("SpillReadPlanner:", "merge=");
        assert_eq!(gate_main, planner);
        let main = &wired.probes[0];
        assert_eq!((main.owner, main.merge), ("sort", gate_main));
        assert_eq!(wired.gate.unwrap().budget(), main.total as u64);
    }

    /// The sorts of a chain with a coordinate-sorted grouped output share the
    /// open-file budget (the soft limit less 64): `auto` gives the main sort
    /// half and splits the rest between the downstream sorts; an explicit
    /// limit is every sort's and must fit at the chain's peak. A realign-only
    /// chain with a raw-read sort shares descriptors too, but no memory gate. A
    /// single-sort chain resolves the limit as a lone sort does.
    #[rstest::rstest]
    #[case::no_side_output(sort_group_simplex(true, None), 1024, None, &[("sort", 992)])]
    #[case::side_sort(
        sort_group_simplex(true, Some(SideOrder::Coordinate)),
        1024,
        None,
        &[("sort", 480), ("group-output-sort", 480)]
    )]
    #[case::side_sort_macos(
        sort_group_simplex(true, Some(SideOrder::Coordinate)),
        256,
        None,
        &[("sort", 96), ("group-output-sort", 96)]
    )]
    #[case::realign_side_sort(
        realign_chain(true, Some(SideOrder::Coordinate)),
        1024,
        None,
        &[("sort", 480), ("group-output-sort", 240), ("realign-sort", 240)]
    )]
    #[case::realign_no_side(
        realign_chain(true, None),
        1024,
        None,
        &[("sort", 480), ("realign-sort", 480)]
    )]
    #[case::realign_no_side_macos(
        realign_chain(true, None), 256, None, &[("sort", 96), ("realign-sort", 96)]
    )]
    #[case::realign_as_produced_side(
        realign_chain(true, Some(SideOrder::AsProduced)), 256, None,
        &[("sort", 96), ("realign-sort", 96)]
    )]
    #[case::trailing_sort_only(
        realign_chain(false, None), 256, None, &[("realign-sort", 224)]
    )]
    #[case::realign_floor(
        realign_chain(true, None), 80, None, &[("sort", 16), ("realign-sort", 16)]
    )]
    #[case::raw_sort_without_trailing(
        GateChain { stages: vec![Stage::Sort, Stage::Group, Stage::Duplex, Stage::Realign],
                    sam: true, side: None },
        256, None, &[("sort", 224)]
    )]
    #[case::sort_before_consensus_without_group(
        GateChain { stages: vec![Stage::Sort, Stage::Duplex, Stage::Realign, Stage::Sort],
                    sam: true, side: None },
        256, None, &[("sort", 96), ("realign-sort", 96)]
    )]
    #[case::explicit_realign_peak_fits(
        realign_chain(true, None), 256, Some(96), &[("sort", 96), ("realign-sort", 96)]
    )]
    #[case::explicit_trailing_sort_keeps_standalone_behavior(
        realign_chain(false, None), 256, Some(200), &[("realign-sort", 200)]
    )]
    #[case::side_sort_only(side_sort_only(), 1024, None, &[("group-output-sort", 992)])]
    #[case::explicit_fits(
        sort_group_simplex(true, Some(SideOrder::Coordinate)),
        1024,
        Some(100),
        &[("sort", 100), ("group-output-sort", 100)]
    )]
    #[case::explicit_at_the_retained_peak(
        sort_group_simplex(true, Some(SideOrder::Coordinate)),
        256,
        Some(96),
        &[("sort", 96), ("group-output-sort", 96)]
    )]
    fn sorts_share_the_descriptor_budget(
        #[case] case: GateChain,
        #[case] soft: u64,
        #[case] explicit: Option<usize>,
        #[case] expected: &[(&str, usize)],
    ) {
        use crate::commands::common::MaxTempFiles;
        let tmp = tempfile::tempdir().unwrap();
        let wired = step_settings::with_soft_nofile(soft, || {
            wire_gate_chain(tmp.path(), &case, |sort| {
                if let Some(n) = explicit {
                    sort.max_temp_files = MaxTempFiles::Fixed(n);
                }
            })
        })
        .expect("chain builds");
        let limits: Vec<_> = wired.probes.iter().map(|p| (p.owner, p.max_temp_files)).collect();
        assert_eq!(limits, expected);
    }

    /// An explicit `--sort::max-temp-files` that does not fit the open-file
    /// budget at the chain's peak fails the build, naming the limit, the
    /// peak, the budget and `ulimit -n`. The peak counts every sort's limit:
    /// a serial main merge keeps its runs open while a later sort merges, so
    /// `ulimit -n 300` (236 after the reserve) cannot hold two sorts of 150.
    #[rstest::rstest]
    #[case::side_sort(sort_group_simplex(true, Some(SideOrder::Coordinate)), 256, 300, 192)]
    #[case::realign_no_side(realign_chain(true, None), 256, 300, 192)]
    #[case::realign_as_produced_side(
        realign_chain(true, Some(SideOrder::AsProduced)),
        256,
        300,
        192
    )]
    #[case::serial_main_merge_overlaps_the_side_merge(
        sort_group_simplex(true, Some(SideOrder::Coordinate)),
        300,
        300,
        236
    )]
    #[case::serial_main_merge_overlaps_the_realign_merge(realign_chain(true, None), 300, 300, 236)]
    fn an_explicit_temp_file_limit_must_fit_the_shared_budget(
        #[case] case: GateChain,
        #[case] soft: u64,
        #[case] peak: usize,
        #[case] budget: u64,
    ) {
        use crate::commands::common::MaxTempFiles;
        let tmp = tempfile::tempdir().unwrap();
        let err = step_settings::with_soft_nofile(soft, || {
            wire_gate_chain(tmp.path(), &case, |sort| {
                sort.max_temp_files = MaxTempFiles::Fixed(150);
            })
        })
        .err()
        .expect("the limit does not fit")
        .to_string();
        let peak = format!("hold {peak} temp files open at once, more than the {budget}");
        for want in ["--sort::max-temp-files 150", peak.as_str(), "ulimit -n"] {
            assert!(err.contains(want), "{want} not in {err}");
        }
    }

    /// The shared limits are logged once per chain, naming each sort's
    /// limit and the soft limit; under 1024 with the `ulimit -n` hint.
    #[rstest::rstest]
    #[case::main_and_side(
        SortRoles { has_main: true, side: true, trailing: false },
        Some(480),
        480,
        Some(1024),
        "Max temp files: sort 480, group-output-sort 480 (shared from the open-file limit 1024, 64 reserved)"
    )]
    #[case::all_three_low(
        SortRoles { has_main: true, side: true, trailing: true },
        Some(96),
        48,
        Some(256),
        "Max temp files: sort 96, group-output-sort 48, realign-sort 48 (shared from the open-file limit 256, 64 reserved); raise \"ulimit -n\" to consolidate less"
    )]
    #[case::realign_only_low(
        SortRoles { has_main: true, side: false, trailing: true },
        Some(16),
        16,
        Some(80),
        "Max temp files: sort 16, realign-sort 16 (shared from the open-file limit 80, 64 reserved); raise \"ulimit -n\" to consolidate less"
    )]
    #[case::no_main(
        SortRoles { has_main: false, side: true, trailing: true },
        None,
        480,
        Some(1024),
        "Max temp files: group-output-sort 480, realign-sort 480 (shared from the open-file limit 1024, 64 reserved)"
    )]
    fn shared_temp_file_line_names_each_sort(
        #[case] roles: SortRoles,
        #[case] main: Option<usize>,
        #[case] each: usize,
        #[case] soft: Option<u64>,
        #[case] expected: &str,
    ) {
        assert_eq!(shared_temp_file_line(roles, main, each, soft, CHAIN_FD_RESERVE), expected);
    }

    /// Auto limits warn when their peak overruns the budget: at `ulimit -n 80`
    /// the side and trailing sorts' shares are floored at 16, so the sorts can
    /// hold 48 files against a budget of 16; the default limits fit.
    #[rstest::rstest]
    #[case::floored_side_and_trailing(Some(80), true, 2, Some(48), 16)]
    #[case::floored_side_or_realign(Some(80), true, 1, Some(32), 16)]
    #[case::linux_default(Some(1024), true, 2, None, 960)]
    #[case::macos_default(Some(256), true, 2, None, 192)]
    #[case::unknown_limit(None, true, 2, None, 0)]
    fn auto_limits_warn_when_they_overrun_the_budget(
        #[case] soft: Option<u64>,
        #[case] has_main: bool,
        #[case] downstream: usize,
        #[case] peak: Option<usize>,
        #[case] budget: u64,
    ) {
        let limits =
            fgumi_sort::shared_temp_file_limits(soft, CHAIN_FD_RESERVE, has_main, downstream);
        let warning = auto_temp_file_overrun(limits, downstream, soft, CHAIN_FD_RESERVE);
        match peak {
            Some(peak) => {
                let warning = warning.expect("the floored shares overrun the budget");
                assert!(
                    warning.contains(&format!(
                        "hold {peak} temp files open at once, more than the {budget}"
                    )),
                    "{warning}"
                );
                assert!(warning.contains("ulimit -n"), "{warning}");
            }
            None => assert_eq!(warning, None),
        }
    }

    /// `realign_reference` shares a FASTA an earlier stage already loaded (a
    /// methylation-aware consensus caller) instead of reading it on demand,
    /// though it is indexed; otherwise it reads an indexed FASTA on demand, and
    /// `in_memory` loads it.
    #[rstest::rstest]
    #[case::shared_with_an_earlier_stage(true, false, true)]
    #[case::read_on_demand(false, false, false)]
    #[case::in_memory_requested(false, true, true)]
    fn realign_reference_shares_an_earlier_stages_fasta(
        #[case] loaded_earlier: bool,
        #[case] in_memory: bool,
        #[case] expect_in_memory: bool,
    ) {
        use crate::reference::ReferenceSource;
        let fasta =
            fgumi_sam::builder::create_test_fasta(&[("chr1", "ACGTACGTAC")]).expect("fasta");
        let fai = format!("{}.fai", fasta.path().display());
        std::fs::write(&fai, "chr1\t10\t6\t10\t11\n").expect("fai");
        let spec = empty_spec(vec![Stage::Realign]);
        let mut chain = chain_builder_for_stages(&spec);
        if loaded_earlier {
            chain.references.load(fasta.path()).expect("earlier stage loads it");
        }
        let source = chain.realign_reference(fasta.path(), in_memory).expect("reference");
        assert_eq!(matches!(source, ReferenceSource::InMemory(_)), expect_in_memory);
        let _ = std::fs::remove_file(fai);
    }

    /// `source_group_key_config` routes a chain-filter first stage to the
    /// cheap `name_hash_only` config, like `Correct`/`Sort`/`CopyUmi`/`Retag`
    /// — the chain filter grouper (`GroupByQueryname` in
    /// `filter-by-template` mode, or nothing at all in single-record mode)
    /// never reads the position/RG/CB portion of the `GroupKey`, so
    /// computing it is pure waste (see `add_filter` /
    /// `GroupByQueryname::process_record`, which reads only
    /// `GroupKey::name_hash`).
    #[test]
    fn source_group_key_config_is_name_hash_only_for_filter_first_stage() {
        let spec = empty_spec(vec![Stage::Filter]);
        let builder = chain_builder_for_stages(&spec);
        let config = builder.source_group_key_config().expect("builds");
        assert_eq!(
            config.key_mode,
            fgumi_bam_io::KeyMode::NameHashOnly,
            "Stage::Filter as the first stage must skip the discarded position/RG/CB key"
        );
    }

    fn filter_opts(filter_by_template: bool) -> crate::commands::filter::FilterOptions {
        crate::commands::filter::FilterOptions { filter_by_template, ..Default::default() }
    }

    /// A single-record `Filter` first stage (not `--filter-by-template`) reads no
    /// `GroupKey` field, so a BAM source can feed it the borrowed `RecordBatch`
    /// fast path instead of the owned `DecodedRecordBatch` decode.
    #[test]
    fn first_stage_uses_raw_record_fast_path_true_for_single_record_filter() {
        let mut spec = empty_spec(vec![Stage::Filter]);
        spec.stage_opts.filter = Some(filter_opts(false));
        let builder = chain_builder_for_stages(&spec);
        assert!(builder.first_stage_uses_raw_record_fast_path());
    }

    /// `--filter-by-template` inserts a `GroupByQueryname` grouper that reads
    /// `name_hash`, so it must stay on the `DecodedRecordBatch` path — the fast
    /// path would starve the grouper of the key it needs.
    #[test]
    fn first_stage_uses_raw_record_fast_path_false_for_filter_by_template() {
        let mut spec = empty_spec(vec![Stage::Filter]);
        spec.stage_opts.filter = Some(filter_opts(true));
        let builder = chain_builder_for_stages(&spec);
        assert!(!builder.first_stage_uses_raw_record_fast_path());
    }

    /// A first stage that genuinely needs the full key (e.g. `Group`) is never
    /// routed to the fast path.
    #[test]
    fn first_stage_uses_raw_record_fast_path_false_for_group() {
        let spec = empty_spec(vec![Stage::Group]);
        let builder = chain_builder_for_stages(&spec);
        assert!(!builder.first_stage_uses_raw_record_fast_path());
    }

    /// `CopyUmi` is a per-record transform that reads no `GroupKey`, so a BAM
    /// source takes the decode-free `RecordBatch` fast path (no by-template mode
    /// to exclude, unlike filter).
    #[test]
    fn first_stage_uses_raw_record_fast_path_true_for_copy_umi() {
        let spec = empty_spec(vec![Stage::CopyUmi]);
        let builder = chain_builder_for_stages(&spec);
        assert!(builder.first_stage_uses_raw_record_fast_path());
    }

    /// `Retag` is a per-record tag rewriter that reads no `GroupKey`, so a BAM
    /// source takes the decode-free `RecordBatch` fast path.
    #[test]
    fn first_stage_uses_raw_record_fast_path_true_for_retag() {
        let spec = empty_spec(vec![Stage::Retag]);
        let builder = chain_builder_for_stages(&spec);
        assert!(builder.first_stage_uses_raw_record_fast_path());
    }

    /// `source_group_key_config` routes a chain-clip first stage to the cheap
    /// `name_hash_only` config too — clip's grouper (`GroupBam` /
    /// `TemplateGrouper::add_records`) reads only `decoded.key.name_hash`
    /// before discarding the rest of the key via `into_raw_bytes()`, exactly
    /// like filter's `GroupByQueryname`, in every clipping mode (the
    /// clipping-mode-specific logic runs downstream, on the grouped raw
    /// `Template` records, never on the discarded `GroupKey`).
    #[test]
    fn source_group_key_config_is_name_hash_only_for_clip_first_stage() {
        let spec = empty_spec(vec![Stage::Clip]);
        let builder = chain_builder_for_stages(&spec);
        let config = builder.source_group_key_config().expect("builds");
        assert_eq!(
            config.key_mode,
            fgumi_bam_io::KeyMode::NameHashOnly,
            "Stage::Clip as the first stage must skip the discarded position/RG/CB key"
        );
    }

    /// The terminal BAM→FASTQ encode (`fastq`) reads only the raw record
    /// (name/flags/SEQ/QUAL, and the UMI tag straight off the record under
    /// `--umi-header`) and never touches a `GroupKey` field — not even
    /// `name_hash` — so its source decode uses the no-key mode: it computes no
    /// key at all, the cheapest decode. In the `fgumi fastq | aligner` pipe
    /// every CPU-second saved here goes to the aligner.
    #[test]
    fn source_group_key_config_is_no_key_for_fastq_first_stage() {
        let spec = empty_spec(vec![Stage::Fastq]);
        let builder = chain_builder_for_stages(&spec);
        let config = builder.source_group_key_config().expect("builds");
        assert_eq!(
            config.key_mode,
            fgumi_bam_io::KeyMode::None,
            "Stage::Fastq as the first stage must compute no GroupKey at all"
        );
        assert!(
            config.umi_tag.is_none(),
            "Stage::Fastq must not enable UMI-position caching (the encoder reads the tag \
             straight off the record)"
        );
    }

    /// The consensus callers and the standalone consensus-metrics stage are fed
    /// by `GroupByMi`, which groups on the `MI` tag read off the raw record
    /// (`decoded.into_raw_bytes()`) and never reads the decoded `GroupKey`.
    /// Such a first stage therefore computes no key at all: the full key's
    /// CIGAR walk and RG/CB/MC aux scan per record would be thrown away unread.
    #[rstest::rstest]
    #[case::simplex(Stage::Simplex)]
    #[case::duplex(Stage::Duplex)]
    #[case::codec(Stage::Codec)]
    #[case::metrics(Stage::Metrics)]
    fn source_group_key_config_is_no_key_for_consensus_first_stage(#[case] stage: Stage) {
        let spec = empty_spec(vec![stage]);
        let builder = chain_builder_for_stages(&spec);
        let config = builder.source_group_key_config().expect("builds");
        assert_eq!(
            config.key_mode,
            fgumi_bam_io::KeyMode::None,
            "{stage:?} as the first stage must compute no GroupKey (GroupByMi discards it)"
        );
        assert!(config.umi_tag.is_none(), "{stage:?} must not enable UMI-position caching");
    }

    /// Sanity check that the `Stage::Filter`/`Stage::Clip` additions to
    /// `source_group_key_config` didn't broaden the match arm: a first stage
    /// that genuinely needs the full key (e.g. `Group`) still gets it.
    #[test]
    fn source_group_key_config_is_full_for_group_first_stage() {
        let spec = empty_spec(vec![Stage::Group]);
        let builder = chain_builder_for_stages(&spec);
        let config = builder.source_group_key_config().expect("builds");
        assert_eq!(
            config.key_mode,
            fgumi_bam_io::KeyMode::Full,
            "Stage::Group as the first stage must compute the full position/RG/CB key"
        );
    }

    /// `bam_group_key_config`'s UMI-position-cache gate (issue #334: dedup-only
    /// chains left the cache gate inert, falling back to an aux-data rescan per
    /// record). The cache must be enabled whenever `Group` or
    /// `Dedup` is in the chain, and skipped otherwise. Exercised directly
    /// against `stages_want_umi_cache` — the exact gate `bam_group_key_config`
    /// calls — so this cannot drift from the production decision.
    #[test]
    fn stages_want_umi_cache_enables_for_group_and_dedup() {
        use crate::pipeline::chains::Stage;

        assert!(
            stages_want_umi_cache(&[Stage::Group]),
            "a Group-only chain must enable the UMI-position cache"
        );
        assert!(
            stages_want_umi_cache(&[Stage::Dedup]),
            "a Dedup-only chain must enable the UMI-position cache"
        );
        // [Sort, Group] and runall's [Sort, Dedup] exercise the `.any()` finding its
        // trigger stage past the first position.
        assert!(
            stages_want_umi_cache(&[Stage::Sort, Stage::Group]),
            "Group anywhere in the chain must enable the UMI-position cache"
        );
        assert!(
            stages_want_umi_cache(&[Stage::Sort, Stage::Dedup]),
            "Dedup after a fused sort must enable the UMI-position cache"
        );
        assert!(
            !stages_want_umi_cache(&[Stage::Sort]),
            "a chain with neither Group nor Dedup must skip the UMI-position cache"
        );
        assert!(
            !stages_want_umi_cache(&[]),
            "an empty stage list must skip the UMI-position cache"
        );
    }

    /// Pin the drain-first scheduler-selection matrix that `add_group` and
    /// `add_dedup` drive through `grouping_stage_wants_drain_first`: a terminal
    /// `Group` or `Dedup` is drain-bound and opts into `DrainFirstScheduler`; a
    /// `Group` fused into a consensus stage (Intermediate) is production-bound and
    /// does not; and no other stage opts in through this gate (a sort source opts
    /// in separately, in `add_sort`). Exercised against the exact predicate both
    /// call sites use, so the deliberate Terminal-vs-Intermediate distinction
    /// cannot silently regress — scheduler choice never changes output records, so
    /// no functional/e2e test can catch a wrong selection.
    #[rstest::rstest]
    #[case::terminal_group(Stage::Group, StagePosition::Terminal, true)]
    #[case::intermediate_group(Stage::Group, StagePosition::Intermediate, false)]
    #[case::terminal_dedup(Stage::Dedup, StagePosition::Terminal, true)]
    #[case::intermediate_dedup(Stage::Dedup, StagePosition::Intermediate, false)]
    #[case::terminal_clip(Stage::Clip, StagePosition::Terminal, true)]
    #[case::intermediate_clip(Stage::Clip, StagePosition::Intermediate, false)]
    #[case::terminal_sort(Stage::Sort, StagePosition::Terminal, false)]
    #[case::terminal_simplex(Stage::Simplex, StagePosition::Terminal, false)]
    #[case::terminal_correct(Stage::Correct, StagePosition::Terminal, false)]
    fn grouping_stage_wants_drain_first_matrix(
        #[case] stage: Stage,
        #[case] position: StagePosition,
        #[case] expected: bool,
    ) {
        assert_eq!(
            grouping_stage_wants_drain_first(stage, position),
            expected,
            "{stage:?} at {position:?}: drain-first opt-in mismatch"
        );
    }

    /// The chain floor runall predicts, against hard-coded expectations for
    /// every stage combination that has one: a zipper's floor is 4, the
    /// subprocess aligner's is 4, the in-process aligner's is 1, and a chain
    /// with both takes the larger.
    #[rstest::rstest]
    #[case::sort_only(&[Stage::Sort], None, 1)]
    #[case::sort_group(&[Stage::Sort, Stage::Group], None, 1)]
    #[case::zipper_sort(&[Stage::Zipper, Stage::Sort], None, 4)]
    #[case::align_subprocess_sort(&[Stage::Extract, Stage::Align, Stage::Sort], Some(false), 4)]
    #[case::align_inproc_sort(&[Stage::Align, Stage::Sort], Some(true), 1)]
    #[case::align_subprocess_zipper_sort(&[Stage::Align, Stage::Zipper, Stage::Sort], Some(false), 4)]
    #[case::align_inproc_zipper_sort(&[Stage::Align, Stage::Zipper, Stage::Sort], Some(true), 4)]
    #[case::realign_subprocess(&[Stage::Realign], Some(false), 4)]
    #[case::realign_inproc(&[Stage::Realign], Some(true), 1)]
    fn chain_worker_floor_matches_the_stage_floors(
        #[case] stages: &[Stage],
        #[case] align_in_process: Option<bool>,
        #[case] expected: usize,
    ) {
        let align = align_in_process.map(|in_process| {
            let preset = in_process.then_some(crate::aligner::AlignerPreset::BwaMem3InProc);
            crate::pipeline::chains::options_bag::AlignOptions {
                aligner: crate::aligner::AlignerOptions {
                    preset,
                    command: preset.is_none().then(|| "bwa mem {ref} /dev/stdin".to_string()),
                    ..crate::aligner::AlignerOptions::default()
                },
                reference: std::path::PathBuf::from("ref.fa"),
                aligner_bin: None,
            }
        });
        assert_eq!(chain_worker_floor(stages, align.as_ref()), expected);
    }

    /// Pin `fold_align_wired_scheduling` against the values the two align
    /// backends report (`AlignWired::min_workers`/`prefers_drain_first`). The
    /// `subprocess_*` cases read `SubprocessBackend::MIN_WORKERS` /
    /// `PREFERS_DRAIN_FIRST` directly, so a change to those constants is seen
    /// here. The `in_process_*` cases use the literals `1`/`true`, because
    /// `InProcessBwaMem3Backend` does not exist in the default feature-off build
    /// this module compiles in; its constants are pinned to those same values,
    /// feature-gated, in `inproc::tests`. Neither needs a real aligner
    /// subprocess or a loaded bwa-mem3 index (`AlignBackend::wire()` needs one
    /// or the other, so it cannot run in this unit test).
    ///
    /// The `in_process_*` cases double as the `--threads 1` fusion smoke: a
    /// `min_workers` of 1 leaves the resolved floor at 1 (satisfying
    /// the `n_threads == 1` precondition of fgumi-pipeline-core's
    /// `should_fuse_single_thread`), while `subprocess_*` shows its
    /// floor of 4 always forecloses that path regardless of the requested thread
    /// count. Actually building the fused chain end-to-end needs a real backend
    /// (see above), so that is exercised by the env-gated real-index tests
    /// instead, not here.
    #[rstest::rstest]
    #[case::in_process_at_requested_threads_1_keeps_the_floor_at_1(
        1,
        1,
        true,
        None,
        false,
        Some(1),
        true
    )]
    #[case::in_process_at_requested_threads_8_raises_the_floor_to_8(
        8,
        1,
        true,
        None,
        false,
        Some(8),
        true
    )]
    #[case::subprocess_at_requested_threads_1_forces_the_floor_to_4(
        1,
        SubprocessBackend::MIN_WORKERS,
        SubprocessBackend::PREFERS_DRAIN_FIRST,
        None,
        false,
        Some(4),
        false
    )]
    #[case::subprocess_never_lowers_a_higher_existing_floor(
        1,
        SubprocessBackend::MIN_WORKERS,
        SubprocessBackend::PREFERS_DRAIN_FIRST,
        Some(6),
        false,
        Some(6),
        false
    )]
    #[case::higher_min_workers_raises_a_lower_existing_floor(
        1,
        8,
        true,
        Some(4),
        false,
        Some(8),
        true
    )]
    #[case::drain_first_is_sticky_once_set_by_an_earlier_stage(
        4,
        SubprocessBackend::MIN_WORKERS,
        SubprocessBackend::PREFERS_DRAIN_FIRST,
        None,
        true,
        Some(4),
        true
    )]
    fn fold_align_wired_scheduling_matrix(
        #[case] num_threads: usize,
        #[case] wired_min_workers: usize,
        #[case] wired_prefers_drain_first: bool,
        #[case] initial_override: Option<usize>,
        #[case] initial_drain_first: bool,
        #[case] expected_override: Option<usize>,
        #[case] expected_drain_first: bool,
    ) {
        let mut override_pipeline_threads = initial_override;
        let mut use_drain_first_scheduler = initial_drain_first;
        fold_align_wired_scheduling(
            num_threads,
            wired_min_workers,
            wired_prefers_drain_first,
            &mut override_pipeline_threads,
            &mut use_drain_first_scheduler,
        );
        assert_eq!(override_pipeline_threads, expected_override, "thread floor mismatch");
        assert_eq!(use_drain_first_scheduler, expected_drain_first, "drain-first flag mismatch");
    }

    /// Pin the hidden `--pool-scheduler` override resolution: `Auto` defers to
    /// the automatic per-chain decision, while `DrainFirst`/`ChainOrder` force
    /// their direction regardless of it. This is the A/B knob's whole contract,
    /// and it is invisible to output-comparing tests (the scheduler never changes
    /// records), so it is pinned directly against `resolve_use_drain_first`.
    #[rstest::rstest]
    #[case::auto_defers_to_true(PoolScheduler::Auto, true, true)]
    #[case::auto_defers_to_false(PoolScheduler::Auto, false, false)]
    #[case::force_drain_first_over_auto_off(PoolScheduler::DrainFirst, false, true)]
    #[case::force_drain_first_over_auto_on(PoolScheduler::DrainFirst, true, true)]
    #[case::force_chain_order_over_auto_on(PoolScheduler::ChainOrder, true, false)]
    #[case::force_chain_order_over_auto_off(PoolScheduler::ChainOrder, false, false)]
    fn resolve_use_drain_first_matrix(
        #[case] pool_override: PoolScheduler,
        #[case] auto_wants_drain_first: bool,
        #[case] expected: bool,
    ) {
        assert_eq!(
            resolve_use_drain_first(pool_override, auto_wants_drain_first),
            expected,
            "{pool_override:?} over auto={auto_wants_drain_first}: resolution mismatch"
        );
    }

    fn refill(base: WalkDirection, active: &[usize]) -> PoolSchedulerChoice {
        PoolSchedulerChoice::RefillDrain { base, active: active.to_vec() }
    }

    fn hint(requires_drain_first: bool) -> RefillHint {
        RefillHint::new(Arc::default(), (StepIdx(0), BranchIdx(0)), 1, requires_drain_first)
    }

    /// The installed scheduler's `Debug` names a refill source fed at the
    /// built pipeline's `SortSpillDecompress` step.
    fn assert_sort_refill_source_feeds_decompress(built: &BuiltPipeline) {
        let debug = format!("{:?}", built.config.scheduler);
        let names = built.pipeline.stats().snapshot().steps;
        let feed = names
            .iter()
            .position(|(name, _)| *name == "SortSpillDecompress")
            .expect("a sort chain has a SortSpillDecompress step");
        assert!(debug.contains(&format!("refill_through: {:?}", StepIdx(feed))), "{debug}");
    }

    /// Pin `choose_pool_scheduler`. `requires_drain_first` lists the chain's
    /// hints (`true` = the aligner's kind, `false` = the sort's kind). An
    /// aligner hint applies only under an automatic drain-first choice; a sort
    /// hint applies under either base, keeping the chain's own direction as the
    /// base; an explicit `--pool-scheduler` ignores every hint.
    #[rstest::rstest]
    #[case::auto_no_hints_drain(PoolScheduler::Auto, true, vec![], PoolSchedulerChoice::DrainFirst)]
    #[case::auto_no_hints_chain(PoolScheduler::Auto, false, vec![], PoolSchedulerChoice::ChainOrder)]
    #[case::auto_align_hint_drain(PoolScheduler::Auto, true, vec![true], refill(WalkDirection::Reverse, &[0]))]
    #[case::auto_align_hint_without_drain_is_dropped(
        PoolScheduler::Auto,
        false,
        vec![true],
        PoolSchedulerChoice::ChainOrder
    )]
    #[case::auto_sort_hint_drain(PoolScheduler::Auto, true, vec![false], refill(WalkDirection::Reverse, &[0]))]
    #[case::auto_sort_hint_chain_order_base(
        PoolScheduler::Auto,
        false,
        vec![false],
        refill(WalkDirection::Forward, &[0])
    )]
    #[case::auto_align_and_sort_drain(
        PoolScheduler::Auto,
        true,
        vec![true, false],
        refill(WalkDirection::Reverse, &[0, 1])
    )]
    #[case::auto_align_and_sort_chain(
        PoolScheduler::Auto,
        false,
        vec![true, false],
        refill(WalkDirection::Forward, &[1])
    )]
    #[case::override_drain_first_ignores_align_hint(
        PoolScheduler::DrainFirst,
        true,
        vec![true],
        PoolSchedulerChoice::DrainFirst
    )]
    #[case::override_drain_first_ignores_hints(
        PoolScheduler::DrainFirst,
        false,
        vec![false],
        PoolSchedulerChoice::DrainFirst
    )]
    #[case::override_chain_order_ignores_hints(
        PoolScheduler::ChainOrder,
        true,
        vec![true, false],
        PoolSchedulerChoice::ChainOrder
    )]
    fn choose_pool_scheduler_matrix(
        #[case] pool_override: PoolScheduler,
        #[case] auto_wants_drain_first: bool,
        #[case] requires_drain_first: Vec<bool>,
        #[case] expected: PoolSchedulerChoice,
    ) {
        let hints: Vec<(RefillHint, &'static str)> =
            requires_drain_first.iter().map(|&r| (hint(r), "x")).collect();
        assert_eq!(
            choose_pool_scheduler(pool_override, auto_wants_drain_first, &hints),
            expected,
            "{pool_override:?} over auto={auto_wants_drain_first}, hints={requires_drain_first:?}"
        );
    }

    /// A header-only input with one reference, as BAM or as SAM, in `dir`
    /// (building a chain reads only the header).
    fn header_only_input(dir: &std::path::Path, sam: bool) -> std::path::PathBuf {
        if sam {
            let path = dir.join("in.sam");
            std::fs::write(&path, "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n").unwrap();
            return path;
        }
        let path = dir.join("in.bam");
        let header = noodles::sam::Header::builder()
            .add_reference_sequence(
                bstr::BString::from("chr1"),
                noodles::sam::header::record::value::Map::<
                    noodles::sam::header::record::value::map::ReferenceSequence,
                >::new(std::num::NonZeroUsize::new(1000).unwrap()),
            )
            .build();
        fgumi_bam_io::create_raw_bam_writer(&path, &header, 1, 1).unwrap().finish().unwrap();
        path
    }

    /// The steps of the `group → simplex` chain with no side output, captured
    /// before stage tees existed, updated for the default half-mapped join.
    const GROUP_SIMPLEX_STEPS: &[&str] = &[
        "ReadBgzfBlocks",
        "BgzfDecompress",
        "FindBamBoundaries",
        "DecodeRecords",
        "GroupByPosition",
        "GroupAssign",
        "JoinHalfMapped",
        "GroupFinish",
        "MiAssignGroups",
        "TemplatesToMiGroups",
        "SimplexConsensus",
        "BgzfCompress",
        "WriteBgzfFile",
    ];

    /// The steps of the `group → simplex → filter` chain with no side output,
    /// captured before the consensus tee existed, updated for the default half-mapped join.
    const GROUP_SIMPLEX_FILTER_STEPS: &[&str] = &[
        "ReadBgzfBlocks",
        "BgzfDecompress",
        "FindBamBoundaries",
        "DecodeRecords",
        "GroupByPosition",
        "GroupAssign",
        "JoinHalfMapped",
        "GroupFinish",
        "MiAssignGroups",
        "TemplatesToMiGroups",
        "SimplexConsensus",
        "DecodeRecords",
        "AssembleTemplates",
        "FilterProcess",
        "BgzfCompress",
        "WriteBgzfFile",
    ];

    /// A header-only, template-coordinate-sorted BAM with one reference in
    /// `dir` (what a consensus or group chain checks before it builds).
    fn template_coordinate_input(dir: &std::path::Path) -> std::path::PathBuf {
        let path = dir.join("in.tc.bam");
        let header: Header =
            "@HD\tVN:1.6\tSO:unsorted\tGO:query\tSS:template-coordinate\n@SQ\tSN:chr1\tLN:1000\n"
                .parse()
                .unwrap();
        fgumi_bam_io::create_raw_bam_writer(&path, &header, 1, 1).unwrap().finish().unwrap();
        path
    }

    /// A template-coordinate sort chain over `stages` reading `input`, at
    /// `--threads 4`.
    fn sort_chain_spec(
        dir: &std::path::Path,
        input: std::path::PathBuf,
        stages: Vec<Stage>,
    ) -> ChainSpec {
        use crate::commands::common::{MaxTempFiles, MemoryLimit, MemoryReserve};
        use crate::commands::sort::{SortOptions, SortOrderArg};
        let mut spec = empty_spec(stages);
        spec.command_line = "fgumi <sort refill-hint test>".to_string();
        spec.source = SourceSpec::Bam(input);
        spec.sink = SinkSpec::Bam(dir.join("out.bam"));
        spec.threading = crate::commands::common::ThreadingOptions { threads: Some(4) };
        spec.stage_opts.sort = Some(SortOptions {
            order: SortOrderArg::TemplateCoordinate,
            key_types: None,
            max_memory: MemoryLimit::Fixed(64 * 1024 * 1024),
            memory_reserve: MemoryReserve::Auto,
            memory_per_thread: true,
            tmp_dirs: vec![dir.to_path_buf()],
            sort_threads: None,
            merge_threads: None,
            temp_compression: 1,
            temp_codec: fgumi_sort::SpillCodec::default(),
            max_temp_files: MaxTempFiles::Auto,
            sort_stats: false,
        });
        spec.stage_opts.group = Some(crate::commands::group::GroupOptions::default());
        spec
    }

    /// The sort's refill hint reaches the installed scheduler on every sort
    /// chain shape, fed at `SortSpillDecompress`, beside an aligner-kind hint
    /// when the chain has
    /// one (the in-process aligner is feature-gated, so a stand-in hint is
    /// added before the stages, where `add_align` would add it). The base
    /// direction is the chain's own: `Reverse` behind the BAM arena front
    /// (drain-first), `Forward` behind `SortBuffer` (a SAM source), where the
    /// aligner-kind hint does not apply.
    #[rstest::rstest]
    #[case::bam_arena_sort(false, vec![Stage::Sort], false, "Reverse", 1)]
    #[case::bam_arena_sort_then_group(false, vec![Stage::Sort, Stage::Group], false, "Reverse", 1)]
    #[case::bam_arena_sort_beside_an_aligner_hint(false, vec![Stage::Sort], true, "Reverse", 2)]
    #[case::sort_buffer_sort(true, vec![Stage::Sort], false, "Forward", 1)]
    #[case::sort_buffer_sort_beside_an_aligner_hint(true, vec![Stage::Sort], true, "Forward", 1)]
    fn sort_chains_carry_the_sort_refill_hint(
        #[case] sam: bool,
        #[case] stages: Vec<Stage>,
        #[case] aligner_hint: bool,
        #[case] base: &str,
        #[case] n_sources: usize,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), sam);
        let spec = sort_chain_spec(tmp.path(), input, stages);
        let mut chain = ChainBuilder::new(&spec).unwrap();
        if aligner_hint {
            chain.add_refill_hint(hint(true), "align").unwrap();
        }
        chain.add_source().unwrap();
        let last = spec.stages.len() - 1;
        for (i, &stage) in spec.stages.iter().enumerate() {
            let position =
                if i == last { StagePosition::Terminal } else { StagePosition::Intermediate };
            chain.add_stage(stage, position).unwrap();
        }
        chain.add_sink().unwrap();
        let built = chain.build().unwrap();

        assert_eq!(built.config.scheduler.name(), "refill-drain");
        let debug = format!("{:?}", built.config.scheduler);
        assert!(debug.contains(&format!("base: {base}")), "{debug}");
        assert_eq!(debug.matches("RefillSource {").count(), n_sources, "{debug}");
        assert_sort_refill_source_feeds_decompress(&built);
    }

    /// The bwa-mem3 indexed reference at `FGUMI_BWA_MEM3_TEST_REF` (the FASTA,
    /// with its index files and `.dict` beside it), or `None` to skip the test;
    /// a missing one fails instead when `FGUMI_BWA_MEM3_REQUIRE_TOOLS` is set (the
    /// e2e-parity CI job).
    #[cfg(feature = "aligner-bwa-mem3")]
    fn bwa_mem3_test_ref() -> Option<String> {
        let reference = std::env::var("FGUMI_BWA_MEM3_TEST_REF").ok();
        if reference.is_none() {
            assert!(
                std::env::var_os("FGUMI_BWA_MEM3_REQUIRE_TOOLS").is_none(),
                "FGUMI_BWA_MEM3_REQUIRE_TOOLS is set but FGUMI_BWA_MEM3_TEST_REF (a bwa-mem3 \
                 indexed reference) is not"
            );
            eprintln!("skipping: FGUMI_BWA_MEM3_TEST_REF not set");
        }
        reference
    }

    /// A real runall `[Align(inproc), Sort]` chain: the in-process aligner's
    /// `add_align` and the sort's `add_sort` each add their refill hint, and the
    /// installed `refill-drain` carries both (the stand-in-hint case of
    /// [`sort_chains_carry_the_sort_refill_hint`] built for real). Wiring the
    /// in-process backend loads a bwa-mem3 index, so this needs a prebuilt one
    /// at `FGUMI_BWA_MEM3_TEST_REF` (the FASTA, with its index files and
    /// `.dict` beside it); it skips when that is unset, unless
    /// `FGUMI_BWA_MEM3_REQUIRE_TOOLS` is set (the e2e-parity CI job).
    #[cfg(feature = "aligner-bwa-mem3")]
    #[test]
    fn runall_sort_chains_carry_the_sort_refill_hint() {
        let Some(reference) = bwa_mem3_test_ref() else {
            return;
        };
        let tmp = tempfile::tempdir().unwrap();
        // A header-only, queryname-sorted unmapped BAM (building reads only the
        // header).
        let input = tmp.path().join("unmapped.bam");
        let header: noodles::sam::Header = "@HD\tVN:1.6\tSO:queryname\n".parse().unwrap();
        fgumi_bam_io::create_raw_bam_writer(&input, &header, 1, 1).unwrap().finish().unwrap();
        let mut spec = sort_chain_spec(tmp.path(), input, vec![Stage::Align, Stage::Sort]);
        spec.stage_opts.aligner = Some(crate::pipeline::chains::options_bag::AlignOptions {
            aligner: crate::aligner::AlignerOptions {
                preset: Some(crate::aligner::AlignerPreset::BwaMem3InProc),
                ..crate::aligner::AlignerOptions::default()
            },
            reference: std::path::PathBuf::from(reference),
            aligner_bin: None,
        });
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        chain.add_stage(Stage::Align, StagePosition::Intermediate).unwrap();
        chain.add_stage(Stage::Sort, StagePosition::Terminal).unwrap();
        chain.add_sink().unwrap();
        let built = chain.build().unwrap();

        assert_eq!(built.config.scheduler.name(), "refill-drain");
        let debug = format!("{:?}", built.config.scheduler);
        assert_eq!(debug.matches("RefillSource {").count(), 2, "align + sort hints: {debug}");
        assert_sort_refill_source_feeds_decompress(&built);
    }

    /// A runall `--realign` chain with BOTH an in-process `Align` and an
    /// in-process `Realign` stage loads the bwa-mem3 index once: the realign
    /// backend reuses the align backend's `Arc` through the chain's
    /// `SharedIndex`, so the run never holds two copies. Gated like
    /// [`runall_sort_chains_carry_the_sort_refill_hint`] on a prebuilt index at
    /// `FGUMI_BWA_MEM3_TEST_REF`.
    #[cfg(feature = "aligner-bwa-mem3")]
    #[test]
    fn align_and_realign_share_one_inproc_index() {
        let Some(reference) = bwa_mem3_test_ref() else {
            return;
        };
        let tmp = tempfile::tempdir().unwrap();
        let input = tmp.path().join("unmapped.bam");
        let header: noodles::sam::Header = "@HD\tVN:1.6\tSO:queryname\n".parse().unwrap();
        fgumi_bam_io::create_raw_bam_writer(&input, &header, 1, 1).unwrap().finish().unwrap();
        // The shape `runall --start-from align --realign` builds; validated, so the
        // test cannot drift to a chain production rejects.
        let stages = vec![
            Stage::Align,
            Stage::Sort,
            Stage::Group,
            Stage::Simplex,
            Stage::Realign,
            Stage::Sort,
        ];
        let mut spec = sort_chain_spec(tmp.path(), input, stages.clone());
        spec.stage_opts.simplex = Some(crate::commands::simplex::SimplexOptions::default());
        let align = || crate::pipeline::chains::options_bag::AlignOptions {
            aligner: crate::aligner::AlignerOptions {
                preset: Some(crate::aligner::AlignerPreset::BwaMem3InProc),
                ..crate::aligner::AlignerOptions::default()
            },
            reference: std::path::PathBuf::from(&reference),
            aligner_bin: None,
        };
        spec.stage_opts.aligner = Some(align());
        spec.stage_opts.realign = Some(crate::commands::realign::RealignOptions {
            align: align(),
            xa_max_hits: None,
            xa_max_hits_option: "--xa-max-hits",
            in_memory_reference: false,
            keep_aligner_qc_fail: false,
        });
        crate::pipeline::chains::validate::validate_stage_progression(&spec)
            .expect("a chain runall builds");
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        let last = stages.len() - 1;
        for (i, stage) in stages.into_iter().enumerate() {
            let position =
                if i == last { StagePosition::Terminal } else { StagePosition::Intermediate };
            chain.add_stage(stage, position).unwrap();
            if stage == Stage::Align || stage == Stage::Realign {
                // Align loads the index; realign must reuse it.
                assert_eq!(chain.align_index.loads(), 1, "after {stage:?}");
            }
        }
        chain.add_sink().unwrap();
        chain.build().unwrap();
    }

    /// The merge of a queryname sort compares through the sort's own class
    /// table — the one phase 1 windowed every key against — in every order.
    #[rstest::rstest]
    fn sort_merge_shares_the_sort_class_table(
        #[values(
            crate::commands::sort::SortOrderArg::Queryname,
            crate::commands::sort::SortOrderArg::QuerynameNatural
        )]
        order: crate::commands::sort::SortOrderArg,
    ) {
        let (_, built, _tmp) = build_native_sort_in_order(
            order,
            vec![Stage::Sort],
            4,
            None,
            fgumi_bam_io::ReadStreams::Auto,
        );
        let (sort, merge) = &built.merge_class_tables[0];
        let merge = merge.as_ref().expect("SortMerge carries a class table");
        assert!(Arc::ptr_eq(sort, merge), "{order:?}: one table for the sort and its merge");
    }

    /// Consolidation merges queryname jobs against the sort's own class table,
    /// the one the final merge holds. Catches: a second table minted for the
    /// consolidation tail.
    #[test]
    fn consolidation_shares_the_sort_class_table() {
        let (_, _, _, built, _tmp) = build_sort_with(false, vec![Stage::Sort], |spec| {
            spec.threading = crate::commands::common::ThreadingOptions { threads: Some(4) };
            let sort = spec.stage_opts.sort.as_mut().unwrap();
            sort.order = crate::commands::sort::SortOrderArg::Queryname;
            sort.max_temp_files = crate::commands::common::MaxTempFiles::Fixed(2);
        });
        let c = built.consolidation_class_table.as_ref().expect("tail present");
        let (sort, m) = &built.merge_class_tables[0];
        let m = m.as_ref().expect("queryname merge");
        assert!(Arc::ptr_eq(c, m), "one class table for consolidation and the final merge");
        assert!(Arc::ptr_eq(c, sort));
    }

    /// The phased arms are the sort's own caps, shared by pointer. Catches: a
    /// second `PhaseCap` minted for consolidation (two counters for one phase).
    #[test]
    fn consolidation_supply_uses_the_sort_phase_caps() {
        let (_, _, _, built, _tmp) = build_sort_with(false, vec![Stage::Sort], |spec| {
            spec.threading = crate::commands::common::ThreadingOptions { threads: Some(8) };
            let sort = spec.stage_opts.sort.as_mut().unwrap();
            sort.sort_threads = Some(1);
            sort.merge_threads = Some(4);
        });
        let [c1, c2] = &built.sort_caps;
        let (c1, c2) = (c1.as_ref().unwrap(), c2.as_ref().unwrap());
        for step in ["PreadSpillSlices", "SortSpillDecompress", "SpillBlockCompressConsolidation"] {
            let arms: Vec<*const fgumi_pipeline_core::PhaseCap> = built
                .pipeline
                .phase_caps()
                .iter()
                .filter(|(n, _)| *n == step)
                .map(|(_, c)| std::ptr::from_ref(*c))
                .collect();
            assert_eq!(arms, [Arc::as_ptr(c1), Arc::as_ptr(c2)], "{step}");
        }
    }

    /// The step names strictly between `InflateToArena` and `SpillGather` in a
    /// rendered sort DAG: the order's in-memory sort front.
    fn front_steps(dag: &str) -> Vec<String> {
        let names: Vec<&str> = dag
            .lines()
            .filter_map(|l| l.trim_start().strip_prefix('[')?.split_once("] "))
            .filter_map(|(_, rest)| rest.split_whitespace().next())
            .collect();
        let at = |name: &str| names.iter().position(|n| *n == name).expect(name);
        names[at("InflateToArena") + 1..at("SpillGather")]
            .iter()
            .map(|n| (*n).to_string())
            .collect()
    }

    /// Build a sort chain over a header-only BGZF BAM at `threads`, with an
    /// optional `--sort-threads` and the given `--read-streams`; returns the
    /// `PreadInputSlices` clone count `add_source` sized the native path for
    /// and the built pipeline.
    fn build_native_sort(
        stages: Vec<Stage>,
        threads: usize,
        sort_threads: Option<usize>,
        read_streams: fgumi_bam_io::ReadStreams,
    ) -> (Option<usize>, crate::pipeline::chains::finalize::BuiltPipeline, tempfile::TempDir) {
        build_native_sort_in_order(
            crate::commands::sort::SortOrderArg::TemplateCoordinate,
            stages,
            threads,
            sort_threads,
            read_streams,
        )
    }

    /// [`build_native_sort`] in `order`.
    fn build_native_sort_in_order(
        order: crate::commands::sort::SortOrderArg,
        stages: Vec<Stage>,
        threads: usize,
        sort_threads: Option<usize>,
        read_streams: fgumi_bam_io::ReadStreams,
    ) -> (Option<usize>, crate::pipeline::chains::finalize::BuiltPipeline, tempfile::TempDir) {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), false);
        let mut spec = sort_chain_spec(tmp.path(), input, stages);
        spec.threading = crate::commands::common::ThreadingOptions { threads: Some(threads) };
        spec.read_streams = read_streams;
        spec.stage_opts.sort.as_mut().unwrap().sort_threads = sort_threads;
        spec.stage_opts.sort.as_mut().unwrap().order = order;
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        let last = spec.stages.len() - 1;
        for (i, &stage) in spec.stages.iter().enumerate() {
            let position =
                if i == last { StagePosition::Terminal } else { StagePosition::Intermediate };
            chain.add_stage(stage, position).unwrap();
        }
        chain.add_sink().unwrap();
        let eligible = chain.input_eligible_clones;
        (eligible, chain.build().unwrap(), tmp)
    }

    /// A sort chain over two header-only inputs declaring `@RG rg` with the given
    /// samples (so different samples make the second input's ID renamed), its
    /// DAG, step caps and the budget its arena front was given. Each is a BAM, or
    /// a SAM if its sample is given as `x.sam`.
    fn build_multi_input_sort(
        samples: [&str; 2],
        edit: impl FnOnce(&mut crate::commands::sort::SortOptions),
    ) -> (crate::pipeline::chains::finalize::BuiltPipeline, usize) {
        let tmp = tempfile::tempdir().unwrap();
        let paths = samples
            .iter()
            .enumerate()
            .map(|(i, sample)| {
                let (sample, sam) = match sample.strip_suffix(".sam") {
                    Some(sample) => (sample, true),
                    None => (*sample, false),
                };
                #[cfg(feature = "cram")]
                if let Some(sample) = sample.strip_suffix(".cram") {
                    let header = format!("@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg\tSM:{sample}\n");
                    let path = tmp.path().join(format!("in{i}.cram"));
                    let options =
                        fgumi_htslib::CramWriteOptions { no_ref: true, ..Default::default() };
                    let writer =
                        fgumi_htslib::CramWriter::create(&path, &header, &options).unwrap();
                    writer.seal().unwrap().1.finish().unwrap();
                    return path;
                }
                let header = format!("@SQ\tSN:chr1\tLN:1000\n@RG\tID:rg\tSM:{sample}\n");
                if sam {
                    let path = tmp.path().join(format!("in{i}.sam"));
                    std::fs::write(&path, header).unwrap();
                    return path;
                }
                let path = tmp.path().join(format!("in{i}.bam"));
                fgumi_bam_io::create_raw_bam_writer(&path, &header.parse().unwrap(), 1, 1)
                    .unwrap()
                    .finish()
                    .unwrap();
                path
            })
            .collect();
        let mut spec = sort_chain_spec(tmp.path(), std::path::PathBuf::new(), vec![Stage::Sort]);
        spec.source = SourceSpec::AlignmentFiles { paths };
        edit(spec.stage_opts.sort.as_mut().unwrap());
        let (built, settings) = step_settings::capture(|| {
            let mut chain = ChainBuilder::new(&spec).unwrap();
            chain.add_source().unwrap();
            chain.add_stage(Stage::Sort, StagePosition::Terminal).unwrap();
            chain.add_sink().unwrap();
            chain.build().unwrap()
        });
        let budget = settings
            .iter()
            .find_map(|line| line.strip_prefix("ReadBlocks: total="))
            .expect("an arena front")
            .parse()
            .unwrap();
        (built, budget)
    }

    /// A multi-input sort converts and renames on the pool when, and only when, an
    /// input is not BGZF or has IDs that clash, and pays for it out of the sort's
    /// budget. `x.sam` is an input of sample `x` in SAM.
    #[rstest::rstest]
    #[case::no_clash(["a", "a"], false)]
    #[case::clash(["a", "b"], true)]
    #[case::sam(["a", "a.sam"], true)]
    fn multi_input_sort_converts_on_the_pool(#[case] samples: [&str; 2], #[case] lane: bool) {
        let (source_steps, lane_memory): (&[&str], _) = if lane {
            let steps = &[
                "ReadInputChunks Serial",
                "DecodeInputs Parallel",
                "CutInputRecords Serial",
                "FrameRecords Parallel",
                "EmitSplicedBlocks Serial",
            ];
            (steps, 32 * 1024 * 1024)
        } else {
            (&["ReadBgzfBlocks Serial"], 0)
        };
        let (built, budget) = build_multi_input_sort(samples, |_| {});
        let dag = built.pipeline.dag_at(4);
        let steps: Vec<String> = dag
            .lines()
            .filter_map(|l| l.trim_start().strip_prefix('[')?.split_once("] "))
            .map(|(_, rest)| rest.split_whitespace().take(2).collect::<Vec<_>>().join(" "))
            .take_while(|step| !step.starts_with("ReadBlocks"))
            .collect();
        assert_eq!(steps, source_steps, "{dag}");
        // `sort_chain_spec`: 64 MiB for each of 4 threads.
        assert_eq!(budget, 4 * 64 * 1024 * 1024 - lane_memory);
    }

    /// The share of a large budget that converting takes is capped, higher if an
    /// input is CRAM.
    #[cfg(feature = "cram")]
    #[rstest::rstest]
    #[case::sam("a.sam", 64)]
    #[case::cram("a.cram", 512)]
    fn multi_input_sort_reserves_more_for_cram(#[case] second: &str, #[case] mebibytes: usize) {
        let (_, budget) = build_multi_input_sort(["a", second], |sort| {
            sort.max_memory = crate::commands::common::MemoryLimit::Fixed(2 << 30);
        });
        assert_eq!(budget, (4 * (2 << 30)) - (mebibytes << 20));
    }

    /// The convert and rename steps are sort ingest: `--sort-threads` caps them together
    /// with the rest of phase 1.
    #[test]
    fn input_lane_shares_the_phase1_cap() {
        let (built, _) = build_multi_input_sort(["a", "b"], |sort| sort.sort_threads = Some(2));
        let caps = built.pipeline.phase_caps();
        let cap = |step: &str| caps.iter().find(|(n, _)| *n == step).expect(step).1;
        for step in ["DecodeInputs", "FrameRecords"] {
            assert!(std::ptr::eq(cap(step), cap("InflateToArena")), "{step}: one phase-1 cap");
        }
    }

    /// The native input pread shares the SAME phase-1 cap as the phase-1 pool
    /// steps (pointer identity), sized from `--sort-threads`.
    #[test]
    fn native_input_shares_the_phase1_cap() {
        let (_, built, _tmp) =
            build_native_sort(vec![Stage::Sort], 16, Some(4), fgumi_bam_io::ReadStreams::Fixed(4));
        let caps = built.pipeline.phase_caps();
        let pread = caps.iter().find(|(n, _)| *n == "PreadInputSlices").expect("capped").1;
        let inflate = caps.iter().find(|(n, _)| *n == "InflateToArena").expect("capped").1;
        assert!(std::ptr::eq(pread, inflate), "one phase-1 cap");
        assert_eq!(pread.max(), 4);
    }

    /// The real template-coordinate sort chain (native input) at `--threads 16`
    /// has the steps, kinds and branch counts in the table below, and gates
    /// exactly the listed number of branches per step: every byte-bounded
    /// output branch, whatever the producer's kind. pipeline-core's
    /// `native_input_sort_topology` wake-plan fixture is written against the
    /// same table; this test pins names, kinds, branch counts and per-branch
    /// gating, not driver groups, pins or wiring.
    #[test]
    fn sort_chain_gating_matches_the_table() {
        // (name, kind, output branches, gated branches)
        const TABLE: [(&str, &str, usize, usize); 21] = [
            ("PlanInputReads", "Serial", 1, 1),
            ("PreadInputSlices", "Parallel", 1, 1),
            ("FrameBgzfBlocks", "Serial", 1, 1),
            ("ReadBlocks", "Detached", 1, 1),
            ("InflateToArena", "Parallel", 1, 1),
            ("FindTemplateBoundaries", "Detached", 1, 1),
            ("ExtractTemplateKeys", "Parallel", 1, 1),
            ("SortTemplateRun", "Detached", 1, 1),
            ("SpillGather", "Detached", 1, 1),
            ("SpillBlockCompress", "Parallel", 1, 1),
            ("SpillWrite", "Detached", 1, 1),
            ("SpillReadPlanner", "Serial", 3, 3),
            ("PreadSpillSlices", "Parallel", 1, 1),
            ("SortSpillDecompress", "Parallel", 0, 0),
            ("ConsolidateRuns", "Detached", 1, 1),
            ("SpillBlockCompressConsolidation", "Parallel", 1, 1),
            ("WriteConsolidatedRun", "Detached", 0, 0),
            ("SortMerge", "Detached", 2, 2),
            ("MergeWork", "Parallel", 0, 0),
            ("BgzfCompress", "Parallel", 1, 1),
            ("WriteBgzfFile", "Detached", 0, 0),
        ];
        let (_, built, _tmp) =
            build_native_sort(vec![Stage::Sort], 16, None, fgumi_bam_io::ReadStreams::Auto);
        let lines = built.pipeline.wake_lines_at(16);
        let names: Vec<&str> = lines.iter().map(|(n, _)| *n).collect();
        let want_names: Vec<&str> = TABLE.iter().map(|t| t.0).collect();
        assert_eq!(names, want_names, "the chain's steps, in order");
        // `[i] <name> <kind> sticky=… branches=N` header lines of the DAG.
        let dag = built.pipeline.dag_at(16);
        let headers: Vec<(String, usize)> = dag
            .lines()
            .filter(|l| l.trim_start().starts_with('['))
            .map(|l| {
                let mut words = l.split_whitespace().skip(2);
                let kind = words.next().expect("kind").to_string();
                let branches = l
                    .split_whitespace()
                    .find_map(|w| w.strip_prefix("branches="))
                    .and_then(|n| n.parse().ok())
                    .expect("branches=");
                (kind, branches)
            })
            .collect();
        assert_eq!(headers.len(), TABLE.len(), "{dag}");
        for (((name, kind, branches, gated), (_, line)), (got_kind, got_branches)) in
            TABLE.iter().zip(&lines).zip(&headers)
        {
            assert_eq!(got_kind, kind, "{name}: kind\n{dag}");
            assert_eq!(got_branches, branches, "{name}: branches\n{dag}");
            assert_eq!(line.matches("[gated]").count(), *gated, "{name}: {line}");
        }
    }

    /// No `--sort-threads` → no phase-1 cap anywhere, including the input pread
    /// (no `cap=` token on its dag line).
    #[test]
    fn unset_sort_threads_leaves_the_input_pread_uncapped() {
        let (_, built, _tmp) =
            build_native_sort(vec![Stage::Sort], 16, None, fgumi_bam_io::ReadStreams::Fixed(4));
        let dag = built.pipeline.dag();
        let line = dag.lines().find(|l| l.contains("PreadInputSlices")).expect("native path");
        assert!(!line.contains("cap="), "{line}");
        assert!(built.pipeline.phase_caps().is_empty(), "no caps without explicit flags");
    }

    /// Slices per fill are bounded by the `ExcludeReader` hosts within the
    /// phase-1 count.
    #[rstest::rstest]
    #[case::cap_binds(16, Some(4), 4)]
    #[case::pool_minus_reader(8, None, 7)]
    #[case::two_threads(2, None, 1)]
    #[case::one_thread(1, None, 1)]
    fn native_input_eligible_clones_match_the_pool(
        #[case] threads: usize,
        #[case] sort_threads: Option<usize>,
        #[case] want: usize,
    ) {
        let (eligible, _built, _tmp) = build_native_sort(
            vec![Stage::Sort],
            threads,
            sort_threads,
            fgumi_bam_io::ReadStreams::Auto,
        );
        assert_eq!(eligible, Some(want));
    }

    /// The read buffer comes out of the sort's budget only while it leaves some
    /// of that budget: a buffer as large as the budget (or larger) is rejected
    /// rather than leaving the sort a zero budget while the buffer still
    /// allocates its full size.
    #[rstest::rstest]
    #[case::no_buffer(64 << 20, 0, Some(64 << 20))]
    #[case::quarter(64 << 20, 16 << 20, Some(48 << 20))]
    #[case::one_byte_left(64 << 20, (64 << 20) - 1, Some(1))]
    #[case::equal_to_budget(64 << 20, 64 << 20, None)]
    #[case::above_budget(64 << 20, 1 << 40, None)]
    fn sort_budget_net_of_read_buffer_rejects_a_buffer_that_takes_it_all(
        #[case] max_memory: usize,
        #[case] read_buffer: usize,
        #[case] expected: Option<usize>,
    ) {
        let got = sort_budget_net_of_read_buffer(max_memory, read_buffer);
        if let Some(want) = expected {
            assert_eq!(got.unwrap(), want);
        } else {
            let err = got.unwrap_err().to_string();
            assert!(err.contains("read buffer"), "{err}");
        }
    }

    /// The half-mapped join takes a quarter of `--max-memory`; the queues get the rest, so the two
    /// never exceed the total.
    #[rstest::rstest]
    #[case::gib(1 << 30, 1 << 28, (1 << 30) - (1 << 28))]
    #[case::odd_total(7, 1, 6)]
    #[case::zero(0, 0, 0)]
    fn half_mapped_budgets_sum_to_max_memory(
        #[case] total: u64,
        #[case] join: u64,
        #[case] queues: u64,
    ) {
        let budgets = half_mapped_budgets(total);
        assert_eq!(budgets, HalfMappedBudgets { join, queues });
        assert_eq!(budgets.join + budgets.queues, total);
    }

    /// A built `[stage]` chain's queue budget: the whole resolved `--max-memory` unless the
    /// half-mapped join (group or dedup) holds a quarter of it.
    #[rstest::rstest]
    #[case::group_opts_out(Stage::Group, false, 1 << 30)]
    #[case::group_join(Stage::Group, true, (1 << 30) - (1 << 28))]
    #[case::dedup_opts_out(Stage::Dedup, false, 1 << 30)]
    #[case::dedup_join(Stage::Dedup, true, (1 << 30) - (1 << 28))]
    fn half_mapped_join_takes_its_share_out_of_the_queue_budget(
        #[case] stage: Stage,
        #[case] join: bool,
        #[case] queues: u64,
    ) {
        use crate::commands::common::{MemoryLimit, QueueMemoryOptions};
        let tmp = tempfile::tempdir().unwrap();
        let input = tmp.path().join("in.bam");
        let header = fgumi_sam::header_as_template_coordinate(
            &noodles::sam::Header::builder()
                .add_reference_sequence(
                    bstr::BString::from("chr1"),
                    noodles::sam::header::record::value::Map::<
                        noodles::sam::header::record::value::map::ReferenceSequence,
                    >::new(std::num::NonZeroUsize::new(1000).unwrap()),
                )
                .build(),
        );
        fgumi_bam_io::create_raw_bam_writer(&input, &header, 1, 1).unwrap().finish().unwrap();
        let mut spec = half_mapped_spec(&[stage], join, false, SortOrderArg::TemplateCoordinate);
        spec.stage_opts.sort = None;
        spec.source = SourceSpec::Bam(input);
        spec.sink = SinkSpec::Bam(tmp.path().join("out.bam"));
        spec.command_line = "fgumi <half-mapped queue budget test>".to_string();
        spec.threading = crate::commands::common::ThreadingOptions { threads: Some(2) };
        spec.queue_memory = QueueMemoryOptions {
            max_memory: MemoryLimit::Fixed(1 << 30),
            memory_per_thread: false,
            ..QueueMemoryOptions::default()
        };
        let built = crate::pipeline::chains::build_for(spec).unwrap();
        assert_eq!(built.config.queue_memory_total, Some(queues));
    }

    /// A spec over `stages` whose group stage (if listed) joins half-mapped templates iff `join`
    /// (else has `--no-half-mapped-join`), whose dedup stage (if listed) marks half-mapped copies
    /// iff `join` (else has `--no-half-mapped-join`), whose zipper options have `--skip-tc-tags`
    /// iff `skip_tc`, and whose sort sorts by `order`.
    fn half_mapped_spec(
        stages: &[Stage],
        join: bool,
        skip_tc: bool,
        order: SortOrderArg,
    ) -> ChainSpec {
        use clap::Parser as _;
        let mut spec = empty_spec(stages.to_vec());
        spec.stage_opts.zipper = Some(crate::commands::zipper::ZipperOptions {
            skip_tc_tags: skip_tc,
            ..Default::default()
        });
        spec.stage_opts.sort =
            Some(crate::commands::sort::SortOptions { order, ..Default::default() });
        if stages.contains(&Stage::Group) {
            spec.stage_opts.group = Some(crate::commands::group::GroupOptions {
                no_half_mapped_join: !join,
                ..Default::default()
            });
        }
        if stages.contains(&Stage::Dedup) {
            let mut dedup = crate::commands::dedup::MarkDuplicates::try_parse_from([
                "dedup", "-i", "in.bam", "-o", "out.bam",
            ])
            .unwrap()
            .opts;
            dedup.no_half_mapped_join = !join;
            spec.stage_opts.dedup = Some(dedup);
        }
        spec
    }

    /// A chain's zipper merge (a `Zipper` stage or a fused `Align`'s) stamps half-mapped templates
    /// "first" by default, unless `--zipper::skip-tc-tags`, `--zipper::no-half-mapped-join` or
    /// `--group::no-half-mapped-join` or `--dedup::no-half-mapped-join` turns the stamping off. A
    /// chain without a group or dedup stage stamps.
    #[rstest::rstest]
    #[case::align_group_join(&[Stage::Align, Stage::Sort, Stage::Group], true, false, false, true)]
    #[case::zipper_group_join(
        &[Stage::Zipper, Stage::Sort, Stage::Group], true, false, false, true,
    )]
    #[case::align_group_opts_out(
        &[Stage::Align, Stage::Sort, Stage::Group], false, false, false, false,
    )]
    #[case::zipper_group_opts_out(
        &[Stage::Zipper, Stage::Sort, Stage::Group], false, false, false, false,
    )]
    #[case::align_dedup_join(&[Stage::Align, Stage::Sort, Stage::Dedup], true, false, false, true)]
    #[case::dedup_opts_out(&[Stage::Zipper, Stage::Sort, Stage::Dedup], false, false, false, false)]
    #[case::align_dedup_opts_out(
        &[Stage::Align, Stage::Sort, Stage::Dedup], false, false, false, false,
    )]
    #[case::no_group_stage(&[Stage::Zipper, Stage::Sort], true, false, false, true)]
    #[case::skip_tc_tags(&[Stage::Align, Stage::Sort, Stage::Group], true, true, false, false)]
    #[case::zipper_opts_out(&[Stage::Align, Stage::Sort, Stage::Group], true, false, true, false)]
    fn chain_zipper_options_stamp_unless_zipper_opts_out(
        #[case] stages: &[Stage],
        #[case] join: bool,
        #[case] skip_tc: bool,
        #[case] opt_out: bool,
        #[case] stamps: bool,
    ) {
        let mut spec = half_mapped_spec(stages, join, skip_tc, SortOrderArg::TemplateCoordinate);
        spec.stage_opts.zipper.as_mut().expect("zipper options").no_half_mapped_join = opt_out;
        let builder = chain_builder_for_stages(&spec);
        let rules = builder.chain_zipper_options().merge_rules().expect("merge rules");
        assert_eq!(rules.tc_stamping == crate::template::TcStamping::SortFirst, stamps);
    }

    /// Only a streamed BAM/SAM source is read through the read buffer, so only
    /// then does `add_sort` take it out of the sort's budget: a regular file, a
    /// buffer of zero and a non-BAM/SAM source all get `0`.
    #[rstest::rstest]
    #[case::regular_file(None, 1 << 20, 0)]
    #[case::stream(Some("/dev/null"), 1 << 20, 1 << 20)]
    #[case::stream_buffer_off(Some("/dev/null"), 0, 0)]
    fn source_read_buffer_applies_to_a_streamed_bam_only(
        #[case] path: Option<&str>,
        #[case] read_buffer: usize,
        #[case] expected: usize,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let input = path.map_or_else(|| header_only_input(tmp.path(), false), Into::into);
        let mut spec = empty_spec(vec![Stage::Sort]);
        spec.read_buffer = read_buffer;
        spec.source = SourceSpec::Bam(input.clone());
        assert_eq!(ChainBuilder::source_read_buffer(&spec), expected);
        spec.source = SourceSpec::Sam(input.clone());
        assert_eq!(ChainBuilder::source_read_buffer(&spec), expected);
        spec.source = SourceSpec::Fastqs { paths: vec![input], read_structures: Vec::new() };
        assert_eq!(ChainBuilder::source_read_buffer(&spec), 0, "a FASTQ source is never buffered");
    }

    /// The native input's header comes from the same open file its body is
    /// read from: replacing the path between the native-input decision and
    /// the header parse (an atomic rename by an upstream writer) cannot pair
    /// one file's header with another's body.
    #[test]
    fn native_input_header_comes_from_the_file_the_body_is_read_from() {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), false);
        let mut spec = sort_chain_spec(tmp.path(), input.clone(), vec![Stage::Sort]);
        spec.read_streams = fgumi_bam_io::ReadStreams::Auto;
        let native = ChainBuilder::native_input_path(&spec).expect("a regular BGZF file");
        let other = tmp.path().join("other.bam");
        let header = noodles::sam::Header::builder()
            .add_reference_sequence(
                bstr::BString::from("chrX"),
                noodles::sam::header::record::value::Map::<
                    noodles::sam::header::record::value::map::ReferenceSequence,
                >::new(std::num::NonZeroUsize::new(5).unwrap()),
            )
            .build();
        fgumi_bam_io::create_raw_bam_writer(&other, &header, 1, 1).unwrap().finish().unwrap();
        std::fs::rename(&other, &input).unwrap();
        let (got, _) = ChainBuilder::open_source(&spec, Some(&native), 0).unwrap();
        let names: Vec<_> = got.reference_sequences().keys().cloned().collect();
        assert_eq!(names, vec![bstr::BString::from("chr1")], "the header of the file opened");
    }

    /// The builder sizes the input slices by its own `ExcludeReader`
    /// prediction; it must equal the built pipeline's real placement plan for
    /// `PreadInputSlices` (within the phase-1 count), so a change in where the
    /// runtime puts the reader cannot silently mis-size the reads.
    #[rstest::rstest]
    #[case::cap_binds(16, Some(4))]
    #[case::pool_minus_reader(8, None)]
    #[case::two_threads(2, None)]
    #[case::one_thread(1, None)]
    fn native_input_eligible_clones_match_the_planned_placement(
        #[case] threads: usize,
        #[case] sort_threads: Option<usize>,
    ) {
        let (eligible, built, _tmp) = build_native_sort(
            vec![Stage::Sort],
            threads,
            sort_threads,
            fgumi_bam_io::ReadStreams::Auto,
        );
        let planned = built.pipeline.planned_clone_counts(built.config.threads);
        let clones = planned
            .iter()
            .find(|(n, _)| *n == "PreadInputSlices")
            .map(|&(_, c)| c)
            .expect("native path");
        let phase1 = sort_threads.unwrap_or(clones);
        assert_eq!(eligible, Some(clones.min(phase1)), "{planned:?}");
    }

    /// The builder sizes spill slices by its own `AllWorkers` prediction; it
    /// must equal the built pipeline's real placement plan for
    /// `PreadSpillSlices` (within the phase-2 count).
    #[rstest::rstest]
    #[case::cap_binds(16, Some(4))]
    #[case::whole_pool(8, None)]
    #[case::one_thread(1, None)]
    fn spill_eligible_clones_match_the_planned_placement(
        #[case] threads: usize,
        #[case] merge_threads: Option<usize>,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), false);
        let mut spec = sort_chain_spec(tmp.path(), input, vec![Stage::Sort]);
        spec.threading = crate::commands::common::ThreadingOptions { threads: Some(threads) };
        spec.stage_opts.sort.as_mut().unwrap().merge_threads = merge_threads;
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        chain.add_stage(Stage::Sort, StagePosition::Terminal).unwrap();
        chain.add_sink().unwrap();
        let eligible = chain.spill_eligible_clones.expect("add_sort ran");
        let built = chain.build().unwrap();
        let planned = built.pipeline.planned_clone_counts(built.config.threads);
        let clones = planned
            .iter()
            .find(|(n, _)| *n == "PreadSpillSlices")
            .map(|&(_, c)| c)
            .expect("the spill reads");
        assert_eq!(eligible, clones.min(merge_threads.unwrap_or(clones)), "{planned:?}");
    }

    /// Only a sort that can merge by range indexes its spill runs (and so
    /// writes index footers): with an unindexable spill codec the main and
    /// the consolidation compressors index nothing (both follow the one
    /// gate, `RangeEligibility::can_range`), so the runs are those of the
    /// unindexed configuration. Any phase-2 width can range. (Forced serial shares the gate; the
    /// environment variable cannot be set safely in a unit test.)
    /// Columns: threads, spill codec, expected flag.
    #[rstest::rstest]
    #[case::eligible(8, fgumi_sort::SpillCodec::Zstd, true)]
    #[case::one_thread(1, fgumi_sort::SpillCodec::Zstd, true)]
    #[case::two_threads(2, fgumi_sort::SpillCodec::Zstd, true)]
    #[case::bgzf(8, fgumi_sort::SpillCodec::Bgzf, false)]
    fn spill_runs_are_indexed_only_when_the_merge_can_range(
        #[case] threads: usize,
        #[case] codec: fgumi_sort::SpillCodec,
        #[case] expected: bool,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), false);
        let mut spec = sort_chain_spec(tmp.path(), input, vec![Stage::Sort]);
        spec.threading = crate::commands::common::ThreadingOptions { threads: Some(threads) };
        spec.stage_opts.sort.as_mut().unwrap().temp_codec = codec;
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        chain.add_stage(Stage::Sort, StagePosition::Terminal).unwrap();
        assert_eq!(chain.spill_run_index, Some(expected));
    }

    /// A BAM template-coordinate sort runs on the split arena front at every
    /// thread count: exactly the three split steps sit between `InflateToArena`
    /// and `SpillGather`.
    #[rstest::rstest]
    fn template_sort_dag_has_the_split_front(#[values(1usize, 16)] threads: usize) {
        let (_, built, _tmp) =
            build_native_sort(vec![Stage::Sort], threads, None, fgumi_bam_io::ReadStreams::Auto);
        let dag = built.pipeline.dag_at(threads);
        assert_eq!(
            front_steps(&dag),
            ["FindTemplateBoundaries", "ExtractTemplateKeys", "SortTemplateRun"],
            "t{threads}:\n{dag}"
        );
    }

    /// Every order's BAM sort runs on the split arena front: exactly three
    /// steps — boundaries, key extraction, run sort — between `InflateToArena`
    /// and `SpillGather`, with no single-step front.
    #[rstest::rstest]
    fn every_order_builds_the_split_front(
        #[values(
            crate::commands::sort::SortOrderArg::Coordinate,
            crate::commands::sort::SortOrderArg::Queryname,
            crate::commands::sort::SortOrderArg::QuerynameNatural,
            crate::commands::sort::SortOrderArg::TemplateCoordinate
        )]
        order: crate::commands::sort::SortOrderArg,
    ) {
        let (_, built, _tmp) = build_native_sort_in_order(
            order,
            vec![Stage::Sort],
            4,
            None,
            fgumi_bam_io::ReadStreams::Auto,
        );
        let dag = built.pipeline.dag_at(4);
        let front = front_steps(&dag);
        assert_eq!(front.len(), 3, "{order:?}:\n{dag}");
        assert!(front[0].starts_with("Find") && front[0].ends_with("Boundaries"), "{front:?}");
        assert!(front[1].starts_with("Extract") && front[1].ends_with("Keys"), "{front:?}");
        assert!(front[2].starts_with("Sort") && front[2].ends_with("Run"), "{front:?}");
    }

    /// The coordinate split front's three steps.
    #[test]
    fn coordinate_sort_dag_has_the_split_front() {
        let (_, built, _tmp) = build_native_sort_in_order(
            crate::commands::sort::SortOrderArg::Coordinate,
            vec![Stage::Sort],
            4,
            None,
            fgumi_bam_io::ReadStreams::Auto,
        );
        let dag = built.pipeline.dag_at(4);
        assert_eq!(
            front_steps(&dag),
            ["FindCoordinateBoundaries", "ExtractCoordinateKeys", "SortCoordinateRun"],
            "{dag}"
        );
    }

    /// A BAM queryname sort, lexicographic or natural, runs on the split arena
    /// front: exactly the three queryname split steps.
    /// Under an explicit `--sort-threads` the extraction carries the phase-1 cap.
    #[rstest::rstest]
    fn queryname_sort_dag_has_the_split_front(
        #[values(
            crate::commands::sort::SortOrderArg::Queryname,
            crate::commands::sort::SortOrderArg::QuerynameNatural
        )]
        order: crate::commands::sort::SortOrderArg,
        #[values(1usize, 16)] threads: usize,
    ) {
        let (_, built, _tmp) = build_native_sort_in_order(
            order,
            vec![Stage::Sort],
            threads,
            Some(threads.min(4)),
            fgumi_bam_io::ReadStreams::Auto,
        );
        let dag = built.pipeline.dag_at(threads);
        assert_eq!(
            front_steps(&dag),
            ["FindQuerynameBoundaries", "ExtractQuerynameKeys", "SortQuerynameRun"],
            "{order:?} t{threads}:\n{dag}"
        );
        let line = dag.lines().find(|l| l.contains("] ExtractQuerynameKeys")).expect("split");
        let cap = format!("cap=sort-phase1({})", threads.min(4));
        assert!(line.contains(&cap), "{line}");
    }

    /// The extraction step carries the phase-1 cap only for an explicit
    /// `--sort-threads` (clamped to `--threads`), and no `cap=` token otherwise.
    #[rstest::rstest]
    #[case::explicit(Some(4), Some("cap=sort-phase1(4)"))]
    #[case::clamped(Some(32), Some("cap=sort-phase1(16)"))]
    #[case::unset(None, None)]
    fn extract_keys_carries_the_explicit_phase1_cap(
        #[case] sort_threads: Option<usize>,
        #[case] token: Option<&str>,
    ) {
        let (_, built, _tmp) =
            build_native_sort(vec![Stage::Sort], 16, sort_threads, fgumi_bam_io::ReadStreams::Auto);
        let dag = built.pipeline.dag();
        let line = dag.lines().find(|l| l.contains("] ExtractTemplateKeys")).expect("split front");
        match token {
            Some(t) => assert!(line.contains(t), "{line}"),
            None => assert!(!line.contains("cap="), "{line}"),
        }
    }

    /// At one thread the reader worker is the only pool worker, so the
    /// extraction clone is hosted on its producer's driver, `sort-coord`.
    #[test]
    fn t1_extraction_is_hosted_on_the_coord_driver() {
        let (_, built, _tmp) =
            build_native_sort(vec![Stage::Sort], 1, None, fgumi_bam_io::ReadStreams::Auto);
        let dag = built.pipeline.dag_at(1);
        let line = dag.lines().find(|l| l.contains("] ExtractTemplateKeys")).expect("split front");
        assert!(line.ends_with(" placement=ExcludeReader host=driver(sort-coord)"), "{line}");
    }

    /// With `--sort-threads 4`, inflate, key extraction, spill compression and
    /// the run sort all hold the one phase-1 cap.
    #[test]
    fn the_split_front_shares_the_phase1_cap() {
        let (_, built, _tmp) =
            build_native_sort(vec![Stage::Sort], 16, Some(4), fgumi_bam_io::ReadStreams::Auto);
        let caps = built.pipeline.phase_caps();
        let cap_of = |name: &str| caps.iter().find(|(n, _)| *n == name).expect(name).1;
        let inflate = cap_of("InflateToArena");
        for name in ["ExtractTemplateKeys", "SpillBlockCompress", "SortTemplateRun"] {
            assert!(std::ptr::eq(cap_of(name), inflate), "{name} shares the phase-1 cap");
        }
    }

    /// Unset `--sort-threads`: no phase cap on any step, so the run sort
    /// reserves nothing.
    #[test]
    fn unset_sort_threads_means_no_cap_and_no_reservation() {
        let (_, built, _tmp) =
            build_native_sort(vec![Stage::Sort], 8, None, fgumi_bam_io::ReadStreams::Auto);
        assert!(built.pipeline.phase_caps().is_empty(), "no caps without an explicit flag");
        assert!(!built.pipeline.dag().contains("cap="), "no cap tokens");
    }

    /// A BAM sort chain keeps downstream-first dispatch with the sort's refill
    /// hint: the refill-drain scheduler under the automatic choice.
    #[test]
    fn bam_sort_chain_uses_the_refill_drain_scheduler() {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), false);
        let spec = sort_chain_spec(tmp.path(), input, vec![Stage::Sort]);
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        chain.add_stage(Stage::Sort, StagePosition::Terminal).unwrap();
        assert!(chain.use_drain_first_scheduler, "the arena front opts into drain-first");
        assert!(
            matches!(
                choose_pool_scheduler(
                    crate::commands::common::PoolScheduler::Auto,
                    chain.use_drain_first_scheduler,
                    &chain.refill_hints,
                ),
                PoolSchedulerChoice::RefillDrain { .. }
            ),
            "the refill-drain scheduler"
        );
    }

    /// A runall chain whose first stage sorts a BAM uses the split front too.
    #[test]
    fn runall_sort_first_bam_uses_the_split_front() {
        let (_, built, _tmp) = build_native_sort(
            vec![Stage::Sort, Stage::Group],
            4,
            None,
            fgumi_bam_io::ReadStreams::Fixed(1),
        );
        let dag = built.pipeline.dag();
        assert_eq!(
            front_steps(&dag),
            ["FindTemplateBoundaries", "ExtractTemplateKeys", "SortTemplateRun"],
            "{dag}"
        );
    }

    /// `FGUMI_SORT_SERIAL_MERGE` forces the serial merge only when set to `"1"`.
    #[rstest::rstest]
    #[case::one(Some("1"), true)]
    #[case::zero(Some("0"), false)]
    #[case::other(Some("yes"), false)]
    #[case::unset(None, false)]
    fn serial_merge_override(#[case] value: Option<&str>, #[case] expected: bool) {
        assert_eq!(serial_merge_from_env(value), expected);
    }

    /// `FGUMI_SORT_EXTRACT_ALL_WORKERS=1` puts key extraction on every worker,
    /// the reader's included; any other value, or none, keeps it off the reader
    /// worker — which is what the default chain shows.
    #[test]
    fn extract_placement_override_is_honoured() {
        use fgumi_pipeline_core::PoolPlacement;
        assert_eq!(extract_placement_from_env(Some("1")), PoolPlacement::AllWorkers);
        assert_eq!(extract_placement_from_env(Some("0")), PoolPlacement::ExcludeReader);
        assert_eq!(extract_placement_from_env(None), PoolPlacement::ExcludeReader);
        let (_, built, _tmp) =
            build_native_sort(vec![Stage::Sort], 4, None, fgumi_bam_io::ReadStreams::Auto);
        let dag = built.pipeline.dag_at(4);
        let line = dag.lines().find(|l| l.contains("] ExtractTemplateKeys")).expect("split front");
        assert!(line.contains("placement=ExcludeReader"), "{line}");
    }

    /// The native input path is taken exactly when `--read-streams` asks for
    /// concurrency: runall pins `Fixed(1)` on every chain (its `ChainSpec`), so a
    /// runall `sort → group` chain keeps `ReadBgzfBlocks`, while the same chain
    /// at `auto` reads natively.
    #[rstest::rstest]
    #[case::runall_pin(fgumi_bam_io::ReadStreams::Fixed(1), false)]
    #[case::auto(fgumi_bam_io::ReadStreams::Auto, true)]
    fn runall_never_takes_the_native_input_path(
        #[case] read_streams: fgumi_bam_io::ReadStreams,
        #[case] native: bool,
    ) {
        let (eligible, built, _tmp) =
            build_native_sort(vec![Stage::Sort, Stage::Group], 4, None, read_streams);
        let dag = built.pipeline.dag();
        assert_eq!(dag.contains("PlanInputReads"), native, "{dag}");
        assert_eq!(dag.contains("ReadBgzfBlocks"), !native, "{dag}");
        assert_eq!(eligible.is_some(), native);
    }

    /// Build a template-coordinate sort chain over a header-only input (SAM
    /// when `sam`) after `edit` adjusts its spec; returns the chain's spill
    /// read-stream policy, its input read-stream policy, the spill planner's
    /// outstanding-slice cap, and the built pipeline.
    #[allow(clippy::type_complexity)]
    fn build_sort_with(
        sam: bool,
        stages: Vec<Stage>,
        edit: impl FnOnce(&mut ChainSpec),
    ) -> (
        Arc<fgumi_bam_io::pread::ReadStreamsPolicy>,
        Option<Arc<fgumi_bam_io::pread::ReadStreamsPolicy>>,
        u32,
        crate::pipeline::chains::finalize::BuiltPipeline,
        tempfile::TempDir,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), sam);
        let mut spec = sort_chain_spec(tmp.path(), input, stages);
        edit(&mut spec);
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        let last = spec.stages.len() - 1;
        for (i, &stage) in spec.stages.iter().enumerate() {
            let position =
                if i == last { StagePosition::Terminal } else { StagePosition::Intermediate };
            chain.add_stage(stage, position).unwrap();
        }
        chain.add_sink().unwrap();
        let spill = chain.spill_read_streams.clone().expect("add_sort ran");
        let input_policy = chain.read_streams_policy.clone();
        let slices = chain.spill_inflight_slices.expect("add_sort ran");
        (spill, input_policy, slices, chain.build().unwrap(), tmp)
    }

    /// Everything about a built sort chain that the sort-sink refactor must not
    /// change, as one string: the pool size, the installed scheduler, each
    /// refill hint (owner, the step and branch it is fed through, whether it
    /// needs drain-first dispatch) in registration order, each `Detached` step
    /// with its driver label, the settings the sort and output-writer steps
    /// were built with ([`step_settings`]) in construction order, then
    /// `Pipeline::dag_at` at the pool size.
    fn sort_graph(
        hints: &[(RefillHint, &'static str)],
        built: &BuiltPipeline,
        settings: &[String],
    ) -> String {
        use std::fmt::Write as _;
        let names = built.pipeline.stats().snapshot().steps;
        let mut s = String::new();
        let _ = writeln!(s, "threads: {}", built.config.threads);
        let _ = writeln!(s, "scheduler: {}", built.config.scheduler.name());
        for (hint, owner) in hints {
            let source = &hint.source;
            let _ = writeln!(
                s,
                "refill: {owner} through [{}] {} branch {} requires_drain_first={}",
                source.refill_through.0,
                names[source.refill_through.0].0,
                source.refill_branch.0,
                hint.requires_drain_first
            );
        }
        for (step, label) in built.pipeline.detached_drivers() {
            let _ = writeln!(s, "detached: {step} on {label}");
        }
        for line in settings {
            let _ = writeln!(s, "settings: {line}");
        }
        s.push_str(&built.pipeline.dag_at(built.config.threads));
        s
    }

    /// A sort chain's graph ([`sort_graph`]) over a header-only input (SAM when
    /// `sam`), after `edit` adjusts the spec ([`sort_chain_spec`] at
    /// `--threads 4`, output compression level 5) and `wire` adds the stages and the sink to the chain
    /// (after `add_source`).
    fn sort_graph_of(
        sam: bool,
        stages: Vec<Stage>,
        edit: impl FnOnce(&mut ChainSpec, &std::path::Path),
        wire: impl FnOnce(&mut ChainBuilder<'_>),
    ) -> String {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), sam);
        let mut spec = sort_chain_spec(tmp.path(), input, stages);
        // An output level apart from the spill level (1), so the settings
        // lines tell the two apart.
        spec.compression.compression_level = 5;
        edit(&mut spec, tmp.path());
        let ((hints, built), settings) = step_settings::capture(|| {
            let mut chain = ChainBuilder::new(&spec).unwrap();
            // The pinned graphs are the default ones, whatever sort
            // diagnostics the test process's environment sets.
            chain.sort_diagnostics_override = Some(SortDiagnostics::default());
            chain.add_source().unwrap();
            wire(&mut chain);
            let hints = chain.refill_hints.clone();
            (hints, chain.build().unwrap())
        });
        sort_graph(&hints, &built, &settings)
    }

    /// Wire every stage of the chain's spec in order (the last one terminal),
    /// then the sink.
    fn wire_spec_stages(chain: &mut ChainBuilder<'_>) {
        let stages = chain.spec.stages.clone();
        let last = stages.len() - 1;
        for (i, &stage) in stages.iter().enumerate() {
            let position =
                if i == last { StagePosition::Terminal } else { StagePosition::Intermediate };
            chain.add_stage(stage, position).unwrap();
        }
        chain.add_sink().unwrap();
    }

    /// A sort is wired with the diagnostic overrides it is given, not the
    /// process environment's, so the default graphs (`sort_graph_of`) stay
    /// pinned whatever the test process sets; an explicit override changes
    /// only the setting it names.
    #[rstest::rstest]
    #[case::defaults(None, None, "range=true", true)]
    #[case::serial_merge(Some("1"), None, "range=false", true)]
    #[case::extract_all_workers(None, Some("1"), "range=true", false)]
    fn sort_is_wired_with_its_explicit_diagnostics(
        #[case] serial_merge: Option<&str>,
        #[case] extract_all_workers: Option<&str>,
        #[case] range: &str,
        #[case] excludes_reader: bool,
    ) {
        use crate::commands::sort::SortOrderArg;
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), false);
        let mut spec = sort_chain_spec(tmp.path(), input, vec![Stage::Sort]);
        with_order(SortOrderArg::Coordinate)(&mut spec);
        let (built, settings) = step_settings::capture(|| {
            let mut chain = ChainBuilder::new(&spec).unwrap();
            chain.sort_diagnostics_override = Some(SortDiagnostics {
                serial_merge: serial_merge.map(String::from),
                extract_all_workers: extract_all_workers.map(String::from),
                range_claim: None,
            });
            chain.add_source().unwrap();
            wire_spec_stages(&mut chain);
            chain.build().unwrap()
        });
        let planner: Vec<&String> =
            settings.iter().filter(|l| l.starts_with("SpillReadPlanner:")).collect();
        assert_eq!(planner.len(), 1, "{settings:?}");
        assert!(planner[0].ends_with(range), "{planner:?}");
        let dag = built.pipeline.dag_at(built.config.threads);
        let extract = dag
            .lines()
            .find(|l| l.contains("] ExtractCoordinateKeys "))
            .unwrap_or_else(|| panic!("no ExtractCoordinateKeys step:\n{dag}"));
        // The DAG names a placement only when it is not every worker.
        assert_eq!(extract.ends_with("placement=ExcludeReader"), excludes_reader, "{extract}");
    }

    /// Set the sort order of a [`sort_chain_spec`].
    fn with_order(order: crate::commands::sort::SortOrderArg) -> impl FnOnce(&mut ChainSpec) {
        move |spec| spec.stage_opts.sort.as_mut().unwrap().order = order
    }

    /// The correct stage's options with a small known-UMI set.
    fn correct_opts() -> crate::commands::correct::CorrectOptions {
        crate::commands::correct::CorrectOptions {
            metrics: None,
            target: crate::commands::correct::Target::Umi,
            max_mismatches: 2,
            min_distance_diff: 2,
            umis: vec!["AAAAAA".to_string(), "CCCCCC".to_string()],
            umi_files: Vec::new(),
            dont_store_original_umis: false,
            cache_size: 100_000,
            min_corrected: None,
            revcomp: false,
            rejects_path: None,
        }
    }

    /// Build one named sort chain shape and render its graph. Each name is a
    /// case of [`sort_chain_graph_is_unchanged`].
    #[allow(clippy::too_many_lines)]
    fn sort_graph_case(case: &str) -> String {
        use crate::commands::sort::SortOrderArg;
        use crate::pipeline::core::header::HeaderHandle;
        let order = |name: &str| match name {
            "coordinate" => SortOrderArg::Coordinate,
            "queryname" => SortOrderArg::Queryname,
            "queryname_natural" => SortOrderArg::QuerynameNatural,
            "template_coordinate" => SortOrderArg::TemplateCoordinate,
            other => panic!("no order {other}"),
        };
        let threads = |n: usize| {
            move |spec: &mut ChainSpec| {
                spec.threading = crate::commands::common::ThreadingOptions { threads: Some(n) };
            }
        };
        if let Some(o) = case.strip_prefix("standalone_bam_") {
            return sort_graph_of(
                false,
                vec![Stage::Sort],
                |spec, _| with_order(order(o))(spec),
                wire_spec_stages,
            );
        }
        if let Some(o) = case.strip_prefix("standalone_sam_") {
            return sort_graph_of(
                true,
                vec![Stage::Sort],
                |spec, _| with_order(order(o))(spec),
                wire_spec_stages,
            );
        }
        match case {
            "standalone_record_stream" => sort_graph_of(
                false,
                vec![Stage::Sort],
                |spec, _| {
                    let (_tx, rx) = crossbeam_channel::bounded::<
                        fgumi_pipeline_io::source::RecordStreamItem,
                    >(1);
                    let header: Header = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n".parse().unwrap();
                    spec.source = SourceSpec::RecordStream {
                        header: Box::new(header),
                        stream: Arc::new(parking_lot::Mutex::new(Some(rx))),
                    };
                },
                wire_spec_stages,
            ),
            "standalone_index" => sort_graph_of(
                false,
                vec![Stage::Sort],
                |spec, dir| {
                    with_order(SortOrderArg::Coordinate)(spec);
                    spec.sink = SinkSpec::BamWithIndex(dir.join("out.bam"));
                },
                wire_spec_stages,
            ),
            "standalone_caps" => sort_graph_of(
                false,
                vec![Stage::Sort],
                |spec, _| {
                    threads(8)(spec);
                    let sort = spec.stage_opts.sort.as_mut().unwrap();
                    sort.sort_threads = Some(2);
                    sort.merge_threads = Some(4);
                },
                wire_spec_stages,
            ),
            "standalone_read_streams_auto" => sort_graph_of(
                false,
                vec![Stage::Sort],
                |spec, _| spec.read_streams = fgumi_bam_io::ReadStreams::Auto,
                wire_spec_stages,
            ),
            "standalone_queryname_caps" => sort_graph_of(
                false,
                vec![Stage::Sort],
                |spec, _| {
                    threads(8)(spec);
                    with_order(SortOrderArg::Queryname)(spec);
                    let sort = spec.stage_opts.sort.as_mut().unwrap();
                    sort.sort_threads = Some(3);
                    sort.merge_threads = Some(2);
                },
                wire_spec_stages,
            ),
            "standalone_one_thread" => sort_graph_of(
                false,
                vec![Stage::Sort],
                |spec, _| threads(1)(spec),
                wire_spec_stages,
            ),
            "standalone_two_threads" => sort_graph_of(
                false,
                vec![Stage::Sort],
                |spec, _| threads(2)(spec),
                wire_spec_stages,
            ),
            "standalone_bgzf_spill" => sort_graph_of(
                false,
                vec![Stage::Sort],
                |spec, _| {
                    spec.stage_opts.sort.as_mut().unwrap().temp_codec =
                        fgumi_sort::SpillCodec::Bgzf;
                },
                wire_spec_stages,
            ),
            #[cfg(feature = "cram")]
            "standalone_cram" | "standalone_cram_index" => sort_graph_of(
                false,
                vec![Stage::Sort],
                |spec, dir| {
                    with_order(SortOrderArg::Coordinate)(spec);
                    let (path, name) = (dir.join("out.cram"), dir.join("out.cram"));
                    spec.sink = if case == "standalone_cram" {
                        SinkSpec::Cram { path, name }
                    } else {
                        SinkSpec::CramWithIndex { path, name }
                    };
                },
                wire_spec_stages,
            ),
            "sort_group" => {
                sort_graph_of(false, vec![Stage::Sort, Stage::Group], |_, _| {}, wire_spec_stages)
            }
            "sort_dedup" => sort_graph_of(
                false,
                vec![Stage::Sort, Stage::Dedup],
                |spec, _| {
                    use clap::Parser;
                    let dedup = crate::commands::dedup::MarkDuplicates::try_parse_from([
                        "dedup", "--input", "in.bam", "--output", "out.bam",
                    ])
                    .unwrap();
                    spec.stage_opts.dedup = Some(dedup.opts);
                },
                wire_spec_stages,
            ),
            #[cfg(feature = "consensus")]
            "sort_group_simplex" => sort_graph_of(
                false,
                vec![Stage::Sort, Stage::Group, Stage::Simplex],
                |spec, _| {
                    spec.stage_opts.simplex =
                        Some(crate::commands::simplex::SimplexOptions::default());
                },
                wire_spec_stages,
            ),
            "templates_sort_terminal" => sort_graph_of(
                false,
                vec![Stage::Correct, Stage::Sort],
                |spec, _| {
                    spec.stage_opts.correct = Some(correct_opts());
                    spec.stage_opts.sort.as_mut().unwrap().merge_threads = Some(2);
                },
                wire_spec_stages,
            ),
            "templates_sort_group_pending_header" => sort_graph_of(
                false,
                vec![Stage::Correct, Stage::Sort, Stage::Group],
                |spec, _| spec.stage_opts.correct = Some(correct_opts()),
                |chain| {
                    chain.pending_header_handle = Some(HeaderHandle::new());
                    wire_spec_stages(chain);
                },
            ),
            #[cfg(feature = "consensus")]
            "two_sorts_trailing" => sort_graph_of(
                false,
                vec![Stage::Sort, Stage::Group, Stage::Simplex, Stage::Sort],
                |spec, _| {
                    spec.stage_opts.simplex =
                        Some(crate::commands::simplex::SimplexOptions::default());
                },
                |chain| {
                    chain.add_stage(Stage::Sort, StagePosition::Intermediate).unwrap();
                    chain.add_stage(Stage::Group, StagePosition::Intermediate).unwrap();
                    chain.add_stage(Stage::Simplex, StagePosition::Intermediate).unwrap();
                    // What `add_realign` leaves behind, without an aligner.
                    chain.realign_added = true;
                    chain.pending_header_handle = Some(HeaderHandle::new());
                    chain.add_stage(Stage::Sort, StagePosition::Terminal).unwrap();
                    chain.add_sink().unwrap();
                },
            ),
            other => panic!("no sort graph case {other}"),
        }
    }

    /// Every sort chain shape builds the step graph captured before the
    /// sort-sink refactor (`sort_graph_snapshots`): same steps, kinds, caps,
    /// placement, detached groups, branch wiring, queue specs, wake plan,
    /// scheduler, refill hints and step settings.
    #[rstest::rstest]
    #[case::standalone_bam_coordinate(
        "standalone_bam_coordinate",
        sort_graph_snapshots::STANDALONE_BAM_COORDINATE
    )]
    #[case::standalone_bam_queryname(
        "standalone_bam_queryname",
        sort_graph_snapshots::STANDALONE_BAM_QUERYNAME
    )]
    #[case::standalone_bam_queryname_natural(
        "standalone_bam_queryname_natural",
        sort_graph_snapshots::STANDALONE_BAM_QUERYNAME_NATURAL
    )]
    #[case::standalone_bam_template_coordinate(
        "standalone_bam_template_coordinate",
        sort_graph_snapshots::STANDALONE_BAM_TEMPLATE_COORDINATE
    )]
    #[case::standalone_sam_coordinate(
        "standalone_sam_coordinate",
        sort_graph_snapshots::STANDALONE_SAM_COORDINATE
    )]
    #[case::standalone_sam_queryname(
        "standalone_sam_queryname",
        sort_graph_snapshots::STANDALONE_SAM_QUERYNAME
    )]
    #[case::standalone_sam_queryname_natural(
        "standalone_sam_queryname_natural",
        sort_graph_snapshots::STANDALONE_SAM_QUERYNAME_NATURAL
    )]
    #[case::standalone_sam_template_coordinate(
        "standalone_sam_template_coordinate",
        sort_graph_snapshots::STANDALONE_SAM_TEMPLATE_COORDINATE
    )]
    #[case::standalone_record_stream(
        "standalone_record_stream",
        sort_graph_snapshots::STANDALONE_RECORD_STREAM
    )]
    #[case::standalone_index("standalone_index", sort_graph_snapshots::STANDALONE_INDEX)]
    #[case::standalone_caps("standalone_caps", sort_graph_snapshots::STANDALONE_CAPS)]
    #[case::standalone_read_streams_auto(
        "standalone_read_streams_auto",
        sort_graph_snapshots::STANDALONE_READ_STREAMS_AUTO
    )]
    #[case::standalone_queryname_caps(
        "standalone_queryname_caps",
        sort_graph_snapshots::STANDALONE_QUERYNAME_CAPS
    )]
    #[case::standalone_one_thread(
        "standalone_one_thread",
        sort_graph_snapshots::STANDALONE_ONE_THREAD
    )]
    #[case::standalone_two_threads(
        "standalone_two_threads",
        sort_graph_snapshots::STANDALONE_TWO_THREADS
    )]
    #[case::standalone_bgzf_spill(
        "standalone_bgzf_spill",
        sort_graph_snapshots::STANDALONE_BGZF_SPILL
    )]
    #[cfg_attr(
        feature = "cram",
        case::standalone_cram("standalone_cram", sort_graph_snapshots::STANDALONE_CRAM)
    )]
    #[cfg_attr(
        feature = "cram",
        case::standalone_cram_index(
            "standalone_cram_index",
            sort_graph_snapshots::STANDALONE_CRAM_INDEX
        )
    )]
    #[case::sort_group("sort_group", sort_graph_snapshots::SORT_GROUP)]
    #[case::sort_dedup("sort_dedup", sort_graph_snapshots::SORT_DEDUP)]
    #[cfg_attr(
        feature = "consensus",
        case::sort_group_simplex("sort_group_simplex", sort_graph_snapshots::SORT_GROUP_SIMPLEX)
    )]
    #[case::templates_sort_terminal(
        "templates_sort_terminal",
        sort_graph_snapshots::TEMPLATES_SORT_TERMINAL
    )]
    #[case::templates_sort_group_pending_header(
        "templates_sort_group_pending_header",
        sort_graph_snapshots::TEMPLATES_SORT_GROUP_PENDING_HEADER
    )]
    #[cfg_attr(
        feature = "consensus",
        case::two_sorts_trailing("two_sorts_trailing", sort_graph_snapshots::TWO_SORTS_TRAILING)
    )]
    fn sort_chain_graph_is_unchanged(#[case] case: &str, #[case] expected: &str) {
        assert_eq!(sort_graph_case(case), expected, "sort chain graph of {case}");
    }

    /// The graph snapshots are not vacuous: the `--realign` shape holds two
    /// merges and both sorts' refill hints, the standalone sort runs its
    /// spill writer and output writer on the `sort-io` driver, and the
    /// settings lines tell an indexed output, a BGZF spill and a CRAM output
    /// from the plain BAM sort whose graph they share.
    #[rstest::rstest]
    #[cfg_attr(
        feature = "consensus",
        case::two_sorts_trailing_has_two_merges(
            sort_graph_snapshots::TWO_SORTS_TRAILING,
            2,
            &["refill: sort through", "refill: realign-sort through"]
        )
    )]
    #[case::standalone_writers_on_sort_io(
        sort_graph_snapshots::STANDALONE_BAM_COORDINATE,
        1,
        &["detached: SpillWrite on sort-io", "detached: WriteBgzfFile on sort-io"]
    )]
    #[case::index_settings(
        sort_graph_snapshots::STANDALONE_INDEX,
        1,
        &[
            "settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: true })",
            "settings: BgzfCompress<OutputBlock>: level=5 index=true",
            "settings: WriteBgzfFile: level=5 bai=true",
        ]
    )]
    #[case::bgzf_spill_settings(
        sort_graph_snapshots::STANDALONE_BGZF_SPILL,
        1,
        &["settings: SpillBlockCompress: codec=Bgzf level=1", "settings: SpillWrite: codec=Bgzf"]
    )]
    #[cfg_attr(
        feature = "cram",
        case::cram_settings(
            sort_graph_snapshots::STANDALONE_CRAM_INDEX,
            1,
            &[
                "settings: SortMerge<CompressibleBlockOutput>: output_compression=None",
                "settings: CramPack: level=5 may_be_mapped=true crai=true",
            ]
        )
    )]
    fn sort_graph_snapshots_are_not_vacuous(
        #[case] snapshot: &str,
        #[case] merges: usize,
        #[case] lines: &[&str],
    ) {
        let found = snapshot.lines().filter(|l| l.contains("] SortMerge ")).count();
        assert_eq!(found, merges, "SortMerge headers in:\n{snapshot}");
        for line in lines {
            let hits = snapshot.lines().filter(|l| l.starts_with(line)).count();
            assert_eq!(hits, 1, "{line} in:\n{snapshot}");
        }
    }

    /// A terminal sort's merge and its output's first step
    /// (`BgzfCompress<OutputBlock>`, or `CramPack` for CRAM) hold one
    /// output-depth gate: the merge counts its pushes and the step its pops in
    /// it, and the range merge's claim gate reads it. The graph snapshots and
    /// the output bytes cannot see this handoff.
    #[rstest::rstest]
    #[case::standalone_bam_coordinate(vec![Stage::Sort], false)]
    #[case::templates_sort_terminal(vec![Stage::Correct, Stage::Sort], false)]
    #[cfg_attr(feature = "cram", case::standalone_cram(vec![Stage::Sort], true))]
    fn sort_sink_shares_its_output_depth_gate(#[case] stages: Vec<Stage>, #[case] cram: bool) {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), false);
        let mut spec = sort_chain_spec(tmp.path(), input, stages);
        with_order(crate::commands::sort::SortOrderArg::Coordinate)(&mut spec);
        spec.stage_opts.correct = Some(correct_opts());
        if cram {
            let path = tmp.path().join("out.cram");
            spec.sink = SinkSpec::Cram { path: path.clone(), name: path };
        }
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        wire_spec_stages(&mut chain);
        let [(merge, writer)] = chain.sort_sink_depths.as_slice() else {
            panic!("one sort sink: {} found", chain.sort_sink_depths.len());
        };
        let merge = merge.as_ref().expect("the merge holds an output-depth gate");
        let writer = writer.as_ref().expect("the output's first step holds one");
        assert!(Arc::ptr_eq(merge, writer), "the merge and its output hold different gates");
    }

    /// A terminal sort writes BAM or CRAM: on a spec the validator would
    /// reject, `add_sort` fails instead of panicking on a missing output path
    /// or wiring a BAM writer at a FASTQ path.
    #[rstest::rstest]
    #[case::no_output(SinkSpec::None, "SinkSpec::None")]
    #[case::fastq(SinkSpec::Fastq("out.fq".into()), "SinkSpec::Fastq")]
    fn terminal_sort_rejects_a_non_alignment_sink(#[case] sink: SinkSpec, #[case] name: &str) {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), false);
        let mut spec = sort_chain_spec(tmp.path(), input, vec![Stage::Sort]);
        spec.sink = sink;
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        let err = chain.add_stage(Stage::Sort, StagePosition::Terminal).unwrap_err().to_string();
        assert_eq!(err, format!("a terminal sort writes BAM or CRAM, not {name}"));
    }

    /// An output writer refuses a sort's blocks compressed with settings other
    /// than its destination's: the merge would pass blocks at the wrong level,
    /// or without the `.bai` manifests, straight to the file.
    #[rstest::rstest]
    #[case::level(Some((9, false)), 1, false, "out.bam")]
    #[case::index(Some((1, false)), 1, true, "out.bam")]
    #[case::uncompressed_for_bam(None, 1, false, "out.bam")]
    #[case::compressed_for_cram(Some((1, false)), 1, false, "out.cram")]
    fn output_writer_rejects_merge_compression_unlike_its_destination(
        #[case] merge: Option<(u32, bool)>,
        #[case] level: u32,
        #[case] indexed: bool,
        #[case] name: &str,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let input = header_only_input(tmp.path(), false);
        let spec = sort_chain_spec(tmp.path(), input, vec![Stage::Sort]);
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        let path = tmp.path().join(name);
        let dest = OutputDest {
            cram_name: path.extension().is_some_and(|e| e == "cram").then(|| path.clone()),
            index: indexed.then(|| {
                let kind = crate::pipeline::chains::sink_spec::IndexKind::Bai;
                (kind, kind.sidecar(&path))
            }),
            path,
            header: OutputHeader::Eager(Box::new(chain.header.clone())),
            compression_level: level,
            level_flag: "--compression-level",
            creation: OutputCreation::Now,
        };
        let compression = merge.map(|(level, index_bam)| {
            fgumi_pipeline_io::sort::OutputCompression { level, index_bam }
        });
        let feed = WriterFeed::SortBlocks { compression, depth: None };
        let placement = WriterPlacement::main_on_pool();
        let tail = chain.current_tail.unwrap();
        let err = chain.wire_output_writer(tail, feed, placement, dest).unwrap_err().to_string();
        assert!(err.starts_with("a sort's merge compresses its output blocks with"), "{err}");
    }

    /// A terminal sort wires its output writer but leaves the file alone until
    /// `add_sink`: `build_for` polls for termination between the terminal
    /// stage and `add_sink`, so a build interrupted there must find an
    /// existing output untouched. Created in `add_sink`, the BAM holds the
    /// sorted records and its inline `.bai` (whose offsets start after the
    /// eagerly written header) locates every one of them.
    #[rstest::rstest]
    #[case::bam(false)]
    #[case::bam_with_index(true)]
    fn terminal_sort_creates_its_output_only_in_add_sink(#[case] indexed: bool) {
        use crate::commands::sort::SortOrderArg;
        let tmp = tempfile::tempdir().unwrap();
        let (header, records) = fgumi_pipeline_io::sort::testing::tie_heavy_records(300, 7);
        let input = tmp.path().join("in.bam");
        let mut writer = fgumi_bam_io::create_raw_bam_writer(&input, &header, 1, 1).unwrap();
        for record in &records {
            writer.write_raw_record(record.as_ref()).unwrap();
        }
        writer.finish().unwrap();
        let mut spec = sort_chain_spec(tmp.path(), input, vec![Stage::Sort]);
        spec.stage_opts.sort.as_mut().unwrap().order = SortOrderArg::Coordinate;
        let out = tmp.path().join("out.bam");
        if indexed {
            spec.sink = SinkSpec::BamWithIndex(out.clone());
        }
        std::fs::write(&out, b"existing").unwrap();
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        chain.add_stage(Stage::Sort, StagePosition::Terminal).unwrap();
        assert_eq!(
            std::fs::read(&out).unwrap(),
            b"existing",
            "the terminal sort must not create (truncate) its output before add_sink"
        );
        chain.add_sink().unwrap();
        chain.build().unwrap().run().unwrap();

        let want = fgumi_pipeline_io::sort::testing::reference_sort(
            SortOrderArg::Coordinate.into(),
            &header,
            &records,
            None,
        );
        let (mut reader, _) = fgumi_bam_io::create_raw_bam_reader(&out, 1).unwrap();
        let mut record = fgumi_raw_bam::RawRecord::default();
        let mut written = Vec::new();
        while reader.read_record(&mut record).unwrap() != 0 {
            written.push(AsRef::<[u8]>::as_ref(&record).to_vec());
        }
        assert_eq!(written, want);
        let bai = fgumi_bam_io::bai_sidecar_path(&out);
        if indexed {
            assert_eq!(bai_located_records(&out, &bai), want, "the .bai locates every record");
        } else {
            assert!(!bai.exists(), "no index was requested");
        }
    }

    /// A derived index (a `.bai`, or with feature `cram` a `.crai`) that is
    /// the chain's input (named so, or a hard link to it) is refused before
    /// the index is requested or the writer built, so the build never removes
    /// the input as a stale sidecar or writes an index over it.
    #[rstest::rstest]
    #[case::named_as_the_sidecar("out.bam.bai", false, "out.bam", "the .bai index")]
    #[case::hard_linked_as_the_sidecar("in.bam", true, "out.bam", "the .bai index")]
    #[cfg_attr(
        feature = "cram",
        case::crai_named_as_the_sidecar("out.cram.crai", false, "out.cram", "the .crai index")
    )]
    #[cfg_attr(
        feature = "cram",
        case::crai_hard_linked_as_the_sidecar("in.bam", true, "out.cram", "the .crai index")
    )]
    fn derived_index_naming_the_input_is_refused(
        #[case] input_name: &str,
        #[case] link: bool,
        #[case] output_name: &str,
        #[case] label: &str,
    ) {
        use crate::commands::sort::SortOrderArg;
        let tmp = tempfile::tempdir().unwrap();
        let (header, records) = fgumi_pipeline_io::sort::testing::tie_heavy_records(30, 7);
        let input = tmp.path().join(input_name);
        let mut writer = fgumi_bam_io::create_raw_bam_writer(&input, &header, 1, 1).unwrap();
        for record in &records {
            writer.write_raw_record(record.as_ref()).unwrap();
        }
        writer.finish().unwrap();
        let before = std::fs::read(&input).unwrap();
        let out = tmp.path().join(output_name);
        let sink = SinkSpec::alignment(out.clone(), &out, true);
        let (_, bai) = sink.index().expect("an indexed sink");
        if link {
            std::fs::hard_link(&input, &bai).unwrap();
        }
        let mut spec = sort_chain_spec(tmp.path(), input.clone(), vec![Stage::Sort]);
        spec.stage_opts.sort.as_mut().unwrap().order = SortOrderArg::Coordinate;
        spec.sink = sink;
        let mut chain = ChainBuilder::new(&spec).unwrap();
        let built = (|| -> Result<()> {
            chain.add_source()?;
            chain.add_stage(Stage::Sort, StagePosition::Terminal)?;
            chain.add_sink()
        })();
        let err = built.expect_err("the index is the input").to_string();
        let expected = format!(
            "{label} '{}' is the same file as the chain input '{}'; choose a different path",
            bai.display(),
            input.display()
        );
        assert_eq!(err, expected);
        assert_eq!(std::fs::read(&input).unwrap(), before, "the input is untouched");
        assert!(bai.exists(), "the input's name at the sidecar path is not removed");
    }

    /// A derived `.bai` that is any one of a multi-input sort's inputs is
    /// refused, naming that input, and none of the inputs is touched.
    #[rstest::rstest]
    #[case::first_input(0)]
    #[case::middle_input(1)]
    #[case::last_input(2)]
    fn derived_bai_naming_one_of_several_inputs_is_refused(#[case] aliased: usize) {
        use crate::commands::sort::SortOrderArg;
        let tmp = tempfile::tempdir().unwrap();
        let (header, records) = fgumi_pipeline_io::sort::testing::tie_heavy_records(30, 7);
        let out = tmp.path().join("out.bam");
        let bai = fgumi_bam_io::bai_sidecar_path(&out);
        let mut inputs: Vec<_> = (0..3).map(|i| tmp.path().join(format!("in{i}.bam"))).collect();
        inputs[aliased].clone_from(&bai);
        for input in &inputs {
            let mut writer = fgumi_bam_io::create_raw_bam_writer(input, &header, 1, 1).unwrap();
            for record in &records {
                writer.write_raw_record(record.as_ref()).unwrap();
            }
            writer.finish().unwrap();
        }
        let read_all = || inputs.iter().map(|p| std::fs::read(p).unwrap()).collect::<Vec<_>>();
        let before = read_all();
        let mut spec = sort_chain_spec(tmp.path(), inputs[0].clone(), vec![Stage::Sort]);
        spec.source = SourceSpec::alignment_files(inputs.clone()).unwrap();
        spec.stage_opts.sort.as_mut().unwrap().order = SortOrderArg::Coordinate;
        spec.sink = SinkSpec::BamWithIndex(out);
        let mut chain = ChainBuilder::new(&spec).unwrap();
        let built = (|| -> Result<()> {
            chain.add_source()?;
            chain.add_stage(Stage::Sort, StagePosition::Terminal)?;
            chain.add_sink()
        })();
        let err = built.expect_err("the index is an input").to_string();
        let path = bai.display();
        assert_eq!(
            err,
            format!(
                "the .bai index '{path}' is the same file as the chain input '{path}'; \
                 choose a different path"
            )
        );
        assert_eq!(read_all(), before, "the inputs are untouched");
    }

    /// A derived `.bai` that is a UMI list the correct stage reads (named so,
    /// or a hard link to it) is refused before the index is requested, so the
    /// build never removes the list as a stale sidecar.
    #[rstest::rstest]
    #[case::named_as_the_sidecar("out.bam.bai", false)]
    #[case::hard_linked_as_the_sidecar("umis.txt", true)]
    fn derived_bai_naming_a_umi_list_is_refused(#[case] list_name: &str, #[case] link: bool) {
        use crate::commands::sort::SortOrderArg;
        let tmp = tempfile::tempdir().unwrap();
        let (header, records) = fgumi_pipeline_io::sort::testing::tie_heavy_records(30, 7);
        let input = tmp.path().join("in.bam");
        let mut writer = fgumi_bam_io::create_raw_bam_writer(&input, &header, 1, 1).unwrap();
        for record in &records {
            writer.write_raw_record(record.as_ref()).unwrap();
        }
        writer.finish().unwrap();
        let umis = tmp.path().join(list_name);
        std::fs::write(&umis, b"AAAAAA\nCCCCCC\n").unwrap();
        let before = std::fs::read(&umis).unwrap();
        let out = tmp.path().join("out.bam");
        let bai = fgumi_bam_io::bai_sidecar_path(&out);
        if link {
            std::fs::hard_link(&umis, &bai).unwrap();
        }
        let mut spec = sort_chain_spec(tmp.path(), input, vec![Stage::Correct, Stage::Sort]);
        spec.stage_opts.sort.as_mut().unwrap().order = SortOrderArg::Coordinate;
        spec.stage_opts.correct = Some(crate::commands::correct::CorrectOptions {
            umis: Vec::new(),
            umi_files: vec![umis.clone()],
            ..correct_opts()
        });
        spec.sink = SinkSpec::BamWithIndex(out);
        let mut chain = ChainBuilder::new(&spec).unwrap();
        let built = (|| -> Result<()> {
            chain.add_source()?;
            chain.add_stage(Stage::Correct, StagePosition::Intermediate)?;
            chain.add_stage(Stage::Sort, StagePosition::Terminal)?;
            chain.add_sink()
        })();
        let err = built.expect_err("the index is the UMI list").to_string();
        let expected = format!(
            "the .bai index '{}' is the same file as the UMI list '{}'; choose a different path",
            bai.display(),
            umis.display()
        );
        assert_eq!(err, expected);
        assert_eq!(std::fs::read(&umis).unwrap(), before, "the UMI list is untouched");
        assert!(bai.exists(), "the UMI list's name at the sidecar path is not removed");
    }

    /// Fills one stage option that names a file the chain reads.
    type SetReadPath = fn(&mut crate::pipeline::chains::StageOptionsBag, std::path::PathBuf);

    /// Each file a stage option names for reading is among the chain's read
    /// paths, after the source's inputs, with the label its errors show.
    #[rstest::rstest]
    #[case::umi_list(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.correct = Some(crate::commands::correct::CorrectOptions {
            umi_files: vec![p],
            ..correct_opts()
        }),
        "the UMI list"
    )]
    #[case::align_reference(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.aligner = Some(crate::pipeline::chains::options_bag::AlignOptions {
            aligner: crate::aligner::AlignerOptions::default(),
            reference: p,
            aligner_bin: None,
        }),
        "the reference"
    )]
    #[case::realign_reference(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.realign = Some(crate::commands::realign::RealignOptions {
            align: crate::pipeline::chains::options_bag::AlignOptions {
                aligner: crate::aligner::AlignerOptions::default(),
                reference: p,
                aligner_bin: None,
            },
            xa_max_hits: None,
            xa_max_hits_option: "--xa-max-hits",
            in_memory_reference: false,
            keep_aligner_qc_fail: false,
        }),
        "the reference"
    )]
    #[case::filter_reference(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.filter = Some(crate::commands::filter::FilterOptions {
            reference: Some(p),
            ..Default::default()
        }),
        "the reference"
    )]
    #[case::clip_reference(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| {
            let reference = p.to_str().unwrap().to_string();
            o.clip = Some(
                <crate::commands::clip::Clip as clap::Parser>::try_parse_from([
                    "clip", "-i", "in.bam", "-o", "out.bam", "-r", reference.as_str(),
                ])
                .unwrap(),
            );
        },
        "the reference"
    )]
    #[cfg_attr(feature = "consensus", case::simplex_intervals(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.simplex = Some(crate::commands::simplex::SimplexOptions {
            intervals: Some(p),
            ..Default::default()
        }),
        "the intervals file"
    ))]
    #[cfg_attr(feature = "consensus", case::duplex_intervals(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.duplex = Some(crate::commands::duplex::DuplexOptions {
            intervals: Some(p),
            ..Default::default()
        }),
        "the intervals file"
    ))]
    #[cfg_attr(feature = "consensus", case::codec_intervals(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.codec = Some(crate::commands::codec::CodecOptions {
            intervals: Some(p),
            ..Default::default()
        }),
        "the intervals file"
    ))]
    #[cfg_attr(feature = "consensus", case::simplex_metrics_intervals(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.simplex_metrics = Some(crate::commands::simplex_metrics::SimplexMetricsOptions {
            output: "metrics".into(),
            min_reads: 1,
            intervals: Some(p),
            description: None,
        }),
        "the intervals file"
    ))]
    #[cfg_attr(feature = "consensus", case::duplex_metrics_intervals(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.duplex_metrics = Some(crate::commands::duplex_metrics::DuplexMetricsOptions {
            output: "metrics".into(),
            min_ab_reads: 1,
            min_ba_reads: 1,
            duplex_umi_counts: false,
            intervals: Some(p),
            description: None,
        }),
        "the intervals file"
    ))]
    #[cfg_attr(feature = "consensus", case::simplex_reference(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.simplex = Some(crate::commands::simplex::SimplexOptions {
            reference: Some(p),
            ..Default::default()
        }),
        "the reference"
    ))]
    #[cfg_attr(feature = "consensus", case::duplex_reference(
        |o: &mut crate::pipeline::chains::StageOptionsBag, p: std::path::PathBuf| o.duplex = Some(crate::commands::duplex::DuplexOptions {
            reference: Some(p),
            ..Default::default()
        }),
        "the reference"
    ))]
    fn stage_option_files_are_read_paths(#[case] set: SetReadPath, #[case] label: &str) {
        let mut spec = empty_spec(vec![]);
        spec.source = SourceSpec::Bam("in.bam".into());
        let file = std::path::PathBuf::from("read_by_a_stage");
        set(&mut spec.stage_opts, file.clone());
        assert_eq!(
            ChainBuilder::read_paths(&spec),
            vec![(std::path::PathBuf::from("in.bam"), "the chain input"), (file, label)]
        );
    }

    /// A chain stage that reads a reference.
    #[derive(Clone, Copy, Debug)]
    enum ReferenceReader {
        /// The zipper's `PairedBams` source.
        PairedBams,
        /// The aligner stage.
        Aligner,
        /// The realign stage.
        Realign,
        /// The filter stage.
        Filter,
        /// The clip stage.
        Clip,
        /// The simplex stage's methylation reference.
        #[cfg(feature = "consensus")]
        Simplex,
        /// The duplex stage's methylation reference.
        #[cfg(feature = "consensus")]
        Duplex,
    }

    /// The files the build reads beside a reference, found as the readers
    /// find them, are among the chain's read paths, so an index can never be
    /// written over one (through a symlink, say): the FASTA index of every
    /// reference, and the sequence dictionary (`ref.dict`, else `ref.fa.dict`)
    /// of each reference whose dictionary the chain reads.
    #[rstest::rstest]
    #[case::paired_bams_dict(ReferenceReader::PairedBams, "ref.dict", "the sequence dictionary")]
    #[case::paired_bams_appended_dict(
        ReferenceReader::PairedBams,
        "ref.fa.dict",
        "the sequence dictionary"
    )]
    #[case::aligner_dict(ReferenceReader::Aligner, "ref.dict", "the sequence dictionary")]
    #[case::realign_dict(ReferenceReader::Realign, "ref.fa.dict", "the sequence dictionary")]
    #[case::paired_bams_fai(ReferenceReader::PairedBams, "ref.fa.fai", "the reference index")]
    #[case::aligner_fai(ReferenceReader::Aligner, "ref.fa.fai", "the reference index")]
    #[case::realign_fai(ReferenceReader::Realign, "ref.fa.fai", "the reference index")]
    #[case::filter_fai(ReferenceReader::Filter, "ref.fa.fai", "the reference index")]
    #[case::clip_fai(ReferenceReader::Clip, "ref.fa.fai", "the reference index")]
    #[cfg_attr(
        feature = "consensus",
        case::simplex_fai(ReferenceReader::Simplex, "ref.fa.fai", "the reference index")
    )]
    #[cfg_attr(
        feature = "consensus",
        case::duplex_fai(ReferenceReader::Duplex, "ref.fa.fai", "the reference index")
    )]
    fn files_beside_a_reference_are_read_paths(
        #[case] reader: ReferenceReader,
        #[case] beside: &str,
        #[case] label: &str,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let reference = tmp.path().join("ref.fa");
        std::fs::write(&reference, b">chr1\nACGT\n").unwrap();
        let file = tmp.path().join(beside);
        std::fs::write(&file, b"beside the reference\n").unwrap();
        let mut spec = empty_spec(vec![]);
        spec.source = SourceSpec::Bam("in.bam".into());
        let align = crate::pipeline::chains::options_bag::AlignOptions {
            aligner: crate::aligner::AlignerOptions::default(),
            reference: reference.clone(),
            aligner_bin: None,
        };
        match reader {
            ReferenceReader::PairedBams => {
                spec.source = SourceSpec::PairedBams {
                    unmapped: "unmapped.bam".into(),
                    mapped: "mapped.bam".into(),
                    reference: reference.clone(),
                };
            }
            ReferenceReader::Aligner => spec.stage_opts.aligner = Some(align),
            ReferenceReader::Realign => {
                spec.stage_opts.realign = Some(crate::commands::realign::RealignOptions {
                    align,
                    xa_max_hits: None,
                    xa_max_hits_option: "--xa-max-hits",
                    in_memory_reference: false,
                    keep_aligner_qc_fail: false,
                });
            }
            ReferenceReader::Filter => {
                spec.stage_opts.filter = Some(crate::commands::filter::FilterOptions {
                    reference: Some(reference.clone()),
                    ..Default::default()
                });
            }
            ReferenceReader::Clip => {
                let path = reference.to_str().unwrap();
                spec.stage_opts.clip = Some(
                    <crate::commands::clip::Clip as clap::Parser>::try_parse_from([
                        "clip", "-i", "in.bam", "-o", "out.bam", "-r", path,
                    ])
                    .unwrap(),
                );
            }
            #[cfg(feature = "consensus")]
            ReferenceReader::Simplex => {
                spec.stage_opts.simplex = Some(crate::commands::simplex::SimplexOptions {
                    reference: Some(reference.clone()),
                    ..Default::default()
                });
            }
            #[cfg(feature = "consensus")]
            ReferenceReader::Duplex => {
                spec.stage_opts.duplex = Some(crate::commands::duplex::DuplexOptions {
                    reference: Some(reference.clone()),
                    ..Default::default()
                });
            }
        }
        let paths = ChainBuilder::read_paths(&spec);
        assert!(paths.contains(&(file.clone(), label)), "{reader:?} {beside}: {paths:?}");
    }

    /// An aligning stage's index files are among the chain's read paths, so an
    /// index can never be written over one: those its preset reads beside the
    /// reference under its methylation mode (bwa's plain index, or bwa-mem3's
    /// `--meth` dual index), and every file in a STAR genome directory.
    #[rstest::rstest]
    #[case::bwa(
        false,
        crate::aligner::AlignerPreset::Bwa,
        fgumi_consensus::MethylationMode::Disabled,
        "ref.fa.sa"
    )]
    #[case::bwa_mem3(
        false,
        crate::aligner::AlignerPreset::BwaMem3,
        fgumi_consensus::MethylationMode::Disabled,
        "ref.fa.bwt.2bit.64"
    )]
    #[case::bwa_mem3_inproc(
        false,
        crate::aligner::AlignerPreset::BwaMem3InProc,
        fgumi_consensus::MethylationMode::Disabled,
        "ref.fa.pac"
    )]
    #[case::bwa_mem3_em_seq_seed_index(
        false,
        crate::aligner::AlignerPreset::BwaMem3,
        fgumi_consensus::MethylationMode::EmSeq,
        "ref.fa.meth.bwt.2bit.64"
    )]
    #[case::bwa_mem3_em_seq_original(
        false,
        crate::aligner::AlignerPreset::BwaMem3,
        fgumi_consensus::MethylationMode::EmSeq,
        "ref.fa.ann"
    )]
    #[case::realign_bwa_mem3(
        true,
        crate::aligner::AlignerPreset::BwaMem3,
        fgumi_consensus::MethylationMode::Disabled,
        "ref.fa.amb"
    )]
    #[case::realign_bwa_mem3_taps(
        true,
        crate::aligner::AlignerPreset::BwaMem3,
        fgumi_consensus::MethylationMode::Taps,
        "ref.fa.meth.pac"
    )]
    #[case::star_genome(
        false,
        crate::aligner::AlignerPreset::Star,
        fgumi_consensus::MethylationMode::Disabled,
        "star/SA"
    )]
    #[case::star_annotation(
        false,
        crate::aligner::AlignerPreset::Star,
        fgumi_consensus::MethylationMode::Disabled,
        "star/sjdbList.out.tab"
    )]
    fn aligner_index_files_are_read_paths(
        #[case] realign: bool,
        #[case] preset: crate::aligner::AlignerPreset,
        #[case] methylation_mode: fgumi_consensus::MethylationMode,
        #[case] index_file: &str,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let reference = tmp.path().join("ref.fa");
        std::fs::write(&reference, b">chr1\nACGT\n").unwrap();
        let star = tmp.path().join("star");
        std::fs::create_dir(&star).unwrap();
        let file = tmp.path().join(index_file);
        std::fs::write(&file, b"an index file\n").unwrap();
        let align = crate::pipeline::chains::options_bag::AlignOptions {
            aligner: crate::aligner::AlignerOptions {
                preset: Some(preset),
                index: (preset == crate::aligner::AlignerPreset::Star).then_some(star),
                methylation_mode,
                ..Default::default()
            },
            reference,
            aligner_bin: None,
        };
        let mut spec = empty_spec(vec![]);
        spec.source = SourceSpec::Bam("in.bam".into());
        if realign {
            spec.stage_opts.realign = Some(crate::commands::realign::RealignOptions {
                align,
                xa_max_hits: None,
                xa_max_hits_option: "--xa-max-hits",
                in_memory_reference: false,
                keep_aligner_qc_fail: false,
            });
        } else {
            spec.stage_opts.aligner = Some(align);
        }
        let paths = ChainBuilder::read_paths(&spec);
        assert!(paths.contains(&(file.clone(), "the aligner index")), "{index_file}: {paths:?}");
    }

    /// The records of the coordinate-sorted BAM at `bam`, found through its
    /// `.bai` at `bai`: each reference's records by a whole-reference query,
    /// in header order, then the unplaced unmapped records.
    fn bai_located_records(bam: &std::path::Path, bai: &std::path::Path) -> Vec<Vec<u8>> {
        use fgumi_raw_bam::indexed_reader::IndexedRawBamReader;
        let index = noodles::bam::bai::fs::read(bai).expect("the .bai parses");
        let mut reader = IndexedRawBamReader::from_path(bam, index).unwrap();
        let header = reader.read_header().unwrap();
        let names: Vec<String> =
            header.reference_sequences().keys().map(ToString::to_string).collect();
        let mut out = Vec::new();
        for name in names {
            let region: noodles::core::Region = name.parse().unwrap();
            for record in reader.query(&header, &region).unwrap() {
                out.push(AsRef::<[u8]>::as_ref(&record.unwrap()).to_vec());
            }
        }
        for record in reader.query_unmapped().unwrap() {
            out.push(AsRef::<[u8]>::as_ref(&record.unwrap()).to_vec());
        }
        out
    }

    /// `add_sort` fans the planner out: read requests (branch 0) to
    /// `PreadSpillSlices → SortSpillDecompress` (a leaf), phase events
    /// (branch 1) to `SortMerge`, consolidation jobs (branch 2) to
    /// `ConsolidateRuns`, in both stage positions.
    #[rstest::rstest]
    #[case::terminal(vec![Stage::Sort], "BgzfCompress")]
    #[case::intermediate(vec![Stage::Sort, Stage::Group], "DecodeFromRecords")]
    fn add_sort_fans_the_planner_out_to_pread_and_merge(
        #[case] stages: Vec<Stage>,
        #[case] after_merge: &str,
    ) {
        let (_, _, _, built, _tmp) = build_sort_with(false, stages, |_| {});
        let dag = built.pipeline.dag();
        // A step's block: its `[i] Name …` header and the branch and wake
        // lines up to the next header.
        let block = |name: &str| {
            let lines: Vec<&str> = dag.lines().collect();
            let start = lines
                .iter()
                .position(|l| l.trim_start().starts_with('[') && l.contains(&format!("] {name} ")))
                .unwrap_or_else(|| panic!("no {name} step:\n{dag}"));
            let end = lines[start + 1..]
                .iter()
                .position(|l| l.trim_start().starts_with('['))
                .map_or(lines.len(), |n| start + 1 + n);
            lines[start..end].join("\n")
        };
        let planner = block("SpillReadPlanner");
        assert!(planner.contains("branches=3"), "{planner}");
        assert!(planner.contains(".0: ") && planner.contains("→ PreadSpillSlices"), "{planner}");
        assert!(planner.contains(".1: ") && planner.contains("→ SortMerge"), "{planner}");
        // Branch 2: the consolidation tail (the CLI limit can always trigger).
        assert!(planner.contains(".2: ") && planner.contains("→ ConsolidateRuns"), "{planner}");
        assert!(block("PreadSpillSlices").contains("→ SortSpillDecompress"), "{dag}");
        let decompress = block("SortSpillDecompress");
        assert!(decompress.contains("branches=0 (sink)"), "{decompress}");
        assert!(decompress.contains("wake: (sink) Pool"), "the zero-output cascade: {decompress}");
        assert!(block("SortMerge").contains(&format!("→ {after_merge}")), "{dag}");
        let names: Vec<&str> =
            built.pipeline.stats().snapshot().steps.iter().map(|s| s.0).collect::<Vec<_>>();
        let at = |n: &str| names.iter().position(|&s| s == n).unwrap_or_else(|| panic!("{n}"));
        assert!(at("SpillReadPlanner") < at("PreadSpillSlices"));
        assert!(at("PreadSpillSlices") < at("SortSpillDecompress"));
        assert!(at("SortSpillDecompress") < at("SortMerge"));
    }

    /// A terminal sort chain wires `SortMerge` branch 1 to `MergeWork`, which
    /// carries the phase-2 cap when `--merge-threads` is set and gets one clone
    /// per pool worker.
    #[rstest::rstest]
    #[case::capped(8, Some(4), Some("cap=sort-phase2(4)"))]
    #[case::uncapped(8, None, None)]
    fn sort_chain_dag_has_merge_work(
        #[case] threads: usize,
        #[case] merge_threads: Option<usize>,
        #[case] cap: Option<&str>,
    ) {
        let (_, _, _, built, _tmp) = build_sort_with(false, vec![Stage::Sort], |spec| {
            spec.threading = crate::commands::common::ThreadingOptions { threads: Some(threads) };
            spec.stage_opts.sort.as_mut().unwrap().merge_threads = merge_threads;
        });
        let dag = built.pipeline.dag_at(threads);
        let lines: Vec<&str> = dag.lines().collect();
        let start = lines
            .iter()
            .position(|l| l.trim_start().starts_with('[') && l.contains("] SortMerge "))
            .unwrap_or_else(|| panic!("no SortMerge step:\n{dag}"));
        let merge: Vec<&&str> = lines[start..]
            .iter()
            .take_while(|l| l.contains("] SortMerge ") || !l.trim_start().starts_with('['))
            .collect();
        let merge = merge.iter().map(|l| **l).collect::<Vec<_>>().join("\n");
        assert!(merge.contains("branches=2"), "{merge}");
        let job_edge = merge
            .lines()
            .map(str::trim_start)
            .find(|l| l.starts_with(".1: "))
            .unwrap_or_else(|| panic!("no branch .1 line:\n{merge}"));
        assert!(
            job_edge.starts_with(".1: FixedByteBounded") && job_edge.ends_with("→ MergeWork"),
            "{job_edge}"
        );
        let work = lines
            .iter()
            .find(|l| l.contains("] MergeWork "))
            .unwrap_or_else(|| panic!("no MergeWork step:\n{dag}"));
        assert!(work.contains("Parallel"), "{work}");
        match cap {
            Some(cap) => assert!(work.contains(cap), "{work}"),
            None => assert!(!work.contains("cap="), "{work}"),
        }
        let planned = built.pipeline.planned_clone_counts(threads);
        let clones = planned.iter().find(|(n, _)| *n == "MergeWork").map(|&(_, c)| c);
        assert_eq!(clones, Some(threads), "one MergeWork clone per worker: {planned:?}");
    }

    /// `PreadSpillSlices` holds the SAME phase-2 cap as `SortSpillDecompress`
    /// (pointer identity) when `--merge-threads` is given.
    #[test]
    fn preadspillslices_has_the_phase2_cap() {
        let (_, _, _, built, _tmp) = build_sort_with(false, vec![Stage::Sort], |spec| {
            spec.threading = crate::commands::common::ThreadingOptions { threads: Some(8) };
            spec.stage_opts.sort.as_mut().unwrap().merge_threads = Some(4);
        });
        let caps = built.pipeline.phase_caps();
        let cap = |n: &str| caps.iter().find(|(s, _)| *s == n).unwrap_or_else(|| panic!("{n}")).1;
        assert!(std::ptr::eq(cap("PreadSpillSlices"), cap("SortSpillDecompress")));
        assert_eq!(cap("PreadSpillSlices").max(), 4);
    }

    /// The planner's outstanding-slice cap is twice the phase-2 thread count,
    /// read from `PhaseThreads` — present whether or not a phase-2 cap exists.
    #[rstest::rstest]
    #[case::no_merge_threads(8, None, 16)]
    #[case::merge_threads(8, Some(2), 4)]
    #[case::one_thread(1, None, 2)]
    fn planner_sizes_from_phase_threads_without_a_cap(
        #[case] threads: usize,
        #[case] merge_threads: Option<usize>,
        #[case] want: u32,
    ) {
        let (_, _, slices, built, _tmp) = build_sort_with(false, vec![Stage::Sort], |spec| {
            spec.threading = crate::commands::common::ThreadingOptions { threads: Some(threads) };
            spec.stage_opts.sort.as_mut().unwrap().merge_threads = merge_threads;
        });
        assert_eq!(slices, want);
        if merge_threads.is_none() {
            assert!(built.pipeline.phase_caps().is_empty(), "no cap without the flag");
        }
    }

    /// The spill reads adopt the native input's ratchet;
    /// with no input planner (SAM here; stdin and plain gzip decide the same
    /// way, by having no native input), `auto` is one stream and an explicit
    /// `--read-streams N` still applies to the spills (always seekable).
    #[rstest::rstest]
    #[case::sam_auto(true, fgumi_bam_io::ReadStreams::Auto, 1, false)]
    #[case::sam_fixed4(true, fgumi_bam_io::ReadStreams::Fixed(4), 4, false)]
    #[case::sam_fixed2(true, fgumi_bam_io::ReadStreams::Fixed(2), 2, false)]
    #[case::native_auto(false, fgumi_bam_io::ReadStreams::Auto, 1, true)]
    #[case::native_fixed4(false, fgumi_bam_io::ReadStreams::Fixed(4), 4, true)]
    fn spill_planner_policy_for_non_native_input(
        #[case] sam: bool,
        #[case] read_streams: fgumi_bam_io::ReadStreams,
        #[case] streams: usize,
        #[case] shared: bool,
    ) {
        let (spill, input, _, _, _tmp) =
            build_sort_with(sam, vec![Stage::Sort], |spec| spec.read_streams = read_streams);
        assert_eq!(spill.streams(), streams);
        assert_eq!(input.as_ref().is_some_and(|p| Arc::ptr_eq(p, &spill)), shared);
        assert_eq!(spill.is_auto(), shared && read_streams == fgumi_bam_io::ReadStreams::Auto);
    }

    /// While the merge is starved the refill walk visits the
    /// steps at or before its feed forward first (`refill_split` partitions on
    /// `StepIdx <= through`), so the feed must be the highest-indexed supply
    /// step: the planner, the spill pread and the decompress step all walk
    /// before `BgzfCompress`.
    #[rstest::rstest]
    #[case::bam_arena_front(false)]
    #[case::sort_buffer_front(true)]
    fn starved_walk_visits_planner_pread_and_decompress_before_bgzf_compress(#[case] sam: bool) {
        let (_, _, _, built, _tmp) = build_sort_with(sam, vec![Stage::Sort], |_| {});
        assert_sort_refill_source_feeds_decompress(&built);
        let names: Vec<&str> =
            built.pipeline.stats().snapshot().steps.iter().map(|s| s.0).collect::<Vec<_>>();
        let at = |n: &str| names.iter().position(|&s| s == n).unwrap_or_else(|| panic!("{n}"));
        let through = at("SortSpillDecompress");
        for supply in ["SpillReadPlanner", "PreadSpillSlices", "SortSpillDecompress"] {
            assert!(at(supply) <= through, "{supply} walks with the refill: {names:?}");
        }
        assert!(at("BgzfCompress") > through, "BgzfCompress walks after the supply: {names:?}");
    }

    /// Two stages may each add a hint; the same stage adding twice is a bug.
    #[test]
    fn refill_hints_accumulate_and_reject_a_duplicate_owner() {
        let spec = empty_spec(vec![Stage::Sort]);
        let mut b = chain_builder_for_stages(&spec);
        b.add_refill_hint(hint(true), "align").unwrap();
        b.add_refill_hint(hint(false), "sort").unwrap();
        assert_eq!(b.refill_hints.len(), 2);
        let err = b.add_refill_hint(hint(false), "sort").unwrap_err().to_string();
        assert!(err.contains("sort"), "{err}");
        assert_eq!(b.refill_hints.len(), 2, "a rejected hint is not added");
    }

    /// A coordinate-unsorted BAM of `n` tie-heavy records in `dir`, with its
    /// header and records.
    fn tie_heavy_bam(
        dir: &std::path::Path,
        n: usize,
    ) -> (std::path::PathBuf, Header, Vec<fgumi_raw_bam::RawRecord>) {
        let (header, records) = fgumi_pipeline_io::sort::testing::tie_heavy_records(n, 7);
        let path = dir.join("in.bam");
        let mut writer = fgumi_bam_io::create_raw_bam_writer(&path, &header, 1, 1).unwrap();
        for record in &records {
            writer.write_raw_record(record.as_ref()).unwrap();
        }
        writer.finish().unwrap();
        (path, header, records)
    }

    /// The records of the BAM at `path`, as bytes.
    fn bam_record_bytes(path: &std::path::Path) -> Vec<Vec<u8>> {
        let (mut reader, _) = fgumi_bam_io::create_raw_bam_reader(path, 1).unwrap();
        let mut record = fgumi_raw_bam::RawRecord::default();
        let mut out = Vec::new();
        while reader.read_record(&mut record).unwrap() != 0 {
            out.push(AsRef::<[u8]>::as_ref(&record).to_vec());
        }
        out
    }

    /// How much a hand-wired sort holds in memory.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    enum HandRegime {
        /// A 64 MiB budget: nothing spills.
        InMemory,
        /// A budget small enough for several spill runs, with
        /// `--max-temp-files 2`, so runs are consolidated.
        Consolidates,
    }

    impl HandRegime {
        /// The sort's budget (phase 1 and merge).
        fn budget(self) -> usize {
            match self {
                Self::InMemory => 64 << 20,
                Self::Consolidates => 128 << 10,
            }
        }

        /// The sort's `--max-temp-files`.
        fn max_temp_files(self) -> usize {
            match self {
                Self::InMemory => 64,
                Self::Consolidates => 2,
            }
        }

        /// Asserts that the sort whose spill accounting is `stats` ran in
        /// this regime.
        fn assert_ran(self, stats: &fgumi_pipeline_io::sort::SpillRunStats, owner: &str) {
            let (runs, consolidations) = (stats.runs_written(), stats.consolidations());
            match self {
                Self::InMemory => assert_eq!((runs, consolidations), (0, 0), "{owner}"),
                Self::Consolidates => assert!(
                    runs >= 3 && consolidations >= 1,
                    "{owner}: {runs} runs, {consolidations} consolidations"
                ),
            }
        }
    }

    /// Settings for a sort wired by hand: `owner` sorting by `order` and
    /// spilling under `spill`, with the chain's plan and `regime`'s budget
    /// and temp-file limit.
    fn hand_sort_settings(
        chain: &mut ChainBuilder<'_>,
        owner: &'static str,
        order: crate::commands::sort::SortOrderArg,
        spill: &std::path::Path,
        regime: HandRegime,
    ) -> SortSettings {
        SortSettings {
            owner,
            order: order.into(),
            cell_tag: crate::commands::sort::parse_cell_tag(order).unwrap(),
            key_types: fgumi_sort::KeyTypesSpec::default(),
            temp_codec: fgumi_sort::SpillCodec::default(),
            temp_compression: 1,
            max_temp_files: regime.max_temp_files(),
            tmp_dirs: vec![spill.to_path_buf()],
            sort_stats: false,
            budget: SortBudget { total: regime.budget(), merge: regime.budget() },
            plan: chain.sort_plan().unwrap(),
            threads: chain.spec.threading.num_threads(),
            io_detached: false,
            summary: false,
            spill_reads: fgumi_bam_io::pread::ReadStreamsPolicy::fixed(1),
            verify_crc: false,
            byte_limit: chain.tuning.per_step_byte_limit,
            diagnostics: SortDiagnostics::default(),
            input_labels: None,
            fixed_queues: false,
            gate: SortGate::None,
            merge_notice: None,
        }
    }

    /// The edge at the chain's tail, read by a hand-wired sort.
    fn sort_input<'c>(chain: &'c ChainBuilder<'_>) -> SortInput<'c> {
        SortInput {
            tail: chain.current_tail.unwrap(),
            kind: chain.chain_tail_kind,
            header: &chain.header,
            runtime_header: None,
        }
    }

    /// Wire one sort's core by hand after the chain's tail, as `add_sort`
    /// does: claiming the `sort-io` driver if it runs there and registering
    /// its refill hint under its owner; returns the core and its spill
    /// accounting.
    fn wire_hand_sort_core(
        chain: &mut ChainBuilder<'_>,
        s: &SortSettings,
    ) -> (SortCore, Arc<fgumi_pipeline_io::sort::SpillRunStats>) {
        chain.note_io_detached(s);
        let core = ChainBuilder::wire_sort_core(&chain.pipeline, &sort_input(chain), s).unwrap();
        chain.add_refill_hint(core.refill.clone(), s.owner).unwrap();
        let stats = Arc::clone(&core.probes.spill_stats);
        (core, stats)
    }

    /// The class table a sort's consolidation tail holds, if it has a tail
    /// and the tail holds one.
    fn consolidation_table_of(core: &SortCore) -> Option<Arc<fgumi_sort::QnClassTable>> {
        core.probes.consolidation_class_table.clone().flatten()
    }

    /// Wire one sort stage by hand after the chain's tail; returns its spill
    /// accounting, its merge's class-table probe and its consolidation
    /// tail's class table.
    fn wire_hand_sort_stage(
        chain: &mut ChainBuilder<'_>,
        s: &SortSettings,
    ) -> (
        Arc<fgumi_pipeline_io::sort::SpillRunStats>,
        MergeClassTables,
        Option<Arc<fgumi_sort::QnClassTable>>,
    ) {
        let (core, stats) = wire_hand_sort_core(chain, s);
        let consolidation = consolidation_table_of(&core);
        let group_key_config = chain.bam_group_key_config().unwrap();
        let stage = ChainBuilder::wire_sort_stage(&chain.pipeline, core, s, group_key_config, None);
        chain.current_tail = Some(stage.tail);
        chain.chain_tail_kind = ChainTailKind::DecodedRecordBatch { closed_under_queryname: false };
        (stats, stage.merge_class_tables, consolidation)
    }

    /// How many steps of the built pipeline are named `name`.
    fn steps_named(built: &BuiltPipeline, name: &str) -> usize {
        built.pipeline.stats().snapshot().steps.iter().filter(|s| s.0 == name).count()
    }

    /// The `@HD SO` of `header`.
    fn sort_order_of(header: &Header) -> Option<String> {
        use noodles::sam::header::record::value::map::header::tag::SORT_ORDER;
        header.header().and_then(|hd| hd.other_fields().get(&SORT_ORDER)).map(ToString::to_string)
    }

    /// Sort stages and a sort sink compose in sequence in one pipeline: each
    /// is wired from the core plus a finisher, registers its hint under its
    /// own owner, makes its own spill directory, spills and consolidates (or
    /// not) as its own regime says, and shares the chain's phase caps, and the
    /// output is each sort applied in turn. Each sort's merge and
    /// consolidation tail compare through that sort's own class table, never
    /// an earlier sort's.
    ///
    /// The `queryname_family` cases run two queryname-family sorts in a row.
    /// Only the first can consolidate. The second's input arrives in
    /// lexicographic name order, which for these names
    /// (`A00132:53:HFHJ:<lane>:<tile>:<x>:<y>`, a one-digit lane and a
    /// four-digit tile) agrees with natural order down to the tile, so each
    /// sorted chunk starts after the previous chunk's last name, `SpillGather`
    /// extends one run with every chunk, and one run leaves nothing to
    /// consolidate (it spills 1 run under `Consolidates`).
    #[rstest::rstest]
    #[case::stage_then_sink_in_memory(
        &[
            ("first", crate::commands::sort::SortOrderArg::Queryname, HandRegime::InMemory),
        ],
        HandRegime::InMemory
    )]
    #[case::stage_then_sink_consolidates(
        &[
            ("first", crate::commands::sort::SortOrderArg::Queryname, HandRegime::Consolidates),
        ],
        HandRegime::Consolidates
    )]
    #[case::stage_stage_sink_in_memory(
        &[
            ("first", crate::commands::sort::SortOrderArg::Queryname, HandRegime::InMemory),
            ("second", crate::commands::sort::SortOrderArg::TemplateCoordinate, HandRegime::InMemory),
        ],
        HandRegime::InMemory
    )]
    #[case::stage_stage_sink_consolidates(
        &[
            ("first", crate::commands::sort::SortOrderArg::Queryname, HandRegime::Consolidates),
            ("second", crate::commands::sort::SortOrderArg::TemplateCoordinate, HandRegime::Consolidates),
        ],
        HandRegime::Consolidates
    )]
    #[case::queryname_family_in_memory(
        &[
            ("first", crate::commands::sort::SortOrderArg::Queryname, HandRegime::InMemory),
            ("second", crate::commands::sort::SortOrderArg::QuerynameNatural, HandRegime::InMemory),
        ],
        HandRegime::InMemory
    )]
    #[case::queryname_family_first_consolidates(
        &[
            ("first", crate::commands::sort::SortOrderArg::Queryname, HandRegime::Consolidates),
            ("second", crate::commands::sort::SortOrderArg::QuerynameNatural, HandRegime::InMemory),
        ],
        HandRegime::Consolidates
    )]
    fn sorts_compose_in_sequence(
        #[case] stages: &[(&'static str, crate::commands::sort::SortOrderArg, HandRegime)],
        #[case] last_regime: HandRegime,
    ) {
        use crate::commands::sort::SortOrderArg;
        let tmp = tempfile::tempdir().unwrap();
        let spill = tmp.path().join("spill");
        std::fs::create_dir(&spill).unwrap();
        let (input, header, records) = tie_heavy_bam(tmp.path(), 4_000);
        let mut spec = sort_chain_spec(tmp.path(), input, vec![Stage::Sort]);
        let sort = spec.stage_opts.sort.as_mut().unwrap();
        sort.sort_threads = Some(2);
        sort.merge_threads = Some(2);
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();

        let mut spill_stats = Vec::new();
        let mut class_tables = Vec::new();
        for &(owner, order, regime) in stages {
            let s = hand_sort_settings(&mut chain, owner, order, &spill, regime);
            let (stats, tables, consolidation) = wire_hand_sort_stage(&mut chain, &s);
            spill_stats.push((owner, regime, stats));
            class_tables.push((tables, consolidation));
        }
        let last =
            hand_sort_settings(&mut chain, "last", SortOrderArg::Coordinate, &spill, last_regime);
        let (core, stats) = wire_hand_sort_core(&mut chain, &last);
        spill_stats.push(("last", last_regime, stats));
        let consolidation = consolidation_table_of(&core);
        let dest = chain.main_sort_dest(last.order).unwrap();
        let sink = chain.wire_sort_sink(core, &last, dest).unwrap();
        class_tables.push((sink.merge_class_tables, consolidation));
        // Each sort's merge, and its consolidation tail if it has one,
        // compares through that sort's own class table, and no two sorts
        // share one.
        for (i, ((sort, merge), consolidation)) in class_tables.iter().enumerate() {
            let merge = merge.as_ref().expect("SortMerge carries a class table");
            assert!(Arc::ptr_eq(sort, merge), "sort {i}: one table for the sort and its merge");
            if let Some(consolidation) = consolidation {
                assert!(
                    Arc::ptr_eq(sort, consolidation),
                    "sort {i}: one table for the sort and its consolidation"
                );
            }
            for ((other, _), _) in &class_tables[..i] {
                assert!(!Arc::ptr_eq(sort, other), "sort {i} shares an earlier sort's table");
            }
        }
        chain.current_tail = Some(sink.tail);
        chain.chain_tail_kind = ChainTailKind::Written;
        chain.add_sink().unwrap();

        let sorts = stages.len() + 1;
        assert_eq!(std::fs::read_dir(&spill).unwrap().count(), sorts, "one spill dir per sort");
        let owners: Vec<&str> = chain.refill_hints.iter().map(|(_, o)| *o).collect();
        let want_owners: Vec<&str> =
            stages.iter().map(|(o, _, _)| *o).chain(std::iter::once("last")).collect();
        assert_eq!(owners, want_owners);
        assert_eq!(sort_order_of(&chain.header).as_deref(), Some("coordinate"));
        let plan = chain.sort_plan().unwrap();
        let built = chain.build().unwrap();
        assert_eq!(steps_named(&built, "SortMerge"), sorts);
        assert_eq!(steps_named(&built, "WriteBgzfFile"), 1);
        assert_eq!(steps_named(&built, "PreadSpillSlices"), sorts);
        // Every capped step of every sort holds one of the chain's two caps
        // (a phased supply step holds both).
        let caps = built.pipeline.phase_caps();
        assert!(caps.iter().any(|(s, _)| *s == "PreadSpillSlices"), "{caps:?}");
        let (phase1, phase2) = (plan.caps.phase1.unwrap(), plan.caps.phase2.unwrap());
        for (step, cap) in &caps {
            assert!(
                std::ptr::eq(*cap, Arc::as_ptr(&phase1))
                    || std::ptr::eq(*cap, Arc::as_ptr(&phase2)),
                "{step} holds a cap of its own"
            );
        }

        built.run().unwrap();
        for (owner, regime, stats) in &spill_stats {
            regime.assert_ran(stats, owner);
        }
        let mut want: Vec<Vec<u8>> =
            records.iter().map(|r| AsRef::<[u8]>::as_ref(r).to_vec()).collect();
        for order in
            stages.iter().map(|(_, o, _)| *o).chain(std::iter::once(SortOrderArg::Coordinate))
        {
            let raw: Vec<fgumi_raw_bam::RawRecord> =
                want.into_iter().map(fgumi_raw_bam::RawRecord::from).collect();
            want = fgumi_pipeline_io::sort::testing::reference_sort(
                order.into(),
                &header,
                &raw,
                crate::commands::sort::parse_cell_tag(order).unwrap(),
            );
        }
        assert_eq!(bam_record_bytes(&tmp.path().join("out.bam")), want);
    }

    /// Two sort sinks terminate two tails of one pipeline, each fed its own
    /// records: a sort sink writes the destination its caller names, not only
    /// the chain's main output, compresses as that destination says, leaves
    /// the main output's header and its pending runtime transform alone, and
    /// spills and consolidates (or not) apart from the other sort.
    #[rstest::rstest]
    fn two_sort_sinks_terminate_two_tails(
        #[values(HandRegime::InMemory, HandRegime::Consolidates)] regime: HandRegime,
    ) {
        use crate::commands::sort::SortOrderArg;
        let tmp = tempfile::tempdir().unwrap();
        let spill = tmp.path().join("spill");
        std::fs::create_dir(&spill).unwrap();
        let (header, main_records) = fgumi_pipeline_io::sort::testing::tie_heavy_records(4_000, 11);
        let (_, second_records) = fgumi_pipeline_io::sort::testing::tie_heavy_records(4_000, 12);
        assert_ne!(main_records, second_records, "the two streams carry different records");
        let (tx1, rx1) =
            crossbeam_channel::unbounded::<fgumi_pipeline_io::source::RecordStreamItem>();
        let (tx2, rx2) =
            crossbeam_channel::unbounded::<fgumi_pipeline_io::source::RecordStreamItem>();
        tx1.send(Ok(main_records.clone())).unwrap();
        tx2.send(Ok(second_records.clone())).unwrap();
        drop((tx1, tx2));
        let mut spec =
            sort_chain_spec(tmp.path(), tmp.path().join("unused.bam"), vec![Stage::Sort]);
        spec.source = SourceSpec::RecordStream {
            header: Box::new(header.clone()),
            stream: Arc::new(parking_lot::Mutex::new(Some(rx1))),
        };
        // The main output's level, apart from the second destination's (1).
        spec.compression.compression_level = 6;
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        let first_tail = chain.current_tail.unwrap();
        let second_tail =
            chain.pipeline.append_source(fgumi_pipeline_io::source::RecordStreamSource::new(
                rx2,
                chain.tuning.per_step_byte_limit,
            ));
        // The main output's header resolves at run time (as after an
        // aligner), so its sort-order rewrite is a pending transform.
        let handle = crate::pipeline::core::header::HeaderHandle::new();
        chain.pending_header_handle = Some(handle.clone());

        let ((sink, other, main_stats, second_stats), settings) = step_settings::capture(|| {
            let main =
                hand_sort_settings(&mut chain, "sort", SortOrderArg::Queryname, &spill, regime);
            let (core, main_stats) = wire_hand_sort_core(&mut chain, &main);
            let dest = chain.main_sort_dest(main.order).unwrap();
            assert!(
                matches!(dest.header, OutputHeader::Pending { transform: Some(_), .. }),
                "the main destination waits on the handle and rewrites its sort order"
            );
            assert!(
                chain.pending_header_handle.is_none() && chain.pending_header_transform.is_none()
            );
            let sink = chain.wire_sort_sink(core, &main, dest).unwrap();
            assert_ne!(sink.tail, first_tail);

            chain.current_tail = Some(second_tail);
            let second = hand_sort_settings(
                &mut chain,
                "second-sort",
                SortOrderArg::Coordinate,
                &spill,
                regime,
            );
            let (core, second_stats) = wire_hand_sort_core(&mut chain, &second);
            let second_header =
                fgumi_sort::create_output_header(SortOrderArg::Coordinate.into(), &header);
            let dest = OutputDest {
                path: tmp.path().join("second.bam"),
                cram_name: None,
                index: None,
                header: OutputHeader::Eager(Box::new(second_header)),
                compression_level: 1,
                level_flag: "--compression-level",
                creation: OutputCreation::Now,
            };
            let other = chain.wire_sort_sink(core, &second, dest).unwrap();
            (sink, other, main_stats, second_stats)
        });
        assert_ne!(other.tail, sink.tail);
        // The second sink neither rewrote the main output's header nor
        // installed a pending handle or transform.
        assert_eq!(sort_order_of(&chain.header).as_deref(), Some("queryname"));
        assert!(chain.pending_header_handle.is_none() && chain.pending_header_transform.is_none());
        // Each merge compresses at its own destination's level, as its
        // output compressor does.
        let output_settings: Vec<&str> = settings
            .iter()
            .map(String::as_str)
            .filter(|l| l.starts_with("SortMerge") || l.starts_with("BgzfCompress"))
            .collect();
        assert_eq!(
            output_settings,
            [
                "SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 6, index_bam: false })",
                "BgzfCompress<OutputBlock>: level=6 index=false capped=false",
                "SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 1, index_bam: false })",
                "BgzfCompress<OutputBlock>: level=1 index=false capped=false",
            ]
        );
        chain.current_tail = Some(sink.tail);
        chain.chain_tail_kind = ChainTailKind::Written;
        chain.add_sink().unwrap();

        let owners: Vec<&str> = chain.refill_hints.iter().map(|(_, o)| *o).collect();
        assert_eq!(owners, ["sort", "second-sort"]);
        let built = chain.build().unwrap();
        assert_eq!(steps_named(&built, "SortMerge"), 2);
        assert_eq!(steps_named(&built, "WriteBgzfFile"), 2);
        for (step, label) in built.pipeline.detached_drivers() {
            assert!(matches!(label, "sort-coord" | "sort-io"), "{step} on {label}");
        }
        // The header resolved at run time carries a line the build-time
        // header lacks: the main output must be written from it, not from
        // the eagerly rewritten build-time header.
        let runtime_comment = bstr::BString::from("resolved at run time");
        let mut resolved = header.clone();
        resolved.comments_mut().push(runtime_comment.clone());
        handle.set(resolved).unwrap();
        built.run().unwrap();
        regime.assert_ran(&main_stats, "sort");
        regime.assert_ran(&second_stats, "second-sort");

        for (path, order, so, records, runtime) in [
            (tmp.path().join("out.bam"), SortOrderArg::Queryname, "queryname", &main_records, true),
            (
                tmp.path().join("second.bam"),
                SortOrderArg::Coordinate,
                "coordinate",
                &second_records,
                false,
            ),
        ] {
            let want = fgumi_pipeline_io::sort::testing::reference_sort(
                order.into(),
                &header,
                records,
                None,
            );
            assert_eq!(bam_record_bytes(&path), want, "{}", path.display());
            let (_, written) = fgumi_bam_io::create_raw_bam_reader(&path, 1).unwrap();
            assert_eq!(sort_order_of(&written).as_deref(), Some(so), "{}", path.display());
            assert_eq!(
                written.comments().contains(&runtime_comment),
                runtime,
                "{}: the runtime-resolved header's @CO",
                path.display()
            );
        }
    }

    /// Two sorts may not both run their writers on the one `sort-io` driver
    /// (checked in debug builds).
    #[cfg(debug_assertions)]
    #[test]
    #[should_panic(expected = "first and second both run their writers on the sort-io driver")]
    fn a_second_io_detached_sort_is_rejected() {
        use crate::commands::sort::SortOrderArg;
        let tmp = tempfile::tempdir().unwrap();
        let (input, _, _) = tie_heavy_bam(tmp.path(), 300);
        let spec = sort_chain_spec(tmp.path(), input, vec![Stage::Sort]);
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        for owner in ["first", "second"] {
            let mut s = hand_sort_settings(
                &mut chain,
                owner,
                SortOrderArg::Queryname,
                tmp.path(),
                HandRegime::InMemory,
            );
            s.io_detached = true;
            wire_hand_sort_stage(&mut chain, &s);
        }
    }

    /// Two sorts registering their hints under one owner is the existing
    /// duplicate-owner error.
    #[test]
    fn a_second_refill_hint_for_one_owner_is_rejected() {
        use crate::commands::sort::SortOrderArg;
        let tmp = tempfile::tempdir().unwrap();
        let (input, _, _) = tie_heavy_bam(tmp.path(), 300);
        let spec = sort_chain_spec(tmp.path(), input, vec![Stage::Sort]);
        let mut chain = ChainBuilder::new(&spec).unwrap();
        chain.add_source().unwrap();
        let s = hand_sort_settings(
            &mut chain,
            "sort",
            SortOrderArg::Queryname,
            tmp.path(),
            HandRegime::InMemory,
        );
        wire_hand_sort_stage(&mut chain, &s);
        let core = ChainBuilder::wire_sort_core(&chain.pipeline, &sort_input(&chain), &s).unwrap();
        let err = chain.add_refill_hint(core.refill, "sort").unwrap_err();
        assert_eq!(err.to_string(), "the sort stage added a refill hint twice");
    }

    /// Pin the override warning `build` logs: a warning is emitted only when the
    /// `--pool-scheduler` override forces a direction *opposite* the automatic
    /// per-chain choice (drain-first over an upstream-first auto, or chain-order
    /// over a drain-first auto). `Auto`, and an override that already agrees with
    /// the automatic choice, warn nothing — so a benchmark log flags only the
    /// runs where the knob actually changed the scheduler.
    #[rstest::rstest]
    #[case::auto_never_warns_off(PoolScheduler::Auto, false, None)]
    #[case::auto_never_warns_on(PoolScheduler::Auto, true, None)]
    #[case::drain_first_forces_over_auto_off(
        PoolScheduler::DrainFirst,
        false,
        Some(
            "--pool-scheduler drain-first: forcing downstream-first dispatch \
              (diagnostic override of the automatic per-chain choice)"
        )
    )]
    #[case::drain_first_agrees_with_auto_on(PoolScheduler::DrainFirst, true, None)]
    #[case::chain_order_forces_over_auto_on(
        PoolScheduler::ChainOrder,
        true,
        Some(
            "--pool-scheduler chain-order: forcing upstream-first dispatch \
              (diagnostic override of the automatic per-chain choice)"
        )
    )]
    #[case::chain_order_agrees_with_auto_off(PoolScheduler::ChainOrder, false, None)]
    fn pool_scheduler_override_warning_matrix(
        #[case] pool_override: PoolScheduler,
        #[case] auto_wants_drain_first: bool,
        #[case] expected: Option<&str>,
    ) {
        assert_eq!(
            pool_scheduler_override_warning(pool_override, auto_wants_drain_first),
            expected,
            "{pool_override:?} over auto={auto_wants_drain_first}: warning mismatch"
        );
    }

    /// `umi_cache_enabled` combines `stages_want_umi_cache` with the `--no-umi`
    /// override (see its doc comment / `bam_group_key_config`'s doc comment for
    /// the full rationale): `--no-umi` must suppress the cache even when `Group`
    /// or `Dedup` is present, matching the non-chain paths
    /// (`GroupReadsByUmi::execute`, `MarkDuplicates::execute`), which skip
    /// `GroupKeyConfig::with_umi_tag` under `--no-umi` because neither ever
    /// calls `Template::cached_umi()` in that mode.
    #[test]
    fn umi_cache_enabled_respects_no_umi_for_group_and_dedup() {
        use crate::pipeline::chains::Stage;

        assert!(
            umi_cache_enabled(&[Stage::Group], false),
            "Group without --no-umi must enable the UMI-position cache"
        );
        assert!(
            !umi_cache_enabled(&[Stage::Group], true),
            "Group with --no-umi must NOT enable the UMI-position cache"
        );
        assert!(
            umi_cache_enabled(&[Stage::Dedup], false),
            "Dedup without --no-umi must enable the UMI-position cache"
        );
        assert!(
            !umi_cache_enabled(&[Stage::Dedup], true),
            "Dedup with --no-umi must NOT enable the UMI-position cache"
        );
        assert!(
            !umi_cache_enabled(&[Stage::Sort], true),
            "a chain with neither Group nor Dedup must stay disabled regardless of --no-umi"
        );
    }

    /// Direct wiring check for `bam_group_key_config`: a `Dedup` chain must
    /// thread the `umi_cache_enabled` gate into the returned `GroupKeyConfig`,
    /// so the config carries `umi_tag = Some(RX)` by default and `None` under
    /// `--no-umi`. The sibling `stages_want_umi_cache`/`umi_cache_enabled` tests
    /// prove the *gate*; this proves the gate is actually reflected in the
    /// `GroupKeyConfig` the decode path consumes.
    #[rstest::rstest]
    #[case::dedup_with_umi(false, Some(*crate::sam::SamTag::RX))]
    #[case::dedup_no_umi(true, None)]
    fn bam_group_key_config_umi_tag_for_dedup(
        #[case] no_umi: bool,
        #[case] expected_umi_tag: Option<[u8; 2]>,
    ) {
        use clap::Parser;
        let mut args = vec!["dedup", "--input", "in.bam", "--output", "out.bam"];
        if no_umi {
            args.push("--no-umi");
        }
        let dedup = crate::commands::dedup::MarkDuplicates::try_parse_from(args)
            .expect("failed to parse dedup args");
        let mut spec = empty_spec(vec![Stage::Dedup]);
        spec.stage_opts.dedup = Some(dedup.opts);
        let builder = chain_builder_for_stages(&spec);
        assert_eq!(builder.bam_group_key_config().expect("builds").umi_tag, expected_umi_tag);
    }

    /// `add_copy_umi` refuses an intermediate position: copy-umi is a terminal,
    /// standalone per-record transform (`CopyUmi::execute` only ever composes it
    /// as the sole, last stage), so composing it before another stage must bail
    /// rather than build an unsupported chain. Exercises the guard directly — it
    /// precedes the options/`current_tail` reads — pinning a defensive branch the
    /// CLI never reaches.
    #[test]
    fn add_copy_umi_rejects_intermediate_position() {
        let spec = empty_spec(vec![Stage::CopyUmi]);
        let mut builder = chain_builder_for_stages(&spec);
        let err = builder
            .add_copy_umi(StagePosition::Intermediate)
            .expect_err("intermediate copy-umi must be rejected");
        assert!(
            err.to_string().contains("intermediate copy-umi not implemented"),
            "unexpected error: {err}"
        );
    }

    /// An intermediate filter must be followed by realign (the only stage that
    /// consumes its decoded kept records). Any other next stage, or none, is
    /// rejected before the options or the input are read; a following realign
    /// passes the guard (and here fails later, on the placeholder header's order, so
    /// no step is appended to the placeholder tail).
    #[rstest::rstest]
    #[case::realign_next(
        vec![Stage::Filter, Stage::Realign, Stage::Sort],
        "was not queryname sorted or query grouped"
    )]
    #[case::sort_next(vec![Stage::Filter, Stage::Sort], "can only be followed by realign")]
    #[case::nothing_next(vec![Stage::Filter], "can only be followed by realign")]
    fn add_filter_intermediate_requires_realign_next(
        #[case] stages: Vec<Stage>,
        #[case] expected: &str,
    ) {
        let mut spec = empty_spec(stages);
        spec.stage_opts.filter = Some(filter_opts(true));
        let mut builder = chain_builder_for_stages(&spec);
        builder.current_tail = Some((StepIdx(0), BranchIdx(0)));
        let err = builder
            .add_filter(StagePosition::Intermediate)
            .expect_err("the placeholder header has no order");
        let err = format!("{err:#}");
        assert!(err.contains(expected), "unexpected error: {err}");
    }

    /// `add_copy_umi` refuses a non-record-stream upstream tail: like filter/clip
    /// it consumes a `DecodedRecordBatch`, so a tail emitting grouped templates
    /// must bail rather than mis-wire the step onto an incompatible input.
    /// Exercises the guard directly by seeding a `BamTemplateBatch` tail.
    #[test]
    fn add_copy_umi_rejects_non_record_stream_tail() {
        let spec = empty_spec(vec![Stage::CopyUmi]);
        let mut builder = chain_builder_for_stages(&spec);
        builder.chain_tail_kind = ChainTailKind::BamTemplateBatch;
        let err = builder
            .add_copy_umi(StagePosition::Terminal)
            .expect_err("copy-umi after a grouped-template tail must be rejected");
        assert!(
            err.to_string().contains("requires a record-stream input"),
            "unexpected error: {err}"
        );
    }

    /// `add_retag`'s widened tail-kind guard still rejects a non-record-stream
    /// tail: it accepts `DecodedRecordBatch`/`RecordBatch` but must bail on a
    /// grouped-template tail rather than mis-wire the step onto an incompatible
    /// input. Exercises the guard directly by seeding a `BamTemplateBatch` tail.
    #[test]
    fn add_retag_rejects_non_record_stream_tail() {
        let spec = empty_spec(vec![Stage::Retag]);
        let mut builder = chain_builder_for_stages(&spec);
        builder.chain_tail_kind = ChainTailKind::BamTemplateBatch;
        let err = builder
            .add_retag(StagePosition::Terminal)
            .expect_err("retag after a grouped-template tail must be rejected");
        assert!(
            err.to_string().contains("requires a record-stream input"),
            "unexpected error: {err}"
        );
    }

    /// The positive complement to `add_retag_rejects_non_record_stream_tail`: a
    /// `RecordBatch` tail (the decode-free BAM fast path) is *accepted* by
    /// `add_retag`, which takes the `chain_tail_kind == RecordBatch` dispatch arm
    /// and wires a process step onto it. Seeds a real `RecordBatch`-emitting
    /// preamble as the tail (via `build_bam_record_batch_preamble`), a stdin
    /// source so the input-existence check is skipped, and one retag op, then
    /// asserts the call succeeds and advances the chain tail (a process step was
    /// appended, rather than the guard bailing).
    ///
    /// Which of the two factories runs on that arm (the borrowed-record
    /// `build_retag_process_step_raw` vs the owned-record
    /// `build_retag_process_step`) is not observable from the type-erased graph
    /// here: both register under the step name `"RetagProcess"`, and the
    /// `RecordBatch`/`DecodedRecordBatch` input distinction is compile-time. That
    /// a `RecordBatch` tail actually drives the `_raw` step at runtime is covered
    /// by the `retag_raw_and_decoded_paths_match` integration test, whose
    /// BAM-source (raw fast path) success assertion would fail on a downcast
    /// panic if the decoded factory were mis-wired onto a `RecordBatch` tail.
    #[test]
    fn add_retag_accepts_record_batch_tail() {
        use crate::commands::retag::{RetagOp, RetagOptions};
        use std::path::PathBuf;

        let mut spec = empty_spec(vec![Stage::Retag]);
        // Stdin source: `add_retag` skips the input-file existence check.
        spec.source = SourceSpec::Bam(PathBuf::from("-"));
        spec.stage_opts.retag = Some(RetagOptions {
            operations: vec!["RX::copy::BX".parse::<RetagOp>().expect("valid retag op")],
            metrics: None,
        });

        let mut builder = chain_builder_for_stages(&spec);
        // Seed a real borrowed-`RecordBatch` decode-free preamble as the tail;
        // the reader is never read (the pipeline is built, not run).
        let reader: Box<dyn std::io::Read + Send> = Box::new(std::io::empty());
        let tail = builder.build_bam_record_batch_preamble(
            RecordFront::Bgzf(reader),
            Header::default(),
            None,
        );
        builder.current_tail = Some(tail);
        builder.chain_tail_kind = ChainTailKind::RecordBatch;

        builder
            .add_retag(StagePosition::Terminal)
            .expect("retag must accept a RecordBatch (decode-free fast-path) tail");
        assert_ne!(
            builder.current_tail,
            Some(tail),
            "add_retag must append a process step onto the RecordBatch tail"
        );
    }

    /// `resolve_memory_budget` (the function `add_sort` feeds
    /// `PhaseThreads::memory_budget_threads` into) scales a `Fixed` per-thread
    /// budget linearly with the thread count, so a larger budget-thread count
    /// yields a larger budget. This pins that scaling in isolation; the thread
    /// count itself comes from `PhaseThreads::memory_budget_threads`, pinned by
    /// the `phase_threads_*` tests in `commands::common`.
    /// `MemoryLimit::Auto` cannot be used here: it clamps to available memory, so
    /// both calls return ~available and integer division makes `b8 <= b2` — a
    /// false RED.
    #[test]
    fn resolve_memory_budget_scales_with_thread_count() {
        use crate::commands::common::{MemoryLimit, MemoryReserve, resolve_memory_budget};
        let fixed = MemoryLimit::Fixed(64 * 1024 * 1024);
        let per_thread = true;
        let b2 = resolve_memory_budget(fixed, MemoryReserve::Auto, 2, per_thread).unwrap();
        let b8 = resolve_memory_budget(fixed, MemoryReserve::Auto, 8, per_thread).unwrap();
        assert!(b8 > b2, "Fixed per-thread budget scales with thread count");
    }
}

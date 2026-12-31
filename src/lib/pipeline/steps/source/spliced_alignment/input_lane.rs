//! Converting multi-input records, and renaming their RG and PG IDs, on the
//! worker pool.
//!
//! Used when at least one input is not BGZF or has IDs that clash with
//! another's. The reader only reads (and removes plain gzip, which cannot be
//! split); everything else done per byte or per record is parallel:
//!
//! ```text
//! ReadInputChunks    Serial (reader)  compressed blocks, BAM bytes, SAM lines or
//!                                     CRAM slices
//!   ↓
//! DecodeInputs       Parallel         blocks, SAM lines or slices → BAM bytes
//!   ↓
//! CutInputRecords    Serial           BAM bytes → whole records, by length prefix
//!   ↓
//! FrameRecords       Parallel         validate and rename if the input's IDs are;
//!                                     frame as stored blocks
//!   ↓
//! EmitSplicedBlocks  Serial           number the blocks; warn in record order
//!   ↓ BgzfBlock, tagged with its input: what the sort's arena front reads
//! ```
//!
//! Each step turns one item into one item under the reader's dense serial (the
//! last splits it into its blocks), so records keep their input order. Blocks of
//! BGZF inputs that are not renamed pass through untouched.
//!
//! # Invariants
//!
//! - A record is renamed before the sort front gives its bytes a place, so a new
//!   ID of another length moves nothing, and every key is read from final bytes.
//! - Chunk and block cuts depend only on the inputs, never on thread count or
//!   read sizes, so neither do the sort's runs.
//! - An item holds a [`DecodeLease`] for its estimated memory from the read until
//!   its last block is handed on, so items take at most the lane's allowance (or
//!   one larger item). Once it is decoded, the lease shrinks to what is left.
//!   Not charged: the chunk waiting to be admitted; what a record that straddles
//!   chunks takes beyond its last chunk's lease (gathered, then framed again),
//!   which matters only for records longer than a chunk; and the reference
//!   sequences htslib loads for a CRAM and its codecs' per-thread tables. Only one
//!   CRAM is open at a time, so there is one copy of the reference.

use std::collections::{BTreeMap, VecDeque};
use std::io;
use std::ops::Range;
use std::sync::Arc;

use fgumi_bam_io::header::translate::{TagTranslation, TagTranslationCounts, UndeclaredTag};
use fgumi_bgzf::{Decompressor, InlineBgzfCompressor, RawBgzfBlock};
use fgumi_pipeline_core::step::{Affinity, Step, StepCtx, StepKind, StepOutcome, StepProfile};
use fgumi_pipeline_core::{
    BranchOrdering, CounterSpec, HeapSize, HeldRetry, HeldSlot, Ordered, OrderedBytesSingle,
    PhaseCap, QueueSpec, StepCapRef, Unpushed, admit_input, external_wait,
};
use fgumi_pipeline_io::BgzfBlock;
use fgumi_pipeline_io::decode_budget::{DecodeBudget, DecodeLease};
use fgumi_pipeline_io::sort::RAISE_SORT_MEMORY;
use fgumi_pipeline_io::types::walk_framed_records;
use log::warn;
use noodles::sam::Header;

use super::{SplicedBlocks, SplicedEvent, ends_inside_header, name_input, take_stored_blocks};
use crate::pipeline::steps::parse::sam::encode_sam_chunk;
use crate::pipeline::steps::types::SamChunk;

/// Blocks per chunk: about 1 MiB of BAM. A constant, not the tuning's
/// thread-dependent batch size, so that the blocks the lane frames, and with
/// them the sort's runs, are the same at any thread count.
const CHUNK_BLOCKS: usize = 16;

/// Items a serial step handles per dispatch.
const ITEMS_PER_DISPATCH: usize = 8;

/// The lane's share of a sort budget of `max_memory` bytes. A CRAM slice takes
/// about 32 MB to decode, so with a CRAM input the share may be larger, or few
/// slices could be decoded at once.
pub(crate) fn lane_memory(max_memory: usize, has_cram: bool) -> usize {
    let most = if has_cram { 512 } else { 64 };
    (max_memory / 8).min(most * 1024 * 1024)
}

/// What the lane's steps know about the inputs, by input index.
pub(super) struct LaneContext {
    /// How errors and warnings name each input.
    pub(super) labels: Vec<String>,
    /// Uncompressed length of each input's own BAM header.
    pub(super) header_lengths: Vec<u64>,
    /// Whether each input's records are renamed.
    pub(super) renamed: Vec<bool>,
    /// The reconciled header; its reference sequences are every input's.
    pub(super) header: Header,
    pub(super) translation: TagTranslation,
    pub(super) verify_crc: bool,
}

impl LaneContext {
    fn name_error<T>(&self, source: u32, result: io::Result<T>) -> io::Result<T> {
        result.map_err(|error| name_input(&self.labels[source as usize], &error))
    }
}

/// A splice with inputs to convert or rename, before its steps are wired.
pub struct InputLane {
    blocks: SplicedBlocks,
    context: Arc<LaneContext>,
}

/// The lane's steps, in chain order.
pub(crate) struct InputLaneSteps {
    pub(crate) read: ReadInputChunks,
    pub(crate) decode: LaneMap<DecodeInputs>,
    pub(crate) cut: CutInputRecords,
    pub(crate) frame: LaneMap<FrameRecords>,
    pub(crate) emit: EmitSplicedBlocks,
}

impl InputLane {
    pub(super) fn new(blocks: SplicedBlocks, context: LaneContext) -> Self {
        Self { blocks, context: Arc::new(context) }
    }

    /// The lane's steps. `memory` is their shared allowance ([`lane_memory`]),
    /// `max_record` the longest record the sort could hold, `byte_limit` each
    /// output queue's bound, and `cap` the sort's phase-1 cap, shared by the
    /// parallel steps.
    pub(crate) fn into_steps(
        self,
        memory: usize,
        max_record: usize,
        byte_limit: u64,
        cap: Option<&Arc<PhaseCap>>,
    ) -> InputLaneSteps {
        let Self { blocks, context } = self;
        InputLaneSteps {
            read: ReadInputChunks {
                chunks: Some(ChunkReader { blocks, next: None }),
                next_serial: 0,
                budget: DecodeBudget::new(memory as u64),
                pending: None,
                held: HeldSlot::new(),
                byte_limit,
            },
            decode: LaneMap::new(DecodeInputs::new(Arc::clone(&context)), byte_limit, cap),
            cut: CutInputRecords {
                context: Arc::clone(&context),
                max_record,
                current: None,
                held: HeldSlot::new(),
                byte_limit,
            },
            frame: LaneMap::new(FrameRecords::new(Arc::clone(&context)), byte_limit, cap),
            emit: EmitSplicedBlocks {
                warnings: UndeclaredWarnings::new(context),
                next_serial: 0,
                pending: VecDeque::new(),
                lease: None,
                held: HeldSlot::new(),
                byte_limit,
            },
        }
    }
}

// ── Items ───────────────────────────────────────────────────────────────────

/// One piece of one input on its way through the lane.
pub(crate) struct LaneItem<P> {
    /// Position in the whole splice; dense.
    serial: u64,
    /// The input's index.
    source: u32,
    /// Whether this is the input's last item (which may be empty).
    end_of_input: bool,
    lease: DecodeLease,
    payload: P,
}

impl<P> LaneItem<P> {
    /// The same piece with its payload turned into `f` of it.
    fn try_map<Q>(self, f: impl FnOnce(P) -> io::Result<Q>) -> io::Result<LaneItem<Q>> {
        let Self { serial, source, end_of_input, lease, payload } = self;
        Ok(LaneItem { serial, source, end_of_input, lease, payload: f(payload)? })
    }
}

impl<P: HeapSize> HeapSize for LaneItem<P> {
    fn heap_size(&self) -> usize {
        self.payload.heap_size()
    }
}

impl<P: HeapSize> Ordered for LaneItem<P> {
    fn ordinal(&self) -> u64 {
        self.serial
    }
}

fn blocks_heap_size(blocks: &[RawBgzfBlock]) -> usize {
    blocks.iter().map(|block| block.data.capacity()).sum()
}

/// An input's bytes: `Ready` blocks go to the sort as they are; `Convert` holds
/// what the last step made of an input to be converted or renamed.
pub(crate) enum Payload<T> {
    Ready(Vec<RawBgzfBlock>),
    Convert(T),
}

/// A piece of an input as read.
pub(crate) enum Encoded {
    /// Compressed blocks of a renamed input, its own header included.
    Blocks(Vec<RawBgzfBlock>),
    /// BAM bytes, the input's own header included.
    Bam(Vec<u8>),
    /// Whole lines of records.
    Sam(SamChunk),
    /// A slice of records, compressed, and about how much memory decoding it takes.
    #[cfg(feature = "cram")]
    Cram { job: fgumi_htslib::SliceJob, decode_memory: u64, open: super::OpenCram },
}

/// BAM bytes that may begin and end inside the header or a record.
pub(crate) struct BamBytes(Vec<u8>);

/// Whole length-prefixed records.
#[derive(Debug, Default)]
pub(crate) struct RecordSpan {
    /// The record that began in an earlier chunk, completed; empty if none.
    lead: Vec<u8>,
    bytes: Vec<u8>,
    /// Where `bytes` holds whole records.
    records: Range<usize>,
}

/// Blocks ready for the sort, and what renaming their records found.
#[derive(Default)]
pub(crate) struct FramedBlocks {
    blocks: Vec<RawBgzfBlock>,
    undeclared: UndeclaredTags,
}

impl<T: HeapSize> HeapSize for Payload<T> {
    fn heap_size(&self) -> usize {
        match self {
            Self::Ready(blocks) => blocks_heap_size(blocks),
            Self::Convert(inner) => inner.heap_size(),
        }
    }
}

impl HeapSize for Encoded {
    fn heap_size(&self) -> usize {
        match self {
            Self::Blocks(blocks) => blocks_heap_size(blocks),
            Self::Bam(bytes) => bytes.capacity(),
            Self::Sam(lines) => lines.heap_size(),
            #[cfg(feature = "cram")]
            Self::Cram { job, .. } => usize::try_from(job.compressed_bytes()).unwrap_or(usize::MAX),
        }
    }
}

impl HeapSize for BamBytes {
    fn heap_size(&self) -> usize {
        self.0.capacity()
    }
}

impl HeapSize for RecordSpan {
    fn heap_size(&self) -> usize {
        self.lead.capacity() + self.bytes.capacity()
    }
}

impl HeapSize for FramedBlocks {
    fn heap_size(&self) -> usize {
        blocks_heap_size(&self.blocks)
    }
}

// ── ReadInputChunks ─────────────────────────────────────────────────────────

/// A chunk not yet admitted to the lane.
struct Chunk {
    source: u32,
    end_of_input: bool,
    payload: Payload<Encoded>,
}

impl Chunk {
    /// The chunk's size as read.
    fn read_size(&self) -> u64 {
        match &self.payload {
            Payload::Ready(blocks) | Payload::Convert(Encoded::Blocks(blocks)) => {
                blocks.iter().map(|block| block.len() as u64).sum()
            }
            Payload::Convert(Encoded::Bam(bytes)) => bytes.len() as u64,
            Payload::Convert(Encoded::Sam(lines)) => lines.bytes.len() as u64,
            #[cfg(feature = "cram")]
            Payload::Convert(Encoded::Cram { job, .. }) => job.compressed_bytes(),
        }
    }

    /// The memory the chunk is charged: what was read and, for a CRAM slice, what
    /// decoding it is estimated to take. Otherwise, unless it passes through, its
    /// BAM bytes and the blocks framed from them, which longer IDs make slightly
    /// larger than this. SAM text is taken to be as long as its BAM, which is
    /// nearly always shorter.
    fn memory(&self) -> u64 {
        let copies = match &self.payload {
            Payload::Ready(_) => 0,
            Payload::Convert(Encoded::Blocks(blocks)) => {
                2 * blocks.iter().map(|block| block.uncompressed_size() as u64).sum::<u64>()
            }
            // The bytes read are the BAM bytes.
            Payload::Convert(Encoded::Bam(bytes)) => bytes.len() as u64,
            Payload::Convert(Encoded::Sam(lines)) => 2 * lines.bytes.len() as u64,
            #[cfg(feature = "cram")]
            Payload::Convert(Encoded::Cram { decode_memory, .. }) => *decode_memory,
        };
        self.read_size().saturating_add(copies)
    }
}

/// Groups a splice's blocks into chunks of one input and one kind. Its other
/// pieces are a chunk each.
struct ChunkReader {
    blocks: SplicedBlocks,
    /// Read, but belonging to the next chunk.
    next: Option<(u32, SplicedEvent)>,
}

impl ChunkReader {
    fn next_chunk(&mut self) -> io::Result<Option<Chunk>> {
        let mut current: Option<(u32, bool)> = None;
        let mut blocks = Vec::new();
        let mut end_of_input = false;
        while blocks.len() < CHUNK_BLOCKS {
            let (source, event) = match self.next.take() {
                Some(event) => event,
                None => match self.blocks.next_event()? {
                    Some(event) => event,
                    None => break,
                },
            };
            let (rename, block) = match event {
                SplicedEvent::Piece(piece) if current.is_none() => {
                    let payload = Payload::Convert(piece);
                    return Ok(Some(Chunk { source, end_of_input: false, payload }));
                }
                SplicedEvent::Piece(_) => {
                    self.next = Some((source, event));
                    break;
                }
                SplicedEvent::End => {
                    // The chunk so far, if any, is this input's: an input's end
                    // directly follows its blocks.
                    current.get_or_insert((source, false));
                    end_of_input = true;
                    break;
                }
                SplicedEvent::Ready(block) => (false, block),
                SplicedEvent::Rename(block) => (true, block),
            };
            if *current.get_or_insert((source, rename)) != (source, rename) {
                let event = if rename { SplicedEvent::Rename } else { SplicedEvent::Ready };
                self.next = Some((source, event(block)));
                break;
            }
            blocks.push(block);
        }
        Ok(current.map(|(source, rename)| Chunk {
            source,
            end_of_input,
            payload: if rename {
                Payload::Convert(Encoded::Blocks(blocks))
            } else {
                Payload::Ready(blocks)
            },
        }))
    }
}

/// The lane's source: pieces of the inputs, read in input order.
pub(crate) struct ReadInputChunks {
    chunks: Option<ChunkReader>,
    next_serial: u64,
    budget: Arc<DecodeBudget>,
    /// Read, but waiting for the allowance.
    pending: Option<Chunk>,
    held: HeldSlot<Unpushed<LaneItem<Payload<Encoded>>>>,
    byte_limit: u64,
}

const CHUNKS: usize = 0;
const BYTES_READ: usize = 1;

impl Step for ReadInputChunks {
    type Input = ();
    type Outputs = OrderedBytesSingle<LaneItem<Payload<Encoded>>>;

    fn profile(&self) -> StepProfile {
        ordered_profile("ReadInputChunks", StepKind::Serial, true, self.byte_limit)
    }

    fn affinity(&self) -> Affinity {
        Affinity::Reader
    }

    fn counters(&self) -> &'static [CounterSpec] {
        const SPECS: &[CounterSpec] =
            &[CounterSpec::new("chunks", "chunks"), CounterSpec::new("bytes_read", "bytes")];
        SPECS
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if matches!(ctx.outputs.retry_held(&mut self.held), HeldRetry::StillHeld) {
            return Ok(StepOutcome::Contention);
        }
        let chunk = if let Some(chunk) = self.pending.take() {
            chunk
        } else {
            let Some(chunks) = self.chunks.as_mut() else {
                return Ok(StepOutcome::Finished);
            };
            if chunks.blocks.awaits_cram() {
                // Its slices are decoded by a later step, off this step's queue.
                let _ = ctx.pool.request_worker();
                return Ok(StepOutcome::Contention);
            }
            // A read from a slow pipe writer blocks on the outside world.
            let Some(chunk) = external_wait(|| chunks.next_chunk())? else {
                self.chunks = None;
                return Ok(StepOutcome::Finished);
            };
            ctx.counters.add(CHUNKS, 1);
            ctx.counters.add(BYTES_READ, chunk.read_size());
            chunk
        };
        let Some(lease) = self.budget.try_acquire(chunk.memory()) else {
            self.pending = Some(chunk);
            // The allowance comes back from later steps, off this step's queue.
            let _ = ctx.pool.request_worker();
            return Ok(StepOutcome::Contention);
        };
        let Chunk { source, end_of_input, payload } = chunk;
        let item = LaneItem { serial: self.next_serial, source, end_of_input, lease, payload };
        self.next_serial += 1;
        if let Err(unpushed) = ctx.outputs.push(item) {
            self.held.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }
}

fn ordered_profile(
    name: &'static str,
    kind: StepKind,
    sticky: bool,
    limit_bytes: u64,
) -> StepProfile {
    StepProfile {
        name,
        kind,
        sticky,
        output_queues: vec![QueueSpec::ByteBounded { limit_bytes }],
        branch_ordering: vec![BranchOrdering::ByItemOrdinal],
    }
}

// ── The parallel steps ──────────────────────────────────────────────────────

/// What one of the lane's parallel steps does to an item.
pub(crate) trait LaneWork: Send + 'static {
    const NAME: &'static str;
    type In: HeapSize + Send + 'static;
    type Out: HeapSize + Send + 'static;

    /// The same work with a worker's own scratch state.
    fn worker_copy(&self) -> Self;

    fn run(&mut self, item: LaneItem<Self::In>) -> io::Result<LaneItem<Self::Out>>;
}

/// `Parallel` step running a [`LaneWork`] on one item per dispatch.
pub(crate) struct LaneMap<W: LaneWork> {
    work: W,
    held: HeldSlot<Unpushed<LaneItem<W::Out>>>,
    byte_limit: u64,
    cap: Option<Arc<PhaseCap>>,
}

impl<W: LaneWork> LaneMap<W> {
    fn new(work: W, byte_limit: u64, cap: Option<&Arc<PhaseCap>>) -> Self {
        Self { work, held: HeldSlot::new(), byte_limit, cap: cap.cloned() }
    }
}

impl<W: LaneWork> Step for LaneMap<W> {
    type Input = LaneItem<W::In>;
    type Outputs = OrderedBytesSingle<LaneItem<W::Out>>;

    fn profile(&self) -> StepProfile {
        ordered_profile(W::NAME, StepKind::Parallel, false, self.byte_limit)
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if matches!(ctx.outputs.retry_held(&mut self.held), HeldRetry::StillHeld) {
            return Ok(StepOutcome::Contention);
        }
        let _permit = match admit_input(ctx.input, self.cap.as_deref()) {
            Ok(permit) => permit,
            Err(outcome) => return Ok(outcome),
        };
        let Some(item) = ctx.input.pop() else {
            return Ok(if ctx.input.is_drained() {
                StepOutcome::Finished
            } else {
                StepOutcome::NoProgress
            });
        };
        if let Err(unpushed) = ctx.outputs.push(self.work.run(item)?) {
            self.held.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }

    fn new_worker_copy(&self) -> Self {
        Self::new(self.work.worker_copy(), self.byte_limit, self.cap.as_ref())
    }

    fn step_cap(&self) -> Option<StepCapRef<'_>> {
        self.cap.as_deref().map(StepCapRef::Fixed)
    }
}

/// Turns an input's pieces into BAM: inflates blocks, checking their CRCs if the
/// command does, parses SAM lines and decodes CRAM slices.
pub(crate) struct DecodeInputs {
    context: Arc<LaneContext>,
    decompressor: Decompressor,
}

impl DecodeInputs {
    fn new(context: Arc<LaneContext>) -> Self {
        Self { context, decompressor: Decompressor::new() }
    }

    fn inflate(&mut self, blocks: &[RawBgzfBlock]) -> io::Result<Vec<u8>> {
        let mut bytes =
            Vec::with_capacity(blocks.iter().map(RawBgzfBlock::uncompressed_size).sum());
        for block in blocks {
            fgumi_bgzf::decompress_block_into_opts(
                block,
                &mut self.decompressor,
                &mut bytes,
                self.context.verify_crc,
            )?;
        }
        Ok(bytes)
    }
}

impl LaneWork for DecodeInputs {
    const NAME: &'static str = "DecodeInputs";
    type In = Payload<Encoded>;
    type Out = Payload<BamBytes>;

    fn worker_copy(&self) -> Self {
        Self::new(Arc::clone(&self.context))
    }

    fn run(&mut self, item: LaneItem<Self::In>) -> io::Result<LaneItem<Self::Out>> {
        let source = item.source;
        let mut item = item.try_map(|payload| match payload {
            Payload::Ready(blocks) => Ok(Payload::Ready(blocks)),
            Payload::Convert(encoded) => {
                let bytes = match encoded {
                    Encoded::Blocks(blocks) => self.inflate(&blocks),
                    Encoded::Bam(bytes) => Ok(bytes),
                    Encoded::Sam(lines) => encode_sam_chunk(&lines, &self.context.header),
                    #[cfg(feature = "cram")]
                    // The file may close once its last slice is decoded.
                    Encoded::Cram { job, open: _open, .. } => {
                        job.decode().map(|slice| slice.bytes).map_err(|error| {
                            fgumi_bam_io::cram_input::hint_reference(
                                error,
                                fgumi_bam_io::cram_input::cram_reference_configured(),
                            )
                        })
                    }
                };
                self.context
                    .name_error(source, bytes)
                    .map(|bytes| Payload::Convert(BamBytes(bytes)))
            }
        })?;
        if let Payload::Convert(BamBytes(bytes)) = &item.payload {
            // What it was read as is gone; its BAM bytes will be framed once more.
            item.lease.shrink_to(2 * bytes.capacity() as u64);
        }
        Ok(item)
    }
}

/// Frames records as stored blocks, renaming each one's RG and PG if its input's
/// are renamed.
pub(crate) struct FrameRecords {
    context: Arc<LaneContext>,
    compressor: InlineBgzfCompressor,
}

impl FrameRecords {
    fn new(context: Arc<LaneContext>) -> Self {
        Self { context, compressor: InlineBgzfCompressor::new(0) }
    }

    fn frame(&mut self, input: usize, span: &RecordSpan) -> io::Result<FramedBlocks> {
        let mut undeclared = UndeclaredTags::default();
        for records in [&span.lead[..], &span.bytes[span.records.clone()]] {
            if !self.context.renamed[input] {
                self.compressor.write_all(records)?;
                continue;
            }
            walk_framed_records(records, |record| {
                validate_record(record)?;
                let renamed = self
                    .context
                    .translation
                    .translate(input, record, |report| undeclared.observe(report));
                let length = u32::try_from(renamed.byte_len()).map_err(io::Error::other)?;
                self.compressor.write_all(&length.to_le_bytes())?;
                for segment in renamed.segments() {
                    self.compressor.write_all(segment)?;
                }
                Ok(())
            })?;
        }
        self.compressor.flush()?;
        Ok(FramedBlocks { blocks: take_stored_blocks(&mut self.compressor), undeclared })
    }
}

impl LaneWork for FrameRecords {
    const NAME: &'static str = "FrameRecords";
    type In = Payload<RecordSpan>;
    type Out = FramedBlocks;

    fn worker_copy(&self) -> Self {
        Self::new(Arc::clone(&self.context))
    }

    fn run(&mut self, item: LaneItem<Self::In>) -> io::Result<LaneItem<Self::Out>> {
        let source = item.source;
        item.try_map(|payload| match payload {
            Payload::Ready(blocks) => Ok(FramedBlocks { blocks, ..FramedBlocks::default() }),
            Payload::Convert(span) => {
                let framed = self.frame(source as usize, &span);
                self.context.name_error(source, framed)
            }
        })
    }
}

/// Check that a record's fields and tags lie where its lengths say, so that
/// renaming can neither misread nor misplace them.
pub(super) fn validate_record(body: &[u8]) -> io::Result<()> {
    let invalid = || {
        io::Error::new(io::ErrorKind::InvalidData, "invalid BAM record layout or auxiliary fields")
    };
    let view = fgumi_raw_bam::RawRecordView::try_new(body).ok_or_else(invalid)?;
    let aux_offset = fgumi_raw_bam::aux_data_offset_from_record(body).ok_or_else(invalid)?;
    if aux_offset > body.len()
        || view.l_read_name() == 0
        || body[32 + usize::from(view.l_read_name()) - 1] != 0
    {
        return Err(invalid());
    }
    let aux = &body[aux_offset..];
    let parsed: usize =
        fgumi_raw_bam::RawTagsView::new(aux).iter().map(|entry| 3 + entry.value_bytes.len()).sum();
    if parsed != aux.len() {
        return Err(invalid());
    }
    Ok(())
}

// ── CutInputRecords ─────────────────────────────────────────────────────────

/// Finds the records of one input in chunks of its bytes, touching only their
/// length prefixes and the record that straddles two chunks.
struct RecordCutter {
    /// Bytes of the input's own header still to drop.
    header_remaining: u64,
    /// The record begun in the chunks so far and not yet complete.
    partial: Vec<u8>,
    max_record: usize,
}

impl RecordCutter {
    fn new(header_length: u64, max_record: usize) -> Self {
        Self { header_remaining: header_length, partial: Vec::new(), max_record }
    }

    /// The framed length of the record whose length prefix is `prefix`.
    fn framed_length(&self, prefix: [u8; 4]) -> io::Result<usize> {
        let length = u32::from_le_bytes(prefix) as usize;
        let problem = if length < fgumi_raw_bam::MIN_BAM_RECORD_LEN {
            "is shorter than a BAM record: malformed BAM".to_owned()
        } else if length > self.max_record {
            format!(
                "is longer than the {} bytes this sort can hold: {RAISE_SORT_MEMORY}, unless the \
                 input is corrupt",
                self.max_record
            )
        } else {
            return Ok(4 + length);
        };
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("a record of {length} bytes {problem}"),
        ))
    }

    fn cut(&mut self, bytes: Vec<u8>) -> io::Result<RecordSpan> {
        let header = usize::try_from(self.header_remaining.min(bytes.len() as u64))
            .map_err(io::Error::other)?;
        self.header_remaining -= header as u64;
        let mut at = header;

        let mut lead = Vec::new();
        if !self.partial.is_empty() {
            self.extend_partial(4, &bytes, &mut at);
            if let Some(prefix) = self.partial.first_chunk::<4>() {
                let framed = self.framed_length(*prefix)?;
                self.extend_partial(framed, &bytes, &mut at);
                if self.partial.len() == framed {
                    lead = std::mem::take(&mut self.partial);
                }
            }
        }
        let start = at;
        while let Some(prefix) = bytes[at..].first_chunk::<4>() {
            let framed = self.framed_length(*prefix)?;
            if bytes.len() - at < framed {
                break;
            }
            at += framed;
        }
        self.partial.extend_from_slice(&bytes[at..]);
        Ok(RecordSpan { lead, bytes, records: start..at })
    }

    /// Move bytes from `bytes[*at..]` until the partial record is `length` long.
    fn extend_partial(&mut self, length: usize, bytes: &[u8], at: &mut usize) {
        let wanted = length.saturating_sub(self.partial.len());
        let end = *at + wanted.min(bytes.len() - *at);
        self.partial.extend_from_slice(&bytes[*at..end]);
        *at = end;
    }

    /// Check that the input ended with its header read and its last record whole.
    fn finish(&self) -> io::Result<()> {
        if self.header_remaining != 0 {
            return Err(ends_inside_header());
        }
        if !self.partial.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                format!(
                    "truncated BAM: final record incomplete at end of input ({} bytes of it read)",
                    self.partial.len()
                ),
            ));
        }
        Ok(())
    }
}

/// `Serial`: cuts BAM bytes into whole records.
pub(crate) struct CutInputRecords {
    context: Arc<LaneContext>,
    max_record: usize,
    /// The input being cut.
    current: Option<RecordCutter>,
    held: HeldSlot<Unpushed<LaneItem<Payload<RecordSpan>>>>,
    byte_limit: u64,
}

impl CutInputRecords {
    fn cut(
        &mut self,
        item: LaneItem<Payload<BamBytes>>,
    ) -> io::Result<LaneItem<Payload<RecordSpan>>> {
        let (source, end_of_input) = (item.source, item.end_of_input);
        item.try_map(|payload| {
            let payload = match payload {
                Payload::Ready(blocks) => Payload::Ready(blocks),
                Payload::Convert(BamBytes(bytes)) => {
                    let header_length = self.context.header_lengths[source as usize];
                    let cutter = self
                        .current
                        .get_or_insert_with(|| RecordCutter::new(header_length, self.max_record));
                    let span = cutter.cut(bytes);
                    Payload::Convert(self.context.name_error(source, span)?)
                }
            };
            if end_of_input && let Some(cutter) = self.current.take() {
                self.context.name_error(source, cutter.finish())?;
            }
            Ok(payload)
        })
    }
}

impl Step for CutInputRecords {
    type Input = LaneItem<Payload<BamBytes>>;
    type Outputs = OrderedBytesSingle<LaneItem<Payload<RecordSpan>>>;

    fn profile(&self) -> StepProfile {
        ordered_profile("CutInputRecords", StepKind::Serial, false, self.byte_limit)
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if matches!(ctx.outputs.retry_held(&mut self.held), HeldRetry::StillHeld) {
            return Ok(StepOutcome::Contention);
        }
        for done in 0..ITEMS_PER_DISPATCH {
            let Some(item) = ctx.input.pop() else {
                return Ok(if done > 0 {
                    StepOutcome::Progress
                } else if ctx.input.is_drained() {
                    StepOutcome::Finished
                } else {
                    StepOutcome::NoProgress
                });
            };
            if let Err(unpushed) = ctx.outputs.push(self.cut(item)?) {
                self.held.put(unpushed);
                break;
            }
        }
        Ok(StepOutcome::Progress)
    }
}

// ── EmitSplicedBlocks ───────────────────────────────────────────────────────

/// Tags of one span's records naming IDs their input's header does not declare.
#[derive(Default)]
struct UndeclaredTags {
    counts: TagTranslationCounts,
    /// The first of each kind in the span, in record order.
    firsts: Vec<UndeclaredTag>,
}

impl UndeclaredTags {
    fn observe(&mut self, report: UndeclaredTag) {
        if self.counts.observe(&report) != (false, false) {
            self.firsts.push(report);
        }
    }
}

/// Warns about undeclared tags: each input's first of a kind, then its totals.
struct UndeclaredWarnings {
    context: Arc<LaneContext>,
    /// The current input's `firsts` seen so far, to warn once per kind.
    seen: TagTranslationCounts,
    totals: BTreeMap<[u8; 2], u64>,
}

impl UndeclaredWarnings {
    fn new(context: Arc<LaneContext>) -> Self {
        Self { context, seen: TagTranslationCounts::default(), totals: BTreeMap::new() }
    }

    /// The messages the next span of input `source` calls for.
    fn next(&mut self, source: u32, tags: &UndeclaredTags, end_of_input: bool) -> Vec<String> {
        let label = &self.context.labels[source as usize];
        let mut messages = Vec::new();
        for report in &tags.firsts {
            let (first, collision) = self.seen.observe(report);
            let UndeclaredTag { tag, value, .. } = report;
            if first {
                messages.push(format!("{label}: undeclared {tag} tag {value} left unchanged"));
            }
            if collision {
                messages.push(format!(
                    "{label}: undeclared {tag} tag names a freshly minted header ID {value}"
                ));
            }
        }
        for ((_, tag), count) in &tags.counts.undeclared {
            *self.totals.entry(**tag).or_default() += count;
        }
        if end_of_input {
            for (tag, count) in std::mem::take(&mut self.totals) {
                messages.push(format!(
                    "{label}: {count} read(s) had an undeclared {} tag; values were left \
                     unchanged",
                    fgumi_raw_bam::SamTag::new(tag[0], tag[1])
                ));
            }
        }
        messages
    }
}

/// `Serial`: hands the sort front numbered blocks, each tagged with its input.
pub(crate) struct EmitSplicedBlocks {
    warnings: UndeclaredWarnings,
    next_serial: u64,
    /// Blocks of the current item, whose `lease` is held until all are handed on.
    pending: VecDeque<BgzfBlock>,
    lease: Option<DecodeLease>,
    held: HeldSlot<Unpushed<BgzfBlock>>,
    byte_limit: u64,
}

impl EmitSplicedBlocks {
    fn accept(&mut self, item: LaneItem<FramedBlocks>) -> io::Result<()> {
        let LaneItem { source, end_of_input, lease, payload, .. } = item;
        for message in self.warnings.next(source, &payload.undeclared, end_of_input) {
            warn!("{message}");
        }
        for block in payload.blocks {
            self.pending.push_back(BgzfBlock {
                batch_serial: self.next_serial,
                uncompressed_size: u32::try_from(block.uncompressed_size())
                    .map_err(io::Error::other)?,
                bytes: block.data.into(),
                source,
                index: None,
            });
            self.next_serial += 1;
        }
        self.lease = Some(lease);
        Ok(())
    }
}

impl Step for EmitSplicedBlocks {
    type Input = LaneItem<FramedBlocks>;
    type Outputs = OrderedBytesSingle<BgzfBlock>;

    fn profile(&self) -> StepProfile {
        ordered_profile("EmitSplicedBlocks", StepKind::Serial, false, self.byte_limit)
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if matches!(ctx.outputs.retry_held(&mut self.held), HeldRetry::StillHeld) {
            return Ok(StepOutcome::Contention);
        }
        for done in 0..=ITEMS_PER_DISPATCH {
            while let Some(block) = self.pending.pop_front() {
                if let Err(unpushed) = ctx.outputs.push(block) {
                    self.held.put(unpushed);
                    return Ok(StepOutcome::Progress);
                }
            }
            self.lease = None;
            if done == ITEMS_PER_DISPATCH {
                break;
            }
            let Some(item) = ctx.input.pop() else {
                return Ok(if done > 0 {
                    StepOutcome::Progress
                } else if ctx.input.is_drained() {
                    StepOutcome::Finished
                } else {
                    StepOutcome::NoProgress
                });
            };
            self.accept(item)?;
        }
        Ok(StepOutcome::Progress)
    }
}

#[cfg(test)]
pub(super) mod tests;

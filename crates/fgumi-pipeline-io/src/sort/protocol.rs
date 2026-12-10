//! Typed-event protocol between the three sort steps in the runall-sort
//! fused chain.

use std::path::PathBuf;
use std::sync::Arc;

use fgumi_sort::{
    InMemoryChunk, QnKey, RawCoordinateKey, RawQuerynameKey, RawQuerynameLexKey, RawSortKey,
    RunBound, RunIndex, SortMergeSlot, SpillKeyKind, TemplateMemChunk,
};

use fgumi_pipeline_core::item::HeapSize;

/// Approximate fixed per-record index overhead of an arena-backed
/// [`InMemoryChunk<K>`], in bytes, added once per record in
/// [`MemoryChunkErased::approx_heap_bytes`] on top of the variable record payload
/// (`InMemoryChunk::payload_bytes`).
///
/// This covers one `(K, offset, len)` index slot — the sort key `K` (largest
/// variant: `TemplateKey`) plus the offset/len into the shared buffer — together
/// with allocator-bucket slack the payload byte count does not capture. It is an
/// intentionally conservative constant, not a `size_of` expression, so the queue
/// accounting over-counts rather than under-counts memory.
const PER_MEMORY_RECORD_OVERHEAD: usize = 354;

/// In-memory sorted residual chunk produced by the Phase-1 sort head
/// (`SortBuffer` or the split front's `Sort*Run`), type-erased over the sort-key
/// variant `K`.
pub enum MemoryChunkErased {
    /// Coordinate-sort residual. `K = RawCoordinateKey`. Zero-copy arena-backed
    /// chunk (shares the sort buffer's `Arc<SegmentedBuf>`).
    Coordinate(InMemoryChunk<RawCoordinateKey>),
    /// Queryname-sort residual, lexicographic comparator. Arena-backed like
    /// [`Coordinate`](Self::Coordinate); each record's ref is a [`QnKey`] that
    /// borrows its name from the record body. The merge key is
    /// `QnMergeKey<QnLex>`, rebuilt against the sort's class table; a residual
    /// record keeps the class phase 1 gave it. The run bounds
    /// ([`Self::min_bound`]) use the owned `RawQuerynameLexKey`.
    QuerynameLex(InMemoryChunk<QnKey>),
    /// Queryname-sort residual, natural comparator; refs as
    /// [`QuerynameLex`](Self::QuerynameLex). The merge key is
    /// `QnMergeKey<QnNatural>`; the run bounds use the owned `RawQuerynameKey`.
    QuerynameNatural(InMemoryChunk<QnKey>),
    /// Template-coordinate-sort residual, carried as a variant-tagged
    /// [`TemplateMemChunk`] so the chosen `--key-types` narrow lane rides through
    /// merge and spill like every other order's `K`. Zero-copy arena-backed chunk
    /// (shares the sort buffer's `Arc<SegmentedBuf>`), like
    /// [`Coordinate`](Self::Coordinate).
    TemplateCoordinate(TemplateMemChunk),
}

impl MemoryChunkErased {
    /// The sort key type this chunk's records are keyed (and spilled) with.
    #[must_use]
    pub fn key_kind(&self) -> SpillKeyKind {
        match self {
            Self::Coordinate(_) => SpillKeyKind::Coordinate,
            Self::QuerynameLex(_) => SpillKeyKind::QuerynameLex,
            Self::QuerynameNatural(_) => SpillKeyKind::QuerynameNatural,
            Self::TemplateCoordinate(TemplateMemChunk::K24(_)) => SpillKeyKind::TemplateK24,
            Self::TemplateCoordinate(TemplateMemChunk::Cb32(_)) => SpillKeyKind::TemplateCb32,
            Self::TemplateCoordinate(TemplateMemChunk::Tert32(_)) => SpillKeyKind::TemplateTert32,
            Self::TemplateCoordinate(TemplateMemChunk::K40(_)) => SpillKeyKind::TemplateK40,
        }
    }

    /// Number of records in this chunk.
    #[must_use]
    pub fn len(&self) -> usize {
        match self {
            Self::Coordinate(v) => v.len(),
            Self::QuerynameLex(v) | Self::QuerynameNatural(v) => v.len(),
            Self::TemplateCoordinate(v) => v.len(),
        }
    }

    /// `true` iff the chunk has zero records.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Borrow the `i`th record's raw BAM body bytes, in this chunk's sorted order.
    ///
    /// Zero-copy for every variant — each is arena-backed and slices its shared
    /// `SegmentedBuf`. Used by `SortMerge`'s single-source fast path to gather a
    /// fully-sorted in-memory chunk into output blocks without a (k = 1)
    /// loser-tree merge.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.len()`.
    #[must_use]
    pub fn record_bytes(&self, i: usize) -> &[u8] {
        match self {
            Self::Coordinate(v) => v.record_bytes(i),
            Self::QuerynameLex(v) | Self::QuerynameNatural(v) => v.record_bytes(i),
            Self::TemplateCoordinate(v) => v.record_bytes(i),
        }
    }

    /// The `i`th record's body length in bytes, WITHOUT touching the shared
    /// backing buffer (reads only the per-record `len` index).
    ///
    /// `SortMerge`'s parallel fast-path gather uses this to plan output-block
    /// boundaries (a count/byte-cap split matching the serial path exactly) in a
    /// cheap, cache-friendly scan that stays off the cold arena — the per-record
    /// arena slice (a cache miss) is then paid only during the parallel gather.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.len()`.
    #[must_use]
    pub fn record_len(&self, i: usize) -> u32 {
        match self {
            Self::Coordinate(v) => v.record_len(i),
            Self::QuerynameLex(v) | Self::QuerynameNatural(v) => v.record_len(i),
            Self::TemplateCoordinate(v) => v.record_len(i),
        }
    }

    /// The framed size of record `i` in a spill block — `[key][u32 len][body]`,
    /// the key present only for template lanes — from the length index alone,
    /// without touching the record body.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.len()`.
    #[inline]
    #[must_use]
    pub fn framed_len(&self, i: usize) -> usize {
        self.key_kind().serialized_key_bytes() + 4 + self.record_len(i) as usize
    }

    /// Append record `i` to `out` in the spill framing `[key][u32 len][body]`
    /// (exactly [`Self::framed_len`] bytes).
    ///
    /// # Errors
    ///
    /// Returns an error if the record is too long for its `u32` length prefix.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.len()`.
    pub fn frame_record_into(&self, i: usize, out: &mut Vec<u8>) -> std::io::Result<()> {
        match self {
            Self::Coordinate(c) => {
                fgumi_sort::frame_keyed_record_into(out, c.key_at(i), c.record_bytes(i))
            }
            // Queryname keys are embedded in the record: no key bytes are framed.
            Self::QuerynameLex(c) | Self::QuerynameNatural(c) => {
                fgumi_sort::frame_embedded_record_into(out, c.record_bytes(i))
            }
            Self::TemplateCoordinate(c) => c.frame_record_into(i, out),
        }
    }

    /// The chunk's minimum sort key (its first record's) as an owned
    /// [`RunBound`], or `None` if the chunk is empty. Records are pre-sorted at seal, so this is
    /// `O(1)`. Used by the arena spill run-former to decide whether this chunk
    /// extends the open run.
    #[must_use]
    pub fn min_bound(&self) -> Option<RunBound> {
        match self {
            Self::Coordinate(v) => (!v.is_empty()).then(|| RunBound::Coordinate(*v.key_at(0))),
            Self::QuerynameLex(v) => (!v.is_empty()).then(|| {
                RunBound::QuerynameLex(RawQuerynameLexKey::extract_from_record(v.record_bytes(0)))
            }),
            Self::QuerynameNatural(v) => (!v.is_empty()).then(|| {
                RunBound::QuerynameNatural(RawQuerynameKey::extract_from_record(v.record_bytes(0)))
            }),
            Self::TemplateCoordinate(v) => v.min_bound(),
        }
    }

    /// The chunk's maximum sort key (its last record's) as an owned
    /// [`RunBound`], or `None` if the chunk is empty. Records are pre-sorted at seal, so this
    /// is `O(1)`. Used by the arena spill run-former to advance the open run's
    /// upper bound after appending this chunk.
    #[must_use]
    pub fn max_bound(&self) -> Option<RunBound> {
        match self {
            Self::Coordinate(v) => {
                v.len().checked_sub(1).map(|i| RunBound::Coordinate(*v.key_at(i)))
            }
            Self::QuerynameLex(v) => v.len().checked_sub(1).map(|i| {
                RunBound::QuerynameLex(RawQuerynameLexKey::extract_from_record(v.record_bytes(i)))
            }),
            Self::QuerynameNatural(v) => v.len().checked_sub(1).map(|i| {
                RunBound::QuerynameNatural(RawQuerynameKey::extract_from_record(v.record_bytes(i)))
            }),
            Self::TemplateCoordinate(v) => v.max_bound(),
        }
    }

    /// Approximate heap footprint in bytes.
    #[must_use]
    pub fn approx_heap_bytes(&self) -> usize {
        let (count, payload): (usize, usize) = match self {
            Self::Coordinate(v) => (v.len(), v.payload_bytes()),
            Self::QuerynameLex(v) | Self::QuerynameNatural(v) => (v.len(), v.payload_bytes()),
            Self::TemplateCoordinate(v) => (v.len(), v.payload_bytes()),
        };
        count * PER_MEMORY_RECORD_OVERHEAD + payload
    }
}

/// Events from a phase-1 front (`SortBuffer`, or the arena front's run sort)
/// → `SpillGather`.
///
/// The front sorts each filled run and emits it as a chunk; `SpillGather` plans
/// a spill chunk into blocks for compression and writing, or passes the
/// in-memory residual through. The seam carries already-sorted
/// `MemoryChunkErased`s, so it is byte-bounded by [`HeapSize`] just like the
/// downstream `SortPhase1Event` queue.
pub enum SortChunkEvent {
    /// A sorted chunk to be spilled to disk.
    ///
    /// `seq` is the chunk's logical spill index, assigned monotonically by the
    /// front. The spill split names the slot's `file_id` from it, so the merge
    /// tie-break order is the run order regardless of which worker compresses
    /// which block.
    ///
    /// `index_stride` is the run index stride the phase-1 front chose for
    /// this run: `0` when the sort does not index (or no longer indexes) its
    /// runs, else the frames per index entry the run will be merged with.
    Spill { seq: u32, chunk: MemoryChunkErased, records_ingested_so_far: u64, index_stride: u32 },
    /// A sorted in-memory residual chunk to pass straight through as a
    /// `SortPhase1Event::MemoryChunk` — no disk round-trip. A sort that never
    /// spilled seals its one run as one residual (the merge's single-chunk fast
    /// path); a sort that spilled seals its final run as one residual per
    /// pre-sorted piece (contiguous input ranges, emitted in input order, so
    /// the merge keeps ties stable) when its order splits the final run, and
    /// as one residual otherwise (coordinate). A final run the front spilled
    /// (`RunSeal::FinalSpill`: for a range merge, or, unindexed, for a gated
    /// upstream sort with a run on disk) is a `Spill` instead, and no
    /// residual follows.
    Residual { chunk: MemoryChunkErased, records_ingested_so_far: u64 },
    /// Terminal sentinel carrying the final counts (number of `Spill` chunks =
    /// `slot_count`, number of `Residual` chunks = `memory_chunk_count`: one
    /// without spills, the final run's piece count with them for an order that
    /// splits it, 0 when the final run was spilled).
    /// Forwarded to `SortPhase1Event::AllAnnounced`. `index_stride` is the
    /// front's last stride decision (that of a spilled final run, or the one
    /// made for a residual final run, which no `Spill` carries): `SpillWrite`
    /// follows it before announcing, so a decision to stop indexing made at
    /// the final run still drops the spilled runs' indexes.
    AllAnnounced { slot_count: u32, memory_chunk_count: u32, total_records: u64, index_stride: u32 },
}

impl HeapSize for SortChunkEvent {
    fn heap_size(&self) -> usize {
        // Mirror `SortPhase1Event::heap_size`: a fixed per-event base so the
        // byte-bounded transport queue cannot absorb an unbounded count of
        // near-zero-cost control events (`AllAnnounced`).
        let base = std::mem::size_of::<Self>();
        match self {
            Self::Spill { chunk, .. } | Self::Residual { chunk, .. } => {
                base + chunk.approx_heap_bytes()
            }
            Self::AllAnnounced { .. } => base,
        }
    }
}

impl SortChunkEvent {
    /// Running snapshot of records ingested at the moment this event was emitted.
    #[must_use]
    pub fn records_ingested_so_far(&self) -> u64 {
        match self {
            Self::Spill { records_ingested_so_far, .. }
            | Self::Residual { records_ingested_so_far, .. } => *records_ingested_so_far,
            Self::AllAnnounced { total_records, .. } => *total_records,
        }
    }
}

/// Events from `SpillGather` → `SpillBlockCompress` → `SpillWrite` (the
/// block-parallel spill-write split).
///
/// `SpillGather` (Serial) fans each `SortChunkEvent::Spill` chunk into
/// record-aligned raw [`Block`](Self::Block)s and forwards `Residual` /
/// `AllAnnounced`. `SpillBlockCompress` (Parallel) compresses each `Block`'s `bytes`
/// in place. `SpillWrite` (Serial) demultiplexes blocks back to per-`file_id`
/// spill files and emits the existing [`SortPhase1Event`].
///
/// **Ordinal contract:** `SpillGather` mints `ordinal` monotonically across
/// **every** emitted item (every block of every file, plus the `Residual` /
/// `AllAnnounced` passthroughs), so the stream is dense and gap-free for the
/// framework's single-cursor `ByItemOrdinal` reorder. Because `SortBuffer`
/// (Serial) emits `Spill` events one-at-a-time in `seq` order and
/// `SpillGather` (Serial) drains them in order, each file's blocks are
/// **contiguous** in the ordinal stream — so `SpillWrite` only ever has one
/// spill file open at a time.
pub enum SpillBlockEvent {
    /// A planned raw block: records `[start, end)` of `chunk`, framed
    /// `[key][u32 len][body]` and compressed by `SpillBlockCompress` in one
    /// `try_run`, which turns it into a compressed [`Block`](Self::Block).
    /// `framed_bytes` is the exact raw size the planner's cut rule computed.
    /// Never the last block of its file: `SpillGather` frames a run's final
    /// block itself and sends it as a raw `Block`.
    ///
    /// A range may span several spill frames: when `frame_bytes` is non-zero,
    /// `SpillBlockCompress` re-cuts `[start, end)` with the planner's cut rule at
    /// `frame_bytes` and compresses each frame independently, concatenating them
    /// into one `Block`. The bytes on disk are identical to one range per frame;
    /// only the number of pipeline items changes. `0` means one frame.
    ///
    /// `index_stride` is the run's index stride as the phase-1 front stamped
    /// it on the run's `Spill` event: `SpillBlockCompress` indexes the range's
    /// frames (densely) iff it is non-zero, and `SpillWrite` follows it.
    Range {
        ordinal: u64,
        file_id: u32,
        key_kind: SpillKeyKind,
        is_last_in_file: bool,
        records_ingested_so_far: u64,
        chunk: Arc<MemoryChunkErased>,
        start: u64,
        end: u64,
        framed_bytes: u32,
        frame_bytes: u32,
        index_stride: u32,
    },
    /// One raw (pre-compression) or compressed (post-`SpillBlockCompress`) block of a
    /// spill file. `file_id` is the spill `seq` (the eventual slot `file_id`),
    /// `is_last_in_file` marks the final block so `SpillWrite` can finalize the
    /// file and emit `SpillReady`. `SpillWrite` (Serial) owns the path allocation,
    /// so the block carries no path — only the `file_id` that names the file.
    Block {
        ordinal: u64,
        file_id: u32,
        /// The sort key type the block's records were framed with. Constant
        /// across a run; `SpillWrite` needs it to consolidate runs, because the
        /// template-coordinate key width is only chosen at runtime.
        key_kind: SpillKeyKind,
        is_last_in_file: bool,
        records_ingested_so_far: u64,
        bytes: Vec<u8>,
        /// One index entry per zstd frame in `bytes`, in order: set by
        /// `SpillBlockCompress` when its run index is enabled, the codec is
        /// zstd and the key kind is indexed; `None` otherwise (and always on a
        /// raw block).
        frames: Option<RunIndex>,
        /// The run's index stride as the phase-1 front stamped it (see
        /// [`Range`](Self::Range)); a consolidated run's blocks carry 1.
        index_stride: u32,
    },
    /// A sorted in-memory residual chunk, passed straight through to
    /// `SortPhase1Event::MemoryChunk` (no disk round-trip).
    Residual { ordinal: u64, chunk: MemoryChunkErased, records_ingested_so_far: u64 },
    /// Terminal sentinel forwarded as `SortPhase1Event::AllAnnounced`, with
    /// the front's last index stride (see `SortChunkEvent::AllAnnounced`).
    AllAnnounced {
        ordinal: u64,
        slot_count: u32,
        memory_chunk_count: u32,
        total_records: u64,
        index_stride: u32,
    },
}

impl SpillBlockEvent {
    /// The dense ordinal that drives `ByItemOrdinal` reordering into `SpillWrite`.
    #[must_use]
    pub fn ordinal(&self) -> u64 {
        match self {
            Self::Range { ordinal, .. }
            | Self::Block { ordinal, .. }
            | Self::Residual { ordinal, .. }
            | Self::AllAnnounced { ordinal, .. } => *ordinal,
        }
    }
}

impl HeapSize for SpillBlockEvent {
    fn heap_size(&self) -> usize {
        // Fixed per-event base (so the byte-bounded queue can't absorb an
        // unbounded count of near-empty control events) plus the variable
        // payload: a block's bytes, or a residual chunk's records.
        let base = std::mem::size_of::<Self>();
        match self {
            // The bytes a range commits a worker to materialise; its chunk's
            // records are the arena, already charged.
            Self::Range { framed_bytes, .. } => base + *framed_bytes as usize,
            Self::Block { bytes, frames, .. } => {
                base + bytes.capacity() + frames.as_ref().map_or(0, RunIndex::heap_bytes)
            }
            Self::Residual { chunk, .. } => base + chunk.approx_heap_bytes(),
            Self::AllAnnounced { .. } => base,
        }
    }
}

impl fgumi_pipeline_core::item::Ordered for SpillBlockEvent {
    fn ordinal(&self) -> u64 {
        SpillBlockEvent::ordinal(self)
    }
}

/// Events from the phase-1 producer (`SpillWrite`) →
/// `SortSpillDecompress`.
pub enum SortPhase1Event {
    /// A spill chunk file has been closed and is ready for Phase 2 decompression.
    SpillReady { slot: Arc<SortMergeSlot>, path: PathBuf, records_ingested_so_far: u64 },
    /// A par-sorted residual in-memory chunk passed through by the Phase-1
    /// producer (`SpillWrite`) on its drained-completion path.
    MemoryChunk { chunk: Arc<MemoryChunkErased>, records_ingested_so_far: u64 },
    /// Sentinel emitted as the LAST event by the Phase-1 producer
    /// (`SpillWrite`) on its drained-completion path.
    AllAnnounced { slot_count: u32, memory_chunk_count: u32, total_records: u64 },
    /// `SpillWrite` asks for `inputs` (a contiguous range of live runs, in run
    /// order) to be merged into one run. The read planner opens the inputs as
    /// slots and forwards a [`ConsolidationJob`]; `WriteConsolidatedRun` creates
    /// the merged run at the path `SpillWrite` registered for the job
    /// (`ConsolidationRegistry::begin`, the one place the path is carried) and
    /// reports completion through the registry.
    ///
    /// `index_stride` is the live runs' index stride (`0` once the phase-1
    /// front turned indexing off): the merged run is indexed only when it is
    /// non-zero, so no frames are built only to be thrown away.
    ConsolidationStart {
        job_id: u32,
        inputs: Vec<ConsolidationInput>,
        key_kind: SpillKeyKind,
        index_stride: u32,
    },
    /// Job `job_id` completed and its inputs were unlinked: the read planner
    /// retires the job's slots, so every supply map releases them (closing their
    /// files) within one pass. Unlinking while a slot still holds the file open
    /// is safe on the Unix targets.
    ConsolidationRetire { job_id: u32 },
}

/// One input run of a consolidation job.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConsolidationInput {
    /// The run's merge-order identity.
    pub file_id: u32,
    /// The run's file.
    pub path: PathBuf,
    /// Where the run's frames end (its file length less any run-index
    /// footer): the bytes the job reads.
    pub len: u64,
}

/// A consolidation job as the read planner forwards it to `ConsolidateRuns`:
/// the inputs opened as slots (in run order, under fresh slot ids) whose reads
/// the planner plans.
pub struct ConsolidationJob {
    /// The job, as `SpillWrite` numbered it.
    pub job_id: u32,
    /// The input slots, in run order.
    pub slots: Vec<Arc<SortMergeSlot>>,
    /// The key type the inputs were written with.
    pub key_kind: SpillKeyKind,
    /// The live runs' index stride when the job started (`0`: the merged run
    /// is not indexed).
    pub index_stride: u32,
    /// Each input's path, by slot index (for error messages only).
    pub input_paths: Vec<PathBuf>,
}

impl HeapSize for ConsolidationJob {
    fn heap_size(&self) -> usize {
        std::mem::size_of::<Self>()
            + self.slots.len() * std::mem::size_of::<Arc<SortMergeSlot>>()
            + self.input_paths.iter().map(|p| p.as_os_str().len()).sum::<usize>()
    }
}

/// Events from `SortSpillDecompress` → `SortMerge`.
pub enum SortPhase2Event {
    /// Forwarded `SortPhase1Event::SpillReady`.
    SpillReady { slot: Arc<SortMergeSlot>, path: PathBuf, records_ingested_so_far: u64 },
    /// Forwarded `SortPhase1Event::MemoryChunk`.
    MemoryChunk { chunk: Arc<MemoryChunkErased>, records_ingested_so_far: u64 },
    /// Forwarded `SortPhase1Event::AllAnnounced`.
    AllAnnounced { slot_count: u32, memory_chunk_count: u32, total_records: u64 },
}

/// Generates the identical `HeapSize` impl and `records_ingested_so_far` accessor for a
/// spill-phase event enum.
///
/// [`SortPhase1Event`] and [`SortPhase2Event`] are structurally identical (the Phase-2
/// event is a verbatim forward of the Phase-1 event) but are kept as distinct types so
/// the typed-step pipeline cannot wire a Phase-1 producer output straight into a
/// Phase-2 (`SortMerge`) input. This macro removes the duplicated impl bodies without
/// collapsing the two types.
macro_rules! impl_spill_phase_event {
    ($ty:ty $(, $job:ident, $retire:ident)?) => {
        impl HeapSize for $ty {
            fn heap_size(&self) -> usize {
                // Charge a fixed per-event base so the byte-bounded transport queues
                // cannot accept an unbounded count of near-zero-cost control events
                // (`SpillReady` with an empty path, `AllAnnounced`). Memory stays a
                // function of configuration rather than event count.
                let base = std::mem::size_of::<Self>();
                match self {
                    Self::SpillReady { path, .. } => base + path.as_os_str().len(),
                    Self::MemoryChunk { chunk, .. } => base + chunk.approx_heap_bytes(),
                    Self::AllAnnounced { .. } => base,
                    $(Self::$job { inputs, .. } => {
                        base + inputs
                                .iter()
                                .map(|i| std::mem::size_of::<ConsolidationInput>() + i.path.as_os_str().len())
                                .sum::<usize>()
                    }
                    Self::$retire { .. } => base,)?
                }
            }
        }

        impl $ty {
            /// Running snapshot of records ingested at the moment this event was
            /// emitted (`0` for the consolidation events, which ingest nothing).
            #[must_use]
            pub fn records_ingested_so_far(&self) -> u64 {
                match self {
                    Self::SpillReady { records_ingested_so_far, .. }
                    | Self::MemoryChunk { records_ingested_so_far, .. } => *records_ingested_so_far,
                    Self::AllAnnounced { total_records, .. } => *total_records,
                    $(Self::$job { .. } | Self::$retire { .. } => 0,)?
                }
            }
        }
    };
}

impl_spill_phase_event!(SortPhase1Event, ConsolidationStart, ConsolidationRetire);
impl_spill_phase_event!(SortPhase2Event);

#[cfg(test)]
mod tests {
    use super::*;

    /// Build the arena-backed coordinate chunk the `Coordinate` variant carries,
    /// from raw record payloads (keys are `default()`; irrelevant to these tests).
    /// Each chunk variant names the key type its records are framed with — the
    /// width consolidation decodes them at. The 32-byte template lanes share a
    /// size, so a swapped arm would decode silently wrong rather than fail.
    #[test]
    fn key_kind_names_the_key_type_of_every_chunk_variant() {
        fn one<K: Default>() -> InMemoryChunk<K> {
            InMemoryChunk::from_owned_records(vec![(K::default(), vec![0u8; 8])])
        }
        let cases = [
            (MemoryChunkErased::Coordinate(one()), SpillKeyKind::Coordinate),
            (MemoryChunkErased::QuerynameLex(one()), SpillKeyKind::QuerynameLex),
            (MemoryChunkErased::QuerynameNatural(one()), SpillKeyKind::QuerynameNatural),
            (
                MemoryChunkErased::TemplateCoordinate(TemplateMemChunk::K24(one::<
                    fgumi_sort::TemplateKey24,
                >())),
                SpillKeyKind::TemplateK24,
            ),
            (
                MemoryChunkErased::TemplateCoordinate(TemplateMemChunk::Cb32(one::<
                    fgumi_sort::CbKey32,
                >())),
                SpillKeyKind::TemplateCb32,
            ),
            (
                MemoryChunkErased::TemplateCoordinate(TemplateMemChunk::Tert32(one::<
                    fgumi_sort::TertKey32,
                >(
                ))),
                SpillKeyKind::TemplateTert32,
            ),
            (
                MemoryChunkErased::TemplateCoordinate(TemplateMemChunk::K40(one::<
                    fgumi_sort::TemplateKey,
                >())),
                SpillKeyKind::TemplateK40,
            ),
        ];
        for (chunk, expected) in cases {
            assert_eq!(chunk.key_kind(), expected);
        }
    }

    fn coord(payloads: Vec<Vec<u8>>) -> InMemoryChunk<RawCoordinateKey> {
        InMemoryChunk::from_owned_records(
            payloads.into_iter().map(|b| (RawCoordinateKey::default(), b)).collect(),
        )
    }

    /// Build a coordinate chunk whose keys carry the given packed `sort_key`s,
    /// in the supplied (already-sorted) order, with dummy record bodies.
    fn coord_keyed(keys: Vec<u64>) -> InMemoryChunk<RawCoordinateKey> {
        InMemoryChunk::from_owned_records(
            keys.into_iter().map(|k| (RawCoordinateKey { sort_key: k }, vec![0u8; 4])).collect(),
        )
    }

    #[test]
    fn coordinate_chunk_bounds_are_first_and_last_keys() {
        let chunk = MemoryChunkErased::Coordinate(coord_keyed(vec![100, 200, 300]));
        assert_eq!(
            chunk.min_bound(),
            Some(RunBound::Coordinate(RawCoordinateKey { sort_key: 100 }))
        );
        assert_eq!(
            chunk.max_bound(),
            Some(RunBound::Coordinate(RawCoordinateKey { sort_key: 300 }))
        );
    }

    #[test]
    fn empty_chunk_has_no_bounds() {
        let chunk = MemoryChunkErased::Coordinate(coord(Vec::new()));
        assert_eq!(chunk.min_bound(), None);
        assert_eq!(chunk.max_bound(), None);
    }

    /// A `QnKey` chunk's run bounds are the owned keys of its first and last
    /// records, rebuilt from their bodies — the keys the run-former compares.
    #[rstest::rstest]
    fn run_bound_from_a_qn_chunk_equals_the_owned_key(#[values(false, true)] natural: bool) {
        use fgumi_raw_bam::testutil::make_bam_bytes;
        let bodies: Vec<Vec<u8>> = [b"aaa".as_slice(), b"mmm", b"zzz"]
            .iter()
            .map(|n| make_bam_bytes(0, 0, 0x41, n, &[], 4, -1, -1, &[]))
            .collect();
        let chunk = InMemoryChunk::<QnKey>::from_owned_records(
            bodies.iter().map(|b| (QnKey::default(), b.clone())).collect(),
        );
        let chunk = if natural {
            MemoryChunkErased::QuerynameNatural(chunk)
        } else {
            MemoryChunkErased::QuerynameLex(chunk)
        };
        let (min, max) = (chunk.min_bound().unwrap(), chunk.max_bound().unwrap());
        if natural {
            assert_eq!(
                min,
                RunBound::QuerynameNatural(RawQuerynameKey::extract_from_record(&bodies[0]))
            );
            assert_eq!(
                max,
                RunBound::QuerynameNatural(RawQuerynameKey::extract_from_record(&bodies[2]))
            );
        } else {
            assert_eq!(
                min,
                RunBound::QuerynameLex(RawQuerynameLexKey::extract_from_record(&bodies[0]))
            );
            assert_eq!(
                max,
                RunBound::QuerynameLex(RawQuerynameLexKey::extract_from_record(&bodies[2]))
            );
            // A contiguous next chunk starting at "zzz" or later extends the run.
            assert!(max.precedes_or_equal(&RunBound::QuerynameLex(
                RawQuerynameLexKey::extract_from_record(&bodies[2])
            )));
        }
    }

    #[test]
    fn memory_chunk_len_and_is_empty() {
        let chunk: MemoryChunkErased = MemoryChunkErased::Coordinate(coord(Vec::new()));
        assert_eq!(chunk.len(), 0);
        assert!(chunk.is_empty());

        let chunk = MemoryChunkErased::Coordinate(coord(vec![vec![0xAA; 16], vec![0xBB; 32]]));
        assert_eq!(chunk.len(), 2);
        assert!(!chunk.is_empty());
    }

    #[test]
    fn memory_chunk_approx_heap_bytes_counts_overhead_plus_payload() {
        let chunk = MemoryChunkErased::Coordinate(coord(vec![vec![0xAA; 100], vec![0xBB; 200]]));
        assert_eq!(chunk.approx_heap_bytes(), 2 * PER_MEMORY_RECORD_OVERHEAD + 300);
    }

    #[test]
    fn records_ingested_so_far_accessors() {
        let dummy_path = std::path::PathBuf::from("/tmp/x");
        let slot = Arc::new(SortMergeSlot::for_test(0, fgumi_sort::SpillCodec::Bgzf));
        let ev1 = SortPhase1Event::SpillReady {
            slot: Arc::clone(&slot),
            path: dummy_path.clone(),
            records_ingested_so_far: 100,
        };
        assert_eq!(ev1.records_ingested_so_far(), 100);

        let chunk = Arc::new(MemoryChunkErased::Coordinate(coord(Vec::new())));
        let ev2 = SortPhase1Event::MemoryChunk {
            chunk: Arc::clone(&chunk),
            records_ingested_so_far: 250,
        };
        assert_eq!(ev2.records_ingested_so_far(), 250);

        let ev3 =
            SortPhase2Event::SpillReady { slot, path: dummy_path, records_ingested_so_far: 300 };
        assert_eq!(ev3.records_ingested_so_far(), 300);

        let ev4 = SortPhase2Event::MemoryChunk { chunk, records_ingested_so_far: 400 };
        assert_eq!(ev4.records_ingested_so_far(), 400);

        let ev5 = SortPhase1Event::AllAnnounced {
            slot_count: 4,
            memory_chunk_count: 1,
            total_records: 500,
        };
        assert_eq!(ev5.records_ingested_so_far(), 500);
        let ev6 = SortPhase2Event::AllAnnounced {
            slot_count: 4,
            memory_chunk_count: 1,
            total_records: 600,
        };
        assert_eq!(ev6.records_ingested_so_far(), 600);
    }

    #[test]
    fn sort_chunk_event_heap_size_and_accessors() {
        let chunk = MemoryChunkErased::Coordinate(coord(vec![vec![0xAA; 100], vec![0xBB; 200]]));
        let payload = chunk.approx_heap_bytes();

        let spill =
            SortChunkEvent::Spill { seq: 3, chunk, records_ingested_so_far: 42, index_stride: 1 };
        assert_eq!(spill.heap_size(), std::mem::size_of::<SortChunkEvent>() + payload);
        assert_eq!(spill.records_ingested_so_far(), 42);

        let residual = SortChunkEvent::Residual {
            chunk: MemoryChunkErased::Coordinate(coord(Vec::new())),
            records_ingested_so_far: 7,
        };
        assert_eq!(residual.records_ingested_so_far(), 7);

        // Control events carry no heap payload but still cost a fixed base so the
        // byte-bounded queue cannot accept an unbounded count of them.
        let announced = SortChunkEvent::AllAnnounced {
            slot_count: 4,
            memory_chunk_count: 1,
            total_records: 500,
            index_stride: 1,
        };
        assert_eq!(announced.heap_size(), std::mem::size_of::<SortChunkEvent>());
        assert_eq!(announced.records_ingested_so_far(), 500);
    }

    #[test]
    fn all_announced_heap_size_charges_base_cost() {
        // Control events carry no heap payload but must still cost a fixed,
        // non-zero amount so the byte-bounded queues cannot accept an unbounded
        // count of them.
        let ev1 = SortPhase1Event::AllAnnounced {
            slot_count: 16,
            memory_chunk_count: 4,
            total_records: 1_000_000,
        };
        assert_eq!(ev1.heap_size(), std::mem::size_of::<SortPhase1Event>());
        let ev2 = SortPhase2Event::AllAnnounced {
            slot_count: 16,
            memory_chunk_count: 4,
            total_records: 1_000_000,
        };
        assert_eq!(ev2.heap_size(), std::mem::size_of::<SortPhase2Event>());
    }

    // ── SpillBlockEvent ─────────────────────────────────────────────────────

    /// The `Ordered` impl delegates to the inherent `SpillBlockEvent::ordinal`.
    /// If that inherent method is ever removed or renamed, the call silently
    /// resolves to the trait method itself and recurses until the stack blows.
    /// Asserting through the trait for every variant pins the delegation.
    #[test]
    fn spill_block_event_ordinal_delegates_for_every_variant() {
        use fgumi_pipeline_core::item::Ordered;

        let block = SpillBlockEvent::Block {
            ordinal: 3,
            file_id: 0,
            key_kind: SpillKeyKind::Coordinate,
            is_last_in_file: false,
            records_ingested_so_far: 0,
            bytes: vec![0u8; 4],
            frames: None,
            index_stride: 1,
        };
        let residual = SpillBlockEvent::Residual {
            ordinal: 4,
            chunk: MemoryChunkErased::Coordinate(coord(vec![vec![1u8; 8]])),
            records_ingested_so_far: 1,
        };
        let announced = SpillBlockEvent::AllAnnounced {
            ordinal: 5,
            slot_count: 1,
            memory_chunk_count: 1,
            total_records: 1,
            index_stride: 1,
        };

        assert_eq!(<SpillBlockEvent as Ordered>::ordinal(&block), 3);
        assert_eq!(<SpillBlockEvent as Ordered>::ordinal(&residual), 4);
        assert_eq!(<SpillBlockEvent as Ordered>::ordinal(&announced), 5);
    }

    /// `heap_size` charges a fixed per-event base plus the variable payload. The
    /// base is what stops a byte-bounded queue absorbing an unbounded number of
    /// near-empty control events, so a `Block` must scale with its bytes while
    /// `AllAnnounced` stays at the base.
    #[test]
    fn spill_block_event_heap_size_charges_base_plus_payload() {
        let base = std::mem::size_of::<SpillBlockEvent>();

        let announced = SpillBlockEvent::AllAnnounced {
            ordinal: 0,
            slot_count: 1,
            memory_chunk_count: 0,
            total_records: 0,
            index_stride: 1,
        };
        assert_eq!(announced.heap_size(), base, "a control event costs only the base");

        let small = SpillBlockEvent::Block {
            ordinal: 0,
            file_id: 0,
            key_kind: SpillKeyKind::Coordinate,
            is_last_in_file: false,
            records_ingested_so_far: 0,
            bytes: Vec::with_capacity(64),
            frames: None,
            index_stride: 1,
        };
        let large = SpillBlockEvent::Block {
            ordinal: 0,
            file_id: 0,
            key_kind: SpillKeyKind::Coordinate,
            is_last_in_file: false,
            records_ingested_so_far: 0,
            bytes: Vec::with_capacity(4096),
            frames: None,
            index_stride: 1,
        };
        assert_eq!(small.heap_size(), base + 64, "a block charges its byte capacity");
        assert_eq!(large.heap_size(), base + 4096);
        assert!(large.heap_size() > small.heap_size(), "cost tracks payload size");

        // An indexed block also charges its index.
        let mut index = RunIndex::new(8);
        index.push_frame(64, 128, 2, &[0u8; 8]);
        let index_bytes = index.heap_bytes();
        let indexed = SpillBlockEvent::Block {
            ordinal: 0,
            file_id: 0,
            key_kind: SpillKeyKind::Coordinate,
            is_last_in_file: false,
            records_ingested_so_far: 0,
            bytes: Vec::with_capacity(64),
            frames: Some(index),
            index_stride: 1,
        };
        assert_eq!(indexed.heap_size(), base + 64 + index_bytes, "a block charges its index");

        // A residual charges the chunk's records, so it too exceeds the base.
        let residual = SpillBlockEvent::Residual {
            ordinal: 0,
            chunk: MemoryChunkErased::Coordinate(coord(vec![vec![7u8; 128]])),
            records_ingested_so_far: 1,
        };
        assert!(residual.heap_size() > base, "a residual charges its retained records");
    }
}

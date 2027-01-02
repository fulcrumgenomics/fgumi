//! Inline record buffer for samtools-style memory layout.
//!
//! This module provides a contiguous buffer that stores BAM records inline
//! with pre-computed sort keys, eliminating per-record heap allocations.
//!
//! Key benefits over `Vec<(Key, Record)>`:
//! - Single large allocation instead of millions of small ones
//! - Better cache locality - sequential memory access
//! - Sort by index array, not by moving actual record data
//! - ~24 bytes overhead per record vs ~110 bytes
//!
//! Some helpers (alternative buffer types, reference-array variants) are
//! retained for benchmarking and are reachable only inside the crate.

use crate::arena_pool::PooledSegmentedBuf;
use crate::keys::{RawCoordinateKey, RawSortKey, SortContext};
use crate::segmented_buf::SegmentedBuf;
use fgumi_raw_bam::RawRecordView;
use std::cmp::Ordering;
use std::io::{Read, Write};
use std::sync::Arc;

// ============================================================================
// In-memory sorted chunk (shared-buffer)
// ============================================================================

/// A sorted in-memory chunk: a sort buffer's records, drained after its sort.
///
/// All chunks produced by a single sort share the original
/// `RecordBuffer`'s `SegmentedBuf` via `Arc`, instead of each record
/// owning its own `Vec<u8>`. The previous design called
/// `RawRecord::from(buffer.get_record(r).to_vec())` once per record,
/// paying one `mi_malloc` + memcpy per record (~16 M of each for the
/// twist-umi sort). The shared-buffer design pays zero per-record
/// allocations and reads record bytes directly out of the shared
/// segments at merge time.
///
/// The merge emits each record straight out of the shared `SegmentedBuf`
/// (by index), so a residual record is never copied before it reaches
/// the output. Materialization is allocation-free and the peak memory
/// of the sort drops by ~1× (the materialization no longer transiently
/// doubles the buffer).
pub struct InMemoryChunk<K> {
    /// Shared backing store for record bytes (the original sort
    /// buffer's `SegmentedBuf`). All sibling chunks drained from one
    /// buffer share this Arc, so the segments
    /// are freed only when the last chunk drops. The buffer stays
    /// resident for the entire merge phase, unlike the pre-PR
    /// behavior where per-record `Vec<u8>`s could free incrementally
    /// as the merge consumed them — steady-state RSS during the
    /// merge is slightly higher, but the materialization-peak
    /// memory drops by ~1× (pre-PR transiently held both the buffer
    /// and a full copy in per-record `Vec<u8>`s).
    /// Wrapped in [`PooledSegmentedBuf`] so a chunk drained from a pooled
    /// coordinate arena returns its storage to the
    /// [`ArenaPool`](crate::arena_pool::ArenaPool) when the last `Arc` clone
    /// drops. Non-pooled constructors use `PooledSegmentedBuf::unpooled`.
    data: Arc<PooledSegmentedBuf>,
    /// `(sort_key, byte_offset_in_data, len)` per record, in sorted
    /// order. `offset` is `u64` because a single `SegmentedBuf` can
    /// exceed 4 GiB at high `--max-memory` × `--threads`; `len` is
    /// `u32` because individual BAM records are < 4 GiB.
    records: Vec<(K, u64, u32)>,
}

impl<K> InMemoryChunk<K> {
    /// Construct an empty chunk backed by an empty shared buffer.
    #[must_use]
    pub(crate) fn empty() -> Self {
        Self {
            data: Arc::new(PooledSegmentedBuf::unpooled(SegmentedBuf::default())),
            records: Vec::new(),
        }
    }

    /// Construct a chunk holding the given records, all referencing
    /// the same shared (possibly pooled) data buffer.
    #[must_use]
    pub(crate) fn from_parts(data: Arc<PooledSegmentedBuf>, records: Vec<(K, u64, u32)>) -> Self {
        Self { data, records }
    }

    /// Build a chunk from owned `(key, bytes)` records by packing the bytes into
    /// a fresh `SegmentedBuf`. This **copies** every record, so it is for callers
    /// that already hold owned records (tests, or future owned→shared bridging) —
    /// the production sort path uses `RecordBuffer::drain_into_single_chunk`,
    /// which moves the arena without copying.
    ///
    /// # Panics
    ///
    /// Panics if any record's length exceeds `u32::MAX`. BAM records are always
    /// < 4 GiB, so this cannot happen for real records.
    #[must_use]
    pub fn from_owned_records(records: Vec<(K, Vec<u8>)>) -> Self {
        let mut data = SegmentedBuf::new();
        let records = records
            .into_iter()
            .map(|(key, bytes)| {
                let offset = data.extend_from_slice(&bytes) as u64;
                let len = u32::try_from(bytes.len())
                    .expect("InMemoryChunk record length exceeds u32 (BAM records are < 4 GiB)");
                (key, offset, len)
            })
            .collect();
        Self { data: Arc::new(PooledSegmentedBuf::unpooled(data)), records }
    }

    /// Records the chunk's tuple Vec holds without reallocating (tests that
    /// assert a seal leaves no spare ref capacity resident).
    #[cfg(test)]
    pub(crate) fn records_capacity(&self) -> usize {
        self.records.capacity()
    }

    /// Number of records in the chunk.
    #[must_use]
    pub fn len(&self) -> usize {
        self.records.len()
    }

    /// Test-only: where the chunk's record tuples live, to observe that a
    /// seal moved its refs into the chunk rather than copying them.
    #[cfg(any(test, feature = "test-utils"))]
    #[must_use]
    pub fn records_ptr(&self) -> *const (K, u64, u32) {
        self.records.as_ptr()
    }

    /// Whether the chunk is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// Total record-payload bytes (the sum of record lengths; excludes keys and
    /// index overhead). Used for byte-budget accounting at the chunk boundary.
    #[must_use]
    pub fn payload_bytes(&self) -> usize {
        self.records.iter().map(|(_, _, len)| *len as usize).sum()
    }

    /// Borrow the `i`th record's bytes from the shared data buffer.
    ///
    /// `pub` so out-of-crate consumers (e.g. the block-parallel spill serializer
    /// in `fgumi-pipeline-io`) can iterate a chunk's records zero-copy.
    #[must_use]
    #[allow(clippy::cast_possible_truncation)] // offset/len fit in usize on all supported targets
    pub fn record_bytes(&self, i: usize) -> &[u8] {
        let (_, offset, len) = &self.records[i];
        self.data.slice(*offset as usize, *len as usize)
    }

    /// The `i`th record's body length in bytes, WITHOUT touching the shared
    /// data buffer.
    ///
    /// Reads only the per-record `len` field held in this chunk's contiguous
    /// `records` index — so a scan over `record_len` is cache-friendly and stays
    /// off the (cold) arena, unlike [`record_bytes`](Self::record_bytes) which
    /// slices the backing buffer. The parallel fast-path gather in
    /// `fgumi-pipeline-io`'s `SortMerge` uses this to plan output-block
    /// boundaries (a count/byte-cap split) up front without paying the arena
    /// cache-miss cost per record.
    ///
    /// # Panics
    ///
    /// Panics if `i >= self.len()`.
    #[must_use]
    pub fn record_len(&self, i: usize) -> u32 {
        self.records[i].2
    }

    /// Borrow the `i`th record's sort key.
    ///
    /// `pub` for the same reason as [`record_bytes`](Self::record_bytes).
    #[must_use]
    pub fn key_at(&self, i: usize) -> &K {
        &self.records[i].0
    }
}

/// How a sorted chunk's stored per-record ref yields the merge key of that
/// record. Keys that are their own ref (coordinate and the template lanes)
/// return themselves; a queryname chunk's [`QnKey`](crate::queryname_ref::QnKey)
/// rebuilds the owned key from the record body, exactly as a spilled record's
/// key is rebuilt.
pub trait ChunkRef<K>: Copy + Send + Sync + 'static {
    /// The merge key of the record whose stored ref is `self` and whose body is
    /// `body`.
    fn merge_key(&self, body: &[u8]) -> K;
}

impl<K: RawSortKey + Copy + Send + Sync + 'static> ChunkRef<K> for K {
    #[inline]
    fn merge_key(&self, _body: &[u8]) -> K {
        *self
    }
}

impl<K> Default for InMemoryChunk<K> {
    fn default() -> Self {
        Self::empty()
    }
}

// ============================================================================
// Packed Sort Keys
// ============================================================================

/// Packed sort key for coordinate ordering.
///
/// Format: `(tid << 34) | ((pos+1) << 1) | reverse`
///
/// This allows single u64 comparison for most records. The +1 on pos
/// ensures pos=0 doesn't collide with unmapped (which uses MAX).
#[repr(transparent)]
#[derive(Copy, Clone, Eq, PartialEq, Ord, PartialOrd, Debug)]
pub struct PackedCoordinateKey(pub u64);

impl PackedCoordinateKey {
    /// Create a packed coordinate key.
    ///
    /// # Arguments
    /// * `tid` - Reference sequence ID (-1 for unmapped)
    /// * `pos` - 0-based alignment position
    /// * `reverse` - True if reverse complemented
    /// * `nref` - Number of reference sequences (for unmapped handling)
    #[inline]
    #[must_use]
    #[allow(clippy::cast_sign_loss)]
    pub fn new(tid: i32, pos: i32, reverse: bool, _nref: u32) -> Self {
        if tid < 0 {
            return Self::unmapped();
        }
        let tid = tid as u32;
        // Pack: tid in high bits, (pos+1) in middle, reverse in LSB
        // Using pos+1 so that pos=0 doesn't become 0 in the key
        #[allow(clippy::cast_lossless)] // Explicit bit packing requires precise control
        let key = (u64::from(tid) << 34)
            | ((i64::from(pos) as u64).wrapping_add(1) << 1)
            | u64::from(reverse);
        Self(key)
    }

    /// Create a key for unmapped records (sorts after all mapped).
    #[inline]
    #[must_use]
    pub fn unmapped() -> Self {
        Self(u64::MAX)
    }
}

// ============================================================================
// Record References (Index for Sorting)
// ============================================================================

/// Reference to a record in the buffer (used for sorting).
///
/// This is a lightweight handle that can be sorted efficiently.
/// The actual record data stays in place in the buffer.
///
/// Note: No read name tie-breaking is used, matching samtools behavior.
/// Equal records maintain their original input order (stable sort).
#[repr(C)]
#[derive(Copy, Clone, Debug)]
pub struct RecordRef {
    /// Packed primary sort key for fast comparison.
    pub sort_key: u64,
    /// Offset into `RecordBuffer` where record header starts.
    pub offset: u64,
    /// Length of raw BAM data (excluding inline header).
    pub len: u32,
    /// Padding for 8-byte alignment.
    padding: u32,
}

impl RecordRef {
    /// Construct a `RecordRef` from its public fields (padding is internal).
    /// Primarily for tests and benchmarks that build sort indices directly.
    #[must_use]
    pub fn new(sort_key: u64, offset: u64, len: u32) -> Self {
        Self { sort_key, offset, len, padding: 0 }
    }
}

impl PartialEq for RecordRef {
    fn eq(&self, other: &Self) -> bool {
        self.sort_key == other.sort_key
    }
}

impl Eq for RecordRef {}

impl PartialOrd for RecordRef {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for RecordRef {
    fn cmp(&self, other: &Self) -> Ordering {
        self.sort_key.cmp(&other.sort_key)
    }
}

// ============================================================================
// Inline Header (stored before each record in buffer)
// ============================================================================

/// Inline record header stored in buffer before raw BAM data.
///
/// This header is written once when the record is added and records the
/// length of the BAM bytes that follow it. The sort key is *not* stored
/// here: it is cached in the parallel `RecordRef` index, which is the only
/// place the sort reads it from. Record bytes are accessed via
/// `offset + HEADER_SIZE`, so the header itself is never read back during
/// sorting or merge — only its 8-byte footprint matters.
#[repr(C)]
#[derive(Copy, Clone, Debug)]
struct InlineHeader {
    /// Length of following raw BAM data.
    record_len: u32,
    /// Padding for 8-byte alignment.
    padding: u32,
}

const HEADER_SIZE: usize = std::mem::size_of::<InlineHeader>(); // 8 bytes
const _: () = assert!(
    std::mem::size_of::<InlineHeader>() == HEADER_SIZE,
    "HEADER_SIZE must match size_of::<InlineHeader>()"
);

// ============================================================================
// RecordBuffer - Main Data Structure
// ============================================================================

/// Contiguous buffer for inline record storage.
///
/// Records are stored sequentially in a single allocation:
/// ```text
/// [Header0][BAM0][Header1][BAM1][Header2][BAM2]...
/// ```
///
/// An index array of `RecordRef` is maintained for sorting.
/// Sorting only reorders the index; records stay in place.
pub struct RecordBuffer {
    /// Segmented byte storage for all records (headers + BAM data).
    ///
    /// Held as the pool wrapper, not a bare `SegmentedBuf`: an arena acquired
    /// from the [`ArenaPool`](crate::arena_pool::ArenaPool) lives here for its
    /// whole fill, so if this were
    /// bare, dropping the buffer on any error path would retire that pool slot
    /// permanently. Non-pooled buffers hold an `unpooled` wrapper and drop
    /// normally.
    data: PooledSegmentedBuf,
    /// Index of record references for sorting.
    refs: Vec<RecordRef>,
    /// Number of reference sequences (for unmapped handling).
    nref: u32,
}

/// Segment size for in-memory sort buffers: 256 MiB.
///
/// Both `RecordBuffer` and `TemplateRecordBuffer` use this segment size so that
/// a single BAM record (≤128 MiB in practice) always fits within one segment.
pub const SORT_SEGMENT_SIZE: usize = 256 * 1024 * 1024;

impl RecordBuffer {
    /// Create a new buffer with estimated capacity.
    ///
    /// # Arguments
    /// * `estimated_records` - Expected number of records
    /// * `estimated_bytes` - Expected total bytes of BAM data
    /// * `nref` - Number of reference sequences in header
    #[must_use]
    pub fn with_capacity(estimated_records: usize, estimated_bytes: usize, nref: u32) -> Self {
        Self {
            data: PooledSegmentedBuf::unpooled(SegmentedBuf::with_capacity(
                estimated_bytes + estimated_records * HEADER_SIZE,
                SORT_SEGMENT_SIZE,
            )),
            refs: Vec::with_capacity(estimated_records),
            nref,
        }
    }

    /// Push a record for coordinate sorting.
    ///
    /// Extracts the sort key inline from raw BAM bytes (zero-copy).
    ///
    /// # Errors
    ///
    /// Returns an error if the record (plus header) exceeds the segment size
    /// (256 MiB) or if the record length exceeds `u32::MAX`.
    #[inline]
    pub fn push_coordinate(&mut self, record: &[u8]) -> anyhow::Result<()> {
        // BAM fixed-length block is 32 bytes; coordinate fields end at offset 15.
        const MIN_BAM_RECORD_LEN: usize = 16;
        anyhow::ensure!(
            record.len() >= MIN_BAM_RECORD_LEN,
            "BAM record is truncated: need at least {} bytes to extract coordinate fields, got {}",
            MIN_BAM_RECORD_LEN,
            record.len(),
        );

        let total_bytes = HEADER_SIZE + record.len();
        anyhow::ensure!(
            total_bytes <= SORT_SEGMENT_SIZE,
            "BAM record of {} bytes (+ {} byte header) exceeds segment size of {} bytes; \
             this is likely a malformed BAM file",
            record.len(),
            HEADER_SIZE,
            SORT_SEGMENT_SIZE,
        );
        let len = u32::try_from(record.len())
            .map_err(|_| anyhow::anyhow!("record length {} exceeds u32::MAX", record.len()))?;

        // Extract sort key from raw BAM bytes. The key is cached only in the
        // `RecordRef` index below (the live reader); it is intentionally not
        // stored in the inline header, which now records only the length.
        let sort_key = extract_coordinate_key_inline(record, self.nref);

        // Reserve contiguous space for header + record
        let offset = self.data.reserve_contiguous(total_bytes) as u64;

        // Write inline header (8 bytes: record_len + padding)
        let header = InlineHeader { record_len: len, padding: 0 };
        self.data.extend_in_place(&header.record_len.to_le_bytes());
        self.data.extend_in_place(&header.padding.to_le_bytes());

        // Write raw BAM data
        self.data.extend_in_place(record);

        // Add to index
        self.refs.push(RecordRef { sort_key, offset, len, padding: 0 });
        Ok(())
    }

    /// Sort the index by key (records stay in place).
    ///
    /// Uses radix sort for O(n×k) performance instead of O(n log n) comparison sort.
    /// Falls back to insertion sort for small arrays.
    pub fn sort(&mut self) {
        radix_sort_record_refs(&mut self.refs);
    }

    /// Sort using parallel radix sort (for large arrays).
    ///
    /// Divides data into chunks, sorts each with radix sort, then merges.
    /// For very large arrays this is faster than single-threaded radix sort.
    pub fn par_sort(&mut self) {
        // For parallel sort, we use chunked radix sort
        // Radix sort is already O(n×k), so parallelizing chunks provides
        // linear speedup without the merge overhead of comparison-based parallel sorts
        parallel_radix_sort_record_refs(&mut self.refs);
    }

    /// Drain the (already-sorted) buffer into a single in-memory chunk
    /// whose records share an `Arc<SegmentedBuf>` backing store.
    ///
    /// Used by sort entry points that call `par_sort` directly (e.g.
    /// the single-thread non-rayon path) and then need to hand the
    /// sorted records to the merge as one chunk. After this returns,
    /// both `self.data` and `self.refs` are empty; the caller must
    /// drop the buffer. `iter_sorted()` would yield zero records and
    /// `get_record()` called with a stale `RecordRef` would
    /// index-panic against the empty `SegmentedBuf`.
    #[must_use]
    pub(crate) fn drain_into_single_chunk(&mut self) -> InMemoryChunk<RawCoordinateKey> {
        let data = self.take_data_arc();
        let records: Vec<_> = self
            .refs
            .iter()
            .map(|r| {
                let key = RawCoordinateKey { sort_key: r.sort_key };
                (key, r.offset + HEADER_SIZE as u64, r.len)
            })
            .collect();
        self.refs.clear();
        InMemoryChunk::from_parts(data, records)
    }

    /// Take the backing arena out of the buffer as the shared store for the
    /// chunks drained from it, leaving an empty placeholder behind.
    ///
    /// Moves the **wrapper**, not the inner `SegmentedBuf`, so whether this
    /// arena is pool-managed travels with it: a pooled arena returns to its
    /// [`ArenaPool`](crate::arena_pool::ArenaPool) when the chunk's last `Arc`
    /// drops, an unpooled one just drops. Re-wrapping the inner buffer instead
    /// would deref-coerce past the wrapper, orphan the arena, and leave a
    /// wrong-sized default behind for the pool to reclaim — at the default
    /// `capacity == 1` that retires the only slot permanently.
    ///
    /// Every drain on this type goes through here so that reasoning lives in
    /// one place rather than being re-derived at each call site.
    fn take_data_arc(&mut self) -> Arc<PooledSegmentedBuf> {
        Arc::new(std::mem::take(&mut self.data))
    }

    /// Install a (pool-acquired) arena as this buffer's backing store, replacing
    /// the empty placeholder left by `drain_into_single_chunk`. Requires the
    /// buffer to be drained (no refs).
    pub(crate) fn install_arena(&mut self, arena: PooledSegmentedBuf) {
        // Unconditional (not `debug_assert!`): replacing `self.data` while stale
        // `refs` still index the old arena is a silent data-corruption path for a
        // bit-identical sort engine. This is a state-transition guard, not a
        // hot-path bounds check — the `is_empty()` cost is negligible next to
        // record processing.
        assert!(self.refs.is_empty(), "install_arena over a non-drained buffer");
        self.data = arena;
    }

    /// Get record bytes by reference.
    #[inline]
    #[must_use]
    #[allow(clippy::cast_possible_truncation)]
    pub fn get_record(&self, r: &RecordRef) -> &[u8] {
        self.data.slice(r.offset as usize + HEADER_SIZE, r.len as usize)
    }

    /// Iterate over sorted records.
    pub fn iter_sorted(&self) -> impl Iterator<Item = &[u8]> {
        self.refs.iter().map(|r| self.get_record(r))
    }

    /// Get the record references.
    #[must_use]
    pub fn refs(&self) -> &[RecordRef] {
        &self.refs
    }

    /// Memory usage in bytes (actual data stored, not capacity).
    #[must_use]
    pub fn memory_usage(&self) -> usize {
        self.data.len() + self.refs.len() * std::mem::size_of::<RecordRef>()
    }

    /// Total allocated capacity in bytes (data segments + refs Vec).
    #[must_use]
    pub fn allocated_capacity(&self) -> usize {
        self.data.allocated_capacity() + self.refs.capacity() * std::mem::size_of::<RecordRef>()
    }

    /// Number of data segments in the underlying buffer.
    #[must_use]
    pub fn num_segments(&self) -> usize {
        self.data.num_segments()
    }

    /// Number of records.
    #[must_use]
    pub fn len(&self) -> usize {
        self.refs.len()
    }

    /// Check if buffer is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.refs.is_empty()
    }

    /// Clear the buffer for reuse.
    pub fn clear(&mut self) {
        self.data.clear();
        self.refs.clear();
    }

    /// Get the number of reference sequences.
    #[must_use]
    pub fn nref(&self) -> u32 {
        self.nref
    }
}

// ============================================================================
// Key Extraction Functions
// ============================================================================

/// Extract coordinate sort key directly from raw BAM bytes.
///
/// This is a zero-copy operation that reads fields at fixed offsets.
///
/// For coordinate sorting (following samtools behavior):
/// - Reads with valid tid (>= 0) are sorted by (tid, pos, reverse)
/// - Reads with tid = -1 (no reference) sort at the end
/// - Unmapped reads with a valid tid use that tid for sorting (typically mate's position)
///
/// Note: No read name tie-breaking is used, matching samtools behavior.
/// Equal records maintain their original input order (stable sort).
#[inline]
#[must_use]
pub fn extract_coordinate_key_inline(bam: &[u8], nref: u32) -> u64 {
    let tid = fgumi_raw_bam::ref_id(bam);
    let pos = fgumi_raw_bam::pos(bam);
    let reverse = RawRecordView::new(bam).flags() & fgumi_raw_bam::flags::REVERSE != 0;

    // Pack key based on tid (samtools behavior):
    // - tid >= 0: sort by (tid, pos, reverse) even if unmapped flag is set
    // - tid < 0: unmapped with no reference, sort at end
    if tid < 0 {
        PackedCoordinateKey::unmapped().0
    } else {
        PackedCoordinateKey::new(tid, pos, reverse, nref).0
    }
}

// ============================================================================
// Template-Coordinate Support
// ============================================================================

/// How a [`TemplateKey`] packs its two reference ids, chosen from the header's reference count
/// with [`TidLayout::for_refs`]. Every key compared in one sort, merge or order check must use
/// the same layout, so each derives it from the header it keys records against.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum TidLayout {
    /// Each tid in a 16-bit lane of `primary` (`tid1`, `tid2`, then `pos1`); `secondary` holds
    /// `pos2`, the strands and the library; `cb_hash` holds the cell-barcode hash. For headers
    /// with at most [`TidLayout::NARROW_MAX_REFS`] references.
    Narrow,
    /// `tid1` in the top 31 bits of `primary` and the second slot (its block and tid) in the low
    /// 33; `secondary` holds `pos1` and `pos2`; `cb_hash` holds the strands, the library and the
    /// top 46 bits of the cell-barcode hash. For larger headers. Dropping the hash's low 18 bits
    /// is deliberate: it only orders cells.
    /// Two barcodes collide with odds of about 2^-46 per pair, so about n^2 / 2^47 for n
    /// distinct barcodes (about 7e-5 for a million). Colliding cells compare equal on this lane,
    /// so at a shared coordinate their templates interleave by MI and name instead of forming
    /// one run per cell. A consumer that needs each cell's templates together must gather
    /// them itself, as the position grouper of `fgumi group` and `fgumi dedup` does; see
    /// [`TidLayout::WIDE_CB_DROPPED_BITS`]. The `cb_hash` lane then always varies, so a sort
    /// keeps it (see [`select_template_variant`](crate::template_key::select_template_variant)).
    Wide,
}

impl TidLayout {
    /// The most reference sequences the narrow layout keys. A 16-bit lane holds `tid + 1` below
    /// `0x4000`, with 0 reserved for the `-1` "first" slot and `0xFFFF` for the unmapped-mate
    /// sentinel; the second lane's values from `0x4000` place carried molecules (see
    /// [`TemplateKeyForm::Carried`]), and a cross-first pair's far tid is packed in 14 bits (see
    /// [`TemplateKeyForm::CrossFirst`]).
    pub const NARROW_MAX_REFS: usize = 16_383;

    /// How many low bits of the cell-barcode hash [`TidLayout::Wide`] leaves out of its key.
    /// Cells whose hashes differ only in these bits compare equal on the barcode lane.
    pub const WIDE_CB_DROPPED_BITS: u32 = 18;

    /// The layout for a header with `n_refs` reference sequences: [`TidLayout::Narrow`] up to
    /// [`TidLayout::NARROW_MAX_REFS`], else [`TidLayout::Wide`].
    #[must_use]
    pub const fn for_refs(n_refs: usize) -> Self {
        if n_refs <= Self::NARROW_MAX_REFS { Self::Narrow } else { Self::Wide }
    }

    /// The layout for records keyed against `header`: [`TidLayout::for_refs`] of its reference
    /// count. Every key compared in one sort, merge or order check derives it this way.
    #[must_use]
    pub fn for_header(header: &noodles::sam::Header) -> Self {
        Self::for_refs(header.reference_sequences().len())
    }
}

/// Which of a contig's five blocks a [`TemplateKey`] places a template in (see
/// [`TemplateKey::with_form`]). On a contig `c` the blocks sort in this order: [`Self::First`];
/// [`Self::CrossFirst`] with lower tid `c`; pairs with both ends on `c`; [`Self::Carried`] with
/// far tid `c`; templates with one mapped primary. [`Self::Plain`] covers the pair and
/// one-primary blocks, and pairs on two contigs that carry no form, which sort after the
/// same-contig pairs by their far tid.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum TemplateKeyForm {
    /// Keyed by its two slots as [`TemplateKey::new`] keys them.
    Plain,
    /// The "first" form of `tc`: a half-mapped template at the head of its mapped read's contig,
    /// ordered within the block by that read's position and strand.
    First,
    /// The "cross-first" form of `tc`: a pair whose ends are on two contigs, on its lower contig
    /// after the "first" block, ordered within the block by (far tid, lower position, far
    /// position, strands, library, ...).
    CrossFirst,
    /// The "carried" form of `tc`: a molecule whose ends are on two contigs, on its far contig
    /// after that contig's pairs, ordered within the block by (lower tid, lower position, far
    /// position, strands, library, ...).
    Carried,
}

impl TemplateKeyForm {
    /// The form `tc` is stamped with.
    #[must_use]
    pub fn of(tc: &fgumi_raw_bam::TemplateCoordinateTag) -> Self {
        if tc.is_first() {
            Self::First
        } else if tc.is_cross_first() {
            Self::CrossFirst
        } else if tc.is_carried() {
            Self::Carried
        } else {
            Self::Plain
        }
    }
}

/// Extended key for template-coordinate sorting.
///
/// Template-coordinate requires comparing multiple fields:
/// tid1, tid2, pos1, pos2, neg1, neg2, library, CB, MI, name, `is_upper`
///
/// This is the field order of `samtools sort --template-coordinate` (samtools 1.24
/// or later, which compares CB). Library must precede CB, MI, and name so that all
/// of one library's templates at a position are contiguous.
///
/// We pack these into 5 u64 values for efficient comparison.
/// The `name_hash_upper` field packs both `name_hash` and `is_upper`:
/// - Upper 63 bits: name hash (groups same names together)
/// - Lowest bit: `is_upper` (false=0, true=1)
///
/// This ensures reads from the same template stay together (same hash),
/// with `is_upper=false` sorting before `is_upper=true`.
#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, bytemuck::Pod, bytemuck::Zeroable)]
pub struct TemplateKey {
    /// [`TidLayout::Narrow`]: ((tid1 + 1) << 48) | ((tid2 + 1) << 32) | pos1.
    /// [`TidLayout::Wide`]: (tid1 << 33) | (2^31 + tid2).
    /// Comparison order matches samtools: tid1, tid2, pos1. The forms of
    /// [`TemplateKey::with_form`] pack this lane (and, for the narrow "first" and
    /// "cross-first" forms, `secondary`) differently.
    pub primary: u64,
    /// [`TidLayout::Narrow`]: (pos2 << 32) | (!neg1 << 17) | (!neg2 << 16) | library.
    /// [`TidLayout::Wide`]: (pos1 << 32) | pos2.
    /// neg flags inverted so reverse (neg=true) sorts before forward (neg=false);
    /// the library ordinal follows the strands. Under [`TidLayout::Wide`] both live in `cb_hash`.
    pub secondary: u64,
    /// [`TidLayout::Narrow`]: hash of the CB (cellular barcode) tag value, compared after
    /// library; 0 when no cell tag is present or `cell_tag` is disabled.
    /// [`TidLayout::Wide`]: (!neg1 << 63) | (!neg2 << 62) | (library << 46) | (hash >> 18).
    pub cb_hash: u64,
    /// Packed: (`mi_value` << 1) | !`mi_suffix`; zero when the record has no MI.
    pub tertiary: u64,
    /// Packed: (`name_hash` << 1) | `is_upper`
    /// This ensures same-name records group together, with `is_upper` as tie-breaker.
    pub name_hash_upper: u64,
}

impl TemplateKey {
    /// Create a new template key from extracted fields, packed in `layout`.
    ///
    /// The key orders by (tid1, tid2, pos1, pos2, strands, library, CB, MI, name, `is_upper`),
    /// with `i32::MAX` as tid2 (unmapped mate) after every contig and a negative tid2 before
    /// contig 0. A caller keying a record from its own fields, whose mate ref may be a raw `-1`,
    /// must clamp it to 0 first (as
    /// [`extract_template_key_inline`](crate::extract_template_key_inline) does), or the record
    /// sorts ahead of contig 0's pairs instead of among them. A template stamped with a form of
    /// `tc`, the "first" form included, is keyed with [`Self::with_form`] instead.
    ///
    /// Under [`TidLayout::Narrow`] each tid is packed into its 16-bit lane as `tid + 1`, so a
    /// negative tid1 too sorts before contig 0; tids must be below
    /// [`TidLayout::NARROW_MAX_REFS`], or they collide with the lanes the forms use. Under
    /// [`TidLayout::Wide`] a negative tid1 shares contig 0's lane, and every tid below
    /// `i32::MAX` keys in order.
    #[allow(clippy::too_many_arguments, clippy::cast_sign_loss)]
    #[must_use]
    pub fn new(
        layout: TidLayout,
        tid1: i32,
        pos1: i32,
        neg1: bool,
        tid2: i32,
        pos2: i32,
        neg2: bool,
        cb_hash: u64,
        library: u32,
        mi: (u64, bool),
        name_hash: u64,
        is_upper: bool,
    ) -> Self {
        // Convert signed positions to unsigned preserving sort order (XOR with sign bit).
        // This ensures negative positions sort correctly before positive ones.
        // i32::MAX maps to 0xFFFFFFFF which sorts last (used for unmapped mate sentinel).
        let pos1_packed = u64::from((pos1 as u32) ^ 0x8000_0000) & 0xFFFF_FFFF;
        let pos2_packed = u64::from((pos2 as u32) ^ 0x8000_0000) & 0xFFFF_FFFF;
        let p3 = Self::pack_tertiary(mi);

        // Pack name_hash and is_upper: hash in upper 63 bits, is_upper in bit 0
        // This ensures same-name records group together, with is_upper=false before is_upper=true
        let p4 = (name_hash << 1) | u64::from(is_upper);

        match layout {
            TidLayout::Narrow => {
                // Pack primary: tid1 (bits 63-48), tid2 (bits 47-32), pos1 (bits 31-0)
                // This ensures comparison order matches samtools: tid1, tid2, pos1
                let p1 = (Self::pack_tid(tid1) << 48) | (Self::pack_tid(tid2) << 32) | pos1_packed;
                let p2 = Self::pack_secondary(pos2_packed, neg1, neg2, library);
                Self { primary: p1, secondary: p2, cb_hash, tertiary: p3, name_hash_upper: p4 }
            }
            TidLayout::Wide => Self {
                // tid1 (bits 63-33), the second slot (bits 32-0); then pos1, pos2; then strands
                // and library ahead of the cell-barcode hash, keeping samtools' comparison order.
                primary: Self::pack_wide_primary(tid1, Self::pack_wide_slot(tid2)),
                secondary: (pos1_packed << 32) | pos2_packed,
                cb_hash: Self::pack_wide_cb(neg1, neg2, library, cb_hash),
                tertiary: p3,
                name_hash_upper: p4,
            },
        }
    }

    /// The narrow second lane of a carried molecule with lower tid `t` is this plus `t`: above
    /// every `tid + 1` the narrow layout holds and below the `0xFFFF` sentinel.
    const NARROW_CARRIED_LANE: u64 = 0x4000;

    /// The wide second slot of a standard tid `t` is this plus `t`. Below it lie the "first" slot
    /// (0) and the cross-first slots (`1 + far`).
    const WIDE_PAIR_SLOT: u64 = 1 << 31;

    /// The wide second slot of a carried molecule with lower tid `t` is this plus `t`: above every
    /// standard slot and below the unmapped-mate sentinel ([`Self::WIDE_MAX_SLOT`]).
    const WIDE_CARRIED_SLOT: u64 = 1 << 32;

    /// The wide second slot of the unmapped-mate sentinel (`i32::MAX`): all 33 bits set.
    const WIDE_MAX_SLOT: u64 = (1 << 33) - 1;

    /// Create a template key for a template stamped with a form of `tc`, from its two slots as the
    /// tag decodes them (lower end first). [`TemplateKeyForm::Plain`] is exactly [`Self::new`].
    ///
    /// The forms place the template in its block of the contig (see [`TemplateKeyForm`]):
    /// - [`TemplateKeyForm::First`]: the tid2, pos2 and neg2 given are the "first" sentinel slot.
    ///   Narrow: the "head" layout below, with 0 for the far tid.
    /// - [`TemplateKeyForm::CrossFirst`]: on tid1's contig. Narrow: the "head" layout with
    ///   `tid2 + 1` for the far tid. Wide: second slot `1 + tid2`.
    /// - [`TemplateKeyForm::Carried`]: on tid2's contig. Narrow: tid lanes `tid2 + 1` and
    ///   `0x4000 + tid1`. Wide: tid2 in the top lane and second slot `2^32 + tid1`.
    ///
    /// The narrow "head" layout keeps tid1's lane and a 0 second lane, as the "first" slot of
    /// [`Self::new`] does, and packs (far tid in 14 bits, pos1, pos2, !neg1, !neg2, library)
    /// into the 96 bits that follow; this is why the narrow layout holds at most
    /// [`TidLayout::NARROW_MAX_REFS`] references. Every lane after `secondary` is as for
    /// [`Self::new`].
    ///
    /// Debug builds check that a cross-first or carried key has two mapped ends on different
    /// references, and that a narrow form key's tids are below [`TidLayout::NARROW_MAX_REFS`].
    #[allow(clippy::too_many_arguments, clippy::cast_sign_loss)]
    #[must_use]
    pub fn with_form(
        form: TemplateKeyForm,
        layout: TidLayout,
        tid1: i32,
        pos1: i32,
        neg1: bool,
        tid2: i32,
        pos2: i32,
        neg2: bool,
        cb_hash: u64,
        library: u32,
        mi: (u64, bool),
        name_hash: u64,
        is_upper: bool,
    ) -> Self {
        let plain = Self::new(
            layout, tid1, pos1, neg1, tid2, pos2, neg2, cb_hash, library, mi, name_hash, is_upper,
        );
        if matches!(form, TemplateKeyForm::CrossFirst | TemplateKeyForm::Carried) {
            debug_assert!(
                tid1 != tid2 && tid1 >= 0 && tid2 >= 0 && tid2 != i32::MAX,
                "a {form:?} key needs two mapped ends on different references: {tid1}, {tid2}"
            );
        }
        if layout == TidLayout::Narrow && form != TemplateKeyForm::Plain {
            let narrow =
                |tid: i32| usize::try_from(tid).is_ok_and(|t| t < TidLayout::NARROW_MAX_REFS);
            debug_assert!(
                narrow(tid1) && (form == TemplateKeyForm::First || narrow(tid2)),
                "a narrow {form:?} key needs tids below {}: {tid1}, {tid2}",
                TidLayout::NARROW_MAX_REFS
            );
        }
        let pos1_packed = u64::from((pos1 as u32) ^ 0x8000_0000);
        let pos2_packed = u64::from((pos2 as u32) ^ 0x8000_0000);
        match (layout, form) {
            (_, TemplateKeyForm::Plain) | (TidLayout::Wide, TemplateKeyForm::First) => plain,
            (TidLayout::Narrow, TemplateKeyForm::First | TemplateKeyForm::CrossFirst) => {
                let far =
                    if form == TemplateKeyForm::First { 0 } else { Self::pack_tid(tid2) & 0x3FFF };
                let primary = (Self::pack_tid(tid1) << 48) | (far << 18) | (pos1_packed >> 14);
                let secondary = ((pos1_packed & 0x3FFF) << 50)
                    | (pos2_packed << 18)
                    | (Self::pack_secondary(0, neg1, neg2, library) & 0x3_FFFF);
                Self { primary, secondary, ..plain }
            }
            (TidLayout::Narrow, TemplateKeyForm::Carried) => {
                let lower = Self::NARROW_CARRIED_LANE + u64::from(tid1.max(0).cast_unsigned());
                let primary = (Self::pack_tid(tid2) << 48) | (lower << 32) | pos1_packed;
                Self { primary, ..plain }
            }
            (TidLayout::Wide, TemplateKeyForm::CrossFirst) => {
                let far = 1 + u64::from(tid2.max(0).cast_unsigned());
                Self { primary: Self::pack_wide_primary(tid1, far), ..plain }
            }
            (TidLayout::Wide, TemplateKeyForm::Carried) => {
                let lower = Self::WIDE_CARRIED_SLOT + u64::from(tid1.max(0).cast_unsigned());
                Self { primary: Self::pack_wide_primary(tid2, lower), ..plain }
            }
        }
    }

    /// Pack one tid lane: `i32::MAX` (unmapped mate) -> `0xFFFF`, negative -> 0,
    /// otherwise `tid + 1`. The shift leaves 0 free for the `-1` "first" slot
    /// that sorts a half-mapped template ahead of every pair on its contig, and
    /// [`TidLayout::NARROW_MAX_REFS`] keeps `tid + 1` below the carried lanes
    /// (`0x4000` and up) and the `0xFFFF` sentinel.
    #[inline]
    #[allow(clippy::cast_sign_loss)]
    fn pack_tid(tid: i32) -> u64 {
        if tid == i32::MAX { 0xFFFF_u64 } else { ((tid.max(-1) + 1) as u64) & 0xFFFF }
    }

    /// The wide layout's `primary` lane: tid1 (negative -> 0) in bits 63-33 and the 33-bit
    /// second slot `slot` below it.
    #[inline]
    fn pack_wide_primary(tid1: i32, slot: u64) -> u64 {
        (u64::from(tid1.max(0).cast_unsigned()) << 33) | slot
    }

    /// The wide layout's 33-bit second slot of a standard tid2: `i32::MAX` (unmapped mate) ->
    /// all ones, negative (the "first" slot) -> 0, otherwise `2^31 + tid2`. The values between
    /// are the forms' (see [`Self::with_form`]).
    #[inline]
    fn pack_wide_slot(tid2: i32) -> u64 {
        if tid2 == i32::MAX {
            Self::WIDE_MAX_SLOT
        } else if tid2 < 0 {
            0
        } else {
            Self::WIDE_PAIR_SLOT + u64::from(tid2.cast_unsigned())
        }
    }

    /// Pack the wide layout's `cb_hash` lane: !neg1 (bit 63), !neg2 (bit 62), the
    /// library ordinal (bits 61-46) and the top 46 bits of the cell-barcode hash, so
    /// strands and library are compared before the barcode, as in the narrow layout.
    #[inline]
    fn pack_wide_cb(neg1: bool, neg2: bool, library: u32, cb_hash: u64) -> u64 {
        (u64::from(!neg1) << 63)
            | (u64::from(!neg2) << 62)
            | ((u64::from(library) & 0xFFFF) << 46)
            | (cb_hash >> TidLayout::WIDE_CB_DROPPED_BITS)
    }

    /// Pack the `secondary` lane: pos2 (bits 63-32), !neg1 (bit 17), !neg2
    /// (bit 16), library ordinal (bits 15-0).
    ///
    /// The neg flags are inverted because samtools sorts reverse (neg=true) before
    /// forward (neg=false): storing !neg gives !true=0 < !false=1. The library
    /// ordinal sits below the strands so it is compared after them and before the
    /// `cb_hash` lane, matching samtools' library-then-CB order.
    #[inline]
    fn pack_secondary(pos2_packed: u64, neg1: bool, neg2: bool, library: u32) -> u64 {
        (pos2_packed << 32)
            | (u64::from(!neg1) << 17)
            | (u64::from(!neg2) << 16)
            | (u64::from(library) & 0xFFFF)
    }

    /// The largest `mi_value` the `tertiary` lane holds; larger values are truncated to their low bits.
    pub const MAX_MI_VALUE: u64 = (1 << 62) - 1;

    /// The `(value, is_a)` pair [`TemplateKey::new`] packs for a parsed `MI`.
    ///
    /// A present MI is stored one higher than its value, so that MI 0 packs to a non-zero lane: an absent MI packs
    /// to zero and sorts first (as samtools' empty MI does), and auto `--key-types` keeps the MI lane whenever the
    /// first record carries any MI.
    #[inline]
    #[must_use]
    pub(crate) fn mi_field(mi: Option<(u64, bool)>) -> (u64, bool) {
        mi.map_or((0, true), |(value, is_a)| (value.min(Self::MAX_MI_VALUE - 1) + 1, is_a))
    }

    /// The `tertiary` lane of a record with this parsed `MI`: zero when absent.
    #[inline]
    #[must_use]
    pub fn mi_lane(mi: Option<(u64, bool)>) -> u64 {
        Self::pack_tertiary(Self::mi_field(mi))
    }

    /// Pack the `tertiary` lane: `mi_value` (bits 62-1) and !`mi_suffix` (bit 0).
    ///
    /// A `/B` suffix sorts after `/A`, so the bit stores `!is_a`.
    #[inline]
    fn pack_tertiary(mi: (u64, bool)) -> u64 {
        ((mi.0 & Self::MAX_MI_VALUE) << 1) | u64::from(!mi.1)
    }

    /// Create a key for completely unmapped records, packed in `layout`.
    ///
    /// The tid and position lanes are all ones and the strands forward, so these
    /// sort after every mapped key. `library` and `mi` are packed identically to
    /// [`TemplateKey::new`] so a fully-unmapped read realizes the same library and
    /// MI as its mapped, same-template peers (#375).
    #[must_use]
    pub fn unmapped(
        layout: TidLayout,
        name_hash: u64,
        cb_hash: u64,
        library: u32,
        mi: (u64, bool),
        is_read2: bool,
    ) -> Self {
        let (secondary, cb_hash) = match layout {
            TidLayout::Narrow => {
                (Self::pack_secondary(0xFFFF_FFFF, false, false, library), cb_hash)
            }
            TidLayout::Wide => (u64::MAX, Self::pack_wide_cb(false, false, library, cb_hash)),
        };
        Self {
            primary: u64::MAX,
            secondary,
            cb_hash,
            tertiary: Self::pack_tertiary(mi),
            name_hash_upper: (name_hash << 1) | u64::from(is_read2),
        }
    }

    /// Create a zeroed key (used as dummy for memory operations).
    #[inline]
    #[must_use]
    pub fn zeroed() -> Self {
        Self { primary: 0, secondary: 0, cb_hash: 0, tertiary: 0, name_hash_upper: 0 }
    }
}

impl Default for TemplateKey {
    fn default() -> Self {
        Self::zeroed()
    }
}

impl TemplateKey {
    /// Serialize to bytes for storage in keyed temp files.
    #[inline]
    #[must_use]
    pub fn to_bytes(&self) -> [u8; 40] {
        let mut buf = [0u8; 40];
        buf[0..8].copy_from_slice(&self.primary.to_le_bytes());
        buf[8..16].copy_from_slice(&self.secondary.to_le_bytes());
        buf[16..24].copy_from_slice(&self.cb_hash.to_le_bytes());
        buf[24..32].copy_from_slice(&self.tertiary.to_le_bytes());
        buf[32..40].copy_from_slice(&self.name_hash_upper.to_le_bytes());
        buf
    }

    /// Deserialize from bytes read from keyed temp files.
    #[inline]
    #[must_use]
    pub fn from_bytes(buf: &[u8; 40]) -> Self {
        Self {
            primary: u64::from_le_bytes([
                buf[0], buf[1], buf[2], buf[3], buf[4], buf[5], buf[6], buf[7],
            ]),
            secondary: u64::from_le_bytes([
                buf[8], buf[9], buf[10], buf[11], buf[12], buf[13], buf[14], buf[15],
            ]),
            cb_hash: u64::from_le_bytes([
                buf[16], buf[17], buf[18], buf[19], buf[20], buf[21], buf[22], buf[23],
            ]),
            tertiary: u64::from_le_bytes([
                buf[24], buf[25], buf[26], buf[27], buf[28], buf[29], buf[30], buf[31],
            ]),
            name_hash_upper: u64::from_le_bytes([
                buf[32], buf[33], buf[34], buf[35], buf[36], buf[37], buf[38], buf[39],
            ]),
        }
    }
}

impl PartialOrd for TemplateKey {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for TemplateKey {
    fn cmp(&self, other: &Self) -> Ordering {
        self.primary
            .cmp(&other.primary)
            .then_with(|| self.secondary.cmp(&other.secondary))
            .then_with(|| self.cb_hash.cmp(&other.cb_hash))
            .then_with(|| self.tertiary.cmp(&other.tertiary))
            // name_hash_upper comparison handles both name grouping AND is_upper ordering
            .then_with(|| self.name_hash_upper.cmp(&other.name_hash_upper))
    }
}

impl TemplateKey {
    /// Compare only core fields (tid1, tid2, pos1, pos2, neg1, neg2, library, CB, MI).
    ///
    /// This ignores the `name_hash` tie-breaker, allowing verification to accept
    /// both fgumi and samtools sorted files, which otherwise differ in how they
    /// break ties on name. They can also differ where several cell barcodes or MI
    /// values share a position: fgumi orders CB by hash and MI numerically, while
    /// samtools compares both as strings.
    #[inline]
    #[must_use]
    pub fn core_cmp(&self, other: &Self) -> Ordering {
        self.primary
            .cmp(&other.primary)
            .then_with(|| self.secondary.cmp(&other.secondary))
            .then_with(|| self.cb_hash.cmp(&other.cb_hash))
            .then_with(|| self.tertiary.cmp(&other.tertiary))
    }
}

/// Full 5-lane template-coordinate key (alias of [`TemplateKey`]).
///
/// Used as the canonical full-width key from which narrow keys are derived and
/// against which decode-time verify compares. Identical layout / `Ord` / radix.
pub type TemplateKey40 = TemplateKey;

impl RawSortKey for TemplateKey {
    /// The merge of independently sorted BAM inputs (`fgumi merge`) extracts
    /// each key from the record body with the merged header's context, full
    /// width (every lane, CB included). A spill run carries its key as a
    /// prefix, so a sort's merge passes `None`.
    type MergeCtx = Option<Arc<crate::template_key::TemplateKeyContext>>;

    type MergeHint = ();

    const SERIALIZED_SIZE: Option<usize> = Some(40);

    /// # Panics
    ///
    /// Always panics. `TemplateKey` extraction requires a [`LibraryLookup`](crate::LibraryLookup)
    /// context not available through the `RawSortKey` trait interface. All
    /// callers must use `extract_template_key_inline()` instead.
    fn extract(_bam: &[u8], _ctx: &SortContext) -> Self {
        unreachable!(
            "TemplateKey::extract() should not be called directly. \
             Use extract_template_key_inline() with LibraryLookup instead."
        )
    }

    /// The full key of `bam`, from the merge context.
    ///
    /// # Panics
    ///
    /// Without a context: only a body-keyed merge (which always passes one)
    /// extracts template keys from bodies.
    #[inline]
    fn extract_from_record_in(
        ctx: &Self::MergeCtx,
        _hint: &mut Self::MergeHint,
        bam: &[u8],
    ) -> Self {
        ctx.as_ref().expect("a body-keyed template merge passes its key context").extract_one(bam).0
    }

    /// The name-hash tie-breaker is fgumi's own (samtools breaks ties by
    /// name), so an input is in template-coordinate order when its core lanes
    /// are ([`Self::core_cmp`]), as `fgumi sort --verify` checks.
    #[inline]
    fn input_order_cmp(&self, prev: &Self) -> Ordering {
        self.core_cmp(prev)
    }

    #[inline]
    fn write_to<W: Write>(&self, writer: &mut W) -> std::io::Result<()> {
        writer.write_all(&self.to_bytes())
    }

    #[inline]
    fn read_from<R: Read>(reader: &mut R) -> std::io::Result<Self> {
        let mut buf = [0u8; 40];
        reader.read_exact(&mut buf)?;
        Ok(Self::from_bytes(&buf))
    }
}

/// Lite template-coordinate key: only the always-present lanes
/// (`primary`, `secondary`, `name_hash_upper`). 24 bytes.
///
/// Valid only when neither optional word (`cb_hash`, `tertiary`) varies across
/// records — verified at decode time. Lanes are in canonical sort precedence.
#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default, bytemuck::Pod, bytemuck::Zeroable)]
pub struct TemplateKey24 {
    /// [`TemplateKey::primary`], packed per [`TidLayout`].
    pub primary: u64,
    /// [`TemplateKey::secondary`], packed per [`TidLayout`].
    pub secondary: u64,
    /// Packed (`name_hash`<<1 | `is_upper`).
    pub name_hash_upper: u64,
}

impl TemplateKey24 {
    /// Serialize to bytes for storage in keyed temp files.
    #[inline]
    #[must_use]
    pub fn to_bytes(self) -> [u8; 24] {
        let mut buf = [0u8; 24];
        buf[0..8].copy_from_slice(&self.primary.to_le_bytes());
        buf[8..16].copy_from_slice(&self.secondary.to_le_bytes());
        buf[16..24].copy_from_slice(&self.name_hash_upper.to_le_bytes());
        buf
    }

    /// Deserialize from bytes read from keyed temp files.
    #[inline]
    #[must_use]
    pub fn from_bytes(buf: &[u8; 24]) -> Self {
        Self {
            primary: u64::from_le_bytes([
                buf[0], buf[1], buf[2], buf[3], buf[4], buf[5], buf[6], buf[7],
            ]),
            secondary: u64::from_le_bytes([
                buf[8], buf[9], buf[10], buf[11], buf[12], buf[13], buf[14], buf[15],
            ]),
            name_hash_upper: u64::from_le_bytes([
                buf[16], buf[17], buf[18], buf[19], buf[20], buf[21], buf[22], buf[23],
            ]),
        }
    }

    /// Build a lite key from a full extracted key, dropping the optional lanes.
    /// Valid only when `cb_hash` and `tertiary` are constant across all records.
    #[inline]
    #[must_use]
    pub fn from_full(full: &TemplateKey40) -> Self {
        Self {
            primary: full.primary,
            secondary: full.secondary,
            name_hash_upper: full.name_hash_upper,
        }
    }

    /// Compare only the non-tie-breaker lanes (everything except `name_hash_upper`).
    #[inline]
    #[must_use]
    pub fn core_cmp(&self, other: &Self) -> Ordering {
        self.primary.cmp(&other.primary).then_with(|| self.secondary.cmp(&other.secondary))
    }
}

impl PartialOrd for TemplateKey24 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for TemplateKey24 {
    fn cmp(&self, other: &Self) -> Ordering {
        self.primary
            .cmp(&other.primary)
            .then_with(|| self.secondary.cmp(&other.secondary))
            .then_with(|| self.name_hash_upper.cmp(&other.name_hash_upper))
    }
}

/// Single-optional template key: `primary`, `secondary`, one optional lane
/// (`opt` = `cb_hash` OR tertiary), `name_hash_upper`. 32 bytes.
///
/// Used when exactly one optional word is non-constant. The `opt` lane source
/// (`cb_hash` vs tertiary) is fixed by the constructor chosen at sort start; the
/// layout and `Ord` are identical for both — see `from_full_cb` / `from_full_tertiary` (T3).
#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default, bytemuck::Pod, bytemuck::Zeroable)]
pub struct TemplateKey32 {
    /// [`TemplateKey::primary`], packed per [`TidLayout`].
    pub primary: u64,
    /// [`TemplateKey::secondary`], packed per [`TidLayout`].
    pub secondary: u64,
    /// The single retained optional lane (`cb_hash` or tertiary).
    pub opt: u64,
    /// Packed (`name_hash`<<1 | `is_upper`).
    pub name_hash_upper: u64,
}

impl TemplateKey32 {
    /// Serialize to bytes for storage in keyed temp files.
    #[inline]
    #[must_use]
    pub fn to_bytes(self) -> [u8; 32] {
        let mut buf = [0u8; 32];
        buf[0..8].copy_from_slice(&self.primary.to_le_bytes());
        buf[8..16].copy_from_slice(&self.secondary.to_le_bytes());
        buf[16..24].copy_from_slice(&self.opt.to_le_bytes());
        buf[24..32].copy_from_slice(&self.name_hash_upper.to_le_bytes());
        buf
    }

    /// Deserialize from bytes read from keyed temp files.
    #[inline]
    #[must_use]
    pub fn from_bytes(buf: &[u8; 32]) -> Self {
        Self {
            primary: u64::from_le_bytes([
                buf[0], buf[1], buf[2], buf[3], buf[4], buf[5], buf[6], buf[7],
            ]),
            secondary: u64::from_le_bytes([
                buf[8], buf[9], buf[10], buf[11], buf[12], buf[13], buf[14], buf[15],
            ]),
            opt: u64::from_le_bytes([
                buf[16], buf[17], buf[18], buf[19], buf[20], buf[21], buf[22], buf[23],
            ]),
            name_hash_upper: u64::from_le_bytes([
                buf[24], buf[25], buf[26], buf[27], buf[28], buf[29], buf[30], buf[31],
            ]),
        }
    }

    /// Build a single-optional key keeping `cb_hash` in the `opt` lane
    /// (single-cell, pre-group). Valid only when `tertiary` is constant.
    #[inline]
    #[must_use]
    pub fn from_full_cb(full: &TemplateKey40) -> Self {
        Self {
            primary: full.primary,
            secondary: full.secondary,
            opt: full.cb_hash,
            name_hash_upper: full.name_hash_upper,
        }
    }

    /// Build a single-optional key keeping `tertiary` (mi) in the `opt` lane
    /// (post-group). Valid only when `cb_hash` is constant.
    #[inline]
    #[must_use]
    pub fn from_full_tertiary(full: &TemplateKey40) -> Self {
        Self {
            primary: full.primary,
            secondary: full.secondary,
            opt: full.tertiary,
            name_hash_upper: full.name_hash_upper,
        }
    }

    /// Compare only the non-tie-breaker lanes (everything except `name_hash_upper`).
    ///
    /// Includes `opt` because it is a core sort lane (either `cb_hash` or tertiary,
    /// both core fields in `TemplateKey40::core_cmp`).
    #[inline]
    #[must_use]
    pub fn core_cmp(&self, other: &Self) -> Ordering {
        self.primary
            .cmp(&other.primary)
            .then_with(|| self.secondary.cmp(&other.secondary))
            .then_with(|| self.opt.cmp(&other.opt))
    }
}

impl PartialOrd for TemplateKey32 {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for TemplateKey32 {
    fn cmp(&self, other: &Self) -> Ordering {
        self.primary
            .cmp(&other.primary)
            .then_with(|| self.secondary.cmp(&other.secondary))
            .then_with(|| self.opt.cmp(&other.opt))
            .then_with(|| self.name_hash_upper.cmp(&other.name_hash_upper))
    }
}

impl RawSortKey for TemplateKey24 {
    type MergeCtx = ();

    type MergeHint = ();

    const SERIALIZED_SIZE: Option<usize> = Some(24);

    /// # Panics
    ///
    /// Always panics. Narrow template keys are derived from a full extracted
    /// key via `from_full`, never extracted directly; extraction is full-width
    /// only (see [`TemplateKey::extract`]).
    fn extract(_bam: &[u8], _ctx: &SortContext) -> Self {
        unreachable!(
            "TemplateKey24::extract() should not be called directly. \
             Narrow keys are derived from a full TemplateKey40 via from_full()."
        )
    }

    #[inline]
    fn write_to<W: Write>(&self, writer: &mut W) -> std::io::Result<()> {
        writer.write_all(&self.to_bytes())
    }

    #[inline]
    fn read_from<R: Read>(reader: &mut R) -> std::io::Result<Self> {
        let mut buf = [0u8; 24];
        reader.read_exact(&mut buf)?;
        Ok(Self::from_bytes(&buf))
    }
}

impl RawSortKey for TemplateKey32 {
    type MergeCtx = ();

    type MergeHint = ();

    const SERIALIZED_SIZE: Option<usize> = Some(32);

    /// # Panics
    ///
    /// Always panics. Narrow template keys are derived from a full extracted
    /// key via `from_full`, never extracted directly; extraction is full-width
    /// only (see [`TemplateKey::extract`]).
    fn extract(_bam: &[u8], _ctx: &SortContext) -> Self {
        unreachable!(
            "TemplateKey32::extract() should not be called directly. \
             Narrow keys are derived from a full TemplateKey40 via from_full()."
        )
    }

    #[inline]
    fn write_to<W: Write>(&self, writer: &mut W) -> std::io::Result<()> {
        writer.write_all(&self.to_bytes())
    }

    #[inline]
    fn read_from<R: Read>(reader: &mut R) -> std::io::Result<Self> {
        let mut buf = [0u8; 32];
        reader.read_exact(&mut buf)?;
        Ok(Self::from_bytes(&buf))
    }
}

/// Lane-addressable template key usable by the generic radix and buffer.
///
/// `primary` is always lane 0. `remaining_fields` lists the post-primary lanes in sort
/// precedence, of arity `LANES - 1`. `Ord` must compare the lanes in that order as plain
/// `u64`s: the radix sort goes through them as high and low 32-bit halves.
pub trait TemplateLaneKey:
    Copy + Clone + Ord + Default + bytemuck::Pod + Send + Sync + 'static
{
    /// Number of u64 lanes (3, 4, or 5).
    const LANES: usize;
    /// The primary (first) lane.
    fn primary(&self) -> u64;
    /// Post-primary lanes, in sort precedence (length `LANES - 1`).
    fn remaining_fields() -> &'static [fn(&Self) -> u64];
    /// Build from a full extracted key (drops constant lanes).
    fn from_full(full: &TemplateKey40) -> Self;
}

impl TemplateLaneKey for TemplateKey24 {
    const LANES: usize = 3;

    #[inline]
    fn primary(&self) -> u64 {
        self.primary
    }

    fn remaining_fields() -> &'static [fn(&Self) -> u64] {
        const F: [fn(&TemplateKey24) -> u64; 2] = [|k| k.secondary, |k| k.name_hash_upper];
        &F
    }

    #[inline]
    fn from_full(full: &TemplateKey40) -> Self {
        TemplateKey24::from_full(full)
    }
}

impl TemplateLaneKey for TemplateKey32 {
    const LANES: usize = 4;

    #[inline]
    fn primary(&self) -> u64 {
        self.primary
    }

    fn remaining_fields() -> &'static [fn(&Self) -> u64] {
        const F: [fn(&TemplateKey32) -> u64; 3] =
            [|k| k.secondary, |k| k.opt, |k| k.name_hash_upper];
        &F
    }

    /// `TemplateKey32` is retained as the byte/`Ord`/radix substrate (and is
    /// exercised directly by the radix-sort tests). The production cb-vs-tertiary
    /// dispatch uses the `CbKey32` / `TertKey32` newtypes instead, so this
    /// `from_full` is not on the production sort path; it sources `opt` from
    /// `cb_hash` (`from_full_cb`) only so the trait is total. The radix/`Ord` are
    /// independent of which optional field `opt` carries.
    #[inline]
    fn from_full(full: &TemplateKey40) -> Self {
        TemplateKey32::from_full_cb(full)
    }
}

impl TemplateLaneKey for TemplateKey40 {
    const LANES: usize = 5;

    #[inline]
    fn primary(&self) -> u64 {
        self.primary
    }

    fn remaining_fields() -> &'static [fn(&Self) -> u64] {
        const F: [fn(&TemplateKey40) -> u64; 4] =
            [|k| k.secondary, |k| k.cb_hash, |k| k.tertiary, |k| k.name_hash_upper];
        &F
    }

    #[inline]
    fn from_full(full: &TemplateKey40) -> Self {
        *full
    }
}

// ============================================================================
// Single-optional newtype monomorphizations (CbKey32 / TertKey32)
//
// Both wrap `TemplateKey32` transparently and have identical byte layout, `Ord`,
// and radix behavior. They differ only in which optional lane the `opt` word is
// sourced from at extraction: `CbKey32::from_full` uses `cb_hash`, while
// `TertKey32::from_full` uses the tertiary (mi) word. Two distinct
// types let the dispatch in `sort_template_coordinate` pick the right source via
// monomorphization, with zero runtime cost (the inner key is `#[repr(C)]` Pod and
// the wrapper is `#[repr(transparent)]`, so `bytemuck::Pod` is sound to derive).
// ============================================================================

/// 32-byte single-optional template key whose `opt` lane carries `cb_hash`.
///
/// Used when exactly the `cb_hash` lane is non-constant (single-cell, pre-group).
#[repr(transparent)]
#[derive(
    Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Default, bytemuck::Pod, bytemuck::Zeroable,
)]
pub struct CbKey32(pub TemplateKey32);

/// 32-byte single-optional template key whose `opt` lane carries the tertiary
/// (mi) word.
///
/// Used when exactly the tertiary lane is non-constant (post-group).
#[repr(transparent)]
#[derive(
    Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Default, bytemuck::Pod, bytemuck::Zeroable,
)]
pub struct TertKey32(pub TemplateKey32);

impl TemplateLaneKey for CbKey32 {
    const LANES: usize = 4;

    #[inline]
    fn primary(&self) -> u64 {
        self.0.primary
    }

    fn remaining_fields() -> &'static [fn(&Self) -> u64] {
        const F: [fn(&CbKey32) -> u64; 3] =
            [|k| k.0.secondary, |k| k.0.opt, |k| k.0.name_hash_upper];
        &F
    }

    #[inline]
    fn from_full(full: &TemplateKey40) -> Self {
        CbKey32(TemplateKey32::from_full_cb(full))
    }
}

impl TemplateLaneKey for TertKey32 {
    const LANES: usize = 4;

    #[inline]
    fn primary(&self) -> u64 {
        self.0.primary
    }

    fn remaining_fields() -> &'static [fn(&Self) -> u64] {
        const F: [fn(&TertKey32) -> u64; 3] =
            [|k| k.0.secondary, |k| k.0.opt, |k| k.0.name_hash_upper];
        &F
    }

    #[inline]
    fn from_full(full: &TemplateKey40) -> Self {
        TertKey32(TemplateKey32::from_full_tertiary(full))
    }
}

impl RawSortKey for CbKey32 {
    type MergeCtx = ();

    type MergeHint = ();

    const SERIALIZED_SIZE: Option<usize> = Some(32);

    /// # Panics
    ///
    /// Always panics. Narrow template keys are derived from a full extracted
    /// key via `from_full`, never extracted directly.
    fn extract(_bam: &[u8], _ctx: &SortContext) -> Self {
        unreachable!(
            "CbKey32::extract() should not be called directly. \
             Narrow keys are derived from a full TemplateKey40 via from_full()."
        )
    }

    #[inline]
    fn write_to<W: Write>(&self, writer: &mut W) -> std::io::Result<()> {
        writer.write_all(&self.0.to_bytes())
    }

    #[inline]
    fn read_from<R: Read>(reader: &mut R) -> std::io::Result<Self> {
        let mut buf = [0u8; 32];
        reader.read_exact(&mut buf)?;
        Ok(CbKey32(TemplateKey32::from_bytes(&buf)))
    }
}

impl RawSortKey for TertKey32 {
    type MergeCtx = ();

    type MergeHint = ();

    const SERIALIZED_SIZE: Option<usize> = Some(32);

    /// # Panics
    ///
    /// Always panics. Narrow template keys are derived from a full extracted
    /// key via `from_full`, never extracted directly.
    fn extract(_bam: &[u8], _ctx: &SortContext) -> Self {
        unreachable!(
            "TertKey32::extract() should not be called directly. \
             Narrow keys are derived from a full TemplateKey40 via from_full()."
        )
    }

    #[inline]
    fn write_to<W: Write>(&self, writer: &mut W) -> std::io::Result<()> {
        writer.write_all(&self.0.to_bytes())
    }

    #[inline]
    fn read_from<R: Read>(reader: &mut R) -> std::io::Result<Self> {
        let mut buf = [0u8; 32];
        reader.read_exact(&mut buf)?;
        Ok(TertKey32(TemplateKey32::from_bytes(&buf)))
    }
}

/// Inline header stored before each record in the data buffer.
///
/// The header records only the length of the BAM bytes that follow it. The
/// full sort key is cached in the parallel `TemplateRecordRef` index, which
/// is the only place the sort reads it from. Record bytes are accessed via
/// `offset + TEMPLATE_HEADER_SIZE`, so the header itself is never read back
/// during sorting or merge — only its 8-byte footprint matters.
///
/// Layout (8 bytes total):
/// - `record_len`: 4 bytes (u32)
/// - padding: 4 bytes (u32)
#[repr(C)]
#[derive(Copy, Clone, Debug)]
pub struct TemplateInlineHeader {
    /// Length of following raw BAM data.
    pub record_len: u32,
    /// Padding for 8-byte alignment.
    pub padding: u32,
}

/// Size of `TemplateInlineHeader` in bytes.
pub const TEMPLATE_HEADER_SIZE: usize = 8; // 4 (record_len) + 4 (padding)
const _: () = assert!(
    std::mem::size_of::<TemplateInlineHeader>() == TEMPLATE_HEADER_SIZE,
    "TEMPLATE_HEADER_SIZE must match size_of::<TemplateInlineHeader>()"
);

impl TemplateInlineHeader {
    /// Serialize header to a byte array.
    #[inline]
    #[must_use]
    #[allow(clippy::wrong_self_convention)]
    pub fn to_bytes(self) -> [u8; TEMPLATE_HEADER_SIZE] {
        let mut buf = [0u8; TEMPLATE_HEADER_SIZE];
        buf[0..4].copy_from_slice(&self.record_len.to_le_bytes());
        buf[4..8].copy_from_slice(&self.padding.to_le_bytes());
        buf
    }
}

/// Record reference for template-coordinate sorting with cached key.
///
/// Generic over `K: TemplateLaneKey`; caches the sort key `K` inline for
/// O(1) comparisons during sort. The cached-key width varies with the chosen
/// key type: 24 bytes for `TemplateKey24`, 32 for `TemplateKey32`, 40 for
/// `TemplateKey40`. All comparison data is in the ref itself, avoiding random
/// access to the multi-GB data buffer during sorting.
#[repr(C)]
#[derive(Copy, Clone, Debug)]
pub struct TemplateRecordRef<K: TemplateLaneKey> {
    /// Cached sort key for O(1) comparisons without data buffer access.
    pub key: K,
    /// Offset to inline header in data buffer.
    pub offset: u64,
    /// Length of raw BAM data (excluding inline header).
    pub len: u32,
    /// Padding for alignment.
    pub padding: u32,
}

impl<K: TemplateLaneKey> PartialEq for TemplateRecordRef<K> {
    fn eq(&self, other: &Self) -> bool {
        self.offset == other.offset
    }
}

impl<K: TemplateLaneKey> Eq for TemplateRecordRef<K> {}

impl<K: TemplateLaneKey> PartialOrd for TemplateRecordRef<K> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<K: TemplateLaneKey> Ord for TemplateRecordRef<K> {
    fn cmp(&self, other: &Self) -> Ordering {
        // Note: This Ord impl is NOT used for sorting - we use sort_by with data access
        self.offset.cmp(&other.offset)
    }
}

/// Template-coordinate record buffer with inline headers, generic over the lane-key type `K`.
///
/// Inline headers (8 bytes each) store only record lengths; sort keys are cached
/// in the parallel `TemplateRecordRef<K>` index for O(1) comparison. Ref size
/// varies with `K`: 40 bytes for `TemplateKey24`, 48 for `TemplateKey32`,
/// 56 for `TemplateKey40`.
///
/// Memory layout:
/// ```text
/// data: [Header0][Record0][Header1][Record1]...
/// refs: [Ref0][Ref1]...
/// ```
///
/// During sorting, we use a custom comparator that:
/// 1. Compares sort keys cached in refs (fast, O(1))
/// 2. On ties, uses the full `K: Ord` ordering
pub struct TemplateRecordBuffer<K: TemplateLaneKey> {
    /// Segmented byte storage: inline headers + record data.
    data: SegmentedBuf,
    /// Minimal index for sorting.
    refs: Vec<TemplateRecordRef<K>>,
}

//
impl<K: TemplateLaneKey> TemplateRecordBuffer<K> {
    /// Create a new buffer with estimated capacity.
    #[must_use]
    pub fn with_capacity(estimated_records: usize, estimated_bytes: usize) -> Self {
        let header_bytes = estimated_records * TEMPLATE_HEADER_SIZE;
        Self {
            data: SegmentedBuf::with_capacity(estimated_bytes + header_bytes, SORT_SEGMENT_SIZE),
            refs: Vec::with_capacity(estimated_records),
        }
    }

    /// Push a record with a pre-computed template key.
    ///
    /// # Errors
    ///
    /// Returns an error if the record (plus header) exceeds the segment size
    /// (256 MiB) or if the record length exceeds `u32::MAX`.
    #[inline]
    pub fn push(&mut self, record: &[u8], key: K) -> anyhow::Result<()> {
        let total_bytes = TEMPLATE_HEADER_SIZE + record.len();
        anyhow::ensure!(
            total_bytes <= SORT_SEGMENT_SIZE,
            "BAM record of {} bytes (+ {} byte header) exceeds segment size of {} bytes; \
             this is likely a malformed BAM file",
            record.len(),
            TEMPLATE_HEADER_SIZE,
            SORT_SEGMENT_SIZE,
        );
        let record_len = u32::try_from(record.len())
            .map_err(|_| anyhow::anyhow!("record length {} exceeds u32::MAX", record.len()))?;

        // Reserve contiguous space for header + record
        let offset = self.data.reserve_contiguous(total_bytes) as u64;

        // Write inline header (8 bytes: record_len + padding). The full sort
        // key is cached only in the `TemplateRecordRef` index below (the live
        // reader); it is intentionally not stored in the inline header.
        let header = TemplateInlineHeader { record_len, padding: 0 };
        self.data.extend_in_place(&header.to_bytes());

        // Write raw BAM data
        self.data.extend_in_place(record);

        // Add ref with cached key for O(1) sort comparisons
        self.refs.push(TemplateRecordRef { key, offset, len: record_len, padding: 0 });
        Ok(())
    }

    #[cfg(test)]
    /// Sort the index by cached key using stable LSD radix sort.
    ///
    /// Uses multi-field radix sort which is stable (preserves relative order
    /// of records with equal keys). This ensures deterministic output that
    /// matches samtools when records have identical sort keys.
    pub fn sort(&mut self) {
        radix_sort_template_refs(&mut self.refs);
    }

    /// Sort using parallel radix sort with stable k-way merge.
    ///
    /// Each chunk is sorted with stable radix sort, then merged with a
    /// heap that uses `chunk_idx` as tie-breaker to preserve input order.
    pub fn par_sort(&mut self) {
        parallel_radix_sort_template_refs(&mut self.refs);
    }

    #[cfg(test)]
    /// Get record bytes by reference.
    #[inline]
    #[must_use]
    #[allow(clippy::cast_possible_truncation)]
    pub fn get_record(&self, r: &TemplateRecordRef<K>) -> &[u8] {
        self.data.slice(r.offset as usize + TEMPLATE_HEADER_SIZE, r.len as usize)
    }

    #[cfg(test)]
    /// Iterate over sorted records.
    pub fn iter_sorted(&self) -> impl Iterator<Item = &[u8]> {
        self.refs.iter().map(|r| self.get_record(r))
    }

    #[cfg(test)]
    /// Get the record references.
    #[must_use]
    pub fn refs(&self) -> &[TemplateRecordRef<K>] {
        &self.refs
    }

    /// Memory usage in bytes (actual data stored, not capacity).
    #[must_use]
    pub fn memory_usage(&self) -> usize {
        self.data.len() + self.refs.len() * std::mem::size_of::<TemplateRecordRef<K>>()
    }

    /// Check if buffer is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.refs.is_empty()
    }

    /// Clear the buffer for reuse (tests: the owned oracle path).
    #[cfg(test)]
    pub fn clear(&mut self) {
        self.data.clear();
        self.refs.clear();
    }

    /// Take the backing buffer out as the shared store for the chunks drained
    /// from it, leaving an empty placeholder behind.
    ///
    /// Mirrors [`RecordBuffer::take_data_arc`] so both buffer types drain the
    /// same way. This buffer is never
    /// pool-managed — `data` is a bare `SegmentedBuf`, not a wrapper — so the
    /// shared handle is `unpooled` and simply drops with its last `Arc`.
    fn take_data_arc(&mut self) -> Arc<PooledSegmentedBuf> {
        Arc::new(PooledSegmentedBuf::unpooled(std::mem::take(&mut self.data)))
    }

    /// Drain the (already-sorted) buffer into a single in-memory chunk keyed by
    /// the **full** [`TemplateKey`] (re-extracted per record via `extract`),
    /// whose records share an `Arc<SegmentedBuf>` backing store — NO record
    /// bytes are copied (the arena is moved, not the bodies).
    ///
    /// The narrow lane key `K` drove the sort; the full key is re-widened here
    /// for the downstream merge (whose `MergeDriver<TemplateKey>` orders on the
    /// full key), while the record bodies stay resident in the moved arena.
    /// `extract` receives each record's body bytes (the inline header already
    /// skipped) and returns its full `TemplateKey`.
    ///
    /// Runs the per-record extraction in parallel, so call it inside the
    /// sorter's `rayon_pool.install`. Both `data` and `refs` are cleared after
    /// this call (the arena is moved into the returned chunk).
    #[must_use]
    #[allow(clippy::cast_possible_truncation)] // body_off/len fit usize on all supported targets (BAM < 4 GiB, arena < address space)
    pub(crate) fn drain_into_full_key_chunk(
        &mut self,
        extract: impl Fn(&[u8]) -> TemplateKey + Sync,
    ) -> InMemoryChunk<TemplateKey> {
        use rayon::prelude::*;
        let data = self.take_data_arc();
        let records: Vec<(TemplateKey, u64, u32)> = self
            .refs
            .par_iter()
            .map(|r| {
                let body_off = r.offset + TEMPLATE_HEADER_SIZE as u64;
                let body = data.slice(body_off as usize, r.len as usize);
                (extract(body), body_off, r.len)
            })
            .collect();
        self.refs.clear();
        InMemoryChunk::from_parts(data, records)
    }
}

// ============================================================================
// Radix Sort for RecordRef
// ============================================================================

// NOTE: QuerynameRecordBuffer was removed — it had zero callers and proved to
// regress when wired in (reconstruct_record allocates per record on write-out).

/// Threshold below which we use insertion sort instead of radix sort.
const RADIX_THRESHOLD: usize = 256;

/// Radix sort for `RecordRef` arrays using LSD (Least Significant Digit) approach.
///
/// Sorts by the `sort_key` field using 8-bit radix (256 buckets).
/// This is O(n×k) where k is the number of bytes to sort (typically 5-8).
///
/// Derives the maximum non-sentinel key and the byte-0 histogram in a single
/// fused counting pass, then dispatches to `radix_sort_sized` directly. See
/// [`radix_sort_record_refs_with_max`] for the (non-production) entry point
/// that accepts a caller-supplied bound instead.
///
/// That counting pass deliberately ignores `u64::MAX` keys (the unmapped
/// coordinate sentinel), which is what keeps `bytes_needed` at the ~5–6 bytes a mapped
/// coordinate key occupies instead of widening to the full 8 the moment a
/// single unmapped read appears — and coordinate-sorted BAMs essentially always
/// carry an unmapped tail. Ignoring it needs no contract from the caller:
/// `u64::MAX` is the largest `u64` *and* truncates to the all-`0xFF` maximum at
/// every radix width, so it sorts after every other key and stays stable among
/// its peers no matter how many passes run.
///
/// # Stability
/// Radix sort is inherently stable - records with equal keys maintain their
/// relative input order, matching samtools behavior.
pub fn radix_sort_record_refs(refs: &mut [RecordRef]) {
    let n = refs.len();
    if n < RADIX_THRESHOLD {
        insertion_sort_refs(refs);
        return;
    }

    // Derive the bound inside the byte-0 counting pass rather than in a separate
    // traversal. That pass already loads every `sort_key` to build its
    // histogram, so tracking the max costs a compare per record instead of a
    // second pass over the array -- and because it happens before any element is
    // scattered, the width is known in time to size the run.
    //
    // This is why `RecordBuffer` does not maintain a running bound across
    // pushes: doing so would buy the same saved traversal at the cost of a field
    // to keep in sync, and a bound that is wrong in release silently mis-sorts.
    // Here the bound is recomputed from the data every time and cannot drift.
    let mut counts = [0usize; 256];
    let mut max_key = 0u64;
    for r in refs.iter() {
        counts[(r.sort_key & 0xFF) as usize] += 1;
        if r.sort_key != u64::MAX {
            max_key = max_key.max(r.sort_key);
        }
    }

    radix_sort_sized(refs, bytes_needed_for(max_key), Some(&counts));
}

/// Number of radix byte-passes needed to order keys up to `max_key`.
///
/// Never zero: a bound of 0 does not mean the keys are all equal, since a zero
/// key can coexist with `u64::MAX` sentinels and those do not compare equal. One
/// pass separates them and is a stable no-op when the keys really are identical.
///
/// Widens by one byte when `max_key` exactly fills its byte count: a mapped
/// `max_key` that is all-`0xFF` at `bytes_needed` bytes (e.g. `0xFFFF` from
/// `tid = 0, pos = 32766, reverse`) truncates to the same value the `u64::MAX`
/// sentinel does at that width, so the two would tie across every pass and the
/// sentinel would be left in input order rather than sorting to the tail. Only
/// the max can collide — any smaller key would need all its low bytes set, which
/// would make it the max — so one extra byte forces a pass where the sentinel
/// (`0xFF`) and the key (`0x00`) differ. `bytes_needed` is at most 8 already (a
/// non-sentinel key is `< u64::MAX`), and the guard only fires below 8, so it
/// never overflows.
#[inline]
fn bytes_needed_for(max_key: u64) -> usize {
    let mut bytes_needed =
        if max_key == 0 { 1 } else { ((64 - max_key.leading_zeros()) as usize).div_ceil(8) };
    if bytes_needed < 8 && max_key == u64::MAX >> ((8 - bytes_needed) * 8) {
        bytes_needed += 1;
    }
    bytes_needed
}

/// Largest key in `refs` that is not the unmapped sentinel (`u64::MAX`), or 0
/// if there is no such key. See [`radix_sort_record_refs`] for why excluding
/// the sentinel preserves the sort order.
///
/// The sort itself derives this inside its byte-0 counting pass rather than in a
/// separate traversal; this standalone form remains for tests and benchmarks
/// that need the bound without running a sort.
#[inline]
fn max_non_sentinel_key(refs: &[RecordRef]) -> u64 {
    refs.iter().map(|r| r.sort_key).filter(|&k| k != u64::MAX).max().unwrap_or(0)
}

/// Radix sort for `RecordRef` arrays using a caller-supplied maximum key.
///
/// No production path uses this: [`radix_sort_record_refs`] derives the bound
/// from the data inside its first counting pass, which costs no extra traversal
/// and cannot disagree with the keys it is sorting. This entry point exists for
/// benchmarks and tests that need to pin a specific radix width -- passing
/// `u64::MAX`, for instance, forces the full 8 passes to measure what narrowing
/// saves. Prefer [`radix_sort_record_refs`] everywhere else: its bound carries
/// no precondition, whereas this one silently mis-sorts if `max_key` is wrong in
/// a release build.
///
/// `max_key` sizes the number of radix byte-passes (`bytes_needed`). Each key
/// must be **either `<= max_key` or exactly `u64::MAX`** (the unmapped
/// coordinate sentinel). Keys `<= max_key` fit within `bytes_needed` bytes and
/// are ordered correctly; `u64::MAX` keys truncate to all-`0xFF` under any
/// width, so they sort *after* every other key and remain stable among
/// themselves. This lets a coordinate sort size the passes from the maximum
/// *mapped* key (~5–6 bytes) instead of the full 8 even when unmapped reads are
/// present. A key strictly between `max_key` and `u64::MAX` would under-size the
/// byte count and mis-order records — debug builds assert against this.
pub fn radix_sort_record_refs_with_max(refs: &mut [RecordRef], max_key: u64) {
    let n = refs.len();
    if n < RADIX_THRESHOLD {
        // Use insertion sort for small arrays
        insertion_sort_refs(refs);
        return;
    }

    debug_assert!(
        refs.iter().all(|r| r.sort_key <= max_key || r.sort_key == u64::MAX),
        "radix_sort_record_refs_with_max: a key exceeds max_key ({max_key}) without being the \
         unmapped sentinel (u64::MAX); bytes_needed would be too small and records would mis-sort",
    );

    radix_sort_sized(refs, bytes_needed_for(max_key), None);
}

/// Run `bytes_needed` LSD radix passes over `refs`.
///
/// `first_counts`, when supplied, is the byte-0 histogram the caller already
/// built (see [`radix_sort_record_refs`], which builds it while deriving the
/// bound). Reusing it keeps the fused bound derivation free of an extra
/// traversal; passing `None` just counts byte 0 here as every later pass does.
fn radix_sort_sized(
    refs: &mut [RecordRef],
    bytes_needed: usize,
    first_counts: Option<&[usize; 256]>,
) {
    let n = refs.len();
    debug_assert!(n >= RADIX_THRESHOLD, "callers handle short slices with insertion sort");
    debug_assert!(bytes_needed >= 1, "a zero-width sort would leave zero keys behind sentinels");

    // Scratch buffer for the ping-pong passes. It is filled rather than left
    // uninitialized: a `Vec` whose length covers unwritten `RecordRef`s, or a
    // slice over them, is undefined behaviour even though every pass writes each
    // slot before reading it. The fill is one sequential write of `n` refs.
    let mut aux: Vec<RecordRef> = vec![RecordRef::new(0, 0, 0); n];

    // `src` and `dst` are disjoint borrows of `refs` and `aux` (both length `n`),
    // swapped after each pass.
    let mut src: &mut [RecordRef] = refs;
    let mut dst: &mut [RecordRef] = &mut aux;
    let mut precomputed = first_counts.copied();

    // LSD radix sort - byte by byte from least significant
    for byte_idx in 0..bytes_needed {
        // Count occurrences of each byte value, unless the caller already did.
        let mut counts = precomputed.take().unwrap_or_else(|| {
            let mut counts = [0usize; 256];
            for r in src.iter() {
                let byte = ((r.sort_key >> (byte_idx * 8)) & 0xFF) as usize;
                counts[byte] += 1;
            }
            counts
        });

        // Convert to cumulative offsets
        let mut total = 0;
        for count in &mut counts {
            let c = *count;
            *count = total;
            total += c;
        }

        // Scatter elements to destination (stable - preserves order within buckets)
        for r in src.iter() {
            let byte = ((r.sort_key >> (byte_idx * 8)) & 0xFF) as usize;
            let dest_idx = counts[byte];
            counts[byte] += 1;
            dst[dest_idx] = *r;
        }

        // Swap src and dst
        std::mem::swap(&mut src, &mut dst);
    }

    // An odd number of passes leaves the sorted order in `aux`.
    if bytes_needed % 2 == 1 {
        refs.copy_from_slice(&aux);
    }
}

/// Parallel radix sort for `RecordRef` arrays.
///
/// Divides the array into chunks, sorts each chunk with radix sort,
/// then performs k-way merge. This provides near-linear speedup.
pub fn parallel_radix_sort_record_refs(refs: &mut [RecordRef]) {
    let max_key = max_non_sentinel_key(refs);
    parallel_radix_sort_record_refs_with_max(refs, max_key);
}

/// Parallel radix sort using a precomputed maximum key (see
/// [`radix_sort_record_refs_with_max`] for the `max_key` contract). The same
/// upper bound is handed to every chunk's sort, so no chunk re-scans for its
/// own maximum.
pub fn parallel_radix_sort_record_refs_with_max(refs: &mut [RecordRef], max_key: u64) {
    use rayon::prelude::*;

    let n = refs.len();
    if n < RADIX_THRESHOLD * 2 {
        // Small array - just use single-threaded radix sort
        radix_sort_record_refs_with_max(refs, max_key);
        return;
    }

    // Get number of threads from rayon
    let n_threads = rayon::current_num_threads();

    // For very large arrays, parallel chunked sort + merge is faster
    if n_threads > 1 && n > 10_000 {
        let chunk_size = n.div_ceil(n_threads);

        // Sort each chunk in parallel using radix sort. Every chunk's max key is
        // bounded by the whole-slice `max_key`, so the shared bound is safe.
        refs.par_chunks_mut(chunk_size).for_each(|chunk| {
            radix_sort_record_refs_with_max(chunk, max_key);
        });

        // K-way merge the sorted chunks
        // For simplicity, we use a heap-based merge into auxiliary storage
        let chunk_boundaries: Vec<_> = refs
            .chunks(chunk_size)
            .scan(0, |pos, chunk| {
                let start = *pos;
                *pos += chunk.len();
                Some(start..*pos)
            })
            .collect();

        merge_sorted_chunks(refs, &chunk_boundaries);
    } else {
        // Single-threaded radix sort
        radix_sort_record_refs_with_max(refs, max_key);
    }
}

/// Merge k sorted chunks in place using auxiliary storage.
fn merge_sorted_chunks(refs: &mut [RecordRef], chunk_ranges: &[std::ops::Range<usize>]) {
    use crate::radix::{heap_make, heap_sift_down};

    // Heap entry: (sort_key, chunk_idx, position_in_chunk)
    #[derive(Clone, Copy)]
    struct HeapEntry {
        key: u64,
        chunk_idx: usize,
        pos: usize,
    }

    if chunk_ranges.len() <= 1 {
        return;
    }

    let n = refs.len();
    let mut result: Vec<RecordRef> = Vec::with_capacity(n);

    // Initialize heap with first element from each chunk
    let mut heap: Vec<HeapEntry> = Vec::with_capacity(chunk_ranges.len());
    for (chunk_idx, range) in chunk_ranges.iter().enumerate() {
        if !range.is_empty() {
            heap.push(HeapEntry { key: refs[range.start].sort_key, chunk_idx, pos: range.start });
        }
    }

    if heap.is_empty() {
        return;
    }

    // Min-heap: smaller keys should be at the top
    // Use `chunk_idx` as tie-breaker for stability
    let lt = |a: &HeapEntry, b: &HeapEntry| -> bool { (a.key, a.chunk_idx) > (b.key, b.chunk_idx) };

    heap_make(&mut heap, &lt);
    let mut heap_size = heap.len();

    // Merge
    while heap_size > 0 {
        let entry = &heap[0];
        result.push(refs[entry.pos]);

        let chunk_idx = entry.chunk_idx;
        let next_pos = entry.pos + 1;
        let range = &chunk_ranges[chunk_idx];

        if next_pos < range.end {
            // More elements in this chunk
            heap[0] = HeapEntry { key: refs[next_pos].sort_key, chunk_idx, pos: next_pos };
            heap_sift_down(&mut heap, 0, heap_size, &lt);
        } else {
            // Chunk exhausted
            heap_size -= 1;
            if heap_size > 0 {
                heap.swap(0, heap_size);
                heap_sift_down(&mut heap, 0, heap_size, &lt);
            }
        }
    }

    // Copy result back
    refs.copy_from_slice(&result);
}

/// Binary insertion sort for small arrays of `RecordRef`.
fn insertion_sort_refs(refs: &mut [RecordRef]) {
    for i in 1..refs.len() {
        let key = refs[i].sort_key;
        let insert_pos = refs[..i].partition_point(|r| r.sort_key <= key);
        if insert_pos < i {
            refs[insert_pos..=i].rotate_right(1);
        }
    }
}

// ============================================================================
// Radix Sort for TemplateRecordRef (multi-field 4×u64 key)
// ============================================================================

/// The spread of one 32-bit half of a key lane over a slice of refs, used to renumber
/// its values from zero without reordering them.
///
/// Values below the largest are offset from the smallest, and the largest takes the next
/// number up. An unmapped mate's sentinel tid or position is above every real one, so it
/// costs no radix passes over the bits between it and the largest real value.
#[derive(Clone, Copy, Debug)]
struct HalfRange {
    min: u32,
    /// The largest value below `max`, or `max` while only one value has been seen.
    below_max: u32,
    max: u32,
}

impl HalfRange {
    fn new(value: u32) -> Self {
        Self { min: value, below_max: value, max: value }
    }

    #[inline]
    fn observe(&mut self, value: u32) {
        self.min = self.min.min(value);
        if value > self.max {
            self.below_max = self.max;
            self.max = value;
        } else if value < self.max && (value > self.below_max || self.below_max == self.max) {
            self.below_max = value;
        }
    }

    /// The number `max` is mapped to; every other value maps below it.
    #[inline]
    fn top(self) -> u32 {
        if self.min == self.max { 0 } else { self.below_max - self.min + 1 }
    }

    /// Bits needed to hold every renumbered value.
    fn bits(self) -> u32 {
        u32::BITS - self.top().leading_zeros()
    }

    /// Renumber an observed value.
    #[inline]
    fn compact(self, value: u32) -> u32 {
        if value == self.max { self.top() } else { value - self.min }
    }
}

/// The high (`shift` 32) or low (`shift` 0) 32-bit half of `lane`.
#[inline]
#[allow(clippy::cast_possible_truncation)]
fn lane_half(lane: u64, shift: u32) -> u32 {
    (lane >> shift) as u32
}

/// MSD (Most Significant Digit) hybrid radix sort for `TemplateRecordRef` arrays.
///
/// Strategy:
/// 1. LSD radix sort by the `primary` lane, each 32-bit half renumbered from zero
///    ([`HalfRange`]) so only the bits its values span cost passes
/// 2. Find runs of equal `primary` values (single O(n) scan)
/// 3. Sub-sort each run by the 32-bit halves of the remaining lanes, one half at a time:
///    - Size 1: already sorted
///    - Size 2–64: insertion sort by the full key
///    - Size >64: LSD radix sort by the next half, then its runs of equal values
///
/// Going half by half matters when `primary` leaves long runs. Under [`TidLayout::Wide`] it
/// holds only the tids, so a run spans a whole contig pair; `pos1`, the high half of
/// `secondary`, splits it into runs short enough that `pos2` seldom needs a radix pass.
pub fn radix_sort_template_refs<K: TemplateLaneKey>(refs: &mut [TemplateRecordRef<K>]) {
    let n = refs.len();
    if n < RADIX_THRESHOLD {
        insertion_sort_template_refs(refs);
        return;
    }

    // Scratch buffer, reused across phases. It is filled rather than left
    // uninitialized: a `Vec` whose length covers unwritten refs, or a slice over
    // them, is undefined behaviour even though every radix pass writes each slot
    // before reading it. The fill is one sequential write of `n` refs.
    let placeholder = TemplateRecordRef { key: K::default(), offset: 0, len: 0, padding: 0 };
    let mut aux: Vec<TemplateRecordRef<K>> = vec![placeholder; n];

    // Phase 1: Radix sort by the primary lane.
    let (high, low) = primary_ranges(refs);
    let low_bits = low.bits();
    radix_sort_template_refs_by(refs, &mut aux, high.bits() + low_bits, |k| {
        let primary = k.primary();
        (u64::from(high.compact(lane_half(primary, 32))) << low_bits)
            | u64::from(low.compact(lane_half(primary, 0)))
    });

    // Phase 2: Find equal-primary runs and sub-sort by the remaining lanes. The lane
    // accessor is a `fn(&K) -> u64` pointer, not a capturing closure, which would grow a
    // fresh type per recursion level and blow the monomorphization recursion limit.
    sub_sort_runs(refs, &mut aux, K::primary, 0, 0);
}

/// The ranges of the high and low halves of the `primary` lane over a non-empty `refs`.
fn primary_ranges<K: TemplateLaneKey>(refs: &[TemplateRecordRef<K>]) -> (HalfRange, HalfRange) {
    let first = refs[0].key.primary();
    let mut high = HalfRange::new(lane_half(first, 32));
    let mut low = HalfRange::new(lane_half(first, 0));
    for r in refs {
        let primary = r.key.primary();
        high.observe(lane_half(primary, 32));
        low.observe(lane_half(primary, 0));
    }
    (high, low)
}

/// Threshold for sub-sort runs: below this, use insertion sort.
const SUB_SORT_INSERTION_THRESHOLD: usize = 64;

/// Find runs of equal `run_lane >> run_shift` and sub-sort each by the halves of the
/// remaining lanes from `next_half` on (half `2i` is the high half of remaining lane `i`,
/// half `2i + 1` its low half).
///
/// `run_lane >> run_shift` must be what `refs` was last sorted by (the primary lane when
/// `next_half` is 0, else the half before `next_half`), and `refs` must be equal on every
/// half ahead of it. Otherwise the runs found are not runs of equal prefixes.
fn sub_sort_runs<K: TemplateLaneKey>(
    refs: &mut [TemplateRecordRef<K>],
    aux: &mut [TemplateRecordRef<K>],
    run_lane: fn(&K) -> u64,
    run_shift: u32,
    next_half: usize,
) {
    let Some(&lane) = K::remaining_fields().get(next_half / 2) else {
        return;
    };
    let shift = if next_half.is_multiple_of(2) { 32 } else { 0 };

    let n = refs.len();
    let mut start = 0;
    while start < n {
        let val = run_lane(&refs[start].key) >> run_shift;
        let mut end = start + 1;
        while end < n && run_lane(&refs[end].key) >> run_shift == val {
            end += 1;
        }

        let run = &mut refs[start..end];
        if run.len() > SUB_SORT_INSERTION_THRESHOLD {
            let run_aux = &mut aux[start..end];
            let mut range = HalfRange::new(lane_half(lane(&run[0].key), shift));
            for r in run.iter() {
                range.observe(lane_half(lane(&r.key), shift));
            }
            radix_sort_template_refs_by(run, run_aux, range.bits(), |k| {
                u64::from(range.compact(lane_half(lane(k), shift)))
            });
            sub_sort_runs(run, run_aux, lane, shift, next_half + 1);
        } else if run.len() > 1 {
            insertion_sort_template_refs(run);
        }
        start = end;
    }
}

/// Stable LSD radix sort of `refs` by the low `bits` bits of `sort_value`, one byte per
/// pass, ping-ponging between `refs` and `aux` (same length). No bits means every value is
/// equal, so nothing moves.
fn radix_sort_template_refs_by<K: TemplateLaneKey>(
    refs: &mut [TemplateRecordRef<K>],
    aux: &mut [TemplateRecordRef<K>],
    bits: u32,
    sort_value: impl Fn(&K) -> u64,
) {
    debug_assert_eq!(aux.len(), refs.len(), "the scratch slice must match the refs being sorted");

    let passes = bits.div_ceil(8);

    // `src` and `dst` are disjoint borrows of `refs` and `aux`, swapped after
    // each pass.
    let mut src: &mut [TemplateRecordRef<K>] = refs;
    let mut dst: &mut [TemplateRecordRef<K>] = aux;

    for pass in 0..passes {
        // Count occurrences of each byte value
        let mut counts = [0usize; 256];
        for r in src.iter() {
            let byte = ((sort_value(&r.key) >> (pass * 8)) & 0xFF) as usize;
            counts[byte] += 1;
        }

        // Convert to cumulative offsets
        let mut total = 0;
        for count in &mut counts {
            let c = *count;
            *count = total;
            total += c;
        }

        // Scatter elements to destination
        for item in src.iter() {
            let byte = ((sort_value(&item.key) >> (pass * 8)) & 0xFF) as usize;
            let dest_idx = counts[byte];
            counts[byte] += 1;
            dst[dest_idx] = *item;
        }

        // Swap src and dst
        std::mem::swap(&mut src, &mut dst);
    }

    // An odd number of passes leaves the sorted order in `aux`.
    if passes % 2 == 1 {
        refs.copy_from_slice(aux);
    }
}

/// Parallel radix sort for `TemplateRecordRef` arrays.
///
/// Uses stable radix sort per chunk with stable k-way merge (`chunk_idx` tie-breaker).
pub fn parallel_radix_sort_template_refs<K: TemplateLaneKey>(refs: &mut [TemplateRecordRef<K>]) {
    use rayon::prelude::*;

    let n = refs.len();
    if n < RADIX_THRESHOLD * 2 {
        radix_sort_template_refs(refs);
        return;
    }

    let n_threads = rayon::current_num_threads();

    if n_threads > 1 && n > 10_000 {
        let chunk_size = n.div_ceil(n_threads);

        // Sort each chunk in parallel
        refs.par_chunks_mut(chunk_size).for_each(|chunk| {
            radix_sort_template_refs(chunk);
        });

        // K-way merge the sorted chunks
        merge_sorted_template_chunks(refs, &chunk_ranges(n, chunk_size));
    } else {
        radix_sort_template_refs(refs);
    }
}

/// Sort `refs` stably by key — the parallel radix (sorted per-thread chunks,
/// then a heap k-way merge) when [`radix_sorts_in_parallel`] and the current
/// rayon pool has more than one thread, else the serial radix — and return the
/// chunk's `(key, offset, len)` tuples. The merge writes the tuples directly:
/// no intermediate sorted-refs buffer, no copy back.
///
/// `refs` is consumed. On the serial path its allocation becomes the tuples (a
/// `TemplateRecordRef<K>` and a `(K, u64, u32)` have the same size and
/// alignment, so the conversion runs in place); on the parallel path the merge
/// needs the refs as its source, so they are freed once the tuples are
/// written. Either way a sealed run holds one run-sized ref buffer, not two.
///
/// [`radix_sorts_in_parallel`]: crate::radix_sorts_in_parallel
#[must_use]
pub fn sort_template_refs_into_records<K: TemplateLaneKey>(
    mut refs: Vec<TemplateRecordRef<K>>,
    sort_threads: usize,
) -> Vec<(K, u64, u32)> {
    use rayon::prelude::*;
    const {
        assert!(size_of::<TemplateRecordRef<K>>() == size_of::<(K, u64, u32)>());
        assert!(align_of::<TemplateRecordRef<K>>() == align_of::<(K, u64, u32)>());
    }

    let n = refs.len();
    let n_threads = rayon::current_num_threads();
    if crate::ref_sort::radix_sorts_in_parallel(n, sort_threads)
        && n >= RADIX_THRESHOLD * 2
        && n_threads > 1
        && n > 10_000
    {
        let chunk_size = n.div_ceil(n_threads);
        refs.par_chunks_mut(chunk_size).for_each(radix_sort_template_refs);
        let ranges = chunk_ranges(n, chunk_size);
        let mut records = Vec::with_capacity(n);
        merge_sorted_template_runs(&refs, &ranges, |r| records.push((r.key, r.offset, r.len)));
        records
    } else {
        radix_sort_template_refs(&mut refs);
        refs.into_iter().map(|r| (r.key, r.offset, r.len)).collect()
    }
}

/// Split `refs` into `pieces` contiguous input-order ranges and sort each
/// stably by key (the serial radix per range, the ranges in parallel on the
/// current rayon pool), returning each range's exactly-sized `(key, offset,
/// len)` tuples in input order of the ranges. `refs` is freed before
/// returning, so the pieces hold the run's only ref bytes. An empty `refs`
/// yields no pieces.
#[must_use]
pub(crate) fn sort_template_refs_into_pieces<K: TemplateLaneKey>(
    mut refs: Vec<TemplateRecordRef<K>>,
    pieces: usize,
) -> Vec<Vec<(K, u64, u32)>> {
    use rayon::prelude::*;
    let size = crate::ref_sort::piece_len(refs.len(), pieces);
    refs.par_chunks_mut(size)
        .map(|range| {
            radix_sort_template_refs(range);
            range.iter().map(|r| (r.key, r.offset, r.len)).collect()
        })
        .collect()
}

/// The pre-fusion seal (sort the refs, then collect the tuples), kept as the
/// fused seal's test oracle.
#[cfg(test)]
pub(crate) fn sort_template_refs_then_collect_for_test<K: TemplateLaneKey>(
    mut refs: Vec<TemplateRecordRef<K>>,
    sort_threads: usize,
) -> Vec<(K, u64, u32)> {
    if crate::ref_sort::radix_sorts_in_parallel(refs.len(), sort_threads) {
        parallel_radix_sort_template_refs(&mut refs);
    } else {
        radix_sort_template_refs(&mut refs);
    }
    refs.into_iter().map(|r| (r.key, r.offset, r.len)).collect()
}

/// `0..n` cut into consecutive ranges of `chunk_size` (the last may be short).
fn chunk_ranges(n: usize, chunk_size: usize) -> Vec<std::ops::Range<usize>> {
    (0..n).step_by(chunk_size.max(1)).map(|start| start..(start + chunk_size).min(n)).collect()
}

/// Merge k sorted chunks of `TemplateRecordRef` in place.
///
/// Uses `chunk_idx` as tie-breaker for stable merge (preserves input order for equal keys).
fn merge_sorted_template_chunks<K: TemplateLaneKey>(
    refs: &mut [TemplateRecordRef<K>],
    chunk_ranges: &[std::ops::Range<usize>],
) {
    if chunk_ranges.len() <= 1 {
        return;
    }
    let mut result: Vec<TemplateRecordRef<K>> = Vec::with_capacity(refs.len());
    merge_sorted_template_runs(refs, chunk_ranges, |r| result.push(*r));
    refs.copy_from_slice(&result);
}

/// Heap k-way merge of the sorted `chunk_ranges` of `refs`, calling `emit` for
/// each ref in merged order. Ties break by chunk index, so equal keys keep
/// input order.
fn merge_sorted_template_runs<K: TemplateLaneKey>(
    refs: &[TemplateRecordRef<K>],
    chunk_ranges: &[std::ops::Range<usize>],
    mut emit: impl FnMut(&TemplateRecordRef<K>),
) {
    use crate::radix::{heap_make, heap_sift_down};

    #[derive(Clone, Copy)]
    struct HeapEntry<K> {
        key: K,
        chunk_idx: usize,
        pos: usize,
    }

    let mut heap: Vec<HeapEntry<K>> = Vec::with_capacity(chunk_ranges.len());
    for (chunk_idx, range) in chunk_ranges.iter().enumerate() {
        if !range.is_empty() {
            heap.push(HeapEntry { key: refs[range.start].key, chunk_idx, pos: range.start });
        }
    }

    // Min-heap with chunk_idx tie-breaker for stability
    let lt = |a: &HeapEntry<K>, b: &HeapEntry<K>| -> bool {
        match a.key.cmp(&b.key) {
            std::cmp::Ordering::Greater => true,
            std::cmp::Ordering::Less => false,
            std::cmp::Ordering::Equal => a.chunk_idx > b.chunk_idx,
        }
    };

    heap_make(&mut heap, &lt);
    let mut heap_size = heap.len();

    while heap_size > 0 {
        let entry = &heap[0];
        emit(&refs[entry.pos]);

        let chunk_idx = entry.chunk_idx;
        let next_pos = entry.pos + 1;
        let range = &chunk_ranges[chunk_idx];

        if next_pos < range.end {
            heap[0] = HeapEntry { key: refs[next_pos].key, chunk_idx, pos: next_pos };
            heap_sift_down(&mut heap, 0, heap_size, &lt);
        } else {
            heap_size -= 1;
            if heap_size > 0 {
                heap.swap(0, heap_size);
                heap_sift_down(&mut heap, 0, heap_size, &lt);
            }
        }
    }
}

/// Binary insertion sort for small arrays of `TemplateRecordRef`.
fn insertion_sort_template_refs<K: TemplateLaneKey>(refs: &mut [TemplateRecordRef<K>]) {
    for i in 1..refs.len() {
        let key = &refs[i].key;
        let insert_pos = refs[..i].partition_point(|r| r.key <= *key);
        if insert_pos < i {
            refs[insert_pos..=i].rotate_right(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic xorshift stream for the radix scratch-buffer tests.
    fn xorshift_keys(n: usize, seed: u64) -> Vec<u64> {
        let mut x = seed | 1;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                x
            })
            .collect()
    }

    /// The coordinate radix sorts are stable sorts by `sort_key` on both sides of
    /// `RADIX_THRESHOLD`, for odd and even pass counts (an odd count copies the
    /// scratch buffer back) and with unmapped `u64::MAX` sentinels mixed in. Small
    /// enough to run under Miri; with `-Zmiri-recursive-validation` it rejects a
    /// scratch buffer exposed as a slice before it is initialized.
    #[rstest::rstest]
    #[case::empty(0, 0xFFFF, None)]
    #[case::one(1, 0xFFFF, None)]
    #[case::below_radix_threshold(RADIX_THRESHOLD - 1, 0xFFFF, None)]
    #[case::at_radix_threshold_one_pass(RADIX_THRESHOLD, 0x7F, Some(1))]
    #[case::at_radix_threshold_two_passes(RADIX_THRESHOLD, 0x7FFF, Some(2))]
    #[case::above_radix_threshold_three_passes(RADIX_THRESHOLD + 1, 0x7F_FFFF, Some(3))]
    #[case::wide_keys_eight_passes(600, u64::MAX >> 1, Some(8))]
    fn radix_scratch_record_refs_sort_stably(
        #[case] n: usize,
        #[case] key_mask: u64,
        #[case] radix_passes: Option<usize>,
    ) {
        let refs: Vec<RecordRef> = xorshift_keys(n, 0x5EED)
            .into_iter()
            .enumerate()
            .map(|(i, x)| {
                let key = if i % 7 == 3 { u64::MAX } else { x & key_mask };
                RecordRef::new(key, i as u64, 0)
            })
            .collect();
        let passes = (n >= RADIX_THRESHOLD).then(|| bytes_needed_for(max_non_sentinel_key(&refs)));
        assert_eq!(passes, radix_passes, "the case does not run the radix passes its label names");
        let mut expected = refs.clone();
        expected.sort_by_key(|r| r.sort_key);
        let expected: Vec<(u64, u64)> = expected.iter().map(|r| (r.sort_key, r.offset)).collect();

        let mut derived = refs.clone();
        radix_sort_record_refs(&mut derived);
        let derived: Vec<(u64, u64)> = derived.iter().map(|r| (r.sort_key, r.offset)).collect();
        assert_eq!(derived, expected, "radix_sort_record_refs is not a stable sort");

        let mut with_max = refs.clone();
        radix_sort_record_refs_with_max(&mut with_max, max_non_sentinel_key(&refs));
        let with_max: Vec<(u64, u64)> = with_max.iter().map(|r| (r.sort_key, r.offset)).collect();
        assert_eq!(with_max, expected, "radix_sort_record_refs_with_max is not a stable sort");
    }

    /// The template radix sort is a stable sort by key on both sides of
    /// `RADIX_THRESHOLD`, including equal-primary (and then equal-secondary)
    /// runs longer than `SUB_SORT_INSERTION_THRESHOLD`, which radix-sort the
    /// later lanes through sub-slices of the shared scratch buffer, and a single
    /// primary value, which skips the primary pass. Small enough to run under
    /// Miri (see `radix_scratch_record_refs_sort_stably`).
    #[rstest::rstest]
    #[case::empty(0, 1_000)]
    #[case::one(1, 1_000)]
    #[case::below_radix_threshold(RADIX_THRESHOLD - 1, 1_000)]
    #[case::at_radix_threshold(RADIX_THRESHOLD, 1_000)]
    #[case::above_radix_threshold(RADIX_THRESHOLD + 1, 1_000)]
    #[case::long_equal_primary_runs(600, 3)]
    #[case::single_primary(300, 1)]
    fn radix_scratch_template_refs_sort_stably(#[case] n: usize, #[case] primaries: u64) {
        let refs: Vec<TemplateRecordRef<TemplateKey24>> = xorshift_keys(n, 0x00C0_FFEE)
            .into_iter()
            .enumerate()
            .map(|(i, x)| TemplateRecordRef {
                key: TemplateKey24 {
                    primary: x % primaries,
                    secondary: (x >> 16) % 2,
                    name_hash_upper: x >> 24,
                },
                offset: i as u64,
                len: 0,
                padding: 0,
            })
            .collect();
        let mut expected = refs.clone();
        expected.sort_by_key(|r| r.key);
        let expected: Vec<(TemplateKey24, u64)> =
            expected.iter().map(|r| (r.key, r.offset)).collect();

        let mut got = refs;
        radix_sort_template_refs(&mut got);
        let got: Vec<(TemplateKey24, u64)> = got.iter().map(|r| (r.key, r.offset)).collect();
        assert_eq!(got, expected, "radix_sort_template_refs is not a stable sort");
    }

    /// [`HalfRange`] renumbers values in order, onto the bits its label names.
    #[rstest::rstest]
    #[case::one_value(&[7, 7, 7], 0)]
    #[case::two_values_far_apart(&[0, u32::MAX, 0], 1)]
    #[case::offset_from_the_smallest(&[0x8000_0000, 0x8000_00FE, 0x8000_00FF], 8)]
    #[case::sentinel_first(&[u32::MAX, 3, 1, 2], 2)]
    #[case::sentinel_last(&[3, 1, 2, u32::MAX], 2)]
    #[case::sentinel_between(&[1, 3, u32::MAX, 2], 2)]
    #[case::descending(&[9, 5, 4, 0], 3)]
    #[case::two_high_values(&[0, u32::MAX - 1, u32::MAX], 32)]
    fn half_range_renumbers_in_order(#[case] values: &[u32], #[case] bits: u32) {
        let mut range = HalfRange::new(values[0]);
        for &v in values {
            range.observe(v);
        }
        assert_eq!(range.bits(), bits);
        for &a in values {
            assert!(u64::from(range.compact(a)) < 1 << bits, "{a} does not fit in {bits} bits");
            for &b in values {
                assert_eq!(range.compact(a).cmp(&range.compact(b)), a.cmp(&b), "{a} vs {b}");
            }
        }
    }

    proptest::proptest! {
        /// Whatever the values, [`HalfRange`] keeps their order and needs no more bits than
        /// their spread.
        #[test]
        fn half_range_keeps_any_order(
            values in proptest::collection::vec(
                proptest::prop_oneof![0u32..8, 0x7FFF_FFF0u32..0x8000_0010, proptest::num::u32::ANY],
                1..40,
            ),
        ) {
            let mut range = HalfRange::new(values[0]);
            for &v in &values {
                range.observe(v);
            }
            let spread = values.iter().max().unwrap() - values.iter().min().unwrap();
            proptest::prop_assert!(range.bits() <= u32::BITS - spread.leading_zeros());
            for pair in values.windows(2) {
                proptest::prop_assert_eq!(
                    range.compact(pair[0]).cmp(&range.compact(pair[1])),
                    pair[0].cmp(&pair[1])
                );
            }
        }
    }

    /// The wide primary lane costs radix passes only for the tids present: in each 32-bit half the
    /// sentinels of unmapped mates and fully-unmapped reads add one value above the real tids. The
    /// high half has one bit more than `tid1` needs, the top bit of the 33-bit second slot.
    #[rstest::rstest]
    #[case::low_tids(24, (6, 5))]
    #[case::high_tids(70_000, (18, 17))]
    fn wide_primary_needs_only_the_bits_of_its_tids(
        #[case] n_refs: i32,
        #[case] expected_bits: (u32, u32),
    ) {
        let key = |tid1, tid2| {
            TemplateKey::new(
                TidLayout::Wide,
                tid1,
                100,
                false,
                tid2,
                200,
                false,
                0,
                0,
                (0, true),
                1,
                false,
            )
        };
        let keys = [
            key(0, 0),
            key(0, n_refs - 1),
            key(n_refs - 1, n_refs - 1),
            key(n_refs - 1, i32::MAX),
            TemplateKey::unmapped(TidLayout::Wide, 1, 0, 0, (0, true), false),
        ];
        let refs: Vec<TemplateRecordRef<TemplateKey>> = keys
            .into_iter()
            .map(|key| TemplateRecordRef { key, offset: 0, len: 0, padding: 0 })
            .collect();
        let (high, low) = primary_ranges(&refs);
        assert_eq!((high.bits(), low.bits()), expected_bits);
    }

    /// Every 32-bit half of every lane is radix-sorted stably when it is the only one that
    /// varies over a run too long for the insertion sort. Each value repeats, so ties must
    /// keep input order.
    #[rstest::rstest]
    fn template_radix_sorts_each_half_of_each_lane(
        #[values(0, 1, 2, 3, 4)] lane: usize,
        #[values(0, 32)] shift: u32,
    ) {
        let refs: Vec<TemplateRecordRef<TemplateKey>> = xorshift_keys(600, 0x1A9E)
            .into_iter()
            .enumerate()
            .map(|(i, x)| {
                let mut lanes = [0u64; 5];
                lanes[lane] = (x % 200) << shift;
                let [primary, secondary, cb_hash, tertiary, name_hash_upper] = lanes;
                let key = TemplateKey { primary, secondary, cb_hash, tertiary, name_hash_upper };
                TemplateRecordRef { key, offset: i as u64, len: 0, padding: 0 }
            })
            .collect();
        assert_radix_sorts_stably(refs);
    }

    /// Assert that [`radix_sort_template_refs`] orders `refs` as a stable sort by key does.
    fn assert_radix_sorts_stably<K: TemplateLaneKey + std::fmt::Debug>(
        refs: Vec<TemplateRecordRef<K>>,
    ) {
        let order = |refs: &[TemplateRecordRef<K>]| -> Vec<(K, u64)> {
            refs.iter().map(|r| (r.key, r.offset)).collect()
        };
        let mut expected = refs.clone();
        expected.sort_by_key(|r| r.key);
        let mut got = refs;
        radix_sort_template_refs(&mut got);
        assert_eq!(order(&got), order(&expected));
    }

    /// The template radix sort is a stable sort by key for realistic keys of either layout:
    /// long runs on one contig pair, deep positions, half-mapped templates and
    /// fully-unmapped reads, with every key present twice.
    #[rstest::rstest]
    fn template_radix_sorts_realistic_keys_stably(
        #[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout,
        #[values(3, 1_000_000)] positions: u64,
    ) {
        let keys: Vec<TemplateKey> = xorshift_keys(4_000, 0x7E3A)
            .into_iter()
            .enumerate()
            .map(|(i, x)| {
                let name_hash = x >> 40;
                let tid1 = i32::try_from(x % 3).unwrap();
                let pos1 = i32::try_from((x >> 8) % positions).unwrap();
                let (strand1, strand2) = (x >> 3 & 1 == 1, x >> 4 & 1 == 1);
                let cb_hash = ((x >> 5) % 4) << 62;
                let library = u32::try_from((x >> 7) % 2).unwrap();
                let (tid2, pos2) = match i % 20 {
                    0 => (i32::MAX, i32::MAX),
                    1 => (tid1 + 16_000, pos1),
                    _ => (tid1, pos1 + i32::try_from((x >> 30) % 400).unwrap()),
                };
                let mi = (x >> 50 & 3, true);
                let upper = i % 2 == 1;
                if i % 20 == 2 {
                    TemplateKey::unmapped(layout, name_hash, cb_hash, library, mi, upper)
                } else {
                    TemplateKey::new(
                        layout, tid1, pos1, strand1, tid2, pos2, strand2, cb_hash, library, mi,
                        name_hash, upper,
                    )
                }
            })
            .collect();
        let refs = keys
            .iter()
            .chain(&keys)
            .enumerate()
            .map(|(i, &key)| TemplateRecordRef { key, offset: i as u64, len: 0, padding: 0 })
            .collect();
        assert_radix_sorts_stably(refs);
    }

    /// [`TemplateKey::new`] under [`TidLayout::Narrow`].
    #[allow(clippy::too_many_arguments)]
    fn narrow_key(
        tid1: i32,
        pos1: i32,
        neg1: bool,
        tid2: i32,
        pos2: i32,
        neg2: bool,
        cb_hash: u64,
        library: u32,
        mi: (u64, bool),
        name_hash: u64,
        is_upper: bool,
    ) -> TemplateKey {
        TemplateKey::new(
            TidLayout::Narrow,
            tid1,
            pos1,
            neg1,
            tid2,
            pos2,
            neg2,
            cb_hash,
            library,
            mi,
            name_hash,
            is_upper,
        )
    }

    #[test]
    fn test_packed_coord_key_ordering() {
        // Lower tid should come first
        assert!(
            PackedCoordinateKey::new(0, 100, false, 10)
                < PackedCoordinateKey::new(1, 100, false, 10)
        );

        // Lower pos should come first
        assert!(
            PackedCoordinateKey::new(0, 100, false, 10)
                < PackedCoordinateKey::new(0, 200, false, 10)
        );

        // Forward should come before reverse (false < true)
        assert!(
            PackedCoordinateKey::new(0, 100, false, 10)
                < PackedCoordinateKey::new(0, 100, true, 10)
        );

        // Unmapped should come last
        assert!(PackedCoordinateKey::new(9, 1_000_000, true, 10) < PackedCoordinateKey::unmapped());
    }

    #[test]
    fn test_template_key_ordering() {
        let k1 = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), 0, false);
        let k2 = narrow_key(0, 100, false, 0, 200, false, 0, 0, (2, true), 0, false);
        assert!(k1 < k2);

        // /A suffix should come before /B
        let ka = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), 0, false);
        let kb = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, false), 0, false);
        assert!(ka < kb);

        // Same name hash: is_upper=false should come before is_upper=true
        let lower = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), 12345, false);
        let upper = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), 12345, true);
        assert!(lower < upper, "is_upper=false should sort before is_upper=true");

        // Different name hashes should group separately
        let first_hash_lo = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), 100, false);
        let first_hash_hi = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), 100, true);
        let second_hash = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), 200, false);
        // first_hash records should come before second_hash records
        assert!(first_hash_lo < second_hash);
        assert!(first_hash_hi < second_hash);
    }

    #[test]
    fn test_radix_sort_record_refs() {
        // Create test refs with various keys
        let mut refs = vec![
            RecordRef { sort_key: 100, offset: 0, len: 10, padding: 0 },
            RecordRef { sort_key: 50, offset: 100, len: 10, padding: 0 },
            RecordRef { sort_key: 200, offset: 200, len: 10, padding: 0 },
            RecordRef { sort_key: 50, offset: 300, len: 10, padding: 0 }, // Duplicate key
            RecordRef { sort_key: 1, offset: 400, len: 10, padding: 0 },
        ];

        radix_sort_record_refs(&mut refs);

        // Verify sorted order
        assert_eq!(refs[0].sort_key, 1);
        assert_eq!(refs[1].sort_key, 50);
        assert_eq!(refs[2].sort_key, 50);
        assert_eq!(refs[3].sort_key, 100);
        assert_eq!(refs[4].sort_key, 200);

        // Verify stability: duplicate keys should maintain original order
        // offset=100 was before offset=300 in input, should remain so
        assert_eq!(refs[1].offset, 100);
        assert_eq!(refs[2].offset, 300);
    }

    #[test]
    #[allow(clippy::cast_sign_loss)]
    fn test_radix_sort_large() {
        // Test with larger array to trigger radix sort (> RADIX_THRESHOLD)
        let mut refs: Vec<RecordRef> = (0..1000)
            .map(|i| RecordRef {
                sort_key: (999 - i) as u64, // Reverse order
                offset: i as u64 * 100,
                len: 10,
                padding: 0,
            })
            .collect();

        radix_sort_record_refs(&mut refs);

        // Verify sorted
        for (i, r) in refs.iter().enumerate() {
            assert_eq!(r.sort_key, i as u64, "Expected sort_key {i} at index {i}");
        }
    }

    #[test]
    fn test_radix_sort_empty() {
        let mut refs: Vec<RecordRef> = Vec::new();
        radix_sort_record_refs(&mut refs);
        assert!(refs.is_empty());
    }

    #[test]
    fn test_radix_sort_single() {
        let mut refs = vec![RecordRef { sort_key: 42, offset: 0, len: 10, padding: 0 }];
        radix_sort_record_refs(&mut refs);
        assert_eq!(refs.len(), 1);
        assert_eq!(refs[0].sort_key, 42);
    }

    #[test]
    #[allow(clippy::cast_sign_loss)]
    fn test_radix_sort_all_same_keys() {
        // All same keys should maintain original order (stability)
        let mut refs: Vec<RecordRef> = (0..100)
            .map(|i| RecordRef { sort_key: 42, offset: i as u64 * 100, len: 10, padding: 0 })
            .collect();

        radix_sort_record_refs(&mut refs);

        // Verify all keys are 42 and order is preserved
        for (i, r) in refs.iter().enumerate() {
            assert_eq!(r.sort_key, 42);
            assert_eq!(r.offset, i as u64 * 100, "Stability violated at index {i}");
        }
    }

    #[test]
    #[allow(clippy::cast_sign_loss)]
    fn test_radix_sort_all_zero_keys() {
        let mut refs: Vec<RecordRef> = (0..50)
            .map(|i| RecordRef { sort_key: 0, offset: i as u64 * 100, len: 10, padding: 0 })
            .collect();

        radix_sort_record_refs(&mut refs);

        // Should be stable for all-zero keys
        for (i, r) in refs.iter().enumerate() {
            assert_eq!(r.sort_key, 0);
            assert_eq!(r.offset, i as u64 * 100);
        }
    }

    #[test]
    fn test_radix_sort_max_key() {
        // Test with maximum u64 values
        let mut refs = vec![
            RecordRef { sort_key: u64::MAX, offset: 0, len: 10, padding: 0 },
            RecordRef { sort_key: 0, offset: 100, len: 10, padding: 0 },
            RecordRef { sort_key: u64::MAX / 2, offset: 200, len: 10, padding: 0 },
        ];

        radix_sort_record_refs(&mut refs);

        assert_eq!(refs[0].sort_key, 0);
        assert_eq!(refs[1].sort_key, u64::MAX / 2);
        assert_eq!(refs[2].sort_key, u64::MAX);
    }

    #[test]
    #[allow(clippy::cast_sign_loss)]
    fn test_parallel_radix_sort() {
        // Test parallel sort with enough elements to trigger parallelism
        let mut refs: Vec<RecordRef> = (0..50_000)
            .map(|i| RecordRef {
                sort_key: (49_999 - i) as u64, // Reverse order
                offset: i as u64 * 100,
                len: 10,
                padding: 0,
            })
            .collect();

        parallel_radix_sort_record_refs(&mut refs);

        // Verify sorted
        for (i, r) in refs.iter().enumerate() {
            assert_eq!(r.sort_key, i as u64, "Expected sort_key {i} at index {i}");
        }
    }

    #[test]
    #[allow(clippy::cast_sign_loss)]
    fn test_parallel_radix_sort_stability() {
        // Test that parallel sort maintains stability for equal keys
        let mut refs: Vec<RecordRef> = (0..20_000)
            .map(|i| RecordRef {
                sort_key: (i / 100) as u64, // Groups of 100 with same key
                offset: i as u64,           // Use offset to track original order
                len: 10,
                padding: 0,
            })
            .collect();

        parallel_radix_sort_record_refs(&mut refs);

        // Verify sorted and stable within groups
        for i in 1..refs.len() {
            assert!(refs[i - 1].sort_key <= refs[i].sort_key, "Not sorted at index {i}");
            // Within same key group, offsets should be in order
            if refs[i - 1].sort_key == refs[i].sort_key {
                assert!(refs[i - 1].offset < refs[i].offset, "Stability violated at index {i}");
            }
        }
    }

    /// Equal keys spread across every chunk, so the k-way merge must break ties
    /// by chunk index to keep the sort stable. A fixed 4-thread pool makes the
    /// chunked path run whatever the host's core count.
    #[test]
    fn test_parallel_radix_sort_stable_across_chunks() {
        let mut refs: Vec<RecordRef> = (0..20_000u64)
            .map(|i| RecordRef { sort_key: i % 3, offset: i, len: 10, padding: 0 })
            .collect();

        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        pool.install(|| parallel_radix_sort_record_refs(&mut refs));

        for i in 1..refs.len() {
            assert!(refs[i - 1].sort_key <= refs[i].sort_key, "not sorted at index {i}");
            if refs[i - 1].sort_key == refs[i].sort_key {
                assert!(refs[i - 1].offset < refs[i].offset, "stability violated at index {i}");
            }
        }
    }

    /// Build a `TemplateRecordBuffer<K>` of the given keys, sort it, and assert
    /// the resulting key order equals the keys sorted by `K: Ord`. Each record's
    /// payload is its insertion index so the buffer accepts a distinct push.
    fn assert_buffer_sorts<K: TemplateLaneKey + std::fmt::Debug>(keys: &[K]) {
        let mut buf = TemplateRecordBuffer::<K>::with_capacity(keys.len(), keys.len() * 8);
        for (i, k) in keys.iter().enumerate() {
            // Payload is the insertion index; its value is irrelevant to the sort
            // (only the cached key drives ordering) — it just makes each push distinct.
            let rec = (i as u64).to_le_bytes();
            buf.push(&rec, *k).expect("push");
        }
        buf.sort();
        let got: Vec<K> = buf.refs().iter().map(|r| r.key).collect();
        let mut expect = keys.to_vec();
        expect.sort();
        assert_eq!(got, expect, "radix sort must match Ord");
    }

    #[test]
    fn radix_sorts_template_key24() {
        // Large n (>= RADIX_THRESHOLD) exercises the radix path.
        // `name_hash_upper` uses a large odd constant so the lane spans the full
        // u64 width.
        let keys: Vec<TemplateKey24> = (0..5000u64)
            .map(|i| TemplateKey24 {
                primary: i.wrapping_mul(2_654_435_761) % 97,
                secondary: i % 13,
                name_hash_upper: i.wrapping_mul(0x9E37_79B9_7F4A_7C15),
            })
            .collect();
        assert_buffer_sorts(&keys);

        // Small n (< RADIX_THRESHOLD) exercises the insertion-sort path.
        let small: Vec<TemplateKey24> = (0..16u64)
            .map(|i| TemplateKey24 { primary: (17 - i) % 5, secondary: i % 3, name_hash_upper: i })
            .collect();
        assert_buffer_sorts(&small);
    }

    #[test]
    fn radix_sorts_template_key32() {
        // `name_hash_upper` uses a large odd constant so the lane spans the full
        // u64 width.
        let keys: Vec<TemplateKey32> = (0..5000u64)
            .map(|i| TemplateKey32 {
                primary: i.wrapping_mul(2_654_435_761) % 97,
                secondary: i % 13,
                opt: i.wrapping_mul(40503) % 31,
                name_hash_upper: i.wrapping_mul(0x9E37_79B9_7F4A_7C15),
            })
            .collect();
        assert_buffer_sorts(&keys);

        let small: Vec<TemplateKey32> = (0..16u64)
            .map(|i| TemplateKey32 {
                primary: (17 - i) % 5,
                secondary: i % 3,
                opt: (7 - i % 7),
                name_hash_upper: i,
            })
            .collect();
        assert_buffer_sorts(&small);
    }

    #[test]
    fn radix_sorts_template_key40() {
        // `name_hash_upper` uses a large odd constant so the lane spans the full
        // u64 width.
        let keys: Vec<TemplateKey40> = (0..5000u64)
            .map(|i| TemplateKey40 {
                primary: i.wrapping_mul(2_654_435_761) % 97,
                secondary: i % 13,
                cb_hash: i.wrapping_mul(6_364_136_223_846_793_005) % 53,
                tertiary: i.wrapping_mul(40503) % 31,
                name_hash_upper: i.wrapping_mul(0x9E37_79B9_7F4A_7C15),
            })
            .collect();
        assert_buffer_sorts(&keys);

        let small: Vec<TemplateKey40> = (0..16u64)
            .map(|i| TemplateKey40 {
                primary: (17 - i) % 5,
                secondary: i % 3,
                cb_hash: (11 - i % 11),
                tertiary: (7 - i % 7),
                name_hash_upper: i,
            })
            .collect();
        assert_buffer_sorts(&small);
    }

    #[test]
    #[allow(clippy::cast_sign_loss)]
    fn test_radix_sort_template_refs_stability() {
        // Test that template radix sort is stable for equal keys
        // Create refs with identical TemplateKey but different offsets to track order
        let key = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), 12345, false);

        let mut refs: Vec<TemplateRecordRef<TemplateKey>> = (0..500)
            .map(|i| TemplateRecordRef {
                key,              // All same key
                offset: i as u64, // Use offset to track original order
                len: 10,
                padding: 0,
            })
            .collect();

        radix_sort_template_refs(&mut refs);

        // All keys equal, so offsets should maintain original order (stability)
        for i in 1..refs.len() {
            assert!(
                refs[i - 1].offset < refs[i].offset,
                "Template radix sort stability violated at index {}: offset {} should be < {}",
                i,
                refs[i - 1].offset,
                refs[i].offset
            );
        }
    }

    #[test]
    #[allow(clippy::cast_sign_loss)]
    fn test_parallel_radix_sort_template_refs_stability() {
        // Test that parallel template sort maintains stability for equal keys
        // Use groups of records with same key to verify stability within groups
        let mut refs: Vec<TemplateRecordRef<TemplateKey>> = (0..20_000)
            .map(|i| {
                // Create groups of 100 with same key (different lib_name_hash for each group)
                let group = i / 100;
                let key = narrow_key(
                    0,
                    100,
                    false,
                    0,
                    200,
                    false,
                    0,
                    0,
                    (1, true),
                    group as u64, // Different hash per group
                    false,
                );
                TemplateRecordRef {
                    key,
                    offset: i as u64, // Use offset to track original order
                    len: 10,
                    padding: 0,
                }
            })
            .collect();

        parallel_radix_sort_template_refs(&mut refs);

        // Verify sorted by key and stable within groups
        for i in 1..refs.len() {
            let prev_key = &refs[i - 1].key;
            let curr_key = &refs[i].key;
            assert!(prev_key <= curr_key, "Not sorted at index {i}");
            // Within same key group, offsets should be in order (stability)
            if prev_key == curr_key {
                assert!(
                    refs[i - 1].offset < refs[i].offset,
                    "Parallel template sort stability violated at index {}: offset {} should be < {}",
                    i,
                    refs[i - 1].offset,
                    refs[i].offset
                );
            }
        }
    }

    /// Parallel/serial parity at the arena dispatch cutoff. The arena front
    /// (`template_chunk_from_arena_refs`) routes to `parallel_radix_sort_template_refs`
    /// only when `refs.len() >= PARALLEL_SORT_THRESHOLD`; the arena-vs-owned parity
    /// test runs far below that, so the parallel branch is never compared against a
    /// reference there. Mirror `parallel_coordinate_sort_matches_serial_radix_at_threshold`:
    /// build a threshold-sized input with deliberate key ties and pin the parallel
    /// radix's ordering against the single-threaded stable radix.
    #[test]
    fn parallel_template_radix_matches_serial_at_threshold() {
        let n = crate::ref_sort::PARALLEL_SORT_THRESHOLD; // crosses the arena cutoff
        // Vary the library-name hash (a full-key radix lane) over a small modulus
        // → ~260 ties per value across the input, so a stability or lane-ordering
        // bug in the parallel path would reorder equal-key records relative to the
        // serial radix. `offset` ascends with input order to witness stability.
        let refs: Vec<TemplateRecordRef<TemplateKey>> = (0..n)
            .map(|i| {
                let hash = (i as u64).wrapping_mul(2_654_435_761) % 1009;
                let key = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), hash, false);
                TemplateRecordRef { key, offset: i as u64, len: 10, padding: 0 }
            })
            .collect();

        let mut parallel = refs.clone();
        let mut serial = refs;
        parallel_radix_sort_template_refs(&mut parallel); // n > 10_000 → real parallel path
        radix_sort_template_refs(&mut serial); // single-threaded stable reference

        assert_eq!(parallel.len(), serial.len());
        for (i, (p, s)) in parallel.iter().zip(&serial).enumerate() {
            assert!(
                p.key == s.key && p.offset == s.offset,
                "parallel template radix diverged from serial radix at index {i} \
                 (parallel offset {}, serial offset {})",
                p.offset,
                s.offset,
            );
        }
    }

    #[test]
    fn test_template_record_buffer_sort_stability() {
        // Test that TemplateRecordBuffer::sort() is stable
        // This is the method actually used during template-coordinate sorting
        let mut buffer = TemplateRecordBuffer::with_capacity(100, 10000);

        // Add records with identical keys - they should maintain insertion order after sort
        let key = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), 12345, false);

        // Create distinct records (different sequence bytes) with same sort key
        for i in 0..100u8 {
            // Minimal valid BAM record: 4 bytes block_size prefix not included in our data
            // ref_id (4) + pos (4) + name_len (1) + mapq (1) + bin (2) + n_cigar (2) + flag (2) + seq_len (4)
            // + mate_ref_id (4) + mate_pos (4) + tlen (4) + name + cigar + seq + qual
            let mut record = vec![
                0, 0, 0, 0, // ref_id = 0
                100, 0, 0, 0, // pos = 100
                2, // name_len = 2 (including null)
                0, // mapq = 0
                0, 0, // bin
                0, 0, // n_cigar_op = 0
                99, 0, // flag = 99 (paired, proper, mate reverse, first)
                1, 0, 0, 0, // seq_len = 1
                0, 0, 0, 0, // mate_ref_id = 0
                200, 0, 0, 0, // mate_pos = 200
                0, 0, 0, 0, // tlen = 0
                b'A', 0, // read name "A\0"
                // no cigar
                i,    // seq (1 byte for 2 bases) - use i to make records distinguishable
                0xFF, // qual
            ];
            // Pad to make it valid
            while record.len() < 40 {
                record.push(0);
            }
            buffer.push(&record, key).expect("push should succeed in tests");
        }

        buffer.sort();

        // Verify records maintain insertion order (tracked by sequence byte value)
        let mut prev_seq_byte = None;
        for rec in buffer.iter_sorted() {
            // Extract the distinguishing byte (seq field at offset 34 after header parsing)
            let seq_byte = rec.get(34).copied().unwrap_or(0);
            if let Some(prev) = prev_seq_byte {
                assert!(
                    prev < seq_byte,
                    "TemplateRecordBuffer::sort() stability violated: {prev} should be < {seq_byte}"
                );
            }
            prev_seq_byte = Some(seq_byte);
        }
    }

    // ========================================================================
    // TemplateKey cb_hash tests
    // ========================================================================

    #[test]
    fn test_template_key_cb_hash_ordering() {
        // Same position but different cb_hash — lower hash sorts first
        let k1 = narrow_key(0, 100, false, 0, 200, false, 10, 0, (1, true), 0, false);
        let k2 = narrow_key(0, 100, false, 0, 200, false, 20, 0, (1, true), 0, false);
        assert!(k1 < k2, "lower cb_hash should sort before higher cb_hash");
    }

    #[test]
    fn test_template_key_cb_hash_zero_sorts_first() {
        // cb_hash=0 (no CB) should sort before non-zero cb_hash
        let k_no_cb = narrow_key(0, 100, false, 0, 200, false, 0, 0, (1, true), 0, false);
        let k_cb = narrow_key(0, 100, false, 0, 200, false, 42, 0, (1, true), 0, false);
        assert!(k_no_cb < k_cb, "cb_hash=0 should sort before non-zero cb_hash");
    }

    #[test]
    fn test_template_key_cb_hash_between_secondary_and_tertiary() {
        // Verify cb_hash is compared AFTER secondary but BEFORE tertiary.
        // Same primary+secondary, different cb_hash and tertiary values
        let k1 = narrow_key(0, 100, false, 0, 200, false, 10, 0, (1, true), 0, false);
        let k2 = narrow_key(0, 100, false, 0, 200, false, 20, 0, (0, true), 0, false);
        // k1 has lower cb_hash, so it should sort first regardless of tertiary
        assert!(k1 < k2, "cb_hash should be compared before tertiary (MI)");
    }

    #[test]
    fn test_template_key_serialization_with_cb_hash() {
        let key = narrow_key(1, 500, true, 2, 600, false, 0xDEAD_BEEF, 3, (7, true), 999, false);
        let bytes = key.to_bytes();
        assert_eq!(bytes.len(), 40);
        let roundtrip = TemplateKey::from_bytes(&bytes);
        assert_eq!(key, roundtrip, "serialization roundtrip should preserve cb_hash");
        assert_eq!(roundtrip.cb_hash, 0xDEAD_BEEF);
    }

    fn k(tid1: i32, pos1: i32, tid2: i32, pos2: i32) -> TemplateKey {
        narrow_key(tid1, pos1, false, tid2, pos2, false, 0, 0, (0, false), 0, false)
    }

    #[rstest::rstest]
    #[case::first_before_same_contig_pair(k(0, 500, -1, 0), k(0, 10, 0, 900))]
    #[case::first_block_sorted_by_pos1(k(0, 10, -1, 0), k(0, 500, -1, 0))]
    #[case::first_after_previous_contig(k(0, 900, i32::MAX, i32::MAX), k(1, 10, -1, 0))]
    #[case::pair_before_max_form(k(1, 10, 1, 900), k(1, 10, i32::MAX, i32::MAX))]
    #[case::contig_order_kept(k(0, 10, 0, 20), k(1, 10, 1, 20))]
    #[case::tid2_order_kept(k(0, 10, 0, 20), k(0, 10, 1, 20))]
    fn template_key_orders(#[case] lower: TemplateKey, #[case] higher: TemplateKey) {
        assert!(lower < higher);
    }

    /// Each tid lane is `tid + 1`, so 0 is free for the `-1` "first" slot.
    #[rstest::rstest]
    #[case::first_form(-1, 0)]
    #[case::contig_zero(0, 1)]
    #[case::contig_one(1, 2)]
    #[case::last_narrow_contig(16_382, 16_383)]
    #[case::unmapped_mate_sentinel(i32::MAX, 0xFFFF)]
    fn template_key_tid_lane_is_shifted(#[case] tid: i32, #[case] lane: u64) {
        let key = k(tid, 0, tid, 0);
        assert_eq!(key.primary >> 48, lane, "tid1 lane");
        assert_eq!((key.primary >> 32) & 0xFFFF, lane, "tid2 lane");
    }

    #[test]
    fn test_template_key_unmapped_with_cb_hash() {
        let key = TemplateKey::unmapped(TidLayout::Narrow, 12345, 0xCAFE, 0, (0, true), false);
        assert_eq!(key.primary, u64::MAX);
        assert_eq!(key.secondary, 0xFFFF_FFFF_0003_0000, "sentinel pos2, forward strands");
        assert_eq!(key.cb_hash, 0xCAFE, "unmapped should preserve cb_hash");
        assert_eq!(key.tertiary, 0, "no MI -> zero tertiary");
    }

    /// `TemplateKey::unmapped` must pack the library ordinal and MI exactly as
    /// `TemplateKey::new` does, so a fully-unmapped read realizes the same library
    /// and MI as its mapped, same-library peers (#375).
    #[test]
    fn test_template_key_unmapped_packs_library_and_mi() {
        let unmapped = TemplateKey::unmapped(TidLayout::Narrow, 1, 0, 3, (7, true), false);
        assert_eq!(unmapped.secondary & 0xFFFF, 3, "library ordinal occupies secondary low-16");
        // Same library + MI fed to `new` (unmapped-mate sentinels, forward
        // strands) must produce the same secondary and tertiary.
        let mapped =
            narrow_key(0, 100, false, i32::MAX, i32::MAX, false, 0, 3, (7, true), 1, false);
        assert_eq!(
            (unmapped.secondary, unmapped.tertiary),
            (mapped.secondary, mapped.tertiary),
            "unmapped must pack library/MI identically to TemplateKey::new"
        );
    }

    /// Under the wide layout a fully-unmapped read packs its library and MI exactly as its
    /// mapped peer with an unmapped mate does, so they realize the same library and MI (#375),
    /// and it sorts after that peer.
    #[test]
    fn test_template_key_unmapped_packs_library_and_mi_wide() {
        let unmapped = TemplateKey::unmapped(TidLayout::Wide, 1, 0, 3, (7, true), false);
        assert_eq!((unmapped.cb_hash >> 46) & 0xFFFF, 3, "library ordinal in cb_hash bits 61-46");
        let mapped = TemplateKey::new(
            TidLayout::Wide,
            0,
            100,
            false,
            i32::MAX,
            i32::MAX,
            false,
            0,
            3,
            (7, true),
            1,
            false,
        );
        assert_eq!(
            (unmapped.cb_hash, unmapped.tertiary),
            (mapped.cb_hash, mapped.tertiary),
            "unmapped and mapped reads must pack library and MI identically"
        );
        assert!(mapped < unmapped, "a fully unmapped read sorts after every mapped read");
        let (tid, pos) = (i32::MAX, i32::MAX);
        assert_eq!(
            unmapped,
            TemplateKey::new(
                TidLayout::Wide,
                tid,
                pos,
                false,
                tid,
                pos,
                false,
                0,
                3,
                (7, true),
                1,
                false,
            ),
            "both tids and both positions are the unmapped-mate sentinel"
        );
    }

    /// Library is compared after the strands and before CB, MI, and name — the
    /// field order of `samtools sort --template-coordinate`. Each case's `lower`
    /// key has the smaller library but a larger later field, so it sorts first
    /// only if library is compared before that field; the strand case checks that
    /// a reverse strand still wins over a smaller library.
    #[rstest::rstest]
    #[case::library_before_cb(
        narrow_key(0, 100, false, 0, 200, false, 99, 1, (0, true), 0, false),
        narrow_key(0, 100, false, 0, 200, false, 1, 2, (0, true), 0, false)
    )]
    #[case::library_before_mi(
        narrow_key(0, 100, false, 0, 200, false, 0, 1, (99, true), 0, false),
        narrow_key(0, 100, false, 0, 200, false, 0, 2, (1, true), 0, false)
    )]
    #[case::library_before_name(
        narrow_key(0, 100, false, 0, 200, false, 0, 1, (0, true), 99, false),
        narrow_key(0, 100, false, 0, 200, false, 0, 2, (0, true), 1, false)
    )]
    #[case::neg1_before_library(
        narrow_key(0, 100, true, 0, 200, false, 0, 2, (0, true), 0, false),
        narrow_key(0, 100, false, 0, 200, false, 0, 1, (0, true), 0, false)
    )]
    #[case::neg2_before_library(
        narrow_key(0, 100, false, 0, 200, true, 0, 2, (0, true), 0, false),
        narrow_key(0, 100, false, 0, 200, false, 0, 1, (0, true), 0, false)
    )]
    fn test_template_key_library_field_order(
        #[case] lower: TemplateKey,
        #[case] higher: TemplateKey,
    ) {
        assert!(lower < higher, "{lower:?} should sort before {higher:?}");
        assert_eq!(lower.core_cmp(&higher), std::cmp::Ordering::Less);
    }

    #[test]
    fn test_template_key_core_cmp_includes_cb_hash() {
        let k1 = narrow_key(0, 100, false, 0, 200, false, 10, 0, (1, true), 0, false);
        let k2 = narrow_key(0, 100, false, 0, 200, false, 20, 0, (1, true), 0, false);
        assert_eq!(k1.core_cmp(&k2), std::cmp::Ordering::Less, "core_cmp should include cb_hash");

        // Same cb_hash, different name_hash — core_cmp should be Equal
        let k3 = narrow_key(0, 100, false, 0, 200, false, 10, 0, (1, true), 100, false);
        let k4 = narrow_key(0, 100, false, 0, 200, false, 10, 0, (1, true), 200, false);
        assert_eq!(k3.core_cmp(&k4), std::cmp::Ordering::Equal, "core_cmp should ignore name_hash");
    }

    #[test]
    fn test_template_key_zeroed_has_zero_cb_hash() {
        let key = TemplateKey::zeroed();
        assert_eq!(key.cb_hash, 0);
    }

    #[test]
    fn test_template_key_default_has_zero_cb_hash() {
        let key = TemplateKey::default();
        assert_eq!(key.cb_hash, 0);
    }

    /// Helper: build a minimal raw BAM record for coordinate sort with a specific position.
    fn make_coordinate_bam_record(tid: i32, pos: i32) -> Vec<u8> {
        let mut record = Vec::with_capacity(40);
        record.extend_from_slice(&tid.to_le_bytes()); // ref_id
        record.extend_from_slice(&pos.to_le_bytes()); // pos
        record.push(2); // name_len = 2 (including null)
        record.push(0); // mapq = 0
        record.extend_from_slice(&0u16.to_le_bytes()); // bin
        record.extend_from_slice(&0u16.to_le_bytes()); // n_cigar_op = 0
        record.extend_from_slice(&0u16.to_le_bytes()); // flags = 0 (forward)
        record.extend_from_slice(&1u32.to_le_bytes()); // seq_len = 1
        record.extend_from_slice(&(-1i32).to_le_bytes()); // mate_ref_id
        record.extend_from_slice(&(-1i32).to_le_bytes()); // mate_pos
        record.extend_from_slice(&0i32.to_le_bytes()); // tlen
        record.push(b'A'); // read name
        record.push(0); // null terminator
        // Pad to at least 34 bytes (fgumi_raw_bam::flags reads at offset 14-15)
        while record.len() < 40 {
            record.push(0);
        }
        record
    }

    #[test]
    fn test_record_buffer_excludes_unmapped_sentinel_and_sorts_correctly() {
        // Unmapped reads (tid < 0) carry the u64::MAX sentinel key. They must NOT
        // inflate the bound the radix derives (which would force it to the full
        // 8-byte width), yet must still sort to the tail. Exercise a mix above the
        // radix threshold so the real radix path (not insertion sort) runs.
        let nref = 5;
        let mut buffer = RecordBuffer::with_capacity(2048, 2048 * 64, nref);

        // 1500 mapped records with small keys (tid 0-3), interleaved with 500
        // unmapped (tid = -1 -> u64::MAX). Push order is intentionally scrambled.
        let mut expected_mapped_max = 0u64;
        for i in 0..2000u32 {
            if i % 4 == 3 {
                buffer.push_coordinate(&make_coordinate_bam_record(-1, -1)).expect("push unmapped");
            } else {
                let tid = i32::try_from(i % 3).unwrap();
                let pos = i32::try_from((i * 7) % 100_000).unwrap();
                buffer.push_coordinate(&make_coordinate_bam_record(tid, pos)).expect("push mapped");
                expected_mapped_max =
                    expected_mapped_max.max(PackedCoordinateKey::new(tid, pos, false, nref).0);
            }
        }

        // The derived bound excludes the sentinel: it equals the max mapped key,
        // far below u64::MAX (so bytes_needed stays ~3-4, not 8).
        let bound = max_non_sentinel_key(buffer.refs());
        assert_eq!(bound, expected_mapped_max);
        assert_ne!(bound, u64::MAX);
        assert!(bound < (1u64 << 48), "mapped max should be well under 8 bytes");

        // Sorting with the mapped-only max must still produce a fully ordered
        // result: mapped keys ascending, all unmapped (u64::MAX) at the tail.
        buffer.sort();
        let keys: Vec<u64> = buffer.refs().iter().map(|r| r.sort_key).collect();
        assert!(keys.windows(2).all(|w| w[0] <= w[1]), "result is not sorted by sort_key");
        let unmapped = keys.iter().filter(|&&k| k == u64::MAX).count();
        assert_eq!(unmapped, 500, "all unmapped reads should be present");
        assert!(
            keys[keys.len() - unmapped..].iter().all(|&k| k == u64::MAX),
            "unmapped reads must sort to the tail",
        );
    }

    /// `radix_sort_record_refs` and its parallel sibling scan for their own
    /// bound, and that scan must ignore the unmapped sentinel — otherwise a
    /// single unmapped read widens `bytes_needed` to the full 8 and the whole
    /// optimization is lost on exactly the inputs it targets (real coordinate
    /// BAMs, which always carry an unmapped tail). Sorting must stay correct
    /// either way, so assert both the ordering and the narrowed width.
    #[rstest::rstest]
    #[case::serial(false)]
    #[case::parallel(true)]
    fn test_scanning_radix_entry_points_ignore_unmapped_sentinel(#[case] parallel: bool) {
        // Well above RADIX_THRESHOLD * 2 so the real radix (and, for the
        // parallel case, the chunk-and-merge path) runs rather than insertion sort.
        let n = 20_000usize;
        let mut refs: Vec<RecordRef> = Vec::with_capacity(n);
        let mut expected_mapped_max = 0u64;
        for i in 0..n {
            // Every 4th record is unmapped; the rest get small, scrambled keys.
            let key = if i % 4 == 3 {
                u64::MAX
            } else {
                let k = ((i as u64 * 7919) % 100_000) + 1;
                expected_mapped_max = expected_mapped_max.max(k);
                k
            };
            refs.push(RecordRef::new(key, i as u64, 1));
        }
        let unmapped_count = refs.iter().filter(|r| r.sort_key == u64::MAX).count();

        // The bound the entry points derive must be the mapped max, not u64::MAX.
        assert_eq!(max_non_sentinel_key(&refs), expected_mapped_max);
        assert!(
            expected_mapped_max < (1u64 << 24),
            "mapped keys should need ~3 bytes, so the sentinel-inclusive max would cost 5 extra passes",
        );

        if parallel {
            parallel_radix_sort_record_refs(&mut refs);
        } else {
            radix_sort_record_refs(&mut refs);
        }

        let keys: Vec<u64> = refs.iter().map(|r| r.sort_key).collect();
        assert!(keys.windows(2).all(|w| w[0] <= w[1]), "result is not sorted by sort_key");
        assert_eq!(
            keys.iter().filter(|&&k| k == u64::MAX).count(),
            unmapped_count,
            "no unmapped record may be lost or duplicated",
        );
        assert!(
            keys[keys.len() - unmapped_count..].iter().all(|&k| k == u64::MAX),
            "unmapped records must sort to the tail",
        );
    }

    /// A buffer holding nothing but unmapped reads derives a bound of 0, which
    /// drives `bytes_needed` to 0 and takes the early return. That is a real
    /// input shape (an unmapped-only BAM), not a degenerate one, so it must come
    /// back with every record intact rather than panicking or dropping the tail.
    #[test]
    fn test_radix_sort_all_unmapped_records() {
        let n = 1_000usize; // above RADIX_THRESHOLD so the radix path is taken
        let mut refs: Vec<RecordRef> =
            (0..n).map(|i| RecordRef::new(u64::MAX, i as u64, 1)).collect();

        assert_eq!(max_non_sentinel_key(&refs), 0, "an all-unmapped buffer has no mapped bound");
        radix_sort_record_refs(&mut refs);

        assert_eq!(refs.len(), n, "no record may be dropped");
        assert!(refs.iter().all(|r| r.sort_key == u64::MAX), "all keys stay the sentinel");
        // Equal keys means the sort is a no-op, so the stable order is the input
        // order -- offsets must still read 0..n.
        assert!(
            refs.iter().enumerate().all(|(i, r)| r.offset == i as u64),
            "equal keys must preserve input order",
        );
    }

    /// A zero key mixed with unmapped sentinels is the one case where deriving
    /// the bound from mapped keys alone yields `max_key == 0` while the keys are
    /// *not* all equal. Skipping the sort there would leave the sentinels ahead
    /// of the zero keys. A zero key is reachable, not hypothetical:
    /// `PackedCoordinateKey::new` packs `tid = 0, pos = -1, reverse = false` to
    /// exactly 0, which a malformed record can carry.
    #[test]
    fn test_radix_sort_zero_keys_mixed_with_unmapped_sentinel() {
        // Confirm the packing really does produce a zero key, so this test keeps
        // tracking the reachable case rather than a synthetic one.
        assert_eq!(
            PackedCoordinateKey::new(0, -1, false, 25).0,
            0,
            "tid=0, pos=-1 should pack to a zero key",
        );

        // Above RADIX_THRESHOLD so the radix path runs rather than insertion sort.
        let n = 1_000usize;
        let mut refs: Vec<RecordRef> = (0..n)
            .map(|i| {
                // Alternate sentinel and zero keys, sentinels first, so an
                // unsorted result is immediately visible.
                let key = if i % 2 == 0 { u64::MAX } else { 0 };
                RecordRef::new(key, i as u64, 1)
            })
            .collect();

        assert_eq!(max_non_sentinel_key(&refs), 0, "the mapped bound here really is 0");
        radix_sort_record_refs(&mut refs);

        let keys: Vec<u64> = refs.iter().map(|r| r.sort_key).collect();
        assert!(
            keys.windows(2).all(|w| w[0] <= w[1]),
            "zero keys must sort ahead of the unmapped sentinels, not stay in input order",
        );
        assert_eq!(keys.iter().filter(|&&k| k == 0).count(), n / 2, "no zero-key record lost");
        assert_eq!(keys.iter().filter(|&&k| k == u64::MAX).count(), n / 2, "no sentinel lost");
    }

    /// `parallel_radix_sort_record_refs` falls back to the single-threaded sort
    /// when the slice is above the insertion-sort threshold but below the
    /// parallel cutoff. That branch has its own call into the bounded sort, so
    /// exercise it at a size that lands between the two.
    #[test]
    fn test_parallel_radix_sort_single_threaded_fallback_range() {
        // RADIX_THRESHOLD * 2 = 512 < n < 10_000 -> parallel cutoff not met.
        let n = 5_000usize;
        let mut refs: Vec<RecordRef> =
            (0..n).map(|i| RecordRef::new(((n - i) as u64) + 1, i as u64, 1)).collect();

        parallel_radix_sort_record_refs(&mut refs);

        let keys: Vec<u64> = refs.iter().map(|r| r.sort_key).collect();
        assert!(keys.windows(2).all(|w| w[0] <= w[1]), "fallback path must still sort");
        assert_eq!(keys.len(), n, "no record may be dropped");
    }

    /// The bound is now derived inside the byte-0 counting pass and its
    /// histogram is reused for that pass's scatter. Reusing a histogram across
    /// the width decision is the part that could go wrong, so this pins that the
    /// fused entry point agrees exactly -- ordering and stable tie-break -- with
    /// the same sort driven by an externally supplied bound.
    #[rstest::rstest]
    #[case::mixed_with_sentinels(5_000, 5, false)]
    #[case::no_sentinels(5_000, 0, false)]
    #[case::mostly_sentinels(5_000, 90, false)]
    #[case::just_over_threshold(RADIX_THRESHOLD + 1, 20, false)]
    #[case::wide_keys(20_000, 10, true)]
    fn test_fused_bound_matches_externally_supplied_bound(
        #[case] n: usize,
        #[case] sentinel_pct: usize,
        #[case] wide: bool,
    ) {
        let mut refs: Vec<RecordRef> = Vec::with_capacity(n);
        for i in 0..n {
            // Deterministic scramble so equal keys occur and stability is observable.
            let key = if sentinel_pct > 0 && (i * 37) % 100 < sentinel_pct {
                u64::MAX
            } else if wide {
                // Spread non-sentinel keys across the low 7 bytes so the derived
                // bound needs 4-8 radix passes, exercising `bytes_needed_for`'s
                // wide-width path (and its all-`0xFF` collision widening) rather
                // than the sub-2-byte range the other cases stay within.
                (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) & 0x00FF_FFFF_FFFF_FFFF
            } else {
                ((i as u64 * 7919) % 50_000) + 1
            };
            refs.push(RecordRef::new(key, i as u64, 1));
        }

        let mut fused = refs.clone();
        radix_sort_record_refs(&mut fused);

        let mut supplied = refs.clone();
        radix_sort_record_refs_with_max(&mut supplied, max_non_sentinel_key(&refs));

        let as_pairs =
            |v: &[RecordRef]| v.iter().map(|r| (r.sort_key, r.offset)).collect::<Vec<_>>();
        assert_eq!(
            as_pairs(&fused),
            as_pairs(&supplied),
            "fused bound derivation changed the output for n={n}, sentinels={sentinel_pct}%",
        );

        // And it really is sorted, not merely consistent with the other path.
        assert!(fused.windows(2).all(|w| w[0].sort_key <= w[1].sort_key), "result is not sorted");
    }

    /// Sorting with a bound derived from the mapped keys must be
    /// indistinguishable from sorting at full 8-byte width. This is the
    /// output-identity check behind the pass-narrowing: the sentinel's
    /// truncation to all-`0xFF` has to leave the ordering *and* the stable
    /// tie-break order untouched, not merely sorted-looking.
    #[test]
    fn test_narrowed_radix_matches_full_width_output_exactly() {
        let n = 5_000usize;
        let mut refs: Vec<RecordRef> = Vec::with_capacity(n);
        for i in 0..n {
            // Deliberate duplicate keys so stability is observable: distinct
            // `offset` values act as the tie-break witness.
            let key = if i % 5 == 0 { u64::MAX } else { ((i as u64 * 37) % 500) + 1 };
            refs.push(RecordRef::new(key, i as u64, 1));
        }

        let mut narrowed = refs.clone();
        radix_sort_record_refs(&mut narrowed);

        let mut full_width = refs.clone();
        radix_sort_record_refs_with_max(&mut full_width, u64::MAX);

        let as_pairs =
            |v: &[RecordRef]| v.iter().map(|r| (r.sort_key, r.offset)).collect::<Vec<_>>();
        assert_eq!(
            as_pairs(&narrowed),
            as_pairs(&full_width),
            "narrowing the radix width changed the output; the sentinel must sort identically \
             at every width, including the stable order among equal keys",
        );
    }

    /// The one mapped key that collides with the `u64::MAX` sentinel under a
    /// narrowed radix is an all-`0xFF` key (`0xFF`, `0xFFFF`, `0xFFFFFF`, ...):
    /// it fills every bit of `bytes_needed` bytes, so it truncates to the same
    /// all-`0xFF` value the sentinel does at that width, and the two become
    /// indistinguishable across every pass. Such a key is ordinary — `0xFFFF`
    /// packs from `tid = 0, pos = 32766, reverse = true` — so a sentinel pushed
    /// ahead of it in input order would otherwise sort ahead of a mapped read.
    /// Placing the sentinels first makes any such mis-order visible, and the
    /// full-8-byte sort is an independent oracle for the correct output.
    #[rstest::rstest]
    #[case::one_byte(0xFFu64)]
    #[case::two_bytes(0xFFFFu64)]
    #[case::three_bytes(0xFF_FFFFu64)]
    fn test_narrowed_radix_separates_all_ones_key_from_sentinel(#[case] all_ones_key: u64) {
        // `0xFFFF` is a real coordinate key: tid=0, pos=32766, reverse=true.
        if all_ones_key == 0xFFFF {
            assert_eq!(
                PackedCoordinateKey::new(0, 32766, true, 25).0,
                0xFFFF,
                "0xFFFF must be a reachable mapped key, not a synthetic one",
            );
        }

        // Above RADIX_THRESHOLD so the real radix path runs, not insertion sort.
        let n = 1_000usize;
        let refs: Vec<RecordRef> = (0..n)
            .map(|i| {
                // Sentinels on even indices, the all-`0xFF` mapped key on odd:
                // every sentinel sits immediately before a colliding mapped key,
                // so leaving them in input order is unmistakably unsorted.
                let key = if i % 2 == 0 { u64::MAX } else { all_ones_key };
                RecordRef::new(key, i as u64, 1)
            })
            .collect();
        let sentinel_count = refs.iter().filter(|r| r.sort_key == u64::MAX).count();

        // The derived bound is exactly the all-`0xFF` mapped key, which is what
        // triggers the collision the fix guards against.
        assert_eq!(max_non_sentinel_key(&refs), all_ones_key);

        let mut narrowed = refs.clone();
        radix_sort_record_refs(&mut narrowed);

        // Full-width sort as an independent oracle.
        let mut full_width = refs.clone();
        radix_sort_record_refs_with_max(&mut full_width, u64::MAX);

        let as_pairs =
            |v: &[RecordRef]| v.iter().map(|r| (r.sort_key, r.offset)).collect::<Vec<_>>();
        assert_eq!(
            as_pairs(&narrowed),
            as_pairs(&full_width),
            "an all-0xFF mapped key ({all_ones_key:#x}) tied with the sentinel under the \
             narrowed radix; the two must be separated at the same output as a full-width sort",
        );

        let keys: Vec<u64> = narrowed.iter().map(|r| r.sort_key).collect();
        assert!(
            keys.windows(2).all(|w| w[0] <= w[1]),
            "result is not sorted: the all-0xFF mapped key and the sentinel were left tied",
        );
        assert!(
            keys[keys.len() - sentinel_count..].iter().all(|&k| k == u64::MAX),
            "every unmapped sentinel must sort to the tail, after the all-0xFF mapped key",
        );
    }

    /// Helper: build a `SegmentedBuf` containing the given byte chunks
    /// concatenated, plus a vec of `(offset, len)` for each chunk.
    fn build_segmented_buf_with_records(records: &[&[u8]]) -> (SegmentedBuf, Vec<(u64, u32)>) {
        let total_bytes: usize = records.iter().map(|r| r.len()).sum();
        let mut buf = SegmentedBuf::with_capacity(total_bytes.max(1), total_bytes.max(1));
        let mut offsets = Vec::with_capacity(records.len());
        let mut cursor: u64 = 0;
        for r in records {
            buf.extend_in_place(r);
            offsets.push((cursor, u32::try_from(r.len()).unwrap()));
            cursor += r.len() as u64;
        }
        (buf, offsets)
    }

    #[test]
    fn test_in_memory_chunk_from_parts_reads_records() {
        let (buf, offsets) =
            build_segmented_buf_with_records(&[b"first", b"second-record", b"third"]);
        let data = Arc::new(PooledSegmentedBuf::unpooled(buf));
        let records = vec![
            (10u32, offsets[0].0, offsets[0].1),
            (20u32, offsets[1].0, offsets[1].1),
            (30u32, offsets[2].0, offsets[2].1),
        ];
        let chunk = InMemoryChunk::<u32>::from_parts(data, records);

        assert_eq!(chunk.len(), 3);
        assert!(!chunk.is_empty());
        assert_eq!(chunk.record_bytes(0), b"first");
        assert_eq!(chunk.record_bytes(1), b"second-record");
        assert_eq!(chunk.record_bytes(2), b"third");
        assert_eq!(chunk.key_at(0), &10);
        assert_eq!(chunk.key_at(1), &20);
        assert_eq!(chunk.key_at(2), &30);
    }

    #[test]
    fn test_in_memory_chunk_shared_arc_across_sibling_chunks() {
        // The whole point of the shared-buffer design: sibling chunks
        // drained from one buffer share one
        // Arc<SegmentedBuf>, so the data isn't duplicated and is freed
        // only when the last chunk drops.
        let (buf, offsets) = build_segmented_buf_with_records(&[b"alpha", b"beta", b"gamma"]);
        let data = Arc::new(PooledSegmentedBuf::unpooled(buf));
        let chunk_a = InMemoryChunk::<u32>::from_parts(
            Arc::clone(&data),
            vec![(1, offsets[0].0, offsets[0].1)],
        );
        let chunk_b = InMemoryChunk::<u32>::from_parts(
            Arc::clone(&data),
            vec![(2, offsets[1].0, offsets[1].1), (3, offsets[2].0, offsets[2].1)],
        );
        assert_eq!(Arc::strong_count(&data), 3, "data + 2 chunks share the Arc");
        assert_eq!(chunk_a.record_bytes(0), b"alpha");
        assert_eq!(chunk_b.record_bytes(0), b"beta");
        assert_eq!(chunk_b.record_bytes(1), b"gamma");

        drop(chunk_a);
        assert_eq!(Arc::strong_count(&data), 2);
        drop(chunk_b);
        assert_eq!(Arc::strong_count(&data), 1);
    }

    #[test]
    fn test_in_memory_chunk_empty_default() {
        let chunk = InMemoryChunk::<u32>::empty();
        assert_eq!(chunk.len(), 0);
        assert!(chunk.is_empty());
        // Default produces an empty chunk too.
        let chunk_default: InMemoryChunk<u32> = InMemoryChunk::default();
        assert!(chunk_default.is_empty());
    }

    #[test]
    #[allow(clippy::cast_possible_truncation, clippy::cast_possible_wrap)]
    fn test_drain_into_single_chunk_round_trips_record_bytes() {
        // End-to-end: insert records into a real RecordBuffer, sort,
        // drain into a single chunk, and verify that record_bytes(i)
        // returns the same bytes the original input held (offset +
        // HEADER_SIZE arithmetic must be correct).
        let nref = 4u32;
        let n: usize = 32;
        let mut buffer = RecordBuffer::with_capacity(n, n * 64, nref);

        let mut originals: Vec<Vec<u8>> = Vec::with_capacity(n);
        for i in 0..n {
            // Reverse position so the sort is non-trivial.
            let rec = make_coordinate_bam_record(0, (n - i) as i32);
            originals.push(rec.clone());
            buffer.push_coordinate(&rec).expect("push_coordinate should succeed");
        }

        buffer.par_sort();
        let chunk = buffer.drain_into_single_chunk();

        // Buffer's refs and data must both be empty after the drain.
        assert!(buffer.refs().is_empty(), "refs cleared after drain");
        assert!(buffer.is_empty());

        assert_eq!(chunk.len(), n);

        // The chunk contains the same byte multisets as the input. Use
        // a sorted compare since the input order was reversed.
        let mut chunk_bytes: Vec<Vec<u8>> =
            (0..chunk.len()).map(|i| chunk.record_bytes(i).to_vec()).collect();
        chunk_bytes.sort();
        originals.sort();
        assert_eq!(chunk_bytes, originals, "chunk records round-trip input bytes");
    }

    mod template_key32 {
        use super::*;

        #[test]
        fn template_key32_ord_is_lexicographic_over_lanes() {
            let a = TemplateKey32 { primary: 1, secondary: 1, opt: 1, name_hash_upper: 1 };
            let b = TemplateKey32 { primary: 1, secondary: 1, opt: 1, name_hash_upper: 2 };
            let c = TemplateKey32 { primary: 1, secondary: 1, opt: 2, name_hash_upper: 0 };
            let d = TemplateKey32 { primary: 1, secondary: 2, opt: 0, name_hash_upper: 0 };
            assert!(a < b && b < c && c < d);
        }

        #[test]
        fn template_key32_to_from_bytes_roundtrip() {
            let k = TemplateKey32 {
                primary: 0xDEAD_BEEF_CAFE_1234,
                secondary: 0xABCD_0001_0002_0003,
                opt: 0x0102_0304_0506_0708,
                name_hash_upper: 0xFFFF_DEAD_BEEF_0099,
            };
            assert_eq!(TemplateKey32::from_bytes(&k.to_bytes()), k);
        }

        #[test]
        fn template_key32_core_cmp_includes_opt_excludes_name_hash() {
            let a = TemplateKey32 { primary: 1, secondary: 1, opt: 1, name_hash_upper: 5 };
            let b = TemplateKey32 { primary: 1, secondary: 1, opt: 2, name_hash_upper: 0 };
            let c = TemplateKey32 { primary: 1, secondary: 1, opt: 1, name_hash_upper: 9 };
            assert_eq!(a.core_cmp(&b), std::cmp::Ordering::Less, "opt is a core lane");
            assert_eq!(a.core_cmp(&c), std::cmp::Ordering::Equal, "name_hash ignored in core_cmp");
        }
    }

    mod template_key24 {
        use super::*;

        #[test]
        fn template_key24_ord_is_lexicographic_over_lanes() {
            let a = TemplateKey24 { primary: 1, secondary: 5, name_hash_upper: 9 };
            let b = TemplateKey24 { primary: 1, secondary: 5, name_hash_upper: 10 };
            let c = TemplateKey24 { primary: 1, secondary: 6, name_hash_upper: 0 };
            let d = TemplateKey24 { primary: 2, secondary: 0, name_hash_upper: 0 };
            assert!(a < b, "name_hash breaks ties");
            assert!(b < c, "secondary dominates name_hash");
            assert!(c < d, "primary dominates all");
            assert_eq!(a.cmp(&a), std::cmp::Ordering::Equal);
        }

        #[test]
        fn template_key24_to_from_bytes_roundtrip() {
            let k = TemplateKey24 {
                primary: 0xDEAD_BEEF_CAFE_1234,
                secondary: 0xABCD_0001_0002_0003,
                name_hash_upper: 0xFFFF_DEAD_BEEF_0099,
            };
            assert_eq!(TemplateKey24::from_bytes(&k.to_bytes()), k);
        }

        #[test]
        fn template_key24_core_cmp_ignores_name_hash() {
            let a = TemplateKey24 { primary: 1, secondary: 2, name_hash_upper: 100 };
            let b = TemplateKey24 { primary: 1, secondary: 2, name_hash_upper: 200 };
            assert_eq!(a.core_cmp(&b), std::cmp::Ordering::Equal);
        }
    }

    mod from_full {
        use super::*;

        #[test]
        fn template_key24_from_full_drops_optional_lanes() {
            let full = TemplateKey40 {
                primary: 11,
                secondary: 22,
                cb_hash: 99,
                tertiary: 88,
                name_hash_upper: 33,
            };
            let lite = TemplateKey24::from_full(&full);
            assert_eq!(lite, TemplateKey24 { primary: 11, secondary: 22, name_hash_upper: 33 });
        }

        #[test]
        fn template_key32_from_full_cb_uses_cb_hash_as_opt() {
            let full = TemplateKey40 {
                primary: 1,
                secondary: 2,
                cb_hash: 7,
                tertiary: 0,
                name_hash_upper: 4,
            };
            let k = TemplateKey32::from_full_cb(&full);
            assert_eq!(k, TemplateKey32 { primary: 1, secondary: 2, opt: 7, name_hash_upper: 4 });
        }

        #[test]
        fn template_key32_from_full_tertiary_uses_tertiary_as_opt() {
            let full = TemplateKey40 {
                primary: 1,
                secondary: 2,
                cb_hash: 0,
                tertiary: 55,
                name_hash_upper: 4,
            };
            let k = TemplateKey32::from_full_tertiary(&full);
            assert_eq!(k, TemplateKey32 { primary: 1, secondary: 2, opt: 55, name_hash_upper: 4 });
        }

        #[test]
        fn narrow_ord_matches_full_when_dropped_lanes_constant() {
            let recs = [
                TemplateKey40 {
                    primary: 2,
                    secondary: 0,
                    cb_hash: 5,
                    tertiary: 5,
                    name_hash_upper: 0,
                },
                TemplateKey40 {
                    primary: 1,
                    secondary: 9,
                    cb_hash: 5,
                    tertiary: 5,
                    name_hash_upper: 1,
                },
                TemplateKey40 {
                    primary: 1,
                    secondary: 9,
                    cb_hash: 5,
                    tertiary: 5,
                    name_hash_upper: 0,
                },
                TemplateKey40 {
                    primary: 1,
                    secondary: 1,
                    cb_hash: 5,
                    tertiary: 5,
                    name_hash_upper: 9,
                },
            ];
            for a in &recs {
                for b in &recs {
                    assert_eq!(
                        TemplateKey24::from_full(a).cmp(&TemplateKey24::from_full(b)),
                        a.cmp(b),
                        "lite ordering must match full when cb/tertiary constant",
                    );
                }
            }
        }
    }

    mod proptest_msd {
        use super::*;
        use proptest::{prop_assert_eq, proptest};
        use std::collections::hash_map::DefaultHasher;
        use std::hash::{Hash, Hasher};

        fn make_ref(key: TemplateKey, offset: u64) -> TemplateRecordRef<TemplateKey> {
            TemplateRecordRef { key, offset, len: 10, padding: 0 }
        }

        fn hash_pair(a: u64, b: u64) -> u64 {
            let mut h = DefaultHasher::new();
            (a, b).hash(&mut h);
            h.finish()
        }

        proptest! {
            /// Oracle test: MSD hybrid sort must produce the same ordering as a
            /// reference sort-by-key on randomized inputs with heavy primary collisions.
            #[test]
            fn msd_sort_matches_reference(
                n_primaries in 1_usize..=4,
                seed in proptest::num::u64::ANY,
            ) {
                let primaries: Vec<u64> = (0..n_primaries)
                    .map(|i| hash_pair(seed, i as u64))
                    .collect();

                // Build 300+ refs (above RADIX_THRESHOLD) with random keys sharing primaries
                let n = 300;
                let mut refs: Vec<TemplateRecordRef<TemplateKey>> = Vec::with_capacity(n);
                for i in 0..n {
                    let h = hash_pair(seed, (i + n_primaries) as u64);
                    let primary = primaries[i % n_primaries];
                    let key = TemplateKey {
                        primary,
                        secondary: h,
                        cb_hash: h.wrapping_mul(2_654_435_761),
                        tertiary: h.wrapping_mul(40503),
                        name_hash_upper: h.rotate_left(17),
                    };
                    refs.push(make_ref(key, i as u64));
                }

                let mut expected = refs.clone();
                expected.sort_by_key(|a| a.key);

                radix_sort_template_refs(&mut refs);

                for i in 0..n {
                    prop_assert_eq!(
                        refs[i].key, expected[i].key,
                        "Mismatch at index {}: MSD key {:?} != reference {:?}",
                        i, refs[i].key, expected[i].key
                    );
                }
            }

            /// Oracle test with fully random keys (no forced primary collisions).
            #[test]
            fn msd_sort_matches_reference_random_keys(
                seed in proptest::num::u64::ANY,
            ) {
                let n = 500;
                let mut refs: Vec<TemplateRecordRef<TemplateKey>> = Vec::with_capacity(n);
                for i in 0..n {
                    let h = hash_pair(seed, i as u64);
                    let key = TemplateKey {
                        primary: h,
                        secondary: h.wrapping_mul(6_364_136_223_846_793_005),
                        cb_hash: h.wrapping_mul(2_654_435_761),
                        tertiary: h.wrapping_mul(40503),
                        name_hash_upper: h.rotate_left(17),
                    };
                    refs.push(make_ref(key, i as u64));
                }

                let mut expected = refs.clone();
                expected.sort_by_key(|a| a.key);

                radix_sort_template_refs(&mut refs);

                for i in 0..n {
                    prop_assert_eq!(
                        refs[i].key, expected[i].key,
                        "Mismatch at index {}: MSD key {:?} != reference {:?}",
                        i, refs[i].key, expected[i].key
                    );
                }
            }
        }
    }

    mod sort_into_records {
        use super::*;
        use proptest::prelude::*;

        /// `n` refs over a tiny key space (heavy ties), unique offsets.
        fn refs(n: usize, seed: u64) -> Vec<TemplateRecordRef<TemplateKey24>> {
            let mut x = seed | 1;
            (0..n)
                .map(|i| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    let key = TemplateKey24 {
                        primary: x % 8,
                        secondary: (x >> 8) % 4,
                        name_hash_upper: (x >> 16) % 4,
                    };
                    TemplateRecordRef {
                        key,
                        offset: i as u64 * 16,
                        len: u32::try_from(i % 97).unwrap(),
                        padding: 0,
                    }
                })
                .collect()
        }

        fn records(refs: &[TemplateRecordRef<TemplateKey24>]) -> Vec<(TemplateKey24, u64, u32)> {
            refs.iter().map(|r| (r.key, r.offset, r.len)).collect()
        }

        proptest! {
            #![proptest_config(ProptestConfig::with_cases(12))]
            /// The fused seal (radix, then a heap merge straight into tuples) is a
            /// stable sort by key — against std's stable sort (ties by offset,
            /// which is input order) and against the pre-fusion path — on both
            /// sides of the parallel threshold, at one and four sort threads in a
            /// four-thread pool.
            #[test]
            fn sort_template_refs_into_records_equals_a_stable_sort(
                n in prop_oneof![
                    0usize..2_000,
                    (crate::ref_sort::PARALLEL_SORT_THRESHOLD - 64)
                        ..(crate::ref_sort::PARALLEL_SORT_THRESHOLD + 64),
                ],
                seed in any::<u64>(),
                sort_threads in prop_oneof![Just(1usize), Just(4usize)],
            ) {
                let input = refs(n, seed);
                let mut std_sorted = input.clone();
                std_sorted.sort_by_key(|r| (r.key, r.offset));
                let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
                let got =
                    pool.install(|| sort_template_refs_into_records(input.clone(), sort_threads));
                let old = pool.install(|| {
                    sort_template_refs_then_collect_for_test(input.clone(), sort_threads)
                });
                prop_assert!(got == records(&std_sorted), "fused seal is not std's stable sort");
                prop_assert!(got == old, "fused seal differs from the pre-fusion path");
            }
        }

        /// A serial seal converts the refs into the chunk's tuples in place:
        /// the tuples live in the refs' allocation, so a sealed run holds no
        /// second run-sized buffer.
        #[test]
        fn serial_seal_reuses_the_refs_allocation() {
            let input = refs(1_000, 7);
            assert!(!crate::ref_sort::radix_sorts_in_parallel(input.len(), 1));
            let at = input.as_ptr().cast::<u8>();
            let got = sort_template_refs_into_records(input, 1);
            assert_eq!(got.len(), 1_000);
            assert!(std::ptr::eq(got.as_ptr().cast::<u8>(), at), "the tuples reuse the refs");
        }

        /// Pieces are exactly sized: together they hold the run's refs once.
        #[test]
        fn pieces_are_exactly_sized() {
            let input = refs(1_003, 11);
            let mut big = Vec::with_capacity(4 * input.len());
            big.extend_from_slice(&input);
            let pieces = sort_template_refs_into_pieces(big, 4);
            assert_eq!(pieces.iter().map(Vec::len).collect::<Vec<_>>(), [251, 251, 251, 250]);
            for piece in &pieces {
                assert_eq!(piece.capacity(), piece.len(), "a piece holds no spare capacity");
            }
        }
    }

    /// One end of a pair as `TemplateKey::new` takes it: (tid, pos, reverse).
    type KeyEnd = (i32, i32, bool);

    /// The rest of `TemplateKey::new`'s fields: (CB hash, library, MI, name hash, is-upper).
    type KeyRest = (u64, u32, (u64, bool), u64, bool);

    /// Every lane of `TemplateKey::new` under `TidLayout::Narrow` is pinned, for tids past
    /// `TidLayout::NARROW_MAX_REFS` too.
    #[rstest::rstest]
    #[case::all_zero(
        (0, 0, false), (0, 0, false), (0, 0, (0, true), 0, false),
        (0x0001_0001_8000_0000, 0x8000_0000_0003_0000, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0000, 0x0000_0000_0000_0000)
    )]
    #[case::same_contig_forward_first(
        (0, 100, false), (0, 250, true), (0, 0, (0, true), 7, false),
        (0x0001_0001_8000_0064, 0x8000_00fa_0002_0000, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0000, 0x0000_0000_0000_000e)
    )]
    #[case::same_contig_reverse_first(
        (0, 100, true), (0, 250, false), (0, 1, (0, true), 7, true),
        (0x0001_0001_8000_0064, 0x8000_00fa_0001_0001, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0000, 0x0000_0000_0000_000f)
    )]
    #[case::cross_contig_with_mi(
        (1, 5_000, false), (2, 6_000, true), (0, 0, (5, true), 11, false),
        (0x0002_0003_8000_1388, 0x8000_1770_0002_0000, 0x0000_0000_0000_0000,
         0x0000_0000_0000_000a, 0x0000_0000_0000_0016)
    )]
    #[case::cross_contig_swapped(
        (2, 6_000, true), (1, 5_000, false), (0, 0, (5, false), 11, true),
        (0x0003_0002_8000_1770, 0x8000_1388_0001_0000, 0x0000_0000_0000_0000,
         0x0000_0000_0000_000b, 0x0000_0000_0000_0017)
    )]
    #[case::first_slot_lower(
        (-1, 1_234, false), (3, 4_321, false), (0, 0, (0, true), 13, false),
        (0x0000_0004_8000_04d2, 0x8000_10e1_0003_0000, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0000, 0x0000_0000_0000_001a)
    )]
    #[case::first_slot_both(
        (-1, 1_234, true), (-1, 4_321, true), (99, 2, (1, true), 13, true),
        (0x0000_0000_8000_04d2, 0x8000_10e1_0000_0002, 0x0000_0000_0000_0063,
         0x0000_0000_0000_0002, 0x0000_0000_0000_001b)
    )]
    #[case::unmapped_mate_sentinel(
        (3, 77, false), (i32::MAX, i32::MAX, false), (0, 0, (0, true), 17, true),
        (0x0004_ffff_8000_004d, 0xffff_ffff_0003_0000, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0000, 0x0000_0000_0000_0023)
    )]
    #[case::tid_65_533_both(
        (65_533, 1, false), (65_533, 2, false), (0, 0, (0, true), 19, false),
        (0xfffe_fffe_8000_0001, 0x8000_0002_0003_0000, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0000, 0x0000_0000_0000_0026)
    )]
    #[case::tid_65_533_lower(
        (65_533, 9_999, true), (0, 0, false), (0, 3, (2, true), 23, false),
        (0xfffe_0001_8000_270f, 0x8000_0000_0001_0003, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0004, 0x0000_0000_0000_002e)
    )]
    #[case::tid_65_533_upper(
        (0, 9_999, false), (65_533, 1, true), (0, 3, (2, false), 23, true),
        (0x0001_fffe_8000_270f, 0x8000_0001_0002_0003, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0005, 0x0000_0000_0000_002f)
    )]
    #[case::negative_pos_with_cb(
        (32_767, -5, false), (32_768, 10, true), (0xDEAD_BEEF, 0, (0, true), 29, false),
        (0x8000_8001_7fff_fffb, 0x8000_000a_0002_0000, 0x0000_0000_dead_beef,
         0x0000_0000_0000_0000, 0x0000_0000_0000_003a)
    )]
    #[case::negative_pos_swapped(
        (32_768, -100, true), (32_767, -1, false), (0xDEAD_BEEF, 7, (0, true), 29, true),
        (0x8001_8000_7fff_ff9c, 0x7fff_ffff_0001_0007, 0x0000_0000_dead_beef,
         0x0000_0000_0000_0000, 0x0000_0000_0000_003b)
    )]
    #[case::near_max_pos(
        (10, i32::MAX - 1, false), (10, i32::MAX - 1, true), (0, 0, (42, true), 31, false),
        (0x000b_000b_ffff_fffe, 0xffff_fffe_0002_0000, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0054, 0x0000_0000_0000_003e)
    )]
    #[case::max_cb_and_library(
        (10, 0, true), (11, 0, true), (u64::MAX, 0xFFFF, (0, true), 37, false),
        (0x000b_000c_8000_0000, 0x8000_0000_0000_ffff, 0xffff_ffff_ffff_ffff,
         0x0000_0000_0000_0000, 0x0000_0000_0000_004a)
    )]
    #[case::max_mi_and_library(
        (100, 1_000_000, false), (200, 2_000_000, false),
        (1, 65_535, (TemplateKey::MAX_MI_VALUE, true), 41, true),
        (0x0065_00c9_800f_4240, 0x801e_8480_0003_ffff, 0x0000_0000_0000_0001,
         0x7fff_ffff_ffff_fffe, 0x0000_0000_0000_0053)
    )]
    #[case::large_positions_swapped(
        (200, 2_000_000, true), (100, 1_000_000, true), (2, 1, (3, false), 43, false),
        (0x00c9_0065_801e_8480, 0x800f_4240_0000_0001, 0x0000_0000_0000_0002,
         0x0000_0000_0000_0007, 0x0000_0000_0000_0056)
    )]
    #[case::unmapped_mate_with_mi(
        (5, 500, false), (i32::MAX, i32::MAX, false), (0, 0, (9, false), 47, true),
        (0x0006_ffff_8000_01f4, 0xffff_ffff_0003_0000, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0013, 0x0000_0000_0000_005f)
    )]
    #[case::max_name_hash(
        (1_000, 123_456, true), (1_000, 123_456, false), (0, 4, (0, true), u64::MAX >> 1, false),
        (0x03e9_03e9_8001_e240, 0x8001_e240_0001_0004, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0000, 0xffff_ffff_ffff_fffe)
    )]
    #[case::first_slot_at_zero(
        (-1, 0, false), (0, 0, false), (0, 0, (0, true), 53, true),
        (0x0000_0001_8000_0000, 0x8000_0000_0003_0000, 0x0000_0000_0000_0000,
         0x0000_0000_0000_0000, 0x0000_0000_0000_006b)
    )]
    fn narrow_key_lanes(
        #[case] end1: KeyEnd,
        #[case] end2: KeyEnd,
        #[case] rest: KeyRest,
        #[case] expected: (u64, u64, u64, u64, u64),
    ) {
        let (tid1, pos1, neg1) = end1;
        let (tid2, pos2, neg2) = end2;
        let (cb_hash, library, mi, name_hash, is_upper) = rest;
        let k = TemplateKey::new(
            TidLayout::Narrow,
            tid1,
            pos1,
            neg1,
            tid2,
            pos2,
            neg2,
            cb_hash,
            library,
            mi,
            name_hash,
            is_upper,
        );
        assert_eq!((k.primary, k.secondary, k.cb_hash, k.tertiary, k.name_hash_upper), expected);
    }

    /// The block a key places a template in on its contig (see [`TemplateKeyForm`]).
    #[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
    enum Block {
        First,
        CrossFirst,
        Pair,
        Carried,
        Tail,
    }

    /// The order a key must give a template: (contig, block, then the block's fields:
    /// the other tid, pos1, pos2, !neg1, !neg2, library), then a unique index that is also its name
    /// hash.
    type BlockOrder = (i32, Block, i32, i32, i32, bool, bool, u32, u64);

    /// Every form, over tids at both ends of `tids`, positions at the extremes, both strands and
    /// libraries: keys sort exactly as (contig, block, other tid, pos1, pos2, strands, library).
    #[rstest::rstest]
    #[case::narrow(TidLayout::Narrow, &[0, 1, 2, 8_191, 16_381, 16_382])]
    #[case::wide(
        TidLayout::Wide, &[0, 1, 16_382, 16_383, 65_534, 70_000, i32::MAX - 2, i32::MAX - 1],
    )]
    fn forms_sort_in_contig_blocks(#[case] layout: TidLayout, #[case] tids: &[i32]) {
        let positions = [i32::MIN, -7, 0, 5, i32::MAX - 1, i32::MAX];
        let mut keyed: Vec<(BlockOrder, TemplateKey)> = Vec::new();
        let mut push = |form: TemplateKeyForm,
                        tid1: i32,
                        pos1: i32,
                        neg1: bool,
                        tid2: i32,
                        pos2: i32,
                        neg2: bool,
                        library: u32| {
            let i = keyed.len() as u64;
            let order = match form {
                TemplateKeyForm::First => (tid1, Block::First, 0, pos1, pos2, !neg1, !neg2),
                TemplateKeyForm::CrossFirst => {
                    (tid1, Block::CrossFirst, tid2, pos1, pos2, !neg1, !neg2)
                }
                TemplateKeyForm::Carried => (tid2, Block::Carried, tid1, pos1, pos2, !neg1, !neg2),
                TemplateKeyForm::Plain if tid2 == i32::MAX => {
                    (tid1, Block::Tail, 0, pos1, pos2, !neg1, !neg2)
                }
                TemplateKeyForm::Plain => (tid1, Block::Pair, tid2, pos1, pos2, !neg1, !neg2),
            };
            let key = TemplateKey::with_form(
                form,
                layout,
                tid1,
                pos1,
                neg1,
                tid2,
                pos2,
                neg2,
                0,
                library,
                (0, true),
                i,
                false,
            );
            let (a, b, c, d, e, f, g) = order;
            keyed.push(((a, b, c, d, e, f, g, library, i), key));
        };
        for &tid1 in tids {
            for &pos1 in &positions {
                for strands in 0..4u8 {
                    let (neg1, neg2) = (strands & 1 != 0, strands & 2 != 0);
                    for library in [0, 0xFFFF] {
                        push(TemplateKeyForm::First, tid1, pos1, neg1, -1, 0, false, library);
                        let tail = i32::MAX;
                        push(TemplateKeyForm::Plain, tid1, pos1, neg1, tail, tail, false, library);
                        for &tid2 in tids.iter().filter(|&&t| t >= tid1) {
                            for &pos2 in &positions {
                                let forms: &[TemplateKeyForm] = if tid2 == tid1 {
                                    &[TemplateKeyForm::Plain]
                                } else {
                                    &[
                                        TemplateKeyForm::Plain,
                                        TemplateKeyForm::CrossFirst,
                                        TemplateKeyForm::Carried,
                                    ]
                                };
                                for &form in forms {
                                    push(form, tid1, pos1, neg1, tid2, pos2, neg2, library);
                                }
                            }
                        }
                    }
                }
            }
        }
        let mut by_order: Vec<u64> = {
            let mut v: Vec<_> = keyed.iter().map(|(o, _)| *o).collect();
            v.sort_unstable();
            v.iter().map(|o| o.8).collect()
        };
        let mut by_key: Vec<(TemplateKey, u64)> = keyed.iter().map(|(o, k)| (*k, o.8)).collect();
        let unmapped = keyed.len() as u64;
        by_order.push(unmapped);
        by_key.push((TemplateKey::unmapped(layout, unmapped, 0, 0, (0, true), false), unmapped));
        by_key.sort_unstable();
        let by_key: Vec<u64> = by_key.into_iter().map(|(_, i)| i).collect();
        assert_eq!(by_key.len(), by_order.len());
        let first_diff = by_key.iter().zip(&by_order).position(|(a, b)| a != b);
        assert_eq!(first_diff, None, "keys order differently from the block order");
    }

    /// `TemplateKeyForm::Plain` is exactly `TemplateKey::new`, and the wide "first" form is too.
    #[rstest::rstest]
    fn plain_form_is_new(#[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout) {
        for (tid2, pos2) in [(4, 900), (i32::MAX, i32::MAX), (-1, 0)] {
            let new = TemplateKey::new(
                layout,
                3,
                100,
                true,
                tid2,
                pos2,
                false,
                7,
                2,
                (5, true),
                11,
                true,
            );
            let plain = TemplateKey::with_form(
                TemplateKeyForm::Plain,
                layout,
                3,
                100,
                true,
                tid2,
                pos2,
                false,
                7,
                2,
                (5, true),
                11,
                true,
            );
            assert_eq!(plain, new);
        }
        let wide_first = |form| {
            TemplateKey::with_form(
                form,
                TidLayout::Wide,
                3,
                100,
                true,
                -1,
                0,
                false,
                7,
                2,
                (5, true),
                11,
                true,
            )
        };
        assert_eq!(wide_first(TemplateKeyForm::First), wide_first(TemplateKeyForm::Plain));
    }

    /// The narrow lanes of each form, pinned.
    #[rstest::rstest]
    #[case::first(
        TemplateKeyForm::First, (2, 100, true), (-1, 0, false),
        (0x0003_0000_0002_0000, 0x0192_0000_0001_0005)
    )]
    #[case::cross_first_to_last_narrow_contig(
        TemplateKeyForm::CrossFirst, (2, 100, false), (16_382, 900, true),
        (0x0003_0000_fffe_0000, 0x0192_0000_0e12_0005)
    )]
    #[case::carried_to_last_narrow_contig(
        TemplateKeyForm::Carried, (3, 100, false), (16_382, 900, true),
        (0x3fff_4003_8000_0064, 0x8000_0384_0002_0005)
    )]
    fn narrow_form_lanes(
        #[case] form: TemplateKeyForm,
        #[case] lower: (i32, i32, bool),
        #[case] far: (i32, i32, bool),
        #[case] expected: (u64, u64),
    ) {
        let k = TemplateKey::with_form(
            form,
            TidLayout::Narrow,
            lower.0,
            lower.1,
            lower.2,
            far.0,
            far.1,
            far.2,
            0,
            5,
            (0, true),
            0,
            false,
        );
        assert_eq!((k.primary, k.secondary), expected);
    }

    /// The layout a header's reference count selects, at and around the narrow limit.
    #[rstest::rstest]
    #[case::empty(0, TidLayout::Narrow)]
    #[case::at_narrow_max(TidLayout::NARROW_MAX_REFS, TidLayout::Narrow)]
    #[case::one_past_narrow_max(TidLayout::NARROW_MAX_REFS + 1, TidLayout::Wide)]
    #[case::seventy_thousand(70_000, TidLayout::Wide)]
    fn layout_for_refs(#[case] n_refs: usize, #[case] expected: TidLayout) {
        assert_eq!(TidLayout::for_refs(n_refs), expected);
    }

    /// Tied coordinate lanes leave each suffix field independently observable.
    #[rstest::rstest]
    #[case::library((1, 0, 0, true, 0, false), (2, 0, 0, true, 0, false))]
    #[case::barcode((0, 1 << 18, 0, true, 0, false), (0, 2 << 18, 0, true, 0, false))]
    #[case::molecule_id((0, 0, 1, true, 0, false), (0, 0, 2, true, 0, false))]
    #[case::molecule_strand((0, 0, 0, true, 0, false), (0, 0, 0, false, 0, false))]
    #[case::name((0, 0, 0, true, 1, false), (0, 0, 0, true, 2, false))]
    #[case::mate_order((0, 0, 0, true, 0, false), (0, 0, 0, true, 0, true))]
    fn tied_coordinates_order_by_suffix(
        #[case] lower: (u32, u64, u64, bool, u64, bool),
        #[case] upper: (u32, u64, u64, bool, u64, bool),
        #[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout,
    ) {
        let key = |(lib, cb, mi, is_a, name, upper)| {
            TemplateKey::new(layout, 2, 100, false, 3, 200, true, cb, lib, (mi, is_a), name, upper)
        };
        assert!(key(lower) < key(upper));
    }

    #[rstest::rstest]
    #[case::narrow_retains_low_bits(TidLayout::Narrow, std::cmp::Ordering::Less)]
    #[case::wide_discards_low_bits(TidLayout::Wide, std::cmp::Ordering::Equal)]
    fn barcode_low_bits_follow_layout(
        #[case] layout: TidLayout,
        #[case] expected: std::cmp::Ordering,
    ) {
        let key =
            |cb| TemplateKey::new(layout, 2, 100, false, 3, 200, true, cb, 0, (0, true), 0, false);
        assert_eq!(key(1 << 18).cmp(&key((1 << 18) | ((1 << 18) - 1))), expected);
    }

    /// The fields a wide key orders by, in order: tid1, tid2, pos1, pos2, !neg1, !neg2,
    /// library, CB hash, MI value, !MI is-A, name hash, is-upper.
    type WideFields = (i32, i32, i32, i32, bool, bool, u32, u64, u64, bool, u64, bool);

    /// Wide keys order exactly like (tid1, tid2, pos1, pos2, strands, library, CB, MI, name,
    /// upper) with full `i32` tids, reverse strands first; tid2 -1 (the "first" slot) sorts
    /// below contig 0 and `i32::MAX` (the unmapped-mate sentinel) above every contig, and a
    /// fully unmapped key after every mapped one. (A tid1 of -1, which no record is keyed with,
    /// shares contig 0's lane.)
    #[test]
    fn wide_keys_order_like_full_tids() {
        let tids = [-1, 0, 1, 16_382, 16_383, 65_534, 65_535, 70_000, i32::MAX - 1, i32::MAX];
        let positions = [-7, 0, 5, i32::MAX - 1, i32::MAX];
        let mut fields = Vec::new();
        let mut i = 0u64;
        for &tid1 in &tids[1..] {
            for &tid2 in &tids {
                for &pos1 in &positions {
                    for &pos2 in &positions {
                        for strands in 0..4u8 {
                            i += 1;
                            let neg1 = strands & 1 != 0;
                            let neg2 = strands & 2 != 0;
                            let library = u32::try_from(i % 3).expect("small");
                            // Hashes differ in their top bits, which the wide lane keeps.
                            let cb = (i % 5) << 40;
                            let mi = (i % 7, i.is_multiple_of(2));
                            let name = i % 11;
                            let upper = i.is_multiple_of(13);
                            fields.push((
                                tid1, tid2, pos1, pos2, !neg1, !neg2, library, cb, mi.0, !mi.1,
                                name, upper,
                            ));
                        }
                    }
                }
            }
        }
        let key = |f: &WideFields| {
            TemplateKey::new(
                TidLayout::Wide,
                f.0,
                f.2,
                !f.4,
                f.1,
                f.3,
                !f.5,
                f.7,
                f.6,
                (f.8, !f.9),
                f.10,
                f.11,
            )
        };
        let mut by_fields = fields.clone();
        by_fields.sort_unstable();
        let mut by_key = fields;
        by_key.sort_by_key(|f| key(f));
        assert_eq!(by_key, by_fields);

        // A mapped record's own tid is never the unmapped-mate sentinel.
        let last_mapped =
            by_fields.iter().filter(|f| f.0 != i32::MAX).map(key).max().expect("non-empty");
        let unmapped = TemplateKey::unmapped(TidLayout::Wide, 0, 0, 0, (0, true), false);
        assert!(unmapped > last_mapped, "a fully unmapped key sorts after every mapped key");
    }
}

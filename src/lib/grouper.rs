//! Grouper implementations for the 9-step pipeline.
//!
//! Each grouper is responsible for grouping decoded BAM records according
//! to command-specific rules and emitting complete groups for processing.
//!
//! Note: BAM record parsing is handled by the Decode step in the pipeline.
//! Groupers receive pre-decoded raw-byte records.

use std::cmp::Ordering;
use std::collections::VecDeque;
use std::io;

use ahash::{AHashMap, AHashSet};
use noodles::sam::alignment::RecordBuf;

use crate::batch_weight::BatchWeight;
use crate::pipeline::chains::commands::dedup_order::OrderKeys;
use crate::template::{Template, TemplateBatch};
use fgumi_bam_io::{DecodedRecord, Grouper, MemoryEstimate};
use fgumi_metrics::TemplateFilterCounts;
use fgumi_raw_bam;
use fgumi_raw_bam::{RawRecord, raw_record_to_record_buf};
use fgumi_sort::{LibraryLookup, TemplateKey, TidLayout, cb_hasher, extract_template_key_inline};

// ============================================================================
// BatchWeight Implementations
// ============================================================================

/// Single records have weight 1 (for batch_size-like behavior).
impl BatchWeight for RecordBuf {
    fn batch_weight(&self) -> usize {
        1
    }
}

/// Raw byte records have weight 1 (for batch_size-like behavior).
impl BatchWeight for Vec<u8> {
    fn batch_weight(&self) -> usize {
        1
    }
}

/// [`RawRecord`] has weight 1 (same semantics as the `Vec<u8>` impl above).
impl BatchWeight for RawRecord {
    fn batch_weight(&self) -> usize {
        1
    }
}

// `impl MemoryEstimate for RawRecord` is provided by fgumi_bam_io::mem_estimate.

/// Template batches have weight equal to the number of templates.
impl BatchWeight for TemplateBatch {
    fn batch_weight(&self) -> usize {
        self.len()
    }
}

// ============================================================================
// SingleRecordGrouper
// ============================================================================

/// A grouper that emits each record as its own "group" (decoded to `RecordBuf`).
///
/// Used by pass-through pipeline tests. Production filter/clip/correct commands
/// use [`SingleRawRecordGrouper`] instead to avoid noodles decode/encode.
///
/// Construction requires a real `Header` via [`Self::with_header`] — there is no
/// `new()`/`Default` because decoding mapped records against an empty default
/// header silently corrupts reference-sequence IDs.
pub struct SingleRecordGrouper {
    header: noodles::sam::Header,
}

impl SingleRecordGrouper {
    /// Create a single-record grouper that decodes against `header`. Required
    /// when records are mapped so reference-sequence IDs resolve correctly.
    #[must_use]
    pub fn with_header(header: noodles::sam::Header) -> Self {
        Self { header }
    }
}

impl Grouper for SingleRecordGrouper {
    type Group = RecordBuf;

    fn add_records(&mut self, records: Vec<DecodedRecord>) -> io::Result<Vec<Self::Group>> {
        records
            .into_iter()
            .map(|d| {
                raw_record_to_record_buf(&d.into_raw_bytes(), &self.header)
                    .map_err(io::Error::other)
            })
            .collect()
    }

    fn finish(&mut self) -> io::Result<Option<Self::Group>> {
        // No state to flush - records are passed through immediately
        Ok(None)
    }

    fn has_pending(&self) -> bool {
        // Never has pending state
        false
    }
}

// ============================================================================
// SingleRawRecordGrouper
// ============================================================================

/// A grouper that emits each raw-byte record as its own "group".
///
/// Used by commands that process records independently using raw bytes
/// (e.g., filter with raw-byte pipeline).
#[derive(Default)]
pub struct SingleRawRecordGrouper;

impl SingleRawRecordGrouper {
    /// Create a new single raw record grouper.
    #[must_use]
    pub fn new() -> Self {
        Self
    }
}

impl Grouper for SingleRawRecordGrouper {
    type Group = RawRecord;

    fn add_records(&mut self, records: Vec<DecodedRecord>) -> io::Result<Vec<Self::Group>> {
        Ok(records.into_iter().map(DecodedRecord::into_raw_bytes).collect())
    }

    fn finish(&mut self) -> io::Result<Option<Self::Group>> {
        Ok(None)
    }

    fn has_pending(&self) -> bool {
        false
    }
}

// ============================================================================
// TemplateGrouper
// ============================================================================

/// A Grouper that batches BAM records into Templates by QNAME.
///
/// Input BAM must be query-name sorted or grouped by QNAME.
/// Records with the same QNAME are grouped into a [`Template`], then
/// templates are batched for efficient parallel processing.
///
/// # Example
///
/// ```ignore
/// use fgumi_lib::grouper::TemplateGrouper;
///
/// let grouper = TemplateGrouper::new(1000); // 1000 templates per batch
/// // Batches templates for efficient parallel processing.
/// ```
pub struct TemplateGrouper {
    /// Number of templates per batch.
    batch_size: usize,
    /// Current template name being accumulated.
    current_name: Option<Vec<u8>>,
    /// Hash of current template name (for fast comparison).
    current_name_hash: Option<u64>,
    /// Raw records for the current template being built.
    current_raw_records: Vec<RawRecord>,
    /// Completed templates waiting to be batched.
    pending_templates: VecDeque<Template>,
}

impl TemplateGrouper {
    /// Create a new [`TemplateGrouper`].
    ///
    /// # Arguments
    /// * `batch_size` - Number of templates per batch (e.g., 1000)
    #[must_use]
    pub fn new(batch_size: usize) -> Self {
        Self {
            batch_size: batch_size.max(1),
            current_name: None,
            current_name_hash: None,
            current_raw_records: Vec::new(),
            pending_templates: VecDeque::new(),
        }
    }

    /// Flush current template to pending queue if non-empty.
    fn flush_current_template(&mut self) -> io::Result<()> {
        if !self.current_raw_records.is_empty() {
            let template = Template::from_records(std::mem::take(&mut self.current_raw_records))
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            self.pending_templates.push_back(template);
            self.current_name = None;
            self.current_name_hash = None;
        }
        Ok(())
    }

    /// Collect completed batches from pending templates.
    fn collect_batches(&mut self) -> Vec<TemplateBatch> {
        let mut batches = Vec::new();

        while self.pending_templates.len() >= self.batch_size {
            let mut batch = Vec::with_capacity(self.batch_size);
            for _ in 0..self.batch_size {
                if let Some(template) = self.pending_templates.pop_front() {
                    batch.push(template);
                }
            }
            batches.push(batch);
        }

        batches
    }
}

impl Grouper for TemplateGrouper {
    type Group = TemplateBatch;

    fn add_records(&mut self, records: Vec<DecodedRecord>) -> io::Result<Vec<Self::Group>> {
        // Group records by QNAME: use name_hash as a fast pre-check, then confirm
        // the QNAME bytes match to defend against hash collisions merging unrelated
        // records into the same template.
        for decoded in records {
            let name_hash = decoded.key.name_hash;
            let raw = decoded.into_raw_bytes();
            let read_name = fgumi_raw_bam::read_name(&raw);
            let same_template = match (self.current_name_hash, self.current_name.as_deref()) {
                (Some(h), Some(name)) => h == name_hash && name == read_name,
                _ => false,
            };
            if same_template {
                self.current_raw_records.push(raw);
            } else {
                self.flush_current_template()?;
                self.current_name = Some(read_name.to_vec());
                self.current_name_hash = Some(name_hash);
                self.current_raw_records.push(raw);
            }
        }

        // Return any completed batches
        Ok(self.collect_batches())
    }

    fn finish(&mut self) -> io::Result<Option<Self::Group>> {
        // Flush any remaining template
        self.flush_current_template()?;

        // Return remaining templates as a final batch (may be < batch_size)
        if self.pending_templates.is_empty() {
            return Ok(None);
        }

        let mut batch = Vec::with_capacity(self.pending_templates.len());
        while let Some(template) = self.pending_templates.pop_front() {
            batch.push(template);
        }
        Ok(Some(batch))
    }

    fn has_pending(&self) -> bool {
        self.current_name.is_some()
            || !self.pending_templates.is_empty()
            || !self.current_raw_records.is_empty()
    }
}

use fgumi_bam_io::GroupKey;

impl MemoryEstimate for ProcessedPositionGroup {
    fn estimate_heap_size(&self) -> usize {
        // templates: Vec<Template>
        let templates_size: usize =
            self.templates.iter().map(MemoryEstimate::estimate_heap_size).sum();
        let templates_vec_overhead = self.templates.capacity() * std::mem::size_of::<Template>();

        // family_sizes: AHashMap<usize, u64>
        // Each entry is ~24 bytes (key + value + overhead)
        let family_sizes_size = self.family_sizes.len() * 24;

        // filter_counts: TemplateFilterCounts is entirely inline (u64 fields + arrays)
        // Just a small struct overhead

        // windows: the `--realign-window` segment map (absent without the flag)
        let windows_size = self
            .windows
            .as_ref()
            .map_or(0, crate::realign::window_group::SegmentWindows::estimate_heap_size);

        templates_size + templates_vec_overhead + family_sizes_size + windows_size
    }
}

/// Result of processing a position group through UMI assignment.
#[derive(Debug)]
pub struct ProcessedPositionGroup {
    /// Templates with MI tags assigned, sorted by MI then name.
    /// `Template.mi` contains local IDs (0, 1, 2, ...) - the serialize step adds a global offset.
    pub templates: Vec<Template>,
    /// Family size counts for this position group.
    pub family_sizes: ahash::AHashMap<usize, u64>,
    /// Filter counts for this position group (thread-local, merged later).
    pub filter_counts: TemplateFilterCounts,
    /// Total input records processed (for progress tracking).
    pub input_record_count: u64,
    /// Number of distinct numeric molecule IDs assigned in this group (i.e., the
    /// size of the block the serialize step must reserve from the global MI
    /// counter). Equals `max(MoleculeId::id()) + 1` across assigned templates,
    /// or `0` when no templates have an assigned MI. This can be strictly less
    /// than `templates.len()` because templates in the same UMI family share
    /// a `MoleculeId`, and because `PairedA(id)` / `PairedB(id)` share the same
    /// numeric `id`. Using this value for the block size (rather than the
    /// template count) ensures the emitted MI tag integers are consecutive
    /// `0..N-1`, matching fgbio's `GroupReadsByUmi`.
    pub distinct_mi_count: u64,
    /// The first global molecule id reserved for this group's molecules when it was read, if one
    /// was (the half-mapped join reserves ids in input order); otherwise the molecule-id step
    /// reserves `distinct_mi_count` ids from its counter in output order.
    pub(crate) mi_base: Option<u64>,
    /// Per-segment realign windows (`group --realign-window`), keyed by the
    /// `MoleculeId` ids currently held in `templates`; `None` when the flag is off.
    pub(crate) windows: Option<crate::realign::window_group::SegmentWindows>,
    /// Set when the group will be written from template-coordinate input and its
    /// records may have different sort keys (`MI` aside): serializing then orders
    /// them with these keys.
    pub(crate) order_keys: Option<std::sync::Arc<OrderKeys>>,
    /// [`RawPositionGroup::gathered`]: serializing then orders the group's records
    /// together with those of the group before it.
    pub(crate) gathered: bool,
}

// ============================================================================
// RawPositionGroup + RecordPositionGrouper
// ============================================================================

/// Position key tuple returned by [`GroupKey::position_key`].
type PositionKeyTuple = (i32, i32, u8, i32, i32, u8, u16, u64);

/// A position group containing decoded records at the same genomic position.
///
/// Contains raw [`DecodedRecord`]s rather than built [`Template`]s. Template
/// construction is deferred to the parallel Process step via
/// [`build_templates_from_records`].
///
/// Used by [`RecordPositionGrouper`] which requires MC tags so that each record's
/// pre-computed [`GroupKey`] contains the complete paired position.
#[derive(Debug)]
pub struct RawPositionGroup {
    /// The position key for this group (from the first record's `GroupKey`).
    pub group_key: GroupKey,
    /// Raw decoded records at this position (not yet grouped into Templates).
    pub records: Vec<DecodedRecord>,
    /// Whether the records of this group and of the one before it can interleave in sort order,
    /// because both were gathered from a position with reads of a library named `unknown` and
    /// reads of none. See [`RecordPositionGrouper::gather_unknown_library`].
    pub(crate) gathered: bool,
}

impl BatchWeight for RawPositionGroup {
    fn batch_weight(&self) -> usize {
        // Estimate ~2 records per template for paired-end data
        self.records.len().div_ceil(2)
    }
}

impl MemoryEstimate for RawPositionGroup {
    fn estimate_heap_size(&self) -> usize {
        let records_size: usize = self.records.iter().map(MemoryEstimate::estimate_heap_size).sum();
        let records_vec_overhead = self.records.capacity() * std::mem::size_of::<DecodedRecord>();
        records_size + records_vec_overhead
    }
}

/// Inline, opt-in verifier that the records fed to a [`RecordPositionGrouper`]
/// arrive in strict template-coordinate sort order.
///
/// This is the `--verify` gate for `fgumi group` and `fgumi dedup`. It reuses the
/// **exact** template-coordinate key `fgumi sort --order template-coordinate`
/// emits ([`extract_template_key_inline`]) and the same tolerant comparison
/// `fgumi sort --verify` uses ([`TemplateKey::core_cmp`], which ignores the
/// `name_hash`/`is_upper` tie-breaker so both fgumi- and samtools-sorted inputs
/// pass). The exception: fgumi orders cell barcodes by `cb_hash` and MI values
/// numerically, while samtools compares both as strings, so samtools-sorted input
/// with several cell barcodes or MI values at one position can fail this check.
/// So can samtools-sorted input whose half-mapped templates or cross-contig pairs
/// carry the "first" or "cross-first" form of `tc` (stamped by `fgumi zipper` unless
/// `--no-half-mapped-join`): the key places them at the head of their contig, while
/// samtools ignores `tc` and leaves them later on it.
/// A record whose key sorts strictly before its predecessor is a violation and
/// aborts the run.
///
/// It is deliberately **stricter than grouping requires**: grouping only needs a
/// template's mates adjacent by position, whereas this asserts the whole file is
/// in canonical sort order. That extra strictness is why the flag is opt-in.
///
/// Cell-barcode keying matches `fgumi sort --order template-coordinate`, which
/// keys on the `CB` tag by default (see `parse_cell_tag` in `commands::sort`) —
/// so `--verify` uses `Some(CB)` too. The `cb_hasher` is the same fixed-seed
/// hasher the sorter uses ([`cb_hasher`]), so a recomputed `cb_hash` is
/// bit-identical to what the sort produced for the same `CB` bytes; a record
/// without a `CB` tag hashes to `0` on both sides. Keying with `None` here would
/// force every `cb_hash` to `0` and spuriously reject a correctly-sorted
/// single-cell input whose `CB` order disagrees with its MI order.
struct OrderVerifier {
    /// Read-group -> library-ordinal lookup, built once from the BAM header.
    lib_lookup: LibraryLookup,
    /// How the key packs reference ids, chosen from the header's reference count as the
    /// sorter chooses it.
    layout: TidLayout,
    /// Deterministic (fixed-seed) hasher for the cell-barcode lane, matching the
    /// sorter's; constructed once and reused so key extraction is allocation-free
    /// per record.
    cb_hasher: ahash::RandomState,
    /// Template-coordinate key of the previous record, or `None` before the first.
    prev_key: Option<TemplateKey>,
    /// Read name of the previous record, reused across calls (cleared + refilled,
    /// so no per-record allocation) to name both records in a violation error.
    prev_name: Vec<u8>,
}

/// The cell-barcode tag `fgumi sort --order template-coordinate` keys on.
pub(crate) const ORDER_CELL_TAG: fgumi_raw_bam::SamTag = fgumi_raw_bam::SamTag::CB;

impl OrderVerifier {
    /// Build a verifier from the input BAM header (for library-ordinal mapping).
    fn from_header(header: &noodles::sam::Header) -> Self {
        Self {
            lib_lookup: LibraryLookup::from_header(header),
            layout: TidLayout::for_header(header),
            cb_hasher: cb_hasher(),
            prev_key: None,
            prev_name: Vec::new(),
        }
    }

    /// Check `bam` (raw record bytes) against the previous record's key.
    ///
    /// # Errors
    /// Returns [`io::ErrorKind::InvalidData`] naming both the offending read and
    /// its predecessor when the record's template-coordinate key sorts strictly
    /// before the previous record's.
    fn check(&mut self, bam: &[u8]) -> io::Result<()> {
        let key = extract_template_key_inline(
            bam,
            &self.lib_lookup,
            Some(ORDER_CELL_TAG),
            &self.cb_hasher,
            self.layout,
        );
        let name = fgumi_raw_bam::RawRecordView::new(bam).read_name();
        if let Some(prev) = self.prev_key.as_ref()
            && key.core_cmp(prev) == Ordering::Less
        {
            let cur = String::from_utf8_lossy(name);
            let previous = String::from_utf8_lossy(&self.prev_name);
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "--verify: input is not in template-coordinate sort order; record '{cur}' \
                     sorts before the preceding record '{previous}'. Sort the input first, e.g. \
                     `fgumi sort --order template-coordinate`, or drop --verify."
                ),
            ));
        }
        self.prev_key = Some(key);
        self.prev_name.clear();
        self.prev_name.extend_from_slice(name);
        Ok(())
    }
}

/// The mixed-stamping check of a [`RecordPositionGrouper`], for the command that warns.
#[derive(Debug)]
struct MixedStampingWarning {
    /// The command named in the warning.
    command: &'static str,
    check: fgumi_sort::MixedStampingCheck,
    /// The mixes warned about (at most one per kind).
    reported: Vec<fgumi_sort::MixedStamping>,
    /// Set once the mix of half-mapped templates is warned about, so the end-of-run count of
    /// unstamped half-mapped templates can refer to that warning.
    half_mapped_warned: std::sync::Arc<std::sync::atomic::AtomicBool>,
}

/// A lightweight position grouper that compares per-record [`GroupKey::position_key`]
/// values to detect group boundaries.
///
/// Does **not** build Templates or combine keys — it accumulates raw
/// [`DecodedRecord`]s and emits [`RawPositionGroup`]s. Template construction
/// is deferred to the parallel Process step via [`build_templates_from_records`].
///
/// **Requirement:** Paired-end reads must have MC tags so that decode-stage
/// [`GroupKey`] construction produces complete [`GroupKey::paired`] values.
/// Without MC tags, R1 and R2 would get different `position_key()` values and
/// be incorrectly split.
///
/// That requirement is enforced by reading [`GroupKey::has_mate_position`] on
/// each eligible record — **not** by re-reading the `MC` tag bytes. Anything
/// that changes how `compute_group_key_from_raw` falls back when `MC` is absent
/// must keep that method meaning "the mate position was resolved", or this
/// grouper silently stops rejecting MC-less input. A caller that hand-builds
/// [`DecodedRecord`]s with keys from some other source is likewise not
/// validated; both in-tree producers go through `compute_group_key_from_raw`.
///
/// By default, secondary/supplementary reads are skipped — filtered by their
/// `SECONDARY`/`SUPPLEMENTARY` flags (not by position key: a `tc` tag on
/// template-coordinate input gives them a *resolved* key, so the key alone no
/// longer identifies them — see [`Self::add_record`]). Use
/// [`with_secondary_supplementary`](Self::with_secondary_supplementary) to
/// include them — they are then coalesced into their template's group by QNAME
/// adjacency to the preceding accumulated record (requires template-coordinate
/// sorted input so each template's reads are contiguous).
///
/// # Interleaved cells
///
/// The sort key for headers with many references keeps only part of the cell-barcode hash
/// ([`TidLayout::Wide`]), so templates of cells that agree on that part can interleave at one
/// position. Such cells are gathered side by side, one group per cell, and completed when the
/// run of them ends, in order of their first record. Any other change of cell completes the
/// group at once, except as below.
///
/// Read groups in a library named `unknown` and read groups without `LB` are one library here,
/// as in fgbio, but two to the sort, which writes every cell of one and then of the other.
/// So when the header names a library `unknown` and a position's first read has no library,
/// every cell and library is held until the position ends. The reads with no position are held
/// this way only if they are to be grouped (`fgumi group --allow-unmapped`), as they can be most
/// of the file. No position is held this way for the half-mapped join, which `group` leaves
/// out for a file with both kinds of read group.
///
/// The hash is recomputed here, and its values depend on the `ahash` version and on whether the
/// build uses AES instructions, so a collision in a file sorted by a build that hashes
/// differently is missed.
#[allow(clippy::struct_excessive_bools)] // independent switches, not a state machine
pub struct RecordPositionGrouper {
    /// The groups still accumulating records, in order of their first record: one, unless
    /// colliding cells or a whole position are gathered.
    open: VecDeque<RawPositionGroup>,
    /// The index in `open` of each group, by position key, while a whole position is gathered.
    slots: AHashMap<PositionKeyTuple, usize>,
    /// The index in `open` of the group holding the previous record.
    current: usize,
    /// Read groups the header puts in a library named `unknown`.
    named_unknown: AHashSet<Vec<u8>>,
    /// Whether reads with no position are grouped, and so gathered like the rest.
    group_unmapped: bool,
    /// The library and cell hash of each completed group of reads with no position, kept if
    /// `group_unmapped`, with the name of any read in it that [`claims_unplaced_mate`].
    /// Query-grouped input can return to such a group, which would split its molecules. Holds one
    /// entry per library and cell barcode among those reads for the whole run.
    completed_unmapped: AHashMap<(u16, u64), Option<Vec<u8>>>,
    /// Whether every cell and library at the current position is held until it ends.
    gathering: Gathering,
    /// Whether to include secondary and supplementary reads in groups.
    /// When true, secondary/supplementary reads are kept and coalesced into their
    /// template's group by QNAME adjacency to the preceding accumulated record.
    /// When false (default), they are filtered by their `SECONDARY`/`SUPPLEMENTARY`
    /// flags in [`Self::add_record`].
    include_secondary_supplementary: bool,
    /// Opt-in strict template-coordinate sort-order gate (`--verify`).
    ///
    /// When `Some`, every record — including secondary/supplementary reads that
    /// are otherwise skipped — is order-checked *before* the skip, so the check
    /// matches the full `fgumi sort --order template-coordinate` output. `None`
    /// (default) disables verification.
    verifier: Option<OrderVerifier>,
    /// Whether to emit the fully unmapped reads in parts; see [`Self::split_unmapped`].
    split_unmapped: bool,
    /// Records the current group must hold before part of it may be emitted.
    unmapped_part_target: usize,
    /// When joining, separate coordinate-equal cross-contig templates with different placement.
    cross_placement_boundaries: bool,
    /// Warns on a stream that mixes stamped and unstamped half-mapped templates, or stamped and
    /// unstamped pairs across contigs (see [`Self::warn_mixed_stamping`]); `None` disables it.
    mixed_stamping: Option<MixedStampingWarning>,
}

/// Records of fully unmapped templates held before a part of them is emitted. Small, because
/// `GroupByPosition` gathers many groups into each batch.
const UNMAPPED_PART_RECORDS: usize = 128;

/// How [`RecordPositionGrouper`] treats the position it is at.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Gathering {
    /// Groups complete as they change.
    Off,
    /// Every group is held until the position ends. So far none has a read of a library named
    /// `unknown`, so they are ordinary runs of the input.
    Runs,
    /// As `Runs`, but such a read was seen, so the groups can interleave.
    Interleaved,
}

/// Whether `key` holds only a read name. A fully unmapped primary also has no
/// reference, but its strand lane is known.
fn is_name_only(key: &GroupKey) -> bool {
    key.ref_id1 == GroupKey::UNKNOWN_REF && key.strand1 == GroupKey::UNKNOWN_STRAND
}

/// Whether a read's flags say that neither it nor any mate is mapped.
fn is_plainly_unmapped(flags: u16) -> bool {
    use fgumi_raw_bam::flags::{MATE_UNMAPPED, PAIRED, UNMAPPED};
    flags & UNMAPPED != 0 && (flags & PAIRED == 0 || flags & MATE_UNMAPPED != 0)
}

/// The error for a primary read that is flagged mapped but has no position key.
fn unplaceable_primary_error(decoded: &DecodedRecord) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "read '{}' is flagged as mapped but cannot be grouped by position: it has no usable \
             CIGAR, and its mate is mapped too or it has no coordinates. Remove the template, or \
             flag the read unmapped.",
            String::from_utf8_lossy(fgumi_raw_bam::read_name(decoded.raw_bytes()))
        ),
    )
}

/// The error for an unmapped read whose library and cell return after their group completed.
/// `misflagged` is a read of that group that sorting would not bring to the others; see
/// [`claims_unplaced_mate`].
fn split_unmapped_error(decoded: &DecodedRecord, misflagged: Option<&[u8]>) -> io::Error {
    let tags = fgumi_raw_bam::RawRecordView::new(decoded.record()).tags();
    let value = |tag| tags.find_string(tag).map_or("none".into(), String::from_utf8_lossy);
    let read = String::from_utf8_lossy(fgumi_raw_bam::read_name(decoded.raw_bytes()));
    let (rg, cell) = (value(fgumi_raw_bam::SamTag::RG), value(ORDER_CELL_TAG));
    let remedy = match misflagged.map(String::from_utf8_lossy) {
        Some(earlier) => format!(
            "Read '{earlier}' is one of the earlier reads, and is flagged as having a mapped mate \
             but has no mate position, so sorting does not bring them together. Correct the flags \
             of such reads, for example with `samtools fixmate`, then sort"
        ),
        None => "Sort".to_string(),
    };
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "unmapped read '{read}' (read group: {rg}, cell barcode: {cell}) has the same library \
             and cell barcode as earlier unmapped reads, but other reads lie between them, so \
             their molecules could be split. {remedy} the input with `fgumi sort --order \
             template-coordinate` before `fgumi group --allow-unmapped`."
        ),
    )
}

/// Whether an unmapped read is flagged as having a mapped mate. One keyed as having no position
/// then lacks a usable mate position too. Template-coordinate order puts it by its mate, before
/// the mapped reads, and other reads with no position after them.
fn claims_unplaced_mate(decoded: &DecodedRecord) -> bool {
    use fgumi_raw_bam::flags::{MATE_UNMAPPED, PAIRED, UNMAPPED};
    let flags = fgumi_raw_bam::RawRecordView::new(decoded.record()).flags();
    flags & (PAIRED | UNMAPPED | MATE_UNMAPPED) == PAIRED | UNMAPPED
}

impl RecordPositionGrouper {
    /// Create a new record-level position grouper.
    ///
    /// Secondary/supplementary reads are skipped by default.
    #[must_use]
    pub fn new() -> Self {
        Self {
            open: VecDeque::new(),
            slots: AHashMap::with_hasher(crate::hashing::deterministic_state()),
            current: 0,
            named_unknown: AHashSet::with_hasher(crate::hashing::deterministic_state()),
            group_unmapped: false,
            completed_unmapped: AHashMap::with_hasher(crate::hashing::deterministic_state()),
            gathering: Gathering::Off,
            include_secondary_supplementary: false,
            verifier: None,
            split_unmapped: false,
            unmapped_part_target: UNMAPPED_PART_RECORDS,
            cross_placement_boundaries: false,
            mixed_stamping: None,
        }
    }

    /// Create a record-level position grouper that includes secondary/supplementary reads.
    ///
    /// Secondary/supplementary reads may carry a name-only key or, on
    /// template-coordinate input carrying a `tc` tag, a resolved position key.
    /// Either way they are coalesced into their template's group by QNAME match
    /// against the preceding accumulated record — coalescing is driven by that
    /// stream adjacency, independent of whether the key is resolved. A
    /// secondary/supplementary read that is not stream-adjacent to a same-template
    /// record would start its own group, so this relies on template-coordinate
    /// ordering keeping each template's reads contiguous. Used by `fgumi dedup`,
    /// which must retain these reads so its duplicate flag propagates across split
    /// alignments.
    #[must_use]
    pub fn with_secondary_supplementary() -> Self {
        Self { include_secondary_supplementary: true, ..Self::new() }
    }

    /// Enable strict template-coordinate sort-order verification (`--verify`).
    ///
    /// `header` supplies the read-group -> library-ordinal mapping used to build
    /// the template-coordinate keys. Every subsequent record is checked, and
    /// `process_record` aborts on the first record that sorts out of order.
    ///
    /// Orthogonal to secondary/supplementary inclusion: it composes with both
    /// [`new`](Self::new) and [`with_secondary_supplementary`](Self::with_secondary_supplementary).
    ///
    /// The chain (`--threads N`) path reaches this through
    /// [`GroupByPosition::for_input`](crate::pipeline::steps::group::position::GroupByPosition::for_input);
    /// the non-chain paths call it directly on a `let mut` grouper.
    pub fn enable_verify(&mut self, header: &noodles::sam::Header) {
        self.verifier = Some(OrderVerifier::from_header(header));
    }

    /// Emit the fully unmapped reads as many small groups of whole templates, not as one.
    ///
    /// These reads all share one position key, so as one group they are all held in memory
    /// until the input ends. Only for a caller that rejects them: the parts are not a
    /// position group whose reads can be compared with each other.
    ///
    /// A pair's reads need not be adjacent, so a paired read is held until its mate arrives,
    /// and one whose mate is not in the input is held until the group ends. The parts are
    /// therefore not contiguous runs of the input, but all their reads sort to one position.
    pub(crate) fn split_unmapped(&mut self) {
        self.split_unmapped = true;
    }

    /// The whole templates among the held fully unmapped reads, once enough reads are held;
    /// see [`Self::split_unmapped`]. `next` is the record about to be added.
    fn take_unmapped_part(&mut self, next: &DecodedRecord) -> Option<RawPositionGroup> {
        use fgumi_raw_bam::flags::{FIRST_SEGMENT, LAST_SEGMENT, PAIRED, SECONDARY, SUPPLEMENTARY};
        const ENDS: u16 = FIRST_SEGMENT | LAST_SEGMENT;

        // One group open: a colliding cell could still add reads to any of several.
        if !self.split_unmapped || self.open.len() != 1 {
            return None;
        }
        let group = self.open.front_mut()?;
        if group.records.len() < self.unmapped_part_target
            // The whole group is about to be emitted.
            || group.group_key.position_key() != next.key.position_key()
            // More records of the last template can follow it.
            || group.records.last()?.key.name_hash == next.key.name_hash
        {
            return None;
        }

        let mut ends: AHashMap<&[u8], u16> = AHashMap::new();
        for record in &group.records {
            let flags = record.record().flags();
            // The group can also hold reads that are kept, or that sort elsewhere. A part
            // must not overtake those, so then the group stays whole.
            if !is_plainly_unmapped(flags) {
                self.unmapped_part_target = 2 * group.records.len();
                return None;
            }
            // Only primary reads make a template whole: a primary read can still follow the
            // secondary or supplementary reads of its end.
            let seen = if flags & (SECONDARY | SUPPLEMENTARY) != 0 {
                0
            } else if flags & PAIRED != 0 {
                flags & ENDS
            } else {
                ENDS
            };
            *ends.entry(fgumi_raw_bam::read_name(record.raw_bytes())).or_default() |= seen;
        }
        let whole: Vec<bool> = (group.records.iter())
            .map(|record| ends[fgumi_raw_bam::read_name(record.raw_bytes())] == ENDS)
            .collect();

        let mut part = Vec::with_capacity(group.records.len());
        let mut held = Vec::new();
        for (record, whole) in std::mem::take(&mut group.records).into_iter().zip(whole) {
            if whole { part.push(record) } else { held.push(record) }
        }
        group.records = held;
        // Doubling keeps the total work linear when few templates are whole.
        self.unmapped_part_target = UNMAPPED_PART_RECORDS.max(2 * group.records.len());
        (!part.is_empty()).then_some(RawPositionGroup {
            group_key: group.group_key,
            records: part,
            gathered: false,
        })
    }

    /// Group reads of a library named `unknown` with reads that have no library, whichever
    /// cells and libraries lie between them at a position. Does nothing unless `header` has
    /// a library of that name.
    pub(crate) fn gather_unknown_library(&mut self, header: &noodles::sam::Header) {
        self.named_unknown =
            fgumi_bam_io::named_unknown_read_groups(header).map(<[u8]>::to_vec).collect();
    }

    /// Set whether reads with no position are to be grouped rather than filtered out or passed
    /// through. If so, they are gathered by [`Self::gather_unknown_library`], and it is an error
    /// for those of one library and cell not to be together.
    pub(crate) fn set_group_unmapped(&mut self, group_unmapped: bool) {
        self.group_unmapped = group_unmapped;
    }

    /// Whether `decoded`, the first record of a position, has no library while the header
    /// also names one `unknown`. In a template-coordinate sorted input reads without a library
    /// come first, so if the first record of a position has one, there is nothing to gather.
    ///
    /// Never for the half-mapped join, which takes each group in the input's order and could not
    /// write a gathered position together: `group` does not join when the header has both kinds
    /// of read group ([`fgumi_bam_io::mixes_unknown_and_missing_library`]).
    fn starts_gathered_position(&self, decoded: &DecodedRecord) -> bool {
        !self.cross_placement_boundaries
            && !self.named_unknown.is_empty()
            && decoded.key.library_idx == 0
            && (self.group_unmapped || decoded.key.ref_id1 != GroupKey::UNKNOWN_REF)
            && !self.is_named_unknown(decoded)
    }

    /// Whether the record's read group is in a library named `unknown`.
    fn is_named_unknown(&self, decoded: &DecodedRecord) -> bool {
        fgumi_raw_bam::RawRecordView::new(decoded.record())
            .tags()
            .find_string(fgumi_raw_bam::SamTag::RG)
            .is_some_and(|rg| self.named_unknown.contains(rg))
    }

    /// Add a record to an open group.
    fn push_record(&mut self, group: usize, decoded: DecodedRecord) {
        if self.gathering == Gathering::Runs
            && decoded.key.library_idx == 0
            && self.is_named_unknown(&decoded)
        {
            self.gathering = Gathering::Interleaved;
        }
        self.open[group].records.push(decoded);
    }

    /// Take the oldest open group. Its successors at a gathered position are marked only here,
    /// once every read of the position has been seen.
    fn pop_group(&mut self) -> Option<RawPositionGroup> {
        let group = self.open.pop_front()?;
        if self.group_unmapped && group.group_key.ref_id1 == GroupKey::UNKNOWN_REF {
            let GroupKey { library_idx, cell_hash, .. } = group.group_key;
            let misflagged = group.records.iter().find(|record| claims_unplaced_mate(record));
            let name = misflagged.map(|r| fgumi_raw_bam::read_name(r.raw_bytes()).to_vec());
            self.completed_unmapped.insert((library_idx, cell_hash), name);
        }
        if let Some(next) = self.open.front_mut() {
            next.gathered = self.gathering == Gathering::Interleaved;
        }
        Some(group)
    }

    /// Keep cross-contig placement forms in separate position groups for the join when `on`, and
    /// gather no position ([`Self::starts_gathered_position`]); otherwise position grouping is
    /// the ordinary one, for other consumers.
    pub(crate) fn set_cross_placement_boundaries(&mut self, on: bool) {
        self.cross_placement_boundaries = on;
    }

    /// Warn, once per kind, on a stream that mixes stamped and unstamped templates of one kind
    /// (half-mapped templates, or pairs across contigs; see [`fgumi_sort::MixedStampingCheck`]),
    /// naming `command` ([`fgumi_sort::MixedStamping::warning`]), and set `half_mapped_warned`
    /// when warning about half-mapped templates. Such a stream (for example stamped output in
    /// which `fgumi clip` unmapped a read of a pair, or stamped files merged with unstamped ones)
    /// is processed as usual: each record is joined or not by its own `tc`, so the unstamped
    /// templates are processed as with `--no-half-mapped-join`, apart from stamped copies of the
    /// same template. `group` and `dedup` turn it on when they join, each passing its own name;
    /// with `--no-half-mapped-join` nothing is joined, so there is nothing to warn about.
    pub(crate) fn warn_mixed_stamping(
        &mut self,
        command: &'static str,
        half_mapped_warned: std::sync::Arc<std::sync::atomic::AtomicBool>,
    ) {
        self.mixed_stamping = Some(MixedStampingWarning {
            command,
            check: fgumi_sort::MixedStampingCheck::default(),
            reported: Vec::new(),
            half_mapped_warned,
        });
    }

    /// The mixes [`Self::warn_mixed_stamping`] warned about.
    #[cfg(test)]
    fn mixed_stamping_reported(&self) -> &[fgumi_sort::MixedStamping] {
        self.mixed_stamping.as_ref().map_or(&[], |warning| &warning.reported)
    }

    /// The cross-first and carried placement markers, independent of biological coordinates.
    fn cross_placement(decoded: &DecodedRecord) -> (bool, bool) {
        let key = &decoded.key;
        if !key.has_mate_position() || key.ref_id1 == key.ref_id2 {
            return (false, false);
        }
        fgumi_raw_bam::TemplateCoordinateTag::from_aux_data(fgumi_raw_bam::aux_data_slice(
            decoded.record(),
        ))
        .filter(|tc| tc.is_cross_first() || tc.is_carried())
        .map_or((false, false), |tc| (tc.is_cross_first(), tc.is_carried()))
    }

    /// Validate that a paired primary record has a resolved mate position.
    ///
    /// Skips validation for records that are unmapped or whose mates are unmapped,
    /// since unmapped reads have no CIGAR to report in an MC tag. Every eligible
    /// paired primary record is checked.
    ///
    /// The check reads [`GroupKey::has_mate_position`] rather than re-walking the
    /// record's aux data: the Decode step already resolved the mate position from
    /// the `MC` tag, and falls back to a single-ended key when it could not (see
    /// `compute_group_key_from_raw`). Re-deriving that here cost a second full
    /// aux-TLV walk per record, on this serial step.
    ///
    /// This makes validation agree with the value grouping actually uses. It also
    /// makes fgumi marginally more permissive for one malformed shape: a record
    /// carrying `MC` **twice** with a non-`Z` copy first is accepted here, where a
    /// byte-level `find_mc_tag_in_record` scan rejected it. Duplicate aux tags
    /// violate SAM §1.5; see `test_mc_presence_matches_key_shape` for the pinned
    /// case.
    ///
    /// The unmapped read of a half-mapped pair has a single-ended key with or without
    /// `MC`; [`build_templates_from_records`] checks it, with its mate at hand.
    fn validate_mc_tag(decoded: &DecodedRecord) -> io::Result<()> {
        use fgumi_raw_bam::RawRecordView;

        let raw = decoded.record();
        let flg = RawRecordView::new(raw).flags();
        let is_paired = (flg & fgumi_raw_bam::flags::PAIRED) != 0;
        let is_secondary = (flg & fgumi_raw_bam::flags::SECONDARY) != 0;
        let is_supplementary = (flg & fgumi_raw_bam::flags::SUPPLEMENTARY) != 0;
        let is_unmapped = (flg & fgumi_raw_bam::flags::UNMAPPED) != 0;
        let is_mate_unmapped = (flg & fgumi_raw_bam::flags::MATE_UNMAPPED) != 0;

        if is_paired
            && !is_secondary
            && !is_supplementary
            && !is_unmapped
            && !is_mate_unmapped
            && !decoded.key.has_mate_position()
        {
            if is_name_only(&decoded.key) {
                return Err(unplaceable_primary_error(decoded));
            }
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "RecordPositionGrouper requires MC tags on paired-end reads, and read '{}' \
                     has none. Run `fgumi zipper` to add MC tags before `fgumi group`. If its \
                     mapped mate has no CIGAR, there is none to add: remove the pair, or flag \
                     the mate unmapped.",
                    String::from_utf8_lossy(fgumi_raw_bam::read_name(decoded.raw_bytes()))
                ),
            ));
        }

        Ok(())
    }

    /// The raw bytes of the first record still held.
    ///
    /// Groups are completed in order of their first record, so this is the first record of
    /// the group that follows every group emitted so far, and no record of a later group
    /// comes before it in the input. The exception is [`Self::split_unmapped`]: a held read
    /// can come before reads already emitted, but it sorts to the same position.
    #[must_use]
    pub(crate) fn pending_first_record(&self) -> Option<&[u8]> {
        self.open.front()?.records.first().map(DecodedRecord::raw_bytes)
    }

    /// Whether the sort can put more records of position key `a` after one of `b`: they differ
    /// only in the cell, and only in bits of its hash that [`TidLayout::Wide`] leaves out, or
    /// `a`'s whole position is being gathered. Under [`TidLayout::Narrow`] colliding cells do not
    /// interleave, and gathering them is harmless.
    fn may_interleave(&self, a: PositionKeyTuple, b: PositionKeyTuple) -> bool {
        let coordinates = |(tid1, pos1, strand1, tid2, pos2, strand2, ..): PositionKeyTuple| {
            (tid1, pos1, strand1, tid2, pos2, strand2)
        };
        let sorted_cell = |(.., library, cell): PositionKeyTuple| {
            (library, cell >> TidLayout::WIDE_CB_DROPPED_BITS)
        };
        coordinates(a) == coordinates(b)
            && (self.gathering != Gathering::Off || sorted_cell(a) == sorted_cell(b))
    }

    /// The index in `open` of the group with this position key.
    fn open_group(&self, position_key: PositionKeyTuple) -> Option<usize> {
        if self.gathering != Gathering::Off {
            return self.slots.get(&position_key).copied();
        }
        self.open.iter().position(|group| group.group_key.position_key() == position_key)
    }

    /// Feed a single record to the grouper, returning the completed groups if the record
    /// starts a new position. Equivalent to `add_records(vec![decoded])` but avoids the
    /// per-call input allocation — useful in streaming hot loops.
    ///
    /// # Errors
    /// Returns an error if MC-tag validation fails on a paired primary record, or if unmapped
    /// reads are grouped and those of one library and cell are not together.
    pub fn add_record(&mut self, decoded: DecodedRecord) -> io::Result<Vec<RawPositionGroup>> {
        let mut completed = Vec::new();
        self.process_record(decoded, &mut completed)?;
        Ok(completed)
    }

    /// Process a single decoded record, appending any groups it completes to `completed`.
    fn process_record(
        &mut self,
        decoded: DecodedRecord,
        completed: &mut Vec<RawPositionGroup>,
    ) -> io::Result<()> {
        // Strict sort-order verification (`--verify`), if enabled. Runs *before*
        // the secondary/supplementary skip so every record — including the
        // sec/supp reads that grouping otherwise drops — is order-checked,
        // matching the full `fgumi sort --order template-coordinate` output.
        if let Some(verifier) = self.verifier.as_mut() {
            verifier.check(decoded.record())?;
        }
        if let Some(warning) = self.mixed_stamping.as_mut()
            && let Some(mixed) = warning.check.check(decoded.record())
        {
            // Only a joining command checks the mix.
            log::warn!("{}", mixed.warning(warning.command, true));
            if mixed.kind == fgumi_sort::StampedKind::HalfMapped {
                warning.half_mapped_warned.store(true, std::sync::atomic::Ordering::Relaxed);
            }
            warning.reported.push(mixed);
        }

        // Skip secondary and supplementary reads unless configured to include them
        // (dedup needs them in templates so its duplicate flag propagates across
        // split alignments). Filter by the record's own flags rather than by
        // `ref_id1 == UNKNOWN_REF`: a `tc` tag (stamped by `fgumi zipper` for
        // template-coordinate ordering) gives a secondary/supplementary read a
        // *resolved* position key, so `UNKNOWN_REF` no longer identifies it. Left
        // unfiltered, such a record enters position grouping and — when its key
        // differs from a neighboring group's — breaks the streaming grouper's
        // contiguity assumption, splitting one molecule across groups and inflating
        // the reported molecule count (issue #901). Terminal fully-unmapped keys
        // must reach ordinary filtering.
        if !self.include_secondary_supplementary {
            let record = decoded.record();
            if record.is_secondary() || record.is_supplementary() {
                return Ok(());
            }
            // A primary has a name-only key when it is flagged mapped but cannot
            // be placed. Leaving it out would lose it silently.
            if is_name_only(&decoded.key) {
                return Err(unplaceable_primary_error(&decoded));
            }
        }

        // Validate the mate position resolved during decode (i.e. the MC tag was usable)
        Self::validate_mc_tag(&decoded)?;

        let record_pos_key = decoded.key.position_key();
        completed.extend(self.take_unmapped_part(&decoded));

        if let Some(group) = self.open.get_mut(self.current) {
            let current_pos_key = group.group_key.position_key();
            // Records of one template can key differently: a secondary/supplementary without
            // `tc` has a name-only key, and the RG or CB may differ. Keep them in one group so
            // the template stays whole.
            let same_template = || {
                group.records.last().is_some_and(|last| {
                    // Hash match is a fast pre-check; confirm QNAME bytes to guard
                    // against hash collisions merging unrelated templates.
                    last.key.name_hash == decoded.key.name_hash
                        && fgumi_raw_bam::read_name(last.raw_bytes())
                            == fgumi_raw_bam::read_name(decoded.raw_bytes())
                })
            };
            // Every open group has one placement: a record placed otherwise completes them.
            let same_placement = !self.cross_placement_boundaries
                || group.records.last().is_none_or(|last| {
                    Self::cross_placement(last) == Self::cross_placement(&decoded)
                });
            if (same_placement && current_pos_key == record_pos_key) || same_template() {
                self.push_record(self.current, decoded);
                return Ok(());
            }
            // A read with only a name says nothing about where the input is, so it does not end
            // a gathered position, and the next record is compared with the position's first.
            let stays = if self.gathering == Gathering::Off {
                same_placement && self.may_interleave(current_pos_key, record_pos_key)
            } else {
                is_name_only(&decoded.key)
                    || self.may_interleave(self.open[0].group_key.position_key(), record_pos_key)
            };
            if !stays {
                completed.extend(std::iter::from_fn(|| self.pop_group()));
                self.slots.clear();
                self.unmapped_part_target = UNMAPPED_PART_RECORDS;
            }
        }
        if self.open.is_empty() {
            self.gathering = if self.starts_gathered_position(&decoded) {
                Gathering::Runs
            } else {
                Gathering::Off
            };
        }

        // Resume this position key's group if it is still open, else start one.
        self.current = self.open_group(record_pos_key).unwrap_or(self.open.len());
        if self.current == self.open.len() {
            let GroupKey { ref_id1, library_idx, cell_hash, .. } = decoded.key;
            if ref_id1 == GroupKey::UNKNOWN_REF
                && let Some(misflagged) = self.completed_unmapped.get(&(library_idx, cell_hash))
            {
                return Err(split_unmapped_error(&decoded, misflagged.as_deref()));
            }
            if self.gathering != Gathering::Off {
                self.slots.insert(record_pos_key, self.current);
            }
            self.open.push_back(RawPositionGroup {
                group_key: decoded.key,
                records: Vec::new(),
                gathered: false,
            });
        }
        self.push_record(self.current, decoded);
        Ok(())
    }
}

impl Default for RecordPositionGrouper {
    fn default() -> Self {
        Self::new()
    }
}

impl Grouper for RecordPositionGrouper {
    type Group = RawPositionGroup;

    fn add_records(&mut self, records: Vec<DecodedRecord>) -> io::Result<Vec<Self::Group>> {
        let mut completed_groups = Vec::new();
        for decoded in records {
            self.process_record(decoded, &mut completed_groups)?;
        }
        Ok(completed_groups)
    }

    /// Returns one remaining group per call, then `None`: a gathered position can leave several.
    fn finish(&mut self) -> io::Result<Option<Self::Group>> {
        Ok(self.pop_group())
    }

    fn has_pending(&self) -> bool {
        !self.open.is_empty()
    }
}

/// Build [`Template`]s from raw decoded records.
///
/// Groups decoded records by `name_hash` and builds a [`Template`] from each group.
///
/// This is a generic helper: `extract` pulls the per-record payload out of each
/// [`DecodedRecord`], and `build` converts a batch of payloads into a [`Template`].
fn group_by_name_and_build<T>(
    records: Vec<DecodedRecord>,
    extract: impl Fn(DecodedRecord) -> io::Result<T>,
    build: impl Fn(Vec<T>) -> anyhow::Result<Template>,
) -> io::Result<Vec<Template>> {
    let mut templates = Vec::new();
    let mut current_name_hash: Option<u64> = None;
    let mut current_name: Option<Vec<u8>> = None;
    let mut current_items: Vec<T> = Vec::new();

    for decoded in records {
        let name_hash = decoded.key.name_hash;

        // name_hash is a fast pre-check; confirm QNAME bytes to guard against
        // hash collisions merging unrelated templates. Compare the name via a
        // borrow (and only copy it out when a new group starts) so records within
        // a group don't each allocate a QNAME `Vec` — the borrow must end before
        // `extract` consumes `decoded`.
        let read_name = fgumi_raw_bam::read_name(decoded.raw_bytes());
        let same =
            current_name_hash == Some(name_hash) && current_name.as_deref() == Some(read_name);
        let new_name = if same { None } else { Some(read_name.to_vec()) };

        let item = extract(decoded)?;
        if same {
            current_items.push(item);
        } else if current_name_hash.is_some() {
            let template = build(std::mem::take(&mut current_items))
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            templates.push(template);
            current_name_hash = Some(name_hash);
            current_name = new_name;
            current_items.push(item);
        } else {
            current_name_hash = Some(name_hash);
            current_name = new_name;
            current_items.push(item);
        }
    }

    if !current_items.is_empty() {
        let template =
            build(current_items).map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        templates.push(template);
    }

    Ok(templates)
}

/// Groups records by `name_hash` (QNAME) and builds a [`Template`] from each group.
/// Records must be grouped by QNAME, as `fgumi sort` and samtools write them;
/// `--verify` does not check this, since it ignores ties broken by name alone.
///
/// Designed to run in the parallel Process step after [`RecordPositionGrouper`]
/// emits [`RawPositionGroup`]s.
///
/// # Errors
///
/// Returns an error if template construction from records fails, or if a template's unmapped
/// read lacks the `MC` that places it (`check_unmapped_mc`).
pub fn build_templates_from_records(records: Vec<DecodedRecord>) -> io::Result<Vec<Template>> {
    let templates = group_by_name_and_build(records, Ok, Template::from_decoded_records)?;
    templates.iter().try_for_each(check_unmapped_mc)?;
    Ok(templates)
}

/// Checks that the unmapped read of a half-mapped pair has the `MC` tag that places it at its
/// mate's 5' end.
///
/// Without `MC` the read is keyed, and sorted, at its mate's alignment start, so other templates
/// can come between the two reads and split the template. It may be missing only when the mate
/// has no 5' end to give: its record here has no CIGAR, so `fgumi zipper` writes no `MC`, or it
/// has no coordinates.
fn check_unmapped_mc(template: &Template) -> io::Result<()> {
    let (r1, r2) = (template.r1(), template.r2());
    for (read, mate) in [(r1, r2), (r2, r1)] {
        let Some(read) = read else { continue };
        if fgumi_raw_bam::flags::half_mapped_read(read.flags()) != Some(true)
            || read.mate_ref_id() < 0
            || read.mate_pos() < 0
            || mate.is_some_and(|mate| mate.n_cigar_op() == 0)
            || fgumi_raw_bam::find_mc_tag_in_record(read.as_ref()).is_some()
        {
            continue;
        }
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "read '{}' is unmapped, its mate is mapped, and it has no MC tag, so the input \
                 may not have the two reads together. Run `fgumi zipper` to add MC tags, then \
                 `fgumi sort --order template-coordinate`.",
                String::from_utf8_lossy(template.name())
            ),
        ));
    }
    Ok(())
}

use crate::fastq_parse::{FastqRecord, canonical_read_name, parse_fastq_records};

// ============================================================================
// FastqGrouper - Groups FASTQ records from multiple input streams
// ============================================================================

/// A template containing FASTQ records from all input files.
/// For paired-end: R1 + R2 records with matching names.
#[derive(Debug)]
pub struct FastqTemplate {
    /// Records from each input file (index matches input order).
    pub records: Vec<FastqRecord>,
    /// The common read name (should match across all records).
    pub name: Vec<u8>,
}

impl MemoryEstimate for FastqTemplate {
    fn estimate_heap_size(&self) -> usize {
        let records_heap: usize = self.records.iter().map(MemoryEstimate::estimate_heap_size).sum();
        let records_vec_overhead = self.records.capacity() * std::mem::size_of::<FastqRecord>();
        self.name.capacity() + records_heap + records_vec_overhead
    }
}

/// The typed-step pipeline byte-bounds its queues on this. Delegates to
/// [`MemoryEstimate::estimate_heap_size`] so the queue budget and the memory
/// estimate are a single source of truth.
impl crate::pipeline::core::item::HeapSize for FastqTemplate {
    fn heap_size(&self) -> usize {
        MemoryEstimate::estimate_heap_size(self)
    }
}

/// Groups FASTQ records from multiple synchronized input streams into templates.
///
/// This grouper expects decompressed bytes from multiple FASTQ files,
/// provided via `add_bytes_for_stream`. It parses records and groups them by
/// read name into templates.
pub struct FastqGrouper {
    /// Number of input streams.
    num_inputs: usize,
    /// Leftover bytes for each input stream.
    leftovers: Vec<Vec<u8>>,
    /// Parsed but not yet grouped records for each stream.
    pending_records: Vec<VecDeque<FastqRecord>>,
}

impl FastqGrouper {
    /// Create a new FASTQ grouper for the specified number of input streams.
    #[must_use]
    pub fn new(num_inputs: usize) -> Self {
        log::debug!("FastqGrouper::new: num_inputs={num_inputs}");
        Self {
            num_inputs,
            leftovers: vec![Vec::new(); num_inputs],
            pending_records: (0..num_inputs).map(|_| VecDeque::new()).collect(),
        }
    }

    /// Add decompressed bytes from a specific input stream.
    ///
    /// **Note:** This method parses the bytes into records under the caller's lock.
    /// For better parallel scaling, use `add_records_for_stream` with pre-parsed records.
    ///
    /// # Errors
    ///
    /// Returns an error if the stream index is out of range or parsing fails.
    pub fn add_bytes_for_stream(&mut self, stream_idx: usize, data: &[u8]) -> io::Result<()> {
        log::trace!(
            "FastqGrouper::add_bytes_for_stream: stream_idx={}, num_inputs={}, data_len={}",
            stream_idx,
            self.num_inputs,
            data.len()
        );
        if stream_idx >= self.num_inputs {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("Stream index {} out of range (max {})", stream_idx, self.num_inputs - 1),
            ));
        }

        // Combine with leftover
        let combined = if self.leftovers[stream_idx].is_empty() {
            data.to_vec()
        } else {
            let mut combined = std::mem::take(&mut self.leftovers[stream_idx]);
            combined.extend_from_slice(data);
            combined
        };

        // Parse FASTQ records. This is an incremental chunk (more bytes may follow
        // for this stream), so `at_eof = false`: an unterminated final record must
        // be held as leftover and completed by the next chunk, not mistaken for a
        // complete shorter record. `finish` re-parses the final leftover at EOF.
        let (records, leftover) = parse_fastq_records(&combined, false)?;
        self.leftovers[stream_idx] = leftover;

        // Add to pending
        self.pending_records[stream_idx].extend(records);

        Ok(())
    }

    /// Add pre-parsed records directly to a specific input stream.
    ///
    /// This method enables the parallel Parse optimization by accepting already-parsed
    /// records instead of raw bytes. The parsing happens in a parallel step, while
    /// grouping (which requires sequential access) only does the grouping work.
    ///
    /// **This is the key method for fixing the t8 scaling bottleneck.**
    ///
    /// # Errors
    ///
    /// Returns an error if the stream index is out of range.
    pub fn add_records_for_stream(
        &mut self,
        stream_idx: usize,
        records: Vec<FastqRecord>,
    ) -> io::Result<()> {
        log::trace!(
            "FastqGrouper::add_records_for_stream: stream_idx={}, num_inputs={}, records_len={}",
            stream_idx,
            self.num_inputs,
            records.len()
        );
        if stream_idx >= self.num_inputs {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("Stream index {} out of range (max {})", stream_idx, self.num_inputs - 1),
            ));
        }

        // Add directly to pending - no parsing needed!
        self.pending_records[stream_idx].extend(records);

        Ok(())
    }

    /// Check if there are leftover bytes for any stream.
    ///
    /// When using the parallel Parse optimization, this should always return false
    /// because boundary finding handles leftovers separately.
    #[must_use]
    pub fn has_leftover_bytes(&self) -> bool {
        self.leftovers.iter().any(|l| !l.is_empty())
    }

    /// Try to emit complete templates (records from all streams with matching names).
    ///
    /// # Errors
    ///
    /// Returns an error if FASTQ files are out of sync (mismatched read names).
    ///
    /// # Panics
    ///
    /// Panics if a pending record queue is unexpectedly empty after checking non-emptiness.
    pub fn drain_complete_templates(&mut self) -> io::Result<Vec<FastqTemplate>> {
        let mut templates = Vec::new();

        // Keep emitting while we have at least one record in each stream
        while self.pending_records.iter().all(|q| !q.is_empty()) {
            // Validate names match and get base_name (in block so names is dropped before pop)
            let base_name = {
                // Peek at the first record from each stream and canonicalize its name,
                // rejecting an empty one with the same guard as the pipeline zip step
                // (`zip_streams`), so two empty names never compare equal as in sync.
                let bases: Vec<&[u8]> = self
                    .pending_records
                    .iter()
                    .enumerate()
                    .map(|(i, q)| {
                        let name = q
                            .front()
                            .expect("pending queue must be non-empty inside all-non-empty loop")
                            .name();
                        canonical_read_name(name)
                            .map_err(|e| io::Error::new(e.kind(), format!("FASTQ stream {i}: {e}")))
                    })
                    .collect::<io::Result<_>>()?;

                // Copy base_name immediately
                let base_name = bases[0].to_vec();

                // Validate all names match (strip /1, /2 suffixes for comparison)
                for (i, &other_base) in bases.iter().enumerate().skip(1) {
                    if base_name != other_base {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "FASTQ files out of sync: stream 0 has '{}', stream {} has '{}'",
                                String::from_utf8_lossy(&base_name),
                                i,
                                String::from_utf8_lossy(other_base),
                            ),
                        ));
                    }
                }

                base_name // bases dropped here
            };

            // Pop records from all streams
            let records: Vec<_> = self
                .pending_records
                .iter_mut()
                .map(|q| {
                    q.pop_front()
                        .expect("pending queue must be non-empty inside all-non-empty loop")
                })
                .collect();

            templates.push(FastqTemplate { name: base_name, records });
        }

        Ok(templates)
    }

    /// Check if there are pending records or leftover bytes.
    #[must_use]
    pub fn has_pending(&self) -> bool {
        self.leftovers.iter().any(|l| !l.is_empty())
            || self.pending_records.iter().any(|q| !q.is_empty())
    }

    /// Finish processing and return any remaining template.
    ///
    /// # Errors
    ///
    /// Returns an error if there is incomplete or unmatched data at EOF.
    pub fn finish(&mut self) -> io::Result<Option<FastqTemplate>> {
        // At EOF, re-parse each stream's leftover with `at_eof = true` so a
        // complete final record whose quality line lacks a terminating newline is
        // accepted (matching the sibling `SimdFastqReader` and fgbio). During
        // streaming these bytes were held back (`add_bytes_for_stream` parses with
        // `at_eof = false`); a genuinely truncated leftover stays as leftover and
        // is rejected by the "Incomplete FASTQ record at EOF" check below.
        for stream_idx in 0..self.num_inputs {
            if !self.leftovers[stream_idx].is_empty() {
                let leftover = std::mem::take(&mut self.leftovers[stream_idx]);
                let (records, remaining) = parse_fastq_records(&leftover, true)?;
                self.pending_records[stream_idx].extend(records);
                self.leftovers[stream_idx] = remaining;
            }
        }

        // Check for any remaining complete templates
        let templates = self.drain_complete_templates()?;
        if templates.len() == 1 {
            return Ok(templates.into_iter().next());
        } else if templates.len() > 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Multiple templates remaining at finish",
            ));
        }

        // Check for incomplete data
        if self.leftovers.iter().any(|l| !l.is_empty()) {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "Incomplete FASTQ record at EOF",
            ));
        }

        if self.pending_records.iter().any(|q| !q.is_empty()) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "Unmatched FASTQ records at EOF - files out of sync",
            ));
        }

        Ok(None)
    }
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_single_record_grouper_empty() {
        let mut grouper = SingleRecordGrouper::with_header(noodles::sam::Header::default());
        assert!(!grouper.has_pending());

        let result = grouper.finish().expect("finish should succeed");
        assert!(result.is_none());
    }

    #[test]
    fn test_single_raw_record_grouper_empty() {
        let mut grouper = SingleRawRecordGrouper::new();
        assert!(!grouper.has_pending());

        let result = grouper.finish().expect("finish should succeed");
        assert!(result.is_none());
    }

    #[test]
    fn test_single_raw_record_grouper_emits_each_record() {
        use fgumi_bam_io::{DecodedRecord, GroupKey};

        let mut grouper = SingleRawRecordGrouper::new();
        let raw1 = RawRecord::from(vec![1u8; 36]);
        let raw2 = RawRecord::from(vec![2u8; 36]);
        let records = vec![
            DecodedRecord::from_raw_bytes(raw1.clone(), GroupKey::default()),
            DecodedRecord::from_raw_bytes(raw2.clone(), GroupKey::default()),
        ];

        let groups = grouper.add_records(records).expect("add_records should succeed");
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0], raw1);
        assert_eq!(groups[1], raw2);
    }

    // FastqGrouper tests
    #[test]
    fn test_fastq_grouper_paired() {
        let mut grouper = FastqGrouper::new(2);

        // Add R1 record
        grouper
            .add_bytes_for_stream(0, b"@read1/1\nACGT\n+\nIIII\n")
            .expect("add_bytes_for_stream failed");
        // Add R2 record
        grouper
            .add_bytes_for_stream(1, b"@read1/2\nTGCA\n+\nJJJJ\n")
            .expect("add_bytes_for_stream failed");

        let templates =
            grouper.drain_complete_templates().expect("drain_complete_templates failed");
        assert_eq!(templates.len(), 1);
        assert_eq!(templates[0].name, b"read1");
        assert_eq!(templates[0].records.len(), 2);
        assert_eq!(templates[0].records[0].sequence(), b"ACGT");
        assert_eq!(templates[0].records[1].sequence(), b"TGCA");
    }

    #[test]
    fn test_fastq_grouper_multiple_templates() {
        let mut grouper = FastqGrouper::new(2);

        // Add multiple R1 records
        grouper
            .add_bytes_for_stream(0, b"@read1/1\nACGT\n+\nIIII\n@read2/1\nAAAA\n+\nIIII\n")
            .expect("add_bytes_for_stream should succeed for R1");
        // Add multiple R2 records
        grouper
            .add_bytes_for_stream(1, b"@read1/2\nTGCA\n+\nJJJJ\n@read2/2\nTTTT\n+\nJJJJ\n")
            .expect("add_bytes_for_stream should succeed for R2");

        let templates =
            grouper.drain_complete_templates().expect("drain_complete_templates failed");
        assert_eq!(templates.len(), 2);
        assert_eq!(templates[0].name, b"read1");
        assert_eq!(templates[1].name, b"read2");
    }

    #[test]
    fn test_fastq_grouper_partial_then_complete() {
        let mut grouper = FastqGrouper::new(2);

        // Add R1 record only
        grouper
            .add_bytes_for_stream(0, b"@read1/1\nACGT\n+\nIIII\n")
            .expect("add_bytes_for_stream failed");

        // No complete templates yet
        let templates =
            grouper.drain_complete_templates().expect("drain_complete_templates failed");
        assert!(templates.is_empty());
        assert!(grouper.has_pending());

        // Now add R2 record
        grouper
            .add_bytes_for_stream(1, b"@read1/2\nTGCA\n+\nJJJJ\n")
            .expect("add_bytes_for_stream failed");

        let templates =
            grouper.drain_complete_templates().expect("drain_complete_templates failed");
        assert_eq!(templates.len(), 1);
    }

    #[test]
    fn test_fastq_grouper_finish_empty() {
        let mut grouper = FastqGrouper::new(2);
        let result = grouper.finish().expect("finish should succeed");
        assert!(result.is_none());
    }

    /// `add_bytes_for_stream` feeds *incremental* chunks: a chunk boundary can
    /// fall in the middle of a record, and the tail must be held as leftover until
    /// the next chunk completes it. If the parser treated a chunk's unterminated
    /// final quality bytes as a complete record, a boundary landing mid-quality
    /// would compute a short quality span and reject the (valid) record with a
    /// spurious `Sequence length != quality length` error — or, at an exact
    /// boundary, silently truncate it. The chunk here splits the valid record
    /// `@r/1\nACGT\n+\nIIII\n` after two of its four quality bytes; the grouper
    /// must hold the partial record and reassemble the full `qual=IIII` record.
    #[test]
    fn add_bytes_for_stream_holds_unterminated_record_across_chunks() {
        let mut grouper = FastqGrouper::new(1);
        grouper
            .add_bytes_for_stream(0, b"@r/1\nACGT\n+\nII")
            .expect("a mid-quality chunk boundary must be held as leftover, not rejected");
        grouper.add_bytes_for_stream(0, b"II\n").expect("second chunk should complete the record");

        let template = grouper
            .finish()
            .expect("finish should succeed")
            .expect("one reassembled template expected");
        assert_eq!(template.records[0].sequence(), b"ACGT");
        assert_eq!(
            template.records[0].quality(),
            b"IIII",
            "the quality split across the chunk boundary must be reassembled, not truncated"
        );
    }

    /// A complete final record whose quality line lacks a terminating newline is
    /// still valid FASTQ (fgbio's `lines.take(4)` accepts it, as does the sibling
    /// `SimdFastqReader`). Fed as a single final chunk, the grouper must accept it
    /// at `finish()` rather than rejecting it as "Incomplete FASTQ record at EOF".
    #[test]
    fn finish_accepts_unterminated_final_record() {
        let mut grouper = FastqGrouper::new(1);
        grouper
            .add_bytes_for_stream(0, b"@r/1\nACGT\n+\nIIII")
            .expect("add_bytes_for_stream should succeed");

        let template = grouper
            .finish()
            .expect("finish should accept an unterminated final record")
            .expect("one final template expected");
        assert_eq!(template.records[0].sequence(), b"ACGT");
        assert_eq!(template.records[0].quality(), b"IIII");
    }

    #[test]
    fn test_fastq_grouper_out_of_sync() {
        let mut grouper = FastqGrouper::new(2);

        // Add mismatched records
        grouper
            .add_bytes_for_stream(0, b"@read1/1\nACGT\n+\nIIII\n")
            .expect("add_bytes_for_stream failed");
        grouper
            .add_bytes_for_stream(1, b"@read2/2\nTGCA\n+\nJJJJ\n")
            .expect("add_bytes_for_stream failed");

        let result = grouper.drain_complete_templates();
        assert!(result.is_err());
        assert!(result.unwrap_err().to_string().contains("out of sync"));
    }

    #[test]
    fn test_fastq_grouper_rejects_mismatched_underscore_pair() {
        // Behavior tradeoff: read-name sync-validation strips only a trailing
        // '/' + single digit (fgbio FastqSource parity), NOT '_1'/'_2'. So a
        // genuinely mismatched pair — `read_1` on stream 0 and `read_2` on
        // stream 1 — no longer collapses to a shared base name and is correctly
        // rejected as out of sync. Under the previous over-lenient rule the
        // '_1'/'_2' suffixes were stripped, both became `read`, and the mismatch
        // was silently accepted. The cost of this correctness fix is that
        // non-standard paired FASTQs legitimately using '_1'/'_2' suffixes are
        // now rejected too — this matches fgbio, which also rejects them.
        let mut grouper = FastqGrouper::new(2);
        grouper
            .add_bytes_for_stream(0, b"@read_1\nACGT\n+\nIIII\n")
            .expect("add_bytes_for_stream failed");
        grouper
            .add_bytes_for_stream(1, b"@read_2\nTGCA\n+\nJJJJ\n")
            .expect("add_bytes_for_stream failed");

        let result = grouper.drain_complete_templates();
        assert!(result.is_err());
        assert!(result.unwrap_err().to_string().contains("out of sync"));
    }

    // ========================================================================
    // RecordPositionGrouper tests
    // ========================================================================

    use fgumi_raw_bam::{SamBuilder as RawSamBuilder, SamTag, flags as raw_flags};
    use rstest::rstest;

    /// Helper: create a `DecodedRecord` with the given `GroupKey` and flags/tags.
    fn make_decoded(
        key: GroupKey,
        paired: bool,
        first_segment: bool,
        mc: Option<&str>,
    ) -> DecodedRecord {
        use fgumi_raw_bam::testutil::encode_op;
        let mut flags: u16 = 0;
        if paired {
            flags |= raw_flags::PAIRED;
        }
        if first_segment {
            flags |= raw_flags::FIRST_SEGMENT;
        }
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(b"ACGT")
            .qualities(&[30; 4])
            .flags(flags)
            .ref_id(0)
            .pos(99) // alignment_start=100 in 1-based => 0-based pos=99
            .cigar_ops(&[encode_op(0, 4)]);
        if let Some(mc_val) = mc {
            b.add_string_tag(SamTag::MC, mc_val.as_bytes());
        }
        DecodedRecord::from_raw_bytes(b.build(), key)
    }

    /// Helper: create a secondary/supplementary `DecodedRecord` with UNKNOWN key.
    fn make_secondary_decoded(name_hash: u64) -> DecodedRecord {
        let key = GroupKey { name_hash, ..GroupKey::default() };
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1").sequence(b"ACGT").qualities(&[30; 4]).flags(raw_flags::SECONDARY);
        DecodedRecord::from_raw_bytes(b.build(), key)
    }

    /// Helper: create a secondary/supplementary `DecodedRecord` carrying a
    /// *resolved* position key (real `ref_id1`), as `tc`-tag keying produces for
    /// template-coordinate input. `flag` selects SECONDARY or SUPPLEMENTARY, and
    /// `name` sets the read name (its match against a preceding record's name
    /// drives the dedup-mode QNAME coalescing path).
    fn make_sec_supp_decoded(flag: u16, name: &[u8], key: GroupKey) -> DecodedRecord {
        let mut b = RawSamBuilder::new();
        b.read_name(name).sequence(b"ACGT").qualities(&[30; 4]).flags(flag);
        DecodedRecord::from_raw_bytes(b.build(), key)
    }

    #[rstest]
    #[case::terminal_unmapped(
        GroupKey::single(GroupKey::UNKNOWN_REF, GroupKey::UNKNOWN_POS, 0, 0, 0, 1),
        raw_flags::UNMAPPED,
        1
    )]
    #[case::name_only_secondary(GroupKey::default(), raw_flags::SECONDARY, 0)]
    fn default_grouper_distinguishes_terminal_and_name_only_keys(
        #[case] key: GroupKey,
        #[case] flag: u16,
        #[case] expected_records: usize,
    ) {
        let mut grouper = RecordPositionGrouper::new();
        let record = make_sec_supp_decoded(flag, b"read", key);
        let mut groups = grouper.add_records(vec![record]).unwrap();
        groups.extend(grouper.finish().unwrap());
        assert_eq!(groups.iter().map(|group| group.records.len()).sum::<usize>(), expected_records);
    }

    /// Leaving a mapped primary out of the output would lose it silently, so the
    /// default grouper refuses one it has no position for.
    #[test]
    fn default_grouper_rejects_a_mapped_primary_without_a_position() {
        let mut grouper = RecordPositionGrouper::new();
        let record = make_sec_supp_decoded(0, b"lost", GroupKey::default());
        let error = grouper.add_records(vec![record]).unwrap_err().to_string();
        assert!(error.contains("'lost'") && error.contains("CIGAR"), "{error}");
    }

    /// Helper: a mapped, forward, unpaired record at `(tid, pos0)` (0-based),
    /// with a distinct read name/`name_hash` per `idx`. Used by the `--verify`
    /// tests, whose template-coordinate order is driven purely by `(tid, pos0)`.
    fn make_mapped_forward(tid: i32, pos0: i32, idx: usize) -> DecodedRecord {
        use fgumi_raw_bam::testutil::encode_op;
        let name = format!("read{idx}");
        let mut b = RawSamBuilder::new();
        b.read_name(name.as_bytes())
            .sequence(b"ACGT")
            .qualities(&[30; 4])
            .flags(0) // unpaired, mapped, forward
            .ref_id(tid)
            .pos(pos0)
            .cigar_ops(&[encode_op(0, 4)]);
        let key = GroupKey::single(tid, pos0 + 1, 0, 0, 0, idx as u64 + 1);
        DecodedRecord::from_raw_bytes(b.build(), key)
    }

    /// Helper: a mapped, forward SECONDARY record at `(tid, pos0)` with a resolved
    /// real position in its raw bytes but an UNKNOWN `GroupKey` (as decode assigns
    /// sec/supp), so grouping's skip fires on it. Used to prove `--verify` checks
    /// order *before* the skip.
    fn make_secondary_at(tid: i32, pos0: i32, idx: usize) -> DecodedRecord {
        use fgumi_raw_bam::testutil::encode_op;
        let name = format!("sec{idx}");
        let mut b = RawSamBuilder::new();
        b.read_name(name.as_bytes())
            .sequence(b"ACGT")
            .qualities(&[30; 4])
            .flags(raw_flags::SECONDARY)
            .ref_id(tid)
            .pos(pos0)
            .cigar_ops(&[encode_op(0, 4)]);
        let key = GroupKey { name_hash: idx as u64 + 1, ..GroupKey::default() };
        DecodedRecord::from_raw_bytes(b.build(), key)
    }

    /// Feed a sequence of `(tid, pos0)` records to a `--verify`-enabled grouper
    /// and return the first ordering error, if any.
    fn run_verify(positions: &[(i32, i32)], grouper: &mut RecordPositionGrouper) -> io::Result<()> {
        for (idx, &(tid, pos0)) in positions.iter().enumerate() {
            grouper.add_record(make_mapped_forward(tid, pos0, idx))?;
        }
        grouper.finish()?;
        Ok(())
    }

    /// `--verify` accepts input in strict template-coordinate order (ties and
    /// ascending positions across references) and rejects the first record that
    /// sorts before its predecessor. Ordering is by `(tid, unclipped-5' pos)`.
    #[rstest]
    #[case::ascending_same_ref(&[(0, 100), (0, 200), (0, 300)], true)]
    #[case::equal_positions_ok(&[(0, 100), (0, 100), (0, 100)], true)]
    #[case::ascending_across_refs(&[(0, 500), (1, 100), (1, 200)], true)]
    #[case::descending_same_ref(&[(0, 300), (0, 100)], false)]
    #[case::descending_ref(&[(1, 100), (0, 100)], false)]
    #[case::regression_after_run(&[(0, 100), (0, 200), (0, 150)], false)]
    fn record_position_grouper_verify_order(
        #[case] positions: &[(i32, i32)],
        #[case] should_pass: bool,
    ) {
        let header = noodles::sam::Header::default();
        let mut grouper = RecordPositionGrouper::new();
        grouper.enable_verify(&header);
        let result = run_verify(positions, &mut grouper);
        assert_eq!(
            result.is_ok(),
            should_pass,
            "verify result {result:?} did not match expected pass={should_pass}"
        );
        if let Err(e) = result {
            assert_eq!(e.kind(), io::ErrorKind::InvalidData);
            let msg = e.to_string();
            assert!(
                msg.contains("template-coordinate sort order"),
                "error should name the ordering requirement, got: {msg}"
            );
        }
    }

    /// A full pair's R1, forward at `(0, 100)` (0-based) with its mate reverse at `(0, 300)`.
    fn make_full_pair_r1() -> DecodedRecord {
        use fgumi_raw_bam::testutil::encode_op;
        let mut b = RawSamBuilder::new();
        b.read_name(b"full")
            .sequence(b"ACGT")
            .qualities(&[30; 4])
            .flags(raw_flags::PAIRED | raw_flags::FIRST_SEGMENT | raw_flags::MATE_REVERSE)
            .ref_id(0)
            .pos(100)
            .mate_ref_id(0)
            .mate_pos(300)
            .cigar_ops(&[encode_op(0, 4)])
            .add_string_tag(SamTag::MC, b"4M");
        let key = GroupKey::paired(0, 101, 0, 0, 304, 1, 0, 0, 1);
        DecodedRecord::from_raw_bytes(b.build(), key)
    }

    /// The mapped read of a half-mapped pair without `tc`, forward at `(0, 100)` (0-based): the
    /// lower end of the full pair of [`make_full_pair_r1`].
    fn make_half_mapped_r1() -> DecodedRecord {
        use fgumi_raw_bam::testutil::encode_op;
        let mut b = RawSamBuilder::new();
        b.read_name(b"half")
            .sequence(b"ACGT")
            .qualities(&[30; 4])
            .flags(raw_flags::PAIRED | raw_flags::FIRST_SEGMENT | raw_flags::MATE_UNMAPPED)
            .ref_id(0)
            .pos(100)
            .mate_ref_id(0)
            .mate_pos(100)
            .cigar_ops(&[encode_op(0, 4)]);
        let key = GroupKey::single(0, 101, 0, 0, 0, 2);
        DecodedRecord::from_raw_bytes(b.build(), key)
    }

    /// `--verify` checks the standard order, where a half-mapped pair without `tc` sorts after the
    /// full pairs at its end.
    #[rstest]
    #[case::half_after(false, true)]
    #[case::half_first(true, false)]
    fn record_position_grouper_verify_places_unstamped_half_mapped_after_pairs(
        #[case] half_first: bool,
        #[case] should_pass: bool,
    ) {
        let header = noodles::sam::Header::default();
        let mut grouper = RecordPositionGrouper::new();
        grouper.enable_verify(&header);
        let records = if half_first {
            [make_half_mapped_r1(), make_full_pair_r1()]
        } else {
            [make_full_pair_r1(), make_half_mapped_r1()]
        };
        let result = records.into_iter().try_for_each(|r| grouper.add_record(r).map(|_| ()));
        assert_eq!(result.is_ok(), should_pass, "{result:?}");
    }

    /// Without `--verify`, an out-of-order stream is grouped without error — the
    /// verifier is the only thing that rejects it, proving the guard is what bites.
    #[test]
    fn record_position_grouper_without_verify_accepts_out_of_order() {
        let mut grouper = RecordPositionGrouper::new();
        run_verify(&[(0, 300), (0, 100)], &mut grouper)
            .expect("no verifier: out-of-order input must not be rejected");
    }

    /// `--verify` composes with `with_secondary_supplementary`: in-order primaries
    /// still pass with sec/supp inclusion enabled.
    #[test]
    fn record_position_grouper_verify_composes_with_secondary_supplementary() {
        let header = noodles::sam::Header::default();
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
        grouper.enable_verify(&header);
        run_verify(&[(0, 100), (0, 200), (0, 300)], &mut grouper)
            .expect("in-order input must pass verification with sec/supp inclusion");
    }

    /// An out-of-order secondary read is rejected by `--verify` in BOTH grouper
    /// modes:
    /// - `new()` (group): sec/supp are skipped, but verify runs BEFORE the skip, so
    ///   the out-of-order secondary is still caught — pinning the check-before-skip
    ///   placement (moving the check after the skip would let it through).
    /// - `with_secondary_supplementary()` (dedup): sec/supp are included, and are
    ///   order-checked like any record — this is the mode dedup always runs in
    ///   production, so it must catch out-of-order sec/supp reads too.
    #[rstest]
    #[case::group_mode_skips_but_verify_checks_first(false)]
    #[case::dedup_mode_includes_and_checks(true)]
    fn record_position_grouper_verify_rejects_out_of_order_secondary(
        #[case] include_secondary_supplementary: bool,
    ) {
        let header = noodles::sam::Header::default();
        let mut grouper = if include_secondary_supplementary {
            RecordPositionGrouper::with_secondary_supplementary()
        } else {
            RecordPositionGrouper::new()
        };
        grouper.enable_verify(&header);

        grouper.add_record(make_mapped_forward(0, 299, 0)).expect("in-order primary is accepted");
        // A SECONDARY read whose raw tid/pos (chr0:100) sorts before the primary
        // (chr0:300).
        let err = grouper
            .add_record(make_secondary_at(0, 99, 1))
            .expect_err("an out-of-order secondary read must be rejected under --verify");
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(
            err.to_string().contains("template-coordinate sort order"),
            "error should name the ordering requirement, got: {err}"
        );
    }

    /// Extract the template-coordinate key the verifier uses, for the property
    /// tests' oracle. Keys on `CB` and uses the fixed-seed hasher, exactly as
    /// [`OrderVerifier`] does.
    fn oracle_key(
        rec: &DecodedRecord,
        lib: &LibraryLookup,
        hasher: &ahash::RandomState,
    ) -> TemplateKey {
        extract_template_key_inline(
            rec.record(),
            lib,
            Some(fgumi_raw_bam::SamTag::CB),
            hasher,
            TidLayout::Narrow,
        )
    }

    proptest::proptest! {
        /// Fuzz the verifier's fold over random `(tid, pos)` streams (arbitrary
        /// orders, shuffles, and ties): `--verify` accepts a stream IFF it is
        /// non-decreasing under the template-coordinate key (`core_cmp`) — i.e. it
        /// rejects EVERY out-of-order arrangement, not just the hand-picked shapes
        /// above. This exercises the control flow (prev-key tracking, checking
        /// every adjacent pair, no per-position state reset, fail-fast on the first
        /// violation) against the pure "is it sorted?" predicate. Key extraction
        /// and `core_cmp` are themselves pinned in fgumi-sort's own suite; this
        /// pins the verifier's fold, which is the code this change adds.
        #[test]
        fn verify_accepts_iff_key_nondecreasing(
            seq in proptest::collection::vec((0i32..4, 0i32..500), 1..40)
        ) {
            let header = noodles::sam::Header::default();
            let records: Vec<DecodedRecord> =
                seq.iter().enumerate().map(|(i, &(tid, pos))| make_mapped_forward(tid, pos, i)).collect();

            // Oracle: is the stream non-decreasing under the same key/comparison?
            let lib = LibraryLookup::from_header(&header);
            let hasher = cb_hasher();
            let keys: Vec<TemplateKey> =
                records.iter().map(|r| oracle_key(r, &lib, &hasher)).collect();
            let expected_ok =
                keys.windows(2).all(|w| w[0].core_cmp(&w[1]) != Ordering::Greater);

            let mut grouper = RecordPositionGrouper::new();
            grouper.enable_verify(&header);
            let mut got_ok = true;
            for r in records {
                if grouper.add_record(r).is_err() {
                    got_ok = false;
                    break;
                }
            }
            if got_ok {
                grouper.finish().expect("finish after a fully-accepted stream must succeed");
            }
            proptest::prop_assert_eq!(got_ok, expected_ok);
        }

        /// Any random set of records, once sorted into template-coordinate key
        /// order, is ALWAYS accepted — the verifier never rejects a genuinely
        /// sorted stream, including runs of equal-key ties. The dual of the
        /// property above: shuffle arbitrarily, sort by the key, and it must pass.
        #[test]
        fn verify_accepts_any_key_sorted_stream(
            seq in proptest::collection::vec((0i32..4, 0i32..500), 1..40)
        ) {
            let header = noodles::sam::Header::default();
            let lib = LibraryLookup::from_header(&header);
            let hasher = cb_hasher();
            let mut records: Vec<DecodedRecord> =
                seq.iter().enumerate().map(|(i, &(tid, pos))| make_mapped_forward(tid, pos, i)).collect();
            records.sort_by(|a, b| oracle_key(a, &lib, &hasher).core_cmp(&oracle_key(b, &lib, &hasher)));

            let mut grouper = RecordPositionGrouper::new();
            grouper.enable_verify(&header);
            for r in records {
                proptest::prop_assert!(
                    grouper.add_record(r).is_ok(),
                    "a key-sorted stream must never be rejected by --verify"
                );
            }
            proptest::prop_assert!(grouper.finish().is_ok());
        }
    }

    #[test]
    fn test_record_position_grouper_empty() {
        let mut grouper = RecordPositionGrouper::new();
        assert!(!grouper.has_pending());
        let result = grouper.finish().expect("finish should succeed");
        assert!(result.is_none());
    }

    #[test]
    fn test_record_position_grouper_single_unpaired_record() {
        let mut grouper = RecordPositionGrouper::new();
        let key = GroupKey::single(0, 100, 0, 0, 0, 12345);
        let decoded = make_decoded(key, false, false, None);

        let groups = grouper.add_records(vec![decoded]).expect("add_records should succeed");
        assert!(groups.is_empty()); // Not emitted yet
        assert!(grouper.has_pending());

        let final_group =
            grouper.finish().expect("finish should succeed").expect("should emit final group");
        assert_eq!(final_group.records.len(), 1);
        assert_eq!(final_group.group_key.ref_id1, 0);
        assert_eq!(final_group.group_key.pos1, 100);
    }

    #[test]
    fn test_record_position_grouper_same_position_multiple_records() {
        let mut grouper = RecordPositionGrouper::new();
        let key1 = GroupKey::paired(0, 100, 0, 0, 200, 1, 0, 0, 11111);
        let key2 = GroupKey::paired(0, 100, 0, 0, 200, 1, 0, 0, 22222);
        let key3 = GroupKey::paired(0, 100, 0, 0, 200, 1, 0, 0, 33333);

        let records = vec![
            make_decoded(key1, true, true, Some("4M")),
            make_decoded(key2, true, true, Some("4M")),
            make_decoded(key3, true, true, Some("4M")),
        ];

        let groups = grouper.add_records(records).expect("add_records should succeed");
        assert!(groups.is_empty()); // All same position — not emitted yet

        let final_group =
            grouper.finish().expect("finish should succeed").expect("should emit final group");
        assert_eq!(final_group.records.len(), 3);
    }

    #[test]
    fn test_record_position_grouper_different_positions() {
        let mut grouper = RecordPositionGrouper::new();
        let key_pos1 = GroupKey::single(0, 100, 0, 0, 0, 11111);
        let key_pos2 = GroupKey::single(0, 200, 0, 0, 0, 22222);
        let key_pos3 = GroupKey::single(0, 300, 0, 0, 0, 33333);

        let records = vec![
            make_decoded(key_pos1, false, false, None),
            make_decoded(key_pos2, false, false, None),
            make_decoded(key_pos3, false, false, None),
        ];

        let groups = grouper.add_records(records).expect("add_records should succeed");
        // First two positions emitted when boundary detected
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].group_key.pos1, 100);
        assert_eq!(groups[0].records.len(), 1);
        assert_eq!(groups[1].group_key.pos1, 200);
        assert_eq!(groups[1].records.len(), 1);

        // Third position still pending
        let final_group =
            grouper.finish().expect("finish should succeed").expect("should emit final group");
        assert_eq!(final_group.group_key.pos1, 300);
    }

    #[test]
    fn test_record_position_grouper_skips_secondary() {
        let mut grouper = RecordPositionGrouper::new();
        let primary_key = GroupKey::single(0, 100, 0, 0, 0, 11111);

        let records = vec![
            make_decoded(primary_key, false, false, None),
            make_secondary_decoded(11111), // Should be skipped
        ];

        let groups = grouper.add_records(records).expect("add_records should succeed");
        assert!(groups.is_empty());

        let final_group =
            grouper.finish().expect("finish should succeed").expect("should emit final group");
        assert_eq!(final_group.records.len(), 1); // Only primary kept
    }

    /// Regression test for issue #901: a secondary/supplementary read that carries
    /// a `tc` tag (stamped by `fgumi zipper` / `fgumi sort` for template-coordinate
    /// ordering) receives a *resolved* position key — a real `ref_id1`, not the
    /// `UNKNOWN_REF` the grouper's original skip keyed off. If such a record is not
    /// filtered it enters position grouping, and when its key differs from a
    /// neighboring group's it breaks the streaming grouper's contiguity assumption,
    /// splitting one molecule's reads across two position groups (inflating the
    /// reported molecule count). It must be dropped by its flags regardless of its
    /// key, matching fgbio and the documented `fgumi group` behavior.
    #[rstest]
    #[case::secondary(raw_flags::SECONDARY)]
    #[case::supplementary(raw_flags::SUPPLEMENTARY)]
    fn test_record_position_grouper_skips_tc_keyed_secondary_supplementary(
        #[case] flag: u16,
        // The sec/supp read must be dropped by its flags whether its resolved
        // position key DIFFERS from the primaries' (500 — left unfiltered it would
        // split the group by breaking stream contiguity) or MATCHES them (100 —
        // left unfiltered it would instead merge in and inflate the group's record
        // count). Both must yield the same clean result, so a future skip that is
        // conditional on the key (e.g. only when it differs) is caught here.
        #[values(500, 100)] sec_supp_pos: i32,
    ) {
        let mut grouper = RecordPositionGrouper::new();

        // Two primary reads at the same position (one molecule's worth of reads),
        // with a tc-keyed sec/supp read placed between them in the stream. The
        // distinct name hashes keep the sec/supp read off the unmapped-mate
        // name-match path so this exercises the flag-based filter specifically.
        let key_primary1 = GroupKey::single(0, 100, 0, 0, 0, 11111);
        let key_primary2 = GroupKey::single(0, 100, 0, 0, 0, 22222);
        let sec_supp_key = GroupKey::single(0, sec_supp_pos, 0, 0, 0, 99999); // real ref_id1

        let primary1 = make_decoded(key_primary1, false, false, None);
        let sec_supp = make_sec_supp_decoded(flag, b"read2", sec_supp_key);
        let primary2 = make_decoded(key_primary2, false, false, None);

        let mut groups = grouper
            .add_records(vec![primary1, sec_supp, primary2])
            .expect("add_records should succeed");
        if let Some(final_group) = grouper.finish().expect("finish should succeed") {
            groups.push(final_group);
        }

        // Both primaries stay in a single position group; the sec/supp read is
        // dropped entirely — it neither forms its own group, splits the primaries
        // across two groups, nor merges into their group.
        assert_eq!(
            groups.len(),
            1,
            "a filtered secondary/supplementary read must not split the primaries across groups"
        );
        assert_eq!(
            groups[0].records.len(),
            2,
            "both primaries must remain in one group, with the sec/supp read excluded"
        );
        for group in &groups {
            for rec in &group.records {
                let record = rec.record();
                assert!(
                    !record.is_secondary() && !record.is_supplementary(),
                    "no secondary/supplementary record should appear in a group"
                );
            }
        }
    }

    /// The dedup path (`with_secondary_supplementary`) must do the opposite of the
    /// `group` path: it *retains* secondary/supplementary reads, coalescing them
    /// into their template's group so the duplicate flag propagates across split
    /// alignments. This pins that retention contract for a tc-keyed (resolved-key)
    /// sec/supp read, so a future change that hoists the flag filter above the
    /// `!include_secondary_supplementary` guard — silently dropping them for dedup
    /// — fails here rather than passing an `is_ok()`-only assertion.
    #[rstest]
    #[case::secondary(raw_flags::SECONDARY)]
    #[case::supplementary(raw_flags::SUPPLEMENTARY)]
    fn test_record_position_grouper_dedup_mode_retains_tc_keyed_secondary_supplementary(
        #[case] flag: u16,
    ) {
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();

        // Primary then a same-QNAME sec/supp read carrying a *resolved* key that
        // differs from the primary's position. Coalescing is by QNAME adjacency to
        // the preceding record, so both must share read name and name_hash.
        let name_hash = 42424;
        let primary_key = GroupKey::single(0, 100, 0, 0, 0, name_hash);
        let sec_supp_key = GroupKey::single(0, 500, 0, 0, 0, name_hash); // resolved, != primary

        let primary = make_decoded(primary_key, false, false, None); // read name "read1"
        let sec_supp = make_sec_supp_decoded(flag, b"read1", sec_supp_key);

        let mut groups =
            grouper.add_records(vec![primary, sec_supp]).expect("add_records should succeed");
        if let Some(final_group) = grouper.finish().expect("finish should succeed") {
            groups.push(final_group);
        }

        // The sec/supp read is retained in the primary's group (not dropped, not
        // split into its own group).
        assert_eq!(groups.len(), 1, "the sec/supp read must coalesce into the primary's group");
        assert_eq!(groups[0].records.len(), 2, "dedup mode must retain the sec/supp read");
        assert!(
            groups[0].records.iter().any(|rec| {
                let record = rec.record();
                record.is_secondary() || record.is_supplementary()
            }),
            "the retained record must be the secondary/supplementary read"
        );
    }

    #[test]
    fn test_record_position_grouper_paired_same_position_key() {
        // R1 and R2 with MC tags produce identical position_key after normalization
        let mut grouper = RecordPositionGrouper::new();
        // Both R1 and R2 normalize to the same position key
        let r1_key = GroupKey::paired(0, 100, 0, 0, 200, 1, 0, 0, 12345);
        let r2_key = GroupKey::paired(0, 100, 0, 0, 200, 1, 0, 0, 12345);
        // position_key() should be identical for r1 and r2
        assert_eq!(r1_key.position_key(), r2_key.position_key());

        let records = vec![
            make_decoded(r1_key, true, true, Some("4M")),
            make_decoded(r2_key, true, false, Some("4M")),
        ];

        let groups = grouper.add_records(records).expect("add_records should succeed");
        assert!(groups.is_empty()); // Same position — all in one group

        let final_group =
            grouper.finish().expect("finish should succeed").expect("should emit final group");
        assert_eq!(final_group.records.len(), 2);
    }

    #[test]
    fn test_record_position_grouper_groups_records_by_position() {
        let mut grouper = RecordPositionGrouper::new();
        // Group 1: 3 records at position 100
        let key1 = GroupKey::single(0, 100, 0, 0, 0, 11111);
        let key2 = GroupKey::single(0, 100, 0, 0, 0, 22222);
        let key3 = GroupKey::single(0, 100, 0, 0, 0, 33333);
        // Group 2: 2 records at position 200
        let key4 = GroupKey::single(0, 200, 0, 0, 0, 44444);
        let key5 = GroupKey::single(0, 200, 0, 0, 0, 55555);
        // Group 3: 1 record at position 300
        let key6 = GroupKey::single(0, 300, 0, 0, 0, 66666);

        let records = vec![
            make_decoded(key1, false, false, None),
            make_decoded(key2, false, false, None),
            make_decoded(key3, false, false, None),
            make_decoded(key4, false, false, None),
            make_decoded(key5, false, false, None),
            make_decoded(key6, false, false, None),
        ];

        let groups = grouper.add_records(records).expect("add_records should succeed");
        assert_eq!(groups.len(), 2);
        assert_eq!(groups[0].records.len(), 3);
        assert_eq!(groups[1].records.len(), 2);

        let final_group =
            grouper.finish().expect("finish should succeed").expect("should emit final group");
        assert_eq!(final_group.records.len(), 1);
    }

    /// A record of template `name` on contig 0 at 0-based `pos` (`10M` unless unmapped), its mate
    /// at 0-based `mate_pos`, with `MC` when its mate is mapped and `tc` if given, keyed by the
    /// real decode path.
    fn decoded_pair_record(
        name: &[u8],
        flags: u16,
        pos: i32,
        mate_pos: i32,
        tc: Option<[i32; 6]>,
    ) -> DecodedRecord {
        use crate::read_info::LibraryIndex;
        use fgumi_bam_io::compute_group_key_from_raw;
        use fgumi_raw_bam::testutil::encode_op;

        let mut b = RawSamBuilder::new();
        b.read_name(name).flags(flags).ref_id(0).pos(pos).mate_ref_id(0).mate_pos(mate_pos);
        if flags & raw_flags::UNMAPPED == 0 {
            b.cigar_ops(&[encode_op(0, 10)]);
        }
        b.sequence(&[b'A'; 10]).qualities(&[30; 10]);
        if flags & raw_flags::MATE_UNMAPPED == 0 {
            b.add_string_tag(SamTag::MC, b"10M");
        }
        if let Some(tc) = tc {
            b.add_array_i32(SamTag::TC, &tc);
        }
        let raw = b.build();
        let key = compute_group_key_from_raw(&raw, &LibraryIndex::default(), None);
        DecodedRecord::from_raw_bytes(raw, key)
    }

    /// A full pair named `name`: R1 forward at 1-based 501, R2 reverse with its 5' end at 801.
    fn full_pair_records(name: &[u8]) -> [DecodedRecord; 2] {
        use raw_flags::{FIRST_SEGMENT, LAST_SEGMENT, MATE_REVERSE, PAIRED, REVERSE};
        [
            decoded_pair_record(name, PAIRED | FIRST_SEGMENT | MATE_REVERSE, 500, 791, None),
            decoded_pair_record(name, PAIRED | LAST_SEGMENT | REVERSE, 791, 500, None),
        ]
    }

    /// A primary of template `name` for the mixed-stamping check: R1 (or R2 with `r2`) of a pair
    /// whose mate is on contig `mate_tid` (`None`: R1 is mapped and R2 unmapped, a half-mapped
    /// template), with `tc` if given, keyed by the real decode path.
    fn stamping_record(
        name: &[u8],
        r2: bool,
        mate_tid: Option<i32>,
        tc: Option<[i32; 6]>,
    ) -> DecodedRecord {
        use crate::read_info::LibraryIndex;
        use fgumi_bam_io::compute_group_key_from_raw;
        use fgumi_raw_bam::testutil::encode_op;
        use raw_flags::{FIRST_SEGMENT, LAST_SEGMENT, MATE_UNMAPPED, PAIRED, UNMAPPED};
        let segment = if r2 { LAST_SEGMENT } else { FIRST_SEGMENT };
        let mut b = RawSamBuilder::new();
        b.read_name(name).sequence(&[b'A'; 10]).qualities(&[30; 10]);
        match mate_tid {
            Some(mate_tid) => {
                let (tid, mate) = if r2 { (mate_tid, 0) } else { (0, mate_tid) };
                b.flags(PAIRED | segment)
                    .ref_id(tid)
                    .pos(500)
                    .mate_ref_id(mate)
                    .mate_pos(500)
                    .cigar_ops(&[encode_op(0, 10)])
                    .add_string_tag(SamTag::MC, b"10M");
            }
            None if r2 => {
                b.flags(PAIRED | segment | UNMAPPED)
                    .ref_id(0)
                    .pos(500)
                    .mate_ref_id(0)
                    .mate_pos(500);
            }
            None => {
                b.flags(PAIRED | segment | MATE_UNMAPPED)
                    .ref_id(0)
                    .pos(500)
                    .mate_ref_id(0)
                    .mate_pos(500)
                    .cigar_ops(&[encode_op(0, 10)]);
            }
        }
        if let Some(tc) = tc {
            b.add_array_i32(SamTag::TC, &tc);
        }
        let raw = b.build();
        let key = compute_group_key_from_raw(&raw, &LibraryIndex::default(), None);
        DecodedRecord::from_raw_bytes(raw, key)
    }

    /// The template-kind of a template for [`stamping_stream`].
    #[derive(Debug, Clone, Copy)]
    enum Stamping {
        /// A half-mapped template stamped with the "first" `tc`.
        HalfStamped,
        /// A half-mapped template without `tc`.
        HalfPlain,
        /// A pair across contigs stamped with the "cross-first" `tc`.
        CrossStamped,
        /// A pair across contigs without `tc`.
        CrossPlain,
        /// The R1 of a pair across contigs without `tc` whose R2 is missing.
        CrossLoneMate,
    }

    /// The primaries of the templates `kinds`, named `t0`, `t1`, ... in order.
    fn stamping_stream(kinds: &[Stamping]) -> Vec<DecodedRecord> {
        use fgumi_raw_bam::TemplateCoordinateTag as Tc;
        let first = Tc::one_primary_first((0, 501, false)).to_values();
        let cross = Tc::cross_first((0, 501, false), (1, 501, false)).to_values();
        kinds
            .iter()
            .enumerate()
            .flat_map(|(i, kind)| {
                let name = format!("t{i}").into_bytes();
                let pair = |mate_tid: Option<i32>, tc: Option<[i32; 6]>| {
                    vec![
                        stamping_record(&name, false, mate_tid, tc),
                        stamping_record(&name, true, mate_tid, tc),
                    ]
                };
                match kind {
                    Stamping::HalfStamped => pair(None, Some(first)),
                    Stamping::HalfPlain => pair(None, None),
                    Stamping::CrossStamped => pair(Some(1), Some(cross)),
                    Stamping::CrossPlain => pair(Some(1), None),
                    Stamping::CrossLoneMate => vec![stamping_record(&name, false, Some(1), None)],
                }
            })
            .collect()
    }

    /// With the warning on, a stream with both a stamped and an unstamped template of one kind
    /// (half-mapped, or across contigs) is warned about once per kind, at the second of them,
    /// naming the stamped and the unstamped read; stamped templates of one kind beside unstamped
    /// ones of the other, and a lone mate across contigs (which zipper never stamps) beside stamped
    /// pairs, are not. Without it nothing is. Every stream is grouped. The flag for the end-of-run
    /// count is set exactly when half-mapped templates are warned about.
    #[rstest]
    #[case::all_stamped(&[Stamping::HalfStamped, Stamping::CrossStamped], &[])]
    #[case::all_plain(&[Stamping::HalfPlain, Stamping::CrossPlain], &[])]
    #[case::half_mixed(
        &[Stamping::HalfStamped, Stamping::HalfPlain, Stamping::HalfPlain],
        &[(fgumi_sort::StampedKind::HalfMapped, "t0", "t1")],
    )]
    #[case::half_mixed_plain_first(
        &[Stamping::HalfPlain, Stamping::HalfStamped],
        &[(fgumi_sort::StampedKind::HalfMapped, "t1", "t0")],
    )]
    #[case::cross_mixed(
        &[Stamping::CrossStamped, Stamping::CrossPlain],
        &[(fgumi_sort::StampedKind::Cross, "t0", "t1")],
    )]
    #[case::cross_mixed_plain_first(
        &[Stamping::CrossPlain, Stamping::CrossStamped],
        &[(fgumi_sort::StampedKind::Cross, "t1", "t0")],
    )]
    #[case::both_kinds_mixed(
        &[Stamping::HalfStamped, Stamping::HalfPlain, Stamping::CrossPlain, Stamping::CrossStamped],
        &[
            (fgumi_sort::StampedKind::HalfMapped, "t0", "t1"),
            (fgumi_sort::StampedKind::Cross, "t3", "t2"),
        ],
    )]
    #[case::kinds_differ(&[Stamping::HalfStamped, Stamping::CrossPlain], &[])]
    #[case::lone_cross_mate(&[Stamping::CrossStamped, Stamping::CrossLoneMate], &[])]
    fn record_position_grouper_warns_on_mixed_stamping(
        #[case] kinds: &[Stamping],
        #[case] expected: &[(fgumi_sort::StampedKind, &str, &str)],
        #[values(false, true)] check: bool,
    ) {
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
        let half_mapped_warned = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false));
        if check {
            grouper.warn_mixed_stamping("group", std::sync::Arc::clone(&half_mapped_warned));
        }
        for record in stamping_stream(kinds) {
            grouper.add_record(record).expect("every stream is grouped");
        }
        let expected: Vec<_> = expected
            .iter()
            .filter(|_| check)
            .map(|&(kind, stamped, unstamped)| fgumi_sort::MixedStamping {
                kind,
                stamped: stamped.as_bytes().to_vec(),
                unstamped: unstamped.as_bytes().to_vec(),
            })
            .collect();
        assert_eq!(grouper.mixed_stamping_reported(), expected.as_slice());
        assert_eq!(
            half_mapped_warned.load(std::sync::atomic::Ordering::Relaxed),
            expected.iter().any(|mixed| mixed.kind == fgumi_sort::StampedKind::HalfMapped)
        );
    }

    /// A joined half-mapped pair written inside a molecule by `group` (its `tc` the molecule's
    /// coordinate) must not split the molecule's position group when that output is grouped
    /// again. Without `tc` it is keyed on its own end and does split it, as before.
    #[rstest]
    #[case::joined_form_tc(Some([0, 501, 0, 0, 801, 3]), 1)]
    #[case::no_tc(None, 3)]
    fn test_record_position_grouper_keeps_joined_half_mapped_pair_in_its_molecule_group(
        #[case] tc: Option<[i32; 6]>,
        #[case] expected_groups: usize,
    ) {
        use raw_flags::{FIRST_SEGMENT, LAST_SEGMENT, MATE_UNMAPPED, PAIRED, UNMAPPED};
        let mut records = Vec::new();
        records.extend(full_pair_records(b"a"));
        records.push(decoded_pair_record(
            b"h",
            PAIRED | FIRST_SEGMENT | MATE_UNMAPPED,
            500,
            500,
            tc,
        ));
        records.push(decoded_pair_record(b"h", PAIRED | LAST_SEGMENT | UNMAPPED, 500, 500, tc));
        records.extend(full_pair_records(b"b"));

        let mut grouper = RecordPositionGrouper::new();
        let mut groups = grouper.add_records(records).expect("add_records should succeed");
        groups.extend(grouper.finish().expect("finish should succeed"));

        assert_eq!(groups.len(), expected_groups);
        let templates: Vec<usize> = groups
            .into_iter()
            .map(|group| build_templates_from_records(group.records).expect("templates").len())
            .collect();
        assert_eq!(templates.iter().sum::<usize>(), 3, "{templates:?}");
    }

    #[test]
    fn test_record_position_grouper_coalesces_unmapped_mate_by_name_hash() {
        // In template-coordinate sort, a mapped R1 and its unmapped R2 are adjacent,
        // but their position keys can differ (e.g. with CB on one mate).
        // The two hand-built keys stand in for that: the records should stay in the
        // same group because they share a read name.
        let mut grouper = RecordPositionGrouper::new();
        let name_hash = 12345_u64;

        // R1: mapped at chr5:100, mate unmapped — no MC tag
        let r1_key = GroupKey::single(5, 100, 0, 0, 0, name_hash);
        let r1 = {
            use fgumi_raw_bam::testutil::encode_op;
            let mut b = RawSamBuilder::new();
            b.read_name(b"read1")
                .sequence(b"ACGT")
                .qualities(&[30; 4])
                .flags(raw_flags::PAIRED | raw_flags::FIRST_SEGMENT | raw_flags::MATE_UNMAPPED)
                .ref_id(5)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)]);
            DecodedRecord::from_raw_bytes(b.build(), r1_key)
        };

        // R2: unmapped, mate mapped, with its mate's CIGAR in MC — different position key
        let r2_key = GroupKey::single(-1, 0, 0, 0, 0, name_hash);
        let r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"read1")
                .sequence(b"TGCA")
                .qualities(&[30; 4])
                .flags(raw_flags::PAIRED | raw_flags::LAST_SEGMENT | raw_flags::UNMAPPED)
                .add_string_tag(SamTag::MC, b"4M");
            DecodedRecord::from_raw_bytes(b.build(), r2_key)
        };

        // Verify position keys differ (this is the bug scenario)
        assert_ne!(r1_key.position_key(), r2_key.position_key());

        let groups = grouper.add_records(vec![r1, r2]).expect("add_records should succeed");
        // Both should be in the same group — no emission yet
        assert!(groups.is_empty());

        let final_group =
            grouper.finish().expect("finish should succeed").expect("should emit final group");
        assert_eq!(final_group.records.len(), 2, "R1 and R2 should be in the same group");
        assert_eq!(final_group.group_key.ref_id1, 5, "Group key should use R1's position");
    }

    #[test]
    fn test_record_position_grouper_does_not_coalesce_different_name_hash() {
        // Records with different name_hashes at different positions should NOT coalesce.
        let mut grouper = RecordPositionGrouper::new();

        let r1_key = GroupKey::single(0, 100, 0, 0, 0, 11111);
        let r2_key = GroupKey::single(0, 200, 0, 0, 0, 22222);

        let records = vec![
            make_decoded(r1_key, false, false, None),
            make_decoded(r2_key, false, false, None),
        ];

        let groups = grouper.add_records(records).expect("add_records should succeed");
        // Position boundary with different name_hash → group emitted
        assert_eq!(groups.len(), 1);
        assert_eq!(groups[0].records.len(), 1);
    }

    /// Build the raw bytes of a paired record, optionally carrying an `MC` tag.
    ///
    /// `prepend_non_z_mc` puts a non-`Z` `MC` entry ahead of the real one, the
    /// one shape where the byte-level scan and decode's aux pass disagree.
    fn build_raw(
        flags: u16,
        pos: i32,
        mc: Option<&str>,
        name: &[u8],
        prepend_non_z_mc: bool,
    ) -> fgumi_raw_bam::RawRecord {
        use fgumi_raw_bam::testutil::encode_op;

        let mut b = RawSamBuilder::new();
        b.read_name(name)
            .sequence(b"ACGT")
            .qualities(&[30; 4])
            .flags(flags)
            .ref_id(0)
            .pos(pos)
            .mate_ref_id(0)
            .mate_pos(pos + 100)
            .cigar_ops(&[encode_op(0, 4)]);
        if prepend_non_z_mc {
            b.add_int_tag(SamTag::MC, 5);
        }
        if let Some(mc_val) = mc {
            b.add_string_tag(SamTag::MC, mc_val.as_bytes());
        }
        b.build()
    }

    /// Build a `DecodedRecord` whose `GroupKey` is derived from its own bytes by
    /// the real decode path, rather than hand-supplied.
    ///
    /// MC validation reads the key that decode produced, so a test that hands in
    /// a key unrelated to the record's bytes proves nothing about the decode →
    /// group contract. Every MC-validation test below builds its record this way.
    fn decoded_via_decode(flags: u16, pos: i32, mc: Option<&str>, name: &[u8]) -> DecodedRecord {
        use crate::read_info::LibraryIndex;
        use fgumi_bam_io::compute_group_key_from_raw;

        let raw = build_raw(flags, pos, mc, name, false);
        let key = compute_group_key_from_raw(&raw, &LibraryIndex::default(), None);
        DecodedRecord::from_raw_bytes(raw, key)
    }

    const PRIMARY_PAIRED: u16 = raw_flags::PAIRED | raw_flags::FIRST_SEGMENT;

    /// The invariant Design C rests on: for every record the grouper validates,
    /// the byte-level MC scan and the decoded key shape agree — **except** for
    /// duplicate `MC` entries, pinned as the last case here.
    ///
    /// That divergence is deliberate and documented on `validate_mc_tag`.
    /// `find_tag_position` matches the first entry with the `MC` name whatever
    /// its type and then rejects it for not being `Z`; `extract_aux_string_tags`
    /// skips non-`Z` entries and finds the second copy. Duplicate aux tags
    /// violate SAM §1.5, and the relaxation only makes validation agree with the
    /// value grouping actually uses.
    #[rstest]
    #[case::mc_present(PRIMARY_PAIRED, Some("4M"), false, true)]
    #[case::mc_absent(PRIMARY_PAIRED, None, false, false)]
    #[case::mc_present_reverse_strands(
        PRIMARY_PAIRED | raw_flags::REVERSE | raw_flags::MATE_REVERSE,
        Some("4M"),
        false,
        true
    )]
    #[case::duplicate_mc_non_z_first(PRIMARY_PAIRED, Some("4M"), true, false)]
    fn test_mc_presence_matches_key_shape(
        #[case] flags: u16,
        #[case] mc: Option<&str>,
        #[case] prepend_non_z_mc: bool,
        #[case] byte_scan_finds_mc: bool,
    ) {
        use crate::read_info::LibraryIndex;
        use fgumi_bam_io::compute_group_key_from_raw;

        let raw = build_raw(flags, 99, mc, b"read1", prepend_non_z_mc);
        let key = compute_group_key_from_raw(&raw, &LibraryIndex::default(), None);

        assert_eq!(
            fgumi_raw_bam::find_mc_tag_in_record(&raw).is_some(),
            byte_scan_finds_mc,
            "byte-level MC scan disagreed with the case table"
        );
        assert_eq!(
            key.has_mate_position(),
            mc.is_some(),
            "decode must resolve a mate position exactly when it can read an MC tag"
        );
    }

    #[rstest]
    // Paired primary, mate mapped, MC present → validates.
    #[case::paired_with_mc(PRIMARY_PAIRED, Some("4M"), true)]
    // Paired primary, mate mapped, no MC → rejected. This is the whole point.
    #[case::paired_without_mc(PRIMARY_PAIRED, None, false)]
    // Mate unmapped: no CIGAR exists to report, so MC absence is expected.
    #[case::mate_unmapped(PRIMARY_PAIRED | raw_flags::MATE_UNMAPPED, None, true)]
    // Read itself unmapped: checked with its mate, once the template is built.
    #[case::self_unmapped(PRIMARY_PAIRED | raw_flags::UNMAPPED, None, true)]
    // Unpaired reads have no mate to describe.
    #[case::unpaired(0, None, true)]
    fn test_record_position_grouper_mc_validation(
        #[case] flags: u16,
        #[case] mc: Option<&str>,
        #[case] expected_ok: bool,
    ) {
        let mut grouper = RecordPositionGrouper::new();
        let decoded = decoded_via_decode(flags, 99, mc, b"read1");

        let result = grouper.add_records(vec![decoded]);
        assert_eq!(result.is_ok(), expected_ok);
        if !expected_ok {
            let err_msg = result.unwrap_err().to_string();
            assert!(err_msg.contains("MC tags"), "Error should mention MC tags: {err_msg}");
        }
    }

    #[test]
    fn test_record_position_grouper_mc_validation_catches_later_missing_mc() {
        // Regression: after a record with a valid MC tag, a later paired primary
        // missing MC must still fail validation (no short-circuit).
        let mut grouper = RecordPositionGrouper::new();
        let ok_record = decoded_via_decode(PRIMARY_PAIRED, 99, Some("4M"), b"readA");
        grouper.add_records(vec![ok_record]).expect("first record with MC should validate");

        let bad_record = decoded_via_decode(PRIMARY_PAIRED, 299, None, b"readB");
        let result = grouper.add_records(vec![bad_record]);
        assert!(result.is_err(), "later paired primary missing MC must fail");
        let err_msg = result.unwrap_err().to_string();
        assert!(err_msg.contains("MC tags"), "Error should mention MC tags: {err_msg}");
    }

    /// `fgumi dedup` builds this grouper with `with_secondary_supplementary()`,
    /// which disables the secondary/supplementary skip in `process_record`. Paired
    /// secondary/supplementary reads therefore reach validation carrying a
    /// default-shaped key, and must not be rejected for lacking an MC tag.
    #[rstest]
    #[case::secondary(PRIMARY_PAIRED | raw_flags::SECONDARY)]
    #[case::supplementary(PRIMARY_PAIRED | raw_flags::SUPPLEMENTARY)]
    fn test_record_position_grouper_dedup_mode_allows_paired_secondary_without_mc(
        #[case] flags: u16,
    ) {
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
        let decoded = decoded_via_decode(flags, 99, None, b"read1");
        assert!(
            !decoded.key.has_mate_position(),
            "precondition: a secondary read without `tc` gets a single-ended key"
        );

        let result = grouper.add_records(vec![decoded]);
        assert!(result.is_ok(), "dedup must accept paired secondary reads without MC tags");
    }

    #[test]
    fn test_record_position_grouper_default_impl() {
        let grouper = RecordPositionGrouper::default();
        assert!(!grouper.has_pending());
    }

    /// `finish` must hand back every record it is still holding, by identity.
    ///
    /// The contract the release-only flush bug broke: the records buffered for
    /// the last position are the records the final group contains. A count-only
    /// assertion would pass on a flush that emitted the wrong records, so this
    /// compares read names.
    #[test]
    fn test_record_position_grouper_finish_emits_every_buffered_record() {
        let mut grouper = RecordPositionGrouper::new();
        for name in [b"readA", b"readB", b"readC"] {
            let decoded = decoded_via_decode(PRIMARY_PAIRED, 99, Some("4M"), name);
            let emitted =
                grouper.add_records(vec![decoded]).expect("records at one position accumulate");
            assert!(emitted.is_empty(), "a single position emits nothing before finish");
        }

        let group = grouper
            .finish()
            .expect("finish must succeed with a group key set")
            .expect("the buffered position must be emitted");
        let names: Vec<Vec<u8>> = group
            .records
            .iter()
            .map(|r| fgumi_raw_bam::read_name(r.raw_bytes()).to_vec())
            .collect();
        assert_eq!(
            names,
            vec![b"readA".to_vec(), b"readB".to_vec(), b"readC".to_vec()],
            "finish must emit exactly the buffered records, in order"
        );
        assert!(!grouper.has_pending(), "a flushed grouper must report nothing pending");
    }

    /// A read of a fully unmapped template, as decoded.
    fn unmapped_read(name: &str, flags: u16) -> DecodedRecord {
        let name_hash = fgumi_bam_io::LibraryIndex::hash_name(Some(name.as_bytes()));
        let key =
            GroupKey::single(GroupKey::UNKNOWN_REF, GroupKey::UNKNOWN_POS, 0, 0, 0, name_hash);
        make_sec_supp_decoded(flags, name.as_bytes(), key)
    }

    const UNMAPPED_R1: u16 = raw_flags::PAIRED
        | raw_flags::UNMAPPED
        | raw_flags::MATE_UNMAPPED
        | raw_flags::FIRST_SEGMENT;
    const UNMAPPED_R2: u16 = raw_flags::PAIRED
        | raw_flags::UNMAPPED
        | raw_flags::MATE_UNMAPPED
        | raw_flags::LAST_SEGMENT;

    fn held(grouper: &RecordPositionGrouper) -> usize {
        grouper.open.iter().map(|group| group.records.len()).sum()
    }

    /// Split, the fully unmapped reads leave as they arrive, and every template leaves whole,
    /// also when its reads are not adjacent or one of them never comes. Otherwise they are one
    /// group.
    #[rstest]
    #[case::pairs(|i| vec![(format!("p{i}"), UNMAPPED_R1), (format!("p{i}"), UNMAPPED_R2)], 2)]
    #[case::unpaired(|i| vec![(format!("u{i}"), raw_flags::UNMAPPED)], 1)]
    #[case::adjacent_reads_of_one_name(|i| vec![(format!("d{i}"), raw_flags::UNMAPPED); 2], 2)]
    #[case::two_pairs_interleaved(
        |i| {
            let (a, b) = (format!("a{i}"), format!("b{i}"));
            vec![
                (a.clone(), UNMAPPED_R1),
                (b.clone(), UNMAPPED_R1),
                (a, UNMAPPED_R2),
                (b, UNMAPPED_R2),
            ]
        },
        4
    )]
    fn splits_fully_unmapped_reads_into_whole_templates(
        #[case] unit: fn(usize) -> Vec<(String, u16)>,
        #[case] unit_len: usize,
        #[values(false, true)] split: bool,
        #[values(false, true)] include_secondary_supplementary: bool,
    ) {
        let mut grouper =
            RecordPositionGrouper { include_secondary_supplementary, ..Default::default() };
        if split {
            grouper.split_unmapped();
        }
        // Reads whose mates never come, before all the others.
        let orphans = (0..3).map(|i| (format!("orphan{i}"), UNMAPPED_R1));
        let input: Vec<_> = orphans.chain((0..1000).flat_map(unit)).collect();

        let mut groups = Vec::new();
        let mut most_held = 0;
        for (name, flags) in &input {
            groups.extend(grouper.add_record(unmapped_read(name, *flags)).unwrap());
            most_held = most_held.max(held(&grouper));
            assert!(grouper.pending_first_record().is_some(), "the last record is always held");
        }
        groups.extend(grouper.finish().unwrap());

        if split {
            assert!(most_held <= UNMAPPED_PART_RECORDS + unit_len, "held {most_held} records");
        } else {
            assert_eq!(groups.len(), 1);
        }
        let mut group_of = AHashMap::new();
        let mut emitted = Vec::new();
        for (index, group) in groups.iter().enumerate() {
            assert!(!group.records.is_empty());
            for record in &group.records {
                let raw = record.raw_bytes();
                let name = String::from_utf8(fgumi_raw_bam::read_name(raw).to_vec()).unwrap();
                assert_eq!(*group_of.entry(name.clone()).or_insert(index), index, "{name} split");
                emitted.push((name, record.record().flags()));
            }
        }
        let mut expected = input;
        expected.sort();
        emitted.sort();
        assert_eq!(emitted, expected);
    }

    /// When few templates are complete, looking for them must not repeat at every record; once
    /// the mates arrive, everything held leaves and little is held again.
    #[test]
    fn splitting_unmapped_reads_backs_off_while_mates_are_missing() {
        let count = UNMAPPED_PART_RECORDS * 5;
        let mut grouper = RecordPositionGrouper::new();
        grouper.split_unmapped();
        let mut groups = Vec::new();
        for i in 0..count {
            groups
                .extend(grouper.add_record(unmapped_read(&format!("r{i}"), UNMAPPED_R1)).unwrap());
        }
        assert_eq!((groups.len(), held(&grouper)), (0, count));
        assert_eq!(grouper.unmapped_part_target, UNMAPPED_PART_RECORDS * 8);

        for i in 0..count {
            groups
                .extend(grouper.add_record(unmapped_read(&format!("r{i}"), UNMAPPED_R2)).unwrap());
        }
        for i in 0..count {
            let name = format!("p{i}");
            for flags in [UNMAPPED_R1, UNMAPPED_R2] {
                groups.extend(grouper.add_record(unmapped_read(&name, flags)).unwrap());
            }
        }
        assert_eq!(grouper.unmapped_part_target, UNMAPPED_PART_RECORDS);
        assert!(held(&grouper) <= UNMAPPED_PART_RECORDS);
        groups.extend(grouper.finish().unwrap());
        assert_eq!(groups.iter().map(|group| group.records.len()).sum::<usize>(), count * 4);
    }

    /// Only plainly unmapped reads are split. Mapped reads at one position stay one group, and
    /// so do unmapped reads held with one that a caller may keep or that sorts elsewhere: with
    /// a mate flagged mapped but not placed, or itself mapped.
    #[rstest]
    #[case::mapped(None)]
    #[case::with_a_mate_flagged_mapped(Some(
        raw_flags::PAIRED | raw_flags::UNMAPPED | raw_flags::FIRST_SEGMENT
    ))]
    #[case::with_a_mapped_read(Some(raw_flags::PAIRED | raw_flags::MATE_UNMAPPED))]
    fn splitting_unmapped_reads_leaves_other_groups_whole(#[case] odd_read: Option<u16>) {
        let count = UNMAPPED_PART_RECORDS * 3;
        let input: Vec<DecodedRecord> = match odd_read {
            None => (0..count).map(|idx| make_mapped_forward(0, 100, idx)).collect(),
            Some(flags) => std::iter::once(unmapped_read("odd", flags))
                .chain((1..count).map(|i| unmapped_read(&format!("u{i}"), raw_flags::UNMAPPED)))
                .collect(),
        };
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
        grouper.split_unmapped();
        assert!(grouper.add_records(input).unwrap().is_empty());
        assert_eq!(grouper.finish().unwrap().unwrap().records.len(), count);
    }

    /// A cell whose unmapped reads end just as a part is due leaves no empty group behind.
    #[rstest]
    fn splitting_unmapped_reads_never_emits_an_empty_group(
        #[values(UNMAPPED_PART_RECORDS - 1, UNMAPPED_PART_RECORDS, UNMAPPED_PART_RECORDS + 1)]
        reads_per_cell: usize,
    ) {
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
        grouper.split_unmapped();
        let mut groups = Vec::new();
        for cell in 1..=3_u64 {
            for i in 0..reads_per_cell {
                let mut read = unmapped_read(&format!("c{cell}r{i}"), raw_flags::UNMAPPED);
                read.key.cell_hash = cell << 40;
                groups.extend(grouper.add_record(read).unwrap());
            }
        }
        groups.extend(grouper.finish().unwrap());
        let mut reads_of = std::collections::BTreeMap::new();
        for group in &groups {
            assert!(!group.records.is_empty());
            assert!(group.records.iter().all(|r| r.key.cell_hash == group.group_key.cell_hash));
            *reads_of.entry(group.group_key.cell_hash).or_insert(0) += group.records.len();
        }
        assert_eq!(reads_of.into_values().collect::<Vec<_>>(), [reads_per_cell; 3]);
    }

    /// A secondary or supplementary read does not stand in for a primary one: its template is
    /// held until the primary read arrives.
    #[rstest]
    #[case::supplementary_mate(&[UNMAPPED_R1, UNMAPPED_R2 | raw_flags::SUPPLEMENTARY], UNMAPPED_R2)]
    #[case::secondary_mate(&[UNMAPPED_R1, UNMAPPED_R2 | raw_flags::SECONDARY], UNMAPPED_R2)]
    #[case::unpaired(
        &[raw_flags::UNMAPPED | raw_flags::SUPPLEMENTARY],
        raw_flags::UNMAPPED
    )]
    fn splitting_unmapped_reads_waits_for_primary_reads(
        #[case] early: &[u16],
        #[case] late_primary: u16,
    ) {
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
        grouper.split_unmapped();
        let others = (0..UNMAPPED_PART_RECORDS * 3).map(|i| (format!("u{i}"), raw_flags::UNMAPPED));
        let input = (early.iter().map(|&flags| ("late".to_string(), flags)))
            .chain(others)
            .chain([("late".to_string(), late_primary)]);

        let mut groups = Vec::new();
        for (name, flags) in input {
            groups.extend(grouper.add_record(unmapped_read(&name, flags)).unwrap());
        }
        assert!(!groups.is_empty(), "the other reads must have been split");
        groups.extend(grouper.finish().unwrap());

        let late_reads: Vec<usize> = (groups.iter())
            .map(|group| {
                let names = group.records.iter().map(|r| fgumi_raw_bam::read_name(r.raw_bytes()));
                names.filter(|&name| name == b"late").count()
            })
            .filter(|&count| count > 0)
            .collect();
        assert_eq!(late_reads, [early.len() + 1]);
    }

    /// Reads waiting for their mates in one group do not raise the limit for the next.
    #[test]
    fn splitting_unmapped_reads_starts_afresh_in_each_group() {
        let mut grouper = RecordPositionGrouper::new();
        grouper.split_unmapped();
        for i in 0..UNMAPPED_PART_RECORDS * 3 {
            grouper.add_record(unmapped_read(&format!("r{i}"), UNMAPPED_R1)).unwrap();
        }
        assert!(grouper.unmapped_part_target > UNMAPPED_PART_RECORDS);
        let mut next_cell = unmapped_read("next", raw_flags::UNMAPPED);
        next_cell.key.cell_hash = 1 << 40;
        assert_eq!(grouper.add_record(next_cell).unwrap().len(), 1);
        assert_eq!(grouper.unmapped_part_target, UNMAPPED_PART_RECORDS);
    }

    /// A forward, unpaired primary named `name` at chr1:`pos` of library `library`, in the
    /// cell with barcode hash `cell_hash`.
    fn make_cell_record(name: &str, pos: i32, library: u16, cell_hash: u64) -> DecodedRecord {
        let name_hash = fgumi_bam_io::LibraryIndex::hash_name(Some(name.as_bytes()));
        let key = GroupKey::single(0, pos, 0, library, cell_hash, name_hash);
        make_sec_supp_decoded(0, name.as_bytes(), key)
    }

    /// Two barcode hashes the wide sort key cannot tell apart, and one it can: they differ in
    /// the highest bit it drops and the lowest it keeps.
    const CELL_A: u64 = 0x1234_5678_9ABC_0000;
    const CELL_B: u64 = CELL_A ^ (1 << (TidLayout::WIDE_CB_DROPPED_BITS - 1));
    const CELL_C: u64 = CELL_A ^ (1 << TidLayout::WIDE_CB_DROPPED_BITS);

    /// Cells whose barcodes the sort cannot tell apart interleave at one position; each still
    /// makes one group there, in order of its first record. Another position, another library
    /// or a cell the sort does tell apart ends the run for good, and input split at any record
    /// groups the same.
    #[rstest]
    #[case::interleaved(
        &[("r1", 100, 0, CELL_A), ("r2", 100, 0, CELL_B), ("r3", 100, 0, CELL_A), ("r4", 100, 0, CELL_B)],
        &["r1 r3", "r2 r4"]
    )]
    #[case::three_cells(
        &[("r1", 100, 0, CELL_A), ("r2", 100, 0, CELL_B), ("r3", 100, 0, CELL_A | 2),
          ("r4", 100, 0, CELL_B), ("r5", 100, 0, CELL_A)],
        &["r1 r5", "r2 r4", "r3"]
    )]
    #[case::three_cells_then_next_position(
        &[("r1", 100, 0, CELL_A), ("r2", 100, 0, CELL_B), ("r3", 100, 0, CELL_A | 2),
          ("r4", 100, 0, CELL_B), ("r5", 101, 0, CELL_A)],
        &["r1", "r2 r4", "r3", "r5"]
    )]
    #[case::next_position_ends_the_run(
        &[("r1", 100, 0, CELL_A), ("r2", 100, 0, CELL_B), ("r3", 101, 0, CELL_A), ("r4", 100, 0, CELL_A)],
        &["r1", "r2", "r3", "r4"]
    )]
    #[case::next_library_ends_the_run(
        &[("r1", 100, 0, CELL_A), ("r2", 100, 0, CELL_B), ("r3", 100, 1, CELL_A), ("r4", 100, 0, CELL_A)],
        &["r1", "r2", "r3", "r4"]
    )]
    #[case::next_cell_ends_the_run(
        &[("r1", 100, 0, CELL_A), ("r2", 100, 0, CELL_B), ("r3", 100, 0, CELL_C), ("r4", 100, 0, CELL_A)],
        &["r1", "r2", "r3", "r4"]
    )]
    fn interleaved_cells_make_one_group_each(
        #[case] input: &[(&str, i32, u16, u64)],
        #[case] expected: &[&str],
        #[values(false, true)] include_secondary_supplementary: bool,
    ) {
        for split in 0..=input.len() {
            let mut grouper =
                RecordPositionGrouper { include_secondary_supplementary, ..Default::default() };
            let mut groups = Vec::new();
            for part in [&input[..split], &input[split..]] {
                let records =
                    part.iter().map(|&(name, pos, lib, cb)| make_cell_record(name, pos, lib, cb));
                groups.extend(grouper.add_records(records.collect()).expect("records group"));
                // `dedup` bounds what is still to come by the first record held.
                let held: Vec<_> = grouper.open.iter().flat_map(|group| &group.records).collect();
                let first_held =
                    input.iter().find(|&&(name, ..)| held.iter().any(|r| record_name(r) == name));
                assert_eq!(
                    grouper.pending_first_record().map(fgumi_raw_bam::read_name),
                    first_held.map(|&(name, ..)| name.as_bytes()),
                    "input split at {split}"
                );
            }
            while let Some(group) = grouper.finish().expect("finish succeeds") {
                groups.push(group);
            }
            assert!(!grouper.has_pending(), "nothing is left behind");

            for group in &groups {
                let key = group.group_key.position_key();
                assert!(group.records.iter().all(|r| r.key.position_key() == key));
            }
            let names: Vec<String> = groups.iter().map(group_read_names).collect();
            assert_eq!(names, expected, "input split at {split}");
        }
    }

    /// The read names of a group's records, in order, separated by spaces.
    fn group_read_names(group: &RawPositionGroup) -> String {
        let names: Vec<_> = group.records.iter().map(record_name).collect();
        names.join(" ")
    }

    fn record_name(record: &DecodedRecord) -> std::borrow::Cow<'_, str> {
        String::from_utf8_lossy(fgumi_raw_bam::read_name(record.raw_bytes()))
    }

    /// A record without its own position joins the template it follows, even when that
    /// template's cell was set aside and resumed.
    #[test]
    fn interleaved_cells_keep_a_template_whole() {
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
        let mut supplementary = make_cell_record("r3", 100, 0, CELL_A);
        supplementary.key =
            GroupKey { name_hash: supplementary.key.name_hash, ..Default::default() };
        let records = vec![
            make_cell_record("r1", 100, 0, CELL_A),
            make_cell_record("r2", 100, 0, CELL_B),
            make_cell_record("r3", 100, 0, CELL_A),
            supplementary,
            make_cell_record("r4", 100, 0, CELL_B),
        ];
        let mut groups = grouper.add_records(records).expect("records group");
        while let Some(group) = grouper.finish().expect("finish succeeds") {
            groups.push(group);
        }
        let names: Vec<String> = groups.iter().map(group_read_names).collect();
        assert_eq!(names, ["r1 r3 r3", "r2 r4"]);
    }

    /// A read group in `LB:unknown` and one without `LB` are one library to the grouper but two
    /// to the sort, so their cells come in two runs, with other libraries between. Each cell
    /// still makes one group per library, in order of its first record. A position that does
    /// not start with a read of no library completes groups as they change.
    #[rstest]
    #[case::two_cells(
        &[("r1", 100, "absent", 1), ("r2", 100, "absent", 2), ("r3", 100, "named", 1), ("r4", 100, "named", 2)],
        &["r1 r3", "r2 r4"], 0, &[false, true]
    )]
    #[case::library_between(
        &[("r1", 100, "absent", 1), ("r2", 100, "other", 1), ("r3", 100, "named", 1)],
        &["r1 r3", "r2"], 0, &[false, true]
    )]
    #[case::next_position(
        &[("r1", 100, "absent", 1), ("r2", 101, "absent", 2), ("r3", 101, "named", 1)],
        &["r1", "r2", "r3"], 1, &[false, false, true]
    )]
    #[case::no_read_group(
        &[("r1", 100, "", 1), ("r2", 100, "", 2), ("r3", 100, "named", 1)],
        &["r1 r3", "r2"], 0, &[false, true]
    )]
    #[case::only_absent(
        &[("r1", 100, "absent", 1), ("r2", 100, "absent", 2), ("r3", 100, "absent", 3)],
        &["r1", "r2", "r3"], 0, &[false; 3]
    )]
    #[case::only_named(
        &[("r1", 100, "named", 1), ("r2", 100, "named", 2), ("r3", 100, "named", 3)],
        &["r1", "r2", "r3"], 2, &[false; 3]
    )]
    #[case::only_other(
        &[("r1", 100, "other", 1), ("r2", 100, "other", 2), ("r3", 100, "other", 3)],
        &["r1", "r2", "r3"], 2, &[false; 3]
    )]
    fn unknown_library_groups_with_missing_library(
        #[case] input: &[(&str, i32, &str, u64)],
        #[case] expected: &[&str],
        #[case] complete_before_end: usize,
        #[case] expected_gathered: &[bool],
    ) {
        use noodles::sam::header::record::value::{Map, map::ReadGroup, map::read_group::tag};
        let library =
            |name| Map::<ReadGroup>::builder().insert(tag::LIBRARY, name).build().unwrap();
        let header = noodles::sam::Header::builder()
            .add_read_group("absent", Map::<ReadGroup>::default())
            .add_read_group("other", library("other"))
            .add_read_group("named", library("unknown"))
            .build();
        let index = fgumi_bam_io::LibraryIndex::from_header(&header).expect("header indexes");
        let record = |&(name, pos, rg, cell): &(&str, i32, &str, u64)| {
            let library_idx = index.get(fgumi_bam_io::LibraryIndex::hash_rg(rg.as_bytes()));
            let name_hash = fgumi_bam_io::LibraryIndex::hash_name(Some(name.as_bytes()));
            let key = GroupKey::single(0, pos, 0, library_idx, cell << 40, name_hash);
            let mut b = RawSamBuilder::new();
            b.read_name(name.as_bytes()).sequence(b"ACGT").qualities(&[30; 4]);
            if !rg.is_empty() {
                b.add_string_tag(SamTag::RG, rg.as_bytes());
            }
            DecodedRecord::from_raw_bytes(b.build(), key)
        };

        let mut grouper = RecordPositionGrouper::new();
        grouper.gather_unknown_library(&header);
        let mut groups =
            grouper.add_records(input.iter().map(record).collect()).expect("records group");
        assert_eq!(groups.len(), complete_before_end);
        while let Some(group) = grouper.finish().expect("finish succeeds") {
            groups.push(group);
        }
        assert!(!grouper.has_pending());
        let names: Vec<String> = groups.iter().map(group_read_names).collect();
        assert_eq!(names, expected);
        let gathered: Vec<bool> = groups.iter().map(|group| group.gathered).collect();
        assert_eq!(gathered, expected_gathered);
    }

    /// Reads with no position can be most of a file, so they are gathered only when `group`
    /// assigns them molecules.
    #[rstest]
    #[case::filtered(false, &["r1", "r2", "r3"], 2)]
    #[case::grouped(true, &["r1 r3", "r2"], 0)]
    fn unmapped_reads_are_gathered_only_if_grouped(
        #[case] group_unmapped: bool,
        #[case] expected: &[&str],
        #[case] complete_before_end: usize,
    ) {
        let mut grouper = RecordPositionGrouper::new();
        grouper.gather_unknown_library(&NAMED_UNKNOWN.parse().unwrap());
        grouper.set_group_unmapped(group_unmapped);
        let unmapped = |cell: u64| {
            let (tid, pos) = (GroupKey::UNKNOWN_REF, GroupKey::UNKNOWN_POS);
            move |name_hash| GroupKey::single(tid, pos, 0, 0, cell << 40, name_hash)
        };
        let records = vec![
            read_group_record("r1", "absent", unmapped(1)),
            read_group_record("r2", "absent", unmapped(2)),
            read_group_record("r3", "named", unmapped(1)),
        ];
        let mut groups = grouper.add_records(records).expect("records group");
        assert_eq!(groups.len(), complete_before_end);
        while let Some(group) = grouper.finish().expect("finish succeeds") {
            groups.push(group);
        }
        let names: Vec<String> = groups.iter().map(group_read_names).collect();
        assert_eq!(names, expected);
    }

    /// Query-grouped input need not keep the unmapped reads of a library and cell together. When
    /// they are to be grouped, coming back to a completed group is an error, not a second group.
    #[rstest]
    #[case::one_cell(&[Some((0, 1)), Some((0, 1))], &["r0 r1"], true)]
    #[case::cells_in_turn(&[Some((0, 1)), Some((0, 2)), Some((0, 3))], &["r0", "r1", "r2"], true)]
    #[case::cells_alternate(&[Some((0, 1)), Some((0, 2)), Some((0, 1))], &["r0", "r1", "r2"], false)]
    #[case::libraries_alternate(
        &[Some((0, 0)), Some((1, 0)), Some((0, 0))], &["r0", "r1", "r2"], false
    )]
    #[case::mapped_between(&[Some((0, 0)), None, Some((0, 0))], &["r0", "r1", "r2"], false)]
    #[case::mapped_around(&[None, Some((0, 0)), None], &["r0", "r1", "r2"], true)]
    fn unmapped_reads_of_a_cell_must_be_together(
        #[case] unmapped: &[Option<(u16, u64)>],
        #[case] expected: &[&str],
        #[case] accepted: bool,
        #[values(false, true)] group_unmapped: bool,
    ) {
        let mut grouper = RecordPositionGrouper::new();
        grouper.set_group_unmapped(group_unmapped);
        let records = (0..).zip(unmapped).map(|(i, &unmapped)| {
            read_group_record(&format!("r{i}"), "rg", |name_hash| match unmapped {
                Some((library, cell)) => {
                    let (tid, pos) = (GroupKey::UNKNOWN_REF, GroupKey::UNKNOWN_POS);
                    GroupKey::single(tid, pos, 0, library, cell << 40, name_hash)
                }
                None => GroupKey::single(0, 100 + i, 0, 0, 0, name_hash),
            })
        });
        let result = grouper.add_records(records.collect());
        if accepted || !group_unmapped {
            let mut groups = result.expect("records group");
            while let Some(group) = grouper.finish().expect("finish succeeds") {
                groups.push(group);
            }
            let names: Vec<String> = groups.iter().map(group_read_names).collect();
            assert_eq!(names, expected);
        } else {
            let error = result.expect_err("the group is split").to_string();
            let read = "unmapped read 'r2' (read group: rg, cell barcode: none)";
            assert!(error.contains(read), "{error}");
            assert!(error.contains("Sort the input with `fgumi sort --order"), "{error}");
        }
    }

    const NAMED_UNKNOWN: &str = "@RG\tID:absent\tSM:s\n@RG\tID:named\tSM:s\tLB:unknown\n";

    fn read_group_record(name: &str, rg: &str, key: impl Fn(u64) -> GroupKey) -> DecodedRecord {
        let mut b = RawSamBuilder::new();
        b.read_name(name.as_bytes()).sequence(b"ACGT").qualities(&[30; 4]);
        b.add_string_tag(SamTag::RG, rg.as_bytes());
        let name_hash = fgumi_bam_io::LibraryIndex::hash_name(Some(name.as_bytes()));
        DecodedRecord::from_raw_bytes(b.build(), key(name_hash))
    }

    /// `dedup` keeps a supplementary read without `tc`, which has only a name. One among the
    /// reads of a gathered position does not split it.
    #[test]
    fn name_only_read_does_not_end_a_gathered_position() {
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
        grouper.gather_unknown_library(&NAMED_UNKNOWN.parse().unwrap());
        let at =
            |pos, cell: u64| move |name_hash| GroupKey::single(0, pos, 0, 0, cell << 40, name_hash);
        let records = vec![
            read_group_record("r1", "absent", at(100, 1)),
            read_group_record("r2", "absent", at(100, 2)),
            read_group_record("x", "absent", |name_hash| GroupKey {
                name_hash,
                ..Default::default()
            }),
            read_group_record("r3", "named", at(100, 1)),
            read_group_record("r4", "named", at(100, 2)),
            read_group_record("r5", "named", at(101, 1)),
        ];
        let groups = grouper.add_records(records).expect("records group");
        let names: Vec<String> = groups.iter().map(group_read_names).collect();
        assert_eq!(names, ["r1 r3", "r2 r4", "x"]);
    }

    /// Decode must hash a barcode as the sort does: the grouper recognises cells the sort
    /// cannot tell apart from the decoded hash alone.
    #[rstest]
    #[case::short(b"A")]
    #[case::ten_x(b"ACGTACGTACGTACGT-1")]
    #[case::long(b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT")]
    fn decoded_cell_hash_is_the_sort_hash(#[case] barcode: &[u8]) {
        let mut b = RawSamBuilder::new();
        b.read_name(b"r1").sequence(b"ACGT").qualities(&[30; 4]);
        b.add_string_tag(ORDER_CELL_TAG, barcode);
        let record = b.build();
        let libraries = LibraryLookup::from_header(&noodles::sam::Header::default());
        let sort_lane = |layout| {
            let cell_tag = Some(ORDER_CELL_TAG);
            let key =
                extract_template_key_inline(&record, &libraries, cell_tag, &cb_hasher(), layout);
            key.cb_hash
        };

        let decoded = fgumi_bam_io::LibraryIndex::hash_cell_barcode(Some(barcode));
        assert_eq!(decoded, sort_lane(TidLayout::Narrow));
        let wide_bits = u64::BITS - TidLayout::WIDE_CB_DROPPED_BITS;
        assert_eq!(
            decoded >> TidLayout::WIDE_CB_DROPPED_BITS,
            sort_lane(TidLayout::Wide) & ((1 << wide_bits) - 1)
        );
    }

    // ========================================================================
    // build_templates_from_records tests
    // ========================================================================

    /// The unmapped read of a half-mapped pair needs `MC`, unless its mate has no 5' end to give.
    #[rstest]
    #[case::with_mc(Some("4M"), Some(true), 0, 99, true)]
    #[case::without_mc(None, Some(true), 0, 99, false)]
    #[case::mate_without_cigar(None, Some(false), 0, 99, true)]
    #[case::mate_record_missing(None, None, 0, 99, false)]
    #[case::mate_at_the_first_base(None, None, 0, 0, false)]
    #[case::mate_without_contig(None, None, -1, 99, true)]
    #[case::mate_without_position(None, None, 0, -1, true)]
    fn build_templates_requires_mc_on_a_half_mapped_pairs_unmapped_read(
        #[case] mc: Option<&str>,
        #[case] mate_has_cigar: Option<bool>,
        #[case] ref_id: i32,
        #[case] pos: i32,
        #[case] ok: bool,
        #[values(false, true)] unmapped_first: bool,
    ) {
        use fgumi_raw_bam::testutil::encode_op;

        let read = |flags: u16, cigar: bool, mc: Option<&str>| {
            let mut b = RawSamBuilder::new();
            b.read_name(b"half").sequence(b"ACGT").qualities(&[30; 4]).ref_id(ref_id).pos(pos);
            b.flags(raw_flags::PAIRED | flags).mate_ref_id(ref_id).mate_pos(pos);
            if cigar {
                b.cigar_ops(&[encode_op(0, 4)]);
            }
            if let Some(mc) = mc {
                b.add_string_tag(SamTag::MC, mc.as_bytes());
            }
            DecodedRecord::from_raw_bytes(b.build(), GroupKey::single(0, 100, 0, 0, 0, 1))
        };
        let mut records = vec![read(raw_flags::LAST_SEGMENT | raw_flags::UNMAPPED, false, mc)];
        records.extend(
            mate_has_cigar.map(|cigar| {
                read(raw_flags::FIRST_SEGMENT | raw_flags::MATE_UNMAPPED, cigar, None)
            }),
        );
        if !unmapped_first {
            records.reverse();
        }

        let error = build_templates_from_records(records).err().map(|e| e.to_string());
        assert_eq!(error.is_none(), ok, "{error:?}");
        assert!(error.is_none_or(|e| e.contains("read 'half' is unmapped") && e.contains("MC")));
    }

    #[test]
    fn test_build_templates_empty() {
        let result = build_templates_from_records(vec![]).expect("build templates from records");
        assert!(result.is_empty());
    }

    #[test]
    fn test_build_templates_single_record() {
        use fgumi_raw_bam::testutil::encode_op;
        let key = GroupKey::single(0, 100, 0, 0, 0, 12345);
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(b"ACGT")
            .qualities(&[30; 4])
            .flags(raw_flags::PAIRED | raw_flags::FIRST_SEGMENT)
            .ref_id(0)
            .pos(99)
            .mapq(60)
            .cigar_ops(&[encode_op(0, 4)]);
        let decoded = DecodedRecord::from_raw_bytes(b.build(), key);

        let templates =
            build_templates_from_records(vec![decoded]).expect("build templates from records");
        assert_eq!(templates.len(), 1);
    }

    #[test]
    fn test_build_templates_paired_same_name_hash() {
        // R1 and R2 with same name_hash should produce one template
        use fgumi_raw_bam::testutil::encode_op;
        let r1_key = GroupKey::paired(0, 100, 0, 0, 200, 1, 0, 0, 12345);
        let r2_key = GroupKey::paired(0, 100, 0, 0, 200, 1, 0, 0, 12345);

        let r1 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"read1")
                .sequence(b"ACGT")
                .qualities(&[30; 4])
                .flags(raw_flags::PAIRED | raw_flags::FIRST_SEGMENT)
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)]);
            DecodedRecord::from_raw_bytes(b.build(), r1_key)
        };
        let r2 = {
            let mut b = RawSamBuilder::new();
            b.read_name(b"read1")
                .sequence(b"TGCA")
                .qualities(&[30; 4])
                .flags(raw_flags::PAIRED | raw_flags::LAST_SEGMENT | raw_flags::REVERSE)
                .ref_id(0)
                .pos(199)
                .cigar_ops(&[encode_op(0, 4)]);
            DecodedRecord::from_raw_bytes(b.build(), r2_key)
        };

        let templates =
            build_templates_from_records(vec![r1, r2]).expect("build templates from records");
        assert_eq!(templates.len(), 1);
    }

    #[test]
    fn test_build_templates_multiple_qnames() {
        // Records with different name_hashes should produce separate templates
        use fgumi_raw_bam::testutil::encode_op;
        let key1 = GroupKey::single(0, 100, 0, 0, 0, 11111);
        let key2 = GroupKey::single(0, 100, 0, 0, 0, 22222);
        let key3 = GroupKey::single(0, 100, 0, 0, 0, 33333);

        let make_rec = |name: &[u8]| {
            let mut b = RawSamBuilder::new();
            b.read_name(name)
                .sequence(b"ACGT")
                .qualities(&[30; 4])
                .flags(0)
                .ref_id(0)
                .pos(99)
                .cigar_ops(&[encode_op(0, 4)]);
            b.build()
        };

        let records: Vec<DecodedRecord> = vec![
            DecodedRecord::from_raw_bytes(make_rec(b"readA"), key1),
            DecodedRecord::from_raw_bytes(make_rec(b"readB"), key2),
            DecodedRecord::from_raw_bytes(make_rec(b"readC"), key3),
        ];

        let templates =
            build_templates_from_records(records).expect("build templates from records");
        assert_eq!(templates.len(), 3);
    }

    #[test]
    fn test_build_templates_from_raw_bytes() {
        use fgumi_bam_io::{DecodedRecord, GroupKey};
        use fgumi_raw_bam;

        let key = GroupKey::single(0, 100, 0, 0, 0, 12345);
        let raw = fgumi_raw_bam::make_bam_bytes(
            0,                                                                  // tid
            100,                                                                // pos
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::FIRST_SEGMENT, // flags
            b"read1",                                                           // name
            &[fgumi_raw_bam::encode_op(0, 4)],                                  // 4M cigar
            4,                                                                  // seq_len
            0,                                                                  // mate_tid
            200,                                                                // mate_pos
            &[],                                                                // aux
        );
        let decoded = DecodedRecord::from_raw_bytes(raw, key);

        let templates =
            build_templates_from_records(vec![decoded]).expect("build templates from records");
        assert_eq!(templates.len(), 1);
    }

    #[test]
    fn test_build_templates_from_raw_bytes_paired() {
        use fgumi_bam_io::{DecodedRecord, GroupKey};
        use fgumi_raw_bam;

        let key1 = GroupKey::paired(0, 100, 0, 0, 200, 1, 0, 0, 12345);
        let key2 = GroupKey::paired(0, 100, 0, 0, 200, 1, 0, 0, 12345);

        let r1 = fgumi_raw_bam::make_bam_bytes(
            0,
            100,
            fgumi_raw_bam::flags::PAIRED | fgumi_raw_bam::flags::FIRST_SEGMENT,
            b"read1",
            &[fgumi_raw_bam::encode_op(0, 4)],
            4,
            0,
            200,
            &[],
        );
        let r2 = fgumi_raw_bam::make_bam_bytes(
            0,
            200,
            fgumi_raw_bam::flags::PAIRED
                | fgumi_raw_bam::flags::LAST_SEGMENT
                | fgumi_raw_bam::flags::REVERSE,
            b"read1",
            &[fgumi_raw_bam::encode_op(0, 4)],
            4,
            0,
            100,
            &[],
        );

        let records =
            vec![DecodedRecord::from_raw_bytes(r1, key1), DecodedRecord::from_raw_bytes(r2, key2)];

        let templates =
            build_templates_from_records(records).expect("build templates from records");
        assert_eq!(templates.len(), 1);
    }

    // ========================================================================
    // RawPositionGroup trait impl tests
    // ========================================================================

    #[test]
    fn test_raw_position_group_batch_weight() {
        let key = GroupKey::single(0, 100, 0, 0, 0, 12345);
        let records = vec![
            make_decoded(GroupKey::single(0, 100, 0, 0, 0, 11111), false, false, None),
            make_decoded(GroupKey::single(0, 100, 0, 0, 0, 22222), false, false, None),
            make_decoded(GroupKey::single(0, 100, 0, 0, 0, 33333), false, false, None),
            make_decoded(GroupKey::single(0, 100, 0, 0, 0, 44444), false, false, None),
        ];
        let group = RawPositionGroup { group_key: key, records, gathered: false };

        // div_ceil(4, 2) = 2 (paired-end estimate)
        assert_eq!(group.batch_weight(), 2);
    }

    #[test]
    fn test_raw_position_group_batch_weight_single() {
        let key = GroupKey::single(0, 100, 0, 0, 0, 12345);
        let records =
            vec![make_decoded(GroupKey::single(0, 100, 0, 0, 0, 11111), false, false, None)];
        let group = RawPositionGroup { group_key: key, records, gathered: false };

        // div_ceil(1, 2) = 1
        assert_eq!(group.batch_weight(), 1);
    }

    #[test]
    fn test_raw_position_group_memory_estimate() {
        let key = GroupKey::single(0, 100, 0, 0, 0, 12345);
        let records =
            vec![make_decoded(GroupKey::single(0, 100, 0, 0, 0, 11111), false, false, None)];
        let group = RawPositionGroup { group_key: key, records, gathered: false };

        // Should return a non-zero value
        assert!(group.estimate_heap_size() > 0);
    }
}

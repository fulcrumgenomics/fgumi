//! Template-coordinate sort key: the per-sort seed, the provisioned context
//! (variant + dropped-lane baseline, immutable and `Arc`-shared), and the one
//! extraction implementation used by both the per-record accumulator and the
//! batched extraction over arena byte ranges. A batch is a
//! `(byte_start, byte_end, n_records)` range of `[u32 LE block_size][body]*`
//! frames in the shared arena, re-walked here instead of carried as an extents
//! array. Its refs come back as [`ExtractedRefs`], which the ref container in
//! [`template_arena`](crate::template_arena) appends; this module depends on
//! nothing in that one.

use std::io;
use std::sync::Arc;

use fgumi_raw_bam::{MIN_BAM_RECORD_LEN, SamTag};
use noodles::sam::Header;
use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
use std::collections::HashMap;

use crate::arena_pool::PooledSegmentedBuf;
use crate::half_mapped_ends::{HalfMappedEnds, half_mapped_end};
use crate::inline::{
    CbKey32, TemplateKey, TemplateKey24, TemplateKey40, TemplateKeyForm, TemplateLaneKey,
    TemplateRecordRef, TertKey32, TidLayout,
};
use crate::prefetch::{KEY_PREFETCH_DISTANCE, prefetch_read_l1};

/// Run `$body` against the inner collection of whichever arm `$self` holds
/// (works for both [`ExtractedRefs`] and
/// [`TemplateArenaRefs`](crate::template_arena::TemplateArenaRefs)). `$body` is
/// monomorphized per arm, so a fifth lane is one edit here, not one per method.
macro_rules! with_lane_refs {
    ($ty:ident, $self:expr, $refs:ident => $body:expr) => {
        match $self {
            $ty::K24($refs) => $body,
            $ty::Cb32($refs) => $body,
            $ty::Tert32($refs) => $body,
            $ty::K40($refs) => $body,
        }
    };
}

/// The [`TemplateKeyVariant`] an arm of `$ty` (either lane-ref enum) encodes.
macro_rules! lane_variant {
    ($ty:ident, $self:expr) => {
        match $self {
            $ty::K24(_) => $crate::template_key::variant_of(false, false),
            $ty::Cb32(_) => $crate::template_key::variant_of(true, false),
            $ty::Tert32(_) => $crate::template_key::variant_of(false, true),
            $ty::K40(_) => $crate::template_key::variant_of(true, true),
        }
    };
}

pub(crate) use {lane_variant, with_lane_refs};

pub(crate) const fn variant_of(cb: bool, tertiary: bool) -> TemplateKeyVariant {
    TemplateKeyVariant { cb, tertiary }
}

/// One batch's refs as extracted by
/// [`TemplateKeyContext::extract_batch_erased`], in record order. Same four arms
/// as [`TemplateArenaRefs`](crate::template_arena::TemplateArenaRefs), which
/// appends them.
#[derive(Debug)]
pub enum ExtractedRefs {
    /// 24-byte lane.
    K24(Box<[TemplateRecordRef<TemplateKey24>]>),
    /// 32-byte lane carrying `cb_hash`.
    Cb32(Box<[TemplateRecordRef<CbKey32>]>),
    /// 32-byte lane carrying the tertiary word.
    Tert32(Box<[TemplateRecordRef<TertKey32>]>),
    /// Full 40-byte key.
    K40(Box<[TemplateRecordRef<TemplateKey40>]>),
}

impl ExtractedRefs {
    /// Number of refs in the batch.
    #[must_use]
    pub fn len(&self) -> usize {
        with_lane_refs!(Self, self, v => v.len())
    }

    /// `true` iff the batch is empty (a run's empty terminal batch).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Logical bytes the refs occupy (`len × ref_width`). This is what the refs
    /// hold, not what a container they are appended to has allocated: a growing
    /// `Vec` can hold up to about twice its length in capacity.
    #[must_use]
    pub fn byte_len(&self) -> usize {
        self.len() * self.variant().ref_width()
    }

    /// The variant this batch's arm encodes.
    #[must_use]
    pub fn variant(&self) -> TemplateKeyVariant {
        lane_variant!(Self, self)
    }
}

/// Per-sort configuration the template key needs before the first record is
/// seen: library lookup, cell-barcode tag + fixed-seed hasher, `--key-types`,
/// and the tid layout.
#[derive(Clone)]
pub struct TemplateKeySeed {
    lib_lookup: LibraryLookup,
    cell_tag: Option<SamTag>,
    /// Fixed seed — feeds the sort key. Never reseed (byte identity).
    cb_hasher: ahash::RandomState,
    key_types: KeyTypesSpec,
    /// How keys pack tids, from the header's reference count.
    layout: TidLayout,
    /// Where the sort collects its half-mapped templates' ends; see [`HalfMappedEnds`].
    half_mapped_ends: Option<Arc<HalfMappedEnds>>,
}

impl TemplateKeySeed {
    /// Derive the seed from the BAM header: the library lookup from its read
    /// groups, the tid layout from its reference count, and the fixed-seed CB
    /// hasher, so every front keys records identically.
    #[must_use]
    pub fn from_header(header: &Header, cell_tag: Option<SamTag>, key_types: KeyTypesSpec) -> Self {
        let lib_lookup = LibraryLookup::from_header(header);
        let layout = TidLayout::for_header(header);
        Self {
            lib_lookup,
            cell_tag,
            cb_hasher: cb_hasher(),
            key_types,
            layout,
            half_mapped_ends: None,
        }
    }

    /// Collect the ends of the sort's half-mapped templates in `ends`, as their records are keyed,
    /// for the writer of the sorted records ([`FarEndMark::From`](crate::FarEndMark::From)).
    pub fn set_half_mapped_ends(&mut self, ends: Arc<HalfMappedEnds>) {
        self.half_mapped_ends = Some(ends);
    }

    /// The tid layout every key of this sort is packed in.
    #[must_use]
    pub fn layout(&self) -> TidLayout {
        self.layout
    }

    /// The seed's parts: library lookup, cell tag, CB hasher, `--key-types`, and
    /// the tid layout.
    pub(crate) fn into_parts(
        self,
    ) -> (LibraryLookup, Option<SamTag>, ahash::RandomState, KeyTypesSpec, TidLayout) {
        (self.lib_lookup, self.cell_tag, self.cb_hasher, self.key_types, self.layout)
    }

    /// The lanes `--key-types` fixes before any record is seen; `None` under
    /// `auto`, where the first record chooses them.
    #[must_use]
    pub fn known_variant(&self) -> Option<TemplateKeyVariant> {
        (self.key_types != KeyTypesSpec::Auto)
            .then(|| select_template_variant(None, self.key_types, self.layout))
    }

    /// Extract the sort's FIRST record's full key, choose the lane variant from
    /// it (`select_template_variant`), and freeze both into a shared context. Called once per
    /// sort, with the sort's first record in input order: the variant and the
    /// dropped-lane baseline are properties of the sort, so every worker and
    /// every batch must see the same ones.
    ///
    /// # Panics
    ///
    /// Panics if `first_body` is shorter than the 32 fixed BAM bytes
    /// ([`MIN_BAM_RECORD_LEN`]); the key extractor indexes those fields. Every
    /// front checks this first: the arena boundary scan rejects such a frame,
    /// [`TemplateArenaAccumulator::push`](crate::TemplateArenaAccumulator::push)
    /// returns an error, and `extract_batch` returns `InvalidData`.
    #[must_use]
    pub fn provision(&self, first_body: &[u8]) -> Arc<TemplateKeyContext> {
        self.provision_inner(first_body)
    }

    /// The full-width context a merge of independently sorted inputs extracts
    /// its keys with (`fgumi merge`): every lane, CB included, whatever this
    /// seed's `--key-types`. No first record is needed: a full key drops no
    /// lane, so there is no dropped-lane baseline to check against.
    #[must_use]
    pub fn merge_context(&self) -> Arc<TemplateKeyContext> {
        Arc::new(TemplateKeyContext {
            lib_lookup: self.lib_lookup.clone(),
            cell_tag: self.cell_tag,
            cb_hasher: self.cb_hasher.clone(),
            layout: self.layout,
            first_key: TemplateKey::default(),
            variant: select_template_variant(None, KeyTypesSpec::Full, self.layout),
            half_mapped_ends: None,
        })
    }

    fn provision_inner(&self, first_body: &[u8]) -> Arc<TemplateKeyContext> {
        let first_key = extract_template_key_inline(
            first_body,
            &self.lib_lookup,
            self.cell_tag,
            &self.cb_hasher,
            self.layout,
        );
        let variant = select_template_variant(Some(&first_key), self.key_types, self.layout);
        Arc::new(TemplateKeyContext {
            lib_lookup: self.lib_lookup.clone(),
            cell_tag: self.cell_tag,
            cb_hasher: self.cb_hasher.clone(),
            layout: self.layout,
            first_key,
            variant,
            half_mapped_ends: self.half_mapped_ends.clone(),
        })
    }
}

/// Everything a key extraction needs, immutable after provisioning and shared
/// by `Arc` with every batch.
pub struct TemplateKeyContext {
    pub(crate) lib_lookup: LibraryLookup,
    pub(crate) cell_tag: Option<SamTag>,
    pub(crate) cb_hasher: ahash::RandomState,
    /// How keys pack tids, from the header's reference count.
    pub layout: TidLayout,
    /// The first record's full key: the dropped-lane verify baseline.
    pub first_key: TemplateKey,
    /// The lanes the narrowed key retains.
    pub variant: TemplateKeyVariant,
    /// See [`TemplateKeySeed::set_half_mapped_ends`].
    half_mapped_ends: Option<Arc<HalfMappedEnds>>,
}

/// One batch's refs and its lowest-indexed violation. A batch whose
/// `violation` is `Some` must fail the run, never be sealed (see
/// [`TemplateKeyContext::extract_batch`]).
#[derive(Debug)]
pub struct ExtractedBatch<K: TemplateLaneKey> {
    /// Refs in record order, offsets global to the arena.
    pub refs: Box<[TemplateRecordRef<K>]>,
    /// The lowest-indexed dropped-lane violation in the batch, if any.
    pub violation: Option<KeyViolation>,
}

/// A dropped-lane violation tagged with the record that carried it.
/// `record_index` is run-relative; batches are consumed in input order, so the
/// first violation seen is the first in the input.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KeyViolation {
    /// Run-relative index of the offending record.
    pub record_index: u64,
    /// Which lane disagreed with the first record.
    pub violation: DroppedLaneViolation,
    /// The offending record's read name (lossy UTF-8).
    pub name: String,
}

impl KeyViolation {
    /// The exact `io::Error` the serial path produces:
    /// `InvalidData` carrying `format!("{:#}", dropped_lane_error(name, v))`.
    #[must_use]
    pub fn into_io_error(self) -> io::Error {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{:#}", dropped_lane_error(&self.name, self.violation)),
        )
    }
}

/// How many refs `extract_batch` reserves for a batch claiming `n_records`
/// frames in `span_len` bytes. `n_records` is not trusted: the span cannot hold
/// more than `span_len / (4 + MIN_BAM_RECORD_LEN)` frames, and a corrupt count
/// must surface as `InvalidData` ("fewer frames than `n_records`"), not as an
/// allocation abort.
fn ref_reservation(n_records: u32, span_len: usize) -> usize {
    (n_records as usize).min(span_len / (4 + MIN_BAM_RECORD_LEN))
}

/// An `InvalidData` error naming the malformed batch by its first record.
fn malformed(first_record_index: u64, what: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("template key batch (first record {first_record_index}): {what}"),
    )
}

impl TemplateKeyContext {
    /// The single extraction implementation: full key + dropped-lane verify
    /// against `first_key`. The per-record accumulator, the batched path and a
    /// body-keyed merge slot (`fgumi merge`) call this, so they cannot drift.
    ///
    /// # Panics
    ///
    /// Panics if `body` is shorter than [`MIN_BAM_RECORD_LEN`], as
    /// [`TemplateKeySeed::provision`] does; every caller checks first (the
    /// merge slot parser checks the whole record layout).
    #[inline]
    #[must_use]
    pub fn extract_one(&self, body: &[u8]) -> (TemplateKey, Option<DroppedLaneViolation>) {
        let full = extract_template_key_inline(
            body,
            &self.lib_lookup,
            self.cell_tag,
            &self.cb_hasher,
            self.layout,
        );
        let violation = verify_dropped_lanes(&self.first_key, &full, self.variant);
        (full, violation)
    }

    /// Collects the end of the half-mapped template `body` is a primary of, if it is one and the
    /// sort collects them. For a front that keys one record at a time; [`Self::extract_batch`]
    /// does this for its batch.
    pub(crate) fn note_half_mapped_end(&self, body: &[u8]) {
        if let Some(ends) = &self.half_mapped_ends
            && let Some(end) = half_mapped_end(body)
        {
            ends.extend([end]);
        }
    }

    /// Re-walk `[byte_start, byte_end)` of `arena` as exactly `n_records`
    /// `[u32 LE block_size][body]` frames; extract every key; keep the LOWEST
    /// indexed violation; build `K`-lane refs whose `offset` is the body's
    /// global arena offset. Prefetches `KEY_PREFETCH_DISTANCE` ahead within the
    /// batch's span, so the last few records of a batch get no lead
    /// (negligible at 4096 records).
    ///
    /// Every record gets a ref, a violating one included: the violation is
    /// deferred because batches run out of order, and the caller must fail the
    /// run with the LOWEST-indexed violation across all of them. A batch whose
    /// `violation` is `Some` is therefore never sealed — the caller turns the
    /// run's first violation into its error with [`KeyViolation::into_io_error`],
    /// exactly as the per-record path rejects the record it cannot key.
    ///
    /// # Errors
    ///
    /// `InvalidData` naming the batch, and the frame by its record index, byte
    /// offset and `block_size`, if a frame is shorter than the 32 fixed BAM
    /// bytes, runs past `byte_end`, fewer than `n_records` frames are present,
    /// or bytes remain after the last frame — impossible under the boundary
    /// step's cut rule, so never silently truncated.
    ///
    /// # Panics
    ///
    /// Panics if `[byte_start, byte_end)` does not lie within the written bytes
    /// of one arena segment (the arena front reserves one segment per run, and
    /// the boundary step cuts batches only from bytes already inflated into it).
    pub fn extract_batch<K: TemplateLaneKey>(
        &self,
        arena: &PooledSegmentedBuf,
        byte_start: u64,
        byte_end: u64,
        n_records: u32,
        first_record_index: u64,
    ) -> io::Result<ExtractedBatch<K>> {
        let start = usize::try_from(byte_start)
            .map_err(|_| malformed(first_record_index, "start overflows usize"))?;
        let end = usize::try_from(byte_end)
            .map_err(|_| malformed(first_record_index, "end overflows usize"))?;
        if end < start {
            return Err(malformed(first_record_index, "end precedes start"));
        }
        // Every `first_record_index + i` below is at most the range's last
        // index. Byte offsets need no such check: `byte_start + cur` never
        // exceeds `byte_end`, because `cur` never exceeds `span.len()`.
        if first_record_index.checked_add(u64::from(n_records.saturating_sub(1))).is_none() {
            return Err(malformed(first_record_index, "record index range overflows u64"));
        }
        let span = arena.slice(start, end - start);
        let mut refs: Vec<TemplateRecordRef<K>> =
            Vec::with_capacity(ref_reservation(n_records, span.len()));
        let mut violation: Option<KeyViolation> = None;
        let mut half_mapped_ends = Vec::new();
        let mut cur = 0usize;
        for i in 0..u64::from(n_records) {
            let record = first_record_index + i;
            let at = byte_start + cur as u64;
            if cur + 4 > span.len() {
                return Err(malformed(
                    first_record_index,
                    &format!(
                        "fewer frames than n_records ({n_records}): record {record} has no \
                         block_size at byte {at}"
                    ),
                ));
            }
            let bs = u32::from_le_bytes([span[cur], span[cur + 1], span[cur + 2], span[cur + 3]]);
            if (bs as usize) < MIN_BAM_RECORD_LEN {
                return Err(malformed(
                    first_record_index,
                    &format!(
                        "record {record} at byte {at}: block_size {bs} is shorter than a BAM \
                         record"
                    ),
                ));
            }
            let body_start = cur + 4;
            let body_end = body_start + bs as usize;
            if body_end > span.len() {
                return Err(malformed(
                    first_record_index,
                    &format!(
                        "record {record} at byte {at}: block_size {bs} runs past byte_end \
                         {byte_end}"
                    ),
                ));
            }
            if let Some(ahead) = span.get(cur + KEY_PREFETCH_DISTANCE) {
                prefetch_read_l1(ahead);
            }
            let body = &span[body_start..body_end];
            let (full, lane) = self.extract_one(body);
            if self.half_mapped_ends.is_some() {
                half_mapped_ends.extend(half_mapped_end(body));
            }
            if violation.is_none()
                && let Some(v) = lane
            {
                violation = Some(KeyViolation {
                    record_index: record,
                    violation: v,
                    name: violation_read_name(body),
                });
            }
            refs.push(TemplateRecordRef {
                key: K::from_full(&full),
                offset: byte_start + body_start as u64,
                len: bs,
                padding: 0,
            });
            cur = body_end;
        }
        if cur != span.len() {
            return Err(malformed(
                first_record_index,
                &format!(
                    "{} bytes remain after the last frame (byte {})",
                    span.len() - cur,
                    byte_start + cur as u64
                ),
            ));
        }
        if let Some(ends) = &self.half_mapped_ends
            && !half_mapped_ends.is_empty()
        {
            ends.extend(half_mapped_ends);
        }
        Ok(ExtractedBatch { refs: refs.into_boxed_slice(), violation })
    }

    /// Variant-erased dispatch over the four lane widths: the caller holds one
    /// context per sort and need not name the lane type the first record chose.
    /// The violation carries the same contract as [`Self::extract_batch`]'s: a
    /// batch that reports one is never sealed.
    ///
    /// # Errors
    ///
    /// As [`Self::extract_batch`].
    pub fn extract_batch_erased(
        &self,
        arena: &PooledSegmentedBuf,
        byte_start: u64,
        byte_end: u64,
        n_records: u32,
        first_record_index: u64,
    ) -> io::Result<(ExtractedRefs, Option<KeyViolation>)> {
        macro_rules! run {
            ($k:ty, $arm:ident) => {{
                let b = self.extract_batch::<$k>(
                    arena,
                    byte_start,
                    byte_end,
                    n_records,
                    first_record_index,
                )?;
                (ExtractedRefs::$arm(b.refs), b.violation)
            }};
        }
        Ok(match (self.variant.cb, self.variant.tertiary) {
            (false, false) => run!(TemplateKey24, K24),
            (true, false) => run!(CbKey32, Cb32),
            (false, true) => run!(TertKey32, Tert32),
            (true, true) => run!(TemplateKey40, K40),
        })
    }
}

// ============================================================================
// Library Lookup for Template-Coordinate Sort
// ============================================================================

/// Deterministic hasher for cell barcode hashing in template-coordinate sort.
///
/// Delegates to the shared [`fgumi_dna::deterministic_state`] so the fixed seed table lives in
/// exactly one place; hash values remain reproducible across runs.
#[must_use]
pub fn cb_hasher() -> ahash::RandomState {
    fgumi_dna::deterministic_state()
}

/// Maps read group ID -> library ordinal for O(1) comparison.
///
/// Pre-computes ordinals by sorting library names alphabetically.
/// Empty/unknown library sorts first (ordinal 0).
#[derive(Clone)]
pub struct LibraryLookup {
    /// RG ID -> library ordinal
    rg_to_ordinal: HashMap<Vec<u8>, u32>,
    /// Deterministic hasher for read name hashing, constructed once for reuse.
    hasher: ahash::RandomState,
}

impl LibraryLookup {
    /// Build lookup from BAM header.
    #[must_use]
    #[allow(clippy::cast_possible_truncation)]
    pub fn from_header(header: &Header) -> Self {
        // Collect all unique library names from read groups
        let mut libraries: Vec<String> = header
            .read_groups()
            .iter()
            .filter_map(|(_, rg)| {
                rg.other_fields().get(&rg_tag::LIBRARY).map(std::string::ToString::to_string)
            })
            .collect();

        // Sort alphabetically and deduplicate
        libraries.sort();
        libraries.dedup();

        // Build library name -> ordinal mapping
        // Empty string gets ordinal 0, then libraries in sorted order
        let mut lib_to_ordinal: HashMap<String, u32> = HashMap::new();
        lib_to_ordinal.insert(String::new(), 0);
        for (i, lib) in libraries.iter().enumerate() {
            lib_to_ordinal.insert(lib.clone(), (i + 1) as u32);
        }

        // Build RG ID -> ordinal mapping
        let rg_to_ordinal: HashMap<Vec<u8>, u32> = header
            .read_groups()
            .iter()
            .map(|(id, rg)| {
                let lib = rg
                    .other_fields()
                    .get(&rg_tag::LIBRARY)
                    .map(std::string::ToString::to_string)
                    .unwrap_or_default();
                let ordinal = *lib_to_ordinal.get(&lib).unwrap_or(&0);
                (id.to_vec(), ordinal)
            })
            .collect();

        // Arbitrary fixed seeds — chosen for uniqueness, not cryptographic strength.
        let hasher = ahash::RandomState::with_seeds(
            0x517c_c1b7_2722_0a95,
            0x1234_5678_90ab_cdef,
            0xfedc_ba98_7654_3210,
            0x0123_4567_89ab_cdef,
        );

        Self { rg_to_ordinal, hasher }
    }

    /// Hash a read name deterministically.
    #[inline]
    #[must_use]
    pub fn hash_name(&self, name: &[u8]) -> u64 {
        self.hasher.hash_one(name)
    }

    /// Get library ordinal for a record (from RG tag in aux data).
    ///
    /// Only used in tests; production code uses [`ordinal_from_rg`](Self::ordinal_from_rg)
    /// with pre-extracted RG bytes from the single-pass aux scan.
    #[cfg(test)]
    #[must_use]
    pub fn get_ordinal(&self, bam: &[u8]) -> u32 {
        fgumi_raw_bam::RawRecordView::new(bam)
            .tags()
            .find_string(SamTag::RG)
            .and_then(|rg| self.rg_to_ordinal.get(rg))
            .copied()
            .unwrap_or(0)
    }

    /// Get library ordinal from pre-extracted RG tag bytes.
    #[inline]
    #[must_use]
    pub fn ordinal_from_rg(&self, rg: Option<&[u8]>) -> u32 {
        rg.and_then(|rg| self.rg_to_ordinal.get(rg)).copied().unwrap_or(0)
    }
}

/// Extract a packed `TemplateKey` directly from BAM record bytes.
///
/// This function computes the template-coordinate sort key inline, avoiding
/// heap allocations for the read name by using a hash instead.
///
/// When `cell_tag` is `Some`, the CB (cellular barcode) tag value is hashed
/// and included in the sort key between library and MI, matching samtools' order.
/// `layout` packs the tids; it must be [`TidLayout::for_refs`] of the header the
/// record belongs to, as every key it is compared with is.
#[must_use]
pub fn extract_template_key_inline(
    bam_bytes: &[u8],
    lib_lookup: &LibraryLookup,
    cell_tag: Option<SamTag>,
    cb_hasher: &ahash::RandomState,
    layout: TidLayout,
) -> TemplateKey {
    use fgumi_raw_bam;
    use fgumi_raw_bam::{
        TemplateCoordinateTag, flags, mate_unclipped_5prime, unclipped_5prime_raw,
    };

    // Single-pass extraction of all aux tags (MI, RG, cell barcode, MC)
    let aux = fgumi_raw_bam::extract_template_aux_tags(bam_bytes, cell_tag);
    let mi = TemplateKey::mi_field(aux.mi);
    let library = lib_lookup.ordinal_from_rg(aux.rg);
    let cb_hash = fgumi_dna::hash_cell_barcode(cb_hasher, aux.cell);

    // Extract fields from raw bytes
    let v = fgumi_raw_bam::RawRecordView::new(bam_bytes);
    let tid = v.ref_id();
    let pos = v.pos();
    let l_read_name = v.l_read_name() as usize;
    let flag = v.flags();
    let mate_tid = v.mate_ref_id();
    let mate_pos = v.mate_pos();

    // Extract flags
    let is_unmapped = (flag & flags::UNMAPPED) != 0;
    let mate_unmapped = (flag & flags::MATE_UNMAPPED) != 0;
    let is_reverse = (flag & flags::REVERSE) != 0;
    let mate_reverse = (flag & flags::MATE_REVERSE) != 0;
    let is_paired = (flag & flags::PAIRED) != 0;

    // Hash read name (exclude null terminator)
    let name_len = l_read_name.saturating_sub(1);
    let name = if name_len > 0 && 32 + name_len <= bam_bytes.len() {
        &bam_bytes[32..32 + name_len]
    } else {
        &[]
    };
    let name_hash = lib_lookup.hash_name(name);

    // Secondary/supplementary reads cannot reconstruct their template coordinate
    // from their own record (they carry their own and their mate's position, but
    // not their own primary's). When `fgumi zipper` has stamped the exact
    // template coordinate into the `tc` tag, key on it so the read sorts at its
    // primary pair's coordinate — a placement per-record keying (samtools/fgbio)
    // cannot achieve. Falls through to the position-based computation when absent.
    // A half-mapped primary (paired, exactly one of the pair unmapped) may carry the "first" form
    // of `tc`, when `fgumi zipper` stamped it (its default), so the pair sorts at the head of its
    // contig, the "carried" form, or the "joined" or one-primary form a group or dedup join writes,
    // so the pair sorts with its molecule. A primary of a pair on two contigs may carry the
    // "cross-first" or "carried" form. Any other `tc` on a primary is ignored, so a primary keys
    // from its own fields unless it carries one of these forms. Only those primaries and
    // secondary/supplementary records pay the aux lookup; same-contig and unpaired primaries never
    // do.
    let stamped_kind = StampedKind::of_primary(flag, tid, mate_tid);
    let is_half_mapped_primary = stamped_kind == Some(StampedKind::HalfMapped);
    let is_cross_contig_primary = stamped_kind == Some(StampedKind::Cross);
    if !fgumi_raw_bam::flags::is_primary(flag) || is_half_mapped_primary || is_cross_contig_primary
    {
        let aux_slice = fgumi_raw_bam::aux_data_slice(bam_bytes);
        let tc = keying_tc(aux_slice, flag, is_half_mapped_primary, is_cross_contig_primary);
        // `fgumi clip` writes a `tc` with no mapped end when it unmaps every primary: the record
        // takes the key of those primaries, as in the unmapped path below.
        if tc.is_some_and(|tc| tc.tid1 == TemplateCoordinateTag::UNKNOWN_REF) {
            let is_read2 = (flag & 0x80) != 0;
            return TemplateKey::unmapped(layout, name_hash, cb_hash, library, mi, is_read2);
        }
        let tc = tc.filter(|tc| layout_holds_tc(layout, tc));
        if let Some(tc) = tc {
            // `tc` positions are 1-based; this key is 0-based like the per-record
            // path below (#1088). The decoder orders the two primaries as the
            // per-record path does, forward first on an equal (tid, pos), so the
            // strand lanes match the primaries' too. A template with one mapped
            // primary decodes with the `i32::MAX` second slot that primary is
            // keyed with below (#1089).
            let (pos1, pos2) = tc.zero_based_positions();
            //
            // `TemplateKey::new`'s final argument is the `is_upper` bit, packed
            // into `name_hash_upper` as the *last* tiebreak (after position,
            // strand, library, CB, MI, and name). For a mapped read it answers
            // "is this read's own primary the upper (lane-2) end?", derived from
            // this read's position vs. its mate. A secondary/supplementary read
            // cannot recover that: `tc` does not record which segment (R1/R2)
            // landed on which lane, and the
            // read's own alignment position is exactly the misleading coordinate
            // this branch exists to avoid. We use `is_read2` because it mirrors
            // the primary's `is_upper` for the standard FR pair (R1 is the lower
            // lane -> is_upper=false; R2 is the upper lane -> is_upper=true) and
            // is fully deterministic; see
            // `test_extract_template_key_secondary_supplementary_matches_primary_via_tc`,
            // which asserts the tc-keyed key is byte-identical to the primary's.
            // Any residual disagreement (an exotic pair whose R2 is the lower
            // lane) only reorders same-name records at an identical coordinate,
            // so it cannot affect co-location or dedup grouping. A template with
            // one mapped primary has no upper lane: its primary is keyed
            // `is_upper = false` whichever segment it is, so this read is too.
            //
            // A stamped half-mapped primary is keyed on the same coordinate as its mapped mate,
            // with the unmapped record as the upper (lane-2) end, as in the untagged path below.
            //
            // A primary of a pair on two contigs is the upper end when it is on the higher contig,
            // as in the per-record path below.
            let is_upper = if is_half_mapped_primary {
                is_unmapped
            } else if is_cross_contig_primary {
                tid > mate_tid
            } else {
                (flag & 0x80) != 0 && !tc.has_one_primary()
            };
            let form = TemplateKeyForm::of(&tc);
            return TemplateKey::with_form(
                form, layout, tc.tid1, pos1, tc.neg1, tc.tid2, pos2, tc.neg2, cb_hash, library, mi,
                name_hash, is_upper,
            );
        }
    }

    // Handle unmapped reads
    if is_unmapped {
        if is_paired && !mate_unmapped {
            // Unmapped read with mapped mate - use mate's position as primary key
            let mate_unclipped =
                aux.mc.map_or(mate_pos, |mc| mate_unclipped_5prime(mate_pos, mate_reverse, mc));

            // Keyed from the record's own fields (no `tc`): a raw -1 mate ref shares contig 0's
            // lane, as it always has. Only a decoded `tc` may carry the -1 "first" sentinel below
            // contig 0.
            return TemplateKey::new(
                layout,
                mate_tid.max(0),
                mate_unclipped,
                mate_reverse,
                TemplateCoordinateTag::UNKNOWN_REF,
                TemplateCoordinateTag::UNKNOWN_POS,
                false,
                cb_hash,
                library,
                mi,
                name_hash,
                true, // Unmapped read is always "upper" relative to mapped mate
            );
        }

        // Completely unmapped - sort to end. Still carry the read's library (in
        // `secondary`) and MI (in `tertiary`) exactly as `TemplateKey::new` does, so
        // unmapped templates still order by library and MI (#375).
        let is_read2 = (flag & 0x80) != 0; // is_last_segment flag
        return TemplateKey::unmapped(layout, name_hash, cb_hash, library, mi, is_read2);
    }

    // Calculate unclipped 5' position for this read (zero-alloc: reads cigar directly)
    let this_pos = unclipped_5prime_raw(bam_bytes, pos, is_reverse);

    // Calculate mate's unclipped 5' position
    let mate_unclipped = if is_paired && !mate_unmapped {
        aux.mc.map_or(mate_pos, |mc| mate_unclipped_5prime(mate_pos, mate_reverse, mc))
    } else {
        mate_pos
    };

    // Determine canonical ordering
    let (tid1, tid2, pos1, pos2, neg1, neg2, is_upper) = if is_paired && !mate_unmapped {
        // Samtools logic: is_upper if pos > mate_pos, or (pos == mate_pos && this read is reverse)
        let is_upper = (tid, this_pos) > (mate_tid, mate_unclipped)
            || ((tid, this_pos) == (mate_tid, mate_unclipped) && is_reverse);

        if is_upper {
            // Swap: mate's position comes first
            (mate_tid, tid, mate_unclipped, this_pos, mate_reverse, is_reverse, true)
        } else {
            // No swap: this read's position comes first
            (tid, mate_tid, this_pos, mate_unclipped, is_reverse, mate_reverse, false)
        }
    } else {
        // Unpaired or mate unmapped - use MAX for tid2/pos2
        let (no_tid, no_pos) =
            (TemplateCoordinateTag::UNKNOWN_REF, TemplateCoordinateTag::UNKNOWN_POS);
        (tid, no_tid, this_pos, no_pos, is_reverse, false, false)
    };

    // Own-field tids: a raw -1 (e.g. a mate ref of -1) shares contig 0's lane, as it always has.
    // The `is_upper` comparison above used the raw values; only the packed lanes are clamped.
    let (tid1, tid2) = (tid1.max(0), tid2.max(0));
    TemplateKey::new(
        layout, tid1, pos1, neg1, tid2, pos2, neg2, cb_hash, library, mi, name_hash, is_upper,
    )
}

/// The `tc` [`extract_template_key_inline`] keys a record from, given its aux data and flags: on a
/// half-mapped primary only a form fgumi writes on one (see
/// [`fgumi_raw_bam::TemplateCoordinateTag::from_half_mapped_aux`]), on a primary of a pair on two
/// contigs only the "cross-first" or "carried" form, and on a secondary or supplementary record any
/// tag (see [`fgumi_raw_bam::TemplateCoordinateTag::from_record_aux`]).
fn keying_tc(
    aux_slice: &[u8],
    flag: u16,
    is_half_mapped_primary: bool,
    is_cross_contig_primary: bool,
) -> Option<fgumi_raw_bam::TemplateCoordinateTag> {
    use fgumi_raw_bam::TemplateCoordinateTag;
    if is_half_mapped_primary {
        // `from_record_aux` collapses equal slots into the one-primary form for tags written by old
        // zipper versions on secondary/supplementary records. A half-mapped primary's tag is never
        // that: only the forms fgumi writes on one are read, the joined one marked so it is never
        // collapsed.
        TemplateCoordinateTag::from_half_mapped_aux(aux_slice)
    } else if is_cross_contig_primary {
        TemplateCoordinateTag::from_aux_data(aux_slice)
            .filter(|tc| tc.is_cross_first() || tc.is_carried())
    } else {
        TemplateCoordinateTag::from_record_aux(aux_slice, flag)
    }
}

/// Whether `layout` can key a record from `tc`: whether each of its reference IDs, other than the
/// "first" and "no mate" sentinels, is below the layout's limit. An ID at or above the narrow
/// layout's limit is not in the header the layout was chosen for, so the tag does not belong to the
/// file, and packing it would place the record in another form's lanes.
fn layout_holds_tc(layout: TidLayout, tc: &fgumi_raw_bam::TemplateCoordinateTag) -> bool {
    use fgumi_raw_bam::TemplateCoordinateTag as Tc;
    let holds = |tid: i32| usize::try_from(tid).is_ok_and(|t| t < TidLayout::NARROW_MAX_REFS);
    layout == TidLayout::Wide
        || (holds(tc.tid1)
            && (holds(tc.tid2) || tc.tid2 == Tc::FIRST_REF || tc.tid2 == Tc::UNKNOWN_REF))
}

/// The kind of template whose primaries [`extract_template_key_inline`] keys from a sort-first `tc`
/// form when they carry one, so that a stamped and an unstamped copy of it sort apart.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StampedKind {
    /// A half-mapped template: a paired primary with exactly one of the pair unmapped.
    HalfMapped,
    /// A pair whose two primaries are mapped to different references.
    Cross,
}

impl StampedKind {
    /// The kind of template a record with `flag`, reference `tid` and mate reference `mate_tid`
    /// is a primary of, or `None` for any other record (a secondary, supplementary, unpaired or
    /// same-contig primary, or one of an unmapped pair).
    #[must_use]
    pub fn of_primary(flag: u16, tid: i32, mate_tid: i32) -> Option<Self> {
        use fgumi_raw_bam::flags;
        if !flags::is_primary(flag) || flag & flags::PAIRED == 0 {
            return None;
        }
        let (unmapped, mate_unmapped) =
            (flag & flags::UNMAPPED != 0, flag & flags::MATE_UNMAPPED != 0);
        if unmapped != mate_unmapped {
            Some(Self::HalfMapped)
        } else if !unmapped && tid != mate_tid {
            Some(Self::Cross)
        } else {
            None
        }
    }

    /// The templates of this kind, for messages.
    fn noun(self) -> &'static str {
        match self {
            Self::HalfMapped => "half-mapped templates",
            Self::Cross => "pairs across contigs",
        }
    }
}

/// A stream with both a stamped and an unstamped template of one kind, by read name: the first of
/// each that [`MixedStampingCheck`] saw.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MixedStamping {
    /// The kind of template.
    pub kind: StampedKind,
    /// The name of a template one of whose primaries carries a form of `tc` the key reads (a
    /// sort-first or the carried form).
    pub stamped: Vec<u8>,
    /// The name of a template neither of whose primaries carries one.
    pub unstamped: Vec<u8>,
}

impl MixedStamping {
    /// The whole warning `fgumi {command}` logs for this mix: what the stream mixes, naming the
    /// two reads, where the unstamped templates sort and that they are not joined, and the causes
    /// and the remedy. `joins` says whether `command` is one that joins (`group` or `dedup`); one
    /// that does not (`merge`) names `group` and `dedup`, which would join them.
    #[must_use]
    pub fn warning(&self, command: &str, joins: bool) -> String {
        format!(
            "fgumi {command}: the input mixes stamped and unstamped {noun}: '{stamped}' has a tc \
             form that fgumi writes on such templates, '{unstamped}' has none. The unstamped ones \
             sort at their own positions, apart from stamped copies of the same template, so \
             {not_joined} to those copies (as on input with no stamps). If they come from 'fgumi \
             zipper --no-half-mapped-join' or '--skip-tc-tags', an older fgumi or another tool, \
             run 'fgumi zipper' without those options before sorting to stamp them; a tool that \
             unmaps reads after zipper, such as 'fgumi clip', also leaves templates unstamped",
            not_joined = if joins {
                "they are not joined"
            } else {
                "'fgumi group' and 'fgumi dedup' do not join them"
            },
            noun = self.kind.noun(),
            stamped = String::from_utf8_lossy(&self.stamped),
            unstamped = String::from_utf8_lossy(&self.unstamped),
        )
    }
}

/// What [`MixedStampingCheck`] has seen of one [`StampedKind`].
#[derive(Debug, Default)]
struct StampingSeen {
    /// The first stamped template's name.
    stamped: Option<Vec<u8>>,
    /// The first unstamped template's name.
    unstamped: Option<Vec<u8>>,
    /// Whether the mix was reported; the kind is not checked after that.
    reported: bool,
    /// The last unstamped primary of this kind, if it was not paired with its mate yet; its name
    /// and read group are in `prev_name` and `prev_rg`, buffers reused so no record allocates.
    prev: Option<MateFields>,
    prev_name: Vec<u8>,
    prev_rg: Vec<u8>,
}

/// The fields by which two primaries of a pair name each other.
#[derive(Debug, Clone, Copy)]
struct MateFields {
    flag: u16,
    tid: i32,
    pos: i32,
    mate_tid: i32,
    mate_pos: i32,
}

impl MateFields {
    /// The fields of the record `view`.
    fn of(view: &fgumi_raw_bam::RawRecordView<'_>) -> Self {
        Self {
            flag: view.flags(),
            tid: view.ref_id(),
            pos: view.pos(),
            mate_tid: view.mate_ref_id(),
            mate_pos: view.mate_pos(),
        }
    }

    /// Whether `self` and `other` are the two segments of a pair and each names the other as its
    /// mate.
    fn are_mates(self, other: Self) -> bool {
        use fgumi_raw_bam::flags::FIRST_SEGMENT;
        (self.flag ^ other.flag) & FIRST_SEGMENT != 0
            && self.names_as_mate(other)
            && other.names_as_mate(self)
    }

    /// Whether the mate fields of `self` describe `other`. An unmapped read's position and strand
    /// are not compared: tools differ in what they give one.
    fn names_as_mate(self, other: Self) -> bool {
        use fgumi_raw_bam::flags::{MATE_REVERSE, MATE_UNMAPPED, REVERSE, UNMAPPED};
        let unmapped = other.flag & UNMAPPED != 0;
        (self.flag & MATE_UNMAPPED != 0) == unmapped
            && (unmapped
                || ((self.mate_tid, self.mate_pos) == (other.tid, other.pos)
                    && (self.flag & MATE_REVERSE != 0) == (other.flag & REVERSE != 0)))
    }
}

/// Finds a template-coordinate stream that mixes stamped and unstamped templates of one
/// [`StampedKind`], to warn about it. In such a stream the stamped templates and the unstamped
/// ones sort in different places, so identical templates of the two kinds are not next to each
/// other: a primary is stamped when [`extract_template_key_inline`] keys it from its `tc`, and
/// unstamped when it keys it from its own fields. (A `tc` whose reference IDs the header cannot
/// have counts as a stamp here, although the key ignores it.)
///
/// Feed it every record of the stream in order ([`Self::check`]). Only primaries of half-mapped
/// templates and of pairs across contigs pay a `tc` lookup. One primary with a stamped form is
/// enough to count its template stamped. The check is best-effort for unstamped templates: one
/// counts only when its R1 and R2 primaries are read with no other unstamped primary of its kind
/// between them (other records may be) and each names the other as its mate (same name and read
/// group, and mate fields that agree), so a lone mate (whose other primary is missing, which
/// zipper never stamps) is not taken for unstamped input. Template-coordinate order keeps the two
/// primaries of an unstamped template together when the key can read the mate's position, which
/// needs the `MC` tag on each primary whose mate is mapped (the unmapped read of a half-mapped
/// template, both reads of a pair across contigs); without it, an unstamped template may go
/// unseen.
#[derive(Debug, Default)]
pub struct MixedStampingCheck {
    half_mapped: StampingSeen,
    cross: StampingSeen,
}

impl MixedStampingCheck {
    /// Records the stamping of the BAM record `bam`. Returns the mix the first time the stream has
    /// both a stamped and an unstamped template of `bam`'s kind, and `None` otherwise, so each
    /// kind is reported at most once.
    pub fn check(&mut self, bam: &[u8]) -> Option<MixedStamping> {
        let view = fgumi_raw_bam::RawRecordView::new(bam);
        let flag = view.flags();
        let kind = StampedKind::of_primary(flag, view.ref_id(), view.mate_ref_id())?;
        let seen = match kind {
            StampedKind::HalfMapped => &mut self.half_mapped,
            StampedKind::Cross => &mut self.cross,
        };
        if seen.reported {
            return None;
        }
        let stamped = keying_tc(
            fgumi_raw_bam::aux_data_slice(bam),
            flag,
            kind == StampedKind::HalfMapped,
            kind == StampedKind::Cross,
        )
        .is_some();
        let name = view.read_name();
        if stamped {
            if seen.stamped.is_none() {
                seen.stamped = Some(name.to_vec());
            }
        } else {
            let fields = MateFields::of(&view);
            let rg = view.tags().find_string(SamTag::RG).unwrap_or_default();
            if seen.prev_name == name
                && seen.prev_rg == rg
                && seen.prev.is_some_and(|prev| prev.are_mates(fields))
            {
                // The other primary of the last unstamped one: a whole unstamped template. Merged
                // inputs may reuse a name, so the read group and mate fields must agree too. No
                // reset on the records between is needed, and one would only miss templates whose
                // primaries sort apart.
                seen.prev = None;
                if seen.unstamped.is_none() {
                    seen.unstamped = Some(name.to_vec());
                }
            } else {
                seen.prev = Some(fields);
                seen.prev_name.clear();
                seen.prev_name.extend_from_slice(name);
                seen.prev_rg.clear();
                seen.prev_rg.extend_from_slice(rg);
            }
        }
        let (Some(stamped), Some(unstamped)) = (&seen.stamped, &seen.unstamped) else {
            return None;
        };
        let mixed = MixedStamping { kind, stamped: stamped.clone(), unstamped: unstamped.clone() };
        seen.reported = true;
        Some(mixed)
    }
}

// ============================================================================
// Template-key variant selection
// ============================================================================

/// Which optional lanes a chosen template key retains.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct TemplateKeyVariant {
    /// Retain the `cb_hash` lane.
    pub cb: bool,
    /// Retain the tertiary (MI) lane.
    pub tertiary: bool,
}

impl TemplateKeyVariant {
    /// The widest variant (every optional lane): what a template ref is charged
    /// at before the sort's first record chooses its lanes.
    pub const WIDEST: Self = Self { cb: true, tertiary: true };

    /// Number of u64 lanes: 3 + cb + tertiary.
    #[must_use]
    pub fn lanes(self) -> usize {
        3 + usize::from(self.cb) + usize::from(self.tertiary)
    }

    /// Bytes one accumulated `TemplateRecordRef<K>` occupies for this variant:
    /// the narrowed key (8 bytes per lane) plus the 16-byte
    /// `offset`/`len`/`padding` tail. Derived from [`Self::lanes`], which owns the
    /// lane count; pinned against `size_of` by `ref_width_matches_the_ref_size`.
    /// A logical size: records × `ref_width` is what the refs hold, while a
    /// growing `Vec` of them can have up to about twice that allocated.
    #[must_use]
    pub fn ref_width(self) -> usize {
        8 * self.lanes() + 16
    }
}

/// Parsed `--key-types` spec controlling which optional sort-key lanes are kept.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Default)]
pub enum KeyTypesSpec {
    /// Auto-detect from the first record (default).
    #[default]
    Auto,
    /// Force all lanes (N=5).
    Full,
    /// Force no optional lanes (N=3).
    None,
    /// Force a specific optional set.
    Explicit {
        /// Retain the `cb_hash` lane.
        cb: bool,
        /// Retain the tertiary (MI) lane.
        tertiary: bool,
    },
}

/// Choose the template-key variant for this sort.
///
/// `first_key` is the full key extracted from the first record (`None` for an
/// empty input — then the variant is irrelevant; default to lite). `spec` is the
/// parsed `--key-types` override.
///
/// Selection only *provisions* the variant; the decode-time verify (fill loop)
/// still *guarantees* the dropped lanes are constant. Under [`TidLayout::Narrow`]
/// the library ordinal lives in the always-retained `secondary` lane, so it never
/// needs a lane of its own.
/// Under `Auto`, the CB lane is kept when the first record carries a CB tag and
/// the tertiary (MI) lane when it carries an MI tag. Under [`TidLayout::Wide`] the
/// `cb_hash` lane also holds the strands and library, so it is always kept,
/// whatever `spec` says.
#[must_use]
pub fn select_template_variant(
    first_key: Option<&TemplateKey>,
    spec: KeyTypesSpec,
    layout: TidLayout,
) -> TemplateKeyVariant {
    let variant = match spec {
        KeyTypesSpec::Full => TemplateKeyVariant { cb: true, tertiary: true },
        KeyTypesSpec::None => TemplateKeyVariant { cb: false, tertiary: false },
        KeyTypesSpec::Explicit { cb, tertiary } => TemplateKeyVariant { cb, tertiary },
        KeyTypesSpec::Auto => match first_key {
            None => TemplateKeyVariant { cb: false, tertiary: false },
            Some(k) => TemplateKeyVariant { cb: k.cb_hash != 0, tertiary: k.tertiary != 0 },
        },
    };
    match layout {
        TidLayout::Narrow => variant,
        TidLayout::Wide => TemplateKeyVariant { cb: true, ..variant },
    }
}

// ============================================================================
// Dropped-lane violation detection
// ============================================================================

/// A dropped-lane violation discovered during decode-time verify.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DroppedLaneViolation {
    /// A record carried a CB tag absent from the first record.
    Cb,
    /// A record carried an MI value differing from the first record.
    Mi,
}

impl DroppedLaneViolation {
    /// The `--key-types` token that re-includes this lane.
    #[must_use]
    pub fn key_types_token(self) -> &'static str {
        match self {
            DroppedLaneViolation::Cb => "cb",
            DroppedLaneViolation::Mi => "mi",
        }
    }
}

/// Verify that the lanes the chosen `variant` dropped are constant for `cur`
/// relative to the sort's `first` full key. Returns the first violation found,
/// or `None` if all dropped lanes match.
#[must_use]
pub fn verify_dropped_lanes(
    first: &TemplateKey,
    cur: &TemplateKey,
    variant: TemplateKeyVariant,
) -> Option<DroppedLaneViolation> {
    if !variant.cb && cur.cb_hash != first.cb_hash {
        return Some(DroppedLaneViolation::Cb);
    }
    if !variant.tertiary && cur.tertiary != first.tertiary {
        return Some(DroppedLaneViolation::Mi);
    }
    None
}

/// The read name of a record that violated a dropped lane, for its error
/// message: the bytes [`RawRecordView::read_name`](fgumi_raw_bam::RawRecordView::read_name)
/// returns when `l_read_name` fits inside `body`, else `<malformed read name>`.
/// The key extractor tolerates a name that overruns its body (it bounds-checks
/// the name), so such a record can reach the violation branch, which must not
/// slice past the body while formatting the error.
pub(crate) fn violation_read_name(body: &[u8]) -> String {
    let l = body.get(8).map_or(0, |&b| usize::from(b));
    let name: &[u8] = if l > 1 {
        match body.get(32..32 + l - 1) {
            Some(name) => name,
            None => return "<malformed read name>".to_owned(),
        }
    } else {
        &[]
    };
    String::from_utf8_lossy(name).into_owned()
}

/// Build the actionable error message for a dropped-lane violation.
#[must_use]
pub(crate) fn dropped_lane_error(name: &str, v: DroppedLaneViolation) -> anyhow::Error {
    let field = match v {
        DroppedLaneViolation::Cb => "CB",
        DroppedLaneViolation::Mi => "MI",
    };
    anyhow::anyhow!(
        "record {name} carries a {field} value absent from the input's first record; \
         re-run with --key-types {}",
        v.key_types_token(),
    )
}

#[cfg(test)]
mod tests {
    use fgumi_raw_bam::SamTag;
    use fgumi_raw_bam::testutil::make_bam_bytes;
    use noodles::sam::Header;

    use super::*;
    use crate::arena_pool::PooledSegmentedBuf;
    use crate::inline::{TemplateKey24, TemplateKey40};
    use crate::segmented_buf::SegmentedBuf;
    use crate::template_key::{KeyTypesSpec, extract_template_key_inline};

    /// `CB:Z:<value>` aux bytes.
    fn cb_aux(value: &[u8]) -> Vec<u8> {
        let mut aux = b"CBZ".to_vec();
        aux.extend_from_slice(value);
        aux.push(0);
        aux
    }

    /// `MI:Z:<value>` aux bytes (feeds the tertiary lane).
    fn mi_aux(value: &[u8]) -> Vec<u8> {
        let mut aux = b"MIZ".to_vec();
        aux.extend_from_slice(value);
        aux.push(0);
        aux
    }

    /// A mapped, paired record body (names chosen so `len + 1` is a multiple of 4,
    /// per `make_bam_bytes`'s alignment note).
    fn rec(pos: i32, name: &[u8], aux: &[u8]) -> Vec<u8> {
        make_bam_bytes(0, pos, 0x3, name, &[], 20, 0, pos + 50, aux)
    }

    /// Reads that differ only in hard clipping, on their own CIGAR or their mate's
    /// `MC`, get one sort key.
    #[rstest::rstest]
    #[case::forward_hard(false, "10H10M", "10M")]
    #[case::reverse_hard(true, "10M10H", "10M")]
    #[case::forward_mixed(false, "10H5S10M", "5S10M")]
    #[case::reverse_mixed(true, "10M5S10H", "10M5S")]
    fn sort_key_ignores_hard_clips(
        #[case] reverse: bool,
        #[case] clipped: &str,
        #[case] soft_only: &str,
        #[values(false, true)] clip_own: bool,
        #[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout,
    ) {
        use fgumi_raw_bam::flags::{MATE_REVERSE, PAIRED, REVERSE};
        let lookup = LibraryLookup::from_header(&Header::default());
        let flag = PAIRED | if reverse { REVERSE | MATE_REVERSE } else { 0 };
        let key = |own: &str, mate: &str| {
            let aux = [b"MCZ".as_slice(), mate.as_bytes(), b"\0"].concat();
            let ops = fgumi_raw_bam::parse_cigar_string_ops(own).expect("valid CIGAR");
            let len = fgumi_raw_bam::query_length_from_cigar(&ops);
            let rec = make_bam_bytes(0, 100, flag, b"rea", &ops, len, 0, 200, &aux);
            extract_template_key_inline(&rec, &lookup, None, &cb_hasher(), layout)
        };
        let clipped_key = if clip_own { key(clipped, soft_only) } else { key(soft_only, clipped) };
        assert_eq!(clipped_key, key(soft_only, soft_only));
    }

    /// One-segment arena holding `base` bytes of padding, then the records as
    /// `[u32 LE len][body]*` frames. Returns the arena and `(byte_start, byte_end)`.
    fn arena_with(records: &[Vec<u8>], base: usize) -> (PooledSegmentedBuf, u64, u64) {
        let mut frames = Vec::new();
        for r in records {
            frames.extend_from_slice(&u32::try_from(r.len()).unwrap().to_le_bytes());
            frames.extend_from_slice(r);
        }
        let mut buf = SegmentedBuf::with_capacity(0, base + frames.len() + 64);
        if base > 0 {
            let off = buf.extend_from_slice(&vec![0u8; base]);
            assert_eq!(off, 0);
        }
        let start = buf.extend_from_slice(&frames);
        assert_eq!(start, base, "frames must be contiguous right after the padding");
        (PooledSegmentedBuf::unpooled(buf), start as u64, (start + frames.len()) as u64)
    }

    fn seed(cell_tag: Option<SamTag>, key_types: KeyTypesSpec) -> TemplateKeySeed {
        TemplateKeySeed::from_header(&Header::default(), cell_tag, key_types)
    }

    /// For every lane width, each ref's key must equal the narrowing of the key
    /// `extract_template_key_inline` computes directly (an oracle outside the
    /// code under test), and its offset/len must point at the record's body.
    /// Records carry CB and MI so the Cb32/Tert32/K40 lanes hold non-zero values;
    /// every record has the same CB/MI as the first, so no lane is dropped.
    #[rstest::rstest]
    #[case::k24(KeyTypesSpec::None)]
    #[case::cb32(KeyTypesSpec::Explicit { cb: true, tertiary: false })]
    #[case::tert32(KeyTypesSpec::Explicit { cb: false, tertiary: true })]
    #[case::k40(KeyTypesSpec::Full)]
    fn batch_keys_equal_serial_keys(#[case] spec: KeyTypesSpec) {
        let mut aux = cb_aux(b"ACGT");
        aux.extend_from_slice(&mi_aux(b"7"));
        let records: Vec<Vec<u8>> = [5, 3, 9, 3, 1, 8, 2, 7]
            .iter()
            .enumerate()
            .map(|(i, &p)| rec(100 + p, format!("k{i}a").as_bytes(), &aux))
            .collect();
        let ctx = seed(Some(SamTag::CB), spec).provision(&records[0]);
        let (arena, start, end) = arena_with(&records, 0);
        macro_rules! check {
            ($k:ty) => {{
                let batch = ctx.extract_batch::<$k>(&arena, start, end, 8, 0).unwrap();
                assert!(batch.violation.is_none());
                assert_eq!(batch.refs.len(), records.len());
                let mut off = start + 4;
                for (r, body) in batch.refs.iter().zip(&records) {
                    let direct = extract_template_key_inline(
                        body,
                        &ctx.lib_lookup,
                        ctx.cell_tag,
                        &ctx.cb_hasher,
                        ctx.layout,
                    );
                    assert_eq!(r.key, <$k as TemplateLaneKey>::from_full(&direct));
                    assert_eq!((r.offset, r.len as usize), (off, body.len()));
                    off += body.len() as u64 + 4;
                }
            }};
        }
        match (ctx.variant.cb, ctx.variant.tertiary) {
            (false, false) => check!(TemplateKey24),
            (true, false) => check!(crate::inline::CbKey32),
            (false, true) => check!(crate::inline::TertKey32),
            (true, true) => check!(TemplateKey40),
        }
        for r in &records {
            let direct = extract_template_key_inline(
                r,
                &ctx.lib_lookup,
                ctx.cell_tag,
                &ctx.cb_hasher,
                ctx.layout,
            );
            assert_eq!(ctx.extract_one(r).0, direct, "extract_one is exactly the inline extractor");
        }
    }

    /// Two offenders; the earlier one is reported, at its run-relative index.
    #[test]
    fn batch_reports_the_lowest_indexed_violation() {
        let records = vec![
            rec(100, b"r0a", &cb_aux(b"AAAA")),
            rec(101, b"r1a", &cb_aux(b"AAAA")),
            rec(102, b"r2a", &cb_aux(b"CCCC")),
            rec(103, b"r3a", &cb_aux(b"AAAA")),
            rec(104, b"r4a", &cb_aux(b"GGGG")),
        ];
        // `None` drops the CB lane, so differing barcodes violate.
        let ctx = seed(Some(SamTag::CB), KeyTypesSpec::None).provision(&records[0]);
        let (arena, start, end) = arena_with(&records, 0);
        let batch = ctx.extract_batch::<TemplateKey24>(&arena, start, end, 5, 1000).unwrap();
        let v = batch.violation.expect("the dropped CB lane must be reported");
        assert_eq!(v.record_index, 1002, "r2a is record 2 of a batch starting at 1000");
        assert_eq!(v.name, "r2a");
        assert_eq!(batch.refs.len(), 5, "every record still gets a ref");
    }

    /// A frame whose `l_read_name` runs past its body still keys (the extractor
    /// bounds-checks the name) and, when it drops a lane, is reported under a
    /// placeholder name — the violation branch never slices past the body.
    #[test]
    fn a_violation_whose_read_name_overruns_its_frame_is_reported_not_a_panic() {
        let mut bad = rec(101, b"r1a", &[]);
        bad[8] = 200;
        assert!(32 + 199 > bad.len(), "the name must overrun the body");
        let records = vec![rec(100, b"r0a", &cb_aux(b"AAAA")), bad];
        // `None` drops the CB lane; the bad record has no CB, so it violates.
        let ctx = seed(Some(SamTag::CB), KeyTypesSpec::None).provision(&records[0]);
        let (arena, start, end) = arena_with(&records, 0);
        let batch = ctx.extract_batch::<TemplateKey24>(&arena, start, end, 2, 0).unwrap();
        let v = batch.violation.expect("the missing CB is a dropped-lane violation");
        assert_eq!((v.record_index, v.name.as_str()), (1, "<malformed read name>"));
    }

    /// Real batches start at or after `FRONT_REGION` (8 MiB); ref offsets are global
    /// arena offsets of the BODY (length prefix excluded).
    #[test]
    fn extract_batch_offsets_are_global_arena_offsets() {
        const BASE: usize = 8 * 1024 * 1024;
        let records: Vec<Vec<u8>> =
            (0..4).map(|i| rec(200 + i, format!("s{i}a").as_bytes(), &[])).collect();
        let ctx = seed(None, KeyTypesSpec::Full).provision(&records[0]);
        let (arena, start, end) = arena_with(&records, BASE);
        assert_eq!(start, BASE as u64);
        let batch = ctx.extract_batch::<TemplateKey40>(&arena, start, end, 4, 0).unwrap();
        assert_eq!(batch.refs.len(), records.len());
        for (r, original) in batch.refs.iter().zip(&records) {
            assert!(r.offset >= BASE as u64 + 4);
            assert_eq!(
                arena.slice(usize::try_from(r.offset).unwrap(), r.len as usize),
                &original[..]
            );
        }
    }

    /// Malformed batches are an `InvalidData` error naming the batch and the
    /// offending frame, never a panic or a short ref array. Each case pins the
    /// guard that fired by its message.
    #[rstest::rstest]
    #[case::more_records_than_frames(
        4,
        0,
        "fewer frames than n_records (4): record 80 has no block_size"
    )]
    #[case::frame_runs_past_end(3, 7, "record 79 at byte ")]
    #[case::trailing_bytes_after_last_frame(2, 0, "bytes remain after the last frame")]
    fn extract_batch_rejects_malformed_frames(
        #[case] n_records: u32,
        #[case] trim_end: u64,
        #[case] want: &str,
    ) {
        let records: Vec<Vec<u8>> =
            (0..3).map(|i| rec(300 + i, format!("m{i}a").as_bytes(), &[])).collect();
        let ctx = seed(None, KeyTypesSpec::Full).provision(&records[0]);
        let (arena, start, end) = arena_with(&records, 0);
        let Err(err) =
            ctx.extract_batch::<TemplateKey40>(&arena, start, end - trim_end, n_records, 77)
        else {
            panic!("malformed batch must be rejected");
        };
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        let msg = err.to_string();
        assert!(msg.starts_with("template key batch (first record 77): "), "{msg}");
        assert!(msg.contains(want), "{msg}");
        if trim_end > 0 {
            assert!(msg.contains(&format!("runs past byte_end {}", end - trim_end)), "{msg}");
        }
    }

    /// A corrupt `n_records` near `u32::MAX` is an `InvalidData` error, not an
    /// allocation abort: the ref reservation is capped by what the span holds.
    #[test]
    fn extract_batch_rejects_a_corrupt_record_count_without_reserving_it() {
        let records: Vec<Vec<u8>> =
            (0..3).map(|i| rec(300 + i, format!("c{i}a").as_bytes(), &[])).collect();
        let ctx = seed(None, KeyTypesSpec::Full).provision(&records[0]);
        let (arena, start, end) = arena_with(&records, 0);
        let Err(err) = ctx.extract_batch::<TemplateKey40>(&arena, start, end, u32::MAX - 1, 9)
        else {
            panic!("a corrupt record count must be rejected");
        };
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("fewer frames than n_records"), "{err}");
    }

    /// A corrupt `first_record_index` whose record range overflows `u64` is an
    /// `InvalidData` error before any frame is read, not a debug-build panic
    /// or a wrapped index in a release build's error messages.
    #[test]
    fn extract_batch_rejects_a_record_index_range_that_overflows() {
        let records: Vec<Vec<u8>> =
            (0..3).map(|i| rec(300 + i, format!("o{i}a").as_bytes(), &[])).collect();
        let ctx = seed(None, KeyTypesSpec::Full).provision(&records[0]);
        let (arena, start, end) = arena_with(&records, 0);
        let Err(err) = ctx.extract_batch::<TemplateKey40>(&arena, start, end, 3, u64::MAX - 1)
        else {
            panic!("an overflowing record index range must be rejected");
        };
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("record index range overflows u64"), "{err}");
        // The last index of the range is exactly `u64::MAX`: still valid.
        assert!(ctx.extract_batch::<TemplateKey40>(&arena, start, end, 3, u64::MAX - 2).is_ok());
    }

    /// The reservation never exceeds the frames the span can hold, and is the
    /// claimed count when that fits.
    #[test]
    fn ref_reservation_is_capped_by_the_span() {
        let frame = 4 + MIN_BAM_RECORD_LEN;
        assert_eq!(ref_reservation(u32::MAX - 1, 3 * frame), 3);
        assert_eq!(ref_reservation(u32::MAX, 0), 0);
        assert_eq!(ref_reservation(2, 3 * frame), 2);
    }

    /// A frame shorter than the 32 fixed BAM bytes is rejected before the key
    /// extractor indexes its fixed fields; the message locates the frame.
    #[test]
    fn extract_batch_rejects_a_frame_shorter_than_a_bam_record() {
        let first = rec(1, b"f0a", &[]);
        let ctx = seed(None, KeyTypesSpec::Full).provision(&first);
        let (arena, start, end) = arena_with(&[vec![0u8; 12]], 0);
        let Err(err) = ctx.extract_batch::<TemplateKey40>(&arena, start, end, 1, 5) else {
            panic!("a 12-byte frame must be rejected");
        };
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        assert!(
            err.to_string().contains(&format!(
                "record 5 at byte {start}: block_size 12 is shorter than a BAM record"
            )),
            "{err}"
        );
    }

    /// The erased dispatch picks the arm matching the provisioned variant, for
    /// all four lane widths.
    #[rstest::rstest]
    #[case::k24(KeyTypesSpec::None, TemplateKeyVariant { cb: false, tertiary: false })]
    #[case::cb32(
        KeyTypesSpec::Explicit { cb: true, tertiary: false },
        TemplateKeyVariant { cb: true, tertiary: false }
    )]
    #[case::tert32(
        KeyTypesSpec::Explicit { cb: false, tertiary: true },
        TemplateKeyVariant { cb: false, tertiary: true }
    )]
    #[case::k40(KeyTypesSpec::Full, TemplateKeyVariant { cb: true, tertiary: true })]
    fn erased_dispatch_matches_the_variant(
        #[case] spec: KeyTypesSpec,
        #[case] want: TemplateKeyVariant,
    ) {
        let records: Vec<Vec<u8>> =
            (0..5).map(|i| rec(400 + i, format!("e{i}a").as_bytes(), &[])).collect();
        let ctx = seed(None, spec).provision(&records[0]);
        assert_eq!(ctx.variant, want);
        let (arena, start, end) = arena_with(&records, 0);
        let (refs, violation) = ctx.extract_batch_erased(&arena, start, end, 5, 0).unwrap();
        assert!(violation.is_none());
        assert_eq!(refs.variant(), want);
        assert_eq!(refs.len(), 5);
        assert_eq!(refs.byte_len(), 5 * want.ref_width());
        let arm_ok = matches!(
            (&refs, want.cb, want.tertiary),
            (ExtractedRefs::K24(_), false, false)
                | (ExtractedRefs::Cb32(_), true, false)
                | (ExtractedRefs::Tert32(_), false, true)
                | (ExtractedRefs::K40(_), true, true)
        );
        assert!(arm_ok);
    }

    /// The batched violation's error is byte-identical to the one the per-record
    /// accumulator returns for the same offending record (`TemplateStrategy`
    /// wraps that one with `{:#}`, as `into_io_error` does).
    #[test]
    fn violation_message_matches_the_serial_path() {
        let records =
            vec![rec(100, b"r0a", &cb_aux(b"AAAA")), rec(101, b"offender", &cb_aux(b"CCCC"))];
        let mut acc = crate::TemplateArenaAccumulator::from_header(
            &Header::default(),
            Some(SamTag::CB),
            KeyTypesSpec::None,
        );
        acc.push(&records[0], 4, u32::try_from(records[0].len()).unwrap()).unwrap();
        let serial = acc
            .push(&records[1], 200, u32::try_from(records[1].len()).unwrap())
            .expect_err("the accumulator rejects the differing CB");

        let ctx = seed(Some(SamTag::CB), KeyTypesSpec::None).provision(&records[0]);
        let (arena, start, end) = arena_with(&records, 0);
        let (_, violation) = ctx.extract_batch_erased(&arena, start, end, 2, 0).unwrap();
        let batched = violation.expect("the batch reports the differing CB").into_io_error();
        assert_eq!(batched.kind(), std::io::ErrorKind::InvalidData);
        assert_eq!(batched.to_string(), format!("{serial:#}"));
    }

    /// An empty batch (a run's empty terminal batch) is valid: no refs, no error.
    #[test]
    fn empty_batch_is_valid() {
        let first = rec(1, b"z0a", &[]);
        let ctx = seed(None, KeyTypesSpec::Auto).provision(&first);
        let (arena, start, _) = arena_with(&[first], 0);
        let b = ctx.extract_batch::<TemplateKey24>(&arena, start, start, 0, 9).unwrap();
        assert!(b.refs.is_empty() && b.violation.is_none());
    }
}

#[cfg(test)]
mod moved_key_tests {
    use super::*;
    use bstr::BString;
    use fgumi_raw_bam::flags;
    use fgumi_raw_bam::testutil::make_bam_bytes;
    use noodles::sam::header::record::value::Map;
    use noodles::sam::header::record::value::map::ReadGroup;
    use rstest::rstest;

    // ========================================================================
    // LibraryLookup tests
    // ========================================================================

    #[test]
    fn test_library_lookup_empty_header() {
        let header = Header::builder().build();
        let lookup = LibraryLookup::from_header(&header);
        assert!(lookup.rg_to_ordinal.is_empty());
    }

    #[test]
    fn test_library_lookup_single_rg() {
        let rg = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("LibA"))
            .build()
            .expect("valid");
        let header = Header::builder().add_read_group(BString::from("rg1"), rg).build();

        let lookup = LibraryLookup::from_header(&header);
        assert_eq!(lookup.rg_to_ordinal.len(), 1);
        // LibA is the only library, so it gets ordinal 1 (0 is reserved for empty/unknown)
        assert_eq!(
            *lookup.rg_to_ordinal.get(b"rg1".as_slice()).expect("rg1 should be in ordinal map"),
            1
        );
    }

    #[test]
    fn test_library_lookup_multiple_libraries() {
        let rg_a = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("LibC"))
            .build()
            .expect("valid");
        let rg_b = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("LibA"))
            .build()
            .expect("valid");
        let rg_c = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("LibB"))
            .build()
            .expect("valid");

        let header = Header::builder()
            .add_read_group(BString::from("rg1"), rg_a)
            .add_read_group(BString::from("rg2"), rg_b)
            .add_read_group(BString::from("rg3"), rg_c)
            .build();

        let lookup = LibraryLookup::from_header(&header);
        assert_eq!(lookup.rg_to_ordinal.len(), 3);

        // Libraries sorted alphabetically: LibA=1, LibB=2, LibC=3
        let rg2 = *lookup.rg_to_ordinal.get(b"rg2".as_slice()).expect("rg2");
        let rg3 = *lookup.rg_to_ordinal.get(b"rg3".as_slice()).expect("rg3");
        let rg1 = *lookup.rg_to_ordinal.get(b"rg1".as_slice()).expect("rg1");
        assert_eq!(rg2, 1); // LibA
        assert_eq!(rg3, 2); // LibB
        assert_eq!(rg1, 3); // LibC
    }

    #[test]
    fn test_library_lookup_unknown_rg_returns_zero() {
        let rg = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("LibA"))
            .build()
            .expect("valid");
        let header = Header::builder().add_read_group(BString::from("rg1"), rg).build();

        let lookup = LibraryLookup::from_header(&header);
        // A BAM record with no RG tag or unknown RG should return ordinal 0
        // We can test get_ordinal with a minimal BAM record that has no aux data
        let mut bam = vec![0u8; 36];
        bam[8] = 4; // l_read_name = 4
        bam[32..36].copy_from_slice(b"rea\0");
        assert_eq!(lookup.get_ordinal(&bam), 0);
    }

    // ========================================================================
    // find_string_tag_in_record tests (via fgumi_raw_bam)
    // ========================================================================

    /// Helper to build minimal BAM bytes with aux data appended.
    /// Fixed 32-byte header + read name "rea\0" (`l_read_name=4`) + no cigar + no seq + aux.
    fn build_bam_with_aux(aux_data: &[u8]) -> Vec<u8> {
        let l_read_name: u8 = 4; // "rea" + null
        let mut bam = vec![0u8; 32];
        bam[8] = l_read_name;
        // n_cigar_op = 0 (bytes 12-13 already zero)
        // l_seq = 0 (bytes 16-19 already zero)
        // read name
        bam.extend_from_slice(b"rea\0");
        // no cigar, no seq, no qual
        // append aux data
        bam.extend_from_slice(aux_data);
        bam
    }

    #[rstest::rstest]
    #[case::present(b"RGZgroup1\0".as_slice(), Some(b"group1".as_slice()))]
    #[case::absent(b"".as_slice(), None)]
    fn test_find_rg_tag(#[case] aux_data: &[u8], #[case] expected: Option<&[u8]>) {
        let bam = build_bam_with_aux(aux_data);
        assert_eq!(
            fgumi_raw_bam::RawRecordView::new(&bam).tags().find_string(SamTag::RG),
            expected
        );
    }

    #[test]
    fn test_find_rg_tag_after_other_tags() {
        // XY:i:42 followed by RG:Z:mygroup — aux built dynamically for the integer tag
        let mut aux = Vec::new();
        aux.extend_from_slice(b"XYi");
        aux.extend_from_slice(&42i32.to_le_bytes());
        aux.extend_from_slice(b"RGZmygroup\0");
        let bam = build_bam_with_aux(&aux);
        assert_eq!(
            fgumi_raw_bam::RawRecordView::new(&bam).tags().find_string(SamTag::RG),
            Some(b"mygroup".as_slice())
        );
    }

    // ========================================================================
    // extract_template_key_inline cell_tag tests
    // ========================================================================

    fn test_cb_hasher() -> ahash::RandomState {
        cb_hasher()
    }

    /// Build minimal BAM bytes with mapped read at (tid, pos) on the forward strand,
    /// with optional aux data appended.
    #[allow(clippy::cast_possible_truncation)]
    fn build_mapped_bam(tid: i32, pos: i32, name: &[u8], aux: &[u8]) -> Vec<u8> {
        let l_read_name = (name.len() + 1) as u8; // +1 for null terminator
        let mut bam = vec![0u8; 32];
        // ref_id at offset 0..4
        bam[0..4].copy_from_slice(&tid.to_le_bytes());
        // pos at offset 4..8
        bam[4..8].copy_from_slice(&pos.to_le_bytes());
        // l_read_name at offset 8
        bam[8] = l_read_name;
        // flags at offset 14..16: paired + proper pair = 0x03
        bam[14..16].copy_from_slice(&3u16.to_le_bytes());
        // mate_ref_id at offset 20..24: same tid
        bam[20..24].copy_from_slice(&tid.to_le_bytes());
        // mate_pos at offset 24..28: same pos
        bam[24..28].copy_from_slice(&pos.to_le_bytes());
        // read name
        bam.extend_from_slice(name);
        bam.push(0); // null terminator
        // no cigar, no seq, no qual
        // aux data
        bam.extend_from_slice(aux);
        bam
    }

    /// Build CB:Z: aux tag bytes.
    fn cb_aux(value: &[u8]) -> Vec<u8> {
        let mut aux = Vec::new();
        aux.extend_from_slice(b"CBZ");
        aux.extend_from_slice(value);
        aux.push(0); // null terminator
        aux
    }

    fn mi_key(mi: Option<&str>) -> TemplateKey {
        let lib_lookup = LibraryLookup::from_header(&Header::builder().build());
        let aux = mi.map(|v| [b"MIZ".as_slice(), v.as_bytes(), b"\0"].concat()).unwrap_or_default();
        let bam = build_mapped_bam(0, 100, b"read1", &aux);
        extract_template_key_inline(&bam, &lib_lookup, None, &test_cb_hasher(), TidLayout::Narrow)
    }

    /// The MI lane orders an absent MI first (as samtools' empty MI string does), then
    /// MI values numerically with `/A` before `/B`. MI 0 must not collide with an
    /// absent MI.
    #[rstest]
    #[case::absent_before_zero(None, Some("0"))]
    #[case::absent_before_zero_b(None, Some("0/B"))]
    #[case::zero_before_one(Some("0"), Some("1"))]
    #[case::a_before_b(Some("5/A"), Some("5/B"))]
    #[case::numeric_not_lexical(Some("9"), Some("10"))]
    fn test_extract_template_key_mi_lane_order(
        #[case] lower: Option<&str>,
        #[case] higher: Option<&str>,
    ) {
        assert!(mi_key(lower).tertiary < mi_key(higher).tertiary, "{lower:?} < {higher:?}");
    }

    /// Auto `--key-types` keeps the MI lane when the first record carries MI 0, as
    /// grouped output usually does; dropping it would fail the sort at the next MI.
    #[rstest]
    #[case::mi_zero(Some("0"), true)]
    #[case::mi_zero_a(Some("0/A"), true)]
    #[case::mi_absent(None, false)]
    fn test_auto_keeps_mi_lane_for_any_mi(#[case] mi: Option<&str>, #[case] tertiary: bool) {
        let variant =
            select_template_variant(Some(&mi_key(mi)), KeyTypesSpec::Auto, TidLayout::Narrow);
        assert_eq!(variant.tertiary, tertiary);
    }

    #[test]
    fn test_extract_template_key_cb_present_has_nonzero_hash() {
        let header = Header::builder().build();
        let lib_lookup = LibraryLookup::from_header(&header);
        let aux = cb_aux(b"ACGTACGT");
        let bam = build_mapped_bam(0, 100, b"read1", &aux);

        let key = extract_template_key_inline(
            &bam,
            &lib_lookup,
            Some(SamTag::CB),
            &test_cb_hasher(),
            TidLayout::Narrow,
        );
        assert_ne!(key.cb_hash, 0, "CB present should produce non-zero cb_hash");
    }

    #[test]
    fn test_extract_template_key_cb_absent_has_zero_hash() {
        let header = Header::builder().build();
        let lib_lookup = LibraryLookup::from_header(&header);
        // No CB tag in aux data
        let bam = build_mapped_bam(0, 100, b"read1", &[]);

        let key = extract_template_key_inline(
            &bam,
            &lib_lookup,
            Some(SamTag::CB),
            &test_cb_hasher(),
            TidLayout::Narrow,
        );
        assert_eq!(key.cb_hash, 0, "missing CB tag should produce cb_hash=0");
    }

    #[test]
    fn test_extract_template_key_cell_tag_none_has_zero_hash() {
        let header = Header::builder().build();
        let lib_lookup = LibraryLookup::from_header(&header);
        let aux = cb_aux(b"ACGTACGT");
        let bam = build_mapped_bam(0, 100, b"read1", &aux);

        let key = extract_template_key_inline(
            &bam,
            &lib_lookup,
            None,
            &test_cb_hasher(),
            TidLayout::Narrow,
        );
        assert_eq!(key.cb_hash, 0, "cell_tag=None should produce cb_hash=0");
    }

    #[test]
    fn test_extract_template_key_different_cb_values_differ() {
        let header = Header::builder().build();
        let lib_lookup = LibraryLookup::from_header(&header);

        let aux1 = cb_aux(b"ACGTACGT");
        let bam1 = build_mapped_bam(0, 100, b"read1", &aux1);
        let key1 = extract_template_key_inline(
            &bam1,
            &lib_lookup,
            Some(SamTag::CB),
            &test_cb_hasher(),
            TidLayout::Narrow,
        );

        let aux2 = cb_aux(b"TGCATGCA");
        let bam2 = build_mapped_bam(0, 100, b"read1", &aux2);
        let key2 = extract_template_key_inline(
            &bam2,
            &lib_lookup,
            Some(SamTag::CB),
            &test_cb_hasher(),
            TidLayout::Narrow,
        );

        assert_ne!(
            key1.cb_hash, key2.cb_hash,
            "different CB values should produce different hashes"
        );
    }

    #[test]
    fn test_extract_template_key_cb_hash_is_deterministic() {
        let header = Header::builder().build();
        let lib_lookup = LibraryLookup::from_header(&header);
        let aux = cb_aux(b"ACGTACGT");
        let bam = build_mapped_bam(0, 100, b"read1", &aux);

        let key1 = extract_template_key_inline(
            &bam,
            &lib_lookup,
            Some(SamTag::CB),
            &test_cb_hasher(),
            TidLayout::Narrow,
        );
        let key2 = extract_template_key_inline(
            &bam,
            &lib_lookup,
            Some(SamTag::CB),
            &test_cb_hasher(),
            TidLayout::Narrow,
        );
        assert_eq!(key1.cb_hash, key2.cb_hash, "same input should produce same cb_hash");
    }

    /// Encode a `tc:B:i` aux tag carrying the 6-element template-coordinate
    /// array `[tid1, pos1, neg1, tid2, pos2, neg2]` that `fgumi zipper` stamps
    /// onto secondary/supplementary reads.
    fn tc_aux(vals: &[i32; 6]) -> Vec<u8> {
        let mut aux = Vec::new();
        fgumi_raw_bam::append_i32_array_tag(&mut aux, SamTag::TC, vals);
        aux
    }

    /// Every arm of `extract_template_key_inline` (a mapped pair on several contigs and
    /// strands, a read whose mate is unmapped, the unmapped mate itself, a fully unmapped pair,
    /// and a `tc`-keyed supplementary) keys records in the same order under the wide layout as
    /// under the narrow one, on tids both layouts hold.
    #[test]
    fn wide_extraction_orders_every_arm_as_narrow_does() {
        use fgumi_raw_bam::SamBuilder;
        let read =
            |name: &str, flag: u16, (tid, pos): (i32, i32), (mate_tid, mate_pos): (i32, i32)| {
                let mut b = SamBuilder::new();
                b.read_name(name.as_bytes())
                    .ref_id(tid)
                    .pos(pos)
                    .flags(flags::PAIRED | flag)
                    .mate_ref_id(mate_tid)
                    .mate_pos(mate_pos);
                if flag & flags::UNMAPPED == 0 {
                    b.cigar_ops(&[10 << 4]);
                }
                if flag & flags::MATE_UNMAPPED == 0 {
                    b.add_string_tag(SamTag::MC, b"10M");
                }
                b.build()
            };
        let (r1, r2) = (flags::FIRST_SEGMENT, flags::LAST_SEGMENT);
        let (rev, mrev) = (flags::REVERSE, flags::MATE_REVERSE);
        let (unmapped, mate_unmapped) = (flags::UNMAPPED, flags::MATE_UNMAPPED);
        let records: Vec<Vec<u8>> = vec![
            read("pairA", r1 | mrev, (2, 500), (2, 900)).as_ref().to_vec(),
            read("pairA", r2 | rev, (2, 900), (2, 500)).as_ref().to_vec(),
            read("pairB", r1 | rev, (0, 700), (5, 100)).as_ref().to_vec(),
            read("pairB", r2 | mrev, (5, 100), (0, 700)).as_ref().to_vec(),
            read("pairC", r1, (0, 700), (5, 100)).as_ref().to_vec(),
            read("pairC", r2, (5, 100), (0, 700)).as_ref().to_vec(),
            read("half", r1 | mate_unmapped, (1, 300), (1, 300)).as_ref().to_vec(),
            read("half", r2 | unmapped, (1, 300), (1, 300)).as_ref().to_vec(),
            read("none", r1 | unmapped | mate_unmapped, (-1, -1), (-1, -1)).as_ref().to_vec(),
            read("none", r2 | unmapped | mate_unmapped, (-1, -1), (-1, -1)).as_ref().to_vec(),
            build_secondary_or_supplementary_bam(
                9_000,
                400,
                flags::SUPPLEMENTARY,
                b"supp",
                &tc_aux(&[0, 401, 0, 3, 1_401, 1]),
            ),
        ];
        let lib_lookup = LibraryLookup::from_header(&Header::builder().build());
        let order = |layout: TidLayout| {
            let keys: Vec<TemplateKey> = records
                .iter()
                .map(|r| {
                    extract_template_key_inline(r, &lib_lookup, None, &test_cb_hasher(), layout)
                })
                .collect();
            let mut idx: Vec<usize> = (0..keys.len()).collect();
            idx.sort_by_key(|&i| keys[i]);
            (idx, keys)
        };
        let ((narrow, narrow_keys), (wide, wide_keys)) =
            (order(TidLayout::Narrow), order(TidLayout::Wide));
        assert_ne!(narrow_keys, wide_keys, "the two layouts pack keys differently");
        assert_eq!(wide, narrow, "the wide layout orders records as the narrow one does");
        assert_eq!(wide.iter().rev().take(2).copied().collect::<Vec<_>>(), [9, 8], "unmapped last");
    }

    /// Build minimal BAM bytes for a mapped secondary/supplementary alignment:
    /// paired, mate mapped, at `own_pos`, with its mate at `mate_pos`, carrying the
    /// caller-supplied `sec_supp_flag` (`flags::SECONDARY` or `flags::SUPPLEMENTARY`),
    /// plus optional aux. Both flags route through the same `tc` keying branch.
    #[allow(clippy::cast_possible_truncation)]
    fn build_secondary_or_supplementary_bam(
        own_pos: i32,
        mate_pos: i32,
        sec_supp_flag: u16,
        name: &[u8],
        aux: &[u8],
    ) -> Vec<u8> {
        let l_read_name = (name.len() + 1) as u8;
        let mut bam = vec![0u8; 32];
        bam[0..4].copy_from_slice(&0i32.to_le_bytes()); // ref_id = chr0
        bam[4..8].copy_from_slice(&own_pos.to_le_bytes());
        bam[8] = l_read_name;
        // flags: PAIRED | (SECONDARY or SUPPLEMENTARY) -- mate is mapped.
        bam[14..16].copy_from_slice(&(flags::PAIRED | sec_supp_flag).to_le_bytes());
        bam[20..24].copy_from_slice(&0i32.to_le_bytes()); // mate ref_id = chr0
        bam[24..28].copy_from_slice(&mate_pos.to_le_bytes());
        bam.extend_from_slice(name);
        bam.push(0);
        bam.extend_from_slice(aux);
        bam
    }

    /// Build minimal BAM bytes for a mapped primary read on `chr0` with the
    /// caller-supplied `flag`, aligned at `own_pos` with its mate at `mate_pos`.
    /// No CIGAR, so the unclipped 5' position equals `own_pos`/`mate_pos`. Used to
    /// key the two primaries of a pair through the per-record (mapped) path so
    /// their `TemplateKey`s can be compared against the tc-keyed sec/supp keys.
    #[allow(clippy::cast_possible_truncation)]
    fn build_primary_bam(own_pos: i32, mate_pos: i32, flag: u16, name: &[u8]) -> Vec<u8> {
        let l_read_name = (name.len() + 1) as u8;
        let mut bam = vec![0u8; 32];
        bam[0..4].copy_from_slice(&0i32.to_le_bytes()); // ref_id = chr0
        bam[4..8].copy_from_slice(&own_pos.to_le_bytes());
        bam[8] = l_read_name;
        bam[14..16].copy_from_slice(&flag.to_le_bytes());
        bam[20..24].copy_from_slice(&0i32.to_le_bytes()); // mate ref_id = chr0
        bam[24..28].copy_from_slice(&mate_pos.to_le_bytes());
        bam.extend_from_slice(name);
        bam.push(0);
        bam
    }

    /// A secondary/supplementary alignment carries its own position and its mate's
    /// position, but **not** its own primary's position. Per-record keying (samtools
    /// / fgbio) can therefore only place it by the mate coordinate, which can drift a
    /// fragment-length from the template's true coordinate. Because `fgumi zipper`
    /// pre-computes the exact template coordinate into the `tc` tag, fgumi's
    /// template-coordinate sort can place the read **exactly** at its primary pair's
    /// coordinate — a placement samtools/fgbio cannot achieve. This is the novel
    /// fgumi capability; both SECONDARY and SUPPLEMENTARY take the tc branch.
    #[rstest]
    #[case::secondary(flags::SECONDARY)]
    #[case::supplementary(flags::SUPPLEMENTARY)]
    fn test_extract_template_key_secondary_supplementary_uses_tc_tag(#[case] sec_supp_flag: u16) {
        let header = Header::builder().build();
        let lib_lookup = LibraryLookup::from_header(&header);

        // Sec/supp of a left-anchored R1: the primary is at pos 1000, its mate (R2
        // primary) at 1400, but this alignment is at 9000. The exact template
        // coordinate (pos1) is 1000, carried in `tc` 1-based as zipper writes it.
        let tc = tc_aux(&[0, 1001, 0, 0, 1401, 1]);
        let supp = build_secondary_or_supplementary_bam(9000, 1400, sec_supp_flag, b"tmpl", &tc);
        let supp_key = extract_template_key_inline(
            &supp,
            &lib_lookup,
            None,
            &test_cb_hasher(),
            TidLayout::Narrow,
        );

        // A different template whose true coordinate (pos1) is 1200 — between the
        // read's exact coordinate (1000, from tc) and the mate-only approximation
        // (1400).
        let filler = build_mapped_bam(0, 1200, b"fillr", &[]);
        let filler_key = extract_template_key_inline(
            &filler,
            &lib_lookup,
            None,
            &test_cb_hasher(),
            TidLayout::Narrow,
        );

        assert!(
            supp_key < filler_key,
            "sec/supp must sort at its template coordinate (pos1=1000 via tc), before \
             the pos1=1200 template; per-record keying misplaces it at the mate \
             coordinate (1400), after the 1200 template"
        );
    }

    /// Without a `tc` tag, a secondary/supplementary must fall back to the per-record
    /// (own-position / mate) computation — the prior behavior — so the tc branch
    /// never changes keying for reads zipper did not stamp.
    #[rstest]
    #[case::secondary(flags::SECONDARY)]
    #[case::supplementary(flags::SUPPLEMENTARY)]
    fn test_extract_template_key_secondary_supplementary_without_tc_falls_back(
        #[case] sec_supp_flag: u16,
    ) {
        let header = Header::builder().build();
        let lib_lookup = LibraryLookup::from_header(&header);

        // Same geometry as the tc test, but no `tc` tag.
        let supp = build_secondary_or_supplementary_bam(9000, 1400, sec_supp_flag, b"tmpl", &[]);
        let supp_key = extract_template_key_inline(
            &supp,
            &lib_lookup,
            None,
            &test_cb_hasher(),
            TidLayout::Narrow,
        );

        // Fallback keys off the mate coordinate (1400), so it sorts AFTER the
        // pos1=1200 template — the unchanged, pre-tc behavior.
        let filler = build_mapped_bam(0, 1200, b"fillr", &[]);
        let filler_key = extract_template_key_inline(
            &filler,
            &lib_lookup,
            None,
            &test_cb_hasher(),
            TidLayout::Narrow,
        );

        assert!(
            supp_key > filler_key,
            "without tc, a sec/supp keeps the per-record (mate=1400) placement"
        );
    }

    /// Tie-case: with `(tid1, pos1, tid2, pos2)` held identical between a primary
    /// pair and its tc-stamped sec/supp reads, the tc branch must place the
    /// sec/supp read at the *exact same* `TemplateKey` as its primary — not merely
    /// nearby. This is the strong property the reviewer asked for: it pins down the
    /// full key (position lanes, strand lanes, library, CB, MI, name, **and** the
    /// `is_upper`/`is_read2` tiebreak), verifying tc ordering matches the mapped
    /// path rather than only asserting a coarse `<`/`>` placement.
    ///
    /// Geometry is a standard FR pair on `chr0`: R1 forward at unclipped-5' 1000
    /// (the lower/lane-1 end), R2 reverse at 1400 (the upper/lane-2 end). The two
    /// primaries key through the per-record path; the two sec/supp reads key
    /// through the tc branch. `is_read2` mirrors the primary `is_upper` here (R1 ->
    /// false, R2 -> true), so each sec/supp key is byte-identical to its primary's.
    #[rstest]
    #[case::secondary(flags::SECONDARY)]
    #[case::supplementary(flags::SUPPLEMENTARY)]
    fn test_extract_template_key_secondary_supplementary_matches_primary_via_tc(
        #[case] sec_supp_flag: u16,
    ) {
        const FIRST_SEGMENT: u16 = 0x40;
        const SECOND_SEGMENT: u16 = 0x80;
        const REVERSE: u16 = 0x10;
        const MATE_REVERSE: u16 = 0x20;

        let header = Header::builder().build();
        let lib_lookup = LibraryLookup::from_header(&header);
        let key = |bam: &[u8]| {
            extract_template_key_inline(
                bam,
                &lib_lookup,
                None,
                &test_cb_hasher(),
                TidLayout::Narrow,
            )
        };

        // Primaries through the per-record path. R1 (forward, lower) is lane 1;
        // R2 (reverse, upper) is lane 2. Both canonicalize to the same coordinate.
        let r1_primary =
            build_primary_bam(1000, 1400, flags::PAIRED | FIRST_SEGMENT | MATE_REVERSE, b"tmpl");
        let r2_primary =
            build_primary_bam(1400, 1000, flags::PAIRED | SECOND_SEGMENT | REVERSE, b"tmpl");
        let r1_primary_key = key(&r1_primary);
        let r2_primary_key = key(&r2_primary);

        // The two primaries co-locate but differ only in the is_upper tiebreak.
        assert_eq!(
            r1_primary_key.core_cmp(&r2_primary_key),
            std::cmp::Ordering::Equal,
            "the pair's two primaries share (tid1, pos1, tid2, pos2)"
        );
        assert_ne!(
            r1_primary_key, r2_primary_key,
            "primaries differ only in the is_upper tiebreak (R1 lower, R2 upper)"
        );

        // Sec/supp reads through the tc branch, stamped with the pair's exact
        // canonical template coordinate (1-based, as zipper writes it), but
        // aligned far away (own pos 9000).
        let tc = tc_aux(&[0, 1001, 0, 0, 1401, 1]);
        let r1_ss = build_secondary_or_supplementary_bam(
            9000,
            1400,
            sec_supp_flag | FIRST_SEGMENT,
            b"tmpl",
            &tc,
        );
        let r2_ss = build_secondary_or_supplementary_bam(
            9000,
            1000,
            sec_supp_flag | SECOND_SEGMENT,
            b"tmpl",
            &tc,
        );

        assert_eq!(
            key(&r1_ss),
            r1_primary_key,
            "R1 sec/supp keyed via tc must be byte-identical to the R1 primary key"
        );
        assert_eq!(
            key(&r2_ss),
            r2_primary_key,
            "R2 sec/supp keyed via tc must be byte-identical to the R2 primary key"
        );
    }

    /// A `tc` with neither end mapped, as `fgumi clip` writes when it unmaps every primary, keys a
    /// secondary or supplementary record exactly as those unmapped primaries, wherever it aligns.
    #[rstest]
    fn unknown_tc_keys_as_the_unmapped_primary(
        #[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout,
        #[values(flags::SECONDARY, flags::SUPPLEMENTARY)] non_primary_flag: u16,
        #[values(0, flags::PAIRED | 0x40, flags::PAIRED | 0x80)] segment: u16,
    ) {
        let lib_lookup = LibraryLookup::from_header(&Header::builder().build());
        let key = |bam: &[u8]| {
            extract_template_key_inline(bam, &lib_lookup, None, &test_cb_hasher(), layout)
        };
        let mate_unmapped = if segment & flags::PAIRED == 0 { 0 } else { flags::MATE_UNMAPPED };
        let primary = build_primary_bam(-1, -1, segment | flags::UNMAPPED | mate_unmapped, b"tmpl");
        let tc = tc_aux(&[i32::MAX, i32::MAX, 0, i32::MAX, i32::MAX, 0]);
        let other = build_secondary_or_supplementary_bam(
            9000,
            -1,
            segment | non_primary_flag | mate_unmapped,
            b"tmpl",
            &tc,
        );
        assert_eq!(key(&other), key(&primary));
    }

    /// The CIGAR string of BAM-encoded `ops`, for an `MC` tag.
    fn cigar_string(ops: &[u32]) -> String {
        use std::fmt::Write;
        let mut out = String::new();
        for op in ops {
            write!(out, "{}{}", op >> 4, b"MIDNSHP=X"[(op & 0xf) as usize] as char).unwrap();
        }
        out
    }

    /// Whether the unmapped record of [`half_mapped_pair`] carries its mate's `MC`.
    #[derive(Clone, Copy, Debug)]
    enum Mc {
        With,
        Without,
    }

    /// A half-mapped pair on `chr0`: a mapped R1 at 0-based `pos0` and an unmapped R2 placed at
    /// R1's position. The unmapped record carries `MC` with [`Mc::With`], and both carry `tc` when
    /// given.
    fn half_mapped_pair(
        pos0: i32,
        cigar: &[u32],
        reverse: bool,
        mc: Mc,
        tc: Option<[i32; 6]>,
    ) -> [Vec<u8>; 2] {
        let mapped_flags = flags::PAIRED
            | flags::FIRST_SEGMENT
            | flags::MATE_UNMAPPED
            | if reverse { flags::REVERSE } else { 0 };
        let unmapped_flags = flags::PAIRED
            | flags::LAST_SEGMENT
            | flags::UNMAPPED
            | if reverse { flags::MATE_REVERSE } else { 0 };

        let mut builder = fgumi_raw_bam::SamBuilder::new();
        builder
            .read_name(b"tmpl")
            .ref_id(0)
            .pos(pos0)
            .mate_ref_id(0)
            .mate_pos(pos0)
            .flags(mapped_flags)
            .cigar_ops(cigar);
        if let Some(tc) = tc {
            builder.add_array_i32(SamTag::TC, &tc);
        }
        let mapped = builder.build().as_ref().to_vec();

        builder.clear();
        builder
            .read_name(b"tmpl")
            .ref_id(0)
            .pos(pos0)
            .mate_ref_id(0)
            .mate_pos(pos0)
            .flags(unmapped_flags);
        if matches!(mc, Mc::With) {
            builder.add_string_tag(SamTag::MC, cigar_string(cigar).as_bytes());
        }
        if let Some(tc) = tc {
            builder.add_array_i32(SamTag::TC, &tc);
        }
        let unmapped = builder.build().as_ref().to_vec();
        [mapped, unmapped]
    }

    fn key_of(bam: &[u8]) -> TemplateKey {
        let lib_lookup = LibraryLookup::from_header(&Header::builder().build());
        extract_template_key_inline(bam, &lib_lookup, None, &test_cb_hasher(), TidLayout::Narrow)
    }

    /// A half-mapped pair stamped with the "first" `tc` form keys both records at the mapped read's
    /// unclipped 5' position, ahead of every full pair there, with the unmapped record upper.
    #[rstest]
    #[case::forward(&[10 << 4], false, Mc::With, 501)]
    #[case::soft_clipped(&[3 << 4 | 4, 7 << 4], false, Mc::With, 498)]
    #[case::reverse(&[10 << 4], true, Mc::With, 510)]
    #[case::no_mc_on_unmapped(&[3 << 4 | 4, 7 << 4], false, Mc::Without, 498)]
    fn stamped_half_mapped_pair_sorts_first_and_together(
        #[case] cigar: &[u32],
        #[case] reverse: bool,
        #[case] mc: Mc,
        #[case] pos1: i32,
    ) {
        let tc = [0, pos1, i32::from(reverse), -1, 0, 0];
        let [mapped, unmapped] = half_mapped_pair(500, cigar, reverse, mc, Some(tc));
        let (m, u) = (key_of(&mapped), key_of(&unmapped));
        assert_eq!((m.primary, m.secondary), (u.primary, u.secondary));
        assert!(m < u, "the mapped record sorts ahead of its unmapped mate");

        let first = |is_upper| {
            TemplateKey::with_form(
                TemplateKeyForm::First,
                TidLayout::Narrow,
                0,
                pos1 - 1,
                reverse,
                -1,
                0,
                false,
                0,
                0,
                (0, true),
                tmpl_hash(),
                is_upper,
            )
        };
        assert_eq!(m, first(false));
        assert_eq!(u, first(true));

        // Ahead of every full pair on the contig, even one at the same position and strand.
        let pair = TemplateKey::new(
            TidLayout::Narrow,
            0,
            pos1 - 1,
            reverse,
            0,
            900,
            true,
            0,
            0,
            (0, true),
            0,
            false,
        );
        assert!(u < pair);
    }

    /// A record keyed from its own fields (no `tc`) with a raw -1 tid keys on contig 0's lane,
    /// exactly as it did before the template-key tid lanes shifted to make room for the `tc`
    /// "first" sentinel. The expected keys are spelled with contig 0 where the record has -1;
    /// `is_upper` still follows the raw comparison.
    #[rstest]
    #[case::unmapped_mate_ref_minus_one(
        flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED, 0, 100, -1, 100,
        TemplateKey::new(
            TidLayout::Narrow, 0, 100, false, i32::MAX, i32::MAX, false, 0, 0, (0, true),
            tmpl_hash(), true,
        ),
    )]
    #[case::mapped_paired_mate_ref_minus_one(
        flags::PAIRED | flags::FIRST_SEGMENT, 0, 100, -1, 200,
        TemplateKey::new(
            TidLayout::Narrow, 0, 200, false, 0, 100, false, 0, 0, (0, true), tmpl_hash(), true,
        ),
    )]
    #[case::mapped_unpaired_ref_minus_one(
        0, -1, 100, -1, 0,
        TemplateKey::new(
            TidLayout::Narrow, 0, 100, false, i32::MAX, i32::MAX, false, 0, 0, (0, true),
            tmpl_hash(), false,
        ),
    )]
    fn own_field_minus_one_tid_keys_on_contig_zero_lane(
        #[case] flag: u16,
        #[case] tid: i32,
        #[case] pos: i32,
        #[case] mate_tid: i32,
        #[case] mate_pos: i32,
        #[case] expected: TemplateKey,
    ) {
        let bam = make_bam_bytes(tid, pos, flag, b"tmpl", &[10 << 4], 10, mate_tid, mate_pos, &[]);
        assert_eq!(key_of(&bam), expected);
    }

    /// The "first" `tc` form (`tid2 = -1`) is the one place -1 keeps its own lane: below contig 0's
    /// full pairs.
    #[test]
    fn first_form_tc_still_sorts_below_contig_zero_pair() {
        let [mapped, _] =
            half_mapped_pair(500, &[10 << 4], false, Mc::Without, Some([0, 501, 0, -1, 0, 0]));
        let pair = TemplateKey::new(
            TidLayout::Narrow,
            0,
            500,
            false,
            0,
            900,
            false,
            0,
            0,
            (0, true),
            0,
            false,
        );
        assert!(key_of(&mapped) < pair);
    }

    /// The name hash a key carries for the record named `tmpl`.
    fn tmpl_hash() -> u64 {
        LibraryLookup::from_header(&Header::builder().build()).hash_name(b"tmpl")
    }

    /// A secondary or supplementary record stamped with the "first" form keys at
    /// `tid2 = -1, pos2 = 0`, not the `i32::MAX` second slot of the older one-primary form.
    #[rstest]
    #[case::secondary(flags::SECONDARY)]
    #[case::supplementary(flags::SUPPLEMENTARY)]
    fn secondary_supplementary_with_first_form_tc_keys_first(#[case] sec_supp_flag: u16) {
        let tc = tc_aux(&[0, 501, 0, -1, 0, 0]);
        let bam = build_secondary_or_supplementary_bam(9000, 9000, sec_supp_flag, b"tmpl", &tc);
        assert_eq!(
            key_of(&bam),
            TemplateKey::with_form(
                TemplateKeyForm::First,
                TidLayout::Narrow,
                0,
                500,
                false,
                -1,
                0,
                false,
                0,
                0,
                (0, true),
                tmpl_hash(),
                false
            )
        );
    }

    /// Without `tc`, a half-mapped pair keys exactly as it always has: the mapped read with an
    /// unknown second slot, the unmapped read at its mate's position.
    #[rstest]
    #[case::forward(&[10 << 4], false, 500)]
    #[case::soft_clipped(&[3 << 4 | 4, 7 << 4], false, 497)]
    #[case::reverse(&[10 << 4], true, 509)]
    fn unstamped_half_mapped_pair_keys_as_today(
        #[case] cigar: &[u32],
        #[case] reverse: bool,
        #[case] unclipped: i32,
    ) {
        let [mapped, unmapped] = half_mapped_pair(500, cigar, reverse, Mc::With, None);
        let name = tmpl_hash();
        let (no_tid, no_pos) = (
            fgumi_raw_bam::TemplateCoordinateTag::UNKNOWN_REF,
            fgumi_raw_bam::TemplateCoordinateTag::UNKNOWN_POS,
        );
        assert_eq!(
            key_of(&mapped),
            TemplateKey::new(
                TidLayout::Narrow,
                0,
                unclipped,
                reverse,
                no_tid,
                no_pos,
                false,
                0,
                0,
                (0, true),
                name,
                false
            )
        );
        assert_eq!(
            key_of(&unmapped),
            TemplateKey::new(
                TidLayout::Narrow,
                0,
                unclipped,
                reverse,
                no_tid,
                no_pos,
                false,
                0,
                0,
                (0, true),
                name,
                true
            )
        );
    }

    /// A half-mapped pair re-stamped with its molecule's two-primary `tc` (the "joined" form a
    /// group join writes) keys with that molecule's full pair, so a joined half-mapped pair sorts
    /// and groups with it.
    #[test]
    fn joined_form_sorts_with_its_molecule() {
        let tc = [0, 501, 0, 0, 801, 3];
        let [mapped, unmapped] = half_mapped_pair(500, &[10 << 4], false, Mc::With, Some(tc));

        let r1 = build_primary_bam(500, 800, flags::PAIRED | 0x40 | flags::MATE_REVERSE, b"tmpl");
        let r2 = build_primary_bam(800, 500, flags::PAIRED | 0x80 | flags::REVERSE, b"tmpl");
        let pair = key_of(&r1);
        assert_eq!(pair.core_cmp(&key_of(&r2)), std::cmp::Ordering::Equal);

        for bam in [&mapped, &unmapped] {
            let k = key_of(bam);
            assert_eq!((k.primary, k.secondary), (pair.primary, pair.secondary));
            assert_eq!(k.core_cmp(&pair), std::cmp::Ordering::Equal);
        }
        // The mapped record is the pair's lower end and keys identically to its R1; the unmapped
        // one differs only in the `is_upper` tiebreak.
        assert_eq!(key_of(&mapped), pair);
        assert_ne!(key_of(&unmapped), pair);
    }

    /// A joined `tc` whose slots are equal (the molecule's other primary shares the half-mapped
    /// primary's tid, position and strand) keys both records alike, not collapsed for the mapped
    /// record only.
    #[rstest]
    #[case::forward(&[10 << 4], false, [0, 501, 0, 0, 501, 2])]
    #[case::reverse(&[10 << 4], true, [0, 510, 1, 0, 510, 3])]
    fn joined_form_with_equal_slots_keys_both_records_alike(
        #[case] cigar: &[u32],
        #[case] reverse: bool,
        #[case] tc: [i32; 6],
    ) {
        let [mapped, unmapped] = half_mapped_pair(500, cigar, reverse, Mc::With, Some(tc));
        let (m, u) = (key_of(&mapped), key_of(&unmapped));
        assert_eq!((m.primary, m.secondary), (u.primary, u.secondary));
        let expected = TemplateKey::new(
            TidLayout::Narrow,
            0,
            tc[1] - 1,
            reverse,
            0,
            tc[4] - 1,
            reverse,
            0,
            0,
            (0, true),
            tmpl_hash(),
            false,
        );
        assert_eq!(m, expected);
    }

    /// A secondary or supplementary record of a joined half-mapped template (its mate unmapped, as
    /// zipper sets it from the primaries) keys at its template's coordinate, with its mapped
    /// primary, even when the molecule's two primaries share a reference, position and strand.
    #[rstest]
    #[case::equal_slots_forward_supplementary(
        (0, 501, false), (0, 501, false), false, flags::SUPPLEMENTARY,
    )]
    #[case::equal_slots_reverse_supplementary(
        (0, 510, true), (0, 510, true), true, flags::SUPPLEMENTARY,
    )]
    #[case::equal_slots_secondary((0, 501, false), (0, 501, false), false, flags::SECONDARY)]
    #[case::distinct_slots_supplementary(
        (0, 501, false), (0, 801, true), false, flags::SUPPLEMENTARY,
    )]
    fn joined_secondary_or_supplementary_keys_with_its_primary(
        #[case] lower: (i32, i32, bool),
        #[case] upper: (i32, i32, bool),
        #[case] reverse: bool,
        #[case] sec_supp_flag: u16,
    ) {
        let tc =
            fgumi_raw_bam::TemplateCoordinateTag::from_primaries(lower, upper).to_joined_values();
        let [mapped, _] = half_mapped_pair(500, &[10 << 4], reverse, Mc::With, Some(tc));
        let mut builder = fgumi_raw_bam::SamBuilder::new();
        builder
            .read_name(b"tmpl")
            .ref_id(0)
            .pos(9000)
            .mate_ref_id(0)
            .mate_pos(500)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED | sec_supp_flag)
            .cigar_ops(&[10 << 4])
            .add_array_i32(SamTag::TC, &tc);
        let sec_supp = builder.build().as_ref().to_vec();
        let (p, s) = (key_of(&mapped), key_of(&sec_supp));
        assert_eq!((s.primary, s.secondary), (p.primary, p.secondary));
        assert_eq!(s.core_cmp(&p), std::cmp::Ordering::Equal);
    }

    /// A half-mapped primary carrying a `tc` fgumi never writes on one (a plain two-primary tag,
    /// with no joined bit, or the "first" form's slots reversed) keys exactly as the same records
    /// without `tc`.
    #[rstest]
    #[case::two_primary(&[10 << 4], false, [0, 501, 0, 0, 801, 1])]
    #[case::two_primary_equal_slots(&[10 << 4], false, [0, 501, 0, 0, 501, 0])]
    #[case::two_primary_elsewhere(&[10 << 4], false, [0, 9001, 0, 0, 9301, 1])]
    #[case::first_form_reversed_slots(&[10 << 4], false, [-1, 0, 0, 0, 501, 0])]
    #[case::max_form_forward(&[10 << 4], false, [0, 501, 0, i32::MAX, i32::MAX, 0])]
    #[case::max_form_soft_clipped(&[3 << 4 | 4, 7 << 4], false, [0, 498, 0, i32::MAX, i32::MAX, 0])]
    #[case::max_form_reverse(&[10 << 4], true, [0, 510, 1, i32::MAX, i32::MAX, 0])]
    fn half_mapped_with_other_tc_keys_as_without_tc(
        #[case] cigar: &[u32],
        #[case] reverse: bool,
        #[case] tc: [i32; 6],
    ) {
        let [m_tc, u_tc] = half_mapped_pair(500, cigar, reverse, Mc::With, Some(tc));
        let [m_plain, u_plain] = half_mapped_pair(500, cigar, reverse, Mc::With, None);
        assert_eq!(key_of(&m_tc), key_of(&m_plain));
        assert_eq!(key_of(&u_tc), key_of(&u_plain));
    }

    /// A half-mapped primary carrying the one-primary `tc` at another end than its own (a tag
    /// written by another tool) keys at the tag's end: both records key as a pair whose mapped read
    /// is there, as the grouper keys them.
    #[test]
    fn half_mapped_with_max_form_tc_elsewhere_keys_at_the_tag() {
        let tc = [0, 9001, 0, i32::MAX, i32::MAX, 0];
        let [m_tc, u_tc] = half_mapped_pair(500, &[10 << 4], false, Mc::With, Some(tc));
        let [m_there, u_there] = half_mapped_pair(9000, &[10 << 4], false, Mc::With, None);
        assert_eq!(key_of(&m_tc), key_of(&m_there));
        assert_eq!(key_of(&u_tc), key_of(&u_there));
    }

    /// One end of a template for [`form_record`]: `(tid, 0-based position)`; every read is a
    /// forward `10M`, so its unclipped 5' end is its position.
    type At = (i32, i32);

    /// A mapped record named `name` with flags `flag` at `me`, its mate at `mate` (unmapped when
    /// the flags say so), with `MC` when the mate is mapped and `tc` when given.
    fn form_record(name: &str, flag: u16, me: At, mate: At, tc: Option<[i32; 6]>) -> Vec<u8> {
        let mut builder = fgumi_raw_bam::SamBuilder::new();
        builder
            .read_name(name.as_bytes())
            .ref_id(me.0)
            .pos(me.1)
            .mate_ref_id(mate.0)
            .mate_pos(mate.1)
            .flags(flag);
        if flag & flags::UNMAPPED == 0 {
            builder.cigar_ops(&[10 << 4]);
        }
        if flag & flags::PAIRED != 0 && flag & flags::MATE_UNMAPPED == 0 {
            builder.add_string_tag(SamTag::MC, b"10M");
        }
        if let Some(tc) = tc {
            builder.add_array_i32(SamTag::TC, &tc);
        }
        builder.build().as_ref().to_vec()
    }

    /// Both primaries of a pair named `name` with R1 at `r1` and R2 at `r2`, each carrying `tc`.
    fn pair_records(name: &str, r1: At, r2: At, tc: Option<[i32; 6]>) -> [Vec<u8>; 2] {
        [
            form_record(name, flags::PAIRED | flags::FIRST_SEGMENT, r1, r2, tc),
            form_record(name, flags::PAIRED | flags::LAST_SEGMENT, r2, r1, tc),
        ]
    }

    /// The `tc` values of a pair with ends `a` and `b`, 1-based as zipper writes them.
    fn tc_of(a: At, b: At) -> fgumi_raw_bam::TemplateCoordinateTag {
        fgumi_raw_bam::TemplateCoordinateTag::from_primaries(
            (a.0, a.1 + 1, false),
            (b.0, b.1 + 1, false),
        )
    }

    /// Complete records in template-coordinate order, with byte identity as a tie breaker.
    fn sorted_records(records: &[Vec<u8>], layout: TidLayout) -> Vec<Vec<u8>> {
        let lib_lookup = LibraryLookup::from_header(&Header::builder().build());
        let mut keyed: Vec<_> = records
            .iter()
            .map(|r| {
                (
                    extract_template_key_inline(r, &lib_lookup, None, &test_cb_hasher(), layout),
                    r.clone(),
                )
            })
            .collect();
        keyed.sort();
        keyed.into_iter().map(|(_, record)| record).collect()
    }

    /// The records of one template per block of contig `c`, each named `c{c}_{block}`: a
    /// half-mapped template in the "first" form at 500; a cross-first pair from `c` at 600 to
    /// contig 5; a same-contig pair at 200 and 300; a carried molecule from contig 1 at 700 to `c`
    /// at 800; and an unpaired read at 50. Their positions alone would order them otherwise.
    fn contig_blocks(c: i32) -> Vec<Vec<u8>> {
        use fgumi_raw_bam::TemplateCoordinateTag as Tc;
        let first = Tc::one_primary_first((c, 501, false)).to_values();
        let mapped = flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED;
        let unmapped = flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED;
        let cross = Tc::cross_first((c, 601, false), (5, 101, false)).to_values();
        let carried = tc_of((1, 700), (c, 800)).to_carried_values();
        let mut out = vec![
            form_record(&format!("c{c}_first"), mapped, (c, 500), (c, 500), Some(first)),
            form_record(&format!("c{c}_first"), unmapped, (c, 500), (c, 500), Some(first)),
        ];
        out.extend(pair_records(&format!("c{c}_cross"), (c, 600), (5, 100), Some(cross)));
        out.extend(pair_records(&format!("c{c}_pair"), (c, 200), (c, 300), None));
        out.extend(pair_records(&format!("c{c}_carried"), (1, 700), (c, 800), Some(carried)));
        out.push(form_record(&format!("c{c}_tail"), 0, (c, 50), (-1, -1), None));
        out
    }

    /// On every contig, stamped templates sort in the five blocks: "first", cross-first from the
    /// contig, same-contig pairs, carried to the contig, then the one-primary tail. A pair's far
    /// record sorts with it on its lower contig, and a carried molecule's lower record with it on
    /// its far contig.
    #[rstest]
    #[case::stamped(contig_blocks as fn(i32) -> Vec<Vec<u8>>)]
    fn contig_blocks_sort_in_order(
        #[case] blocks: fn(i32) -> Vec<Vec<u8>>,
        #[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout,
    ) {
        let mut records: Vec<Vec<u8>> = [4, 2, 3].into_iter().flat_map(blocks).collect();
        records.reverse();
        let expected: Vec<String> = [2, 3, 4]
            .into_iter()
            .flat_map(|c| {
                ["first", "first", "cross", "cross", "pair", "pair", "carried", "carried", "tail"]
                    .map(|block| format!("c{c}_{block}"))
            })
            .collect();
        let sorted = sorted_records(&records, layout);
        let expected_records: Vec<_> = [2, 3, 4].into_iter().flat_map(blocks).collect();
        assert_eq!(sorted, expected_records);
        let names: Vec<_> = sorted
            .iter()
            .map(|r| {
                String::from_utf8(fgumi_raw_bam::RawRecordView::new(r).read_name().to_vec())
                    .unwrap()
            })
            .collect();
        assert_eq!(names, expected);
    }

    /// Within the cross-first block, pairs keep their natural template-coordinate order: by far
    /// tid, then lower position. The whole block sorts ahead of the contig's pairs, even one at a
    /// lower position.
    #[rstest]
    fn cross_first_block_keeps_natural_order(
        #[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout,
    ) {
        use fgumi_raw_bam::TemplateCoordinateTag as Tc;
        let cross = |name: &str, far: i32, pos: i32| {
            let tc = Tc::cross_first((3, pos + 1, false), (far, 1_001, false)).to_values();
            pair_records(name, (3, pos), (far, 1_000), Some(tc))
        };
        let records: Vec<Vec<u8>> = [
            pair_records("pair_at20", (3, 20), (3, 30), None),
            cross("to5_at100", 5, 100),
            cross("to4_at200", 4, 200),
            cross("to4_at50", 4, 50),
        ]
        .into_iter()
        .flatten()
        .collect();
        let sorted = sorted_records(&records, layout);
        let expected_records: Vec<_> = [
            cross("to4_at50", 4, 50),
            cross("to4_at200", 4, 200),
            cross("to5_at100", 5, 100),
            pair_records("pair_at20", (3, 20), (3, 30), None),
        ]
        .into_iter()
        .flatten()
        .collect();
        assert_eq!(sorted, expected_records);
        let names: Vec<_> = sorted
            .iter()
            .map(|r| {
                String::from_utf8(fgumi_raw_bam::RawRecordView::new(r).read_name().to_vec())
                    .unwrap()
            })
            .collect();
        assert_eq!(
            names,
            [
                "to4_at50",
                "to4_at50",
                "to4_at200",
                "to4_at200",
                "to5_at100",
                "to5_at100",
                "pair_at20",
                "pair_at20"
            ]
        );
    }

    /// A cross-contig primary keys from `tc` only in the cross-first or carried form; with no `tc`,
    /// or any other form, it keys from its own fields as a plain pair.
    #[rstest]
    #[case::no_tc(None)]
    #[case::two_primary(Some(tc_of((3, 600), (5, 100)).to_values()))]
    #[case::one_primary(
        Some(fgumi_raw_bam::TemplateCoordinateTag::one_primary((3, 601, false)).to_values()),
    )]
    fn cross_contig_primary_without_a_form_keys_as_a_plain_pair(#[case] tc: Option<[i32; 6]>) {
        let [r1, r2] = pair_records("tmpl", (3, 600), (5, 100), tc);
        let plain = |is_upper| {
            TemplateKey::new(
                TidLayout::Narrow,
                3,
                600,
                false,
                5,
                100,
                false,
                0,
                0,
                (0, true),
                tmpl_hash(),
                is_upper,
            )
        };
        assert_eq!((key_of(&r1), key_of(&r2)), (plain(false), plain(true)));
    }

    #[rstest]
    #[case::mapped_mate(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED, false)]
    #[case::unmapped_mate(flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED, true)]
    fn carried_half_mapped_primary_keys_on_far_contig(
        #[case] flag: u16,
        #[case] upper: bool,
        #[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout,
    ) {
        let record = form_record("tmpl", flag, (3, 800), (3, 800), Some([1, 701, 0, 3, 801, 10]));
        let lookup = LibraryLookup::from_header(&Header::builder().build());
        let key = extract_template_key_inline(&record, &lookup, None, &test_cb_hasher(), layout);
        let expected = TemplateKey::with_form(
            TemplateKeyForm::Carried,
            layout,
            1,
            700,
            false,
            3,
            800,
            false,
            0,
            0,
            (0, true),
            tmpl_hash(),
            upper,
        );
        assert_eq!(key, expected);
        let pair = TemplateKey::new(
            layout,
            3,
            900,
            false,
            3,
            950,
            false,
            0,
            0,
            (0, true),
            tmpl_hash(),
            false,
        );
        let tail = TemplateKey::new(
            layout,
            3,
            10,
            false,
            i32::MAX,
            i32::MAX,
            false,
            0,
            0,
            (0, true),
            tmpl_hash(),
            false,
        );
        assert!(pair < key && key < tail);
    }

    #[rstest]
    #[case::cross_first([3, -50, 0, 5, 900_000, 4], TemplateKeyForm::CrossFirst)]
    #[case::cross_reversed_joined([5, 900_000, 0, 3, -50, 6], TemplateKeyForm::CrossFirst)]
    #[case::cross_first_without_a_far_half_mapped_template(
        [3, -50, 0, 5, 900_000, 20], TemplateKeyForm::CrossFirst,
    )]
    #[case::carried_joined([3, -50, 0, 5, 900_000, 10], TemplateKeyForm::Carried)]
    #[case::carried_reversed([5, 900_000, 0, 3, -50, 8], TemplateKeyForm::Carried)]
    fn marked_tc_keeps_unclipped_positions(
        #[case] tc: [i32; 6],
        #[case] form: TemplateKeyForm,
        #[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout,
    ) {
        let record =
            form_record("tmpl", flags::PAIRED | flags::FIRST_SEGMENT, (3, 600), (5, 100), Some(tc));
        let lookup = LibraryLookup::from_header(&Header::builder().build());
        let key = extract_template_key_inline(&record, &lookup, None, &test_cb_hasher(), layout);
        let expected = TemplateKey::with_form(
            form,
            layout,
            3,
            -51,
            false,
            5,
            899_999,
            false,
            0,
            0,
            (0, true),
            tmpl_hash(),
            false,
        );
        assert_eq!(key, expected);
    }

    #[rstest]
    #[case::equal_references([3, 601, 0, 3, 101, 4])]
    #[case::negative_lower([-2, 601, 0, 5, 101, 4])]
    #[case::negative_far([3, 601, 0, -2, 101, 8])]
    #[case::unknown_lower([i32::MAX, 601, 0, 5, 101, 8])]
    #[case::unsupported_bits([3, 601, 0, 5, 101, 16])]
    fn invalid_marked_tc_keys_from_record_fields(
        #[case] tc: [i32; 6],
        #[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout,
        #[values(0, flags::SECONDARY, flags::SUPPLEMENTARY)] kind: u16,
    ) {
        let flags = flags::PAIRED | flags::FIRST_SEGMENT | kind;
        let record = form_record("tmpl", flags, (3, 600), (5, 100), Some(tc));
        let plain = form_record("tmpl", flags, (3, 600), (5, 100), None);
        let lookup = LibraryLookup::from_header(&Header::builder().build());
        let key =
            |r: &[u8]| extract_template_key_inline(r, &lookup, None, &test_cb_hasher(), layout);
        assert_eq!(key(&record), key(&plain));
    }

    /// Under the narrow layout, a `tc` naming a reference ID the layout cannot hold (one the header
    /// cannot have) is ignored and the record keys from its own fields; the layout's largest ID is
    /// keyed from the `tc`.
    #[rstest]
    #[case::cross_far_at_limit([3, 601, 0, 16_382, 101, 4], 0, true)]
    #[case::cross_far_past_limit([3, 601, 0, 16_383, 101, 4], 0, false)]
    #[case::cross_both_past_limit([16_383, 601, 0, 16_384, 101, 4], 0, false)]
    #[case::carried_far_at_limit([3, 601, 0, 16_382, 101, 8], 0, true)]
    #[case::carried_far_past_limit([3, 601, 0, 16_383, 101, 8], 0, false)]
    #[case::supplementary_first_at_limit([16_382, 601, 0, -1, 0, 0], flags::SUPPLEMENTARY, true)]
    #[case::supplementary_first_past_limit([16_383, 601, 0, -1, 0, 0], flags::SUPPLEMENTARY, false)]
    #[case::supplementary_plain_at_limit([3, 601, 0, 16_382, 101, 0], flags::SUPPLEMENTARY, true)]
    #[case::supplementary_plain_past_limit([3, 601, 0, 16_383, 101, 0], flags::SUPPLEMENTARY, false)]
    #[case::secondary_one_primary_at_limit(
        [16_382, 601, 0, i32::MAX, i32::MAX, 0], flags::SECONDARY, true,
    )]
    #[case::secondary_one_primary_past_limit(
        [16_383, 601, 0, i32::MAX, i32::MAX, 0], flags::SECONDARY, false,
    )]
    fn narrow_layout_ignores_a_tc_past_its_references(
        #[case] tc: [i32; 6],
        #[case] kind: u16,
        #[case] keyed_from_tc: bool,
    ) {
        let flags = flags::PAIRED | flags::FIRST_SEGMENT | kind;
        let record = form_record("tmpl", flags, (3, 600), (5, 100), Some(tc));
        let plain = form_record("tmpl", flags, (3, 600), (5, 100), None);
        assert_eq!(key_of(&record) != key_of(&plain), keyed_from_tc);
    }

    /// A secondary or supplementary record keys at its template's block, exactly as its lower
    /// primary does.
    #[rstest]
    fn secondary_supplementary_key_with_their_form(
        #[values(flags::SECONDARY, flags::SUPPLEMENTARY)] sec_supp_flag: u16,
        #[values(TemplateKeyForm::CrossFirst, TemplateKeyForm::Carried)] form: TemplateKeyForm,
        #[values(TidLayout::Narrow, TidLayout::Wide)] layout: TidLayout,
    ) {
        let (lower, far) = if form == TemplateKeyForm::Carried { (1, 3) } else { (3, 5) };
        let tc = if form == TemplateKeyForm::Carried {
            tc_of((lower, 700), (far, 800)).to_carried_values()
        } else {
            fgumi_raw_bam::TemplateCoordinateTag::cross_first(
                (lower, 701, false),
                (far, 801, false),
            )
            .to_values()
        };
        let [r1, _] = pair_records("tmpl", (lower, 700), (far, 800), Some(tc));
        let flag = flags::PAIRED | flags::FIRST_SEGMENT | sec_supp_flag;
        let other = form_record("tmpl", flag, (7, 9_000), (7, 9_000), Some(tc));
        let expected = TemplateKey::with_form(
            form,
            layout,
            lower,
            700,
            false,
            far,
            800,
            false,
            0,
            0,
            (0, true),
            tmpl_hash(),
            false,
        );
        let key = |bam: &[u8]| {
            let lib_lookup = LibraryLookup::from_header(&Header::builder().build());
            extract_template_key_inline(bam, &lib_lookup, None, &test_cb_hasher(), layout)
        };
        assert_eq!((key(&other), key(&r1)), (expected, expected));
    }

    #[test]
    fn test_extract_template_key_unmapped_with_cb() {
        let header = Header::builder().build();
        let lib_lookup = LibraryLookup::from_header(&header);
        let aux = cb_aux(b"ACGTACGT");

        // Build unmapped read (flag = PAIRED | UNMAPPED | MATE_UNMAPPED = 0x0D)
        let mut bam = vec![0u8; 32];
        bam[8] = 6; // l_read_name = 6 ("read1" + null)
        bam[14..16].copy_from_slice(&0x000Du16.to_le_bytes()); // flags
        // ref_id = -1 (unmapped)
        bam[0..4].copy_from_slice(&(-1i32).to_le_bytes());
        bam[4..8].copy_from_slice(&(-1i32).to_le_bytes()); // pos = -1
        bam[20..24].copy_from_slice(&(-1i32).to_le_bytes()); // mate_ref_id = -1
        bam[24..28].copy_from_slice(&(-1i32).to_le_bytes()); // mate_pos = -1
        bam.extend_from_slice(b"read1\0");
        bam.extend_from_slice(&aux);

        let key = extract_template_key_inline(
            &bam,
            &lib_lookup,
            Some(SamTag::CB),
            &test_cb_hasher(),
            TidLayout::Narrow,
        );
        assert_ne!(key.cb_hash, 0, "unmapped read with CB should have non-zero cb_hash");
        assert_eq!(key.primary, u64::MAX, "unmapped both-mates should have MAX primary");
    }

    // ========================================================================
    // verify_dropped_lanes / dropped_lane_error tests
    // ========================================================================

    fn full_key(cb: u64, tertiary: u64) -> TemplateKey {
        TemplateKey { primary: 0, secondary: 0, cb_hash: cb, tertiary, name_hash_upper: 0 }
    }

    const LITE: TemplateKeyVariant = TemplateKeyVariant { cb: false, tertiary: false };

    #[test]
    fn verify_detects_cb_appearing() {
        let v = verify_dropped_lanes(&full_key(0, 0), &full_key(123, 0), LITE);
        assert_eq!(v, Some(DroppedLaneViolation::Cb));
        assert_eq!(v.unwrap().key_types_token(), "cb");
    }

    #[test]
    fn verify_detects_mi_change() {
        let first = full_key(0, 0);
        let cur = full_key(0, 0b10); // mi_value bit set
        assert_eq!(verify_dropped_lanes(&first, &cur, LITE), Some(DroppedLaneViolation::Mi));
    }

    /// The library ordinal lives in the always-retained `secondary` lane, so a
    /// change of library is never a dropped-lane violation.
    #[test]
    fn verify_ignores_library_change() {
        let first = TemplateKey::new(
            TidLayout::Narrow,
            0,
            100,
            false,
            0,
            200,
            false,
            0,
            1,
            (0, true),
            0,
            false,
        );
        let cur = TemplateKey::new(
            TidLayout::Narrow,
            0,
            100,
            false,
            0,
            200,
            false,
            0,
            2,
            (0, true),
            0,
            false,
        );
        assert_ne!(first.secondary, cur.secondary, "library must be carried by secondary");
        assert_eq!(verify_dropped_lanes(&first, &cur, LITE), None);
    }

    #[test]
    fn verify_passes_when_dropped_lanes_constant() {
        let variant = TemplateKeyVariant { cb: true, tertiary: false };
        assert_eq!(verify_dropped_lanes(&full_key(1, 5), &full_key(2, 5), variant), None);
    }

    #[test]
    fn verify_error_message_names_field_and_token() {
        let e = dropped_lane_error("read42", DroppedLaneViolation::Mi);
        let msg = e.to_string();
        assert!(
            msg.contains("read42") && msg.contains("MI") && msg.contains("--key-types mi"),
            "{msg}"
        );
    }

    // ========================================================================
    // select_template_variant tests
    // ========================================================================

    fn key(cb: u64, tertiary: u64) -> TemplateKey {
        TemplateKey { primary: 1, secondary: 2, cb_hash: cb, tertiary, name_hash_upper: 3 }
    }

    /// Lane selection from the first record's key (or none, for an empty input)
    /// and the `--key-types` spec. The library ordinal is in `secondary`, so a
    /// multi-library input needs no optional lane.
    #[rstest]
    #[case::auto_lite_when_no_cb_no_mi(Some(key(0, 0)), KeyTypesSpec::Auto, false, false)]
    #[case::auto_cb_when_first_record_has_cb(Some(key(42, 0)), KeyTypesSpec::Auto, true, false)]
    #[case::auto_tertiary_when_first_record_has_mi(
        Some(key(0, 0xABCD)),
        KeyTypesSpec::Auto,
        false,
        true
    )]
    #[case::auto_full_when_cb_and_mi(Some(key(7, 9)), KeyTypesSpec::Auto, true, true)]
    #[case::auto_lite_for_any_library(
        Some(TemplateKey::new(
            TidLayout::Narrow, 0, 100, false, 0, 200, false, 0, 5, (0, true), 0, false
        )),
        KeyTypesSpec::Auto,
        false,
        false
    )]
    #[case::none_forces_lite(Some(key(99, 99)), KeyTypesSpec::None, false, false)]
    #[case::full_forces_all_lanes(Some(key(0, 0)), KeyTypesSpec::Full, true, true)]
    #[case::explicit_spec_passthrough(
        None,
        KeyTypesSpec::Explicit { cb: true, tertiary: false },
        true,
        false
    )]
    #[case::empty_input_defaults_to_lite(None, KeyTypesSpec::Auto, false, false)]
    fn select_template_variant_chooses_lanes(
        #[case] first_key: Option<TemplateKey>,
        #[case] spec: KeyTypesSpec,
        #[case] cb: bool,
        #[case] tertiary: bool,
    ) {
        let v = select_template_variant(first_key.as_ref(), spec, TidLayout::Narrow);
        assert_eq!(v, TemplateKeyVariant { cb, tertiary });
        assert_eq!(v.lanes(), 3 + usize::from(cb) + usize::from(tertiary));
    }

    /// Under the wide layout the `cb_hash` lane carries the strands and library, so every
    /// spec keeps it; the tertiary lane is chosen as under the narrow layout.
    #[rstest]
    #[case::auto_no_cb_no_mi(Some(key(0, 0)), KeyTypesSpec::Auto, false)]
    #[case::auto_mi(Some(key(0, 0xABCD)), KeyTypesSpec::Auto, true)]
    #[case::none(Some(key(99, 99)), KeyTypesSpec::None, false)]
    #[case::explicit_without_cb(None, KeyTypesSpec::Explicit { cb: false, tertiary: true }, true)]
    #[case::full(None, KeyTypesSpec::Full, true)]
    #[case::empty_input(None, KeyTypesSpec::Auto, false)]
    fn wide_layout_keeps_the_cb_lane(
        #[case] first_key: Option<TemplateKey>,
        #[case] spec: KeyTypesSpec,
        #[case] tertiary: bool,
    ) {
        let v = select_template_variant(first_key.as_ref(), spec, TidLayout::Wide);
        assert_eq!(v, TemplateKeyVariant { cb: true, tertiary });
    }

    /// The seed takes its layout from the header's reference count, and a wide seed's known
    /// variant keeps the CB lane even under `--key-types none`.
    #[rstest]
    #[case::no_refs(0, TidLayout::Narrow, false)]
    #[case::at_narrow_max(TidLayout::NARROW_MAX_REFS, TidLayout::Narrow, false)]
    #[case::one_past_narrow_max(TidLayout::NARROW_MAX_REFS + 1, TidLayout::Wide, true)]
    fn seed_layout_follows_the_reference_count(
        #[case] n_refs: usize,
        #[case] layout: TidLayout,
        #[case] cb: bool,
    ) {
        use noodles::sam::header::record::value::map::ReferenceSequence;
        let mut builder = Header::builder();
        for i in 0..n_refs {
            builder = builder.add_reference_sequence(
                BString::from(format!("c{i}")),
                Map::<ReferenceSequence>::new(std::num::NonZeroUsize::MIN),
            );
        }
        let seed = TemplateKeySeed::from_header(&builder.build(), None, KeyTypesSpec::None);
        assert_eq!(seed.layout, layout);
        assert_eq!(seed.known_variant(), Some(TemplateKeyVariant { cb, tertiary: false }));
    }

    /// `ref_width` is the bytes one accumulated template ref occupies for the
    /// variant; memory accounting multiplies records by it, so it must
    /// equal the real `size_of` for every lane, not a hand-kept table.
    #[rstest]
    #[case::k24(false, false, std::mem::size_of::<TemplateRecordRef<TemplateKey24>>())]
    #[case::cb32(true, false, std::mem::size_of::<TemplateRecordRef<CbKey32>>())]
    #[case::tert32(false, true, std::mem::size_of::<TemplateRecordRef<TertKey32>>())]
    #[case::k40(true, true, std::mem::size_of::<TemplateRecordRef<TemplateKey>>())]
    fn ref_width_matches_the_ref_size(
        #[case] cb: bool,
        #[case] tertiary: bool,
        #[case] size: usize,
    ) {
        assert_eq!(TemplateKeyVariant { cb, tertiary }.ref_width(), size);
    }
}

#[cfg(test)]
mod mixed_stamping_tests {
    use super::*;
    use fgumi_raw_bam::{SamTag, TemplateCoordinateTag as Tc, flags};
    use rstest::rstest;

    /// A template for [`stream`].
    #[derive(Debug, Clone, Copy)]
    enum Shape {
        /// A half-mapped template stamped with the "first" `tc`.
        HalfStamped,
        /// A half-mapped template whose R1 has the "first" `tc` and whose R2 has none.
        HalfStampedR1Only,
        /// A half-mapped template without `tc`.
        HalfPlain,
        /// The mapped R1 of a half-mapped template without `tc` whose unmapped R2 is missing.
        HalfLoneMate,
        /// A half-mapped template with a stale two-primary `tc`, which the key ignores.
        HalfOtherTc,
        /// A pair across contigs stamped with the "cross-first" `tc`.
        CrossStamped,
        /// A pair across contigs stamped with the "carried" `tc`.
        CrossCarried,
        /// A pair across contigs without `tc`.
        CrossPlain,
        /// A pair across contigs without `tc`, with R1's supplementary between its primaries.
        CrossPlainWithSupplementary,
        /// The R1 of a pair across contigs without `tc` whose R2 is missing.
        CrossLoneMate,
        /// The R2 of a pair across contigs without `tc` whose R1 is missing.
        CrossLoneMateR2,
        /// [`Shape::CrossLoneMate`] twice, as when two inputs hold the same lone mate.
        CrossLoneMateTwice,
        /// A template of the kind without `tc` whose R1 and R2 have the whole template of the
        /// shape between them, named with a suffix `x`, as when its primaries are keyed apart.
        PlainAround(StampedKind, &'static Shape),
        /// The unstamped R1 of one pair across contigs beside the unstamped R2 of another with the
        /// same name, as when two merged inputs reuse a name; the two differ as given.
        CrossUnrelatedMates(Unrelated),
        /// The same for half-mapped templates, whose R2 is the unmapped read.
        HalfUnrelatedMates(Unrelated),
        /// A pair on one contig without `tc`.
        SameContig,
    }

    /// How the R2 of an unrelated-mates [`Shape`] fails to be the mate of its R1.
    #[derive(Debug, Clone, Copy)]
    enum Unrelated {
        /// It is in another read group.
        ReadGroup,
        /// It is not where the R1 says its mate is.
        Position,
        /// It says its mate is where the R1 is not.
        MatePosition,
        /// It is on another strand than the R1 says its mate is.
        Strand,
    }

    /// Changes `r2`, built by [`record`], so that it is not the mate of its R1.
    fn unrelate(r2: &mut Vec<u8>, how: Unrelated) {
        match how {
            Unrelated::ReadGroup => fgumi_raw_bam::update_string_tag(r2, SamTag::RG, b"other"),
            Unrelated::Position => fgumi_raw_bam::set_pos(r2, 700),
            Unrelated::MatePosition => fgumi_raw_bam::set_mate_pos(r2, 700),
            Unrelated::Strand => {
                let flag = fgumi_raw_bam::RawRecordView::new(r2).flags();
                fgumi_raw_bam::set_flags(r2, flag | flags::REVERSE);
            }
        }
    }

    /// One record of template `name`: R1 (or R2 with `r2`) of a pair whose R1 maps at 0:500 and
    /// whose R2 maps on `r2_tid` (`None`: unmapped), with `extra` flags and `tc` if given.
    fn record(
        name: &[u8],
        r2: bool,
        r2_tid: Option<i32>,
        extra: u16,
        tc: Option<[i32; 6]>,
    ) -> Vec<u8> {
        let segment = if r2 { flags::LAST_SEGMENT } else { flags::FIRST_SEGMENT };
        let (own, mate, unmapped) = match (r2_tid, r2) {
            (Some(tid), false) => (0, tid, 0),
            (Some(tid), true) => (tid, 0, 0),
            (None, false) => (0, 0, flags::MATE_UNMAPPED),
            (None, true) => (0, 0, flags::UNMAPPED),
        };
        let mut b = fgumi_raw_bam::SamBuilder::new();
        b.read_name(name)
            .flags(flags::PAIRED | segment | unmapped | extra)
            .ref_id(own)
            .pos(499)
            .mate_ref_id(mate)
            .mate_pos(499)
            .sequence(&[b'A'; 10])
            .qualities(&[30; 10]);
        if unmapped != flags::UNMAPPED {
            b.cigar_ops(&[10 << 4]);
        }
        if let Some(tc) = tc {
            b.add_array_i32(SamTag::TC, &tc);
        }
        b.build().as_ref().to_vec()
    }

    /// The records of the templates `shapes`, named `t0`, `t1`, ... in order.
    fn stream(shapes: &[Shape]) -> Vec<Vec<u8>> {
        let mut records = Vec::new();
        for (i, &shape) in shapes.iter().enumerate() {
            template(format!("t{i}").as_bytes(), shape, &mut records);
        }
        records
    }

    /// Appends the records of the template `name` of `shape` to `records`.
    fn template(name: &[u8], shape: Shape, records: &mut Vec<Vec<u8>>) {
        let first = Tc::one_primary_first((0, 500, false)).to_values();
        let other = Tc::from_primaries((0, 500, false), (0, 900, true)).to_values();
        let cross = Tc::cross_first((0, 500, false), (1, 500, false)).to_values();
        let carried = Tc::from_primaries((0, 500, false), (1, 500, false)).to_carried_values();
        let pair = |r2_tid: Option<i32>, tc: Option<[i32; 6]>| {
            [record(name, false, r2_tid, 0, tc), record(name, true, r2_tid, 0, tc)]
        };
        match shape {
            Shape::HalfStamped => records.extend(pair(None, Some(first))),
            Shape::HalfStampedR1Only => records.extend([
                record(name, false, None, 0, Some(first)),
                record(name, true, None, 0, None),
            ]),
            Shape::HalfPlain => records.extend(pair(None, None)),
            Shape::HalfLoneMate => records.push(record(name, false, None, 0, None)),
            Shape::HalfOtherTc => records.extend(pair(None, Some(other))),
            Shape::CrossStamped => records.extend(pair(Some(1), Some(cross))),
            Shape::CrossCarried => records.extend(pair(Some(1), Some(carried))),
            Shape::CrossPlain => records.extend(pair(Some(1), None)),
            Shape::CrossPlainWithSupplementary => {
                let [r1, r2] = pair(Some(1), None);
                let supplementary = record(name, false, Some(1), flags::SUPPLEMENTARY, None);
                records.extend([r1, supplementary, r2]);
            }
            Shape::CrossLoneMate => records.push(record(name, false, Some(1), 0, None)),
            Shape::CrossLoneMateR2 => records.push(record(name, true, Some(1), 0, None)),
            Shape::CrossLoneMateTwice => {
                let lone = record(name, false, Some(1), 0, None);
                records.extend([lone.clone(), lone]);
            }
            Shape::PlainAround(kind, inner) => {
                let r2_tid = match kind {
                    StampedKind::HalfMapped => None,
                    StampedKind::Cross => Some(1),
                };
                records.push(record(name, false, r2_tid, 0, None));
                template(&[name, b"x"].concat(), *inner, records);
                records.push(record(name, true, r2_tid, 0, None));
            }
            Shape::CrossUnrelatedMates(how) | Shape::HalfUnrelatedMates(how) => {
                let r2_tid = matches!(shape, Shape::CrossUnrelatedMates(_)).then_some(1);
                let [r1, mut r2] = pair(r2_tid, None);
                unrelate(&mut r2, how);
                records.extend([r1, r2]);
            }
            Shape::SameContig => records.extend(pair(Some(0), None)),
        }
    }

    /// A stream with both a stamped and an unstamped template of one kind is reported once per
    /// kind, at the second of them, naming the first of each (stamped first); a stamped form is one
    /// the key reads (a stale two-primary `tc` on a half-mapped primary is unstamped, one primary
    /// with a stamped form is enough). Stamped templates of one kind beside unstamped ones of the
    /// other, lone mates beside stamped pairs (an R1 and an R2 adjacent with different names, or
    /// one lone mate twice), and same-contig pairs are not reported. An unstamped template is found
    /// with another template between its primaries: a same-contig pair, a template of the other
    /// kind (each kind pairs its own primaries), or a stamped template of its kind (a stamped
    /// primary does not break the pairing); an unstamped lone mate of its kind between them does
    /// break it, so the template is not found. Two primaries that share a name but not a read group,
    /// or whose mate fields do not describe each other, are not one template, but the placement and
    /// strand of an unmapped read are not compared.
    #[rstest]
    #[case::all_stamped(&[Shape::HalfStamped, Shape::CrossStamped, Shape::SameContig], &[])]
    #[case::all_plain(&[Shape::HalfPlain, Shape::CrossPlain, Shape::SameContig], &[])]
    #[case::half_mixed(&[Shape::HalfStamped, Shape::HalfPlain], &[(StampedKind::HalfMapped, "t0", "t1")])]
    #[case::half_mixed_plain_first(
        &[Shape::HalfPlain, Shape::HalfStamped], &[(StampedKind::HalfMapped, "t1", "t0")],
    )]
    #[case::half_other_tc_is_plain(
        &[Shape::HalfStamped, Shape::HalfOtherTc], &[(StampedKind::HalfMapped, "t0", "t1")],
    )]
    #[case::half_stamped_r1_only(
        &[Shape::HalfStampedR1Only, Shape::HalfPlain], &[(StampedKind::HalfMapped, "t0", "t1")],
    )]
    #[case::cross_mixed(&[Shape::CrossStamped, Shape::CrossPlain], &[(StampedKind::Cross, "t0", "t1")])]
    #[case::cross_mixed_plain_first(
        &[Shape::CrossPlain, Shape::CrossStamped], &[(StampedKind::Cross, "t1", "t0")],
    )]
    #[case::carried_is_stamped(
        &[Shape::CrossCarried, Shape::CrossPlain], &[(StampedKind::Cross, "t0", "t1")],
    )]
    #[case::supplementary_between_primaries(
        &[Shape::CrossStamped, Shape::CrossPlainWithSupplementary],
        &[(StampedKind::Cross, "t0", "t1")],
    )]
    #[case::other_template_between_primaries(
        &[Shape::CrossStamped, Shape::PlainAround(StampedKind::Cross, &Shape::SameContig)],
        &[(StampedKind::Cross, "t0", "t1")],
    )]
    #[case::cross_primaries_around_half_plain(
        &[Shape::CrossStamped, Shape::PlainAround(StampedKind::Cross, &Shape::HalfPlain)],
        &[(StampedKind::Cross, "t0", "t1")],
    )]
    #[case::cross_primaries_around_half_stamped(
        &[Shape::CrossStamped, Shape::PlainAround(StampedKind::Cross, &Shape::HalfStamped)],
        &[(StampedKind::Cross, "t0", "t1")],
    )]
    #[case::half_primaries_around_cross_plain(
        &[Shape::HalfStamped, Shape::PlainAround(StampedKind::HalfMapped, &Shape::CrossPlain)],
        &[(StampedKind::HalfMapped, "t0", "t1")],
    )]
    #[case::cross_primaries_around_cross_stamped(
        &[Shape::PlainAround(StampedKind::Cross, &Shape::CrossStamped)],
        &[(StampedKind::Cross, "t0x", "t0")],
    )]
    #[case::half_primaries_around_half_stamped(
        &[Shape::PlainAround(StampedKind::HalfMapped, &Shape::HalfStamped)],
        &[(StampedKind::HalfMapped, "t0x", "t0")],
    )]
    #[case::cross_primaries_around_cross_lone_mate(
        &[Shape::CrossStamped, Shape::PlainAround(StampedKind::Cross, &Shape::CrossLoneMate)],
        &[],
    )]
    #[case::half_primaries_around_half_lone_mate(
        &[Shape::HalfStamped, Shape::PlainAround(StampedKind::HalfMapped, &Shape::HalfLoneMate)],
        &[],
    )]
    #[case::reported_once_per_kind(
        &[
            Shape::HalfStamped,
            Shape::HalfPlain,
            Shape::HalfPlain,
            Shape::CrossPlain,
            Shape::CrossStamped,
            Shape::CrossPlain,
        ],
        &[(StampedKind::HalfMapped, "t0", "t1"), (StampedKind::Cross, "t4", "t3")],
    )]
    #[case::kinds_differ(&[Shape::HalfStamped, Shape::CrossPlain], &[])]
    #[case::lone_cross_mate(&[Shape::CrossStamped, Shape::CrossLoneMate], &[])]
    #[case::adjacent_lone_mates(
        &[Shape::CrossStamped, Shape::CrossLoneMate, Shape::CrossLoneMateR2], &[],
    )]
    #[case::cross_unrelated_read_group(
        &[Shape::CrossStamped, Shape::CrossUnrelatedMates(Unrelated::ReadGroup)], &[],
    )]
    #[case::cross_unrelated_position(
        &[Shape::CrossStamped, Shape::CrossUnrelatedMates(Unrelated::Position)], &[],
    )]
    #[case::cross_unrelated_mate_position(
        &[Shape::CrossStamped, Shape::CrossUnrelatedMates(Unrelated::MatePosition)], &[],
    )]
    #[case::cross_unrelated_strand(
        &[Shape::CrossStamped, Shape::CrossUnrelatedMates(Unrelated::Strand)], &[],
    )]
    #[case::half_unrelated_read_group(
        &[Shape::HalfStamped, Shape::HalfUnrelatedMates(Unrelated::ReadGroup)], &[],
    )]
    #[case::half_unmapped_read_placed_elsewhere(
        &[Shape::HalfStamped, Shape::HalfUnrelatedMates(Unrelated::Position)],
        &[(StampedKind::HalfMapped, "t0", "t1")],
    )]
    #[case::half_unrelated_mate_position(
        &[Shape::HalfStamped, Shape::HalfUnrelatedMates(Unrelated::MatePosition)], &[],
    )]
    #[case::half_unmapped_read_on_another_strand(
        &[Shape::HalfStamped, Shape::HalfUnrelatedMates(Unrelated::Strand)],
        &[(StampedKind::HalfMapped, "t0", "t1")],
    )]
    #[case::one_lone_mate_twice(&[Shape::CrossStamped, Shape::CrossLoneMateTwice], &[])]
    #[case::lone_mates_apart(
        &[Shape::CrossStamped, Shape::CrossLoneMate, Shape::SameContig, Shape::CrossLoneMate],
        &[],
    )]
    fn mixed_stamping_check(
        #[case] shapes: &[Shape],
        #[case] expected: &[(StampedKind, &str, &str)],
    ) {
        let mut check = MixedStampingCheck::default();
        let reported: Vec<_> = stream(shapes).iter().filter_map(|bam| check.check(bam)).collect();
        let expected: Vec<_> = expected
            .iter()
            .map(|&(kind, stamped, unstamped)| MixedStamping {
                kind,
                stamped: stamped.as_bytes().to_vec(),
                unstamped: unstamped.as_bytes().to_vec(),
            })
            .collect();
        assert_eq!(reported, expected);
    }

    /// The warning names the command, the kind, which read is stamped and which is not, where
    /// the unstamped templates sort, that they are not joined (a command that does not join names
    /// the ones that do, a joining command says so of itself), and the causes and the remedy.
    #[rstest]
    #[case::half_mapped(
        StampedKind::HalfMapped,
        "merge",
        false,
        "half-mapped templates",
        "'fgumi group' and 'fgumi dedup' do not join them"
    )]
    #[case::cross(
        StampedKind::Cross,
        "merge",
        false,
        "pairs across contigs",
        "'fgumi group' and 'fgumi dedup' do not join them"
    )]
    #[case::group(
        StampedKind::HalfMapped,
        "group",
        true,
        "half-mapped templates",
        "they are not joined"
    )]
    #[case::dedup(StampedKind::Cross, "dedup", true, "pairs across contigs", "they are not joined")]
    fn mixed_stamping_warning(
        #[case] kind: StampedKind,
        #[case] command: &str,
        #[case] joins: bool,
        #[case] noun: &str,
        #[case] not_joined: &str,
    ) {
        let mixed = MixedStamping { kind, stamped: b"s".to_vec(), unstamped: b"u".to_vec() };
        assert_eq!(
            mixed.warning(command, joins),
            format!(
                "fgumi {command}: the input mixes stamped and unstamped {noun}: 's' has a tc form \
                 that fgumi writes on such templates, 'u' has none. The unstamped ones sort at \
                 their own positions, apart from stamped copies of the same template, so \
                 {not_joined} to those copies (as on input with no stamps). If they come from \
                 'fgumi zipper --no-half-mapped-join' or '--skip-tc-tags', an older fgumi or \
                 another tool, run 'fgumi zipper' without those options before sorting to stamp \
                 them; a tool that unmaps reads after zipper, such as 'fgumi clip', also leaves \
                 templates unstamped"
            )
        );
    }

    /// [`StampedKind::of_primary`] names the primaries the key may read a sort-first `tc` on.
    #[rstest]
    #[case::half_mapped_mapped(flags::PAIRED | flags::MATE_UNMAPPED, 0, 0, Some(StampedKind::HalfMapped))]
    #[case::half_mapped_unmapped(flags::PAIRED | flags::UNMAPPED, 0, 0, Some(StampedKind::HalfMapped))]
    #[case::cross(flags::PAIRED, 0, 1, Some(StampedKind::Cross))]
    #[case::same_contig(flags::PAIRED, 0, 0, None)]
    #[case::unmapped_pair(flags::PAIRED | flags::UNMAPPED | flags::MATE_UNMAPPED, -1, -1, None)]
    #[case::unpaired(0, 0, 1, None)]
    #[case::supplementary(flags::PAIRED | flags::SUPPLEMENTARY, 0, 1, None)]
    #[case::secondary(flags::PAIRED | flags::SECONDARY | flags::MATE_UNMAPPED, 0, 0, None)]
    fn stamped_kind_of_primary(
        #[case] flag: u16,
        #[case] tid: i32,
        #[case] mate_tid: i32,
        #[case] expected: Option<StampedKind>,
    ) {
        assert_eq!(StampedKind::of_primary(flag, tid, mate_tid), expected);
    }
}

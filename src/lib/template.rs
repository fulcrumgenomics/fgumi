//! Template data structure for grouping reads by query name.
//!
//! This module provides the `Template` structure for organizing all SAM/BAM records
//! that share the same query name. In paired-end sequencing, a template typically
//! contains:
//! - Primary R1 and R2 alignments
//! - Supplementary alignments (chimeric/split alignments)
//! - Secondary alignments (alternative mappings)
//!
//! # Structure
//!
//! The `Template` organizes reads into categories:
//! - **Primary reads**: The main alignment for R1 and R2
//! - **Supplementary**: Additional alignments for chimeric reads (same read, different locations)
//! - **Secondary**: Alternative alignments at different confidence levels
//!
//! # Usage
//!
//! A template is built from a run of same-named records with
//! [`Template::from_records`], which verifies the shared name (a crate-internal
//! `from_records_trusted` skips that check for callers that have already grouped
//! by read name), or iterated over from a BAM file using `TemplateIterator`.
//!
//! # Examples
//!
//! ```rust,ignore
//! // Build a template from a run of same-named records.
//! let template = Template::from_records(records)?;
//!
//! // Access primary reads.
//! if let Some(r1) = template.r1() {
//!     // Process R1
//! }
//! ```

use crate::sam::SamTag;
use anyhow::{Result, bail};
use fgumi_bam_io::{DecodedRecord, MemoryEstimate};
use fgumi_raw_bam::TemplateCoordinateTag;
use fgumi_raw_bam::{RawRecord, RawRecordView};

// Re-export PairOrientation from sam module for backwards compatibility
pub use crate::sam::PairOrientation;

// MoleculeId is now defined in fgumi-umi crate
pub use fgumi_umi::MoleculeId;

/// How a zipper merge stamps the `tc` (template-coordinate) tag
/// (see `Template::add_template_coordinate_tags`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum TcStamping {
    /// Stamp nothing (`fgumi zipper --skip-tc-tags`).
    Skip,
    /// Stamp secondary and supplementary records from their primaries
    /// (`fgumi zipper --no-half-mapped-join`).
    Standard,
    /// As [`Self::Standard`], and stamp every record of a half-mapped template with the
    /// "first" form and every record of a pair whose primaries are on two references with
    /// the "cross-first" form (`fgumi zipper`'s default).
    SortFirst,
}

impl TcStamping {
    /// The stamping `fgumi zipper`'s `--skip-tc-tags` and `--no-half-mapped-join` select.
    /// `--skip-tc-tags` stamps nothing, so it implies `--no-half-mapped-join`.
    #[must_use]
    pub(crate) fn from_flags(skip_tc_tags: bool, no_half_mapped_join: bool) -> Self {
        if skip_tc_tags {
            Self::Skip
        } else if no_half_mapped_join {
            Self::Standard
        } else {
            Self::SortFirst
        }
    }
}

/// A template representing all reads with the same query name.
///
/// In paired-end sequencing, this typically includes R1 and R2, plus any secondary
/// or supplementary alignments. All records with the same name are grouped together.
///
/// This structure mirrors the Scala Template class from fgbio, organizing reads into:
/// - Primary R1 and R2 reads
/// - Supplementary alignments for R1 and R2
/// - Secondary alignments for R1 and R2
///
/// The shared query name is not stored: it lives in the first record's bytes and
/// is read on demand via [`Template::name`], avoiding a redundant per-template
/// allocation (the name is a copy of bytes already held in `records[0]`).
#[derive(Debug, Clone)]
pub struct Template {
    /// Raw BAM records (without `block_size` prefix).
    pub records: Vec<RawRecord>,
    /// Primary R1 read (first segment, non-secondary, non-supplementary)
    pub r1: Option<(usize, usize)>,
    /// Primary R2 read (second segment, non-secondary, non-supplementary)
    pub r2: Option<(usize, usize)>,
    /// Supplementary alignments for R1
    pub r1_supplementals: Option<(usize, usize)>,
    /// Supplementary alignments for R2
    pub r2_supplementals: Option<(usize, usize)>,
    /// Secondary alignments for R1
    pub r1_secondaries: Option<(usize, usize)>,
    /// Secondary alignments for R2
    pub r2_secondaries: Option<(usize, usize)>,
    /// Assigned molecule ID from UMI grouping (set during group command)
    pub mi: MoleculeId,
    /// Cached UMI value position `(record_relative_offset, len)` for the primary
    /// read returned by `r1().or(r2())`. Populated by
    /// [`Template::from_decoded_records`] when the decode step recorded a UMI
    /// position; left `None` by [`Template::from_records`] so callers fall back
    /// to `find_string_tag`. See [`Template::cached_umi`] for the accessor.
    pub cached_umi_position: Option<(u32, u16)>,
}

/// A batch of templates for parallel processing.
pub type TemplateBatch = Vec<Template>;

/// Whether [`Template::from_records_inner`] verifies that every record shares
/// one QNAME (`Verify`) or trusts a caller that has already grouped by read
/// name (`Trust`). See [`Template::from_records`] / [`Template::from_records_trusted`].
#[derive(Debug, Clone, Copy)]
enum QnameCheck {
    /// Verify the cross-record QNAME consistency (the general constructor).
    Verify,
    /// Trust the caller's promise that the run is same-named (the grouper path).
    Trust,
}

/// Which non-primary records receive a template-coordinate tag.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum TemplateCoordinateTagPolicy {
    /// Add missing tags as well as replacing existing ones (zipper).
    AllNonPrimary,
    /// Refresh input tags when placement is resolved, without introducing new ones (clip).
    ExistingOnly,
}

/// Writes non-primary `tc` tags from the current primaries when placement is resolved.
/// `primary_indices` identifies R1 and R2 in `records`. For `ExistingOnly`, a sole paired primary
/// reporting a mapped absent mate uses its mate reference, position, strand and MC to reconstruct
/// that mate's coordinate, falling back to the mate position without MC, as the sorter does. If
/// the present primary is unmapped, only the reconstructed mate contributes to the placement.
/// Missing mate reference/position or a mapped primary with no position leaves input tags intact;
/// one without a CIGAR is placed at its alignment start.
/// A complete unmapped primary set (both mates, or one unpaired primary) refreshes both coordinate
/// slots to unknown. Otherwise no mapped primary leaves tags intact, including zipper's behavior.
/// An explicitly unmapped mate remains a resolved one-primary placement.
///
/// For `ExistingOnly`, a template whose primaries carry a sort-first form of `tc` (see
/// [`sort_first_placement`]) is stamped again on every record from its current primaries, so that
/// it stays whole when sorted; if it is no longer of a kind that is stamped, its primaries lose the
/// tag and its other records take the ordinary one. A placement `fgumi group` wrote (joined or
/// carried) is a molecule's, not this template's, and is left alone on every record.
pub(crate) fn write_template_coordinate_tags(
    records: &mut [RawRecord],
    primary_indices: (Option<usize>, Option<usize>),
    policy: TemplateCoordinateTagPolicy,
) {
    let mut stamped = false;
    if policy == TemplateCoordinateTagPolicy::ExistingOnly {
        for i in [primary_indices.0, primary_indices.1].into_iter().flatten() {
            let aux = fgumi_raw_bam::aux_data_slice(&records[i]);
            let Some(values) = fgumi_raw_bam::read_tc_template_coordinate(aux) else { continue };
            if values[5] & (TemplateCoordinateTag::JOINED | TemplateCoordinateTag::CARRIED) != 0 {
                return;
            }
            stamped |= TemplateCoordinateTag::from_values(values)
                .is_some_and(|tc| tc.is_first() || tc.is_cross_first());
        }
        if stamped && let Some(tc) = sort_first_placement(records, primary_indices) {
            for record in records {
                set_tc(record, &tc.to_values());
            }
            return;
        }
    }
    let selected = |record: &RawRecord| {
        (record.is_secondary() || record.is_supplementary())
            && (policy == TemplateCoordinateTagPolicy::AllNonPrimary
                || record.tags().contains(SamTag::TC))
    };
    if !stamped && !records.iter().any(selected) {
        return;
    }
    let primary_info = |index: Option<usize>| index.and_then(|i| mapped_end(&records[i]));
    let complete_primary_set = match primary_indices {
        (Some(_), Some(_)) => true,
        (Some(i), None) | (None, Some(i)) => !records[i].is_paired(),
        (None, None) => false,
    };
    let primaries = (primary_info(primary_indices.0), primary_info(primary_indices.1));
    // A mapped read with no position (see `grouping_5prime_from_raw_bam`) is not an unmapped
    // primary: its input tc may still be the only usable coordinate keeping non-primary
    // records beside it after sort.
    if policy == TemplateCoordinateTagPolicy::ExistingOnly
        && [primaries.0, primaries.1]
            .into_iter()
            .flatten()
            .any(|(_, pos, _)| pos == TemplateCoordinateTag::UNKNOWN_POS)
    {
        return;
    }
    let tc = if policy == TemplateCoordinateTagPolicy::ExistingOnly
        && let (Some(i), None) | (None, Some(i)) = primary_indices
        && records[i].is_paired()
        && !records[i].is_mate_unmapped()
    {
        let record = &records[i];
        if record.mate_ref_id() < 0 || record.mate_pos() < 0 {
            return;
        }
        // Clipping across an indel can move the present end; fully clipping it removes that
        // end. Reconstruct the whole placement from the same mate metadata the sorter uses.
        let mate_reverse = (record.flags() & fgumi_raw_bam::flags::MATE_REVERSE) != 0;
        let mate_pos = fgumi_raw_bam::extract_template_aux_tags(record, Some(SamTag::CB))
            .mc
            .map_or(record.mate_pos(), |mc| {
                fgumi_raw_bam::mate_unclipped_5prime(record.mate_pos(), mate_reverse, mc)
            });
        // Sort keys are zero-based; tc positions are one-based except for the unknown sentinel.
        let mate_pos = if mate_pos == TemplateCoordinateTag::UNKNOWN_POS {
            mate_pos
        } else {
            mate_pos.saturating_add(1)
        };
        let mate = (record.mate_ref_id(), mate_pos, mate_reverse);
        primaries.0.or(primaries.1).map_or_else(
            || TemplateCoordinateTag::one_primary(mate),
            |primary| TemplateCoordinateTag::from_primaries(primary, mate),
        )
    } else {
        match primaries {
            (Some(r1), Some(r2)) => TemplateCoordinateTag::from_primaries(r1, r2),
            (Some(primary), None) | (None, Some(primary)) => {
                TemplateCoordinateTag::one_primary(primary)
            }
            (None, None)
                if policy == TemplateCoordinateTagPolicy::ExistingOnly && complete_primary_set =>
            {
                let unknown =
                    (TemplateCoordinateTag::UNKNOWN_REF, TemplateCoordinateTag::UNKNOWN_POS, false);
                TemplateCoordinateTag::from_primaries(unknown, unknown)
            }
            (None, None) => return,
        }
    };
    let values = tc.to_values();
    if stamped {
        for i in [primary_indices.0, primary_indices.1].into_iter().flatten() {
            fgumi_raw_bam::remove_tag(records[i].as_mut_vec(), SamTag::TC);
        }
    }
    for record in records.iter_mut().filter(|record| selected(record)) {
        set_tc(record, &values);
    }
}

/// Replaces `record`'s `tc` tag, if any, with `values`.
fn set_tc(record: &mut RawRecord, values: &[i32; 6]) {
    fgumi_raw_bam::remove_tag(record.as_mut_vec(), SamTag::TC);
    fgumi_raw_bam::append_i32_array_tag(record.as_mut_vec(), SamTag::TC, values);
}

/// The reference, unclipped 5' position (1-based) and strand of a mapped record, as `tc` holds
/// them; `None` when it is unmapped.
fn mapped_end(record: &RawRecord) -> Option<(i32, i32, bool)> {
    (!record.is_unmapped()).then(|| {
        (
            record.ref_id(),
            fgumi_raw_bam::grouping_5prime_from_raw_bam(record),
            (record.flags() & fgumi_raw_bam::flags::REVERSE) != 0,
        )
    })
}

/// The sort-first placement of the template whose R1 and R2 primaries are at `primary_indices`, or
/// `None` when it is of neither kind that has one. Both primaries must be present and paired, and
/// each mapped one must have a position:
/// - exactly one mapped (a half-mapped template): the "first" form
///   ([`TemplateCoordinateTag::one_primary_first`]) of that primary;
/// - both mapped, to different references: the "cross-first" form
///   ([`TemplateCoordinateTag::cross_first`]).
fn sort_first_placement(
    records: &[RawRecord],
    primary_indices: (Option<usize>, Option<usize>),
) -> Option<TemplateCoordinateTag> {
    let (r1, r2) = (&records[primary_indices.0?], &records[primary_indices.1?]);
    // Decided from the flags and reference IDs before any 5' end is computed.
    let one_mapped = r1.is_unmapped() != r2.is_unmapped();
    let two_references = !r1.is_unmapped() && !r2.is_unmapped() && r1.ref_id() != r2.ref_id();
    if !r1.is_paired() || !(one_mapped || two_references) {
        return None;
    }
    let ends = (mapped_end(r1), mapped_end(r2));
    let placed = |&(ref_id, pos, _): &(i32, i32, bool)| {
        ref_id >= 0 && pos != TemplateCoordinateTag::UNKNOWN_POS
    };
    if ![ends.0, ends.1].iter().flatten().all(placed) {
        return None;
    }
    match ends {
        (Some(primary), None) | (None, Some(primary)) => {
            Some(TemplateCoordinateTag::one_primary_first(primary))
        }
        (Some(r1), Some(r2)) => Some(TemplateCoordinateTag::cross_first(r1, r2)),
        (None, None) => None,
    }
}

impl Default for Template {
    fn default() -> Self {
        Self::new()
    }
}

impl Template {
    /// Creates a new empty template (no records). The query name is derived from
    /// the records once they are added, so [`Template::name`] returns an empty
    /// slice until the first record is pushed.
    #[must_use]
    pub fn new() -> Self {
        Template {
            records: Vec::new(),
            r1: None,
            r2: None,
            r1_supplementals: None,
            r2_supplementals: None,
            r1_secondaries: None,
            r2_secondaries: None,
            mi: MoleculeId::None,
            cached_umi_position: None,
        }
    }

    /// True allocated heap footprint in bytes: summed record **capacities** plus
    /// the `Vec<RawRecord>` container overhead.
    /// Used by the pipeline framework's `BamTemplateBatch` for byte-bounded queue
    /// budgeting, so the budget tracks real RSS. Accounting by logical `len()`
    /// under-counts over-allocated record buffers and ignores container overhead,
    /// which lets the pipeline buffer past its `--max-memory` budget and risk an
    /// OOM (this mirrors `DecodedRecordBatch`, which already sizes by capacity).
    /// The query name is not counted separately: it is not a distinct allocation,
    /// its bytes live inside `records[0]` and are already counted there.
    /// `MemoryEstimate::estimate_heap_size` delegates here so the two never
    /// diverge.
    #[must_use]
    pub fn heap_size(&self) -> usize {
        self.records.iter().map(RawRecord::capacity).sum::<usize>()
            + self.records.capacity() * std::mem::size_of::<RawRecord>()
    }

    /// The query name (QNAME) shared by all records, read on demand from the
    /// first record's bytes. Returns an empty slice for a template with no
    /// records. All records in a template share this name by construction (see
    /// [`Template::from_records`]), so the first record is authoritative.
    #[must_use]
    pub fn name(&self) -> &[u8] {
        self.records.first().map_or(&[], |r| fgumi_raw_bam::read_name(r.as_ref()))
    }

    /// Returns the primary R1 record if present.
    #[must_use]
    pub fn r1(&self) -> Option<&RawRecord> {
        self.r1.map(|_| &self.records[0])
    }

    /// Returns the primary R2 record if present.
    #[must_use]
    pub fn r2(&self) -> Option<&RawRecord> {
        self.r2.map(|(i, _)| &self.records[i])
    }

    /// Returns all records as a slice.
    #[must_use]
    pub fn records(&self) -> &[RawRecord] {
        &self.records
    }

    /// Returns mutable access to all records.
    pub fn records_mut(&mut self) -> &mut [RawRecord] {
        // Mutating raw record bytes can rewrite aux data and shift the offsets
        // captured by `cached_umi_position`. Clear the cache so `cached_umi()`
        // does not return stale slices afterward.
        self.cached_umi_position = None;
        &mut self.records
    }

    /// Consumes self and returns all records as a `Vec`.
    #[must_use]
    pub fn into_records(self) -> Vec<RawRecord> {
        self.records
    }

    /// Returns an iterator over primary (non-secondary, non-supplementary) records.
    ///
    /// Yields the R1 primary record and/or the R2 primary record if present.
    pub fn primary_reads(&self) -> impl Iterator<Item = &RawRecord> {
        let records = &self.records;
        [self.r1.map(|(s, _)| s), self.r2.map(|(s, _)| s)]
            .into_iter()
            .flatten()
            .filter_map(move |start| records.get(start))
    }

    /// Returns the total count of records in this template.
    #[must_use]
    pub fn read_count(&self) -> usize {
        self.records.len()
    }

    /// Builds a `Template` from raw BAM byte records, categorizing by flags.
    ///
    /// The records are categorized using `RawRecordView::flags()` to determine
    /// R1/R2/supplementary/secondary status. All records must share one QNAME;
    /// this is verified before categorizing.
    ///
    /// # Errors
    ///
    /// Returns an error if the records do not all share one QNAME, or if
    /// multiple primary R1s or R2s are found.
    pub fn from_records(raw_records: Vec<RawRecord>) -> Result<Self> {
        Self::from_records_inner(raw_records, QnameCheck::Verify)
    }

    /// Builds a `Template` from raw BAM byte records that the caller already
    /// knows share one QNAME, skipping the cross-record QNAME consistency check.
    ///
    /// This is the constructor for callers that have already grouped records by
    /// read name — the queryname grouper (`assemble_closed` for the parallel
    /// path, `GroupByQueryname::flush_current_template` for the serial one),
    /// where every record in a run is same-named by construction. For any valid
    /// same-named input it produces a template byte- and structure-identical to
    /// [`Template::from_records`].
    ///
    /// # Preconditions (trusted, not checked here)
    ///
    /// - The records share one QNAME — so it must not be given a mixed-name run.
    /// - Each record is well-formed enough to read its fixed-offset fields and
    ///   read name (`len >= MIN_BAM_RECORD_LEN` and the name region in bounds).
    ///   The per-record truncation guard that [`Template::from_records`] runs is
    ///   skipped here; the only callers are the queryname groupers, whose records
    ///   come from `DecodeRecords`, which already enforces the identical check via
    ///   `validate_record_for_decode`. Violating this can panic or misread rather
    ///   than return an error.
    ///
    /// The at-most-one-primary-R1/R2 check *is* still enforced.
    ///
    /// # Errors
    ///
    /// Returns an error if multiple primary R1s or R2s are found.
    pub(crate) fn from_records_trusted(raw_records: Vec<RawRecord>) -> Result<Self> {
        Self::from_records_inner(raw_records, QnameCheck::Trust)
    }

    /// Shared implementation of [`Template::from_records`] (with `check ==
    /// QnameCheck::Verify`) and [`Template::from_records_trusted`] (with `check
    /// == QnameCheck::Trust`). On the trusted path both the per-record truncation
    /// guard and the cross-record QNAME consistency check are skipped; everything
    /// else (fast path, flag categorization, at-most-one-primary check) is shared.
    #[allow(clippy::too_many_lines)]
    fn from_records_inner(mut raw_records: Vec<RawRecord>, check: QnameCheck) -> Result<Self> {
        use fgumi_raw_bam;

        if raw_records.is_empty() {
            bail!("Cannot build a Template from an empty record list");
        }

        // Guard against truncated records before the fast path and the
        // fixed-offset reads below (flags, read name) can index out of bounds.
        // Skipped on the trusted path: its only callers are the queryname
        // groupers, which are fed exclusively by `DecodeRecords`, and decode
        // already runs the identical check on every record via
        // `validate_record_for_decode` (`steps/parse/decode.rs`) — so re-running
        // it here is redundant work on the grouping hot path.
        if matches!(check, QnameCheck::Verify) {
            for (i, r) in raw_records.iter().enumerate() {
                if r.len() < fgumi_raw_bam::MIN_BAM_RECORD_LEN {
                    bail!(
                        "Raw BAM record {i} too short to parse ({} < {})",
                        r.len(),
                        fgumi_raw_bam::MIN_BAM_RECORD_LEN
                    );
                }
                let l_rn = r[8] as usize;
                if r.len() < 32 + l_rn {
                    bail!(
                        "Raw BAM record {i} truncated: l_read_name={l_rn} but only {} bytes after header",
                        r.len() - 32
                    );
                }
            }
        }

        // The shared query name, borrowed from the first record. Every error
        // check below runs before any record is moved out of `raw_records`, so a
        // borrow suffices here — the name is never copied into the template (it
        // is read on demand via `Template::name` from `records[0]`).
        let name = fgumi_raw_bam::read_name(&raw_records[0]);

        // Verify all records share the same QNAME. Done before the fast path so
        // mismatched names cannot slip past into a Template. Skipped on the
        // trusted path, where the caller (a queryname grouper) has already
        // established that the run is same-named by construction.
        if matches!(check, QnameCheck::Verify) {
            for rec in raw_records.iter().skip(1) {
                if fgumi_raw_bam::read_name(rec) != name {
                    bail!("Template name mismatch in from_records");
                }
            }
        }

        // Fast path for common 2-record paired-end case (no supplementals/secondaries)
        if raw_records.len() == 2 {
            let f0 = RawRecordView::new(&raw_records[0]).flags();
            let f1 = RawRecordView::new(&raw_records[1]).flags();
            if fgumi_raw_bam::flags::is_primary(f0) && fgumi_raw_bam::flags::is_primary(f1) {
                // Use same R1/R2 logic as general path: R1 = !paired || first_segment
                let is_r1_0 = (f0 & fgumi_raw_bam::flags::PAIRED) == 0
                    || (f0 & fgumi_raw_bam::flags::FIRST_SEGMENT) != 0;
                let is_r1_1 = (f1 & fgumi_raw_bam::flags::PAIRED) == 0
                    || (f1 & fgumi_raw_bam::flags::FIRST_SEGMENT) != 0;
                // Only use fast path if exactly one R1 and one R2
                if is_r1_0 != is_r1_1 {
                    if !is_r1_0 {
                        // rec[0]=R2, rec[1]=R1 — swap so R1 is at index 0
                        raw_records.swap(0, 1);
                    }
                    return Ok(Template {
                        records: raw_records,
                        r1: Some((0, 1)),
                        r2: Some((1, 2)),
                        r1_supplementals: None,
                        r2_supplementals: None,
                        r1_secondaries: None,
                        r2_secondaries: None,
                        mi: MoleculeId::None,
                        cached_umi_position: None,
                    });
                }
                // Both R1 or both R2 — fall through to general path for error handling
            }
        }

        // QNAME consistency was already verified above before the fast path.

        // Categorize records into: r1, r2, r1_supp, r2_supp, r1_sec, r2_sec
        let mut r1_idx: Option<usize> = None;
        let mut r2_idx: Option<usize> = None;
        let mut r1_supp: Vec<usize> = Vec::new();
        let mut r2_supp: Vec<usize> = Vec::new();
        let mut r1_sec: Vec<usize> = Vec::new();
        let mut r2_sec: Vec<usize> = Vec::new();

        for (i, rec) in raw_records.iter().enumerate() {
            let flg = RawRecordView::new(rec).flags();
            let is_secondary = (flg & fgumi_raw_bam::flags::SECONDARY) != 0;
            let is_supplementary = (flg & fgumi_raw_bam::flags::SUPPLEMENTARY) != 0;
            let is_paired = (flg & fgumi_raw_bam::flags::PAIRED) != 0;
            let is_first = (flg & fgumi_raw_bam::flags::FIRST_SEGMENT) != 0;
            let is_r1 = !is_paired || is_first;

            if is_r1 {
                if is_secondary {
                    r1_sec.push(i);
                } else if is_supplementary {
                    r1_supp.push(i);
                } else if let Some(first) = r1_idx {
                    let first_paired = raw_records[first].flags() & fgumi_raw_bam::flags::PAIRED;
                    return Err(multiple_primaries_error(
                        "R1",
                        name,
                        !is_paired && first_paired == 0,
                    ));
                } else {
                    r1_idx = Some(i);
                }
            } else if is_secondary {
                r2_sec.push(i);
            } else if is_supplementary {
                r2_supp.push(i);
            } else if r2_idx.is_some() {
                return Err(multiple_primaries_error("R2", name, false));
            } else {
                r2_idx = Some(i);
            }
        }

        // Build ordered Vec: r1, r2, r1_supplementals, r2_supplementals, r1_secondaries, r2_secondaries
        // (supplementals/secondaries reversed to match fgbio's Scala List prepend ordering)
        let mut ordered: Vec<RawRecord> = Vec::with_capacity(raw_records.len());
        let mut take = |idx: usize| -> RawRecord { std::mem::take(&mut raw_records[idx]) };

        // Track indices
        let r1_pair = if let Some(idx) = r1_idx {
            ordered.push(take(idx));
            Some((ordered.len() - 1, ordered.len()))
        } else {
            None
        };

        let r2_pair = if let Some(idx) = r2_idx {
            ordered.push(take(idx));
            Some((ordered.len() - 1, ordered.len()))
        } else {
            None
        };

        let r1_supp_pair = if r1_supp.is_empty() {
            None
        } else {
            r1_supp.reverse();
            let start = ordered.len();
            for idx in &r1_supp {
                ordered.push(take(*idx));
            }
            Some((start, ordered.len()))
        };

        let r2_supp_pair = if r2_supp.is_empty() {
            None
        } else {
            r2_supp.reverse();
            let start = ordered.len();
            for idx in &r2_supp {
                ordered.push(take(*idx));
            }
            Some((start, ordered.len()))
        };

        let r1_sec_pair = if r1_sec.is_empty() {
            None
        } else {
            r1_sec.reverse();
            let start = ordered.len();
            for idx in &r1_sec {
                ordered.push(take(*idx));
            }
            Some((start, ordered.len()))
        };

        let r2_sec_pair = if r2_sec.is_empty() {
            None
        } else {
            r2_sec.reverse();
            let start = ordered.len();
            for idx in &r2_sec {
                ordered.push(take(*idx));
            }
            Some((start, ordered.len()))
        };

        Ok(Template {
            records: ordered,
            r1: r1_pair,
            r2: r2_pair,
            r1_supplementals: r1_supp_pair,
            r2_supplementals: r2_supp_pair,
            r1_secondaries: r1_sec_pair,
            r2_secondaries: r2_sec_pair,
            mi: MoleculeId::None,
            cached_umi_position: None,
        })
    }

    /// Build a [`Template`] from decoded records, preserving the UMI value
    /// position cached on the primary read during the decode step.
    ///
    /// The primary read is chosen with the same priority used by
    /// [`Template::r1`] / [`Template::r2`]: the first non-secondary,
    /// non-supplementary R1 (or, failing that, R2). When that record carries a
    /// cached UMI position, it is recorded on the returned template so
    /// downstream UMI lookups can slice the value directly via
    /// [`Template::cached_umi`] without re-scanning aux data.
    ///
    /// # Errors
    ///
    /// Propagates any error from [`Template::from_records`].
    pub fn from_decoded_records(records: Vec<DecodedRecord>) -> Result<Self> {
        let cached = primary_read_cached_umi(&records);

        let raw_records: Vec<RawRecord> =
            records.into_iter().map(DecodedRecord::into_raw_bytes).collect();
        let mut template = Self::from_records(raw_records)?;
        template.cached_umi_position = cached;
        Ok(template)
    }

    /// Returns the cached UMI value bytes (without trailing NUL) for this
    /// template's primary read, if a position was recorded during decode and
    /// still falls within the primary record's bytes.
    ///
    /// Returns `None` when no UMI cache is set, when neither R1 nor R2 is
    /// present, or when the cached position would slice outside the record.
    #[must_use]
    pub fn cached_umi(&self) -> Option<&[u8]> {
        let (offset, len) = self.cached_umi_position?;
        let raw = self.r1().or_else(|| self.r2())?;
        let start = offset as usize;
        let end = start.checked_add(len as usize)?;
        raw.as_ref().get(start..end)
    }

    /// Returns the pair orientation if both R1 and R2 are present and mapped to the same chromosome.
    ///
    /// Computed from both records' own alignments via [`fgumi_raw_bam::pair_orientation_raw`]
    /// (htsjdk's rule: FR iff the positive-strand start `<=` the negative-strand alignment end),
    /// never from `TLEN`, `MC` or the mate-position fields, so it gives the same answer for a
    /// dovetail pair whichever record carries stale or missing mate information. Mirrors fgbio's
    /// `Template.pairOrientation`.
    ///
    /// # Returns
    ///
    /// - `Some(PairOrientation::FR)` - Forward-Reverse ("innie") orientation
    /// - `Some(PairOrientation::RF)` - Reverse-Forward ("outie") orientation
    /// - `Some(PairOrientation::Tandem)` - Both reads on the same strand
    /// - `None` - If R1 or R2 is missing, unmapped, or they're on different chromosomes
    ///
    /// # Examples
    ///
    /// ```rust,ignore
    /// let template = Template::from_records(records)?;
    /// if let Some(orientation) = template.pair_orientation() {
    ///     match orientation {
    ///         PairOrientation::FR => println!("Innie pair"),
    ///         PairOrientation::RF => println!("Outie pair"),
    ///         PairOrientation::Tandem => println!("Tandem pair"),
    ///     }
    /// }
    /// ```
    #[must_use]
    pub fn pair_orientation(&self) -> Option<PairOrientation> {
        fgumi_raw_bam::pair_orientation_raw(self.r1()?, self.r2()?)
    }

    /// Fixes mate information for paired-end reads.
    ///
    /// Modifies `self.records` in place, setting RNEXT, PNEXT, TLEN, mate flags,
    /// MQ, MC, and ms tags for primary pairs and supplementary alignments.
    ///
    /// # Errors
    ///
    /// Returns an error if the records are malformed.
    ///
    /// # Panics
    ///
    /// Panics if internal index invariants are violated (should not happen
    /// with well-formed templates).
    #[allow(clippy::too_many_lines)]
    pub fn fix_mate_info(&mut self) -> Result<()> {
        use fgumi_raw_bam;

        // remove_tag / append_*_tag below rewrite MS/MC/MQ aux entries on
        // primary records, which can shift RX bytes. Drop any cached UMI
        // offset so `cached_umi()` does not return stale slices.
        self.cached_umi_position = None;

        let rr = &mut self.records;

        if rr.is_empty() {
            return Ok(());
        }

        // Fix mate info for primary R1/R2 pair
        if let (Some((r1_i, _)), Some((r2_i, _))) = (self.r1, self.r2) {
            let r1_is_unmapped =
                (RawRecordView::new(&rr[r1_i]).flags() & fgumi_raw_bam::flags::UNMAPPED) != 0;
            let r2_is_unmapped =
                (RawRecordView::new(&rr[r2_i]).flags() & fgumi_raw_bam::flags::UNMAPPED) != 0;

            // Get alignment scores for mate score tags
            let r1_as =
                fgumi_raw_bam::find_int_tag(fgumi_raw_bam::aux_data_slice(&rr[r1_i]), SamTag::AS);
            let r2_as =
                fgumi_raw_bam::find_int_tag(fgumi_raw_bam::aux_data_slice(&rr[r2_i]), SamTag::AS);

            if !r1_is_unmapped && !r2_is_unmapped {
                // Case 1: Both mapped
                self.set_mate_info_both_mapped(r1_i, r2_i)?;
            } else if r1_is_unmapped && r2_is_unmapped {
                // Case 2: Both unmapped
                self.set_mate_info_both_unmapped(r1_i, r2_i);
            } else {
                // Case 3: One mapped, one unmapped
                self.set_mate_info_one_unmapped(r1_i, r2_i, r1_is_unmapped)?;
            }

            // Set mate score tags (ms) in all cases
            let rr = &mut self.records;
            if let Some(as_value) = r2_as
                && let Ok(v) = i32::try_from(as_value)
            {
                fgumi_raw_bam::remove_tag(rr[r1_i].as_mut_vec(), SamTag::MS);
                fgumi_raw_bam::append_signed_int_tag(rr[r1_i].as_mut_vec(), SamTag::MS, v);
            }
            if let Some(as_value) = r1_as
                && let Ok(v) = i32::try_from(as_value)
            {
                fgumi_raw_bam::remove_tag(rr[r2_i].as_mut_vec(), SamTag::MS);
                fgumi_raw_bam::append_signed_int_tag(rr[r2_i].as_mut_vec(), SamTag::MS, v);
            }
        }

        // Supplementals point at the other end's primary as their mate.
        if let (Some((r2_i, _)), Some(range)) = (self.r2, self.r1_supplementals) {
            self.set_mate_info_on(range, r2_i)?;
        }
        if let (Some((r1_i, _)), Some(range)) = (self.r1, self.r2_supplementals) {
            self.set_mate_info_on(range, r1_i)?;
        }

        Ok(())
    }

    /// Points the records in `start..end` at the primary record `mate_i` as their
    /// mate: RNEXT/PNEXT, the mate flags, TLEN, `MQ`, `MC` and `ms`.
    fn set_mate_info_on(&mut self, (start, end): (usize, usize), mate_i: usize) -> Result<()> {
        let rr = &self.records;
        let mate_ref_id = fgumi_raw_bam::ref_id(&rr[mate_i]);
        let mate_pos = fgumi_raw_bam::pos(&rr[mate_i]);
        let mate_flags = RawRecordView::new(&rr[mate_i]).flags();
        let mate_is_reverse = (mate_flags & fgumi_raw_bam::flags::REVERSE) != 0;
        let mate_is_unmapped = (mate_flags & fgumi_raw_bam::flags::UNMAPPED) != 0;
        let mate_end = insert_size_end(&rr[mate_i]);
        let mate_mapq = fgumi_raw_bam::mapq(&rr[mate_i]);
        let mut mate_cigar = Vec::new();
        mate_cigar_to_bytes_into(&mut mate_cigar, &rr[mate_i])?;
        let mate_as =
            fgumi_raw_bam::find_int_tag(fgumi_raw_bam::aux_data_slice(&rr[mate_i]), SamTag::AS);

        for rec in &mut self.records[start..end] {
            fgumi_raw_bam::set_mate_ref_id(rec, mate_ref_id);
            fgumi_raw_bam::set_mate_pos(rec, mate_pos);
            set_mate_flags(rec, mate_is_reverse, mate_is_unmapped);
            // TLEN is computed from the record's own alignment against the mate
            // primary, not copied from its own primary's TLEN: a supplementary sits
            // at a different locus than its own primary, so the primary's value
            // describes coordinates this record does not occupy. See issue #673.
            let tlen = compute_insert_size_from_ends(insert_size_end(rec), mate_end);
            fgumi_raw_bam::set_template_length(rec, tlen);

            let mq_val = if mate_mapq == 255 { 255 } else { i32::from(mate_mapq) };
            fgumi_raw_bam::update_int_tag(rec.as_mut_vec(), SamTag::MQ, mq_val);

            if !mate_cigar.is_empty() && mate_cigar.as_slice() != b"*" && !mate_is_unmapped {
                fgumi_raw_bam::update_string_tag(rec.as_mut_vec(), SamTag::MC, &mate_cigar);
            } else {
                fgumi_raw_bam::remove_tag(rec.as_mut_vec(), SamTag::MC);
            }

            if let Some(as_value) = mate_as
                && let Ok(v) = i32::try_from(as_value)
            {
                fgumi_raw_bam::remove_tag(rec.as_mut_vec(), SamTag::MS);
                fgumi_raw_bam::append_signed_int_tag(rec.as_mut_vec(), SamTag::MS, v);
            }
        }
        Ok(())
    }

    /// Like the supplementary step of [`Self::fix_mate_info`], for the secondary
    /// records: each points at the other end's primary as its mate.
    /// [`Self::fix_mate_info`] leaves secondaries as the aligner wrote them; this is
    /// for a caller that moved a primary after the aligner set them.
    ///
    /// # Errors
    ///
    /// Returns an error if a mate's CIGAR contains an unsupported operation type.
    pub(crate) fn fix_secondary_mate_info(&mut self) -> Result<()> {
        self.cached_umi_position = None;
        if let (Some((r2_i, _)), Some(range)) = (self.r2, self.r1_secondaries) {
            self.set_mate_info_on(range, r2_i)?;
        }
        if let (Some((r1_i, _)), Some(range)) = (self.r1, self.r2_secondaries) {
            self.set_mate_info_on(range, r1_i)?;
        }
        Ok(())
    }

    /// The segment bit (`FIRST_SEGMENT` or `LAST_SEGMENT`) of a lone mate: a
    /// template whose only primary is one end of a pair (`PAIRED` set) whose mate
    /// is absent, as after per-record filtering. `None` for anything else.
    pub(crate) fn lone_mate_segment(&self) -> Option<u16> {
        let ((Some((i, _)), None) | (None, Some((i, _)))) = (self.r1, self.r2) else {
            return None;
        };
        let f = RawRecordView::new(&self.records[i]).flags();
        (f & fgumi_raw_bam::flags::PAIRED != 0).then_some(
            f & (fgumi_raw_bam::flags::FIRST_SEGMENT | fgumi_raw_bam::flags::LAST_SEGMENT),
        )
    }

    /// Removes every record of one end (`first`: R1; otherwise R2), its primary,
    /// supplementary and secondary records, and re-indexes the rest, which keep
    /// their order. The other end is then a lone mate (see
    /// [`Self::lone_mate_segment`]); its mate fields are left for the caller
    /// ([`Self::set_lone_mate_info`]).
    ///
    /// # Errors
    ///
    /// Returns an error if the other end has no records.
    pub(crate) fn remove_end(&mut self, first: bool) -> Result<()> {
        let ranges = if first {
            [self.r1, self.r1_supplementals, self.r1_secondaries]
        } else {
            [self.r2, self.r2_supplementals, self.r2_secondaries]
        };
        let mut remove = vec![false; self.records.len()];
        for (start, end) in ranges.into_iter().flatten() {
            remove[start..end].fill(true);
        }
        let mut index = 0;
        self.records.retain(|_| {
            index += 1;
            !remove[index - 1]
        });
        if self.records.is_empty() {
            bail!("removing one end left no records");
        }
        self.reindex()
    }

    /// Adds `record` to this template and re-indexes it; the other records keep
    /// their order.
    ///
    /// # Errors
    ///
    /// Returns an error if `record` is a second primary of its end.
    pub(crate) fn push_record(&mut self, record: RawRecord) -> Result<()> {
        self.records.push(record);
        self.reindex()
    }

    /// Sets the mate fields of a lone mate's records (see
    /// [`Self::lone_mate_segment`]) the way SAM describes an unplaced mate: the
    /// mate is unmapped, RNEXT/PNEXT are the read's own primary placement (`*`/0
    /// when it is unmapped), TLEN is 0, and there is no `MC`, `MQ` or `ms`. The
    /// proper-pair and mate-reverse flags are cleared.
    pub(crate) fn set_lone_mate_info(&mut self) {
        use fgumi_raw_bam::flags::{MATE_REVERSE, MATE_UNMAPPED, PROPER_PAIR, UNMAPPED};
        self.cached_umi_position = None;
        let Some((i, _)) = self.r1.or(self.r2) else {
            return;
        };
        let primary = &self.records[i];
        let (ref_id, pos) = if RawRecordView::new(primary).flags() & UNMAPPED == 0 {
            (fgumi_raw_bam::ref_id(primary), fgumi_raw_bam::pos(primary))
        } else {
            (-1, -1)
        };
        for rec in &mut self.records {
            let f = rec.flags() & !(PROPER_PAIR | MATE_REVERSE);
            rec.set_flags(f | MATE_UNMAPPED);
            fgumi_raw_bam::set_mate_ref_id(rec, ref_id);
            fgumi_raw_bam::set_mate_pos(rec, pos);
            fgumi_raw_bam::set_template_length(rec, 0);
            for tag in [SamTag::MC, SamTag::MQ, SamTag::MS] {
                fgumi_raw_bam::remove_tag(rec.as_mut_vec(), tag);
            }
        }
    }

    /// The indices of one end's split pieces (`first`: R1 or a fragment's read;
    /// otherwise R2), in record order: its supplementary records, and its
    /// secondary records that carry `SA`, which are the other pieces of a split
    /// that an aligner run with `-M` (as `bwa-mem3 mem --meth` is) flags secondary
    /// instead. Secondary records without `SA` (`-a` alternative alignments) are
    /// not pieces.
    pub(crate) fn split_piece_indices(&self, first: bool) -> Vec<usize> {
        let (supplementals, secondaries) = if first {
            (self.r1_supplementals, self.r1_secondaries)
        } else {
            (self.r2_supplementals, self.r2_secondaries)
        };
        let mut pieces: Vec<usize> = supplementals.map_or(Vec::new(), |(s, e)| (s..e).collect());
        if let Some((start, end)) = secondaries {
            pieces.extend((start..end).filter(|&i| {
                fgumi_raw_bam::find_string_tag(
                    fgumi_raw_bam::aux_data_slice(&self.records[i]),
                    SamTag::SA,
                )
                .is_some()
            }));
        }
        pieces
    }

    /// Removes the split records of one end (`first`: R1 or a fragment's read;
    /// otherwise R2): the records [`Self::split_piece_indices`] names. Secondary
    /// records without `SA` (`-a` alternative alignments) are kept.
    ///
    /// # Errors
    ///
    /// Returns an error if the remaining records cannot be re-indexed.
    pub(crate) fn remove_split_records(&mut self, first: bool) -> Result<()> {
        let pieces = self.split_piece_indices(first);
        if pieces.is_empty() {
            return Ok(());
        }
        let mut remove = vec![false; self.records.len()];
        for i in pieces {
            remove[i] = true;
        }
        let mut index = 0;
        self.records.retain(|_| {
            index += 1;
            !remove[index - 1]
        });
        self.reindex()
    }

    /// Swaps the roles of one end's primary record (`first`: R1 or a fragment's
    /// read; otherwise R2) and its split piece at index `piece` (one of
    /// [`Self::split_piece_indices`]). The piece's record moves into the primary
    /// slot and becomes the primary: its supplementary/secondary flag is cleared
    /// and it takes the old primary's other flags, keeping its own strand and
    /// QC-fail flag. The old primary's record moves into the piece's slot and
    /// takes the piece's supplementary or secondary flag, keeping its own strand,
    /// QC-fail flag and other flags. Each alignment keeps its own QC-fail flag
    /// because it can differ between an end's records (zipper or realign with
    /// `--keep-aligner-qc-fail`, where the aligner flagged only one alignment).
    /// The index ranges therefore describe the records when this returns. Only
    /// the flags change: SEQ, QUAL, CIGAR and tags are the caller's to adjust.
    ///
    /// # Errors
    ///
    /// Returns an error if the end has no primary or `piece` is not one of its
    /// split pieces.
    pub(crate) fn swap_primary_with_split_piece(
        &mut self,
        first: bool,
        piece: usize,
    ) -> Result<()> {
        use fgumi_raw_bam::flags::{QC_FAIL, REVERSE, SECONDARY, SUPPLEMENTARY};
        let primary = if first { self.r1 } else { self.r2 };
        let Some((primary, _)) = primary else {
            bail!("cannot swap a split piece into an end without a primary");
        };
        if !self.split_piece_indices(first).contains(&piece) {
            bail!("record {piece} is not a split piece of this end");
        }
        let kind = SECONDARY | SUPPLEMENTARY;
        let old_flags = self.records[primary].flags();
        let piece_flags = self.records[piece].flags();
        self.records.swap(primary, piece);
        let own = REVERSE | QC_FAIL;
        self.records[primary].set_flags((old_flags & !(kind | own)) | (piece_flags & own));
        self.records[piece].set_flags(
            (old_flags & !(kind | QC_FAIL)) | (piece_flags & kind) | (old_flags & QC_FAIL),
        );
        self.cached_umi_position = None;
        Ok(())
    }

    /// Rebuilds the index ranges from the records' flags, keeping the molecule
    /// id and the records' current order within each range.
    ///
    /// The layout is [`Self::from_records`]'s (R1, R2, then each end's
    /// supplementary and then secondary records), but unlike `from_records` it
    /// does not reverse each end's supplementary and secondary records: they
    /// are already in template order, and reversing them again would make an
    /// end's piece order (which split piece wins a tie, the order of `SA`
    /// entries, the emitted record order) depend on whether the template was
    /// re-indexed. Records are moved by a stable sort on their range.
    fn reindex(&mut self) -> Result<()> {
        use fgumi_raw_bam::flags::{FIRST_SEGMENT, PAIRED, SECONDARY, SUPPLEMENTARY};
        // 0: R1, 1: R2, 2/3: R1/R2 supplementary, 4/5: R1/R2 secondary.
        let range_of = |record: &RawRecord| {
            let f = record.flags();
            let r2 = f & PAIRED != 0 && f & FIRST_SEGMENT == 0;
            let kind = if f & SECONDARY != 0 { 2 } else { usize::from(f & SUPPLEMENTARY != 0) };
            kind * 2 + usize::from(r2)
        };
        self.records.sort_by_key(range_of);
        let mut ranges: [Option<(usize, usize)>; 6] = [None; 6];
        for (i, record) in self.records.iter().enumerate() {
            let k = range_of(record);
            ranges[k] = Some(ranges[k].map_or((i, i + 1), |(start, _)| (start, i + 1)));
        }
        for (k, end) in [(0, "R1"), (1, "R2")] {
            if let Some((start, stop)) = ranges[k]
                && stop - start > 1
            {
                let name = fgumi_raw_bam::read_name(&self.records[start]);
                return Err(multiple_primaries_error(end, name, false));
            }
        }
        let [r1, r2, r1_supp, r2_supp, r1_sec, r2_sec] = ranges;
        self.r1 = r1;
        self.r2 = r2;
        self.r1_supplementals = r1_supp;
        self.r2_supplementals = r2_supp;
        self.r1_secondaries = r1_sec;
        self.r2_secondaries = r2_sec;
        self.cached_umi_position = None;
        Ok(())
    }

    /// Whether the sort can use a placement tag on this primary, including a lone mate: the rule
    /// the template key reads `tc` by ([`fgumi_sort::StampedKind::of_primary`]).
    fn primary_uses_placement_tc(record: &RawRecord) -> bool {
        fgumi_sort::StampedKind::of_primary(
            record.flags(),
            fgumi_raw_bam::ref_id(record),
            fgumi_raw_bam::mate_ref_id(record),
        )
        .is_some()
    }

    /// Refuses Skip when removing inherited primary placement could separate nonprimaries.
    /// Stripping their tags is insufficient: their own alignments can lie in another group.
    pub(crate) fn validate_skip_tc_tags(&self) -> Result<()> {
        let has_nonprimary =
            self.records.iter().any(|r| !fgumi_raw_bam::flags::is_primary(r.flags()));
        let cleans_primary = self.primary_reads().any(Self::primary_uses_placement_tc);
        if has_nonprimary
            && cleans_primary
            && self.records.iter().any(|r| {
                TemplateCoordinateTag::from_aux_data(fgumi_raw_bam::aux_data_slice(r))
                    .is_some_and(|tc| tc.is_first() || tc.is_cross_first() || tc.is_carried())
            })
        {
            bail!(
                "Read '{}' has inherited tc placement that --skip-tc-tags cannot keep coherent \
                 with its secondary/supplementary records; rerun zipper without --skip-tc-tags \
                 to regenerate consistent tags (use --no-half-mapped-join for standard placement)",
                String::from_utf8_lossy(self.name())
            );
        }
        Ok(())
    }

    /// Removes inherited `tc` from half-mapped and cross-contig primaries, including lone
    /// mates. Only the current run's stamping may leave a placement tag on those records.
    pub(crate) fn remove_sort_first_primary_tc(&mut self) {
        for (i, _) in [self.r1, self.r2].into_iter().flatten() {
            if Self::primary_uses_placement_tc(&self.records[i]) {
                fgumi_raw_bam::remove_tag(self.records[i].as_mut_vec(), SamTag::TC);
            }
        }
    }

    /// Sets the `tc` (template-coordinate) tag of every secondary and
    /// supplementary record from the template's primaries, replacing any it
    /// carries, so a template-coordinate sort keeps them with their primaries.
    /// Does nothing without a secondary or supplementary record, when both
    /// primaries are unmapped, or with [`TcStamping::Skip`].
    ///
    /// With [`TcStamping::SortFirst`], two kinds of template are instead stamped
    /// on every record, primaries included:
    /// - a half-mapped template (both primaries present, paired, exactly one
    ///   mapped), with the "first" form of the tag
    ///   ([`TemplateCoordinateTag::one_primary_first`]) built from the mapped
    ///   primary, so a template-coordinate sort places the whole template ahead
    ///   of every full pair on its contig;
    /// - a pair whose two primaries are mapped to different references, with the
    ///   "cross-first" form ([`TemplateCoordinateTag::cross_first`]), so the sort
    ///   places it right after the half-mapped templates of its lower reference.
    ///
    /// Other templates behave as with [`TcStamping::Standard`].
    pub(crate) fn add_template_coordinate_tags(&mut self, stamping: TcStamping) {
        let indices = (self.r1.map(|(i, _)| i), self.r2.map(|(i, _)| i));
        let sort_first = match stamping {
            TcStamping::Skip => return,
            TcStamping::Standard => None,
            TcStamping::SortFirst => sort_first_placement(&self.records, indices),
        };
        if let Some(tc) = sort_first {
            for record in &mut self.records {
                set_tc(record, &tc.to_values());
            }
        } else {
            write_template_coordinate_tags(
                &mut self.records,
                indices,
                TemplateCoordinateTagPolicy::AllNonPrimary,
            );
        }
    }

    /// Raw-byte: both reads mapped. Sets mate info, TLEN, MQ, MC.
    fn set_mate_info_both_mapped(&mut self, r1_i: usize, r2_i: usize) -> Result<()> {
        use fgumi_raw_bam;

        let rr = &self.records;

        // Get R2's info for R1
        let r2_ref_id = fgumi_raw_bam::ref_id(&rr[r2_i]);
        let r2_pos = fgumi_raw_bam::pos(&rr[r2_i]);
        let r2_is_reverse =
            (RawRecordView::new(&rr[r2_i]).flags() & fgumi_raw_bam::flags::REVERSE) != 0;
        let r2_mapq = fgumi_raw_bam::mapq(&rr[r2_i]);
        let mut r2_cigar = Vec::new();
        mate_cigar_to_bytes_into(&mut r2_cigar, &rr[r2_i])?;

        // Get R1's info for R2
        let r1_ref_id = fgumi_raw_bam::ref_id(&rr[r1_i]);
        let r1_pos = fgumi_raw_bam::pos(&rr[r1_i]);
        let r1_is_reverse =
            (RawRecordView::new(&rr[r1_i]).flags() & fgumi_raw_bam::flags::REVERSE) != 0;
        let r1_mapq = fgumi_raw_bam::mapq(&rr[r1_i]);
        let mut r1_cigar = Vec::new();
        mate_cigar_to_bytes_into(&mut r1_cigar, &rr[r1_i])?;

        // Compute insert size before mutating
        let insert_size = compute_insert_size_raw(&rr[r1_i], &rr[r2_i]);

        let rr = &mut self.records;

        // Set mate info on R1 from R2
        fgumi_raw_bam::set_mate_ref_id(&mut rr[r1_i], r2_ref_id);
        fgumi_raw_bam::set_mate_pos(&mut rr[r1_i], r2_pos);
        set_mate_flags(&mut rr[r1_i], r2_is_reverse, false);
        let r2_mq_val = if r2_mapq == 255 { 255 } else { i32::from(r2_mapq) };
        fgumi_raw_bam::update_int_tag(rr[r1_i].as_mut_vec(), SamTag::MQ, r2_mq_val);
        if !r2_cigar.is_empty() && r2_cigar.as_slice() != b"*" {
            fgumi_raw_bam::update_string_tag(rr[r1_i].as_mut_vec(), SamTag::MC, &r2_cigar);
        } else {
            fgumi_raw_bam::remove_tag(rr[r1_i].as_mut_vec(), SamTag::MC);
        }

        // Set mate info on R2 from R1
        fgumi_raw_bam::set_mate_ref_id(&mut rr[r2_i], r1_ref_id);
        fgumi_raw_bam::set_mate_pos(&mut rr[r2_i], r1_pos);
        set_mate_flags(&mut rr[r2_i], r1_is_reverse, false);
        let r1_mq_val = if r1_mapq == 255 { 255 } else { i32::from(r1_mapq) };
        fgumi_raw_bam::update_int_tag(rr[r2_i].as_mut_vec(), SamTag::MQ, r1_mq_val);
        if !r1_cigar.is_empty() && r1_cigar.as_slice() != b"*" {
            fgumi_raw_bam::update_string_tag(rr[r2_i].as_mut_vec(), SamTag::MC, &r1_cigar);
        } else {
            fgumi_raw_bam::remove_tag(rr[r2_i].as_mut_vec(), SamTag::MC);
        }

        // Set insert size
        fgumi_raw_bam::set_template_length(&mut rr[r1_i], insert_size);
        fgumi_raw_bam::set_template_length(&mut rr[r2_i], -insert_size);
        Ok(())
    }

    /// Raw-byte: both reads unmapped. Clears ref/pos, removes MQ/MC, TLEN=0.
    fn set_mate_info_both_unmapped(&mut self, r1_i: usize, r2_i: usize) {
        use fgumi_raw_bam;

        let rr = &self.records;
        let r1_is_reverse =
            (RawRecordView::new(&rr[r1_i]).flags() & fgumi_raw_bam::flags::REVERSE) != 0;
        let r2_is_reverse =
            (RawRecordView::new(&rr[r2_i]).flags() & fgumi_raw_bam::flags::REVERSE) != 0;

        let rr = &mut self.records;

        // R1: set to unmapped coordinates
        fgumi_raw_bam::set_ref_id(&mut rr[r1_i], -1);
        fgumi_raw_bam::set_pos(&mut rr[r1_i], -1);
        fgumi_raw_bam::set_mate_ref_id(&mut rr[r1_i], -1);
        fgumi_raw_bam::set_mate_pos(&mut rr[r1_i], -1);
        set_mate_flags(&mut rr[r1_i], r2_is_reverse, true);
        fgumi_raw_bam::remove_tag(rr[r1_i].as_mut_vec(), SamTag::MQ);
        fgumi_raw_bam::remove_tag(rr[r1_i].as_mut_vec(), SamTag::MC);
        fgumi_raw_bam::set_template_length(&mut rr[r1_i], 0);
        // Now unmapped (POS = -1): bin must be the SAM unmapped bin (4680).
        fgumi_raw_bam::set_bin_from_raw_bam(&mut rr[r1_i]);

        // R2: set to unmapped coordinates
        fgumi_raw_bam::set_ref_id(&mut rr[r2_i], -1);
        fgumi_raw_bam::set_pos(&mut rr[r2_i], -1);
        fgumi_raw_bam::set_mate_ref_id(&mut rr[r2_i], -1);
        fgumi_raw_bam::set_mate_pos(&mut rr[r2_i], -1);
        set_mate_flags(&mut rr[r2_i], r1_is_reverse, true);
        fgumi_raw_bam::remove_tag(rr[r2_i].as_mut_vec(), SamTag::MQ);
        fgumi_raw_bam::remove_tag(rr[r2_i].as_mut_vec(), SamTag::MC);
        fgumi_raw_bam::set_template_length(&mut rr[r2_i], 0);
        // Now unmapped (POS = -1): bin must be the SAM unmapped bin (4680).
        fgumi_raw_bam::set_bin_from_raw_bam(&mut rr[r2_i]);
    }

    /// Raw-byte: one mapped, one unmapped. Places unmapped at mapped coords.
    fn set_mate_info_one_unmapped(
        &mut self,
        r1_i: usize,
        r2_i: usize,
        r1_is_unmapped: bool,
    ) -> Result<()> {
        use fgumi_raw_bam;

        let (mapped_i, unmapped_i) = if r1_is_unmapped { (r2_i, r1_i) } else { (r1_i, r2_i) };

        let rr = &self.records;
        let mapped_ref_id = fgumi_raw_bam::ref_id(&rr[mapped_i]);
        let mapped_pos = fgumi_raw_bam::pos(&rr[mapped_i]);
        let mapped_flags = RawRecordView::new(&rr[mapped_i]).flags();
        let mapped_is_reverse = (mapped_flags & fgumi_raw_bam::flags::REVERSE) != 0;
        let mapped_mapq = fgumi_raw_bam::mapq(&rr[mapped_i]);
        let mut mapped_cigar = Vec::new();
        mate_cigar_to_bytes_into(&mut mapped_cigar, &rr[mapped_i])?;

        let unmapped_is_reverse =
            (RawRecordView::new(&rr[unmapped_i]).flags() & fgumi_raw_bam::flags::REVERSE) != 0;

        let rr = &mut self.records;

        // Place unmapped read at mapped read's coordinates
        fgumi_raw_bam::set_ref_id(&mut rr[unmapped_i], mapped_ref_id);
        fgumi_raw_bam::set_pos(&mut rr[unmapped_i], mapped_pos);

        // Set mate info on mapped read (mate is unmapped)
        fgumi_raw_bam::set_mate_ref_id(&mut rr[mapped_i], mapped_ref_id);
        fgumi_raw_bam::set_mate_pos(&mut rr[mapped_i], mapped_pos);
        set_mate_flags(&mut rr[mapped_i], unmapped_is_reverse, true);
        fgumi_raw_bam::remove_tag(rr[mapped_i].as_mut_vec(), SamTag::MQ);
        fgumi_raw_bam::remove_tag(rr[mapped_i].as_mut_vec(), SamTag::MC);
        fgumi_raw_bam::set_template_length(&mut rr[mapped_i], 0);

        // Set mate info on unmapped read (mate is mapped)
        fgumi_raw_bam::set_mate_ref_id(&mut rr[unmapped_i], mapped_ref_id);
        fgumi_raw_bam::set_mate_pos(&mut rr[unmapped_i], mapped_pos);
        set_mate_flags(&mut rr[unmapped_i], mapped_is_reverse, false);
        let mq_val = if mapped_mapq == 255 { 255 } else { i32::from(mapped_mapq) };
        fgumi_raw_bam::update_int_tag(rr[unmapped_i].as_mut_vec(), SamTag::MQ, mq_val);
        if !mapped_cigar.is_empty() && mapped_cigar.as_slice() != b"*" {
            fgumi_raw_bam::update_string_tag(
                rr[unmapped_i].as_mut_vec(),
                SamTag::MC,
                &mapped_cigar,
            );
        } else {
            fgumi_raw_bam::remove_tag(rr[unmapped_i].as_mut_vec(), SamTag::MC);
        }
        fgumi_raw_bam::set_template_length(&mut rr[unmapped_i], 0);
        // POS moved from unmapped (-1) to the mate's coordinate; refresh the bin so
        // the placed read carries its position's bin (htsjdk recomputes on write).
        fgumi_raw_bam::set_bin_from_raw_bam(&mut rr[unmapped_i]);
        Ok(())
    }
}

/// Pick the cached UMI position from the primary read that
/// [`Template::cached_umi`] will resolve against.
///
/// Mirrors the priority used by [`Template::from_records`]: the first
/// non-secondary, non-supplementary R1 (or, if no R1 is present, the first
/// non-secondary, non-supplementary R2). Records without a cached UMI position
/// return `None` even when found, so the downstream consumer falls back to
/// scanning aux data.
fn primary_read_cached_umi(records: &[DecodedRecord]) -> Option<(u32, u16)> {
    use fgumi_raw_bam;

    let mut primary_r2: Option<&DecodedRecord> = None;

    for decoded in records {
        let flg = RawRecordView::new(decoded.raw_bytes()).flags();
        let is_secondary = (flg & fgumi_raw_bam::flags::SECONDARY) != 0;
        let is_supplementary = (flg & fgumi_raw_bam::flags::SUPPLEMENTARY) != 0;
        if is_secondary || is_supplementary {
            continue;
        }
        let is_paired = (flg & fgumi_raw_bam::flags::PAIRED) != 0;
        let is_first = (flg & fgumi_raw_bam::flags::FIRST_SEGMENT) != 0;
        let is_r1 = !is_paired || is_first;

        if is_r1 {
            let (offset, len) = decoded.cached_umi_position();
            if offset == DecodedRecord::UMI_OFFSET_UNCACHED {
                return None;
            }
            return Some((offset, len));
        }
        if primary_r2.is_none() {
            primary_r2 = Some(decoded);
        }
    }

    let r2 = primary_r2?;
    let (offset, len) = r2.cached_umi_position();
    if offset == DecodedRecord::UMI_OFFSET_UNCACHED { None } else { Some((offset, len)) }
}

/// Formats a mate's CIGAR for MC, preserving empty output for short/truncated
/// records. Opcode errors propagate; record-boundary validation is not this step's policy.
fn mate_cigar_to_bytes_into(out: &mut Vec<u8>, bam: &[u8]) -> Result<()> {
    use fgumi_raw_bam::InvalidCigar;

    match fgumi_raw_bam::try_cigar_to_bytes_into(out, bam) {
        Ok(())
        | Err(InvalidCigar::Truncated { .. } | InvalidCigar::ShorterThanFixedFields { .. }) => {
            Ok(())
        }
        Err(err @ InvalidCigar::OpType(_)) => {
            // The checked formatter has bounded the core and read-name span on this path.
            let name = String::from_utf8_lossy(fgumi_raw_bam::read_name(bam));
            let message = format!("Cannot generate MC for read '{name}': {err}");
            Err(anyhow::Error::new(err).context(message))
        }
    }
}

/// Sets mate flags (`MATE_REVERSE`, `MATE_UNMAPPED`) on a raw BAM record.
fn set_mate_flags(record: &mut [u8], mate_is_reverse: bool, mate_is_unmapped: bool) {
    use fgumi_raw_bam;
    let mut f = RawRecordView::new(record).flags();
    f &= !fgumi_raw_bam::flags::MATE_REVERSE;
    if mate_is_reverse {
        f |= fgumi_raw_bam::flags::MATE_REVERSE;
    }
    f &= !fgumi_raw_bam::flags::MATE_UNMAPPED;
    if mate_is_unmapped {
        f |= fgumi_raw_bam::flags::MATE_UNMAPPED;
    }
    fgumi_raw_bam::set_flags(record, f);
}

/// The fields of one record needed to compute an insert size against another.
///
/// Snapshotting these lets the supplementary fix-up loops compute a TLEN against the
/// mate primary without holding a second borrow of `self.records` inside the loop.
///
/// This is also the shared input to [`compute_insert_size_from_ends`], the one copy of the
/// htsjdk 5'-difference-plus-adjustment formula. `zipper` (through [`insert_size_end`]) and
/// `clip` (through its `MateSnap`) reach it from different record representations — raw BAM
/// bytes versus a pre-mutation snapshot — but must not each carry the arithmetic: a future
/// tie-break or overflow fix applied to only one copy would silently diverge that command's
/// output from fgbio/htsjdk.
#[derive(Clone, Copy)]
pub(crate) struct InsertSizeEnd {
    ref_id: i32,
    is_unmapped: bool,
    /// 1-based 5' position: alignment start for forward reads, alignment end for reverse.
    five_prime: i32,
}

impl InsertSizeEnd {
    /// Builds an end from a 1-based 5' position, saturating one that does not fit in `i32`.
    ///
    /// A position past `i32::MAX` is reachable only from a malformed record; saturating keeps
    /// [`compute_insert_size_from_ends`] from overflowing rather than wrapping.
    pub(crate) fn new(ref_id: i32, is_unmapped: bool, five_prime: i64) -> Self {
        Self { ref_id, is_unmapped, five_prime: i32::try_from(five_prime).unwrap_or(i32::MAX) }
    }
}

/// Snapshots the insert-size-relevant fields of a raw BAM record.
///
/// Uses 0-based pos from BAM; converts to 1-based for the calculation.
fn insert_size_end(rec: &[u8]) -> InsertSizeEnd {
    use fgumi_raw_bam;

    let flags = RawRecordView::new(rec).flags();

    // pos is 0-based in BAM; convert to 1-based for the calculation. Widened to i64 so a malformed
    // record with an extreme POS cannot overflow before the unmapped/cross-reference guards run.
    let start = i64::from(fgumi_raw_bam::pos(rec)) + 1;
    // alignment end (1-based inclusive) = pos_1based + ref_len - 1
    let end = start + i64::from(fgumi_raw_bam::reference_length_from_raw_bam(rec)) - 1;

    // 5' position: forward=start, reverse=end
    let five_prime = if (flags & fgumi_raw_bam::flags::REVERSE) != 0 { end } else { start };

    InsertSizeEnd::new(
        fgumi_raw_bam::ref_id(rec),
        (flags & fgumi_raw_bam::flags::UNMAPPED) != 0,
        five_prime,
    )
}

/// Computes the insert size (TLEN) `first` should carry relative to `second`.
///
/// Returns 0 when either end is unmapped or the two are on different references, matching
/// htsjdk `SamPairUtil.computeInsertSize`. For a primary pair the other end carries the negation
/// of this value; supplementary alignments instead take their own value from a second call with
/// the supplementary as `first`.
///
/// This is the single copy of the formula: `commands::clip::compute_insert_size_raw` delegates
/// here rather than repeating it. See [`InsertSizeEnd`].
pub(crate) fn compute_insert_size_from_ends(first: InsertSizeEnd, second: InsertSizeEnd) -> i32 {
    if first.is_unmapped || second.is_unmapped || first.ref_id != second.ref_id {
        return 0;
    }

    // Widen to i64 so a malformed record with an extreme POS cannot overflow the subtraction.
    let (first_5p, second_5p) = (i64::from(first.five_prime), i64::from(second.five_prime));
    let adjustment = if second_5p >= first_5p { 1 } else { -1 };
    i32::try_from(second_5p - first_5p + adjustment).unwrap_or(0)
}

/// Computes insert size (TLEN) from two raw BAM records.
fn compute_insert_size_raw(rec1: &[u8], rec2: &[u8]) -> i32 {
    compute_insert_size_from_ends(insert_size_end(rec1), insert_size_end(rec2))
}

/// The end of an error about a pair that `mem -p` splits between two batches: where the cause is
/// described, and what to do about it.
pub(crate) const SPLIT_PAIR_REMEDY: &str = "(https://github.com/lh3/bwa/issues/403): align the \
     pairs and the unpaired reads separately.";

/// The error for a read name with more than one primary record of the same `end`. When those
/// records are `unpaired`, it also says how that comes about: the input repeats a read name, an
/// unaligned BAM lacks the paired flags, the aligner did not pair at all, or `bwa mem -p` cut a
/// batch between the two reads of a pair (lh3/bwa#403).
fn multiple_primaries_error(end: &str, name: &[u8], unpaired: bool) -> anyhow::Error {
    let name = String::from_utf8_lossy(name);
    let message =
        format!("Multiple non-secondary, non-supplemental {end} records for read '{name}'");
    if !unpaired {
        return anyhow::anyhow!(message);
    }
    anyhow::anyhow!(
        "{message}: they are not flagged as paired. In an unaligned BAM, either the name is \
         repeated or the reads of a pair lack the paired flags. In an aligned BAM, check that the \
         aligner ran in paired mode (`bwa mem` needs `-p` for interleaved input). If its input \
         mixed pairs with unpaired reads, `mem -p` of bwa, bwa-mem2 and bwa-mem3 through v0.19.0 \
         can also split a pair {SPLIT_PAIR_REMEDY}"
    )
}

// ============================================================================
// TemplateIterator
// ============================================================================

/// Iterator that groups consecutive raw BAM records by query name into `Template` objects.
///
/// Reads `RawRecord`s and groups them into `Template` objects using [`Template::from_records`].
/// The input must be queryname-sorted or queryname-grouped.
///
/// # Requirements
///
/// The input records MUST be queryname-sorted or grouped. Records with the same name must
/// appear consecutively.
pub struct TemplateIterator<R>
where
    R: std::io::Read,
{
    reader: fgumi_raw_bam::RawBamReader<R>,
    /// Lookahead record (peeked from the stream but not yet consumed)
    pending: Option<RawRecord>,
    /// Whether the underlying reader has been exhausted
    exhausted: bool,
}

impl<R: std::io::Read> TemplateIterator<R> {
    /// Creates a new `TemplateIterator` from a [`fgumi_raw_bam::RawBamReader`].
    ///
    /// The reader must already have had its header consumed (e.g., via
    /// [`fgumi_bam_io::create_raw_bam_reader`]).
    pub fn new(reader: fgumi_raw_bam::RawBamReader<R>) -> Self {
        TemplateIterator { reader, pending: None, exhausted: false }
    }
}

impl<R: std::io::Read> Iterator for TemplateIterator<R> {
    type Item = Result<Template>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.exhausted && self.pending.is_none() {
            return None;
        }

        let mut batch: Vec<RawRecord> = Vec::with_capacity(2);

        // Take any previously-peeked record as the first in this batch
        if let Some(peeked) = self.pending.take() {
            batch.push(peeked);
        }

        // Read records until the query name changes or we exhaust the reader
        loop {
            if self.exhausted {
                break;
            }
            let mut rec = RawRecord::new();
            match self.reader.read_record(&mut rec) {
                Ok(0) => {
                    self.exhausted = true;
                    break;
                }
                Ok(_) => {
                    // Compare the name bytes in place. Copying both names to
                    // owned `Vec`s just to test equality cost two heap
                    // allocations per record — on a billion-record BAM that is
                    // two billion allocations to answer a `memcmp`.
                    if batch.is_empty()
                        || fgumi_raw_bam::read_name(&rec) == fgumi_raw_bam::read_name(&batch[0])
                    {
                        batch.push(rec);
                    } else {
                        // Different name — save for the next template
                        self.pending = Some(rec);
                        break;
                    }
                }
                Err(e) => return Some(Err(anyhow::Error::from(e))),
            }
        }

        if batch.is_empty() {
            return None;
        }

        Some(Template::from_records(batch))
    }
}

// ============================================================================
// MemoryEstimate Implementations
// ============================================================================

impl MemoryEstimate for Template {
    fn estimate_heap_size(&self) -> usize {
        // Single source of truth: the pipeline byte-budget (`Template::heap_size`)
        // and `MemoryEstimate` must agree, so both use the capacity-based
        // footprint computed in `heap_size`.
        self.heap_size()
    }
}

// `impl MemoryEstimate for TemplateBatch` (= Vec<Template>) is provided by
// the blanket `impl<T: MemoryEstimate> MemoryEstimate for Vec<T>` in fgumi_bam_io.

#[cfg(test)]
#[allow(clippy::similar_names)]
// rstest case tables pass one param per field, tripping `too_many_arguments` on the generated fns.
#[allow(clippy::too_many_arguments)]
mod tests {
    use super::*;
    use fgumi_raw_bam::{RawRecord, SamBuilder as RawSamBuilder, flags as raw_flags};
    use rstest::rstest;

    // SAM flag constants
    const FLAG_PAIRED: u16 = 0x1;
    const FLAG_READ1: u16 = 0x40;
    const FLAG_READ2: u16 = 0x80;
    const FLAG_SECONDARY: u16 = 0x100;
    const FLAG_SUPPLEMENTARY: u16 = 0x800;
    const FLAG_REVERSE: u16 = 0x10;
    const FLAG_MATE_REVERSE: u16 = 0x20;
    const FLAG_UNMAPPED: u16 = 0x4;
    const FLAG_MATE_UNMAPPED: u16 = 0x8;
    /// Zipper's add-missing writer still leaves tags alone when no primary is mapped;
    /// only clip's refresh-existing policy can replace that stale placement with unknowns.
    #[rstest]
    #[case::paired_existing_tag(true, Some([0, 100, 0, 1, 209, 1]), Some([0, 100, 0, 1, 209, 1]))]
    #[case::paired_absent_tag(true, None, None)]
    #[case::unpaired_existing_tag(false, Some([0, 100, 0, i32::MAX, i32::MAX, 0]), Some([0, 100, 0, i32::MAX, i32::MAX, 0]))]
    #[case::unpaired_absent_tag(false, None, None)]
    fn template_coordinate_writer_keeps_zipper_unmapped_template_behavior(
        #[case] paired: bool,
        #[case] input_tc: Option<[i32; 6]>,
        #[case] expected_tc: Option<[i32; 6]>,
        #[values(raw_flags::SECONDARY, raw_flags::SUPPLEMENTARY)] non_primary_flag: u16,
    ) {
        let unmapped = |segment| {
            RawSamBuilder::new()
                .read_name(b"q")
                .flags(
                    raw_flags::UNMAPPED
                        | if paired { raw_flags::PAIRED | raw_flags::MATE_UNMAPPED } else { 0 }
                        | segment,
                )
                .sequence(b"AAAAAAAAAA")
                .qualities(&[30; 10])
                .build()
        };
        let first_segment = if paired { raw_flags::FIRST_SEGMENT } else { 0 };
        let mut non_primary = unmapped(first_segment | non_primary_flag);
        if let Some(tc) = input_tc {
            fgumi_raw_bam::append_i32_array_tag(non_primary.as_mut_vec(), SamTag::TC, &tc);
        }
        let mut records = vec![unmapped(first_segment)];
        if paired {
            records.push(unmapped(raw_flags::LAST_SEGMENT));
        }
        records.push(non_primary);
        let mut template = Template::from_records(records).unwrap();
        template.add_template_coordinate_tags(TcStamping::Standard);
        let non_primary =
            template.records.iter().find(|r| r.is_secondary() || r.is_supplementary()).unwrap();
        assert_eq!(
            fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::aux_data_slice(non_primary)),
            expected_tc,
        );
    }

    /// Clip retains both coordinates of a mapped absent mate, but an explicitly unmapped mate
    /// contributes no coordinate. Zipper retains its existing single-primary behavior. A
    /// primary without a CIGAR is placed at its alignment start, as the sort places it.
    #[rstest]
    #[case::clip_mapped_mate(TemplateCoordinateTagPolicy::ExistingOnly, false, true, Some([0, 100, 0, 1, 309, 1]), Some([0, 100, 0, 1, 309, 1]))]
    #[case::clip_mapped_mate_without_tc(
        TemplateCoordinateTagPolicy::ExistingOnly,
        false,
        true,
        None,
        None
    )]
    #[case::clip_unmapped_mate(TemplateCoordinateTagPolicy::ExistingOnly, true, true, Some([0, 100, 0, 1, 309, 1]), Some([0, 100, 0, i32::MAX, i32::MAX, 0]))]
    #[case::clip_unmapped_mate_without_tc(
        TemplateCoordinateTagPolicy::ExistingOnly,
        true,
        true,
        None,
        None
    )]
    #[case::zipper_mapped_mate(TemplateCoordinateTagPolicy::AllNonPrimary, false, true, Some([0, 100, 0, 1, 309, 1]), Some([0, 100, 0, i32::MAX, i32::MAX, 0]))]
    #[case::zipper_mapped_mate_without_tc(TemplateCoordinateTagPolicy::AllNonPrimary, false, true, None, Some([0, 100, 0, i32::MAX, i32::MAX, 0]))]
    #[case::zipper_unmapped_mate(TemplateCoordinateTagPolicy::AllNonPrimary, true, true, Some([0, 100, 0, 1, 309, 1]), Some([0, 100, 0, i32::MAX, i32::MAX, 0]))]
    #[case::zipper_unmapped_mate_without_tc(TemplateCoordinateTagPolicy::AllNonPrimary, true, true, None, Some([0, 100, 0, i32::MAX, i32::MAX, 0]))]
    #[case::clip_empty_cigar(TemplateCoordinateTagPolicy::ExistingOnly, true, false, Some([0, 100, 0, 1, 309, 1]), Some([0, 100, 0, i32::MAX, i32::MAX, 0]))]
    #[case::clip_empty_cigar_without_tc(
        TemplateCoordinateTagPolicy::ExistingOnly,
        true,
        false,
        None,
        None
    )]
    #[case::zipper_empty_cigar(TemplateCoordinateTagPolicy::AllNonPrimary, true, false, Some([0, 100, 0, 1, 309, 1]), Some([0, 100, 0, i32::MAX, i32::MAX, 0]))]
    #[case::zipper_empty_cigar_without_tc(TemplateCoordinateTagPolicy::AllNonPrimary, true, false, None, Some([0, 100, 0, i32::MAX, i32::MAX, 0]))]
    fn template_coordinate_writer_distinguishes_unresolved_placement(
        #[case] policy: TemplateCoordinateTagPolicy,
        #[case] mate_unmapped: bool,
        #[case] has_cigar: bool,
        #[case] input_tc: Option<[i32; 6]>,
        #[case] expected_tc: Option<[i32; 6]>,
        #[values(true, false)] first: bool,
        #[values(raw_flags::SECONDARY, raw_flags::SUPPLEMENTARY)] non_primary_flag: u16,
    ) {
        let flags = raw_flags::PAIRED
            | if first { raw_flags::FIRST_SEGMENT } else { raw_flags::LAST_SEGMENT }
            | if mate_unmapped { raw_flags::MATE_UNMAPPED } else { raw_flags::MATE_REVERSE };
        let mut primary_builder = RawSamBuilder::new();
        primary_builder
            .read_name(b"q")
            .flags(flags)
            .ref_id(0)
            .pos(99)
            .mate_ref_id(1)
            .mate_pos(299)
            .sequence(b"AAAAAAAAAA")
            .qualities(&[30; 10])
            .add_string_tag(SamTag::MC, b"10M");
        if has_cigar {
            primary_builder.cigar_ops(&[10 << 4]);
        }
        let primary = primary_builder.build();
        let primary_bytes = primary.as_ref().to_vec();
        let mut non_primary = RawSamBuilder::new()
            .read_name(b"q")
            .flags(flags | non_primary_flag)
            .ref_id(0)
            .pos(499)
            .cigar_ops(&[10 << 4])
            .sequence(b"AAAAAAAAAA")
            .qualities(&[30; 10])
            .build();
        if let Some(tc) = input_tc {
            fgumi_raw_bam::append_i32_array_tag(non_primary.as_mut_vec(), SamTag::TC, &tc);
        }
        let mut records = vec![primary, non_primary];
        let indices = if first { (Some(0), None) } else { (None, Some(0)) };
        write_template_coordinate_tags(&mut records, indices, policy);
        assert_eq!(records[0].as_ref(), primary_bytes);
        assert_eq!(
            fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::aux_data_slice(&records[1])),
            expected_tc,
        );
    }

    /// A mapped primary with neither coordinates nor a CIGAR has no position: clip leaves the
    /// input tag alone, and zipper writes the unknown sentinel.
    #[rstest]
    #[case::clip(TemplateCoordinateTagPolicy::ExistingOnly, [0, 100, 0, 1, 309, 1])]
    #[case::zipper(TemplateCoordinateTagPolicy::AllNonPrimary, [-1, i32::MAX, 0, i32::MAX, i32::MAX, 0])]
    fn template_coordinate_writer_handles_a_primary_without_a_position(
        #[case] policy: TemplateCoordinateTagPolicy,
        #[case] expected_tc: [i32; 6],
        #[values(raw_flags::SECONDARY, raw_flags::SUPPLEMENTARY)] non_primary_flag: u16,
    ) {
        let record = |flag, reference, position, cigar: &[u32]| {
            RawSamBuilder::new()
                .read_name(b"q")
                .flags(flag)
                .ref_id(reference)
                .pos(position)
                .cigar_ops(cigar)
                .sequence(b"AAAAAAAAAA")
                .qualities(&[30; 10])
                .build()
        };
        let mut non_primary = record(non_primary_flag, 0, 499, &[10 << 4]);
        fgumi_raw_bam::append_i32_array_tag(
            non_primary.as_mut_vec(),
            SamTag::TC,
            &[0, 100, 0, 1, 309, 1],
        );
        let mut records = vec![record(0, -1, -1, &[]), non_primary];
        write_template_coordinate_tags(&mut records, (Some(0), None), policy);
        assert_eq!(
            fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::aux_data_slice(&records[1])),
            Some(expected_tc),
        );
    }

    /// Clip reconstructs a whole placement from the primary and canonical mate metadata,
    /// including mate-only placement when the sole primary has become unmapped.
    #[rstest]
    #[case::reverse_mate((0, 99, false), (0, 299, true), Some(b"10M".as_slice()), [0, 100, 0, 0, 309, 1], [0, 309, 1, i32::MAX, i32::MAX, 0])]
    #[case::reverse_primary((0, 99, true), (0, 299, false), Some(b"5S10M".as_slice()), [0, 109, 1, 0, 295, 0], [0, 295, 0, i32::MAX, i32::MAX, 0])]
    #[case::mate_in_lower_lane((0, 299, false), (0, 99, true), Some(b"10M".as_slice()), [0, 109, 1, 0, 300, 0], [0, 109, 1, i32::MAX, i32::MAX, 0])]
    #[case::cross_contig_soft_and_hard_mc((1, 99, false), (0, 299, true), Some(b"5H10M5S".as_slice()), [0, 314, 1, 1, 100, 0], [0, 314, 1, i32::MAX, i32::MAX, 0])]
    #[case::forward_soft_and_hard_mc((0, 99, false), (0, 299, false), Some(b"5H5S10M".as_slice()), [0, 100, 0, 0, 295, 0], [0, 295, 0, i32::MAX, i32::MAX, 0])]
    #[case::reverse_missing_mc((0, 99, false), (0, 299, true), None, [0, 100, 0, 0, 300, 1], [0, 300, 1, i32::MAX, i32::MAX, 0])]
    #[case::forward_missing_mc((0, 99, false), (0, 299, false), None, [0, 100, 0, 0, 300, 0], [0, 300, 0, i32::MAX, i32::MAX, 0])]
    #[case::unclipped_before_contig_start((0, 99, false), (0, 1, false), Some(b"5S10M".as_slice()), [0, -3, 0, 0, 100, 0], [0, -3, 0, i32::MAX, i32::MAX, 0])]
    #[case::unknown_position_sentinel((0, 99, false), (0, i32::MAX, true), None, [0, 100, 0, 0, i32::MAX, 1], [0, i32::MAX, 1, i32::MAX, i32::MAX, 0])]
    #[case::missing_mate_reference((0, 99, false), (-1, 299, true), Some(b"10M".as_slice()), [0, 90, 0, 1, 999, 1], [0, 90, 0, 1, 999, 1])]
    #[case::missing_mate_position((0, 99, false), (0, -1, true), Some(b"10M".as_slice()), [0, 90, 0, 1, 999, 1], [0, 90, 0, 1, 999, 1])]
    fn template_coordinate_writer_reconstructs_absent_mapped_mate(
        #[case] primary: (i32, i32, bool),
        #[case] mate: (i32, i32, bool),
        #[case] mc: Option<&[u8]>,
        #[case] mapped_tc: [i32; 6],
        #[case] unmapped_tc: [i32; 6],
        #[values(false, true)] unmapped: bool,
        #[values(true, false)] first: bool,
        #[values(raw_flags::SECONDARY, raw_flags::SUPPLEMENTARY)] non_primary_flag: u16,
        #[values(true, false)] tagged: bool,
    ) {
        let flags = raw_flags::PAIRED
            | if first { raw_flags::FIRST_SEGMENT } else { raw_flags::LAST_SEGMENT }
            | if mate.2 { raw_flags::MATE_REVERSE } else { 0 }
            | if unmapped {
                raw_flags::UNMAPPED
            } else if primary.2 {
                raw_flags::REVERSE
            } else {
                0
            };
        let mut builder = RawSamBuilder::new();
        builder
            .read_name(b"q")
            .flags(flags)
            .ref_id(if unmapped { -1 } else { primary.0 })
            .pos(if unmapped { -1 } else { primary.1 })
            .mate_ref_id(mate.0)
            .mate_pos(mate.1)
            .sequence(b"AAAAAAAAAA")
            .qualities(&[30; 10]);
        if !unmapped {
            builder.cigar_ops(&[10 << 4]);
        }
        if let Some(mc) = mc {
            builder.add_string_tag(SamTag::MC, mc);
        }
        let primary = builder.build();
        let primary_bytes = primary.as_ref().to_vec();
        let mut non_primary = RawSamBuilder::new()
            .read_name(b"q")
            .flags((flags & !raw_flags::UNMAPPED) | non_primary_flag)
            .ref_id(0)
            .pos(499)
            .cigar_ops(&[10 << 4])
            .sequence(b"AAAAAAAAAA")
            .qualities(&[30; 10])
            .build();
        if tagged {
            fgumi_raw_bam::append_i32_array_tag(
                non_primary.as_mut_vec(),
                SamTag::TC,
                &[0, 90, 0, 1, 999, 1],
            );
        }
        let mut records = vec![primary, non_primary];
        let indices = if first { (Some(0), None) } else { (None, Some(0)) };
        write_template_coordinate_tags(
            &mut records,
            indices,
            TemplateCoordinateTagPolicy::ExistingOnly,
        );
        assert_eq!(records[0].as_ref(), primary_bytes);
        let expected = tagged.then_some(if unmapped { unmapped_tc } else { mapped_tc });
        assert_eq!(
            fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::aux_data_slice(&records[1])),
            expected
        );
    }

    /// Builds one record for the `add_template_coordinate_tags` tests.
    fn tc_test_record(flags: u16, ref_id: i32, pos0: i32) -> RawRecord {
        let mut b = RawSamBuilder::new();
        b.read_name(b"q1").flags(flags).sequence(b"ACGTACGT").qualities(&[30u8; 8]);
        if flags & FLAG_UNMAPPED == 0 {
            b.ref_id(ref_id).pos(pos0).mapq(60).cigar_ops(&[8 << 4]);
        }
        b.build()
    }

    /// Complete record bytes, ignoring only the tag stamping changes.
    fn records_without_tc(records: &[RawRecord]) -> Vec<Vec<u8>> {
        let mut bytes: Vec<_> = records
            .iter()
            .map(|r| {
                let mut r = r.as_ref().to_vec();
                fgumi_raw_bam::remove_tag(&mut r, SamTag::TC);
                r
            })
            .collect();
        bytes.sort();
        bytes
    }

    fn tc_of(record: &RawRecord) -> Option<[i32; 6]> {
        fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::fields::aux_data_slice(record))
    }

    #[rstest]
    #[case::lone_r1(FLAG_READ1)]
    #[case::lone_r2(FLAG_READ2)]
    fn lone_cross_contig_primary_loses_stale_tc(
        #[case] segment: u16,
        #[values(4, 8)] marker: i32,
        #[values(TcStamping::Skip, TcStamping::Standard)] stamping: TcStamping,
    ) {
        let mut record = tc_test_record(FLAG_PAIRED | segment, 2, 500);
        fgumi_raw_bam::set_mate_ref_id(&mut record, 3);
        fgumi_raw_bam::set_mate_pos(&mut record, 700);
        fgumi_raw_bam::append_i32_array_tag(
            record.as_mut_vec(),
            SamTag::TC,
            &[0, 100, 0, 1, 200, marker],
        );
        let mut expected = record.clone();
        fgumi_raw_bam::remove_tag(expected.as_mut_vec(), SamTag::TC);
        let mut template = Template::from_records(vec![record]).unwrap();
        template.remove_sort_first_primary_tc();
        template.add_template_coordinate_tags(stamping);
        assert_eq!(template.records()[0].as_ref(), expected.as_ref());
    }

    #[rstest]
    #[case::half_mapped([2, 501, 0, -1, 0, 0], FLAG_MATE_UNMAPPED)]
    #[case::cross_first([2, 501, 0, 3, 701, 4], 0)]
    #[case::carried([2, 501, 0, 3, 701, 8], 0)]
    fn skip_refuses_inherited_placement_with_lone_primary(
        #[case] tc: [i32; 6],
        #[case] mate_flag: u16,
        #[values(FLAG_READ1, FLAG_READ2)] segment: u16,
        #[values(FLAG_SECONDARY, FLAG_SUPPLEMENTARY)] nonprimary: u16,
        #[values(false, true)] stamp_primary: bool,
    ) {
        let mut primary = tc_test_record(FLAG_PAIRED | segment | mate_flag, 2, 500);
        fgumi_raw_bam::set_mate_ref_id(&mut primary, 3);
        let mut other = tc_test_record(FLAG_PAIRED | segment | nonprimary | mate_flag, 2, 900);
        let stamped = if stamp_primary { &mut primary } else { &mut other };
        fgumi_raw_bam::append_i32_array_tag(stamped.as_mut_vec(), SamTag::TC, &tc);
        let template = Template::from_records(vec![primary, other]).unwrap();
        let error = template.validate_skip_tc_tags().unwrap_err().to_string();
        assert!(
            error.contains("q1")
                && error.contains("--skip-tc-tags")
                && error.contains("regenerate")
        );
    }

    /// `remove_sort_first_primary_tc` clears `tc` from the primaries of a half-mapped template
    /// and of a cross-contig pair only: a same-contig pair's primaries and any
    /// secondary/supplementary record keep theirs.
    #[rstest]
    #[case::half_mapped(
        FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_UNMAPPED,
        FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED,
        2,
        false
    )]
    #[case::full_pair(
        FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_REVERSE,
        FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE,
        2,
        true
    )]
    #[case::cross_contig_pair(
        FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_REVERSE,
        FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE,
        3,
        false
    )]
    fn remove_sort_first_primary_tc_clears_only_sort_first_primaries(
        #[case] r1_flags: u16,
        #[case] r2_flags: u16,
        #[case] r2_ref: i32,
        #[case] primaries_keep_tc: bool,
    ) {
        let stale = [0, 9001, 0, -1, 0, 0];
        let with_tc = |flags: u16, ref_id: i32, pos0: i32| {
            let mut record = tc_test_record(flags, ref_id, pos0);
            fgumi_raw_bam::append_i32_array_tag(record.as_mut_vec(), SamTag::TC, &stale);
            record
        };
        let mut template = Template::from_records(vec![
            with_tc(r1_flags, 2, 500),
            with_tc(r2_flags, r2_ref, 700),
            with_tc(
                FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY | r1_flags & FLAG_MATE_UNMAPPED,
                5,
                900,
            ),
        ])
        .expect("template");
        template.fix_mate_info().unwrap();
        let before = records_without_tc(template.records());
        template.remove_sort_first_primary_tc();
        assert_eq!(records_without_tc(template.records()), before);
        for record in template.records() {
            let keeps = primaries_keep_tc || record.is_supplementary();
            assert_eq!(tc_of(record), keeps.then_some(stale));
        }
    }

    #[rstest]
    #[case::no_supplementary(false)]
    #[case::with_supplementary(true)]
    fn half_mapped_first_stamps_every_record(#[case] with_supp: bool) {
        let mut records = vec![
            tc_test_record(FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_UNMAPPED, 2, 500),
            tc_test_record(FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED, -1, -1),
        ];
        if with_supp {
            records.push(tc_test_record(
                FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY | FLAG_MATE_UNMAPPED,
                5,
                900,
            ));
        }
        let n = records.len();
        let mut template = Template::from_records(records).expect("template");
        let before = records_without_tc(template.records());
        template.add_template_coordinate_tags(TcStamping::SortFirst);
        assert_eq!(records_without_tc(template.records()), before);
        assert_eq!(template.records().len(), n);
        for record in template.records() {
            assert_eq!(tc_of(record), Some([2, 501, 0, -1, 0, 0]));
        }
    }

    /// With [`TcStamping::SortFirst`], every record of a cross-contig pair (primaries,
    /// supplementary and secondary) takes the cross-first form from the two primaries, in
    /// canonical order whichever segment is lower; with [`TcStamping::Standard`] only the
    /// supplementary and secondary records are stamped, with the plain form.
    #[rstest]
    #[case::sort_first_r2_lower(
        TcStamping::SortFirst, 5, 2, Some([2, 708, 1, 5, 501, 4]), Some([2, 708, 1, 5, 501, 4]),
    )]
    #[case::sort_first_r1_lower(
        TcStamping::SortFirst, 1, 2, Some([1, 501, 0, 2, 708, 5]), Some([1, 501, 0, 2, 708, 5]),
    )]
    #[case::standard(TcStamping::Standard, 5, 2, None, Some([2, 708, 1, 5, 501, 0]))]
    fn cross_contig_pair_stamping(
        #[case] stamping: TcStamping,
        #[case] r1_ref: i32,
        #[case] r2_ref: i32,
        #[case] expected_primary: Option<[i32; 6]>,
        #[case] expected_other: Option<[i32; 6]>,
    ) {
        let mut template = Template::from_records(vec![
            tc_test_record(FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_REVERSE, r1_ref, 500),
            tc_test_record(FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE, r2_ref, 700),
            tc_test_record(FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY, 7, 900),
            tc_test_record(FLAG_PAIRED | FLAG_READ2 | FLAG_SECONDARY, 8, 100),
        ])
        .expect("template");
        let before = records_without_tc(template.records());
        template.add_template_coordinate_tags(stamping);
        assert_eq!(records_without_tc(template.records()), before);
        for record in template.records() {
            let is_primary = !record.is_supplementary() && !record.is_secondary();
            let expected = if is_primary { expected_primary } else { expected_other };
            assert_eq!(tc_of(record), expected);
        }
    }

    #[test]
    fn half_mapped_first_uses_mapped_primary_strand_and_position() {
        // R2 mapped on the reverse strand: 5' end is the last aligned base (8M at 200 => 207).
        let mut template = Template::from_records(vec![
            tc_test_record(FLAG_PAIRED | FLAG_READ1 | FLAG_UNMAPPED, -1, -1),
            tc_test_record(FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE | FLAG_MATE_UNMAPPED, 1, 199),
        ])
        .expect("template");
        let before = records_without_tc(template.records());
        template.add_template_coordinate_tags(TcStamping::SortFirst);
        assert_eq!(records_without_tc(template.records()), before);
        for record in template.records() {
            assert_eq!(tc_of(record), Some([1, 207, 1, -1, 0, 0]));
        }
    }

    #[rstest]
    #[case::supplementary_only_gets_one_primary_form(
        true, Some([2, 501, 0, i32::MAX, i32::MAX, 0]),
    )]
    #[case::no_supplementary_stamps_nothing(false, None)]
    fn flag_off_leaves_primaries_untouched(
        #[case] with_supp: bool,
        #[case] expected_supp: Option<[i32; 6]>,
    ) {
        let mut records = vec![
            tc_test_record(FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_UNMAPPED, 2, 500),
            tc_test_record(FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED, -1, -1),
        ];
        if with_supp {
            records.push(tc_test_record(
                FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY | FLAG_MATE_UNMAPPED,
                5,
                900,
            ));
        }
        let mut template = Template::from_records(records).expect("template");
        let before = records_without_tc(template.records());
        template.add_template_coordinate_tags(TcStamping::Standard);
        assert_eq!(records_without_tc(template.records()), before);
        for record in template.records() {
            let expected = if record.is_supplementary() { expected_supp } else { None };
            assert_eq!(tc_of(record), expected);
        }
    }

    #[rstest]
    #[case::both_mapped_with_supp(true)]
    #[case::both_mapped_no_supp(false)]
    fn full_pair_is_never_stamped_on_primaries(#[case] with_supp: bool) {
        let mut records = vec![
            tc_test_record(FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_REVERSE, 2, 500),
            tc_test_record(FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE, 2, 700),
        ];
        if with_supp {
            records.push(tc_test_record(FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY, 5, 900));
        }
        let mut template = Template::from_records(records).expect("template");
        let before = records_without_tc(template.records());
        template.add_template_coordinate_tags(TcStamping::SortFirst);
        assert_eq!(records_without_tc(template.records()), before);
        for record in template.records() {
            assert_eq!(record.is_supplementary(), tc_of(record).is_some());
            if let Some(tc) = tc_of(record) {
                assert_ne!(tc[3], -1, "a full pair must not take the first form");
            }
        }
    }

    #[test]
    fn half_mapped_first_leaves_fully_unmapped_template_alone() {
        let mut template = Template::from_records(vec![
            tc_test_record(FLAG_PAIRED | FLAG_READ1 | FLAG_UNMAPPED | FLAG_MATE_UNMAPPED, -1, -1),
            tc_test_record(FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED | FLAG_MATE_UNMAPPED, -1, -1),
        ])
        .expect("template");
        let before = records_without_tc(template.records());
        template.add_template_coordinate_tags(TcStamping::SortFirst);
        assert_eq!(records_without_tc(template.records()), before);
        assert!(template.records().iter().all(|r| tc_of(r).is_none()));
    }

    #[test]
    fn heap_size_counts_capacity_and_matches_memory_estimate() {
        let mut template = Template::new();

        // Hold real records in a Vec with deliberately reserved spare capacity so
        // BOTH record terms of `heap_size` are exercised — the per-record byte
        // buffers (`RawRecord::capacity`) and the `Vec<RawRecord>` backing store
        // (`records.capacity() * size_of::<RawRecord>()`). The empty-records case
        // left both at zero, so a dropped record term would have gone unnoticed.
        let mut records: Vec<RawRecord> = Vec::with_capacity(8);
        let mut first = create_test_raw(b"read1", raw_flags::PAIRED | raw_flags::FIRST_SEGMENT);
        // Force spare capacity on one record so the per-record term is genuinely
        // capacity-based, not length-based: with `capacity() == len()` a
        // regression from `RawRecord::capacity()` to `len()` would leave the
        // total unchanged and slip through.
        first.as_mut_vec().reserve(64);
        records.push(first);
        records.push(create_test_raw(b"read1", raw_flags::PAIRED | raw_flags::LAST_SEGMENT));
        template.records = records;
        assert!(
            template.records.iter().any(|r| r.capacity() > r.len()),
            "a record must carry spare capacity so the per-record term is capacity-based",
        );

        // heap_size (pipeline byte-budget) and estimate_heap_size (MemoryEstimate)
        // are a single source of truth — they must never diverge.
        assert_eq!(
            template.heap_size(),
            template.estimate_heap_size(),
            "heap_size and estimate_heap_size must agree",
        );

        // Exact component total re-derived in the test (NOT via
        // estimate_heap_size, which delegates to heap_size and is tautological).
        // `heap_size` is exactly these two terms — the query name is NOT counted
        // separately (its bytes live inside records[0]) — so an exact equality
        // catches a dropped record-buffer/Vec-backing term AND a capacity()→len()
        // regression on the record buffers (which the spare capacity makes observable).
        let record_bytes = template.records.iter().map(RawRecord::capacity).sum::<usize>();
        let vec_backing = template.records.capacity() * std::mem::size_of::<RawRecord>();
        let expected_exact = record_bytes + vec_backing;
        assert_eq!(
            template.heap_size(),
            expected_exact,
            "heap_size must equal record buffers ({record_bytes}) + \
             Vec<RawRecord> backing ({vec_backing})",
        );
        // Both record terms must be non-trivial: real byte buffers and the
        // reserved spare Vec slots both contribute.
        assert!(record_bytes > 0, "records must carry real byte capacity");
        assert!(vec_backing > 0, "Vec<RawRecord> backing store must be counted");
        assert!(
            template.records.capacity() >= 8,
            "reserved spare Vec capacity must be retained ({} < 8)",
            template.records.capacity(),
        );
    }

    /// Create a simple test raw record with given name and flags.
    fn create_test_raw(name: &[u8], flags: u16) -> RawRecord {
        let mut b = RawSamBuilder::new();
        b.read_name(name).sequence(b"ACGT").qualities(&[30; 4]).flags(flags);
        b.build()
    }

    /// Create a mapped test raw record with position and CIGAR.
    fn create_mapped_raw(name: &[u8], flags: u16, pos: usize, mapq: u8) -> RawRecord {
        create_mapped_raw_with_tlen(name, flags, pos, mapq, 0)
    }

    /// Create a mapped test raw record with position, CIGAR, and TLEN.
    fn create_mapped_raw_with_tlen(
        name: &[u8],
        flags: u16,
        pos: usize,
        mapq: u8,
        tlen: i32,
    ) -> RawRecord {
        use fgumi_raw_bam::testutil::encode_op;
        let mut b = RawSamBuilder::new();
        b.read_name(name)
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(flags)
            .ref_id(0)
            .pos(i32::try_from(pos).expect("pos fits i32") - 1)
            .mapq(mapq)
            .template_length(tlen)
            .cigar_ops(&[encode_op(0, 100)]);
        b.build()
    }

    /// Create a mapped test raw record with full fields.
    fn create_mapped_raw_with_flags(
        name: &[u8],
        flags: u16,
        pos: usize,
        mapq: u8,
        tlen: i32,
        mate_ref_id: Option<usize>,
        mate_pos: Option<usize>,
    ) -> RawRecord {
        use fgumi_raw_bam::testutil::encode_op;
        let mut b = RawSamBuilder::new();
        b.read_name(name)
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(flags)
            .ref_id(0)
            .pos(i32::try_from(pos).expect("pos fits i32") - 1)
            .mapq(mapq)
            .template_length(tlen)
            .cigar_ops(&[encode_op(0, 100)]);
        if let Some(mref) = mate_ref_id {
            b.mate_ref_id(i32::try_from(mref).expect("mate_ref_id fits i32"));
        }
        if let Some(mpos) = mate_pos {
            b.mate_pos(i32::try_from(mpos).expect("mate_pos fits i32") - 1);
        }
        b.build()
    }

    /// A split read's records: `R1`, `R2` (each primary), then pieces named by
    /// `(end, kind, pos)`, where `end` is 1 or 2 and `kind` a supplementary or
    /// secondary flag. Each piece's position names it in the assertions.
    fn split_read(pieces: &[(u8, u16, usize)]) -> Vec<RawRecord> {
        let r1 = FLAG_PAIRED | FLAG_READ1;
        let r2 = FLAG_PAIRED | FLAG_READ2;
        let mut records =
            vec![create_mapped_raw(b"q", r1, 1, 60), create_mapped_raw(b"q", r2, 2, 60)];
        for &(end, kind, pos) in pieces {
            let seg = if end == 1 { r1 } else { r2 };
            let mut record = create_mapped_raw(b"q", seg | kind, pos, 60);
            if kind == FLAG_SECONDARY {
                fgumi_raw_bam::update_string_tag(
                    record.as_mut_vec(),
                    SamTag::SA,
                    b"chr1,1,+,100M,60,0;",
                );
            }
            records.push(record);
        }
        records
    }

    /// The 1-based positions of the records in `range`.
    fn positions(t: &Template, range: Option<(usize, usize)>) -> Vec<i32> {
        range.map_or(Vec::new(), |(s, e)| {
            t.records[s..e].iter().map(|r| fgumi_raw_bam::pos(r) + 1).collect()
        })
    }

    /// Each index range names records whose flags put them there.
    fn assert_ranges_match_flags(t: &Template) {
        let expect = [
            (t.r1, true, 0),
            (t.r2, false, 0),
            (t.r1_supplementals, true, FLAG_SUPPLEMENTARY),
            (t.r2_supplementals, false, FLAG_SUPPLEMENTARY),
            (t.r1_secondaries, true, FLAG_SECONDARY),
            (t.r2_secondaries, false, FLAG_SECONDARY),
        ];
        let mut covered = 0;
        for (range, first, kind) in expect {
            let Some((start, end)) = range else { continue };
            covered += end - start;
            for record in &t.records[start..end] {
                let f = record.flags();
                assert_eq!(f & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY), kind, "flags {f:#x}");
                assert_eq!(f & FLAG_READ2 == 0, first, "flags {f:#x}");
            }
        }
        assert_eq!(covered, t.records.len(), "every record is in one range");
    }

    /// Re-indexing keeps each end's pieces in template order, so an end's
    /// piece order does not depend on whether another end's records were
    /// removed (`from_records` lists them in reverse of their input order).
    #[rstest]
    #[case::remove_r2_pieces(false)]
    #[case::remove_r2_end(true)]
    fn reindex_keeps_the_piece_order(#[case] whole_end: bool) -> Result<()> {
        let mut t = Template::from_records(split_read(&[
            (1, FLAG_SUPPLEMENTARY, 10),
            (1, FLAG_SUPPLEMENTARY, 20),
            (1, FLAG_SECONDARY, 30),
            (1, FLAG_SECONDARY, 40),
            (2, FLAG_SUPPLEMENTARY, 50),
        ]))?;
        let want = (positions(&t, t.r1_supplementals), positions(&t, t.r1_secondaries));
        assert_eq!(want, (vec![20, 10], vec![40, 30]), "from_records reverses");
        if whole_end {
            t.remove_end(false)?;
            assert!(t.r2.is_none());
        } else {
            t.remove_split_records(false)?;
            assert!(t.r2.is_some());
        }
        assert!(t.r2_supplementals.is_none());
        assert_eq!((positions(&t, t.r1_supplementals), positions(&t, t.r1_secondaries)), want);
        assert_ranges_match_flags(&t);
        Ok(())
    }

    /// Swapping a primary with its split piece swaps the records' roles and
    /// leaves the index ranges describing them: the piece is the primary with
    /// its own strand, the old primary the piece with its kind.
    #[rstest]
    #[case::supplementary(FLAG_SUPPLEMENTARY)]
    #[case::secondary(FLAG_SECONDARY)]
    fn swap_primary_with_split_piece_keeps_the_ranges(#[case] kind: u16) -> Result<()> {
        let mut records = split_read(&[(1, kind, 10), (2, FLAG_SUPPLEMENTARY, 50)]);
        let piece_flags = records[2].flags() | FLAG_REVERSE | raw_flags::PROPER_PAIR;
        records[2].set_flags(piece_flags);
        let primary_flags = records[0].flags() | raw_flags::PROPER_PAIR;
        records[0].set_flags(primary_flags);
        let mut t = Template::from_records(records)?;
        let piece = t.split_piece_indices(true)[0];
        t.swap_primary_with_split_piece(true, piece)?;
        assert_ranges_match_flags(&t);
        let primary = t.r1.expect("r1").0;
        assert_eq!(fgumi_raw_bam::pos(&t.records[primary]) + 1, 10, "the piece is primary");
        assert_eq!(fgumi_raw_bam::pos(&t.records[piece]) + 1, 1, "the old primary is the piece");
        let (p, d) = (t.records[primary].flags(), t.records[piece].flags());
        assert_eq!(p, FLAG_PAIRED | FLAG_READ1 | FLAG_REVERSE | raw_flags::PROPER_PAIR);
        assert_eq!(d, FLAG_PAIRED | FLAG_READ1 | kind | raw_flags::PROPER_PAIR);
        Ok(())
    }

    /// Each alignment keeps its own QC-fail flag across the swap: when only one of
    /// the primary and its split piece is QC-fail (an aligner-set flag kept with
    /// `--keep-aligner-qc-fail`), the flag stays with that alignment rather than
    /// with the primary slot.
    #[rstest]
    fn swap_primary_with_split_piece_keeps_each_qc_fail(
        #[values(FLAG_SUPPLEMENTARY, FLAG_SECONDARY)] kind: u16,
        #[values(false, true)] primary_qc_fail: bool,
    ) -> Result<()> {
        let mut records = split_read(&[(1, kind, 10), (2, FLAG_SUPPLEMENTARY, 50)]);
        let qc_record = if primary_qc_fail { 0 } else { 2 };
        let flags = records[qc_record].flags() | raw_flags::QC_FAIL;
        records[qc_record].set_flags(flags);
        let mut t = Template::from_records(records)?;
        let piece = t.split_piece_indices(true)[0];
        t.swap_primary_with_split_piece(true, piece)?;
        assert_ranges_match_flags(&t);
        let primary = t.r1.expect("r1").0;
        let qc_fail = |i: usize| t.records[i].flags() & raw_flags::QC_FAIL != 0;
        assert_eq!(fgumi_raw_bam::pos(&t.records[piece]) + 1, 1, "the old primary is the piece");
        assert_eq!(qc_fail(piece), primary_qc_fail, "the old primary keeps its QC-fail flag");
        assert_eq!(qc_fail(primary), !primary_qc_fail, "the promoted piece keeps its QC-fail flag");
        Ok(())
    }

    #[test]
    fn test_template_new_is_empty() {
        let template = Template::new();
        assert_eq!(template.read_count(), 0);
        assert_eq!(template.name(), b"", "an empty template has an empty name");
    }

    #[test]
    fn name_derives_from_first_record() -> Result<()> {
        let template = Template::from_records(vec![
            create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1),
            create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2),
        ])?;
        assert_eq!(template.name(), b"read1");
        Ok(())
    }

    #[test]
    fn test_from_records_single_r1() -> Result<()> {
        let r1 = create_test_raw(b"read1", 0);
        let template = Template::from_records(vec![r1])?;
        assert_eq!(template.name(), b"read1");
        assert_eq!(template.read_count(), 1);
        assert!(template.r1().is_some());
        Ok(())
    }

    #[test]
    fn test_from_records_paired() -> Result<()> {
        let r1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1);
        let r2 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2);
        let template = Template::from_records(vec![r1, r2])?;
        assert_eq!(template.read_count(), 2);
        Ok(())
    }

    #[test]
    fn test_from_records_supplementary() -> Result<()> {
        let r1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1);
        let supp = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY);
        let template = Template::from_records(vec![r1, supp])?;
        assert_eq!(template.read_count(), 2);
        assert!(template.r1().is_some());
        Ok(())
    }

    #[test]
    fn test_from_records_error_name_mismatch() {
        let r1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1);
        let supp = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY);
        let r2_wrong = create_test_raw(b"read2", FLAG_PAIRED | FLAG_READ2);
        let result = Template::from_records(vec![r1, supp, r2_wrong]);
        assert!(result.is_err());
    }

    /// Two primaries of one end are refused, naming the read. Only when both are unpaired does the
    /// error say how the reads of a pair come to be written that way.
    #[rstest]
    #[case::unpaired(&[0, 0], "R1", true)]
    #[case::unpaired_with_supplementary(&[0, FLAG_SUPPLEMENTARY, 0], "R1", true)]
    #[case::paired_r1(&[FLAG_PAIRED | FLAG_READ1, FLAG_PAIRED | FLAG_READ1], "R1", false)]
    #[case::unpaired_and_paired_r1(&[0, FLAG_PAIRED | FLAG_READ1], "R1", false)]
    #[case::paired_and_unpaired_r1(&[FLAG_PAIRED | FLAG_READ1, 0], "R1", false)]
    #[case::paired_r2(&[FLAG_PAIRED | FLAG_READ2, FLAG_PAIRED | FLAG_READ2], "R2", false)]
    fn test_from_records_error_multiple_primaries(
        #[case] flags: &[u16],
        #[case] end: &str,
        #[case] explains_split: bool,
    ) {
        let records = flags.iter().map(|&f| create_test_raw(b"read1", f)).collect();
        let error = Template::from_records(records).unwrap_err().to_string();
        let expected =
            format!("Multiple non-secondary, non-supplemental {end} records for read 'read1'");
        assert!(error.starts_with(&expected), "{error}");
        assert_eq!(
            error.contains("https://github.com/lh3/bwa/issues/403"),
            explains_split,
            "{error}"
        );
        assert_eq!(error == expected, !explains_split, "{error}");
    }

    /// Adding a second primary of one end is refused, naming the read.
    #[rstest]
    #[case::unpaired(0, "R1")]
    #[case::paired_r1(FLAG_PAIRED | FLAG_READ1, "R1")]
    #[case::paired_r2(FLAG_PAIRED | FLAG_READ2, "R2")]
    fn push_record_refuses_a_second_primary(#[case] flags: u16, #[case] end: &str) -> Result<()> {
        let mut template = Template::from_records(vec![create_test_raw(b"read1", flags)])?;
        let error = template.push_record(create_test_raw(b"read1", flags)).unwrap_err().to_string();
        let expected =
            format!("Multiple non-secondary, non-supplemental {end} records for read 'read1'");
        assert_eq!(error, expected);
        Ok(())
    }

    #[test]
    fn test_from_records_error_empty() {
        let result = Template::from_records(vec![]);
        assert!(result.is_err());
    }

    #[test]
    fn test_from_records_trusted_error_empty() {
        let result = Template::from_records_trusted(vec![]);
        assert!(result.is_err());
    }

    /// `from_records_trusted` skips only the cross-record QNAME consistency
    /// check; for valid, same-named input it must build a template byte- and
    /// structure-identical to `from_records`. This is the parity that lets the
    /// parallel grouper call the trusted constructor without changing output.
    #[rstest]
    #[case::single_end(&[(b"r".as_slice(), 0u16)])]
    #[case::paired(&[(b"r".as_slice(), FLAG_PAIRED | FLAG_READ1), (b"r".as_slice(), FLAG_PAIRED | FLAG_READ2)])]
    #[case::r2_before_r1(&[(b"r".as_slice(), FLAG_PAIRED | FLAG_READ2), (b"r".as_slice(), FLAG_PAIRED | FLAG_READ1)])]
    #[case::with_supplementary(&[
        (b"r".as_slice(), FLAG_PAIRED | FLAG_READ1),
        (b"r".as_slice(), FLAG_PAIRED | FLAG_READ2),
        (b"r".as_slice(), FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY),
    ])]
    #[case::with_secondary(&[
        (b"r".as_slice(), FLAG_PAIRED | FLAG_READ1),
        (b"r".as_slice(), FLAG_PAIRED | FLAG_READ2 | FLAG_SECONDARY),
    ])]
    fn from_records_trusted_matches_from_records(#[case] specs: &[(&[u8], u16)]) -> Result<()> {
        let build = |specs: &[(&[u8], u16)]| -> Vec<RawRecord> {
            specs.iter().map(|(n, f)| create_test_raw(n, *f)).collect()
        };
        let verified = Template::from_records(build(specs))?;
        let trusted = Template::from_records_trusted(build(specs))?;

        assert_eq!(trusted.name(), verified.name(), "name must match");
        assert_eq!(trusted.records.len(), verified.records.len(), "record count must match");
        for (t, v) in trusted.records.iter().zip(verified.records.iter()) {
            assert_eq!(t.as_ref(), v.as_ref(), "record bytes must match after reordering");
        }
        assert_eq!(trusted.r1, verified.r1, "r1 categorization must match");
        assert_eq!(trusted.r2, verified.r2, "r2 categorization must match");
        assert_eq!(trusted.r1_supplementals, verified.r1_supplementals);
        assert_eq!(trusted.r2_supplementals, verified.r2_supplementals);
        assert_eq!(trusted.r1_secondaries, verified.r1_secondaries);
        assert_eq!(trusted.r2_secondaries, verified.r2_secondaries);
        Ok(())
    }

    /// `from_records_trusted` keeps every structural invariant enforced during
    /// categorization — only the cross-record QNAME check is skipped — so a
    /// second primary R1 is still rejected.
    #[test]
    fn from_records_trusted_still_rejects_multiple_primary_r1() {
        let result = Template::from_records_trusted(vec![
            create_test_raw(b"r", 0),
            create_test_raw(b"r", 0),
        ]);
        assert!(result.is_err());
        assert!(result.unwrap_err().to_string().contains("Multiple non-secondary"));
    }

    #[test]
    fn test_template_from_records_basic() -> Result<()> {
        let r1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1);
        let r2 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2);
        let template = Template::from_records(vec![r1, r2])?;
        assert_eq!(template.read_count(), 2);
        assert!(template.r1().is_some());
        assert!(template.r2().is_some());
        Ok(())
    }

    #[test]
    fn test_primary_reads_iter() -> Result<()> {
        let r1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1);
        let r2 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2);
        let template = Template::from_records(vec![r1, r2])?;
        let primaries: Vec<_> = template.primary_reads().collect();
        assert_eq!(primaries.len(), 2);
        Ok(())
    }

    #[test]
    fn test_into_records_consumes() -> Result<()> {
        let r1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1);
        let r2 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2);
        let template = Template::from_records(vec![r1, r2])?;
        assert!(template.r1().is_some());
        assert!(template.r2().is_some());
        let recs = template.into_records();
        assert_eq!(recs.len(), 2);
        Ok(())
    }

    #[test]
    fn test_read_count_with_supplementals() -> Result<()> {
        let r1 = create_test_raw(b"read1", 0);
        let supp = create_test_raw(b"read1", FLAG_SUPPLEMENTARY);
        let sec = create_test_raw(b"read1", FLAG_SECONDARY);
        let template = Template::from_records(vec![r1, supp, sec])?;
        assert_eq!(template.read_count(), 3);
        Ok(())
    }

    #[test]
    fn test_r1_supplementals_range() -> Result<()> {
        let r1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1);
        let supp1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY);
        let supp2 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY);
        let template = Template::from_records(vec![r1, supp1, supp2])?;
        // r1_supplementals is a range (start, end) into records
        assert!(template.r1_supplementals.is_some());
        let (start, end) = template.r1_supplementals.unwrap();
        assert_eq!(end - start, 2);
        Ok(())
    }

    #[test]
    fn test_r2_supplementals_range() -> Result<()> {
        let r1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1);
        let r2 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2);
        let supp = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2 | FLAG_SUPPLEMENTARY);
        let template = Template::from_records(vec![r1, r2, supp])?;
        assert!(template.r2_supplementals.is_some());
        let (start, end) = template.r2_supplementals.unwrap();
        assert_eq!(end - start, 1);
        Ok(())
    }

    #[test]
    fn test_r1_secondaries_range() -> Result<()> {
        let r1 = create_test_raw(b"read1", 0);
        let sec = create_test_raw(b"read1", FLAG_SECONDARY);
        let template = Template::from_records(vec![r1, sec])?;
        assert!(template.r1_secondaries.is_some());
        let (start, end) = template.r1_secondaries.unwrap();
        assert_eq!(end - start, 1);
        Ok(())
    }

    #[test]
    fn test_r2_secondaries_range() -> Result<()> {
        let r2a = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2);
        let r2b = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2 | FLAG_SECONDARY);
        let r2c = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2 | FLAG_SECONDARY);
        let template = Template::from_records(vec![r2a, r2b, r2c])?;
        assert!(template.r2_secondaries.is_some());
        let (start, end) = template.r2_secondaries.unwrap();
        assert_eq!(end - start, 2);
        Ok(())
    }

    /// Helper to create a mapped record with position and CIGAR for `fix_mate_info` tests.
    /// Delegates to the raw helper.
    fn create_mapped_record(name: &[u8], flags: u16, pos: usize, mapq: u8) -> RawRecord {
        create_mapped_raw(name, flags, pos, mapq)
    }

    /// Helper to create a mapped record with position, CIGAR, and TLEN for `fix_mate_info` tests.
    /// Delegates to the raw helper.
    fn create_mapped_record_with_tlen(
        name: &[u8],
        flags: u16,
        pos: usize,
        mapq: u8,
        tlen: i32,
    ) -> RawRecord {
        create_mapped_raw_with_tlen(name, flags, pos, mapq, tlen)
    }

    /// Invalid raw CIGAR types used to construct MC must return an error, not panic.
    /// Controls without a mate do not stringify CIGARs; this is not general BAM validation.
    #[rstest]
    #[case::both_mapped_invalid_r1(&[(FLAG_PAIRED | FLAG_READ1, 9), (FLAG_PAIRED | FLAG_READ2, 0)], true)]
    #[case::both_mapped_invalid_r2(&[(FLAG_PAIRED | FLAG_READ1, 0), (FLAG_PAIRED | FLAG_READ2, 9)], true)]
    #[case::mapped_r1_unmapped_r2(&[(FLAG_PAIRED | FLAG_READ1, 9), (FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED, 0)], true)]
    #[case::unmapped_r1_mapped_r2(&[(FLAG_PAIRED | FLAG_READ1 | FLAG_UNMAPPED, 0), (FLAG_PAIRED | FLAG_READ2, 9)], true)]
    #[case::supplementary_mate_only(&[(FLAG_PAIRED | FLAG_READ2, 9), (FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY, 0)], true)]
    #[case::valid_pair(&[(FLAG_PAIRED | FLAG_READ1, 0), (FLAG_PAIRED | FLAG_READ2, 0)], false)]
    #[case::unpaired_invalid_cigar(&[(0, 9)], false)]
    #[case::lone_paired_invalid_cigar(&[(FLAG_PAIRED | FLAG_READ1, 9)], false)]
    #[case::both_unmapped_invalid_cigar(&[(FLAG_PAIRED | FLAG_READ1 | FLAG_UNMAPPED, 9), (FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED, 9)], false)]
    fn fix_mate_info_invalid_cigar_is_not_a_panic(
        #[case] specs: &[(u16, u32)],
        #[case] expected_error: bool,
    ) -> Result<()> {
        let records = specs
            .iter()
            .map(|&(flags, op_type)| {
                let mut builder = RawSamBuilder::new();
                builder
                    .read_name(b"invalid-cigar")
                    .sequence(&[b'A'; 100])
                    .qualities(&[30; 100])
                    .flags(flags)
                    .ref_id(0)
                    .pos(99)
                    .mapq(60)
                    .cigar_ops(&[(100u32 << 4) | op_type]);
                builder.build()
            })
            .collect();
        let mut template = Template::from_records(records)?;
        let result = template.fix_mate_info();
        assert_eq!(result.is_err(), expected_error, "unexpected result: {result:?}");
        if let Err(err) = result {
            assert_eq!(
                err.to_string(),
                "Cannot generate MC for read 'invalid-cigar': a CIGAR operation of invalid type 9"
            );
            assert_eq!(
                err.downcast_ref::<fgumi_raw_bam::InvalidCigar>(),
                Some(&fgumi_raw_bam::InvalidCigar::OpType(9))
            );
        }
        Ok(())
    }

    #[rstest]
    #[case::unsupported_opcode(
        9,
        Some("Cannot generate MC for read 'q': a CIGAR operation of invalid type 9")
    )]
    #[case::valid_cigar(0, None)]
    fn fix_secondary_mate_info_propagates_cigar_error(
        #[case] opcode: u32,
        #[case] expected_error: Option<&str>,
        #[values(FLAG_READ1, FLAG_READ2)] primary_segment: u16,
    ) -> Result<()> {
        let mut primary = create_mapped_raw(b"q", FLAG_PAIRED | primary_segment, 100, 60);
        primary.set_cigar_ops(&[(100u32 << 4) | opcode]);
        let mate_segment = if primary_segment == FLAG_READ1 { FLAG_READ2 } else { FLAG_READ1 };
        let secondary =
            create_mapped_raw(b"q", FLAG_PAIRED | mate_segment | FLAG_SECONDARY, 200, 60);
        let mut template = Template::from_records(vec![primary, secondary])?;
        let result = template.fix_secondary_mate_info();
        assert_eq!(result.err().map(|err| err.to_string()).as_deref(), expected_error);
        Ok(())
    }

    #[rstest]
    #[case::short_fixed_fields(13, 0, 0)]
    #[case::short_core(31, 0, 0)]
    #[case::truncated_read_name(32, 10, 0)]
    #[case::truncated_cigar(38, 3, 2)]
    fn mate_cigar_to_bytes_into_preserves_truncation_policy(
        #[case] len: usize,
        #[case] name_len: u8,
        #[case] cigar_count: u16,
    ) -> Result<()> {
        let mut bam = vec![0; len];
        if len >= 32 {
            bam[8] = name_len;
            bam[12..14].copy_from_slice(&cigar_count.to_le_bytes());
        }
        let mut out = b"stale".to_vec();
        mate_cigar_to_bytes_into(&mut out, &bam)?;
        assert!(out.is_empty());
        Ok(())
    }

    /// Tests that `fix_mate_info` correctly sets ms tag when AS is stored as `Int8`.
    /// This was a bug where only `Int32` AS values were recognized.
    #[test]
    fn test_fix_mate_info_sets_ms_tag_with_int8_as() -> Result<()> {
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ1)
            .ref_id(0)
            .pos(99)
            .mapq(30)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .add_int_tag(SamTag::AS, 55);
        let r1 = b.build();

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2)
            .ref_id(0)
            .pos(199)
            .mapq(40)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .add_int_tag(SamTag::AS, 44);
        let r2 = b.build();

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        // R1 should have ms tag with R2's AS value (44)
        assert_eq!(
            template.records()[0].tags().find_int(SamTag::MS),
            Some(44),
            "R1 ms should be 44"
        );
        // R2 should have ms tag with R1's AS value (55)
        assert_eq!(
            template.records()[1].tags().find_int(SamTag::MS),
            Some(55),
            "R2 ms should be 55"
        );

        Ok(())
    }

    /// A read left unmapped is relocated to its mapped mate's coordinate by
    /// `fix_mate_info` (used by `zipper`). fgbio emits the placed position's bin
    /// (htsjdk recomputes the indexing bin on write); the raw pipeline must
    /// recompute it rather than keep the stale unmapped bin (4680).
    #[test]
    fn test_fix_mate_info_recomputes_bin_for_relocated_unmapped_mate() -> Result<()> {
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ1)
            .ref_id(0)
            .pos(99)
            .mapq(30)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)]);
        let r1 = b.build();

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED)
            .ref_id(-1)
            .pos(-1)
            .mapq(0)
            .cigar_ops(&[]);
        let r2 = b.build();
        assert_eq!(r2.bin(), fgumi_raw_bam::UNMAPPED_BIN, "precondition: unmapped bin");

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        let r2 = &template.records()[1];
        assert_eq!(r2.pos(), 99, "precondition: relocated to mate coord");
        assert_eq!(
            r2.bin(),
            fgumi_raw_bam::reg2bin(99, 100),
            "relocated unmapped mate must carry its placed position's bin, not the stale 4680"
        );
        Ok(())
    }

    /// Tests that `fix_mate_info` correctly sets ms tag when AS is stored as `UInt8`
    #[test]
    fn test_fix_mate_info_sets_ms_tag_with_uint8_as() -> Result<()> {
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ1)
            .ref_id(0)
            .pos(99)
            .mapq(30)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .add_int_tag(SamTag::AS, 77);
        let r1 = b.build();

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2)
            .ref_id(0)
            .pos(199)
            .mapq(40)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .add_int_tag(SamTag::AS, 88);
        let r2 = b.build();

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        assert_eq!(
            template.records()[0].tags().find_int(SamTag::MS),
            Some(88),
            "R1 ms should be 88"
        );
        assert_eq!(
            template.records()[1].tags().find_int(SamTag::MS),
            Some(77),
            "R2 ms should be 77"
        );

        Ok(())
    }

    /// Tests that `fix_mate_info` correctly sets ms tag when AS is stored as `Int16`
    #[test]
    fn test_fix_mate_info_sets_ms_tag_with_int16_as() -> Result<()> {
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ1)
            .ref_id(0)
            .pos(99)
            .mapq(30)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .add_int_tag(SamTag::AS, 1000);
        let r1 = b.build();

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2)
            .ref_id(0)
            .pos(199)
            .mapq(40)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .add_int_tag(SamTag::AS, 2000);
        let r2 = b.build();

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        assert_eq!(
            template.records()[0].tags().find_int(SamTag::MS),
            Some(2000),
            "R1 ms should be 2000"
        );
        assert_eq!(
            template.records()[1].tags().find_int(SamTag::MS),
            Some(1000),
            "R2 ms should be 1000"
        );

        Ok(())
    }

    /// Tests that `fix_mate_info` correctly sets ms tag when AS is stored as `Int32`
    #[test]
    fn test_fix_mate_info_sets_ms_tag_with_int32_as() -> Result<()> {
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ1)
            .ref_id(0)
            .pos(99)
            .mapq(30)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .add_int_tag(SamTag::AS, 100_000);
        let r1 = b.build();

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2)
            .ref_id(0)
            .pos(199)
            .mapq(40)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .add_int_tag(SamTag::AS, 200_000);
        let r2 = b.build();

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        assert_eq!(
            template.records()[0].tags().find_int(SamTag::MS),
            Some(200_000),
            "R1 ms should be 200_000"
        );
        assert_eq!(
            template.records()[1].tags().find_int(SamTag::MS),
            Some(100_000),
            "R2 ms should be 100_000"
        );

        Ok(())
    }

    /// Tests that `fix_mate_info` does not set ms tag when AS is missing
    #[test]
    fn test_fix_mate_info_no_ms_tag_without_as() -> Result<()> {
        let r1 = create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ1, 100, 30);
        let r2 = create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ2, 200, 40);

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        // Neither record should have ms tag since AS is missing
        assert!(
            template.records()[0].tags().find_int(SamTag::MS).is_none(),
            "R1 should not have ms tag"
        );
        assert!(
            template.records()[1].tags().find_int(SamTag::MS).is_none(),
            "R2 should not have ms tag"
        );

        Ok(())
    }

    /// Tests that `fix_mate_info` sets ms tag on supplementary alignments
    #[test]
    fn test_fix_mate_info_sets_ms_tag_on_supplementals() -> Result<()> {
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ1)
            .ref_id(0)
            .pos(99)
            .mapq(30)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .add_int_tag(SamTag::AS, 55);
        let r1 = b.build();

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2)
            .ref_id(0)
            .pos(199)
            .mapq(40)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .add_int_tag(SamTag::AS, 44);
        let r2 = b.build();

        let r1_supp =
            create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY, 300, 20);

        let mut template = Template::from_records(vec![r1, r2, r1_supp])?;
        template.fix_mate_info()?;

        // After from_records: R1[0], R2[1], R1_supp[2]
        assert_eq!(
            template.records()[2].tags().find_int(SamTag::MS),
            Some(44),
            "R1 supplementary ms should be R2's AS value (44)"
        );

        Ok(())
    }

    /// Tests that `fix_mate_info` sets TLEN on R1 supplementary alignments.
    /// TLEN is computed from the supplementary's own alignment against the mate primary.
    #[test]
    fn test_fix_mate_info_sets_tlen_on_r1_supplementals() -> Result<()> {
        let r1 = create_mapped_record_with_tlen(b"read1", FLAG_PAIRED | FLAG_READ1, 100, 30, 200);
        let r2 = create_mapped_record_with_tlen(b"read1", FLAG_PAIRED | FLAG_READ2, 200, 40, -200);
        let r1_supp = create_mapped_record_with_tlen(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY,
            300,
            20,
            0,
        );

        let mut template = Template::from_records(vec![r1, r2, r1_supp])?;
        template.fix_mate_info()?;

        // The supplementary (pos=300, forward) lies right of its mate primary R2 (pos=200), so it
        // is the rightmost segment: TLEN = 200 - 300 - 1 = -101.
        assert_eq!(
            template.records()[2].template_length(),
            -101,
            "R1 supplementary TLEN is computed against the mate primary, not copied from it"
        );

        Ok(())
    }

    /// Tests that `fix_mate_info` sets TLEN on R2 supplementary alignments.
    /// TLEN is computed from the supplementary's own alignment against the mate primary.
    #[test]
    fn test_fix_mate_info_sets_tlen_on_r2_supplementals() -> Result<()> {
        let r1 = create_mapped_record_with_tlen(b"read1", FLAG_PAIRED | FLAG_READ1, 100, 30, 300);
        let r2 = create_mapped_record_with_tlen(b"read1", FLAG_PAIRED | FLAG_READ2, 200, 40, -300);
        let r2_supp = create_mapped_record_with_tlen(
            b"read1",
            FLAG_PAIRED | FLAG_READ2 | FLAG_SUPPLEMENTARY,
            400,
            25,
            0,
        );

        let mut template = Template::from_records(vec![r1, r2, r2_supp])?;
        template.fix_mate_info()?;

        // The supplementary (pos=400, forward) lies right of its mate primary R1 (pos=100), so it
        // is the rightmost segment: TLEN = 100 - 400 - 1 = -301.
        assert_eq!(
            template.records()[2].template_length(),
            -301,
            "R2 supplementary TLEN is computed against the mate primary, not copied from it"
        );

        Ok(())
    }

    /// Tests that `fix_mate_info` handles multiple supplementary alignments
    #[test]
    fn test_fix_mate_info_sets_tlen_on_multiple_supplementals() -> Result<()> {
        let r1 = create_mapped_record_with_tlen(b"read1", FLAG_PAIRED | FLAG_READ1, 100, 30, 500);
        let r2 = create_mapped_record_with_tlen(b"read1", FLAG_PAIRED | FLAG_READ2, 200, 40, -500);
        let r1_supp1 = create_mapped_record_with_tlen(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY,
            300,
            20,
            0,
        );
        let r1_supp2 = create_mapped_record_with_tlen(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY,
            400,
            15,
            0,
        );
        let r2_supp1 = create_mapped_record_with_tlen(
            b"read1",
            FLAG_PAIRED | FLAG_READ2 | FLAG_SUPPLEMENTARY,
            500,
            25,
            0,
        );
        let r2_supp2 = create_mapped_record_with_tlen(
            b"read1",
            FLAG_PAIRED | FLAG_READ2 | FLAG_SUPPLEMENTARY,
            600,
            10,
            0,
        );

        // from_records orders: R1[0], R2[1], r1_supps reversed [2,3], r2_supps reversed [4,5]
        let mut template =
            Template::from_records(vec![r1, r2, r1_supp1, r1_supp2, r2_supp1, r2_supp2])?;
        template.fix_mate_info()?;

        // Each supplementary gets its own TLEN, computed against its mate primary — so unlike the
        // old copy-the-mate's-TLEN behaviour, the two R1 supplementaries no longer share a value.
        // R1 supplementaries are measured against primary R2 (pos=200); order is reversed.
        assert_eq!(template.records()[2].template_length(), -201, "R1 supp@400 TLEN");
        assert_eq!(template.records()[3].template_length(), -101, "R1 supp@300 TLEN");

        // R2 supplementaries are measured against primary R1 (pos=100); order is reversed.
        assert_eq!(template.records()[4].template_length(), -501, "R2 supp@600 TLEN");
        assert_eq!(template.records()[5].template_length(), -401, "R2 supp@500 TLEN");

        Ok(())
    }

    /// Builds a mapped 100M record on an explicit reference at a 1-based position.
    fn create_mapped_record_on_ref(name: &[u8], flags: u16, ref_id: i32, pos: usize) -> RawRecord {
        let mut rec = create_mapped_record_with_tlen(name, flags, pos, 60, 0);
        fgumi_raw_bam::set_ref_id(&mut rec, ref_id);
        rec
    }

    /// A supplementary's TLEN is computed from its own alignment against the mate primary rather
    /// than copied from the mate primary's TLEN. See issue #673 and samtools/htsjdk#1795.
    ///
    /// R1 and R2 primaries are forward 100M at 1-based 1000 and 1350; the R1 supplementary is
    /// forward 100M and varies by reference and position.
    #[rstest]
    // Supplementary right of the mate primary: it is the rightmost segment, so TLEN is negative.
    #[case::beyond_mate(0, 5_000, -3_651)]
    // Supplementary left of the mate primary: it is the leftmost segment, so TLEN is positive.
    #[case::before_mate(0, 500, 851)]
    // Coincident 5' ends: the two ends must differ in sign, so the +1 adjustment applies.
    #[case::coincident_five_prime(0, 1_350, 1)]
    // Different reference: the information is unavailable, so TLEN is 0 rather than the mate's.
    #[case::cross_reference(1, 5_000, 0)]
    fn test_supplemental_tlen_is_computed_not_copied(
        #[case] supp_ref_id: i32,
        #[case] supp_pos: usize,
        #[case] expected_tlen: i32,
    ) -> Result<()> {
        let r1 = create_mapped_record_on_ref(b"read1", FLAG_PAIRED | FLAG_READ1, 0, 1_000);
        let r2 = create_mapped_record_on_ref(b"read1", FLAG_PAIRED | FLAG_READ2, 0, 1_350);
        let r1_supp = create_mapped_record_on_ref(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY,
            supp_ref_id,
            supp_pos,
        );

        let mut template = Template::from_records(vec![r1, r2, r1_supp])?;
        template.fix_mate_info()?;

        assert_eq!(template.records()[2].template_length(), expected_tlen);

        // The primaries are unaffected by where the supplementary landed.
        assert_eq!(template.records()[0].template_length(), 351, "R1 primary TLEN");
        assert_eq!(template.records()[1].template_length(), -351, "R2 primary TLEN");

        Ok(())
    }

    /// `compute_insert_size_from_ends` is the one copy of the htsjdk formula — `zipper`'s
    /// supplementary fix-up and `commands::clip::compute_insert_size_raw` both route through
    /// it — so its contract is pinned directly against htsjdk
    /// `SamPairUtil.computeInsertSize`: 0 if either end is unmapped or the ends are on
    /// different references, otherwise `second5p - first5p + (second5p >= first5p ? 1 : -1)`.
    #[rstest]
    // Second end to the right: positive, with the +1 adjustment.
    #[case::second_end_right(0, false, 1_000, 0, false, 1_350, 351)]
    // Second end to the left: negative, with the -1 adjustment.
    #[case::second_end_left(0, false, 1_350, 0, false, 1_000, -351)]
    // Coincident 5' ends: `>=` selects +1, so the two ends of a pair still differ in sign.
    #[case::coincident_five_prime(0, false, 1_000, 0, false, 1_000, 1)]
    // One base apart in each direction, pinning the sign flip at the boundary.
    #[case::one_base_right(0, false, 1_000, 0, false, 1_001, 2)]
    #[case::one_base_left(0, false, 1_000, 0, false, 999, -2)]
    // Either end unmapped, or the ends on different references: no insert size.
    #[case::first_unmapped(0, true, 1_000, 0, false, 1_350, 0)]
    #[case::second_unmapped(0, false, 1_000, 0, true, 1_350, 0)]
    #[case::cross_reference(0, false, 1_000, 1, false, 1_350, 0)]
    fn test_compute_insert_size_from_ends_matches_htsjdk(
        #[case] first_ref_id: i32,
        #[case] first_unmapped: bool,
        #[case] first_five_prime: i64,
        #[case] second_ref_id: i32,
        #[case] second_unmapped: bool,
        #[case] second_five_prime: i64,
        #[case] expected_tlen: i32,
    ) {
        let first = InsertSizeEnd::new(first_ref_id, first_unmapped, first_five_prime);
        let second = InsertSizeEnd::new(second_ref_id, second_unmapped, second_five_prime);
        assert_eq!(compute_insert_size_from_ends(first, second), expected_tlen);
    }

    /// A 5' position past `i32::MAX` is only reachable from a malformed record.
    /// `InsertSizeEnd::new` saturates it so the subtraction cannot overflow; the pair of
    /// saturated ends then reads as coincident rather than wrapping to a bogus TLEN.
    #[test]
    fn test_insert_size_end_saturates_an_out_of_range_five_prime() {
        let huge = InsertSizeEnd::new(0, false, i64::from(i32::MAX) + 10);
        let at_max = InsertSizeEnd::new(0, false, i64::from(i32::MAX));
        assert_eq!(compute_insert_size_from_ends(huge, at_max), 1);
    }

    /// Parses a CIGAR string (e.g. `"35S86M30S"`) into encoded BAM ops for tests.
    ///
    /// Supports the operators used by the insert-size matrix below: `M`, `I`, `D`, `N`, `S`.
    fn cigar_string_to_ops(cigar: &str) -> Vec<u32> {
        use fgumi_raw_bam::testutil::encode_op;
        let mut ops = Vec::new();
        let mut len = 0usize;
        for ch in cigar.chars() {
            if let Some(digit) = ch.to_digit(10) {
                len = len * 10 + digit as usize;
            } else {
                let op_code = match ch {
                    'M' => 0,
                    'I' => 1,
                    'D' => 2,
                    'N' => 3,
                    'S' => 4,
                    other => panic!("unsupported CIGAR op '{other}' in test CIGAR '{cigar}'"),
                };
                ops.push(encode_op(op_code, len));
                len = 0;
            }
        }
        ops
    }

    /// Query-consuming length of a CIGAR (`M`/`I`/`S`/`=`/`X`), used to size SEQ/QUAL.
    fn cigar_query_len(ops: &[u32]) -> usize {
        ops.iter()
            .map(|&op| {
                let (op_code, op_len) = (op & 0xf, (op >> 4) as usize);
                match op_code {
                    0 | 1 | 4 | 7 | 8 => op_len,
                    _ => 0,
                }
            })
            .sum()
    }

    /// Builds a mapped primary record with a given 1-based POS and CIGAR on ref 0.
    ///
    /// SEQ/QUAL are sized to the CIGAR's query length so the record is self-consistent; the
    /// input TLEN is left 0 so [`Template::fix_mate_info`] recomputes it from scratch.
    fn build_mapped_for_insert_size(
        name: &[u8],
        flags: u16,
        pos_1based: i32,
        cigar: &str,
    ) -> RawRecord {
        let ops = cigar_string_to_ops(cigar);
        let query_len = cigar_query_len(&ops);
        let mut builder = RawSamBuilder::new();
        builder
            .read_name(name)
            .sequence(&vec![b'A'; query_len])
            .qualities(&vec![30u8; query_len])
            .flags(flags)
            .ref_id(0)
            .pos(pos_1based - 1)
            .mapq(60)
            .template_length(0)
            .cigar_ops(&ops);
        builder.build()
    }

    /// Pins `fix_mate_info`'s primary-pair TLEN against htsjdk across a broad matrix of insert
    /// sizes and orientations, exercising the full `insert_size_end` path from real CIGARs (the
    /// soft-clip / strand / 5'-end selection that plain `InsertSizeEnd::new` cases skip).
    ///
    /// **Oracle.** Every `expected_r1_tlen` / `expected_r2_tlen` was produced by htsjdk
    /// `SamPairUtil.setMateInfo` via `fgbio SetMateInformation` 4.1.0 on the identical record
    /// pair — the same code path fgbio `ZipperBams` uses and that `fgumi zipper` matches by
    /// design. fgumi must reproduce these exactly; a mismatch is a real divergence from
    /// fgbio/htsjdk parity, not a test to relax.
    ///
    /// **Relationship to samtools (issue #902).** For a proper FR pair htsjdk and
    /// `samtools fixmate` agree, and 30 of these cases do. They diverge only when the aligned
    /// 5' anchors are not in FR order: crossed-anchor / dovetail and RF pairs by ±2
    /// (`issue902_*`, `dovetail_*`, `rf_gap*`, `fr_overlap_r2at900`, `r2_left_fr`), and
    /// same-strand tandem pairs by ±1 (`ff_gap*`, `rr_gap*`). That divergence is a documented
    /// htsjdk-vs-samtools convention difference (SAM leaves TLEN unspecified for overlapping
    /// pairs); fgumi intentionally follows htsjdk. These cases therefore also lock in the #902
    /// behavior as intended: were fgumi to drift toward samtools, they would fail here.
    #[rstest]
    // --- Group A: canonical FR (r1 fwd left, r2 rev right), no clips, sweep insert size.
    #[case::fr_ins_gap400(1000, "100M", false, 1400, "100M", true, 500, -500)]
    #[case::fr_ins_gap300(1000, "100M", false, 1300, "100M", true, 400, -400)]
    #[case::fr_ins_gap200(1000, "100M", false, 1200, "100M", true, 300, -300)]
    #[case::fr_ins_gap150(1000, "100M", false, 1150, "100M", true, 250, -250)]
    #[case::fr_ins_gap100(1000, "100M", false, 1100, "100M", true, 200, -200)]
    #[case::fr_ins_gap50(1000, "100M", false, 1050, "100M", true, 150, -150)]
    #[case::fr_ins_gap25(1000, "100M", false, 1025, "100M", true, 125, -125)]
    #[case::fr_ins_gap10(1000, "100M", false, 1010, "100M", true, 110, -110)]
    #[case::fr_ins_gap5(1000, "100M", false, 1005, "100M", true, 105, -105)]
    #[case::fr_ins_gap1(1000, "100M", false, 1001, "100M", true, 101, -101)]
    #[case::fr_ins_gap0(1000, "100M", false, 1000, "100M", true, 100, -100)]
    #[case::fr_overlap_r2at1080(1000, "100M", false, 1080, "100M", true, 180, -180)]
    #[case::fr_overlap_r2at1050(1000, "100M", false, 1050, "100M", true, 150, -150)]
    #[case::fr_overlap_r2at1000(1000, "100M", false, 1000, "100M", true, 100, -100)]
    #[case::fr_overlap_r2at980(1000, "100M", false, 980, "100M", true, 80, -80)]
    #[case::fr_overlap_r2at950(1000, "100M", false, 950, "100M", true, 50, -50)]
    // Forward 5' right of reverse 5' -> anchors crossed even at "FR" flags; ±2 vs samtools.
    #[case::fr_overlap_r2at900(1000, "100M", false, 900, "100M", true, -2, 2)]
    // --- Group B: FR with soft-clips (5', 3', both) at a fixed short insert.
    #[case::fr_clip5_fwd(1000, "20S80M", false, 1060, "100M", true, 160, -160)]
    #[case::fr_clip3_fwd(1000, "80M20S", false, 1060, "100M", true, 160, -160)]
    #[case::fr_clip_both_fwd(1000, "10S80M10S", false, 1060, "100M", true, 160, -160)]
    #[case::fr_clip5_rev(1000, "100M", false, 1060, "20S80M", true, 140, -140)]
    #[case::fr_clip3_rev(1000, "100M", false, 1060, "80M20S", true, 140, -140)]
    #[case::fr_clip_both_both(1000, "10S80M10S", false, 1060, "10S80M10S", true, 140, -140)]
    // --- Group C: the #902 dovetail family (both mates 5'-soft-clipped, anchors crossed).
    #[case::issue902_exact(1000, "35S86M30S", true, 1100, "21S51M79S", false, 16, -16)]
    #[case::issue902_cross1(1000, "35S86M30S", true, 1085, "21S51M79S", false, 1, -1)]
    #[case::issue902_cross2(1000, "35S86M30S", true, 1084, "21S51M79S", false, -2, 2)]
    #[case::issue902_cross3(1000, "35S86M30S", true, 1090, "21S51M79S", false, 6, -6)]
    #[case::dovetail_small_a(1000, "3S6M2S", true, 1018, "2S5M3S", false, 14, -14)]
    #[case::dovetail_small_b(1000, "3S6M2S", true, 1016, "2S5M3S", false, 12, -12)]
    // --- Group D: RF (outie): r1 reverse left, r2 forward right.
    #[case::rf_gap200(1000, "100M", true, 1200, "100M", false, 102, -102)]
    #[case::rf_gap100(1000, "100M", true, 1100, "100M", false, 2, -2)]
    #[case::rf_gap50(1000, "100M", true, 1050, "100M", false, -50, 50)]
    #[case::rf_gap10(1000, "100M", true, 1010, "100M", false, -90, 90)]
    // --- Group E: tandem (same strand) FF and RR, sweep separation.
    #[case::ff_gap300(1000, "100M", false, 1300, "100M", false, 301, -301)]
    #[case::ff_gap100(1000, "100M", false, 1100, "100M", false, 101, -101)]
    #[case::ff_gap50(1000, "100M", false, 1050, "100M", false, 51, -51)]
    #[case::ff_gap10(1000, "100M", false, 1010, "100M", false, 11, -11)]
    #[case::ff_gap1(1000, "100M", false, 1001, "100M", false, 2, -2)]
    #[case::ff_gap0(1000, "100M", false, 1000, "100M", false, 1, -1)]
    #[case::rr_gap300(1000, "100M", true, 1300, "100M", true, 301, -301)]
    #[case::rr_gap100(1000, "100M", true, 1100, "100M", true, 101, -101)]
    #[case::rr_gap50(1000, "100M", true, 1050, "100M", true, 51, -51)]
    #[case::rr_gap10(1000, "100M", true, 1010, "100M", true, 11, -11)]
    #[case::rr_gap1(1000, "100M", true, 1001, "100M", true, 2, -2)]
    #[case::rr_gap0(1000, "100M", true, 1000, "100M", true, 1, -1)]
    // --- Group F: edge cases.
    #[case::coincident_5p_fr(1000, "100M", false, 901, "100M", true, 1, -1)]
    #[case::r2_left_fr(1000, "100M", false, 800, "100M", true, -102, 102)]
    #[case::unequal_len_fr(1000, "150M", false, 1060, "60M", true, 120, -120)]
    #[case::with_indels_fr(1000, "50M5I45M", false, 1060, "40M5D60M", true, 165, -165)]
    #[case::large_insert_fr(1000, "100M", false, 1900, "100M", true, 1000, -1000)]
    fn test_fix_mate_info_tlen_matches_htsjdk_across_orientations(
        #[case] r1_pos: i32,
        #[case] r1_cigar: &str,
        #[case] r1_rev: bool,
        #[case] r2_pos: i32,
        #[case] r2_cigar: &str,
        #[case] r2_rev: bool,
        #[case] expected_r1_tlen: i32,
        #[case] expected_r2_tlen: i32,
    ) -> Result<()> {
        let r1_flags = FLAG_PAIRED
            | FLAG_READ1
            | if r1_rev { FLAG_REVERSE } else { 0 }
            | if r2_rev { FLAG_MATE_REVERSE } else { 0 };
        let r2_flags = FLAG_PAIRED
            | FLAG_READ2
            | if r2_rev { FLAG_REVERSE } else { 0 }
            | if r1_rev { FLAG_MATE_REVERSE } else { 0 };

        let r1 = build_mapped_for_insert_size(b"pair", r1_flags, r1_pos, r1_cigar);
        let r2 = build_mapped_for_insert_size(b"pair", r2_flags, r2_pos, r2_cigar);

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        assert_eq!(
            template.records()[0].template_length(),
            expected_r1_tlen,
            "R1 TLEN mismatch vs htsjdk",
        );
        assert_eq!(
            template.records()[1].template_length(),
            expected_r2_tlen,
            "R2 TLEN mismatch vs htsjdk",
        );
        Ok(())
    }

    /// Tests that `fix_mate_info` recalculates TLEN for supplementaries based on primary positions
    #[test]
    fn test_fix_mate_info_tlen_recalculated() -> Result<()> {
        let r1 = create_mapped_record_with_tlen(b"read1", FLAG_PAIRED | FLAG_READ1, 100, 30, 0);
        let r2 = create_mapped_record_with_tlen(b"read1", FLAG_PAIRED | FLAG_READ2, 200, 40, 0);
        let r1_supp = create_mapped_record_with_tlen(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY,
            300,
            20,
            999,
        );

        let mut template = Template::from_records(vec![r1, r2, r1_supp])?;
        template.fix_mate_info()?;

        // The stale TLEN of 999 is discarded and recomputed: the supplementary (pos=300) lies
        // right of its mate primary R2 (pos=200), giving 200 - 300 - 1 = -101.
        assert_eq!(
            template.records()[2].template_length(),
            -101,
            "R1 supplementary TLEN should be recalculated from positions"
        );

        Ok(())
    }

    /// Tests that `fix_mate_info` doesn't affect supplementaries when mate primary is missing
    #[test]
    fn test_fix_mate_info_no_mate_primary() -> Result<()> {
        let r1 = create_mapped_record_with_tlen(b"read1", FLAG_PAIRED | FLAG_READ1, 100, 30, 200);
        let r1_supp = create_mapped_record_with_tlen(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY,
            300,
            20,
            777,
        );

        let mut template = Template::from_records(vec![r1, r1_supp])?;
        template.fix_mate_info()?;

        // No R2 primary, so R1 supplementary TLEN should remain unchanged
        assert_eq!(
            template.records()[1].template_length(),
            777,
            "R1 supplementary TLEN should be unchanged without R2 primary"
        );

        Ok(())
    }

    /// Tests record ordering in Template matches fgbio's ordering.
    /// Order should be: R1, R2, `r1_supps`, `r2_supps`, `r1_secondaries`, `r2_secondaries`
    #[test]
    fn test_template_record_ordering() -> Result<()> {
        let r1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1);
        let r2 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2);
        let r1_supp1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY);
        let r1_supp2 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY);
        let r2_supp = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2 | FLAG_SUPPLEMENTARY);
        let r1_sec = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SECONDARY);
        let r2_sec1 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2 | FLAG_SECONDARY);
        let r2_sec2 = create_test_raw(b"read1", FLAG_PAIRED | FLAG_READ2 | FLAG_SECONDARY);

        // Pass in scrambled order; from_records sorts into canonical order
        let template = Template::from_records(vec![
            r2_sec1, r1_supp2, r1, r2_supp, r1_sec, r2, r2_sec2, r1_supp1,
        ])?;

        // Verify index ranges
        assert_eq!(template.r1, Some((0, 1)), "R1 should be at index 0");
        assert_eq!(template.r2, Some((1, 2)), "R2 should be at index 1");
        assert_eq!(template.r1_supplementals, Some((2, 4)), "R1 supps should be at indices 2-3");
        assert_eq!(template.r2_supplementals, Some((4, 5)), "R2 supps should be at index 4");
        assert_eq!(template.r1_secondaries, Some((5, 6)), "R1 secs should be at index 5");
        assert_eq!(template.r2_secondaries, Some((6, 8)), "R2 secs should be at indices 6-7");

        // Verify record count
        assert_eq!(template.read_count(), 8);

        // Verify flags match expected ordering
        let recs = template.records();
        assert!(recs[0].is_first_segment() && !recs[0].is_supplementary(), "R1 primary");
        assert!(recs[1].is_last_segment() && !recs[1].is_supplementary(), "R2 primary");
        assert!(recs[2].is_first_segment() && recs[2].is_supplementary(), "R1 supp[0]");
        assert!(recs[3].is_first_segment() && recs[3].is_supplementary(), "R1 supp[1]");
        assert!(recs[4].is_last_segment() && recs[4].is_supplementary(), "R2 supp");
        assert!(recs[5].is_first_segment() && recs[5].is_secondary(), "R1 sec");
        assert!(recs[6].is_last_segment() && recs[6].is_secondary(), "R2 sec[0]");
        assert!(recs[7].is_last_segment() && recs[7].is_secondary(), "R2 sec[1]");

        Ok(())
    }

    /// Tests that records within supplementary/secondary groups are in reverse input order.
    /// This matches fgbio's behavior which uses Scala List prepend (r :: list).
    #[test]
    fn test_record_ordering_within_groups_is_reversed() -> Result<()> {
        let r1 = create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ1, 100, 30);
        let r2 = create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ2, 200, 30);
        // R1 supplementaries input order: pos 1000, 2000, 3000
        let r1_supp1 =
            create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY, 1000, 20);
        let r1_supp2 =
            create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY, 2000, 20);
        let r1_supp3 =
            create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY, 3000, 20);
        // R2 supplementaries input order: pos 4000, 5000
        let r2_supp1 =
            create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ2 | FLAG_SUPPLEMENTARY, 4000, 20);
        let r2_supp2 =
            create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ2 | FLAG_SUPPLEMENTARY, 5000, 20);
        // R1 secondaries input order: pos 6000, 7000
        let r1_sec1 =
            create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SECONDARY, 6000, 10);
        let r1_sec2 =
            create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ1 | FLAG_SECONDARY, 7000, 10);

        let template = Template::from_records(vec![
            r1, r2, r1_supp1, r1_supp2, r1_supp3, r2_supp1, r2_supp2, r1_sec1, r1_sec2,
        ])?;

        let recs = template.records();
        // Primaries first
        assert_eq!(recs[0].pos() + 1, 100, "R1 primary");
        assert_eq!(recs[1].pos() + 1, 200, "R2 primary");

        // R1 supplementaries reversed: 3000, 2000, 1000
        assert_eq!(recs[2].pos() + 1, 3000, "R1 supp in reverse order");
        assert_eq!(recs[3].pos() + 1, 2000, "R1 supp in reverse order");
        assert_eq!(recs[4].pos() + 1, 1000, "R1 supp in reverse order");

        // R2 supplementaries reversed: 5000, 4000
        assert_eq!(recs[5].pos() + 1, 5000, "R2 supp in reverse order");
        assert_eq!(recs[6].pos() + 1, 4000, "R2 supp in reverse order");

        // R1 secondaries reversed: 7000, 6000
        assert_eq!(recs[7].pos() + 1, 7000, "R1 sec in reverse order");
        assert_eq!(recs[8].pos() + 1, 6000, "R1 sec in reverse order");

        Ok(())
    }

    /// Helper to create a mapped record with specific flags including reverse strand.
    /// Delegates to the raw helper.
    fn create_mapped_record_with_flags(
        name: &[u8],
        flags: u16,
        pos: usize,
        mapq: u8,
        tlen: i32,
        mate_ref_id: Option<usize>,
        mate_pos: Option<usize>,
    ) -> RawRecord {
        create_mapped_raw_with_flags(name, flags, pos, mapq, tlen, mate_ref_id, mate_pos)
    }

    /// Tests that `fix_mate_info` sets mate info on R1 supplementary alignments correctly.
    /// The mate is R2 primary, so supplementary should get R2's info.
    #[test]
    fn test_fix_mate_info_sets_full_mate_info_on_r1_supplementals() -> Result<()> {
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ1)
            .ref_id(0)
            .pos(99)
            .mapq(30)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .template_length(200)
            .mate_ref_id(0)
            .mate_pos(199)
            .add_int_tag(SamTag::AS, 100);
        let r1 = b.build();

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE)
            .ref_id(0)
            .pos(199)
            .mapq(40)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .template_length(-200)
            .mate_ref_id(0)
            .mate_pos(99)
            .add_int_tag(SamTag::AS, 150);
        let r2 = b.build();

        // R1 supp has wrong mate info (will be corrected by fix_mate_info)
        let r1_supp = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY | FLAG_MATE_REVERSE,
            500,
            25,
            0,
            Some(0),
            Some(500),
        );

        let mut template = Template::from_records(vec![r1, r2, r1_supp])?;
        template.fix_mate_info()?;

        let supp = &template.records()[2];

        // Mate position should be R2's position (200 = 0-based 199 + 1)
        assert_eq!(supp.mate_pos() + 1, 200, "R1 supp should have mate pos from R2");
        // Mate ref should be 0 (R2's reference)
        assert_eq!(supp.mate_ref_id(), 0, "R1 supp should have mate ref from R2");
        // Mate reverse should be set (R2 is reverse)
        assert!(supp.is_mate_reverse(), "R1 supp should have mate_reverse since R2 is reverse");
        // Mate unmapped should NOT be set
        assert!(!supp.is_mate_unmapped(), "R1 supp should NOT have mate_unmapped");
        // TLEN is computed against R2 (200..299 reverse, 5' = 299), not copied from it: the
        // supplementary (500..599 forward, 5' = 500) is rightmost, so 299 - 500 - 1 = -202.
        assert_eq!(supp.template_length(), -202, "R1 supp TLEN computed against R2");
        // MQ tag should be R2's mapq (40)
        assert_eq!(supp.tags().find_int(SamTag::MQ), Some(40), "R1 supp MQ should be R2's mapq");
        // MC tag should be present
        assert!(supp.tags().find_string(SamTag::MC).is_some(), "R1 supp should have MC tag");
        // ms tag should be R2's AS value (150)
        assert_eq!(supp.tags().find_int(SamTag::MS), Some(150), "R1 supp ms should be R2's AS");

        Ok(())
    }

    /// Tests that `fix_mate_info` sets mate info on R2 supplementary alignments correctly.
    /// The mate is R1 primary, so supplementary should get R1's info.
    #[test]
    fn test_fix_mate_info_sets_full_mate_info_on_r2_supplementals() -> Result<()> {
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ1)
            .ref_id(0)
            .pos(99)
            .mapq(35)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .template_length(300)
            .mate_ref_id(0)
            .mate_pos(199)
            .add_int_tag(SamTag::AS, 120);
        let r1 = b.build();

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2)
            .ref_id(0)
            .pos(199)
            .mapq(45)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .template_length(-300)
            .mate_ref_id(0)
            .mate_pos(99)
            .add_int_tag(SamTag::AS, 180);
        let r2 = b.build();

        let r2_supp = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ2 | FLAG_SUPPLEMENTARY,
            600,
            20,
            0,
            Some(0),
            Some(600),
        );

        let mut template = Template::from_records(vec![r1, r2, r2_supp])?;
        template.fix_mate_info()?;

        let supp = &template.records()[2];

        // Mate position should be R1's position (100)
        assert_eq!(supp.mate_pos() + 1, 100, "R2 supp should have mate pos from R1");
        // Mate reverse should NOT be set (R1 is forward)
        assert!(
            !supp.is_mate_reverse(),
            "R2 supp should NOT have mate_reverse since R1 is forward"
        );
        // TLEN is computed against R1 (forward, 5' = 100), not copied from it: the supplementary
        // (600..699 forward, 5' = 600) is rightmost, so 100 - 600 - 1 = -501.
        assert_eq!(supp.template_length(), -501, "R2 supp TLEN computed against R1");
        // MQ tag should be R1's mapq (35)
        assert_eq!(supp.tags().find_int(SamTag::MQ), Some(35), "R2 supp MQ should be R1's mapq");
        // MC tag should be present
        assert!(supp.tags().find_string(SamTag::MC).is_some(), "R2 supp should have MC tag");
        // ms tag should be R1's AS value (120)
        assert_eq!(supp.tags().find_int(SamTag::MS), Some(120), "R2 supp ms should be R1's AS");

        Ok(())
    }

    /// Tests that `fix_mate_info` correctly handles unmapped mate.
    /// When mate is unmapped, `mate_unmapped` flag should be set and MC tag should not be set.
    #[test]
    fn test_fix_mate_info_supplemental_with_unmapped_mate() -> Result<()> {
        // R1 primary knows its mate is unmapped
        let r1 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_UNMAPPED,
            100,
            30,
            0,
            Some(0),
            Some(100),
        );

        // R2 is unmapped (no CIGAR, placed at R1's position)
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED)
            .ref_id(0)
            .pos(99)
            .mapq(0)
            .template_length(0)
            .mate_ref_id(0)
            .mate_pos(99);
        let r2 = b.build();

        // R1 supp originally has incorrect MATE_REVERSE and TLEN
        let r1_supp = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY | FLAG_MATE_REVERSE,
            500,
            25,
            999,
            Some(0),
            Some(500),
        );

        let mut template = Template::from_records(vec![r1, r2, r1_supp])?;
        template.fix_mate_info()?;

        let supp = &template.records()[2];

        assert!(supp.is_mate_unmapped(), "R1 supp should have mate_unmapped since R2 is unmapped");
        assert!(
            !supp.is_mate_reverse(),
            "R1 supp should NOT have mate_reverse when R2 is unmapped"
        );
        assert!(supp.tags().find_string(SamTag::MC).is_none(), "R1 supp should NOT have MC tag");
        assert_eq!(supp.template_length(), 0, "TLEN should be 0 when mate is unmapped");

        Ok(())
    }

    /// Tests that `fix_mate_info` correctly clears `mate_reverse` flag when mate is on forward strand.
    #[test]
    fn test_fix_mate_info_clears_incorrect_mate_reverse_flag() -> Result<()> {
        let r1 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1,
            100,
            30,
            200,
            Some(0),
            Some(200),
        );
        let r2 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ2, // no FLAG_REVERSE
            200,
            40,
            -200,
            Some(0),
            Some(100),
        );
        // R1 supp incorrectly has MATE_REVERSE
        let r1_supp = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY | FLAG_MATE_REVERSE,
            500,
            25,
            0,
            Some(0),
            Some(500),
        );

        let mut template = Template::from_records(vec![r1, r2, r1_supp])?;

        // Before fix, supplementary has MATE_REVERSE set incorrectly
        assert!(
            template.records()[2].is_mate_reverse(),
            "Before fix: supp incorrectly has mate_reverse"
        );

        template.fix_mate_info()?;

        // After fix, MATE_REVERSE should be cleared since R2 is forward
        assert!(
            !template.records()[2].is_mate_reverse(),
            "After fix: supp should NOT have mate_reverse"
        );

        Ok(())
    }

    /// Tests that `fix_mate_info` handles multiple supplementary alignments.
    #[test]
    fn test_fix_mate_info_multiple_supplementals() -> Result<()> {
        let r1 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1,
            100,
            30,
            400,
            Some(0),
            Some(300),
        );

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE)
            .ref_id(0)
            .pos(299)
            .mapq(50)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .template_length(-400)
            .mate_ref_id(0)
            .mate_pos(99)
            .add_int_tag(SamTag::AS, 200);
        let r2 = b.build();

        let r1_supp1 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY,
            500,
            20,
            0,
            Some(0),
            Some(500),
        );
        let r1_supp2 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_SUPPLEMENTARY,
            700,
            15,
            0,
            Some(0),
            Some(700),
        );

        let mut template = Template::from_records(vec![r1, r2, r1_supp1, r1_supp2])?;
        template.fix_mate_info()?;

        // Mate info is shared by both supplementaries; TLEN is not, since each is computed from
        // its own alignment against R2 (300..399 reverse, 5' = 399).
        for i in 2..=3 {
            let supp = &template.records()[i];
            assert_eq!(supp.mate_pos() + 1, 300, "Supp {i} should have mate pos 300");
            assert!(supp.is_mate_reverse(), "Supp {i} should have mate_reverse");
        }

        // Supplementaries are stored in reverse order: [2] is the one at 700, [3] at 500.
        assert_eq!(template.records()[2].template_length(), -302, "supp@700: 399 - 700 - 1");
        assert_eq!(template.records()[3].template_length(), -102, "supp@500: 399 - 500 - 1");

        Ok(())
    }

    // ============================================================================
    // Tests for setMateInfo (both mapped case) - ported from htsjdk
    // ============================================================================

    /// Test `fix_mate_info` correctly sets TLEN for normal innie pair
    #[test]
    fn test_fix_mate_info_sets_tlen_normal_innie() -> Result<()> {
        // R1: pos=1, 50M, forward; R2: pos=500, 100M, reverse
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 50])
            .qualities(&[30u8; 50])
            .flags(raw_flags::PAIRED | raw_flags::FIRST_SEGMENT)
            .ref_id(0)
            .pos(0)
            .mapq(30)
            .cigar_ops(&[50u32 << 4]);
        let r1 = b.build();

        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(raw_flags::PAIRED | raw_flags::LAST_SEGMENT | raw_flags::REVERSE)
            .ref_id(0)
            .pos(499)
            .mapq(30)
            .cigar_ops(&[100u32 << 4]);
        let r2 = b.build();

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        // R1 5' = 1 (forward start), R2 5' = 599 (reverse end = 500+100-1)
        // insert_size = 599 - 1 + 1 = 599
        assert_eq!(template.records()[0].template_length(), 599, "R1 TLEN");
        assert_eq!(template.records()[1].template_length(), -599, "R2 TLEN");

        Ok(())
    }

    /// Test `fix_mate_info` correctly sets mate CIGAR (MC tag)
    #[test]
    fn test_fix_mate_info_sets_mate_cigar() -> Result<()> {
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 50])
            .qualities(&[30u8; 50])
            .flags(raw_flags::PAIRED | raw_flags::FIRST_SEGMENT)
            .ref_id(0)
            .pos(0)
            .mapq(30)
            .cigar_ops(&[50u32 << 4]); // 50M
        let r1 = b.build();

        // R2 CIGAR: 25M5I20M
        let cigar = vec![25u32 << 4, (5u32 << 4) | 1, 20u32 << 4];
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 50])
            .qualities(&[30u8; 50])
            .flags(raw_flags::PAIRED | raw_flags::LAST_SEGMENT | raw_flags::REVERSE)
            .ref_id(0)
            .pos(499)
            .mapq(30)
            .cigar_ops(&cigar);
        let r2 = b.build();

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        // R1's MC should be R2's CIGAR (25M5I20M)
        let r1_mc = template.records()[0].tags().find_string(SamTag::MC);
        assert!(r1_mc.is_some(), "R1 should have MC tag");
        assert_eq!(r1_mc.unwrap(), b"25M5I20M", "R1 MC should be R2's CIGAR");

        // R2's MC should be R1's CIGAR (50M)
        let r2_mc = template.records()[1].tags().find_string(SamTag::MC);
        assert!(r2_mc.is_some(), "R2 should have MC tag");
        assert_eq!(r2_mc.unwrap(), b"50M", "R2 MC should be R1's CIGAR");

        Ok(())
    }

    /// Test `fix_mate_info` correctly handles both unmapped case
    #[test]
    fn test_fix_mate_info_both_unmapped() -> Result<()> {
        // R1: unmapped, placed at ref 0, has MQ tag
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(b"ACGT")
            .qualities(&[30u8; 4])
            .flags(FLAG_PAIRED | FLAG_READ1 | FLAG_UNMAPPED)
            .ref_id(0)
            .pos(0)
            .mapq(0)
            .add_int_tag(SamTag::MQ, 30);
        let r1 = b.build();

        // R2: unmapped, placed at ref 0, has MC tag
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(b"ACGT")
            .qualities(&[30u8; 4])
            .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED)
            .ref_id(0)
            .pos(0)
            .mapq(0)
            .add_string_tag(SamTag::MC, b"100M");
        let r2 = b.build();

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        // Both should have ref_id = -1 (unmapped)
        assert_eq!(template.records()[0].ref_id(), -1, "R1 ref should be cleared");
        assert_eq!(template.records()[1].ref_id(), -1, "R2 ref should be cleared");

        // Both should have mate_unmapped flag set
        assert!(template.records()[0].is_mate_unmapped(), "R1 mate_unmapped");
        assert!(template.records()[1].is_mate_unmapped(), "R2 mate_unmapped");

        // MQ and MC tags should be removed
        assert!(
            template.records()[0].tags().find_int(SamTag::MQ).is_none(),
            "R1 MQ should be removed"
        );
        assert!(
            template.records()[1].tags().find_string(SamTag::MC).is_none(),
            "R2 MC should be removed"
        );

        // TLEN should be 0
        assert_eq!(template.records()[0].template_length(), 0, "R1 TLEN should be 0");
        assert_eq!(template.records()[1].template_length(), 0, "R2 TLEN should be 0");

        Ok(())
    }

    /// Test `fix_mate_info` correctly handles one mapped, one unmapped case
    #[test]
    fn test_fix_mate_info_one_unmapped() -> Result<()> {
        // R1 is mapped
        let r1 = create_mapped_record(b"read1", FLAG_PAIRED | FLAG_READ1, 100, 30);

        // R2 is unmapped (no CIGAR, placed at some position)
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(b"ACGT")
            .qualities(&[30u8; 4])
            .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED)
            .mapq(0);
        let r2 = b.build();

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;

        // Unmapped R2 should be placed at R1's ref_id (0) and position (100, i.e. 0-based 99)
        assert_eq!(template.records()[1].ref_id(), 0, "R2 should be placed at R1's reference");
        assert_eq!(template.records()[1].pos() + 1, 100, "R2 should be placed at R1's position");

        // R1 (mapped) should NOT have MQ tag (mate is unmapped)
        assert!(
            template.records()[0].tags().find_int(SamTag::MQ).is_none(),
            "R1 should NOT have MQ"
        );

        // R2 (unmapped) SHOULD have MQ tag (mate is mapped)
        assert!(template.records()[1].tags().find_int(SamTag::MQ).is_some(), "R2 should have MQ");

        // R1 should have mate_unmapped flag set
        assert!(template.records()[0].is_mate_unmapped(), "R1 mate_unmapped should be set");

        // R2 should NOT have mate_unmapped flag set (R1 is mapped)
        assert!(!template.records()[1].is_mate_unmapped(), "R2 mate_unmapped should NOT be set");

        // TLEN should be 0 for both
        assert_eq!(template.records()[0].template_length(), 0, "R1 TLEN");
        assert_eq!(template.records()[1].template_length(), 0, "R2 TLEN");

        // MC tag: R1 should not have it (mate unmapped), R2 should have it (mate mapped)
        assert!(template.records()[0].tags().find_string(SamTag::MC).is_none(), "R1 NOT have MC");
        assert!(
            template.records()[1].tags().find_string(SamTag::MC).is_some(),
            "R2 should have MC"
        );

        Ok(())
    }

    // ==================== pair_orientation tests ====================

    /// Ports htsjdk 5.0.0 `SamPairUtilTest.testGetPairOrientation` verbatim: its 16-vector data
    /// provider, run through the same flow (populate mate info first, then classify).
    ///
    /// Each case gives `(read1Start, read1Length, read1Reverse, read2Start, read2Length,
    /// read2Reverse)` and the expected orientation. htsjdk builds both reads, calls
    /// `SamPairUtil.setMateInfo(rec1, rec2, true)`, then asserts `getPairOrientation` on each
    /// end; here `fix_mate_info` is the `setMateInfo` equivalent (it populates mate positions,
    /// mate-strand flags, and TLEN), so the reads are built with only their own strand set.
    /// `Template::pair_orientation` is pair-level, so htsjdk's per-end assertions become one
    /// assertion here, and the records are also classified in the swapped order. Case labels are
    /// htsjdk's own test names.
    ///
    /// `dovetail_5_prime_tie` (htsjdk#1771) puts both 5' ends at 100 (forward R1 @ 100, reverse
    /// R2 ending at 100) and is FR, pinning the inclusive `<=`.
    #[rstest]
    #[case::normal_innie(1, 100, false, 500, 100, true, PairOrientation::FR)]
    #[case::overlapping_innie(1, 100, false, 50, 100, true, PairOrientation::FR)]
    #[case::second_end_enclosed_innie(1, 100, false, 50, 50, true, PairOrientation::FR)]
    #[case::first_end_enclosed_innie(1, 50, false, 1, 100, true, PairOrientation::FR)]
    #[case::completely_overlapping_innie(1, 100, false, 1, 100, true, PairOrientation::FR)]
    #[case::normal_outie(1, 100, true, 500, 100, false, PairOrientation::RF)]
    #[case::nojump_outie(1, 100, true, 101, 100, false, PairOrientation::RF)]
    #[case::forward_tandem(1, 100, true, 500, 100, true, PairOrientation::Tandem)]
    #[case::reverse_tandem(1, 100, false, 500, 100, false, PairOrientation::Tandem)]
    #[case::overlapping_forward_tandem(1, 100, true, 50, 100, true, PairOrientation::Tandem)]
    #[case::overlapping_reverse_tandem(1, 100, false, 50, 100, false, PairOrientation::Tandem)]
    #[case::second_end_enclosed_forward_tandem(1, 100, true, 50, 50, true, PairOrientation::Tandem)]
    #[case::second_end_enclosed_reverse_tandem(
        1,
        100,
        false,
        50,
        50,
        false,
        PairOrientation::Tandem
    )]
    #[case::first_end_enclosed_forward_tandem(1, 50, true, 1, 100, true, PairOrientation::Tandem)]
    #[case::first_end_enclosed_reverse_tandem(1, 50, false, 1, 100, false, PairOrientation::Tandem)]
    #[case::dovetail_5_prime_tie(100, 100, false, 1, 100, true, PairOrientation::FR)]
    fn test_get_pair_orientation_matches_htsjdk(
        #[case] r1_start: i32,
        #[case] r1_length: usize,
        #[case] r1_reverse: bool,
        #[case] r2_start: i32,
        #[case] r2_length: usize,
        #[case] r2_reverse: bool,
        #[case] expected: PairOrientation,
    ) -> Result<()> {
        let r1 = build_mapped_for_insert_size(
            b"pair",
            FLAG_PAIRED | FLAG_READ1 | if r1_reverse { FLAG_REVERSE } else { 0 },
            r1_start,
            &format!("{r1_length}M"),
        );
        let r2 = build_mapped_for_insert_size(
            b"pair",
            FLAG_PAIRED | FLAG_READ2 | if r2_reverse { FLAG_REVERSE } else { 0 },
            r2_start,
            &format!("{r2_length}M"),
        );

        let mut template = Template::from_records(vec![r1, r2])?;
        template.fix_mate_info()?;
        assert_eq!(template.pair_orientation(), Some(expected), "(r1, r2)");
        assert_eq!(
            fgumi_raw_bam::pair_orientation_raw(
                template.records()[1].as_ref(),
                template.records()[0].as_ref()
            ),
            Some(expected),
            "(r2, r1)"
        );
        Ok(())
    }

    /// A mapped reverse read with no reference-consuming CIGAR ops (`100S`) at its forward
    /// mate's start is RF: htsjdk `getAlignmentEnd` is `start + referenceLength - 1`, which is
    /// `start - 1` for a zero span, so the pair compares `100 <= 99`.
    #[test]
    fn test_pair_orientation_zero_reference_span_reverse_read_is_rf() -> Result<()> {
        let fwd = build_mapped_for_insert_size(b"pair", FLAG_PAIRED | FLAG_READ1, 100, "100M");
        let rev = build_mapped_for_insert_size(
            b"pair",
            FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE,
            100,
            "100S",
        );
        let template = Template::from_records(vec![fwd, rev])?;
        assert_eq!(template.pair_orientation(), Some(PairOrientation::RF));
        Ok(())
    }

    /// The fgbio#1190 dovetail with no `MC` tag and `TLEN` 0 on both records (as bwa writes when
    /// the 5' ends coincide): forward `100M` at 50 (50-149) and reverse `50S50M` at 1 (aligned
    /// 1-50). The 5' ends coincide at 50, so the pair is FR whichever record is R1. The old
    /// R1-only, `TLEN`-based classification called it RF when the forward read was R1.
    #[rstest]
    #[case::forward_is_r1(true)]
    #[case::reverse_is_r1(false)]
    fn test_pair_orientation_mc_less_coincident_five_prime_dovetail(
        #[case] forward_is_r1: bool,
    ) -> Result<()> {
        let (fwd_read, rev_read) =
            if forward_is_r1 { (FLAG_READ1, FLAG_READ2) } else { (FLAG_READ2, FLAG_READ1) };
        let mut fwd = build_mapped_for_insert_size(
            b"pair",
            FLAG_PAIRED | fwd_read | FLAG_MATE_REVERSE,
            50,
            "100M",
        );
        fwd.set_mate_ref_id(0);
        fwd.set_mate_pos(0);
        let mut rev = build_mapped_for_insert_size(
            b"pair",
            FLAG_PAIRED | rev_read | FLAG_REVERSE,
            1,
            "50S50M",
        );
        rev.set_mate_ref_id(0);
        rev.set_mate_pos(49);
        let template = Template::from_records(vec![fwd, rev])?;
        assert_eq!(fgumi_raw_bam::template_length(template.records()[0].as_ref()), 0);
        assert_eq!(template.pair_orientation(), Some(PairOrientation::FR));
        Ok(())
    }

    /// R1's mate fields are stale: they put R2 far downstream (an FR-looking `TLEN` and mate
    /// position), but R2's actual alignment is upstream of R1, so the pair is RF. The answer
    /// follows the records' own alignments.
    #[test]
    fn test_pair_orientation_ignores_stale_mate_fields() -> Result<()> {
        // R1: forward at 300 with mate fields claiming a reverse mate at 500, TLEN +300.
        let r1 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_REVERSE,
            300,
            30,
            300,
            Some(0),
            Some(500),
        );
        // R2: reverse at 100 (100-199), so the forward start 300 is past its end.
        let r2 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE,
            100,
            30,
            -300,
            Some(0),
            Some(300),
        );
        let template = Template::from_records(vec![r1, r2])?;
        assert_eq!(template.pair_orientation(), Some(PairOrientation::RF));
        Ok(())
    }

    /// Test `pair_orientation` returns None when R1 is missing
    #[test]
    fn test_pair_orientation_no_r1() -> Result<()> {
        let r2 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE,
            100,
            30,
            0,
            Some(0),
            Some(100),
        );

        let template = Template::from_records(vec![r2])?;
        assert_eq!(template.pair_orientation(), None);
        Ok(())
    }

    /// Test `pair_orientation` returns None when R2 is missing
    #[test]
    fn test_pair_orientation_no_r2() -> Result<()> {
        let r1 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1,
            100,
            30,
            0,
            Some(0),
            Some(100),
        );

        let template = Template::from_records(vec![r1])?;
        assert_eq!(template.pair_orientation(), None);
        Ok(())
    }

    /// Test `pair_orientation` returns None when R1 is unmapped
    #[test]
    fn test_pair_orientation_r1_unmapped() -> Result<()> {
        let r1 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_UNMAPPED,
            100,
            30,
            0,
            Some(0),
            Some(100),
        );
        let r2 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ2,
            100,
            30,
            0,
            Some(0),
            Some(100),
        );

        let template = Template::from_records(vec![r1, r2])?;
        assert_eq!(template.pair_orientation(), None);
        Ok(())
    }

    /// Test `pair_orientation` returns None when R2 is unmapped
    #[test]
    fn test_pair_orientation_r2_unmapped() -> Result<()> {
        let r1 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1,
            100,
            30,
            0,
            Some(0),
            Some(100),
        );
        let r2 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ2 | FLAG_UNMAPPED,
            100,
            30,
            0,
            Some(0),
            Some(100),
        );

        let template = Template::from_records(vec![r1, r2])?;
        assert_eq!(template.pair_orientation(), None);
        Ok(())
    }

    /// Test `pair_orientation` returns None when reads are on different chromosomes
    #[test]
    fn test_pair_orientation_different_chromosomes() -> Result<()> {
        // R1 on ref 0, mate_ref_id=1 (different chrom)
        let r1 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_MATE_REVERSE,
            100,
            30,
            200,
            Some(0),
            Some(200),
        );
        // R2 on ref 1
        let mut b = RawSamBuilder::new();
        b.read_name(b"read1")
            .sequence(&[b'A'; 100])
            .qualities(&[30u8; 100])
            .flags(FLAG_PAIRED | FLAG_READ2 | FLAG_REVERSE)
            .ref_id(1)
            .pos(199)
            .mapq(30)
            .cigar_ops(&[fgumi_raw_bam::testutil::encode_op(0, 100)])
            .template_length(-200)
            .mate_ref_id(0)
            .mate_pos(99);
        let r2 = b.build();

        let template = Template::from_records(vec![r1, r2])?;
        assert_eq!(template.pair_orientation(), None);
        Ok(())
    }

    /// Test FR pair from reverse strand perspective (R1 is reverse, R2 is forward)
    #[test]
    fn test_pair_orientation_fr_from_reverse_read() -> Result<()> {
        // R1: reverse at pos 200, R2: forward at pos 100
        // For R1 (reverse): positive 5' = mate_start = 100, negative 5' = alignment_end = 299 (200 + 100 - 1)
        // 100 < 299 => FR
        let r1 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ1 | FLAG_REVERSE, // R1 reverse, mate forward (no MATE_REVERSE)
            200,
            30,
            -200, // negative because R1 is after R2
            Some(0),
            Some(100),
        );
        let r2 = create_mapped_record_with_flags(
            b"read1",
            FLAG_PAIRED | FLAG_READ2 | FLAG_MATE_REVERSE, // R2 forward, mate (R1) reverse
            100,
            30,
            200,
            Some(0),
            Some(200),
        );

        let template = Template::from_records(vec![r1, r2])?;
        assert_eq!(template.pair_orientation(), Some(PairOrientation::FR));
        Ok(())
    }

    // ========================================================================
    // from_records error-path tests
    // ========================================================================

    #[test]
    fn test_from_records_truncated_header() {
        let short = RawRecord::from(vec![0u8; 20]);
        let err = Template::from_records(vec![short]).unwrap_err();
        assert!(err.to_string().contains("too short"), "Error: {err}");
    }

    #[test]
    fn test_from_records_truncated_read_name() {
        let mut buf = vec![0u8; 34];
        buf[8] = 10; // claims 10 bytes for read name, but only 2 available
        let err = Template::from_records(vec![RawRecord::from(buf)]).unwrap_err();
        assert!(err.to_string().contains("truncated"), "Error: {err}");
    }

    // ========================================================================
    // write_with_offset tests
    // ========================================================================

    #[test]
    fn test_write_with_offset_none() {
        let mi = MoleculeId::None;
        let mut buf = String::new();
        let result = mi.write_with_offset(100, &mut buf);
        assert!(result.is_empty());
    }

    #[test]
    fn test_write_with_offset_single() {
        let mi = MoleculeId::Single(5);
        let mut buf = String::new();
        let result = mi.write_with_offset(100, &mut buf);
        assert_eq!(result, b"105");
    }

    #[test]
    fn test_write_with_offset_paired_a() {
        let mi = MoleculeId::PairedA(3);
        let mut buf = String::new();
        let result = mi.write_with_offset(10, &mut buf);
        assert_eq!(result, b"13/A");
    }

    #[test]
    fn test_write_with_offset_paired_b() {
        let mi = MoleculeId::PairedB(3);
        let mut buf = String::new();
        let result = mi.write_with_offset(10, &mut buf);
        assert_eq!(result, b"13/B");
    }

    #[test]
    fn test_write_with_offset_reuses_buffer() {
        let mut buf = String::new();
        let mi1 = MoleculeId::Single(1);
        let _ = mi1.write_with_offset(0, &mut buf);
        assert_eq!(buf, "1");

        // Reuse buffer — should clear and overwrite
        let mi2 = MoleculeId::PairedA(99);
        let result = mi2.write_with_offset(0, &mut buf);
        assert_eq!(result, b"99/A");
        assert_eq!(buf, "99/A");
    }

    #[test]
    fn test_write_with_offset_matches_to_string() {
        // Verify write_with_offset produces identical output to to_string_with_offset
        let mut buf = String::new();
        for mi in [
            MoleculeId::None,
            MoleculeId::Single(0),
            MoleculeId::Single(42),
            MoleculeId::PairedA(7),
            MoleculeId::PairedB(7),
        ] {
            let expected = mi.to_string_with_offset(100);
            let result = mi.write_with_offset(100, &mut buf);
            assert_eq!(result, expected.as_bytes(), "Mismatch for {mi:?}");
        }
    }

    // ========================================================================
    // Template::from_decoded_records / cached_umi tests (issue #334)
    // ========================================================================

    use fgumi_bam_io::{DecodedRecord, GroupKey};

    fn build_raw_with_umi(name: &[u8], flags: u16, umi: &[u8]) -> RawRecord {
        let mut b = RawSamBuilder::new();
        b.read_name(name)
            .sequence(b"ACGT")
            .qualities(&[30; 4])
            .flags(flags)
            .ref_id(0)
            .pos(0)
            .mapq(30)
            .cigar_ops(&[4u32 << 4]);
        b.add_string_tag(SamTag::RX, umi);
        b.build()
    }

    fn decoded_with_cached_umi(raw: RawRecord) -> DecodedRecord {
        let raw_bytes = raw.as_ref();
        let aux_offset =
            fgumi_raw_bam::aux_data_offset_from_record(raw_bytes).expect("aux offset present");
        let aux = &raw_bytes[aux_offset..];
        let (value_off_in_aux, len) = fgumi_raw_bam::find_string_tag_position(aux, SamTag::RX)
            .expect("RX tag must be present for this test helper");
        let offset = u32::try_from(aux_offset).unwrap() + value_off_in_aux;
        let mut d = DecodedRecord::from_raw_bytes(raw, GroupKey::default());
        d.set_cached_umi(offset, len);
        d
    }

    #[test]
    fn test_template_from_decoded_records_propagates_r1_umi_cache() {
        // R1 carries RX:Z:ACGTACGT, R2 carries RX:Z:OTHER; assigner reads from
        // R1 first, so the cached slice must match R1's UMI.
        let r1 =
            build_raw_with_umi(b"read1", raw_flags::PAIRED | raw_flags::FIRST_SEGMENT, b"ACGTACGT");
        let r2 =
            build_raw_with_umi(b"read1", raw_flags::PAIRED | raw_flags::LAST_SEGMENT, b"OTHERUMI");

        let decoded = vec![decoded_with_cached_umi(r1), decoded_with_cached_umi(r2)];
        let template = Template::from_decoded_records(decoded).expect("template builds");

        assert_eq!(template.cached_umi(), Some(b"ACGTACGT".as_ref()));
    }

    #[test]
    fn test_template_from_decoded_records_falls_back_to_r2_when_no_r1() {
        // Only an R2 primary is present; cache must come from that record.
        let r2 =
            build_raw_with_umi(b"read1", raw_flags::PAIRED | raw_flags::LAST_SEGMENT, b"R2ONLY");
        let decoded = vec![decoded_with_cached_umi(r2)];
        let template = Template::from_decoded_records(decoded).expect("template builds");

        assert_eq!(template.cached_umi(), Some(b"R2ONLY".as_ref()));
    }

    #[test]
    fn test_template_from_decoded_records_no_cache_when_primary_uncached() {
        // R1 has the UMI tag but no cached position; the resulting template
        // must report no cached UMI so callers fall back to find_string_tag.
        let r1 =
            build_raw_with_umi(b"read1", raw_flags::PAIRED | raw_flags::FIRST_SEGMENT, b"ACGT");
        let mut decoded = DecodedRecord::from_raw_bytes(r1, GroupKey::default());
        // Explicitly leave the cache uninitialised.
        decoded.set_cached_umi(DecodedRecord::UMI_OFFSET_UNCACHED, 0);

        let template = Template::from_decoded_records(vec![decoded]).expect("template builds");
        assert!(template.cached_umi().is_none());
        assert!(template.cached_umi_position.is_none());
    }

    #[test]
    fn test_template_from_decoded_records_ignores_supplementary() {
        // The first record is a supplementary alignment whose cache must be
        // ignored; the second is the primary R1 and its cache must be used.
        let supp = build_raw_with_umi(
            b"read1",
            raw_flags::PAIRED | raw_flags::FIRST_SEGMENT | raw_flags::SUPPLEMENTARY,
            b"SUPPUMI",
        );
        let primary =
            build_raw_with_umi(b"read1", raw_flags::PAIRED | raw_flags::FIRST_SEGMENT, b"PRIMARYY");

        let decoded = vec![decoded_with_cached_umi(supp), decoded_with_cached_umi(primary)];
        let template = Template::from_decoded_records(decoded).expect("template builds");
        assert_eq!(template.cached_umi(), Some(b"PRIMARYY".as_ref()));
    }

    #[test]
    fn test_records_mut_invalidates_umi_cache() {
        // Handing out mutable access to the primary record bytes can shift
        // aux data, so the cached UMI offset must be cleared defensively.
        let r1 =
            build_raw_with_umi(b"read1", raw_flags::PAIRED | raw_flags::FIRST_SEGMENT, b"ACGTACGT");
        let template = Template::from_decoded_records(vec![decoded_with_cached_umi(r1)])
            .expect("template builds");
        assert_eq!(template.cached_umi(), Some(b"ACGTACGT".as_ref()));

        let mut template = template;
        let _ = template.records_mut();
        assert!(template.cached_umi_position.is_none());
        assert!(template.cached_umi().is_none());
    }

    #[test]
    fn test_fix_mate_info_invalidates_umi_cache() {
        // fix_mate_info rewrites MS/MC/MQ aux tags on primary records via
        // remove_tag / append_*_tag, which can shift RX bytes. The cached
        // offset must be cleared so cached_umi() does not return stale slices.
        let r1 =
            build_raw_with_umi(b"read1", raw_flags::PAIRED | raw_flags::FIRST_SEGMENT, b"ACGTACGT");
        let r2 =
            build_raw_with_umi(b"read1", raw_flags::PAIRED | raw_flags::LAST_SEGMENT, b"OTHERUMI");
        let mut template = Template::from_decoded_records(vec![
            decoded_with_cached_umi(r1),
            decoded_with_cached_umi(r2),
        ])
        .expect("template builds");
        assert_eq!(template.cached_umi(), Some(b"ACGTACGT".as_ref()));

        template.fix_mate_info().expect("fix_mate_info succeeds");
        assert!(template.cached_umi_position.is_none());
        assert!(template.cached_umi().is_none());
    }
}

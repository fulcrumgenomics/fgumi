#![deny(unsafe_code)]

//! SAM/BAM file utilities and header manipulation.
//!
//! This module provides utilities for working with SAM/BAM files, including:
//! - Checking and validating SAM header sort orders
//! - Reversing and reverse-complementing per-base tag values
//! - Template-coordinate sorting validation
//! - Test utilities for building SAM/BAM records
//! - Record-level utilities (position mapping, FR pair detection, CIGAR parsing)
//! - Read-pair clipping utilities
//!
//! # Sort Orders
//!
//! The module supports several important sort orders:
//! - **queryname** - Reads sorted by query name (required for grouping by UMI)
//! - **template-coordinate** - Special sort order from fgbio where reads are grouped
//!   by query name but ordered by genomic position within each template
//!
//! # Tag Manipulation
//!
//! Functions are provided to reverse or reverse-complement per-base tag values when
//! reads are mapped to the negative strand, ensuring tag values match the orientation
//! of the read sequence.
//!
//! # Record Utilities
//!
//! The [`record_utils`] submodule provides utilities for working with individual records:
//! - [`record_utils::read_pos_at_ref_pos`] - Map reference position to read position
//! - [`record_utils::is_fr_pair_from_tags`] - Check if read is part of FR pair using tags
//! - [`record_utils::mate_unclipped_start`] / [`record_utils::mate_unclipped_end`] - Get mate boundaries from MC tag
//! - [`record_utils::parse_cigar_string`] / [`record_utils::parse_cigar_bytes`] -
//!   Parse a CIGAR to operations, from `&str` or from raw bytes

pub mod alignment_tags;
pub mod builder;
pub mod clipper;
pub mod realign_window;
pub mod record_utils;
pub mod template_coordinate;
pub mod xa;

/// Abstraction over reference genome access for alignment tag calculation.
///
/// This trait allows alignment tag functions to work with any reference
/// provider without pulling in heavy dependencies like FASTA file I/O.
///
/// A blanket implementation is provided for all types that dereference to a
/// `ReferenceProvider` (e.g., `Arc<T>`, `Box<T>`, `&T`), so callers can pass
/// smart pointers directly.
pub trait ReferenceProvider {
    /// Fetches a subsequence from the reference genome.
    ///
    /// # Arguments
    /// * `chrom` - Chromosome/sequence name (e.g., "chr1")
    /// * `start` - Start position (1-based, inclusive)
    /// * `end` - End position (1-based, inclusive)
    ///
    /// # Errors
    /// Returns an error if the chromosome is not found or the region is out of bounds.
    fn fetch(
        &self,
        chrom: &str,
        start: noodles::core::Position,
        end: noodles::core::Position,
    ) -> anyhow::Result<Vec<u8>>;

    /// Borrowed-slice variant of [`Self::fetch`] — same lookup semantics, but an
    /// implementation backed by an in-memory sequence can return a borrow instead
    /// of allocating.
    ///
    /// Prefer this in per-record hot loops. The default implementation delegates to
    /// [`Self::fetch`] and yields [`std::borrow::Cow::Owned`], so existing
    /// implementors keep working unchanged.
    ///
    /// # Errors
    /// Returns an error if the chromosome is not found or the region is out of bounds.
    fn fetch_borrowed(
        &self,
        chrom: &str,
        start: noodles::core::Position,
        end: noodles::core::Position,
    ) -> anyhow::Result<std::borrow::Cow<'_, [u8]>> {
        Ok(std::borrow::Cow::Owned(self.fetch(chrom, start, end)?))
    }
}

impl<T: std::ops::Deref> ReferenceProvider for T
where
    T::Target: ReferenceProvider,
{
    fn fetch(
        &self,
        chrom: &str,
        start: noodles::core::Position,
        end: noodles::core::Position,
    ) -> anyhow::Result<Vec<u8>> {
        self.deref().fetch(chrom, start, end)
    }

    fn fetch_borrowed(
        &self,
        chrom: &str,
        start: noodles::core::Position,
        end: noodles::core::Position,
    ) -> anyhow::Result<std::borrow::Cow<'_, [u8]>> {
        self.deref().fetch_borrowed(chrom, start, end)
    }
}

// Re-export commonly used items from submodules for convenience
pub use builder::{
    ConsensusTagsBuilder, FragBuilder, MAPPED_PG_ID, PairBuilder, REFERENCE_LENGTH, RecordBuilder,
    SamBuilder, Strand, create_default_test_fasta, create_ref_dict, create_test_fasta,
    degrading_qualities, parse_cigar, repeat_n, uniform_qualities,
};
pub use clipper::{ClippingMode, RawRecordClipper};
pub use fgumi_tag::SamTag;
pub use record_utils::{
    PairOrientation, alignment_end, cigar_reference_length, get_pair_orientation, is_fr_pair,
    is_fr_pair_from_tags, leading_clipping, leading_soft_clipping, mate_unclipped_end,
    mate_unclipped_start, parse_cigar_bytes, parse_cigar_string, read_pos_at_ref_pos,
    reference_length, trailing_clipping, trailing_soft_clipping, unclipped_end,
    unclipped_five_prime_position, unclipped_start,
};
pub use template_coordinate::{TC_TAG, TemplateCoordinateInfo};

use bstr::ByteSlice;
use log::warn;
use noodles::sam::Header;

use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
use noodles::sam::header::record::value::map::header::group_order::REFERENCE;
use noodles::sam::header::record::value::map::header::sort_order::{QUERY_NAME, UNKNOWN, UNSORTED};
use std::path::Path;

/// Checks if a BAM file has a specified sort order according to its header.
///
/// Examines the SAM header for the SO (sort order) tag and compares it to the
/// specified sort order. This is useful for validating that input files are
/// properly sorted before processing.
///
/// # Arguments
///
/// * `header` - SAM header to check
/// * `sort_order` - The expected sort order (e.g., `QUERY_NAME`, `COORDINATE`)
///
/// # Returns
///
/// `true` if the header's SO tag matches the specified sort order, `false` otherwise
///
/// # Examples
///
/// ```rust,ignore
/// use noodles::sam::header::record::value::map::header::sort_order::QUERY_NAME;
///
/// if is_sorted(&header, QUERY_NAME) {
///     // Process queryname-sorted data
/// }
/// ```
#[must_use]
pub fn is_sorted(header: &Header, sort_order: &[u8]) -> bool {
    if let Some(hdr_map) = header.header() {
        hdr_map
            .other_fields()
            .get(b"SO")
            .is_some_and(|so| <_ as AsRef<[u8]>>::as_ref(so) == sort_order)
    } else {
        false
    }
}

/// Checks if a BAM file is template-coordinate sorted according to its header.
///
/// Template-coordinate sorting is a special sort order used by fgbio where reads are:
/// 1. Grouped by query name (all reads with same name together)
/// 2. Ordered by the genomic position of the template's lower coordinate
///
/// This sort order is indicated in the SAM header by:
/// - SO:unsorted (not coordinate sorted)
/// - GO:query (grouped by query name)
/// - SS:template-coordinate (required — without SS, GO:query alone only means
///   reads with the same QNAME are grouped, not that templates are
///   template-coordinate ordered)
///
/// All three tags must be present. A header advertising only `SO:unsorted GO:query`
/// is queryname-grouped but **not** template-coordinate sorted: that's what
/// `fgumi extract` (and any tool that emits FASTQ-order BAMs) writes, and treating
/// it as template-coordinate sorted leads to incorrect grouping in the streaming
/// `RecordPositionGrouper` because templates that share a position key are not
/// guaranteed to be consecutive.
///
/// This matches fgbio's `SamOrder.apply` (`bam/api/SamOrder.scala`), which
/// requires the `SS` sub-sort tag for exact match.
///
/// # Arguments
///
/// * `header` - SAM header to check
///
/// # Returns
///
/// `true` if the header indicates template-coordinate sorting, `false` otherwise
///
/// # Examples
///
/// ```rust,ignore
/// if is_template_coordinate_sorted(&header) {
///     // Process template-coordinate sorted data efficiently
/// }
/// ```
#[must_use]
pub fn is_template_coordinate_sorted(header: &Header) -> bool {
    if let Some(hdr_map) = header.header() {
        let other_fields = hdr_map.other_fields();

        // Check SO tag - must be "unsorted"
        let is_unsorted =
            other_fields.get(b"SO").is_some_and(|so| <_ as AsRef<[u8]>>::as_ref(so) == UNSORTED);

        // Check GO tag - must be "query"
        let is_query_grouped =
            other_fields.get(b"GO").is_some_and(|go| <_ as AsRef<[u8]>>::as_ref(go) == b"query");

        // Check SS tag - must be present and equal to "template-coordinate" (or
        // "<so>:template-coordinate", per the SAM spec, e.g. "unsorted:template-coordinate").
        //
        // The SAM spec defines SS as the single colon-delimited pair `<SO>:<sub>` (§1.3),
        // so we split on the FIRST colon and exact-match the suffix. This matches fgbio's
        // `SamOrder.apply` (`s.substring(s.indexOf(':') + 1)`), so values written by fgbio
        // and accepted by it are accepted here. Plain `template-coordinate` (no prefix) is
        // also accepted because some writers emit the bare sub-sort.
        let ss_matches = other_fields.get(b"SS").is_some_and(|ss| {
            let ss_bytes = <_ as AsRef<[u8]>>::as_ref(ss);
            if let Some(colon_pos) = ss_bytes.iter().position(|&b| b == b':') {
                &ss_bytes[colon_pos + 1..] == b"template-coordinate"
            } else {
                ss_bytes == b"template-coordinate"
            }
        });

        is_unsorted && is_query_grouped && ss_matches
    } else {
        false
    }
}

/// Checks if a header advertises `SO:unsorted` and `GO:query` (query-grouped but
/// *without* a template-coordinate sub-sort).
///
/// This is the input order that fgbio's `UmiConsensusCaller.checkSortOrder`
/// tolerates with a warning (rather than an error) for consensus calling: the
/// reads are grouped by query name so molecules are contiguous, but the header
/// does not assert full template-coordinate ordering. Following htsjdk (where an
/// absent `SO` defaults to `unsorted`), a missing `SO` tag is treated as
/// unsorted; `GO` must be explicitly `query`.
///
/// # Arguments
///
/// * `header` - SAM header to check
///
/// # Returns
///
/// `true` if the header is query-grouped and (explicitly or by default) unsorted,
/// `false` otherwise.
#[must_use]
pub fn is_query_grouped_unsorted(header: &Header) -> bool {
    if let Some(hdr_map) = header.header() {
        let other_fields = hdr_map.other_fields();

        // Absent SO defaults to "unsorted" (matches htsjdk `getSortOrder`); a
        // present SO must equal "unsorted" (coordinate/queryname disqualify it).
        let is_unsorted =
            other_fields.get(b"SO").is_none_or(|so| <_ as AsRef<[u8]>>::as_ref(so) == UNSORTED);

        // GO must be explicitly "query".
        let is_query_grouped =
            other_fields.get(b"GO").is_some_and(|go| <_ as AsRef<[u8]>>::as_ref(go) == b"query");

        is_unsorted && is_query_grouped
    } else {
        false
    }
}

/// Checks if a header is queryname sorted or query grouped, matching fgbio's
/// `Bams.isQueryGrouped` (`header.getSortOrder == queryname || header.getGroupOrder == query`).
///
/// When this holds, all reads with the same query name are adjacent, so
/// template-based commands (filter, clip) can group a template's mates by
/// adjacency. This is *weaker* than [`is_template_coordinate_sorted`] /
/// [`is_query_grouped_unsorted`]: a plain `SO:queryname` file (no `GO`) qualifies
/// here but not there. Template-coordinate input (`SO:unsorted GO:query …`) also
/// qualifies via its `GO:query`.
///
/// # Arguments
///
/// * `header` - SAM header to check
///
/// # Returns
///
/// `true` if the header advertises `SO:queryname` or `GO:query`, `false` otherwise.
#[must_use]
pub fn is_query_grouped(header: &Header) -> bool {
    if let Some(hdr_map) = header.header() {
        let other_fields = hdr_map.other_fields();

        // SO:queryname (a full queryname sort is also query grouped).
        let so_queryname =
            other_fields.get(b"SO").is_some_and(|so| <_ as AsRef<[u8]>>::as_ref(so) == QUERY_NAME);

        // GO:query (query grouped without a queryname sort — includes template-coordinate).
        let go_query =
            other_fields.get(b"GO").is_some_and(|go| <_ as AsRef<[u8]>>::as_ref(go) == b"query");

        so_queryname || go_query
    } else {
        false
    }
}

/// Checks if a header declares an order other than sorted or grouped by read name.
///
/// This is not the negation of [`is_query_grouped`]: a header that says nothing about its
/// order (no `@HD`, no `SO`, or a bare `SO:unsorted` or `SO:unknown`) does not conflict.
///
/// An `SO` that names another order (e.g. `coordinate`) always conflicts, even alongside
/// `GO:query`: Picard `SortSam` leaves a stale `GO:query` in place when it coordinate-sorts.
/// Otherwise `GO:reference`, or an `SS` sub-sort such as the one `samtools sort -t` writes
/// with `SO:unsorted`, conflicts unless the header also satisfies [`is_query_grouped`].
fn conflicts_with_query_grouping(header: &Header) -> bool {
    let Some(hdr_map) = header.header() else { return false };
    let other_fields = hdr_map.other_fields();

    let sorted_otherwise = other_fields.get(b"SO").is_some_and(|so| {
        ![UNKNOWN, UNSORTED, QUERY_NAME].contains(&<_ as AsRef<[u8]>>::as_ref(so))
    });
    let grouped_by_reference =
        other_fields.get(b"GO").is_some_and(|go| <_ as AsRef<[u8]>>::as_ref(go) == REFERENCE);
    let has_sub_sort = other_fields.get(b"SS").is_some();

    sorted_otherwise || ((grouped_by_reference || has_sub_sort) && !is_query_grouped(header))
}

/// Logs a warning if a file's header does not declare it sorted or grouped by read name.
///
/// Both `SO:queryname` and `GO:query` are accepted, except that `GO:query` does not excuse
/// an `SO` naming another order, such as `coordinate`. It only warns, so processing
/// continues with potentially incorrect results. For aligner output, whose header often
/// declares no order, use [`check_mapped_sort`].
///
/// # Arguments
///
/// * `header` - SAM header to check
/// * `path` - Path to the file (used in warning messages)
/// * `name` - Descriptive name of the file (e.g., "unmapped", "input")
///
/// # Examples
///
/// ```rust,ignore
/// check_sort(&header, input_path, "input");
/// // Will log: "input file foo.bam does not appear to be sorted or grouped by read name..."
/// ```
pub fn check_sort(header: &Header, path: &Path, name: &str) {
    if !is_query_grouped(header) || conflicts_with_query_grouping(header) {
        warn_not_query_grouped(path, name);
    }
}

/// Logs a warning if an aligner's output declares an order other than sorted or grouped by
/// read name.
///
/// More lenient than [`check_sort`]: aligners emit reads in their input order but often
/// write a bare `SO:unsorted` header, or none, so a header that declares no order is not
/// reported. This deliberately differs from fgbio, whose `ZipperBams.checkSort` applies the
/// same strict check to both files.
///
/// # Arguments
///
/// * `header` - SAM header to check
/// * `path` - Path to the file (used in warning messages)
/// * `name` - Descriptive name of the file (e.g., "mapped")
pub fn check_mapped_sort(header: &Header, path: &Path, name: &str) {
    if conflicts_with_query_grouping(header) {
        warn_not_query_grouped(path, name);
    }
}

/// Logs the warning shared by [`check_sort`] and [`check_mapped_sort`].
fn warn_not_query_grouped(path: &Path, name: &str) {
    warn!(
        "{name} file {} does not appear to be sorted or grouped by read name per the SAM header.",
        path.display()
    );
    warn!("Continuing, but your output may be incorrect.");
}

/// Rebuilds `header` with a replaced `@HD` (header) map, preserving its read
/// groups, reference sequences, programs, and comments.
///
/// Shared by the `header_as_*` sort-order stampers, which differ only in how
/// they mutate the `@HD` map before rebuilding.
fn rebuild_header_with_hd(
    header: &Header,
    header_map: noodles::sam::header::record::value::Map<
        noodles::sam::header::record::value::map::Header,
    >,
) -> Header {
    let mut builder = Header::builder();
    for (name, rg) in header.read_groups() {
        builder = builder.add_read_group(name.clone(), rg.clone());
    }
    for (name, reference) in header.reference_sequences() {
        builder = builder.add_reference_sequence(name.clone(), reference.clone());
    }
    for (id, pg) in header.programs().as_ref() {
        builder = builder.add_program(id.clone(), pg.clone());
    }
    for comment in header.comments() {
        builder = builder.add_comment(comment.clone());
    }
    builder.set_header(header_map).build()
}

/// Returns a copy of `header` with its `@HD` sort-order tags stamped.
///
/// `so` is written to the `SO` (sort order) tag. `go` and `ss` control the `GO`
/// (group order) and `SS` (sub-sort) tags: `Some(value)` inserts the tag with
/// that value, `None` removes any existing tag. All other `@HD` fields and the
/// header's read groups, reference sequences, programs, and comments are
/// preserved. Shared by the `header_as_*` sort-order stampers, which differ only
/// in the `(SO, GO, SS)` values they pass.
fn stamp_hd_sort_order(header: &Header, so: &[u8], go: Option<&[u8]>, ss: Option<&[u8]>) -> Header {
    use bstr::BString;
    use noodles::sam::header::record::value::Map;
    use noodles::sam::header::record::value::map::header::tag::{
        GROUP_ORDER, SORT_ORDER, SUBSORT_ORDER,
    };

    let mut header_map = header
        .header()
        .cloned()
        .unwrap_or_else(Map::<noodles::sam::header::record::value::map::Header>::default);

    let other_fields = header_map.other_fields_mut();
    other_fields.insert(SORT_ORDER, BString::from(so));
    match go {
        Some(value) => {
            other_fields.insert(GROUP_ORDER, BString::from(value));
        }
        None => {
            other_fields.shift_remove(b"GO");
        }
    }
    match ss {
        Some(value) => {
            other_fields.insert(SUBSORT_ORDER, BString::from(value));
        }
        None => {
            other_fields.shift_remove(b"SS");
        }
    }

    rebuild_header_with_hd(header, header_map)
}

/// Returns a copy of `header` with its sort-order metadata cleared.
///
/// The `SO` tag is set to `unsorted` and any `GO` (group order) or `SS`
/// (sub-sort) tags are removed. Use this when writing records whose emission
/// order does not match the input's advertised sort order, so downstream tools
/// don't mistakenly assume the output is sorted.
#[must_use]
pub fn header_as_unsorted(header: &Header) -> Header {
    stamp_hd_sort_order(header, UNSORTED, None, None)
}

/// Returns a copy of `header` advertising queryname sort order (`SO:queryname`),
/// with any `GO`/`SS` tags removed.
///
/// This is the weakest order that satisfies [`is_query_grouped`], so it is the
/// natural input order for template-based commands (filter, clip). Used by the
/// test [`crate::builder::SamBuilder`] to stamp query-grouped fixtures.
#[must_use]
pub fn header_as_queryname(header: &Header) -> Header {
    stamp_hd_sort_order(header, QUERY_NAME, None, None)
}

/// Returns a copy of `header` advertising template-coordinate sort order.
///
/// Sets `SO:unsorted`, `GO:query`, and `SS:template-coordinate` — the order
/// `is_template_coordinate_sorted` accepts and that `fgumi group`/`sort` emit.
/// Primarily useful for constructing consensus-calling inputs (real or test).
#[must_use]
pub fn header_as_template_coordinate(header: &Header) -> Header {
    stamp_hd_sort_order(header, UNSORTED, Some(b"query"), Some(b"template-coordinate"))
}

/// Returns a copy of `header` advertising query grouping (`SO:unsorted`, `GO:query`).
///
/// The `SO` tag is set to `unsorted`, the `GO` (group order) tag to `query`, and any `SS`
/// (sub-sort) tag is removed. Use this when the records being written are grouped by query
/// name (a template's reads are adjacent) but not otherwise sorted — the order that
/// `fgumi extract` and other FASTQ-order writers emit, and the minimum the template-oriented
/// commands (`clip --clip-overlapping-reads`, `filter`, ...) require. It is the inverse of
/// [`header_as_unsorted`]. Note this is *not* template-coordinate sorted: that additionally
/// requires `SS:template-coordinate` (see [`is_template_coordinate_sorted`]).
#[must_use]
pub fn header_as_query_grouped(header: &Header) -> Header {
    stamp_hd_sort_order(header, UNSORTED, Some(b"query"), None)
}

/// Reverses a `BufValue` (array or string).
///
/// This function reverses per-base tag values to match read orientation when reads
/// are mapped to the negative strand. Arrays and strings are reversed element-wise.
///
/// Supported types:
/// - Arrays of any numeric type (i8, u8, i16, u16, i32, u32, f32)
/// - Strings (character order reversed)
///
/// Other value types (integers, floats, characters) are returned unchanged.
///
/// # Arguments
///
/// * `value` - The value to reverse
///
/// # Returns
///
/// A new `BufValue` with reversed contents, or a clone if not reversible
///
/// # Examples
///
/// ```rust,ignore
/// // Reverse per-base quality scores for negative strand read
/// let quals = BufValue::Array(UInt8(vec![30, 25, 20, 15]));
/// let reversed = reverse_buf_value(&quals);
/// // Result: Array(UInt8(vec![15, 20, 25, 30]))
/// ```
#[must_use]
pub fn reverse_buf_value(value: &BufValue) -> BufValue {
    use noodles::sam::alignment::record_buf::data::field::value::Array;

    /// Clones a vec and reverses it, wrapping back in the same Array variant.
    macro_rules! clone_reverse {
        ($variant:ident, $vec:expr) => {{
            let mut values = $vec.clone();
            values.reverse();
            Array::$variant(values)
        }};
    }

    match value {
        BufValue::Array(arr) => {
            let new_arr = match arr {
                Array::Int8(v) => clone_reverse!(Int8, v),
                Array::UInt8(v) => clone_reverse!(UInt8, v),
                Array::Int16(v) => clone_reverse!(Int16, v),
                Array::UInt16(v) => clone_reverse!(UInt16, v),
                Array::Int32(v) => clone_reverse!(Int32, v),
                Array::UInt32(v) => clone_reverse!(UInt32, v),
                Array::Float(v) => clone_reverse!(Float, v),
            };
            BufValue::Array(new_arr)
        }
        BufValue::String(s) => {
            let mut bytes = s.as_bytes().to_vec();
            bytes.reverse();
            BufValue::from(String::from_utf8_lossy(&bytes).to_string())
        }
        _ => value.clone(),
    }
}

/// Reverse complements a DNA sequence `BufValue`.
///
/// This function performs a full reverse complement operation on DNA sequences stored
/// in per-base tags. It reverses the order of bases and complements each base:
/// - A <-> T
/// - C <-> G
/// - Normalizes to uppercase (a -> T, t -> A, c -> G, g -> C)
/// - Other characters are left unchanged
///
/// This is essential for per-base sequence tags (like consensus bases) when reads
/// are mapped to the negative strand, ensuring the tag sequences match the read orientation.
///
/// # Arguments
///
/// * `value` - The value to reverse complement (must be a String)
///
/// # Returns
///
/// A new `BufValue` with reverse complemented sequence, or a clone if not a string
///
/// # Examples
///
/// ```rust,ignore
/// // Reverse complement per-base consensus sequences for negative strand
/// let bases = BufValue::String("ACGT".to_string());
/// let revcomp = revcomp_buf_value(&bases);
/// // Result: String("ACGT") [reverse of TGCA]
/// ```
#[must_use]
pub fn revcomp_buf_value(value: &BufValue) -> BufValue {
    match value {
        BufValue::String(s) => {
            let revcomp = fgumi_dna::reverse_complement(s.as_bytes());
            BufValue::from(String::from_utf8_lossy(&revcomp).into_owned())
        }
        _ => value.clone(),
    }
}

/// Converts an integer value to the smallest signed integer `BufValue` that fits.
///
/// This is used to ensure integer tags are written with the same type encoding as fgbio.
/// fgbio uses signed integer types for tags like MQ, AS, XS, and ms, while noodles
/// may choose unsigned types when writing positive values.
///
/// The function chooses the smallest signed type that fits:
/// - Int8 for values in [-128, 127]
/// - Int16 for values in [-32768, 32767]
/// - Int32 for larger values
///
/// # Arguments
///
/// * `value` - The integer value to convert
///
/// # Returns
///
/// A `BufValue` using the smallest signed type that fits the value
///
/// # Examples
///
/// ```rust,ignore
/// let mq_value = to_smallest_signed_int(60);
/// // Result: BufValue::Int8(60)
///
/// let as_value = to_smallest_signed_int(1000);
/// // Result: BufValue::Int16(1000)
/// ```
#[must_use]
pub fn to_smallest_signed_int(value: i32) -> BufValue {
    if let Ok(v) = i8::try_from(value) {
        BufValue::Int8(v)
    } else if let Ok(v) = i16::try_from(value) {
        BufValue::Int16(v)
    } else {
        BufValue::Int32(value)
    }
}

/// Converts an integer `BufValue` from any integer type to the smallest signed type.
///
/// This is used to normalize integer tags that may have been read with varying types
/// (`Int32`, `UInt8`, etc.) to signed integer format that matches fgbio's encoding.
///
/// # Arguments
///
/// * `value` - The `BufValue` to convert
///
/// # Returns
///
/// `Some(BufValue)` with the smallest signed type if the value is an integer type,
/// `None` if not an integer type
#[must_use]
pub fn buf_value_to_smallest_signed_int(value: &BufValue) -> Option<BufValue> {
    let int_value = match value {
        BufValue::Int8(i) => i32::from(*i),
        BufValue::Int16(i) => i32::from(*i),
        BufValue::Int32(i) => *i,
        BufValue::UInt8(i) => i32::from(*i),
        BufValue::UInt16(i) => i32::from(*i),
        BufValue::UInt32(i) => i32::try_from(*i).ok()?,
        _ => return None,
    };
    Some(to_smallest_signed_int(int_value))
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::alignment::record_buf::data::field::value::Array;
    use rstest::rstest;

    #[test]
    fn test_reverse_buf_value_int8_array() {
        let value = BufValue::Array(Array::Int8(vec![1, 2, 3, 4, 5]));
        let reversed = reverse_buf_value(&value);

        if let BufValue::Array(Array::Int8(vals)) = reversed {
            assert_eq!(vals, vec![5, 4, 3, 2, 1]);
        } else {
            panic!("Expected Int8 array");
        }
    }

    #[test]
    fn test_reverse_buf_value_uint8_array() {
        let value = BufValue::Array(Array::UInt8(vec![10, 20, 30]));
        let reversed = reverse_buf_value(&value);

        if let BufValue::Array(Array::UInt8(vals)) = reversed {
            assert_eq!(vals, vec![30, 20, 10]);
        } else {
            panic!("Expected UInt8 array");
        }
    }

    #[test]
    fn test_reverse_buf_value_int16_array() {
        let value = BufValue::Array(Array::Int16(vec![100, 200, 300]));
        let reversed = reverse_buf_value(&value);

        if let BufValue::Array(Array::Int16(vals)) = reversed {
            assert_eq!(vals, vec![300, 200, 100]);
        } else {
            panic!("Expected Int16 array");
        }
    }

    #[test]
    fn test_reverse_buf_value_uint16_array() {
        let value = BufValue::Array(Array::UInt16(vec![1000, 2000]));
        let reversed = reverse_buf_value(&value);

        if let BufValue::Array(Array::UInt16(vals)) = reversed {
            assert_eq!(vals, vec![2000, 1000]);
        } else {
            panic!("Expected UInt16 array");
        }
    }

    #[test]
    fn test_reverse_buf_value_int32_array() {
        let value = BufValue::Array(Array::Int32(vec![10000, 20000, 30000]));
        let reversed = reverse_buf_value(&value);

        if let BufValue::Array(Array::Int32(vals)) = reversed {
            assert_eq!(vals, vec![30000, 20000, 10000]);
        } else {
            panic!("Expected Int32 array");
        }
    }

    #[test]
    fn test_reverse_buf_value_uint32_array() {
        let value = BufValue::Array(Array::UInt32(vec![100_000, 200_000]));
        let reversed = reverse_buf_value(&value);

        if let BufValue::Array(Array::UInt32(vals)) = reversed {
            assert_eq!(vals, vec![200_000, 100_000]);
        } else {
            panic!("Expected UInt32 array");
        }
    }

    #[test]
    fn test_reverse_buf_value_float_array() {
        let value = BufValue::Array(Array::Float(vec![1.1, 2.2, 3.3]));
        let reversed = reverse_buf_value(&value);

        if let BufValue::Array(Array::Float(vals)) = reversed {
            assert!((vals[0] - 3.3).abs() < 0.001);
            assert!((vals[1] - 2.2).abs() < 0.001);
            assert!((vals[2] - 1.1).abs() < 0.001);
        } else {
            panic!("Expected Float array");
        }
    }

    #[test]
    fn test_reverse_buf_value_string() {
        let value = BufValue::from("abcde".to_string());
        let reversed = reverse_buf_value(&value);

        if let BufValue::String(s) = reversed {
            assert_eq!(s.to_string(), "edcba");
        } else {
            panic!("Expected String");
        }
    }

    #[test]
    fn test_revcomp_buf_value_simple() {
        let value = BufValue::from("ACGT".to_string());
        let revcomp = revcomp_buf_value(&value);

        if let BufValue::String(s) = revcomp {
            assert_eq!(s.to_string(), "ACGT"); // reverse of "TGCA" -> "ACGT"
        } else {
            panic!("Expected String");
        }
    }

    #[test]
    fn test_revcomp_buf_value_lowercase() {
        let value = BufValue::from("acgt".to_string());
        let revcomp = revcomp_buf_value(&value);

        // Case is preserved: fgumi_dna::reverse_complement uses the shared
        // IUPAC-aware, case-preserving LUT (fgbio Sequences.complement parity,
        // #491). "acgt" -> complement "tgca" -> reversed "acgt".
        if let BufValue::String(s) = revcomp {
            assert_eq!(s.to_string(), "acgt");
        } else {
            panic!("Expected String");
        }
    }

    #[test]
    fn test_revcomp_buf_value_mixed_case() {
        let value = BufValue::from("AcGt".to_string());
        let revcomp = revcomp_buf_value(&value);

        // Case is preserved per base (#491): "AcGt" -> complement "TgCa" ->
        // reversed "aCgT".
        if let BufValue::String(s) = revcomp {
            assert_eq!(s.to_string(), "aCgT");
        } else {
            panic!("Expected String");
        }
    }

    #[test]
    fn test_revcomp_buf_value_with_n() {
        let value = BufValue::from("ACGTN".to_string());
        let revcomp = revcomp_buf_value(&value);

        if let BufValue::String(s) = revcomp {
            assert_eq!(s.to_string(), "NACGT");
        } else {
            panic!("Expected String");
        }
    }

    #[test]
    fn test_revcomp_buf_value_complex() {
        let value = BufValue::from("AAAGG".to_string());
        let revcomp = revcomp_buf_value(&value);

        if let BufValue::String(s) = revcomp {
            assert_eq!(s.to_string(), "CCTTT");
        } else {
            panic!("Expected String");
        }
    }

    #[test]
    fn test_revcomp_buf_value_array() {
        let value = BufValue::Array(Array::UInt8(vec![1, 2, 3]));
        let revcomp = revcomp_buf_value(&value);

        // Should return unchanged for non-string types
        if let BufValue::Array(Array::UInt8(vals)) = revcomp {
            assert_eq!(vals, vec![1, 2, 3]);
        } else {
            panic!("Expected UInt8 array");
        }
    }

    #[test]
    fn test_reverse_and_revcomp_combined() {
        // Test that reverse and revcomp work correctly together
        let original = BufValue::from("ACGT".to_string());

        // Reverse: "ACGT" -> "TGCA"
        let reversed = reverse_buf_value(&original);
        if let BufValue::String(s) = reversed {
            assert_eq!(s.to_string(), "TGCA");
        }

        // Revcomp: "ACGT" -> "ACGT"
        let revcomped = revcomp_buf_value(&original);
        if let BufValue::String(s) = revcomped {
            assert_eq!(s.to_string(), "ACGT");
        }
    }

    #[test]
    fn test_empty_string_operations() {
        let value = BufValue::from(String::new());

        let reversed = reverse_buf_value(&value);
        if let BufValue::String(s) = reversed {
            assert_eq!(s.to_string(), "");
        }

        let revcomped = revcomp_buf_value(&value);
        if let BufValue::String(s) = revcomped {
            assert_eq!(s.to_string(), "");
        }
    }

    #[test]
    fn test_empty_array_operations() {
        let value = BufValue::Array(Array::UInt8(vec![]));
        let reversed = reverse_buf_value(&value);

        if let BufValue::Array(Array::UInt8(vals)) = reversed {
            assert!(vals.is_empty());
        } else {
            panic!("Expected empty UInt8 array");
        }
    }

    // =========================================================================
    // Tests for is_sorted()
    // =========================================================================

    fn create_header_with_so(sort_order: &str) -> Header {
        let header_str = format!("@HD\tVN:1.6\tSO:{sort_order}\n");
        header_str.parse().expect("failed to parse SAM header with sort order")
    }

    fn create_header_without_so() -> Header {
        let header_str = "@HD\tVN:1.6\n";
        header_str.parse().expect("failed to parse SAM header without sort order")
    }

    fn create_empty_header() -> Header {
        Header::default()
    }

    #[test]
    fn test_is_sorted_queryname_matches() {
        use noodles::sam::header::record::value::map::header::sort_order::QUERY_NAME;
        let header = create_header_with_so("queryname");
        assert!(is_sorted(&header, QUERY_NAME));
    }

    #[test]
    fn test_is_sorted_coordinate_matches() {
        use noodles::sam::header::record::value::map::header::sort_order::COORDINATE;
        let header = create_header_with_so("coordinate");
        assert!(is_sorted(&header, COORDINATE));
    }

    #[test]
    fn test_is_sorted_unsorted_matches() {
        let header = create_header_with_so("unsorted");
        assert!(is_sorted(&header, UNSORTED));
    }

    #[test]
    fn test_is_sorted_mismatch() {
        use noodles::sam::header::record::value::map::header::sort_order::COORDINATE;
        let header = create_header_with_so("queryname");
        assert!(!is_sorted(&header, COORDINATE));
    }

    #[test]
    fn test_is_sorted_no_so_tag() {
        use noodles::sam::header::record::value::map::header::sort_order::COORDINATE;
        let header = create_header_without_so();
        assert!(!is_sorted(&header, COORDINATE));
    }

    #[test]
    fn test_is_sorted_empty_header() {
        use noodles::sam::header::record::value::map::header::sort_order::COORDINATE;
        let header = create_empty_header();
        assert!(!is_sorted(&header, COORDINATE));
    }

    // =========================================================================
    // Tests for header_as_unsorted()
    // =========================================================================

    #[test]
    fn test_header_as_unsorted_overrides_coordinate_so() {
        let header = create_header_with_so("coordinate");
        let unsorted = header_as_unsorted(&header);
        assert!(is_sorted(&unsorted, UNSORTED));
    }

    #[test]
    fn test_header_as_unsorted_sets_so_when_missing() {
        let header = create_header_without_so();
        let unsorted = header_as_unsorted(&header);
        assert!(is_sorted(&unsorted, UNSORTED));
    }

    #[test]
    fn test_header_as_unsorted_drops_go_and_ss() {
        // Template-coordinate header has SO:unsorted, GO:query, SS:template-coordinate.
        let header =
            create_template_coord_header("unsorted", Some("query"), Some("template-coordinate"));
        assert!(is_template_coordinate_sorted(&header));
        let unsorted = header_as_unsorted(&header);
        // GO and SS should be gone, so it no longer looks template-coordinate sorted.
        assert!(!is_template_coordinate_sorted(&unsorted));
        let other_fields = unsorted.header().expect("header map present").other_fields();
        assert!(other_fields.get(b"GO").is_none());
        assert!(other_fields.get(b"SS").is_none());
        assert!(is_sorted(&unsorted, UNSORTED));
    }

    #[test]
    fn test_header_as_unsorted_preserves_read_groups_and_refs() {
        let header_str = "@HD\tVN:1.6\tSO:coordinate\n\
                          @SQ\tSN:chr1\tLN:1000\n\
                          @RG\tID:rg1\tSM:sample1\n\
                          @PG\tID:prog1\tPN:tool\n";
        let header: Header = header_str.parse().expect("parse header");
        let unsorted = header_as_unsorted(&header);
        assert_eq!(unsorted.reference_sequences().len(), 1);
        assert!(unsorted.reference_sequences().contains_key(b"chr1".as_slice()));
        assert_eq!(unsorted.read_groups().len(), 1);
        assert!(unsorted.read_groups().contains_key(b"rg1".as_slice()));
        assert_eq!(unsorted.programs().as_ref().len(), 1);
        assert!(is_sorted(&unsorted, UNSORTED));
    }

    // =========================================================================
    // Tests for header_as_query_grouped()
    // =========================================================================

    #[test]
    fn test_header_as_query_grouped_sets_so_unsorted_and_go_query() {
        let header = create_header_with_so("coordinate");
        let grouped = header_as_query_grouped(&header);
        assert!(is_sorted(&grouped, UNSORTED), "SO must be unsorted");
        let other_fields = grouped.header().expect("header map present").other_fields();
        assert_eq!(other_fields.get(b"GO").map(AsRef::as_ref), Some(&b"query"[..]));
    }

    #[test]
    fn test_header_as_query_grouped_sets_fields_when_hd_missing() {
        let header = create_header_without_so();
        let grouped = header_as_query_grouped(&header);
        assert!(is_sorted(&grouped, UNSORTED));
        let other_fields = grouped.header().expect("header map present").other_fields();
        assert_eq!(other_fields.get(b"GO").map(AsRef::as_ref), Some(&b"query"[..]));
    }

    #[test]
    fn test_header_as_query_grouped_drops_ss_and_is_not_template_coordinate() {
        // Template-coordinate header has SO:unsorted, GO:query, SS:template-coordinate.
        // Downgrading to query-grouped must drop SS so it no longer reads as
        // template-coordinate sorted (which requires the SS sub-sort tag).
        let header =
            create_template_coord_header("unsorted", Some("query"), Some("template-coordinate"));
        assert!(is_template_coordinate_sorted(&header));
        let grouped = header_as_query_grouped(&header);
        assert!(!is_template_coordinate_sorted(&grouped));
        let other_fields = grouped.header().expect("header map present").other_fields();
        assert!(other_fields.get(b"SS").is_none(), "SS should be cleared");
        assert_eq!(other_fields.get(b"GO").map(AsRef::as_ref), Some(&b"query"[..]));
        assert!(is_sorted(&grouped, UNSORTED));
    }

    #[test]
    fn test_header_as_query_grouped_preserves_read_groups_and_refs() {
        let header_str = "@HD\tVN:1.6\tSO:coordinate\n\
                          @SQ\tSN:chr1\tLN:1000\n\
                          @RG\tID:rg1\tSM:sample1\n\
                          @PG\tID:prog1\tPN:tool\n";
        let header: Header = header_str.parse().expect("parse header");
        let grouped = header_as_query_grouped(&header);
        assert_eq!(grouped.reference_sequences().len(), 1);
        assert!(grouped.reference_sequences().contains_key(b"chr1".as_slice()));
        assert_eq!(grouped.read_groups().len(), 1);
        assert!(grouped.read_groups().contains_key(b"rg1".as_slice()));
        assert_eq!(grouped.programs().as_ref().len(), 1);
    }

    // =========================================================================
    // Tests for is_template_coordinate_sorted()
    // =========================================================================

    fn create_template_coord_header(so: &str, go: Option<&str>, ss: Option<&str>) -> Header {
        use std::fmt::Write;
        let mut header_str = format!("@HD\tVN:1.6\tSO:{so}");
        if let Some(go_val) = go {
            write!(header_str, "\tGO:{go_val}").expect("failed to write GO tag to header string");
        }
        if let Some(ss_val) = ss {
            write!(header_str, "\tSS:{ss_val}").expect("failed to write SS tag to header string");
        }
        header_str.push('\n');
        header_str.parse().expect("failed to parse template-coordinate SAM header")
    }

    #[test]
    fn test_is_template_coordinate_sorted_missing_ss_is_rejected() {
        // SO:unsorted + GO:query without SS is queryname-grouped, NOT template-coordinate
        // sorted. This is what `fgumi extract` and other FASTQ-order writers emit, and
        // treating it as template-coordinate sorted leads to silently wrong grouping
        // because templates sharing a position key aren't guaranteed to be consecutive.
        let header = create_template_coord_header("unsorted", Some("query"), None);
        assert!(!is_template_coordinate_sorted(&header));
    }

    #[test]
    fn test_is_template_coordinate_sorted_valid_with_ss() {
        // SO:unsorted + GO:query + SS:template-coordinate
        let header =
            create_template_coord_header("unsorted", Some("query"), Some("template-coordinate"));
        assert!(is_template_coordinate_sorted(&header));
    }

    #[test]
    fn test_is_template_coordinate_sorted_valid_with_prefixed_ss() {
        // SO:unsorted + GO:query + SS:unsorted:template-coordinate
        let header = create_template_coord_header(
            "unsorted",
            Some("query"),
            Some("unsorted:template-coordinate"),
        );
        assert!(is_template_coordinate_sorted(&header));
    }

    #[test]
    fn test_is_template_coordinate_sorted_invalid_so_coordinate() {
        // SO:coordinate is wrong
        let header = create_template_coord_header("coordinate", Some("query"), None);
        assert!(!is_template_coordinate_sorted(&header));
    }

    #[test]
    fn test_is_template_coordinate_sorted_invalid_so_queryname() {
        // SO:queryname is wrong
        let header = create_template_coord_header("queryname", Some("query"), None);
        assert!(!is_template_coordinate_sorted(&header));
    }

    #[test]
    fn test_is_template_coordinate_sorted_invalid_go_none() {
        // GO:none is wrong
        let header = create_template_coord_header("unsorted", Some("none"), None);
        assert!(!is_template_coordinate_sorted(&header));
    }

    #[test]
    fn test_is_template_coordinate_sorted_invalid_go_reference() {
        // GO:reference is wrong
        let header = create_template_coord_header("unsorted", Some("reference"), None);
        assert!(!is_template_coordinate_sorted(&header));
    }

    #[test]
    fn test_is_template_coordinate_sorted_missing_go() {
        // Missing GO tag
        let header = create_template_coord_header("unsorted", None, None);
        assert!(!is_template_coordinate_sorted(&header));
    }

    #[test]
    fn test_is_template_coordinate_sorted_invalid_ss() {
        // Wrong SS value
        let header = create_template_coord_header("unsorted", Some("query"), Some("coordinate"));
        assert!(!is_template_coordinate_sorted(&header));
    }

    #[test]
    fn test_is_template_coordinate_sorted_empty_header() {
        let header = create_empty_header();
        assert!(!is_template_coordinate_sorted(&header));
    }

    // =========================================================================
    // Tests for is_query_grouped_unsorted()
    // =========================================================================

    #[test]
    fn test_is_query_grouped_unsorted_true_for_unsorted_query() {
        // SO:unsorted + GO:query (no SS) is the fgbio-tolerated "warn" order.
        let header = create_template_coord_header("unsorted", Some("query"), None);
        assert!(is_query_grouped_unsorted(&header));
    }

    #[test]
    fn test_is_query_grouped_unsorted_true_for_template_coordinate() {
        // Full template-coordinate order is also query-grouped and unsorted.
        let header =
            create_template_coord_header("unsorted", Some("query"), Some("template-coordinate"));
        assert!(is_query_grouped_unsorted(&header));
    }

    #[test]
    fn test_is_query_grouped_unsorted_false_for_coordinate() {
        // SO:coordinate disqualifies it even when GO:query is present.
        let header = create_template_coord_header("coordinate", Some("query"), None);
        assert!(!is_query_grouped_unsorted(&header));
    }

    #[test]
    fn test_is_query_grouped_unsorted_false_without_group_order() {
        // GO must be explicitly "query".
        let header = create_template_coord_header("unsorted", None, None);
        assert!(!is_query_grouped_unsorted(&header));
    }

    #[test]
    fn test_is_query_grouped_unsorted_true_when_so_absent_but_go_query() {
        // Matches htsjdk: an absent SO defaults to unsorted, so GO:query alone qualifies.
        let header: Header =
            "@HD\tVN:1.6\tGO:query\n".parse().expect("failed to parse header with GO but no SO");
        assert!(is_query_grouped_unsorted(&header));
    }

    // =========================================================================
    // Tests for is_query_grouped() — matches fgbio Bams.isQueryGrouped.
    // The final column contrasts the weaker is_query_grouped_unsorted (which
    // additionally requires SO:unsorted + GO:query) so the two are pinned
    // side-by-side.
    // =========================================================================

    #[rstest]
    // queryname sort qualifies for is_query_grouped but not the unsorted variant.
    #[case::queryname("queryname", None, None, true, false)]
    // GO:query alone (SO:unsorted) qualifies for both.
    #[case::go_query("unsorted", Some("query"), None, true, true)]
    // Template-coordinate qualifies for both via GO:query.
    #[case::template_coordinate("unsorted", Some("query"), Some("template-coordinate"), true, true)]
    // SO:coordinate GO:none — the FILT3-02/CLIP3-05 footgun input.
    #[case::coordinate("coordinate", None, None, false, false)]
    // Bare SO:unsorted with no GO is not query grouped (mates may scatter).
    #[case::bare_unsorted("unsorted", None, None, false, false)]
    fn test_is_query_grouped(
        #[case] so: &str,
        #[case] go: Option<&str>,
        #[case] ss: Option<&str>,
        #[case] expected_query_grouped: bool,
        #[case] expected_query_grouped_unsorted: bool,
    ) {
        let header = create_template_coord_header(so, go, ss);
        assert_eq!(is_query_grouped(&header), expected_query_grouped);
        assert_eq!(is_query_grouped_unsorted(&header), expected_query_grouped_unsorted);
    }

    #[rstest]
    #[case::no_hd("", false)]
    #[case::no_order("@HD\tVN:1.6\n", false)]
    #[case::unknown("@HD\tVN:1.6\tSO:unknown\n", false)]
    #[case::bare_unsorted("@HD\tVN:1.6\tSO:unsorted\n", false)]
    #[case::unsorted_go_none("@HD\tVN:1.6\tSO:unsorted\tGO:none\n", false)]
    #[case::queryname("@HD\tVN:1.6\tSO:queryname\n", false)]
    #[case::go_query("@HD\tVN:1.6\tSO:unsorted\tGO:query\n", false)]
    #[case::template_coordinate(
        "@HD\tVN:1.6\tSO:unsorted\tGO:query\tSS:unsorted:template-coordinate\n",
        false
    )]
    #[case::queryname_sub_sort("@HD\tVN:1.6\tSO:queryname\tSS:queryname:natural\n", false)]
    // Picard SortSam leaves a stale GO:query behind when it coordinate-sorts.
    #[case::coordinate_go_query("@HD\tVN:1.6\tSO:coordinate\tGO:query\n", true)]
    #[case::duplicate("@HD\tVN:1.6\tSO:duplicate\n", true)]
    #[case::tag_sub_sort("@HD\tVN:1.6\tSO:unsorted\tSS:unsorted:RX:coordinate\n", true)]
    #[case::coordinate("@HD\tVN:1.6\tSO:coordinate\n", true)]
    #[case::go_reference("@HD\tVN:1.6\tSO:unsorted\tGO:reference\n", true)]
    fn test_conflicts_with_query_grouping(#[case] header: &str, #[case] expected: bool) {
        let header: Header = header.parse().expect("valid SAM header");
        assert_eq!(conflicts_with_query_grouping(&header), expected);
    }

    #[test]
    fn test_header_as_queryname_stamps_so_and_strips_go_ss() {
        // Start from a template-coordinate header (SO:unsorted GO:query SS:…) and
        // confirm header_as_queryname rewrites SO:queryname and drops GO/SS.
        let header =
            create_template_coord_header("unsorted", Some("query"), Some("template-coordinate"));
        let stamped = header_as_queryname(&header);
        assert!(is_query_grouped(&stamped));
        assert!(is_sorted(&stamped, QUERY_NAME));
        let other = stamped.header().expect("has @HD").other_fields();
        assert!(other.get(b"GO").is_none(), "GO must be stripped");
        assert!(other.get(b"SS").is_none(), "SS must be stripped");
    }

    // =========================================================================
    // Tests for header_as_template_coordinate()
    // =========================================================================

    #[test]
    fn test_header_as_template_coordinate_is_recognized() {
        let header = create_template_coord_header("coordinate", None, None);
        let stamped = header_as_template_coordinate(&header);
        assert!(is_template_coordinate_sorted(&stamped));
        assert!(!is_template_coordinate_sorted(&header));
    }

    #[test]
    fn test_header_as_template_coordinate_preserves_read_groups_and_refs() {
        let header_str = "@HD\tVN:1.6\tSO:coordinate\n\
                          @SQ\tSN:chr1\tLN:1000\n\
                          @RG\tID:rg1\tSM:sample1\n\
                          @PG\tID:prog1\tPN:tool\n";
        let header: Header = header_str.parse().expect("parse header");
        let stamped = header_as_template_coordinate(&header);
        assert!(is_template_coordinate_sorted(&stamped));
        assert!(stamped.reference_sequences().contains_key(b"chr1".as_slice()));
        assert!(stamped.read_groups().contains_key(b"rg1".as_slice()));
        assert_eq!(stamped.programs().as_ref().len(), 1);
    }

    // =========================================================================
    // Tests for reverse_buf_value with scalar types
    // =========================================================================

    #[test]
    fn test_reverse_buf_value_integer_unchanged() {
        let value = BufValue::from(42_i32);
        let reversed = reverse_buf_value(&value);
        assert_eq!(reversed, BufValue::from(42_i32));
    }

    #[test]
    fn test_reverse_buf_value_character_unchanged() {
        let value = BufValue::Character(b'X');
        let reversed = reverse_buf_value(&value);
        assert_eq!(reversed, BufValue::Character(b'X'));
    }

    // =========================================================================
    // Tests for revcomp_buf_value edge cases
    // =========================================================================

    #[test]
    fn test_revcomp_buf_value_ambiguous_bases_complemented() {
        // IUPAC ambiguity codes ARE complemented via the shared LUT (#491):
        // R<->Y, K<->M, S and W are self-complementary.
        let value = BufValue::from("RYSWKM".to_string());
        let revcomp = revcomp_buf_value(&value);
        if let BufValue::String(s) = revcomp {
            // complement "RYSWKM" -> "YRSWMK", reversed -> "KMWSRY".
            assert_eq!(s.to_string(), "KMWSRY");
        } else {
            panic!("Expected String");
        }
    }

    #[test]
    fn test_revcomp_buf_value_integer_unchanged() {
        let value = BufValue::from(42_i32);
        let revcomp = revcomp_buf_value(&value);
        assert_eq!(revcomp, BufValue::from(42_i32));
    }

    // =========================================================================
    // Tests for to_smallest_signed_int()
    // =========================================================================

    #[test]
    fn test_to_smallest_signed_int_fits_in_i8() {
        // Values that fit in i8 (-128 to 127) should be Int8
        assert_eq!(to_smallest_signed_int(0), BufValue::Int8(0));
        assert_eq!(to_smallest_signed_int(60), BufValue::Int8(60));
        assert_eq!(to_smallest_signed_int(127), BufValue::Int8(127));
        assert_eq!(to_smallest_signed_int(-128), BufValue::Int8(-128));
        assert_eq!(to_smallest_signed_int(-1), BufValue::Int8(-1));
    }

    #[test]
    fn test_to_smallest_signed_int_fits_in_i16() {
        // Values that fit in i16 but not i8 should be Int16
        assert_eq!(to_smallest_signed_int(128), BufValue::Int16(128));
        assert_eq!(to_smallest_signed_int(1000), BufValue::Int16(1000));
        assert_eq!(to_smallest_signed_int(32767), BufValue::Int16(32767));
        assert_eq!(to_smallest_signed_int(-129), BufValue::Int16(-129));
        assert_eq!(to_smallest_signed_int(-32768), BufValue::Int16(-32768));
    }

    #[test]
    fn test_to_smallest_signed_int_requires_i32() {
        // Values that require i32 should be Int32
        assert_eq!(to_smallest_signed_int(32768), BufValue::Int32(32768));
        assert_eq!(to_smallest_signed_int(100_000), BufValue::Int32(100_000));
        assert_eq!(to_smallest_signed_int(-32769), BufValue::Int32(-32769));
    }

    // =========================================================================
    // Tests for buf_value_to_smallest_signed_int()
    // =========================================================================

    #[test]
    fn test_buf_value_to_smallest_signed_int_from_uint8() {
        // UInt8 values should be converted to the smallest signed type
        let value = BufValue::UInt8(60);
        assert_eq!(buf_value_to_smallest_signed_int(&value), Some(BufValue::Int8(60)));

        let value = BufValue::UInt8(200);
        assert_eq!(buf_value_to_smallest_signed_int(&value), Some(BufValue::Int16(200)));
    }

    #[test]
    fn test_buf_value_to_smallest_signed_int_from_int8() {
        // Int8 values should stay as Int8
        let value = BufValue::Int8(60);
        assert_eq!(buf_value_to_smallest_signed_int(&value), Some(BufValue::Int8(60)));

        let value = BufValue::Int8(-50);
        assert_eq!(buf_value_to_smallest_signed_int(&value), Some(BufValue::Int8(-50)));
    }

    #[test]
    fn test_buf_value_to_smallest_signed_int_from_int16() {
        // Int16 values should be converted appropriately
        let value = BufValue::Int16(60);
        assert_eq!(buf_value_to_smallest_signed_int(&value), Some(BufValue::Int8(60)));

        let value = BufValue::Int16(1000);
        assert_eq!(buf_value_to_smallest_signed_int(&value), Some(BufValue::Int16(1000)));
    }

    #[test]
    fn test_buf_value_to_smallest_signed_int_from_int32() {
        // Int32 values should be converted appropriately
        let value = BufValue::Int32(60);
        assert_eq!(buf_value_to_smallest_signed_int(&value), Some(BufValue::Int8(60)));

        let value = BufValue::Int32(1000);
        assert_eq!(buf_value_to_smallest_signed_int(&value), Some(BufValue::Int16(1000)));

        let value = BufValue::Int32(100_000);
        assert_eq!(buf_value_to_smallest_signed_int(&value), Some(BufValue::Int32(100_000)));
    }

    #[test]
    fn test_buf_value_to_smallest_signed_int_non_integer_returns_none() {
        // Non-integer types should return None
        let value = BufValue::from("hello".to_string());
        assert_eq!(buf_value_to_smallest_signed_int(&value), None);

        let value = BufValue::Character(b'X');
        assert_eq!(buf_value_to_smallest_signed_int(&value), None);
    }
}

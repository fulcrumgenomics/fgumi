#![deny(unsafe_code)]

pub mod bin;
pub mod builder;
pub mod cigar;
pub mod fields;
pub mod hash;
pub mod overlap;
pub mod raw_bam_record;
pub mod sequence;
pub mod sort;
pub mod tags;

#[cfg(any(test, feature = "test-utils"))]
pub mod testutil;

#[cfg(feature = "noodles")]
pub mod indexed_reader;

#[cfg(feature = "noodles")]
pub mod noodles_compat;

// Re-exports — callers use fgumi_raw_bam::FooBar etc.
//
// Explicit named list now that fn flags() has been demoted to pub(crate).
// The `flags` entry below re-exports the pub mod (flag-bit constants).
pub use fields::{
    // -- constants --
    BAM_MAGIC,
    MIN_BAM_RECORD_LEN,
    // -- types --
    RawRecordMut,
    RawRecordView,
    TemplateCoordFields,
    TemplateCoordFlags,
    // -- field accessors (free functions) --
    aux_data_offset,
    aux_data_offset_from_record,
    aux_data_slice,
    // -- flag-bit constants module (pub mod, not fn) --
    flags,
    l_seq,
    mapq,
    mate_pos,
    mate_ref_id,
    nul_offset,
    pos,
    qual_offset,
    read_name,
    ref_id,
    seq_offset,
    // -- field mutators (free functions) --
    set_flags,
    set_mate_pos,
    set_mate_ref_id,
    set_pos,
    set_ref_id,
    set_template_length,
    tag_value_size,
    template_length,
};

// -- bin (reg2bin) --
pub use bin::{UNMAPPED_BIN, bin_from_raw_bam, reg2bin, set_bin_from_raw_bam};

// -- hash --
pub use hash::{fgbio_read_name_rank, htsjdk_murmur3_hash_unencoded_chars};

// -- builder --
pub use builder::{ReadNameTooLong, SamBuilder, UnmappedSamBuilder, write_framed_record};

// -- cigar --
#[cfg(feature = "noodles")]
pub use cigar::cigar_op_kind;
pub use cigar::{
    // -- typed CIGAR iteration --
    CigarKind,
    CigarOp,
    InvalidCigar,
    alignment_end_from_raw,
    alignment_start_from_raw,
    cigar_to_bytes_into,
    cigar_to_string_from_raw,
    clip_cigar_ops_raw,
    consumes_query,
    consumes_read,
    consumes_ref,
    get_cigar_ops,
    grouping_5prime_from_raw_bam,
    mate_unclipped_5prime,
    mate_unclipped_5prime_1based,
    query_length_from_cigar,
    read_pos_at_ref_pos_raw,
    reference_length_from_cigar,
    reference_length_from_raw_bam,
    reference_length_from_raw_bam_checked,
    try_cigar_to_bytes_into,
    unclipped_5prime_from_raw_bam,
    unclipped_5prime_raw,
};

// -- overlap --
pub use overlap::{
    PairOrientation, bases_extending_past_mate_ops, checked_bases_extending_past_mate_ops,
    is_fr_pair_with_mate_ops_raw, is_mapped_opposite_strand_pair_raw, is_primary_fr_pair_raw,
    num_bases_extending_past_mate_cigar_raw, num_bases_extending_past_mate_from_mc_raw,
    num_bases_extending_past_mate_raw, num_bases_extending_past_mate_vs_mate_raw,
    pair_orientation_raw, parse_cigar_string_ops, saturating_reference_length,
};

// -- raw_bam_record --
pub use raw_bam_record::{
    RawBamReader, RawBamWriter, RawRecord, read_block_size, read_raw_record, write_raw_record,
    write_raw_records,
};

// -- sequence --
pub use sequence::{
    BAM_BASE_TO_ASCII, extract_sequence, extract_sequence_into, get_base, get_qual, is_base_n,
    is_missing_quality, mask_base, pack_sequence_into, quality_scores_slice,
    quality_scores_slice_mut, set_base, set_qual,
};

// -- sort --
pub use sort::{compare_coordinate_raw, compare_names_raw, compare_queryname_raw, natural_compare};

// Re-export SamTag and AsTagBytes so callers can reach them through the raw-bam crate boundary.
pub use fgumi_tag::{AsTagBytes, SamTag};

// -- tags --
pub use tags::{
    ArrayTagRef, AuxStringTags, AuxTagsIter, BrokenTagError, RawTagsEditor, RawTagsMut,
    RawTagsView, TagBitset, TagEntry, TagKeySet, TagValue, TemplateAuxTags, TemplateCoordinateTag,
    append_i32_array_tag, append_raw_tag, append_signed_int_tag, array_tag_element_u16,
    array_tag_to_vec_u16, check_tags, decode_int_value, extract_aux_string_tags, extract_int_value,
    extract_template_aux_tags, find_array_tag, find_float_tag, find_int_tag, find_mc_tag_in_record,
    find_string_tag, find_string_tag_in_record, find_string_tag_position, find_tag_type,
    find_two_string_tags_in_record, find_uint8_tag, mark_half_mapped_far_end,
    normalize_int_tag_to_smallest_signed, read_tc_template_coordinate, remove_tag,
    reverse_array_tag_in_place, reverse_complement_string_tag_in_place,
    reverse_string_tag_in_place, update_int_tag, update_string_tag,
};

#[cfg(any(test, feature = "test-utils"))]
pub use testutil::*;

#[cfg(feature = "noodles")]
pub use noodles_compat::*;

#[cfg(feature = "noodles")]
pub use indexed_reader::{IndexedRawBamReader, RawQueryIter, UnmappedIter};

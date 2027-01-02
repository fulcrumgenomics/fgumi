//! BAM I/O factories and pipeline primitives for the fgumi family of crates.
//!
//! This crate provides the layer that bolts [`noodles`]' BAM record types onto fgumi's
//! faster libdeflate-backed BGZF I/O, plus a small set of pipeline primitives
//! (`ProgressTracker`, `ReorderBuffer`, `MemoryEstimate`) used to consume BAM streams
//! efficiently in parallel.
//!
//! Use this crate when you need to read or write BAM files at high throughput in a
//! pipeline that you want to keep independent of the rest of the fgumi binary.

#![deny(missing_docs)]
#![deny(unsafe_code)]

pub mod alignment_writer;
#[cfg(feature = "cram")]
pub mod cram_input;
pub mod format;
pub mod fs_mode;
pub mod grouping;
pub mod header;
pub mod library;
pub mod mem_estimate;
pub mod os_hints;
pub mod output;
pub mod paths;
pub mod pread;
pub mod prefetch_reader;
pub mod progress;
pub mod read_buffer;
pub mod reader;
pub mod reorder;
pub mod sam_input;
pub mod writer;

pub(crate) mod vendored;

#[cfg(feature = "cram")]
pub use alignment_writer::CramOutputPolicy;
pub use alignment_writer::{
    RawAlignmentWriter, create_raw_alignment_writer, validate_alignment_output,
};
pub use format::{FORMAT_PREFIX_LEN, InputFormat, classify_input};
pub use fs_mode::restamp_for_persist;
pub use grouping::{
    DecodedRecord, GroupKey, GroupKeyConfig, Grouper, KeyMode, compute_group_key_from_raw,
    key_and_umi_for_mode, key_for_mode, name_hash_key,
};
pub use library::{
    LibraryIndex, LibraryLookup, build_library_lookup, mixes_unknown_and_missing_library,
    named_unknown_read_groups, unknown_library,
};
pub use mem_estimate::MemoryEstimate;
pub use output::{OutputFile, OutputSink, close_buffered, open_output_sink, persist_after_close};
pub use paths::{
    bai_sidecar_path, crai_sidecar_path, is_cram_path, is_stdin_path, is_stdout_path,
    is_stream_input,
};
pub use progress::ProgressTracker;
pub use reader::{
    BamReaderAuto, BgzfReaderEnum, ChainedReader, FgumiBgzfReader, PipelineReaderOpts,
    RawBamReaderAuto, ReadStreams, TeeReader, create_bam_reader, create_bam_reader_for_pipeline,
    create_bam_reader_for_pipeline_with_opts, create_bam_reader_with_opts, create_raw_bam_reader,
    create_raw_bam_reader_from_stream_with_opts, create_raw_bam_reader_with_opts, make_bgzf_reader,
    open_normalized_input, read_header_and_replay, read_prefix,
};
pub use reorder::{DrainReady, ReorderBuffer};
pub use sam_input::{cram_input_unsupported, frame_unframed_bam, is_unframed_bam};
pub use writer::{
    AlignmentContext, BAI_MAX_REFERENCE_LENGTH, BaiBuilder, BaiReferenceTooLong, BamWriter,
    BgzfWriterEnum, IndexingBamWriter, RawBamWriter, bai_reference_too_long, create_bam_writer,
    create_indexing_bam_writer, create_optional_bam_writer, create_raw_bam_writer,
    ensure_bai_addressable, extract_alignment_context, open_output_writer, reject_cram_output,
    sam_header_text, write_bai_index, write_bai_index_with_mode, write_bai_sidecar,
    write_bam_header,
};

/// The message of a caught panic's `payload` (a `&str` or `String`, as
/// `panic!` makes), or `default` for any other payload: for a reader thread
/// that turns a panic into an error its consumer reports.
pub fn panic_message(payload: &(dyn std::any::Any + Send), default: &str) -> String {
    payload
        .downcast_ref::<&'static str>()
        .map(|s| (*s).to_string())
        .or_else(|| payload.downcast_ref::<String>().cloned())
        .unwrap_or_else(|| default.to_string())
}

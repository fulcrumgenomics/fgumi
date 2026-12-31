#![deny(unsafe_code)]

//! BAM-pipeline I/O layer for the fgumi typed-step pipeline.
//!
//! Provides the source, sink, and sort typed-step building blocks plus the
//! record-batch and BGZF-block buffer types shared across the fgumi pipeline:
//!
//!   * [`decode_budget`] — the memory allowance a source shares with the steps
//!     that decode its items.
//!   * [`source`] — BAM ingest steps ([`ReadBgzfBlocks`] and the
//!     `read_bam*` helpers) that turn a reader into decompressed blocks.
//!   * [`sink`] — BAM output steps ([`WriteBgzfFile`]).
//!   * [`sort`] — in-pipeline sort steps ([`SortBuffer`],
//!     [`SortSpillDecompress`], [`SortMerge`], and the spill and arena steps in
//!     the module).
//!   * [`types`] — the record-batch / decompressed-block buffers
//!     ([`RecordBatch`], [`DecompressedBlock`], [`BgzfBlock`], …) exchanged
//!     between steps.

pub mod boundaries;
pub mod decode_budget;
pub mod output_compress;
pub mod pread;
pub mod sink;
pub mod sort;
pub mod source;
#[cfg(any(test, feature = "test-utils"))]
mod test_hook;
pub mod types;

pub use fgumi_pipeline_core::HeaderHandle;
pub use sink::write_bgzf::{DeferredOpen, WriteBgzfFile};
pub use sort::{SortBuffer, SortMerge, SortSpillDecompress};
pub use source::read_bam::{
    BgzfBlockSource, DEFAULT_BLOCKS_PER_BATCH, ReadBgzfBlocks, SourcedBlock, read_bam,
    read_bam_auto, read_bam_from_reader, read_bam_stdin,
};
pub use types::{BgzfBlock, DecompressedBlock, RecordBatch, RecordBatchBuilder};

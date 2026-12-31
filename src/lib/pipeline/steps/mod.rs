//! Typed `Step` library.
//!
//! Layout:
//!
//! - `bgzf/`                    — BGZF compress/decompress
//! - `boundaries/`              — record-boundary discovery
//! - `correct/`                 — UMI correction against a known-UMI set
//! - `dedup_join.rs`            — `fgumi dedup`'s half-mapped join on stamped input
//! - `decoded_to_records.rs`    — flatten decoded (SAM-parsed) records back
//!   into records, for the sort ingest
//! - `group/`                   — template grouping (BAM, position, queryname, MI)
//! - `half_mapped_join.rs`      — what the two half-mapped join steps share
//! - `parse/`                   — record parsing
//! - `process.rs`               — closure-driven mid-steps (`Process`,
//!   `ProcessWithWorkerState`, `MiAssign`)
//! - `serialize.rs`             — record serialization
//! - `serialize_processed.rs`   — serialization for processed-template batches
//! - `sink/`                    — write-side step implementations
//! - `sort/`                    — sort-chain step re-exports
//! - `source/`                  — read-side step implementations (BAM/SAM/FASTQ)
//! - `tee.rs`                   — consensus-boundary byte tee (`TeeConsensus`)
//! - `templates_to_records.rs`  — flatten templates back into records
//! - `tuning.rs`                — per-chain byte/queue budgets
//! - `types.rs`                 — flowing data types (`HeapSize` + `Ordered`)
//!
//! `extract.rs` and the `align/` backend modules land here with the chain
//! builder (R2), which is their consumer: `extract.rs` needs `ExtractOptions`
//! (ported alongside) and `align/subprocess.rs` needs `crate::aligner` (ported
//! alongside).
//!
//! `coalesce.rs` (a `CoalesceBytes` byte-batching step with no caller anywhere,
//! upstream included) is *not* ported — it would be dead code.

pub mod align;
pub mod bgzf;
pub mod boundaries;
#[cfg(test)]
mod chain_tests;
pub mod correct;
pub mod decoded_to_records;
pub(crate) mod dedup_join;
pub mod extract;
pub mod group;
pub(crate) mod half_mapped_join;
pub mod parse;
pub mod process;
pub mod roundtrip;
pub mod serialize;
pub mod serialize_processed;
pub mod sink;
pub mod sort;
pub mod source;
pub mod tee;
pub mod templates_to_records;
pub mod tuning;
pub mod types;

pub use roundtrip::{RoundtripConfig, run_bam_roundtrip};
pub use tuning::BamPipelineTuning;
pub use types::{
    BamTemplateBatch, BgzfBlock, DecodedRecordBatch, DecompressedBlock, RecordBatch,
    RecordBatchBuilder,
};

#[cfg(test)]
mod tests;

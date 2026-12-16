#![deny(unsafe_code)]
// Clippy can misattribute large_stack_arrays to byte_offset 0 when monomorphizing
// generic code in test builds. Allow it crate-wide in test config since the actual
// allocations are heap-based (`vec![]`), not stack arrays.
#![cfg_attr(test, allow(clippy::large_stack_arrays))]

//! # fgumi - Fulcrum Genomics UMI Tools Library
//!
//! This library provides core functionality for working with Unique Molecular Identifiers (UMIs)
//! in sequencing data, including grouping, consensus calling, and quality filtering.
//!
//! ## Overview
//!
//! The fgumi library is organized into several key modules:
//!
//! ### Core Functionality
//!
//! - **[`umi`]** - UMI assignment strategies (identity, edit-distance, adjacency, paired)
//! - **[`consensus`]** - Consensus calling algorithms (simplex, duplex, vanilla)
//! - **[`sam`]** - SAM/BAM file utilities and alignment tag manipulation
//!
//! ### Utilities
//!
//! - [`fgumi_bam_io`] - BAM file I/O helpers for reading and writing (separate crate)
//! - **[`validation`]** - Input validation utilities for parameters and files
//! - [`fgumi_bam_io::progress`] - Progress tracking and logging (separate crate)
//! - **[`logging`]** - Enhanced logging utilities with formatting
//! - **[`metrics`]** - Structured metrics types and file writing utilities
//! - **[`rejection`]** - Rejection reason tracking and statistics
//!
//! ### Specialized Modules
//!
//! - **[`clipper`]** - Read clipping for overlapping pairs
//! - **[`template`]** - Template-based read grouping
//! - **[`reference`][mod@reference]** - Reference genome handling
//!
//! ## Quick Start
//!
//! ### Reading and Writing BAM Files
//!
//! ```no_run
//! use fgumi_bam_io::{create_bam_reader, create_bam_writer};
//!
//! # fn main() -> anyhow::Result<()> {
//! // Open input BAM and get header (path, threads)
//! let (mut reader, header) = create_bam_reader("input.bam", 1)?;
//!
//! // Create output BAM writer (path, header, threads, compression_level)
//! let mut writer = create_bam_writer("output.bam", &header, 1, 6)?;
//! # Ok(())
//! # }
//! ```
//!
//! ### Validating Input Files
//!
//! ```no_run
//! use fgumi_lib::validation::validate_file_exists;
//!
//! # fn main() -> anyhow::Result<()> {
//! // Validate input files exist with clear error messages
//! validate_file_exists("input.bam", "Input BAM")?;
//! validate_file_exists("reference.fa", "Reference FASTA")?;
//! # Ok(())
//! # }
//! ```
//!
//! ### Progress Tracking
//!
//! ```no_run
//! use fgumi_bam_io::progress::ProgressTracker;
//!
//! # fn main() -> anyhow::Result<()> {
//! let tracker = ProgressTracker::new("Processing records")
//!     .with_interval(100);
//!
//! for _i in 0..1000 {
//!     // Process one record...
//!     tracker.log_if_needed(1);  // Track incremental progress
//! }
//! tracker.log_final();  // Log final count if not exactly on interval
//! # Ok(())
//! # }
//! ```
//!
//! ### UMI Assignment
//!
//! ```
//! use fgumi_lib::umi::{IdentityUmiAssigner, UmiAssigner};
//!
//! let assigner = IdentityUmiAssigner::default();
//! let umis = vec!["ACGTACGT".to_string(), "ACGTACGT".to_string(), "TGCATGCA".to_string()];
//! let assignments = assigner.assign(&umis)?;
//! // With identity assignment, each unique UMI gets its own molecule ID
//! // So we have 2 unique molecule IDs (ACGTACGT and TGCATGCA)
//! assert_eq!(assignments.iter().collect::<std::collections::HashSet<_>>().len(), 2);
//! # Ok::<(), anyhow::Error>(())
//! ```
//!
//! ## Feature Highlights
//!
//! - **Type-safe BAM I/O** - Headers always paired with readers
//! - **Consistent validation** - Standardized error messages
//! - **Progress tracking** - Uniform logging across tools
//! - **Module organization** - Related functionality grouped logically
//! - **Comprehensive testing** - Extensive test suite ensuring correctness
//!
//! ## Architecture
//!
//! The library follows these design principles:
//!
//! - **Separation of concerns** - Modules have clear, focused responsibilities
//! - **Backward compatibility** - Re-exports maintain existing APIs
//! - **Testability** - Comprehensive unit and integration tests
//! - **Documentation** - All public items documented with examples
//!
//! ## Contributing
//!
//! When adding new functionality:
//!
//! 1. Add to appropriate module group (sam, umi, consensus, etc.)
//! 2. Include comprehensive documentation and examples
//! 3. Add unit tests covering edge cases
//! 4. Maintain backward compatibility via re-exports
//!
//! ## See Also
//!
//! - [fgbio](https://github.com/fulcrumgenomics/fgbio) - Scala implementation
//! - [noodles](https://github.com/zaeleus/noodles) - Rust bioinformatics I/O

pub mod aligner;
pub mod batch_weight;
pub mod commands;
pub mod version;
pub use fgumi_bgzf::reader as bgzf_reader;
pub use fgumi_bgzf::writer as bgzf_writer;
pub use fgumi_dna::bitenc;
pub use fgumi_sam::clipper;
pub mod consensus;
pub use fgumi_dna::dna;
pub mod errors;
pub mod fastq;
pub mod fastq_deinterleave;
pub mod fastq_parse;
pub mod grouper;
pub(crate) mod half_mapped;
pub(crate) mod hashing;
pub(crate) mod inline_metrics_collector;
pub mod logging;
pub mod metrics;
pub mod mi_group;
pub mod per_thread_accumulator;
pub mod pipeline;
pub use fgumi_consensus::phred;
pub mod read_info;
pub mod read_structure;
pub(crate) mod realign;
pub mod reference;
pub use fgumi_metrics::rejection;
pub mod sam;
pub mod scheduler_strategy;
pub mod sort;
pub mod system;
pub mod tag_reversal;
pub mod template;
pub mod template_filter;
pub mod termination;
pub mod umi;
pub mod validation;
pub mod variant_review;

#[cfg(feature = "simulate")]
pub mod simulate;

/// Items exposed only to the crate's own integration tests (feature `test-utils`); not part of
/// the supported API.
#[cfg(feature = "test-utils")]
#[doc(hidden)]
pub mod test_hooks {
    pub use crate::half_mapped::spill::btree_entry_bound;
}

// Re-export rejection tracking types for convenient access
pub use rejection::RejectionReason;

// Re-export commonly used SAM items for backward compatibility
pub use sam::alignment_tags;

// Re-export UMI items for backward compatibility
pub use umi::assigner;

// Re-export consensus items for backward compatibility
pub use consensus::caller as consensus_caller;
#[cfg(feature = "consensus")]
pub use consensus::duplex_caller as duplex_consensus_caller;
pub use consensus::filter as consensus_filter;
pub use consensus::overlapping as overlapping_consensus;
pub use consensus::simple_umi as simple_umi_consensus;
pub use consensus::tags as consensus_tags;
#[cfg(feature = "consensus")]
pub use consensus::vanilla_caller as vanilla_consensus_caller;

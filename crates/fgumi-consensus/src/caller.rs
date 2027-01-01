//! # Consensus Calling Infrastructure
//!
//! This module provides the core trait and supporting structures for consensus calling algorithms
//! that generate high-quality consensus reads from groups of raw reads sharing the same UMI.
//!
//! ## Overview
//!
//! Consensus calling is the process of combining multiple raw sequencing reads from the same
//! source molecule (identified by a shared UMI) into a single, higher-quality consensus read.
//! By comparing bases across all reads at each position, consensus calling can:
//!
//! - Correct random sequencing errors
//! - Assign quality scores that reflect the confidence in each consensus base
//! - Filter out reads that don't meet quality thresholds
//! - Track detailed statistics about the consensus process
//!
//! ## Consensus Calling Process
//!
//! The typical workflow for consensus calling:
//!
//! 1. **Grouping**: Reads are grouped by UMI (molecule ID), typically after UMI assignment
//! 2. **Filtering**: Reads within each group are filtered based on quality criteria:
//!    - Remove unmapped reads (if requiring mapped reads)
//!    - Remove secondary/supplementary alignments
//!    - Remove reads with too many N bases
//!    - Remove reads failing QC flags
//!    - Filter minority alignments (reads mapping to different locations than consensus)
//! 3. **Consensus Calling**: For each position in the read:
//!    - Collect all observed bases and their quality scores
//!    - Use a likelihood-based model to determine the most likely true base
//!    - Calculate a consensus quality score reflecting confidence
//! 4. **Output**: Generate consensus read(s) with:
//!    - Consensus sequence and quality scores
//!    - Metadata tags describing depth, error rates, and per-base statistics
//!
//! ## Likelihood-Based Quality Model
//!
//! Consensus calling uses Bayesian inference to call bases and assign quality scores:
//!
//! **For each candidate base** (A, C, G, T), we calculate the likelihood of observing all
//! the data given that the true base is that candidate:
//!
//! ```text
//! L(B|data) = P(obs_1|B) * P(obs_2|B) * ... * P(obs_n|B)
//! ```
//!
//! Where for each observation:
//! - If observed base matches candidate: `P(obs|B) = 1 - error_rate`
//! - If observed base differs: `P(obs|B) = error_rate / 3`
//!
//! **Quality score calculation**: After normalizing likelihoods to get posterior probabilities,
//! the consensus quality is derived from the Phred-scaled error probability:
//!
//! ```text
//! Q = -10 * log10(P_error)
//! ```
//!
//! Where `P_error = 1 - P(most_likely_base)`.
//!
//! **Error rate priors**: The model incorporates two error rates:
//! - **Pre-UMI error rate**: The base error rate in the original molecule (before amplification)
//! - **Post-UMI error rate**: Additional errors introduced during sequencing
//!
//! These are combined to model the total error rate for each observation.
//!
//! ## Rejection Reasons
//!
//! Reads can be filtered out for various reasons during consensus calling. The `RejectionReason`
//! enum documents why each read was excluded:
//!
//! - **`InsufficientReads`**: Group has fewer than minimum required reads for consensus
//! - **`QualityTooLow`**: Read has average quality below threshold
//! - **`FragmentRead`**: Unpaired read when paired reads are required
//! - **Unmapped**: Read is unmapped when mapped reads are required
//! - **`SecondaryOrSupplementary`**: Read is not a primary alignment
//! - **`TooManyNs`**: Read contains excessive N bases
//! - **`MinorityAlignment`**: Read maps to different location than consensus alignment
//! - **`FailedQC`**: Read has failed QC flag set
//! - **`MissingUmi`**: Read lacks required UMI tag
//! - **`QualityTrimmed`**: Read was trimmed below acceptable length
//!
//! These rejection reasons enable detailed QC reporting and help diagnose library preparation
//! or sequencing issues.
//!
//! ## Implementing Custom Consensus Callers
//!
//! To implement a custom consensus caller, implement the `ConsensusCaller` trait:
//!
//! ```text
//! use fgumi_consensus::caller::{ConsensusCaller, ConsensusCallingStats, ConsensusOutput};
//! use fgumi_raw_bam::RawRecord;
//! use anyhow::Result;
//!
//! pub struct MyConsensusCaller {
//!     stats: ConsensusCallingStats,
//!     // ... other fields
//! }
//!
//! impl ConsensusCaller for MyConsensusCaller {
//!     fn consensus_reads(&mut self, records: Vec<RawRecord>) -> Result<ConsensusOutput> {
//!         // Each RawRecord is a raw BAM record (without block_size prefix)
//!         self.stats.record_input(records.len());
//!
//!         // ... filter reads, call consensus, write into output ...
//!
//!         self.stats.record_consensus();
//!         Ok(output)
//!     }
//!
//!     fn total_reads(&self) -> usize { self.stats.total_reads }
//!     fn total_filtered(&self) -> usize { self.stats.filtered_reads }
//!     fn consensus_reads_constructed(&self) -> usize { self.stats.consensus_reads }
//!     fn statistics(&self) -> ConsensusCallingStats { self.stats.clone() }
//!     fn log_statistics(&self) { /* ... */ }
//! }
//! ```
//!
//! ## Usage Patterns
//!
//! ### Basic Consensus Calling
//!
//! ```text
//! use fgumi_consensus::vanilla_caller::VanillaUmiConsensusCaller;
//! use fgumi_consensus::caller::ConsensusCaller;
//! use fgumi_raw_bam::RawRecord;
//!
//! // Create consensus caller
//! let mut caller = VanillaUmiConsensusCaller::new(
//!     "consensus".to_string(),  // read name prefix
//!     "RG1".to_string(),         // read group ID
//!     options,                   // configuration options
//! );
//!
//! // Process a group of raw BAM records with the same UMI
//! let records: Vec<RawRecord> = vec![raw_record1, raw_record2, raw_record3];
//! let consensus = caller.consensus_reads(records)?;
//!
//! // Check statistics
//! println!("Consensus reads: {}", caller.consensus_reads_constructed());
//! println!("Filtered reads: {}", caller.total_filtered());
//! caller.log_statistics();
//! ```
//!
//! ### Tracking Rejection Reasons
//!
//! ```text
//! let stats = caller.statistics();
//! println!("Total reads processed: {}", stats.total_reads);
//! println!("Consensus reads generated: {}", stats.consensus_reads);
//!
//! // Break down rejections by reason
//! for (reason, count) in &stats.rejection_reasons {
//!     println!("  {}: {}", reason.description(), count);
//! }
//! ```
//!
//! ## See Also
//!
//! - `vanilla_caller`: Standard single-strand consensus implementation
//! - `duplex_caller`: Two-stage consensus for duplex sequencing
//! - `base_builder`: Core likelihood-based consensus base calling logic

use anyhow::Result;
use fgumi_raw_bam::RawRecord;
use noodles::sam::Header;
use std::collections::HashMap;

/// Pre-serialized consensus output.
///
/// Contains concatenated BAM records (each prefixed with 4-byte `block_size`)
/// ready for direct BGZF compression, bypassing noodles encoding.
#[derive(Default)]
pub struct ConsensusOutput {
    /// Concatenated BAM records with `block_size` prefixes.
    pub data: Vec<u8>,
    /// Number of consensus records in the buffer.
    pub count: usize,
}

impl ConsensusOutput {
    /// Creates a new empty `ConsensusOutput`.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Appends another `ConsensusOutput`'s data to this one (copies).
    pub fn extend(&mut self, other: &ConsensusOutput) {
        self.data.extend_from_slice(&other.data);
        self.count += other.count;
    }

    /// Merges another `ConsensusOutput` by moving its data (avoids copy).
    pub fn merge(&mut self, mut other: ConsensusOutput) {
        self.data.append(&mut other.data);
        self.count += other.count;
    }

    /// Estimated heap memory owned by this `ConsensusOutput`, in bytes.
    ///
    /// Returned value is the sum of every owned heap allocation this struct
    /// holds (currently `data.capacity()`). Callers in batch
    /// `MemoryEstimate` impls (`SimplexProcessedBatch`,
    /// `DuplexProcessedBatch`, `CodecProcessedBatch`) call this method
    /// rather than reaching into `data.capacity()` directly, so any future
    /// owned heap field added here is accounted for in pipeline
    /// backpressure without touching every consumer.
    #[must_use]
    pub fn estimate_heap_size(&self) -> usize {
        self.data.capacity()
    }
}

/// The main trait for consensus callers that generate consensus reads from groups of raw reads.
///
/// All consensus callers operate on [`RawRecord`] values to avoid the overhead of noodles
/// `RecordBuf` parsing. Each record is a complete BAM record without the 4-byte `block_size`
/// prefix.
pub trait ConsensusCaller: Send + Sync {
    /// Takes a group of raw-byte BAM records with the same UMI and generates consensus reads.
    ///
    /// # Arguments
    /// * `records` - Raw BAM records from the same source molecule (same MI tag)
    ///
    /// # Returns
    /// Pre-serialized consensus output (may be empty if the group doesn't meet minimum requirements)
    ///
    /// # Errors
    ///
    /// Returns an error if BAM record parsing fails or consensus calling encounters an
    /// unrecoverable issue (e.g., malformed tags, invalid CIGAR).
    fn consensus_reads(&mut self, records: Vec<RawRecord>) -> Result<ConsensusOutput>;

    /// Returns the total number of input reads examined by the consensus caller
    fn total_reads(&self) -> usize;

    /// Returns the total number of reads filtered/rejected for any reason
    fn total_filtered(&self) -> usize;

    /// Returns the number of consensus reads constructed by this caller
    fn consensus_reads_constructed(&self) -> usize;

    /// Returns statistics about the consensus calling process
    fn statistics(&self) -> ConsensusCallingStats;

    /// Logs statistics about consensus calling to the logger
    fn log_statistics(&self);
}

/// Statistics tracked during consensus calling
#[derive(Debug, Clone)]
pub struct ConsensusCallingStats {
    /// Total number of input reads processed
    pub total_reads: usize,
    /// Number of consensus *reads* generated — not templates. A caller that emits both ends
    /// of a pair contributes two (see [`ConsensusCallingStats::record_consensus_pair`]); a
    /// fragment contributes one. The count is meant to equal the records written to the
    /// output BAM.
    pub consensus_reads: usize,
    /// Number of reads filtered/rejected
    pub filtered_reads: usize,
    /// Breakdown of rejection reasons
    pub rejection_reasons: HashMap<RejectionReason, usize>,
    /// Molecules with no fully mapped pair called from the mapped reads of their half-mapped
    /// pairs (see [`ConsensusCallingStats::record_half_mapped_rescue`]).
    pub half_mapped_molecules_rescued: usize,
    /// Unpaired consensus reads written for rescued molecules with reads at one end only; each is
    /// also counted in `consensus_reads`.
    pub half_mapped_fragments: usize,
}

impl ConsensusCallingStats {
    /// Creates a new empty statistics object
    #[must_use]
    pub fn new() -> Self {
        Self {
            total_reads: 0,
            consensus_reads: 0,
            filtered_reads: 0,
            rejection_reasons: HashMap::new(),
            half_mapped_molecules_rescued: 0,
            half_mapped_fragments: 0,
        }
    }

    /// Records that reads were rejected for a given reason
    pub fn record_rejection(&mut self, reason: RejectionReason, count: usize) {
        self.filtered_reads += count;
        *self.rejection_reasons.entry(reason).or_insert(0) += count;
    }

    /// Records that a consensus read was created
    pub fn record_consensus(&mut self) {
        self.consensus_reads += 1;
    }

    /// Records that a consensus read pair (R1 and R2) was created.
    ///
    /// `consensus_reads` counts emitted *reads*, not templates, so a caller that
    /// emits both ends of a pair must record two.
    pub fn record_consensus_pair(&mut self) {
        self.consensus_reads += 2;
    }

    /// Records a molecule with no fully mapped pair that was called from the mapped reads of its
    /// half-mapped pairs: as one unpaired consensus read if `fragment`, else as a pair. The
    /// consensus reads themselves are recorded separately.
    pub fn record_half_mapped_rescue(&mut self, fragment: bool) {
        self.half_mapped_molecules_rescued += 1;
        self.half_mapped_fragments += usize::from(fragment);
    }

    /// Records that input reads were processed
    pub fn record_input(&mut self, count: usize) {
        self.total_reads += count;
    }

    /// Merges statistics from another instance into this one
    pub fn merge(&mut self, other: &ConsensusCallingStats) {
        self.total_reads += other.total_reads;
        self.consensus_reads += other.consensus_reads;
        self.filtered_reads += other.filtered_reads;
        self.half_mapped_molecules_rescued += other.half_mapped_molecules_rescued;
        self.half_mapped_fragments += other.half_mapped_fragments;
        for (reason, count) in &other.rejection_reasons {
            *self.rejection_reasons.entry(*reason).or_insert(0) += count;
        }
    }
}

impl Default for ConsensusCallingStats {
    fn default() -> Self {
        Self::new()
    }
}

/// Logs standard consensus calling statistics.
///
/// This is a helper function to reduce duplication across consensus caller implementations.
pub fn log_consensus_statistics(caller_name: &str, stats: &ConsensusCallingStats) {
    log::info!("{caller_name} Consensus Calling Statistics:");
    log::info!("  Total input reads: {}", stats.total_reads);
    log::info!("  Consensus reads generated: {}", stats.consensus_reads);
    log::info!("  Reads filtered: {}", stats.filtered_reads);

    if !stats.rejection_reasons.is_empty() {
        log::info!("  Rejection reasons:");
        for (reason, count) in &stats.rejection_reasons {
            log::info!("    {reason:?}: {count}");
        }
    }
}

/// Calculates error rate from depths and errors arrays.
///
/// This is the standard formula used across all consensus callers:
/// `total_errors / total_depth`
///
/// Returns 0.0 if total depth is zero.
#[must_use]
#[expect(
    clippy::cast_precision_loss,
    reason = "u32 values from u16 sums are small enough for f32 precision"
)]
pub fn calculate_error_rate(depths: &[u16], errors: &[u16]) -> f32 {
    let total_depth: u32 = depths.iter().map(|&d| u32::from(d)).sum();
    if total_depth == 0 {
        return 0.0;
    }
    let total_errors: u32 = errors.iter().map(|&e| u32::from(e)).sum();
    total_errors as f32 / total_depth as f32
}

/// fgbio's `Short` per-base depth ceiling (`i16::MAX` = 32767).
///
/// fgumi stores per-base depths in `u16` (max 65535), but fgbio stores them in a
/// `Short` `Array` capped at `Short.MaxValue`, and derives every scalar depth tag
/// (`cD`/`aD`/`bD` and the `cM`/`aM`/`bM` minima) from those already-capped arrays.
pub const FGBIO_SHORT_DEPTH_MAX: u16 = i16::MAX.unsigned_abs(); // 32_767

/// Clamp one raw per-base depth to fgbio's `Short` ceiling before it contributes to a
/// scalar consensus depth tag, so `min`/`max`/sum over per-base depths reproduce fgbio
/// exactly (fgbio caps each per-base depth in its `Array[Short]`, then takes
/// `.max`/`.min`; for the duplex combined depth it caps each strand's per-base value
/// *before* summing). Returns `i32` so a summed duplex value cannot overflow.
#[must_use]
pub fn clamp_per_base_to_fgbio_short(depth: u16) -> i32 {
    i32::from(depth.min(FGBIO_SHORT_DEPTH_MAX))
}

/// Clamp a combined per-base duplex error count to fgbio's `Short` ceiling, matching
/// fgbio's per-base `errors` `Array[Short]` (capped at 32767 at storage).
///
/// The duplex and codec callers combine two single-strand consensuses per base, summing
/// each strand's per-base error (`ea + eb`, and the disagreement `ea + (db - eb)` /
/// `eb + (da - ea)` variants). Both callers build those strands through
/// `VanillaUmiConsensusCaller::consensus_call`, which already caps each per-base depth and
/// error at the `Short` ceiling at push, so in the real pipeline every term is `<= 32767`
/// and the combined sum is `<= 65534` (fits `u16`). This is therefore a **defensive**
/// bound: it is computed in a wider signed type and saturated so a hypothetical
/// above-ceiling strand value can never overflow the `u16` per-base error store or wrap
/// negative, exactly as fgbio's `Short` array would saturate. The downstream `cE`
/// numerator re-clamps to the same ceiling, so this changes only the stored intermediate,
/// never the emitted tag.
#[must_use]
pub fn clamp_combined_error_to_fgbio_short(error_sum: i64) -> u16 {
    // The clamp bounds the value to `[0, 32767]`, which always fits `u16`; the `unwrap_or`
    // fallback (the ceiling itself) is unreachable and keeps this panic-free.
    u16::try_from(error_sum.clamp(0, i64::from(FGBIO_SHORT_DEPTH_MAX)))
        .unwrap_or(FGBIO_SHORT_DEPTH_MAX)
}

/// Reasons why reads might be rejected and not used in consensus calling
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum RejectionReason {
    /// Fragment read (unpaired) when paired reads are required
    FragmentRead,
    /// Fewer than minimum required reads
    InsufficientReads,
    /// Read failed quality filters
    QualityTooLow,
    /// Read is unmapped when mapped reads are required
    Unmapped,
    /// Read is mapped when unmapped reads are required
    Mapped,
    /// Read has too many Ns in the sequence
    TooManyNs,
    /// Reads do not share the same alignment (minority alignment)
    MinorityAlignment,
    /// Read is a secondary or supplementary alignment
    SecondaryOrSupplementary,
    /// Read failed QC
    FailedQC,
    /// Read has no UMI tag
    MissingUmi,
    /// Read was quality-trimmed below acceptable length
    QualityTrimmed,
    /// Read has zero length after masking low quality bases (all bases became N)
    ZeroLengthAfterTrimming,
    /// No aligned R1/R2 overlap or too few positions supported by both SS consensuses (CODEC)
    InsufficientOverlap,
    /// Only one of R1/R2 consensus was generated (orphan)
    OrphanConsensus,
    /// The two strands disagree about an indel inside the region they both align, so their
    /// query bases cannot be laid out on one axis (codec)
    IndelErrorBetweenStrands,
    /// Overlap clipping failed: the computed consensus length is shorter than a
    /// single-strand consensus, so the overlapping ends could not be clipped
    /// (codec; fgbio `CodecConsensusCaller.scala:243` `ClipOverlapFailed`).
    ClipOverlapFailed,
    /// Too many disagreements between the top/bottom strands of a duplex
    /// (codec; fgbio `CodecConsensusCaller.scala:255` `HighDuplexDisagreement`).
    HighDuplexDisagreement,
    /// Enough reads, but only of one strand where both are required (duplex)
    SingleStrandOnly,
    /// Potential collision
    PotentialCollision,
    /// Template did not have a single primary FR pair of reads (codec)
    NotPrimaryFrPair,
    /// Read was discarded by consensus downsampling (a deliberate `--max-reads` cap, not a
    /// quality or alignment failure). Counted so `raw_reads_used` excludes it and routed to
    /// the `--rejects` output (fgumi#724).
    Downsampled,
    /// The two strands' alignments dovetail (each runs past the far end of the other), so the
    /// legacy `[neg.start, pos.end]` overlap window rejects them with no indel present. Only
    /// produced by the codec caller under `--legacy-overlap-window`; the corrected default
    /// mode never rejects a pair for dovetailing. Replaces the misleading `IndelErrorBetweenStrands` label
    /// that fgbio before fgbio#1174 used for the same pairs (fgumi#761,
    /// fulcrumgenomics/fgbio#1173).
    Dovetail,
    /// Other unspecified reason
    Other,
}

impl RejectionReason {
    /// Returns a single character code for the rejection reason (for tagging rejected reads)
    #[must_use]
    pub fn code(&self) -> char {
        match self {
            Self::FragmentRead => 'F',
            Self::InsufficientReads => 'I',
            Self::QualityTooLow => 'Q',
            Self::Unmapped => 'U',
            Self::Mapped => 'M',
            Self::TooManyNs => 'N',
            Self::MinorityAlignment => 'A',
            Self::SecondaryOrSupplementary => 'S',
            Self::FailedQC => 'f',
            Self::MissingUmi => 'u',
            Self::QualityTrimmed => 'T',
            Self::ZeroLengthAfterTrimming => 'Z',
            Self::InsufficientOverlap => 'V',
            Self::OrphanConsensus => 'P',
            Self::IndelErrorBetweenStrands => 'D',
            Self::ClipOverlapFailed => 'L',
            Self::HighDuplexDisagreement => 'H',
            Self::SingleStrandOnly => 's',
            Self::PotentialCollision => 'C',
            Self::NotPrimaryFrPair => 'R',
            Self::Downsampled => 'd',
            Self::Dovetail => 'w',
            Self::Other => 'O',
        }
    }

    /// Returns a human-readable description of the rejection reason
    #[must_use]
    pub fn description(&self) -> &'static str {
        match self {
            Self::FragmentRead => "Fragment read when paired required",
            Self::InsufficientReads => "Insufficient reads for consensus",
            Self::QualityTooLow => "Quality too low",
            Self::Unmapped => "Read is unmapped",
            Self::Mapped => "Read is mapped",
            Self::TooManyNs => "Too many Ns in sequence",
            Self::MinorityAlignment => "Minority alignment",
            Self::SecondaryOrSupplementary => "Secondary or supplementary alignment",
            Self::FailedQC => "Failed QC",
            Self::QualityTrimmed => "Quality-trimmed below acceptable length",
            Self::ZeroLengthAfterTrimming => "Zero length after masking low quality bases",
            Self::MissingUmi => "Missing UMI tag",
            Self::InsufficientOverlap => {
                "No aligned R1/R2 overlap or too few duplex-supported consensus bases"
            }
            Self::OrphanConsensus => "Only one of R1 or R2 consensus generated",
            Self::IndelErrorBetweenStrands => "Overlap boundary lands in indel between strands",
            Self::ClipOverlapFailed => "Overlap clipping failed (consensus shorter than a strand)",
            Self::HighDuplexDisagreement => "Too many disagreements between top/bottom strands",
            Self::SingleStrandOnly => "Reads of one strand only where both are required",
            Self::PotentialCollision => {
                "Potential collisions (reads with the same MI but different strands)"
            }
            Self::NotPrimaryFrPair => "Template did not have a single primary FR pair of reads",
            Self::Downsampled => "Downsampled to the maximum reads per consensus",
            Self::Dovetail => "Alignments dovetail (rejected only under the legacy overlap window)",
            Self::Other => "Other reason",
        }
    }

    /// Converts this caller-specific rejection reason to the centralized rejection tracking reason.
    ///
    /// This enables unified rejection tracking across all modules while maintaining backward
    /// compatibility with existing code.
    #[must_use]
    pub fn to_centralized(&self) -> fgumi_metrics::rejection::RejectionReason {
        use fgumi_metrics::rejection::RejectionReason as CentralReason;
        match self {
            Self::InsufficientReads | Self::Other => CentralReason::InsufficientSupport,
            Self::TooManyNs => CentralReason::ExcessiveNBases,
            Self::MinorityAlignment => CentralReason::MinorityAlignment,
            Self::QualityTooLow | Self::QualityTrimmed => CentralReason::LowBaseQuality,
            Self::FailedQC => CentralReason::NotPassingFilter,
            Self::MissingUmi => CentralReason::MissingUmi,
            // A fragment/unpaired read supplied to the duplex/codec caller maps to
            // fgbio's NonPairedReads reason (UmiConsensusCaller.scala:81).
            Self::FragmentRead => CentralReason::NonPairedReads,
            Self::Unmapped | Self::Mapped | Self::SecondaryOrSupplementary => {
                CentralReason::NoValidAlignment
            }
            // fgbio's codec caller counts these as `r1_r2_overlap_too_short` and
            // `indel_error_between_strands` (UmiConsensusCaller.scala:84-85),
            // not as generic insufficient-support / no-valid-alignment.
            Self::InsufficientOverlap => CentralReason::R1R2OverlapTooShort,
            Self::IndelErrorBetweenStrands => CentralReason::IndelErrorBetweenStrands,
            // fgbio's codec caller counts these as `clip_overlap_failed` and
            // `high_duplex_disagreement` (CodecConsensusCaller.scala:243,255).
            Self::ClipOverlapFailed => CentralReason::ClipOverlapFailed,
            Self::HighDuplexDisagreement => CentralReason::HighDuplexDisagreement,
            Self::ZeroLengthAfterTrimming => CentralReason::ZeroBasesPostTrimming,
            Self::OrphanConsensus => CentralReason::OrphanConsensus,
            Self::SingleStrandOnly => CentralReason::SameStrandOnly,
            Self::PotentialCollision => CentralReason::DuplicateUmi,
            Self::NotPrimaryFrPair => CentralReason::NotPrimaryFrPair,
            // fgumi-specific: fgbio has no downsampled rejection metric yet
            // (fulcrumgenomics/fgbio#1166, #1167), so this diverges from fgbio under a cap.
            Self::Downsampled => CentralReason::Downsampled,
            // fgumi-specific: only produced under `--legacy-overlap-window`. fgbio before
            // fgbio#1174 bucketed these dovetail rejections under `indel_error_between_strands`;
            // fgumi labels them honestly instead, so the legacy-window stats diverge from that
            // fgbio here (fgumi#761).
            Self::Dovetail => CentralReason::Dovetail,
        }
    }
}

/// Writes the consensus read name `"<read_name_prefix>:<umi>"` into `buf`, replacing whatever
/// it held before.
///
/// Every consensus caller (vanilla, duplex, CODEC) names its output reads this way, once per
/// emitted record. Sharing one implementation keeps the three callers from drifting, and
/// writing into a caller-owned buffer instead of building a fresh `String` with `format!`
/// keeps the name off the allocator on a path that runs once per output record.
///
/// # Arguments
/// * `buf` - Reusable buffer that receives the read name
/// * `read_name_prefix` - Prefix shared by every consensus read (see [`make_prefix_from_header`])
/// * `umi` - Molecule identifier that distinguishes this consensus read
pub fn write_consensus_read_name(buf: &mut Vec<u8>, read_name_prefix: &str, umi: &str) {
    buf.clear();
    buf.reserve(read_name_prefix.len() + 1 + umi.len());
    buf.extend_from_slice(read_name_prefix.as_bytes());
    buf.push(b':');
    buf.extend_from_slice(umi.as_bytes());
}

/// Context for a consensus read name that BAM cannot represent.
///
/// The builder's own `ReadNameTooLong` reports the length and the limit but not *which*
/// consensus group hit it. The UMI is input-derived, so on a large batch job a single
/// malformed molecule identifier otherwise aborts the run with no way to find it. `name` is
/// the fully-built consensus read name (see [`write_consensus_read_name`]), so it identifies
/// the group by both prefix and UMI. A long name is truncated to a bounded head AND tail so
/// it stays readable, and so the identifying bytes survive at *either* end: the read-group
/// prefix leads and the UMI trails (see [`write_consensus_read_name`]). Showing only the head
/// would drop the UMI — the very identifier this context exists to surface — for two groups
/// that share a prefix. The tail is bounded too, so a name that is over-long *because* of an
/// input-derived UMI cannot produce a multi-kilobyte line.
///
/// Shared by all three callers (vanilla, duplex, CODEC) for the same reason the name-writing
/// itself is: three copies of this drift.
#[must_use]
pub fn consensus_read_name_too_long_context(name: &[u8]) -> String {
    format!("could not write the consensus record for read {}", render_bounded_read_name(name))
}

/// Render a read name for a diagnostic, bounded at both ends.
///
/// A name within the budget is shown whole; a longer one becomes `head...tail` with the
/// `(name shown truncated)` marker, retaining the leading `HEAD` and trailing `TAIL` bytes so
/// distinguishing content at either end survives. `HEAD + TAIL` equals the whole-name budget,
/// so a name at the budget is shown in full and the boundary is exact.
fn render_bounded_read_name(name: &[u8]) -> String {
    const HEAD: usize = 44;
    const TAIL: usize = 20;
    if name.len() <= HEAD + TAIL {
        return format!("'{}'", String::from_utf8_lossy(name));
    }
    let head = String::from_utf8_lossy(&name[..HEAD]);
    let tail = String::from_utf8_lossy(&name[name.len() - TAIL..]);
    format!("'{head}...{tail}' (name shown truncated)")
}

/// Creates a read name prefix from the SAM header read groups.
///
/// This matches fgbio's `makePrefixFromSamHeader` behavior:
/// - Extracts library names from all read groups (or read group ID if no library)
/// - Sorts and deduplicates the library names
/// - Joins them with `|` if total length <= 200 characters
/// - Otherwise uses a hash of the joined string
#[must_use]
pub fn make_prefix_from_header(header: &Header) -> String {
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    use std::collections::hash_map::DefaultHasher;
    use std::hash::{Hash, Hasher};

    let mut ids: Vec<String> = header
        .read_groups()
        .iter()
        .map(|(rg_id, rg_map)| {
            // Try to get library name, fall back to read group ID
            rg_map
                .other_fields()
                .get(&rg_tag::LIBRARY)
                .map_or_else(|| rg_id.to_string(), std::string::ToString::to_string)
        })
        .collect();

    ids.sort();
    ids.dedup();

    // Calculate total length including separators
    let total_len: usize = ids.iter().map(String::len).sum::<usize>() + ids.len().saturating_sub(1);

    if total_len <= 200 {
        ids.join("|")
    } else {
        // Use hash if too long (similar to fgbio's Murmur3 hash)
        let joined = ids.join("|");
        let mut hasher = DefaultHasher::new();
        joined.hash(&mut hasher);
        format!("{:x}", hasher.finish())
    }
}

/// Selects which of `ranks` survive a cap of `max_reads`, returning their indices in
/// ascending (input) order.
///
/// The lowest-ranking entries are kept, where rank is the fgbio-compatible Murmur3 hash of
/// the read name (see [`fgumi_raw_bam::hash::fgbio_read_name_rank`]). Ranks are compared as
/// **signed** `i32`, matching fgbio's Scala `Int` — about half of all read names rank
/// negative, so an unsigned comparison would silently reorder them. The selection sort is
/// **stable**, matching Scala's `sortInPlaceBy`, so tied ranks resolve to input order.
///
/// The returned indices are re-sorted ascending after truncation so callers emit records in
/// input order. That second sort orders *indices*, not ranks, and is independent of the
/// selection above.
///
/// Callers pass ranks already stamped on their records rather than hashing here: Rust's
/// `sort_by_key` may evaluate its key closure more than once per element, so hashing inside
/// it would re-hash per comparison.
pub(crate) fn select_lowest_ranking(ranks: &[i32], max_reads: usize) -> Vec<usize> {
    let mut indices: Vec<usize> = (0..ranks.len()).collect();
    if ranks.len() <= max_reads {
        return indices;
    }
    indices.sort_by_key(|&i| ranks[i]);
    indices.truncate(max_reads);
    indices.sort_unstable();
    indices
}

#[cfg(test)]
mod tests {
    use super::*;
    use fgumi_metrics::rejection::RejectionReason as CentralReason;
    use proptest::prelude::*;
    use rstest::rstest;
    use std::collections::HashSet;

    /// The scalar depth-tag clamp mirrors fgbio's `Short` per-base ceiling: values at or
    /// below 32767 pass through; anything above (up to `u16::MAX`) saturates at 32767,
    /// never truncating to a negative or wrapped value.
    #[rstest]
    #[case::zero(0, 0)]
    #[case::small(5, 5)]
    #[case::at_ceiling(32_767, 32_767)]
    #[case::just_above(32_768, 32_767)]
    #[case::deep(40_000, 32_767)]
    #[case::u16_max(65_535, 32_767)]
    fn test_clamp_per_base_to_fgbio_short(#[case] input: u16, #[case] expected: i32) {
        assert_eq!(clamp_per_base_to_fgbio_short(input), expected);
    }

    /// A name with a recognizable leading and trailing token, padded to `total` bytes, so a
    /// truncated rendering can be checked for retaining *both* ends.
    fn tagged_name(total: usize) -> Vec<u8> {
        const LEAD: &[u8] = b"LEADmarker"; // 10 bytes — stands in for the read-group prefix
        const TAIL: &[u8] = b"tailUMI0"; //   8 bytes — stands in for the UMI at the tail
        assert!(total >= LEAD.len() + TAIL.len());
        let mut v = Vec::with_capacity(total);
        v.extend_from_slice(LEAD);
        v.resize(total - TAIL.len(), b'x');
        v.extend_from_slice(TAIL);
        v
    }

    /// The context must name the offending consensus read, and stay readable when the name is
    /// long — which, for a `ReadNameTooLong` failure, it always is (255+ bytes by definition).
    /// A truncated name must retain its head (read-group prefix) AND tail (UMI), so two groups
    /// that differ only in their UMI stay distinguishable.
    #[rstest]
    // Within budget: shown whole (both tokens present verbatim), no marker.
    #[case::short(b"LEADmarker:AAA-tailUMI0".to_vec(), false)]
    // Exactly at the 64-byte whole-name budget: still shown whole.
    #[case::at_budget(tagged_name(64), false)]
    // One past the budget: truncated to head+tail; both tokens must survive.
    #[case::one_past_budget(tagged_name(65), true)]
    // A real `ReadNameTooLong` name: truncated, both ends retained.
    #[case::over_bam_limit(tagged_name(255), true)]
    fn test_consensus_read_name_too_long_context(
        #[case] name: Vec<u8>,
        #[case] expect_truncated: bool,
    ) {
        let message = consensus_read_name_too_long_context(&name);

        assert!(
            message.starts_with("could not write the consensus record for read '"),
            "unexpected message: {message}"
        );
        // The head (read-group prefix) and tail (UMI) tokens survive at both ends regardless
        // of truncation — this is what keeps two same-prefix, different-UMI groups distinct.
        assert!(message.contains("LEADmarker"), "{message} should retain the head token");
        assert!(message.contains("tailUMI0"), "{message} should retain the tail token");
        assert_eq!(
            message.contains("(name shown truncated)"),
            expect_truncated,
            "a {}-byte name should{} be marked truncated: {message}",
            name.len(),
            if expect_truncated { "" } else { " not" }
        );
        if expect_truncated {
            assert!(
                message.contains("..."),
                "a truncated name must show the ... elision: {message}"
            );
        } else {
            // A within-budget name is shown in full, byte for byte.
            let whole = String::from_utf8_lossy(&name);
            assert!(
                message.contains(whole.as_ref()),
                "a within-budget name must be shown whole: {message}"
            );
        }
    }

    /// Two names sharing a prefix but differing only in their trailing UMI must produce
    /// *different* diagnostics even once truncated — the whole reason the tail is retained.
    #[test]
    fn test_consensus_read_name_too_long_context_distinguishes_by_umi() {
        let mut a = vec![b'p'; 250];
        let mut b = a.clone();
        a.extend_from_slice(b":UMI-AAAA");
        b.extend_from_slice(b":UMI-CCCC");
        let (msg_a, msg_b) =
            (consensus_read_name_too_long_context(&a), consensus_read_name_too_long_context(&b));
        assert_ne!(
            msg_a, msg_b,
            "different UMIs must give different diagnostics: {msg_a} vs {msg_b}"
        );
        assert!(msg_a.contains("UMI-AAAA") && msg_b.contains("UMI-CCCC"), "each UMI must survive");
    }

    /// The message must not grow with the name: a `ReadNameTooLong` name is unbounded, and a
    /// multi-kilobyte error line is unreadable.
    #[test]
    fn test_consensus_read_name_too_long_context_length_is_bounded() {
        let long = consensus_read_name_too_long_context(&vec![b'N'; 255]);
        let much_longer = consensus_read_name_too_long_context(&vec![b'N'; 100_000]);

        assert_eq!(long, much_longer, "the message must not grow with the name");
        assert!(long.len() < 160, "message must stay readable, got {} bytes", long.len());

        // All-invalid-UTF-8 at a realistic over-long length: lossy replacement expands each bad
        // byte to the 3-byte U+FFFD, so the bound must hold against that worst case too.
        let invalid = consensus_read_name_too_long_context(&vec![0xffu8; 4096]);
        assert!(invalid.contains("(name shown truncated)"), "must be truncated: {invalid}");
        assert!(
            invalid.len() < 300,
            "invalid-UTF-8 message must stay bounded, got {} bytes",
            invalid.len()
        );
    }

    /// Non-UTF-8 bytes in a name must not panic the error path — the context is built while
    /// already reporting a failure, so it has to be total.
    #[test]
    fn test_consensus_read_name_too_long_context_tolerates_invalid_utf8() {
        let message = consensus_read_name_too_long_context(&[0xff, 0xfe, b'x']);
        assert!(message.contains('x'), "unexpected message: {message}");
    }

    #[test]
    fn test_consensus_output_estimate_heap_size_empty() {
        let out = ConsensusOutput::default();
        assert_eq!(out.estimate_heap_size(), 0);
    }

    #[test]
    fn test_consensus_output_estimate_heap_size_matches_data_capacity() {
        let mut data = Vec::with_capacity(1024);
        data.resize(100, 0u8);
        let cap = data.capacity();
        let out = ConsensusOutput { data, count: 1 };
        assert_eq!(out.estimate_heap_size(), cap);
    }

    #[test]
    fn test_rejection_reason_codes() {
        assert_eq!(RejectionReason::FragmentRead.code(), 'F');
        assert_eq!(RejectionReason::InsufficientReads.code(), 'I');
        assert_eq!(RejectionReason::QualityTooLow.code(), 'Q');
    }

    #[test]
    fn test_rejection_reason_to_centralized() {
        assert_eq!(
            RejectionReason::InsufficientReads.to_centralized(),
            CentralReason::InsufficientSupport
        );
        assert_eq!(RejectionReason::TooManyNs.to_centralized(), CentralReason::ExcessiveNBases);
        assert_eq!(
            RejectionReason::MinorityAlignment.to_centralized(),
            CentralReason::MinorityAlignment
        );
        assert_eq!(RejectionReason::QualityTooLow.to_centralized(), CentralReason::LowBaseQuality);
        assert_eq!(RejectionReason::FailedQC.to_centralized(), CentralReason::NotPassingFilter);
    }

    #[test]
    fn test_stats_tracking() {
        let mut stats = ConsensusCallingStats::new();
        assert_eq!(stats.total_reads, 0);
        assert_eq!(stats.consensus_reads, 0);
        assert_eq!(stats.filtered_reads, 0);

        stats.record_input(10);
        assert_eq!(stats.total_reads, 10);

        stats.record_rejection(RejectionReason::InsufficientReads, 3);
        assert_eq!(stats.filtered_reads, 3);
        assert_eq!(stats.rejection_reasons[&RejectionReason::InsufficientReads], 3);

        stats.record_consensus();
        assert_eq!(stats.consensus_reads, 1);
    }

    /// `consensus_reads` counts emitted reads, not templates, so recording a pair must
    /// add two — the whole reason callers that emit both ends use this instead of two
    /// `record_consensus()` calls. Without this, the counter could be reverted to a
    /// per-template increment and only an end-to-end record count would notice.
    #[test]
    fn test_record_consensus_pair_counts_two_reads() {
        let mut stats = ConsensusCallingStats::new();
        stats.record_consensus_pair();
        assert_eq!(stats.consensus_reads, 2, "a consensus pair is two emitted reads");

        stats.record_consensus();
        assert_eq!(stats.consensus_reads, 3, "a fragment consensus is one more read");
    }

    #[test]
    fn test_all_rejection_reason_codes() {
        assert_eq!(RejectionReason::FragmentRead.code(), 'F');
        assert_eq!(RejectionReason::InsufficientReads.code(), 'I');
        assert_eq!(RejectionReason::QualityTooLow.code(), 'Q');
        assert_eq!(RejectionReason::Unmapped.code(), 'U');
        assert_eq!(RejectionReason::Mapped.code(), 'M');
        assert_eq!(RejectionReason::TooManyNs.code(), 'N');
        assert_eq!(RejectionReason::MinorityAlignment.code(), 'A');
        assert_eq!(RejectionReason::SecondaryOrSupplementary.code(), 'S');
        assert_eq!(RejectionReason::FailedQC.code(), 'f');
        assert_eq!(RejectionReason::MissingUmi.code(), 'u');
        assert_eq!(RejectionReason::QualityTrimmed.code(), 'T');
        assert_eq!(RejectionReason::Other.code(), 'O');
    }

    #[test]
    fn test_all_rejection_reason_descriptions() {
        assert_eq!(
            RejectionReason::FragmentRead.description(),
            "Fragment read when paired required"
        );
        assert_eq!(
            RejectionReason::InsufficientReads.description(),
            "Insufficient reads for consensus"
        );
        assert_eq!(RejectionReason::QualityTooLow.description(), "Quality too low");
        assert_eq!(RejectionReason::Unmapped.description(), "Read is unmapped");
        assert_eq!(RejectionReason::Mapped.description(), "Read is mapped");
        assert_eq!(RejectionReason::TooManyNs.description(), "Too many Ns in sequence");
        assert_eq!(RejectionReason::MinorityAlignment.description(), "Minority alignment");
        assert_eq!(
            RejectionReason::SecondaryOrSupplementary.description(),
            "Secondary or supplementary alignment"
        );
        assert_eq!(RejectionReason::FailedQC.description(), "Failed QC");
        assert_eq!(
            RejectionReason::QualityTrimmed.description(),
            "Quality-trimmed below acceptable length"
        );
        assert_eq!(RejectionReason::MissingUmi.description(), "Missing UMI tag");
        assert_eq!(RejectionReason::Other.description(), "Other reason");
    }

    #[test]
    fn test_stats_default() {
        let stats = ConsensusCallingStats::default();
        assert_eq!(stats.total_reads, 0);
        assert_eq!(stats.consensus_reads, 0);
        assert_eq!(stats.filtered_reads, 0);
        assert!(stats.rejection_reasons.is_empty());
    }

    #[test]
    fn test_stats_merge() {
        let mut stats1 = ConsensusCallingStats::new();
        stats1.record_input(10);
        stats1.record_consensus();
        stats1.record_rejection(RejectionReason::QualityTooLow, 3);
        stats1.record_rejection(RejectionReason::InsufficientReads, 2);

        let mut stats2 = ConsensusCallingStats::new();
        stats2.record_input(20);
        stats2.record_consensus();
        stats2.record_consensus();
        stats2.record_rejection(RejectionReason::QualityTooLow, 5);
        stats2.record_rejection(RejectionReason::TooManyNs, 4);

        stats1.merge(&stats2);

        assert_eq!(stats1.total_reads, 30);
        assert_eq!(stats1.consensus_reads, 3);
        assert_eq!(stats1.filtered_reads, 14);
        assert_eq!(stats1.rejection_reasons[&RejectionReason::QualityTooLow], 8);
        assert_eq!(stats1.rejection_reasons[&RejectionReason::InsufficientReads], 2);
        assert_eq!(stats1.rejection_reasons[&RejectionReason::TooManyNs], 4);
    }

    #[test]
    fn test_stats_merge_empty() {
        let mut stats1 = ConsensusCallingStats::new();
        stats1.record_input(10);
        stats1.record_consensus();

        let stats2 = ConsensusCallingStats::new();
        stats1.merge(&stats2);

        assert_eq!(stats1.total_reads, 10);
        assert_eq!(stats1.consensus_reads, 1);
        assert_eq!(stats1.filtered_reads, 0);
    }

    #[test]
    fn test_multiple_rejections_same_reason() {
        let mut stats = ConsensusCallingStats::new();
        stats.record_rejection(RejectionReason::QualityTooLow, 5);
        stats.record_rejection(RejectionReason::QualityTooLow, 3);
        stats.record_rejection(RejectionReason::QualityTooLow, 2);

        assert_eq!(stats.filtered_reads, 10);
        assert_eq!(stats.rejection_reasons[&RejectionReason::QualityTooLow], 10);
    }

    #[test]
    fn test_multiple_consensus_records() {
        let mut stats = ConsensusCallingStats::new();
        for _ in 0..5 {
            stats.record_consensus();
        }
        assert_eq!(stats.consensus_reads, 5);
    }

    #[test]
    fn test_multiple_input_records() {
        let mut stats = ConsensusCallingStats::new();
        stats.record_input(10);
        stats.record_input(20);
        stats.record_input(30);
        assert_eq!(stats.total_reads, 60);
    }

    #[test]
    fn test_rejection_reason_equality() {
        assert_eq!(RejectionReason::QualityTooLow, RejectionReason::QualityTooLow);
        assert_ne!(RejectionReason::QualityTooLow, RejectionReason::InsufficientReads);
    }

    #[test]
    fn test_stats_new_vs_default() {
        let stats_new = ConsensusCallingStats::new();
        let stats_default = ConsensusCallingStats::default();

        assert_eq!(stats_new.total_reads, stats_default.total_reads);
        assert_eq!(stats_new.consensus_reads, stats_default.consensus_reads);
        assert_eq!(stats_new.filtered_reads, stats_default.filtered_reads);
    }

    #[test]
    fn test_all_rejection_reasons_unique_codes() {
        let reasons = [
            RejectionReason::FragmentRead,
            RejectionReason::InsufficientReads,
            RejectionReason::QualityTooLow,
            RejectionReason::Unmapped,
            RejectionReason::Mapped,
            RejectionReason::TooManyNs,
            RejectionReason::MinorityAlignment,
            RejectionReason::SecondaryOrSupplementary,
            RejectionReason::FailedQC,
            RejectionReason::MissingUmi,
            RejectionReason::QualityTrimmed,
            RejectionReason::ZeroLengthAfterTrimming,
            RejectionReason::InsufficientOverlap,
            RejectionReason::OrphanConsensus,
            RejectionReason::IndelErrorBetweenStrands,
            RejectionReason::ClipOverlapFailed,
            RejectionReason::HighDuplexDisagreement,
            RejectionReason::NotPrimaryFrPair,
            RejectionReason::SingleStrandOnly,
            RejectionReason::PotentialCollision,
            RejectionReason::Other,
        ];

        let codes: Vec<char> = reasons.iter().map(super::RejectionReason::code).collect();
        let mut unique_codes = codes.clone();
        unique_codes.sort_unstable();
        unique_codes.dedup();

        assert_eq!(codes.len(), unique_codes.len(), "All rejection reason codes should be unique");
    }

    #[test]
    fn test_stats_clone() {
        let mut stats1 = ConsensusCallingStats::new();
        stats1.record_input(10);
        stats1.record_consensus();
        stats1.record_rejection(RejectionReason::QualityTooLow, 3);

        let stats2 = stats1.clone();

        assert_eq!(stats1.total_reads, stats2.total_reads);
        assert_eq!(stats1.consensus_reads, stats2.consensus_reads);
        assert_eq!(stats1.filtered_reads, stats2.filtered_reads);
        assert_eq!(stats1.rejection_reasons.len(), stats2.rejection_reasons.len());
    }

    #[test]
    fn test_rejection_reason_copy() {
        let reason1 = RejectionReason::QualityTooLow;
        let reason2 = reason1;
        assert_eq!(reason1, reason2);
    }

    /// Test `make_prefix_from_header` with a single read group with library
    #[test]
    fn test_make_prefix_from_header_single_rg_with_library() {
        use bstr::BString;
        use noodles::sam::header::Builder as HeaderBuilder;
        use noodles::sam::header::record::value::Map;
        use noodles::sam::header::record::value::map::ReadGroup;
        use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

        let rg = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("MyLibrary"))
            .build()
            .expect("failed to build ReadGroup");
        let header = HeaderBuilder::default().add_read_group(BString::from("RG1"), rg).build();

        let prefix = make_prefix_from_header(&header);
        assert_eq!(prefix, "MyLibrary");
    }

    /// Test `make_prefix_from_header` with a single read group without library
    #[test]
    fn test_make_prefix_from_header_single_rg_no_library() {
        use bstr::BString;
        use noodles::sam::header::Builder as HeaderBuilder;
        use noodles::sam::header::record::value::Map;
        use noodles::sam::header::record::value::map::ReadGroup;

        let rg = Map::<ReadGroup>::builder().build().expect("build should succeed");
        let header = HeaderBuilder::default().add_read_group(BString::from("RG1"), rg).build();

        let prefix = make_prefix_from_header(&header);
        assert_eq!(prefix, "RG1");
    }

    /// Test `make_prefix_from_header` with multiple read groups with libraries
    #[test]
    fn test_make_prefix_from_header_multiple_rg_with_libraries() {
        use bstr::BString;
        use noodles::sam::header::Builder as HeaderBuilder;
        use noodles::sam::header::record::value::Map;
        use noodles::sam::header::record::value::map::ReadGroup;
        use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

        let rg1 = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("LibB"))
            .build()
            .expect("failed to build ReadGroup");
        let rg2 = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("LibA"))
            .build()
            .expect("failed to build ReadGroup");
        let header = HeaderBuilder::default()
            .add_read_group(BString::from("RG1"), rg1)
            .add_read_group(BString::from("RG2"), rg2)
            .build();

        let prefix = make_prefix_from_header(&header);
        // Libraries should be sorted and joined with |
        assert_eq!(prefix, "LibA|LibB");
    }

    /// Test `make_prefix_from_header` with duplicate libraries (should deduplicate)
    #[test]
    fn test_make_prefix_from_header_deduplicate_libraries() {
        use bstr::BString;
        use noodles::sam::header::Builder as HeaderBuilder;
        use noodles::sam::header::record::value::Map;
        use noodles::sam::header::record::value::map::ReadGroup;
        use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

        let rg1 = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("SameLib"))
            .build()
            .expect("failed to build ReadGroup");
        let rg2 = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from("SameLib"))
            .build()
            .expect("failed to build ReadGroup");
        let header = HeaderBuilder::default()
            .add_read_group(BString::from("RG1"), rg1)
            .add_read_group(BString::from("RG2"), rg2)
            .build();

        let prefix = make_prefix_from_header(&header);
        // Duplicates should be removed
        assert_eq!(prefix, "SameLib");
    }

    /// Test `make_prefix_from_header` with empty header (no read groups)
    #[test]
    fn test_make_prefix_from_header_empty() {
        let header = Header::default();
        let prefix = make_prefix_from_header(&header);
        // Empty string when no read groups
        assert_eq!(prefix, "");
    }

    /// Test `make_prefix_from_header` returns joined names when total length is exactly 200
    #[test]
    fn test_make_prefix_from_header_exact_200_boundary() {
        use bstr::BString;
        use noodles::sam::header::Builder as HeaderBuilder;
        use noodles::sam::header::record::value::Map;
        use noodles::sam::header::record::value::map::ReadGroup;
        use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

        // Two names of 100 chars each: joined = 100 + "|" + 100 = 201 > 200 → hash
        // So use 100 + 99 = 199 + 1 separator = 200 → joined
        let lib_a = "A".repeat(100);
        let lib_b = "B".repeat(99);

        let rg1 = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, lib_a.clone())
            .build()
            .expect("build should succeed");
        let rg2 = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, lib_b.clone())
            .build()
            .expect("build should succeed");
        let header = HeaderBuilder::default()
            .add_read_group(BString::from("RG1"), rg1)
            .add_read_group(BString::from("RG2"), rg2)
            .build();

        let prefix = make_prefix_from_header(&header);
        // Exactly 200 chars should return joined names, not a hash
        assert_eq!(prefix, format!("{lib_a}|{lib_b}"));
    }

    /// Test `make_prefix_from_header` falls back to hash when combined length exceeds 200
    #[test]
    fn test_make_prefix_from_header_long_names_use_hash() {
        use bstr::BString;
        use noodles::sam::header::Builder as HeaderBuilder;
        use noodles::sam::header::record::value::Map;
        use noodles::sam::header::record::value::map::ReadGroup;
        use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

        // Create library names whose combined length (including separators) exceeds 200
        let long_lib_a = "A".repeat(100);
        let long_lib_b = "B".repeat(101);

        let rg1 = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, long_lib_a.clone())
            .build()
            .expect("failed to build ReadGroup");
        let rg2 = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, long_lib_b.clone())
            .build()
            .expect("failed to build ReadGroup");
        let header = HeaderBuilder::default()
            .add_read_group(BString::from("RG1"), rg1)
            .add_read_group(BString::from("RG2"), rg2)
            .build();

        let prefix = make_prefix_from_header(&header);
        // Should use hash (hex string) instead of joined names
        assert_ne!(prefix, format!("{long_lib_a}|{long_lib_b}"));
        // Hash output is a hex string - verify it only contains hex characters
        assert!(prefix.chars().all(|c| c.is_ascii_hexdigit()));
    }

    // =====================================================================
    // Tests for calculate_error_rate
    // =====================================================================

    #[test]
    fn test_calculate_error_rate_zero_depth() {
        assert!((calculate_error_rate(&[], &[]) - 0.0).abs() < f32::EPSILON);
        assert!((calculate_error_rate(&[0, 0], &[0, 0]) - 0.0).abs() < f32::EPSILON);
    }

    #[test]
    fn test_calculate_error_rate_no_errors() {
        let depths = [10, 20, 30];
        let errors = [0, 0, 0];
        assert!((calculate_error_rate(&depths, &errors) - 0.0).abs() < f32::EPSILON);
    }

    #[test]
    fn test_calculate_error_rate_some_errors() {
        let depths = [10, 10, 10, 10]; // total = 40
        let errors = [0, 1, 1, 2]; // total = 4
        let rate = calculate_error_rate(&depths, &errors);
        assert!((rate - 0.1).abs() < 0.001);
    }

    #[test]
    fn test_calculate_error_rate_all_errors() {
        let depths = [5, 5];
        let errors = [5, 5];
        let rate = calculate_error_rate(&depths, &errors);
        assert!((rate - 1.0).abs() < f32::EPSILON);
    }

    // =====================================================================
    // Tests for ConsensusOutput
    // =====================================================================

    #[test]
    fn test_consensus_output_new_is_empty() {
        let output = ConsensusOutput::new();
        assert!(output.data.is_empty());
        assert_eq!(output.count, 0);
    }

    #[test]
    fn test_consensus_output_default() {
        let output = ConsensusOutput::default();
        assert!(output.data.is_empty());
        assert_eq!(output.count, 0);
    }

    #[test]
    fn test_consensus_output_extend() {
        let mut output1 = ConsensusOutput { data: vec![1, 2, 3], count: 1 };
        let output2 = ConsensusOutput { data: vec![4, 5, 6], count: 2 };

        output1.extend(&output2);
        assert_eq!(output1.data, vec![1, 2, 3, 4, 5, 6]);
        assert_eq!(output1.count, 3);
    }

    #[test]
    fn test_consensus_output_merge() {
        let mut output1 = ConsensusOutput { data: vec![1, 2, 3], count: 1 };
        let output2 = ConsensusOutput { data: vec![4, 5, 6], count: 2 };

        output1.merge(output2);
        assert_eq!(output1.data, vec![1, 2, 3, 4, 5, 6]);
        assert_eq!(output1.count, 3);
    }

    #[test]
    fn test_consensus_output_extend_empty() {
        let mut output1 = ConsensusOutput { data: vec![1, 2], count: 1 };
        let output2 = ConsensusOutput::new();

        output1.extend(&output2);
        assert_eq!(output1.data, vec![1, 2]);
        assert_eq!(output1.count, 1);
    }

    #[test]
    fn test_consensus_output_merge_into_empty() {
        let mut output1 = ConsensusOutput::new();
        let output2 = ConsensusOutput { data: vec![7, 8, 9], count: 3 };

        output1.merge(output2);
        assert_eq!(output1.data, vec![7, 8, 9]);
        assert_eq!(output1.count, 3);
    }

    // =====================================================================
    // Tests for log_consensus_statistics (verify it runs without panicking)
    // =====================================================================

    #[test]
    fn test_log_consensus_statistics_empty_stats() {
        let stats = ConsensusCallingStats::new();
        // Should not panic even with empty stats
        log_consensus_statistics("TestCaller", &stats);
    }

    #[test]
    fn test_log_consensus_statistics_with_rejections() {
        let mut stats = ConsensusCallingStats::new();
        stats.record_input(100);
        stats.record_consensus();
        stats.record_rejection(RejectionReason::QualityTooLow, 10);
        stats.record_rejection(RejectionReason::TooManyNs, 5);
        // Should not panic with populated stats
        log_consensus_statistics("TestCaller", &stats);
    }

    // =====================================================================
    // Comprehensive RejectionReason tests
    // =====================================================================

    #[rstest]
    #[case::fragment_read(RejectionReason::FragmentRead)]
    #[case::insufficient_reads(RejectionReason::InsufficientReads)]
    #[case::quality_too_low(RejectionReason::QualityTooLow)]
    #[case::unmapped(RejectionReason::Unmapped)]
    #[case::mapped(RejectionReason::Mapped)]
    #[case::too_many_ns(RejectionReason::TooManyNs)]
    #[case::minority_alignment(RejectionReason::MinorityAlignment)]
    #[case::secondary_or_supplementary(RejectionReason::SecondaryOrSupplementary)]
    #[case::failed_qc(RejectionReason::FailedQC)]
    #[case::missing_umi(RejectionReason::MissingUmi)]
    #[case::quality_trimmed(RejectionReason::QualityTrimmed)]
    #[case::zero_length_after_trimming(RejectionReason::ZeroLengthAfterTrimming)]
    #[case::insufficient_overlap(RejectionReason::InsufficientOverlap)]
    #[case::orphan_consensus(RejectionReason::OrphanConsensus)]
    #[case::indel_error_between_strands(RejectionReason::IndelErrorBetweenStrands)]
    #[case::clip_overlap_failed(RejectionReason::ClipOverlapFailed)]
    #[case::high_duplex_disagreement(RejectionReason::HighDuplexDisagreement)]
    #[case::single_strand_only(RejectionReason::SingleStrandOnly)]
    #[case::potential_collision(RejectionReason::PotentialCollision)]
    #[case::not_primary_fr_pair(RejectionReason::NotPrimaryFrPair)]
    #[case::other(RejectionReason::Other)]
    fn test_all_rejection_reasons_have_descriptions(#[case] reason: RejectionReason) {
        assert!(!reason.description().is_empty(), "Description should not be empty for {reason:?}");
    }

    /// Every caller-specific rejection reason maps to the expected centralized reason.
    /// One case per distinct mapping so a drifted mapping names the offending variant.
    #[rstest]
    #[case::fragment_read(RejectionReason::FragmentRead, CentralReason::NonPairedReads)]
    #[case::insufficient_reads(
        RejectionReason::InsufficientReads,
        CentralReason::InsufficientSupport
    )]
    #[case::single_strand_only(RejectionReason::SingleStrandOnly, CentralReason::SameStrandOnly)]
    #[case::quality_too_low(RejectionReason::QualityTooLow, CentralReason::LowBaseQuality)]
    #[case::unmapped(RejectionReason::Unmapped, CentralReason::NoValidAlignment)]
    #[case::mapped(RejectionReason::Mapped, CentralReason::NoValidAlignment)]
    #[case::too_many_ns(RejectionReason::TooManyNs, CentralReason::ExcessiveNBases)]
    #[case::minority_alignment(
        RejectionReason::MinorityAlignment,
        CentralReason::MinorityAlignment
    )]
    #[case::secondary_or_supplementary(
        RejectionReason::SecondaryOrSupplementary,
        CentralReason::NoValidAlignment
    )]
    #[case::failed_qc(RejectionReason::FailedQC, CentralReason::NotPassingFilter)]
    #[case::missing_umi(RejectionReason::MissingUmi, CentralReason::MissingUmi)]
    #[case::quality_trimmed(RejectionReason::QualityTrimmed, CentralReason::LowBaseQuality)]
    #[case::zero_length_after_trimming(
        RejectionReason::ZeroLengthAfterTrimming,
        CentralReason::ZeroBasesPostTrimming
    )]
    #[case::insufficient_overlap(
        RejectionReason::InsufficientOverlap,
        CentralReason::R1R2OverlapTooShort
    )]
    #[case::orphan_consensus(RejectionReason::OrphanConsensus, CentralReason::OrphanConsensus)]
    #[case::indel_error_between_strands(
        RejectionReason::IndelErrorBetweenStrands,
        CentralReason::IndelErrorBetweenStrands
    )]
    #[case::clip_overlap_failed(
        RejectionReason::ClipOverlapFailed,
        CentralReason::ClipOverlapFailed
    )]
    #[case::high_duplex_disagreement(
        RejectionReason::HighDuplexDisagreement,
        CentralReason::HighDuplexDisagreement
    )]
    #[case::not_primary_fr_pair(RejectionReason::NotPrimaryFrPair, CentralReason::NotPrimaryFrPair)]
    #[case::potential_collision(RejectionReason::PotentialCollision, CentralReason::DuplicateUmi)]
    #[case::other(RejectionReason::Other, CentralReason::InsufficientSupport)]
    fn test_all_rejection_reasons_to_centralized(
        #[case] caller_reason: RejectionReason,
        #[case] expected_central: CentralReason,
    ) {
        assert_eq!(
            caller_reason.to_centralized(),
            expected_central,
            "Mismatch for {caller_reason:?}"
        );
    }

    #[test]
    fn test_all_rejection_reasons_codes_and_descriptions_complete() {
        // Verify all newer variants that were missing from earlier tests
        assert_eq!(RejectionReason::ZeroLengthAfterTrimming.code(), 'Z');
        assert_eq!(RejectionReason::InsufficientOverlap.code(), 'V');
        assert_eq!(RejectionReason::OrphanConsensus.code(), 'P');
        assert_eq!(RejectionReason::IndelErrorBetweenStrands.code(), 'D');
        assert_eq!(RejectionReason::ClipOverlapFailed.code(), 'L');
        assert_eq!(RejectionReason::HighDuplexDisagreement.code(), 'H');
        assert_eq!(RejectionReason::PotentialCollision.code(), 'C');

        assert_eq!(
            RejectionReason::ZeroLengthAfterTrimming.description(),
            "Zero length after masking low quality bases"
        );
        assert_eq!(
            RejectionReason::InsufficientOverlap.description(),
            "No aligned R1/R2 overlap or too few duplex-supported consensus bases"
        );
        assert_eq!(
            RejectionReason::OrphanConsensus.description(),
            "Only one of R1 or R2 consensus generated"
        );
        assert_eq!(
            RejectionReason::IndelErrorBetweenStrands.description(),
            "Overlap boundary lands in indel between strands"
        );
        assert_eq!(
            RejectionReason::ClipOverlapFailed.description(),
            "Overlap clipping failed (consensus shorter than a strand)"
        );
        assert_eq!(
            RejectionReason::HighDuplexDisagreement.description(),
            "Too many disagreements between top/bottom strands"
        );
        assert_eq!(
            RejectionReason::PotentialCollision.description(),
            "Potential collisions (reads with the same MI but different strands)"
        );
    }

    #[test]
    fn test_rejection_reason_debug_format() {
        // Verify Debug trait is working for all variants
        let reason = RejectionReason::QualityTooLow;
        let debug_str = format!("{reason:?}");
        assert_eq!(debug_str, "QualityTooLow");
    }

    #[test]
    fn test_rejection_reason_hash() {
        // Verify Hash trait works by using rejection reasons as HashMap keys
        let mut map = HashMap::new();
        map.insert(RejectionReason::QualityTooLow, 5);
        map.insert(RejectionReason::TooManyNs, 3);
        assert_eq!(map[&RejectionReason::QualityTooLow], 5);
        assert_eq!(map[&RejectionReason::TooManyNs], 3);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(256))]

        /// Both ends of a template share a read name and therefore a rank, so a cap that lands
        /// inside a tied group must keep the ends that arrived *first*. This is the property the
        /// stable sort in [`select_lowest_ranking`] exists to provide.
        ///
        /// A property test rather than a fixed vector, because a fixed vector only diverges under
        /// `sort_unstable_by_key` at particular lengths and caps — pdqsort is effectively stable
        /// on short slices — so a single case can silently lose its power when the standard
        /// library's sort implementation changes. Random families keep the tripwire live: roughly
        /// one in six mate-paired inputs distinguishes stable from unstable selection.
        #[test]
        fn select_lowest_ranking_resolves_ties_by_arrival_order(
            template_ranks in prop::collection::vec(any::<i32>(), 2..40),
            cap_seed in any::<usize>(),
        ) {
            // Each template contributes two records (R1 then R2) that share one rank.
            let ranks: Vec<i32> = template_ranks.iter().flat_map(|&r| [r, r]).collect();
            let cap = cap_seed % (ranks.len() - 1) + 1;

            let kept = select_lowest_ranking(&ranks, cap);
            let keep: HashSet<usize> = kept.iter().copied().collect();

            prop_assert_eq!(kept.len(), cap.min(ranks.len()));
            prop_assert!(kept.windows(2).all(|w| w[0] < w[1]), "survivors must come back in input order");

            // Within one rank value the retained records must be a prefix of that value's
            // records in arrival order: never a later record while an earlier tied one was
            // dropped. An unstable sort violates this; nothing else about the rule does.
            for (i, rank_i) in ranks.iter().enumerate().filter(|(i, _)| keep.contains(i)) {
                for (j, rank_j) in ranks.iter().enumerate().take(i) {
                    prop_assert!(
                        rank_j != rank_i || keep.contains(&j),
                        "kept index {} but dropped earlier index {} tied at rank {}",
                        i, j, rank_i
                    );
                }
            }
        }
    }
}

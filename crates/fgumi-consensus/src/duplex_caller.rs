//! # Duplex Consensus Calling
//!
//! This module implements two-stage consensus calling for duplex sequencing, where both strands
//! of the original DNA molecule are independently sequenced and combined into a highly accurate
//! duplex consensus.
//!
//! ## Overview
//!
//! Duplex sequencing is a powerful error-correction method that sequences both strands of a DNA
//! molecule independently. Each molecule is tagged with a dual UMI (e.g., "AAAA-CCCC") where the
//! two UMI halves come from opposite ends. Critically:
//!
//! - Reads from one strand have UMI "AAAA-CCCC" (designated /A or "AB strand")
//! - Reads from the opposite strand have UMI "CCCC-AAAA" (designated /B or "BA strand")
//!
//! By comparing the consensus from both strands, nearly all random errors can be detected and
//! corrected, achieving error rates as low as 1 in 10^7 bases.
//!
//! ## Algorithm Overview
//!
//! The duplex consensus calling process involves two stages:
//!
//! ### Stage 1: Single-Strand Consensus (SS-CS)
//!
//! For each strand independently (AB and BA):
//! 1. Group raw reads by strand-specific MI tag (`base_umi/A` or `base_umi/B`)
//! 2. Call single-strand consensus using standard likelihood-based consensus calling
//! 3. Generate SS-CS reads with quality scores reflecting within-strand agreement
//!
//! This produces two single-strand consensus reads per duplex molecule (one per strand).
//!
//! ### Stage 2: Duplex Consensus (DCS)
//!
//! For each molecule with both AB and BA single-strand consensuses:
//! 1. Align corresponding positions in the AB and BA consensus sequences
//! 2. For each position, compare the two consensus bases and qualities:
//!    - **Agreement**: Bases match → Sum quality scores (Bayesian combination)
//!    - **Disagreement**: Bases differ → Take higher quality base, subtract lower quality
//!    - **Equal disagreement**: Equal qualities but different bases → Call as N with Q=2
//!    - **N bases**: Either strand has N → Output N with Q=2
//! 3. Generate duplex consensus read with very high quality scores
//!
//! ## Duplex Quality Score Calculation
//!
//! The duplex quality calculation follows a Bayesian framework:
//!
//! **Agreement** (both strands call same base):
//! ```text
//! Q_duplex = Q_AB + Q_BA (capped at Q93)
//! ```
//! This reflects independent evidence from both strands supporting the same call.
//!
//! **Disagreement** (strands call different bases):
//! ```text
//! Q_duplex = |Q_higher - Q_lower|
//! Base = base_with_higher_quality
//! ```
//! The quality difference represents our confidence that the higher-quality call is correct.
//!
//! **Edge cases**:
//! - If either strand has N: Output N with Q=2 (minimum quality)
//! - If qualities are equal but bases differ: Output N with Q=2 (no confidence)
//! - If resulting quality would be Q≤2: Mask to N with Q=2
//!
//! ## Min-Reads Parameters
//!
//! The `min_reads` parameter controls filtering at multiple levels:
//!
//! - **Format**: `[min_duplex]` or `[min_duplex, min_ss]` or `[min_duplex, min_ab, min_ba]`
//!
//! **Single value** `[M]`:
//! - Single-strand consensus requires M reads per strand
//! - Duplex output only if both strands meet threshold
//!
//! **Two values** `[D, M]`:
//! - Single-strand consensus requires M reads per strand (both AB and BA)
//! - Final duplex must have D reads supporting it (typically D ≤ M since we need both strands)
//!
//! **Three values** `[D, M_AB, M_BA]`:
//! - AB single-strand requires `M_AB` reads
//! - BA single-strand requires `M_BA` reads
//! - Allows asymmetric thresholds (useful if one strand consistently has lower coverage)
//!
//! **Example**: `[3, 2, 1]` means:
//! - Need 2+ reads for AB consensus
//! - Need 1+ read for BA consensus
//! - Need 3+ total reads across both strands for duplex output
//!
//! This provides flexibility for handling unbalanced strand coverage in real data.
//!
//! ## Output SAM Tags
//!
//! Duplex consensus reads include rich metadata tags:
//!
//! ### Per-Read Summary Tags
//!
//! **Duplex consensus**:
//! - `cD` (i32): Maximum read depth across all positions (AB + BA)
//! - `cM` (i32): Minimum read depth across all positions (AB + BA)
//! - `cE` (f32): Consensus error rate (weighted average of AB and BA error rates)
//!
//! **AB strand (top)**:
//! - `aD` (i32): Maximum AB strand depth
//! - `aM` (i32): Minimum AB strand depth
//! - `aE` (f32): AB strand error rate
//!
//! **BA strand (bottom)**:
//! - `bD` (i32): Maximum BA strand depth
//! - `bM` (i32): Minimum BA strand depth
//! - `bE` (f32): BA strand error rate
//!
//! ### Per-Base Tags (if enabled)
//!
//! **AB strand**:
//! - `ad` (Array\<i16\>): Per-base read depth for AB consensus
//! - `ae` (Array\<i16\>): Per-base error count for AB consensus
//! - `ac` (String): AB single-strand consensus sequence
//! - `aq` (String): AB single-strand consensus quality scores
//!
//! **BA strand** (similar with `b` prefix):
//! - `bd`, `be`, `bc`, `bq`: Corresponding BA strand arrays
//!
//! These tags enable detailed QC analysis and downstream filtering based on strand-specific
//! metrics.
//!
//! ## Usage Example
//!
//! ```text
//! use fgumi_consensus::duplex_caller::DuplexConsensusCaller;
//! use fgumi_consensus::caller::ConsensusCaller;
//!
//! // Create duplex consensus caller
//! let mut caller = DuplexConsensusCaller::new(
//!     "duplex".to_string(),      // Read name prefix
//!     "RG1".to_string(),          // Read group ID
//!     vec![3, 2, 1],              // Min reads: [duplex, AB, BA]
//!     20,                         // Min input base quality
//!     true,                       // Produce per-base tags
//!     false,                      // Quality trim reads
//!     None,                       // Max reads per strand (no limit)
//!     None,                       // Cell barcode tag (none)
//!     false,                      // Track rejected reads
//!     45,                         // Pre-UMI error rate (Q45)
//!     40,                         // Post-UMI error rate (Q40)
//! )?;
//!
//! // Process reads - should include both /A and /B MI tags
//! // Example: "AAAA-CCCC/A" and "CCCC-AAAA/B" for same molecule
//! let duplex_consensus = caller.consensus_reads(reads)?;
//!
//! // Check statistics
//! caller.log_statistics();
//! ```
//!
//! ## Strand Orientation Validation
//!
//! The caller validates that AB and BA reads have the expected strand orientations:
//!
//! - **AB R1** and **BA R2** should be on the same genomic strand
//! - **AB R2** and **BA R1** should be on the opposite genomic strand
//!
//! This ensures that the duplex structure is consistent with the expected ligation geometry.
//! Molecules failing this validation are rejected to prevent spurious duplex calls from
//! unrelated molecules.
//!
//! ## Performance Considerations
//!
//! - **Memory**: Peak memory usage is proportional to the largest UMI group size
//! - **Depth**: Works efficiently with 5-100x coverage per strand
//! - **Parallelization**: Multi-threading is handled at the command level (see `duplex.rs`)
//!
//! ## When to Use Duplex Consensus
//!
//! Duplex consensus is ideal for:
//! - Ultra-low frequency variant detection (<1% allele fraction)
//! - Detecting rare mutations in high background (e.g., liquid biopsy)
//! - Measuring somatic mutation rates
//! - Quality control for synthetic DNA constructs
//!
//! The trade-off is ~50% loss of reads (need both strands) and increased computational cost,
//! but the error rate reduction (typically 100-1000x) is unmatched by single-strand methods.
//!
//! ## See Also
//!
//! - `vanilla_caller`: Single-strand consensus calling used in Stage 1
//! - `caller`: Base consensus calling infrastructure and trait definitions
//! - `base_builder`: Likelihood-based consensus algorithm for individual bases

#[cfg(test)]
use ahash::AHashMap;
use anyhow::{Context, Result, bail};
#[cfg(test)]
use bstr::BString;
#[cfg(test)]
use bstr::ByteSlice;
use log::{debug, info};
use noodles::sam::alignment::record::data::field::Tag;
// Used by call_duplex_from_ss_pair and extract_int_tag (both #[cfg(test)])
#[cfg(test)]
use noodles::sam::alignment::record_buf::RecordBuf;

use crate::base_builder::TieRule;
use crate::caller::ConsensusOutput;
use crate::caller::{
    ConsensusCaller, ConsensusCallingStats, RejectionReason, clamp_combined_error_to_fgbio_short,
    clamp_per_base_to_fgbio_short, consensus_read_name_too_long_context, write_consensus_read_name,
};
use crate::mate_clip::{MateClipper, missing_mate_error};
use crate::methylation::ConversionPattern;
use crate::phred::MAX_PHRED;
use crate::phred::{MIN_PHRED, PhredScore};
use crate::simple_umi::consensus_umis;
use crate::vanilla_caller::{
    VanillaConsensusRead, VanillaUmiConsensusCaller, VanillaUmiConsensusOptions,
};
use crate::{ReadType, SourceRead};
use fgumi_raw_bam::{RawRecord, RawRecordView, UnmappedSamBuilder, flags};
use fgumi_sam::SamTag;
use std::collections::HashSet;

/// What the duplex layer did with one MI group's raw input records.
///
/// The two variants cannot be told apart by the payload: records are collected only when
/// rejects tracking is on, so an empty payload means "nothing to emit", not "the group
/// survived". The single-strand layer's rejections are folded in on exactly one of these
/// two paths, so conflating them would double-count every run made without `--rejects`.
enum DuplexGroupOutcome {
    /// The duplex layer did not reject the group as a whole. Any rejections for this group
    /// came from the single-strand layer, and are held by the single-strand caller, which is also
    /// handed the reads of any end of a rescued molecule that could not be called.
    Kept,
    /// The duplex layer rejected the whole group and already counted every one of its raw
    /// records, so the single-strand layer's subset is covered. The payload is every raw
    /// input record when rejects tracking is on, and empty when it is off.
    RejectedWholeGroup(Vec<Vec<u8>>),
}

/// Duplex consensus read - matches fgbio's `DuplexConsensusRead`
///
/// This struct holds the result of duplex consensus calling, which combines
/// single-strand consensus reads from both strands (AB and BA) of a duplex molecule.
/// It stores both the duplex consensus and references to the underlying single-strand
/// consensuses for downstream analysis and tag generation.
#[derive(Debug, Clone)]
pub struct DuplexConsensusRead {
    /// Unique identifier (base UMI without /A or /B suffix)
    pub id: String,

    /// Duplex consensus bases
    pub bases: Vec<u8>,

    /// Duplex consensus quality scores (Phred-scaled)
    pub quals: Vec<u8>,

    /// Per-base duplex errors (disagreements with source reads)
    pub errors: Vec<u16>,

    /// AB strand single-strand consensus (stored as `VanillaConsensusRead`)
    pub ab_consensus: VanillaConsensusRead,

    /// BA strand single-strand consensus (optional - may be absent for SS-only molecules)
    pub ba_consensus: Option<VanillaConsensusRead>,

    /// True when only the BA strand contributed (the BA consensus is stored in `ab_consensus`).
    /// Used to emit methylation tags with the correct strand orientation.
    pub is_ba_only: bool,
}

impl DuplexConsensusRead {
    /// Returns the length of the duplex consensus read
    #[must_use]
    pub fn len(&self) -> usize {
        self.bases.len()
    }

    /// Returns true if the duplex consensus read has zero length
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.bases.is_empty()
    }

    /// Returns the combined depth from both strands at each position
    #[must_use]
    pub fn combined_depths(&self) -> Vec<u16> {
        let ab_depths = &self.ab_consensus.depths;
        let ba_depths = self.ba_consensus.as_ref().map(|ba| &ba.depths);

        (0..self.len())
            .map(|i| {
                let ab = ab_depths.get(i).copied().unwrap_or(0);
                let ba = ba_depths.and_then(|d| d.get(i).copied()).unwrap_or(0);
                ab.saturating_add(ba)
            })
            .collect()
    }

    /// Returns the (min, max) combined depth across all positions.
    #[must_use]
    pub fn depth_range(&self) -> (u16, u16) {
        let depths = self.combined_depths();
        let min = depths.iter().copied().min().unwrap_or(0);
        let max = depths.iter().copied().max().unwrap_or(0);
        (min, max)
    }
}

/// Duplex consensus caller that generates duplex consensus reads from paired
/// single-strand consensus reads.
pub struct DuplexConsensusCaller {
    /// Prefix for consensus read names
    read_name_prefix: String,
    /// Read group ID for consensus reads
    read_group_id: String,
    /// Minimum total reads (duplex threshold)
    min_total_reads: usize,
    /// Minimum reads for the larger strand (XY = max(AB, BA))
    min_xy_reads: usize,
    /// Minimum reads for the smaller strand (YX = min(AB, BA))
    min_yx_reads: usize,
    /// Whether to output per-base tags
    produce_per_base_tags: bool,
    /// Cell barcode tag (e.g., CB) for preserving cell barcodes
    cell_tag: Option<Tag>,
    /// Statistics tracking, including the single-strand caller's rejections: `consensus_reads`
    /// folds that caller's per-molecule delta in here, so `ss_caller` keeps no running totals
    /// of its own and this is the one place duplex counters live.
    stats: ConsensusCallingStats,
    /// Single-strand consensus caller (used for both /A and /B families)
    /// Uses `min_reads=1` like fgbio; filtering happens at duplex level
    ss_caller: VanillaUmiConsensusCaller,
    /// Rejected reads as raw BAM bytes (if tracking is enabled).
    rejected_reads: Vec<Vec<u8>>,
    /// Whether to track rejected reads
    track_rejects: bool,

    /// Whether to call molecules made only of half-mapped pairs from their mapped reads alone (see
    /// [`Self::with_half_mapped_rescue`]).
    rescue_half_mapped: bool,
}

/// A strand consensus's bases in the duplex SEQ convention: in methylation mode its calls
/// (positions the other strand confirmed, or a single-strand record's reference-informative
/// positions) are restored to the unconverted base, as the duplex SEQ is.
fn methylation_strand_bases(strand: &VanillaConsensusRead) -> std::borrow::Cow<'_, [u8]> {
    match &strand.methylation {
        Some(annotation) => {
            let mut bases = strand.bases.clone();
            crate::methylation::restore_unconverted_bases(&mut bases, annotation);
            std::borrow::Cow::Owned(bases)
        }
        _ => std::borrow::Cow::Borrowed(&strand.bases),
    }
}

/// A methylation call at one position of a two-strand duplex (see
/// [`DuplexConsensusCaller::molecule_call`]).
#[derive(Debug, Clone, Copy)]
struct MoleculeCall {
    /// The informative input's conversion pattern.
    pattern: ConversionPattern,
    /// The informative input's base (unconverted or converted).
    call: u8,
    /// The molecule's base confirmed by the other input (`C` or `G`).
    confirmed: u8,
}

#[expect(
    clippy::similar_names,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    reason = "consensus calling uses numeric casts for quality/position math and has domain-specific variable names"
)]
impl DuplexConsensusCaller {
    /// The `YX` (less-covered strand) minimum implied by `min_reads`.
    ///
    /// fgbio pads `--min-reads` to three values by repeating the last
    /// (`padTo(3, last)`), so the `YX` threshold is the third value when one was
    /// given and the last value otherwise. Returns `None` only for an empty
    /// slice, which [`Self::new`] rejects.
    #[must_use]
    pub fn min_yx_reads_for(min_reads: &[usize]) -> Option<usize> {
        min_reads.get(2).or_else(|| min_reads.last()).copied()
    }

    /// Whether `min_reads` lets a molecule observed on only one strand still
    /// yield a consensus — fgbio's `-M 1 1 0` single-strand mode, i.e. a `YX`
    /// minimum of 0.
    ///
    /// Callers that need this answer before a caller exists (the CLI's
    /// overlapping-consensus gate, and the threaded path, which decides before
    /// the per-batch caller is built) must go through here rather than
    /// re-deriving the padding rule, so the gate cannot drift from the
    /// `min_yx_reads` [`Self::new`] actually applies.
    #[must_use]
    pub fn allows_single_strand_consensus(min_reads: &[usize]) -> bool {
        Self::min_yx_reads_for(min_reads) == Some(0)
    }

    /// Validates `min_reads` against the rule [`Self::new`] applies: 1-3 values,
    /// ordered high to low (`total >= XY >= YX`) once fgbio's `padTo(3, last)`
    /// has filled the missing slots. No lower bound is imposed, matching fgbio.
    ///
    /// [`Self::new`] delegates here, so a caller that must reject bad input
    /// *before* a caller exists can fail fast without re-deriving the rule. The
    /// CLI's `--threads` path is exactly that case: it builds its per-batch
    /// caller inside the pipeline's process closure, i.e. after the output BAM
    /// has already been created, so an ordering violation caught only there
    /// surfaces as a wrapped I/O error from a worker and leaves a partial file.
    ///
    /// # Errors
    ///
    /// Returns an error if `min_reads` is empty, has more than 3 values, or the
    /// values are not in decreasing order (`total >= XY >= YX`).
    pub fn validate_min_reads(min_reads: &[usize]) -> Result<()> {
        // `min_yx_reads_for` is `None` only for an empty slice, so binding it here rather
        // than unwrapping below keeps the emptiness check in one place.
        let (Some(&min_total_reads), Some(&last), Some(min_yx_reads)) =
            (min_reads.first(), min_reads.last(), Self::min_yx_reads_for(min_reads))
        else {
            anyhow::bail!("min_reads parameter must have at least 1 value");
        };
        if min_reads.len() > 3 {
            anyhow::bail!(
                "min_reads parameter must have 1-3 values (total, [XY, [YX]]), got {} values",
                min_reads.len()
            );
        }

        // fgbio's `padTo(3, last)`: the missing slots repeat the last value given.
        let min_xy_reads = min_reads.get(1).copied().unwrap_or(last);

        // Validate min_reads ordering: yx <= xy <= total (matching fgbio)
        // For depth thresholds it's required that yx <= xy <= total
        if min_xy_reads > min_total_reads {
            anyhow::bail!("min-reads values must be specified high to low (total >= XY)");
        }
        if min_yx_reads > min_xy_reads {
            anyhow::bail!("min-reads values must be specified high to low (XY >= YX)");
        }

        Ok(())
    }

    /// Creates a new duplex consensus caller
    ///
    /// # Arguments
    /// * `read_name_prefix` - Prefix for consensus read names
    /// * `read_group_id` - Read group ID for consensus reads
    /// * `min_reads` - Vector of 1-3 values: [total, XY, YX]. If only 1 value, used for all.
    ///   If 2 values, [total, XY/YX]. If 3 values, [total, XY, YX].
    ///   XY is the larger strand count, YX is the smaller strand count.
    ///   Filtering happens at duplex level, not single-strand level (matching fgbio).
    /// * `min_input_base_quality` - Minimum base quality for consensus
    /// * `produce_per_base_tags` - Whether to output per-base depth/error tags
    /// * `trim` - Whether to quality-trim reads before consensus
    /// * `max_reads_per_strand` - Maximum reads per strand (downsample if exceeded)
    /// * `cell_tag` - Optional cellular barcode tag for filtering
    /// * `track_rejects` - Whether to track rejected reads for output
    /// * `error_rate_pre_umi` - Phred-scaled error rate prior to UMI integration
    /// * `error_rate_post_umi` - Phred-scaled error rate post UMI integration
    ///
    /// # Errors
    ///
    /// Returns an error if `min_reads` is empty, has more than 3 values, or the values
    /// are not in decreasing order (total >= XY >= YX).
    ///
    /// # Panics
    ///
    /// Panics if `min_reads` is empty (though this is checked and returns an error first).
    #[expect(
        clippy::too_many_arguments,
        reason = "constructor needs all configuration parameters from CLI options"
    )]
    #[expect(
        clippy::needless_pass_by_value,
        reason = "changing to &[usize] would require updating many call sites across the codebase"
    )]
    pub fn new(
        read_name_prefix: String,
        read_group_id: String,
        min_reads: Vec<usize>,
        min_input_base_quality: u8,
        produce_per_base_tags: bool,
        trim: bool,
        max_reads_per_strand: Option<usize>,
        cell_tag: Option<Tag>,
        track_rejects: bool,
        error_rate_pre_umi: u8,
        error_rate_post_umi: u8,
    ) -> Result<Self> {
        // Arity and ordering both live in `validate_min_reads` so the CLI can apply the
        // same rule before any output exists.
        Self::validate_min_reads(&min_reads)?;

        // Parse min_reads vector like fgbio: padTo(3, last)
        // [total, XY, YX] where XY >= YX (larger strand, smaller strand)
        let last = *min_reads.last().expect("min_reads was validated non-empty above");
        let min_total_reads = min_reads[0];
        let min_xy_reads = min_reads.get(1).copied().unwrap_or(last);
        let min_yx_reads =
            Self::min_yx_reads_for(&min_reads).expect("min_reads was validated non-empty above");

        // Create single-strand consensus caller with min_reads=1 (matching fgbio)
        // Filtering happens at duplex level based on input read counts, not at SS level
        let min_consensus_base_quality: PhredScore = MIN_PHRED;

        let ss_options = VanillaUmiConsensusOptions {
            min_reads: 1, // fgbio uses minReads=1 for SS caller
            min_input_base_quality,
            produce_per_base_tags,
            trim,
            max_reads: max_reads_per_strand,
            error_rate_pre_umi,
            error_rate_post_umi,
            min_consensus_base_quality,
            cell_tag,
            ..Default::default()
        };

        let ss_caller = VanillaUmiConsensusCaller::new_with_rejects_tracking(
            read_name_prefix.clone(),
            read_group_id.clone(),
            ss_options,
            track_rejects,
        );

        Ok(Self {
            read_name_prefix,
            read_group_id,
            min_total_reads,
            min_xy_reads,
            min_yx_reads,
            produce_per_base_tags,
            cell_tag,
            stats: ConsensusCallingStats::new(),
            ss_caller,
            rejected_reads: Vec::new(),
            track_rejects,
            rescue_half_mapped: false,
        })
    }

    /// Returns the caller with near-ties resolved under *rule* instead of the default.
    ///
    /// Duplex consensus is built on top of the single-strand caller, so the rule is forwarded
    /// there; see [`TieRule`]. Offered as a builder method rather than a twelfth constructor
    /// parameter because [`DuplexConsensusCaller::new`] is already at its argument limit.
    #[must_use]
    pub fn with_tie_rule(mut self, rule: TieRule) -> Self {
        self.ss_caller.set_tie_rule(rule);
        self
    }

    /// Returns the caller with molecules made only of half-mapped pairs called from their mapped
    /// reads alone, instead of as a pair in which an end may be built from unmapped reads.
    ///
    /// Each end with mapped reads is called from both strands where both have reads there and from
    /// one strand otherwise, and checked against `min_reads` on its own. Where only one end is
    /// called, it is written as a single unpaired consensus read. Unpaired reads are rejected as
    /// without this option, and make no difference to which molecules are called this way.
    /// [`ConsensusCaller::consensus_reads`] drops the unmapped reads itself and does not count them.
    #[must_use]
    pub fn with_half_mapped_rescue(mut self, rescue: bool) -> Self {
        self.rescue_half_mapped = rescue;
        self
    }

    /// Configures the duplex caller for methylation-aware consensus calling.
    ///
    /// Sets the methylation mode on the single-strand caller options and passes the reference
    /// and contig name mapping through to the SS caller.
    pub fn set_reference(
        &mut self,
        reference: std::sync::Arc<dyn crate::methylation::RefBaseProvider + Send + Sync>,
        ref_names: std::sync::Arc<Vec<String>>,
        methylation_mode: crate::MethylationMode,
    ) {
        self.ss_caller.options.methylation_mode = methylation_mode;
        self.ss_caller.set_reference(reference, ref_names);
        // Two-strand calls are decided from the molecule, so the strands count everywhere.
        self.ss_caller.set_methylation_count_all_positions(true);
    }

    /// Returns the rejected reads as raw BAM bytes
    #[must_use]
    pub fn rejected_reads(&self) -> &[Vec<u8>] {
        &self.rejected_reads
    }

    /// Takes ownership of the rejected reads, leaving an empty Vec
    pub fn take_rejected_reads(&mut self) -> Vec<Vec<u8>> {
        std::mem::take(&mut self.rejected_reads)
    }

    /// Clears the rejected reads buffer
    pub fn clear_rejected_reads(&mut self) {
        self.rejected_reads.clear();
    }

    /// Clears all per-group state to prepare for reuse
    ///
    /// This resets statistics and rejected reads while preserving the caller's
    /// configuration and reusable components.
    pub fn clear(&mut self) {
        self.stats = ConsensusCallingStats::default();
        self.rejected_reads.clear();
        self.ss_caller.clear();
    }

    /// Parses MI tag to extract base UMI and strand (/A or /B)
    ///
    /// Returns (`base_umi`, strand) where strand is 'A', 'B', or None if no suffix
    #[cfg(test)]
    fn parse_mi_tag(mi: &str) -> (String, Option<char>) {
        if let Some(stripped) = mi.strip_suffix("/A") {
            (stripped.to_string(), Some('A'))
        } else if let Some(stripped) = mi.strip_suffix("/B") {
            (stripped.to_string(), Some('B'))
        } else {
            (mi.to_string(), None)
        }
    }

    /// Extracts strand suffix from MI tag bytes using fast byte-level operations.
    ///
    /// Returns:
    /// - `Ok(Some('A'))` if tag ends with "/A"
    /// - `Ok(Some('B'))` if tag ends with "/B"
    /// - `Ok(None)` if no valid suffix (will be handled as error by caller)
    /// - The `base_mi` is the tag without the suffix
    #[inline]
    fn extract_strand_from_mi_bytes(mi_bytes: &[u8]) -> Option<char> {
        // Check for /A or /B suffix (need at least 2 bytes: "/" and "A" or "B")
        if mi_bytes.len() >= 2 {
            let len = mi_bytes.len();
            if mi_bytes[len - 2] == b'/' {
                match mi_bytes[len - 1] {
                    b'A' => return Some('A'),
                    b'B' => return Some('B'),
                    _ => {}
                }
            }
        }
        None
    }

    /// Extracts base MI (without /A or /B suffix) from MI tag bytes.
    ///
    /// Assumes the tag has a valid suffix (caller should verify with `extract_strand_from_mi_bytes`).
    #[inline]
    fn base_mi_from_bytes(mi_bytes: &[u8]) -> String {
        if mi_bytes.len() >= 2 {
            // Safe: we're slicing off the last 2 bytes ("/A" or "/B")
            String::from_utf8_lossy(&mi_bytes[..mi_bytes.len() - 2]).into_owned()
        } else {
            String::from_utf8_lossy(mi_bytes).into_owned()
        }
    }

    /// Quick check if a group of reads has both /A and /B strands.
    ///
    /// This is an optimization to skip expensive operations (like overlapping consensus)
    /// when a group cannot possibly produce duplex output. Returns `true` only if there
    /// is at least one read with /A suffix AND at least one read with /B suffix.
    ///
    /// This check is O(n) in the worst case but typically returns early once both
    /// strands are found.
    #[cfg(test)]
    #[must_use]
    pub fn has_both_strands(reads: &[RawRecord]) -> bool {
        if reads.len() < 2 {
            return false;
        }

        let mut has_a = false;
        let mut has_b = false;

        for read in reads {
            if let Some(mi_bytes) = RawRecordView::new(read).tags().find_string(SamTag::MI) {
                match Self::extract_strand_from_mi_bytes(mi_bytes) {
                    Some('A') => {
                        has_a = true;
                        if has_b {
                            return true;
                        }
                    }
                    Some('B') => {
                        has_b = true;
                        if has_a {
                            return true;
                        }
                    }
                    _ => {}
                }
            }
        }

        false
    }

    /// Partitions records by strand (A or B) using optimized byte-level operations on raw BAM bytes.
    ///
    /// This is an optimized version that avoids `HashMap` allocation since reads
    /// are already grouped by base MI (without /A or /B suffix) by the MI group iterator.
    ///
    /// Returns (`Option<base_mi>`, `a_records`, `b_records`) or an error if any read has an invalid MI tag.
    ///
    /// IMPORTANT: This function requires that all reads have MI tags with /A or /B suffixes.
    /// The duplex command MUST be used with reads grouped using the "paired" strategy.
    fn partition_records_by_strand(
        records: Vec<RawRecord>,
    ) -> Result<(Option<String>, Vec<RawRecord>, Vec<RawRecord>)> {
        if records.is_empty() {
            return Ok((None, Vec::new(), Vec::new()));
        }

        // Pre-allocate with estimated capacity (assume roughly even split)
        let half_capacity = (records.len() / 2).max(1);
        let mut a_records = Vec::with_capacity(half_capacity);
        let mut b_records = Vec::with_capacity(half_capacity);

        let mut base_mi: Option<String> = None;

        for record in records {
            // Extract strand info before moving the record (drop borrow before push)
            let is_a_strand = {
                let Some(mi_bytes) = RawRecordView::new(&record).tags().find_string(SamTag::MI)
                else {
                    let read_name =
                        String::from_utf8_lossy(RawRecordView::new(&record).read_name());
                    bail!(
                        "Read '{read_name}' is missing MI tag. \
                        The duplex command requires all reads to have MI tags. \
                        Please run 'fgumi group' on your input BAM first."
                    );
                };
                if base_mi.is_none() {
                    base_mi = Some(Self::base_mi_from_bytes(mi_bytes));
                }
                match Self::extract_strand_from_mi_bytes(mi_bytes) {
                    Some('A') => true,
                    Some('B') => false,
                    _ => {
                        let mi_str = String::from_utf8_lossy(mi_bytes).into_owned();
                        bail!(
                            "Read has MI tag '{mi_str}' without /A or /B suffix. \
                            The duplex command requires reads to be grouped using the 'paired' strategy, \
                            which adds /A and /B suffixes to MI tags to indicate the strand of the source \
                            duplex molecule. Please run 'fgumi group --strategy paired' on your input BAM \
                            before running duplex consensus calling."
                        );
                    }
                }
            };

            if is_a_strand {
                a_records.push(record);
            } else {
                b_records.push(record);
            }
        }

        Ok((base_mi, a_records, b_records))
    }

    /// Groups reads by base MI tag (without /A or /B suffix) and strand.
    ///
    /// IMPORTANT: This function requires that all reads have MI tags with /A or /B suffixes.
    /// The duplex command MUST be used with reads grouped using the "paired" strategy,
    /// which adds these suffixes to indicate the strand of the source duplex molecule.
    ///
    /// NOTE: This function is used only in tests. Production code uses
    /// [`partition_reads_by_strand_simple`] which is more efficient.
    #[cfg(test)]
    #[expect(
        clippy::type_complexity,
        reason = "tuple return type is clearer than a one-off struct for test grouping"
    )]
    fn group_by_mi_and_strand(
        reads: Vec<RawRecord>,
    ) -> Result<AHashMap<String, (Vec<RawRecord>, Vec<RawRecord>)>> {
        let mut groups: AHashMap<String, (Vec<RawRecord>, Vec<RawRecord>)> = AHashMap::new();

        for read in reads {
            // Extract MI tag bytes from the raw record. Missing MI on duplex input is a
            // fatal error: the input must be grouped with `fgumi group --strategy paired`.
            let mi = {
                let view = RawRecordView::new(&read);
                let Some(mi_bytes) = view.tags().find_string(SamTag::MI) else {
                    let read_name = String::from_utf8_lossy(view.read_name());
                    bail!("Read '{read_name}' is missing MI tag");
                };
                String::from_utf8(mi_bytes.to_vec()).context("MI tag is not valid UTF-8")?
            };
            let (base_mi, strand) = Self::parse_mi_tag(&mi);

            let entry = groups.entry(base_mi).or_insert_with(|| (Vec::new(), Vec::new()));

            match strand {
                Some('A') => entry.0.push(read),
                Some('B') => entry.1.push(read),
                None => {
                    // No strand suffix - this is an error!
                    bail!(
                        "Read has MI tag '{mi}' without /A or /B suffix. \
                        The duplex command requires reads to be grouped using the 'paired' strategy, \
                        which adds /A and /B suffixes to MI tags to indicate the strand of the source \
                        duplex molecule. Please run 'fgumi group --strategy paired' on your input BAM \
                        before running duplex consensus calling."
                    );
                }
                Some(c) => {
                    // Invalid strand suffix character
                    bail!(
                        "Read has MI tag '{mi}' with invalid strand suffix '{c}'. \
                        Expected /A or /B suffix only."
                    );
                }
            }
        }

        Ok(groups)
    }

    /// Helper function to extract integer value from SAM tag, handling different integer types
    #[cfg(test)]
    fn extract_int_tag(
        data: &noodles::sam::alignment::record_buf::Data,
        tag: noodles::sam::alignment::record::data::field::Tag,
    ) -> Option<i32> {
        use noodles::sam::alignment::record_buf::data::field::Value;
        match data.get(&tag)? {
            Value::Int8(v) => Some(i32::from(*v)),
            Value::UInt8(v) => Some(i32::from(*v)),
            Value::Int16(v) => Some(i32::from(*v)),
            Value::UInt16(v) => Some(i32::from(*v)),
            Value::Int32(v) => Some(*v),
            Value::UInt32(v) => i32::try_from(*v).ok(),
            _ => None,
        }
    }

    /// Returns true if the record is a paired read (fgbio's `_.paired`).
    fn is_paired(record: &RawRecord) -> bool {
        RawRecordView::new(record).flags() & flags::PAIRED != 0
    }

    /// Returns true if the record is a paired first-of-pair read.
    ///
    /// An unpaired/fragment read is never treated as R1.
    fn is_paired_r1(record: &RawRecord) -> bool {
        let flg = RawRecordView::new(record).flags();
        (flg & flags::PAIRED != 0) && (flg & flags::FIRST_SEGMENT != 0)
    }

    /// Returns true if the record is a paired second-of-pair read.
    ///
    /// An unpaired/fragment read is never treated as R2. `FIRST_SEGMENT == 0`
    /// alone is insufficient since unpaired reads have both segment bits clear.
    fn is_paired_r2(record: &RawRecord) -> bool {
        let flg = RawRecordView::new(record).flags();
        (flg & flags::PAIRED != 0) && (flg & flags::LAST_SEGMENT != 0)
    }

    /// Checks if there are enough input reads according to the `min_reads` thresholds.
    /// This matches fgbio's `hasMinimumNumberOfReads` logic.
    ///
    /// Counts only R1 reads (first of pair) for each strand, sorts them so XY >= YX,
    /// then checks: `total >= min_total AND xy >= min_xy AND yx >= min_yx`
    fn has_minimum_number_of_reads(
        a_records: &[RawRecord],
        b_records: &[RawRecord],
        min_total_reads: usize,
        min_xy_reads: usize,
        min_yx_reads: usize,
    ) -> bool {
        // Count R1s only (first of pair) for each strand
        // Match fgbio: x.count(r => r.paired && r.firstOfPair)
        let num_a = a_records.iter().filter(|r| Self::is_paired_r1(r)).count();
        let num_b = b_records.iter().filter(|r| Self::is_paired_r1(r)).count();

        // Sort so xy is the larger count, yx is the smaller
        let (num_xy, num_yx) = if num_a >= num_b { (num_a, num_b) } else { (num_b, num_a) };

        let total = num_xy + num_yx;

        min_total_reads <= total && min_xy_reads <= num_xy && min_yx_reads <= num_yx
    }

    /// Check if a `DuplexConsensusRead` has the minimum number of reads required.
    /// Uses the max depth from AB and BA consensuses to determine if we have enough reads.
    fn duplex_consensus_has_minimum_reads(
        consensus: &DuplexConsensusRead,
        min_total_reads: usize,
        min_xy_reads: usize,
        min_yx_reads: usize,
    ) -> bool {
        // Get max depth from AB and BA consensuses
        let num_a = consensus.ab_consensus.max_depth() as usize;
        let num_b = consensus.ba_consensus.as_ref().map_or(0, |b| b.max_depth() as usize);

        // Sort so xy is the larger count, yx is the smaller
        let (num_xy, num_yx) = if num_a >= num_b { (num_a, num_b) } else { (num_b, num_a) };

        let total = num_xy + num_yx;

        min_total_reads <= total && min_xy_reads <= num_xy && min_yx_reads <= num_yx
    }

    /// Checks the reads at one end of a rescued molecule (see [`Self::with_half_mapped_rescue`])
    /// against `--min-reads`: `reads` of one strand, and those of the other unless it has none there.
    /// Reads of one strand that would be enough if `min_yx_reads` did not ask for the other strand
    /// too are rejected for that, not as too few.
    fn check_rescued_end(
        reads: usize,
        other_strand: Option<usize>,
        min_total_reads: usize,
        min_xy_reads: usize,
        min_yx_reads: usize,
    ) -> Result<(), RejectionReason> {
        let other = other_strand.unwrap_or(0);
        let (xy, yx) = (reads.max(other), reads.min(other));
        if xy + yx < min_total_reads || xy < min_xy_reads {
            Err(RejectionReason::InsufficientReads)
        } else if yx >= min_yx_reads {
            Ok(())
        } else if other_strand.is_none() {
            Err(RejectionReason::SingleStrandOnly)
        } else {
            Err(RejectionReason::InsufficientReads)
        }
    }

    /// Calls one end of a molecule from the consensus reads of whichever strands have reads there,
    /// counting errors against the source reads of both where there are two.
    fn call_end(
        ab: Option<&VanillaConsensusRead>,
        ba: Option<&VanillaConsensusRead>,
    ) -> Option<DuplexConsensusRead> {
        let sources: Option<Vec<SourceRead>> = ab.zip(ba).map(|(ab, ba)| {
            ab.source_reads.iter().chain(&ba.source_reads).flatten().cloned().collect()
        });
        let sources = sources.as_deref().filter(|reads| !reads.is_empty());
        Self::duplex_consensus(ab, ba, sources)
    }

    /// Check if all mapped reads in an iterator are on the same strand.
    /// Returns true if they have the same orientation (all forward or all reverse), or if there are
    /// none. The strand flag of an unmapped read says nothing about its alignment and is ignored.
    fn are_all_same_strand<'a>(reads: impl Iterator<Item = &'a RawRecord>) -> bool {
        let mut reads = reads.filter(|r| !r.is_unmapped());
        let Some(first) = reads.next() else {
            return true;
        };
        let first_is_reverse = RawRecordView::new(first).flags() & flags::REVERSE != 0;
        reads.all(|r| (RawRecordView::new(r).flags() & flags::REVERSE != 0) == first_is_reverse)
    }

    // Helper function to cap quality scores to valid range [2, 93]
    fn cap_quality(score: i32) -> u8 {
        if score < MIN_PHRED.into() {
            MIN_PHRED
        } else if score > MAX_PHRED.into() {
            MAX_PHRED
        } else {
            score as u8
        }
    }

    /// Checks if a source base differs from the consensus base (error detection).
    /// Returns true if both bases are called (not N) and they differ.
    /// This matches fgbio's `isError` function.
    #[inline]
    fn is_error(source_base: u8, consensus_base: u8) -> bool {
        const NO_CALL: u8 = b'N';
        source_base != NO_CALL && consensus_base != NO_CALL && source_base != consensus_base
    }

    /// A single-strand consensus used alone as a duplex record, with its methylation counts
    /// gated to the reference-informative positions (there is no second strand to confirm the
    /// molecule, so it calls like simplex).
    fn gated_single_strand(consensus: &VanillaConsensusRead) -> VanillaConsensusRead {
        let mut gated = consensus.clone();
        if let Some(annotation) = gated.methylation.as_mut() {
            crate::methylation::gate_to_informative(annotation);
        }
        gated
    }

    /// The methylation call at one position of a two-strand duplex, if any.
    ///
    /// `ct_base`/`ga_base` are the C→T and G→A inputs' bases there (same read orientation).
    /// The G→A input cannot convert a cytosine of the molecule's C→T-read strand, so where it
    /// shows `C` it confirms that the molecule has `C` and the C→T input carries the call;
    /// likewise the C→T input confirms a `G` for the G→A input. A valid call is the informative
    /// input's unconverted or converted base. Both confirmations at once (a C/G conflict), an
    /// invalid base, or no confirmation is no call.
    fn molecule_call(ct_base: u8, ga_base: u8) -> Option<MoleculeCall> {
        let (ct, ga) = (ct_base.to_ascii_uppercase(), ga_base.to_ascii_uppercase());
        match (ga == b'C', ct == b'G') {
            (true, false) if matches!(ct, b'C' | b'T') => Some(MoleculeCall {
                pattern: ConversionPattern::CToT,
                call: ct_base,
                confirmed: b'C',
            }),
            (false, true) if matches!(ga, b'G' | b'A') => Some(MoleculeCall {
                pattern: ConversionPattern::GToA,
                call: ga_base,
                confirmed: b'G',
            }),
            _ => None,
        }
    }

    /// Combine two strand consensuses base by base with fgbio's duplex rule:
    /// agreement sums the qualities; disagreement takes the higher-quality base
    /// at the quality difference (no call on a tie); an `N` on either strand, or
    /// a minimum quality, masks the base. Errors count source reads disagreeing
    /// with the call, or are derived from the strands' own error counts when no
    /// source reads are kept. Returns the duplex `(bases, quals, errors)`.
    ///
    /// When `ANNOTATED`, a strand may carry a methylation annotation
    /// (`a_meth`/`b_meth`, already truncated to `len`): methylation calls are
    /// made where the two strands' conversion patterns confirm one another, and
    /// each strand's evidence is kept only at those calls. With neither strand
    /// annotated no position can be a call, so the caller instantiates
    /// `ANNOTATED = false`, which compiles the methylation checks out of the
    /// per-base loop: one rule, two instantiations, and a run without
    /// methylation does not pay for the per-base call checks.
    #[expect(
        clippy::too_many_lines,
        reason = "the per-base methylation-aware combination reads clearest as one loop"
    )]
    fn combine_strands<const ANNOTATED: bool>(
        a: &VanillaConsensusRead,
        b: &VanillaConsensusRead,
        len: usize,
        source_reads: Option<&[SourceRead]>,
        a_meth: &mut Option<crate::methylation::MethylationAnnotation>,
        b_meth: &mut Option<crate::methylation::MethylationAnnotation>,
    ) -> (Vec<u8>, Vec<u8>, Vec<u16>) {
        const NO_CALL: u8 = b'N';
        const NO_CALL_QUAL: u8 = MIN_PHRED;

        let mut bases = Vec::with_capacity(len);
        let mut quals = Vec::with_capacity(len);
        let mut errors = Vec::with_capacity(len);
        // Per-strand methylation evidence, kept below only at methylation calls. The
        // C→T and G→A inputs are told apart by pattern (in the duplex R2 record the
        // C→T input is the BA strand); without both there is no confirming strand, so
        // no calls.
        let ct_input_is_a = if ANNOTATED {
            match (&a_meth, &b_meth) {
                (Some(first), Some(second)) if first.pattern != second.pattern => {
                    Some(first.pattern == ConversionPattern::CToT)
                }
                _ => None,
            }
        } else {
            None
        };

        for i in 0..len {
            let a_base = a.bases[i];
            let b_base = b.bases[i];
            let a_qual = i32::from(a.quals[i]);
            let b_qual = i32::from(b.quals[i]);

            // At a methylation call only the informative input keeps its counts; every
            // other position keeps none.
            let informative_call = if ANNOTATED {
                ct_input_is_a.and_then(|ct_is_a| {
                    let (ct_base, ga_base) =
                        if ct_is_a { (a_base, b_base) } else { (b_base, a_base) };
                    Self::molecule_call(ct_base, ga_base)
                })
            } else {
                None
            };
            // Whether the reference has the cytosine the call is at (read before the
            // evidence is rewritten below).
            let reference_has_cytosine = informative_call.is_some_and(|c| {
                [a_meth.as_ref(), b_meth.as_ref()]
                    .into_iter()
                    .flatten()
                    .any(|m| m.pattern == c.pattern && m.evidence[i].informative)
            });
            if ANNOTATED {
                for meth in [a_meth.as_mut(), b_meth.as_mut()].into_iter().flatten() {
                    let ev = &mut meth.evidence[i];
                    if informative_call.is_some_and(|c| c.pattern == meth.pattern) {
                        ev.informative = true;
                    } else {
                        *ev = crate::methylation::MethylationEvidence::default();
                    }
                }
            }

            // Calculate raw consensus base and quality (fgbio algorithm)
            // A call is agreement on the molecule's base: the confirmed base, with the
            // summed quality. Where the informative strand shows the converted base and
            // the reference has no cytosine there, the pair is either an unmethylated
            // cytosine the reference lacks or a T:A (A:T) pair with one error on the
            // confirming strand, and only the confirming strand supports the cytosine:
            // the base takes that strand's quality alone.
            let (raw_base, raw_qual) = if let Some(c) = informative_call {
                let (_, _, converted) = c.pattern.bases();
                let confirming_qual =
                    if (c.pattern == ConversionPattern::CToT) == (ct_input_is_a == Some(true)) {
                        b_qual
                    } else {
                        a_qual
                    };
                let qual = if c.call.eq_ignore_ascii_case(&converted) && !reference_has_cytosine {
                    Self::cap_quality(confirming_qual)
                } else {
                    Self::cap_quality(a_qual + b_qual)
                };
                (c.confirmed, qual)
            } else if a_base == b_base {
                // Agreement: sum qualities (capped)
                (a_base, Self::cap_quality(a_qual + b_qual))
            } else if a_qual > b_qual {
                // Disagreement: take higher quality base
                (a_base, Self::cap_quality(a_qual - b_qual))
            } else if b_qual > a_qual {
                (b_base, Self::cap_quality(b_qual - a_qual))
            } else {
                // Equal qualities, different bases: no confidence
                (a_base, NO_CALL_QUAL)
            };

            // Mask to N if either input is N or quality is minimum
            let (final_base, final_qual) =
                if a_base == NO_CALL || b_base == NO_CALL || raw_qual == NO_CALL_QUAL {
                    (NO_CALL, NO_CALL_QUAL)
                } else {
                    (raw_base, raw_qual)
                };

            bases.push(final_base);
            quals.push(final_qual);

            let error_count = if let Some(c) = informative_call {
                // Each source read is compared with what its own strand should show:
                // the call on the informative strand, the confirmed base on the other.
                if let Some(source_reads) = source_reads {
                    let num_errors = source_reads
                        .iter()
                        .filter(|sr| {
                            let expected =
                                if ConversionPattern::from_read_flags(sr.flags) == c.pattern {
                                    c.call
                                } else {
                                    c.confirmed
                                };
                            sr.bases.len() > i && Self::is_error(sr.bases[i], expected)
                        })
                        .count();
                    clamp_combined_error_to_fgbio_short(
                        i64::try_from(num_errors).unwrap_or(i64::MAX),
                    )
                } else {
                    clamp_combined_error_to_fgbio_short(
                        i64::from(a.errors[i]) + i64::from(b.errors[i]),
                    )
                }
            } else if let Some(source_reads) = source_reads {
                // Exact method: count disagreements with source reads
                let mut num_errors = 0i32;
                for sr in source_reads {
                    if sr.bases.len() > i && Self::is_error(sr.bases[i], raw_base) {
                        num_errors += 1;
                    }
                }
                clamp_combined_error_to_fgbio_short(i64::from(num_errors))
            } else {
                // Approximate method when source reads unavailable
                let a_err = i32::from(a.errors[i]);
                let b_err = i32::from(b.errors[i]);
                let a_dep = i32::from(a.depths[i]);
                let b_dep = i32::from(b.depths[i]);

                let err = if a_base == b_base {
                    a_err + b_err
                } else if raw_base == a_base {
                    a_err + (b_dep - b_err)
                } else {
                    b_err + (a_dep - a_err)
                };
                clamp_combined_error_to_fgbio_short(i64::from(err))
            };

            errors.push(error_count);
        }

        (bases, quals, errors)
    }

    /// Creates a duplex consensus read from AB and BA single-strand consensuses.
    ///
    /// This matches fgbio's `duplexConsensus` method exactly:
    /// - Takes optional AB and BA `VanillaConsensusReads`
    /// - Returns a `DuplexConsensusRead` containing the duplex sequence/quality
    /// - Stores references to the truncated AB and BA consensuses
    ///
    /// # Arguments
    /// * `ab` - Optional AB strand single-strand consensus
    /// * `ba` - Optional BA strand single-strand consensus
    /// * `source_reads` - Optional source reads for error calculation
    pub(crate) fn duplex_consensus(
        ab: Option<&VanillaConsensusRead>,
        ba: Option<&VanillaConsensusRead>,
        source_reads: Option<&[SourceRead]>,
    ) -> Option<DuplexConsensusRead> {
        // Calculate length as minimum of both consensuses (fgbio behavior)
        let len = std::cmp::min(
            ab.map_or(usize::MAX, VanillaConsensusRead::len),
            ba.map_or(usize::MAX, VanillaConsensusRead::len),
        );

        // Filter out consensuses that have no coverage in the truncated region
        let ab_filtered = ab.filter(|a| a.depths.iter().take(len).any(|&d| d > 0));
        let ba_filtered = ba.filter(|b| b.depths.iter().take(len).any(|&d| d > 0));

        match (ab_filtered, ba_filtered) {
            (Some(a), None) => {
                // Only AB strand - use it directly. With no second strand to confirm the
                // molecule it calls like simplex: counts only at reference-informative positions.
                Some(DuplexConsensusRead {
                    id: a.id.clone(),
                    bases: a.bases.clone(),
                    quals: a.quals.clone(),
                    errors: a.errors.clone(),
                    ab_consensus: Self::gated_single_strand(a),
                    ba_consensus: None,
                    is_ba_only: false,
                })
            }
            (None, Some(b)) => {
                // Only BA strand - use it directly, gated as above.
                Some(DuplexConsensusRead {
                    id: b.id.clone(),
                    bases: b.bases.clone(),
                    quals: b.quals.clone(),
                    errors: b.errors.clone(),
                    ab_consensus: Self::gated_single_strand(b),
                    ba_consensus: None,
                    is_ba_only: true,
                })
            }
            (Some(a), Some(b)) => {
                // Both strands - combine them
                let id = a.id.clone();
                let mut a_meth = a.methylation.as_ref().map(|m| m.truncate(len));
                let mut b_meth = b.methylation.as_ref().map(|m| m.truncate(len));
                let (bases, quals, errors) = if a_meth.is_none() && b_meth.is_none() {
                    Self::combine_strands::<false>(
                        a,
                        b,
                        len,
                        source_reads,
                        &mut a_meth,
                        &mut b_meth,
                    )
                } else {
                    Self::combine_strands::<true>(a, b, len, source_reads, &mut a_meth, &mut b_meth)
                };

                // Truncate AB and BA consensuses to match duplex length
                let ab_truncated = VanillaConsensusRead {
                    id: a.id.clone(),
                    bases: a.bases[..len].to_vec(),
                    quals: a.quals[..len].to_vec(),
                    depths: a.depths[..len].to_vec(),
                    errors: a.errors[..len].to_vec(),
                    source_reads: None,
                    methylation: a_meth,
                };

                let ba_truncated = VanillaConsensusRead {
                    id: b.id.clone(),
                    bases: b.bases[..len].to_vec(),
                    quals: b.quals[..len].to_vec(),
                    depths: b.depths[..len].to_vec(),
                    errors: b.errors[..len].to_vec(),
                    source_reads: None,
                    methylation: b_meth,
                };

                Some(DuplexConsensusRead {
                    id,
                    bases,
                    quals,
                    errors,
                    ab_consensus: ab_truncated,
                    ba_consensus: Some(ba_truncated),
                    is_ba_only: false,
                })
            }
            (None, None) => None,
        }
    }

    /// Writes a `DuplexConsensusRead` as raw BAM bytes into `output`.
    ///
    /// This is the second stage of the two-stage consensus calling process.
    /// Matches fgbio's `createSamRecord` for duplex consensus.
    ///
    /// # Arguments
    /// * `builder` - Reusable builder for raw BAM record construction
    /// * `read_name_buf` - Reusable buffer holding the record's read name
    /// * `output` - `ConsensusOutput` to append the record into
    /// * `consensus` - The duplex consensus read to convert
    /// * `read_type` - Whether this is R1 or R2
    /// * `umi` - The UMI string (base MI without /A or /B suffix)
    /// * `source_reads_a` - Source reads from A strand for RX tag consensus
    /// * `source_reads_b` - Source reads from B strand for RX tag consensus
    /// * `produce_per_base_tags` - Whether to include per-base tags
    /// * `read_name_prefix` - Prefix for the read name
    /// * `read_group_id` - Read group ID
    /// * `first_of_pair` - Whether this is first of pair (for RX orientation)
    /// * `cell_tag` - Optional cell barcode tag (e.g., CB)
    /// * `cell_barcode` - Optional cell barcode value to add to record
    ///
    /// # Errors
    ///
    /// Returns an error if the `<prefix>:<UMI>` read name exceeds BAM's
    /// 254-byte limit, which an over-long input-derived `umi` can cause.
    #[expect(
        clippy::too_many_arguments,
        reason = "duplex record construction requires many parameters from the calling context"
    )]
    #[expect(
        clippy::too_many_lines,
        reason = "BAM record construction has many sequential tag-writing steps"
    )]
    pub(crate) fn duplex_read_into(
        builder: &mut UnmappedSamBuilder,
        read_name_buf: &mut Vec<u8>,
        output: &mut ConsensusOutput,
        consensus: &DuplexConsensusRead,
        read_type: ReadType,
        umi: &str,
        source_reads_a: &[&RawRecord],
        source_reads_b: &[&RawRecord],
        produce_per_base_tags: bool,
        read_name_prefix: &str,
        read_group_id: &str,
        first_of_pair: bool,
        methylation_mode: crate::MethylationMode,
        cell_tag: Option<Tag>,
        cell_barcode: Option<&str>,
    ) -> Result<()> {
        // Build flags
        let mut flag = flags::UNMAPPED;
        match read_type {
            ReadType::R1 => {
                flag |= flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED;
            }
            ReadType::R2 => {
                flag |= flags::PAIRED | flags::LAST_SEGMENT | flags::MATE_UNMAPPED;
            }
            ReadType::Fragment => {
                // No pair flags for fragment
            }
        }

        // Build the record (name, flags, bases, quals)
        write_consensus_read_name(read_name_buf, read_name_prefix, umi);
        // Per-strand methylation annotations (restored into SEQ and listed in MM/ML).
        let strand_annotations: Vec<&crate::methylation::MethylationAnnotation> = [
            consensus.ab_consensus.methylation.as_ref(),
            consensus.ba_consensus.as_ref().and_then(|ba| ba.methylation.as_ref()),
        ]
        .into_iter()
        .flatten()
        .collect();
        // A duplex consensus establishes the molecule's genotype (a C>T mutation shows on both
        // strands and carries no methylation evidence), so SEQ is the molecule's sequence and
        // methylation is carried by MM/ML. A two-strand record already holds the confirmed base
        // at each call; a single-strand record has its calls restored to the unconverted base.
        let molecule_seq = !strand_annotations.is_empty();
        let methylation_tags = molecule_seq.then(|| {
            crate::methylation::duplex_methylation_tags(
                &consensus.bases,
                &strand_annotations,
                methylation_mode,
            )
        });
        let emitted_bases: &[u8] = methylation_tags.as_ref().map_or(&consensus.bases, |t| &t.seq);
        // The UMI is input-derived, so an over-long name is bad data rather than
        // a bug; propagate instead of panicking mid-write, naming the offending read so the
        // failing molecule is findable in a batch run.
        builder
            .try_build_record(read_name_buf, flag, emitted_bases, &consensus.quals)
            .with_context(|| consensus_read_name_too_long_context(read_name_buf))?;

        // 1. MI tag (string)
        builder.append_string_tag(SamTag::MI, umi.as_bytes());

        // 2. Cell barcode tag if present
        if let (Some(tag), Some(barcode)) = (cell_tag, cell_barcode) {
            let tag_bytes: [u8; 2] = <[u8; 2]>::from(tag);
            builder.append_string_tag(tag_bytes, barcode.as_bytes());
        }

        // 3. RG tag (string)
        builder.append_string_tag(SamTag::RG, read_group_id.as_bytes());

        // Realign-window tag: copied from the first source read that carries it (the A-R1 and
        // B-R2 reads feeding one consensus read share a window), falling back to the B strand
        // when no A read has one, once every source read's `rw` has been checked to parse.
        if let Some(rw) = crate::source_window::first_source_window(
            source_reads_a.iter().chain(source_reads_b).map(AsRef::<[u8]>::as_ref),
        )? {
            builder.append_string_tag(SamTag::RW, rw);
        }

        // Calculate AB strand metrics
        let ab = &consensus.ab_consensus;
        let ba_opt = consensus.ba_consensus.as_ref();
        // Per-strand bases (`ac`/`bc`) follow the SEQ convention: in methylation mode each
        // strand's calls are restored (`methylation_strand_bases`), so a strand that saw a
        // conversion agrees with the strand that confirms the molecule's base.

        // Clamp each per-base depth to fgbio's `Short` ceiling before max/min, so the
        // scalar aD/aM match fgbio (which derives them from its capped `Array[Short]`).
        let ab_depth_max =
            ab.depths.iter().map(|&d| clamp_per_base_to_fgbio_short(d)).max().unwrap_or(0);
        let ab_depth_min =
            ab.depths.iter().map(|&d| clamp_per_base_to_fgbio_short(d)).min().unwrap_or(0);
        let ab_total_depth: i64 =
            ab.depths.iter().map(|&d| i64::from(clamp_per_base_to_fgbio_short(d))).sum();
        // Clamp each per-base error count to the same `Short` ceiling before summing, so the
        // aE numerator matches fgbio (which stores `abConsensus.errors` as a capped `Array[Short]`).
        let ab_total_errors: i64 =
            ab.errors.iter().map(|&e| i64::from(clamp_per_base_to_fgbio_short(e))).sum();
        let ab_error_rate =
            if ab_total_depth > 0 { ab_total_errors as f32 / ab_total_depth as f32 } else { 0.0 };

        // 4. AB strand tags: aD (int, max depth), aE (float, error rate), aM (int, min depth)
        builder.append_int_tag(SamTag::AD, ab_depth_max);
        builder.append_float_tag(SamTag::AE, ab_error_rate);
        builder.append_int_tag(SamTag::AM, ab_depth_min);

        // 5. Per-base AB tags if requested
        if produce_per_base_tags {
            builder.append_string_tag(SamTag::AC, &methylation_strand_bases(ab));

            let ab_depths_i16: Vec<i16> =
                ab.depths.iter().map(|&d| i16::try_from(d).unwrap_or(i16::MAX)).collect();
            builder.append_i16_array_tag(SamTag::AD_BASES, &ab_depths_i16);

            let ab_errors_i16: Vec<i16> =
                ab.errors.iter().map(|&e| i16::try_from(e).unwrap_or(i16::MAX)).collect();
            builder.append_i16_array_tag(SamTag::AE_BASES, &ab_errors_i16);

            builder.append_phred33_string_tag(SamTag::AQ, &ab.quals);
        }

        // Calculate BA strand metrics
        let (ba_depth_max, ba_depth_min, ba_error_rate) = if let Some(ba) = ba_opt {
            let ba_depth_max =
                ba.depths.iter().map(|&d| clamp_per_base_to_fgbio_short(d)).max().unwrap_or(0);
            let ba_depth_min =
                ba.depths.iter().map(|&d| clamp_per_base_to_fgbio_short(d)).min().unwrap_or(0);
            let ba_total_depth: i64 =
                ba.depths.iter().map(|&d| i64::from(clamp_per_base_to_fgbio_short(d))).sum();
            // Same `Short`-ceiling cap on the bE numerator as the aE strand above.
            let ba_total_errors: i64 =
                ba.errors.iter().map(|&e| i64::from(clamp_per_base_to_fgbio_short(e))).sum();
            let ba_error_rate = if ba_total_depth > 0 {
                ba_total_errors as f32 / ba_total_depth as f32
            } else {
                0.0
            };
            (ba_depth_max, ba_depth_min, ba_error_rate)
        } else {
            (0i32, 0i32, 0.0f32)
        };

        // 6. BA strand tags: bD (int), bE (float), bM (int)
        builder.append_int_tag(SamTag::BD, ba_depth_max);
        builder.append_float_tag(SamTag::BE, ba_error_rate);
        builder.append_int_tag(SamTag::BM, ba_depth_min);

        // 7. Per-base BA tags if requested and BA strand exists
        if produce_per_base_tags && let Some(ba) = ba_opt {
            builder.append_string_tag(SamTag::BC_BASES, &methylation_strand_bases(ba));

            let ba_depths_i16: Vec<i16> =
                ba.depths.iter().map(|&d| i16::try_from(d).unwrap_or(i16::MAX)).collect();
            builder.append_i16_array_tag(SamTag::BD_BASES, &ba_depths_i16);

            let ba_errors_i16: Vec<i16> =
                ba.errors.iter().map(|&e| i16::try_from(e).unwrap_or(i16::MAX)).collect();
            builder.append_i16_array_tag(SamTag::BE_BASES, &ba_errors_i16);

            builder.append_phred33_string_tag(SamTag::BQ, &ba.quals);
        }

        // 8. Duplex consensus tags (cD, cM, cE)
        // fgbio's combined depth caps EACH strand's per-base value at the `Short`
        // ceiling *before* summing (`totalDepths(i) = min(abD_i,32767) + min(baD_i,32767)`),
        // so clamp per strand per base, then max/min for cD/cM.
        let combined_depths: Vec<i32> = (0..consensus.len())
            .map(|i| {
                let ab_d = clamp_per_base_to_fgbio_short(ab.depths.get(i).copied().unwrap_or(0));
                let ba_d = clamp_per_base_to_fgbio_short(
                    ba_opt.and_then(|b| b.depths.get(i).copied()).unwrap_or(0),
                );
                ab_d + ba_d
            })
            .collect();

        let duplex_depth_max = combined_depths.iter().copied().max().unwrap_or(0);
        let duplex_depth_min = combined_depths.iter().copied().min().unwrap_or(0);

        let total_depth: i64 = combined_depths.iter().map(|&d| i64::from(d)).sum();
        // Cap each per-base duplex error at the `Short` ceiling before summing, matching
        // fgbio's capped `duplexConsensus.errors` `Array[Short]` (cE = errors.sum / totalDepths.sum).
        let total_errors: i64 =
            consensus.errors.iter().map(|&e| i64::from(clamp_per_base_to_fgbio_short(e))).sum();
        let duplex_error_rate =
            if total_depth > 0 { total_errors as f32 / total_depth as f32 } else { 0.0 };

        builder.append_int_tag(SamTag::CD, duplex_depth_max);
        builder.append_float_tag(SamTag::CE, duplex_error_rate);
        builder.append_int_tag(SamTag::CM, duplex_depth_min);

        // 9. Build RX consensus from the source reads of mapped pairs, or all if there are none
        let mut all_umis = Vec::new();
        let umi_source = crate::umi_source_filter(
            source_reads_a.iter().chain(source_reads_b).map(|r| r.flags()),
        );

        let source_reads = source_reads_a.iter().chain(source_reads_b);
        for raw in source_reads.filter(|raw| umi_source(raw.flags())) {
            if let Some(rx_bytes) = raw.tags().find_string(SamTag::RX) {
                let rx = String::from_utf8_lossy(rx_bytes).to_string();
                let is_first = raw.flags() & flags::FIRST_SEGMENT != 0;
                if is_first == first_of_pair {
                    all_umis.push(rx);
                } else {
                    let reversed: Vec<&str> = rx.split('-').rev().collect();
                    all_umis.push(reversed.join("-"));
                }
            }
        }

        if !all_umis.is_empty() {
            let consensus_umi = consensus_umis(&all_umis);
            builder.append_string_tag(SamTag::RX, consensus_umi.as_bytes());
        }

        // 9b. Methylation tags (EM-Seq/TAPs). Counts are always written; MM/ML (and the per-strand
        // am/bm) describe modifications of bases present in SEQ, so they are written against the
        // emitted (restored) bases.
        if let Some(tags) = &methylation_tags {
            // When is_ba_only is true, the BA consensus was stored in ab_consensus
            // (no AB strand existed), so its per-strand tags are the bottom-strand ones.
            let ab_tags = if consensus.is_ba_only {
                (SamTag::BM_BASES, SamTag::BU, SamTag::BT)
            } else {
                (SamTag::AM_BASES, SamTag::AU, SamTag::AT)
            };
            // `tags.strands` follows `strand_annotations`: the AB consensus, then the BA one.
            for ((mm_tag, u_tag, t_tag), strand) in
                [ab_tags, (SamTag::BM_BASES, SamTag::BU, SamTag::BT)].into_iter().zip(&tags.strands)
            {
                if let Some(mm) = &strand.mm {
                    builder.append_string_tag(mm_tag, mm.as_bytes());
                }
                builder.append_i16_array_tag(u_tag, &strand.unconverted);
                builder.append_i16_array_tag(t_tag, &strand.converted);
            }

            // Combined MM/ML: one modification group per strand that carries calls.
            if let Some((mm, ml)) = &tags.mm_ml {
                builder.append_string_tag(SamTag::MM, mm.as_bytes());
                builder.append_u8_array_tag(SamTag::ML, ml);
                let seq_len =
                    i32::try_from(emitted_bases.len()).expect("consensus length fits in i32");
                builder.append_int_tag(SamTag::MN, seq_len);
            }
            builder.append_i16_array_tag(SamTag::CU, &tags.unconverted);
            builder.append_i16_array_tag(SamTag::CT, &tags.converted);
        }

        // 10. Write to output
        builder.write_with_block_size(&mut output.data);
        output.count += 1;

        Ok(())
    }

    /// Extracts a per-base array (cd or ce tag) from single-strand consensus data
    #[cfg(test)]
    fn extract_per_base_array(
        data: &noodles::sam::alignment::record_buf::Data,
        tag: noodles::sam::alignment::record::data::field::Tag,
        default_len: usize,
    ) -> Vec<i16> {
        use noodles::sam::alignment::record_buf::data::field::Value;
        use noodles::sam::alignment::record_buf::data::field::value::Array;

        if let Some(Value::Array(arr)) = data.get(&tag) {
            match arr {
                Array::Int16(values) => values.clone(),
                Array::Int8(values) => values.iter().map(|&v| i16::from(v)).collect(),
                _ => vec![0i16; default_len],
            }
        } else {
            vec![0i16; default_len]
        }
    }

    /// Calls duplex consensus from paired single-strand consensuses
    #[cfg(test)]
    #[expect(
        clippy::too_many_lines,
        clippy::needless_pass_by_value,
        clippy::items_after_statements,
        clippy::cast_possible_wrap,
        reason = "test-only duplex calling helper with complex setup"
    )]
    fn call_duplex_from_ss_pair(
        ss_a: RecordBuf,
        ss_b: RecordBuf,
        produce_per_base_tags: bool,
        source_reads_a: &[std::sync::Arc<RecordBuf>],
        source_reads_b: &[std::sync::Arc<RecordBuf>],
        ss_caller: &VanillaUmiConsensusCaller,
        duplex_first_of_pair: bool, // true if creating R1 duplex, false if creating R2 duplex
    ) -> Result<Option<RecordBuf>> {
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record_buf::data::field::Value;
        use noodles::sam::alignment::record_buf::{QualityScores, Sequence};

        /// Encode `value` as the smallest signed integer `BufValue` type.
        fn to_smallest_signed_int(
            value: i32,
        ) -> noodles::sam::alignment::record_buf::data::field::Value {
            use noodles::sam::alignment::record_buf::data::field::Value as BufValue;
            if let Ok(v) = i8::try_from(value) {
                BufValue::Int8(v)
            } else if let Ok(v) = i16::try_from(value) {
                BufValue::Int16(v)
            } else {
                BufValue::Int32(value)
            }
        }

        // Get sequences and qualities from both single-strand consensuses
        let seq_a = ss_a.sequence();
        let qual_a = ss_a.quality_scores();
        let seq_b = ss_b.sequence();
        let qual_b = ss_b.quality_scores();

        // Use minimum length - fgbio truncates to the shorter of the two consensuses
        // This matches fgbio's behavior:
        // val len = min(ab.map(_.length).getOrElse(Int.MaxValue), ba.map(_.length).getOrElse(Int.MaxValue))
        let len = seq_a.len().min(seq_b.len());

        if seq_a.len() != seq_b.len() {
            debug!("Truncating to minimum length {} (A={}, B={})", len, seq_a.len(), seq_b.len());
        }

        // Convert source reads to SourceRead with proper orientation (RC if on negative strand)
        // This matches fgbio's behavior where source reads are stored in consensus orientation
        let mut source_reads: Vec<SourceRead> = Vec::new();
        for (idx, read) in source_reads_a.iter().chain(source_reads_b.iter()).enumerate() {
            if let Some(src_read) = ss_caller.to_source_read_from_record(read.as_ref(), idx) {
                source_reads.push(src_read);
            }
        }

        // Extract per-base depths and errors from single-strand consensuses
        // These are needed to compute duplex errors relative to the final duplex consensus
        let consensus_depth_base_tag = Tag::from([b'c', b'd']);
        let consensus_errors_base_tag = Tag::from([b'c', b'e']);

        // Check if per-base tags exist (needed for proper cD/cM/cE calculation)
        let has_per_base_tags = ss_a.data().get(&consensus_depth_base_tag).is_some()
            && ss_b.data().get(&consensus_depth_base_tag).is_some();

        let depths_a = Self::extract_per_base_array(ss_a.data(), consensus_depth_base_tag, len);
        let depths_b = Self::extract_per_base_array(ss_b.data(), consensus_depth_base_tag, len);
        let errors_a = Self::extract_per_base_array(ss_a.data(), consensus_errors_base_tag, len);
        let errors_b = Self::extract_per_base_array(ss_b.data(), consensus_errors_base_tag, len);

        // Build duplex consensus sequence, quality, and per-base errors
        let mut duplex_seq = Vec::with_capacity(len);
        let mut duplex_qual = Vec::with_capacity(len);
        let mut duplex_errors = Vec::with_capacity(len);

        // Constants matching Scala implementation
        const NO_CALL: u8 = b'N';
        const NO_CALL_QUAL: u8 = MIN_PHRED;

        // For each position, compare bases and call consensus
        for i in 0..len {
            let base_a = seq_a.as_ref().get(i).copied().context("Index out of bounds")?;
            let qual_a_i =
                i32::from(qual_a.as_ref().get(i).copied().context("Index out of bounds")?);
            let base_b = seq_b.as_ref().get(i).copied().context("Index out of bounds")?;
            let qual_b_i =
                i32::from(qual_b.as_ref().get(i).copied().context("Index out of bounds")?);

            // Calculate raw consensus base and quality using Scala's algorithm
            // This matches the Bayesian approach in DuplexConsensusCaller.scala lines 423-428
            let (raw_base, raw_qual) = if base_a == base_b {
                // Agreement: sum qualities (Bayesian combination)
                (base_a, Self::cap_quality(qual_a_i + qual_b_i))
            } else if qual_a_i > qual_b_i {
                // Disagreement: take higher quality base, subtract lower quality
                (base_a, Self::cap_quality(qual_a_i - qual_b_i))
            } else if qual_b_i > qual_a_i {
                // Disagreement: take higher quality base, subtract lower quality
                (base_b, Self::cap_quality(qual_b_i - qual_a_i))
            } else {
                // Equal qualities but different bases: no confidence
                (base_a, NO_CALL_QUAL)
            };

            // Mask to N if either input base is N or if quality is minimum
            let (duplex_base, duplex_qual_val) =
                if base_a == NO_CALL || base_b == NO_CALL || raw_qual == NO_CALL_QUAL {
                    (NO_CALL, NO_CALL_QUAL)
                } else {
                    (raw_base, raw_qual)
                };

            duplex_seq.push(duplex_base);
            duplex_qual.push(duplex_qual_val);

            // Compute duplex errors using source reads if available, otherwise approximate
            // This matches fgbio's behavior: use source read method when available for exact error counting
            let error_at_i = if source_reads.is_empty() {
                // Approximate from single-strand errors (fgbio's fallback when source reads unavailable)
                let a_err = i32::from(errors_a.get(i).copied().unwrap_or(0));
                let b_err = i32::from(errors_b.get(i).copied().unwrap_or(0));
                let a_dep = i32::from(depths_a.get(i).copied().unwrap_or(0));
                let b_dep = i32::from(depths_b.get(i).copied().unwrap_or(0));

                if base_a == base_b {
                    // Bases agree: errors from both strands are errors relative to duplex
                    a_err + b_err
                } else if raw_base == base_a {
                    // Picked A's base: A's errors are errors, B's correct bases become errors
                    a_err + (b_dep - b_err)
                } else {
                    // Picked B's base: B's errors are errors, A's correct bases become errors
                    b_err + (a_dep - a_err)
                }
            } else {
                // Source read method: compare each source read base to raw consensus base
                // This is the exact method used by fgbio when source reads are available
                let mut num_errors = 0;
                for src_read in &source_reads {
                    if i < src_read.bases.len() && Self::is_error(src_read.bases[i], raw_base) {
                        num_errors += 1;
                    }
                }

                num_errors
            };

            // Cap at fgbio's `Short` ceiling via the shared combine-step helper (the same one
            // the codec caller uses). It returns `u16` in `[0, 32767]`, which casts losslessly
            // to the `i16` per-base error store fgbio's `Array[Short]` uses.
            duplex_errors.push(clamp_combined_error_to_fgbio_short(i64::from(error_at_i)) as i16);
        }

        // Create duplex consensus record using ss_a as template
        let mut duplex = ss_a.clone();

        // Update the read name
        if let Some(name_bstr) = ss_a.name() {
            // BAM read names are ASCII, so to_str() should never fail
            let name: &str = name_bstr.to_str().expect("Read name should be valid UTF-8");
            let (name, _suffix) = Self::parse_mi_tag(name);
            *duplex.name_mut() = Some(BString::from(name.as_bytes().to_vec()));
        }
        // Update sequence and quality
        *duplex.sequence_mut() = Sequence::from(duplex_seq);
        *duplex.quality_scores_mut() = QualityScores::from(duplex_qual.clone());

        // Strip /A or /B suffix from MI tag to get base MI
        let mi_tag = Tag::from([b'M', b'I']);
        if let Some(Value::String(mi_bytes)) = duplex.data().get(&mi_tag) {
            let mi_str = String::from_utf8(mi_bytes.iter().copied().collect::<Vec<u8>>())
                .context("MI tag is not valid UTF-8")?;
            let (base_mi, _suffix) = Self::parse_mi_tag(&mi_str);
            duplex.data_mut().insert(mi_tag, Value::String(base_mi.as_bytes().into()));
        }

        // Extract depth information from single-strand consensuses (per-read tags)
        let cd_tag = Tag::from([b'c', b'D']);
        let cm_tag = Tag::from([b'c', b'M']);
        let ce_tag = Tag::from([b'c', b'E']);

        // Get per-read max depth (cD) from both strands for aD/bD tags
        let depth_a_max = Self::extract_int_tag(ss_a.data(), cd_tag).map_or(1, |d| d as usize);
        let depth_b_max = Self::extract_int_tag(ss_b.data(), cd_tag).map_or(1, |d| d as usize);

        // Get per-read min depth (cM) from both strands for aM/bM tags
        // IMPORTANT: If the duplex is truncated (len < simplex length), we must recalculate the min
        // from the truncated depths arrays, not use the original simplex cM tags
        let depth_a_min = if has_per_base_tags && len < depths_a.len() {
            // Duplex is truncated, recalculate min from truncated array
            depths_a.iter().take(len).map(|&d| d as usize).min().unwrap_or(1)
        } else {
            // No truncation or no per-base tags, use simplex cM tag
            Self::extract_int_tag(ss_a.data(), cm_tag).map_or(1, |d| d as usize)
        };
        let depth_b_min = if has_per_base_tags && len < depths_b.len() {
            // Duplex is truncated, recalculate min from truncated array
            depths_b.iter().take(len).map(|&d| d as usize).min().unwrap_or(1)
        } else {
            // No truncation or no per-base tags, use simplex cM tag
            Self::extract_int_tag(ss_b.data(), cm_tag).map_or(1, |d| d as usize)
        };

        // Calculate single-strand error rates for aE/bE tags
        // fgbio calculates these as: sum(ss.errors) / sum(ss.depths)
        // where errors and depths come from the simplex consensus, not from pre-existing tags
        let error_a = if has_per_base_tags {
            let total_errors_a: i64 = errors_a.iter().take(len).map(|&e| i64::from(e)).sum();
            let total_depths_a: i64 = depths_a.iter().take(len).map(|&d| i64::from(d)).sum();
            if total_depths_a > 0 { total_errors_a as f32 / total_depths_a as f32 } else { 0.0_f32 }
        } else {
            // Fallback to cE tag when per-base tags are missing
            if let Some(Value::Float(e)) = ss_a.data().get(&ce_tag) { *e } else { 0.0_f32 }
        };
        let error_b = if has_per_base_tags {
            let total_errors_b: i64 = errors_b.iter().take(len).map(|&e| i64::from(e)).sum();
            let total_depths_b: i64 = depths_b.iter().take(len).map(|&d| i64::from(d)).sum();
            if total_depths_b > 0 { total_errors_b as f32 / total_depths_b as f32 } else { 0.0_f32 }
        } else {
            // Fallback to cE tag when per-base tags are missing
            if let Some(Value::Float(e)) = ss_b.data().get(&ce_tag) { *e } else { 0.0_f32 }
        };

        // Calculate duplex cD and cM from per-base combined depths
        // fgbio: cD = max(ab.depths[i] + ba.depths[i]), cM = min(ab.depths[i] + ba.depths[i])
        let (duplex_depth_max, duplex_depth_min) = if has_per_base_tags {
            let combined_depths: Vec<i32> = depths_a
                .iter()
                .zip(depths_b.iter())
                .map(|(&a, &b)| i32::from(a) + i32::from(b))
                .collect();
            let max_depth = combined_depths.iter().copied().max().unwrap_or(0) as usize;
            let min_depth = combined_depths.iter().copied().min().unwrap_or(0) as usize;
            (max_depth, min_depth)
        } else {
            // Fallback when per-base tags missing: use per-read values (less accurate)
            (depth_a_max + depth_b_max, depth_a_min + depth_b_min)
        };

        // Calculate duplex error rate relative to the duplex consensus
        // This matches fgbio's calculation: sum(errors) / totalDepths.sum
        // Total depths is sum of per-base depths from both strands
        // IMPORTANT: Only sum the first `len` elements since we truncate to the shorter consensus
        let duplex_error_rate = if has_per_base_tags {
            let total_depths: i64 = depths_a.iter().take(len).map(|&d| i64::from(d)).sum::<i64>()
                + depths_b.iter().take(len).map(|&d| i64::from(d)).sum::<i64>();
            let total_errors: i64 = duplex_errors.iter().map(|&e| i64::from(e)).sum();
            if total_depths > 0 { total_errors as f32 / total_depths as f32 } else { 0.0_f32 }
        } else {
            // Fallback: weighted average when per-base tags are missing
            let total_bases_a = (depth_a_max * len) as f32;
            let total_bases_b = (depth_b_max * len) as f32;
            let total_errors_a = error_a * total_bases_a;
            let total_errors_b = error_b * total_bases_b;
            if total_bases_a + total_bases_b > 0.0 {
                (total_errors_a + total_errors_b) / (total_bases_a + total_bases_b)
            } else {
                0.0_f32
            }
        };

        // Update per-read tags
        // Duplex consensus tags
        let consensus_depth_tag = Tag::from([b'c', b'D']);
        let consensus_min_depth_tag = Tag::from([b'c', b'M']);
        let consensus_error_rate_tag = Tag::from([b'c', b'E']);

        duplex
            .data_mut()
            .insert(consensus_depth_tag, to_smallest_signed_int(duplex_depth_max as i32));
        duplex
            .data_mut()
            .insert(consensus_min_depth_tag, to_smallest_signed_int(duplex_depth_min as i32));
        duplex.data_mut().insert(consensus_error_rate_tag, Value::from(duplex_error_rate));

        // AB strand tags (from ss_a)
        let a_depth_tag = Tag::from([b'a', b'D']);
        let a_min_depth_tag = Tag::from([b'a', b'M']);
        let a_error_rate_tag = Tag::from([b'a', b'E']);

        duplex.data_mut().insert(a_depth_tag, to_smallest_signed_int(depth_a_max as i32));
        duplex.data_mut().insert(a_min_depth_tag, to_smallest_signed_int(depth_a_min as i32));
        duplex.data_mut().insert(a_error_rate_tag, Value::from(error_a));

        // BA strand tags (from ss_b)
        let b_depth_tag = Tag::from([b'b', b'D']);
        let b_min_depth_tag = Tag::from([b'b', b'M']);
        let b_error_rate_tag = Tag::from([b'b', b'E']);

        duplex.data_mut().insert(b_depth_tag, to_smallest_signed_int(depth_b_max as i32));
        duplex.data_mut().insert(b_min_depth_tag, to_smallest_signed_int(depth_b_min as i32));
        duplex.data_mut().insert(b_error_rate_tag, Value::from(error_b));

        let consensus_depth_base_tag = Tag::from([b'c', b'd']);
        let consensus_errors_base_tag = Tag::from([b'c', b'e']);

        // Add per-base tags if requested
        // Note: fgbio does NOT output cd/ce for duplex consensus, only ad/bd/ae/be/ac/bc/aq/bq
        // The cd/ce tags from ss_a (cloned) are removed below

        if produce_per_base_tags {
            // Per-base depth arrays (ad/bd on duplex)
            // Must truncate to len (minimum of both consensuses) to match fgbio
            let a_depth_base_tag = Tag::from([b'a', b'd']);
            duplex.data_mut().insert(a_depth_base_tag, Value::from(depths_a[..len].to_vec()));

            let b_depth_base_tag = Tag::from([b'b', b'd']);
            duplex.data_mut().insert(b_depth_base_tag, Value::from(depths_b[..len].to_vec()));

            // Per-base error arrays (ae/be on duplex)
            // Must truncate to len (minimum of both consensuses) to match fgbio
            let a_errors_base_tag = Tag::from([b'a', b'e']);
            duplex.data_mut().insert(a_errors_base_tag, Value::from(errors_a[..len].to_vec()));

            let b_errors_base_tag = Tag::from([b'b', b'e']);
            duplex.data_mut().insert(b_errors_base_tag, Value::from(errors_b[..len].to_vec()));

            // Single-strand consensus sequences (ac, bc)
            // Must truncate to len (minimum of both consensuses) to match fgbio
            let a_consensus_bases_tag = Tag::from([b'a', b'c']);
            let a_consensus_bases_str: String =
                String::from_utf8_lossy(&seq_a.as_ref()[..len]).to_string();
            duplex
                .data_mut()
                .insert(a_consensus_bases_tag, Value::from(a_consensus_bases_str.clone()));

            let b_consensus_bases_tag = Tag::from([b'b', b'c']);
            let b_consensus_bases_str: String =
                String::from_utf8_lossy(&seq_b.as_ref()[..len]).to_string();

            duplex
                .data_mut()
                .insert(b_consensus_bases_tag, Value::from(b_consensus_bases_str.clone()));

            // Single-strand consensus qualities (aq, bq)
            // Must truncate to len (minimum of both consensuses) to match fgbio
            let a_qualities_tag = Tag::from([b'a', b'q']);
            let a_quals_slice = &qual_a.as_ref()[..len];
            duplex
                .data_mut()
                .insert(a_qualities_tag, crate::tags::qualities_to_tag_value(a_quals_slice));

            let b_qualities_tag = Tag::from([b'b', b'q']);
            let b_quals_slice = &qual_b.as_ref()[..len];
            duplex
                .data_mut()
                .insert(b_qualities_tag, crate::tags::qualities_to_tag_value(b_quals_slice));
        }

        // Always remove cd/ce from duplex output - fgbio doesn't output these for duplex consensus
        // (they were cloned from ss_a which has them from the single-strand consensus call)
        duplex.data_mut().remove(&consensus_depth_base_tag);
        duplex.data_mut().remove(&consensus_errors_base_tag);

        // Call consensus on RX tags from source reads from BOTH strands
        // Match fgbio's behavior: collect RX tags from all source reads (both AB and BA strands)
        // and normalize the UMI order based on read pair orientation
        // See fgbio DuplexConsensusCaller.scala lines 465-482 (toUmiBasesForConsensusUmiCalling)
        let rx_tag = Tag::from([b'R', b'X']);
        let mut all_umis = Vec::new();

        // Extract RX tags from source reads A
        // If read.firstOfPair matches duplex_first_of_pair, use UMI as-is, otherwise reverse it
        for read in source_reads_a {
            if let Some(Value::String(rx_bytes)) = read.data().get(&rx_tag) {
                let rx = String::from_utf8_lossy(rx_bytes.as_ref()).to_string();
                if read.flags().is_first_segment() == duplex_first_of_pair {
                    all_umis.push(rx);
                } else {
                    // Reverse UMI order: split by "-", reverse, rejoin
                    let reversed: Vec<&str> = rx.split('-').rev().collect();
                    all_umis.push(reversed.join("-"));
                }
            }
        }

        // Extract RX tags from source reads B
        // If read.firstOfPair matches duplex_first_of_pair, use UMI as-is, otherwise reverse it
        for read in source_reads_b {
            if let Some(Value::String(rx_bytes)) = read.data().get(&rx_tag) {
                let rx = String::from_utf8_lossy(rx_bytes.as_ref()).to_string();
                if read.flags().is_first_segment() == duplex_first_of_pair {
                    all_umis.push(rx);
                } else {
                    // Reverse UMI order: split by "-", reverse, rejoin
                    let reversed: Vec<&str> = rx.split('-').rev().collect();
                    all_umis.push(reversed.join("-"));
                }
            }
        }

        // Call consensus on all UMI sequences and update RX tag
        if !all_umis.is_empty() {
            let consensus_umi = consensus_umis(&all_umis);
            duplex.data_mut().insert(rx_tag, Value::from(consensus_umi));
        }

        Ok(Some(duplex))
    }

    /// Ordinals into the group's canonical (`a` records then `b` records) input order for the
    /// records matching `a_pred` among `a_records`, followed by those matching `b_pred` among
    /// `b_records`. Built with the same filter+chain the partition's raws vector uses, so the
    /// result is parallel to it: pass `(is_paired_r1, is_paired_r2)` for X (AB-R1 + BA-R2) and
    /// `(is_paired_r2, is_paired_r1)` for Y (AB-R2 + BA-R1).
    fn group_ordinals<A, B>(
        a_records: &[RawRecord],
        b_records: &[RawRecord],
        a_pred: A,
        b_pred: B,
    ) -> Vec<usize>
    where
        A: Fn(&RawRecord) -> bool,
        B: Fn(&RawRecord) -> bool,
    {
        a_records
            .iter()
            .enumerate()
            .filter(|&(_, r)| a_pred(r))
            .map(|(i, _)| i)
            .chain(
                b_records
                    .iter()
                    .enumerate()
                    .filter(|&(_, r)| b_pred(r))
                    .map(|(j, _)| a_records.len() + j),
            )
            .collect()
    }

    /// Collects the raw records behind a single-strand alignment rejection, tagged with each
    /// record's ordinal in the group's canonical (`a` records then `b` records) input order.
    ///
    /// `rejected` holds indices into `raws`, and `ordinals[i]` is the group ordinal of
    /// `raws[i]`. Returning `(ordinal, record)` pairs — rather than recording them straight
    /// away — lets the caller merge the X and Y partitions' rejects into a single
    /// input-ordered sequence before handing them to `ss_caller`. The two partitions split a
    /// template's ends across strands (X = AB-R1 + BA-R2, Y = AB-R2 + BA-R1), so recording X
    /// before Y would write a `/B` template's R2 ahead of its R1 even though the input wrote
    /// R1 first; sorting by ordinal restores input order.
    fn collect_ss_rejects<'a>(
        raws: &[&'a RawRecord],
        ordinals: &[usize],
        rejected: &HashSet<usize>,
        out: &mut Vec<(usize, &'a RawRecord)>,
    ) {
        out.extend(
            raws.iter()
                .zip(ordinals)
                .enumerate()
                .filter(|(idx, _)| rejected.contains(idx))
                .map(|(_, (raw, &ordinal))| (ordinal, *raw)),
        );
    }

    /// Reattributes single-strand rejections out of a whole-group reason, matching fgbio's
    /// first-writer-wins reason assignment (#791).
    ///
    /// On a whole-group rejection downstream of the single-strand filter, `process_group` counted
    /// the entire raw group (`N` reads) under one duplex reason, and `stats` has already had that
    /// `group_stats` merged in. But the `M` reads the single-strand layer already rejected
    /// (`MinorityAlignment`, `Unmapped`, …) should keep *their* reason; only the `N - M` survivors
    /// belong to the whole-group reason. This moves those `M` reads from the whole-group reason
    /// bucket into the single-strand reasons, leaving the reject-count *total* unchanged — so
    /// `--rejects` still reconciles with `raw_reads_rejected` — while the per-reason split now
    /// matches fgbio.
    ///
    /// `group_stats` holds exactly the one whole-group reason on this path (pre-filter rejections
    /// leave `ss_stats` empty, so this is a no-op for them). The single-strand rejections are a
    /// subset of the group, so `M <= N`.
    fn reattribute_single_strand_rejections(
        stats: &mut ConsensusCallingStats,
        group_stats: &ConsensusCallingStats,
        ss_stats: &ConsensusCallingStats,
    ) {
        let ss_rejected = ss_stats.filtered_reads;
        if ss_rejected == 0 {
            return;
        }
        debug_assert_eq!(
            group_stats.rejection_reasons.len(),
            1,
            "a whole-group rejection records exactly one duplex reason"
        );
        if let Some((&whole_group_reason, &whole_group_count)) =
            group_stats.rejection_reasons.iter().next()
        {
            debug_assert!(
                ss_rejected <= whole_group_count,
                "single-strand rejections are a subset of the whole group"
            );
            if let Some(count) = stats.rejection_reasons.get_mut(&whole_group_reason) {
                *count = count.saturating_sub(ss_rejected);
            }
            stats.filtered_reads = stats.filtered_reads.saturating_sub(ss_rejected);
        }
        // Fold the single-strand reasons back in: this re-adds the `M` reads under
        // `MinorityAlignment`/`Unmapped` and restores `filtered_reads`, so the net effect is a
        // reason move, not a change to the total.
        stats.merge(ss_stats);
    }

    /// Processes a single UMI group to generate duplex consensus
    #[expect(clippy::too_many_arguments, reason = "group processing requires many parameters")]
    #[expect(
        clippy::too_many_lines,
        reason = "duplex group processing has many sequential steps including strand separation, SS calling, duplex calling, and output"
    )]
    #[expect(
        clippy::needless_pass_by_value,
        reason = "owned values consumed by downstream consensus pipeline"
    )]
    fn process_group(
        base_mi: String,
        a_records: Vec<RawRecord>,
        b_records: Vec<RawRecord>,
        ss_caller: &mut VanillaUmiConsensusCaller,
        produce_per_base_tags: bool,
        min_total_reads: usize,
        min_xy_reads: usize,
        min_yx_reads: usize,
        read_name_prefix: &str,
        read_group_id: &str,
        cell_tag: Option<Tag>,
        track_rejects: bool,
        rescue: bool,
    ) -> Result<(ConsensusOutput, ConsensusCallingStats, DuplexGroupOutcome)> {
        let mut stats = ConsensusCallingStats::new();
        let mut builder = UnmappedSamBuilder::new();
        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        let methylation_mode = ss_caller.options.methylation_mode;

        // Helper: mark the whole group as rejected by the duplex layer, moving its raw input
        // records into the reject payload if rejects are being tracked. Each rejection site
        // moves `a_records`/`b_records` into the reject vec so we never hold both the input
        // and reject copies simultaneously. Single-strand rejections are captured separately
        // by `ss_caller` and are subsumed by this whole-group set.
        let collect_rejected_raw =
            |track: bool, a: Vec<RawRecord>, b: Vec<RawRecord>| -> DuplexGroupOutcome {
                let records = if track {
                    let mut v: Vec<Vec<u8>> = a.into_iter().map(RawRecord::into_inner).collect();
                    v.extend(b.into_iter().map(RawRecord::into_inner));
                    v
                } else {
                    Vec::new()
                };
                DuplexGroupOutcome::RejectedWholeGroup(records)
            };

        // Check if we have both strands
        if a_records.is_empty() && b_records.is_empty() {
            return Ok((ConsensusOutput::default(), stats, DuplexGroupOutcome::Kept));
        }

        // Check if we have enough input reads (matching fgbio's hasMinimumNumberOfReads). This counts
        // R1s, which a rescued molecule may not have, so there the reads of each end are counted
        // below.
        if !rescue
            && !Self::has_minimum_number_of_reads(
                &a_records,
                &b_records,
                min_total_reads,
                min_xy_reads,
                min_yx_reads,
            )
        {
            stats.record_rejection(
                RejectionReason::InsufficientReads,
                a_records.len() + b_records.len(),
            );
            let rejected_raw = collect_rejected_raw(track_rejects, a_records, b_records);
            return Ok((ConsensusOutput::default(), stats, rejected_raw));
        }

        // Extract cell barcode from source reads (matching fgbio: recs.head.get[String](cellTag))
        let cell_barcode: Option<String> = cell_tag.and_then(|tag| {
            let tag_bytes: [u8; 2] = <[u8; 2]>::from(tag);
            a_records.first().or_else(|| b_records.first()).and_then(|r| {
                RawRecordView::new(r)
                    .tags()
                    .find_string(tag_bytes)
                    .map(|v| String::from_utf8_lossy(v).into_owned())
            })
        });

        // Split reads into R1/R2 groups for AB and BA strands (done once, reused below).
        // Require PAIRED for both: otherwise unpaired/fragment reads (which have both
        // segment bits clear) would be misclassified as R2.
        let ab_r1s: Vec<&RawRecord> = a_records.iter().filter(|r| Self::is_paired_r1(r)).collect();
        let ab_r2s: Vec<&RawRecord> = a_records.iter().filter(|r| Self::is_paired_r2(r)).collect();
        let ba_r1s: Vec<&RawRecord> = b_records.iter().filter(|r| Self::is_paired_r1(r)).collect();
        let ba_r2s: Vec<&RawRecord> = b_records.iter().filter(|r| Self::is_paired_r2(r)).collect();

        // A rescued molecule is rejected here only if neither end has enough reads. If one has, the
        // other is checked once it has been called.
        if rescue {
            let ends = [(&ab_r1s, &ba_r2s), (&ab_r2s, &ba_r1s)].map(|(a, b)| {
                let (reads, other) = (a.len().max(b.len()), a.len().min(b.len()));
                let enough = Self::check_rescued_end(
                    reads,
                    (other > 0).then_some(other),
                    min_total_reads,
                    min_xy_reads,
                    min_yx_reads,
                );
                (reads + other, enough)
            });
            if ends.iter().all(|(_, enough)| enough.is_err()) {
                for (count, enough) in ends {
                    if let (1.., Err(reason)) = (count, enough) {
                        stats.record_rejection(reason, count);
                    }
                }
                drop((ab_r1s, ab_r2s, ba_r1s, ba_r2s));
                let rejected_raw = collect_rejected_raw(track_rejects, a_records, b_records);
                return Ok((ConsensusOutput::default(), stats, rejected_raw));
            }
        }

        // Validate strand orientations before processing
        // The expected orientations are:
        // AB R1: +  AB R2: -
        // BA R1: -  BA R2: +
        // (or the reverse of all)
        // Therefore: AB-R1 + BA-R2 should all be same strand, and AB-R2 + BA-R1 should all be same strand
        if !a_records.is_empty() && !b_records.is_empty() {
            // Check singleStrand1 (AB-R1 + BA-R2)
            let strand_1_iter = ab_r1s.iter().chain(ba_r2s.iter()).copied();
            if !Self::are_all_same_strand(strand_1_iter) {
                stats.record_rejection(
                    RejectionReason::PotentialCollision,
                    a_records.len() + b_records.len(),
                );
                drop((ab_r1s, ab_r2s, ba_r1s, ba_r2s));
                let rejected_raw = collect_rejected_raw(track_rejects, a_records, b_records);
                return Ok((ConsensusOutput::default(), stats, rejected_raw));
            }

            // Check singleStrand2 (AB-R2 + BA-R1)
            let strand_2_iter = ab_r2s.iter().chain(ba_r1s.iter()).copied();
            if !Self::are_all_same_strand(strand_2_iter) {
                stats.record_rejection(
                    RejectionReason::PotentialCollision,
                    a_records.len() + b_records.len(),
                );
                drop((ab_r1s, ab_r2s, ba_r1s, ba_r2s));
                let rejected_raw = collect_rejected_raw(track_rejects, a_records, b_records);
                return Ok((ConsensusOutput::default(), stats, rejected_raw));
            }
        }

        debug!(
            "MI {}: Initial read counts (AB-R1={}, AB-R2={}, BA-R1={}, BA-R2={})",
            base_mi,
            ab_r1s.len(),
            ab_r2s.len(),
            ba_r1s.len(),
            ba_r2s.len()
        );

        // Combine raw records and convert to SourceReads in one pass (matching fgbio's approach)
        // X = AB-R1 + BA-R2, Y = AB-R2 + BA-R1
        debug!(
            "MI {}: Combined records (X={}, Y={})",
            base_mi,
            ab_r1s.len() + ba_r2s.len(),
            ab_r2s.len() + ba_r1s.len()
        );

        // Keep references to original raw records for later tag extraction.
        //
        // `create_source_read` returns `None` for reads that trim to zero length (reads with absent
        // qualities return `Err`, propagated below via `?`). The single-strand path counts the
        // zero-length reads as `ZeroLengthAfterTrimming` and writes them; building the source
        // vectors with a bare `filter_map` would drop them from both `--stats` and `--rejects`
        // (#792). Collect the dropped raws — tagged with their index in the X/Y
        // partition so their group ordinal can be recovered — and hand them to the sub-caller so
        // they drain through the same statistics/rejects path as its alignment-filter rejections.
        //
        // Read-through clipping looks up the mate of a read lacking `MC` across the whole group:
        // its mate always lands in the other R1/R2 partition. It is set up only now, after the
        // whole-group rejections above, so a read whose needed mate is missing fails the run only
        // in a group that passed its minimum-reads and strand-orientation checks. In a rescued
        // molecule, where one end with enough reads is enough to get here, no read needs its mate.
        let mut mate_clipper =
            MateClipper::new(a_records.iter().chain(b_records.iter()).map(AsRef::as_ref));
        let x_raws: Vec<&RawRecord> = ab_r1s.iter().chain(ba_r2s.iter()).copied().collect();
        let mut x_zero_length: Vec<(usize, &RawRecord)> = Vec::new();

        let mut x_sources: Vec<SourceRead> = Vec::with_capacity(x_raws.len());
        let x_ends = mate_clipper.fragment_ends(x_raws.iter().map(AsRef::as_ref));
        for (i, r) in x_raws.iter().enumerate() {
            let mate_clip =
                mate_clipper.clip_at_end(r, &x_ends).ok_or_else(|| missing_mate_error(r))?;
            match ss_caller.create_source_read(r, i, mate_clip)? {
                Some(source) => x_sources.push(source),
                None => x_zero_length.push((i, *r)),
            }
        }

        let y_raws: Vec<&RawRecord> = ab_r2s.iter().chain(ba_r1s.iter()).copied().collect();
        let mut y_zero_length: Vec<(usize, &RawRecord)> = Vec::new();
        let mut y_sources: Vec<SourceRead> = Vec::with_capacity(y_raws.len());
        let y_ends = mate_clipper.fragment_ends(y_raws.iter().map(AsRef::as_ref));
        for (i, r) in y_raws.iter().enumerate() {
            let mate_clip =
                mate_clipper.clip_at_end(r, &y_ends).ok_or_else(|| missing_mate_error(r))?;
            match ss_caller.create_source_read(r, i, mate_clip)? {
                Some(source) => y_sources.push(source),
                None => y_zero_length.push((i, *r)),
            }
        }

        debug!(
            "MI {}: After SourceRead conversion (X={}, Y={})",
            base_mi,
            x_sources.len(),
            y_sources.len()
        );

        // Filter by common alignment (combined across strands). The filter counts what it
        // dropped on `ss_caller` but returns only the rejected indices, because the raw
        // records belong to this caller — hand them back so they reach `--rejects` too.
        // Merge both partitions' rejects by group ordinal before recording so a template
        // whose ends are split across X and Y (e.g. a `/B` template) still lands in the
        // rejects BAM in input order rather than X-before-Y order.
        let (filtered_xs, x_rejected) = ss_caller.filter_by_alignment(x_sources);
        let (filtered_ys, y_rejected) = ss_caller.filter_by_alignment(y_sources);
        if track_rejects {
            // Each raw record's ordinal is its position in the group's canonical `a`
            // records-then-`b` records input order — the same order the whole-group reject
            // path emits. The ordinal vectors are built with the same filter+chain as
            // `x_raws`/`y_raws` so they stay parallel, and are computed here (only when
            // tracking rejects) to keep the common `--rejects`-off path allocation-free.
            let x_ordinals = Self::group_ordinals(
                &a_records,
                &b_records,
                Self::is_paired_r1,
                Self::is_paired_r2,
            );
            let y_ordinals = Self::group_ordinals(
                &a_records,
                &b_records,
                Self::is_paired_r2,
                Self::is_paired_r1,
            );

            // Zero-length rejects split across strands just like the alignment rejects below — a
            // `/B` template's R1 lands in Y and its R2 in X — so merge both partitions by group
            // ordinal before recording, or a `/B` template's ends would be written R2-before-R1.
            let mut zero_length_rejects: Vec<(usize, &RawRecord)> =
                Vec::with_capacity(x_zero_length.len() + y_zero_length.len());
            zero_length_rejects.extend(x_zero_length.iter().map(|&(i, raw)| (x_ordinals[i], raw)));
            zero_length_rejects.extend(y_zero_length.iter().map(|&(i, raw)| (y_ordinals[i], raw)));
            zero_length_rejects.sort_by_key(|&(ordinal, _)| ordinal);
            ss_caller
                .record_zero_length_after_trimming(zero_length_rejects.iter().map(|&(_, raw)| raw));

            let mut ss_rejects: Vec<(usize, &RawRecord)> = Vec::new();
            Self::collect_ss_rejects(&x_raws, &x_ordinals, &x_rejected, &mut ss_rejects);
            Self::collect_ss_rejects(&y_raws, &y_ordinals, &y_rejected, &mut ss_rejects);
            ss_rejects.sort_by_key(|&(ordinal, _)| ordinal);
            ss_caller.record_rejected_raw(ss_rejects.iter().map(|&(_, raw)| raw));
        } else {
            // Not tracking rejects: the dropped raws are only counted, never stored, so their
            // order is irrelevant and computing group ordinals would be wasted work.
            ss_caller.record_zero_length_after_trimming(
                x_zero_length.iter().chain(y_zero_length.iter()).map(|&(_, raw)| raw),
            );
        }

        debug!(
            "MI {}: After alignment filtering (X={}, Y={})",
            base_mi,
            filtered_xs.len(),
            filtered_ys.len()
        );

        // Split filtered results back by firstOfPair flag (matching fgbio lines 347-350)
        // X = AB-R1 + BA-R2, Y = AB-R2 + BA-R1 (combined for alignment filtering)
        // Now split them back into the four groups using sr.flags:
        // The two halves of each split are exact complements on FIRST_SEGMENT, so
        // `partition` produces the same groups in the same order as the four
        // filter-and-clone passes it replaces -- without deep-copying every
        // surviving SourceRead (bases, quals, and two cigar Vecs each).
        //
        // Binding order matters: `partition` yields (predicate true, predicate
        // false), so with `FIRST_SEGMENT != 0` the R1 group always comes first.
        // Swapping either pair silently transposes the strand groups.
        let (filtered_ab_r1s, filtered_ba_r2s): (Vec<SourceRead>, Vec<SourceRead>) =
            filtered_xs.into_iter().partition(|sr| sr.flags & flags::FIRST_SEGMENT != 0);
        let (filtered_ba_r1s, filtered_ab_r2s): (Vec<SourceRead>, Vec<SourceRead>) =
            filtered_ys.into_iter().partition(|sr| sr.flags & flags::FIRST_SEGMENT != 0);

        debug!(
            "MI {}: After split (filtered_AB-R1={}, filtered_AB-R2={}, filtered_BA-R1={}, filtered_BA-R2={})",
            base_mi,
            filtered_ab_r1s.len(),
            filtered_ab_r2s.len(),
            filtered_ba_r1s.len(),
            filtered_ba_r2s.len()
        );

        // Extract raw records for tag extraction using original_idx to map back
        let filtered_ab_r1_raws: Vec<&RawRecord> = filtered_ab_r1s
            .iter()
            .map(|sr| {
                debug_assert!(sr.original_idx < x_raws.len());
                x_raws[sr.original_idx]
            })
            .collect();
        let filtered_ba_r2_raws: Vec<&RawRecord> = filtered_ba_r2s
            .iter()
            .map(|sr| {
                debug_assert!(sr.original_idx < x_raws.len());
                x_raws[sr.original_idx]
            })
            .collect();
        let filtered_ab_r2_raws: Vec<&RawRecord> = filtered_ab_r2s
            .iter()
            .map(|sr| {
                debug_assert!(sr.original_idx < y_raws.len());
                y_raws[sr.original_idx]
            })
            .collect();
        let filtered_ba_r1_raws: Vec<&RawRecord> = filtered_ba_r1s
            .iter()
            .map(|sr| {
                debug_assert!(sr.original_idx < y_raws.len());
                y_raws[sr.original_idx]
            })
            .collect();

        // Build UMI for consensus read names (format: base_mi/A or base_mi/B)
        let ab_umi = format!("{base_mi}/A");
        let ba_umi = format!("{base_mi}/B");

        // Call single-strand consensus on each filtered group
        // consensus_call now returns VanillaConsensusRead instead of RecordBuf
        let ab_r1_consensus = ss_caller.consensus_call(&ab_umi, filtered_ab_r1s)?;
        let ab_r2_consensus = ss_caller.consensus_call(&ab_umi, filtered_ab_r2s)?;
        let ba_r1_consensus = ss_caller.consensus_call(&ba_umi, filtered_ba_r1s)?;
        let ba_r2_consensus = ss_caller.consensus_call(&ba_umi, filtered_ba_r2s)?;

        debug!(
            "MI {}: SS consensus results (AB-R1={}, AB-R2={}, BA-R1={}, BA-R2={})",
            base_mi,
            ab_r1_consensus.is_some(),
            ab_r2_consensus.is_some(),
            ba_r1_consensus.is_some(),
            ba_r2_consensus.is_some()
        );

        if let Some(ref cons) = ab_r1_consensus {
            debug!("MI {}: AB-R1 consensus len={}", base_mi, cons.len());
        }
        if let Some(ref cons) = ab_r2_consensus {
            debug!("MI {}: AB-R2 consensus len={}", base_mi, cons.len());
        }
        if let Some(ref cons) = ba_r1_consensus {
            debug!("MI {}: BA-R1 consensus len={}", base_mi, cons.len());
        }
        if let Some(ref cons) = ba_r2_consensus {
            debug!("MI {}: BA-R2 consensus len={}", base_mi, cons.len());
        }

        // Create duplex consensus from AB and BA single-strand consensuses
        // Duplex R1 = combine(AB-R1, BA-R1), Duplex R2 = combine(AB-R2, BA-R2)
        debug!(
            "MI {}: Match pattern: AB-R1={}, AB-R2={}, BA-R1={}, BA-R2={}",
            base_mi,
            ab_r1_consensus.is_some(),
            ab_r2_consensus.is_some(),
            ba_r1_consensus.is_some(),
            ba_r2_consensus.is_some()
        );
        // A molecule made only of half-mapped pairs, without its unmapped reads: each end is called on
        // its own, and one called alone is written as an unpaired read.
        if rescue {
            let (r1_a, r2_a) = (ab_r1_consensus.as_ref(), ab_r2_consensus.as_ref());
            let (r1_b, r2_b) = (ba_r1_consensus.as_ref(), ba_r2_consensus.as_ref());
            // As below, R1 is called from the /B R1s in a molecule of /B alone, and from the /A R1s
            // and the /B R2s in any other.
            let (b_for_r1, b_for_r2) = if a_records.is_empty() {
                ((r1_b, &filtered_ba_r1_raws), (r2_b, &filtered_ba_r2_raws))
            } else {
                ((r2_b, &filtered_ba_r2_raws), (r1_b, &filtered_ba_r1_raws))
            };
            let mut called = Vec::with_capacity(2);
            let mut rejected: Vec<&RawRecord> = Vec::new();
            for (read_type, a, a_raws, (b, b_raws)) in [
                (ReadType::R1, r1_a, &filtered_ab_r1_raws, b_for_r1),
                (ReadType::R2, r2_a, &filtered_ab_r2_raws, b_for_r2),
            ] {
                let consensus = Self::call_end(a, b).ok_or(RejectionReason::InsufficientReads);
                let consensus = consensus.and_then(|read| {
                    Self::check_rescued_end(
                        read.ab_consensus.max_depth() as usize,
                        read.ba_consensus.as_ref().map(|ba| ba.max_depth() as usize),
                        min_total_reads,
                        min_xy_reads,
                        min_yx_reads,
                    )
                    .map(|()| read)
                });
                match consensus {
                    Ok(consensus) => called.push((read_type, consensus, a_raws, b_raws)),
                    Err(reason) => {
                        let count = a_raws.len() + b_raws.len();
                        if count > 0 {
                            stats.record_rejection(reason, count);
                            rejected.extend(a_raws.iter().chain(b_raws));
                        }
                    }
                }
            }
            if track_rejects && !rejected.is_empty() {
                // In input order among themselves. They follow the reads rejected before the ends
                // were called: those with no usable base, then those of a minority alignment.
                let rejected: HashSet<*const RawRecord> =
                    rejected.into_iter().map(std::ptr::from_ref).collect();
                let in_order = a_records.iter().chain(&b_records);
                ss_caller.record_rejected_raw(
                    in_order.filter(|raw| rejected.contains(&std::ptr::from_ref(*raw))),
                );
            }
            let fragment = called.len() == 1;
            for (read_type, consensus, a_raws, b_raws) in &called {
                Self::duplex_read_into(
                    &mut builder,
                    &mut read_name_buf,
                    &mut output,
                    consensus,
                    if fragment { ReadType::Fragment } else { *read_type },
                    &base_mi,
                    a_raws,
                    b_raws,
                    produce_per_base_tags,
                    read_name_prefix,
                    read_group_id,
                    *read_type == ReadType::R1,
                    methylation_mode,
                    cell_tag,
                    cell_barcode.as_deref(),
                )?;
            }
            match called.len() {
                0 => {}
                1 => stats.record_consensus(),
                _ => stats.record_consensus_pair(),
            }
            if !called.is_empty() {
                stats.record_half_mapped_rescue(fragment);
            }
            return Ok((output, stats, DuplexGroupOutcome::Kept));
        }

        match (ab_r1_consensus, ab_r2_consensus, ba_r1_consensus, ba_r2_consensus) {
            (Some(ref r1_a), Some(ref r2_a), Some(ref r1_b), Some(ref r2_b)) => {
                // Both strands have both R1 and R2 - create full duplex
                debug!("MI {base_mi}: Calling duplex consensus from SS pairs");

                // Collect source reads for error calculation
                let r1_source_reads: Vec<SourceRead> = r1_a
                    .source_reads
                    .iter()
                    .flatten()
                    .chain(r2_b.source_reads.iter().flatten())
                    .cloned()
                    .collect();
                let r2_source_reads: Vec<SourceRead> = r2_a
                    .source_reads
                    .iter()
                    .flatten()
                    .chain(r1_b.source_reads.iter().flatten())
                    .cloned()
                    .collect();

                // For R1 duplex: combine AB-R1 with BA-R2
                // This matches fgbio: duplexR1 = duplexConsensus(abR1Consensus, baR2Consensus, ...)
                let duplex_r1_consensus = Self::duplex_consensus(
                    Some(r1_a),
                    Some(r2_b),
                    if r1_source_reads.is_empty() { None } else { Some(&r1_source_reads) },
                );
                debug!("MI {}: duplex_r1 result: {}", base_mi, duplex_r1_consensus.is_some());

                // For R2 duplex: combine AB-R2 with BA-R1
                // This matches fgbio: duplexR2 = duplexConsensus(abR2Consensus, baR1Consensus, ...)
                let duplex_r2_consensus = Self::duplex_consensus(
                    Some(r2_a),
                    Some(r1_b),
                    if r2_source_reads.is_empty() { None } else { Some(&r2_source_reads) },
                );
                debug!("MI {}: duplex_r2 result: {}", base_mi, duplex_r2_consensus.is_some());

                debug!(
                    "MI {}: Duplex results (R1={}, R2={})",
                    base_mi,
                    duplex_r1_consensus.is_some(),
                    duplex_r2_consensus.is_some()
                );

                if let (Some(dr1), Some(dr2)) = (&duplex_r1_consensus, &duplex_r2_consensus) {
                    debug!(
                        "MI {}: Duplex consensus lengths (R1={}, R2={})",
                        base_mi,
                        dr1.len(),
                        dr2.len()
                    );
                }

                if let (Some(dr1), Some(dr2)) = (duplex_r1_consensus, duplex_r2_consensus) {
                    // Check if consensus has enough reads after filtering
                    if Self::duplex_consensus_has_minimum_reads(
                        &dr1,
                        min_total_reads,
                        min_xy_reads,
                        min_yx_reads,
                    ) && Self::duplex_consensus_has_minimum_reads(
                        &dr2,
                        min_total_reads,
                        min_xy_reads,
                        min_yx_reads,
                    ) {
                        // Write DuplexConsensusReads as raw bytes
                        Self::duplex_read_into(
                            &mut builder,
                            &mut read_name_buf,
                            &mut output,
                            &dr1,
                            ReadType::R1,
                            &base_mi,
                            &filtered_ab_r1_raws,
                            &filtered_ba_r2_raws,
                            produce_per_base_tags,
                            read_name_prefix,
                            read_group_id,
                            true, // first of pair
                            methylation_mode,
                            cell_tag,
                            cell_barcode.as_deref(),
                        )?;
                        Self::duplex_read_into(
                            &mut builder,
                            &mut read_name_buf,
                            &mut output,
                            &dr2,
                            ReadType::R2,
                            &base_mi,
                            &filtered_ab_r2_raws,
                            &filtered_ba_r1_raws,
                            produce_per_base_tags,
                            read_name_prefix,
                            read_group_id,
                            false, // second of pair
                            methylation_mode,
                            cell_tag,
                            cell_barcode.as_deref(),
                        )?;
                        stats.record_consensus_pair();
                        return Ok((output, stats, DuplexGroupOutcome::Kept));
                    }
                    stats.record_rejection(
                        RejectionReason::InsufficientReads,
                        a_records.len() + b_records.len(),
                    );
                    let rejected_raw = collect_rejected_raw(track_rejects, a_records, b_records);
                    return Ok((ConsensusOutput::default(), stats, rejected_raw));
                }
            }
            (None, None, Some(ref r1_b), Some(ref r2_b)) if a_records.is_empty() => {
                // Only BA strand - check if single-strand consensus is allowed.
                //
                // Each consensus read is built from the input reads of the same end, as for a
                // molecule with only AB and as fgbio does: with one strand group present it
                // treats that group as "AB", so output R1 comes from its R1s and output R2
                // from its R2s. Mapping output R1 from BA-R2 instead -- to keep output R1 on
                // the physical strand that AB-R1 would have sequenced -- would be the more
                // strand-consistent choice, but it puts the opposite end of the molecule in
                // R1 for `/B`-only molecules than for every other molecule class, and it
                // does not reproduce fgbio.
                //
                // BA is still passed in the BA slot so is_ba_only=true is preserved and the
                // per-strand methylation tags are emitted as bm/bu/bt: that flag records
                // which strand *group* the bases came from, which is unaffected by the end.
                if min_yx_reads == 0 {
                    let duplex_r1 = Self::duplex_consensus(None, Some(r1_b), None);
                    let duplex_r2 = Self::duplex_consensus(None, Some(r2_b), None);

                    // Re-check the thresholds against the post-filter depths, as the last arm does.
                    if let (Some(dr1), Some(dr2)) = (duplex_r1, duplex_r2)
                        && Self::duplex_consensus_has_minimum_reads(
                            &dr1,
                            min_total_reads,
                            min_xy_reads,
                            min_yx_reads,
                        )
                        && Self::duplex_consensus_has_minimum_reads(
                            &dr2,
                            min_total_reads,
                            min_xy_reads,
                            min_yx_reads,
                        )
                    {
                        let empty: &[&RawRecord] = &[];
                        Self::duplex_read_into(
                            &mut builder,
                            &mut read_name_buf,
                            &mut output,
                            &dr1,
                            ReadType::R1,
                            &base_mi,
                            empty,
                            &filtered_ba_r1_raws,
                            produce_per_base_tags,
                            read_name_prefix,
                            read_group_id,
                            true,
                            methylation_mode,
                            cell_tag,
                            cell_barcode.as_deref(),
                        )?;
                        Self::duplex_read_into(
                            &mut builder,
                            &mut read_name_buf,
                            &mut output,
                            &dr2,
                            ReadType::R2,
                            &base_mi,
                            empty,
                            &filtered_ba_r2_raws,
                            produce_per_base_tags,
                            read_name_prefix,
                            read_group_id,
                            false,
                            methylation_mode,
                            cell_tag,
                            cell_barcode.as_deref(),
                        )?;
                        stats.record_consensus_pair();
                        return Ok((output, stats, DuplexGroupOutcome::Kept));
                    }
                }
            }
            // Each end is called from whichever strands still have reads there, as fgbio does. A
            // strand can lose an end to an unmapped mate, to alignment filtering, or to reads with
            // no usable base.
            (ref r1_a, ref r2_a, ref r1_b, ref r2_b)
                if min_yx_reads == 0
                    && (r1_a.is_some() || r2_b.is_some())
                    && (r2_a.is_some() || r1_b.is_some()) =>
            {
                let call =
                    |ab: &Option<_>, ba: &Option<_>| Self::call_end(ab.as_ref(), ba.as_ref());
                // `has_minimum_number_of_reads` above ran on the counts before alignment filtering,
                // which can drop reads, so the depths left are checked too, as in fgbio's
                // `duplexHasMinimumNumberOfReads`. A molecule that fails is rejected at the end of
                // the function.
                let enough = |read: &DuplexConsensusRead| {
                    Self::duplex_consensus_has_minimum_reads(
                        read,
                        min_total_reads,
                        min_xy_reads,
                        min_yx_reads,
                    )
                };
                if let (Some(dr1), Some(dr2)) = (call(r1_a, r2_b), call(r2_a, r1_b))
                    && enough(&dr1)
                    && enough(&dr2)
                {
                    for (read, read_type, ab_raws, ba_raws) in [
                        (&dr1, ReadType::R1, &filtered_ab_r1_raws, &filtered_ba_r2_raws),
                        (&dr2, ReadType::R2, &filtered_ab_r2_raws, &filtered_ba_r1_raws),
                    ] {
                        Self::duplex_read_into(
                            &mut builder,
                            &mut read_name_buf,
                            &mut output,
                            read,
                            read_type,
                            &base_mi,
                            ab_raws,
                            ba_raws,
                            produce_per_base_tags,
                            read_name_prefix,
                            read_group_id,
                            read_type == ReadType::R1,
                            methylation_mode,
                            cell_tag,
                            cell_barcode.as_deref(),
                        )?;
                    }
                    stats.record_consensus_pair();
                    return Ok((output, stats, DuplexGroupOutcome::Kept));
                }
            }
            _ => {
                // Partial consensus (e.g., only R1 from one strand) - reject
                debug!("MI {base_mi}: Falling through to default match arm (partial consensus)");
            }
        }

        // Filter out (insufficient reads or conversion failed)
        debug!(
            "MI {base_mi}: No duplex consensus created - insufficient reads or conversion failed"
        );
        stats.record_rejection(
            RejectionReason::InsufficientReads,
            a_records.len() + b_records.len(),
        );
        let rejected_raw = collect_rejected_raw(track_rejects, a_records, b_records);
        Ok((ConsensusOutput::default(), stats, rejected_raw))
    }
}

impl ConsensusCaller for DuplexConsensusCaller {
    fn consensus_reads(&mut self, records: Vec<RawRecord>) -> Result<ConsensusOutput> {
        // Partition out unpaired/fragment reads and reject them as NonPairedReads,
        // matching fgbio's DuplexConsensusCaller
        // (`val (pairs, frags) = recs.partition(_.paired); rejectRecords(frags, NonPairedReads)`).
        // fgumi previously folded fragments into the strand groups where they were
        // ignored but mis-accounted (R2-UCC-01).
        let (mut paired, fragments): (Vec<RawRecord>, Vec<RawRecord>) =
            records.into_iter().partition(Self::is_paired);

        // Whether to call the molecule from its mapped reads alone. Unpaired reads have no say in it,
        // as they are not called. The unmapped reads that this drops are not counted.
        let rescue =
            self.rescue_half_mapped && crate::drop_unmapped_reads_of_half_mapped_pairs(&mut paired);
        self.stats.record_input(fragments.len() + paired.len());

        if !fragments.is_empty() {
            self.stats.record_rejection(RejectionReason::FragmentRead, fragments.len());
            if self.track_rejects {
                self.rejected_reads.extend(fragments.into_iter().map(RawRecord::into_inner));
            }
        }

        // A read flagged as neither an R1 nor an R2, or as both, belongs to no one end. In a rescued
        // molecule, whose ends are called and counted on their own, it is rejected before it can have
        // a say in how the others are called. By default such reads are not singled out.
        if rescue {
            let (one_segment, others): (Vec<RawRecord>, Vec<RawRecord>) = paired
                .into_iter()
                .partition(|read| Self::is_paired_r1(read) != Self::is_paired_r2(read));
            paired = one_segment;
            if !others.is_empty() {
                self.stats.record_rejection(RejectionReason::InsufficientReads, others.len());
                if self.track_rejects {
                    self.rejected_reads.extend(others.into_iter().map(RawRecord::into_inner));
                }
            }
        }

        // Partition records by strand using raw byte-level operations.
        let (base_mi_opt, a_records, b_records) = Self::partition_records_by_strand(paired)?;

        let Some(base_mi) = base_mi_opt else {
            return Ok(ConsensusOutput::default());
        };

        let produce_per_base_tags = self.produce_per_base_tags;

        let (output, group_stats, duplex_outcome) = Self::process_group(
            base_mi,
            a_records,
            b_records,
            &mut self.ss_caller,
            produce_per_base_tags,
            self.min_total_reads,
            self.min_xy_reads,
            self.min_yx_reads,
            &self.read_name_prefix,
            &self.read_group_id,
            self.cell_tag,
            self.track_rejects,
            rescue,
        )?;

        self.stats.merge(&group_stats);

        // The single-strand caller accumulates its own counters and rejects for this group;
        // drain both unconditionally so nothing leaks into the next group, then fold in
        // whichever source is the group's authoritative one.
        //
        // When the duplex layer rejects the group it counts and returns *every* raw input
        // record, so the single-strand layer's rejections — a subset of those same records —
        // are already covered in the reject *count*. But fgbio attributes reasons
        // first-writer-wins: a read the single-strand filter already rejected keeps its own
        // reason, and only the survivors carry the whole-group reason. The whole-group site
        // counted the entire raw group under one duplex reason, so reattribute the
        // single-strand-rejected reads from that reason to their own. Otherwise the group
        // survived, and the single-strand drops are the only rejections it produced: they belong
        // in both outputs.
        let ss_stats = self.ss_caller.take_statistics();
        let ss_rejected_raw = self.ss_caller.take_rejected_reads();
        match duplex_outcome {
            DuplexGroupOutcome::Kept => {
                self.stats.merge(&ss_stats);
                if self.track_rejects {
                    self.rejected_reads.extend(ss_rejected_raw);
                }
            }
            DuplexGroupOutcome::RejectedWholeGroup(duplex_rejected_raw) => {
                Self::reattribute_single_strand_rejections(
                    &mut self.stats,
                    &group_stats,
                    &ss_stats,
                );
                if self.track_rejects {
                    self.rejected_reads.extend(duplex_rejected_raw);
                }
            }
        }

        Ok(output)
    }

    fn total_reads(&self) -> usize {
        self.stats.total_reads
    }

    fn total_filtered(&self) -> usize {
        self.stats.filtered_reads
    }

    fn consensus_reads_constructed(&self) -> usize {
        self.stats.consensus_reads
    }

    fn statistics(&self) -> ConsensusCallingStats {
        self.stats.clone()
    }

    fn log_statistics(&self) {
        info!("Duplex Consensus Calling Statistics:");
        info!("  Total input reads: {}", self.total_reads());
        info!("  Consensus reads constructed: {}", self.consensus_reads_constructed());
        info!("  Total filtered: {}", self.total_filtered());

        // Log rejection breakdown. The single-strand caller's rejections are folded into
        // `self.stats` per molecule, so they are already in this breakdown; logging that
        // caller separately would report zeroes and imply its drops went uncounted.
        for (reason, count) in &self.stats.rejection_reasons {
            info!("    {}: {}", reason.description(), count);
        }
    }
}

#[cfg(test)]
#[expect(
    clippy::similar_names,
    clippy::too_many_lines,
    clippy::items_after_statements,
    reason = "test code uses domain-specific names and has long integration tests"
)]
mod tests {
    use super::*;
    use crate::mate_clip::read_through_fixture::{
        McTags, READ_THROUGH_ADAPTER, READ_THROUGH_INSERT, read_through_pair,
    };
    use fgumi_raw_bam::{ParsedBamRecord, SamBuilder, testutil::encode_op};
    use noodles::sam::alignment::record_buf::data::field::Value;
    use rstest::rstest;

    /// One strand consensus of `len` positions from per-position
    /// `(base index into ACGTN, qual, depth, errors)` tuples.
    fn strand_read(cols: &[(usize, u8, u16, u16)]) -> VanillaConsensusRead {
        VanillaConsensusRead {
            id: "m".to_string(),
            bases: cols.iter().map(|c| b"ACGTN"[c.0]).collect(),
            quals: cols.iter().map(|c| c.1).collect(),
            depths: cols.iter().map(|c| c.2).collect(),
            errors: cols.iter().map(|c| c.3.min(c.2)).collect(),
            source_reads: None,
            methylation: None,
        }
    }

    proptest::proptest! {
        /// The no-methylation instantiation (`ANNOTATED = false`, the methylation
        /// checks compiled out) combines two strands exactly as the
        /// methylation-aware one does when neither strand carries an
        /// annotation: same bases, qualities and error counts, with and without
        /// source reads, over agreement, disagreement, quality ties and `N`s.
        #[test]
        fn unannotated_strands_combine_as_the_methylation_path_without_annotations(
            cols in proptest::collection::vec(
                ((0usize..5, 2u8..60, 0u16..8, 0u16..8), (0usize..5, 2u8..60, 0u16..8, 0u16..8)),
                0..60,
            ),
            sources in proptest::collection::vec(proptest::collection::vec(0usize..5, 0..70), 0..4),
            with_sources in proptest::bool::ANY,
        ) {
            let a = strand_read(&cols.iter().map(|c| c.0).collect::<Vec<_>>());
            let b = strand_read(&cols.iter().map(|c| c.1).collect::<Vec<_>>());
            let source_reads: Vec<SourceRead> = sources
                .iter()
                .map(|bases| SourceRead {
                    original_idx: 0,
                    bases: bases.iter().map(|&i| b"ACGTN"[i]).collect(),
                    quals: vec![30; bases.len()],
                    simplified_cigar: Vec::new(),
                    flags: 0,
                    ref_id: 0,
                    alignment_start: 0,
                    original_cigar: Vec::new(),
                    name_hash: 0,
                })
                .collect();
            let sources = with_sources.then_some(source_reads.as_slice());
            let len = cols.len();
            let fast = DuplexConsensusCaller::combine_strands::<false>(
                &a, &b, len, sources, &mut None, &mut None,
            );
            let general = DuplexConsensusCaller::combine_strands::<true>(
                &a, &b, len, sources, &mut None, &mut None,
            );
            proptest::prop_assert_eq!(fast, general);
        }
    }

    #[test]
    fn test_parse_mi_tag() {
        assert_eq!(
            DuplexConsensusCaller::parse_mi_tag("ACGT-TGCA/A"),
            ("ACGT-TGCA".to_string(), Some('A'))
        );
        assert_eq!(
            DuplexConsensusCaller::parse_mi_tag("ACGT-TGCA/B"),
            ("ACGT-TGCA".to_string(), Some('B'))
        );
        assert_eq!(
            DuplexConsensusCaller::parse_mi_tag("ACGT-TGCA"),
            ("ACGT-TGCA".to_string(), None)
        );
    }

    /// Build a minimal raw record with the given MI tag value.
    fn raw_with_mi(name: &[u8], mi: &[u8]) -> RawRecord {
        let mut b = SamBuilder::new();
        b.read_name(name).sequence(b"ACGT").qualities(&[30u8; 4]);
        b.add_string_tag(SamTag::MI, mi);
        b.build()
    }

    #[test]
    fn test_has_both_strands() {
        // Empty - no strands
        let empty: Vec<RawRecord> = vec![];
        assert!(!DuplexConsensusCaller::has_both_strands(&empty));

        // Single read - not enough
        let single_a = vec![raw_with_mi(b"read1", b"UMI1/A")];
        assert!(!DuplexConsensusCaller::has_both_strands(&single_a));

        // Two reads, same strand - no duplex
        let two_a = vec![raw_with_mi(b"read1", b"UMI1/A"), raw_with_mi(b"read2", b"UMI1/A")];
        assert!(!DuplexConsensusCaller::has_both_strands(&two_a));

        // Two reads, both strands - duplex possible
        let both_strands = vec![raw_with_mi(b"read1", b"UMI1/A"), raw_with_mi(b"read2", b"UMI1/B")];
        assert!(DuplexConsensusCaller::has_both_strands(&both_strands));

        // Many reads, A strand first, B found later
        let many_a_one_b = vec![
            raw_with_mi(b"read1", b"UMI1/A"),
            raw_with_mi(b"read2", b"UMI1/A"),
            raw_with_mi(b"read3", b"UMI1/A"),
            raw_with_mi(b"read4", b"UMI1/B"),
        ];
        assert!(DuplexConsensusCaller::has_both_strands(&many_a_one_b));
    }

    #[test]
    fn test_consensus_reads_rejects_fragments_as_non_paired() -> Result<()> {
        // R2-UCC-01: unpaired/fragment reads are rejected as NonPairedReads — matching
        // fgbio's `partition(_.paired); rejectRecords(frags, NonPairedReads)` — instead of
        // being silently folded into the strand groups where they were mis-accounted.
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            20,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        // raw_with_mi builds an unpaired read (PAIRED flag clear) => a fragment.
        let _ = caller.consensus_reads(vec![raw_with_mi(b"frag", b"UMI1/A")])?;

        let non_paired = caller
            .stats
            .rejection_reasons
            .get(&RejectionReason::FragmentRead)
            .copied()
            .unwrap_or(0);
        assert_eq!(non_paired, 1, "fragment reads must be rejected as non-paired");

        // ...and that reason maps to the central NonPairedReads metric row.
        assert_eq!(
            RejectionReason::FragmentRead.to_centralized(),
            fgumi_metrics::rejection::RejectionReason::NonPairedReads
        );
        Ok(())
    }

    #[test]
    fn test_consensus_reads_retains_rejected_fragments_when_tracking() -> Result<()> {
        // R2-UCC-01: with `track_rejects` enabled, the rejected unpaired/fragment read is not
        // just counted but retained in `rejected_reads` so `fgumi duplex --rejects` can emit it.
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            20,
            false,
            false,
            None,
            None,
            true, // track_rejects
            45,
            40,
        )?;

        let _ = caller.consensus_reads(vec![raw_with_mi(b"frag", b"UMI1/A")])?;

        assert_eq!(caller.rejected_reads.len(), 1, "the fragment must be retained for --rejects");
        assert_eq!(
            fgumi_raw_bam::read_name(&caller.rejected_reads[0]),
            b"frag",
            "the retained rejected read is the fragment"
        );
        Ok(())
    }

    #[test]
    fn test_new_with_different_min_reads() -> Result<()> {
        // Single value - padTo behavior: [3] -> [3, 3, 3]
        let caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![3],
            20,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;
        assert_eq!(caller.min_total_reads, 3);
        assert_eq!(caller.min_xy_reads, 3);
        assert_eq!(caller.min_yx_reads, 3);

        // Two values - padTo behavior: [3, 2] -> [3, 2, 2]
        let caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![3, 2],
            20,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;
        assert_eq!(caller.min_total_reads, 3);
        assert_eq!(caller.min_xy_reads, 2);
        assert_eq!(caller.min_yx_reads, 2);

        // Three values - [3, 2, 1] used directly
        let caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![3, 2, 1],
            20,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;
        assert_eq!(caller.min_total_reads, 3);
        assert_eq!(caller.min_xy_reads, 2);
        assert_eq!(caller.min_yx_reads, 1);

        Ok(())
    }

    #[test]
    fn test_group_by_mi_and_strand() -> Result<()> {
        // Create test reads with different MI tags
        let read1 = raw_with_mi(b"r1", b"UMI1/A");
        let read2 = raw_with_mi(b"r2", b"UMI1/B");
        let read3 = raw_with_mi(b"r3", b"UMI1/A");
        let read4 = raw_with_mi(b"r4", b"UMI2/A");

        let reads = vec![read1, read2, read3, read4];
        let groups = DuplexConsensusCaller::group_by_mi_and_strand(reads)?;

        assert_eq!(groups.len(), 2);
        assert!(groups.contains_key("UMI1"));
        assert!(groups.contains_key("UMI2"));

        let (a_reads, b_reads) = groups.get("UMI1").expect("UMI1 key should be present in groups");
        assert_eq!(a_reads.len(), 2);
        assert_eq!(b_reads.len(), 1);

        let (a_reads, b_reads) = groups.get("UMI2").expect("UMI2 key should be present in groups");
        assert_eq!(a_reads.len(), 1);
        assert_eq!(b_reads.len(), 0);

        Ok(())
    }

    /// Regression: a read without an MI tag must be a fatal error (not silently skipped),
    /// so malformed input is surfaced rather than quietly dropping records.
    #[test]
    fn test_group_by_mi_and_strand_missing_mi_errors() {
        let raw_without_mi = {
            let mut b = SamBuilder::new();
            b.read_name(b"r_no_mi").sequence(b"ACGT").qualities(&[30u8; 4]);
            b.build()
        };
        let err = DuplexConsensusCaller::group_by_mi_and_strand(vec![raw_without_mi])
            .expect_err("missing MI must be an error, not a silent skip");
        let msg = format!("{err}");
        assert!(msg.contains("r_no_mi"), "error should identify the offending read: {msg}");
        assert!(msg.contains("MI"), "error should mention the missing MI tag: {msg}");
    }

    /// `--tie-rule` must reach the single-strand caller that actually calls the bases.
    ///
    /// Regression guard: `DuplexConsensusCaller::new` builds its `ss_options` with
    /// `..Default::default()`, which silently absorbed `tie_rule` when the field was added —
    /// so `fgumi duplex --tie-rule ulp-relative` parsed and then did nothing. Both the
    /// default and the override are pinned so a future `..Default::default()` regression fails
    /// here rather than in a parity run.
    #[rstest]
    #[case::default_is_fgbio_compat(None, TieRule::FgbioCompat)]
    #[case::override_to_ulp_relative(Some(TieRule::UlpRelative), TieRule::UlpRelative)]
    #[case::override_to_fgbio_compat(Some(TieRule::FgbioCompat), TieRule::FgbioCompat)]
    fn tie_rule_reaches_the_single_strand_caller(
        #[case] requested: Option<TieRule>,
        #[case] expected: TieRule,
    ) -> Result<()> {
        let caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            20,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;
        let caller = match requested {
            Some(rule) => caller.with_tie_rule(rule),
            None => caller,
        };

        assert_eq!(caller.ss_caller.options.tie_rule, expected);
        Ok(())
    }

    // Helper function to create a test VanillaUmiConsensusCaller
    fn create_test_ss_caller() -> VanillaUmiConsensusCaller {
        VanillaUmiConsensusCaller::new(
            "test".to_string(),
            "RG1".to_string(),
            VanillaUmiConsensusOptions {
                tag: "MI".to_string(),
                error_rate_pre_umi: 45,
                error_rate_post_umi: 40,
                min_input_base_quality: 10,
                min_reads: 1,
                max_reads: None,
                produce_per_base_tags: true,
                trim: false,
                min_consensus_base_quality: 40,
                cell_tag: None,
                methylation_mode: crate::MethylationMode::Disabled,
                tie_rule: crate::TieRule::default(),
            },
        )
    }

    // Helper function to create a test single-strand consensus RecordBuf.
    //
    // Builds the record as raw bytes via SamBuilder, then decodes to RecordBuf so that
    // call_duplex_from_ss_pair (which still accepts RecordBuf) can consume it.
    fn create_ss_consensus(
        seq: &[u8],
        qual: &[u8],
        depth_max: i32,
        depth_min: i32,
        error_rate: f32,
    ) -> RecordBuf {
        let mut b = SamBuilder::new();
        b.sequence(seq).qualities(qual);
        b.add_int_tag(SamTag::CD, depth_max);
        b.add_int_tag(SamTag::CM, depth_min);
        b.add_float_tag(SamTag::CE, error_rate);
        let raw = b.build();
        fgumi_raw_bam::raw_record_to_record_buf(&raw, &noodles::sam::Header::default())
            .expect("raw_record_to_record_buf should succeed")
    }

    #[test]
    fn test_duplex_consensus_quality_scores_agreement() -> Result<()> {
        // Test that agreeing bases sum their qualities (capped at 93)
        let ss_a = create_ss_consensus(b"AAAA", &[20, 30, 40, 50], 3, 3, 0.0);
        let ss_b = create_ss_consensus(b"AAAA", &[20, 30, 40, 50], 2, 2, 0.0);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check sequence
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"AAAA");

        // Check qualities - should sum (20+20=40, 30+30=60, 40+40=80, 50+50=100 capped to 93)
        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        assert_eq!(quals, vec![40, 60, 80, 93]);

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_quality_scores_disagreement_unequal() -> Result<()> {
        // Test that disagreeing bases with unequal qualities subtract lower from higher
        let ss_a = create_ss_consensus(b"ACGT", &[30, 30, 30, 30], 3, 3, 0.0);
        let ss_b = create_ss_consensus(b"TGCA", &[10, 15, 20, 25], 2, 2, 0.0); // Different bases

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check sequence - should take higher quality base (all from ss_a since it has higher quality)
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"ACGT");

        // Check qualities - should subtract (30-10=20, 30-15=15, 30-20=10, 30-25=5)
        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        assert_eq!(quals, vec![20, 15, 10, 5]);

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_quality_scores_disagreement_equal() -> Result<()> {
        // Test that disagreeing bases with equal qualities produce N with Q=2
        let ss_a = create_ss_consensus(b"ACGT", &[20, 20, 20, 20], 3, 3, 0.0);
        let ss_b = create_ss_consensus(b"TGCA", &[20, 20, 20, 20], 2, 2, 0.0);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check sequence - should all be N due to equal quality conflicts
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"NNNN");

        // Check qualities - should all be minimum (2)
        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        assert_eq!(quals, vec![2, 2, 2, 2]);

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_per_read_tags() -> Result<()> {
        // Test that all per-read tags are generated correctly
        use noodles::sam::alignment::record::data::field::Tag;

        let ss_a = create_ss_consensus(b"AAAA", &[20, 20, 20, 20], 3, 2, 0.05);
        let ss_b = create_ss_consensus(b"AAAA", &[20, 20, 20, 20], 2, 1, 0.10);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check duplex consensus tags (cD, cM, cE)
        let cd_tag = Tag::from([b'c', b'D']);
        let cm_tag = Tag::from([b'c', b'M']);
        let ce_tag = Tag::from([b'c', b'E']);

        let depth_max =
            DuplexConsensusCaller::extract_int_tag(duplex.data(), cd_tag).expect("Missing cD tag");
        assert_eq!(depth_max, 5); // 3 + 2

        let depth_min =
            DuplexConsensusCaller::extract_int_tag(duplex.data(), cm_tag).expect("Missing cM tag");
        assert_eq!(depth_min, 3); // 2 + 1

        if let Some(Value::Float(error_rate)) = duplex.data().get(&ce_tag) {
            // Error rate should be weighted average:
            // (0.05 * 3*4 + 0.10 * 2*4) / (3*4 + 2*4) = (0.6 + 0.8) / 20 = 0.07
            assert!((error_rate - 0.07).abs() < 0.001);
        } else {
            panic!("Missing cE tag");
        }

        // Check AB strand tags (aD, aM, aE)
        let ad_tag = Tag::from([b'a', b'D']);
        let am_tag = Tag::from([b'a', b'M']);
        let ae_tag = Tag::from([b'a', b'E']);

        let depth =
            DuplexConsensusCaller::extract_int_tag(duplex.data(), ad_tag).expect("Missing aD tag");
        assert_eq!(depth, 3);

        let depth =
            DuplexConsensusCaller::extract_int_tag(duplex.data(), am_tag).expect("Missing aM tag");
        assert_eq!(depth, 2);

        if let Some(Value::Float(error)) = duplex.data().get(&ae_tag) {
            assert!((error - 0.05).abs() < 0.001);
        } else {
            panic!("Missing aE tag");
        }

        // Check BA strand tags (bD, bM, bE)
        let bd_tag = Tag::from([b'b', b'D']);
        let bm_tag = Tag::from([b'b', b'M']);
        let be_tag = Tag::from([b'b', b'E']);

        let depth =
            DuplexConsensusCaller::extract_int_tag(duplex.data(), bd_tag).expect("Missing bD tag");
        assert_eq!(depth, 2);

        let depth =
            DuplexConsensusCaller::extract_int_tag(duplex.data(), bm_tag).expect("Missing bM tag");
        assert_eq!(depth, 1);

        if let Some(Value::Float(error)) = duplex.data().get(&be_tag) {
            assert!((error - 0.10).abs() < 0.001);
        } else {
            panic!("Missing bE tag");
        }

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_n_bases() -> Result<()> {
        // Test that N bases in either strand produce N in duplex with Q=2
        let ss_a = create_ss_consensus(b"ANAA", &[20, 20, 20, 20], 3, 3, 0.0);
        let ss_b = create_ss_consensus(b"AANA", &[20, 20, 20, 20], 2, 2, 0.0);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check sequence
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"ANNA");

        // Check qualities - N positions should have Q=2
        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        assert_eq!(quals[1], 2); // Position 1 has N in ss_a
        assert_eq!(quals[2], 2); // Position 2 has N in ss_b

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_length_mismatch() -> Result<()> {
        // Test that length mismatches are handled by truncating to minimum length
        // This matches fgbio's behavior
        let ss_a = create_ss_consensus(b"AAAA", &[20, 20, 20, 20], 3, 3, 0.0);
        let ss_b = create_ss_consensus(b"AAA", &[20, 20, 20], 2, 2, 0.0);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should truncate to minimum length");

        // Check that the duplex is truncated to length 3 (min of 4 and 3)
        assert_eq!(duplex.sequence().len(), 3);
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"AAA");

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_quality_capping() -> Result<()> {
        // Test that summed qualities are capped at 93
        let ss_a = create_ss_consensus(b"AAA", &[50, 60, 93], 3, 3, 0.0);
        let ss_b = create_ss_consensus(b"AAA", &[50, 60, 93], 2, 2, 0.0);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check qualities - should cap at 93
        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        assert_eq!(quals, vec![93, 93, 93]); // All capped at 93

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_quality_difference_at_threshold() -> Result<()> {
        // Test that quality differences of 2 or less mask to N
        // This tests the edge case where subtraction results in Q=2 or Q=1
        let ss_a = create_ss_consensus(b"ACGT", &[5, 4, 3, 10], 3, 3, 0.0);
        let ss_b = create_ss_consensus(b"TGCA", &[3, 2, 2, 8], 2, 2, 0.0);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check sequence - positions with Q <= 2 should be masked to N
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        // 5-3=2, 4-2=2, 3-2=1 (capped to 2), 10-8=2 - all should become N
        assert_eq!(seq, b"NNNN");

        // Check qualities - all should be minimum (2)
        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        assert_eq!(quals, vec![2, 2, 2, 2]);

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_with_deep_coverage() -> Result<()> {
        // Test that qualities with deep coverage on one strand don't saturate incorrectly
        // AB strand has very high depth, BA strand has low depth
        let ss_a = create_ss_consensus(b"AAAA", &[45, 45, 45, 45], 50, 50, 0.01);
        let ss_b = create_ss_consensus(b"AAAA", &[20, 20, 20, 20], 1, 1, 0.0);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check sequence
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"AAAA");

        // Check qualities - should sum (45+20=65) but not exceed 93
        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        assert_eq!(quals, vec![65, 65, 65, 65]);

        // Verify depth tags reflect the asymmetric coverage
        use noodles::sam::alignment::record::data::field::Tag;
        let ad_tag = Tag::from([b'a', b'D']);
        let bd_tag = Tag::from([b'b', b'D']);

        let depth_a =
            DuplexConsensusCaller::extract_int_tag(duplex.data(), ad_tag).expect("Missing aD tag");
        let depth_b =
            DuplexConsensusCaller::extract_int_tag(duplex.data(), bd_tag).expect("Missing bD tag");

        assert_eq!(depth_a, 50);
        assert_eq!(depth_b, 1);

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_per_base_tags() -> Result<()> {
        // Test that per-base tags are generated when enabled
        use noodles::sam::alignment::record::data::field::Tag;

        // Create single-strand consensuses with per-base tags
        let mut ss_a = create_ss_consensus(b"AAAA", &[20, 20, 20, 20], 3, 2, 0.05);
        let mut ss_b = create_ss_consensus(b"AAAA", &[20, 20, 20, 20], 2, 1, 0.10);

        // Add per-base depth tags (cd) for both strands
        let cd_tag = Tag::from([b'c', b'd']);
        ss_a.data_mut().insert(cd_tag, Value::from(vec![3i16, 3, 2, 3]));
        ss_b.data_mut().insert(cd_tag, Value::from(vec![2i16, 2, 1, 2]));

        // Add per-base error tags (ce) for both strands
        let ce_tag = Tag::from([b'c', b'e']);
        ss_a.data_mut().insert(ce_tag, Value::from(vec![0i16, 0, 1, 0]));
        ss_b.data_mut().insert(ce_tag, Value::from(vec![0i16, 1, 0, 0]));

        // Add single-strand consensus bases tags (ac, bc) for both strands
        let ac_tag = Tag::from([b'a', b'c']);
        ss_a.data_mut().insert(ac_tag, Value::String("AAAA".as_bytes().into()));

        let bc_tag = Tag::from([b'b', b'c']);
        ss_b.data_mut().insert(bc_tag, Value::String("AAAA".as_bytes().into()));

        // Add single-strand consensus quality tags (aq, bq) for both strands
        let aq_tag = Tag::from([b'a', b'q']);
        ss_a.data_mut().insert(aq_tag, Value::String("5555".as_bytes().into()));

        let bq_tag = Tag::from([b'b', b'q']);
        ss_b.data_mut().insert(bq_tag, Value::String("5555".as_bytes().into()));

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            true,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check that per-base tags were generated
        let ad_tag = Tag::from([b'a', b'd']);
        let bd_tag = Tag::from([b'b', b'd']);
        let ae_tag = Tag::from([b'a', b'e']);
        let be_tag = Tag::from([b'b', b'e']);

        // Verify AB per-base depth tag
        if let Some(Value::Array(arr)) = duplex.data().get(&ad_tag) {
            let depths: Vec<i16> = match arr {
                noodles::sam::alignment::record_buf::data::field::value::Array::Int16(v) => {
                    v.clone()
                }
                noodles::sam::alignment::record_buf::data::field::value::Array::Int8(v) => {
                    v.iter().map(|&x| i16::from(x)).collect()
                }
                _ => panic!("Unexpected array type"),
            };
            assert_eq!(depths, vec![3, 3, 2, 3]);
        } else {
            panic!("Missing ad tag");
        }

        // Verify BA per-base depth tag
        if let Some(Value::Array(arr)) = duplex.data().get(&bd_tag) {
            let depths: Vec<i16> = match arr {
                noodles::sam::alignment::record_buf::data::field::value::Array::Int16(v) => {
                    v.clone()
                }
                noodles::sam::alignment::record_buf::data::field::value::Array::Int8(v) => {
                    v.iter().map(|&x| i16::from(x)).collect()
                }
                _ => panic!("Unexpected array type"),
            };
            assert_eq!(depths, vec![2, 2, 1, 2]);
        } else {
            panic!("Missing bd tag");
        }

        // Verify AB per-base error tag
        if let Some(Value::Array(_)) = duplex.data().get(&ae_tag) {
            // Tag exists
        } else {
            panic!("Missing ae tag");
        }

        // Verify BA per-base error tag
        if let Some(Value::Array(_)) = duplex.data().get(&be_tag) {
            // Tag exists
        } else {
            panic!("Missing be tag");
        }

        // Verify single-strand consensus sequence tags are generated
        let ac_tag_out = Tag::from([b'a', b'c']);
        let bc_tag_out = Tag::from([b'b', b'c']);

        // These tags are stored as Arrays (Vec<u8>), not Strings
        if let Some(Value::String(value)) = duplex.data().get(&ac_tag_out) {
            assert_eq!(value, b"AAAA");
        } else {
            panic!("Missing ac tag (AB consensus bases)");
        }

        if let Some(Value::String(value)) = duplex.data().get(&bc_tag_out) {
            assert_eq!(value, b"AAAA");
        } else {
            panic!("Missing bc tag (BA consensus bases)");
        }

        // Verify single-strand consensus quality tags are also generated as Arrays
        let aq_tag_out = Tag::from([b'a', b'q']);
        let bq_tag_out = Tag::from([b'b', b'q']);

        if let Some(Value::String(_)) = duplex.data().get(&aq_tag_out) {
            // Tag exists
        } else {
            panic!("Missing aq tag (AB consensus qualities)");
        }

        if let Some(Value::String(_)) = duplex.data().get(&bq_tag_out) {
            // Tag exists
        } else {
            panic!("Missing bq tag (BA consensus qualities)");
        }

        // Verify that cd and ce tags are NOT present in duplex output
        // (fgbio doesn't output these for duplex consensus)
        let cd_tag_check = Tag::from([b'c', b'd']);
        let ce_tag_check = Tag::from([b'c', b'e']);
        assert!(
            duplex.data().get(&cd_tag_check).is_none(),
            "cd tag should not be present in duplex output"
        );
        assert!(
            duplex.data().get(&ce_tag_check).is_none(),
            "ce tag should not be present in duplex output"
        );

        // Verify per-read tags cD and cM are computed correctly from per-base depths
        // fgbio: cD = max(ab.depths[i] + ba.depths[i]), cM = min(ab.depths[i] + ba.depths[i])
        // ab.depths = [3, 3, 2, 3], ba.depths = [2, 2, 1, 2]
        // combined = [5, 5, 3, 5], so cD = 5, cM = 3
        let cd_per_read_tag = Tag::from([b'c', b'D']);
        let cm_per_read_tag = Tag::from([b'c', b'M']);
        let depth_max = DuplexConsensusCaller::extract_int_tag(duplex.data(), cd_per_read_tag)
            .expect("Missing cD tag");
        let depth_min = DuplexConsensusCaller::extract_int_tag(duplex.data(), cm_per_read_tag)
            .expect("Missing cM tag");
        assert_eq!(depth_max, 5, "cD should be max of combined per-base depths");
        assert_eq!(depth_min, 3, "cM should be min of combined per-base depths");

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_mixed_bases_and_n() -> Result<()> {
        // Test complex scenario with mixture of N bases and disagreements
        let ss_a = create_ss_consensus(b"ANGT", &[30, 30, 30, 30], 3, 3, 0.0);
        let ss_b = create_ss_consensus(b"TNCG", &[25, 25, 25, 25], 2, 2, 0.0);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check sequence
        // Position 0: A vs T with Q30 vs Q25 → A with Q=5
        // Position 1: N vs N → N with Q=2
        // Position 2: G vs C with Q30 vs Q25 → G with Q=5 (neither has N)
        // Position 3: T vs G with Q30 vs Q25 → T with Q=5
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"ANGT");

        // Check qualities
        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        assert_eq!(quals[0], 5); // 30-25
        assert_eq!(quals[1], 2); // N masked
        assert_eq!(quals[2], 5); // 30-25 (no N at this position)
        assert_eq!(quals[3], 5); // 30-25

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_zero_quality_difference() -> Result<()> {
        // Test that bases with same quality but different calls become N
        let ss_a = create_ss_consensus(b"AAAA", &[25, 25, 25, 25], 3, 3, 0.0);
        let ss_b = create_ss_consensus(b"TTTT", &[25, 25, 25, 25], 2, 2, 0.0);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // All positions have equal quality disagreements → should be N
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"NNNN");

        // All qualities should be minimum
        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        assert_eq!(quals, vec![2, 2, 2, 2]);

        Ok(())
    }

    // ============================================================================
    // Ported from fgbio DuplexConsensusCallerTest
    // ============================================================================

    /// Port of fgbio test: "sourceMoleculeId should strip off that last /suffix"
    /// Tests various MI tag parsing edge cases
    #[test]
    fn test_parse_mi_tag_edge_cases() {
        // Multiple slashes: "f/A/B" -> "f/A"
        assert_eq!(DuplexConsensusCaller::parse_mi_tag("f/A/B"), ("f/A".to_string(), Some('B')));

        // Three slashes: "f///A" -> "f//"
        assert_eq!(DuplexConsensusCaller::parse_mi_tag("f///A"), ("f//".to_string(), Some('A')));
    }

    /// Port of fgbio test: "throw an exception if the MI tag doesn't have a /suffix"
    /// Tests that MI tags without strand suffix are handled gracefully
    #[test]
    fn test_parse_mi_tag_no_suffix() {
        // No suffix - should return None for strand
        let (mi, strand) = DuplexConsensusCaller::parse_mi_tag("foo");
        assert_eq!(mi, "foo");
        assert!(strand.is_none(), "Should return None for MI without /suffix");
    }

    /// The CLI gates overlapping-base consensus on
    /// `DuplexConsensusCaller::allows_single_strand_consensus` before any caller
    /// exists, so that helper has to agree with the `min_yx_reads` a constructed
    /// caller actually applies. Asserting against the built caller's field is
    /// what makes the two impossible to drift apart: a change to either padding
    /// rule alone fails here.
    #[rstest]
    #[case::one_value_padded(&[1], 1)]
    #[case::one_value_zero_padded(&[0], 0)]
    #[case::two_values_last_repeated(&[3, 1], 1)]
    #[case::two_values_zero_repeated(&[1, 0], 0)]
    #[case::three_values_single_strand(&[1, 1, 0], 0)]
    #[case::three_values_both_strands(&[2, 1, 1], 1)]
    fn test_min_yx_reads_for_matches_the_constructed_caller(
        #[case] min_reads: &[usize],
        #[case] expected_min_yx_reads: usize,
    ) {
        assert_eq!(
            DuplexConsensusCaller::min_yx_reads_for(min_reads),
            Some(expected_min_yx_reads),
            "helper padded {min_reads:?} to the wrong YX threshold"
        );

        let caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            min_reads.to_vec(),
            20,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )
        .expect("valid min_reads");
        assert_eq!(
            caller.min_yx_reads, expected_min_yx_reads,
            "caller's YX threshold diverged from the helper for {min_reads:?}"
        );
        assert_eq!(
            DuplexConsensusCaller::allows_single_strand_consensus(min_reads),
            caller.min_yx_reads == 0,
            "single-strand gate disagrees with the caller's YX threshold for {min_reads:?}"
        );
    }

    /// `min_reads` is rejected as empty by `new`, so the helper's only `None`
    /// case is unreachable in production; pin it anyway so a future caller that
    /// skips the emptiness check gets `None` rather than a panic.
    #[test]
    fn test_min_yx_reads_for_is_none_when_min_reads_is_empty() {
        assert_eq!(DuplexConsensusCaller::min_yx_reads_for(&[]), None);
        assert!(!DuplexConsensusCaller::allows_single_strand_consensus(&[]));
    }

    /// Port of fgbio test: validation exception for invalid min-reads order
    /// Tests that `min_reads` values must be in decreasing order
    #[test]
    fn test_min_reads_validation_error() {
        // Increasing order should fail (total=1, XY=2, YX=3 is invalid)
        let result = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1, 2, 3], // Invalid: should be decreasing (total >= XY >= YX)
            20,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        );

        // fgbio throws ValidationException for invalid min_reads order
        assert!(result.is_err(), "Should fail with invalid min_reads order [1, 2, 3]");
    }

    /// `validate_min_reads` is what the CLI calls to fail fast, and `new` is what
    /// actually applies the thresholds, so the two verdicts must never diverge —
    /// otherwise the `--threads` path would accept a value the workers then reject
    /// mid-pipeline, over an output BAM that already exists.
    #[rstest]
    #[case::single_value(&[1], true)]
    #[case::single_zero(&[0], true)]
    #[case::descending(&[3, 2, 1], true)]
    #[case::equal_values(&[2, 2, 2], true)]
    #[case::single_strand_mode(&[1, 1, 0], true)]
    #[case::two_value_form(&[3, 2], true)]
    #[case::zero_in_two_value_form(&[3, 0], true)]
    #[case::empty(&[], false)]
    #[case::too_many_values(&[4, 3, 2, 1], false)]
    #[case::xy_above_total(&[1, 2, 3], false)]
    #[case::yx_above_xy(&[3, 1, 2], false)]
    #[case::xy_above_total_in_two_value_form(&[1, 2], false)]
    fn test_validate_min_reads_agrees_with_new(#[case] min_reads: &[usize], #[case] valid: bool) {
        assert_eq!(
            DuplexConsensusCaller::validate_min_reads(min_reads).is_ok(),
            valid,
            "validate_min_reads gave the wrong verdict for {min_reads:?}"
        );

        let caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            min_reads.to_vec(),
            20,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        );
        assert_eq!(
            caller.is_ok(),
            valid,
            "new() disagreed with validate_min_reads for {min_reads:?}"
        );
    }

    /// Port of fgbio test: "count errors against the actual consensus base, before it is masked to N"
    /// Tests that error counting uses the original consensus call, not the masked N
    #[test]
    fn test_errors_counted_before_masking() -> Result<()> {
        // Create SS consensuses where both have N at one position
        // fgbio: bases1="ANAAAAAAAA", bases2="CCNCCCCCCC"
        // After RC of bases2: "GGNGGGGGGG"
        // At position 1: A vs G - disagreement, but one is N → no error
        // At position 2: A vs N - one is N → no error

        let ss_a = create_ss_consensus(b"ANAA", &[30, 30, 30, 30], 1, 1, 0.0);
        let ss_b = create_ss_consensus(b"GGNG", &[30, 30, 30, 30], 1, 1, 0.0);

        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_a,
            ss_b,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // Check that per-read error rate is 0 (N positions not counted as errors)
        let ce_tag = noodles::sam::alignment::record::data::field::Tag::from([b'c', b'E']);
        if let Some(Value::Float(error_rate)) = duplex.data().get(&ce_tag) {
            // Error rate should be 0 because N positions don't count as errors
            assert!(
                *error_rate < 0.01,
                "Error rate should be ~0 when N positions are excluded, got {error_rate}"
            );
        }

        Ok(())
    }

    /// Tests that when one strand has N at a position, output is N
    /// Matches fgbio DuplexConsensusCaller.scala line 431:
    /// if (aBase == `NoCall` || bBase == `NoCall` || rawQual == `MinValue`) (`NoCall`, `NoCallQual`)
    #[test]
    fn test_duplex_n_base_propagation() -> Result<()> {
        // AB strand has data, BA has N's
        let ss_ab = create_ss_consensus(b"AAAA", &[30, 30, 30, 30], 3, 3, 0.0);
        let ss_ba_n = create_ss_consensus(b"NNNN", &[2, 2, 2, 2], 0, 0, 0.0);

        // When one strand has N, fgbio outputs N with NoCallQual (2)
        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_ab.clone(),
            ss_ba_n,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // fgbio behavior: N propagates to output
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"NNNN", "Output should be N when either strand has N");

        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        for &q in &quals {
            assert_eq!(q, 2, "Quality should be NoCallQual (2) when base is N");
        }

        Ok(())
    }

    /// Tests N propagation when AB has N and BA has data
    #[test]
    fn test_duplex_n_base_propagation_reverse() -> Result<()> {
        // Create AB with N's
        let ss_ab_n = create_ss_consensus(b"NNNN", &[2, 2, 2, 2], 0, 0, 0.0);
        // Create BA with actual data
        let ss_ba = create_ss_consensus(b"TTTT", &[30, 30, 30, 30], 3, 3, 0.0);

        // When one strand has N, fgbio outputs N
        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_ab_n,
            ss_ba,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // fgbio behavior: N propagates to output
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"NNNN", "Output should be N when either strand has N");

        let quals: Vec<u8> = duplex.quality_scores().as_ref().to_vec();
        for &q in &quals {
            assert_eq!(q, 2, "Quality should be NoCallQual (2) when base is N");
        }

        Ok(())
    }

    // ==========================================================================
    // Integration tests using consensus_reads() directly
    // ==========================================================================

    /// Build an AB-strand R1 (fwd at pos1, mate at pos2).
    /// flags: `PAIRED` | `FIRST_SEGMENT` | `MATE_REVERSE`
    fn ab_r1(
        b: &mut SamBuilder,
        name: &[u8],
        seq: &[u8],
        qual: &[u8],
        cigar: &[u32],
        mi: &[u8],
        extra_tags: &[(SamTag, &[u8])],
    ) -> RawRecord {
        b.clear();
        b.ref_id(0)
            .pos(99)
            .mapq(60)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
            .mate_ref_id(0)
            .mate_pos(199)
            .read_name(name)
            .cigar_ops(cigar)
            .sequence(seq)
            .qualities(qual);
        b.add_string_tag(SamTag::MI, mi);
        b.add_string_tag(SamTag::RG, b"A");
        for (tag, val) in extra_tags {
            b.add_string_tag(tag, val);
        }
        b.build()
    }

    /// Build an AB-strand R2 (rev at pos2, mate at pos1).
    /// flags: `PAIRED` | `LAST_SEGMENT` | `REVERSE`
    fn ab_r2(
        b: &mut SamBuilder,
        name: &[u8],
        seq: &[u8],
        qual: &[u8],
        cigar: &[u32],
        mi: &[u8],
        extra_tags: &[(SamTag, &[u8])],
    ) -> RawRecord {
        b.clear();
        b.ref_id(0)
            .pos(199)
            .mapq(60)
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
            .mate_ref_id(0)
            .mate_pos(99)
            .read_name(name)
            .cigar_ops(cigar)
            .sequence(seq)
            .qualities(qual);
        b.add_string_tag(SamTag::MI, mi);
        b.add_string_tag(SamTag::RG, b"A");
        for (tag, val) in extra_tags {
            b.add_string_tag(tag, val);
        }
        b.build()
    }

    /// Build a BA-strand R1 (rev at pos2, mate at pos1).
    /// flags: `PAIRED` | `FIRST_SEGMENT` | `REVERSE`
    fn ba_r1(
        b: &mut SamBuilder,
        name: &[u8],
        seq: &[u8],
        qual: &[u8],
        cigar: &[u32],
        mi: &[u8],
        extra_tags: &[(SamTag, &[u8])],
    ) -> RawRecord {
        b.clear();
        b.ref_id(0)
            .pos(199)
            .mapq(60)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE)
            .mate_ref_id(0)
            .mate_pos(99)
            .read_name(name)
            .cigar_ops(cigar)
            .sequence(seq)
            .qualities(qual);
        b.add_string_tag(SamTag::MI, mi);
        b.add_string_tag(SamTag::RG, b"A");
        for (tag, val) in extra_tags {
            b.add_string_tag(tag, val);
        }
        b.build()
    }

    /// Build a BA-strand R2 (fwd at pos1, mate at pos2).
    /// flags: `PAIRED` | `LAST_SEGMENT` | `MATE_REVERSE`
    fn ba_r2(
        b: &mut SamBuilder,
        name: &[u8],
        seq: &[u8],
        qual: &[u8],
        cigar: &[u32],
        mi: &[u8],
        extra_tags: &[(SamTag, &[u8])],
    ) -> RawRecord {
        b.clear();
        b.ref_id(0)
            .pos(99)
            .mapq(60)
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::MATE_REVERSE)
            .mate_ref_id(0)
            .mate_pos(199)
            .read_name(name)
            .cigar_ops(cigar)
            .sequence(seq)
            .qualities(qual);
        b.add_string_tag(SamTag::MI, mi);
        b.add_string_tag(SamTag::RG, b"A");
        for (tag, val) in extra_tags {
            b.add_string_tag(tag, val);
        }
        b.build()
    }

    /// Port of fgbio test: "not create records from fragments"
    /// Tests that fragment reads (unpaired) are rejected
    #[test]
    fn test_not_create_records_from_fragments() -> Result<()> {
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        // Fragment reads: no PAIRED flag
        let cigar_10m = &[encode_op(0, 10)];
        let mut b = SamBuilder::new();

        let frag_a = {
            b.clear();
            b.ref_id(0)
                .pos(0)
                .mapq(60)
                .flags(0) // unpaired
                .read_name(b"frag1")
                .cigar_ops(cigar_10m)
                .sequence(b"AAAAAAAAAA")
                .qualities(&[30u8; 10]);
            b.add_string_tag(SamTag::MI, b"foo/A");
            b.build()
        };
        let frag_b = {
            b.clear();
            b.ref_id(0)
                .pos(0)
                .mapq(60)
                .flags(0) // unpaired
                .read_name(b"frag2")
                .cigar_ops(cigar_10m)
                .sequence(b"AAAAAAAAAA")
                .qualities(&[30u8; 10]);
            b.add_string_tag(SamTag::MI, b"foo/B");
            b.build()
        };

        let result = caller.consensus_reads(vec![frag_a, frag_b])?;

        // Fragments should be rejected - no consensus output
        assert_eq!(
            result.count, 0,
            "Fragment reads should not produce consensus, got {} reads",
            result.count
        );

        Ok(())
    }

    /// Port of fgbio test: "create a simple double stranded consensus for a pair of A and a pair of B reads"
    /// Tests basic duplex consensus creation from AB and BA read pairs
    #[test]
    fn test_create_simple_double_stranded_consensus() -> Result<()> {
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[20u8; 10];
        let mut b = SamBuilder::new();

        let reads = vec![
            ab_r1(&mut b, b"q1", b"AAAAAAAAAA", quals, cigar_10m, b"foo/A", &[]),
            ab_r2(&mut b, b"q1", b"CCCCCCCCCC", quals, cigar_10m, b"foo/A", &[]),
            ba_r1(&mut b, b"q2", b"CCCCCCCCCC", quals, cigar_10m, b"foo/B", &[]),
            ba_r2(&mut b, b"q2", b"AAAAAAAAAA", quals, cigar_10m, b"foo/B", &[]),
        ];

        let result = caller.consensus_reads(reads)?;

        // Should produce 2 consensus reads (R1 and R2)
        assert_eq!(
            result.count, 2,
            "Should produce 2 duplex consensus reads (R1 and R2), got {}",
            result.count
        );

        Ok(())
    }

    /// A degenerate position on both strands: each strand's R1-side reads observe `A`, `C` and
    /// `G` at offset 0, all at Q0 and kept by `--min-input-base-quality 0` (duplex rejects a Q0
    /// post-UMI rate, so this is the only route). Every observation has a `−∞` correct term, and
    /// each single-strand builder calls the unobserved `T` with a `NaN` error probability.
    ///
    /// Expected values follow fgbio (`origin/main`). `ConsensusCaller.scala:173` maps the `NaN`
    /// to `PhredScore.cap(0)` = Q2, and the single-strand caller is built with
    /// `minConsensusBaseQuality = PhredScore.MinValue` (`DuplexConsensusCaller.scala:142`), so
    /// `rawQual < minConsensusBaseQuality` (`VanillaUmiConsensusCaller.scala:354`) keeps `(T, Q2)`
    /// on both strands. The strands agree, so `duplexConsensus` takes
    /// `PhredScore.cap(aQual + bQual)` = Q4 (`DuplexConsensusCaller.scala:424`), which is not
    /// `MinValue` and is not masked (`:431`). Before `ln_prob_to_phred` mapped `NaN` to Q2, each
    /// strand was called at Q0, masked to `N`, and the duplex base was `(N, Q2)`.
    #[test]
    fn test_degenerate_position_on_both_strands_calls_duplex_t_at_q4() -> Result<()> {
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            0,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        let cigar_10m = &[encode_op(0, 10)];
        let clean_quals = &[20u8; 10];
        let mut degenerate_quals = [20u8; 10];
        degenerate_quals[0] = 0;
        let mut b = SamBuilder::new();

        let mut reads = Vec::new();
        for (i, first_base) in [b'A', b'C', b'G'].into_iter().enumerate() {
            let mut r1_bases = *b"AAAAAAAAAA";
            r1_bases[0] = first_base;
            let ab = format!("ab{i}");
            let ba = format!("ba{i}");
            reads.push(ab_r1(
                &mut b,
                ab.as_bytes(),
                &r1_bases,
                &degenerate_quals,
                cigar_10m,
                b"foo/A",
                &[],
            ));
            reads.push(ab_r2(
                &mut b,
                ab.as_bytes(),
                b"CCCCCCCCCC",
                clean_quals,
                cigar_10m,
                b"foo/A",
                &[],
            ));
            reads.push(ba_r1(
                &mut b,
                ba.as_bytes(),
                b"CCCCCCCCCC",
                clean_quals,
                cigar_10m,
                b"foo/B",
                &[],
            ));
            reads.push(ba_r2(
                &mut b,
                ba.as_bytes(),
                &r1_bases,
                &degenerate_quals,
                cigar_10m,
                b"foo/B",
                &[],
            ));
        }

        let result = caller.consensus_reads(reads)?;
        assert_eq!(result.count, 2);

        let records = ParsedBamRecord::parse_all(&result.data);
        let r1 = records
            .iter()
            .find(|rec| rec.flag & flags::FIRST_SEGMENT != 0)
            .expect("a duplex R1 consensus");
        assert_eq!(
            (r1.bases[0], r1.quals[0]),
            (b'T', 4),
            "bases {:?} quals {:?}",
            r1.bases,
            r1.quals
        );
        Ok(())
    }

    /// Duplex caller (`--min-reads min_reads`) for the mate-CIGAR backfill tests.
    fn backfill_caller(min_reads: Vec<usize>) -> Result<DuplexConsensusCaller> {
        DuplexConsensusCaller::new(
            "consensus".to_string(),
            "A".to_string(),
            min_reads,
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )
    }

    /// Port of fgbio test: "add the mate cigar when not present before consensus calling"
    /// (`VanillaUmiConsensusCallerTest.scala:818`), applied to the duplex caller and extended to
    /// assert the effect of the backfill.
    ///
    /// fgbio's `UmiConsensusCaller.updateMateCigars` (`UmiConsensusCaller.scala:328-343`, called
    /// at `:356`) runs for `CallDuplexConsensusReads` too, filling each read's `MC` from its
    /// mate before any read-through trim. Three AB and three BA read-through pairs (80 bp insert,
    /// 20 bp adapter) must therefore yield 80 bp duplex consensus reads with depths
    /// `aD=3 bD=3 cD=6`, whether or not the input carries `MC`. A pair that already carries `MC`
    /// is used as-is, even when stale (fgumi does not mirror fgbio's overwrite of an existing
    /// `MC`).
    ///
    /// The `forward_reads_missing_mc` case drops `MC` from every forward-strand read (AB-R1 and
    /// BA-R2), which together form the duplex R1. Dropping it from only one of them would not
    /// test the backfill: the duplex is trimmed to the shorter single-strand consensus, so the
    /// trimmed partner would mask the untrimmed one.
    #[rstest]
    #[case::both_mc_present(McTags::Both, false)]
    #[case::neither_mc_backfilled(McTags::Neither, false)]
    #[case::forward_reads_missing_mc_backfilled(McTags::ForwardMissing, false)]
    #[case::stale_mc_is_used_not_overwritten(McTags::StaleBoth, true)]
    fn test_duplex_mate_cigar_backfilled_before_consensus_trims_read_through(
        #[case] mc: McTags,
        #[case] r1_keeps_adapter: bool,
    ) -> Result<()> {
        let mut reads = Vec::new();
        for i in 0..3 {
            let (r1, r2) = read_through_pair(format!("ab{i}").as_bytes(), b"1/A", mc, true);
            reads.push(r1);
            reads.push(r2);
        }
        for i in 0..3 {
            let (r1, r2) = read_through_pair(format!("ba{i}").as_bytes(), b"1/B", mc, false);
            reads.push(r1);
            reads.push(r2);
        }

        let mut caller = backfill_caller(vec![1])?;
        let output = caller.consensus_reads(reads)?;

        assert_eq!(output.count, 2, "one duplex consensus read per end");
        let consensus = ParsedBamRecord::parse_all(&output.data);
        let r1 = consensus.iter().find(|r| r.flag & flags::FIRST_SEGMENT != 0).expect("R1");
        let r2 = consensus.iter().find(|r| r.flag & flags::LAST_SEGMENT != 0).expect("R2");

        // R1 combines the forward reads (AB-R1 + BA-R2): the adapter is their 3' end. R2 combines
        // the reverse reads and is emitted in sequencing orientation, so the insert appears
        // reverse-complemented. With the stale `100M` mate CIGAR the forward reads see a mate that
        // ends 20 bp past the insert and keep their adapter (as fgbio does), while the reverse
        // reads' clip depends only on the mate start and is unaffected.
        let mut expected_r1 = READ_THROUGH_INSERT.to_vec();
        if r1_keeps_adapter {
            expected_r1.extend_from_slice(READ_THROUGH_ADAPTER);
        }
        assert_eq!(
            String::from_utf8(r1.bases.clone())?,
            String::from_utf8(expected_r1)?,
            "R1 duplex consensus bases"
        );
        assert_eq!(
            String::from_utf8(r2.bases.clone())?,
            String::from_utf8(fgumi_dna::dna::reverse_complement(READ_THROUGH_INSERT))?,
            "R2 duplex consensus bases"
        );
        for r in [r1, r2] {
            assert_eq!(r.get_int_tag(SamTag::AD), Some(3));
            assert_eq!(r.get_int_tag(SamTag::BD), Some(3));
            assert_eq!(r.get_int_tag(SamTag::CD), Some(6));
        }
        Ok(())
    }

    /// Port of the fgbio behavior at `UmiConsensusCaller.scala:328-343` (`updateMateCigars`)
    /// exercised by `VanillaUmiConsensusCallerTest.scala:818`, for the duplex caller: a read with
    /// no `MC` whose mate is not in the group cannot have its mate CIGAR backfilled. fgbio throws
    /// (a `MatchError`); fgumi must stop with an error that names the read.
    #[test]
    fn test_duplex_missing_mate_without_mc_errors_naming_the_read() -> Result<()> {
        let mut reads = Vec::new();
        let (orphan_r1, _orphan_r2) =
            read_through_pair(b"ab_orphan", b"1/A", McTags::Neither, true);
        reads.push(orphan_r1);
        let (ba_r1, ba_r2) = read_through_pair(b"ba0", b"1/B", McTags::Neither, false);
        reads.push(ba_r1);
        reads.push(ba_r2);

        let mut caller = backfill_caller(vec![1])?;
        let err = caller
            .consensus_reads(reads)
            .err()
            .expect("a read lacking MC whose mate is absent must be an error");

        assert_eq!(
            format!("{err:#}"),
            "Mate cigar (MC SAM tag) needed for read 'ab_orphan': the read has no MC tag and \
             its primary mate is not in the same group. Add MC tags (e.g. with fgumi zipper or \
             samtools fixmate), or keep both reads of each template in the same group."
        );
        Ok(())
    }

    /// A read lacking `MC` whose mate is missing fails the run only in a group that passes the
    /// duplex whole-group rejections. Here the AB R1 lacks `MC` and its R2 is absent, but the
    /// group is rejected first, so it is counted as rejected rather than failing the run:
    /// - `potential_collision`: the BA template is on the AB orientation (its R1 forward), so the
    ///   duplex R1 holds both a forward and a reverse read;
    /// - `too_few_reads`: `--min-reads 2` needs two R1s on each strand, and each strand has one.
    #[rstest]
    #[case::potential_collision(vec![1], true, RejectionReason::PotentialCollision)]
    #[case::too_few_reads(vec![2], false, RejectionReason::InsufficientReads)]
    fn test_duplex_missing_mate_is_not_an_error_in_a_rejected_group(
        #[case] min_reads: Vec<usize>,
        #[case] ba_r1_forward: bool,
        #[case] expected_reason: RejectionReason,
    ) -> Result<()> {
        let (orphan_r1, _) = read_through_pair(b"ab_orphan", b"1/A", McTags::Neither, true);
        let (ba_r1, ba_r2) = read_through_pair(b"ba0", b"1/B", McTags::Neither, ba_r1_forward);

        let mut caller = backfill_caller(min_reads)?;
        let output = caller.consensus_reads(vec![orphan_r1, ba_r1, ba_r2])?;

        assert_eq!(output.count, 0);
        let rejections: Vec<(RejectionReason, usize)> =
            caller.stats.rejection_reasons.iter().map(|(reason, n)| (*reason, *n)).collect();
        assert_eq!(rejections, vec![(expected_reason, 3)]);
        Ok(())
    }

    /// Builds one duplex molecule, optionally seeded with minority-alignment templates.
    ///
    /// Each strand gets `majority_templates` templates carrying `10M`. When `gapped_a` (or
    /// `gapped_b`) is set, that strand also gets one `4M1D6M` template named `minority_a`
    /// (`minority_b`): same query length, different alignment pattern. Both halves of such a
    /// template land in the minority of their combined alignment group — R1 among
    /// AB-R1 + BA-R2, R2 among AB-R2 + BA-R1 — so the single-strand layer drops both while
    /// the majority reads go on to consense.
    fn duplex_molecule(
        majority_templates: usize,
        gapped_a: bool,
        gapped_b: bool,
    ) -> Vec<RawRecord> {
        let cigar_10m = &[encode_op(0, 10)];
        let cigar_gapped = &[encode_op(0, 4), encode_op(2, 1), encode_op(0, 6)];
        let quals = &[20u8; 10];
        let mut b = SamBuilder::new();

        let mut reads = Vec::new();
        for i in 0..majority_templates {
            let ab = format!("ab{i}");
            let ba = format!("ba{i}");
            reads.push(ab_r1(
                &mut b,
                ab.as_bytes(),
                b"AAAAAAAAAA",
                quals,
                cigar_10m,
                b"foo/A",
                &[],
            ));
            reads.push(ab_r2(
                &mut b,
                ab.as_bytes(),
                b"CCCCCCCCCC",
                quals,
                cigar_10m,
                b"foo/A",
                &[],
            ));
            reads.push(ba_r1(
                &mut b,
                ba.as_bytes(),
                b"CCCCCCCCCC",
                quals,
                cigar_10m,
                b"foo/B",
                &[],
            ));
            reads.push(ba_r2(
                &mut b,
                ba.as_bytes(),
                b"AAAAAAAAAA",
                quals,
                cigar_10m,
                b"foo/B",
                &[],
            ));
        }
        if gapped_a {
            let n = b"minority_a";
            reads.push(ab_r1(&mut b, n, b"AAAAAAAAAA", quals, cigar_gapped, b"foo/A", &[]));
            reads.push(ab_r2(&mut b, n, b"CCCCCCCCCC", quals, cigar_gapped, b"foo/A", &[]));
        }
        if gapped_b {
            let n = b"minority_b";
            reads.push(ba_r1(&mut b, n, b"CCCCCCCCCC", quals, cigar_gapped, b"foo/B", &[]));
            reads.push(ba_r2(&mut b, n, b"AAAAAAAAAA", quals, cigar_gapped, b"foo/B", &[]));
        }
        reads
    }

    /// Builds one molecule whose pooled AB-R1 and BA-R2 reads split between a full-length match
    /// (named `ref_*`) and a 1-base insertion after the fifth base (named `ins_*`). AB reads are
    /// `ab_len` bases long and BA reads `ba_len`, so the two alignments are `{len}M` and
    /// `5M1I{len - 6}M` on each strand.
    fn split_molecule(
        ab_len: usize,
        ba_len: usize,
        ab_ref: usize,
        ab_ins: usize,
        ba_ref: usize,
        ba_ins: usize,
    ) -> Vec<RawRecord> {
        let ref_cigar = |len: usize| vec![encode_op(0, len)];
        let ins_cigar = |len: usize| vec![encode_op(0, 5), encode_op(1, 1), encode_op(0, len - 6)];
        let mut b = SamBuilder::new();
        let mut reads = Vec::new();

        let (ab_a, ab_c, ab_q) = (vec![b'A'; ab_len], vec![b'C'; ab_len], vec![30u8; ab_len]);
        let mut ab = |b: &mut SamBuilder, name: String, cigar: &[u32]| {
            reads.push(ab_r1(b, name.as_bytes(), &ab_a, &ab_q, cigar, b"foo/A", &[]));
            reads.push(ab_r2(b, name.as_bytes(), &ab_c, &ab_q, &ref_cigar(ab_len), b"foo/A", &[]));
        };
        (0..ab_ref).for_each(|i| ab(&mut b, format!("ref_ab{i}"), &ref_cigar(ab_len)));
        (0..ab_ins).for_each(|i| ab(&mut b, format!("ins_ab{i}"), &ins_cigar(ab_len)));

        let (ba_a, ba_c, ba_q) = (vec![b'A'; ba_len], vec![b'C'; ba_len], vec![30u8; ba_len]);
        let mut ba = |b: &mut SamBuilder, name: String, cigar: &[u32]| {
            reads.push(ba_r1(b, name.as_bytes(), &ba_c, &ba_q, &ref_cigar(ba_len), b"foo/B", &[]));
            reads.push(ba_r2(b, name.as_bytes(), &ba_a, &ba_q, cigar, b"foo/B", &[]));
        };
        (0..ba_ref).for_each(|i| ba(&mut b, format!("ref_ba{i}"), &ref_cigar(ba_len)));
        (0..ba_ins).for_each(|i| ba(&mut b, format!("ins_ba{i}"), &ins_cigar(ba_len)));
        reads
    }

    /// Pins the duplex alignment-group ordering for full pairs: the larger group wins; on a size tie
    /// the group with more reads on its weaker strand wins; on a further tie the smaller CIGAR wins.
    /// (A size tie goes first to the group with fewer half-mapped reads, of which there are none
    /// here.)
    ///
    /// Each case gives the AB and BA read lengths, then the `(ref, ins)` read counts on AB and on BA.
    ///
    /// Every case keeps one alignment and rejects all `rejected` AB-R1/BA-R2 reads of the other,
    /// whose names start with `rejected_prefix`. The CIGAR comparison is element by element, so
    /// `5M1I4M` is smaller than `10M`.
    ///
    /// `mixed_read_lengths` uses longer BA reads, which the descending-length sort moves ahead of
    /// the AB reads, so each read's strand must be looked up by its own index, not its position in
    /// sorted order.
    #[rstest]
    // `10M` (6 AB + 4 BA) over `5M1I4M` (9 AB + 1 BA).
    #[case::reference_on_both_strands((10, 10), (6, 9), (4, 1), 10, b"ins_")]
    // `5M1I4M` (5 AB + 5 BA) over `10M` (9 AB + 1 BA).
    #[case::indel_on_both_strands((10, 10), (9, 5), (1, 5), 10, b"ref_")]
    // `5M1I4M`/`5M1I6M` (5 AB + 5 BA) over `10M`/`12M` (9 AB + 1 BA).
    #[case::mixed_read_lengths((10, 12), (9, 5), (1, 5), 10, b"ref_")]
    // Sizes and weaker strands tie (5 AB + 5 BA each): the smaller CIGAR, `5M1I4M`, wins.
    #[case::strand_tie_falls_back_to_smaller_cigar((10, 10), (5, 5), (5, 5), 10, b"ref_")]
    // Size outranks strand support: `5M1I4M` (10 AB + 1 BA) over `10M` (6 AB + 4 BA).
    #[case::larger_group_wins_despite_weaker_strand((10, 10), (6, 10), (4, 1), 10, b"ref_")]
    fn test_alignment_group_selection(
        #[case] (ab_len, ba_len): (usize, usize),
        #[case] (ab_ref, ab_ins): (usize, usize),
        #[case] (ba_ref, ba_ins): (usize, usize),
        #[case] rejected: usize,
        #[case] rejected_prefix: &[u8],
    ) -> Result<()> {
        let mut caller = rejection_accounting_caller(vec![1], true)?;
        let reads = split_molecule(ab_len, ba_len, ab_ref, ab_ins, ba_ref, ba_ins);
        let result = caller.consensus_reads(reads)?;
        assert_eq!(result.count, 2);
        assert_eq!(caller.rejected_reads.len(), rejected);
        for record in &caller.rejected_reads {
            assert!(fgumi_raw_bam::read_name(record).starts_with(rejected_prefix));
        }
        Ok(())
    }

    /// Builds a duplex caller for the #757 fixtures above.
    fn rejection_accounting_caller(
        min_reads: Vec<usize>,
        track_rejects: bool,
    ) -> Result<DuplexConsensusCaller> {
        DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            min_reads,
            10,
            false,
            false,
            None,
            None,
            track_rejects,
            45,
            40,
        )
    }

    /// #757: single-strand rejections inside a surviving molecule must reach `statistics()`.
    ///
    /// The single-strand caller keeps its own [`ConsensusCallingStats`], and the duplex caller
    /// returned only its own. A read the single-strand layer dropped from a molecule that still
    /// produced a duplex consensus was therefore counted nowhere, so `raw_reads_rejected`
    /// under-reported and `--stats` could not reconcile with `--rejects`.
    ///
    /// Also pins that the merge adds only rejections: `total_reads` and `consensus_reads` must
    /// stay at the duplex layer's own values, because the single-strand caller's input and
    /// consensus counters are untouched on this path and folding them in would double-count.
    #[test]
    fn test_single_strand_rejections_reach_the_duplex_statistics() -> Result<()> {
        let mut caller = rejection_accounting_caller(vec![1], true)?;

        let reads = duplex_molecule(3, true, false);
        let input_count = reads.len();
        // The `--rejects` contract is byte-for-byte preservation, so keep the input bytes to
        // compare against rather than checking read names: a reject path that re-serialized
        // the record or dropped a tag would satisfy a name-and-count assertion.
        let expected_rejects: Vec<Vec<u8>> = reads
            .iter()
            .filter(|record| fgumi_raw_bam::read_name(record) == b"minority_a")
            .map(|record| record.to_vec())
            .collect();
        assert_eq!(expected_rejects.len(), 2, "the minority template contributes two records");
        let result = caller.consensus_reads(reads)?;

        assert_eq!(result.count, 2, "the majority-alignment reads must still emit a duplex pair");

        let stats = caller.statistics();
        assert_eq!(
            stats.rejection_reasons.get(&RejectionReason::MinorityAlignment).copied().unwrap_or(0),
            2,
            "both halves of the minority template must be counted as minority-alignment"
        );
        assert_eq!(stats.filtered_reads, 2, "raw_reads_rejected must count the two dropped reads");
        assert_eq!(
            stats.total_reads, input_count,
            "merging the single-strand counters must not inflate the input count"
        );
        assert_eq!(
            stats.consensus_reads, 2,
            "merging the single-strand counters must not inflate the consensus count"
        );

        assert_eq!(
            caller.rejected_reads, expected_rejects,
            "the rejects buffer must hold exactly the minority template's two records, \
             byte-for-byte and in input order"
        );
        assert_eq!(
            caller.rejected_reads.len(),
            stats.filtered_reads,
            "the rejects buffer must reconcile with raw_reads_rejected"
        );
        Ok(())
    }

    /// #792: reads that trim to zero length must reach both `--stats` and `--rejects`.
    ///
    /// The duplex path built its X/Y `SourceRead` vectors with `filter_map`, silently discarding
    /// every `None` return from `create_source_read` with no accounting, so those reads reached
    /// neither output. This mirrors fgbio, whose base `toSourceRead` rejects a read that trims to
    /// zero as `ZeroPostAfterTrimming` on the duplex caller's own rejects writer and counter
    /// (`UmiConsensusCaller.scala:310-313`, reached from `DuplexConsensusCaller.scala:321-322`) —
    /// one layer, both outputs. fgumi's vanilla path already counts these as
    /// `ZeroLengthAfterTrimming` and writes them; the duplex path must match.
    ///
    /// The fixture is a surviving molecule — three clean templates per strand emit a duplex pair —
    /// plus one extra `/A` template whose two reads are entirely below the minimum input base
    /// quality, so with quality trimming enabled they trim to zero length (fgbio's genuine
    /// `ZeroPostAfterTrimming` condition). Pins the reason count, that the fold does not inflate
    /// `total_reads`/`consensus_reads`, and that the two raw records reach the rejects buffer
    /// byte-for-byte in input order.
    #[test]
    fn test_zero_length_after_trimming_reads_reach_stats_and_rejects() -> Result<()> {
        // Quality trimming enabled (6th arg), so an all-low-quality read trims to zero length.
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            10, // min_input_base_quality
            false,
            true, // trim
            None,
            None,
            true, // track_rejects
            45,
            40,
        )?;

        let mut reads = duplex_molecule(3, false, false);
        // One extra `/A` template whose bases are all below the minimum input base quality (10),
        // so quality trimming drops the whole read and `create_source_read` returns `None`.
        let mut b = SamBuilder::new();
        let cigar_10m = &[encode_op(0, 10)];
        let low_quals = &[2u8; 10];
        let dropped = vec![
            ab_r1(&mut b, b"trimmed", b"AAAAAAAAAA", low_quals, cigar_10m, b"foo/A", &[]),
            ab_r2(&mut b, b"trimmed", b"CCCCCCCCCC", low_quals, cigar_10m, b"foo/A", &[]),
        ];
        // The `--rejects` contract is byte-for-byte preservation, so compare against the input
        // bytes rather than read names.
        let expected_rejects: Vec<Vec<u8>> = dropped.iter().map(|record| record.to_vec()).collect();
        reads.extend(dropped);
        let input_count = reads.len();

        let result = caller.consensus_reads(reads)?;
        assert_eq!(result.count, 2, "the three clean templates must still emit a duplex pair");

        let stats = caller.statistics();
        assert_eq!(
            stats
                .rejection_reasons
                .get(&RejectionReason::ZeroLengthAfterTrimming)
                .copied()
                .unwrap_or(0),
            2,
            "both trimmed reads must be counted as zero-length-after-trimming",
        );
        assert_eq!(stats.filtered_reads, 2, "raw_reads_rejected must count the two dropped reads");
        assert_eq!(
            stats.total_reads, input_count,
            "folding the zero-length rejections must not inflate the input count",
        );
        assert_eq!(
            stats.consensus_reads, 2,
            "folding the zero-length rejections must not inflate the consensus count",
        );

        assert_eq!(
            caller.rejected_reads, expected_rejects,
            "the rejects buffer must hold exactly the two trimmed records, \
             byte-for-byte and in input order",
        );
        assert_eq!(
            caller.rejected_reads.len(),
            stats.filtered_reads,
            "the rejects buffer must reconcile with raw_reads_rejected",
        );
        Ok(())
    }

    /// #757/#791: a whole-group rejection downstream of the single-strand filter must split its
    /// reasons the way fgbio does — first-writer-wins.
    ///
    /// Every raw input record is still rejected exactly once, and the rejects buffer still holds
    /// all of them (the #757 no-double-count invariant). But the reads the single-strand layer
    /// already rejected keep *their* reason (`MinorityAlignment`); only the survivors are
    /// attributed to the duplex layer's whole-group reason. fgbio's `rejectRecords` is
    /// first-writer-wins (`recs.filterNot(_.contains(RejectReasonTag))`), so a record already
    /// tagged `MinorityAlignment` in `filterToMostCommonAlignment` keeps it and the whole-group
    /// reason lands only on the rest (`DuplexConsensusCaller.scala:359-362`).
    ///
    /// `min_reads = 4` is met before single-strand filtering (four templates per strand) and
    /// missed after it (three survive per strand), which is the only way to reach a whole-group
    /// rejection *downstream* of the single-strand layer. The control run pins that: the same
    /// depth with no minority templates consenses under the same threshold, so the rejection
    /// below is caused by the single-strand drops rather than by the raw depth.
    #[test]
    fn test_whole_group_rejection_preserves_single_strand_reasons() -> Result<()> {
        let mut control = rejection_accounting_caller(vec![4], true)?;
        let control_result = control.consensus_reads(duplex_molecule(4, false, false))?;
        assert_eq!(
            control_result.count, 2,
            "four clean templates per strand must clear min_reads = 4, so the rejection below \
             is downstream of the single-strand filter rather than at the pre-filter check"
        );

        let mut caller = rejection_accounting_caller(vec![4], true)?;
        // Two minority-alignment templates (one per strand) contribute four reads the
        // single-strand filter rejects as MinorityAlignment before the whole-group check.
        let reads = duplex_molecule(3, true, true);
        let input_count = reads.len();
        let minority_reads = 4;

        let result = caller.consensus_reads(reads)?;
        assert_eq!(result.count, 0, "the molecule must fail the post-filter depth threshold");

        let stats = caller.statistics();
        assert_eq!(
            stats.filtered_reads, input_count,
            "a whole-group rejection counts every input record exactly once"
        );
        assert_eq!(
            stats.rejection_reasons.get(&RejectionReason::MinorityAlignment).copied().unwrap_or(0),
            minority_reads,
            "the single-strand-rejected reads must keep their MinorityAlignment reason",
        );
        assert_eq!(
            stats.rejection_reasons.get(&RejectionReason::InsufficientReads).copied().unwrap_or(0),
            input_count - minority_reads,
            "only the survivors of the single-strand filter are attributed to the whole-group reason",
        );
        assert_eq!(
            caller.rejected_reads.len(),
            stats.filtered_reads,
            "the rejects buffer must reconcile with raw_reads_rejected"
        );
        Ok(())
    }

    /// #791 × #792: a whole-group rejection carrying *both* single-strand reasons must split them
    /// all first-writer-wins.
    ///
    /// This pins the composition of the two fixes: the minority-alignment reads (dropped by the
    /// alignment filter) and the zero-length reads (dropped by `create_source_read` under `--trim`)
    /// must each keep their own reason, and only the survivors carry the whole-group reason. Without
    /// #792 the zero-length reads would never reach the sub-caller's stats, so the reattribution
    /// would leave them folded into the whole-group reason — this asserts they do not.
    ///
    /// Fixture: three clean templates per strand, one minority-alignment template per strand
    /// (`MinorityAlignment`), and one `/A` template whose bases are all below the minimum input base
    /// quality so it trims to zero (`ZeroLengthAfterTrimming`). `min_reads = 4` is met before the
    /// single-strand filter and missed after it, so the group is rejected as `InsufficientReads`.
    #[test]
    fn test_whole_group_rejection_splits_all_single_strand_reasons() -> Result<()> {
        // Quality trimming enabled (6th arg) so the all-low-quality template trims to zero length.
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![4],
            10, // min_input_base_quality
            false,
            true, // trim
            None,
            None,
            true, // track_rejects
            45,
            40,
        )?;

        let mut reads = duplex_molecule(3, true, true);
        let minority_reads = 4; // one minority template per strand, two reads each
        // One /A template whose bases are all below the minimum input base quality: trims to zero.
        let mut b = SamBuilder::new();
        let cigar_10m = &[encode_op(0, 10)];
        let low_quals = &[2u8; 10];
        reads.push(ab_r1(&mut b, b"trimmed", b"AAAAAAAAAA", low_quals, cigar_10m, b"foo/A", &[]));
        reads.push(ab_r2(&mut b, b"trimmed", b"CCCCCCCCCC", low_quals, cigar_10m, b"foo/A", &[]));
        let zero_length_reads = 2;
        let input_count = reads.len();

        let result = caller.consensus_reads(reads)?;
        assert_eq!(result.count, 0, "the molecule must fail the post-filter depth threshold");

        let stats = caller.statistics();
        let reason = |r: RejectionReason| stats.rejection_reasons.get(&r).copied().unwrap_or(0);
        assert_eq!(
            reason(RejectionReason::MinorityAlignment),
            minority_reads,
            "the minority-alignment reads must keep their reason",
        );
        assert_eq!(
            reason(RejectionReason::ZeroLengthAfterTrimming),
            zero_length_reads,
            "the zero-length reads must keep their reason, not fold into the whole-group reason",
        );
        assert_eq!(
            reason(RejectionReason::InsufficientReads),
            input_count - minority_reads - zero_length_reads,
            "only the survivors of the single-strand filter carry the whole-group reason",
        );
        assert_eq!(stats.filtered_reads, input_count, "every input read is rejected exactly once");
        assert_eq!(
            caller.rejected_reads.len(),
            stats.filtered_reads,
            "the rejects buffer must reconcile with raw_reads_rejected"
        );
        Ok(())
    }

    /// #757: the counters must not depend on whether `--rejects` was requested.
    ///
    /// The reject payload is empty whenever tracking is off, so "the duplex layer rejected the
    /// whole group" cannot be inferred from an empty payload — inferring it that way would fold
    /// the single-strand delta in on top of the whole-group count on every untracked run, i.e.
    /// exactly the double-count above but visible only without `--rejects`.
    #[test]
    fn test_whole_group_rejection_counts_are_independent_of_rejects_tracking() -> Result<()> {
        let stats_for = |track_rejects: bool| -> Result<ConsensusCallingStats> {
            let mut caller = rejection_accounting_caller(vec![4], track_rejects)?;
            caller.consensus_reads(duplex_molecule(3, true, true))?;
            Ok(caller.statistics())
        };

        let tracked = stats_for(true)?;
        let untracked = stats_for(false)?;
        assert_eq!(
            tracked.filtered_reads, untracked.filtered_reads,
            "rejects tracking must not change the rejected-read count"
        );
        assert_eq!(
            tracked.rejection_reasons, untracked.rejection_reasons,
            "rejects tracking must not change the per-reason breakdown"
        );
        Ok(())
    }

    /// #794: the duplex path must also abort on a read with absent base qualities.
    ///
    /// `create_source_read` is reached through the single-strand caller when building the X/Y
    /// source vectors; the error must propagate out of `consensus_reads` rather than the read being
    /// silently dropped, matching fgbio and the vanilla path.
    #[test]
    fn test_absent_base_qualities_abort_duplex_consensus() -> Result<()> {
        let mut caller = rejection_accounting_caller(vec![1], true)?;

        let mut reads = duplex_molecule(2, false, false);
        // One extra /A read with absent qualities (0xFF per base), which create_source_read rejects.
        let mut b = SamBuilder::new();
        let cigar_10m = &[encode_op(0, 10)];
        let absent = &[0xFFu8; 10];
        reads.push(ab_r1(&mut b, b"absent", b"AAAAAAAAAA", absent, cigar_10m, b"foo/A", &[]));
        reads.push(ab_r2(&mut b, b"absent", b"CCCCCCCCCC", absent, cigar_10m, b"foo/A", &[]));

        let result = caller.consensus_reads(reads);
        assert!(
            result.is_err(),
            "a read with absent base qualities must abort the duplex path, not be silently dropped"
        );
        Ok(())
    }

    /// R2-UCC-01: a single MI group with *mixed* family composition — paired AB/BA
    /// reads plus stray unpaired fragments carrying the same MI. fgbio partitions
    /// the fragments out (`partition(_.paired)`) and rejects them as `NonPairedReads`
    /// while the paired reads still form a duplex consensus. This exercises the
    /// mixed-family edge case rather than the fragment-only groups the other two
    /// tests cover.
    #[test]
    fn test_consensus_reads_mixed_paired_and_fragments() -> Result<()> {
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[20u8; 10];
        let mut b = SamBuilder::new();

        // Two stray fragments (unpaired) sharing the group's MI base `foo`.
        let frag = |b: &mut SamBuilder, name: &[u8], mi: &[u8]| -> RawRecord {
            b.clear();
            b.ref_id(0)
                .pos(99)
                .mapq(60)
                .flags(0) // unpaired => fragment
                .read_name(name)
                .cigar_ops(cigar_10m)
                .sequence(b"AAAAAAAAAA")
                .qualities(quals);
            b.add_string_tag(SamTag::MI, mi);
            b.build()
        };

        let reads = vec![
            // Paired AB/BA reads that form a duplex consensus.
            ab_r1(&mut b, b"q1", b"AAAAAAAAAA", quals, cigar_10m, b"foo/A", &[]),
            ab_r2(&mut b, b"q1", b"CCCCCCCCCC", quals, cigar_10m, b"foo/A", &[]),
            ba_r1(&mut b, b"q2", b"CCCCCCCCCC", quals, cigar_10m, b"foo/B", &[]),
            ba_r2(&mut b, b"q2", b"AAAAAAAAAA", quals, cigar_10m, b"foo/B", &[]),
            // Stray fragments in the same MI group.
            frag(&mut b, b"frag1", b"foo/A"),
            frag(&mut b, b"frag2", b"foo/B"),
        ];

        let result = caller.consensus_reads(reads)?;

        // The paired reads still produce the R1/R2 duplex consensus...
        assert_eq!(
            result.count, 2,
            "paired reads should still produce 2 duplex consensus reads despite the stray fragments, got {}",
            result.count
        );

        // ...and both fragments are counted under NonPairedReads (via FragmentRead).
        let non_paired = caller
            .stats
            .rejection_reasons
            .get(&RejectionReason::FragmentRead)
            .copied()
            .unwrap_or(0);
        assert_eq!(non_paired, 2, "both stray fragments must be rejected as non-paired");
        assert_eq!(
            RejectionReason::FragmentRead.to_centralized(),
            fgumi_metrics::rejection::RejectionReason::NonPairedReads
        );

        Ok(())
    }

    /// Port of fgbio test: "preserve the cell barcode"
    /// Tests that CB tag is preserved on consensus reads
    #[test]
    fn test_preserve_cell_barcode() -> Result<()> {
        use noodles::sam::alignment::record::data::field::Tag;

        let cb_tag = Tag::from([b'C', b'B']);
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            10,
            false,
            false,
            None,
            Some(cb_tag), // Enable cell barcode tracking
            false,
            45,
            40,
        )?;

        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[20u8; 10];
        let mut b = SamBuilder::new();
        let cb_extra: &[(SamTag, &[u8])] = &[(SamTag::CB, b"ACGT")];

        let reads = vec![
            ab_r1(&mut b, b"q1", b"AAAAAAAAAA", quals, cigar_10m, b"foo/A", cb_extra),
            ab_r2(&mut b, b"q1", b"CCCCCCCCCC", quals, cigar_10m, b"foo/A", cb_extra),
            ba_r1(&mut b, b"q2", b"CCCCCCCCCC", quals, cigar_10m, b"foo/B", cb_extra),
            ba_r2(&mut b, b"q2", b"AAAAAAAAAA", quals, cigar_10m, b"foo/B", cb_extra),
        ];

        let result = caller.consensus_reads(reads)?;

        // Should produce consensus reads with CB tag preserved
        assert_eq!(result.count, 2, "Should produce 2 consensus reads");

        // Check that CB tag is preserved on consensus reads
        let records = ParsedBamRecord::parse_all(&result.data);
        for rec in &records {
            let cb =
                rec.get_string_tag(SamTag::CB).expect("CB tag should be present on consensus read");
            assert_eq!(cb, b"ACGT", "CB tag should be preserved");
        }

        Ok(())
    }

    /// Port of fgbio test: "handle absent UMI (left/right)"
    /// Tests that consensus is generated correctly when one UMI in the pair is absent
    /// (indicated by "-" in the RX tag)
    #[test]
    fn test_handle_absent_umi_right() -> Result<()> {
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[20u8; 10];
        let mut b = SamBuilder::new();
        let rx_a: &[(SamTag, &[u8])] = &[(SamTag::RX, b"ACT-")];
        let rx_b: &[(SamTag, &[u8])] = &[(SamTag::RX, b"-ACT")];

        let reads = vec![
            ab_r1(&mut b, b"q1", b"AAAAAAAAAA", quals, cigar_10m, b"foo/A", rx_a),
            ab_r2(&mut b, b"q1", b"CCCCCCCCCC", quals, cigar_10m, b"foo/A", rx_a),
            ba_r1(&mut b, b"q2", b"CCCCCCCCCC", quals, cigar_10m, b"foo/B", rx_b),
            ba_r2(&mut b, b"q2", b"AAAAAAAAAA", quals, cigar_10m, b"foo/B", rx_b),
        ];

        let result = caller.consensus_reads(reads)?;

        // Should produce 2 consensus reads
        assert_eq!(result.count, 2, "Should produce 2 duplex consensus reads");

        // Check RX tag is inherited from the A family (leftUmi pattern "ACT-")
        let records = ParsedBamRecord::parse_all(&result.data);
        for rec in &records {
            let rx =
                rec.get_string_tag(SamTag::RX).expect("RX tag should be present on consensus read");
            assert_eq!(rx, b"ACT-", "RX tag should be inherited from A family");
        }

        Ok(())
    }

    /// Port of fgbio test: "handle absent UMI (left)"
    /// Tests the reverse case where left UMI is absent in A family
    #[test]
    fn test_handle_absent_umi_left() -> Result<()> {
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[20u8; 10];
        let mut b = SamBuilder::new();
        let rx_a: &[(SamTag, &[u8])] = &[(SamTag::RX, b"-ACT")];
        let rx_b: &[(SamTag, &[u8])] = &[(SamTag::RX, b"ACT-")];

        let reads = vec![
            ab_r1(&mut b, b"q1", b"AAAAAAAAAA", quals, cigar_10m, b"foo/A", rx_a),
            ab_r2(&mut b, b"q1", b"CCCCCCCCCC", quals, cigar_10m, b"foo/A", rx_a),
            ba_r1(&mut b, b"q2", b"CCCCCCCCCC", quals, cigar_10m, b"foo/B", rx_b),
            ba_r2(&mut b, b"q2", b"AAAAAAAAAA", quals, cigar_10m, b"foo/B", rx_b),
        ];

        let result = caller.consensus_reads(reads)?;

        // Should produce 2 consensus reads
        assert_eq!(result.count, 2, "Should produce 2 duplex consensus reads");

        // Check RX tag is inherited from the A family (leftUmi pattern "-ACT")
        let records = ParsedBamRecord::parse_all(&result.data);
        for rec in &records {
            let rx =
                rec.get_string_tag(SamTag::RX).expect("RX tag should be present on consensus read");
            assert_eq!(rx, b"-ACT", "RX tag should be inherited from A family");
        }

        Ok(())
    }

    /// Port of fgbio test: "create consensus with only A reads"
    /// Tests single-strand pipeline when only A-strand reads are present
    /// and minReads=[3,3,0] allows BA=0
    #[test]
    fn test_create_single_strand_consensus_a_only() -> Result<()> {
        // Create caller with minReads=[1,1,0] to allow single-strand consensus
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1, 1, 0], // duplex=1, AB=1, BA=0 (allows single strand)
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[20u8; 10];
        let mut b = SamBuilder::new();

        // Create 3 A-strand pairs (no B-strand)
        let reads: Vec<RawRecord> = (1..=3_u8)
            .flat_map(|i| {
                let name = [b'q', i];
                vec![
                    ab_r1(&mut b, &name, b"AAAAAAAAAA", quals, cigar_10m, b"foo/A", &[]),
                    ab_r2(&mut b, &name, b"CCCCCCCCCC", quals, cigar_10m, b"foo/A", &[]),
                ]
            })
            .collect();

        let result = caller.consensus_reads(reads)?;

        // Should produce 2 consensus reads (R1 and R2) from single strand
        assert_eq!(result.count, 2, "Should produce 2 consensus reads from single A strand");

        // Check per-read tags show 3 AB reads and 0 BA reads
        let records = ParsedBamRecord::parse_all(&result.data);

        for rec in &records {
            let ab_depth = rec.get_int_tag(SamTag::AD).expect("Missing aD tag");
            assert_eq!(ab_depth, 3, "AB depth should be 3");

            // BA depth should be 0 or tag should not exist
            if let Some(ba_depth) = rec.get_int_tag(SamTag::BD) {
                assert_eq!(ba_depth, 0, "BA depth should be 0");
            }
            // If tag doesn't exist, that's also correct for single-strand
        }

        Ok(())
    }

    /// Port of fgbio test: "create consensus with only B reads"
    /// Tests single-strand pipeline when only B-strand reads are present
    #[test]
    fn test_create_single_strand_consensus_b_only() -> Result<()> {
        // Create caller with minReads=[1,1,0] to allow single-strand consensus
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1, 1, 0], // duplex=1, AB=1, BA=0 (allows single strand)
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[20u8; 10];
        let mut b = SamBuilder::new();

        // Create 3 B-strand pairs (no A-strand)
        let reads: Vec<RawRecord> = (1..=3_u8)
            .flat_map(|i| {
                let name = [b'q', i];
                vec![
                    ba_r1(&mut b, &name, b"CCCCCCCCCC", quals, cigar_10m, b"foo/B", &[]),
                    ba_r2(&mut b, &name, b"AAAAAAAAAA", quals, cigar_10m, b"foo/B", &[]),
                ]
            })
            .collect();

        let result = caller.consensus_reads(reads)?;

        // Should produce 2 consensus reads (R1 and R2) from single strand
        assert_eq!(result.count, 2, "Should produce 2 consensus reads from single B strand");

        // Check per-read tags - for B-only, fgbio swaps AB/BA so AB has the data
        let records = ParsedBamRecord::parse_all(&result.data);

        for rec in &records {
            // After swap, AB should have the depth
            if let Some(ab_depth) = rec.get_int_tag(SamTag::AD) {
                assert_eq!(ab_depth, 3, "AB depth should be 3 after swap");
            }
        }

        Ok(())
    }

    /// Port of fgbio test: "not create consensus with only A or B reads when minReads doesn't allow it"
    /// Tests that single-strand reads are rejected when BA min > 0
    #[test]
    fn test_reject_single_strand_when_min_reads_requires_both() -> Result<()> {
        // Create caller with minReads=[1,1,1] which requires both strands
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1, 1, 1], // All must have at least 1 read
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[20u8; 10];
        let mut b = SamBuilder::new();

        // Create 3 A-strand pairs only (no B-strand)
        let reads: Vec<RawRecord> = (1..=3_u8)
            .flat_map(|i| {
                let name = [b'q', i];
                vec![
                    ab_r1(&mut b, &name, b"AAAAAAAAAA", quals, cigar_10m, b"foo/A", &[]),
                    ab_r2(&mut b, &name, b"CCCCCCCCCC", quals, cigar_10m, b"foo/A", &[]),
                ]
            })
            .collect();

        let result = caller.consensus_reads(reads)?;

        // Should produce empty result since BA=0 doesn't meet minReads[2]=1
        assert_eq!(
            result.count, 0,
            "Should not produce consensus when single strand doesn't meet min_reads"
        );

        Ok(())
    }

    /// Port of fgbio test: "support the --min-reads option as a hard filter after alignment filtering"
    /// Tests that min-reads filtering applies after CIGAR-based alignment filtering
    #[test]
    fn test_min_reads_hard_filter_after_alignment_filtering() -> Result<()> {
        // Setup: 3 AB pairs, 2 BA pairs = 5 total reads
        // minReads=3 requires 3 reads, minReads=2 requires 2 reads
        let mut caller_3 = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![3],
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        let mut caller_2 = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![2],
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[20u8; 10];
        let mut b = SamBuilder::new();

        // Build 3 AB pairs + 2 BA pairs
        let mut reads: Vec<RawRecord> = Vec::new();
        for i in 1..=3_u8 {
            let name = [b'a', b'b', i];
            reads.push(ab_r1(&mut b, &name, b"AAAAAAAAAA", quals, cigar_10m, b"foo/A", &[]));
            reads.push(ab_r2(&mut b, &name, b"CCCCCCCCCC", quals, cigar_10m, b"foo/A", &[]));
        }
        for i in 4..=5_u8 {
            let name = [b'b', b'a', i];
            reads.push(ba_r1(&mut b, &name, b"CCCCCCCCCC", quals, cigar_10m, b"foo/B", &[]));
            reads.push(ba_r2(&mut b, &name, b"AAAAAAAAAA", quals, cigar_10m, b"foo/B", &[]));
        }

        // With minReads=3: should fail (BA only has 2 reads)
        let result_3 = caller_3.consensus_reads(reads.clone())?;
        assert_eq!(result_3.count, 0, "minReads=3 should fail with only 2 BA reads");

        // With minReads=2: should pass
        let result_2 = caller_2.consensus_reads(reads.clone())?;
        assert_eq!(result_2.count, 2, "minReads=2 should produce 2 consensus reads");

        // Now add a BA read with different CIGAR (will be filtered out)
        let cigar_dissimilar = &[encode_op(0, 5), encode_op(2, 1), encode_op(0, 5)]; // 5M1D5M
        let dissimilar = vec![
            ba_r1(&mut b, b"ba6", b"CCCCCCCCCC", quals, cigar_dissimilar, b"foo/B", &[]),
            ba_r2(&mut b, b"ba6", b"AAAAAAAAAA", quals, cigar_10m, b"foo/B", &[]),
        ];

        let mut reads_with_dissimilar = reads.clone();
        reads_with_dissimilar.extend(dissimilar);

        // Create fresh callers for the extended test
        let mut caller_3_new = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![3],
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        // With dissimilar read (filtered): still only 2 BA reads pass filtering
        // minReads=3 should still fail
        let result_dissimilar = caller_3_new.consensus_reads(reads_with_dissimilar)?;
        assert_eq!(
            result_dissimilar.count, 0,
            "minReads=3 should still fail when dissimilar read is filtered out"
        );

        Ok(())
    }

    /// Port of fgbio test: "swap AB and BA when AB has zero depth"
    /// Tests that when AB consensus has zero depth, it gets swapped with BA
    #[test]
    fn test_swap_ab_ba_when_ab_has_zero_depth() -> Result<()> {
        // Create SS consensuses where AB has zero depth
        let ss_ab_zero = create_ss_consensus(b"NNN", &[2, 2, 2], 0, 0, 0.0);
        let ss_ba = create_ss_consensus(b"AAA", &[30, 30, 30], 3, 3, 0.0);

        // Call duplex consensus - should swap AB and BA
        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_ab_zero.clone(),
            ss_ba.clone(),
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // After swap, result should have the BA data as AB
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();

        // Because AB has zero depth, fgbio swaps them, so output should be from BA
        // But since both are provided and AB has zeros, fgbio outputs N (NoCall)
        // This test verifies the behavior matches fgbio
        assert_eq!(seq, b"NNN", "When AB has zero depth, output should be N");

        Ok(())
    }

    /// Port of fgbio test: "swap BA and AB when BA has zero depth"
    /// Tests the reverse case where BA has zero depth
    #[test]
    fn test_swap_ba_ab_when_ba_has_zero_depth() -> Result<()> {
        // Create SS consensuses where BA has zero depth
        let ss_ab = create_ss_consensus(b"AAA", &[30, 30, 30], 3, 3, 0.0);
        let ss_ba_zero = create_ss_consensus(b"NNN", &[2, 2, 2], 0, 0, 0.0);

        // Call duplex consensus
        let duplex = DuplexConsensusCaller::call_duplex_from_ss_pair(
            ss_ab,
            ss_ba_zero,
            false,
            &[],
            &[],
            &create_test_ss_caller(),
            true, // R1 duplex (first of pair)
        )?
        .expect("Should produce duplex consensus");

        // BA has zero depth, so output should be N
        let seq: Vec<u8> = duplex.sequence().as_ref().to_vec();
        assert_eq!(seq, b"NNN", "When BA has zero depth, output should be N");

        Ok(())
    }

    // DUPLEX3-04 root cause (removed real-data test `test_mi5252_real_data`).
    //
    // The removed test read a committed real-data BAM
    // (`.../debug/test_mi5252_only.bam`, no longer present) through the stale
    // `noodles::bam::Reader` API (the "bam::Reader issue" it was commented out for) and asserted
    // that fgumi's R1 consensus base at position 111 equalled fgbio's `C`, documenting that fgumi
    // instead emitted `N`. It was removed rather than re-enabled because it (a) violates the
    // "generate test data programmatically, do not commit BAM fixtures" convention, (b) depended
    // on an external absolute path that no longer exists, and (c) used an obsolete reader API.
    //
    // Investigation outcome: the `C`-vs-`N` divergence is a near-tie floating-point ordering
    // artifact, NOT a consensus bug, so the consensus logic is deliberately left unchanged.
    //   * fgumi's tie rule is faithful to fgbio's: a base is a no-call (`N`) when a competing
    //     likelihood is within one machine epsilon of the maximum. fgumi uses
    //     `abs_diff_eq!(ll, max, epsilon = f64::EPSILON)` (`base_builder.rs::call`); fgbio uses
    //     `MathUtil.maxWithIndex(requireUniqueMaximum = true, epsilon = 1/2^52)` from
    //     `ConsensusCaller.call`. Both epsilons are 2^-52 and both treat a strictly-greater value
    //     as clearing the tie, so the semantics (including their order-sensitivity) match.
    //   * At position 111 the two contending bases' likelihoods are equal to within ~epsilon.
    //     Whether one wins uniquely (`C`) or is flagged a within-epsilon tie (`N`) depends on the
    //     ORDER in which the per-base likelihoods are accumulated. fgumi accumulates with
    //     SIMD-vectorized Kahan summation (`base_builder.rs`) over reads ordered by its port of
    //     fgbio's `filterToMostCommonAlignment` (`filter_by_alignment` ->
    //     `select_most_common_alignment_group`); fgbio accumulates with scalar Kahan summation
    //     over its own ordering. The two orderings differ in the last ULP, which is enough to
    //     flip a unique max into a tie at this locus.
    //   * This is not a correctness contract: fgbio PR #1120 (Kahan summation, shipped in fgbio
    //     >= 3.1.1 and therefore in the pinned fgbio 4.1.0 this divergence was compared against in
    //     a one-time manual investigation — NOT an automated/CI-enforced baseline) exists
    //     precisely because these near-ties are numerically unstable. fgumi's `N` (no-call at a genuine tie) is the conservative,
    //     defensible outcome. Changing SIMD summation order, the epsilon, or the read ordering to
    //     match fgbio at this one locus would be a speculative edit to shared consensus scoring
    //     that risks the ~84 unit tests pinning exact fgbio numbers elsewhere.
    //
    // Live synthetic coverage of the identical near-tie ordering mechanism is
    // `test_tie_breaking_for_simplex_consensus` below.
    #[test]
    fn test_tie_breaking_for_simplex_consensus() -> Result<()> {
        use fgumi_raw_bam::SamBuilder;

        // Near-tie base-calling scenario: 8 BA read pairs, 4 with 'A' and 4 with 'C' at
        // position 5, all at equal quality. The two bases' likelihoods are equal to within
        // machine epsilon, so the outcome is decided by floating-point accumulation ORDER
        // (see the DUPLEX3-04 note above). With reads ordered by descending length (matching
        // fgbio's `filterToMostCommonAlignment` behavior) fgumi's Kahan-summed likelihood for
        // 'A' ends up strictly (by > epsilon) above 'C', so 'A' wins uniquely rather than
        // no-calling. This pins fgumi's deterministic resolution of the near-tie.

        // Quality array for 10 bases, all quality 38
        let quals = vec![38u8; 10];
        // CIGAR for 10bp: 10M encoded as BAM u32 = (10 << 4) | op_code_for_M(0)
        let cigar_10m: &[u32] = &[10u32 << 4];

        // Build a mapped FR pair using SamBuilder.
        //
        // Flag constants (BAM spec):
        //   R1 of BA pair (R1=Plus/fwd, R2=Minus/rev):
        //     PAIRED(0x1) | FIRST_SEGMENT(0x40) | MATE_REVERSE(0x20) = 0x61
        //   R2 of BA pair:
        //     PAIRED(0x1) | LAST_SEGMENT(0x80) | REVERSE(0x10)       = 0x91
        //   R1 of AB pair (R1=Minus/rev, R2=Plus/fwd):
        //     PAIRED(0x1) | FIRST_SEGMENT(0x40) | REVERSE(0x10)      = 0x51
        //   R2 of AB pair:
        //     PAIRED(0x1) | LAST_SEGMENT(0x80) | MATE_REVERSE(0x20)  = 0xa1
        //
        // Positions are 0-based in BAM (start1=100 → pos=99, start2=200 → pos=199).
        let mut b = SamBuilder::new();

        /// Build one BA-strand read pair and append both records to `out`.
        fn ba_pair(
            b: &mut SamBuilder,
            name: &[u8],
            bases1: &[u8],
            bases2: &[u8],
            quals: &[u8],
            cigar: &[u32],
            out: &mut Vec<RawRecord>,
        ) {
            // R1: forward at pos 99, mate at pos 199
            b.clear();
            b.ref_id(0)
                .pos(99)
                .mapq(60)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .mate_ref_id(0)
                .mate_pos(199)
                .read_name(name)
                .cigar_ops(cigar)
                .sequence(bases1)
                .qualities(quals);
            b.add_string_tag(SamTag::RG, b"A");
            b.add_string_tag(SamTag::MI, b"test/B");
            out.push(b.build());

            // R2: reverse at pos 199, mate at pos 99
            b.clear();
            b.ref_id(0)
                .pos(199)
                .mapq(60)
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
                .mate_ref_id(0)
                .mate_pos(99)
                .read_name(name)
                .cigar_ops(cigar)
                .sequence(bases2)
                .qualities(quals);
            b.add_string_tag(SamTag::RG, b"A");
            b.add_string_tag(SamTag::MI, b"test/B");
            out.push(b.build());
        }

        let mut raw_records: Vec<RawRecord> = Vec::new();

        // 8 BA read pairs (strand B): 4 with 'A' at position 5, 4 with 'C' at position 5
        ba_pair(&mut b, b"ba1", b"AAAAACAAAA", b"TTTTTTTTTT", &quals, cigar_10m, &mut raw_records);
        ba_pair(&mut b, b"ba2", b"AAAAAAAAAA", b"TTTTTTTTTT", &quals, cigar_10m, &mut raw_records);
        ba_pair(&mut b, b"ba3", b"AAAAACAAAA", b"TTTTTTTTTT", &quals, cigar_10m, &mut raw_records);
        ba_pair(&mut b, b"ba4", b"AAAAAAAAAA", b"TTTTTTTTTT", &quals, cigar_10m, &mut raw_records);
        ba_pair(&mut b, b"ba5", b"AAAAACAAAA", b"TTTTTTTTTT", &quals, cigar_10m, &mut raw_records);
        ba_pair(&mut b, b"ba6", b"AAAAAAAAAA", b"TTTTTTTTTT", &quals, cigar_10m, &mut raw_records);
        ba_pair(&mut b, b"ba7", b"AAAAACAAAA", b"TTTTTTTTTT", &quals, cigar_10m, &mut raw_records);
        ba_pair(&mut b, b"ba8", b"AAAAAAAAAA", b"TTTTTTTTTT", &quals, cigar_10m, &mut raw_records);

        // 1 AB read pair (strand A): R1=Minus/rev at pos 199, R2=Plus/fwd at pos 99
        b.clear();
        b.ref_id(0)
            .pos(199)
            .mapq(60)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE)
            .mate_ref_id(0)
            .mate_pos(99)
            .read_name(b"ab1")
            .cigar_ops(cigar_10m)
            .sequence(b"TTTTTTTTTT")
            .qualities(&quals);
        b.add_string_tag(SamTag::RG, b"A");
        b.add_string_tag(SamTag::MI, b"test/A");
        raw_records.push(b.build());

        b.clear();
        b.ref_id(0)
            .pos(99)
            .mapq(60)
            .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::MATE_REVERSE)
            .mate_ref_id(0)
            .mate_pos(199)
            .read_name(b"ab1")
            .cigar_ops(cigar_10m)
            .sequence(b"AAAAAAAAAA")
            .qualities(&quals);
        b.add_string_tag(SamTag::RG, b"A");
        b.add_string_tag(SamTag::MI, b"test/A");
        raw_records.push(b.build());

        // Create a duplex consensus caller with minimum thresholds
        let mut caller = DuplexConsensusCaller::new(
            "test".to_string(), // read_name_prefix
            "RG1".to_string(),  // read_group_id
            vec![1],            // min_reads = 1
            20,                 // min_input_base_quality
            true,               // produce_per_base_tags
            false,              // trim
            None,               // max_reads_per_strand
            None,               // cell_tag
            false,              // track_rejects
            45,                 // error_rate_pre_umi
            45,                 // error_rate_post_umi
        )?;

        // Call consensus directly on raw records (no RecordBuf bridge needed)
        let consensus_output = caller.consensus_reads(raw_records)?;

        assert_eq!(consensus_output.count, 2, "Should generate 2 consensus records (R1 and R2)");

        // Parse the raw records
        let records = ParsedBamRecord::parse_all(&consensus_output.data);

        // Find the R1 record (flag should indicate first of pair)
        let r1 = records
            .iter()
            .find(|r| r.flag & flags::FIRST_SEGMENT != 0)
            .expect("Should have R1 consensus");

        // Get the bc tag (BA simplex consensus)
        let bc_bases = r1.get_string_tag(SamTag::BC_BASES).expect("Should have bc tag");

        // Check base at position 5
        // With 4 'A' and 4 'C', this appears to be a tie. However, the order of
        // accumulation in the likelihood calculation (which depends on read order)
        // affects the floating-point result. With reads sorted by descending length
        // (matching fgbio's filterToMostCommonAlignment behavior), the order of
        // base addition produces 'A' as the winner due to floating-point accumulation.
        let base_at_5 = bc_bases[5] as char;

        assert_eq!(base_at_5, 'A', "Position 5 in bc tag should be 'A', got '{base_at_5}'");

        Ok(())
    }

    #[test]
    fn test_duplex_consensus_read_combined_depths() {
        // Test combined_depths() method with both strands present
        let ab_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![5, 3, 4, 2],
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let ba_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![3, 4, 2, 5],
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 0, 0, 0],
            ab_consensus,
            ba_consensus: Some(ba_consensus),
            is_ba_only: false,
        };

        // Combined depths should be AB + BA at each position
        let combined = duplex.combined_depths();
        assert_eq!(combined, vec![8, 7, 6, 7]);
    }

    #[test]
    fn test_duplex_consensus_read_combined_depths_ab_only() {
        // Test combined_depths() when only AB strand is present
        let ab_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![5, 3, 4, 2],
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 0, 0, 0],
            ab_consensus,
            ba_consensus: None,
            is_ba_only: false,
        };

        // Combined depths should be just AB depths when BA is absent
        let combined = duplex.combined_depths();
        assert_eq!(combined, vec![5, 3, 4, 2]);
    }

    #[test]
    fn test_duplex_consensus_read_max_min_depth() {
        // Test max_depth() and min_depth() methods
        let ab_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![5, 3, 4, 2],
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let ba_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![3, 4, 2, 5],
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 0, 0, 0],
            ab_consensus,
            ba_consensus: Some(ba_consensus),
            is_ba_only: false,
        };

        // Combined depths: [8, 7, 6, 7]
        assert_eq!(duplex.depth_range(), (6, 8));
    }

    #[test]
    fn test_duplex_read_into_unmapped_flag() {
        // Test that duplex_read_into sets UNMAPPED flag
        let ab_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![5, 5, 5, 5],
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 0, 0, 0],
            ab_consensus,
            ba_consensus: None,
            is_ba_only: false,
        };

        let mut builder = UnmappedSamBuilder::new();

        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::Fragment,
            "UMI123",
            &[],
            &[],
            false,
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::Disabled,
            None,
            None,
        )
        .expect("write_duplex_consensus_record should succeed");

        // Verify UNMAPPED flag is set
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1);
        assert!(records[0].flag & flags::UNMAPPED != 0, "UNMAPPED flag should be set");
    }

    // ==========================================================================
    // Additional coverage tests for duplex consensus edge cases
    // ==========================================================================

    #[test]
    fn test_duplex_consensus_ab_only() {
        // Test duplex_consensus() when only AB strand is present
        let ab = VanillaConsensusRead {
            id: "UMI123".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 31, 32, 33],
            depths: vec![5, 5, 5, 5],
            errors: vec![0, 1, 0, 1],
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), None, None);

        assert!(result.is_some());
        let duplex = result.expect("failed to get duplex");
        assert_eq!(duplex.bases, ab.bases);
        assert_eq!(duplex.quals, ab.quals);
        assert_eq!(duplex.errors, ab.errors);
        assert!(duplex.ba_consensus.is_none());
    }

    #[test]
    fn test_duplex_consensus_ba_only() {
        // Test duplex_consensus() when only BA strand is present
        let ba = VanillaConsensusRead {
            id: "UMI123".to_string(),
            bases: vec![b'T', b'G', b'C', b'A'],
            quals: vec![25, 26, 27, 28],
            depths: vec![4, 4, 4, 4],
            errors: vec![1, 0, 1, 0],
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(None, Some(&ba), None);

        assert!(result.is_some());
        let duplex = result.expect("failed to get duplex");
        assert_eq!(duplex.bases, ba.bases);
        assert_eq!(duplex.quals, ba.quals);
        assert_eq!(duplex.errors, ba.errors);
        assert!(duplex.ba_consensus.is_none()); // When BA-only, it becomes AB in output
    }

    #[test]
    fn test_duplex_consensus_none_none() {
        // Test duplex_consensus() when neither strand is present
        let result = DuplexConsensusCaller::duplex_consensus(None, None, None);
        assert!(result.is_none());
    }

    #[test]
    fn test_duplex_consensus_different_lengths() {
        // Test duplex_consensus() when AB and BA have different lengths
        let ab = VanillaConsensusRead {
            id: "UMI123".to_string(),
            bases: vec![b'A', b'C', b'G', b'T', b'A', b'C'], // 6 bases
            quals: vec![30, 30, 30, 30, 30, 30],
            depths: vec![5, 5, 5, 5, 5, 5],
            errors: vec![0, 0, 0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let ba = VanillaConsensusRead {
            id: "UMI123".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'], // 4 bases
            quals: vec![25, 25, 25, 25],
            depths: vec![4, 4, 4, 4],
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None);

        assert!(result.is_some());
        let duplex = result.expect("failed to get duplex");
        // Output should be truncated to minimum length (4)
        assert_eq!(duplex.bases.len(), 4);
        assert_eq!(duplex.quals.len(), 4);
    }

    #[test]
    fn test_duplex_consensus_error_calculation_approximate() {
        // Test error calculation without source reads (approximate method)
        let ab = VanillaConsensusRead {
            id: "UMI123".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![5, 5, 5, 5],
            errors: vec![1, 0, 2, 0],
            source_reads: None,
            methylation: None,
        };

        let ba = VanillaConsensusRead {
            id: "UMI123".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'], // Same as AB (agreement)
            quals: vec![25, 25, 25, 25],
            depths: vec![4, 4, 4, 4],
            errors: vec![0, 1, 0, 2],
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None);

        assert!(result.is_some());
        let duplex = result.expect("failed to get duplex");
        // When bases agree, errors are summed: AB.errors + BA.errors
        assert_eq!(duplex.errors[0], 1); // AB=1, BA=0 -> 1
        assert_eq!(duplex.errors[1], 1); // AB=0, BA=1 -> 1
        assert_eq!(duplex.errors[2], 2); // AB=2, BA=0 -> 2
        assert_eq!(duplex.errors[3], 2); // AB=0, BA=2 -> 2
    }

    #[test]
    fn test_duplex_consensus_error_calculation_disagreement() {
        // Test error calculation when strands disagree
        let ab = VanillaConsensusRead {
            id: "UMI123".to_string(),
            bases: vec![b'A', b'T'], // Position 1: A has higher qual
            quals: vec![30, 40],     // Higher quality
            depths: vec![5, 5],
            errors: vec![1, 2],
            source_reads: None,
            methylation: None,
        };

        let ba = VanillaConsensusRead {
            id: "UMI123".to_string(),
            bases: vec![b'A', b'C'], // Position 1 differs: C vs T
            quals: vec![25, 30],     // Lower quality at pos 1
            depths: vec![4, 4],
            errors: vec![0, 1],
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None);

        assert!(result.is_some());
        let duplex = result.expect("failed to get duplex");
        // Position 0: Agreement, base = A
        // Position 1: Disagreement, AB wins (higher qual), base = T
        //   Errors when raw_base == a_base: a_err + (b_dep - b_err) = 2 + (4-1) = 5
        assert_eq!(duplex.bases[0], b'A');
        assert_eq!(duplex.bases[1], b'T');
        assert_eq!(duplex.errors[1], 5);
    }

    #[test]
    fn test_has_minimum_number_of_reads_symmetric() {
        // Test symmetric min_reads configuration
        // has_minimum_number_of_reads only counts R1s (first segment of paired reads)

        // Create 3 AB R1 reads
        let a_reads: Vec<RawRecord> = (0..3)
            .map(|_| {
                let mut b = SamBuilder::new();
                b.sequence(b"ACGT")
                    .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                    .add_string_tag(SamTag::MI, b"test/A");
                b.build()
            })
            .collect();

        // Create 2 BA R1 reads
        let b_reads: Vec<RawRecord> = (0..2)
            .map(|_| {
                let mut b = SamBuilder::new();
                b.sequence(b"ACGT")
                    .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                    .add_string_tag(SamTag::MI, b"test/B");
                b.build()
            })
            .collect();

        // min_total=4, min_xy=2, min_yx=2 should pass (3+2=5, max(3,2)=3, min(3,2)=2)
        assert!(DuplexConsensusCaller::has_minimum_number_of_reads(&a_reads, &b_reads, 4, 2, 2));

        // min_total=6 should fail (3+2=5)
        assert!(!DuplexConsensusCaller::has_minimum_number_of_reads(&a_reads, &b_reads, 6, 2, 2));

        // min_xy=4 should fail (max(3,2)=3)
        assert!(!DuplexConsensusCaller::has_minimum_number_of_reads(&a_reads, &b_reads, 4, 4, 1));

        // min_yx=3 should fail (min(3,2)=2)
        assert!(!DuplexConsensusCaller::has_minimum_number_of_reads(&a_reads, &b_reads, 4, 2, 3));
    }

    #[test]
    fn test_has_minimum_number_of_reads_asymmetric() {
        // Test asymmetric min_reads [D, M_AB, M_BA] configuration

        // Create 3 AB R1 reads
        let a_reads: Vec<RawRecord> = (0..3)
            .map(|_| {
                let mut b = SamBuilder::new();
                b.sequence(b"ACGT")
                    .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                    .add_string_tag(SamTag::MI, b"test/A");
                b.build()
            })
            .collect();

        // Create 1 BA R1 read
        let b_reads = {
            let mut b = SamBuilder::new();
            b.sequence(b"ACGT")
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                .add_string_tag(SamTag::MI, b"test/B");
            vec![b.build()]
        };

        // [3, 2, 1]: min_total=3, min_xy=2, min_yx=1
        // A=3, B=1, xy=max(3,1)=3, yx=min(3,1)=1
        // Should pass: total=4>=3, xy=3>=2, yx=1>=1
        assert!(DuplexConsensusCaller::has_minimum_number_of_reads(&a_reads, &b_reads, 3, 2, 1));

        // [3, 2, 2]: should fail because yx=1 < 2
        assert!(!DuplexConsensusCaller::has_minimum_number_of_reads(&a_reads, &b_reads, 3, 2, 2));
    }

    #[test]
    fn test_cap_quality() {
        // Test quality score capping
        assert_eq!(DuplexConsensusCaller::cap_quality(-5), 2); // Below min
        assert_eq!(DuplexConsensusCaller::cap_quality(0), 2); // Below min
        assert_eq!(DuplexConsensusCaller::cap_quality(2), 2); // At min
        assert_eq!(DuplexConsensusCaller::cap_quality(50), 50); // In range
        assert_eq!(DuplexConsensusCaller::cap_quality(93), 93); // At max
        assert_eq!(DuplexConsensusCaller::cap_quality(100), 93); // Above max
    }

    #[test]
    fn test_is_error() {
        // Test error detection function
        assert!(DuplexConsensusCaller::is_error(b'A', b'T')); // Different bases
        assert!(DuplexConsensusCaller::is_error(b'C', b'G')); // Different bases
        assert!(!DuplexConsensusCaller::is_error(b'A', b'A')); // Same base
        assert!(!DuplexConsensusCaller::is_error(b'N', b'A')); // Source is N
        assert!(!DuplexConsensusCaller::is_error(b'A', b'N')); // Consensus is N
        assert!(!DuplexConsensusCaller::is_error(b'N', b'N')); // Both N
    }

    /// Only mapped reads say which strand a molecule aligns to.
    #[rstest]
    #[case::unmapped_disagrees(&[0, flags::UNMAPPED | flags::REVERSE], true)]
    #[case::unmapped_first(&[flags::UNMAPPED | flags::REVERSE, 0, 0], true)]
    #[case::unmapped_alone(&[flags::UNMAPPED | flags::REVERSE, flags::UNMAPPED], true)]
    #[case::mapped_disagree_after_unmapped(&[flags::UNMAPPED, 0, flags::REVERSE], false)]
    fn test_are_all_same_strand_ignores_unmapped_reads(
        #[case] read_flags: &[u16],
        #[case] expected: bool,
    ) {
        let reads: Vec<RawRecord> = read_flags
            .iter()
            .map(|&flag| fgumi_raw_bam::make_bam_bytes(0, 0, flag, b"r", &[], 0, 0, 0, &[]).into())
            .collect();
        assert_eq!(DuplexConsensusCaller::are_all_same_strand(reads.iter()), expected);
    }

    #[test]
    fn test_are_all_same_strand() {
        // Create test records
        let fwd_raw = {
            let mut b = SamBuilder::new();
            b.sequence(b"ACGT");
            b.build()
        };

        let rev_raw = {
            let mut b = SamBuilder::new();
            b.sequence(b"ACGT").flags(flags::REVERSE);
            b.build()
        };

        // Empty collection
        assert!(DuplexConsensusCaller::are_all_same_strand(std::iter::empty::<&RawRecord>()));

        // All forward
        assert!(DuplexConsensusCaller::are_all_same_strand([&fwd_raw, &fwd_raw].into_iter()));

        // All reverse
        assert!(DuplexConsensusCaller::are_all_same_strand([&rev_raw, &rev_raw].into_iter()));

        // Mixed strands
        assert!(!DuplexConsensusCaller::are_all_same_strand([&fwd_raw, &rev_raw].into_iter()));
    }

    #[test]
    fn test_duplex_consensus_has_minimum_reads() {
        let ab_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![5, 6, 4, 5], // max_depth = 6
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let ba_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![3, 4, 2, 3], // max_depth = 4
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 0, 0, 0],
            ab_consensus: ab_consensus.clone(),
            ba_consensus: Some(ba_consensus),
            is_ba_only: false,
        };

        // num_a=6, num_b=4, xy=6, yx=4, total=10
        // min_total=8, min_xy=5, min_yx=3 should pass
        assert!(DuplexConsensusCaller::duplex_consensus_has_minimum_reads(&duplex, 8, 5, 3));

        // min_total=11 should fail (total=10)
        assert!(!DuplexConsensusCaller::duplex_consensus_has_minimum_reads(&duplex, 11, 5, 3));

        // Test with BA=None
        let duplex_ab_only = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 0, 0, 0],
            ab_consensus,
            ba_consensus: None,
            is_ba_only: false,
        };

        // num_a=6, num_b=0, xy=6, yx=0, total=6
        assert!(DuplexConsensusCaller::duplex_consensus_has_minimum_reads(
            &duplex_ab_only,
            5,
            5,
            0
        ));
        assert!(!DuplexConsensusCaller::duplex_consensus_has_minimum_reads(
            &duplex_ab_only,
            5,
            5,
            1
        )); // yx=0 < 1
    }

    #[test]
    fn test_duplex_read_into_with_cell_tag() {
        // Test that cell barcode is properly included
        let ab_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![5, 5, 5, 5],
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 0, 0, 0],
            ab_consensus,
            ba_consensus: None,
            is_ba_only: false,
        };

        let cell_tag = Tag::from([b'C', b'B']);
        let cell_barcode = "ACGTACGT-1";

        let mut builder = UnmappedSamBuilder::new();

        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::Fragment,
            "UMI123",
            &[],
            &[],
            false,
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::Disabled,
            Some(cell_tag),
            Some(cell_barcode),
        )
        .expect("write_duplex_consensus_record should succeed");

        // Check cell barcode tag is present
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1);
        let cb = records[0].get_string_tag(SamTag::CB).expect("CB tag should be present");
        assert_eq!(String::from_utf8(cb).expect("from_utf8 should succeed"), cell_barcode);
    }

    #[test]
    fn test_duplex_read_into_without_cell_tag() {
        // Test that record is created correctly without cell barcode
        let ab_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![5, 5, 5, 5],
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 0, 0, 0],
            ab_consensus,
            ba_consensus: None,
            is_ba_only: false,
        };

        let mut builder = UnmappedSamBuilder::new();

        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::Fragment,
            "UMI123",
            &[],
            &[],
            false,
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::Disabled,
            None,
            None,
        )
        .expect("write_duplex_consensus_record should succeed");

        // Check CB tag is not present
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1);
        assert!(records[0].get_string_tag(SamTag::CB).is_none());
    }

    #[test]
    fn test_duplex_consensus_with_zero_depth_positions() {
        // Test filtering of consensuses with no coverage in truncated region
        let ab = VanillaConsensusRead {
            id: "UMI123".to_string(),
            bases: vec![b'A', b'C', b'G', b'T', b'A', b'C'],
            quals: vec![30, 30, 30, 30, 30, 30],
            depths: vec![0, 0, 0, 0, 5, 5], // First 4 positions have no coverage
            errors: vec![0, 0, 0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let ba = VanillaConsensusRead {
            id: "UMI123".to_string(),
            bases: vec![b'T', b'G', b'C', b'A'],
            quals: vec![25, 25, 25, 25],
            depths: vec![4, 4, 4, 4], // All positions have coverage
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        // After truncation to length 4, AB has no coverage (all depths are 0)
        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None);

        assert!(result.is_some());
        let duplex = result.expect("failed to get duplex");
        // AB should be filtered out, so we should only have BA data
        assert_eq!(duplex.bases, ba.bases);
    }

    #[test]
    fn test_extract_int_tag_variants() {
        // Test extract_int_tag with different integer types
        use noodles::sam::alignment::record::data::field::Tag;
        use noodles::sam::alignment::record_buf::Data;
        use noodles::sam::alignment::record_buf::data::field::Value;

        let cd_tag = Tag::from([b'c', b'D']);

        // Helper to create Data with a specific value
        let create_data = |value: Value| {
            let mut data = Data::default();
            data.insert(cd_tag, value);
            data
        };

        // Test Int8
        let data = create_data(Value::Int8(42));
        assert_eq!(DuplexConsensusCaller::extract_int_tag(&data, cd_tag), Some(42));

        // Test UInt8
        let data = create_data(Value::UInt8(200));
        assert_eq!(DuplexConsensusCaller::extract_int_tag(&data, cd_tag), Some(200));

        // Test Int16
        let data = create_data(Value::Int16(1000));
        assert_eq!(DuplexConsensusCaller::extract_int_tag(&data, cd_tag), Some(1000));

        // Test UInt16
        let data = create_data(Value::UInt16(50000));
        assert_eq!(DuplexConsensusCaller::extract_int_tag(&data, cd_tag), Some(50000));

        // Test Int32
        let data = create_data(Value::Int32(100_000));
        assert_eq!(DuplexConsensusCaller::extract_int_tag(&data, cd_tag), Some(100_000));

        // Test UInt32
        let data = create_data(Value::UInt32(200_000));
        assert_eq!(DuplexConsensusCaller::extract_int_tag(&data, cd_tag), Some(200_000));

        // Test missing tag returns None
        let data = Data::default();
        assert_eq!(DuplexConsensusCaller::extract_int_tag(&data, cd_tag), None);

        // Test non-integer type returns None
        let data = create_data(Value::Float(1.5));
        assert_eq!(DuplexConsensusCaller::extract_int_tag(&data, cd_tag), None);
    }

    #[test]
    fn test_duplex_read_into_ba_none_tags() {
        // Test that BA=None produces correct zero tags for bD, bM, bE
        let ab_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![5, 5, 5, 5],
            errors: vec![0, 1, 0, 1],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 1, 0, 1],
            ab_consensus: ab_consensus.clone(),
            ba_consensus: None, // BA is None
            is_ba_only: false,
        };

        let mut builder = UnmappedSamBuilder::new();

        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::R1,
            "UMI123",
            &[],
            &[],
            false, // no per-base tags
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::Disabled,
            None,
            None,
        )
        .expect("write_duplex_consensus_record should succeed");

        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1);
        let rec = &records[0];

        // Check BA tags are set to zero
        assert_eq!(rec.get_int_tag(SamTag::BD), Some(0));
        assert_eq!(rec.get_int_tag(SamTag::BM), Some(0));

        let be_val = rec.get_float_tag(SamTag::BE).expect("bE tag should be present");
        assert!((be_val - 0.0).abs() < 0.001);

        // Verify AB tags are set correctly
        assert_eq!(rec.get_int_tag(SamTag::AD), Some(5)); // max depth from AB
        assert_eq!(rec.get_int_tag(SamTag::AM), Some(5)); // min depth from AB
    }

    /// Deep families must report depth tags saturated at fgbio's `Short` ceiling, matching
    /// fgbio (which stores per-base depth as `Array[Short]`). The per-strand `aD`/`bD` cap
    /// at 32767; the combined `cD` caps EACH strand's per-base value *before* summing
    /// (`cD = max_i(min(abD_i,32767) + min(baD_i,32767))`), so a mixed pair where only one
    /// strand saturates lands in the open interval (32767, 65534) — the exact case an
    /// "only at 32767/65534" tolerance would miss.
    #[test]
    fn test_duplex_depth_tags_saturate_at_fgbio_short_ceiling() {
        let ab_consensus = VanillaConsensusRead {
            id: "ab".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![40_000, 40_000, 40_000, 40_000], // > i16::MAX (32767)
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };
        let ba_consensus = VanillaConsensusRead {
            id: "ba".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![30_000, 30_000, 30_000, 30_000], // < i16::MAX, not saturated
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };
        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 0, 0, 0],
            ab_consensus,
            ba_consensus: Some(ba_consensus),
            is_ba_only: false,
        };

        let mut builder = UnmappedSamBuilder::new();

        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::R1,
            "UMI123",
            &[],
            &[],
            false,
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::Disabled,
            None,
            None,
        )
        .expect("duplex_read_into should succeed");

        let records = ParsedBamRecord::parse_all(&output.data);
        let rec = &records[0];

        // Per-strand tags saturate at the Short ceiling.
        assert_eq!(rec.get_int_tag(SamTag::AD), Some(32_767), "aD caps at i16::MAX");
        assert_eq!(rec.get_int_tag(SamTag::AM), Some(32_767), "aM caps at i16::MAX");
        // BA strand is below the ceiling and is unchanged.
        assert_eq!(rec.get_int_tag(SamTag::BD), Some(30_000), "bD unchanged below ceiling");
        assert_eq!(rec.get_int_tag(SamTag::BM), Some(30_000), "bM unchanged below ceiling");
        // Combined caps EACH strand per base before summing: 32767 + 30000 = 62767 — the
        // intermediate value in (32767, 65534) that a boundary-only tolerance would miss.
        assert_eq!(rec.get_int_tag(SamTag::CD), Some(62_767), "cD = min(ab,32767)+min(ba,32767)");
        assert_eq!(rec.get_int_tag(SamTag::CM), Some(62_767), "cM = per-strand-capped sum");
    }

    /// The error-rate NUMERATORS (aE/bE/cE) must also be summed from per-base errors capped at
    /// fgbio's `Short` ceiling, matching fgbio's capped `errors` `Array[Short]` — not just the
    /// depth denominators. A per-base error above 32767 that is left uncapped inflates the rate
    /// past fgbio's value (and can even exceed 1.0). Companion to the depth-saturation test above.
    #[test]
    fn test_duplex_error_rate_numerator_caps_at_fgbio_short_ceiling() {
        let ab_consensus = VanillaConsensusRead {
            id: "ab".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![40_000, 40_000, 40_000, 40_000], // capped denominator: 32767 each
            errors: vec![40_000, 0, 0, 0], // first base's errors exceed the Short ceiling
            source_reads: None,
            methylation: None,
        };
        let ba_consensus = VanillaConsensusRead {
            id: "ba".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![30_000, 30_000, 30_000, 30_000], // below the ceiling
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };
        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![40_000, 0, 0, 0], // duplex per-base error above the ceiling
            ab_consensus,
            ba_consensus: Some(ba_consensus),
            is_ba_only: false,
        };

        let mut builder = UnmappedSamBuilder::new();

        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::R1,
            "UMI123",
            &[],
            &[],
            false,
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::Disabled,
            None,
            None,
        )
        .expect("duplex_read_into should succeed");

        let records = ParsedBamRecord::parse_all(&output.data);
        let rec = &records[0];

        // aE numerator caps at 32767: aE = min(40000,32767) / (32767 * 4) = 32767 / 131068 = 0.25.
        // With an uncapped numerator it would be 40000 / 131068 = 0.3052, so assert it landed at
        // the capped value (and did NOT exceed the uncapped inflation).
        let ae = rec.get_float_tag(SamTag::AE).expect("aE present");
        let expected_ae = 32_767.0f32 / (32_767.0f32 * 4.0);
        assert!(
            (ae - expected_ae).abs() < 1e-6,
            "aE numerator must cap at the Short ceiling: expected {expected_ae}, got {ae}"
        );
        // bE strand has no errors → 0.
        assert_eq!(rec.get_float_tag(SamTag::BE), Some(0.0), "bE has no errors");
        // cE numerator caps at 32767 too: 32767 / totalDepths.sum, totalDepths = (32767+30000)*4.
        let ce = rec.get_float_tag(SamTag::CE).expect("cE present");
        let expected_ce = 32_767.0f32 / ((32_767.0f32 + 30_000.0f32) * 4.0);
        assert!(
            (ce - expected_ce).abs() < 1e-6,
            "cE numerator must cap at the Short ceiling: expected {expected_ce}, got {ce}"
        );
    }

    #[test]
    fn test_are_all_same_strand_mixed() {
        // Test are_all_same_strand with mixed strands
        let fwd_raw = {
            let mut b = SamBuilder::new();
            b.sequence(b"ACGT");
            b.build()
        };

        let rev_raw = {
            let mut b = SamBuilder::new();
            b.sequence(b"ACGT").flags(flags::REVERSE);
            b.build()
        };

        // All forward
        assert!(DuplexConsensusCaller::are_all_same_strand([&fwd_raw, &fwd_raw].into_iter()));

        // All reverse
        assert!(DuplexConsensusCaller::are_all_same_strand([&rev_raw, &rev_raw].into_iter()));

        // Mixed strands - should return false
        assert!(!DuplexConsensusCaller::are_all_same_strand([&fwd_raw, &rev_raw].into_iter()));

        // Empty - should return true
        assert!(DuplexConsensusCaller::are_all_same_strand(std::iter::empty::<&RawRecord>()));

        // Single record
        assert!(DuplexConsensusCaller::are_all_same_strand([&fwd_raw].into_iter()));
    }

    #[test]
    fn test_duplex_read_into_with_per_base_tags() {
        // Test that per-base tags are generated when produce_per_base_tags=true
        let ab_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 31, 32, 33],
            depths: vec![5, 6, 7, 8],
            errors: vec![0, 1, 0, 2],
            source_reads: None,
            methylation: None,
        };

        let ba_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'T', b'G', b'C', b'A'],
            quals: vec![25, 26, 27, 28],
            depths: vec![3, 4, 5, 6],
            errors: vec![1, 0, 1, 0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![1, 1, 1, 2],
            ab_consensus: ab_consensus.clone(),
            ba_consensus: Some(ba_consensus),
            is_ba_only: false,
        };

        let mut builder = UnmappedSamBuilder::new();

        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::R1,
            "UMI123",
            &[],
            &[],
            true, // with per-base tags
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::Disabled,
            None,
            None,
        )
        .expect("write_duplex_consensus_record should succeed");

        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1);
        let rec = &records[0];

        // Check per-base AB tags
        assert!(rec.get_i16_array_tag(SamTag::AD_BASES).is_some(), "ad tag should be present");
        assert!(rec.get_i16_array_tag(SamTag::AE_BASES).is_some(), "ae tag should be present");
        assert!(rec.get_string_tag(SamTag::AC).is_some(), "ac tag should be present");

        // Check per-base BA tags
        assert!(rec.get_i16_array_tag(SamTag::BD_BASES).is_some(), "bd tag should be present");
        assert!(rec.get_i16_array_tag(SamTag::BE_BASES).is_some(), "be tag should be present");
        assert!(rec.get_string_tag(SamTag::BC_BASES).is_some(), "bc tag should be present");
    }

    #[test]
    fn test_duplex_read_into_read_types() {
        // Test different read types (R1, R2, Fragment)
        let ab_consensus = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            depths: vec![5, 5, 5, 5],
            errors: vec![0, 0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 30, 30, 30],
            errors: vec![0, 0, 0, 0],
            ab_consensus: ab_consensus.clone(),
            ba_consensus: None,
            is_ba_only: false,
        };

        // Helper to build and parse a single record
        let build_and_parse = |read_type: ReadType| -> ParsedBamRecord {
            let mut builder = UnmappedSamBuilder::new();
            let mut read_name_buf = Vec::new();
            let mut output = ConsensusOutput::default();
            DuplexConsensusCaller::duplex_read_into(
                &mut builder,
                &mut read_name_buf,
                &mut output,
                &duplex,
                read_type,
                "UMI123",
                &[],
                &[],
                false,
                "consensus",
                "RG1",
                true,
                crate::MethylationMode::Disabled,
                None,
                None,
            )
            .expect("write_duplex_consensus_record should succeed");
            let records = ParsedBamRecord::parse_all(&output.data);
            assert_eq!(records.len(), 1);
            records.into_iter().next().expect("expected another item from iterator")
        };

        // R1 read type
        let rec_r1 = build_and_parse(ReadType::R1);
        assert!(rec_r1.flag & flags::PAIRED != 0);
        assert!(rec_r1.flag & flags::FIRST_SEGMENT != 0);
        assert!(rec_r1.flag & flags::LAST_SEGMENT == 0);

        // R2 read type
        let rec_r2 = build_and_parse(ReadType::R2);
        assert!(rec_r2.flag & flags::PAIRED != 0);
        assert!(rec_r2.flag & flags::FIRST_SEGMENT == 0);
        assert!(rec_r2.flag & flags::LAST_SEGMENT != 0);

        // Fragment read type
        let rec_frag = build_and_parse(ReadType::Fragment);
        // Fragment should not have PAIRED flag
        assert!(rec_frag.flag & flags::PAIRED == 0);
    }

    // ============================================================================
    // Additional HIGH risk code path tests
    // ============================================================================

    #[test]
    fn test_duplex_consensus_error_approximation_agreement() {
        // Test error approximation without source reads - agreement case
        let ab = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'A', b'A'],
            quals: vec![30, 30, 30],
            depths: vec![5, 5, 5],
            errors: vec![1, 0, 2], // Some errors in AB
            source_reads: None,
            methylation: None,
        };

        let ba = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'A', b'A'], // Same bases - agreement
            quals: vec![25, 25, 25],
            depths: vec![3, 3, 3],
            errors: vec![0, 1, 1], // Some errors in BA
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None);
        assert!(result.is_some());

        let duplex = result.expect("failed to get duplex");
        // Errors should be sum of AB + BA errors when bases agree
        assert_eq!(duplex.errors[0], 1); // 1 + 0
        assert_eq!(duplex.errors[1], 1); // 0 + 1
        assert_eq!(duplex.errors[2], 3); // 2 + 1
    }

    #[test]
    fn test_duplex_consensus_error_approximation_disagreement() {
        // Test error approximation without source reads - disagreement case
        let ab = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A'],
            quals: vec![40], // Higher qual - AB wins
            depths: vec![5],
            errors: vec![1],
            source_reads: None,
            methylation: None,
        };

        let ba = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'T'], // Different base
            quals: vec![20],   // Lower qual
            depths: vec![4],
            errors: vec![0],
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None);
        assert!(result.is_some());

        let duplex = result.expect("failed to get duplex");
        // When AB wins: errors = ab_errors + (ba_depth - ba_errors) = 1 + (4 - 0) = 5
        assert_eq!(duplex.bases[0], b'A');
        assert_eq!(duplex.errors[0], 5);
    }

    #[test]
    fn test_duplex_consensus_equal_quality_disagreement() {
        // Test equal quality disagreement - should produce low quality
        let ab = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A'],
            quals: vec![30],
            depths: vec![5],
            errors: vec![0],
            source_reads: None,
            methylation: None,
        };

        let ba = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'T'], // Different base
            quals: vec![30],   // Same qual
            depths: vec![5],
            errors: vec![0],
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None);
        assert!(result.is_some());

        let duplex = result.expect("failed to get duplex");
        // Equal quality disagreement should result in N with min quality
        assert_eq!(duplex.bases[0], b'N');
        assert_eq!(duplex.quals[0], 2); // MIN_PHRED
    }

    #[test]
    fn test_duplex_consensus_n_base_masking() {
        // Test that N bases in either strand result in N output
        let ab = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'N', b'A'],
            quals: vec![30, 30],
            depths: vec![5, 5],
            errors: vec![0, 0],
            source_reads: None,
            methylation: None,
        };

        let ba = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'N'],
            quals: vec![30, 30],
            depths: vec![5, 5],
            errors: vec![0, 0],
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None);
        assert!(result.is_some());

        let duplex = result.expect("failed to get duplex");
        // Both positions should be N due to N in one strand
        assert_eq!(duplex.bases[0], b'N');
        assert_eq!(duplex.bases[1], b'N');
    }

    #[test]
    fn test_duplex_consensus_zero_depth_filtering() {
        // Test that consensus with all zero depths in truncated region is filtered
        let ab = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C'],
            quals: vec![30, 30],
            depths: vec![0, 0], // All zero depths
            errors: vec![0, 0],
            source_reads: None,
            methylation: None,
        };

        let ba = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C'],
            quals: vec![30, 30],
            depths: vec![5, 5], // Non-zero depths
            errors: vec![0, 0],
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None);
        assert!(result.is_some());

        // AB should be filtered out due to zero depths, leaving only BA
        let duplex = result.expect("failed to get duplex");
        assert!(duplex.ba_consensus.is_none()); // Only one strand present
    }

    #[test]
    fn test_has_minimum_number_of_reads_basic() {
        // Create mock reads with paired + first segment flags for R1 counting
        let a_reads: Vec<RawRecord> = (0..3)
            .map(|_| {
                let mut b = SamBuilder::new();
                b.sequence(b"ACGT").flags(flags::PAIRED | flags::FIRST_SEGMENT);
                b.build()
            })
            .collect();

        let b_reads: Vec<RawRecord> = (0..3)
            .map(|_| {
                let mut b = SamBuilder::new();
                b.sequence(b"ACGT").flags(flags::PAIRED | flags::FIRST_SEGMENT);
                b.build()
            })
            .collect();

        // Test with sufficient reads: total=6, xy=3, yx=3
        // min_total=4, min_xy=2, min_yx=2 -> should pass
        assert!(DuplexConsensusCaller::has_minimum_number_of_reads(
            &a_reads, &b_reads, 4, // min_total
            2, // min_xy
            2, // min_yx
        ));

        // Test with insufficient total reads: min_total=8 > 6
        assert!(!DuplexConsensusCaller::has_minimum_number_of_reads(
            &a_reads, &b_reads, 8, // min_total - too high
            2, // min_xy
            2, // min_yx
        ));
    }

    #[test]
    fn test_has_minimum_number_of_reads_empty_strand() {
        // Create 3 A reads
        let a_reads: Vec<RawRecord> = (0..3)
            .map(|_| {
                let mut b = SamBuilder::new();
                b.sequence(b"ACGT").flags(flags::PAIRED | flags::FIRST_SEGMENT);
                b.build()
            })
            .collect();

        // Empty B reads
        let b_reads: Vec<RawRecord> = vec![];

        // XY = 3, YX = 0, total = 3

        // With min_yx=0, should pass (AB-only scenario)
        assert!(DuplexConsensusCaller::has_minimum_number_of_reads(
            &a_reads, &b_reads, 1, // min_total
            1, // min_xy
            0, // min_yx - allow zero
        ));

        // With min_yx=1, should fail
        assert!(!DuplexConsensusCaller::has_minimum_number_of_reads(
            &a_reads, &b_reads, 1, // min_total
            1, // min_xy
            1, // min_yx - requires at least 1
        ));
    }

    #[test]
    fn test_is_paired_r1_and_r2_predicates() {
        let build = |flags_val: u16| -> RawRecord {
            let mut b = SamBuilder::new();
            b.sequence(b"ACGT").flags(flags_val);
            b.build()
        };

        // Paired R1: PAIRED | FIRST_SEGMENT.
        let paired_r1 = build(flags::PAIRED | flags::FIRST_SEGMENT);
        assert!(DuplexConsensusCaller::is_paired_r1(&paired_r1));
        assert!(!DuplexConsensusCaller::is_paired_r2(&paired_r1));

        // Paired R2: PAIRED | LAST_SEGMENT.
        let paired_r2 = build(flags::PAIRED | flags::LAST_SEGMENT);
        assert!(!DuplexConsensusCaller::is_paired_r1(&paired_r2));
        assert!(DuplexConsensusCaller::is_paired_r2(&paired_r2));

        // Unpaired fragment: neither PAIRED nor any segment bit. Must not be
        // classified as R1 or R2 — this is the regression guarded by fix.
        let fragment = build(0);
        assert!(!DuplexConsensusCaller::is_paired_r1(&fragment));
        assert!(!DuplexConsensusCaller::is_paired_r2(&fragment));
    }

    #[test]
    fn test_has_minimum_number_of_reads_ignores_unpaired_fragments() {
        let build = |flags_val: u16| -> RawRecord {
            let mut b = SamBuilder::new();
            b.sequence(b"ACGT").flags(flags_val);
            b.build()
        };

        // Three R1s plus two unpaired fragments on the A strand: fragments
        // must not contribute to the R1 count.
        let a_r1s: Vec<RawRecord> =
            (0..3).map(|_| build(flags::PAIRED | flags::FIRST_SEGMENT)).collect();
        let a_fragments: Vec<RawRecord> = (0..2).map(|_| build(0)).collect();
        let a_reads: Vec<RawRecord> = a_r1s.into_iter().chain(a_fragments).collect();

        let b_reads: Vec<RawRecord> =
            (0..3).map(|_| build(flags::PAIRED | flags::FIRST_SEGMENT)).collect();

        // With fragments excluded: total R1s = 3 + 3 = 6 -> passes min_total=6.
        assert!(DuplexConsensusCaller::has_minimum_number_of_reads(
            &a_reads, &b_reads, 6, // min_total
            3, // min_xy
            3, // min_yx
        ));
        // min_total=7 would only pass if fragments were counted -> must fail.
        assert!(!DuplexConsensusCaller::has_minimum_number_of_reads(
            &a_reads, &b_reads, 7, // min_total
            3, // min_xy
            3, // min_yx
        ));
    }

    #[test]
    fn test_has_minimum_number_of_reads_only_counts_r1() {
        // Create R1 and R2 reads for A strand
        let a_r1 = {
            let mut b = SamBuilder::new();
            b.sequence(b"ACGT").flags(flags::PAIRED | flags::FIRST_SEGMENT);
            b.build()
        };

        let a_r2 = {
            let mut b = SamBuilder::new();
            b.sequence(b"ACGT").flags(flags::PAIRED | flags::LAST_SEGMENT); // R2, should not be counted
            b.build()
        };

        let a_reads = vec![a_r1, a_r2]; // Only 1 R1

        let b_r1 = {
            let mut b = SamBuilder::new();
            b.sequence(b"ACGT").flags(flags::PAIRED | flags::FIRST_SEGMENT);
            b.build()
        };

        let b_reads = vec![b_r1]; // 1 R1

        // Total R1s = 2 (1 + 1), even though a_reads.len() = 2

        // Should pass with min_total=2
        assert!(DuplexConsensusCaller::has_minimum_number_of_reads(
            &a_reads, &b_reads, 2, // min_total
            1, // min_xy
            1, // min_yx
        ));

        // Should fail with min_total=3
        assert!(!DuplexConsensusCaller::has_minimum_number_of_reads(
            &a_reads, &b_reads, 3, // min_total - too high
            1, // min_xy
            1, // min_yx
        ));
    }

    #[test]
    fn test_duplex_consensus_has_minimum_reads_basic() {
        let ab = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G'],
            quals: vec![30, 30, 30],
            depths: vec![5, 4, 3], // max = 5
            errors: vec![0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let ba = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G'],
            quals: vec![30, 30, 30],
            depths: vec![3, 2, 1], // max = 3
            errors: vec![0, 0, 0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G'],
            quals: vec![60, 60, 60],
            errors: vec![0, 0, 0],
            ab_consensus: ab,
            ba_consensus: Some(ba),
            is_ba_only: false,
        };

        // max_a = 5, max_b = 3, xy = 5, yx = 3, total = 8
        assert!(DuplexConsensusCaller::duplex_consensus_has_minimum_reads(
            &duplex, 8, // min_total (8 >= 8)
            5, // min_xy (5 >= 5)
            3, // min_yx (3 >= 3)
        ));

        // Should fail if min_yx too high
        assert!(!DuplexConsensusCaller::duplex_consensus_has_minimum_reads(
            &duplex, 8, // min_total
            5, // min_xy
            4, // min_yx (3 < 4)
        ));
    }

    #[test]
    fn test_duplex_consensus_has_minimum_reads_ba_only() {
        // Test with AB-only (BA = None)
        let ab = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A'],
            quals: vec![30],
            depths: vec![5],
            errors: vec![0],
            source_reads: None,
            methylation: None,
        };

        let duplex = DuplexConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A'],
            quals: vec![30],
            errors: vec![0],
            ab_consensus: ab,
            ba_consensus: None,
            is_ba_only: false,
        };

        // max_a = 5, max_b = 0, xy = 5, yx = 0, total = 5
        assert!(DuplexConsensusCaller::duplex_consensus_has_minimum_reads(
            &duplex, 1, // min_total
            1, // min_xy
            0, // min_yx - allow zero
        ));

        // Should fail if min_yx > 0
        assert!(!DuplexConsensusCaller::duplex_consensus_has_minimum_reads(
            &duplex, 1, // min_total
            1, // min_xy
            1, // min_yx (0 < 1)
        ));
    }

    // ========================================================================
    // partition_records_by_strand tests
    // ========================================================================

    #[test]
    fn test_partition_records_by_strand_basic() {
        let a1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"r1")
                .sequence(b"ACGT")
                .qualities(&[30; 4])
                .add_string_tag(SamTag::MI, b"UMI1/A");
            b.build()
        };
        let a2 = {
            let mut b = SamBuilder::new();
            b.read_name(b"r2")
                .sequence(b"ACGT")
                .qualities(&[30; 4])
                .add_string_tag(SamTag::MI, b"UMI1/A");
            b.build()
        };
        let b1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"r3")
                .sequence(b"ACGT")
                .qualities(&[30; 4])
                .add_string_tag(SamTag::MI, b"UMI1/B");
            b.build()
        };

        let records = vec![a1, a2, b1];
        let (base_mi, a_records, b_records) =
            DuplexConsensusCaller::partition_records_by_strand(records)
                .expect("partition_records_by_strand should succeed");

        assert_eq!(base_mi.as_deref(), Some("UMI1"));
        assert_eq!(a_records.len(), 2);
        assert_eq!(b_records.len(), 1);
    }

    #[test]
    fn test_partition_records_by_strand_empty() {
        let (base_mi, a_records, b_records) =
            DuplexConsensusCaller::partition_records_by_strand(Vec::new())
                .expect("partition_records_by_strand should succeed");

        assert!(base_mi.is_none());
        assert!(a_records.is_empty());
        assert!(b_records.is_empty());
    }

    #[test]
    fn test_partition_records_by_strand_missing_suffix() {
        let rec = {
            let mut b = SamBuilder::new();
            b.read_name(b"r1")
                .sequence(b"ACGT")
                .qualities(&[30; 4])
                .add_string_tag(SamTag::MI, b"UMI1"); // No /A or /B suffix
            b.build()
        };

        let result = DuplexConsensusCaller::partition_records_by_strand(vec![rec]);
        assert!(result.is_err(), "Should error on MI tag without /A or /B suffix");
    }

    #[test]
    fn test_partition_records_by_strand_a_only() {
        let a1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"r1")
                .sequence(b"ACGT")
                .qualities(&[30; 4])
                .add_string_tag(SamTag::MI, b"UMI1/A");
            b.build()
        };

        let (base_mi, a_records, b_records) =
            DuplexConsensusCaller::partition_records_by_strand(vec![a1])
                .expect("partition_records_by_strand should succeed");

        assert_eq!(base_mi.as_deref(), Some("UMI1"));
        assert_eq!(a_records.len(), 1);
        assert!(b_records.is_empty());
    }

    // ==================== EM-Seq duplex methylation tests ====================

    /// Helper to create a `VanillaConsensusRead` with a methylation annotation.
    fn make_ss_consensus_with_methylation(
        bases: Vec<u8>,
        quals: Vec<u8>,
        depths: Vec<u16>,
        pattern: crate::methylation::ConversionPattern,
        evidence: Vec<crate::methylation::MethylationEvidence>,
    ) -> VanillaConsensusRead {
        VanillaConsensusRead {
            id: "test".to_string(),
            bases,
            quals,
            depths,
            errors: vec![0; evidence.len()],
            source_reads: None,
            methylation: Some(crate::methylation::MethylationAnnotation { evidence, pattern }),
        }
    }

    /// Evidence at a single position: `(informative, unconverted, converted)`.
    fn evidence_at(
        (informative, unconverted, converted): (bool, u32, u32),
    ) -> crate::methylation::MethylationEvidence {
        crate::methylation::MethylationEvidence {
            informative,
            unconverted_count: unconverted,
            converted_count: converted,
        }
    }

    use crate::methylation::ConversionPattern::{CToT, GToA};

    /// One single-strand input to a duplex methylation case: its base and evidence.
    struct StrandInput {
        base: u8,
        evidence: (bool, u32, u32),
    }

    /// Expected duplex call at the single position.
    struct DuplexCall {
        base: u8,
        qual: u8,
        errors: u16,
        evidence: (bool, u32, u32),
    }

    const fn strand(base: u8, evidence: (bool, u32, u32)) -> StrandInput {
        StrandInput { base, evidence }
    }

    const fn call(base: u8, qual: u8, errors: u16, evidence: (bool, u32, u32)) -> DuplexCall {
        DuplexCall { base, qual, errors, evidence }
    }

    /// At a molecule cytosine only one of the two single-strand consensuses carries the call:
    /// the C->T (R1-type) input where the molecule has `C`, the G->A (R2-type) input where it
    /// has `G` (both in read orientation). The other input reads the complementary original
    /// strand, whose base there cannot convert, so it shows the molecule's base and confirms
    /// it: the C->T input is informative where the G->A input shows `C`, the G->A input where
    /// the C->T input shows `G`, whatever the reference says. A valid call is the unconverted
    /// or converted base on the informative input; the duplex base is the confirmed base with
    /// summed quality (the confirming input's quality alone where the call is the converted base
    /// and the reference has no cytosine), and only the informative input keeps its counts there.
    /// Everywhere else ordinary duplex rules apply and no input keeps methylation counts.
    ///
    /// `a` is the first (AB) input, `b` the second (BA) input, both one base long: `a` has
    /// quality 30 and 5 reads, `b` quality 25 and 3 reads, and neither has errors, so the
    /// approximate duplex error count is 0 on agreement and the losing input's depth on
    /// disagreement. Evidence is `(informative, unconverted, converted)`; the inputs' own flags
    /// are the reference's and do not decide a two-strand call.
    #[rstest]
    #[case::x_unmethylated_c_site(CToT, strand(b'T', (true, 0, 5)), strand(b'C', (false, 0, 0)), call(b'C', 55, 0, (true, 0, 5)))]
    #[case::x_methylated_c_site(CToT, strand(b'C', (true, 5, 0)), strand(b'C', (false, 0, 0)), call(b'C', 55, 0, (true, 5, 0)))]
    #[case::x_unmethylated_g_site(CToT, strand(b'G', (false, 0, 0)), strand(b'A', (true, 0, 3)), call(b'G', 55, 0, (true, 0, 3)))]
    #[case::x_methylated_g_site(CToT, strand(b'G', (false, 0, 0)), strand(b'G', (true, 3, 0)), call(b'G', 55, 0, (true, 3, 0)))]
    #[case::y_unmethylated_g_site(GToA, strand(b'A', (true, 0, 5)), strand(b'G', (false, 0, 0)), call(b'G', 55, 0, (true, 0, 5)))]
    #[case::y_unmethylated_c_site(GToA, strand(b'C', (false, 0, 0)), strand(b'T', (true, 0, 3)), call(b'C', 55, 0, (true, 0, 3)))]
    #[case::molecule_c_not_in_reference(CToT, strand(b'T', (false, 0, 5)), strand(b'C', (false, 0, 0)), call(b'C', 25, 0, (true, 0, 5)))]
    #[case::methylated_molecule_c_not_in_reference(CToT, strand(b'C', (false, 5, 0)), strand(b'C', (false, 0, 0)), call(b'C', 55, 0, (true, 5, 0)))]
    #[case::molecule_g_not_in_reference(GToA, strand(b'A', (false, 0, 5)), strand(b'G', (false, 0, 0)), call(b'G', 25, 0, (true, 0, 5)))]
    #[case::molecule_c_not_in_reference_confirmed_by_first(GToA, strand(b'C', (false, 0, 0)), strand(b'T', (false, 0, 3)), call(b'C', 30, 0, (true, 0, 3)))]
    #[case::other_strand_counts_cleared(CToT, strand(b'T', (true, 0, 5)), strand(b'C', (false, 1, 1)), call(b'C', 55, 0, (true, 0, 5)))]
    #[case::c_to_t_variant(CToT, strand(b'T', (true, 0, 5)), strand(b'T', (false, 0, 0)), call(b'T', 55, 0, (false, 0, 0)))]
    #[case::strand_disagreement(CToT, strand(b'T', (true, 0, 5)), strand(b'A', (false, 0, 0)), call(b'T', 5, 3, (false, 0, 0)))]
    #[case::third_base_at_c_site(CToT, strand(b'A', (true, 0, 0)), strand(b'C', (false, 0, 0)), call(b'A', 5, 3, (false, 0, 0)))]
    #[case::c_g_conflict(CToT, strand(b'G', (false, 2, 0)), strand(b'C', (false, 0, 0)), call(b'G', 5, 3, (false, 0, 0)))]
    fn test_duplex_methylation_calls_the_informative_strand(
        #[case] a_pattern: crate::methylation::ConversionPattern,
        #[case] a_input: StrandInput,
        #[case] b_input: StrandInput,
        #[case] expected: DuplexCall,
    ) {
        let b_pattern = if a_pattern == CToT { GToA } else { CToT };
        let a = make_ss_consensus_with_methylation(
            vec![a_input.base],
            vec![30],
            vec![5],
            a_pattern,
            vec![evidence_at(a_input.evidence)],
        );
        let b = make_ss_consensus_with_methylation(
            vec![b_input.base],
            vec![25],
            vec![3],
            b_pattern,
            vec![evidence_at(b_input.evidence)],
        );

        let duplex = DuplexConsensusCaller::duplex_consensus(Some(&a), Some(&b), None)
            .expect("duplex consensus");

        assert_eq!(char::from(duplex.bases[0]), char::from(expected.base), "duplex base");
        assert_eq!(duplex.quals[0], expected.qual, "duplex quality");
        assert_eq!(duplex.errors[0], expected.errors, "approximate duplex error count");
        // The record's cu/ct are the strands' counts summed; a call is informative on one strand.
        let strands: Vec<_> = [&duplex.ab_consensus, duplex.ba_consensus.as_ref().unwrap()]
            .iter()
            .map(|c| c.methylation.as_ref().unwrap().evidence[0].clone())
            .collect();
        let combined = (
            strands.iter().any(|e| e.informative),
            strands.iter().map(|e| e.unconverted_count).sum::<u32>(),
            strands.iter().map(|e| e.converted_count).sum::<u32>(),
        );
        assert_eq!(combined, expected.evidence, "combined evidence");
        assert!(
            strands.iter().filter(|e| e.unconverted_count + e.converted_count > 0).count() <= 1,
            "at most one strand keeps counts at a position"
        );
    }

    /// A no-call in either input masks the duplex base, as in fgbio.
    #[test]
    fn test_duplex_methylation_no_call_masks() {
        let a = make_ss_consensus_with_methylation(
            vec![b'T'],
            vec![30],
            vec![5],
            CToT,
            vec![evidence_at((true, 0, 5))],
        );
        let b = make_ss_consensus_with_methylation(
            vec![b'N'],
            vec![25],
            vec![3],
            GToA,
            vec![evidence_at((false, 0, 0))],
        );

        let duplex = DuplexConsensusCaller::duplex_consensus(Some(&a), Some(&b), None).unwrap();

        assert_eq!(duplex.bases[0], b'N');
        assert_eq!(duplex.quals[0], MIN_PHRED);
    }

    /// With source reads, the informative strand's reads are compared with the call and the
    /// other strand's reads with the confirmed base, so an unmethylated site has no errors.
    #[test]
    fn test_duplex_methylation_errors_use_each_strands_expectation() {
        let source_read = |base: u8, flags: u16| SourceRead {
            original_idx: 0,
            bases: vec![base],
            quals: vec![30],
            simplified_cigar: vec![(noodles::sam::alignment::record::cigar::op::Kind::Match, 1)],
            flags,
            ref_id: 0,
            alignment_start: 0,
            original_cigar: vec![(noodles::sam::alignment::record::cigar::op::Kind::Match, 1)],
            name_hash: 0,
        };
        let r1 = flags::PAIRED | flags::FIRST_SEGMENT;
        let r2 = flags::PAIRED | flags::LAST_SEGMENT;
        // AB-R1 reads show the conversion (T); BA-R2 reads show the reference base (C).
        let mut sources: Vec<SourceRead> = (0..5).map(|_| source_read(b'T', r1)).collect();
        sources.extend((0..3).map(|_| source_read(b'C', r2)));
        let a = make_ss_consensus_with_methylation(
            vec![b'T'],
            vec![30],
            vec![5],
            CToT,
            vec![evidence_at((true, 0, 5))],
        );
        let b = make_ss_consensus_with_methylation(
            vec![b'C'],
            vec![25],
            vec![3],
            GToA,
            vec![evidence_at((false, 0, 0))],
        );

        let duplex =
            DuplexConsensusCaller::duplex_consensus(Some(&a), Some(&b), Some(&sources)).unwrap();

        assert_eq!(duplex.bases[0], b'C', "the confirmed molecule base");
        assert_eq!(duplex.errors[0], 0);

        // Each source read is an error only against its own strand's expectation: an AB-R1
        // read showing C (expected the call, T) and a BA-R2 read showing T (expected the
        // reference, C) are errors; neither would be under a single expected base.
        sources.push(source_read(b'C', r1));
        sources.push(source_read(b'T', r2));
        let duplex =
            DuplexConsensusCaller::duplex_consensus(Some(&a), Some(&b), Some(&sources)).unwrap();
        assert_eq!(duplex.bases[0], b'C');
        assert_eq!(duplex.errors[0], 2);
    }

    #[test]
    fn test_duplex_em_seq_no_methylation_normal_disagree() {
        // Without methylation annotations, C/T disagreement is a real error (penalized)
        let ab = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'T'],
            quals: vec![30],
            depths: vec![5],
            errors: vec![0],
            source_reads: None,
            methylation: None,
        };
        let ba = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'C'],
            quals: vec![25],
            depths: vec![3],
            errors: vec![0],
            source_reads: None,
            methylation: None,
        };

        let result = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None);
        let duplex = result.expect("Should produce duplex consensus");

        // Without methylation, C/T is a disagreement: take higher qual base (T at 30)
        assert_eq!(duplex.bases[0], b'T');
        // Quality = abs(30 - 25) = 5
        assert_eq!(duplex.quals[0], 5);
        assert!(duplex.ab_consensus.methylation.is_none());
        assert!(duplex.ba_consensus.as_ref().unwrap().methylation.is_none());
    }

    /// Duplex X record over a C-site (offset 0, unmethylated on the C->T strand) and a
    /// G-site (offset 1, methylated on the G->A strand). SEQ is the molecule's sequence (the
    /// converted T at offset 0 is restored to C) and MM lists `C+m?` (C->T strand) then
    /// `G-m?` (G->A strand), with MN equal to the SEQ length.
    ///
    /// Under TAPs a converted base means methylated, so ML is inverted while SEQ and MM are the
    /// same.
    #[rstest]
    #[case::em_seq(crate::MethylationMode::EmSeq, [0u8, 255])]
    #[case::taps(crate::MethylationMode::Taps, [255u8, 0])]
    fn test_duplex_methylation_tag_emission(
        #[case] mode: crate::MethylationMode,
        #[case] expected_ml: [u8; 2],
    ) {
        let ab = make_ss_consensus_with_methylation(
            vec![b'T', b'G'],
            vec![30, 30],
            vec![5, 5],
            CToT,
            vec![evidence_at((true, 0, 5)), evidence_at((false, 0, 0))],
        );
        let ba = make_ss_consensus_with_methylation(
            vec![b'C', b'G'],
            vec![25, 25],
            vec![3, 3],
            GToA,
            vec![evidence_at((false, 0, 0)), evidence_at((true, 3, 0))],
        );
        let duplex = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None).unwrap();

        let mut builder = UnmappedSamBuilder::new();
        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::R1,
            "UMI123",
            &[],
            &[],
            false,
            "consensus",
            "RG1",
            true,
            mode,
            None,
            None,
        )
        .unwrap();
        let records = ParsedBamRecord::parse_all(&output.data);
        let rec = &records[0];

        assert_eq!(String::from_utf8_lossy(&rec.bases), "CG", "SEQ");
        let string_tag =
            |tag: SamTag| rec.get_string_tag(tag).map(|v| String::from_utf8_lossy(&v).into_owned());
        assert_eq!(string_tag(SamTag::MM).as_deref(), Some("C+m?,0;G-m?,0;"), "MM");
        assert_eq!(rec.get_u8_array_tag(SamTag::ML), Some(expected_ml.to_vec()), "ML");
        assert_eq!(string_tag(SamTag::AM_BASES).as_deref(), Some("C+m?,0;"), "am");
        assert_eq!(string_tag(SamTag::BM_BASES).as_deref(), Some("G-m?,0;"), "bm");
        assert_eq!(rec.get_int_tag(SamTag::MN), Some(2), "MN");
        // Counts are always written.
        assert_eq!(rec.get_i16_array_tag(SamTag::CU), Some(vec![0, 3]), "cu");
        assert_eq!(rec.get_i16_array_tag(SamTag::CT), Some(vec![5, 0]), "ct");
        assert_eq!(rec.get_i16_array_tag(SamTag::AT), Some(vec![5, 0]), "at");
        assert_eq!(rec.get_i16_array_tag(SamTag::BU), Some(vec![0, 3]), "bu");
    }

    /// Per-strand consensus bases (`ac`/`bc`) follow the duplex SEQ convention: each strand's
    /// confirmed informative positions are restored, so a strand that saw a conversion agrees
    /// with the strand that confirms the reference base. Otherwise
    /// `filter --require-single-strand-agreement` would mask every unmethylated site.
    #[test]
    fn test_duplex_methylation_per_strand_bases_agree_at_conversions() {
        // Offset 0: unmethylated C on the C->T strand (AB reads T, BA confirms C).
        // Offset 1: methylated G-site on the G->A strand (both read G).
        let ab = make_ss_consensus_with_methylation(
            vec![b'T', b'G'],
            vec![30, 30],
            vec![5, 5],
            CToT,
            vec![evidence_at((true, 0, 5)), evidence_at((false, 0, 0))],
        );
        let ba = make_ss_consensus_with_methylation(
            vec![b'C', b'G'],
            vec![25, 25],
            vec![3, 3],
            GToA,
            vec![evidence_at((false, 0, 0)), evidence_at((true, 3, 0))],
        );
        let duplex = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None).unwrap();

        let mut builder = UnmappedSamBuilder::new();
        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::R1,
            "UMI123",
            &[],
            &[],
            true, // per-base tags
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::EmSeq,
            None,
            None,
        )
        .unwrap();
        let rec = &ParsedBamRecord::parse_all(&output.data)[0];
        assert_eq!(rec.get_string_tag(SamTag::AC).as_deref(), Some(&b"CG"[..]), "ac");
        assert_eq!(rec.get_string_tag(SamTag::BC_BASES).as_deref(), Some(&b"CG"[..]), "bc");

        // Single-strand agreement keeps both sites.
        let mut raw = output.data[4..].to_vec();
        let thresholds = crate::FilterThresholds {
            min_reads: 1,
            max_read_error_rate: 1.0,
            max_base_error_rate: 1.0,
        };
        let masked = crate::filter::mask_duplex_bases(
            &mut raw,
            &thresholds,
            &thresholds,
            &thresholds,
            None,
            true,
        )
        .unwrap();
        assert_eq!(masked, 0, "a confirmed conversion is strand agreement");
    }

    /// A single-strand (AB-only) duplex record has no second strand to confirm the molecule, so
    /// it calls like simplex: only the reference-informative positions keep counts (offset 1 is
    /// a `T` the reference does not mark, and its counts are dropped). It follows the duplex
    /// output convention: SEQ is restored at those positions and MM/ML describe it, with
    /// `bD = 0` marking that no second strand confirmed the genotype.
    #[test]
    fn test_duplex_single_strand_methylation_restores_seq() {
        let ab = make_ss_consensus_with_methylation(
            vec![b'T', b'T'],
            vec![30, 30],
            vec![5, 5],
            CToT,
            vec![evidence_at((true, 0, 5)), evidence_at((false, 0, 4))],
        );
        let duplex = DuplexConsensusCaller::duplex_consensus(Some(&ab), None, None).unwrap();

        let mut builder = UnmappedSamBuilder::new();
        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::R1,
            "UMI123",
            &[],
            &[],
            false,
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::EmSeq,
            None,
            None,
        )
        .unwrap();
        let rec = &ParsedBamRecord::parse_all(&output.data)[0];
        let string_tag =
            |tag: SamTag| rec.get_string_tag(tag).map(|v| String::from_utf8_lossy(&v).into_owned());

        assert_eq!(String::from_utf8_lossy(&rec.bases), "CT", "SEQ");
        assert_eq!(string_tag(SamTag::MM).as_deref(), Some("C+m?,0;"), "MM");
        assert_eq!(rec.get_u8_array_tag(SamTag::ML), Some(vec![0]), "ML");
        assert_eq!(rec.get_int_tag(SamTag::MN), Some(2), "MN");
        assert_eq!(string_tag(SamTag::AM_BASES).as_deref(), Some("C+m?,0;"), "am");
        assert_eq!(string_tag(SamTag::BM_BASES), None, "bm");
        assert_eq!(rec.get_i16_array_tag(SamTag::AT), Some(vec![5, 0]), "at");
        assert_eq!(rec.get_i16_array_tag(SamTag::CT), Some(vec![5, 0]), "ct");
        assert_eq!(rec.get_int_tag(SamTag::BD), Some(0), "bD");
    }

    /// A BA-only duplex record (the BA consensus stored in `ab_consensus`) is restored from
    /// that strand and reports it on the bottom-strand tags: `bm`/`bu`/`bt`, no `am`/`au`/`at`.
    #[test]
    fn test_duplex_ba_only_methylation_restores_seq() {
        // Offset 1: an unmethylated G-site on the G->A strand, read as the converted A.
        let ba = make_ss_consensus_with_methylation(
            vec![b'A', b'A'],
            vec![30, 30],
            vec![5, 5],
            GToA,
            vec![evidence_at((false, 0, 0)), evidence_at((true, 0, 5))],
        );
        let duplex = DuplexConsensusCaller::duplex_consensus(None, Some(&ba), None).unwrap();
        assert!(duplex.is_ba_only, "the BA-only shape the caller emits");

        let mut builder = UnmappedSamBuilder::new();
        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::R1,
            "UMI123",
            &[],
            &[],
            false,
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::EmSeq,
            None,
            None,
        )
        .unwrap();
        let rec = &ParsedBamRecord::parse_all(&output.data)[0];
        let string_tag =
            |tag: SamTag| rec.get_string_tag(tag).map(|v| String::from_utf8_lossy(&v).into_owned());

        assert_eq!(String::from_utf8_lossy(&rec.bases), "AG", "SEQ restored at the G-site");
        assert_eq!(string_tag(SamTag::MM).as_deref(), Some("G-m?,0;"), "MM");
        assert_eq!(rec.get_u8_array_tag(SamTag::ML), Some(vec![0]), "ML");
        assert_eq!(string_tag(SamTag::BM_BASES).as_deref(), Some("G-m?,0;"), "bm");
        assert_eq!(string_tag(SamTag::AM_BASES), None, "am");
        assert_eq!(rec.get_i16_array_tag(SamTag::BT), Some(vec![0, 5]), "bt");
        assert_eq!(rec.get_i16_array_tag(SamTag::AT), None, "at");
        assert_eq!(rec.get_int_tag(SamTag::BD), Some(0), "bD");
    }

    /// Positions one strand cannot confirm are never restored. The AB strand is longer than
    /// the BA strand, so the record is truncated to the shorter one; at offset 0 the AB
    /// consensus is a no-call over split evidence while BA shows `C`, so the duplex base is `N`,
    /// the site is no call (its counts are cleared), and MM skips it. Offset 1 is a confirmed
    /// conversion and is restored.
    #[test]
    fn test_duplex_methylation_one_strand_no_call_is_not_restored() {
        let ab = make_ss_consensus_with_methylation(
            vec![b'N', b'T', b'A'],
            vec![MIN_PHRED, 30, 30],
            vec![2, 5, 5],
            CToT,
            vec![evidence_at((true, 1, 1)), evidence_at((true, 0, 5)), evidence_at((false, 0, 0))],
        );
        let ba = make_ss_consensus_with_methylation(
            vec![b'C', b'C'],
            vec![25, 25],
            vec![3, 3],
            GToA,
            vec![evidence_at((false, 0, 0)), evidence_at((false, 0, 0))],
        );
        let duplex = DuplexConsensusCaller::duplex_consensus(Some(&ab), Some(&ba), None).unwrap();

        let mut builder = UnmappedSamBuilder::new();
        let mut read_name_buf = Vec::new();
        let mut output = ConsensusOutput::default();
        DuplexConsensusCaller::duplex_read_into(
            &mut builder,
            &mut read_name_buf,
            &mut output,
            &duplex,
            ReadType::R1,
            "UMI123",
            &[],
            &[],
            false,
            "consensus",
            "RG1",
            true,
            crate::MethylationMode::EmSeq,
            None,
            None,
        )
        .unwrap();
        let rec = &ParsedBamRecord::parse_all(&output.data)[0];

        assert_eq!(String::from_utf8_lossy(&rec.bases), "NC", "SEQ");
        assert_eq!(
            rec.get_string_tag(SamTag::MM).map(|v| String::from_utf8_lossy(&v).into_owned()),
            Some("C+m?,0;".to_string()),
            "MM"
        );
        assert_eq!(rec.get_u8_array_tag(SamTag::ML), Some(vec![0]), "ML");
        assert_eq!(rec.get_int_tag(SamTag::MN), Some(2), "MN");
        assert_eq!(rec.get_i16_array_tag(SamTag::AU), Some(vec![0, 0]), "au");
        assert_eq!(rec.get_i16_array_tag(SamTag::AT), Some(vec![0, 5]), "at");
    }

    /// A full duplex molecule through the caller: the top strand (`/A`, R1 forward) and the
    /// bottom strand (`/B`, R1 reverse), three read pairs each, all unmethylated over the
    /// window `CCCAAAAGGT` (top-strand C at offsets 0-2, bottom-strand C at reference G 7-8).
    ///
    /// Duplex R1 combines AB-R1 (forward, `TTTAAAAGGT`) with BA-R2 (forward, `CCCAAAAAAT`):
    /// AB-R1 carries the call at offsets 0-2, BA-R2 at 7-8. Duplex R2 combines AB-R2 with
    /// BA-R1, both reverse-aligned (read orientation `ACCTTTTAAA` and `ATTTTTTGGG`): AB-R2
    /// carries the call at 7-9, BA-R1 at 1-2. Each record's SEQ is the molecule's sequence in
    /// read orientation (`CCCAAAAGGT` and its reverse complement `ACCTTTTGGG`), with every
    /// informative site listed as unmethylated in MM/ML.
    #[test]
    fn test_duplex_em_seq_full_molecule_calls_each_strand() -> Result<()> {
        use crate::methylation::tests::TestRef;
        use std::sync::Arc;

        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(b"CCCAAAAGGT");
        ref_seq.extend_from_slice(&[b'N'; 20]);

        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1, 1, 1],
            0,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;
        caller.set_reference(
            Arc::new(TestRef::new(&[("chr1", &ref_seq)])),
            Arc::new(vec!["chr1".to_string()]),
            crate::MethylationMode::EmSeq,
        );

        let mut b = SamBuilder::new();
        let mut read = |name: &[u8], mi: &[u8], read_flags: u16, seq: &[u8]| {
            b.clear();
            b.ref_id(0)
                .pos(99)
                .flags(read_flags)
                .mate_ref_id(0)
                .mate_pos(99)
                .read_name(name)
                .cigar_ops(&[encode_op(0, 10)])
                .sequence(seq)
                .qualities(&[30u8; 10]);
            b.add_string_tag(SamTag::MI, mi);
            b.add_string_tag(SamTag::RG, b"A");
            b.build()
        };
        let top = b"TTTAAAAGGT"; // converted top strand, genomic orientation
        let bottom = b"CCCAAAAAAT"; // converted bottom strand, genomic orientation
        let mut reads = Vec::new();
        for i in 0..3_u8 {
            let a_name = [b'a', i];
            let b_name = [b'b', i];
            reads.push(read(
                &a_name,
                b"foo/A",
                flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE,
                top,
            ));
            reads.push(read(
                &a_name,
                b"foo/A",
                flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE,
                top,
            ));
            reads.push(read(
                &b_name,
                b"foo/B",
                flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE,
                bottom,
            ));
            reads.push(read(
                &b_name,
                b"foo/B",
                flags::PAIRED | flags::LAST_SEGMENT | flags::MATE_REVERSE,
                bottom,
            ));
        }

        let output = caller.consensus_reads(reads)?;
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 2);
        let r1 = records.iter().find(|r| r.flag & flags::FIRST_SEGMENT != 0).unwrap();
        let r2 = records.iter().find(|r| r.flag & flags::LAST_SEGMENT != 0).unwrap();

        assert_eq!(String::from_utf8_lossy(&r1.bases), "CCCAAAAGGT", "duplex R1 SEQ");
        assert_eq!(String::from_utf8_lossy(&r2.bases), "ACCTTTTGGG", "duplex R2 SEQ");
        let mm = |r: &ParsedBamRecord| {
            r.get_string_tag(SamTag::MM).map(|v| String::from_utf8_lossy(&v).into_owned())
        };
        assert_eq!(mm(r1).as_deref(), Some("C+m?,0,0,0;G-m?,0,0;"), "duplex R1 MM");
        assert_eq!(mm(r2).as_deref(), Some("C+m?,0,0;G-m?,0,0,0;"), "duplex R2 MM");
        assert_eq!(r1.get_u8_array_tag(SamTag::ML), Some(vec![0; 5]), "duplex R1 ML");
        assert_eq!(r2.get_u8_array_tag(SamTag::ML), Some(vec![0; 5]), "duplex R2 ML");
        assert_eq!(r1.get_int_tag(SamTag::MN), Some(10), "duplex R1 MN");
        assert_eq!(r2.get_int_tag(SamTag::MN), Some(10), "duplex R2 MN");
        assert_eq!(
            r1.get_i16_array_tag(SamTag::CT),
            Some(vec![3, 3, 3, 0, 0, 0, 0, 3, 3, 0]),
            "duplex R1 converted counts"
        );
        assert_eq!(
            r2.get_i16_array_tag(SamTag::CT),
            Some(vec![0, 3, 3, 0, 0, 0, 0, 3, 3, 3]),
            "duplex R2 converted counts"
        );
        Ok(())
    }

    /// The alignment fields of an unmapped read say nothing about its bases, so an end built from
    /// unmapped reads is the same whether they have no position, that of their mate, or even a
    /// CIGAR. With reads of both strands it has the molecule's sequence and calls. With reads of
    /// one strand it keeps the converted bases and has no calls, as it has no reference position.
    ///
    /// The molecule `GCATCGGATC` (in R2 orientation) is unmethylated: `/A` R2 shows its `G` as
    /// `A`, and `/B` R1 its `C` as `T`.
    #[rstest]
    #[case::both_strands(&["foo/A", "foo/B"], "GCATCGGATC", Some("C+m?,0,0,0;G-m?,0,0,0;"),
        [2, 2, 0, 0, 2, 2, 2, 0, 0, 2])]
    #[case::one_strand(&["foo/A"], "ACATCAAATC", None, [0; 10])]
    fn test_duplex_em_seq_ignores_the_placement_of_unmapped_reads(
        #[case] strands: &[&str],
        #[case] bases: &str,
        #[case] modifications: Option<&str>,
        #[case] converted: [i16; 10],
        #[values((-1, None), (0, None), (0, Some(10)))] placement: (i32, Option<usize>),
    ) -> Result<()> {
        use crate::methylation::tests::TestRef;
        use std::sync::Arc;

        let call = |(ref_id, aligned): (i32, Option<usize>)| {
            let mut caller = DuplexConsensusCaller::new(
                "consensus".to_string(),
                "RG1".to_string(),
                vec![1, 1, 0],
                0,
                true,
                false,
                None,
                None,
                false,
                45,
                40,
            )?;
            let ref_seq = [vec![b'N'; 99], b"CCCAAAAGGT".to_vec(), vec![b'N'; 20]].concat();
            caller.set_reference(
                Arc::new(TestRef::new(&[("chr1", &ref_seq)])),
                Arc::new(vec!["chr1".to_string()]),
                crate::MethylationMode::EmSeq,
            );
            let mut reads = Vec::new();
            for (name, &mi) in
                ["q0", "q1"].iter().flat_map(|name| strands.iter().map(move |mi| (name, mi)))
            {
                let (mapped_segment, unmapped_segment, mapped_bases, unmapped_bases) =
                    if mi == "foo/A" {
                        (flags::FIRST_SEGMENT, flags::LAST_SEGMENT, b"TTTAAAAGGT", b"ACATCAAATC")
                    } else {
                        (flags::LAST_SEGMENT, flags::FIRST_SEGMENT, b"CCCAAAAAAT", b"GTATTGGATT")
                    };
                let unmapped_cigar: Vec<u32> =
                    aligned.iter().map(|&len| encode_op(0, len)).collect();
                for (read_flags, ref_id, cigar, seq) in [
                    (
                        mapped_segment | flags::MATE_UNMAPPED,
                        0,
                        &[encode_op(0, 10)][..],
                        mapped_bases,
                    ),
                    (unmapped_segment | flags::UNMAPPED, ref_id, &unmapped_cigar, unmapped_bases),
                ] {
                    let mut b = SamBuilder::new();
                    b.ref_id(ref_id)
                        .pos(if ref_id < 0 { -1 } else { 99 })
                        .flags(flags::PAIRED | read_flags)
                        .mate_ref_id(0)
                        .mate_pos(99)
                        .read_name(name.as_bytes())
                        .cigar_ops(cigar)
                        .sequence(seq)
                        .qualities(&[30u8; 10]);
                    b.add_string_tag(SamTag::MI, mi.as_bytes());
                    b.add_string_tag(SamTag::RG, b"A");
                    reads.push(b.build());
                }
            }
            anyhow::Ok(caller.consensus_reads(reads)?.data)
        };

        let output = call(placement)?;
        assert_eq!(output, call((0, None))?, "the unmapped reads placed at their mates");
        let records = ParsedBamRecord::parse_all(&output);
        let r2 = records.iter().find(|r| r.flag & flags::LAST_SEGMENT != 0).unwrap();
        assert_eq!(String::from_utf8_lossy(&r2.bases), bases);
        let text = |tag| r2.get_string_tag(tag).map(|v| String::from_utf8_lossy(&v).into_owned());
        assert_eq!(text(SamTag::MM).as_deref(), modifications);
        assert_eq!(text(SamTag::AC).as_deref(), Some(bases), "the /A bases");
        assert_eq!(text(SamTag::BC_BASES).as_deref(), modifications.map(|_| bases), "the /B bases");
        assert_eq!(r2.get_i16_array_tag(SamTag::CT), Some(converted.to_vec()));
        assert_eq!(r2.get_i16_array_tag(SamTag::CU), Some(vec![0; 10]));
        Ok(())
    }

    /// Regression test: when a UMI group has only B-strand reads (no A-strand) with
    /// methylation enabled, the output must use bottom-strand methylation tags
    /// (bm/bu/bt), not top-strand (am/au/at), because the consensus is derived from
    /// bottom-strand data.
    ///
    /// The bug: the BA-only branch in `consensus_reads()` passed BA data in the
    /// first (AB) argument of `duplex_consensus()`, which sets `is_ba_only=false`
    /// and causes `duplex_read_into()` to emit top-strand methylation tags.
    #[test]
    fn test_duplex_ba_only_methylation_tags_use_bottom_strand() -> Result<()> {
        use crate::methylation::tests::TestRef;
        use std::sync::Arc;

        // Reference at 1-based positions 100-109 is GGGGGGGGGG. A B-strand (bottom)
        // read aligned forward at 100 reading CCCCCCCCCC is the bottom strand's view
        // of a ref-C-on-bottom-strand (ref-G on top). Unconverted C → methylation
        // evidence on the bottom strand.
        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(b"GGGGGGGGGG");

        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1, 1, 0], // min total=1, AB=1, BA=0 (allow BA single-strand)
            0,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;
        caller.set_reference(
            Arc::new(TestRef::new(&[("chr1", &ref_seq)])),
            Arc::new(vec!["chr1".to_string()]),
            crate::MethylationMode::EmSeq,
        );

        // 3 B-strand pairs: R1 reverse-complemented (fgbio BA-R1 convention),
        // R2 forward. Both sequences become CCCCCCCCCC in the query-sequence field
        // such that the aligned BA-strand view produces unconverted-C evidence.
        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[30u8; 10];
        let mut b = SamBuilder::new();
        let reads: Vec<RawRecord> = (1..=3_u8)
            .flat_map(|i| {
                let name = [b'q', i];
                let ba_r1 = {
                    b.clear();
                    b.ref_id(0)
                        .pos(99)
                        .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE)
                        .mate_ref_id(0)
                        .mate_pos(99)
                        .read_name(&name)
                        .cigar_ops(cigar_10m)
                        .sequence(b"GGGGGGGGGG")
                        .qualities(quals);
                    b.add_string_tag(SamTag::MI, b"foo/B");
                    b.add_string_tag(SamTag::RG, b"A");
                    b.build()
                };
                let ba_r2 = {
                    b.clear();
                    b.ref_id(0)
                        .pos(99)
                        .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::MATE_REVERSE)
                        .mate_ref_id(0)
                        .mate_pos(99)
                        .read_name(&name)
                        .cigar_ops(cigar_10m)
                        .sequence(b"CCCCCCCCCC")
                        .qualities(quals);
                    b.add_string_tag(SamTag::MI, b"foo/B");
                    b.add_string_tag(SamTag::RG, b"A");
                    b.build()
                };
                vec![ba_r1, ba_r2]
            })
            .collect();

        let result = caller.consensus_reads(reads)?;
        assert_eq!(result.count, 2, "Should produce 2 consensus reads from B-only");

        let records = ParsedBamRecord::parse_all(&result.data);

        // BA-only consensus: per-strand methylation evidence arrays must use
        // bottom-strand tags (bu/bt), not top-strand (au/at). The bug path emits
        // au/at because it incorrectly sets is_ba_only=false.
        for rec in &records {
            assert!(
                rec.get_i16_array_tag(SamTag::BU).is_some(),
                "BA-only consensus must have bu tag (bottom-strand unconverted counts)"
            );
            assert!(
                rec.get_i16_array_tag(SamTag::BT).is_some(),
                "BA-only consensus must have bt tag (bottom-strand converted counts)"
            );
            assert!(
                rec.get_i16_array_tag(SamTag::AU).is_none(),
                "BA-only consensus must NOT have au tag (no top-strand data)"
            );
            assert!(
                rec.get_i16_array_tag(SamTag::AT).is_none(),
                "BA-only consensus must NOT have at tag (no top-strand data)"
            );
        }

        Ok(())
    }

    /// Regression test: BA-only consensus must map output R1 to BA-R1 and output R2 to
    /// BA-R2, i.e. each output read is built from the input reads of the same end.
    ///
    /// The full-duplex pairing (AB-R1 + BA-R2 → R1, AB-R2 + BA-R1 → R2) holds only while
    /// both strand groups are present. fgbio does not extend it to a lone group: it takes
    /// the sole group as its "AB" side, so output R1 comes from that group's R1s whether
    /// it is `/A` or `/B`. Mapping BA-R2 → R1 keeps output R1 on a single physical strand
    /// across molecules, but places the opposite end of the molecule in R1 for `/B`-only
    /// molecules and does not reproduce fgbio.
    #[test]
    fn test_duplex_ba_only_mate_pair_mapping() -> Result<()> {
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1, 1, 0], // min total=1, AB=1, BA=0 (allow BA single-strand)
            0,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        // BA-R1 (reverse_complement=true) stored "GGGGGGGGGG" → aligned "CCCCCCCCCC".
        // BA-R2 (reverse_complement=false) stored "AAAAAAAAAA" → aligned "AAAAAAAAAA".
        // Distinguishable sequences let us verify which BA read each output slot
        // derives from.
        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[30u8; 10];
        let mut b = SamBuilder::new();
        let reads: Vec<RawRecord> = (1..=3_u8)
            .flat_map(|i| {
                let name = [b'q', i];
                let ba_r1 = {
                    b.clear();
                    b.ref_id(0)
                        .pos(99)
                        .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE)
                        .mate_ref_id(0)
                        .mate_pos(99)
                        .read_name(&name)
                        .cigar_ops(cigar_10m)
                        .sequence(b"GGGGGGGGGG")
                        .qualities(quals);
                    b.add_string_tag(SamTag::MI, b"foo/B");
                    b.add_string_tag(SamTag::RG, b"A");
                    b.build()
                };
                let ba_r2 = {
                    b.clear();
                    b.ref_id(0)
                        .pos(99)
                        .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::MATE_REVERSE)
                        .mate_ref_id(0)
                        .mate_pos(99)
                        .read_name(&name)
                        .cigar_ops(cigar_10m)
                        .sequence(b"AAAAAAAAAA")
                        .qualities(quals);
                    b.add_string_tag(SamTag::MI, b"foo/B");
                    b.add_string_tag(SamTag::RG, b"A");
                    b.build()
                };
                vec![ba_r1, ba_r2]
            })
            .collect();

        let result = caller.consensus_reads(reads)?;
        assert_eq!(result.count, 2, "Should produce 2 consensus reads from B-only");

        let records = ParsedBamRecord::parse_all(&result.data);
        assert_eq!(records.len(), 2);

        let r1 = records
            .iter()
            .find(|r| r.flag & flags::FIRST_SEGMENT != 0)
            .expect("Should have a FIRST_SEGMENT record");
        let r2 = records
            .iter()
            .find(|r| r.flag & flags::LAST_SEGMENT != 0)
            .expect("Should have a LAST_SEGMENT record");

        assert_eq!(
            r1.bases, b"CCCCCCCCCC",
            "Output R1 bases should match BA-R1 consensus (CCCCCCCCCC)"
        );
        assert_eq!(
            r2.bases, b"AAAAAAAAAA",
            "Output R2 bases should match BA-R2 consensus (AAAAAAAAAA)"
        );

        Ok(())
    }

    /// Builds `count` read pairs on one strand group, all with the same CIGAR.
    ///
    /// `mi` picks the strand group (`foo/A` or `foo/B`); the flags follow the
    /// expected orientations (AB-R1 +, AB-R2 -, BA-R1 -, BA-R2 +).
    fn single_strand_pairs(
        b: &mut SamBuilder,
        mi: &[u8],
        cigar: &[u32],
        name_prefix: u8,
        count: u8,
    ) -> Vec<RawRecord> {
        let is_ab = mi.ends_with(b"/A");
        let quals = &[30u8; 10];
        (0..count)
            .flat_map(|i| {
                let name = [name_prefix, b'0' + i];
                let (r1_flags, r2_flags) = if is_ab {
                    (
                        flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE,
                        flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE,
                    )
                } else {
                    (
                        flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE,
                        flags::PAIRED | flags::LAST_SEGMENT | flags::MATE_REVERSE,
                    )
                };
                [r1_flags, r2_flags]
                    .into_iter()
                    .map(|flg| {
                        b.clear();
                        b.ref_id(0)
                            .pos(99)
                            .flags(flg)
                            .mate_ref_id(0)
                            .mate_pos(99)
                            .read_name(&name)
                            .cigar_ops(cigar)
                            .sequence(b"ACGTACGTAC")
                            .qualities(quals);
                        b.add_string_tag(SamTag::MI, mi);
                        b.add_string_tag(SamTag::RG, b"A");
                        b.build()
                    })
                    .collect::<Vec<_>>()
            })
            .collect()
    }

    /// Regression test: the single-strand arms must re-check `--min-reads` against
    /// the POST-alignment-filter depths, as the both-strand arm does and as fgbio
    /// does for every molecule.
    ///
    /// `has_minimum_number_of_reads` runs on the raw pre-filter counts, and
    /// `filter_by_alignment` (fgbio's `filterToMostCommonAlignment`) can drop reads
    /// after it passed — the exact case fgbio's own comment calls out at
    /// `DuplexConsensusCaller.scala:224` ("Even though we had enough reads going
    /// into consensus calling, we can lose some in the process (e.g. to CIGAR
    /// filtering)"). fgbio applies `duplexHasMinimumNumberOfReads` to every emitted
    /// consensus, so single-strand molecules are not exempt there.
    ///
    /// Here five single-strand pairs clear a `5,3,0` threshold on the raw counts,
    /// but two carry a `5M1I4M` CIGAR that is neither a prefix of nor prefixed by
    /// `10M`, so the most-common-alignment group keeps only three — below
    /// `min_total_reads = 5`. Without the re-check the molecule still emitted a
    /// consensus pair, silently violating the configured threshold. The `3,3,0`
    /// case is the control: the same three survivors clear that threshold and must
    /// still be emitted, with `aD` pinning that the pair really was built from the
    /// three filtered reads rather than all five.
    #[rstest]
    #[case::ab_only_below_threshold_after_filtering(b"foo/A", &[5, 3, 0], false)]
    #[case::ba_only_below_threshold_after_filtering(b"foo/B", &[5, 3, 0], false)]
    #[case::ab_only_survivors_clear_threshold(b"foo/A", &[3, 3, 0], true)]
    #[case::ba_only_survivors_clear_threshold(b"foo/B", &[3, 3, 0], true)]
    fn test_single_strand_rechecks_min_reads_after_alignment_filtering(
        #[case] mi: &[u8],
        #[case] min_reads: &[usize],
        #[case] expect_consensus: bool,
    ) -> Result<()> {
        /// Reads surviving `filter_by_alignment`: the three pairs sharing `10M`.
        const FILTERED_DEPTH: i32 = 3;

        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            min_reads.to_vec(),
            0,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )?;

        // 10M: [(M, 10)]. 5M1I4M: [(M, 5), (I, 1), (M, 4)] -- neither simplified
        // CIGAR is a prefix of the other, so they form two alignment groups.
        let common_cigar = &[encode_op(0, 10)];
        let odd_cigar = &[encode_op(0, 5), encode_op(1, 1), encode_op(0, 4)];
        let mut b = SamBuilder::new();
        let mut reads = single_strand_pairs(&mut b, mi, common_cigar, b'c', 3);
        reads.extend(single_strand_pairs(&mut b, mi, odd_cigar, b'o', 2));

        let result = caller.consensus_reads(reads)?;
        let records = ParsedBamRecord::parse_all(&result.data);

        if !expect_consensus {
            assert_eq!(
                result.count, 0,
                "min_reads {min_reads:?} exceeds the alignment-filtered depth of \
                 {FILTERED_DEPTH}, so the molecule must be rejected"
            );
            assert!(records.is_empty(), "rejected molecule must emit no records");
            return Ok(());
        }

        assert_eq!(result.count, 2, "min_reads {min_reads:?} is met by the filtered reads");
        assert_eq!(records.len(), 2);

        let r1 = records
            .iter()
            .find(|r| r.flag & flags::FIRST_SEGMENT != 0)
            .expect("Should have a FIRST_SEGMENT record");
        let r2 = records
            .iter()
            .find(|r| r.flag & flags::LAST_SEGMENT != 0)
            .expect("Should have a LAST_SEGMENT record");

        for (label, rec) in [("R1", r1), ("R2", r2)] {
            assert_eq!(
                rec.get_string_tag(SamTag::MI).as_deref(),
                Some(b"foo".as_slice()),
                "{label} should carry the base molecule identifier"
            );
            assert_eq!(
                rec.bases.len(),
                10,
                "{label} should span the 10bp the surviving 10M reads cover"
            );
            assert_eq!(
                rec.get_int_tag(SamTag::AD),
                Some(FILTERED_DEPTH),
                "{label} aD should count only the alignment-filtered reads"
            );
            assert_eq!(
                rec.get_int_tag(SamTag::BD),
                Some(0),
                "{label} bD should be 0: the molecule was observed on one strand"
            );
        }
        assert_eq!(r1.name, r2.name, "both ends should share one consensus read name");

        Ok(())
    }

    /// Calls duplex consensus on one A/B family, stamping `rw` on the A-R1/B-R2 pair (`w1`) and
    /// on the A-R2/B-R1 pair (`w2`).
    fn duplex_family_rw(w1: Option<&[u8]>, w2: Option<&[u8]>) -> Vec<ParsedBamRecord> {
        duplex_family_rw_by_strand((w1, w2), (w1, w2)).expect("consensus")
    }

    /// Calls duplex consensus on one A/B family, stamping the A strand's `(A-R1, A-R2)` windows
    /// `a` and the B strand's `(B-R2, B-R1)` windows `b` (each pair in consensus R1, R2 order).
    fn duplex_family_rw_by_strand(
        a: (Option<&[u8]>, Option<&[u8]>),
        b: (Option<&[u8]>, Option<&[u8]>),
    ) -> anyhow::Result<Vec<ParsedBamRecord>> {
        let mut caller = DuplexConsensusCaller::new(
            "consensus".to_string(),
            "RG1".to_string(),
            vec![1],
            10,
            false,
            false,
            None,
            None,
            false,
            45,
            40,
        )
        .expect("caller");
        let cigar_10m = &[encode_op(0, 10)];
        let quals = &[20u8; 10];
        fn tag(w: Option<&[u8]>) -> Vec<(SamTag, &[u8])> {
            w.map(|w| (SamTag::RW, w)).into_iter().collect()
        }
        let mut sb = SamBuilder::new();
        let reads = vec![
            ab_r1(&mut sb, b"q1", b"AAAAAAAAAA", quals, cigar_10m, b"foo/A", &tag(a.0)),
            ab_r2(&mut sb, b"q1", b"CCCCCCCCCC", quals, cigar_10m, b"foo/A", &tag(a.1)),
            ba_r1(&mut sb, b"q2", b"CCCCCCCCCC", quals, cigar_10m, b"foo/B", &tag(b.1)),
            ba_r2(&mut sb, b"q2", b"AAAAAAAAAA", quals, cigar_10m, b"foo/B", &tag(b.0)),
        ];
        let result = caller.consensus_reads(reads)?;
        assert_eq!(result.count, 2);
        Ok(ParsedBamRecord::parse_all(&result.data))
    }

    /// With no `rw` on the A strand, each consensus read takes its window from the B strand.
    #[test]
    fn duplex_falls_back_to_b_strand_window() {
        let (w1, w2) = (b"chr1:100-150:+".as_slice(), b"chr1:200-250:-".as_slice());
        let records =
            duplex_family_rw_by_strand((None, None), (Some(w1), Some(w2))).expect("consensus");
        assert_eq!(records[0].get_string_tag(SamTag::RW).as_deref(), Some(w1));
        assert_eq!(records[1].get_string_tag(SamTag::RW).as_deref(), Some(w2));
    }

    /// A malformed `rw` on any source read fails the family, naming the read, as in simplex
    /// and CODEC; it is never copied onto a consensus read.
    #[rstest]
    #[case::on_a_strand((Some(b"garbage".as_slice()), None), (None, None), "q1")]
    #[case::on_b_strand_after_valid_a(
        (Some(b"chr1:100-150:+".as_slice()), None), (Some(b"chr1:0-5:+".as_slice()), None), "q2"
    )]
    fn duplex_malformed_rw_errors(
        #[case] a: (Option<&[u8]>, Option<&[u8]>),
        #[case] b: (Option<&[u8]>, Option<&[u8]>),
        #[case] read: &str,
    ) {
        let Err(err) = duplex_family_rw_by_strand(a, b) else {
            panic!("malformed rw must error");
        };
        let msg = format!("{err:#}");
        assert!(msg.contains(&format!("invalid rw tag on read '{read}'")), "{msg}");
    }

    #[rstest]
    #[case::both_segments(Some(b"chr1:100-150:+".as_slice()), Some(b"chr1:200-250:-".as_slice()))]
    #[case::only_first(Some(b"chr1:100-150:+".as_slice()), None)]
    fn duplex_copies_segment_window(#[case] w1: Option<&[u8]>, #[case] w2: Option<&[u8]>) {
        let records = duplex_family_rw(w1, w2);
        assert_eq!(records[0].get_string_tag(SamTag::RW).as_deref(), w1);
        assert_eq!(records[1].get_string_tag(SamTag::RW).as_deref(), w2);
    }

    #[test]
    fn duplex_no_rw_in_no_rw_out() {
        let records = duplex_family_rw(None, None);
        assert!(records.iter().all(|r| r.get_string_tag(SamTag::RW).is_none()));
    }
}

// ============================================================================
// fgbio-oracle tests (offline-pinned)
//
// These tests drive fgumi's own duplex caller on a fixture and assert the
// emitted depth/error tags equal values CAPTURED FROM A REAL fgbio RUN on the
// exact same input BAM, rather than re-derived from the implementation's own
// formula. This closes the CodeRabbit finding that the hand-authored saturation
// tests "repeat the implementation's expected formulas, so a shared
// misunderstanding of fgbio's cap-before-sum behavior would still pass".
//
// Two families live here: the DEEP saturation fixtures that pin fgbio's
// cap-before-sum behavior, and the small strand-split fixtures that pin which
// group each alignment-filtered read lands in.
//
// Equivalence: one `fgumi_sam::builder::SamBuilder` produces the fixture and
// writes ONE BAM. That exact file is (1) what the offline fgbio run consumes and
// (2) what the fgumi test reads back into `RawRecord`s. See the `#[ignore]`d
// `regen_*` tests to re-emit the fixture BAM for a fresh fgbio capture.
// ============================================================================
#[cfg(test)]
mod fgbio_oracle_tests {
    use super::*;
    use crate::oracle_test_support::{ExpectedOracleTags, records_from_builder, regen_write};
    use fgumi_raw_bam::ParsedBamRecord;
    use fgumi_sam::builder::{SamBuilder, Strand};
    use rstest::rstest;

    /// DUPLEX fixture: one source molecule sequenced on both strands. `n_ab` read
    /// pairs carry `MI = mol/A`, `n_ba` pairs carry `MI = mol/B`. For the R1 duplex
    /// consensus fgbio builds the AB single-strand consensus from the /A pairs' R1s
    /// (so `aD = n_ab`) and the BA single-strand consensus from the /B pairs' R2s
    /// (so `bD = n_ba`); because the two counts are independent, an unequal
    /// `n_ab`/`n_ba` makes `cD = min(aD,32767) + min(bD,32767)` land in the OPEN
    /// interval (32767, 65534) when one strand saturates.
    ///
    /// Strand layout (so fgbio's `areAllSameStrand` check holds):
    ///   AB (mol/A): R1 = plus,  R2 = minus
    ///   BA (mol/B): R1 = minus, R2 = plus
    /// R1 starts at 100 and R2 at `start2`. `start2` is set NON-overlapping with R1
    /// (e.g. 200) so that when a per-strand error variant is injected, fgbio's
    /// FR-pair overlapping-base masking does NOT mask the disagreeing R1 base
    /// against its own (agreeing) R2 mate — which would otherwise drop that base
    /// from the AB single-strand depth and zero the error. `bases` uses `ACGT`-style
    /// palindromic bytes so both strands store identical bytes. `variant_bases`/
    /// `count` inject a disagreeing AB-R1 sequence in the first `count` /A pairs to
    /// exercise the per-strand error numerator.
    fn build_duplex_fixture(
        n_ab: usize,
        n_ba: usize,
        bases: &str,
        variant_bases: Option<&str>,
        variant_count: usize,
        start2: usize,
    ) -> SamBuilder {
        let mut b = SamBuilder::new();
        b.set_template_coordinate_sort_order();
        let quals = vec![40u8; bases.len()];
        for i in 0..n_ab {
            let name = format!("a{i:07}");
            let r1_bases = match variant_bases {
                Some(v) if i < variant_count => v,
                _ => bases,
            };
            let _ = b
                .add_pair()
                .name(&name)
                .bases1(r1_bases)
                .bases2(bases)
                .quals1(&quals)
                .quals2(&quals)
                .contig(0)
                .start1(100)
                .start2(start2)
                .strand1(Strand::Plus)
                .strand2(Strand::Minus)
                .attr("MI", "mol/A")
                .build();
        }
        for i in 0..n_ba {
            let name = format!("b{i:07}");
            let _ = b
                .add_pair()
                .name(&name)
                .bases1(bases)
                .bases2(bases)
                .quals1(&quals)
                .quals2(&quals)
                .contig(0)
                .start1(100)
                .start2(start2)
                .strand1(Strand::Minus)
                .strand2(Strand::Plus)
                .attr("MI", "mol/B")
                .build();
        }
        b
    }

    fn duplex_caller() -> DuplexConsensusCaller {
        duplex_caller_with_min_reads(vec![1])
    }

    /// The same caller as [`duplex_caller`] with an explicit `--min-reads`, so the
    /// single-strand fixtures can run at fgbio's `-M 1 1 0`.
    fn duplex_caller_with_min_reads(min_reads: Vec<usize>) -> DuplexConsensusCaller {
        DuplexConsensusCaller::new(
            "duplex".to_string(),
            "A".to_string(),
            min_reads,
            10,    // min_input_base_quality (fgbio default)
            true,  // produce_per_base_tags (fgbio CLI always emits per-base arrays)
            false, // trim
            None,  // max_reads_per_strand
            None,  // cell_tag
            false, // track_rejects
            45,    // error_rate_pre_umi
            40,    // error_rate_post_umi
        )
        .expect("duplex caller")
    }

    /// Non-overlapping R2 start for the fixtures: keeps R1 (start 100, ≤8bp) and
    /// R2 (start 200) apart so fgbio's FR overlapping-base masking never touches an
    /// injected AB-R1 error base (see `build_duplex_fixture`).
    const NON_OVERLAP_R2_START: usize = 200;

    /// fgumi's duplex caller, driven on a DEEP fixture, must emit depth/error tags
    /// equal to values CAPTURED FROM A REAL fgbio RUN on the exact same input BAM.
    /// Assertions target the R1 duplex record (`FIRST_SEGMENT`), whose AB
    /// single-strand consensus carries the injected error.
    ///
    /// Oracle provenance — fgbio `4.0.1-de8e5d4-SNAPSHOT`, captured with (CLI
    /// defaults: `--error-rate-pre-umi 45 --error-rate-post-umi 40
    /// --min-input-base-quality 10 --min-reads 1`, no `--max-reads-per-strand` so
    /// the deep families are NOT downsampled):
    ///
    /// ```text
    /// java -jar fgbio-4.0.1-de8e5d4-SNAPSHOT.jar CallDuplexConsensusReads \
    ///   -i <fixture>.bam -o out.bam
    /// samtools view out.bam   # first (R1) record: aD/aM/aE/bD/bM/bE/cD/cM/cE, ad/bd/ae/be
    /// ```
    ///
    /// Re-emit `<fixture>.bam` with the matching `#[ignore]`d `regen_duplex_*` test
    /// (`FGUMI_ORACLE_BAM_OUT=/path/to.bam cargo test ... -- --ignored`).
    #[rstest]
    // Open-interval depth saturation, mixed strands: 33_000 /A pairs (AB depth
    // 33_000 → caps to 32_767) and 20_000 /B pairs (BA depth 20_000, below the
    // cap). cD = min(33_000,32_767) + 20_000 = 52_767, landing strictly INSIDE the
    // open interval (32_767, 65_534) — the case a "saturates only at 32_767/65_534"
    // tolerance would miss.
    #[case::open_interval_depth_saturation(
        33_000, 20_000, "ACGT", None, 0,
        ExpectedOracleTags {
            cd: 52_767, cm: 52_767, ce: 0.0,
            ad: 32_767, am: 32_767, ae: 0.0,
            bd: 20_000, bm: 20_000, be: 0.0,
            ad_bases: vec![32_767; 4], bd_bases: vec![20_000; 4],
            ae_bases: vec![0; 4], be_bases: vec![0; 4],
        },
    )]
    // Error-numerator saturation on the (saturated) AB strand: 73_000 /A pairs,
    // 33_000 disagreeing at base 0, 40_000 majority. AB per-base error at base 0 is
    // 73_000 - 40_000 = 33_000, which caps to 32_767 (NOT wrapping negative).
    // aE = 32_767 / (32_767 * 8) = 0.125. The BA strand (20_000 /B pairs) is clean.
    #[case::error_numerator_saturation(
        73_000, 20_000, "ACGTACGT", Some("CCGTACGT"), 33_000,
        ExpectedOracleTags {
            cd: 52_767, cm: 52_767, ce: 0.077_621_91,
            ad: 32_767, am: 32_767, ae: 0.125,
            bd: 20_000, bm: 20_000, be: 0.0,
            ad_bases: vec![32_767; 8], bd_bases: vec![20_000; 8],
            ae_bases: vec![32_767, 0, 0, 0, 0, 0, 0, 0], be_bases: vec![0; 8],
        },
    )]
    fn duplex_saturation_matches_fgbio_oracle(
        #[case] n_ab: usize,
        #[case] n_ba: usize,
        #[case] bases: &str,
        #[case] variant: Option<&str>,
        #[case] variant_count: usize,
        #[case] expected: ExpectedOracleTags,
    ) {
        let builder =
            build_duplex_fixture(n_ab, n_ba, bases, variant, variant_count, NON_OVERLAP_R2_START);
        let records = records_from_builder(&builder);
        let mut caller = duplex_caller();
        let output = caller.consensus_reads(records).expect("duplex consensus succeeds");
        let parsed = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(parsed.len(), 2, "duplex emits R1 and R2 consensus records");
        // The AB single-strand consensus (and any injected error) lands on the R1
        // duplex record; assert against it.
        let rec = parsed
            .iter()
            .find(|r| r.flag & flags::FIRST_SEGMENT != 0)
            .expect("R1 (first-of-pair) consensus present");
        expected.assert_matches(rec);
    }

    /// fgumi's strand split -- the partition that puts each alignment-filtered
    /// read back into its AB-R1 / AB-R2 / BA-R1 / BA-R2 group -- must place reads
    /// exactly where fgbio places them. Assertions cover BOTH consensus records
    /// because the two records are fed by DIFFERENT partitions: the R1 duplex
    /// record's strands come from the X split (AB-R1 and BA-R2), the R2 record's
    /// from the Y split (AB-R2 and BA-R1). A single record would leave one of the
    /// two partitions unpinned.
    ///
    /// The `3`/`2` case is what makes a transposed binding visible: the strands
    /// carry different depths, so swapping either partition's halves swaps aD/bD
    /// on the affected record, and the AB-R1-only error moves from `aE`/`ae` to
    /// `bE`/`be`. The `1`/`1` case pins the min-reads floor -- one pair per strand
    /// is the smallest input this caller (`min_reads = [1]`) accepts.
    ///
    /// Oracle provenance is the same fgbio jar and invocation as
    /// `duplex_saturation_matches_fgbio_oracle`; re-emit the fixtures with the
    /// matching `#[ignore]`d `regen_duplex_strand_split_*` tests.
    #[rstest]
    // 3 /A pairs (one with a disagreeing R1 base) and 2 /B pairs. R1 record:
    // aD = 3 (AB-R1), bD = 2 (BA-R2), and the injected error lands on the AB
    // strand only (ae[0] = 1, aE = 1/24). R2 record: aD = 3 (AB-R2), bD = 2
    // (BA-R1), no errors -- the variant was injected into R1s only.
    #[case::asymmetric_depths_with_ab_r1_error(
        3, 2, "ACGTACGT", Some("CCGTACGT"), 1,
        ExpectedOracleTags {
            cd: 5, cm: 5, ce: 0.025,
            ad: 3, am: 3, ae: 0.041_666_7,
            bd: 2, bm: 2, be: 0.0,
            ad_bases: vec![3; 8], bd_bases: vec![2; 8],
            ae_bases: vec![1, 0, 0, 0, 0, 0, 0, 0], be_bases: vec![0; 8],
        },
        ExpectedOracleTags {
            cd: 5, cm: 5, ce: 0.0,
            ad: 3, am: 3, ae: 0.0,
            bd: 2, bm: 2, be: 0.0,
            ad_bases: vec![3; 8], bd_bases: vec![2; 8],
            ae_bases: vec![0; 8], be_bases: vec![0; 8],
        },
    )]
    // One pair per strand: the minimum input `min_reads = [1]` accepts. Each of
    // the four groups holds exactly one read, so every depth is 1.
    #[case::one_pair_per_strand(
        1, 1, "ACGTACGT", None, 0,
        ExpectedOracleTags {
            cd: 2, cm: 2, ce: 0.0,
            ad: 1, am: 1, ae: 0.0,
            bd: 1, bm: 1, be: 0.0,
            ad_bases: vec![1; 8], bd_bases: vec![1; 8],
            ae_bases: vec![0; 8], be_bases: vec![0; 8],
        },
        ExpectedOracleTags {
            cd: 2, cm: 2, ce: 0.0,
            ad: 1, am: 1, ae: 0.0,
            bd: 1, bm: 1, be: 0.0,
            ad_bases: vec![1; 8], bd_bases: vec![1; 8],
            ae_bases: vec![0; 8], be_bases: vec![0; 8],
        },
    )]
    fn duplex_strand_split_matches_fgbio_oracle(
        #[case] n_ab: usize,
        #[case] n_ba: usize,
        #[case] bases: &str,
        #[case] variant: Option<&str>,
        #[case] variant_count: usize,
        #[case] expected_r1: ExpectedOracleTags,
        #[case] expected_r2: ExpectedOracleTags,
    ) {
        let builder =
            build_duplex_fixture(n_ab, n_ba, bases, variant, variant_count, NON_OVERLAP_R2_START);
        let records = records_from_builder(&builder);
        let mut caller = duplex_caller();
        let output = caller.consensus_reads(records).expect("duplex consensus succeeds");
        let parsed = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(parsed.len(), 2, "duplex emits R1 and R2 consensus records");

        let r1 = parsed
            .iter()
            .find(|r| r.flag & flags::FIRST_SEGMENT != 0)
            .expect("R1 (first-of-pair) consensus present");
        expected_r1.assert_matches(r1);
        let r2 = parsed
            .iter()
            .find(|r| r.flag & flags::FIRST_SEGMENT == 0)
            .expect("R2 (second-of-pair) consensus present");
        expected_r2.assert_matches(r2);
    }

    /// The empty-strand boundary: with only /A pairs present the BA groups of both
    /// partitions come out empty, and `min_reads = [1]` (padded to `[1, 1, 1]`)
    /// requires at least one read on EACH strand. fgbio emits zero consensus reads
    /// for this fixture ("Consensus reads emitted: 0" on the same jar and
    /// invocation as the cases above), so fgumi must emit zero too rather than
    /// falling back to a single-strand consensus.
    #[test]
    fn duplex_empty_ba_strand_emits_nothing_like_fgbio() {
        let builder = build_duplex_fixture(2, 0, "ACGTACGT", None, 0, NON_OVERLAP_R2_START);
        let records = records_from_builder(&builder);
        let mut caller = duplex_caller();
        let output = caller.consensus_reads(records).expect("duplex consensus succeeds");
        assert_eq!(output.count, 0, "an empty BA strand must yield no consensus reads");
        assert!(
            ParsedBamRecord::parse_all(&output.data).is_empty(),
            "no consensus records may be emitted when one strand is empty",
        );
    }

    /// SINGLE-STRAND fixture: `SINGLE_STRAND_PAIRS` read pairs all carrying the SAME
    /// `MI` strand suffix, so one of the two strand groups is empty and fgbio's
    /// single-strand mode (`-M 1 1 0`) is what decides whether anything is emitted.
    ///
    /// Unlike [`build_duplex_fixture`], R1 and R2 carry DIFFERENT stored bases
    /// (`R1_BASES` / `R2_BASES`, neither a reverse complement of the other). That is
    /// what makes the read-end mapping observable: with a lone strand group, fgbio
    /// treats it as its "AB" side and builds output R1 from that group's R1s
    /// whichever suffix it carries, so both the `/A`-only and `/B`-only fixtures must
    /// put `R1_BASES` in output R1. A BA-only arm that instead paired output R1 with
    /// the group's R2s (the full-duplex `AB-R1 + BA-R2` rule, which does not extend
    /// to a lone group) would swap the two, and the pinned bases below catch it.
    ///
    /// One pair's R1 carries `VARIANT_R1_BASES`, disagreeing at base 0, so the
    /// per-strand error numerator (`aE`/`ae`) is exercised rather than pinned at 0.
    /// R2 starts at [`NON_OVERLAP_R2_START`] so FR overlapping-base masking cannot
    /// reach the injected base (see [`build_duplex_fixture`]). Every read carries an
    /// `RX` tag so the emitted consensus `RX` is pinned too.
    fn build_single_strand_fixture(strand_suffix: &str) -> SamBuilder {
        let mut b = SamBuilder::new();
        b.set_template_coordinate_sort_order();
        let (strand1, strand2) = if strand_suffix == "A" {
            (Strand::Plus, Strand::Minus)
        } else {
            (Strand::Minus, Strand::Plus)
        };
        let quals = vec![40u8; R1_BASES.len()];
        for i in 0..SINGLE_STRAND_PAIRS {
            let r1_bases = if i == 0 { VARIANT_R1_BASES } else { R1_BASES };
            let _ = b
                .add_pair()
                .name(&format!("s{i:07}"))
                .bases1(r1_bases)
                .bases2(R2_BASES)
                .quals1(&quals)
                .quals2(&quals)
                .contig(0)
                .start1(100)
                .start2(NON_OVERLAP_R2_START)
                .strand1(strand1)
                .strand2(strand2)
                .attr("MI", format!("mol/{strand_suffix}"))
                .attr("RX", SOURCE_RX)
                .build();
        }
        b
    }

    /// Read pairs in each single-strand fixture. Three keeps the depths small enough
    /// to read at a glance while leaving room for one disagreeing read.
    const SINGLE_STRAND_PAIRS: usize = 3;
    /// R1's stored bases in the single-strand fixtures.
    const R1_BASES: &str = "ACGTACGT";
    /// R2's stored bases: distinct from `R1_BASES` and not its reverse complement, so
    /// a swapped read-end mapping is visible in the emitted bases.
    const R2_BASES: &str = "TTGGCCAA";
    /// One pair's R1 bases, disagreeing with `R1_BASES` at base 0.
    const VARIANT_R1_BASES: &str = "CCGTACGT";
    /// The `RX` every source read carries, so the consensus `RX` can be pinned.
    const SOURCE_RX: &str = "AAAA-CCCC";

    /// fgumi's SINGLE-STRAND duplex output must match a real fgbio run record for
    /// record: not only the depth/error tags, but the flags, bases, qualities, `MI`
    /// and `RX` that identify each emitted read, and which tags are emitted at all.
    ///
    /// Every other oracle case in this module has both strand groups populated, and
    /// the remaining single-strand tests in this file either derive their
    /// expectations from the fgumi input or compare two fgumi execution modes against
    /// each other. Neither form can catch a single-strand read-end mapping,
    /// post-filter threshold, or masking rule that differs from fgbio in the same way
    /// in both places -- hence this independent, offline-pinned oracle.
    ///
    /// Oracle provenance -- fgbio `4.1.0`, on the fixture BAM the matching
    /// `#[ignore]`d `regen_duplex_single_strand_*` test emits (CLI defaults for
    /// `--error-rate-pre-umi 45 --error-rate-post-umi 40 --min-input-base-quality 10`,
    /// which is what `duplex_caller_with_min_reads` passes):
    ///
    /// ```text
    /// fgbio CallDuplexConsensusReads -i <fixture>.bam -o out.bam -M 1 1 0
    /// samtools view out.bam
    /// ```
    ///
    /// Captured output, identical for the `/A`-only and `/B`-only fixtures except for
    /// the error position noted in the case table (read names elided -- fgbio derives
    /// the prefix from the read group, fgumi from `--read-name-prefix`):
    ///
    /// ```text
    /// 77  ACGTACGT INNNNNNN aD:i:3 bD:i:0 cD:i:3 aE:f:0.0416667 bE:f:0 cE:f:0.0416667
    ///     MI:Z:mol aM:i:3 bM:i:0 cM:i:3 RX:Z:AAAA-CCCC ac:Z:ACGTACGT
    ///     ad:B:s,3,3,3,3,3,3,3,3 ae:B:s,1,0,0,0,0,0,0,0 aq:Z:INNNNNNN
    /// 141 TTGGCCAA NNNNNNNN aD:i:3 bD:i:0 cD:i:3 aE:f:0 bE:f:0 cE:f:0
    ///     MI:Z:mol aM:i:3 bM:i:0 cM:i:3 RX:Z:AAAA-CCCC ac:Z:TTGGCCAA
    ///     ad:B:s,3,3,3,3,3,3,3,3 ae:B:s,0,0,0,0,0,0,0,0 aq:Z:NNNNNNNN
    /// ```
    ///
    /// Methylation tags (`au`/`at`, `bu`/`bt`) are not pinned here: fgbio emits them
    /// only for a bisulfite/methylation run, which this fixture is not. The `/B`-only
    /// methylation orientation is covered by
    /// `test_duplex_ba_only_uses_bottom_strand_methylation_tags`.
    #[rstest]
    // The two cases pin the same bases in the same output slots: fgbio takes whichever
    // lone strand group is present as its "AB" side, so a `/B`-only molecule yields
    // the same read ends in the same slots a `/A`-only one does. An arm that paired
    // output R1 with the group's R2s (the full-duplex `AB-R1 + BA-R2` rule, which does
    // not extend to a lone group) would swap R1 and R2 in the `/B` case alone.
    //
    // Only the ERROR POSITION differs, and only because of strand orientation: the
    // disagreeing base is stored at offset 0 of the variant R1 either way, but the
    // `/B` fixture's R1s are REVERSE, so fgbio consensus-calls them in sequencing
    // orientation and the disagreement lands at the far end.
    #[case::ab_only("A", 0)]
    #[case::ba_only("B", R1_BASES.len() - 1)]
    fn duplex_single_strand_matches_fgbio_oracle(
        #[case] strand_suffix: &str,
        #[case] error_index: usize,
    ) {
        /// fgbio's per-base no-call quality (`N` in the captured `aq`/`SEQ` strings):
        /// with one disagreeing read out of three the consensus quality is floored.
        const NO_CALL_QUAL: u8 = b'N' - 33;
        /// The quality fgbio emits at the one base the three reads disagree on.
        const DISAGREEMENT_QUAL: u8 = b'I' - 33;
        /// Reads on the single populated strand, i.e. the pinned `aD`/`aM`/`ad`.
        const DEPTH: i16 = 3;
        const _: () = assert!(SINGLE_STRAND_PAIRS == DEPTH as usize);
        /// `aE` = 1 error / (depth 3 * 8 bases).
        const AE: f32 = 0.041_666_7;

        let builder = build_single_strand_fixture(strand_suffix);
        let records = records_from_builder(&builder);
        let mut caller = duplex_caller_with_min_reads(vec![1, 1, 0]);
        let output = caller.consensus_reads(records).expect("duplex consensus succeeds");
        let parsed = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(parsed.len(), 2, "single-strand duplex emits R1 and R2 consensus records");

        let r1 = parsed
            .iter()
            .find(|r| r.flag & flags::FIRST_SEGMENT != 0)
            .expect("R1 (first-of-pair) consensus present");
        let r2 = parsed
            .iter()
            .find(|r| r.flag & flags::FIRST_SEGMENT == 0)
            .expect("R2 (second-of-pair) consensus present");

        // Flags 77 / 141: consensus reads are unmapped and in molecule orientation, so
        // neither REVERSE nor MATE_REVERSE is set even for the `/B`-only fixture.
        let unmapped_pair = flags::PAIRED | flags::UNMAPPED | flags::MATE_UNMAPPED;
        assert_eq!(r1.flag, unmapped_pair | flags::FIRST_SEGMENT, "R1 flags (fgbio-pinned)");
        assert_eq!(r2.flag, unmapped_pair | flags::LAST_SEGMENT, "R2 flags (fgbio-pinned)");

        // Bases and qualities. The lone disagreeing R1 is outvoted, so R1 reproduces
        // the majority `R1_BASES`; only its quality at `error_index` records the
        // disagreement.
        let mut expected_r1_quals = vec![NO_CALL_QUAL; R1_BASES.len()];
        expected_r1_quals[error_index] = DISAGREEMENT_QUAL;
        assert_eq!(r1.bases, R1_BASES.as_bytes(), "R1 bases (fgbio-pinned)");
        assert_eq!(r1.quals, expected_r1_quals, "R1 qualities (fgbio-pinned)");
        assert_eq!(r2.bases, R2_BASES.as_bytes(), "R2 bases (fgbio-pinned)");
        assert_eq!(
            r2.quals,
            vec![NO_CALL_QUAL; R2_BASES.len()],
            "R2 qualities (fgbio-pinned): the R2s all agree"
        );

        // Per-base error array: 1 at the disagreeing base on R1, all-zero on R2.
        let mut expected_ae_bases = vec![0i16; R1_BASES.len()];
        expected_ae_bases[error_index] = 1;

        for (label, rec, bases, ae, ae_bases) in [
            ("R1", r1, R1_BASES, AE, expected_ae_bases),
            ("R2", r2, R2_BASES, 0.0, vec![0i16; R2_BASES.len()]),
        ] {
            assert_eq!(
                rec.get_string_tag(SamTag::MI).as_deref(),
                Some(b"mol".as_slice()),
                "{label} MI (fgbio-pinned): the base molecule id, `/A`-`/B` suffix stripped"
            );
            assert_eq!(
                rec.get_string_tag(SamTag::RX).as_deref(),
                Some(SOURCE_RX.as_bytes()),
                "{label} RX (fgbio-pinned): carried over from the source reads"
            );

            // The populated strand's depths, and the same values on the combined
            // tags -- with one strand absent, `cD`/`cM` are just `aD`/`aM`.
            for (tag, name) in
                [(SamTag::AD, "aD"), (SamTag::AM, "aM"), (SamTag::CD, "cD"), (SamTag::CM, "cM")]
            {
                assert_eq!(
                    rec.get_int_tag(tag),
                    Some(i32::from(DEPTH)),
                    "{label} {name} (fgbio-pinned)"
                );
            }
            // The absent strand still gets zero-valued SCALAR tags, matching fgbio.
            for (tag, name) in [(SamTag::BD, "bD"), (SamTag::BM, "bM")] {
                assert_eq!(rec.get_int_tag(tag), Some(0), "{label} {name} (fgbio-pinned)");
            }
            for (tag, name) in [(SamTag::AE, "aE"), (SamTag::CE, "cE")] {
                let got =
                    rec.get_float_tag(tag).unwrap_or_else(|| panic!("{label} {name} present"));
                assert!(
                    (got - ae).abs() < 1e-6,
                    "{label} {name} (fgbio-pinned): expected {ae}, got {got}"
                );
            }
            assert_eq!(rec.get_float_tag(SamTag::BE), Some(0.0), "{label} bE (fgbio-pinned)");

            assert_eq!(
                rec.get_i16_array_tag(SamTag::AD_BASES),
                Some(vec![DEPTH; bases.len()]),
                "{label} ad (fgbio-pinned)"
            );
            assert_eq!(
                rec.get_i16_array_tag(SamTag::AE_BASES),
                Some(ae_bases),
                "{label} ae (fgbio-pinned)"
            );
            assert_eq!(
                rec.get_string_tag(SamTag::AC).as_deref(),
                Some(bases.as_bytes()),
                "{label} ac (fgbio-pinned): the single-strand consensus bases"
            );
            assert_eq!(
                rec.get_string_tag(SamTag::AQ).as_deref(),
                Some(rec.quals.iter().map(|q| q + 33).collect::<Vec<_>>().as_slice()),
                "{label} aq (fgbio-pinned): the single-strand consensus qualities"
            );

            // Tag SHAPE, not just tag values: with one strand absent fgbio emits NO
            // per-base array or per-strand string for it. Emitting zero-filled `bd`/
            // `be`/`bc`/`bq` here would be a silent divergence that value-only
            // assertions would miss.
            //
            // Each accessor matches one BAM aux type, so the absence check has to use
            // the type the tag is WRITTEN as or it passes vacuously: `bd`/`be` are
            // `B:s` arrays (`append_i16_array_tag`), `bc`/`bq` are `Z` strings
            // (`append_string_tag` / `append_phred33_string_tag`).
            for (tag, name) in [(SamTag::BD_BASES, "bd"), (SamTag::BE_BASES, "be")] {
                assert!(
                    rec.get_i16_array_tag(tag).is_none(),
                    "{label} must NOT carry {name} (fgbio-pinned): the BA strand is absent"
                );
            }
            for (tag, name) in [(SamTag::BC_BASES, "bc"), (SamTag::BQ, "bq")] {
                assert!(
                    rec.get_string_tag(tag).is_none(),
                    "{label} must NOT carry {name} (fgbio-pinned): the BA strand is absent"
                );
            }
        }
        assert_eq!(r1.name, r2.name, "both ends share one consensus read name");
    }

    /// Re-emit the `/A`-only single-strand fixture BAM for fgbio.
    #[test]
    #[ignore = "regen: writes the fixture BAM (set FGUMI_ORACLE_BAM_OUT), then run fgbio on it"]
    fn regen_duplex_single_strand_ab_only_fixture() {
        regen_write(&build_single_strand_fixture("A"));
    }

    /// Re-emit the `/B`-only single-strand fixture BAM for fgbio.
    #[test]
    #[ignore = "regen: writes the fixture BAM (set FGUMI_ORACLE_BAM_OUT), then run fgbio on it"]
    fn regen_duplex_single_strand_ba_only_fixture() {
        regen_write(&build_single_strand_fixture("B"));
    }

    /// Re-emit the duplex open-interval depth-saturation fixture BAM for fgbio.
    #[test]
    #[ignore = "regen: writes the fixture BAM (set FGUMI_ORACLE_BAM_OUT), then run fgbio on it"]
    fn regen_duplex_depth_saturation_fixture() {
        regen_write(&build_duplex_fixture(33_000, 20_000, "ACGT", None, 0, NON_OVERLAP_R2_START));
    }

    /// Re-emit the duplex error-saturation fixture BAM for fgbio.
    #[test]
    #[ignore = "regen: writes the fixture BAM (set FGUMI_ORACLE_BAM_OUT), then run fgbio on it"]
    fn regen_duplex_error_saturation_fixture() {
        regen_write(&build_duplex_fixture(
            73_000,
            20_000,
            "ACGTACGT",
            Some("CCGTACGT"),
            33_000,
            NON_OVERLAP_R2_START,
        ));
    }

    /// Re-emit the asymmetric-depth strand-split fixture BAM for fgbio.
    #[test]
    #[ignore = "regen: writes the fixture BAM (set FGUMI_ORACLE_BAM_OUT), then run fgbio on it"]
    fn regen_duplex_strand_split_fixture() {
        regen_write(&build_duplex_fixture(
            3,
            2,
            "ACGTACGT",
            Some("CCGTACGT"),
            1,
            NON_OVERLAP_R2_START,
        ));
    }

    /// Re-emit the one-pair-per-strand strand-split fixture BAM for fgbio.
    #[test]
    #[ignore = "regen: writes the fixture BAM (set FGUMI_ORACLE_BAM_OUT), then run fgbio on it"]
    fn regen_duplex_strand_split_single_read_fixture() {
        regen_write(&build_duplex_fixture(1, 1, "ACGTACGT", None, 0, NON_OVERLAP_R2_START));
    }

    /// Re-emit the empty-BA-strand strand-split fixture BAM for fgbio.
    #[test]
    #[ignore = "regen: writes the fixture BAM (set FGUMI_ORACLE_BAM_OUT), then run fgbio on it"]
    fn regen_duplex_strand_split_empty_strand_fixture() {
        regen_write(&build_duplex_fixture(2, 0, "ACGTACGT", None, 0, NON_OVERLAP_R2_START));
    }
}

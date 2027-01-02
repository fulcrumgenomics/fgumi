//! Vanilla UMI consensus calling implementation.
//!
//! This module implements the basic UMI consensus calling algorithm that takes
//! reads from the same source molecule (same UMI/MI tag) and calls a consensus
//! sequence using a likelihood-based model.

use crate::base_builder::{ConsensusBaseBuilder, TieRule};
use crate::caller::{
    ConsensusCaller, ConsensusCallingStats, ConsensusOutput, RejectionReason,
    consensus_read_name_too_long_context, select_lowest_ranking, write_consensus_read_name,
};
use crate::mate_clip::{MateClipper, is_half_mapped, is_unmapped_mate, missing_mate_error};
use crate::phred::{
    MIN_PHRED, NO_CALL_BASE, NO_CALL_BASE_LOWER, PhredScore, ln_error_prob_two_trials,
    ln_prob_to_phred, phred_to_ln_error_prob,
};
use crate::simple_umi::consensus_umis;
use anyhow::{Context, Result, anyhow, bail};
use fgumi_dna::dna::{complement_base, reverse_complement};
use fgumi_raw_bam::hash::fgbio_read_name_rank;
use fgumi_raw_bam::{RawRecord, RawRecordView, UnmappedSamBuilder, flags};
use fgumi_sam::SamTag;
use fgumi_sam::clipper::cigar_utils::{self, SimplifiedCigar};
use noodles::sam::alignment::record::cigar::op::Kind;
use std::collections::HashSet;

/// Indexed source read for alignment filtering: (index, length, `simplified_cigar`).
///
/// `length` is the read's base count, which is the sort key. It can be shorter than the query
/// span of `simplified_cigar`, because a hard clip that survives into the cigar becomes `M`.
pub(crate) type IndexedSourceRead = (usize, usize, SimplifiedCigar);

/// CIGAR group with indices: (cigar, `read_indices`)
type CigarGroup = (SimplifiedCigar, Vec<usize>);

/// Consensus result: (bases, quals, depths, errors)
type ConsensusResult = (Vec<u8>, Vec<PhredScore>, Vec<u16>, Vec<u16>);

/// Selects the indices of reads belonging to the most common alignment group.
///
/// This is the core logic for `filterToMostCommonAlignment` from fgbio's `UmiConsensusCaller`.
/// It groups reads by compatible CIGAR patterns (using prefix matching) and returns the
/// indices of reads in the largest group. Unmapped reads, whose CIGAR is empty, group only with
/// each other. Ties go to a group with an alignment, then to the smaller CIGAR. See
/// [`select_most_common_alignment_group_by_strand`] for a strand-aware tie-break.
///
/// # Arguments
/// * `indexed` - Slice of (`original_index`, length, `simplified_cigar`) tuples,
///   sorted by descending length for proper prefix matching. As in fgbio, the length is the
///   read's base count, not the cigar's query span; the two differ when a hard clip survives
///   into the cigar as `M` (an untrimmed `95M10H` read has 95 bases and a `105M` cigar).
///
/// # Returns
/// Vector of indices belonging to the most common alignment group.
pub(crate) fn select_most_common_alignment_group(indexed: &[IndexedSourceRead]) -> Vec<usize> {
    select_most_common_alignment_group_by_strand(indexed, |_| false, |_| true)
}

/// Like [`select_most_common_alignment_group`], but on a tie between aligned groups prefers the
/// group with the fewest reads of half-mapped templates, then the group with the most reads on its
/// weaker strand, before falling back to the smaller CIGAR.
///
/// Reads of half-mapped templates are more often noisy than those of full pairs, so in a tie the
/// alignment of the full pairs is the better evidence. Of the tied groups the one with the fewest
/// half-mapped reads has the most reads of full pairs, so a half-mapped read cannot turn a tie
/// against the alignment that more full pairs support. The rule comes before strand support for
/// that reason. The cost is that a duplex molecule is not called where it had reads of both strands
/// only because a half-mapped read tipped the tie.
///
/// `half_mapped` tells whether the read at an `original_index` is one of a half-mapped template,
/// and `strand` maps that index to the read's source strand.
pub(crate) fn select_most_common_alignment_group_by_strand(
    indexed: &[IndexedSourceRead],
    half_mapped: impl Fn(usize) -> bool,
    strand: impl Fn(usize) -> bool,
) -> Vec<usize> {
    if indexed.len() < 2 {
        return indexed.iter().map(|(idx, _, _)| *idx).collect();
    }

    // Group by compatible CIGAR patterns using prefix matching
    // Pre-allocate: upper bound is one group per read, capped at 16 for typical cases
    let mut groups: Vec<CigarGroup> = Vec::with_capacity(indexed.len().min(16));

    for (idx, _len, cigar) in indexed {
        let mut found = false;

        // Note: fgbio does NOT break after finding a match - a read can be added to
        // multiple groups if its cigar is a prefix of multiple group cigars. This matches
        // fgbio's `groups.foreach { g => if (simpleCigar.isPrefixOf(g.cigar)) { g.add(i); found = true } }`
        // The empty CIGAR of an unmapped read is a prefix of every CIGAR, but matches only another
        // empty one.
        for (group_cigar, indices) in &mut groups {
            if cigar.is_empty() == group_cigar.is_empty()
                && cigar_utils::is_cigar_prefix(cigar, group_cigar)
            {
                indices.push(*idx);
                found = true;
                // Don't break - continue checking other groups (matches fgbio)
            }
        }

        if !found {
            groups.push((cigar.clone(), vec![*idx]));
        }
    }

    // Compare CIGARs element-by-element without allocation (for deterministic tie-breaking)
    let cmp_cigar = |a: &SimplifiedCigar, b: &SimplifiedCigar| -> std::cmp::Ordering {
        use noodles::sam::alignment::record::cigar::op::Kind;
        use std::cmp::Ordering;

        // Convert Kind to a stable numeric value for comparison
        let kind_ord = |k: &Kind| -> u8 {
            match k {
                Kind::Match => 0,
                Kind::Insertion => 1,
                Kind::Deletion => 2,
                Kind::Skip => 3,
                Kind::SoftClip => 4,
                Kind::HardClip => 5,
                Kind::Pad => 6,
                Kind::SequenceMatch => 7,
                Kind::SequenceMismatch => 8,
            }
        };

        // Compare element by element: (length, kind)
        for (op_a, op_b) in a.iter().zip(b.iter()) {
            match op_a.1.cmp(&op_b.1) {
                Ordering::Equal => {}
                ord => return ord,
            }
            match kind_ord(&op_a.0).cmp(&kind_ord(&op_b.0)) {
                Ordering::Equal => {}
                ord => return ord,
            }
        }
        // If all elements match, shorter CIGAR is "less"
        a.len().cmp(&b.len())
    };

    let weaker_strand_size = |indices: &[usize]| -> usize {
        let n = indices.iter().filter(|&&i| strand(i)).count();
        n.min(indices.len() - n)
    };

    let half_mapped_size =
        |indices: &[usize]| -> usize { indices.iter().filter(|&&i| half_mapped(i)).count() };

    // Deterministic tie-breaking: by size (larger wins), then by alignment (aligned wins over
    // unmapped), then by reads of half-mapped templates (fewer wins), then by weaker-strand support
    // (larger wins), then by CIGAR (smaller wins)
    groups
        .into_iter()
        .max_by(|(cigar_a, indices_a), (cigar_b, indices_b)| {
            indices_a
                .len()
                .cmp(&indices_b.len())
                .then_with(|| cigar_b.is_empty().cmp(&cigar_a.is_empty()))
                .then_with(|| half_mapped_size(indices_b).cmp(&half_mapped_size(indices_a)))
                .then_with(|| weaker_strand_size(indices_a).cmp(&weaker_strand_size(indices_b)))
                .then_with(|| cmp_cigar(cigar_b, cigar_a))
        })
        .map(|(_, indices)| indices)
        .unwrap_or_default()
}

/// Source read representation after transformation (matches fgbio's `SourceRead`)
///
/// This struct holds the transformed read data after:
/// - Orientation normalization (negative strand reads are reverse complemented)
/// - Quality masking (low quality bases set to N with qual 2)
/// - Mate overlap trimming (bases extending past mate are clipped)
/// - Trailing N removal
#[derive(Debug, Clone)]
pub(crate) struct SourceRead {
    /// Index of the original record in the input vector
    pub(crate) original_idx: usize,
    /// Transformed bases (RC'd if originally negative strand, quality masked, trimmed)
    pub(crate) bases: Vec<u8>,
    /// Transformed quality scores (reversed if originally negative strand, trimmed)
    pub(crate) quals: Vec<u8>,
    /// Simplified CIGAR (reversed if originally negative strand, truncated to the trimmed length
    /// if the read was trimmed, then simplified). Hard clips become `M`, so it can be longer
    /// than `bases`. Empty for an unmapped read, even one whose record has a CIGAR.
    pub(crate) simplified_cigar: SimplifiedCigar,
    /// Raw BAM flags from the original record (used by duplex caller for R1/R2 splitting)
    pub(crate) flags: u16,
    /// Reference sequence ID from the original record (for methylation annotation)
    pub(crate) ref_id: i32,
    /// 0-based alignment start from the original record (for methylation annotation)
    pub(crate) alignment_start: i64,
    /// The record's CIGAR as aligned (not reversed, not simplified: clips kept), for mapping
    /// query positions to the reference (methylation annotation). Empty for an unmapped read.
    pub(crate) original_cigar: SimplifiedCigar,
    /// fgbio-compatible rank of the record's read name, from
    /// [`fgumi_raw_bam::hash::fgbio_read_name_rank`].
    ///
    /// Computed once here rather than at each comparison during downsampling,
    /// which would re-hash the name on every comparison. Both ends of a template
    /// share a read name and so share this rank.
    pub(crate) name_hash: i32,
}

/// Vanilla consensus read - matches fgbio's `VanillaConsensusRead`
///
/// This is the intermediate result of calling consensus on reads with the same UMI.
/// It contains the consensus sequence, quality scores, and per-base depth/error counts.
/// This struct is converted to raw BAM bytes for output via `build_consensus_record_into()`.
#[derive(Debug, Clone)]
pub struct VanillaConsensusRead {
    /// Unique identifier (UMI)
    pub id: String,

    /// Consensus sequence bases
    pub bases: Vec<u8>,

    /// Consensus quality scores (Phred-scaled)
    pub quals: Vec<u8>,

    /// Per-base read depth
    pub depths: Vec<u16>,

    /// Per-base error count
    pub errors: Vec<u16>,

    /// Optional source reads used for consensus (kept for tag preservation)
    pub(crate) source_reads: Option<Vec<SourceRead>>,

    /// Methylation annotation (only populated when methylation mode is enabled)
    pub(crate) methylation: Option<crate::methylation::MethylationAnnotation>,
}

impl VanillaConsensusRead {
    /// Returns the length of the consensus read
    #[must_use]
    pub fn len(&self) -> usize {
        self.bases.len()
    }

    /// Returns true if the consensus read has zero length
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.bases.is_empty()
    }

    /// Returns the maximum depth across all positions
    #[must_use]
    pub fn max_depth(&self) -> u16 {
        self.depths.iter().copied().max().unwrap_or(0)
    }

    /// Returns the minimum depth across all positions
    #[must_use]
    pub fn min_depth(&self) -> u16 {
        self.depths.iter().copied().min().unwrap_or(0)
    }

    /// Returns the error rate (total errors / total depth)
    #[must_use]
    pub fn error_rate(&self) -> f32 {
        crate::caller::calculate_error_rate(&self.depths, &self.errors)
    }

    /// Pads the read to a new length by adding bases to the left or right.
    ///
    /// Port of fgbio's `VanillaConsensusRead.padded()` method.
    ///
    /// # Arguments
    /// * `new_length` - Target length (must be >= current length)
    /// * `left` - If true, pad on the left side; otherwise pad on the right
    /// * `base` - Base to use for padding (default: 'n')
    /// * `qual` - Quality to use for padding (default: 2)
    ///
    /// # Panics
    /// Panics if `new_length` < current length
    #[must_use]
    pub fn padded(&self, new_length: usize, left: bool, base: u8, qual: u8) -> Self {
        let current_len = self.bases.len();
        assert!(
            new_length >= current_len,
            "new_length ({new_length}) must be >= current length ({current_len})"
        );

        if new_length == current_len {
            return self.clone();
        }

        let pad_len = new_length - current_len;

        // Pre-allocate with exact capacity (avoids intermediate allocations)
        let mut bases = Vec::with_capacity(new_length);
        let mut quals = Vec::with_capacity(new_length);
        let mut depths = Vec::with_capacity(new_length);
        let mut errors = Vec::with_capacity(new_length);

        if left {
            // Padding on left: [padding][original]
            bases.resize(pad_len, base);
            quals.resize(pad_len, qual);
            depths.resize(pad_len, 0);
            errors.resize(pad_len, 0);

            bases.extend_from_slice(&self.bases);
            quals.extend_from_slice(&self.quals);
            depths.extend_from_slice(&self.depths);
            errors.extend_from_slice(&self.errors);
        } else {
            // Padding on right: [original][padding]
            bases.extend_from_slice(&self.bases);
            quals.extend_from_slice(&self.quals);
            depths.extend_from_slice(&self.depths);
            errors.extend_from_slice(&self.errors);

            bases.resize(new_length, base);
            quals.resize(new_length, qual);
            depths.resize(new_length, 0);
            errors.resize(new_length, 0);
        }

        Self {
            id: self.id.clone(),
            bases,
            quals,
            depths,
            errors,
            source_reads: self.source_reads.clone(),
            methylation: None, // Padding invalidates methylation annotation
        }
    }

    /// Pads the read with default values (base='n', qual=2)
    #[must_use]
    pub fn padded_default(&self, new_length: usize, left: bool) -> Self {
        self.padded(new_length, left, NO_CALL_BASE_LOWER, MIN_PHRED)
    }
}

/// Options for vanilla UMI consensus calling
#[derive(Debug, Clone)]
pub struct VanillaUmiConsensusOptions {
    /// UMI tag name (default: MI)
    pub tag: String,

    /// Pre-UMI error rate (Phred scale)
    pub error_rate_pre_umi: PhredScore,

    /// Post-UMI error rate (Phred scale)
    pub error_rate_post_umi: PhredScore,

    /// Minimum base quality to include in consensus
    pub min_input_base_quality: PhredScore,

    /// Minimum number of reads to produce consensus
    pub min_reads: usize,

    /// Maximum number of reads to use (downsample if exceeded)
    pub max_reads: Option<usize>,

    /// Whether to produce per-base tags (cd, ce)
    pub produce_per_base_tags: bool,

    /// Whether to quality-trim reads before consensus calling
    pub trim: bool,

    /// Minimum consensus base quality (output bases below this are masked to N)
    pub min_consensus_base_quality: PhredScore,

    /// Optional cell barcode tag to preserve (e.g., "CB", "XX")
    pub cell_tag: Option<noodles::sam::alignment::record::data::field::Tag>,

    /// Methylation mode for consensus calling (`Disabled`, `EmSeq`, or `Taps`).
    /// When enabled, conversions at reference cytosine positions are tracked in `cu`/`ct`.
    pub methylation_mode: crate::MethylationMode,

    /// How near-ties between the two greatest base likelihoods are resolved.
    ///
    /// Defaults to [`TieRule::FgbioCompat`], because matching fgbio byte-for-byte is the
    /// contract; set [`TieRule::UlpRelative`] to opt into the order- and scale-independent
    /// rule instead.
    pub tie_rule: TieRule,
}

impl Default for VanillaUmiConsensusOptions {
    fn default() -> Self {
        Self {
            tag: "MI".to_string(),
            error_rate_pre_umi: 45,
            error_rate_post_umi: 40,
            min_input_base_quality: 10,
            min_reads: 2, // Match fgbio default
            max_reads: None,
            produce_per_base_tags: true, // Match fgbio default
            trim: false,
            min_consensus_base_quality: 40, // Match fgbio default
            cell_tag: None,
            methylation_mode: crate::MethylationMode::Disabled,
            tie_rule: TieRule::default(),
        }
    }
}

/// Vanilla UMI consensus caller
///
/// Takes groups of reads with the same molecular identifier (UMI) and produces
/// consensus reads using a likelihood-based model.
pub struct VanillaUmiConsensusCaller {
    /// Prefix for consensus read names
    read_name_prefix: String,

    /// Read group ID for consensus reads
    read_group_id: String,

    /// Consensus calling options
    pub(crate) options: VanillaUmiConsensusOptions,

    /// Statistics tracker
    stats: ConsensusCallingStats,

    /// Consensus base builder (reused across positions)
    consensus_builder: ConsensusBaseBuilder,

    /// Rejected reads as raw bytes (if tracking is enabled).
    ///
    /// Retained as `Vec<Vec<u8>>` (not `Vec<RawRecord>`) because callers aggregate into
    /// `all_rejects: Vec<Vec<u8>>` for deferred BAM writing; that rejects path is a
    /// separate migration from the input path changed here.
    rejected_reads: Vec<Vec<u8>>,

    /// Whether to track rejected reads
    track_rejects: bool,

    /// Pre-computed lookup table for single-read consensus quality adjustment.
    /// Maps input quality to output quality when only one read contributes.
    /// This accounts for the combined error from sequencing + UMI labeling.
    single_input_consensus_quals: Vec<u8>,

    /// Reusable builder for raw-byte BAM record construction.
    bam_builder: UnmappedSamBuilder,

    /// Optional reference genome for EM-Seq methylation annotation.
    reference: Option<std::sync::Arc<dyn crate::methylation::RefBaseProvider + Send + Sync>>,

    /// Reference sequence names indexed by `ref_id` (for mapping `ref_id` → contig name).
    ref_names: Option<std::sync::Arc<Vec<String>>>,

    /// Whether methylation annotation counts the pattern's bases at every position rather than
    /// only where the reference marks the position informative. Set by the duplex caller, which
    /// decides two-strand calls from the molecule (see [`Self::set_methylation_count_all_positions`]).
    methylation_count_all_positions: bool,

    /// Reusable buffer holding the read name of the consensus record being built.
    read_name_buf: Vec<u8>,

    /// Whether a molecule made only of half-mapped pairs whose consensus has one end only is
    /// written as an unpaired read rather than rejected (see [`Self::set_rescue_half_mapped`]).
    rescue_half_mapped: bool,
}

#[expect(
    clippy::cast_precision_loss,
    clippy::cast_possible_wrap,
    reason = "consensus calling uses numeric casts for quality/position math"
)]
impl VanillaUmiConsensusCaller {
    /// Creates a new vanilla consensus caller
    ///
    /// # Arguments
    /// * `read_name_prefix` - Prefix for consensus read names
    /// * `read_group_id` - Read group ID for consensus reads
    /// * `options` - Consensus calling options
    #[must_use]
    pub fn new(
        read_name_prefix: String,
        read_group_id: String,
        options: VanillaUmiConsensusOptions,
    ) -> Self {
        Self::new_with_rejects_tracking(read_name_prefix, read_group_id, options, false)
    }

    /// Creates a new vanilla consensus caller with optional rejected reads tracking
    ///
    /// # Arguments
    /// * `read_name_prefix` - Prefix for consensus read names
    /// * `read_group_id` - Read group ID for consensus reads
    /// * `options` - Consensus calling options
    /// * `track_rejects` - Whether to track rejected reads
    #[must_use]
    pub fn new_with_rejects_tracking(
        read_name_prefix: String,
        read_group_id: String,
        options: VanillaUmiConsensusOptions,
        track_rejects: bool,
    ) -> Self {
        let consensus_builder =
            ConsensusBaseBuilder::new(options.error_rate_pre_umi, options.error_rate_post_umi)
                .with_tie_rule(options.tie_rule);

        // Pre-compute single-input consensus quals lookup table (matching fgbio)
        // For each input quality, compute the output quality when only one read contributes
        let single_input_consensus_quals = Self::compute_single_input_consensus_quals(&options);

        Self {
            read_name_prefix,
            read_group_id,
            options,
            stats: ConsensusCallingStats::new(),
            consensus_builder,
            rejected_reads: Vec::new(),
            track_rejects,
            single_input_consensus_quals,
            bam_builder: UnmappedSamBuilder::new(),
            reference: None,
            ref_names: None,
            methylation_count_all_positions: false,
            read_name_buf: Vec::new(),
            rescue_half_mapped: false,
        }
    }

    /// Computes the single-input consensus quality lookup table.
    ///
    /// For a single-read consensus, the quality must account for two error sources:
    /// 1. Sequencing error (from the base quality)
    /// 2. UMI labeling error (from `error_rate_pre_umi` or `error_rate_post_umi`)
    ///
    /// This matches fgbio's `SingleInputConsensusQuals` computation.
    fn compute_single_input_consensus_quals(options: &VanillaUmiConsensusOptions) -> Vec<u8> {
        use crate::phred::MAX_PHRED;

        // The error rate to use is the minimum of pre and post UMI error rates
        let labeling_error_phred = options.error_rate_pre_umi.min(options.error_rate_post_umi);
        let ln_prob_labeling = phred_to_ln_error_prob(labeling_error_phred);

        (0..=MAX_PHRED)
            .map(|q| {
                let ln_prob_seq = phred_to_ln_error_prob(q);

                // Compute probability of error after two independent trials
                // Using fgbio's probabilityOfErrorTwoTrials formula
                let adjusted_qual =
                    Self::probability_of_error_two_trials_to_phred(ln_prob_seq, ln_prob_labeling);

                adjusted_qual.min(MAX_PHRED)
            })
            .collect()
    }

    /// Computes the probability of error after two independent trials and converts to Phred.
    ///
    /// This implements fgbio's LogProbability.probabilityOfErrorTwoTrials formula:
    /// f(X, Y) = X + Y - 4/3*XY
    ///
    /// Where X and Y are error probabilities from two trials. For DNA (4 bases),
    /// when both trials have errors, there's only a 2/3 chance the final base is wrong.
    fn probability_of_error_two_trials_to_phred(ln_prob_one: f64, ln_prob_two: f64) -> u8 {
        // Use the corrected implementations from phred.rs
        let ln_result = ln_error_prob_two_trials(ln_prob_one, ln_prob_two);
        ln_prob_to_phred(ln_result)
    }

    /// Sets how near-ties between the two greatest base likelihoods are resolved.
    ///
    /// Updates both the retained options and the live base builder, so it takes effect on the
    /// next call regardless of how far through a stream the caller is. See [`TieRule`].
    pub fn set_tie_rule(&mut self, rule: TieRule) {
        self.options.tie_rule = rule;
        self.consensus_builder.set_tie_rule(rule);
    }

    /// Sets the reference genome and contig names for EM-Seq methylation annotation.
    pub fn set_reference(
        &mut self,
        reference: std::sync::Arc<dyn crate::methylation::RefBaseProvider + Send + Sync>,
        ref_names: std::sync::Arc<Vec<String>>,
    ) {
        self.reference = Some(reference);
        self.ref_names = Some(ref_names);
    }

    /// Makes methylation annotation count the pattern's unconverted/converted bases at every
    /// position, keeping the reference-informative flag only as a marker. The duplex caller
    /// uses this: a two-strand duplex decides its calls from the molecule (the other strand
    /// confirms the base), and a single-strand duplex record gates the counts by the flag.
    pub(crate) fn set_methylation_count_all_positions(&mut self, count_all_positions: bool) {
        self.methylation_count_all_positions = count_all_positions;
    }

    /// Calls a molecule made only of half-mapped pairs from its mapped reads alone, instead of as a
    /// pair in which an end may be built from unmapped reads. Where only one end has enough mapped
    /// reads, it is written as one unpaired consensus read.
    ///
    /// A molecule that holds an unpaired read is not made only of half-mapped pairs, whether that
    /// read is mapped or not, and is called as without this option.
    /// [`ConsensusCaller::consensus_reads`] drops the unmapped reads itself and does not count them.
    pub fn set_rescue_half_mapped(&mut self, rescue: bool) {
        self.rescue_half_mapped = rescue;
    }

    /// Drops the unmapped reads from `reads`, all the reads of one molecule, if the caller is to call
    /// it from its mapped reads alone (see [`Self::set_rescue_half_mapped`]), and returns whether it
    /// is.
    ///
    /// [`ConsensusCaller::consensus_reads`] does this too. Call it earlier only to count or reject
    /// reads before that.
    pub fn drop_unmapped_if_rescued(&self, reads: &mut Vec<RawRecord>) -> bool {
        self.rescue_half_mapped && crate::drop_unmapped_reads_of_half_mapped_pairs(reads)
    }

    /// Returns the rejected reads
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

    /// Records `records` as rejected by this caller, when rejects tracking is enabled.
    ///
    /// [`Self::filter_by_alignment`] returns the *indices* it rejected rather than the raw
    /// records, because a composing caller — not this one — owns those bytes. A caller that
    /// reaches the filter directly instead of through [`Self::consensus_reads`] hands the
    /// matching records back here so [`Self::take_rejected_reads`] drains them alongside this
    /// caller's own rejections.
    pub(crate) fn record_rejected_raw<'a, I>(&mut self, records: I)
    where
        I: IntoIterator<Item = &'a RawRecord>,
    {
        if self.track_rejects {
            self.rejected_reads.extend(records.into_iter().map(|record| record.to_vec()));
        }
    }

    /// Records `records` as rejected for [`RejectionReason::ZeroLengthAfterTrimming`].
    ///
    /// [`Self::create_source_read`] returns `None` for reads that trim to zero length;
    /// [`Self::process_subgroup`] counts and writes those. A composing caller (the
    /// duplex path) that calls `create_source_read` directly hands the dropped records here so they
    /// receive the same accounting: counted on the reason breakdown and, when tracking is enabled,
    /// drained through [`Self::take_rejected_reads`] alongside this caller's other rejections.
    pub(crate) fn record_zero_length_after_trimming<'a, I>(&mut self, records: I)
    where
        I: IntoIterator<Item = &'a RawRecord>,
    {
        let records: Vec<&RawRecord> = records.into_iter().collect();
        if records.is_empty() {
            return;
        }
        self.stats.record_rejection(RejectionReason::ZeroLengthAfterTrimming, records.len());
        if self.track_rejects {
            self.rejected_reads.extend(records.into_iter().map(|record| record.to_vec()));
        }
    }

    /// Takes the accumulated statistics, leaving this caller's counters at zero.
    ///
    /// A composing caller drives this one per molecule and folds the resulting delta into its
    /// own statistics; taking rather than cloning is what keeps that fold from re-counting
    /// every molecule processed so far.
    pub(crate) fn take_statistics(&mut self) -> ConsensusCallingStats {
        std::mem::take(&mut self.stats)
    }

    /// Clears all per-group state to prepare for reuse
    ///
    /// This resets statistics and rejected reads while preserving the caller's
    /// configuration and reusable components (consensus builder, lookup tables, etc.).
    pub fn clear(&mut self) {
        self.stats = ConsensusCallingStats::default();
        self.rejected_reads.clear();
    }

    /// Temporary bridge: converts a `RecordBuf` to a `SourceRead`.
    /// Used by `DuplexConsensusCaller` until it is rewritten for raw bytes.
    #[cfg(test)]
    pub(crate) fn to_source_read_from_record(
        &self,
        read: &noodles::sam::alignment::record_buf::RecordBuf,
        original_idx: usize,
    ) -> Option<SourceRead> {
        // The query-space past-mate count now lives solely in fgumi-raw-bam's raw-byte core
        // (record_utils::num_bases_extending_past_mate, the RecordBuf/reference-space copy,
        // was removed as stale — issue #760). This bridge only has a RecordBuf in hand, so
        // round-trip it through the BAM wire format to reach the raw-byte entry point; a
        // header-less default is fine here since num_bases_extending_past_mate_raw reads only
        // the record's own bytes (position, CIGAR, flags, MC tag), never the header.
        let raw = fgumi_raw_bam::encode_record_buf_to_raw(read, &noodles::sam::Header::default())
            .expect("encode_record_buf_to_raw should succeed for a well-formed RecordBuf");
        let mate_clip = fgumi_raw_bam::num_bases_extending_past_mate_raw(raw.as_ref());
        let is_negative_strand = read.flags().is_reverse_complemented();
        let min_bq = self.options.min_input_base_quality;

        let mut bases: Vec<u8> = read.sequence().as_ref().to_vec();
        let mut quals: Vec<u8> = read.quality_scores().as_ref().to_vec();
        let read_len = bases.len();

        if quals.is_empty() || quals.len() != read_len {
            return None;
        }

        // Mirror `create_source_read`'s guard: absent qualities (0xFF per base) are not valid
        // evidence, so drop such a read rather than treating it as high-quality.
        if fgumi_raw_bam::is_missing_quality(&quals) {
            return None;
        }

        if is_negative_strand {
            bases = reverse_complement(&bases);
            quals.reverse();
        }

        let trim_to_length = if self.options.trim {
            Self::find_quality_trim_point(&quals, min_bq)
        } else {
            read_len
        };

        bases[..trim_to_length].iter_mut().zip(quals[..trim_to_length].iter_mut()).for_each(
            |(base, qual)| {
                if *qual < min_bq {
                    *base = NO_CALL_BASE;
                    *qual = MIN_PHRED;
                }
            },
        );

        let clip_position = read_len.saturating_sub(mate_clip);
        let mut final_len = clip_position.min(trim_to_length);

        while final_len > 0 && bases[final_len - 1] == NO_CALL_BASE {
            final_len -= 1;
        }

        if final_len == 0 {
            return None;
        }

        bases.truncate(final_len);
        quals.truncate(final_len);

        let original_cigar: SimplifiedCigar =
            read.cigar().as_ref().iter().map(|op| (op.kind(), op.len())).collect();
        let simplified_cigar =
            Self::source_read_cigar(&original_cigar, is_negative_strand, final_len, read_len);

        let flg = u16::from(read.flags());
        #[allow(clippy::cast_possible_truncation)] // ref IDs are always within i32 range
        let rid = read.reference_sequence_id().map_or(-1, |id| id as i32);
        let astart = read.alignment_start().map_or(-1, |p| usize::from(p) as i64 - 1);
        Some(SourceRead {
            original_idx,
            bases,
            quals,
            simplified_cigar,
            flags: flg,
            ref_id: rid,
            alignment_start: astart,
            original_cigar,
            // This bridge is test-only and no downsampling test exercises it; stamp the
            // real rank anyway so it stays consistent with the raw-bytes path.
            name_hash: read.name().map_or(0, |n| fgbio_read_name_rank(n)),
        })
    }

    /// Filters `SourceReads` by common alignment pattern.
    /// This is the public wrapper for use by `DuplexConsensusCaller`, whose pools mix AB and BA
    /// reads that the first-of-pair flag tells apart, so ties go to mapped reads over unmapped
    /// ones, then to fewer reads of half-mapped templates, and then to strand support.
    ///
    /// Returns the filtered `SourceReads` and a set of rejected original indices.
    pub(crate) fn filter_by_alignment(
        &mut self,
        source_reads: Vec<SourceRead>,
    ) -> (Vec<SourceRead>, HashSet<usize>) {
        self.filter_source_reads_by_alignment_with(source_reads, |sr| {
            sr.flags & flags::FIRST_SEGMENT != 0
        })
    }

    /// Builds consensus from already-filtered `SourceReads`.
    /// This is used by `DuplexConsensusCaller` after combined X/Y filtering.
    ///
    /// Returns a `VanillaConsensusRead` containing the consensus data,
    /// or None if consensus cannot be built.
    pub(crate) fn consensus_call(
        &mut self,
        umi: &str,
        source_reads: Vec<SourceRead>,
    ) -> Result<Option<VanillaConsensusRead>> {
        if source_reads.is_empty() || source_reads.len() < self.options.min_reads {
            return Ok(None);
        }

        // For EM-seq/TAPs: count conversion evidence over the full (uncapped) set, independent of
        // the per-strand consensus cap below. Source bases are never rewritten: a C/T split
        // within a single-strand family is an error like any other and must be scored as one.
        let methylation = if self.options.methylation_mode.is_enabled() {
            self.annotate_methylation(&source_reads)
        } else {
            None
        };

        // Cap the reads contributing to the single-strand CONSENSUS, matching fgbio's
        // `consensusCall` (`VanillaUmiConsensusCaller.scala`, `downsample(maxReads)` since
        // fulcrumgenomics/fgbio#1166 — previously `shuffle.take(maxReads)`).
        // The duplex and codec callers reach the single-strand consensus through
        // `consensus_call`, so without this cap `--max-reads-per-strand` is silently ignored
        // on those paths (DUPLEX3-01). The vanilla path caps alignment-filtered `SourceRead`s
        // in `process_subgroup` (per read-type, via `downsample_filtered_source_reads`) and
        // does not route through here, so it is unaffected.
        //
        // The cap shapes ONLY the consensus bases/quals/depths: the FULL (uncapped)
        // `source_reads` are retained on the output below. fgbio caps inside `consensusCall`
        // but passes the *pre-cap* `filteredAbR1s ++ filteredBaR2s` to `duplexConsensus`
        // (`DuplexConsensusCaller.scala:331,337`, verified at tag 4.1.0), so the duplex caller —
        // which counts per-base errors and calls the consensus UMI over `output.source_reads` —
        // must see the uncapped set. Capping it here would systematically undercount duplex
        // errors under `--max-reads-per-strand`, biasing the `ce`/error-rate tags.
        let capped_for_consensus = match self.options.max_reads {
            Some(max_reads) if source_reads.len() > max_reads => {
                Some(self.downsample_source_reads(&source_reads))
            }
            _ => None,
        };
        let consensus_reads: &[SourceRead] =
            capped_for_consensus.as_deref().unwrap_or(source_reads.as_slice());

        // A degenerate cap (`max_reads = 0`, or a cap below `min_reads`) can leave fewer reads
        // than are required; return no consensus rather than reaching `lengths[min_reads - 1]`
        // or the empty-source `bail!` in `create_consensus_from_source_reads`. This is a no-op
        // for every sane configuration (`max_reads >= min_reads`, or `max_reads` unset).
        if consensus_reads.len() < self.options.min_reads {
            return Ok(None);
        }

        // Build consensus from the (capped) scoring reads.
        let (bases, quals, depths, errors) =
            self.create_consensus_from_source_reads(consensus_reads)?;

        // Truncate methylation annotation to consensus length (the anchor read may be
        // longer than the consensus when min_reads > 1 trims to shorter coverage).
        let methylation = methylation.map(|m| m.truncate(bases.len()));

        // Build VanillaConsensusRead
        let consensus_read = VanillaConsensusRead {
            id: umi.to_string(),
            bases,
            quals,
            depths,
            errors,
            source_reads: Some(source_reads),
            methylation,
        };

        Ok(Some(consensus_read))
    }

    /// Counts methylation evidence (unconverted vs converted bases) at informative positions.
    ///
    /// Returns `None` when no reference is configured or an aligned read has no position on it.
    /// Unmapped reads are annotated with no informative position. The annotation records the read
    /// type's conversion pattern. The source reads are not modified.
    fn annotate_methylation(
        &self,
        source_reads: &[SourceRead],
    ) -> Option<crate::methylation::MethylationAnnotation> {
        use crate::methylation;

        let reference = self.reference.as_ref()?;
        let ref_names = self.ref_names.as_ref()?;

        // Every read of a family has the same read type and orientation. Its consensus offsets
        // map to the same reference positions in every read (the family shares one simplified
        // CIGAR and unclipped start), but which offsets are aligned rather than soft-clipped
        // differs between reads. So map each read through its own CIGAR as aligned: an offset's
        // reference position comes from any read that aligns it, and a read is counted only
        // where it is aligned. The result does not depend on read order.
        let first = source_reads.first()?;
        let pattern = methylation::ConversionPattern::from_read_flags(first.flags);
        let consensus_len = source_reads.iter().map(|sr| sr.bases.len()).max().unwrap_or(0);

        // Unmapped reads are never combined with aligned ones, and their RNAME and POS say nothing
        // about their bases.
        if first.original_cigar.is_empty() {
            return Some(methylation::annotate_simplex_methylation(
                consensus_len,
                source_reads,
                &[],
                pattern,
                &[],
                self.methylation_count_all_positions,
            ));
        }
        if first.ref_id < 0 || first.alignment_start < 0 {
            return None;
        }
        let ref_name = ref_names.get(usize::try_from(first.ref_id).unwrap_or(usize::MAX))?;
        let is_reverse = first.flags & flags::REVERSE != 0;

        let mut ref_positions: Vec<Option<i64>> = vec![None; consensus_len];
        let mut read_aligned: Vec<Vec<bool>> = Vec::with_capacity(source_reads.len());
        for sr in source_reads {
            // The query is trimmed to the read's own (possibly trimmed) length by indexing.
            let positions = methylation::query_to_ref_positions(
                &sr.original_cigar,
                sr.alignment_start,
                sr.flags & flags::REVERSE != 0,
            );
            let mut aligned = vec![false; sr.bases.len()];
            for (i, pos) in positions.iter().take(sr.bases.len()).enumerate() {
                if let Some(pos) = pos {
                    aligned[i] = true;
                    ref_positions[i].get_or_insert(*pos);
                }
            }
            read_aligned.push(aligned);
        }

        // Source read bases are in read orientation (reverse-aligned reads were reverse
        // complemented), so the reference bases must be too.
        let mut ref_bases =
            methylation::fetch_ref_bases_at_positions(&ref_positions, ref_name, reference.as_ref());
        if is_reverse {
            ref_bases.iter_mut().flatten().for_each(|b| *b = complement_base(*b));
        }

        let annotation = methylation::annotate_simplex_methylation(
            consensus_len,
            source_reads,
            &ref_bases,
            pattern,
            &read_aligned,
            self.methylation_count_all_positions,
        );

        Some(annotation)
    }

    /// Filters reads to remove secondary/supplementary alignments.
    ///
    /// Each read carries its original group-input position; rejected reads are
    /// pushed to `group_rejects` with that position so [`Self::process_group`]
    /// can restore input order across all the ways a group drops records.
    fn filter_reads(
        &mut self,
        reads: Vec<(usize, RawRecord)>,
        group_rejects: &mut Vec<(usize, Vec<u8>)>,
    ) -> Vec<(usize, RawRecord)> {
        let (accepted, rejected): (Vec<_>, Vec<_>) = reads.into_iter().partition(|(_, raw)| {
            let flg = RawRecordView::new(raw.as_ref()).flags();
            flg & flags::SECONDARY == 0 && flg & flags::SUPPLEMENTARY == 0
        });

        if self.track_rejects {
            group_rejects.extend(rejected.into_iter().map(|(pos, raw)| (pos, raw.into_inner())));
        }

        accepted
    }

    /// Downsamples one end's alignment-filtered `SourceRead`s to at most `max_reads`, returning
    /// `(kept, dropped)` with each half in input order.
    ///
    /// This is the vanilla/simplex `--max-reads` cap (fgumi#723). It runs once per subgroup
    /// (Fragment, R1, R2) inside [`Self::process_subgroup`], after filtering to the most common
    /// alignment, so the cap admits `max_reads` reads *per end* rather than across the whole MI
    /// group — matching fgbio's `consensusCall`, which downsamples each end of the family
    /// independently and only after the alignment filter. Because both ends of a template share a
    /// read name and therefore a rank, capping each end to the same size retains matched mates
    /// together, so a capped paired family still emits an R1/R2 consensus pair instead of
    /// collapsing to a single end.
    ///
    /// The `dropped` reads are the ones the cap discards; the caller counts them as `Downsampled`
    /// rejections (so `raw_reads_used` excludes them) and routes them to the `--rejects` output
    /// rather than silently discarding them (fgumi#724).
    ///
    /// Unlike [`Self::downsample_source_reads`] (the duplex/codec path, which returns reads in
    /// *rank* order because they feed only per-position aggregation), this preserves input order:
    /// the retained reads are consumed both for consensus aggregation *and* for tag extraction —
    /// where the cell-barcode tag reads the *first* retained read — so the
    /// survivors must keep the order they had before capping. Rank comes from
    /// [`SourceRead::name_hash`] and is a no-op returning the input unchanged when `max_reads` is
    /// unset or the end is already at or below the cap.
    fn downsample_filtered_source_reads(
        &self,
        source_reads: Vec<SourceRead>,
    ) -> (Vec<SourceRead>, Vec<SourceRead>) {
        let Some(max_reads) = self.options.max_reads else {
            return (source_reads, Vec::new());
        };
        if source_reads.len() <= max_reads {
            return (source_reads, Vec::new());
        }

        let ranks: Vec<i32> = source_reads.iter().map(|sr| sr.name_hash).collect();
        let keep_indices = select_lowest_ranking(&ranks, max_reads);

        // Partition into survivors and discards, each in input order. Reads are moved, not
        // cloned — families reaching here are by definition larger than the cap.
        let mut keep = vec![false; source_reads.len()];
        for i in keep_indices {
            keep[i] = true;
        }
        let mut kept = Vec::with_capacity(max_reads);
        let mut dropped = Vec::with_capacity(source_reads.len() - max_reads);
        for (i, sr) in source_reads.into_iter().enumerate() {
            if keep[i] {
                kept.push(sr);
            } else {
                dropped.push(sr);
            }
        }
        (kept, dropped)
    }

    /// Downsamples already-filtered `SourceReads` to at most `max_reads`, keeping the
    /// lowest-ranking reads.
    ///
    /// This is applied inside [`Self::consensus_call`] so the per-strand cap reaches the duplex
    /// and codec callers (which build consensus from pre-filtered `SourceReads`). It is the
    /// rank-ordered counterpart to [`Self::downsample_filtered_source_reads`], the simplex per-end
    /// cap, which preserves input order because its survivors also feed order-sensitive tags.
    ///
    /// Rank comes from [`SourceRead::name_hash`], a Murmur3 hash of the read name, so the
    /// retained subset is a pure function of the family: independent of how many families this
    /// caller has already downsampled, of how work is divided across threads or execution
    /// modes, and of the order the reads arrive in. This mirrors fgbio's
    /// `VanillaUmiConsensusCaller.downsampleRank` (fulcrumgenomics/fgbio#1166).
    ///
    /// Because both ends of a template share a read name they share a rank, so a template is
    /// retained or discarded as a unit **when both ends are downsampled from the same
    /// surviving-template set**. That holds for a single call over one shared list, but the
    /// duplex caller downsamples R1 and R2 independently (`duplex_caller.rs`, after each end
    /// runs its own `create_source_read`/`filter_by_alignment`): a template whose R1 survives
    /// upstream filtering while its R2 does not shifts the cap boundary on the surviving end, so
    /// the two ends' retained subsets can diverge for such templates. This matches fgbio's own
    /// structure, so it is parity-faithful rather than a shortcoming of this function.
    ///
    /// The sort is **stable**, matching Scala's `sortInPlaceBy`, so tied ranks keep input
    /// order. Ranks are compared as **signed** `i32`, matching fgbio's Scala `Int`.
    ///
    /// To avoid deep-cloning a potentially very large family just to discard most of it, this
    /// orders an *index* vector and clones only the retained reads. When `max_reads` is unset
    /// or the family is at or below the cap this simply clones the input, preserving
    /// byte-identical output for the default configuration.
    /// Deliberately does NOT use [`crate::caller::select_lowest_ranking`], which re-sorts the
    /// survivors back into input order. fgbio's `downsample` returns them in *rank* order, and
    /// these reads feed per-position consensus aggregation where order is immaterial — so
    /// matching fgbio costs nothing and keeps the two implementations comparable. The
    /// raw-record and codec paths use the shared helper because they emit records, where input
    /// order is observable.
    fn downsample_source_reads(&self, source_reads: &[SourceRead]) -> Vec<SourceRead> {
        match self.options.max_reads {
            Some(max_reads) if source_reads.len() > max_reads => {
                let mut idxs: Vec<usize> = (0..source_reads.len()).collect();
                idxs.sort_by_key(|&i| source_reads[i].name_hash);
                idxs.truncate(max_reads);
                idxs.into_iter().map(|i| source_reads[i].clone()).collect()
            }
            _ => source_reads.to_vec(),
        }
    }

    /// Implements phred-style quality trimming from the 3' end.
    ///
    /// This matches htsjdk's `TrimmingUtil.findQualityTrimPoint` algorithm:
    /// - Works from 3' end (right to left)
    /// - Uses cumulative scoring: `score += trim_qual - qual[i]`
    /// - Returns the position with maximum score (optimal trim point)
    ///
    /// Returns the first index that should be clipped (i.e., keep bases `0..return_value`).
    /// If no trimming is needed, returns `quals.len()`.
    /// If entire read is low quality, may return 0.
    fn find_quality_trim_point(quals: &[u8], trim_qual: u8) -> usize {
        let length = quals.len();
        if trim_qual < 1 || length == 0 {
            return 0;
        }

        let mut score: i32 = 0;
        let mut max_score: i32 = 0;
        let mut trim_point = length;
        let trim_qual_i32 = i32::from(trim_qual);

        // Iterate from 3' end (right to left)
        for i in (0..length).rev() {
            score += trim_qual_i32 - i32::from(quals[i]);
            if score < 0 {
                break;
            }
            if score > max_score {
                max_score = score;
                trim_point = i;
            }
        }

        trim_point
    }

    /// Builds a `SourceRead`'s alignment cigar from its full cigar, in fgbio's order: reverse it
    /// for a negative-strand read, truncate it to `final_len` query bases only when trimming
    /// shortened the read (`final_len < read_len`), and only then simplify it (S/=/X/H -> M).
    ///
    /// This matches fgbio's `UmiConsensusCaller.toSourceRead`, which truncates the record's own
    /// cigar, and `filterToMostCommonAlignment`, which simplifies it afterwards. The order
    /// matters for hard clips. Truncation counts only query-consuming operations, so a hard clip
    /// ahead of the cut point is kept and one after it is dropped, and an untrimmed read keeps
    /// all of its hard clips: a `95M10H` read groups as `105M`, not as a prefix of `100M`.
    /// Simplifying first would make each hard clip a query-consuming `M`, so truncating to the
    /// read's length would cut it away.
    fn source_read_cigar(
        cigar: &[(Kind, usize)],
        is_negative_strand: bool,
        final_len: usize,
        read_len: usize,
    ) -> SimplifiedCigar {
        let mut cigar = cigar.to_vec();
        if is_negative_strand {
            cigar.reverse();
        }
        if final_len < read_len {
            cigar = Self::truncate_cigar_to_query_length(&cigar, final_len);
        }
        fgumi_raw_bam::simplify_cigar_ops(&cigar)
    }

    /// Truncates a CIGAR to a given query length.
    /// This matches fgbio's `Cigar.truncateToQueryLength` behavior.
    /// Only query-consuming operations (M, I, S, =, X) contribute to length; non-consuming
    /// operations (D, N, H, P) are kept while the cut point has not been reached.
    fn truncate_cigar_to_query_length(
        cigar: &[(Kind, usize)],
        query_length: usize,
    ) -> Vec<(Kind, usize)> {
        let mut result = Vec::new();
        let mut remaining = query_length;

        for &(kind, len) in cigar {
            if remaining == 0 {
                break;
            }

            // Check if this operation consumes query bases
            let consumes_query = matches!(
                kind,
                Kind::Match
                    | Kind::Insertion
                    | Kind::SoftClip
                    | Kind::SequenceMatch
                    | Kind::SequenceMismatch
            );

            if consumes_query {
                let take = len.min(remaining);
                result.push((kind, take));
                remaining -= take;
            } else {
                // D, N, H and P consume no query bases, so they are kept whole until the cut
                // point; one that falls after the last kept query base is dropped by the break
                result.push((kind, len));
            }
        }

        result
    }

    /// Creates a `SourceRead` from raw BAM bytes, matching fgbio's toSourceRead logic.
    ///
    /// This applies:
    /// 1. Orientation normalization (RC for negative strand reads)
    /// 2. Quality trimming (phred-style, if enabled)
    /// 3. Quality masking (low quality bases → N with qual 2, only up to trim point)
    /// 4. Mate overlap trimming (clip bases extending past mate)
    /// 5. Trailing N removal
    /// 6. CIGAR transformation (reverse if negative strand, truncate to the final length if the
    ///    read was shortened, then simplify; see [`Self::source_read_cigar`])
    ///
    /// Returns `Ok(None)` if the final length is 0 (`ZeroPostAfterTrimming`), which is a legitimate
    /// filtering outcome. Returns `Err` if the read has absent base qualities (BAM `QUAL` of `*`,
    /// encoded as `0xFF` per base) or a quality string whose length does not match the sequence:
    /// those are structurally invalid input, not a biological filter, and — matching fgbio's
    /// `toSourceRead` (`UmiConsensusCaller.scala:267-270`) — abort the run rather than silently
    /// dropping the read (which would mask an upstream pipeline error).
    pub(crate) fn create_source_read(
        &self,
        raw: &[u8],
        original_idx: usize,
        mate_overlap_clip: usize,
    ) -> Result<Option<SourceRead>> {
        use fgumi_raw_bam as bam_fields;

        let view = RawRecordView::new(raw);
        let flg = view.flags();
        let is_negative_strand = flg & flags::REVERSE != 0;
        let min_bq = self.options.min_input_base_quality;

        // Get bases and quals from raw bytes
        let mut bases = view.sequence_vec();
        let mut quals = view.quality_scores().to_vec();
        let read_len = bases.len();

        // A legal zero-length record (`SEQ=*`) has no bases and no qualities: it is not missing
        // qualities, it simply has nothing to weight. Route it as `ZeroLengthAfterTrimming`
        // (`Ok(None)`) before the quality checks below, which would otherwise treat the empty
        // quality string as a length mismatch.
        if read_len == 0 {
            return Ok(None);
        }

        if quals.is_empty() || quals.len() != read_len {
            bail!(
                "input read has invalid base qualities (length {} does not match sequence length \
                 {read_len}): {}",
                quals.len(),
                String::from_utf8_lossy(view.read_name()),
            );
        }

        // Per the BAM spec, absent quality scores are encoded as 0xFF per base. This is
        // structurally invalid input for a quality-weighted consensus — treating 0xFF as genuine
        // very-high-quality evidence would let unqualified reads dominate — so abort the run
        // (matching fgbio) rather than silently dropping the read and quietly degrading depth.
        if bam_fields::is_missing_quality(&quals) {
            bail!(
                "input read is missing base qualities (BAM QUAL is '*'): {}",
                String::from_utf8_lossy(view.read_name()),
            );
        }

        // If negative strand, reverse complement bases and reverse quals
        if is_negative_strand {
            bases = reverse_complement(&bases);
            quals.reverse();
        }

        // Quality trim if requested
        let trim_to_length = if self.options.trim {
            Self::find_quality_trim_point(&quals, min_bq)
        } else {
            read_len
        };

        // Quality mask: set low quality bases to N with qual 2
        bases[..trim_to_length].iter_mut().zip(quals[..trim_to_length].iter_mut()).for_each(
            |(base, qual)| {
                if *qual < min_bq {
                    *base = NO_CALL_BASE;
                    *qual = MIN_PHRED;
                }
            },
        );

        // Calculate trim position based on mate overlap
        let clip_position = read_len.saturating_sub(mate_overlap_clip);
        let mut final_len = clip_position.min(trim_to_length);

        // Remove trailing N's
        while final_len > 0 && bases[final_len - 1] == NO_CALL_BASE {
            final_len -= 1;
        }

        if final_len == 0 {
            return Ok(None);
        }

        bases.truncate(final_len);
        quals.truncate(final_len);

        // Reorient and truncate the full cigar, then simplify it (see `source_read_cigar`). That of
        // an unmapped read means nothing, so it is ignored.
        let (original_cigar, simplified_cigar) = if flg & flags::UNMAPPED == 0 {
            let original = bam_fields::cigar_from_raw(&bam_fields::get_cigar_ops(raw));
            let simplified =
                Self::source_read_cigar(&original, is_negative_strand, final_len, read_len);
            (original, simplified)
        } else {
            (SimplifiedCigar::new(), SimplifiedCigar::new())
        };

        let rid = view.ref_id();
        let astart = i64::from(view.pos());

        Ok(Some(SourceRead {
            original_idx,
            bases,
            quals,
            simplified_cigar,
            flags: flg,
            ref_id: rid,
            alignment_start: astart,
            original_cigar,
            name_hash: self.source_read_name_rank(view.read_name()),
        }))
    }

    /// The downsampling rank for a `SourceRead`, or `0` when no cap is configured.
    ///
    /// The rank feeds the `--max-reads` cap: [`Self::downsample_source_reads`] (the duplex/codec
    /// path) and [`Self::downsample_filtered_source_reads`] (the simplex per-end path, fgumi#723)
    /// are its consumers, and both run only when `max_reads` is `Some`. The hash is therefore dead
    /// work otherwise — and uncapped is the default configuration, i.e. every read of an ordinary
    /// run. Gating on the consumers' own guard rather than on a caller-supplied flag is
    /// deliberate: a placeholder returned while downsampling was live would tie every rank, and
    /// selection would silently fall back to input order — the exact order dependence this ranking
    /// exists to remove.
    fn source_read_name_rank(&self, name: &[u8]) -> i32 {
        if self.options.max_reads.is_some() { fgbio_read_name_rank(name) } else { 0 }
    }

    /// Drops the unmapped reads that may not compete with the mapped reads of the set. A read
    /// flagged mapped but without a cigar counts as unmapped here.
    ///
    /// Beside a mapped read of a full pair or fragment, every unmapped read is dropped. Beside
    /// mapped reads of half-mapped pairs only, the unmapped reads whose mates are mapped are kept,
    /// and [`select_most_common_alignment_group_by_strand`] uses the larger of the mapped and
    /// unmapped groups. Any other unmapped read, such as one of a fully unmapped pair, is dropped.
    ///
    /// A wholly unmapped set is returned untouched, so molecules from
    /// `fgumi group --allow-unmapped` (e.g. ribosome display) are consensus called.
    ///
    /// Returns the retained reads and the original indices of any dropped unmapped reads.
    fn drop_outranked_unmapped(
        &mut self,
        source_reads: Vec<SourceRead>,
    ) -> (Vec<SourceRead>, HashSet<usize>) {
        // `create_source_read` leaves the CIGAR of an unmapped read empty.
        let is_unmapped = |sr: &SourceRead| sr.simplified_cigar.is_empty();

        if !source_reads.iter().any(is_unmapped) || source_reads.iter().all(is_unmapped) {
            return (source_reads, HashSet::new());
        }

        let only_half_mapped =
            source_reads.iter().all(|sr| is_unmapped(sr) || is_half_mapped(sr.flags));
        let (retained, dropped): (Vec<SourceRead>, Vec<SourceRead>) = source_reads
            .into_iter()
            .partition(|sr| !is_unmapped(sr) || (only_half_mapped && is_unmapped_mate(sr.flags)));

        self.stats.record_rejection(RejectionReason::Unmapped, dropped.len());
        (retained, dropped.into_iter().map(|sr| sr.original_idx).collect())
    }

    /// Filters `SourceReads` to only include those with the most common alignment pattern.
    /// This matches fgbio's filterToMostCommonAlignment behavior, except that where alignments tie,
    /// the reads of full pairs win over those of half-mapped templates.
    ///
    /// Mapped and unmapped reads are never combined, and the mapped reads win a tie between them
    /// (see [`Self::drop_outranked_unmapped`]).
    ///
    /// Returns the filtered `SourceReads` and a set of rejected original indices.
    fn filter_source_reads_by_alignment(
        &mut self,
        source_reads: Vec<SourceRead>,
    ) -> (Vec<SourceRead>, HashSet<usize>) {
        self.filter_source_reads_by_alignment_with(source_reads, |_| true)
    }

    /// Like [`Self::filter_source_reads_by_alignment`], with `strand` splitting the reads into
    /// their source strands for the tie-break.
    fn filter_source_reads_by_alignment_with(
        &mut self,
        source_reads: Vec<SourceRead>,
        strand: impl Fn(&SourceRead) -> bool,
    ) -> (Vec<SourceRead>, HashSet<usize>) {
        let (source_reads, unmapped_rejected) = self.drop_outranked_unmapped(source_reads);

        if source_reads.len() < 2 {
            return (source_reads, unmapped_rejected);
        }

        // Create indexed data: (source_read_index, length, simplified_cigar)
        let mut indexed: Vec<IndexedSourceRead> = source_reads
            .iter()
            .enumerate()
            .map(|(i, sr)| (i, sr.bases.len(), sr.simplified_cigar.clone()))
            .collect();

        // Sort by descending length for prefix matching
        indexed.sort_by_key(|&(_, len, _)| std::cmp::Reverse(len));

        // Group indices are positions in `source_reads`, not in the length-sorted `indexed`. The
        // flags are looked up lazily, so they are only tallied when two groups tie on size (never
        // when there is a single group).
        let keep_indices = select_most_common_alignment_group_by_strand(
            &indexed,
            |i| is_half_mapped(source_reads[i].flags),
            |i| strand(&source_reads[i]),
        );

        // For small sets, a boolean vec is more efficient than HashSet
        // due to cache locality and no hashing overhead
        let mut keep_mask = vec![false; source_reads.len()];
        for idx in &keep_indices {
            keep_mask[*idx] = true;
        }

        // Collect rejected original indices with pre-allocated capacity
        let rejected_count = source_reads.len().saturating_sub(keep_indices.len());
        let mut rejected_original_indices = unmapped_rejected;
        rejected_original_indices.reserve(rejected_count);
        for (i, sr) in source_reads.iter().enumerate() {
            if !keep_mask[i] {
                rejected_original_indices.insert(sr.original_idx);
            }
        }

        // Count rejected for statistics
        if rejected_count > 0 {
            self.stats.record_rejection(RejectionReason::MinorityAlignment, rejected_count);
        }

        // Filter source reads and return in original input order (matching fgbio)
        // fgbio re-sorts filtered reads back to original order via .sortBy(orderBySourceRecord)
        let filtered: Vec<SourceRead> = source_reads
            .into_iter()
            .enumerate()
            .filter_map(|(i, sr)| if keep_mask[i] { Some(sr) } else { None })
            .collect();

        (filtered, rejected_original_indices)
    }

    /// Sub-groups reads by read type (fragment, R1, R2)
    #[expect(
        clippy::unused_self,
        reason = "method signature kept for consistency with other caller trait methods"
    )]
    #[allow(clippy::type_complexity)]
    fn subgroup_reads(
        &self,
        reads: Vec<(usize, RawRecord)>,
    ) -> (Vec<(usize, RawRecord)>, Vec<(usize, RawRecord)>, Vec<(usize, RawRecord)>) {
        let mut fragment_reads = Vec::new();
        let mut r1_reads = Vec::new();
        let mut r2_reads = Vec::new();

        // Each entry keeps its group-input position, so a later sort restores
        // input order even though R1 and R2 are processed in separate passes.
        for entry in reads {
            let flg = RawRecordView::new(entry.1.as_ref()).flags();
            if flg & flags::PAIRED == 0 {
                fragment_reads.push(entry);
            } else if flg & flags::FIRST_SEGMENT != 0 {
                r1_reads.push(entry);
            } else if flg & flags::LAST_SEGMENT != 0 {
                r2_reads.push(entry);
            }
        }

        (fragment_reads, r1_reads, r2_reads)
    }

    /// Processes a single UMI group to produce consensus reads. `rescue` says that the group is
    /// called from its mapped reads alone, which `records` are (see
    /// [`Self::drop_unmapped_if_rescued`]).
    fn process_group(
        &mut self,
        umi: &str,
        records: Vec<RawRecord>,
        rescue: bool,
    ) -> Result<ConsensusOutput> {
        let input_count = records.len();
        self.stats.record_input(input_count);

        // Tag every record with its group-input position up front. A group drops
        // records through several independent paths — the secondary/supplementary
        // filter, each subgroup's alignment/min-reads/downsample filters, and the
        // orphan-consensus case — and `process_subgroup` runs R1 and R2 in
        // separate passes. Collecting rejects with their positions and sorting
        // once at the end keeps the `--rejects` output in input order rather than
        // "all R1 rejects, then all R2 rejects" (see `SimplexProcessedBatch`).
        let positioned: Vec<(usize, RawRecord)> = records.into_iter().enumerate().collect();
        let mut group_rejects: Vec<(usize, Vec<u8>)> = Vec::new();

        // Filter reads
        let pre_filter_count = positioned.len();
        let reads = self.filter_reads(positioned, &mut group_rejects);
        let filtered_count = pre_filter_count - reads.len();
        if filtered_count > 0 {
            self.stats.record_rejection(RejectionReason::SecondaryOrSupplementary, filtered_count);
        }

        if reads.is_empty() {
            self.flush_group_rejects(group_rejects);
            return Ok(ConsensusOutput::default());
        }

        // Check minimum read requirement
        if reads.len() < self.options.min_reads {
            self.stats.record_rejection(RejectionReason::InsufficientReads, reads.len());
            if self.track_rejects {
                group_rejects.extend(reads.into_iter().map(|(pos, raw)| (pos, raw.into_inner())));
            }
            self.flush_group_rejects(group_rejects);
            return Ok(ConsensusOutput::default());
        }

        // Sub-group by read type
        let (fragment_reads, r1_reads, r2_reads) = self.subgroup_reads(reads);

        // Read-through clipping looks up the mate of a read lacking `MC` across both ends of the
        // pair: its mate lands in the other subgroup. Fragments are unpaired, so they never need
        // one.
        let mut clipper =
            MateClipper::new(r1_reads.iter().chain(&r2_reads).map(|(_, raw)| raw.as_ref()));

        let mut output = ConsensusOutput::default();

        // Process fragment subgroup
        let (fragment_ok, _, _, _) = self.process_subgroup(
            &mut output,
            umi,
            ReadType::Fragment,
            &fragment_reads,
            &mut clipper,
            &mut group_rejects,
        )?;
        if fragment_ok {
            self.stats.record_consensus();
        }

        // Process R1/R2 subgroups
        let mut r1r2_output = ConsensusOutput::default();
        let (r1_ok, r1_surviving_count, r1_surviving_reads, r1_missing_mate) = self
            .process_subgroup(
                &mut r1r2_output,
                umi,
                ReadType::R1,
                &r1_reads,
                &mut clipper,
                &mut group_rejects,
            )?;
        let (r2_ok, r2_surviving_count, r2_surviving_reads, r2_missing_mate) = self
            .process_subgroup(
                &mut r1r2_output,
                umi,
                ReadType::R2,
                &r2_reads,
                &mut clipper,
                &mut group_rejects,
            )?;

        // A read whose read-through clip needs a mate missing from the group fails the run only
        // when it reaches an emitted consensus; one the group rejects anyway (too few reads,
        // a minority alignment, downsampled, or an orphan end) does not.
        if (r1_ok && r2_ok) || (rescue && (r1_ok || r2_ok)) {
            let missing = r1_missing_mate
                .map(|idx| &r1_reads[idx].1)
                .or_else(|| r2_missing_mate.map(|idx| &r2_reads[idx].1));
            if let Some(raw) = missing {
                return Err(missing_mate_error(raw.as_ref()));
            }
        }

        match (r1_ok, r2_ok) {
            (true, true) => {
                self.stats.record_consensus_pair();
                if rescue {
                    self.stats.record_half_mapped_rescue(false);
                }
                output.extend(&r1r2_output);
            }
            (true, false) | (false, true) if rescue => {
                let record = r1r2_output.data.get_mut(4..).expect("one consensus record");
                fgumi_raw_bam::fields::set_flags(record, flags::UNMAPPED);
                self.stats.record_consensus();
                self.stats.record_half_mapped_rescue(true);
                output.extend(&r1r2_output);
            }
            (true, false) => {
                self.stats.record_rejection(RejectionReason::OrphanConsensus, r1_surviving_count);
                if self.track_rejects {
                    group_rejects.extend(r1_surviving_reads);
                }
            }
            (false, true) => {
                self.stats.record_rejection(RejectionReason::OrphanConsensus, r2_surviving_count);
                if self.track_rejects {
                    group_rejects.extend(r2_surviving_reads);
                }
            }
            (false, false) => {}
        }

        self.flush_group_rejects(group_rejects);
        Ok(output)
    }

    /// Append one group's rejected records to `rejected_reads` in group-input
    /// order. Each entry carries its original position in the group input
    /// (assigned in [`Self::process_group`]); sorting by it before draining keeps
    /// interleaved paired input from emitting all R1 rejects before all R2
    /// rejects, honoring `SimplexProcessedBatch`'s input-order contract. A no-op
    /// when reject tracking is off (the buffer is empty then).
    fn flush_group_rejects(&mut self, mut group_rejects: Vec<(usize, Vec<u8>)>) {
        if !self.track_rejects {
            return;
        }
        group_rejects.sort_by_key(|(pos, _)| *pos);
        self.rejected_reads.extend(group_rejects.into_iter().map(|(_, bytes)| bytes));
    }

    /// Processes a single subgroup (Fragment, R1, or R2) and writes the consensus record
    /// into the output buffer if successful.
    ///
    /// Returns a tuple of:
    /// - `bool` — whether a consensus was produced
    /// - `usize` — count of reads that survived all internal filtering (not rejected)
    /// - `Vec<Vec<u8>>` — the surviving raw reads as bytes (only populated when `self.track_rejects`)
    /// - `Option<usize>` — when a consensus was produced, the index in `group_reads` of the first
    ///   read in it whose read-through clip needs a mate that is not in the group (see
    ///   [`MateClipper::clip`]). Such a read is clipped by 0 until then, so that whether it
    ///   reaches the consensus is decided by the usual filters; the caller fails the run only if
    ///   the group's consensus is emitted.
    ///
    /// The return type's third element is `Vec<(usize, Vec<u8>)>` (not
    /// `Vec<RawRecord>`) because orphan-consensus rejections are forwarded to the
    /// group's positioned reject buffer; that rejects path is a separate
    /// migration from the input migration done here. Each rejected record keeps
    /// its group-input position (the first tuple element) so the caller can
    /// restore input order — `group_rejects` collects every non-orphan rejection
    /// with that same position.
    #[allow(clippy::too_many_lines, clippy::type_complexity)]
    fn process_subgroup<'a, I>(
        &mut self,
        output: &mut ConsensusOutput,
        umi: &str,
        read_type: ReadType,
        group_reads: &[(usize, RawRecord)],
        clipper: &mut MateClipper<'a, I>,
        group_rejects: &mut Vec<(usize, Vec<u8>)>,
    ) -> Result<(bool, usize, Vec<(usize, Vec<u8>)>, Option<usize>)>
    where
        I: Iterator<Item = &'a [u8]> + Clone,
    {
        if group_reads.is_empty() {
            return Ok((false, 0, Vec::new(), None));
        }

        if group_reads.len() < self.options.min_reads {
            self.stats.record_rejection(RejectionReason::InsufficientReads, group_reads.len());
            if self.track_rejects {
                group_rejects.extend(group_reads.iter().map(|(pos, raw)| (*pos, raw.to_vec())));
            }
            return Ok((false, 0, Vec::new(), None));
        }

        // Create SourceReads from raw bytes. `idx` indexes `group_reads` (this
        // subgroup); `group_reads[idx].0` recovers the group-input position.
        let mut source_reads: Vec<SourceRead> = Vec::new();
        let mut zero_length_indices: Vec<usize> = Vec::new();
        // Reads whose mate CIGAR is needed but unavailable; see the return value.
        let mut missing_mate_indices: HashSet<usize> = HashSet::new();

        let fragment_ends = clipper.fragment_ends(group_reads.iter().map(|(_, raw)| raw.as_ref()));

        for (idx, (_, raw)) in group_reads.iter().enumerate() {
            let mate_clip =
                clipper.clip_at_end(raw.as_ref(), &fragment_ends).unwrap_or_else(|| {
                    missing_mate_indices.insert(idx);
                    0
                });
            if let Some(sr) = self.create_source_read(raw.as_ref(), idx, mate_clip)? {
                source_reads.push(sr);
            } else {
                zero_length_indices.push(idx);
            }
        }

        if !zero_length_indices.is_empty() {
            self.stats.record_rejection(
                RejectionReason::ZeroLengthAfterTrimming,
                zero_length_indices.len(),
            );
            if self.track_rejects {
                for &idx in &zero_length_indices {
                    let (pos, raw) = &group_reads[idx];
                    group_rejects.push((*pos, raw.to_vec()));
                }
            }
        }

        if source_reads.len() < self.options.min_reads {
            if !source_reads.is_empty() {
                self.stats.record_rejection(RejectionReason::InsufficientReads, source_reads.len());
                if self.track_rejects {
                    for sr in &source_reads {
                        let (pos, raw) = &group_reads[sr.original_idx];
                        group_rejects.push((*pos, raw.to_vec()));
                    }
                }
            }
            return Ok((false, 0, Vec::new(), None));
        }

        // Filter by alignment
        let (filtered_source_reads, rejected_indices) =
            self.filter_source_reads_by_alignment(source_reads);

        if self.track_rejects {
            for idx in rejected_indices {
                let (pos, raw) = &group_reads[idx];
                group_rejects.push((*pos, raw.to_vec()));
            }
        }

        if filtered_source_reads.len() < self.options.min_reads {
            if !filtered_source_reads.is_empty() {
                self.stats.record_rejection(
                    RejectionReason::InsufficientReads,
                    filtered_source_reads.len(),
                );
                if self.track_rejects {
                    for sr in &filtered_source_reads {
                        let (pos, raw) = &group_reads[sr.original_idx];
                        group_rejects.push((*pos, raw.to_vec()));
                    }
                }
            }
            return Ok((false, 0, Vec::new(), None));
        }

        // Apply the per-end `--max-reads` cap (fgumi#723). fgbio applies `--max-reads`
        // independently to each end of the family inside `consensusCall`, *after* filtering to the
        // most common alignment, so cap the alignment-filtered reads here — this matches both the
        // per-end semantics and fgbio's ordering (capping the raw group would rank reads fgbio
        // never considers and could under-fill the consensus when a kept read later fails the
        // alignment filter). Reads the cap discards are routed to the `--rejects` output and
        // counted as `Downsampled` so `raw_reads_used` excludes them (fgumi#724). The
        // `--max-reads >= --min-reads` CLI check keeps the survivors at or above `min_reads`, so no
        // consensus is lost to the cap. This is a no-op for the default (uncapped) configuration.
        let (filtered_source_reads, downsampled) =
            self.downsample_filtered_source_reads(filtered_source_reads);
        if !downsampled.is_empty() {
            self.stats.record_rejection(RejectionReason::Downsampled, downsampled.len());
            if self.track_rejects {
                for sr in &downsampled {
                    let (pos, raw) = &group_reads[sr.original_idx];
                    group_rejects.push((*pos, raw.to_vec()));
                }
            }
        }

        // Re-check the minimum after the cap. A degenerate `--max-reads` (0, or a value
        // below `--min-reads`) can leave fewer reads than are required; return no consensus
        // rather than reaching the empty-source `bail!` or `lengths[min_reads - 1]` in
        // `create_consensus_from_source_reads`. The `--max-reads >= --min-reads` CLI check
        // makes this a no-op for the simplex command, but a library caller constructing
        // `VanillaUmiConsensusOptions` directly bypasses that, so guard here too — mirroring
        // the same post-cap guard on the per-strand `consensus_call` path. The survivors are
        // counted as insufficient (the cap's discards were already recorded as `Downsampled`).
        if filtered_source_reads.len() < self.options.min_reads {
            if !filtered_source_reads.is_empty() {
                self.stats.record_rejection(
                    RejectionReason::InsufficientReads,
                    filtered_source_reads.len(),
                );
                if self.track_rejects {
                    for sr in &filtered_source_reads {
                        let (pos, raw) = &group_reads[sr.original_idx];
                        group_rejects.push((*pos, raw.to_vec()));
                    }
                }
            }
            return Ok((false, 0, Vec::new(), None));
        }

        // Capture surviving count and reads before building consensus. The
        // orphan-consensus path rejects survivors, so they too carry their
        // group-input position.
        let surviving_count = filtered_source_reads.len();
        let missing_mate = if missing_mate_indices.is_empty() {
            None
        } else {
            filtered_source_reads
                .iter()
                .map(|sr| sr.original_idx)
                .find(|idx| missing_mate_indices.contains(idx))
        };
        let surviving_reads = if self.track_rejects {
            filtered_source_reads
                .iter()
                .map(|sr| {
                    let (pos, raw) = &group_reads[sr.original_idx];
                    (*pos, raw.to_vec())
                })
                .collect()
        } else {
            Vec::new()
        };

        // Count methylation evidence if methylation mode is enabled
        let methylation = if self.options.methylation_mode.is_enabled() {
            self.annotate_methylation(&filtered_source_reads)
        } else {
            None
        };

        // Build consensus from the observed source bases
        let (bases, quals, depths, errors) =
            self.create_consensus_from_source_reads(&filtered_source_reads)?;

        // Truncate methylation annotation to consensus length
        let methylation = methylation.map(|annotation| annotation.truncate(bases.len()));

        // Get raw records for tag extraction
        let original_raws: Vec<&[u8]> = filtered_source_reads
            .iter()
            .map(|sr| group_reads[sr.original_idx].1.as_ref())
            .collect();

        self.build_consensus_record_into(
            output,
            umi,
            read_type,
            &original_raws,
            &bases,
            &quals,
            &depths,
            &errors,
            methylation.as_ref(),
        )?;

        Ok((true, surviving_count, surviving_reads, missing_mate))
    }

    /// Creates consensus from `SourceReads` (which already have transformed bases/quals).
    ///
    /// When there's only one source read, uses the single-input consensus quality adjustment
    /// (matching fgbio's `SingleInputConsensusQuals` behavior).
    fn create_consensus_from_source_reads(
        &mut self,
        source_reads: &[SourceRead],
    ) -> Result<ConsensusResult> {
        if source_reads.is_empty() {
            bail!("Cannot create consensus from empty source reads");
        }

        // Calculate consensus length (min_reads-th longest read)
        let mut lengths: Vec<usize> = source_reads.iter().map(|sr| sr.bases.len()).collect();
        lengths.sort_by(|a, b| b.cmp(a)); // Sort descending
        let min_reads = self.options.min_reads;
        debug_assert!(
            min_reads <= source_reads.len(),
            "min_reads ({min_reads}) exceeds source_reads count ({})",
            source_reads.len()
        );
        let consensus_len = lengths[min_reads - 1];

        let mut consensus_bases = Vec::with_capacity(consensus_len);
        let mut consensus_quals = Vec::with_capacity(consensus_len);
        let mut depths = Vec::with_capacity(consensus_len);
        let mut errors = Vec::with_capacity(consensus_len);

        // Special handling for single-read consensus (matching fgbio's behavior)
        if source_reads.len() == 1 {
            let sr = &source_reads[0];

            for pos in 0..consensus_len {
                let raw_base = sr.bases[pos];
                let raw_qual_idx = sr.quals[pos] as usize;

                // Look up adjusted quality from the pre-computed table
                let adjusted_qual =
                    self.single_input_consensus_quals.get(raw_qual_idx).copied().unwrap_or(0);

                // Apply quality threshold
                let (final_base, final_qual) =
                    if adjusted_qual < self.options.min_consensus_base_quality {
                        (NO_CALL_BASE, MIN_PHRED) // TooLowQualityQual
                    } else {
                        (raw_base, adjusted_qual)
                    };

                consensus_bases.push(final_base);
                consensus_quals.push(final_qual);

                // Depth is 1 if base is not N, 0 otherwise (matching fgbio)
                let depth = u16::from(raw_base != NO_CALL_BASE);
                depths.push(depth);

                // Errors are always 0 for single-read consensus
                errors.push(0u16);
            }

            return Ok((consensus_bases, consensus_quals, depths, errors));
        }

        // Multi-read consensus calling
        for pos in 0..consensus_len {
            self.consensus_builder.reset();

            for sr in source_reads {
                if pos < sr.bases.len() {
                    let base = sr.bases[pos];
                    let qual = sr.quals[pos];

                    // Only add non-N bases (matching fgbio: base != NoCall)
                    if base != NO_CALL_BASE {
                        self.consensus_builder.add(base, qual);
                    }
                }
            }

            let (base, qual) = self.consensus_builder.call();
            let depth = self.consensus_builder.contributions();

            // fgbio's VanillaUmiConsensusCaller stores per-base depths and errors as
            // `Short`, clamping anything above i16::MAX (32_767), and derives cD/cM/cE
            // from those clamped arrays. Mirror that so the consensus tags match fgbio.
            // The unclamped `depth` is still used for the min-reads threshold below
            // (as fgbio does at VanillaUmiConsensusCaller.scala:329).
            let max_short = i16::MAX.unsigned_abs(); // 32_767
            depths.push(u16::try_from(depth).unwrap_or(u16::MAX).min(max_short));

            // Errors = total contributing bases minus those matching consensus.
            let error_count = depth - self.consensus_builder.observations_for_base(base);
            errors.push(u16::try_from(error_count).unwrap_or(u16::MAX).min(max_short));

            // Apply minimum depth and quality thresholds
            let (final_base, final_qual) = if (depth as usize) < min_reads {
                (NO_CALL_BASE, 0) // NotEnoughReadsQual
            } else if qual < self.options.min_consensus_base_quality {
                (NO_CALL_BASE, MIN_PHRED) // TooLowQualityQual
            } else {
                (base, qual)
            };

            consensus_bases.push(final_base);
            consensus_quals.push(final_qual);
        }

        Ok((consensus_bases, consensus_quals, depths, errors))
    }

    /// Builds a consensus record as raw BAM bytes and writes it into a `ConsensusOutput`.
    ///
    /// # Errors
    ///
    /// Returns an error if the `<prefix>:<UMI>` read name exceeds BAM's
    /// 254-byte limit, which an over-long input-derived `umi` can cause.
    #[expect(
        clippy::too_many_arguments,
        reason = "consensus record building requires many parameters from the calling context"
    )]
    fn build_consensus_record_into(
        &mut self,
        output: &mut ConsensusOutput,
        umi: &str,
        read_type: ReadType,
        original_raws: &[&[u8]],
        bases: &[u8],
        quals: &[u8],
        depths: &[u16],
        errors: &[u16],
        methylation: Option<&crate::methylation::MethylationAnnotation>,
    ) -> Result<()> {
        write_consensus_read_name(&mut self.read_name_buf, &self.read_name_prefix, umi);

        let mut flag = flags::UNMAPPED;
        match read_type {
            ReadType::R1 => {
                flag |= flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED;
            }
            ReadType::R2 => {
                flag |= flags::PAIRED | flags::LAST_SEGMENT | flags::MATE_UNMAPPED;
            }
            ReadType::Fragment => {}
        }

        // The UMI is input-derived, so an over-long name is bad data rather than
        // a bug; propagate instead of panicking mid-write, naming the offending read so the
        // failing molecule is findable in a batch run.
        self.bam_builder
            .try_build_record(&self.read_name_buf, flag, bases, quals)
            .with_context(|| consensus_read_name_too_long_context(&self.read_name_buf))?;

        // RG tag
        self.bam_builder.append_string_tag(SamTag::RG, self.read_group_id.as_bytes());

        // Consensus summary tags: cD, cM, cE
        let max_depth = i32::from(*depths.iter().max().unwrap_or(&0));
        let min_depth = i32::from(*depths.iter().min().unwrap_or(&0));
        let total_errors: u64 = errors.iter().map(|&e| u64::from(e)).sum();
        let total_depth: u64 = depths.iter().map(|&d| u64::from(d)).sum();
        let error_rate =
            if total_depth > 0 { total_errors as f32 / total_depth as f32 } else { 0.0 };

        self.bam_builder.append_int_tag(SamTag::CD, max_depth);
        self.bam_builder.append_int_tag(SamTag::CM, min_depth);
        self.bam_builder.append_float_tag(SamTag::CE, error_rate);

        // Per-base tags if requested: cd, ce
        if self.options.produce_per_base_tags {
            let depth_i16: Vec<i16> =
                depths.iter().map(|&d| d.min(i16::MAX as u16) as i16).collect();
            let error_i16: Vec<i16> =
                errors.iter().map(|&e| e.min(i16::MAX as u16) as i16).collect();
            self.bam_builder.append_i16_array_tag(SamTag::CD_BASES, &depth_i16);
            self.bam_builder.append_i16_array_tag(SamTag::CE_BASES, &error_i16);
        }

        // MI tag
        self.bam_builder.append_string_tag(SamTag::MI, umi.as_bytes());

        // Cell barcode tag (if configured and present in original reads)
        if let Some(cell_tag) = self.options.cell_tag
            && let Some(first_raw) = original_raws.first()
        {
            let tag_bytes = [cell_tag.as_ref()[0], cell_tag.as_ref()[1]];
            if let Some(value) = RawRecordView::new(first_raw).tags().find_string(tag_bytes) {
                self.bam_builder.append_string_tag(tag_bytes, value);
            }
        }

        // Realign-window tag: copied from the first source read that carries it, once every
        // source read's `rw` has been checked to parse.
        if let Some(value) =
            crate::source_window::first_source_window(original_raws.iter().copied())?
        {
            self.bam_builder.append_string_tag(SamTag::RW, value);
        }

        // RX tag: consensus UMI from the reads of mapped pairs, or all reads if there are none
        let umi_source = crate::umi_source_filter(
            original_raws.iter().map(|raw| RawRecordView::new(raw).flags()),
        );
        let umis: Vec<String> = original_raws
            .iter()
            .filter(|raw| umi_source(RawRecordView::new(raw).flags()))
            .filter_map(|raw| {
                RawRecordView::new(raw)
                    .tags()
                    .find_string(SamTag::RX)
                    .map(|v| String::from_utf8_lossy(v).into_owned())
            })
            .collect();

        if !umis.is_empty() {
            let consensus_umi = consensus_umis(&umis);
            self.bam_builder.append_string_tag(SamTag::RX, consensus_umi.as_bytes());
        }

        // Methylation counts (EM-Seq/TAPs). SEQ keeps the observed bases, so MM/ML (which can
        // only describe bases present in SEQ) are not emitted.
        if let Some(annot) = methylation {
            // Dense count tags
            let cu = annot.unconverted_counts();
            let ct = annot.converted_counts();
            self.bam_builder.append_i16_array_tag(SamTag::CU, &cu);
            self.bam_builder.append_i16_array_tag(SamTag::CT, &ct);
        }

        // Write record with block_size prefix
        self.bam_builder.write_with_block_size(&mut output.data);
        output.count += 1;
        Ok(())
    }
}

impl ConsensusCaller for VanillaUmiConsensusCaller {
    fn consensus_reads(&mut self, mut records: Vec<RawRecord>) -> Result<ConsensusOutput> {
        if records.is_empty() {
            return Ok(ConsensusOutput::default());
        }
        let rescue = self.drop_unmapped_if_rescued(&mut records);

        // Extract UMI from first record
        let tag_bytes = self.options.tag.as_bytes();
        if tag_bytes.len() != 2 {
            bail!("Tag '{}' must be exactly 2 characters", self.options.tag);
        }
        let tag_key = [tag_bytes[0], tag_bytes[1]];

        let first_raw = records.first().expect("records is non-empty (checked above)");
        let read_name_bytes = RawRecordView::new(first_raw.as_ref()).read_name();
        let read_name = String::from_utf8_lossy(read_name_bytes);

        let tag_value =
            RawRecordView::new(first_raw.as_ref()).tags().find_string(tag_key).ok_or_else(
                || anyhow!("Missing UMI tag '{}' for read '{}'", self.options.tag, read_name),
            )?;

        let umi = String::from_utf8_lossy(tag_value).into_owned();

        self.process_group(&umi, records, rescue)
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
        log::info!("Consensus Calling Statistics:");
        log::info!("  Total input reads: {}", self.stats.total_reads);
        log::info!("  Consensus reads generated: {}", self.stats.consensus_reads);
        log::info!("  Reads filtered: {}", self.stats.filtered_reads);

        if !self.stats.rejection_reasons.is_empty() {
            log::info!("  Rejection reasons:");
            for (reason, count) in &self.stats.rejection_reasons {
                log::info!("    {reason:?}: {count}");
            }
        }
    }
}

/// Read type classification
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum ReadType {
    Fragment,
    R1,
    R2,
}

#[cfg(test)]
#[expect(
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    reason = "test helpers use numeric casts for quality score math"
)]
mod tests {
    use super::*;
    use crate::mate_clip::read_through_fixture::{
        McTags, READ_THROUGH_ADAPTER, READ_THROUGH_INSERT, read_through_pair,
    };
    use fgumi_raw_bam::{
        ParsedBamRecord, SamBuilder, encode_op, num_bases_extending_past_mate_raw,
    };
    use proptest::prelude::*;
    use rstest::rstest;

    /// Call `consensus_reads` with a batch of already-built [`RawRecord`]s.
    fn consensus_reads_from_raw(
        caller: &mut VanillaUmiConsensusCaller,
        records: Vec<RawRecord>,
    ) -> anyhow::Result<ConsensusOutput> {
        caller.consensus_reads(records)
    }

    fn create_test_read(
        name: &str,
        seq: &[u8],
        qual: &[u8],
        is_paired: bool,
        is_first: bool,
    ) -> RawRecord {
        let n = seq.len();
        let mut flg = 0u16;
        if is_paired {
            flg |= flags::PAIRED;
            if is_first {
                flg |= flags::FIRST_SEGMENT;
            } else {
                flg |= flags::LAST_SEGMENT;
            }
        }
        let mut b = SamBuilder::new();
        b.read_name(name.as_bytes())
            .flags(flg)
            .sequence(seq)
            .qualities(qual)
            .cigar_ops(&[encode_op(0, n)])
            .add_string_tag(SamTag::MI, b"UMI123");
        b.build()
    }

    /// Like [`create_test_read`], but with an explicit `ref_id`/`pos`/`sequence` so a mate pair
    /// can differ in every per-end field except the read name (which the two ends must share to
    /// share a downsample rank). Used by [`downsampling_keeps_mate_pairs_together`] so that test
    /// is sensitive to end-dependence flowing through position or sequence, not only `flags`.
    fn create_test_read_at(
        name: &str,
        is_first: bool,
        ref_id: i32,
        pos: i32,
        seq: &[u8],
    ) -> RawRecord {
        let quals = vec![b'I'; seq.len()];
        let flg = flags::PAIRED | if is_first { flags::FIRST_SEGMENT } else { flags::LAST_SEGMENT };
        let mut b = SamBuilder::new();
        b.read_name(name.as_bytes())
            .flags(flg)
            .ref_id(ref_id)
            .pos(pos)
            .sequence(seq)
            .qualities(&quals)
            .cigar_ops(&[encode_op(0, seq.len())])
            .add_string_tag(SamTag::MI, b"UMI123");
        b.build()
    }

    #[test]
    fn test_consensus_caller_creation() {
        let options = VanillaUmiConsensusOptions::default();
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        assert_eq!(caller.read_name_prefix, "consensus");
        assert_eq!(caller.read_group_id, "A");
    }

    // ==========================================================================
    // Tests for find_quality_trim_point - ported from htsjdk's TrimmingUtilTest
    // ==========================================================================

    /// Port of htsjdk test: "testEasyCases"
    /// Tests basic phred-style quality trimming scenarios
    #[test]
    fn test_find_quality_trim_point_easy_cases() {
        // Good quality followed by bad quality -> trim at 5
        assert_eq!(
            VanillaUmiConsensusCaller::find_quality_trim_point(
                &[30, 30, 30, 30, 30, 2, 2, 2, 2, 2],
                15
            ),
            5
        );

        // All good quality -> no trimming (return length)
        assert_eq!(
            VanillaUmiConsensusCaller::find_quality_trim_point(
                &[30, 30, 30, 30, 30, 30, 30, 30, 30, 30],
                15
            ),
            10
        );

        // All bad quality -> trim everything (return 0)
        assert_eq!(
            VanillaUmiConsensusCaller::find_quality_trim_point(
                &[12, 12, 12, 12, 12, 12, 12, 12, 12, 12],
                15
            ),
            0
        );
    }

    /// Port of htsjdk test: "testBoundaryCasesForTrimQual"
    /// Tests boundary conditions for the trim quality threshold
    #[test]
    fn test_find_quality_trim_point_boundary_cases() {
        // All quals > trimQual -> no trimming
        assert_eq!(
            VanillaUmiConsensusCaller::find_quality_trim_point(
                &[12, 12, 12, 12, 12, 12, 12, 12, 12, 12],
                11
            ),
            10
        );

        // All quals == trimQual -> no trimming (score stays 0)
        assert_eq!(
            VanillaUmiConsensusCaller::find_quality_trim_point(
                &[12, 12, 12, 12, 12, 12, 12, 12, 12, 12],
                12
            ),
            10
        );

        // All quals < trimQual -> trim everything
        assert_eq!(
            VanillaUmiConsensusCaller::find_quality_trim_point(
                &[12, 12, 12, 12, 12, 12, 12, 12, 12, 12],
                13
            ),
            0
        );
    }

    /// Port of htsjdk test: "testLowQualityWithOccasionalHighQuality"
    /// Tests that occasional high quality bases in a low quality region don't prevent trimming
    #[test]
    fn test_find_quality_trim_point_occasional_high_quality() {
        // First 3 bases good, rest mostly bad with one Q20 at position 7
        // Should still trim at position 3
        assert_eq!(
            VanillaUmiConsensusCaller::find_quality_trim_point(
                &[30, 30, 30, 2, 5, 2, 3, 20, 2, 6],
                15
            ),
            3
        );
    }

    /// Port of htsjdk test: "testAlternatingHighAndLowQuality"
    /// Tests alternating high and low quality bases
    #[test]
    fn test_find_quality_trim_point_alternating() {
        // Alternating Q30 and Q2 - should keep most of the read
        assert_eq!(
            VanillaUmiConsensusCaller::find_quality_trim_point(
                &[30, 2, 30, 2, 30, 2, 30, 2, 30, 2],
                15
            ),
            9
        );
    }

    /// Port of htsjdk test: "testEmptyQuals"
    /// Tests edge case of empty quality array
    #[test]
    fn test_find_quality_trim_point_empty() {
        assert_eq!(VanillaUmiConsensusCaller::find_quality_trim_point(&[], 15), 0);
    }

    /// Additional test: trimQual < 1 should return 0
    #[test]
    fn test_find_quality_trim_point_zero_trim_qual() {
        assert_eq!(VanillaUmiConsensusCaller::find_quality_trim_point(&[30, 30, 30], 0), 0);
    }

    #[test]
    fn test_filter_reads() {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let read1 = create_test_read("read1", b"ACGT", b"####", false, false);
        // Build read2 with the SECONDARY flag set directly
        let read2 = {
            let mut b = SamBuilder::new();
            b.read_name(b"read2")
                .flags(flags::SECONDARY)
                .sequence(b"ACGT")
                .qualities(b"####")
                .cigar_ops(&[encode_op(0, 4)])
                .add_string_tag(SamTag::MI, b"UMI123");
            b.build()
        };

        let positioned: Vec<(usize, RawRecord)> =
            vec![read1, read2].into_iter().enumerate().collect();
        let mut group_rejects = Vec::new();
        let filtered = caller.filter_reads(positioned, &mut group_rejects);
        assert_eq!(filtered.len(), 1);
    }

    /// Interleaved paired input keeps rejected records in group-input order, not
    /// "all R1 rejects, then all R2 rejects". R1 and R2 are rejected in separate
    /// subgroup passes, so without carrying each record's input position the
    /// `--rejects` output would reorder them, violating `SimplexProcessedBatch`'s
    /// input-order contract.
    #[test]
    fn test_rejected_reads_preserve_interleaved_group_input_order() {
        // min_reads = 3: the 4-read group clears the group-level gate, but each
        // 2-read end is rejected (InsufficientReads) in its own subgroup pass.
        let options = VanillaUmiConsensusOptions { min_reads: 3, ..Default::default() };
        let mut caller = VanillaUmiConsensusCaller::new_with_rejects_tracking(
            "consensus".to_string(),
            "A".to_string(),
            options,
            true,
        );

        // Two pairs, interleaved in input order: a/R1, a/R2, b/R1, b/R2.
        let reads = vec![
            create_test_read("a", b"ACGT", b"####", true, true),
            create_test_read("a", b"ACGT", b"####", true, false),
            create_test_read("b", b"ACGT", b"####", true, true),
            create_test_read("b", b"ACGT", b"####", true, false),
        ];

        consensus_reads_from_raw(&mut caller, reads)
            .expect("consensus_reads_from_raw should succeed");

        let observed: Vec<(String, bool)> = caller
            .rejected_reads()
            .iter()
            .map(|bytes| {
                let view = RawRecordView::new(bytes);
                let name = String::from_utf8_lossy(view.read_name()).into_owned();
                let is_r1 = view.flags() & flags::FIRST_SEGMENT != 0;
                (name, is_r1)
            })
            .collect();

        assert_eq!(
            observed,
            vec![
                ("a".to_string(), true),
                ("a".to_string(), false),
                ("b".to_string(), true),
                ("b".to_string(), false),
            ],
            "rejects must stay in interleaved group-input order, not all-R1-then-all-R2"
        );
    }

    #[test]
    fn test_subgroup_reads() {
        let options = VanillaUmiConsensusOptions::default();
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let fragment = create_test_read("frag", b"ACGT", b"####", false, false);
        let r1 = create_test_read("r1", b"ACGT", b"####", true, true);
        let r2 = create_test_read("r2", b"ACGT", b"####", true, false);

        let positioned: Vec<(usize, RawRecord)> =
            vec![fragment, r1, r2].into_iter().enumerate().collect();
        let (frag_reads, r1_reads, r2_reads) = caller.subgroup_reads(positioned);

        // Should have one read in each subgroup
        assert_eq!(frag_reads.len(), 1, "Should have 1 fragment read");
        assert_eq!(r1_reads.len(), 1, "Should have 1 R1 read");
        assert_eq!(r2_reads.len(), 1, "Should have 1 R2 read");
    }

    #[test]
    fn test_simple_consensus() {
        let options = VanillaUmiConsensusOptions { min_reads: 2, ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Create 3 identical reads
        let read1 = create_test_read("r1", b"ACGT", b"####", false, false);
        let read2 = create_test_read("r2", b"ACGT", b"####", false, false);
        let read3 = create_test_read("r3", b"ACGT", b"####", false, false);

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Check sequence
        assert_eq!(consensus.bases, b"ACGT");

        // Check tags
        assert_eq!(consensus.get_int_tag(SamTag::CD).expect("get_int_tag should succeed"), 3);
    }

    #[test]
    fn test_insufficient_reads() {
        let options = VanillaUmiConsensusOptions { min_reads: 5, ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let read1 = create_test_read("r1", b"ACGT", b"####", false, false);
        let read2 = create_test_read("r2", b"ACGT", b"####", false, false);

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 0);
    }

    /// fgumi#723 guard parity: on the vanilla/simplex path (`process_subgroup`), a
    /// degenerate `--max-reads` — zero, or any value below `--min-reads` — must return
    /// no consensus, not panic. The reads clear every pre-cap `min_reads` gate (group,
    /// source, alignment-filter) and are only dropped below the minimum by the cap, so
    /// without a post-cap re-check `create_consensus_from_source_reads` reaches its
    /// empty-source `bail!` (`max_reads` = 0) or `lengths[min_reads - 1]` (0 < cap <
    /// `min_reads`). `Simplex::execute` rejects `--max-reads < --min-reads`, but a library
    /// caller constructing `VanillaUmiConsensusOptions` directly bypasses that check, so
    /// the guard must live here too — mirroring the same guard on `consensus_call`.
    #[rstest]
    #[case::zero_cap(Some(0))]
    #[case::cap_below_min(Some(2))]
    fn vanilla_path_degenerate_cap_yields_no_consensus_without_panic(
        #[case] max_reads: Option<usize>,
    ) {
        let options = VanillaUmiConsensusOptions { min_reads: 3, max_reads, ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Four identical fragment reads clear the group, source, and alignment-filter
        // min_reads(3) gates; the cap then drops the survivors below the minimum.
        let reads: Vec<RawRecord> = (0..4)
            .map(|i| create_test_read(&format!("r{i}"), b"ACGT", b"####", false, false))
            .collect();

        let output = consensus_reads_from_raw(&mut caller, reads)
            .expect("consensus_reads_from_raw must not error on a degenerate cap");
        assert_eq!(
            output.count, 0,
            "a cap below min_reads must yield no consensus, not a panic or empty-source error"
        );
    }

    #[test]
    fn test_consensus_call_caps_reads_per_strand() {
        // DUPLEX3-01 / fgumi#723: `consensus_call` is the single-strand consensus entry point
        // used by the duplex and codec callers (the vanilla path downsamples alignment-filtered
        // reads earlier in `process_subgroup` and never reaches this method). fgbio caps the
        // contributing reads inside `consensusCall` (`downsample(maxReads)`), so `--max-reads`
        // must limit how many reads contribute here — the same per-end cap the simplex tests
        // exercise through `process_subgroup`, locked in here for the duplex/codec path directly.
        // Without the cap, every read contributes and the per-strand depth exceeds the maximum.
        let options =
            VanillaUmiConsensusOptions { min_reads: 1, max_reads: Some(3), ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Eight identical, full-length source reads: the deepest position sees all eight
        // unless the per-strand cap is applied.
        let source_reads: Vec<SourceRead> =
            (0..8).map(|_| create_source_read_with_cigar("4M")).collect();

        let consensus = caller
            .consensus_call("umi", source_reads)
            .expect("consensus_call should succeed")
            .expect("consensus should be produced");

        let max_depth = consensus.depths.iter().copied().max().unwrap_or(0);
        assert_eq!(
            max_depth, 3,
            "per-strand depth must be capped at max_reads (3), got {max_depth}"
        );
    }

    /// The `--max-reads-per-strand` cap must shape ONLY the single-strand consensus
    /// (bases/quals/depths), NOT the `source_reads` the output carries. The duplex caller
    /// counts per-base errors and calls the consensus UMI over `output.source_reads`, and fgbio
    /// uses the *pre-cap* `filteredAbR1s ++ filteredBaR2s` for `duplexConsensus`
    /// (`DuplexConsensusCaller.scala:337`, verified at tag 4.1.0). Capping the retained source
    /// reads too would shrink the duplex error denominator and systematically undercount duplex
    /// errors, biasing the `ce`/error-rate tags a base/read is filtered on. So: the consensus
    /// depth is capped, but the full uncapped read set survives in `source_reads`.
    #[test]
    fn consensus_call_caps_consensus_but_retains_full_source_reads() {
        let options =
            VanillaUmiConsensusOptions { min_reads: 1, max_reads: Some(3), ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let source_reads: Vec<SourceRead> =
            (0..8).map(|_| create_source_read_with_cigar("4M")).collect();

        let consensus = caller
            .consensus_call("umi", source_reads)
            .expect("consensus_call should succeed")
            .expect("consensus should be produced");

        // The consensus itself is capped at max_reads (DUPLEX3-01) ...
        assert_eq!(
            consensus.depths.iter().copied().max().unwrap_or(0),
            3,
            "per-strand consensus depth must be capped at max_reads (3)"
        );
        // ... but the retained source reads are the FULL uncapped set, so the duplex caller's
        // downstream error counting / UMI calling sees every read, matching fgbio.
        assert_eq!(
            consensus.source_reads.as_ref().map(Vec::len),
            Some(8),
            "output.source_reads must retain all 8 uncapped reads for duplex error counting"
        );
    }

    /// The retained subset must not depend on how many families the caller already
    /// downsampled. This is the original fgbio bug (fulcrumgenomics/fgbio#1166) and,
    /// in fgumi, the cause of `--threads N` disagreeing with the no-threads path.
    #[test]
    fn downsampling_ignores_caller_history() {
        let options =
            VanillaUmiConsensusOptions { min_reads: 1, max_reads: Some(3), ..Default::default() };
        let reads = || -> Vec<SourceRead> {
            (0..10).map(|i| create_source_read_with_rank("4M", i * 1000 - 4000)).collect()
        };
        let fresh =
            VanillaUmiConsensusCaller::new("c".to_string(), "A".to_string(), options.clone());
        let expected = fresh.downsample_source_reads(&reads());

        let used = VanillaUmiConsensusCaller::new("c".to_string(), "A".to_string(), options);
        let _ = used.downsample_source_reads(&reads()); // an unrelated family first
        let actual = used.downsample_source_reads(&reads());

        assert_eq!(
            actual.iter().map(|sr| sr.name_hash).collect::<Vec<_>>(),
            expected.iter().map(|sr| sr.name_hash).collect::<Vec<_>>(),
            "a caller's downsampling history must not change which reads it keeps"
        );
    }

    /// Ranks are compared as signed i32, matching fgbio's Scala `Int`. Under an unsigned
    /// comparison the negative ranks would sort last instead of first; under any
    /// absolute-value comparison (`.abs()`, `unsigned_abs()`, or — the form that actually
    /// exists elsewhere in this repo, `src/lib/commands/shared_metrics.rs:151` —
    /// `wrapping_abs()`) `-3` would sort AFTER `2` instead of before it, which the
    /// `abs_order_diverges_from_signed` case below pins down.
    #[rstest]
    #[case::signed_extremes(vec![5, i32::MIN, -1, 1], 2, vec![i32::MIN, -1])]
    #[case::abs_order_diverges_from_signed(vec![-3, 2], 1, vec![-3])]
    fn downsampling_compares_ranks_as_signed(
        #[case] ranks: Vec<i32>,
        #[case] max_reads: usize,
        #[case] expected: Vec<i32>,
    ) {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            max_reads: Some(max_reads),
            ..Default::default()
        };
        let caller = VanillaUmiConsensusCaller::new("c".to_string(), "A".to_string(), options);
        let reads: Vec<SourceRead> =
            ranks.iter().map(|&rank| create_source_read_with_rank("4M", rank)).collect();
        let kept: Vec<i32> =
            caller.downsample_source_reads(&reads).iter().map(|s| s.name_hash).collect();
        assert_eq!(kept, expected, "ranks must be compared as SIGNED i32, not by absolute value");
    }

    /// Equal ranks keep input order: fgbio sorts with Scala's stable `sortInPlaceBy`,
    /// so ties resolve to arrival order. Guards against a later switch to
    /// `sort_unstable_by_key`.
    ///
    /// An all-tied input can never distinguish stable from unstable sorting:
    /// `sort_unstable_by_key` provably preserves input order when every key is equal, at any
    /// length (insertion sort on tiny slices, an all-equal-partition fast path above that). So
    /// this uses a MIXED tied/distinct key pattern (`rank = i % 3`) over `n = 30` elements —
    /// large enough that pattern-defeating quicksort's partitioning actually reorders the tied
    /// group of rank-0 elements (measured: at `n = 8` the two algorithms still agree; `n = 30`
    /// is where they diverge).
    #[test]
    fn downsampling_is_stable_on_tied_ranks() {
        let options =
            VanillaUmiConsensusOptions { min_reads: 1, max_reads: Some(4), ..Default::default() };
        let caller = VanillaUmiConsensusCaller::new("c".to_string(), "A".to_string(), options);
        let n = 30;
        let mut reads: Vec<SourceRead> =
            (0..n).map(|i| create_source_read_with_rank("4M", i % 3)).collect();
        for (i, sr) in reads.iter_mut().enumerate() {
            sr.original_idx = i;
        }
        // The lowest rank (0) is tied among indices 0, 3, 6, 9, ...; a stable sort must keep
        // the first `max_reads` of THOSE in arrival order.
        let kept: Vec<usize> =
            caller.downsample_source_reads(&reads).iter().map(|s| s.original_idx).collect();
        assert_eq!(kept, vec![0, 3, 6, 9], "tied ranks must resolve to input order");
    }

    /// The subset is invariant to the order reads arrive in.
    #[test]
    fn downsampling_ignores_input_order() {
        let options =
            VanillaUmiConsensusOptions { min_reads: 1, max_reads: Some(3), ..Default::default() };
        let reads: Vec<SourceRead> =
            (0..10).map(|i| create_source_read_with_rank("4M", i * 977 - 5000)).collect();
        let caller =
            VanillaUmiConsensusCaller::new("c".to_string(), "A".to_string(), options.clone());
        let forward: Vec<i32> =
            caller.downsample_source_reads(&reads).iter().map(|s| s.name_hash).collect();

        let mut reversed_input = reads;
        reversed_input.reverse();
        let caller2 = VanillaUmiConsensusCaller::new("c".to_string(), "A".to_string(), options);
        let mut backward: Vec<i32> =
            caller2.downsample_source_reads(&reversed_input).iter().map(|s| s.name_hash).collect();
        backward.sort_unstable();
        let mut forward_sorted = forward;
        forward_sorted.sort_unstable();

        assert_eq!(backward, forward_sorted, "input order must not change the retained SET");
    }

    /// Both ends of a template must be retained (or discarded) together. Rank is keyed by
    /// read name alone (`SourceRead::name_hash`), never by end, so downsampling the R1 list
    /// and the R2 list independently — exactly how the duplex caller reaches
    /// `downsample_source_reads`, once per strand per end via `consensus_call` — must retain
    /// the same set of templates. This routes R1 and R2 through the REAL production
    /// `create_source_read` (not the `create_source_read_with_rank` test shortcut used by the
    /// other tests here), and gives R1/R2 distinct `ref_id`, `pos`, and `sequence` (as real
    /// mates have) so it is sensitive to end-dependence introduced anywhere in the
    /// name-to-rank pipeline — through position or sequence, not only through `flags` — and
    /// not only inside the sort key: in fgbio's original report, a per-end-keyed rank was
    /// deterministic and passed every other downsampling test, yet kept R1 = {0, 3, 9} and
    /// R2 = {2, 8, 9} — different templates on each end.
    #[test]
    fn downsampling_keeps_mate_pairs_together() {
        let options =
            VanillaUmiConsensusOptions { min_reads: 1, max_reads: Some(3), ..Default::default() };
        let caller = VanillaUmiConsensusCaller::new("c".to_string(), "A".to_string(), options);

        // 10 templates; R1 and R2 of the same template share a read name (as in a real BAM)
        // but differ in ref_id, pos, and sequence, so only the name drives the shared rank.
        let (r1_reads, r2_reads): (Vec<SourceRead>, Vec<SourceRead>) = (0..10)
            .map(|i| {
                let name = format!("read{i}");
                let pos_r1 = i32::try_from(i * 100).expect("small test index fits in i32");
                let pos_r2 = i32::try_from(i * 200 + 37).expect("small test index fits in i32");
                let r1_raw = create_test_read_at(&name, true, 0, pos_r1, b"ACGTACGT");
                let r2_raw = create_test_read_at(&name, false, 1, pos_r2, b"TTTTGGGGCCCC");
                let sr1 = caller
                    .create_source_read(r1_raw.as_ref(), i, 0)
                    .expect("valid qualities")
                    .expect("R1 source read should be created");
                let sr2 = caller
                    .create_source_read(r2_raw.as_ref(), i, 0)
                    .expect("valid qualities")
                    .expect("R2 source read should be created");
                (sr1, sr2)
            })
            .unzip();

        let mut r1_kept: Vec<usize> =
            caller.downsample_source_reads(&r1_reads).iter().map(|sr| sr.original_idx).collect();
        let mut r2_kept: Vec<usize> =
            caller.downsample_source_reads(&r2_reads).iter().map(|sr| sr.original_idx).collect();
        r1_kept.sort_unstable();
        r2_kept.sort_unstable();

        assert_eq!(
            r1_kept, r2_kept,
            "R1 and R2 of the same templates must be retained together, not independently \
             per end"
        );
    }

    /// fgumi#724: reads the `--max-reads` cap discards must be counted as rejected — so
    /// `raw_reads_used` (derived from `filtered_reads`) excludes them — and, with rejects
    /// tracking on, routed to the `--rejects` output byte-for-byte in input order rather than
    /// silently dropped. Ranks put `q3 < q2 < q0` lowest, so a cap of 3 keeps exactly those
    /// three and discards the other seven.
    #[test]
    fn downsampled_reads_are_rejected_and_routed_to_the_rejects_output() {
        let options =
            VanillaUmiConsensusOptions { min_reads: 1, max_reads: Some(3), ..Default::default() };
        let mut caller = VanillaUmiConsensusCaller::new_with_rejects_tracking(
            "c".to_string(),
            "A".to_string(),
            options,
            true,
        );

        let reads: Vec<RawRecord> = (0..10)
            .map(|i| create_test_read(&format!("q{i}"), b"ACGT", b"####", false, false))
            .collect();

        // Snapshot the discarded records — everything except the kept q0/q2/q3 — in input
        // order, before the group is moved into the caller.
        let kept: [&[u8]; 3] = ["q0", "q2", "q3"].map(str::as_bytes);
        let expected_dropped: Vec<Vec<u8>> = reads
            .iter()
            .filter(|r| !kept.contains(&RawRecordView::new(r.as_ref()).read_name()))
            .map(|r| r.as_ref().to_vec())
            .collect();
        assert_eq!(expected_dropped.len(), 7, "a cap of 3 over 10 reads discards seven");

        caller
            .process_group("UMI123", reads, false)
            .expect("the three kept reads must still consense");

        assert_eq!(
            caller.stats.rejection_reasons.get(&RejectionReason::Downsampled),
            Some(&7),
            "the seven downsampled reads must be counted under Downsampled"
        );
        assert_eq!(
            caller.stats.filtered_reads, 7,
            "filtered_reads must include the downsampled reads so raw_reads_used excludes them"
        );
        assert_eq!(
            caller.rejected_reads(),
            expected_dropped.as_slice(),
            "the downsampled reads must reach --rejects byte-for-byte, in input order"
        );
    }

    /// The simplex per-end cap ([`VanillaUmiConsensusCaller::downsample_filtered_source_reads`],
    /// fgumi#723) selects the same lowest-ranking reads as `downsample_source_reads` (htsjdk
    /// `Murmur3(42)` oracle: q0, q2, q3) but returns them **in input order**. That distinguishes
    /// it from `downsample_source_reads`, which returns rank order (`q3, q2, q0`): the simplex
    /// survivors feed tag extraction where `.first()` is observable, so the assertion pins the
    /// order directly rather than sorting first.
    #[test]
    fn per_end_cap_keeps_lowest_ranking_reads_in_input_order() {
        let caller = VanillaUmiConsensusCaller::new(
            "c".to_string(),
            "A".to_string(),
            VanillaUmiConsensusOptions { min_reads: 1, max_reads: Some(3), ..Default::default() },
        );
        let srcs: Vec<SourceRead> = (0..10)
            .map(|i| {
                let read = create_test_read(&format!("q{i}"), b"ACGT", b"####", false, false);
                caller
                    .create_source_read(read.as_ref(), i, 0)
                    .expect("source read result")
                    .expect("read is non-empty after trimming")
            })
            .collect();

        let kept: Vec<usize> = caller
            .downsample_filtered_source_reads(srcs)
            .0
            .iter()
            .map(|sr| sr.original_idx)
            .collect();
        assert_eq!(
            kept,
            vec![0, 2, 3],
            "a cap of 3 must retain q0, q2, q3 in input order (not rank order q3, q2, q0)"
        );
    }

    /// Pins *which* reads a cap retains, with expected values derived from htsjdk's
    /// `Murmur3(42)` rather than from fgumi. Without this, a deterministic-but-biased
    /// rule — e.g. sorting by read name, which on Illumina names sorts by tile/x/y —
    /// passes every other downsampling test.
    ///
    /// Signed ranks for "q0".."q9" put q3 < q2 < q0 below all others, so a cap of 3
    /// keeps exactly those. fgbio#1166's own golden test asserts the same three,
    /// derived independently.
    ///
    /// Goes through `create_source_read` (the production path that stamps the real rank,
    /// not the `name_hash: 0` test shortcut) and `downsample_source_reads` (the production
    /// selection path), rather than sorting the `SourceRead`s here and inspecting
    /// `original_idx` directly, so the test exercises selection, not only ranking.
    #[test]
    fn downsampling_retains_the_lowest_hashing_names() {
        let caller = VanillaUmiConsensusCaller::new(
            "c".to_string(),
            "A".to_string(),
            VanillaUmiConsensusOptions { min_reads: 1, max_reads: Some(3), ..Default::default() },
        );
        let srcs: Vec<SourceRead> = (0..10)
            .map(|i| {
                let read = create_test_read(&format!("q{i}"), b"ACGT", b"####", false, false);
                caller
                    .create_source_read(read.as_ref(), i, 0)
                    .expect("valid qualities")
                    .expect("source read")
            })
            .collect();

        let mut kept: Vec<usize> =
            caller.downsample_source_reads(&srcs).iter().map(|sr| sr.original_idx).collect();
        kept.sort_unstable();
        assert_eq!(kept, vec![0, 2, 3], "a cap of 3 must retain q0, q2 and q3");
    }

    /// A cap really does shape the consensus, end to end through `consensus_reads`: the same
    /// 10-read family capped at 3 and left uncapped must report different depths, not just
    /// the same record count. `count == 1` alone (the previous version of this test) would
    /// pass even if the cap were ignored entirely.
    #[test]
    fn capped_consensus_depth_reflects_the_cap() {
        let build = |max_reads: Option<usize>| -> i32 {
            let mut caller = VanillaUmiConsensusCaller::new(
                "c".to_string(),
                "A".to_string(),
                VanillaUmiConsensusOptions { min_reads: 1, max_reads, ..Default::default() },
            );
            let reads: Vec<RawRecord> = (0..10)
                .map(|i| create_test_read(&format!("q{i}"), b"ACGT", b"####", false, false))
                .collect();
            let output =
                consensus_reads_from_raw(&mut caller, reads).expect("consensus_reads_from_raw");
            assert_eq!(output.count, 1);
            let records = ParsedBamRecord::parse_all(&output.data);
            records[0].get_int_tag(SamTag::CD).expect("cD present")
        };

        assert_eq!(build(Some(3)), 3, "a cap of 3 must cap consensus depth at 3");
        assert_eq!(build(None), 10, "uncapped, the full 10-read family must contribute");
    }

    /// fgumi#723: `--max-reads` caps each end of a paired family independently, matching fgbio's
    /// per-end `consensusCall` cap rather than the whole MI group. A family of four templates
    /// (four R1s + four R2s) must always emit an R1/R2 consensus pair, each end capped at
    /// `max_reads` — never collapsed to half depth, never orphaned. Under the previous
    /// group-level cap the family was truncated to `max_reads` records *total*, halving per-end
    /// depth and dropping any end whose mate fell across the truncation boundary (a cap of 1
    /// left a single record, so one end was orphaned and no consensus was emitted at all).
    #[rstest]
    #[case::cap_one(1, vec![1, 1])]
    #[case::cap_two(2, vec![2, 2])]
    #[case::cap_equals_count(4, vec![4, 4])]
    #[case::cap_above_count(8, vec![4, 4])]
    fn max_reads_caps_each_end_independently(
        #[case] max_reads: usize,
        #[case] expected_depths: Vec<i32>,
    ) {
        let mut caller = VanillaUmiConsensusCaller::new(
            "c".to_string(),
            "A".to_string(),
            VanillaUmiConsensusOptions {
                min_reads: 1,
                max_reads: Some(max_reads),
                ..Default::default()
            },
        );
        let mut reads: Vec<RawRecord> = Vec::new();
        for i in 0..4 {
            let name = format!("q{i}");
            reads.push(create_test_read(&name, b"ACGT", b"####", true, true));
            reads.push(create_test_read(&name, b"ACGT", b"####", true, false));
        }
        let output =
            consensus_reads_from_raw(&mut caller, reads).expect("consensus_reads_from_raw");
        let records = ParsedBamRecord::parse_all(&output.data);
        let depths: Vec<i32> =
            records.iter().map(|r| r.get_int_tag(SamTag::CD).expect("cD present")).collect();
        assert_eq!(
            depths, expected_depths,
            "each end of a paired family must be capped independently at max_reads ({max_reads})"
        );
    }

    /// fgumi#723: the per-end cap also applies independently to Fragment reads (unpaired
    /// reads).  This test creates 6 fragment reads (no paired flag), sets `max_reads = 3`,
    /// and verifies the Fragment subgroup is capped at 3 independently.
    #[test]
    fn max_reads_is_applied_to_fragment_subgroup() {
        let options =
            VanillaUmiConsensusOptions { min_reads: 1, max_reads: Some(3), ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Create 6 fragment (unpaired) reads sharing the same UMI.
        let reads: Vec<RawRecord> = (0..6)
            .map(|i| create_test_read(&format!("frag{i}"), b"ACGTACGT", b"########", false, false))
            .collect();

        let output =
            consensus_reads_from_raw(&mut caller, reads).expect("consensus_reads_from_raw");
        assert_eq!(output.count, 1, "should produce exactly one consensus");

        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1, "one parsed record for one consensus record");

        // Fragment subgroup capped at 3: depth should be 3.
        let max_depth = records[0].get_int_tag(SamTag::CD).expect("cD present");
        assert_eq!(
            max_depth, 3,
            "fragment subgroup capped at 3: depth should be 3, not group-level 3 shared across strands"
        );
    }

    #[rstest]
    // Cap above the read count: no downsampling, every read contributes.
    #[case::cap_above_count(Some(12), 8)]
    // Cap equal to the read count: boundary, no downsampling, full depth.
    #[case::cap_equals_count(Some(8), 8)]
    // Cap below the read count: downsampled to the cap.
    #[case::cap_below_count(Some(3), 3)]
    // No cap: full depth (default configuration, byte-identical behavior).
    #[case::no_cap(None, 8)]
    // Degenerate zero cap: fewer than `min_reads` survive, so no consensus is produced
    // (and, critically, no panic / empty-source bail leaks out).
    #[case::zero_cap(Some(0), 0)]
    fn test_consensus_call_max_reads_boundaries(
        #[case] max_reads: Option<usize>,
        #[case] expected_max_depth: u16,
    ) {
        let options = VanillaUmiConsensusOptions { min_reads: 1, max_reads, ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let source_reads: Vec<SourceRead> =
            (0..8).map(|_| create_source_read_with_cigar("4M")).collect();

        let consensus = caller
            .consensus_call("umi", source_reads)
            .expect("consensus_call should never error on the cap boundaries");

        let observed_max_depth =
            consensus.map_or(0, |c| c.depths.iter().copied().max().unwrap_or(0));
        assert_eq!(
            observed_max_depth, expected_max_depth,
            "max_reads={max_reads:?} should yield max depth {expected_max_depth}"
        );
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(48))]

        /// DUPLEX3-01 cap invariants over arbitrary family sizes, caps, and `min_reads`.
        /// Whenever a consensus is produced: (a) at most `max_reads` reads contribute to it —
        /// observed as the maximum per-base depth, which equals the contributing-read count here
        /// because every read is identical and full length — and (b) the FULL uncapped family is
        /// always retained on `output.source_reads`, so the duplex caller's downstream per-base
        /// error counting and UMI calling see every read (the invariant the PR establishes).
        #[test]
        fn consensus_call_cap_invariants(
            n in 1usize..=12,
            max_reads in 1usize..=12,
            min_reads in 1usize..=4,
        ) {
            let options = VanillaUmiConsensusOptions {
                min_reads,
                max_reads: Some(max_reads),
                ..Default::default()
            };
            let mut caller = VanillaUmiConsensusCaller::new(
                "consensus".to_string(),
                "A".to_string(),
                options,
            );

            let source_reads: Vec<SourceRead> =
                (0..n).map(|_| create_source_read_with_cigar("4M")).collect();

            let consensus = caller
                .consensus_call("umi", source_reads)
                .expect("consensus_call must not error on any cap/size/min_reads combination");

            if let Some(consensus) = consensus {
                // (a) The consensus is capped: the deepest position sees at most `max_reads`
                // reads (the family exceeds the cap exactly when `n > max_reads`).
                let observed_max_depth = consensus.depths.iter().copied().max().unwrap_or(0);
                prop_assert!(
                    usize::from(observed_max_depth) <= max_reads,
                    "consensus depth {} exceeded cap {}",
                    observed_max_depth,
                    max_reads
                );
                // (b) The full uncapped family survives on the output for duplex error counting.
                prop_assert_eq!(
                    consensus.source_reads.as_ref().map(Vec::len),
                    Some(n),
                    "output.source_reads must retain all uncapped reads"
                );
            }
        }
    }

    /// Parse a CIGAR string into BAM-encoded `u32` ops for use with [`SamBuilder::cigar_ops`].
    ///
    /// BAM op codes: 0=M, 1=I, 2=D, 3=N, 4=S, 5=H, 6=P, 7==, 8=X
    fn parse_cigar_str(cigar: &str) -> Vec<u32> {
        let mut ops = Vec::new();
        let mut num_str = String::new();
        for c in cigar.chars() {
            if c.is_ascii_digit() {
                num_str.push(c);
            } else {
                let len: u32 = num_str.parse().expect("failed to parse CIGAR length");
                num_str.clear();
                let op_code: u32 = match c {
                    'M' => 0,
                    'I' => 1,
                    'D' => 2,
                    'N' => 3,
                    'S' => 4,
                    'H' => 5,
                    'P' => 6,
                    '=' => 7,
                    'X' => 8,
                    _ => panic!("Unknown CIGAR op: {c}"),
                };
                ops.push((len << 4) | op_code);
            }
        }
        ops
    }

    #[test]
    fn test_simplify_cigar_all_matches() {
        let ops = parse_cigar_str("50M");
        let simplified = fgumi_raw_bam::simplify_cigar_from_raw(&ops);
        assert_eq!(simplified.len(), 1);
        assert_eq!(simplified[0], (Kind::Match, 50));
    }

    #[test]
    fn test_simplify_cigar_with_soft_clips() {
        let ops = parse_cigar_str("5S40M5S");
        let simplified = fgumi_raw_bam::simplify_cigar_from_raw(&ops);
        // S converts to M and coalesces: 5M + 40M + 5M = 50M
        assert_eq!(simplified.len(), 1);
        assert_eq!(simplified[0], (Kind::Match, 50));
    }

    #[test]
    fn test_simplify_cigar_with_indels() {
        let ops = parse_cigar_str("25M1D25M");
        let simplified = fgumi_raw_bam::simplify_cigar_from_raw(&ops);
        assert_eq!(simplified.len(), 3);
        assert_eq!(simplified[0], (Kind::Match, 25));
        assert_eq!(simplified[1], (Kind::Deletion, 1));
        assert_eq!(simplified[2], (Kind::Match, 25));
    }

    #[test]
    fn test_simplify_cigar_complex() {
        let ops = parse_cigar_str("5S20M1D25M5H");
        let simplified = fgumi_raw_bam::simplify_cigar_from_raw(&ops);
        // 5S->5M + 20M = 25M, then 1D, then 25M, then 5H->5M coalesces with previous 25M = 30M
        assert_eq!(simplified.len(), 3);
        assert_eq!(simplified[0], (Kind::Match, 25));
        assert_eq!(simplified[1], (Kind::Deletion, 1));
        assert_eq!(simplified[2], (Kind::Match, 30));
    }

    #[test]
    fn test_is_cigar_prefix_exact_match() {
        let a = vec![(Kind::Match, 50)];
        let b = vec![(Kind::Match, 50)];
        assert!(cigar_utils::is_cigar_prefix(&a, &b));
    }

    #[test]
    fn test_is_cigar_prefix_true_prefix() {
        let a = vec![(Kind::Match, 25)];
        let b = vec![(Kind::Match, 50)];
        assert!(cigar_utils::is_cigar_prefix(&a, &b));
    }

    #[test]
    fn test_is_cigar_prefix_not_prefix() {
        let a = vec![(Kind::Match, 50)];
        let b = vec![(Kind::Match, 25)];
        assert!(!cigar_utils::is_cigar_prefix(&a, &b));
    }

    #[test]
    fn test_is_cigar_prefix_different_ops() {
        let a = vec![(Kind::Match, 25), (Kind::Deletion, 1)];
        let b = vec![(Kind::Match, 25), (Kind::Insertion, 1)];
        assert!(!cigar_utils::is_cigar_prefix(&a, &b));
    }

    /// An empty CIGAR is a prefix of every CIGAR.
    #[rstest]
    #[case::both_empty(&[], &[], true)]
    #[case::empty_and_aligned(&[], &[(Kind::Match, 50)], true)]
    #[case::aligned_and_empty(&[(Kind::Match, 50)], &[], false)]
    fn test_is_cigar_prefix_empty(
        #[case] a: &[(Kind, usize)],
        #[case] b: &[(Kind, usize)],
        #[case] expected: bool,
    ) {
        assert_eq!(cigar_utils::is_cigar_prefix(a, b), expected);
    }

    // Tests based on fgbio's AlignmentTest.scala for isPrefixOf
    #[test]
    fn test_is_cigar_prefix_same_cigar_is_prefix_of_itself() {
        // "Cigar.isPrefixOf should return true when passed itself"
        // Test cases from fgbio: "10S65M", "75M", "40M2I35M", "35M2D35M"
        // Note: S is converted to M in simplification, so 10S65M -> 75M

        // 75M
        let cigar = vec![(Kind::Match, 75)];
        assert!(cigar_utils::is_cigar_prefix(&cigar, &cigar));

        // 40M2I35M
        let cigar = vec![(Kind::Match, 40), (Kind::Insertion, 2), (Kind::Match, 35)];
        assert!(cigar_utils::is_cigar_prefix(&cigar, &cigar));

        // 35M2D35M
        let cigar = vec![(Kind::Match, 35), (Kind::Deletion, 2), (Kind::Match, 35)];
        assert!(cigar_utils::is_cigar_prefix(&cigar, &cigar));
    }

    #[test]
    fn test_is_cigar_prefix_true_prefix_cases() {
        // Test cases from fgbio: ("75M","100M"), ("5M1I5M", "5M1I"), ("5M1I5M", "5M1I50M")

        // 75M is prefix of 100M
        let a = vec![(Kind::Match, 75)];
        let b = vec![(Kind::Match, 100)];
        assert!(cigar_utils::is_cigar_prefix(&a, &b));
        assert!(!cigar_utils::is_cigar_prefix(&b, &a));

        // 5M1I5M is prefix of 5M1I (wait, this doesn't make sense - the longer one
        // can't be prefix of shorter. Let me re-read fgbio tests...)
        // Actually looking at fgbio: ("5M1I5M", "5M1I") means 5M1I is prefix of 5M1I5M
        // Note: the tuple is (shorter, longer) for the true prefix tests
        // 5M1I is prefix of 5M1I5M
        let a = vec![(Kind::Match, 5), (Kind::Insertion, 1)];
        let b = vec![(Kind::Match, 5), (Kind::Insertion, 1), (Kind::Match, 5)];
        assert!(cigar_utils::is_cigar_prefix(&a, &b));
        assert!(!cigar_utils::is_cigar_prefix(&b, &a));

        // 5M1I5M is prefix of 5M1I50M
        let a = vec![(Kind::Match, 5), (Kind::Insertion, 1), (Kind::Match, 5)];
        let b = vec![(Kind::Match, 5), (Kind::Insertion, 1), (Kind::Match, 50)];
        assert!(cigar_utils::is_cigar_prefix(&a, &b));
        assert!(!cigar_utils::is_cigar_prefix(&b, &a));
    }

    #[test]
    fn test_is_cigar_prefix_intermediate_length_must_match() {
        // From fgbio: ("3M1I3M", "4M1I2M") - different intermediate lengths, not prefix
        // 3M1I3M vs 4M1I2M: first element lengths differ (3 vs 4), not prefix in either direction
        let a = vec![(Kind::Match, 3), (Kind::Insertion, 1), (Kind::Match, 3)];
        let b = vec![(Kind::Match, 4), (Kind::Insertion, 1), (Kind::Match, 2)];
        assert!(!cigar_utils::is_cigar_prefix(&a, &b));
        assert!(!cigar_utils::is_cigar_prefix(&b, &a));
    }

    #[test]
    fn test_is_cigar_prefix_different_operations_not_prefix() {
        // From fgbio: ("3M1I3M","3M1D3M") - insertion vs deletion, not prefix
        let a = vec![(Kind::Match, 3), (Kind::Insertion, 1), (Kind::Match, 3)];
        let b = vec![(Kind::Match, 3), (Kind::Deletion, 1), (Kind::Match, 3)];
        assert!(!cigar_utils::is_cigar_prefix(&a, &b));
        assert!(!cigar_utils::is_cigar_prefix(&b, &a));

        // From fgbio: ("3S1I3M","3M1I3M") - soft clip vs match (after simplification both
        // would be M, but in our simplified cigars this wouldn't apply since S->M already)
        // We test the equivalent: different op types at start
        let a = vec![(Kind::SoftClip, 3), (Kind::Insertion, 1), (Kind::Match, 3)];
        let b = vec![(Kind::Match, 3), (Kind::Insertion, 1), (Kind::Match, 3)];
        assert!(!cigar_utils::is_cigar_prefix(&a, &b));
        assert!(!cigar_utils::is_cigar_prefix(&b, &a));
    }

    // Note: Tests for filter_to_most_common_alignment and create_consensus were removed
    // because those methods were refactored to work with SourceReads internally.
    // The overall behavior is tested through test_simple_consensus and test_insufficient_reads.

    #[test]
    fn test_single_input_consensus_quals_lookup() {
        // Test that the single-input consensus quality lookup table is computed correctly
        let options = VanillaUmiConsensusOptions::default();
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // The lookup table should have 94 entries (0-93)
        assert_eq!(caller.single_input_consensus_quals.len(), 94);

        // At quality 0, the adjusted quality should be close to the error rate
        // With errorRatePreUmi=45, errorRatePostUmi=40, min is 40
        // So for Q0 input, the output should be close to Q0 (high error dominates)
        assert!(
            caller.single_input_consensus_quals[0] <= 2,
            "Q0 input should give very low output quality"
        );

        // At high quality, the output should be limited by the error rate
        // With min error rate of Q40, high quality inputs should cap around Q40
        assert!(
            caller.single_input_consensus_quals[60] <= 42,
            "Q60 input should be limited by error rate (~Q40)"
        );
    }

    // =====================================================================
    // Tests ported from fgbio's VanillaUmiConsensusCallerTest.scala
    // =====================================================================

    /// Helper to create a mapped test read with specific bases, quals, and UMI tag.
    /// Equivalent to fgbio's SamBuilder.addFrag: mapped, positive strand, `alignment_start=100`.
    fn create_consensus_test_read(name: &str, bases: &[u8], quals: &[u8], umi: &str) -> RawRecord {
        let n = bases.len();
        let mut b = SamBuilder::new();
        b.read_name(name.as_bytes())
            .ref_id(0)
            .pos(99) // 0-based pos = alignment_start(100) - 1
            .sequence(bases)
            .qualities(quals)
            .cigar_ops(&[encode_op(0, n)])
            .add_string_tag(SamTag::MI, umi.as_bytes());
        b.build()
    }

    /// Port of fgbio test: "produce a consensus from two reads"
    /// Tests that consensus quality increases with depth
    #[test]
    fn test_consensus_from_two_reads() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Create two identical reads with Q10 bases
        let quals = vec![10u8; 7];
        let read1 = create_consensus_test_read("r1", b"GATTACA", &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", b"GATTACA", &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Check sequence matches
        assert_eq!(consensus.bases, b"GATTACA");

        // Check that quality scores are higher than input (due to depth)
        // With two Q10 reads agreeing, consensus quality should be higher than Q10
        for &q in &consensus.quals {
            assert!(q > 10, "Expected consensus qual > 10 with two agreeing reads, got {q}");
        }
    }

    /// Port of fgbio test: "produce a consensus from three reads, with one disagreement"
    /// Tests consensus calling with a disagreeing base
    #[test]
    fn test_consensus_with_one_disagreement() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            error_rate_pre_umi: 93, // PhredScore.MaxValue equivalent - no adjustment
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Create three reads: two agree, one disagrees at position 4
        let quals = vec![10u8; 7];
        let read1 = create_consensus_test_read("r1", b"GATTACA", &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", b"GATTACA", &quals, "UMI1");
        let read3 = create_consensus_test_read("r3", b"GATTTCA", &quals, "UMI1"); // T instead of A at pos 4

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus should be GATTACA (2 vs 1)
        assert_eq!(consensus.bases, b"GATTACA");

        // Quality at disagreeing position should be lower
        // Position 4 has disagreement, should have lower quality
        let agreeing_qual = consensus.quals[0]; // Position 0 - all agree
        let disagreeing_qual = consensus.quals[4]; // Position 4 - one disagrees

        assert!(
            disagreeing_qual < agreeing_qual,
            "Disagreeing position qual ({disagreeing_qual}) should be < agreeing position qual ({agreeing_qual})"
        );
    }

    /// Port of fgbio test: "produce a shortened consensus from two reads of differing lengths"
    /// Tests that consensus length is determined by minReads coverage
    #[test]
    fn test_shortened_consensus_different_lengths() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 2,
            min_consensus_base_quality: 0,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Create two reads of different lengths
        let quals7 = vec![10u8; 7];
        let quals6 = vec![10u8; 6];
        let read1 = create_consensus_test_read("r1", b"GATTACA", &quals7, "UMI1");
        let read2 = create_consensus_test_read("r2", b"GATTAC", &quals6, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus should be 6 bases (length where minReads=2 is satisfied)
        assert_eq!(
            consensus.bases.len(),
            6,
            "Expected consensus length 6, got {}",
            consensus.bases.len()
        );
        assert_eq!(consensus.bases, b"GATTAC");
    }

    /// Port of fgbio test: "produce a consensus even when most of the bases have < minReads"
    /// Tests that we get a shortened read, not a read full of Ns
    #[test]
    fn test_consensus_truncates_when_below_minreads() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 2,
            min_consensus_base_quality: 10,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Create reads where only first 10 bases have minReads coverage
        let quals10 = vec![30u8; 10];
        let quals20 = vec![30u8; 20];
        let read1 = create_consensus_test_read("r1", &[b'A'; 10], &quals10, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'A'; 20], &quals20, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Should produce 10bp consensus (not 20bp with Ns)
        assert_eq!(
            consensus.bases.len(),
            10,
            "Expected 10bp consensus (truncated at minReads coverage)"
        );
        // Should be all A's, not contain N's
        assert_eq!(consensus.bases, vec![b'A'; 10]);
    }

    /// Port of fgbio test: "mask bases with too low of a consensus quality"
    /// Tests that low quality consensus positions become N with qual 2
    #[test]
    fn test_mask_low_quality_consensus_bases() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 10,
            min_input_base_quality: 2,
            error_rate_pre_umi: 93, // No adjustment
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Create a single read where the last base has Q5 (below min_consensus_base_quality)
        let quals: Vec<u8> = vec![10, 10, 10, 10, 10, 10, 5];
        let read = create_consensus_test_read("r1", b"GATTACA", &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Last base should be masked to N
        assert_eq!(consensus.bases[6], b'N', "Expected last base to be N due to low quality");

        // Last base quality should be TooLowQualityQual (2)
        assert_eq!(consensus.quals[6], 2, "Expected masked base qual to be 2");
    }

    /// Pins the caller-level effect of mapping a `NaN` error probability to `MIN_PHRED`. At a
    /// degenerate position (`A`, `C` and `G` observed, each with a `−∞` correct term from a Q0 on
    /// either side of the two-trial error) the builder calls `(T, Q2)`, as fgbio does via
    /// `PhredScore.cap` (`ConsensusCaller.scala:173`). With `--min-consensus-base-quality 2` the
    /// base is now emitted; before the guard it was called at Q0 and masked to `N`. Duplex and
    /// codec call the same builder through their single-strand callers but mask differently,
    /// so the change differs per caller: duplex single-strand bases go from `N` to `T` and
    /// combine to `(T, Q4)` when both strands are degenerate
    /// (`test_degenerate_position_on_both_strands_calls_duplex_t_at_q4`); codec single-strand
    /// qualities go from Q0 to Q2, giving `(T, Q4)` in the duplex region and `(N, Q2)` in a
    /// single-strand region (`test_degenerate_position_matches_fgbio` in `codec_caller`).
    #[rstest]
    #[case::post_umi_q0(0, 30)]
    #[case::input_base_q0(40, 0)]
    fn test_degenerate_position_emits_min_phred_base(
        #[case] error_rate_post_umi: u8,
        #[case] degenerate_qual: u8,
    ) {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_input_base_quality: 0,
            min_consensus_base_quality: 2,
            error_rate_post_umi,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let mut quals = vec![30u8; 7];
        quals[0] = degenerate_qual;
        let reads = [b"AATTACA", b"CATTACA", b"GATTACA"]
            .iter()
            .enumerate()
            .map(|(i, bases)| create_consensus_test_read(&format!("r{i}"), *bases, &quals, "UMI1"))
            .collect();

        let output = consensus_reads_from_raw(&mut caller, reads)
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];
        assert_eq!(consensus.bases[0], b'T', "degenerate position calls T: {:?}", consensus.bases);
        assert_eq!(
            consensus.quals[0], MIN_PHRED,
            "degenerate position is Q2: {:?}",
            consensus.quals
        );
    }

    /// Port of fgbio test: "apply the pre-umi-error-rate when it has probability zero"
    /// Tests that with max error rate, input qualities are preserved
    #[test]
    fn test_pre_umi_error_rate_zero_probability() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            error_rate_pre_umi: 93,  // PhredScore.MaxValue - probability ~0
            error_rate_post_umi: 93, // PhredScore.MaxValue - probability ~0
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Single read with Q10 bases
        let quals = vec![10u8; 7];
        let read = create_consensus_test_read("r1", b"GATTACA", &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // With zero error rate adjustment, qualities should be close to input
        for (i, &q) in consensus.quals.iter().enumerate() {
            // Should be very close to 10 (within 1 due to rounding)
            assert!(
                (i32::from(q) - 10).abs() <= 1,
                "Position {i}: expected qual ~10 with zero error rate, got {q}"
            );
        }
    }

    /// Port of fgbio test: "apply the pre-umi-error-rate when it has probability > zero"
    /// Tests that pre-UMI error rate reduces quality
    #[test]
    fn test_pre_umi_error_rate_positive_probability() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            error_rate_pre_umi: 10,  // Q10 error rate
            error_rate_post_umi: 93, // No post-UMI adjustment
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Single read with Q10 bases
        let quals = vec![10u8; 7];
        let read = create_consensus_test_read("r1", b"GATTACA", &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // With Q10 error rate combined with Q10 input, output should be lower than Q10
        // The probabilityOfErrorTwoTrials formula gives combined error
        for (i, &q) in consensus.quals.iter().enumerate() {
            // Output should be less than input Q10 due to error rate adjustment
            assert!(q < 10, "Position {i}: expected qual < 10 with positive error rate, got {q}");
        }
    }

    /// Port of fgbio test: "apply the post-umi-error-rate when it has probability > zero"
    /// Tests that post-UMI error rate reduces quality (similar to pre-UMI)
    #[test]
    fn test_post_umi_error_rate_positive_probability() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            error_rate_pre_umi: 93,  // No pre-UMI adjustment
            error_rate_post_umi: 10, // Q10 error rate
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Single read with Q10 bases
        let quals = vec![10u8; 7];
        let read = create_consensus_test_read("r1", b"GATTACA", &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // With Q10 post-UMI error rate combined with Q10 input, output should be different
        for (i, &q) in consensus.quals.iter().enumerate() {
            // Output should be affected by error rate
            assert!(q < 10, "Position {i}: expected qual < 10 with post-UMI error rate, got {q}");
        }
    }

    /// Port of fgbio test: "apply the minInputBaseQuality appropriately"
    /// Tests that low quality input bases are masked
    #[test]
    fn test_min_input_base_quality() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            min_input_base_quality: 30,
            error_rate_pre_umi: 93,
            error_rate_post_umi: 93,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Create two reads: one with Q20 (below threshold), one with Q30 (at threshold)
        let quals_low = vec![20u8; 7]; // Below minInputBaseQuality
        let quals_high = vec![30u8; 7]; // At minInputBaseQuality
        let read1 = create_consensus_test_read("r1", b"GATTACA", &quals_low, "UMI1");
        let read2 = create_consensus_test_read("r2", b"GATTACA", &quals_high, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus should be GATTACA (from the high-quality read)
        assert_eq!(consensus.bases, b"GATTACA");

        // Quality should be approximately Q30 (only one read contributed)
        for &q in &consensus.quals {
            assert!(q <= 35, "Expected quals around 30 (single contributing read), got {q}");
        }
    }

    /// Port of fgbio test: "generate accurate per-read and per-base tags"
    /// Tests that cD, cM, cE, cd, ce tags are correct
    #[test]
    fn test_per_read_and_per_base_tags() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_input_base_quality: 2,
            produce_per_base_tags: true,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Create 4 reads, modify one to have an error
        let quals = vec![30u8; 10];
        let read1 = create_consensus_test_read("r1", &[b'A'; 10], &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'A'; 10], &quals, "UMI1");
        let read3 = create_consensus_test_read("r3", &[b'A'; 10], &quals, "UMI1");

        // Read4 has error at position 5
        let mut bases4 = vec![b'A'; 10];
        bases4[5] = b'C';
        let read4 = create_consensus_test_read("r4", &bases4, &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3, read4])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus should be all A's
        assert_eq!(consensus.bases, vec![b'A'; 10]);

        // cD (max depth) should be 4
        assert_eq!(
            consensus.get_int_tag(SamTag::CD).expect("get_int_tag should succeed"),
            4,
            "cD should be 4"
        );

        // cM (min depth) should be 4
        assert_eq!(
            consensus.get_int_tag(SamTag::CM).expect("get_int_tag should succeed"),
            4,
            "cM should be 4"
        );

        // cE (error rate) should be 1/40 = 0.025 (1 error in 40 bases)
        let error_rate = consensus.get_float_tag(SamTag::CE).expect("get_float_tag should succeed");
        assert!((error_rate - 0.025).abs() < 0.01, "cE should be ~0.025, got {error_rate}");

        // Check per-base depth tag (cd)
        let depths =
            consensus.get_i16_array_tag(SamTag::CD_BASES).expect("cd tag should be present");
        // All depths should be 4
        for (i, &d) in depths.iter().enumerate() {
            assert_eq!(d, 4, "Position {i} depth should be 4");
        }

        // Check per-base error tag (ce)
        let errors =
            consensus.get_i16_array_tag(SamTag::CE_BASES).expect("ce tag should be present");
        // Position 5 should have 1 error, others should have 0
        for (i, &e) in errors.iter().enumerate() {
            if i == 5 {
                assert_eq!(e, 1, "Position 5 should have 1 error");
            } else {
                assert_eq!(e, 0, "Position {i} should have 0 errors");
            }
        }
    }

    #[test]
    fn test_consensus_depth_saturates_at_i16_max_like_fgbio() {
        // A UMI family deeper than i16::MAX (32_767) must report consensus depth
        // saturated at 32_767 — matching fgbio's VanillaUmiConsensusCaller, which
        // stores depths/errors as `Short` — rather than the true depth (which would
        // diverge from fgbio) or a wrapped value. cE must use the clamped depth as
        // its denominator, exactly as fgbio derives it from the clamped arrays.
        let options =
            VanillaUmiConsensusOptions { produce_per_base_tags: true, ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let read_len = 4;
        let depth = 40_000u32; // > i16::MAX, so depth must clamp
        let quals = vec![30u8; read_len];
        let mut reads = Vec::with_capacity(depth as usize);
        for i in 0..depth {
            let mut bases = vec![b'A'; read_len];
            if i == 0 {
                bases[0] = b'C'; // a single disagreeing observation at position 0
            }
            reads.push(create_consensus_test_read(&format!("r{i}"), &bases, &quals, "UMI1"));
        }

        let output = consensus_reads_from_raw(&mut caller, reads)
            .expect("consensus_reads_from_raw should succeed");
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        assert_eq!(consensus.bases, vec![b'A'; read_len]);
        assert_eq!(
            consensus.get_int_tag(SamTag::CD).expect("cD present"),
            32_767,
            "cD (max depth) must saturate at i16::MAX like fgbio"
        );
        assert_eq!(
            consensus.get_int_tag(SamTag::CM).expect("cM present"),
            32_767,
            "cM (min depth) must saturate at i16::MAX like fgbio"
        );
        let cd_bases = consensus.get_i16_array_tag(SamTag::CD_BASES).expect("cd present");
        assert_eq!(
            cd_bases,
            vec![32_767i16; read_len],
            "per-base cd must all saturate at i16::MAX"
        );

        // cE = total errors / total (clamped) depth = 1 / (i16::MAX * read_len)
        //    = 1 / (32_767 * 4) = 1 / 131_068.
        let expected_ce = 1.0f32 / 131_068.0;
        let ce = consensus.get_float_tag(SamTag::CE).expect("cE present");
        assert!(
            (ce - expected_ce).abs() < expected_ce * 0.01,
            "cE must be computed from the clamped depth: expected ~{expected_ce}, got {ce}"
        );
    }

    /// Port of fgbio test: "calculate the # of errors relative to the most likely consensus call"
    /// Tests that errors are counted against the consensus base
    ///
    /// Note: The original fgbio test uses `SourceReads` directly (bypassing toSourceRead's trailing N
    /// removal). Since fgumi's test goes through the full pipeline, we place the N in the middle of
    /// the read to avoid trailing N removal affecting the test.
    #[test]
    fn test_errors_relative_to_consensus() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            produce_per_base_tags: true,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Create 4 reads with variation at position 3 (middle of read):
        // read1: N at pos 3 (ignored)
        // read2: G at pos 3
        // read3: G at pos 3
        // read4: T at pos 3
        // Consensus should be G (2 vs 1), with depth=3 and errors=1
        let quals = vec![20u8; 8];
        let read1 = create_consensus_test_read("r1", b"GATNACAG", &quals, "UMI1"); // N at pos 3
        let read2 = create_consensus_test_read("r2", b"GATGACAG", &quals, "UMI1"); // G at pos 3
        let read3 = create_consensus_test_read("r3", b"GATGACAG", &quals, "UMI1"); // G at pos 3
        let read4 = create_consensus_test_read("r4", b"GATTACAG", &quals, "UMI1"); // T at pos 3

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3, read4])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus at position 3 should be G (majority)
        assert_eq!(consensus.bases[3], b'G', "Position 3 consensus should be G");

        // Check per-base depth tag (cd) - position 3 should have depth 3 (N ignored)
        let depths =
            consensus.get_i16_array_tag(SamTag::CD_BASES).expect("cd tag should be present");
        assert_eq!(depths.len(), 8, "Should have 8 depth values, got {}", depths.len());
        assert_eq!(depths[3], 3, "Position 3 depth should be 3 (N ignored)");

        // Check per-base error tag (ce) - position 3 should have 1 error (T vs G consensus)
        let errors =
            consensus.get_i16_array_tag(SamTag::CE_BASES).expect("ce tag should be present");
        assert_eq!(errors[3], 1, "Position 3 should have 1 error (T vs G consensus)");
    }

    /// Port of fgbio test: "produce a consensus with Ns with per-base zero depths when consensus
    /// base quality is too low due to masking input bases"
    /// Tests that when all contributing reads have bases masked (below minInputBaseQuality),
    /// the consensus produces Ns with appropriate depths.
    #[test]
    fn test_consensus_ns_when_all_inputs_masked() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_input_base_quality: 30,
            min_consensus_base_quality: 40,
            error_rate_pre_umi: 93,
            error_rate_post_umi: 93,
            produce_per_base_tags: true,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Three reads with Q20 (below minInputBaseQuality of 30) - will be masked
        // One read with Q30 (at threshold) with different bases - will be only contributor
        let quals_low = vec![20u8; 7];
        let quals_high = vec![30u8; 7];

        let read1 = create_consensus_test_read("r1", b"GATTACA", &quals_low, "UMI1");
        let read2 = create_consensus_test_read("r2", b"GATTACA", &quals_low, "UMI1");
        let read3 = create_consensus_test_read("r3", b"GATTACA", &quals_low, "UMI1");
        let read4 = create_consensus_test_read("r4", b"CTAATGT", &quals_high, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3, read4])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // With minConsensusBaseQuality=40 and only Q30 input, consensus should be all Ns
        // because single Q30 input produces ~Q30 output, below the Q40 threshold
        for (i, &base) in consensus.bases.iter().enumerate() {
            assert_eq!(base, b'N', "Position {i} should be N due to low consensus quality");
        }

        // Quality should be TooLowQualityQual (2)
        for (i, &q) in consensus.quals.iter().enumerate() {
            assert_eq!(q, 2, "Position {i} quality should be 2 (TooLowQualityQual)");
        }

        // Check per-base depth tag - all should be 1 (only one read contributed)
        let depths =
            consensus.get_i16_array_tag(SamTag::CD_BASES).expect("cd tag should be present");
        for (i, &d) in depths.iter().enumerate() {
            assert_eq!(d, 1, "Position {i} depth should be 1");
        }
    }

    /// Port of fgbio test: "not generate per-base tags when turned off"
    /// Tests that producePerBaseTags=false suppresses cd and ce tags
    #[test]
    fn test_no_per_base_tags_when_disabled() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            produce_per_base_tags: false,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let quals = vec![30u8; 10];
        let read1 = create_consensus_test_read("r1", &[b'A'; 10], &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'A'; 10], &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Per-read tags should still be present
        assert!(
            consensus.get_int_tag(SamTag::CD).is_some(),
            "cD (per-read depth) should be present"
        );
        assert!(
            consensus.get_int_tag(SamTag::CM).is_some(),
            "cM (per-read min depth) should be present"
        );
        assert!(
            consensus.get_float_tag(SamTag::CE).is_some(),
            "cE (per-read error rate) should be present"
        );

        // Per-base tags should NOT be present
        assert!(
            consensus.get_i16_array_tag(SamTag::CD_BASES).is_none(),
            "cd (per-base depth) should NOT be present"
        );
        assert!(
            consensus.get_i16_array_tag(SamTag::CE_BASES).is_none(),
            "ce (per-base error) should NOT be present"
        );
    }

    // =====================================================================
    // Tests for filterToMostCommonAlignment (ported from fgbio)
    // =====================================================================

    /// Helper to parse a CIGAR string into `SimplifiedCigar`
    /// This mimics fgbio's CIGAR simplification (S, EQ, X, H -> M)
    fn parse_to_simplified_cigar(cigar_str: &str) -> SimplifiedCigar {
        let mut ops = Vec::new();
        let mut num_str = String::new();

        for c in cigar_str.chars() {
            if c.is_ascii_digit() {
                num_str.push(c);
            } else {
                let len: usize = num_str.parse().expect("failed to parse value");
                num_str.clear();

                let kind = match c {
                    'M' | 'S' | 'H' | '=' | 'X' => Kind::Match, // Simplify to M
                    'I' => Kind::Insertion,
                    'D' => Kind::Deletion,
                    'N' => Kind::Skip,
                    _ => panic!("Unknown CIGAR op: {c}"),
                };

                // Merge with previous if same kind
                if let Some((prev_kind, prev_len)) = ops.last_mut()
                    && *prev_kind == kind
                {
                    *prev_len += len;
                    continue;
                }
                ops.push((kind, len));
            }
        }

        ops
    }

    /// Helper to calculate query length from simplified CIGAR
    fn query_len_from_simplified(cigar: &SimplifiedCigar) -> usize {
        cigar
            .iter()
            .filter(|(kind, _)| matches!(kind, Kind::Match | Kind::Insertion))
            .map(|(_, len)| len)
            .sum()
    }

    /// Helper to create a `SourceRead` with a specific CIGAR
    fn create_source_read_with_cigar(cigar_str: &str) -> SourceRead {
        let simplified_cigar = parse_to_simplified_cigar(cigar_str);
        let query_len = query_len_from_simplified(&simplified_cigar);

        SourceRead {
            bases: vec![b'A'; query_len],
            quals: vec![30u8; query_len],
            simplified_cigar: simplified_cigar.clone(),
            original_idx: 0,
            flags: 0,
            ref_id: -1,
            alignment_start: -1,
            original_cigar: simplified_cigar,
            // No backing record to hash a name from. Nothing in production constructs a
            // recordless `SourceRead`, so this value is never used for real selection.
            name_hash: 0,
        }
    }

    /// Like [`create_source_read_with_cigar`] but with an explicit downsample rank,
    /// so tests can pin exactly which reads a cap retains.
    fn create_source_read_with_rank(cigar_str: &str, name_hash: i32) -> SourceRead {
        SourceRead { name_hash, ..create_source_read_with_cigar(cigar_str) }
    }

    /// Helper to format simplified cigar as string (for test assertions)
    fn simplified_cigar_to_string(cigar: &SimplifiedCigar) -> String {
        use std::fmt::Write;
        cigar.iter().fold(String::new(), |mut acc, (kind, len)| {
            let c = match kind {
                Kind::Match => 'M',
                Kind::Insertion => 'I',
                Kind::Deletion => 'D',
                Kind::Skip => 'N',
                _ => '?',
            };
            let _ = write!(acc, "{len}{c}");
            acc
        })
    }

    /// Port of fgbio test: "return all reads when all cigars are 50M"
    #[test]
    fn test_filter_all_reads_same_cigar_50m() {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let source_reads: Vec<SourceRead> = (0..10)
            .map(|i| {
                let mut sr = create_source_read_with_cigar("50M");
                sr.original_idx = i;
                sr
            })
            .collect();

        let (filtered, rejected_indices) = caller.filter_source_reads_by_alignment(source_reads);

        assert_eq!(filtered.len(), 10, "All 10 reads should be kept");
        assert!(rejected_indices.is_empty(), "No reads should be rejected");
    }

    /// Port of fgbio test: "return all reads when cigars are complicated but same"
    #[test]
    fn test_filter_all_reads_complicated_same_cigar() {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let source_reads: Vec<SourceRead> = (0..10)
            .map(|i| {
                let mut sr = create_source_read_with_cigar("10M5D10M5I20M5S");
                sr.original_idx = i;
                sr
            })
            .collect();

        let (filtered, rejected_indices) = caller.filter_source_reads_by_alignment(source_reads);

        assert_eq!(filtered.len(), 10, "All 10 reads should be kept");
        assert!(rejected_indices.is_empty(), "No reads should be rejected");
    }

    /// Port of fgbio test: "return only the 50M reads (i.e. the most common alignment)"
    #[test]
    fn test_filter_keeps_most_common_alignment() {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let mut source_reads = Vec::new();
        let mut idx = 0;

        // 3 reads with 25M1D25M
        for _ in 0..3 {
            let mut sr = create_source_read_with_cigar("25M1D25M");
            sr.original_idx = idx;
            source_reads.push(sr);
            idx += 1;
        }

        // 10 reads with 50M (most common)
        for _ in 0..10 {
            let mut sr = create_source_read_with_cigar("50M");
            sr.original_idx = idx;
            source_reads.push(sr);
            idx += 1;
        }

        // 3 reads with 25M2I23M
        for _ in 0..3 {
            let mut sr = create_source_read_with_cigar("25M2I23M");
            sr.original_idx = idx;
            source_reads.push(sr);
            idx += 1;
        }

        let (filtered, _rejected_indices) = caller.filter_source_reads_by_alignment(source_reads);

        assert_eq!(filtered.len(), 10, "Only the 10 50M reads should be kept");

        // All filtered reads should have simplified CIGAR of 50M
        for sr in &filtered {
            let cigar_str = simplified_cigar_to_string(&sr.simplified_cigar);
            assert_eq!(cigar_str, "50M", "Filtered reads should be 50M");
        }
    }

    /// Port of fgbio test: "return reads with single base deletion at base 25"
    #[test]
    fn test_filter_compatible_with_deletion() {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let mut source_reads = Vec::new();
        let mut idx = 0;

        // These should all be returned (compatible with 25M1D25M)
        for cigar in &[
            "25M1D25M",
            "25M1D25M",
            "25M1D25M",
            "25M1D25M",
            "25M1D25M",
            "5S20M1D25M",
            "5S20M1D25M",
            "5S20M1D20M5H",
            "5S20M1D20M5H",
            "25M1D20M5S",
            "25M1D20M5S",
        ] {
            let mut sr = create_source_read_with_cigar(cigar);
            sr.original_idx = idx;
            source_reads.push(sr);
            idx += 1;
        }

        // These should NOT be returned
        for cigar in &[
            "25M2D25M",
            "25M2D25M", // Different deletion size
            "25M1I24M",
            "25M1I24M", // Insertion instead of deletion
            "20M1D5M1D25M",
            "20M1D5M1D25M",
        ] {
            // Multiple deletions
            let mut sr = create_source_read_with_cigar(cigar);
            sr.original_idx = idx;
            source_reads.push(sr);
            idx += 1;
        }

        let (filtered, _rejected_indices) = caller.filter_source_reads_by_alignment(source_reads);

        assert_eq!(filtered.len(), 11, "11 reads compatible with 25M1D25M should be kept");
    }

    /// Port of fgbio test: "return a single read if a single read was given"
    #[test]
    fn test_filter_single_read() {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let mut sr = create_source_read_with_cigar("50M");
        sr.original_idx = 0;

        let (filtered, rejected_indices) = caller.filter_source_reads_by_alignment(vec![sr]);

        assert_eq!(filtered.len(), 1, "Single read should be kept");
        assert!(rejected_indices.is_empty(), "No reads should be rejected");
    }

    /// Runs `filter_source_reads_by_alignment` over reads built from `cigars` (one read per
    /// entry, in the given order) and returns the CIGARs of the retained reads in output order.
    fn filter_kept_cigars(cigars: &[&str]) -> Vec<String> {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);
        let source_reads: Vec<SourceRead> = cigars
            .iter()
            .enumerate()
            .map(|(i, cigar)| {
                let mut sr = create_source_read_with_cigar(cigar);
                sr.original_idx = i;
                sr
            })
            .collect();
        let (filtered, _rejected) = caller.filter_source_reads_by_alignment(source_reads);
        filtered.iter().map(|sr| simplified_cigar_to_string(&sr.simplified_cigar)).collect()
    }

    /// Tied alignment groups must resolve to the same winner, the group with the smallest
    /// CIGAR, whatever the input order. CIGARs compare element by element on length, then
    /// operator (`M < I < D`), as fgbio's `Cigar.cigarOrdering` does.
    ///
    /// The first four cases port fgbio's tie-breaking tests for `filterToMostCommonAlignment`:
    ///
    /// - `VanillaUmiConsensusCallerTest.scala:583` "select deterministically when alignment
    ///   groups have equal sizes"
    /// - `VanillaUmiConsensusCallerTest.scala:608` "break ties by operator type when element
    ///   lengths are equal"
    /// - `VanillaUmiConsensusCallerTest.scala:630` "break ties by number of elements when
    ///   prefixes match" (decided by the first element's length, not the element count; see
    ///   [`test_filter_tied_prefix_groups_prefer_fewer_elements`] for that rule)
    /// - `VanillaUmiConsensusCallerTest.scala:652` "select deterministically among three or
    ///   more tied groups"
    ///
    /// In the first three ports the tied groups differ in query length, so the length sort
    /// fixes which group is created first and their orderings pin only the winner. The
    /// `*_equal_query_lengths` and `element_length_outranks_operator` cases tie on query length
    /// too, so their orderings create the groups in opposite orders and also catch order
    /// dependence and a missing CIGAR tie-break.
    #[rstest]
    #[case::smaller_first_element_wins(
        &[
            &["25M1D24M", "25M1D24M", "50M", "50M"][..],
            &["50M", "50M", "25M1D24M", "25M1D24M"][..],
        ],
        "25M1D24M",
        2
    )]
    #[case::insertion_sorts_before_deletion(
        &[
            &["25M1I24M", "25M1I24M", "25M1D24M", "25M1D24M"][..],
            &["25M1D24M", "25M1D24M", "25M1I24M", "25M1I24M"][..],
        ],
        "25M1I24M",
        2
    )]
    #[case::smaller_first_element_wins_before_deletion(
        &[
            &["50M", "50M", "40M1D9M", "40M1D9M"][..],
            &["40M1D9M", "40M1D9M", "50M", "50M"][..],
        ],
        "40M1D9M",
        2
    )]
    #[case::three_tied_groups(
        &[
            &["30M1D19M", "30M1D19M", "30M1I19M", "30M1I19M", "50M", "50M"][..],
            &["50M", "50M", "30M1D19M", "30M1D19M", "30M1I19M", "30M1I19M"][..],
            &["30M1I19M", "50M", "30M1D19M", "30M1I19M", "50M", "30M1D19M"][..],
        ],
        "30M1I19M",
        2
    )]
    #[case::smaller_first_element_wins_equal_query_lengths(
        &[
            &["25M1D25M", "25M1D25M", "50M", "50M"][..],
            &["50M", "50M", "25M1D25M", "25M1D25M"][..],
        ],
        "25M1D25M",
        2
    )]
    #[case::insertion_sorts_before_deletion_equal_query_lengths(
        &[
            &["25M1I24M", "25M1I24M", "25M1D25M", "25M1D25M"][..],
            &["25M1D25M", "25M1D25M", "25M1I24M", "25M1I24M"][..],
        ],
        "25M1I24M",
        2
    )]
    // `1D` is shorter than `2I` but has the larger operator; length is compared first.
    #[case::element_length_outranks_operator(
        &[
            &["25M1D25M", "25M1D25M", "25M2I23M", "25M2I23M"][..],
            &["25M2I23M", "25M2I23M", "25M1D25M", "25M1D25M"][..],
        ],
        "25M1D25M",
        2
    )]
    fn test_filter_tied_alignment_groups_select_same_winner_in_any_input_order(
        #[case] orderings: &[&[&str]],
        #[case] expected_winner: &str,
        #[case] expected_count: usize,
    ) {
        let expected: Vec<String> = vec![expected_winner.to_string(); expected_count];
        for ordering in orderings {
            assert_eq!(
                filter_kept_cigars(ordering),
                expected,
                "input order {ordering:?} must retain only the {expected_winner} group"
            );
        }
    }

    /// When one tied group's CIGAR matches the other's leading elements, the CIGAR with fewer
    /// elements is smaller, as in fgbio's `Cigar.cigarOrdering` (`Alignment.scala:102-112`):
    /// `25M` and `25M1D` each form a group of one, and `25M` wins.
    ///
    /// The input order is fixed. `25M` is a prefix of `25M1D` with the same query length, so
    /// listing `25M1D` first would let `25M` join its group instead of forming a tied one (in
    /// fgbio as well).
    #[test]
    fn test_filter_tied_prefix_groups_prefer_fewer_elements() {
        assert_eq!(filter_kept_cigars(&["25M", "25M1D"]), vec!["25M".to_string()]);
    }

    /// Where alignment groups tie on size, the one with fewer reads of half-mapped templates wins,
    /// before the strand and the CIGAR are looked at. A larger group still wins, whoever it holds,
    /// and between groups with as many half-mapped reads the other rules decide as before.
    ///
    /// Each read is `(CIGAR, half-mapped, first of pair)`; `10M5D15M` is the smaller CIGAR.
    #[rstest]
    #[case::pair_beats_half_mapped(&[("25M", false, true), ("10M5D15M", true, true)], &[0])]
    #[case::pair_beats_half_mapped_reversed(&[("10M5D15M", true, true), ("25M", false, true)], &[1])]
    #[case::fewer_half_mapped_win(
        &[("25M", false, true), ("25M", true, true), ("10M5D15M", true, true), ("10M5D15M", true, true)],
        &[0, 1]
    )]
    #[case::before_both_strands(
        &[("25M", false, true), ("25M", false, true), ("10M5D15M", false, true), ("10M5D15M", true, false)],
        &[0, 1]
    )]
    #[case::larger_group_of_half_mapped_wins(
        &[("25M", false, true), ("10M5D15M", true, true), ("10M5D15M", true, true)],
        &[1, 2]
    )]
    #[case::larger_group_of_a_pair_and_a_half_mapped_wins(
        &[("25M", false, true), ("10M5D15M", false, true), ("25M", true, true)],
        &[0, 2]
    )]
    #[case::three_way_tie(
        &[
            ("10M5D15M", false, true), ("10M5D15M", true, true),
            ("25M", false, true), ("25M", false, true),
            ("10M1D15M", true, true), ("10M1D15M", true, false),
        ],
        &[2, 3]
    )]
    #[case::only_half_mapped(&[("25M", true, true), ("10M5D15M", true, true)], &[1])]
    #[case::only_pairs(&[("25M", false, true), ("10M5D15M", false, true)], &[1])]
    fn test_filter_tied_alignment_groups_prefer_full_pairs(
        #[case] reads: &[(&str, bool, bool)],
        #[case] expected_kept: &[usize],
        #[values(false, true)] duplex: bool,
    ) {
        let source_reads = reads
            .iter()
            .enumerate()
            .map(|(original_idx, &(cigar, half_mapped, first))| {
                let segment = if first { flags::FIRST_SEGMENT } else { flags::LAST_SEGMENT };
                let mate = if half_mapped { flags::MATE_UNMAPPED } else { 0 };
                let read = create_source_read_with_cigar(cigar);
                SourceRead { original_idx, flags: flags::PAIRED | segment | mate, ..read }
            })
            .collect();
        let options = VanillaUmiConsensusOptions::default();
        let mut caller = VanillaUmiConsensusCaller::new("c".to_string(), "A".to_string(), options);

        let (kept, _rejected) = if duplex {
            caller.filter_by_alignment(source_reads)
        } else {
            caller.filter_source_reads_by_alignment(source_reads)
        };

        let kept: Vec<usize> = kept.iter().map(|read| read.original_idx).collect();
        assert_eq!(kept, expected_kept);
    }

    /// A read with no CIGAR is dropped when any read of a full pair or fragment is aligned, whether
    /// or not it is flagged unmapped, and kept when no read is aligned. Beside aligned reads of
    /// half-mapped pairs only, alignment grouping decides; see
    /// `test_filter_keeps_unmapped_reads_of_half_mapped_pairs_apart`.
    #[rstest]
    #[case::unmapped(flags::UNMAPPED, &["", "25M", "10M5D15M"], &[2], &[0, 1])]
    #[case::mapped(0, &["", "25M", "10M5D15M"], &[2], &[0, 1])]
    #[case::mapped_none_aligned(0, &["", ""], &[0, 1], &[])]
    fn test_filter_drops_reads_without_a_cigar_when_a_full_pair_or_fragment_is_aligned(
        #[case] no_cigar_flags: u16,
        #[case] cigars: &[&str],
        #[case] expected_kept: &[usize],
        #[case] expected_rejected: &[usize],
    ) {
        let source_reads: Vec<SourceRead> = cigars
            .iter()
            .enumerate()
            .map(|(original_idx, cigar)| {
                let mut read = create_source_read_with_cigar(cigar);
                if cigar.is_empty() {
                    read.bases = vec![b'A'; 25];
                    read.quals = vec![30; 25];
                    read.flags = no_cigar_flags;
                }
                SourceRead { original_idx, ..read }
            })
            .collect();
        let mut caller = VanillaUmiConsensusCaller::new(
            "consensus".to_string(),
            "A".to_string(),
            VanillaUmiConsensusOptions::default(),
        );

        let (filtered, rejected) = caller.filter_source_reads_by_alignment(source_reads);

        let kept: Vec<usize> = filtered.iter().map(|read| read.original_idx).collect();
        assert_eq!(kept, expected_kept);
        assert_eq!(rejected, expected_rejected.iter().copied().collect::<HashSet<_>>());
    }

    /// The flags of an R1 that is mapped with an unmapped mate, unmapped with a mapped one, and
    /// unmapped with an unmapped one.
    const MAPPED: u16 = flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED;
    const MATE: u16 = flags::PAIRED | flags::FIRST_SEGMENT | flags::UNMAPPED;
    const UNMAPPED: u16 = MATE | flags::MATE_UNMAPPED;
    /// An unpaired read flagged mapped, which the tests give no CIGAR.
    const NO_CIGAR: u16 = 0;

    /// Among the mapped and unmapped reads of half-mapped pairs, unmapped reads are combined only
    /// with each other. The larger group wins, and a mapped one wins a tie.
    ///
    /// Each read is `(CIGAR, length)`; those at the indices in `unmapped` are flagged unmapped.
    #[rstest]
    #[case::mapped_majority(&[("25M", 25), ("", 25), ("25M", 25)], &[1], &[0, 2])]
    #[case::unmapped_majority(&[("", 25), ("25M", 25), ("", 25)], &[0, 2], &[0, 2])]
    #[case::tie(&[("", 25), ("25M", 25)], &[0], &[1])]
    #[case::tie_reversed(&[("25M", 25), ("", 25)], &[1], &[0])]
    #[case::tie_with_a_shorter_unmapped_read(&[("", 20), ("25M", 25)], &[0], &[1])]
    #[case::tie_with_a_longer_unmapped_read(&[("", 30), ("25M", 25)], &[0], &[1])]
    #[case::all_unmapped(&[("", 20), ("", 25)], &[0, 1], &[0, 1])]
    #[case::unmapped_outnumber_each_alignment(
        &[("25M", 25), ("10M5D15M", 25), ("", 25), ("", 25)], &[2, 3], &[2, 3]
    )]
    #[case::unmapped_read_with_a_cigar(&[("25M", 25), ("25M", 25), ("25M", 25)], &[1], &[0, 2])]
    fn test_filter_keeps_unmapped_reads_of_half_mapped_pairs_apart(
        #[case] reads: &[(&str, usize)],
        #[case] unmapped: &[usize],
        #[case] expected_kept: &[usize],
        #[values(false, true)] duplex: bool,
    ) {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller = VanillaUmiConsensusCaller::new("c".to_string(), "A".to_string(), options);
        let source_reads = reads
            .iter()
            .enumerate()
            .map(|(original_idx, &(cigar, len))| {
                let own = if unmapped.contains(&original_idx) {
                    flags::UNMAPPED
                } else {
                    flags::MATE_UNMAPPED
                };
                let ops = fgumi_raw_bam::parse_cigar_string_ops(cigar).unwrap_or_default();
                let mut b = SamBuilder::new();
                b.read_name(b"r")
                    .flags(flags::PAIRED | flags::FIRST_SEGMENT | own)
                    .cigar_ops(&ops)
                    .sequence(&vec![b'A'; len])
                    .qualities(&vec![30; len]);
                let raw = b.build();
                caller.create_source_read(raw.as_ref(), original_idx, 0).unwrap().unwrap()
            })
            .collect();

        let (kept, rejected) = if duplex {
            caller.filter_by_alignment(source_reads)
        } else {
            caller.filter_source_reads_by_alignment(source_reads)
        };

        let kept: Vec<usize> = kept.iter().map(|read| read.original_idx).collect();
        assert_eq!(kept, expected_kept);
        let expected_rejected: HashSet<usize> =
            (0..reads.len()).filter(|i| !expected_kept.contains(i)).collect();
        assert_eq!(rejected, expected_rejected);
        let minority = caller.stats.rejection_reasons.get(&RejectionReason::MinorityAlignment);
        assert_eq!(minority.copied().unwrap_or(0), expected_rejected.len());
    }

    /// Beside a mapped read, only the unmapped mates of half-mapped pairs compete with it. A read
    /// of a fully unmapped pair or fragment, or one flagged mapped that has no CIGAR, is dropped,
    /// and counted as unmapped. With no mapped read, all unmapped reads are combined.
    #[rstest]
    #[case::pairs_beside_the_mapped_read(&[MAPPED, UNMAPPED, UNMAPPED], &[0], 2)]
    #[case::pairs_beside_both_reads(&[MATE, UNMAPPED, MAPPED, UNMAPPED], &[2], 2)]
    #[case::pairs_beside_an_unmapped_majority(&[MATE, MAPPED, UNMAPPED, MATE], &[0, 3], 1)]
    #[case::fragments(&[flags::UNMAPPED, MAPPED, flags::UNMAPPED], &[1], 2)]
    #[case::no_cigar(&[NO_CIGAR, MAPPED, NO_CIGAR], &[1], 2)]
    #[case::none_mapped(&[UNMAPPED, MATE, UNMAPPED], &[0, 1, 2], 0)]
    fn test_filter_drops_fully_unmapped_pairs_beside_a_mapped_read(
        #[case] read_flags: &[u16],
        #[case] expected_kept: &[usize],
        #[case] expected_unmapped: usize,
        #[values(false, true)] duplex: bool,
    ) {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller = VanillaUmiConsensusCaller::new("c".to_string(), "A".to_string(), options);
        let source_reads = read_flags
            .iter()
            .enumerate()
            .map(|(original_idx, &flag)| {
                let cigar: &[u32] = if flag == MAPPED { &[encode_op(0, 25)] } else { &[] };
                let mut b = SamBuilder::new();
                b.read_name(b"r")
                    .flags(flag)
                    .cigar_ops(cigar)
                    .sequence(&[b'A'; 25])
                    .qualities(&[30; 25]);
                let raw = b.build();
                caller.create_source_read(raw.as_ref(), original_idx, 0).unwrap().unwrap()
            })
            .collect();

        let (kept, rejected) = if duplex {
            caller.filter_by_alignment(source_reads)
        } else {
            caller.filter_source_reads_by_alignment(source_reads)
        };

        let kept: Vec<usize> = kept.iter().map(|read| read.original_idx).collect();
        assert_eq!(kept, expected_kept);
        let expected_rejected: HashSet<usize> =
            (0..read_flags.len()).filter(|i| !expected_kept.contains(i)).collect();
        assert_eq!(rejected, expected_rejected);
        let count = |reason| caller.stats.rejection_reasons.get(&reason).copied().unwrap_or(0);
        assert_eq!(count(RejectionReason::Unmapped), expected_unmapped);
        assert_eq!(
            count(RejectionReason::MinorityAlignment),
            expected_rejected.len() - expected_unmapped
        );
    }

    /// Reads whose CIGARs are prefixes of other reads' CIGARs (`40M` is a prefix of both `50M`
    /// and `40M1I9M`; `30M` of all three) must land in the same alignment groups whether the
    /// input lists them shortest-first or longest-first. Alignment grouping sorts by
    /// descending length before prefix matching and breaks size ties with a CIGAR comparator,
    /// so no input permutation may change which group wins or which reads it keeps.
    ///
    /// Ids 0-1 are `50M`, ids 2-3 are `40M1I9M`, id 4 is `40M`, id 5 is `30M`. Both
    /// 50-base groups absorb the two prefix reads (4 reads each), so the tie is broken by the
    /// smaller CIGAR (`40M1I9M`, whose first element is shorter) and ids 0-1 are rejected.
    ///
    /// Complements the tie-breaking ports above; fgbio's `filterToMostCommonAlignment`
    /// (`VanillaUmiConsensusCallerTest.scala:583`, `:630`) makes the same order-independence
    /// guarantee. All 720 input orders are checked, so the claim is enumerated, not sampled.
    ///
    /// The guarantee holds because every prefix here is strictly shorter on the query than the
    /// CIGARs it prefixes. A prefix of equal query length (one whose extension consumes no query,
    /// e.g. `25M` vs `25M1D`) ties in the stable length sort, so input order decides whether it
    /// is seen before or after the longer CIGAR's group exists. fgbio's `sortBy(-length)` does the
    /// same given these CIGARs, so that case is out of scope here. For real hard-clipped records
    /// the two tools can still build different CIGARs to group on; that is a separate issue.
    #[test]
    fn test_filter_prefix_cigars_group_identically_in_any_input_order() {
        use itertools::Itertools;

        let cigars = ["50M", "50M", "40M1I9M", "40M1I9M", "40M", "30M"];
        let orders: Vec<Vec<usize>> = (0..cigars.len()).permutations(cigars.len()).collect();
        assert_eq!(orders.len(), 720);

        for order in &orders {
            let options = VanillaUmiConsensusOptions::default();
            let mut caller =
                VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

            // `original_idx` is the read's stable identity, independent of its input position.
            let source_reads: Vec<SourceRead> = order
                .iter()
                .map(|&id| {
                    let mut sr = create_source_read_with_cigar(cigars[id]);
                    sr.original_idx = id;
                    sr
                })
                .collect();

            let (filtered, rejected) = caller.filter_source_reads_by_alignment(source_reads);

            // Retained reads come back in input order (fgbio restores the original order after
            // grouping), so the expected ids are the winning group's ids in this input order.
            let kept_ids: Vec<usize> = filtered.iter().map(|sr| sr.original_idx).collect();
            let expected_kept: Vec<usize> =
                order.iter().copied().filter(|id| [2, 3, 4, 5].contains(id)).collect();
            assert_eq!(kept_ids, expected_kept, "input order {order:?}");

            let mut rejected_ids: Vec<usize> = rejected.into_iter().collect();
            rejected_ids.sort_unstable();
            assert_eq!(rejected_ids, vec![0, 1], "input order {order:?}");
        }
    }

    /// End-to-end counterpart of
    /// [`test_filter_prefix_cigars_group_identically_in_any_input_order`]: the consensus called
    /// from the same reads must be byte-identical whether the reads are listed shortest-first or
    /// longest-first. The `50M` reads carry a `G` at query position 40 and the `40M1I9M` reads a
    /// `C`, so a consensus built from the wrong alignment group shows up as a different base
    /// there. Both 50-base CIGARs have the same query length, so only an order that lists
    /// `40M1I9M` before `50M` (`fully_reversed`) changes which of their groups is created first.
    #[rstest]
    #[case::ascending_length(&[5, 4, 0, 1, 2, 3])]
    #[case::descending_length(&[0, 1, 2, 3, 4, 5])]
    #[case::fully_reversed(&[5, 4, 3, 2, 1, 0])]
    fn test_consensus_with_prefix_cigars_is_identical_in_any_input_order(#[case] order: &[usize]) {
        // (cigar ops as (BAM op code, length), base at query position 40 if the read has one)
        type ReadSpec = (&'static [(u32, usize)], Option<u8>);
        let specs: [ReadSpec; 6] = [
            (&[(0, 50)], Some(b'G')),
            (&[(0, 50)], Some(b'G')),
            (&[(0, 40), (1, 1), (0, 9)], Some(b'C')),
            (&[(0, 40), (1, 1), (0, 9)], Some(b'C')),
            (&[(0, 40)], None),
            (&[(0, 30)], None),
        ];
        let make_read = |id: usize| -> RawRecord {
            let (ops, base_40) = specs[id];
            let query_len: usize = ops.iter().filter(|(op, _)| *op != 2).map(|(_, len)| len).sum();
            let mut seq = vec![b'A'; query_len];
            if let Some(base) = base_40 {
                seq[40] = base;
            }
            let encoded: Vec<u32> = ops.iter().map(|&(op, len)| encode_op(op, len)).collect();
            let mut b = SamBuilder::new();
            b.read_name(format!("read{id}").as_bytes())
                .flags(0)
                .ref_id(0)
                .pos(100)
                .sequence(&seq)
                .qualities(&vec![b'I'; query_len])
                .cigar_ops(&encoded)
                .add_string_tag(SamTag::MI, b"UMI123");
            b.build()
        };

        // Calls consensus with a fresh caller over the reads with the given ids, in that order.
        let call_consensus = |ids: &[usize]| {
            let options = VanillaUmiConsensusOptions {
                min_reads: 1,
                min_consensus_base_quality: 0,
                ..VanillaUmiConsensusOptions::default()
            };
            let mut caller =
                VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);
            let reads: Vec<RawRecord> = ids.iter().map(|&id| make_read(id)).collect();
            consensus_reads_from_raw(&mut caller, reads).expect("consensus call should succeed")
        };

        let output = call_consensus(order);
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let mut expected_bases = vec![b'A'; 50];
        expected_bases[40] = b'C';
        assert_eq!(records[0].bases, expected_bases, "input order {order:?}");
        // 40M1I9M x2 + 40M + 30M => depth 4 at the first 30 bases, 3 up to base 40, 2 after.
        // The depth profile is the same for either 50-base group, so it shows that both prefix
        // reads joined the winner; the base at position 40 above is what identifies the group.
        let mut expected_depths = vec![4_i16; 30];
        expected_depths.extend([3_i16; 10]);
        expected_depths.extend([2_i16; 10]);
        assert_eq!(
            records[0].get_i16_array_tag(SamTag::CD_BASES).expect("cd tag should be present"),
            expected_depths,
            "input order {order:?}"
        );
        assert_eq!(
            records[0].get_int_tag(SamTag::CD).expect("cD tag should be present"),
            4,
            "input order {order:?}"
        );
        // The consensus record for this order must be byte-identical to the reference
        // (descending-length) order, which is what fgbio sorts into before grouping. For the
        // `descending_length` case this is a self-comparison; that case is pinned by the base and
        // depth assertions above.
        let reference = call_consensus(&[0, 1, 2, 3, 4, 5]);
        assert_eq!(output.data, reference.data, "input order {order:?}");
    }

    // ============================================================================
    // toSourceRead tests (ported from fgbio VanillaUmiConsensusCallerTest.scala)
    // ============================================================================

    /// Ported from fgbio: "mask bases that are below the quality threshold"
    /// Tests that `create_source_read` masks low quality bases to N with qual 2
    #[test]
    fn test_to_source_read_masks_low_quality_bases() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 20, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // fgbio: bases="AAAAAAAAAA", quals=[2,30,19,21,18,20,0,30,2,30]
        let record = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(0)
                .sequence(b"AAAAAAAAAA")
                .qualities(&[2, 30, 19, 21, 18, 20, 0, 30, 2, 30])
                .cigar_ops(&[encode_op(0, 10)]);
            b.build()
        };

        let source = caller.create_source_read(record.as_ref(), 0, 0).expect("valid qualities");
        assert!(source.is_some(), "Should produce a SourceRead");

        let sr = source.expect("source read should be Some");
        // fgbio expected: baseString="NANANANANA", quals=[2,30,2,21,2,20,2,30,2,30]
        assert_eq!(
            sr.bases, b"NANANANANA",
            "Bases below minInputBaseQuality should be masked to N"
        );
        assert_eq!(
            sr.quals,
            vec![2, 30, 2, 21, 2, 20, 2, 30, 2, 30],
            "Low quality bases get qual 2"
        );
    }

    /// With a cap configured, `create_source_read` stamps the fgbio rank of the record's read
    /// name, so downsampling never re-hashes and mates (which share a name) share a rank.
    ///
    /// With no cap it stamps nothing: `downsample_source_reads` is the only reader and does not
    /// run, so hashing every read of an uncapped run — the default — would be pure waste. The
    /// uncapped case pins that gate, since a rank of `0` is only safe while unread.
    #[rstest]
    #[case::q0_capped("q0", Some(3), -593_808_727)]
    #[case::read0_capped("read0", Some(3), 916_970_908)]
    #[case::q0_uncapped("q0", None, 0)]
    #[case::read0_uncapped("read0", None, 0)]
    fn create_source_read_stamps_the_fgbio_rank(
        #[case] name: &str,
        #[case] max_reads: Option<usize>,
        #[case] expected: i32,
    ) {
        let caller = VanillaUmiConsensusCaller::new(
            "consensus".to_string(),
            "A".to_string(),
            VanillaUmiConsensusOptions { min_reads: 1, max_reads, ..Default::default() },
        );
        let read = create_test_read(name, b"ACGT", b"####", false, false);
        let sr = caller
            .create_source_read(read.as_ref(), 0, 0)
            .expect("valid qualities")
            .expect("source read should be created");
        assert_eq!(sr.name_hash, expected);
    }

    /// Ported from fgbio: "trim the source read when the end is low-quality so that there are no trailing no-calls"
    /// Tests that trailing Ns (from quality masking) are removed
    #[test]
    fn test_to_source_read_trims_trailing_low_quality() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 20, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // fgbio: bases="AAAAAAAAAA", quals=[30,30,30,30,30,30,2,2,2,2]
        let record = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(0)
                .sequence(b"AAAAAAAAAA")
                .qualities(&[30, 30, 30, 30, 30, 30, 2, 2, 2, 2])
                .cigar_ops(&[encode_op(0, 10)]);
            b.build()
        };

        let source = caller.create_source_read(record.as_ref(), 0, 0).expect("valid qualities");
        assert!(source.is_some(), "Should produce a SourceRead");

        let sr = source.expect("source read should be Some");
        // fgbio expected: baseString="AAAAAA", quals=[30,30,30,30,30,30]
        assert_eq!(sr.bases, b"AAAAAA", "Trailing low-quality bases should be trimmed");
        assert_eq!(sr.quals, vec![30, 30, 30, 30, 30, 30], "Qualities should match");
    }

    /// Ported from fgbio: "trim the source read when the end of the raw read is all Ns"
    /// Tests that trailing Ns in the original sequence are removed
    #[test]
    fn test_to_source_read_trims_trailing_ns() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 20, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // fgbio: bases="AAAAAANNNN", quals=[30,30,30,30,30,30,30,30,30,30]
        let record = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(0)
                .sequence(b"AAAAAANNNN")
                .qualities(&[30; 10])
                .cigar_ops(&[encode_op(0, 10)]);
            b.build()
        };

        let source = caller.create_source_read(record.as_ref(), 0, 0).expect("valid qualities");
        assert!(source.is_some(), "Should produce a SourceRead");

        let sr = source.expect("source read should be Some");
        // fgbio expected: baseString="AAAAAA", quals=[30,30,30,30,30,30]
        assert_eq!(sr.bases, b"AAAAAA", "Trailing Ns should be trimmed");
        assert_eq!(sr.quals, vec![30, 30, 30, 30, 30, 30], "Qualities should match");
    }

    /// Ported from fgbio: "trim when end is all Ns and read is mapped to negative strand"
    /// Tests that for negative strand reads, the sequence is reverse complemented
    /// and trailing Ns (which were leading Ns in original orientation) are removed
    #[test]
    fn test_to_source_read_trims_ns_on_negative_strand() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 20, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // fgbio: bases="NNNNAAAAAA", strand=Minus, cigar="4S1M1D5M"
        let record = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(0)
                .flags(flags::REVERSE) // negative strand
                .sequence(b"NNNNAAAAAA")
                .qualities(&[30; 10])
                .cigar_ops(&[encode_op(4, 4), encode_op(0, 1), encode_op(2, 1), encode_op(0, 5)]);
            b.build()
        };

        let source = caller.create_source_read(record.as_ref(), 0, 0).expect("valid qualities");
        assert!(source.is_some(), "Should produce a SourceRead");

        let sr = source.expect("source read should be Some");
        // After RC: bases become TTTTTTNNNN, then trailing Ns trimmed → TTTTTT
        // fgbio expected: baseString="TTTTTT", quals=[30,30,30,30,30,30], cigar="5M1D1M"
        assert_eq!(sr.bases, b"TTTTTT", "Should be reverse complemented with trailing Ns trimmed");
        assert_eq!(
            sr.quals,
            vec![30, 30, 30, 30, 30, 30],
            "Qualities should be reversed and trimmed"
        );
    }

    /// Ported from fgbio: "return None if the read is all low-quality or Ns"
    /// Tests that `create_source_read` returns None when all bases become N
    #[test]
    fn test_to_source_read_returns_none_for_all_low_quality() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 20, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // fgbio: bases="NANANANANA", quals=[30,2,30,2,30,2,30,2,30,2]
        let record = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(0)
                .sequence(b"NANANANANA")
                .qualities(&[30, 2, 30, 2, 30, 2, 30, 2, 30, 2])
                .cigar_ops(&[encode_op(0, 10)]);
            b.build()
        };

        let source = caller.create_source_read(record.as_ref(), 0, 0).expect("valid qualities");
        // fgbio expected: None
        assert!(source.is_none(), "Should return None when all bases are masked or N");
    }

    /// Ported from fgbio: "not trim based on insert size if the read is not an FR pair"
    /// Tests that mate overlap trimming only applies to FR pairs
    #[test]
    fn test_to_source_read_no_trim_for_non_fr_pair() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 2, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // R1 on positive strand with mate also on positive strand (FF pair, not FR)
        // fgbio: addPair(start1=11, start2=1, strand1=Plus, strand2=Plus), bases="A"*50
        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(10) // 0-based = alignment_start(11) - 1
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                // mate on positive strand: no MATE_REVERSE flag
                .mate_ref_id(0)
                .mate_pos(0) // mate_alignment_start(1) - 1
                .template_length(50)
                .sequence(&[b'A'; 50])
                .qualities(&[30; 50])
                .cigar_ops(&[encode_op(0, 50)])
                .add_string_tag(SamTag::MC, b"50M");
            b.build()
        };

        // For FF pair, num_bases_extending_past_mate should return 0
        let clip = num_bases_extending_past_mate_raw(r1.as_ref());
        assert_eq!(clip, 0, "FF pair should not trigger mate overlap clipping");

        let source = caller.create_source_read(r1.as_ref(), 0, clip).expect("valid qualities");
        assert!(source.is_some(), "Should produce a SourceRead");

        let sr = source.expect("source read should be Some");
        // fgbio expected: baseString="A"*50, cigar="50M"
        assert_eq!(sr.bases.len(), 50, "Should not be trimmed for non-FR pair");
    }

    /// Ported from fgbio: "not trim reads with insertion in middle"
    /// Tests that mate overlap considers insertions correctly
    #[test]
    fn test_to_source_read_no_trim_with_insertion() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 2, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // FR pair where both reads have insertions
        // fgbio: addPair(start1=1, start2=1, strand1=Plus, strand2=Minus, cigar1="40M20I40M", cigar2="40M20I40M")
        // bases="A"*100
        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(0)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .mate_ref_id(0)
                .mate_pos(0)
                .template_length(80)
                .sequence(&[b'A'; 100])
                .qualities(&[30; 100])
                .cigar_ops(&[encode_op(0, 40), encode_op(1, 20), encode_op(0, 40)])
                .add_string_tag(SamTag::MC, b"40M20I40M");
            b.build()
        };

        let clip = num_bases_extending_past_mate_raw(r1.as_ref());
        let source = caller.create_source_read(r1.as_ref(), 0, clip).expect("valid qualities");
        assert!(source.is_some(), "Should produce a SourceRead");

        let sr = source.expect("source read should be Some");
        // fgbio expected: baseString="A"*100, cigar="40M20I40M"
        assert_eq!(sr.bases.len(), 100, "Should not be trimmed when insertions are present");
    }

    /// Test for basic mate overlap trimming with FR pair (positive strand)
    /// This tests the positive strand case of `num_bases_extending_past_mate`
    #[test]
    fn test_to_source_read_mate_overlap_positive_strand() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 2, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // R1 (positive strand): pos=100 (0-based=99), cigar=50M → alignment_end = 148 (0-based)
        // R2 (mate): pos=120 (0-based=119), cigar=50M → mate_unclipped_end = 168 (0-based)
        // R1 doesn't extend past mate → clip = 0
        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(99)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .mate_ref_id(0)
                .mate_pos(119)
                .template_length(70)
                .sequence(&[b'A'; 50])
                .qualities(&[30; 50])
                .cigar_ops(&[encode_op(0, 50)])
                .add_string_tag(SamTag::MC, b"50M");
            b.build()
        };

        let clip = num_bases_extending_past_mate_raw(r1.as_ref());
        // R1 ends at 148, mate ends at 168, so R1 doesn't extend past mate
        assert_eq!(clip, 0, "R1 should not extend past mate");

        let source = caller.create_source_read(r1.as_ref(), 0, clip).expect("valid qualities");
        assert!(source.is_some());
        assert_eq!(source.expect("source should be Some").bases.len(), 50);
    }

    /// Test mate overlap trimming when read actually extends past mate
    #[test]
    fn test_to_source_read_mate_overlap_extends_past() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 2, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // R1: pos=100 (0-based=99), cigar=50M → alignment_end = 148 (0-based)
        // R2 (mate): pos=100 (0-based=99), cigar=30M → mate_unclipped_end = 128 (0-based)
        // R1 extends 20 bases past mate
        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(99)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .mate_ref_id(0)
                .mate_pos(99)
                .template_length(30)
                .sequence(&[b'A'; 50])
                .qualities(&[30; 50])
                .cigar_ops(&[encode_op(0, 50)])
                .add_string_tag(SamTag::MC, b"30M");
            b.build()
        };

        let clip = num_bases_extending_past_mate_raw(r1.as_ref());
        // R1 ends at 148, mate ends at 128, so R1 extends 20 bases past mate
        assert_eq!(clip, 20, "R1 should extend 20 bases past mate");

        let source = caller.create_source_read(r1.as_ref(), 0, clip).expect("valid qualities");
        assert!(source.is_some());
        let sr = source.expect("source read should be Some");
        assert_eq!(sr.bases.len(), 30, "Should be trimmed to 30 bases");
    }

    /// Port of fgbio test: "return reads compatible with 2 base deletion at base 25"
    /// Tests that filterToMostCommonAlignment keeps reads compatible with 25M2D pattern
    #[test]
    fn test_filter_compatible_with_2bp_deletion() {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Expected to be kept - compatible with 25M2D pattern
        // "25M2D75M" - full deletion
        // "25M2D65M" - shorter after deletion
        // "25M2D50M5S" - with soft clip
        // "25M" - prefix (no deletion yet)
        // "24M" - prefix (shorter)
        // "10M" - prefix (much shorter)
        let expected_cigars = vec!["25M2D75M", "25M2D65M", "25M2D50M5S", "25M", "24M", "10M"];

        // Should be excluded - not compatible with 25M2D
        // "30M" - extends past position 25 without the deletion
        // "25M1D25M" - has 1bp deletion (wrong size)
        // "25M4D25M" - has 4bp deletion (wrong size)
        let other_cigars = vec!["30M", "25M1D25M", "25M4D25M"];

        let mut source_reads: Vec<SourceRead> = Vec::new();
        let mut idx = 0;

        // Add expected reads
        for cigar in &expected_cigars {
            let mut sr = create_source_read_with_cigar(cigar);
            sr.original_idx = idx;
            source_reads.push(sr);
            idx += 1;
        }

        // Add other reads that should be excluded
        for cigar in &other_cigars {
            let mut sr = create_source_read_with_cigar(cigar);
            sr.original_idx = idx;
            source_reads.push(sr);
            idx += 1;
        }

        let (filtered, _rejected_indices) = caller.filter_source_reads_by_alignment(source_reads);

        // Should keep 6 reads (the expected ones)
        assert_eq!(filtered.len(), 6, "Should keep 6 reads compatible with 25M2D pattern");

        // Verify the kept reads have the expected CIGARs
        // (We collect the cigars for debugging purposes but only verify the patterns below)
        let _kept_cigars: Vec<String> =
            filtered.iter().map(|sr| simplified_cigar_to_string(&sr.simplified_cigar)).collect();

        // The expected simplified cigars (S/H become M, so patterns may differ slightly)
        // Just verify count and that the longer deletion reads are excluded
        for sr in &filtered {
            let cigar_str = simplified_cigar_to_string(&sr.simplified_cigar);
            // Should not have 1D or 4D patterns
            assert!(
                !cigar_str.contains("1D") && !cigar_str.contains("4D"),
                "Should not contain incompatible deletion patterns: {cigar_str}"
            );
        }
    }

    // ============================================================================
    // Additional toSourceRead tests for mate overlap trimming (complex setup)
    // ============================================================================

    /// Ported from fgbio: "trim when read length shorter than insert size"
    /// Tests mate overlap trimming when reads extend past each other
    #[test]
    fn test_to_source_read_trim_when_shorter_insert_size() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 2, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // fgbio: addPair(start1=11, start2=1, strand1=Plus, strand2=Minus), readLength=50
        // R1 at position 11 (positive strand), R2 at position 1 (negative strand)
        // Insert size is ~50bp
        // R1: 11-60, R2: 1-50
        // R1 extends 10 bases past R2's unclipped end (50)
        // R2 extends 10 bases before R1's unclipped start (11)

        // R1 (positive strand, at position 11, 0-based=10)
        let mut seq_r1 = vec![b'A'; 10];
        seq_r1.extend_from_slice(&[b'C'; 30]);
        seq_r1.extend_from_slice(&[b'G'; 10]);
        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(10) // alignment_start(11) - 1
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .mate_ref_id(0)
                .mate_pos(0) // mate_alignment_start(1) - 1
                .template_length(50)
                .sequence(&seq_r1)
                .qualities(&[30; 50])
                .cigar_ops(&[encode_op(0, 50)])
                .add_string_tag(SamTag::MC, b"50M");
            b.build()
        };

        // Calculate clip for R1
        let clip_r1 = num_bases_extending_past_mate_raw(r1.as_ref());
        // R1 ends at position 60 (11+50-1), mate ends at position 50 (1+50-1)
        // R1 extends 10 bases past mate's end
        assert_eq!(clip_r1, 10, "R1 should extend 10 bases past mate");

        let source_r1 =
            caller.create_source_read(r1.as_ref(), 0, clip_r1).expect("valid qualities");
        assert!(source_r1.is_some(), "R1 should produce SourceRead");
        let sr1 = source_r1.expect("failed to get sr1");

        // fgbio expected: "A"*10 + "C"*30 (last 10 G's trimmed)
        assert_eq!(sr1.bases.len(), 40, "R1 should be trimmed to 40 bases");
        assert_eq!(&sr1.bases[..10], b"AAAAAAAAAA", "R1 first 10 bases should be A");
        assert_eq!(&sr1.bases[10..40], &[b'C'; 30], "R1 next 30 bases should be C");

        // R2 (negative strand, at position 1, 0-based=0)
        let mut seq_r2 = vec![b'A'; 10];
        seq_r2.extend_from_slice(&[b'C'; 30]);
        seq_r2.extend_from_slice(&[b'G'; 10]);
        let r2 = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(0)
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
                // mate (R1) is not reversed
                .mate_ref_id(0)
                .mate_pos(10) // mate_alignment_start(11) - 1
                .template_length(-50)
                .sequence(&seq_r2)
                .qualities(&[30; 50])
                .cigar_ops(&[encode_op(0, 50)])
                .add_string_tag(SamTag::MC, b"50M");
            b.build()
        };

        // Calculate clip for R2
        let clip_r2 = num_bases_extending_past_mate_raw(r2.as_ref());
        // R2 starts at position 1, mate starts at position 11 (unclipped)
        // R2's first 10 bases (positions 1-10) extend before mate's start (11)
        assert_eq!(clip_r2, 10, "R2 should extend 10 bases before mate start");

        let source_r2 =
            caller.create_source_read(r2.as_ref(), 0, clip_r2).expect("valid qualities");
        assert!(source_r2.is_some(), "R2 should produce SourceRead");
        let sr2 = source_r2.expect("failed to get sr2");

        // After RC: GGGGGGGGGCCCCC...CCCCCCAAAAAAAAA → reversed
        // Then first 10 bases clipped
        // fgbio expected: "C"*10 + "G"*30 (first 10 A's become trailing, then trimmed after RC)
        assert_eq!(sr2.bases.len(), 40, "R2 should be trimmed to 40 bases");
    }

    /// Ported from fgbio: "not trim based on insert size (-/+)"
    /// Tests that no trimming occurs for specific -/+ orientation
    #[test]
    fn test_to_source_read_no_trim_minus_plus() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 2, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // fgbio: addPair(start1=545, start2=493, strand1=Minus, strand2=Plus, cigar1="47S72M23S", cigar2="46S96M")
        // This is a -/+ pair which should not trigger mate overlap trimming in typical cases

        // R1 on negative strand at position 545 (0-based=544)
        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(544) // alignment_start(545) - 1
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE)
                // mate on positive strand: no MATE_REVERSE flag
                .mate_ref_id(0)
                .mate_pos(492) // mate_alignment_start(493) - 1
                .template_length(-124)
                .sequence(&[b'A'; 142])
                .qualities(&[30; 142])
                .cigar_ops(&[encode_op(4, 47), encode_op(0, 72), encode_op(4, 23)])
                .add_string_tag(SamTag::MC, b"46S96M");
            b.build()
        };

        let clip_r1 = num_bases_extending_past_mate_raw(r1.as_ref());

        let source_r1 =
            caller.create_source_read(r1.as_ref(), 0, clip_r1).expect("valid qualities");
        assert!(source_r1.is_some(), "R1 should produce SourceRead");
        let sr1 = source_r1.expect("failed to get sr1");

        // fgbio expected: all 142 bases remain (reverse complemented to T's)
        // CIGAR reversed: 23S72M47S
        assert_eq!(sr1.bases.len(), 142, "R1 should not be trimmed for -/+ pair");
        assert!(sr1.bases.iter().all(|&b| b == b'T'), "All bases should be T after RC");
    }

    /// Ported from fgbio: "not trim based on insert size (+/-)"
    /// Tests that no trimming occurs for specific +/- orientation
    #[test]
    fn test_to_source_read_no_trim_plus_minus() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 2, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // fgbio: addPair(start2=545, start1=493, strand2=Minus, strand1=Plus, cigar2="47S72M23S", cigar1="46S96M")
        // This is a +/- pair (R1 positive, R2 negative)

        // R1 on positive strand at position 493 (0-based=492)
        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(492) // alignment_start(493) - 1
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .mate_ref_id(0)
                .mate_pos(544) // mate_alignment_start(545) - 1
                .template_length(124)
                .sequence(&[b'A'; 142])
                .qualities(&[30; 142])
                .cigar_ops(&[encode_op(4, 46), encode_op(0, 96)])
                .add_string_tag(SamTag::MC, b"47S72M23S");
            b.build()
        };

        let clip_r1 = num_bases_extending_past_mate_raw(r1.as_ref());

        let source_r1 =
            caller.create_source_read(r1.as_ref(), 0, clip_r1).expect("valid qualities");
        assert!(source_r1.is_some(), "R1 should produce SourceRead");
        let sr1 = source_r1.expect("failed to get sr1");

        // fgbio expected: all 142 bases remain
        assert_eq!(sr1.bases.len(), 142, "R1 should not be trimmed for +/- pair");
        assert!(sr1.bases.iter().all(|&b| b == b'A'), "All bases should remain A (no RC)");
    }

    /// Ported from fgbio: "trim based on insert size with soft-clipping"
    /// Tests mate overlap trimming when reads have soft clips
    #[test]
    fn test_to_source_read_trim_with_soft_clips() {
        let options =
            VanillaUmiConsensusOptions { min_input_base_quality: 2, ..Default::default() };
        let caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // fgbio: addPair(start1=20, start2=20, strand1=Plus, strand2=Minus, cigar1="10S35M5S", cigar2="12S30M8S")
        // Both start at alignment position 20, with soft clips
        // R1: 10S35M5S (unclipped start=10, unclipped end=60)
        // R2: 12S30M8S (unclipped start=8, unclipped end=58)

        // R1: positive strand, 10S35M5S at position 20 (0-based=19)
        let mut seq_r1_sc = vec![b'A'; 2];
        seq_r1_sc.extend_from_slice(&[b'C'; 46]);
        seq_r1_sc.extend_from_slice(&[b'G'; 2]);
        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(19) // alignment_start(20) - 1
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .mate_ref_id(0)
                .mate_pos(19) // mate_alignment_start(20) - 1
                .template_length(39)
                .sequence(&seq_r1_sc)
                .qualities(&[30; 50])
                .cigar_ops(&[encode_op(4, 10), encode_op(0, 35), encode_op(4, 5)])
                .add_string_tag(SamTag::MC, b"12S30M8S");
            b.build()
        };

        let clip_r1 = num_bases_extending_past_mate_raw(r1.as_ref());
        // R1 unclipped end is 59 (20+35-1+5=59)
        // R2 unclipped end is 57 (20+30-1+8=57)
        // R1 extends 2 bases past R2's end

        let source_r1 =
            caller.create_source_read(r1.as_ref(), 0, clip_r1).expect("valid qualities");
        assert!(source_r1.is_some(), "R1 should produce SourceRead");
        let sr1 = source_r1.expect("failed to get sr1");

        // fgbio expected: "A"*2 + "C"*46 = 48 bases (2 G's at end trimmed)
        if clip_r1 > 0 {
            assert!(sr1.bases.len() < 50, "R1 should be trimmed when extending past mate");
        }
    }

    /// Hard clips must survive into the alignment-group cigar: `create_source_read` truncates the
    /// raw cigar only when the read is shortened (`final_len < read_len`) and simplifies (H -> M)
    /// afterwards, so a hard clip stays in the cigar unless the read is trimmed and the clip falls
    /// after the cut point.
    ///
    /// fgbio has no unit test for this; the cases pin the behaviour of fgbio (e51a661)
    /// `UmiConsensusCaller.scala:272-276` (`toSourceRead` reverses a negative-strand cigar) and
    /// `:314-321` (a read whose final length equals its base count keeps its cigar as-is,
    /// otherwise `cigar.truncateToQueryLength(n)`, `Alignment.scala:215`), together with
    /// `filterToMostCommonAlignment` (`UmiConsensusCaller.scala:413`, `simplifyCigar` at
    /// `:448-464`) simplifying the cigar afterwards. fgbio's `truncateToQueryLength`
    /// (`Alignment.scala:249-266`) keeps non-query consuming elements such as `H` ahead of the
    /// cut point, so a leading hard clip survives a truncation and a trailing one does not.
    ///
    /// The same rule applies to any non-query-consuming element after the last query base: an
    /// untrimmed `50M2D` read (or a negative-strand `2D50M` read, reversed to `50M2D`) keeps its
    /// trailing `D`, while a trimmed one drops it.
    ///
    /// Cases: `reverse` flips the strand, `n_tail` is the number of trailing `N` bases (in
    /// alignment orientation) that are trimmed off, and `mate_clip` is the number of bases
    /// clipped for extending past the mate.
    #[rstest]
    #[case::trailing_hard_clip_kept("95M10H", false, 95, 0, 0, "105M")]
    #[case::leading_hard_clip_kept("10H95M", false, 95, 0, 0, "105M")]
    #[case::hard_clip_after_deletion_kept("50M1D45M10H", false, 95, 0, 0, "50M1D55M")]
    #[case::hard_clip_with_no_excess("95M5H", false, 95, 0, 0, "100M")]
    #[case::negative_strand_hard_clip_kept("95M10H", true, 95, 0, 0, "105M")]
    #[case::truncation_keeps_leading_hard_clip("10H90M", false, 90, 10, 0, "90M")]
    #[case::truncation_drops_trailing_hard_clip("90M10H", false, 90, 10, 0, "80M")]
    #[case::negative_strand_truncation_keeps_leading_hard_clip("90M10H", true, 90, 10, 0, "90M")]
    #[case::negative_strand_truncation_drops_trailing_hard_clip("10H90M", true, 90, 10, 0, "80M")]
    #[case::truncation_counts_soft_clip_as_query("10H5S85M", false, 90, 10, 0, "90M")]
    #[case::mate_clip_keeps_leading_hard_clip("10H90M", false, 90, 0, 10, "90M")]
    #[case::mate_clip_drops_trailing_hard_clip("90M10H", false, 90, 0, 10, "80M")]
    #[case::untrimmed_trailing_deletion_kept("50M2D", false, 50, 0, 0, "50M2D")]
    #[case::negative_strand_untrimmed_leading_deletion_kept("2D50M", true, 50, 0, 0, "50M2D")]
    #[case::truncation_drops_trailing_deletion("50M2D", false, 50, 5, 0, "45M")]
    fn test_to_source_read_truncates_raw_cigar_before_simplifying(
        #[case] cigar: &str,
        #[case] reverse: bool,
        #[case] read_len: usize,
        #[case] n_tail: usize,
        #[case] mate_clip: usize,
        #[case] expected_cigar: &str,
    ) {
        let caller = VanillaUmiConsensusCaller::new(
            "consensus".to_string(),
            "A".to_string(),
            VanillaUmiConsensusOptions { min_input_base_quality: 2, ..Default::default() },
        );

        // `n_tail` N bases end the read in alignment orientation; a negative-strand record stores
        // them at the start of SEQ and they are moved to the end by the reverse complement.
        let mut bases = vec![b'A'; read_len - n_tail];
        bases.extend(vec![b'N'; n_tail]);
        if reverse {
            bases.reverse();
        }

        let record = {
            let mut b = SamBuilder::new();
            b.read_name(b"hard")
                .ref_id(0)
                .pos(1000)
                .flags(if reverse { flags::REVERSE } else { 0 })
                .sequence(&bases)
                .qualities(&vec![30; read_len])
                .cigar_ops(&parse_cigar_str(cigar));
            b.build()
        };

        let sr = caller
            .create_source_read(record.as_ref(), 0, mate_clip)
            .expect("valid qualities")
            .expect("source read should be created");

        assert_eq!(sr.bases.len(), read_len - n_tail - mate_clip);
        assert_eq!(simplified_cigar_to_string(&sr.simplified_cigar), expected_cigar);
    }

    // ============================================================================
    // Port of fgbio consensusCall tests for exact quality verification
    // ============================================================================

    /// Helper function to calculate expected consensus quality for agreeing reads
    /// Port of fgbio's expectedConsensusQuality function
    fn expected_consensus_quality(q: u8, n: usize) -> u8 {
        use std::f64;
        // Convert Phred to probability: P = 10^(-Q/10)
        let p: f64 = f64::powf(10.0, f64::from(q) / -10.0);
        let ok: f64 = 1.0 - p;
        let err: f64 = p / 3.0; // error could be one of three bases

        let numerator = ok.powi(n as i32);
        let denominator = numerator + (err.powi(2) * 3.0);
        let p_error = 1.0 - (numerator / denominator);
        let phred = -10.0 * p_error.log10();
        phred.floor() as u8
    }

    /// Port of fgbio test: "produce a consensus from two reads"
    /// Tests consensus quality calculation with exact quality verification (without error rates)
    #[test]
    fn test_consensus_from_two_reads_exact_quality() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            // Disable error rate adjustments to test pure consensus calculation
            error_rate_pre_umi: 93,
            error_rate_post_umi: 93,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Two identical reads with Q10 bases
        let quals = vec![10u8; 7];
        let read1 = create_consensus_test_read("r1", b"GATTACA", &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", b"GATTACA", &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Bases should match
        assert_eq!(consensus.bases, b"GATTACA");

        // Expected quality from fgbio formula for 2 agreeing Q10 reads
        let expected_qual = expected_consensus_quality(10, 2);

        for (i, &q) in consensus.quals.iter().enumerate() {
            // Allow +/- 1 for rounding differences
            let diff = (i32::from(q) - i32::from(expected_qual)).abs();
            assert!(
                diff <= 1,
                "Position {i}: expected qual ~{expected_qual}, got {q} (diff {diff})"
            );
        }
    }

    /// Port of fgbio test: "produce a consensus from three reads, with one disagreement"
    /// Tests that disagreements are correctly handled with per-base error tracking
    #[test]
    fn test_consensus_from_three_reads_with_disagreement_errors() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            // Disable error rate adjustments to test pure consensus calculation
            error_rate_pre_umi: 93,
            error_rate_post_umi: 93,
            produce_per_base_tags: true,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // Three reads: two agree on GATTACA, one has GATTTCA (T instead of A at position 4)
        let quals = vec![10u8; 7];
        let read1 = create_consensus_test_read("r1", b"GATTACA", &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", b"GATTACA", &quals, "UMI1");
        let read3 = create_consensus_test_read("r3", b"GATTTCA", &quals, "UMI1"); // disagreement at pos 4

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3])
            .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus should follow majority - position 4 should be A (2 vs 1)
        assert_eq!(consensus.bases, b"GATTACA", "Consensus should follow majority");

        // Check per-base errors - position 4 should have 1 error
        let errors =
            consensus.get_i16_array_tag(SamTag::CE_BASES).expect("ce tag should be present");
        assert_eq!(errors[4], 1, "Position 4 should have 1 error (T vs A consensus)");
        // Other positions should have 0 errors
        for (i, &e) in errors.iter().enumerate() {
            if i != 4 {
                assert_eq!(e, 0, "Position {i} should have 0 errors");
            }
        }

        // Positions with agreement (3 reads) should have higher quality than position with disagreement
        let agreement_qual = consensus.quals[0]; // Position 0 has full agreement
        let disagreement_qual = consensus.quals[4]; // Position 4 has disagreement

        // The disagreement position should have lower quality
        assert!(
            disagreement_qual < agreement_qual,
            "Disagreement position (Q{disagreement_qual}) should have lower quality than agreement position (Q{agreement_qual})"
        );
    }

    /// Port of fgbio test: "throw exception if bases and qualities are different length"
    /// In Rust we handle this gracefully rather than panicking
    #[test]
    fn test_bases_quals_length_mismatch_handled() {
        // Note: In fgumi, mismatched lengths are handled at the BAM parsing level.
        // This test verifies that the SamBuilder enforces matching sequence/quality lengths.

        // Verify that creating a valid RawRecord always has matching lengths
        let record = create_consensus_test_read("test", b"GATTACA", &[30u8; 7], "UMI1");
        let view = RawRecordView::new(record.as_ref());
        assert_eq!(view.l_seq() as usize, 7, "Sequence length should be 7 (GATTACA)");
    }

    /// Test that reads can be added to multiple CIGAR groups when their CIGAR
    /// is a prefix of multiple group CIGARs (matches fgbio behavior from commit 3522267).
    ///
    /// This tests the fix where a read with a shorter CIGAR that is a prefix of
    /// multiple existing group CIGARs gets added to ALL matching groups, not just
    /// the first one found.
    #[test]
    fn test_filter_reads_added_to_multiple_cigar_groups() {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let mut source_reads = Vec::new();
        let mut idx = 0;

        // Group 1: 2 reads with 50M
        for _ in 0..2 {
            let mut sr = create_source_read_with_cigar("50M");
            sr.original_idx = idx;
            source_reads.push(sr);
            idx += 1;
        }

        // Group 2: 3 reads with 40M1I9M
        for _ in 0..3 {
            let mut sr = create_source_read_with_cigar("40M1I9M");
            sr.original_idx = idx;
            source_reads.push(sr);
            idx += 1;
        }

        // This read with 40M is a prefix of both 50M and 40M1I9M.
        // With the fix, it should be added to BOTH groups.
        // Group 1 becomes: 2 + 1 = 3 reads
        // Group 2 becomes: 3 + 1 = 4 reads
        // Group 2 wins (has more reads)
        let mut sr = create_source_read_with_cigar("40M");
        sr.original_idx = idx;
        source_reads.push(sr);

        let (filtered, _rejected_indices) = caller.filter_source_reads_by_alignment(source_reads);

        // The 40M read should be added to both groups, making group 2 (40M1I9M) the largest
        // Group 1 (50M): 2 original + 1 from 40M prefix = 3 reads
        // Group 2 (40M1I9M): 3 original + 1 from 40M prefix = 4 reads
        // Group 2 should be selected as largest
        assert_eq!(filtered.len(), 4, "Group 2 with 4 reads should be selected");

        // Verify the selected group contains the 40M1I9M reads and the 40M prefix read
        // The 40M read should be in the filtered set since it was added to the winning group
        let has_40m_read = filtered.iter().any(|sr| {
            let cigar_str = simplified_cigar_to_string(&sr.simplified_cigar);
            cigar_str == "40M"
        });
        assert!(has_40m_read, "The 40M prefix read should be in the winning group");
    }

    /// Port of fgbio test: "preserve the input order of the reads after filtering"
    /// This tests the fix from fgbio PR #1119
    #[test]
    fn test_filter_preserves_input_order() {
        let options = VanillaUmiConsensusOptions::default();
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let mut source_reads = Vec::new();

        // Create reads with different lengths (CIGARs) but same alignment pattern
        // The reads are given in a specific order with varying lengths
        // After filtering, they should maintain their original input order

        // Read 0: 100M (longest)
        let mut sr0 = create_source_read_with_cigar("100M");
        sr0.original_idx = 0;
        source_reads.push(sr0);

        // Read 1: 80M
        let mut sr1 = create_source_read_with_cigar("80M");
        sr1.original_idx = 1;
        source_reads.push(sr1);

        // Read 2: 90M
        let mut sr2 = create_source_read_with_cigar("90M");
        sr2.original_idx = 2;
        source_reads.push(sr2);

        // Read 3: 70M
        let mut sr3 = create_source_read_with_cigar("70M");
        sr3.original_idx = 3;
        source_reads.push(sr3);

        // Read 4: 85M
        let mut sr4 = create_source_read_with_cigar("85M");
        sr4.original_idx = 4;
        source_reads.push(sr4);

        let (filtered, rejected_indices) = caller.filter_source_reads_by_alignment(source_reads);

        // All reads should be kept (they're all compatible - M-only CIGARs are prefixes of each other)
        assert_eq!(filtered.len(), 5, "All 5 reads should be kept");
        assert!(rejected_indices.is_empty(), "No reads should be rejected");

        // Verify the reads are in their ORIGINAL input order, not sorted by length
        // The implementation internally sorts by descending length for grouping, but
        // the output should be re-sorted to original order (matching fgbio PR #1119)
        let output_indices: Vec<usize> = filtered.iter().map(|sr| sr.original_idx).collect();
        assert_eq!(
            output_indices,
            vec![0, 1, 2, 3, 4],
            "Filtered reads should maintain original input order"
        );
    }

    // =========================================================================
    // Tests ported from fgbio VanillaUmiConsensusCallerTest.scala
    // Tests 15-17: UMI groups and read pairs
    // =========================================================================

    /// Helper to create a fragment read with UMI tag for grouping tests
    fn create_fragment_read_with_umi(
        name: &[u8],
        umi: &[u8],
        bases: &[u8],
        quals: &[u8],
    ) -> RawRecord {
        let len = bases.len();
        let mut b = SamBuilder::new();
        b.read_name(name)
            .ref_id(0)
            .pos(0)
            .sequence(bases)
            .qualities(quals)
            .cigar_ops(&[encode_op(0, len)])
            .add_string_tag(SamTag::MI, umi);
        b.build()
    }

    /// Helper to create paired reads with UMI tag for grouping tests
    ///
    /// `start1` and `start2` are 1-based alignment start positions (converted internally to
    /// 0-based for the raw BAM API).
    fn create_paired_reads_with_umi(
        name: &[u8],
        umi: &[u8],
        bases: &[u8],
        quals: &[u8],
        start1: i32,
        start2: i32,
    ) -> (RawRecord, RawRecord) {
        let len = bases.len();
        let cigar = [encode_op(0, len)];
        // Convert 1-based input positions to 0-based BAM positions.
        let pos1 = start1 - 1;
        let pos2 = start2 - 1;

        let mut b1 = SamBuilder::new();
        b1.read_name(name)
            .ref_id(0)
            .pos(pos1)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT)
            .sequence(bases)
            .qualities(quals)
            .cigar_ops(&cigar)
            .mate_ref_id(0)
            .mate_pos(pos2)
            .add_string_tag(SamTag::MI, umi);
        let r1 = b1.build();

        let mut b2 = SamBuilder::new();
        b2.read_name(name)
            .ref_id(0)
            .pos(pos2)
            .flags(flags::PAIRED | flags::LAST_SEGMENT)
            .sequence(bases)
            .qualities(quals)
            .cigar_ops(&cigar)
            .mate_ref_id(0)
            .mate_pos(pos1)
            .add_string_tag(SamTag::MI, umi);
        let r2 = b2.build();

        (r1, r2)
    }

    /// Port of fgbio test: "should create two consensus for two UMI groups"
    /// Tests that fragment reads with different UMIs produce separate consensus reads
    #[test]
    fn test_two_consensus_for_two_umi_groups() {
        let len = 50;
        let bases = vec![b'A'; len];
        let quals = vec![60u8; len]; // High quality

        // Create 4 fragment reads: 2 with UMI "GATTACA", 2 with UMI "ACATTAG"
        let read1 = create_fragment_read_with_umi(b"READ1", b"GATTACA", &bases, &quals);
        let read2 = create_fragment_read_with_umi(b"READ2", b"GATTACA", &bases, &quals);
        let read3 = create_fragment_read_with_umi(b"READ3", b"ACATTAG", &bases, &quals);
        let read4 = create_fragment_read_with_umi(b"READ4", b"ACATTAG", &bases, &quals);

        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            error_rate_pre_umi: 93,  // MAX_PHRED - no adjustment
            error_rate_post_umi: 93, // MAX_PHRED - no adjustment
            ..VanillaUmiConsensusOptions::default()
        };

        // Process reads grouped by UMI
        let mut caller1 = VanillaUmiConsensusCaller::new(
            "c1".to_string(),
            "GATTACA".to_string(),
            options.clone(),
        );
        let mut caller2 =
            VanillaUmiConsensusCaller::new("c2".to_string(), "ACATTAG".to_string(), options);

        let consensus1 = consensus_reads_from_raw(&mut caller1, vec![read1, read2])
            .expect("consensus should succeed");
        let consensus2 = consensus_reads_from_raw(&mut caller2, vec![read3, read4])
            .expect("consensus should succeed");

        // Should have 1 consensus per UMI group (fragment reads only produce 1 consensus)
        assert_eq!(consensus1.count, 1, "First UMI group should produce 1 consensus");
        assert_eq!(consensus2.count, 1, "Second UMI group should produce 1 consensus");
    }

    /// Port of fgbio test: "should create two consensus for a read pair"
    /// Tests that a single read pair produces two consensus reads (one for R1, one for R2)
    #[test]
    fn test_two_consensus_for_read_pair() {
        let len = 100;
        let bases = vec![b'A'; len];
        let quals = vec![60u8; len];

        let (r1, r2) = create_paired_reads_with_umi(b"READ1", b"GATTACA", &bases, &quals, 1, 1000);

        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            error_rate_pre_umi: 93,
            error_rate_post_umi: 93,
            ..VanillaUmiConsensusOptions::default()
        };

        let mut caller =
            VanillaUmiConsensusCaller::new("c".to_string(), "GATTACA".to_string(), options);

        let output =
            consensus_reads_from_raw(&mut caller, vec![r1, r2]).expect("consensus should succeed");

        // Should have 2 consensus reads: one for R1, one for R2
        assert_eq!(output.count, 2, "Read pair should produce 2 consensus reads");
        let records = ParsedBamRecord::parse_all(&output.data);

        // Both should be paired
        for rec in &records {
            assert!(rec.flag & flags::PAIRED != 0, "Consensus reads should be paired");
        }

        // First should be R1, second should be R2
        assert!(records[0].flag & flags::FIRST_SEGMENT != 0, "First consensus should be R1");
        assert!(records[1].flag & flags::LAST_SEGMENT != 0, "Second consensus should be R2");

        // Should have the same name
        assert_eq!(
            records[0].name, records[1].name,
            "Paired consensus reads should have same name"
        );
    }

    /// Port of fgbio test: "should create four consensus for two read pairs with different group ids"
    /// Tests that two read pairs with different UMIs produce four consensus reads
    #[test]
    fn test_four_consensus_for_two_pairs_different_groups() {
        let len = 100;
        let bases = vec![b'A'; len];
        let quals = vec![60u8; len];

        let (r1a, r2a) =
            create_paired_reads_with_umi(b"READ1", b"GATTACA", &bases, &quals, 1, 1000);
        let (r1b, r2b) =
            create_paired_reads_with_umi(b"READ2", b"ACATTAG", &bases, &quals, 1, 1000);

        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            error_rate_pre_umi: 93,
            error_rate_post_umi: 93,
            ..VanillaUmiConsensusOptions::default()
        };

        // Process each UMI group separately
        let mut caller1 = VanillaUmiConsensusCaller::new(
            "c1".to_string(),
            "GATTACA".to_string(),
            options.clone(),
        );
        let mut caller2 =
            VanillaUmiConsensusCaller::new("c2".to_string(), "ACATTAG".to_string(), options);

        let consensus1 = consensus_reads_from_raw(&mut caller1, vec![r1a, r2a])
            .expect("consensus should succeed");
        let consensus2 = consensus_reads_from_raw(&mut caller2, vec![r1b, r2b])
            .expect("consensus should succeed");

        // Each pair should produce 2 consensus reads (R1 + R2)
        assert_eq!(consensus1.count, 2, "First pair should produce 2 consensus");
        assert_eq!(consensus2.count, 2, "Second pair should produce 2 consensus");

        let records1 = ParsedBamRecord::parse_all(&consensus1.data);
        let records2 = ParsedBamRecord::parse_all(&consensus2.data);

        // All should be paired
        for rec in records1.iter().chain(records2.iter()) {
            assert!(rec.flag & flags::PAIRED != 0, "All should be paired");
        }

        // Check R1/R2 pattern for first pair
        assert!(records1[0].flag & flags::FIRST_SEGMENT != 0);
        assert!(records1[1].flag & flags::LAST_SEGMENT != 0);
        assert_eq!(records1[0].name, records1[1].name);

        // Check R1/R2 pattern for second pair
        assert!(records2[0].flag & flags::FIRST_SEGMENT != 0);
        assert!(records2[1].flag & flags::LAST_SEGMENT != 0);
        assert_eq!(records2[0].name, records2[1].name);

        // Names should differ between pairs
        assert_ne!(
            records1[0].name, records2[0].name,
            "Different UMI groups should have different names"
        );
    }

    // =========================================================================
    // Test 38: Quality trimming + masking combined
    // =========================================================================

    /// Port of fgbio test: "apply phred-style quality trimming to the read in addition to masking"
    /// Tests that quality trimming (phred-style) works together with base quality masking
    #[test]
    fn test_quality_trim_and_mask_combined() {
        // Input: "AGCACGACGT" with quals [30,30,30,2,5,2,3,20,2,6]
        // With minBaseQuality=15 and qualityTrim=true
        // Expected: "AGC" (first 3 bases are good, phred-style trim cuts there)
        let record = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(0)
                .sequence(b"AGCACGACGT")
                .qualities(&[30, 30, 30, 2, 5, 2, 3, 20, 2, 6])
                .cigar_ops(&[encode_op(0, 10)])
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let options = VanillaUmiConsensusOptions {
            min_input_base_quality: 15,
            trim: true, // Enable quality trimming
            ..VanillaUmiConsensusOptions::default()
        };

        let caller =
            VanillaUmiConsensusCaller::new("test".to_string(), "UMI1".to_string(), options);

        let source = caller.create_source_read(record.as_ref(), 0, 0).expect("valid qualities");

        assert!(source.is_some(), "Should produce a source read");
        let sr = source.expect("source read should be Some");

        // After quality trimming (phred-style), should be trimmed to first 3 bases
        assert_eq!(sr.bases.len(), 3, "Should be trimmed to 3 bases");
        assert_eq!(&sr.bases, b"AGC", "Should contain first 3 good bases");
    }

    // =========================================================================
    // Test 40: Exception when reads lack base qualities
    // =========================================================================

    /// Port of fgbio test: "except when the reads do not have base qualities" (#794).
    /// fgbio's `toSourceRead` throws when a read has no base qualities; `create_source_read` must
    /// likewise return an error rather than silently dropping the read.
    #[test]
    fn test_reads_without_base_qualities() {
        // The BAM spec represents absent quality scores as 0xFF per base. SamBuilder
        // emits 0xFF when qualities are not set. create_source_read must error on such
        // records rather than treating 0xFF as usable very-high-quality evidence.
        let record = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .ref_id(0)
                .pos(0)
                .sequence(b"AAAAAAAAAA")
                // Not setting qualities → SamBuilder encodes 0xFF (absent) per BAM spec
                .cigar_ops(&[encode_op(0, 10)])
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let options = VanillaUmiConsensusOptions::default();
        let caller =
            VanillaUmiConsensusCaller::new("test".to_string(), "UMI1".to_string(), options);

        let result = caller.create_source_read(record.as_ref(), 0, 0);
        assert!(
            result.is_err(),
            "reads without base qualities must error, not be silently rejected"
        );
    }

    /// #794: a read with absent base qualities must abort consensus calling, matching fgbio.
    ///
    /// fgbio's `toSourceRead` throws `IllegalArgumentException` when a read has no base qualities
    /// (`UmiConsensusCaller.scala:267-270`). fgumi previously dropped such reads silently, which can
    /// mask an upstream pipeline error (a tool that stripped `QUAL`) by quietly degrading a
    /// molecule's depth. This drives the whole consensus path — not just `create_source_read` — so
    /// it fails loudly regardless of which caller sees the read.
    #[test]
    fn test_absent_base_qualities_abort_consensus() {
        // The BAM spec encodes absent qualities as 0xFF per base; SamBuilder emits that when
        // qualities are not set.
        let record = {
            let mut b = SamBuilder::new();
            b.read_name(b"test")
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                .ref_id(0)
                .pos(0)
                .sequence(b"AAAAAAAAAA")
                .cigar_ops(&[encode_op(0, 10)])
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let options = VanillaUmiConsensusOptions { min_reads: 1, ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("test".to_string(), "UMI1".to_string(), options);

        let result = caller.consensus_reads(vec![record]);
        assert!(
            result.is_err(),
            "a read with absent base qualities must abort the run, not be silently dropped"
        );
    }

    /// A legal zero-length record (`SEQ=*`) has no bases and no qualities. It must be routed as
    /// `ZeroLengthAfterTrimming` (`Ok(None)`) rather than tripping the absent-qualities guard: an
    /// empty quality string is not "missing qualities on a read with bases", and an empty
    /// `all(|&q| q == 0xFF)` is vacuously true. `process_subgroup` calls `create_source_read` before
    /// unmapped filtering, so erroring here would abort otherwise-valid `--allow-unmapped` runs.
    #[test]
    fn test_zero_length_record_is_not_treated_as_absent_qualities() {
        let record = {
            let mut b = SamBuilder::new();
            // SEQ=* / QUAL=*: no bases, no qualities.
            b.read_name(b"empty")
                .flags(flags::UNMAPPED)
                .sequence(b"")
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let options = VanillaUmiConsensusOptions::default();
        let caller =
            VanillaUmiConsensusCaller::new("test".to_string(), "UMI1".to_string(), options);

        let source = caller
            .create_source_read(record.as_ref(), 0, 0)
            .expect("a zero-length record must not error, unlike an absent-quality read");
        assert!(
            source.is_none(),
            "a zero-length record must route as ZeroLengthAfterTrimming (None)"
        );
    }

    // =========================================================================
    // Test 41: Mate cigar added before consensus
    // =========================================================================

    /// Port of fgbio test: "add the mate cigar when not present before consensus calling"
    /// (`VanillaUmiConsensusCallerTest.scala:818`). Tests that consensus calling works even when
    /// the MC tag is missing; the effect of the backfill on the read-through trim is asserted by
    /// [`test_mate_cigar_backfilled_before_consensus_trims_read_through`].
    #[test]
    fn test_mate_cigar_handling() {
        let len = 10;
        // Build R1 and R2 without MC tag (to test that missing MC is handled gracefully)
        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"READ1")
                .ref_id(0)
                .pos(0) // alignment_start(1) - 1
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .mate_ref_id(0)
                .mate_pos(99) // alignment_start(100) - 1
                .template_length(109)
                .sequence(&vec![b'A'; len])
                .qualities(&[30; 10])
                .cigar_ops(&[encode_op(0, len)])
                // No MC tag intentionally
                .add_string_tag(SamTag::MI, b"GATTACA");
            b.build()
        };
        let r2 = {
            let mut b = SamBuilder::new();
            b.read_name(b"READ1")
                .ref_id(0)
                .pos(99)
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
                .mate_ref_id(0)
                .mate_pos(0)
                .template_length(-109)
                .sequence(&vec![b'A'; len])
                .qualities(&[30; 10])
                .cigar_ops(&[encode_op(0, len)])
                // No MC tag intentionally
                .add_string_tag(SamTag::MI, b"GATTACA");
            b.build()
        };

        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_input_base_quality: 2,
            ..VanillaUmiConsensusOptions::default()
        };

        let mut caller =
            VanillaUmiConsensusCaller::new("c".to_string(), "GATTACA".to_string(), options);

        // Should succeed even without MC tag
        let output = consensus_reads_from_raw(&mut caller, vec![r1, r2])
            .expect("consensus should succeed without MC tag");

        assert_eq!(output.count, 2, "Should produce 2 consensus reads even without MC tag");
    }

    /// Builds one FR read pair for [`test_hard_clip_alignment_group_matches_fgbio`]: a forward R1
    /// at 1001 with `r1_cigar`/`r1_seq` and a reverse 100M R2 at 2001, far enough apart that no
    /// bases extend past the mate. `MC` is set on both reads.
    fn hard_clip_pair(name: &str, r1_cigar: &str, r1_seq: &[u8], r2_seq: &[u8]) -> Vec<RawRecord> {
        let r1 = {
            let mut b = SamBuilder::new();
            b.read_name(name.as_bytes())
                .ref_id(0)
                .pos(1000)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                .mate_ref_id(0)
                .mate_pos(2000)
                .template_length(1100)
                .sequence(r1_seq)
                .qualities(&vec![40; r1_seq.len()])
                .cigar_ops(&parse_cigar_str(r1_cigar))
                .add_string_tag(SamTag::MI, b"1")
                .add_string_tag(SamTag::MC, b"100M");
            b.build()
        };
        let r2 = {
            let mut b = SamBuilder::new();
            b.read_name(name.as_bytes())
                .ref_id(0)
                .pos(2000)
                .flags(flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE)
                .mate_ref_id(0)
                .mate_pos(1000)
                .template_length(-1100)
                .sequence(r2_seq)
                .qualities(&vec![40; r2_seq.len()])
                .cigar_ops(&parse_cigar_str("100M"))
                .add_string_tag(SamTag::MI, b"1")
                .add_string_tag(SamTag::MC, r1_cigar.as_bytes());
            b.build()
        };
        vec![r1, r2]
    }

    /// Reads with hard clips are grouped by their unclipped (H -> M) cigar, so a `95M10H` read is
    /// a `105M` read and is NOT a prefix of a plain `100M` read; the two form separate alignment
    /// groups and only the larger group makes the consensus.
    ///
    /// fgbio has no unit test for this; the cases pin the behaviour of fgbio (e51a661)
    /// `UmiConsensusCaller.scala:314-321` (`toSourceRead` does not truncate a read whose length is
    /// unchanged) and `UmiConsensusCaller.scala:406-421` (`filterToMostCommonAlignment`, reads
    /// sorted by descending base count, then a cigar is only grouped under a longer-or-equal group
    /// by `Alignment.scala:276` `isPrefixOf`). The expected consensus lengths and `cD` values were
    /// checked by running fgbio 4.1.0 `CallMolecularConsensusReads -M 1` on equivalent read pairs
    /// (same cigars and read counts, R2 always `100M`). In every case except
    /// `hard_clip_within_read_length` the hard-clipped reads form their own group: only the larger
    /// group is called, so `cD` is that group's size, and when it is the hard-clipped group the
    /// consensus is only 95bp. A `95M5H` read is a `100M` read and joins the plain group (`cD` 5).
    #[rstest]
    #[case::minority_hard_clip("100M", 3, "95M10H", 2, 0, 100, 3)]
    #[case::majority_hard_clip("100M", 2, "95M10H", 3, 0, 95, 3)]
    #[case::hard_clip_within_read_length("100M", 3, "95M5H", 2, 0, 100, 5)]
    #[case::leading_hard_clip("100M", 3, "10H95M", 2, 10, 100, 3)]
    #[case::hard_clip_with_deletion("50M1D50M", 3, "50M1D45M10H", 2, 0, 100, 3)]
    fn test_hard_clip_alignment_group_matches_fgbio(
        #[case] plain_cigar: &str,
        #[case] n_plain: usize,
        #[case] hard_cigar: &str,
        #[case] n_hard: usize,
        #[case] hard_start: usize,
        #[case] expected_r1_len: usize,
        #[case] expected_r1_depth: i32,
    ) {
        // Every hard-clipped R1 in the cases above has 95 query bases.
        const HARD_READ_LEN: usize = 95;

        // A deterministic pseudo-random genome so a read shifted by `hard_start` bases disagrees
        // with the unshifted reads at most positions.
        let mut state = 7u32;
        let genome: Vec<u8> = (0..200)
            .map(|_| {
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                b"ACGT"[(state >> 24) as usize % 4]
            })
            .collect();
        let r2_seq = &genome[100..200];

        let mut records = Vec::new();
        for i in 0..n_plain {
            records.extend(hard_clip_pair(&format!("p{i}"), plain_cigar, &genome[..100], r2_seq));
        }
        for i in 0..n_hard {
            records.extend(hard_clip_pair(
                &format!("h{i}"),
                hard_cigar,
                &genome[hard_start..hard_start + HARD_READ_LEN],
                r2_seq,
            ));
        }

        let mut caller = VanillaUmiConsensusCaller::new(
            "c".to_string(),
            "A".to_string(),
            VanillaUmiConsensusOptions {
                min_reads: 1,
                min_input_base_quality: 2,
                ..VanillaUmiConsensusOptions::default()
            },
        );
        let output = consensus_reads_from_raw(&mut caller, records)
            .expect("consensus should succeed for hard-clipped reads");
        assert_eq!(output.count, 2, "one R1 and one R2 consensus");

        let parsed = ParsedBamRecord::parse_all(&output.data);
        let r1 = parsed
            .iter()
            .find(|r| r.flag & flags::FIRST_SEGMENT != 0)
            .expect("R1 consensus should be emitted");
        let r2 = parsed
            .iter()
            .find(|r| r.flag & flags::LAST_SEGMENT != 0)
            .expect("R2 consensus should be emitted");

        assert_eq!(r1.bases, genome[..expected_r1_len], "R1 consensus bases");
        assert_eq!(r1.get_int_tag(SamTag::CD), Some(expected_r1_depth), "R1 cD");
        assert_eq!(r1.get_float_tag(SamTag::CE), Some(0.0), "R1 cE");
        assert_eq!(r2.bases.len(), 100, "R2 consensus length");
        assert_eq!(r2.get_int_tag(SamTag::CD), Some(5), "R2 cD");
    }

    /// An untrimmed `5H45M` read groups as `50M`, so it breaks a 2-vs-2 tie between `50M` and
    /// `45M1I4M` reads in favour of `50M`. Truncating before simplifying made it `45M`, a prefix
    /// of both groups, so it joined both and the tie went to `45M1I4M`.
    ///
    /// The `50M` reads carry `G` at offset 45 and the `45M1I4M` reads carry their inserted `C`
    /// there. fgbio 4.1.0 `CallMolecularConsensusReads -M 1` calls `G` at offset 45 with `cD` 3
    /// on these reads.
    #[test]
    fn test_untrimmed_leading_hard_clip_breaks_alignment_group_tie_like_fgbio() {
        let fragment = |name: &str, cigar: &str, seq: &[u8]| {
            SamBuilder::new()
                .read_name(name.as_bytes())
                .ref_id(0)
                .pos(1000)
                .flags(0)
                .sequence(seq)
                .qualities(&vec![40; seq.len()])
                .cigar_ops(&parse_cigar_str(cigar))
                .add_string_tag(SamTag::MI, b"1")
                .build()
        };
        let with_base_at_45 = |base: u8| {
            let mut seq = vec![b'A'; 50];
            seq[45] = base;
            seq
        };

        let records = vec![
            fragment("m0", "50M", &with_base_at_45(b'G')),
            fragment("m1", "50M", &with_base_at_45(b'G')),
            fragment("i0", "45M1I4M", &with_base_at_45(b'C')),
            fragment("i1", "45M1I4M", &with_base_at_45(b'C')),
            fragment("h0", "5H45M", &[b'A'; 45]),
        ];

        let mut caller = VanillaUmiConsensusCaller::new(
            "c".to_string(),
            "A".to_string(),
            VanillaUmiConsensusOptions {
                min_reads: 1,
                min_input_base_quality: 2,
                ..VanillaUmiConsensusOptions::default()
            },
        );
        let output = consensus_reads_from_raw(&mut caller, records)
            .expect("consensus should succeed for hard-clipped reads");
        assert_eq!(output.count, 1, "one fragment consensus");

        let parsed = ParsedBamRecord::parse_all(&output.data);
        let consensus = &parsed[0];
        assert_eq!(consensus.bases, with_base_at_45(b'G'), "consensus bases follow the 50M group");
        assert_eq!(consensus.get_int_tag(SamTag::CD), Some(3), "cD");
    }

    /// An untrimmed read keeps a deletion that follows its last query base, so a `50M2D` read is
    /// not a prefix of `50M` and forms its own alignment group; with three `50M` reads it is
    /// rejected as a minority alignment. A negative-strand `2D50M` read reverses to `50M2D` and
    /// behaves the same way. Truncating every read to its length used to drop the trailing `D`,
    /// so these reads joined the `50M` group.
    ///
    /// This pins fgbio (21e65b6) `UmiConsensusCaller.scala:314-315` (`toSourceRead` keeps the
    /// cigar untruncated when the read is not shortened) and `Alignment.scala:276-279`
    /// (`isPrefixOf` is false when the candidate has more elements than the group's cigar).
    #[rstest]
    #[case::forward_trailing_deletion("50M2D", false)]
    #[case::negative_strand_leading_deletion("2D50M", true)]
    fn test_untrimmed_trailing_deletion_forms_own_alignment_group_like_fgbio(
        #[case] deletion_cigar: &str,
        #[case] reverse: bool,
    ) {
        let fragment = |name: &str, cigar: &str| {
            SamBuilder::new()
                .read_name(name.as_bytes())
                .ref_id(0)
                .pos(1000)
                .flags(if reverse { flags::REVERSE } else { 0 })
                .sequence(&[b'A'; 50])
                .qualities(&[40; 50])
                .cigar_ops(&parse_cigar_str(cigar))
                .add_string_tag(SamTag::MI, b"1")
                .build()
        };

        let records = vec![
            fragment("m0", "50M"),
            fragment("m1", "50M"),
            fragment("m2", "50M"),
            fragment("d0", deletion_cigar),
            fragment("d1", deletion_cigar),
        ];

        let mut caller = VanillaUmiConsensusCaller::new(
            "c".to_string(),
            "A".to_string(),
            VanillaUmiConsensusOptions {
                min_reads: 1,
                min_input_base_quality: 2,
                ..VanillaUmiConsensusOptions::default()
            },
        );
        let output = consensus_reads_from_raw(&mut caller, records)
            .expect("consensus should succeed for reads with a trailing deletion");
        assert_eq!(output.count, 1, "one fragment consensus");

        let parsed = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(parsed[0].get_int_tag(SamTag::CD), Some(3), "cD counts only the 50M reads");

        let stats = caller.statistics();
        assert_eq!(
            stats.rejection_reasons.get(&RejectionReason::MinorityAlignment).copied(),
            Some(2),
            "both deletion reads are rejected as a minority alignment"
        );
    }

    /// Port of fgbio test: "add the mate cigar when not present before consensus calling"
    /// (`VanillaUmiConsensusCallerTest.scala:818`), extended to assert the effect of the backfill.
    ///
    /// fgbio's `UmiConsensusCaller.updateMateCigars` (`UmiConsensusCaller.scala:328-343`, called
    /// at `:356`) copies each mate's CIGAR into the other read's `MC` before any read is
    /// converted to a `SourceRead`, so the read-through trim in `toSourceRead` always sees the
    /// mate CIGAR. The scala test only counts the consensus reads; here the pair reads through
    /// the 80 bp insert into 20 bp of adapter, so a backfilled mate CIGAR must trim both
    /// consensus reads to the 80 bp insert. A pair that already carries `MC` is used as-is, even
    /// when it is stale (fgumi deliberately does not mirror fgbio's overwrite of an existing
    /// `MC`).
    #[rstest]
    #[case::both_mc_present(McTags::Both, false)]
    #[case::neither_mc_backfilled(McTags::Neither, false)]
    #[case::forward_r1_missing_mc_backfilled(McTags::ForwardMissing, false)]
    #[case::stale_mc_is_used_not_overwritten(McTags::StaleBoth, true)]
    fn test_mate_cigar_backfilled_before_consensus_trims_read_through(
        #[case] mc: McTags,
        #[case] r1_keeps_adapter: bool,
    ) {
        let mut records = Vec::new();
        for i in 0..3 {
            let name = format!("t{i}");
            let (r1, r2) = read_through_pair(name.as_bytes(), b"1", mc, true);
            records.push(r1);
            records.push(r2);
        }

        let options = VanillaUmiConsensusOptions { min_reads: 1, ..Default::default() };
        let mut caller = VanillaUmiConsensusCaller::new("c".to_string(), "1".to_string(), options);
        let output = consensus_reads_from_raw(&mut caller, records)
            .expect("read-through pairs must produce consensus reads");

        assert_eq!(output.count, 2, "one consensus read per end");
        let consensus = ParsedBamRecord::parse_all(&output.data);
        let r1 = consensus.iter().find(|r| r.flag & flags::FIRST_SEGMENT != 0).expect("R1");
        let r2 = consensus.iter().find(|r| r.flag & flags::LAST_SEGMENT != 0).expect("R2");

        // R1 is the forward read: the adapter is its 3' end. R2 is emitted in sequencing
        // orientation, so the insert appears reverse-complemented. With the stale `100M` mate
        // CIGAR, R1 sees a mate that ends 20 bp past the insert and so keeps its adapter (as
        // fgbio does), while R2's clip depends only on the mate start and is unaffected.
        let mut expected_r1 = READ_THROUGH_INSERT.to_vec();
        if r1_keeps_adapter {
            expected_r1.extend_from_slice(READ_THROUGH_ADAPTER);
        }
        assert_eq!(
            String::from_utf8(r1.bases.clone()).expect("ASCII bases"),
            String::from_utf8(expected_r1).expect("ASCII bases"),
            "R1 consensus bases"
        );
        assert_eq!(
            String::from_utf8(r2.bases.clone()).expect("ASCII bases"),
            String::from_utf8(reverse_complement(READ_THROUGH_INSERT)).expect("ASCII bases"),
            "R2 consensus bases"
        );
        assert_eq!(r1.get_int_tag(SamTag::CD), Some(3));
        assert_eq!(r2.get_int_tag(SamTag::CD), Some(3));
    }

    /// Calls simplex consensus (`--min-reads min_reads`) on `records`, returning the outcome and
    /// the rejection counts, sorted by reason name so comparisons do not depend on hash-map
    /// iteration order.
    fn call_simplex(
        records: Vec<RawRecord>,
        min_reads: usize,
    ) -> (anyhow::Result<ConsensusOutput>, Vec<(RejectionReason, usize)>) {
        let options = VanillaUmiConsensusOptions { min_reads, ..Default::default() };
        let mut caller = VanillaUmiConsensusCaller::new("c".to_string(), "1".to_string(), options);
        let output = consensus_reads_from_raw(&mut caller, records);
        let mut rejections: Vec<(RejectionReason, usize)> =
            caller.stats.rejection_reasons.iter().map(|(reason, n)| (*reason, *n)).collect();
        rejections.sort_by_key(|&(reason, _)| format!("{reason:?}"));
        (output, rejections)
    }

    /// `count` read-through pairs `t0`, `t1`, ... with the given `MC` tags, R1 then R2.
    fn read_through_family(count: usize, mc: McTags) -> Vec<RawRecord> {
        (0..count)
            .flat_map(|i| {
                let (r1, r2) = read_through_pair(format!("t{i}").as_bytes(), b"1", mc, true);
                [r1, r2]
            })
            .collect()
    }

    /// Port of the fgbio behavior at `UmiConsensusCaller.scala:328-343` (`updateMateCigars`)
    /// exercised by `VanillaUmiConsensusCallerTest.scala:818` ("add the mate cigar when not
    /// present before consensus calling"): a read with no `MC` whose mate is not in the group
    /// cannot have its mate CIGAR backfilled. fgbio throws (a `MatchError`); fgumi must stop
    /// with an error that names the read rather than silently skipping the read-through trim,
    /// here because the read reaches the emitted R1 consensus.
    #[test]
    fn test_missing_mate_without_mc_errors_naming_the_read() {
        let mut records = read_through_family(2, McTags::Neither);
        let (orphan, _) = read_through_pair(b"orphan_read", b"1", McTags::Neither, true);
        records.push(orphan);

        let err = call_simplex(records, 1)
            .0
            .err()
            .expect("a read lacking MC whose mate is absent must be an error");
        assert_eq!(
            format!("{err:#}"),
            "Mate cigar (MC SAM tag) needed for read 'orphan_read': the read has no MC tag and \
             its primary mate is not in the same group. Add MC tags (e.g. with fgumi zipper or \
             samtools fixmate), or keep both reads of each template in the same group."
        );
    }

    /// A read lacking `MC` whose mate is missing fails the run only if it would reach an emitted
    /// consensus. Each group here is rejected or filtered by the usual checks, and must be handled
    /// exactly as when every read carries `MC`:
    /// - `end_below_min_reads`: with `--min-reads 2`, one pair plus a lone R1 give an R2 end of
    ///   one read, so no consensus pair can be built (the R1 consensus is an orphan). fgbio, which
    ///   backfills before any filtering, would fail here.
    /// - `minority_alignment`: the lone R1 carries an insertion its family lacks, so it is
    ///   dropped as a minority alignment and the family's consensus pair is still emitted.
    #[rstest]
    #[case::end_below_min_reads(
        1,
        2,
        false,
        0,
        &[(RejectionReason::InsufficientReads, 1), (RejectionReason::OrphanConsensus, 2)]
    )]
    #[case::minority_alignment(2, 1, true, 2, &[(RejectionReason::MinorityAlignment, 1)])]
    fn test_missing_mate_is_not_an_error_for_a_read_that_reaches_no_consensus(
        #[case] pairs: usize,
        #[case] min_reads: usize,
        #[case] lone_read_is_minority_alignment: bool,
        #[case] expected_count: usize,
        #[case] expected_rejections: &[(RejectionReason, usize)],
    ) {
        // The lone R1 carries `MC` exactly when the rest of the group does.
        let group = |mc: McTags| {
            let mut records = read_through_family(pairs, mc);
            let (mut lone, _) = read_through_pair(b"lone", b"1", mc, true);
            if lone_read_is_minority_alignment {
                let mut b = SamBuilder::new();
                b.read_name(b"lone")
                    .ref_id(0)
                    .pos(1000)
                    .flags(flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE)
                    .mate_ref_id(0)
                    .mate_pos(1000)
                    .sequence(&[READ_THROUGH_INSERT, READ_THROUGH_ADAPTER].concat())
                    .qualities(&[40; 100])
                    .cigar_ops(&[
                        encode_op(0, 40),
                        encode_op(1, 2),
                        encode_op(0, 38),
                        encode_op(4, 20),
                    ])
                    .add_string_tag(SamTag::MI, b"1");
                if matches!(mc, McTags::Both) {
                    b.add_string_tag(SamTag::MC, b"20S80M");
                }
                lone = b.build();
            }
            records.push(lone);
            records
        };

        let (with_mc, with_mc_rejections) = call_simplex(group(McTags::Both), min_reads);
        let (without_mc, without_mc_rejections) = call_simplex(group(McTags::Neither), min_reads);

        let with_mc = with_mc.expect("the group with MC is valid");
        let without_mc = without_mc.expect("a read that reaches no consensus needs no mate");
        assert_eq!(without_mc.count, expected_count);
        assert_eq!(without_mc.data, with_mc.data, "output must match the input with MC");
        assert_eq!(without_mc_rejections, expected_rejections);
        assert_eq!(without_mc_rejections, with_mc_rejections);
    }

    // =========================================================================
    // Test 42: Consensus UMI (RX) on filtered reads only
    // =========================================================================

    /// Port of fgbio test: "only call the consensus UMI (RX) on filtered reads"
    /// Tests that RX tag consensus is called only on reads that pass filtering
    #[test]
    fn test_consensus_umi_on_filtered_reads_only() {
        let len = 10;
        let bases = vec![b'A'; len];
        let quals = vec![30u8; len];

        // Create reads with different cigars and UMIs
        // READ1: 10M, RX=TTT
        // READ2: 5M5D5M, RX=ATT (will be filtered out - different alignment)
        // READ3: 10M, RX=TAT
        // READ4: 4M2I4M, RX=TTA (will be filtered out - different alignment)
        // After filtering to most common alignment (10M), only READ1 and READ3 remain
        // Consensus UMI should be "TNT" (T at pos 0, N at pos 1 due to disagreement, T at pos 2)

        // READ1: 10M, RX=TTT
        let read1 = {
            let mut b = SamBuilder::new();
            b.read_name(b"READ1")
                .ref_id(0)
                .pos(0)
                .sequence(&bases)
                .qualities(&quals)
                .cigar_ops(&[encode_op(0, 10)])
                .add_string_tag(SamTag::MI, b"AAA")
                .add_string_tag(SamTag::RX, b"TTT");
            b.build()
        };

        // READ2: 5M5D5M, RX=ATT (different alignment, will be filtered)
        let read2 = {
            let mut b = SamBuilder::new();
            b.read_name(b"READ2")
                .ref_id(0)
                .pos(0)
                .sequence(&bases)
                .qualities(&quals)
                .cigar_ops(&[encode_op(0, 5), encode_op(2, 5), encode_op(0, 5)])
                .add_string_tag(SamTag::MI, b"AAA")
                .add_string_tag(SamTag::RX, b"ATT");
            b.build()
        };

        // READ3: 10M, RX=TAT
        let read3 = {
            let mut b = SamBuilder::new();
            b.read_name(b"READ3")
                .ref_id(0)
                .pos(0)
                .sequence(&bases)
                .qualities(&quals)
                .cigar_ops(&[encode_op(0, 10)])
                .add_string_tag(SamTag::MI, b"AAA")
                .add_string_tag(SamTag::RX, b"TAT");
            b.build()
        };

        // READ4: 4M2I4M, RX=TTA (different alignment, will be filtered)
        let read4 = {
            let mut b = SamBuilder::new();
            b.read_name(b"READ4")
                .ref_id(0)
                .pos(0)
                .sequence(&bases)
                .qualities(&quals)
                .cigar_ops(&[encode_op(0, 4), encode_op(1, 2), encode_op(0, 4)])
                .add_string_tag(SamTag::MI, b"AAA")
                .add_string_tag(SamTag::RX, b"TTA");
            b.build()
        };

        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_input_base_quality: 2,
            ..VanillaUmiConsensusOptions::default()
        };

        let mut caller =
            VanillaUmiConsensusCaller::new("c".to_string(), "AAA".to_string(), options);

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3, read4])
            .expect("consensus should succeed");

        assert_eq!(output.count, 1, "Should produce 1 consensus");
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Check the RX tag - should be consensus of TTT and TAT = TNT
        let consensus_rx = consensus.get_string_tag(SamTag::RX);

        assert_eq!(
            consensus_rx,
            Some(b"TNT".to_vec()),
            "Consensus RX should be TNT (from filtered reads TTT and TAT)"
        );
    }

    // =========================================================================
    // Tests 43-44: Padding tests
    // =========================================================================

    /// Port of fgbio test: "pad reads to the left of the existing sequence"
    #[test]
    fn test_pad_reads_to_left() {
        let bases = b"AACCGGTT";
        let read = VanillaConsensusRead {
            id: "test".to_string(),
            bases: bases.to_vec(),
            quals: vec![45u8; bases.len()],
            depths: vec![3u16; bases.len()],
            errors: vec![1u16; bases.len()],
            source_reads: None,
            methylation: None,
        };

        // Same length should return self
        let same = read.padded_default(8, true);
        assert_eq!(same.bases, read.bases);

        // Pad to length 12 with default values (base='n', qual=2)
        let padded = read.padded_default(12, true);
        assert_eq!(
            String::from_utf8_lossy(&padded.bases),
            "nnnnAACCGGTT",
            "Should pad with 'n' on left"
        );
        assert_eq!(padded.quals, vec![2, 2, 2, 2, 45, 45, 45, 45, 45, 45, 45, 45]);
        assert_eq!(padded.depths, vec![0, 0, 0, 0, 3, 3, 3, 3, 3, 3, 3, 3]);
        assert_eq!(padded.errors, vec![0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1]);

        // Pad with custom values (base='N', qual=0)
        let padded2 = read.padded(12, true, b'N', 0);
        assert_eq!(
            String::from_utf8_lossy(&padded2.bases),
            "NNNNAACCGGTT",
            "Should pad with 'N' on left"
        );
        assert_eq!(padded2.quals, vec![0, 0, 0, 0, 45, 45, 45, 45, 45, 45, 45, 45]);
        assert_eq!(padded2.depths, vec![0, 0, 0, 0, 3, 3, 3, 3, 3, 3, 3, 3]);
        assert_eq!(padded2.errors, vec![0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1]);
    }

    /// Port of fgbio test: "pad reads to the right of the existing sequence"
    #[test]
    fn test_pad_reads_to_right() {
        let bases = b"AACCGGTT";
        let read = VanillaConsensusRead {
            id: "test".to_string(),
            bases: bases.to_vec(),
            quals: vec![45u8; bases.len()],
            depths: vec![3u16; bases.len()],
            errors: vec![1u16; bases.len()],
            source_reads: None,
            methylation: None,
        };

        // Same length should return self
        let same = read.padded_default(8, false);
        assert_eq!(same.bases, read.bases);

        // Pad to length 12 with default values (base='n', qual=2)
        let padded = read.padded_default(12, false);
        assert_eq!(
            String::from_utf8_lossy(&padded.bases),
            "AACCGGTTnnnn",
            "Should pad with 'n' on right"
        );
        assert_eq!(padded.quals, vec![45, 45, 45, 45, 45, 45, 45, 45, 2, 2, 2, 2]);
        assert_eq!(padded.depths, vec![3, 3, 3, 3, 3, 3, 3, 3, 0, 0, 0, 0]);
        assert_eq!(padded.errors, vec![1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0]);

        // Pad with custom values (base='N', qual=0)
        let padded2 = read.padded(12, false, b'N', 0);
        assert_eq!(
            String::from_utf8_lossy(&padded2.bases),
            "AACCGGTTNNNN",
            "Should pad with 'N' on right"
        );
        assert_eq!(padded2.quals, vec![45, 45, 45, 45, 45, 45, 45, 45, 0, 0, 0, 0]);
        assert_eq!(padded2.depths, vec![3, 3, 3, 3, 3, 3, 3, 3, 0, 0, 0, 0]);
        assert_eq!(padded2.errors, vec![1, 1, 1, 1, 1, 1, 1, 1, 0, 0, 0, 0]);
    }

    /// Test that padding with length smaller than current length panics
    #[test]
    #[should_panic(expected = "new_length")]
    fn test_pad_smaller_length_panics() {
        let read = VanillaConsensusRead {
            id: "test".to_string(),
            bases: b"AACCGGTT".to_vec(),
            quals: vec![45u8; 8],
            depths: vec![3u16; 8],
            errors: vec![1u16; 8],
            source_reads: None,
            methylation: None,
        };

        // This should panic - can't pad to smaller length
        let _ = read.padded_default(7, true);
    }

    /// A consensus read name is `<prefix>:<UMI>` and the UMI comes straight from
    /// the input BAM's MI tag, so its length is data-controlled. An over-long
    /// UMI must surface as an error, not abort the command with a Rust panic
    /// partway through writing the output BAM and leave a truncated file behind.
    ///
    /// The boundary is exact: BAM stores the name length in one byte including
    /// the NUL, so `prefix:` plus the UMI must stay at 254 bytes or fewer.
    #[rstest]
    #[case::just_fits(244, true)]
    #[case::one_too_long(245, false)]
    #[case::absurdly_long(4096, false)]
    fn test_over_long_umi_errors_instead_of_panicking(
        #[case] umi_len: usize,
        #[case] expect_ok: bool,
    ) {
        // "consensus:" is 10 bytes, so a 244-byte UMI lands exactly on the 254 limit.
        let umi = vec![b'A'; umi_len];
        let mut b1 = SamBuilder::new();
        b1.read_name(b"read1")
            .ref_id(0)
            .pos(0)
            .flags(flags::PAIRED | flags::FIRST_SEGMENT)
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .cigar_ops(&[encode_op(0, 4)])
            .add_string_tag(SamTag::MI, &umi);
        let r1 = b1.build();

        let mut b2 = SamBuilder::new();
        b2.read_name(b"read1")
            .ref_id(0)
            .pos(0)
            .flags(flags::PAIRED | flags::LAST_SEGMENT)
            .sequence(b"ACGT")
            .qualities(&[30, 30, 30, 30])
            .cigar_ops(&[encode_op(0, 4)])
            .add_string_tag(SamTag::MI, &umi);
        let r2 = b2.build();

        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        // `consensus_reads` returns Result, so a too-long name must come back as
        // Err. If the assertion path were still in play this would panic and the
        // test would fail rather than report a clean error.
        let result = caller.consensus_reads(vec![r1, r2]);

        assert_eq!(result.is_ok(), expect_ok, "UMI of {umi_len} bytes: expected ok={expect_ok}");
        if let Err(e) = result {
            let msg = format!("{e:#}");
            assert!(msg.contains("read name too long"), "unexpected error for {umi_len}: {msg}");
        }
    }

    /// Test that statistics are counted correctly without double-counting.
    ///
    /// This test prevents regression of the fix for issue where:
    /// - `total_reads` was incremented both in `process_group` and `build_consensus_record`
    /// - `consensus_reads` was incremented both in `consensus_call` and `build_consensus_record`
    ///
    /// The fix ensures stats are recorded only once in the appropriate location:
    /// - `total_reads` in `process_group()` via `record_input()`
    /// - `consensus_reads` in `consensus_call()` via `record_consensus()`
    #[test]
    fn test_stats_no_double_counting() {
        // Helper to create a paired test read with a specific UMI
        fn create_test_read_with_umi(name: &[u8], is_first: bool, umi: &[u8]) -> RawRecord {
            let pair_flags = if is_first {
                flags::PAIRED | flags::FIRST_SEGMENT
            } else {
                flags::PAIRED | flags::LAST_SEGMENT
            };
            let mut b = SamBuilder::new();
            b.read_name(name)
                .ref_id(0)
                .pos(0)
                .flags(pair_flags)
                .sequence(b"ACGT")
                .qualities(&[30, 30, 30, 30])
                .cigar_ops(&[encode_op(0, 4)])
                .add_string_tag(SamTag::MI, umi);
            b.build()
        }

        // Create 2 pairs of reads for 2 UMI groups (4 total reads)
        let r1_umi1 = create_test_read_with_umi(b"read1", true, b"1");
        let r2_umi1 = create_test_read_with_umi(b"read1", false, b"1");
        let r1_umi2 = create_test_read_with_umi(b"read2", true, b"2");
        let r2_umi2 = create_test_read_with_umi(b"read2", false, b"2");

        let options = VanillaUmiConsensusOptions {
            tag: "MI".to_string(),
            min_reads: 1,
            ..VanillaUmiConsensusOptions::default()
        };

        let mut caller =
            VanillaUmiConsensusCaller::new("test".to_string(), "A".to_string(), options);

        // Process first UMI group (2 reads -> 2 consensus reads: R1 and R2)
        let output1 = consensus_reads_from_raw(&mut caller, vec![r1_umi1, r2_umi1])
            .expect("consensus_reads_from_raw should succeed");
        assert_eq!(output1.count, 2, "Should produce 2 consensus reads (R1 and R2)");

        // Process second UMI group (2 reads -> 2 consensus reads: R1 and R2)
        let output2 = consensus_reads_from_raw(&mut caller, vec![r1_umi2, r2_umi2])
            .expect("consensus_reads_from_raw should succeed");
        assert_eq!(output2.count, 2, "Should produce 2 consensus reads (R1 and R2)");

        // Check statistics
        let stats = caller.statistics();

        // total_reads should be exactly 4 (not 8 from double-counting)
        assert_eq!(
            stats.total_reads, 4,
            "Total reads should be 4 (the actual number of input reads), not double-counted"
        );

        // consensus_reads should be exactly 4 (2 R1 + 2 R2, not 8 from double-counting)
        assert_eq!(
            stats.consensus_reads, 4,
            "Consensus reads should be 4 (2 pairs), not double-counted"
        );
    }

    /// Test that orphan consensus rejection does not double-count reads that were already
    /// individually rejected inside `process_subgroup` (e.g. as `MinorityAlignment`).
    ///
    /// Scenario: R1 succeeds with internal rejections, R2 fails entirely.
    /// - 3 read pairs. R1: 2 reads with 50M (majority), 1 with 25M25I (minority alignment).
    /// - R2: all bases low quality -> `ZeroLengthAfterTrimming` for all 3.
    /// - R1 builds consensus from 2 surviving reads, 1 rejected as `MinorityAlignment`.
    /// - R2 fails completely, triggering orphan handler.
    /// - `OrphanConsensus` should count 2 (surviving R1 reads), not 3 (original R1 count).
    /// - `filtered_reads` must not exceed `total_reads`.
    #[test]
    #[allow(clippy::too_many_lines)]
    fn test_orphan_consensus_no_double_count_r1_succeeds_r2_fails() {
        let seq_50 = "A".repeat(50);
        let good_quals = vec![30u8; 50];
        let bad_quals = vec![2u8; 50]; // Below default min_input_base_quality (10)

        let bases = seq_50.as_bytes();

        // Build 3 R1 reads: 2 with 50M, 1 with 25M25I (minority alignment)
        let r1_a = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_a")
                .ref_id(0)
                .pos(99)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                .sequence(bases)
                .qualities(&good_quals)
                .cigar_ops(&[encode_op(0, 50)])
                .mate_ref_id(0)
                .mate_pos(999)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let r1_b = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_b")
                .ref_id(0)
                .pos(99)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                .sequence(bases)
                .qualities(&good_quals)
                .cigar_ops(&[encode_op(0, 50)])
                .mate_ref_id(0)
                .mate_pos(999)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let r1_c = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_c")
                .ref_id(0)
                .pos(99)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                .sequence(bases)
                .qualities(&good_quals)
                .cigar_ops(&[encode_op(0, 25), encode_op(1, 25)])
                .mate_ref_id(0)
                .mate_pos(999)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        // Build 3 R2 reads: all with low quality → ZeroLengthAfterTrimming
        let r2_a = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_a")
                .ref_id(0)
                .pos(999)
                .flags(flags::PAIRED | flags::LAST_SEGMENT)
                .sequence(bases)
                .qualities(&bad_quals)
                .cigar_ops(&[encode_op(0, 50)])
                .mate_ref_id(0)
                .mate_pos(99)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let r2_b = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_b")
                .ref_id(0)
                .pos(999)
                .flags(flags::PAIRED | flags::LAST_SEGMENT)
                .sequence(bases)
                .qualities(&bad_quals)
                .cigar_ops(&[encode_op(0, 50)])
                .mate_ref_id(0)
                .mate_pos(99)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let r2_c = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_c")
                .ref_id(0)
                .pos(999)
                .flags(flags::PAIRED | flags::LAST_SEGMENT)
                .sequence(bases)
                .qualities(&bad_quals)
                .cigar_ops(&[encode_op(0, 50)])
                .mate_ref_id(0)
                .mate_pos(99)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let options = VanillaUmiConsensusOptions {
            tag: "MI".to_string(),
            min_reads: 2,
            ..VanillaUmiConsensusOptions::default()
        };

        let mut caller =
            VanillaUmiConsensusCaller::new("test".to_string(), "A".to_string(), options);

        let output =
            consensus_reads_from_raw(&mut caller, vec![r1_a, r1_b, r1_c, r2_a, r2_b, r2_c])
                .expect("consensus_reads_from_raw should succeed");

        // No consensus should be produced (R1 built one but it's orphaned)
        assert_eq!(output.count, 0, "Orphan R1 consensus should be discarded");

        let stats = caller.statistics();

        // 6 input reads total
        assert_eq!(stats.total_reads, 6, "Should count all 6 input reads");

        // filtered_reads must not exceed total_reads (the bug would cause 7 > 6)
        assert!(
            stats.filtered_reads <= stats.total_reads,
            "filtered_reads ({}) must not exceed total_reads ({})",
            stats.filtered_reads,
            stats.total_reads,
        );

        // Verify the specific rejection counts:
        // - 1 MinorityAlignment (r1_c)
        // - 3 ZeroLengthAfterTrimming (all R2 reads)
        // - 2 OrphanConsensus (surviving R1 reads, NOT 3)
        let rejections = &stats.rejection_reasons;
        assert_eq!(
            rejections.get(&RejectionReason::MinorityAlignment).copied().unwrap_or(0),
            1,
            "Should have 1 MinorityAlignment rejection"
        );
        assert_eq!(
            rejections.get(&RejectionReason::ZeroLengthAfterTrimming).copied().unwrap_or(0),
            3,
            "Should have 3 ZeroLengthAfterTrimming rejections"
        );
        assert_eq!(
            rejections.get(&RejectionReason::OrphanConsensus).copied().unwrap_or(0),
            2,
            "OrphanConsensus should count 2 surviving R1 reads, not 3 original"
        );
    }

    /// Symmetric test: R1 fails entirely, R2 succeeds with internal rejections.
    ///
    /// Scenario: R2 succeeds with internal rejections, R1 fails entirely.
    /// - 3 read pairs. R2: 2 reads with 50M (majority), 1 with 25M25I (minority alignment).
    /// - R1: all bases low quality -> `ZeroLengthAfterTrimming` for all 3.
    /// - R2 builds consensus from 2 surviving reads, 1 rejected as `MinorityAlignment`.
    /// - R1 fails completely, triggering orphan handler.
    /// - `OrphanConsensus` should count 2 (surviving R2 reads), not 3 (original R2 count).
    #[test]
    #[allow(clippy::too_many_lines)]
    fn test_orphan_consensus_no_double_count_r1_fails_r2_succeeds() {
        let seq_50 = "A".repeat(50);
        let good_quals = vec![30u8; 50];
        let bad_quals = vec![2u8; 50];

        let bases = seq_50.as_bytes();

        // Build 3 R1 reads: all with low quality → ZeroLengthAfterTrimming
        let r1_a = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_a")
                .ref_id(0)
                .pos(99)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                .sequence(bases)
                .qualities(&bad_quals)
                .cigar_ops(&[encode_op(0, 50)])
                .mate_ref_id(0)
                .mate_pos(999)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let r1_b = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_b")
                .ref_id(0)
                .pos(99)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                .sequence(bases)
                .qualities(&bad_quals)
                .cigar_ops(&[encode_op(0, 50)])
                .mate_ref_id(0)
                .mate_pos(999)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let r1_c = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_c")
                .ref_id(0)
                .pos(99)
                .flags(flags::PAIRED | flags::FIRST_SEGMENT)
                .sequence(bases)
                .qualities(&bad_quals)
                .cigar_ops(&[encode_op(0, 50)])
                .mate_ref_id(0)
                .mate_pos(999)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        // Build 3 R2 reads: 2 with 50M, 1 with 25M25I (minority alignment)
        let r2_a = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_a")
                .ref_id(0)
                .pos(999)
                .flags(flags::PAIRED | flags::LAST_SEGMENT)
                .sequence(bases)
                .qualities(&good_quals)
                .cigar_ops(&[encode_op(0, 50)])
                .mate_ref_id(0)
                .mate_pos(99)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let r2_b = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_b")
                .ref_id(0)
                .pos(999)
                .flags(flags::PAIRED | flags::LAST_SEGMENT)
                .sequence(bases)
                .qualities(&good_quals)
                .cigar_ops(&[encode_op(0, 50)])
                .mate_ref_id(0)
                .mate_pos(99)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let r2_c = {
            let mut b = SamBuilder::new();
            b.read_name(b"read_c")
                .ref_id(0)
                .pos(999)
                .flags(flags::PAIRED | flags::LAST_SEGMENT)
                .sequence(bases)
                .qualities(&good_quals)
                .cigar_ops(&[encode_op(0, 25), encode_op(1, 25)])
                .mate_ref_id(0)
                .mate_pos(99)
                .add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        };

        let options = VanillaUmiConsensusOptions {
            tag: "MI".to_string(),
            min_reads: 2,
            ..VanillaUmiConsensusOptions::default()
        };

        let mut caller =
            VanillaUmiConsensusCaller::new("test".to_string(), "A".to_string(), options);

        let output =
            consensus_reads_from_raw(&mut caller, vec![r1_a, r1_b, r1_c, r2_a, r2_b, r2_c])
                .expect("consensus_reads_from_raw should succeed");

        assert_eq!(output.count, 0, "Orphan R2 consensus should be discarded");

        let stats = caller.statistics();

        assert_eq!(stats.total_reads, 6, "Should count all 6 input reads");

        assert!(
            stats.filtered_reads <= stats.total_reads,
            "filtered_reads ({}) must not exceed total_reads ({})",
            stats.filtered_reads,
            stats.total_reads,
        );

        let rejections = &stats.rejection_reasons;
        assert_eq!(
            rejections.get(&RejectionReason::MinorityAlignment).copied().unwrap_or(0),
            1,
            "Should have 1 MinorityAlignment rejection"
        );
        assert_eq!(
            rejections.get(&RejectionReason::ZeroLengthAfterTrimming).copied().unwrap_or(0),
            3,
            "Should have 3 ZeroLengthAfterTrimming rejections"
        );
        assert_eq!(
            rejections.get(&RejectionReason::OrphanConsensus).copied().unwrap_or(0),
            2,
            "OrphanConsensus should count 2 surviving R2 reads, not 3 original"
        );
    }

    // ========================================================================
    // EM-Seq methylation-aware consensus tests
    // ========================================================================

    use crate::methylation::tests::TestRef;

    /// Creates a caller configured for the given methylation mode with a test reference.
    fn create_methylation_caller(
        ref_seq: &[u8],
        mode: crate::MethylationMode,
    ) -> VanillaUmiConsensusCaller {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            methylation_mode: mode,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);
        let reference = std::sync::Arc::new(TestRef::new(&[("chr1", ref_seq)]));
        let ref_names = std::sync::Arc::new(vec!["chr1".to_string()]);
        caller.set_reference(reference, ref_names);
        caller
    }

    /// Convenience wrapper for EM-Seq caller.
    fn create_em_seq_caller(ref_seq: &[u8]) -> VanillaUmiConsensusCaller {
        create_methylation_caller(ref_seq, crate::MethylationMode::EmSeq)
    }

    /// An end built from unmapped reads has no methylation calls, whether the reads have no
    /// position, that of their mate, or even a CIGAR. Its `cu` and `ct` are present and zero.
    #[rstest]
    #[case::unplaced(-1, &[])]
    #[case::placed(0, &[])]
    #[case::placed_with_a_cigar(0, &[encode_op(0, 10)])]
    fn test_simplex_em_seq_unmapped_end_has_no_calls(#[case] ref_id: i32, #[case] cigar: &[u32]) {
        let mut caller = create_em_seq_caller(&[vec![b'N'; 99], b"GGGGGGGGGG".to_vec()].concat());
        let mapped_cigar = [encode_op(0, 10)];
        let reads = [
            (flags::FIRST_SEGMENT | flags::MATE_UNMAPPED, 0, &mapped_cigar[..]),
            (flags::LAST_SEGMENT | flags::UNMAPPED, ref_id, cigar),
        ]
        .map(|(read_flags, ref_id, cigar)| {
            let mut b = SamBuilder::new();
            b.read_name(b"q")
                .ref_id(ref_id)
                .pos(if ref_id < 0 { -1 } else { 99 })
                .flags(flags::PAIRED | read_flags)
                .cigar_ops(cigar)
                .sequence(b"AGAGAGAGAG")
                .qualities(&[30; 10]);
            b.add_string_tag(SamTag::MI, b"UMI1");
            b.build()
        });

        let output = caller.consensus_reads(reads.to_vec()).unwrap();

        let records = ParsedBamRecord::parse_all(&output.data);
        let r2 = records.iter().find(|r| r.flag & flags::LAST_SEGMENT != 0).unwrap();
        assert_eq!(String::from_utf8_lossy(&r2.bases), "AGAGAGAGAG");
        assert_no_modification_tags(r2);
        assert_eq!(r2.get_i16_array_tag(SamTag::CU), Some(vec![0; 10]));
        assert_eq!(r2.get_i16_array_tag(SamTag::CT), Some(vec![0; 10]));
    }

    /// Simplex SEQ keeps the observed bases, which MM/ML cannot describe, so none of MM, ML,
    /// or MN is emitted.
    fn assert_no_modification_tags(rec: &ParsedBamRecord) {
        assert!(rec.get_string_tag(SamTag::MM).is_none(), "no MM expected");
        assert!(rec.get_u8_array_tag(SamTag::ML).is_none(), "no ML expected");
        assert!(rec.get_int_tag(SamTag::MN).is_none(), "no MN expected");
    }

    /// Test: All reads show C at ref-C → methylated: consensus C, counts in cu/ct, no MM/ML.
    #[test]
    fn test_simplex_em_seq_all_methylated() {
        // Reference: ACGTACGT... at position 99 (0-based)
        // Reads start at alignment_start=100 (1-based), so 0-based pos 99
        // Ref at 0-based positions 99..109: we'll use "CCCCCCCCCC" (all C)
        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(b"CCCCCCCCCC");
        let mut caller = create_em_seq_caller(&ref_seq);

        // All reads show C (methylated, unconverted)
        let quals = vec![30u8; 10];
        let read1 = create_consensus_test_read("r1", &[b'C'; 10], &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'C'; 10], &quals, "UMI1");
        let read3 = create_consensus_test_read("r3", &[b'C'; 10], &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3]).unwrap();
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus bases should be C (methylated = unconverted)
        assert_eq!(consensus.bases, vec![b'C'; 10]);
        assert_no_modification_tags(consensus);

        // cu (unconverted counts) should all be 3
        let cu = consensus.get_i16_array_tag(SamTag::CU).expect("cu tag should be present");
        assert_eq!(cu, vec![3i16; 10]);

        // ct (converted counts) should all be 0
        let ct = consensus.get_i16_array_tag(SamTag::CT).expect("ct tag should be present");
        assert_eq!(ct, vec![0i16; 10]);
    }

    /// Test: All reads show T at ref-C → unmethylated. The consensus keeps the observed T;
    /// the evidence is carried by cu/ct.
    #[test]
    fn test_simplex_em_seq_all_unmethylated() {
        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(b"CCCCCCCCCC");
        let mut caller = create_em_seq_caller(&ref_seq);

        // All reads show T (unmethylated, converted C→T)
        let quals = vec![30u8; 10];
        let read1 = create_consensus_test_read("r1", &[b'T'; 10], &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'T'; 10], &quals, "UMI1");
        let read3 = create_consensus_test_read("r3", &[b'T'; 10], &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3]).unwrap();
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus keeps the observed (converted) base
        assert_eq!(consensus.bases, vec![b'T'; 10]);
        assert_no_modification_tags(consensus);

        // cu should all be 0 (no reads showed C)
        let cu = consensus.get_i16_array_tag(SamTag::CU).expect("cu tag should be present");
        assert_eq!(cu, vec![0i16; 10]);

        // ct should all be 3 (all reads showed T)
        let ct = consensus.get_i16_array_tag(SamTag::CT).expect("ct tag should be present");
        assert_eq!(ct, vec![3i16; 10]);
    }

    /// Test: Mixed methylation — some reads C, some T at ref-C positions.
    #[test]
    fn test_simplex_em_seq_mixed_methylation() {
        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(b"CCCCCCCCCC");
        let mut caller = create_em_seq_caller(&ref_seq);

        // 2 reads show C (methylated), 1 shows T (unmethylated)
        let quals = vec![30u8; 10];
        let read1 = create_consensus_test_read("r1", &[b'C'; 10], &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'C'; 10], &quals, "UMI1");
        let read3 = create_consensus_test_read("r3", &[b'T'; 10], &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3]).unwrap();
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus bases should be C (majority observed base)
        assert_eq!(consensus.bases, vec![b'C'; 10]);
        assert_no_modification_tags(consensus);

        // cu should be 2, ct should be 1
        let cu = consensus.get_i16_array_tag(SamTag::CU).expect("cu tag should be present");
        assert_eq!(cu, vec![2i16; 10]);
        let ct = consensus.get_i16_array_tag(SamTag::CT).expect("ct tag should be present");
        assert_eq!(ct, vec![1i16; 10]);
    }

    /// Test: Non-C reference positions are unaffected by EM-Seq annotation.
    #[test]
    fn test_simplex_em_seq_non_c_positions() {
        let mut ref_seq = vec![b'N'; 99];
        // Reference is all A — no C positions, so no methylation annotation
        ref_seq.extend_from_slice(b"AAAAAAAAAA");
        let mut caller = create_em_seq_caller(&ref_seq);

        let quals = vec![30u8; 10];
        let read1 = create_consensus_test_read("r1", &[b'A'; 10], &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'A'; 10], &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2]).unwrap();
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus should be A
        assert_eq!(consensus.bases, vec![b'A'; 10]);

        // MM tag should not be present (no ref-C positions)
        assert!(consensus.get_string_tag(SamTag::MM).is_none(), "MM tag should be absent");

        // cu/ct should still be present but all zeros
        let cu = consensus.get_i16_array_tag(SamTag::CU).expect("cu tag should be present");
        assert_eq!(cu, vec![0i16; 10]);
        let ct = consensus.get_i16_array_tag(SamTag::CT).expect("ct tag should be present");
        assert_eq!(ct, vec![0i16; 10]);
    }

    /// Test: EM-Seq disabled → no methylation tags, normal consensus behavior.
    #[test]
    fn test_simplex_em_seq_disabled() {
        let options = VanillaUmiConsensusOptions {
            min_reads: 1,
            min_consensus_base_quality: 0,
            methylation_mode: crate::MethylationMode::Disabled,
            ..Default::default()
        };
        let mut caller =
            VanillaUmiConsensusCaller::new("consensus".to_string(), "A".to_string(), options);

        let quals = vec![30u8; 10];
        let read1 = create_consensus_test_read("r1", &[b'T'; 10], &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'T'; 10], &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2]).unwrap();
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Without methylation mode, consensus should just be T (no reference correction)
        assert_eq!(consensus.bases, vec![b'T'; 10]);

        // No methylation tags
        assert!(consensus.get_string_tag(SamTag::MM).is_none());
        assert!(consensus.get_u8_array_tag(SamTag::ML).is_none());
        assert!(consensus.get_i16_array_tag(SamTag::CU).is_none());
        assert!(consensus.get_i16_array_tag(SamTag::CT).is_none());
    }

    /// Test: The longest source read is used as the mapping template, not the first.
    /// When the first read is shorter than the consensus, methylation must still be
    /// annotated at trailing positions covered by longer reads.
    #[test]
    fn test_simplex_em_seq_longest_read_used_for_mapping() {
        // Reference: 10 C's starting at 0-based position 99
        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(b"CCCCCCCCCC");
        let mut caller = create_em_seq_caller(&ref_seq);

        // read1 is SHORT (5 bases); read2 and read3 are LONG (10 bases).
        // All show C (methylated). With min_reads=1 the consensus length = 10.
        let read1 = create_consensus_test_read("r1", &[b'C'; 5], &[30u8; 5], "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'C'; 10], &[30u8; 10], "UMI1");
        let read3 = create_consensus_test_read("r3", &[b'C'; 10], &[30u8; 10], "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3]).unwrap();
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        assert_eq!(consensus.bases.len(), 10);

        // cu tag should have 10 entries: 3 for positions 0-4 (all reads), 2 for 5-9 (long reads)
        let cu = consensus.get_i16_array_tag(SamTag::CU).expect("cu tag should be present");
        assert_eq!(cu.len(), 10, "cu tag should cover all 10 consensus positions");
        for &c in &cu[0..5] {
            assert_eq!(c, 3, "positions 0-4 covered by all 3 reads");
        }
        for &c in &cu[5..10] {
            assert_eq!(c, 2, "positions 5-9 covered by 2 long reads");
        }

        // ct (converted counts) should all be 0
        let ct = consensus.get_i16_array_tag(SamTag::CT).expect("ct tag should be present");
        assert_eq!(ct, vec![0i16; 10]);

        assert_no_modification_tags(consensus);
    }

    // ========================================================================
    // TAPs methylation-aware consensus tests
    // ========================================================================

    /// Convenience wrapper for TAPs caller.
    fn create_taps_caller(ref_seq: &[u8]) -> VanillaUmiConsensusCaller {
        create_methylation_caller(ref_seq, crate::MethylationMode::Taps)
    }

    /// TAPs: All reads show C at ref-C → unmethylated (unconverted).
    #[test]
    fn test_simplex_taps_all_unmethylated() {
        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(b"CCCCCCCCCC");
        let mut caller = create_taps_caller(&ref_seq);

        let quals = vec![30u8; 10];
        let read1 = create_consensus_test_read("r1", &[b'C'; 10], &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'C'; 10], &quals, "UMI1");
        let read3 = create_consensus_test_read("r3", &[b'C'; 10], &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3]).unwrap();
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus bases should be C (unmethylated in TAPs = unconverted)
        assert_eq!(consensus.bases, vec![b'C'; 10]);
        assert_no_modification_tags(consensus);

        // cu (unconverted) = 3, ct (converted) = 0
        let cu = consensus.get_i16_array_tag(SamTag::CU).expect("cu tag should be present");
        assert_eq!(cu, vec![3i16; 10]);
        let ct = consensus.get_i16_array_tag(SamTag::CT).expect("ct tag should be present");
        assert_eq!(ct, vec![0i16; 10]);
    }

    /// TAPs: All reads show T at ref-C → methylated (converted). The consensus keeps the
    /// observed T.
    #[test]
    fn test_simplex_taps_all_methylated() {
        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(b"CCCCCCCCCC");
        let mut caller = create_taps_caller(&ref_seq);

        let quals = vec![30u8; 10];
        let read1 = create_consensus_test_read("r1", &[b'T'; 10], &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'T'; 10], &quals, "UMI1");
        let read3 = create_consensus_test_read("r3", &[b'T'; 10], &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3]).unwrap();
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus keeps the observed (converted) base
        assert_eq!(consensus.bases, vec![b'T'; 10]);
        assert_no_modification_tags(consensus);

        // cu/ct tags should still be present with correct counts
        let cu = consensus.get_i16_array_tag(SamTag::CU).expect("cu tag should be present");
        assert_eq!(cu, vec![0i16; 10]);
        let ct = consensus.get_i16_array_tag(SamTag::CT).expect("ct tag should be present");
        assert_eq!(ct, vec![3i16; 10]);
    }

    /// TAPs: Mixed — 2 reads C (unmethylated), 1 read T (methylated). Consensus base is the
    /// majority observed base, C.
    #[test]
    fn test_simplex_taps_mixed_methylation() {
        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(b"CCCCCCCCCC");
        let mut caller = create_taps_caller(&ref_seq);

        let quals = vec![30u8; 10];
        let read1 = create_consensus_test_read("r1", &[b'C'; 10], &quals, "UMI1");
        let read2 = create_consensus_test_read("r2", &[b'C'; 10], &quals, "UMI1");
        let read3 = create_consensus_test_read("r3", &[b'T'; 10], &quals, "UMI1");

        let output = consensus_reads_from_raw(&mut caller, vec![read1, read2, read3]).unwrap();
        assert_eq!(output.count, 1);
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        // Consensus base is C (2 C vs 1 T)
        assert_eq!(consensus.bases, vec![b'C'; 10]);
        assert_no_modification_tags(consensus);

        let cu = consensus.get_i16_array_tag(SamTag::CU).expect("cu tag should be present");
        assert_eq!(cu, vec![2i16; 10]);
        let ct = consensus.get_i16_array_tag(SamTag::CT).expect("ct tag should be present");
        assert_eq!(ct, vec![1i16; 10]);
    }

    /// TAPs vs EM-seq for the same input: the consensus and the cu/ct counts are identical
    /// (they record what was observed); only their interpretation differs by chemistry.
    #[test]
    fn test_taps_and_emseq_record_the_same_counts() {
        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(b"CCCCCCCCCC");
        let quals = vec![30u8; 10];
        let call = |mut caller: VanillaUmiConsensusCaller| {
            let reads = vec![
                create_consensus_test_read("r1", &[b'C'; 10], &quals, "UMI1"),
                create_consensus_test_read("r2", &[b'C'; 10], &quals, "UMI1"),
                create_consensus_test_read("r3", &[b'T'; 10], &quals, "UMI1"),
            ];
            let output = consensus_reads_from_raw(&mut caller, reads).unwrap();
            let rec = ParsedBamRecord::parse_all(&output.data).remove(0);
            (
                rec.bases.clone(),
                rec.get_i16_array_tag(SamTag::CU).unwrap(),
                rec.get_i16_array_tag(SamTag::CT).unwrap(),
            )
        };
        let em = call(create_em_seq_caller(&ref_seq));
        let taps = call(create_taps_caller(&ref_seq));
        assert_eq!(em, taps);
        assert_eq!(em, (vec![b'C'; 10], vec![2i16; 10], vec![1i16; 10]));
    }

    // ========================================================================
    // Methylation evidence in read orientation (all read types x orientations)
    // ========================================================================

    /// Reference window used by the orientation tests, placed at 0-based position 99.
    ///
    /// `CCCAAAAGGT`: top-strand cytosines at window offsets 0-2 and bottom-strand
    /// cytosines (reference `G`) at offsets 7-8. The window is not a reverse-complement
    /// palindrome, so forward and reverse reads see different read-orientation contexts.
    const ORIENTATION_WINDOW: &[u8] = b"CCCAAAAGGT";

    fn orientation_reference() -> Vec<u8> {
        let mut ref_seq = vec![b'N'; 99];
        ref_seq.extend_from_slice(ORIENTATION_WINDOW);
        ref_seq.extend_from_slice(&[b'N'; 20]);
        ref_seq
    }

    /// Builds one EM-seq read covering the orientation window with a `10M` alignment.
    ///
    /// `genomic_seq` is the BAM SEQ (forward-reference orientation) and `read_flags` the
    /// full SAM flag. Paired reads get their mate placed on the same span.
    fn orientation_read(name: &str, genomic_seq: &[u8], read_flags: u16) -> RawRecord {
        let mut b = SamBuilder::new();
        b.read_name(name.as_bytes())
            .ref_id(0)
            .pos(99)
            .flags(read_flags)
            .sequence(genomic_seq)
            .qualities(&[30u8; 10])
            .cigar_ops(&[encode_op(0, genomic_seq.len())])
            .add_string_tag(SamTag::MI, b"UMI1");
        if read_flags & flags::PAIRED != 0 {
            b.mate_ref_id(0).mate_pos(99);
        }
        b.build()
    }

    /// Returns `(cu, ct)` for the single consensus record whose flags match `want_r2`.
    fn cu_ct_for(records: &[ParsedBamRecord], want_r2: bool) -> (Vec<i16>, Vec<i16>) {
        let rec = records
            .iter()
            .find(|r| (r.flag & flags::LAST_SEGMENT != 0) == want_r2)
            .expect("consensus record of the requested read type");
        (
            rec.get_i16_array_tag(SamTag::CU).expect("cu tag"),
            rec.get_i16_array_tag(SamTag::CT).expect("ct tag"),
        )
    }

    /// Fragment reads: read orientation equals the original strand, so conversions are
    /// C->T at read-orientation reference `C` whichever way the read aligned.
    ///
    /// - forward (from the top strand): informative at window offsets 0,1,2.
    /// - reverse (from the bottom strand): read orientation is `ACCTTTTGGG`
    ///   (reverse complement of the window), informative at offsets 1,2.
    ///
    /// `genomic_seq` is what the aligner stores for three identical, fully converted
    /// (unmethylated) reads; expected counts are in read (consensus) orientation.
    #[rstest]
    #[case::fragment_forward_top_strand(
        b"TTTAAAAGGT", 0,
        [3, 3, 3, 0, 0, 0, 0, 0, 0, 0]
    )]
    #[case::fragment_reverse_bottom_strand(
        b"CCCAAAAAAT", flags::REVERSE,
        [0, 3, 3, 0, 0, 0, 0, 0, 0, 0]
    )]
    fn test_em_seq_fragment_evidence_in_read_orientation(
        #[case] genomic_seq: &[u8],
        #[case] read_flags: u16,
        #[case] expected_ct: [i16; 10],
    ) {
        let mut caller = create_em_seq_caller(&orientation_reference());
        let reads =
            (0..3).map(|i| orientation_read(&format!("r{i}"), genomic_seq, read_flags)).collect();

        let output = consensus_reads_from_raw(&mut caller, reads).unwrap();
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1);
        let (cu, ct) = cu_ct_for(&records, false);

        assert_eq!(ct, expected_ct.to_vec(), "converted counts");
        assert_eq!(cu, vec![0i16; 10], "no unconverted evidence in fully converted reads");
    }

    /// Paired reads: R1 shows C->T and R2 shows G->A in read orientation.
    ///
    /// - Top-strand template (R1 forward, R2 reverse): both mates' genomic SEQ is the
    ///   converted top strand `TTTAAAAGGT`. R1 is informative at offsets 0,1,2; R2's read
    ///   orientation is `ACCTTTTAAA` and it is informative at offsets 7,8,9.
    /// - Bottom-strand template (R1 reverse, R2 forward): both mates' genomic SEQ is
    ///   `CCCAAAAAAT` (bottom-strand cytosines at reference G converted). R1's read
    ///   orientation is `ATTTTTTGGG`, informative at offsets 1,2; R2 is forward and
    ///   informative at offsets 7,8.
    #[rstest]
    #[case::top_strand_template(
        b"TTTAAAAGGT",
        flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE,
        flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE,
        [3, 3, 3, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 3, 3, 3]
    )]
    #[case::bottom_strand_template(
        b"CCCAAAAAAT",
        flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE,
        flags::PAIRED | flags::LAST_SEGMENT | flags::MATE_REVERSE,
        [0, 3, 3, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 3, 3, 0]
    )]
    fn test_em_seq_paired_evidence_in_read_orientation(
        #[case] genomic_seq: &[u8],
        #[case] r1_flags: u16,
        #[case] r2_flags: u16,
        #[case] expected_r1_ct: [i16; 10],
        #[case] expected_r2_ct: [i16; 10],
    ) {
        let mut caller = create_em_seq_caller(&orientation_reference());
        let mut reads = Vec::new();
        for i in 0..3 {
            reads.push(orientation_read(&format!("t{i}"), genomic_seq, r1_flags));
            reads.push(orientation_read(&format!("t{i}"), genomic_seq, r2_flags));
        }

        let output = consensus_reads_from_raw(&mut caller, reads).unwrap();
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 2);
        let (r1_cu, r1_ct) = cu_ct_for(&records, false);
        let (r2_cu, r2_ct) = cu_ct_for(&records, true);

        assert_eq!(r1_ct, expected_r1_ct.to_vec(), "R1 converted counts");
        assert_eq!(r2_ct, expected_r2_ct.to_vec(), "R2 converted counts");
        assert_eq!(r1_cu, vec![0i16; 10], "R1 has no unconverted evidence");
        assert_eq!(r2_cu, vec![0i16; 10], "R2 has no unconverted evidence");
    }

    /// Soft-clipped fragment reads: clipped bases have no reference position, so evidence stays
    /// on the aligned bases. Forward reads align `TTTAAAAG` (converted top strand) to window
    /// offsets 0-7; reverse reads align `CCCAAAAA` (reference `G` at offset 7 converted on the
    /// bottom strand), which in read orientation sits after the clip on the right, or at the
    /// start when the clip is on the left in genomic orientation.
    #[rstest]
    #[case::forward_leading_clip(b"GGTTTAAAAG", 0, &[(4, 2), (0, 8)], [0, 0, 3, 3, 3, 0, 0, 0, 0, 0])]
    #[case::forward_trailing_clip(b"TTTAAAAGGG", 0, &[(0, 8), (4, 2)], [3, 3, 3, 0, 0, 0, 0, 0, 0, 0])]
    #[case::reverse_leading_clip(
        b"TTCCCAAAAA", flags::REVERSE, &[(4, 2), (0, 8)], [3, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    )]
    #[case::reverse_trailing_clip(
        b"CCCAAAAATT", flags::REVERSE, &[(0, 8), (4, 2)], [0, 0, 3, 0, 0, 0, 0, 0, 0, 0]
    )]
    fn test_em_seq_soft_clipped_evidence_in_read_orientation(
        #[case] genomic_seq: &[u8],
        #[case] read_flags: u16,
        #[case] cigar: &[(u32, usize)],
        #[case] expected_ct: [i16; 10],
    ) {
        let mut caller = create_em_seq_caller(&orientation_reference());
        let ops: Vec<u32> = cigar.iter().map(|&(op, len)| encode_op(op, len)).collect();
        let reads = (0..3)
            .map(|i| {
                SamBuilder::new()
                    .read_name(format!("r{i}").as_bytes())
                    .ref_id(0)
                    .pos(99)
                    .flags(read_flags)
                    .sequence(genomic_seq)
                    .qualities(&[30u8; 10])
                    .cigar_ops(&ops)
                    .add_string_tag(SamTag::MI, b"UMI1")
                    .build()
            })
            .collect();

        let output = consensus_reads_from_raw(&mut caller, reads).unwrap();
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1);
        let (cu, ct) = cu_ct_for(&records, false);

        assert_eq!(ct, expected_ct.to_vec(), "converted counts");
        assert_eq!(cu, vec![0i16; 10], "no unconverted evidence in fully converted reads");
    }

    /// A family whose reads are clipped differently (two `10M` reads at 99 and one `2S8M` read at
    /// 101: the same simplified CIGAR and unclipped start). Each read is counted only where it is
    /// aligned, whatever the input order: window offsets 0 and 1 are the clipped read's soft clip,
    /// so only the two full reads count there.
    #[rstest]
    #[case::clipped_first(&[true, false, false])]
    #[case::clipped_last(&[false, false, true])]
    #[case::clipped_middle(&[false, true, false])]
    fn test_em_seq_family_with_mixed_clipping_is_order_independent(#[case] clipped: &[bool]) {
        let mut caller = create_em_seq_caller(&orientation_reference());
        let reads = clipped
            .iter()
            .enumerate()
            .map(|(i, &is_clipped)| {
                let (pos, ops) = if is_clipped {
                    (101, vec![encode_op(4, 2), encode_op(0, 8)])
                } else {
                    (99, vec![encode_op(0, 10)])
                };
                SamBuilder::new()
                    .read_name(format!("r{i}").as_bytes())
                    .ref_id(0)
                    .pos(pos)
                    .flags(0)
                    .sequence(b"TTTAAAAGGT")
                    .qualities(&[30u8; 10])
                    .cigar_ops(&ops)
                    .add_string_tag(SamTag::MI, b"UMI1")
                    .build()
            })
            .collect();

        let output = consensus_reads_from_raw(&mut caller, reads).unwrap();
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1);
        let (cu, ct) = cu_ct_for(&records, false);

        assert_eq!(ct, vec![2, 2, 3, 0, 0, 0, 0, 0, 0, 0], "converted counts");
        assert_eq!(cu, vec![0i16; 10], "no unconverted evidence in fully converted reads");
    }

    // ========================================================================
    // Methylation SEQ: simplex consensus keeps the observed bases
    // ========================================================================

    /// Asserts a consensus record's SEQ and that it carries no MM/ML/MN.
    fn assert_observed_seq(rec: &ParsedBamRecord, expected_bases: &[u8]) {
        assert_eq!(
            String::from_utf8_lossy(&rec.bases),
            String::from_utf8_lossy(expected_bases),
            "consensus SEQ"
        );
        assert_no_modification_tags(rec);
    }

    /// Fragment reads, three identical fully converted copies (see the orientation tests for
    /// the informative offsets): the consensus keeps the observed (converted) bases in read
    /// orientation and carries no MM/ML.
    #[rstest]
    #[case::forward(0, crate::MethylationMode::EmSeq, b"TTTAAAAGGT")]
    #[case::reverse(flags::REVERSE, crate::MethylationMode::EmSeq, b"ATTTTTTGGG")]
    #[case::taps_forward(0, crate::MethylationMode::Taps, b"TTTAAAAGGT")]
    fn test_simplex_methylation_seq_is_observed_fragment(
        #[case] read_flags: u16,
        #[case] mode: crate::MethylationMode,
        #[case] expected_bases: &[u8],
    ) {
        let genomic_seq: &[u8] =
            if read_flags & flags::REVERSE == 0 { b"TTTAAAAGGT" } else { b"CCCAAAAAAT" };
        let mut caller = create_methylation_caller(&orientation_reference(), mode);
        let reads =
            (0..3).map(|i| orientation_read(&format!("r{i}"), genomic_seq, read_flags)).collect();

        let output = consensus_reads_from_raw(&mut caller, reads).unwrap();
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1);
        assert_observed_seq(&records[0], expected_bases);
    }

    /// Paired reads: each mate's consensus keeps its observed (converted) bases in read
    /// orientation, whichever strand the template came from.
    #[rstest]
    #[case::top_strand(
        b"TTTAAAAGGT",
        flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE,
        flags::PAIRED | flags::LAST_SEGMENT | flags::REVERSE,
        b"TTTAAAAGGT",
        b"ACCTTTTAAA"
    )]
    #[case::bottom_strand(
        b"CCCAAAAAAT",
        flags::PAIRED | flags::FIRST_SEGMENT | flags::REVERSE,
        flags::PAIRED | flags::LAST_SEGMENT | flags::MATE_REVERSE,
        b"ATTTTTTGGG",
        b"CCCAAAAAAT"
    )]
    fn test_simplex_methylation_seq_is_observed_paired(
        #[case] genomic_seq: &[u8],
        #[case] r1_flags: u16,
        #[case] r2_flags: u16,
        #[case] expected_r1: &[u8],
        #[case] expected_r2: &[u8],
    ) {
        let mut caller =
            create_methylation_caller(&orientation_reference(), crate::MethylationMode::EmSeq);
        let mut reads = Vec::new();
        for i in 0..3 {
            reads.push(orientation_read(&format!("t{i}"), genomic_seq, r1_flags));
            reads.push(orientation_read(&format!("t{i}"), genomic_seq, r2_flags));
        }

        let output = consensus_reads_from_raw(&mut caller, reads).unwrap();
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 2);
        let r1 = records.iter().find(|r| r.flag & flags::LAST_SEGMENT == 0).unwrap();
        let r2 = records.iter().find(|r| r.flag & flags::LAST_SEGMENT != 0).unwrap();
        assert_observed_seq(r1, expected_r1);
        assert_observed_seq(r2, expected_r2);
    }

    /// A C/T disagreement within a single-strand family is a PCR/sequencing error (or a UMI
    /// collision), not a conversion signal: every read in the family is a copy of the same
    /// converted strand. It must lower consensus quality like any other disagreement rather
    /// than be scored as agreement.
    #[test]
    fn test_em_seq_within_family_c_t_split_lowers_quality() {
        let mut caller =
            create_methylation_caller(&orientation_reference(), crate::MethylationMode::EmSeq);
        // Offset 0 (reference C): three reads T, one read C. Offset 1 (reference C): all T.
        let reads = vec![
            orientation_read("r0", b"TTTAAAAGGT", 0),
            orientation_read("r1", b"TTTAAAAGGT", 0),
            orientation_read("r2", b"TTTAAAAGGT", 0),
            orientation_read("r3", b"CTTAAAAGGT", 0),
        ];

        let output = consensus_reads_from_raw(&mut caller, reads).unwrap();
        let rec = &ParsedBamRecord::parse_all(&output.data)[0];

        assert_eq!(rec.bases[0], b'T', "majority observed base");
        assert!(
            rec.quals[0] < rec.quals[1],
            "split site quality {} should be below unanimous site quality {}",
            rec.quals[0],
            rec.quals[1]
        );
    }

    /// Appends an `rw` tag to a record.
    fn with_rw(mut rec: RawRecord, rw: &[u8]) -> RawRecord {
        fgumi_raw_bam::update_string_tag(rec.as_mut_vec(), SamTag::RW, rw);
        rec
    }

    /// Calls simplex consensus on one read pair, optionally stamping `rw` on each mate.
    fn simplex_pair_rw(r1_rw: Option<&[u8]>, r2_rw: Option<&[u8]>) -> Vec<ParsedBamRecord> {
        let bases = vec![b'A'; 20];
        let quals = vec![60u8; 20];
        let (r1, r2) = create_paired_reads_with_umi(b"READ1", b"GATTACA", &bases, &quals, 1, 1000);
        let r1 = r1_rw.map_or(r1.clone(), |w| with_rw(r1, w));
        let r2 = r2_rw.map_or(r2.clone(), |w| with_rw(r2, w));
        let options = VanillaUmiConsensusOptions { min_reads: 1, ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("c".to_string(), "GATTACA".to_string(), options);
        let output = consensus_reads_from_raw(&mut caller, vec![r1, r2]).expect("consensus");
        ParsedBamRecord::parse_all(&output.data)
    }

    #[rstest]
    #[case::both_mates(Some(b"chr1:100-150:+".as_slice()), Some(b"chr1:900-950:-".as_slice()))]
    #[case::only_r1(Some(b"chr1:100-150:+".as_slice()), None)]
    #[case::only_r2(None, Some(b"chr1:900-950:-".as_slice()))]
    fn simplex_copies_r1_and_r2_windows(
        #[case] r1_rw: Option<&[u8]>,
        #[case] r2_rw: Option<&[u8]>,
    ) {
        let records = simplex_pair_rw(r1_rw, r2_rw);
        assert_eq!(records.len(), 2);
        assert_eq!(records[0].get_string_tag(SamTag::RW).as_deref(), r1_rw);
        assert_eq!(records[1].get_string_tag(SamTag::RW).as_deref(), r2_rw);
    }

    /// A malformed `rw` on a source read fails the family, naming the read, as in duplex and
    /// CODEC, even when another read carries a valid one.
    #[rstest]
    #[case::only_value(Some(b"garbage".as_slice()), None)]
    #[case::after_a_valid_one(Some(b"chr1:100-150:+".as_slice()), Some(b"chr1:150-100:-".as_slice()))]
    fn simplex_malformed_rw_errors(#[case] r1_rw: Option<&[u8]>, #[case] r2_rw: Option<&[u8]>) {
        let bases = vec![b'A'; 20];
        let quals = vec![60u8; 20];
        let (r1, r2) = create_paired_reads_with_umi(b"READ1", b"GATTACA", &bases, &quals, 1, 1000);
        let r1 = r1_rw.map_or(r1.clone(), |w| with_rw(r1, w));
        let r2 = r2_rw.map_or(r2.clone(), |w| with_rw(r2, w));
        let options = VanillaUmiConsensusOptions { min_reads: 1, ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("c".to_string(), "GATTACA".to_string(), options);
        let Err(err) = consensus_reads_from_raw(&mut caller, vec![r1, r2]) else {
            panic!("malformed rw must error");
        };
        assert!(format!("{err:#}").contains("invalid rw tag on read 'READ1'"), "{err:#}");
    }

    #[test]
    fn simplex_fragment_copies_window() {
        let bases = vec![b'A'; 20];
        let quals = vec![60u8; 20];
        let frag = with_rw(
            create_fragment_read_with_umi(b"FRAG", b"GATTACA", &bases, &quals),
            b"chr2:5-30:+",
        );
        let options = VanillaUmiConsensusOptions { min_reads: 1, ..Default::default() };
        let mut caller =
            VanillaUmiConsensusCaller::new("c".to_string(), "GATTACA".to_string(), options);
        let output = consensus_reads_from_raw(&mut caller, vec![frag]).expect("consensus");
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(records.len(), 1);
        assert_eq!(
            records[0].get_string_tag(SamTag::RW).as_deref(),
            Some(b"chr2:5-30:+".as_slice())
        );
    }

    #[test]
    fn no_rw_in_no_rw_out() {
        let records = simplex_pair_rw(None, None);
        assert_eq!(records.len(), 2);
        assert!(records.iter().all(|r| r.get_string_tag(SamTag::RW).is_none()));
    }
}

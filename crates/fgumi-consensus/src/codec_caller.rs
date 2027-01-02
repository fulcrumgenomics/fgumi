//! # CODEC Consensus Calling
//!
//! This module implements consensus calling for CODEC sequencing protocol, where a single
//! read-pair sequences both strands of the original duplex molecule.
//!
//! ## Overview
//!
//! CODEC (Bae et al 2023: <https://doi.org/10.1038/s41588-023-01376-0>) is a sequencing
//! protocol where:
//! - Each read-pair sequences **both** strands of the original duplex molecule
//! - R1 comes from one strand, R2 comes from the opposite strand
//! - Even a single read-pair can generate duplex consensus
//! - Output is a **single fragment read** per duplex (not paired-end)
//!
//! ## Key Differences from Regular Duplex
//!
//! - **Regular Duplex**: Multiple read-pairs, separate /A and /B families, pairs consensus
//! - **CODEC**: Single read-pair can work, R1 and R2 are inherently from opposite strands
//! - **Output**: Single fragment (not pair) representing the full duplex molecule
//!
//! ## Algorithm Overview
//!
//! The CODEC consensus calling process involves these steps:
//!
//! 1. **Clip** read pairs where they extend past mate ends
//! 2. **Filter** R1s and R2s separately for compatible CIGARs
//! 3. **Check overlap** - require a nonempty, in-phase aligned R1/R2 overlap on the genome
//!    (`--legacy-overlap-window` also applies `min_duplex_length` to the reference window here)
//! 4. **Build single-strand consensus** from R1s separately from R2s
//! 5. **Reverse complement** one SS read to align orientations
//! 6. **Pad with Ns** if reads don't fully overlap
//! 7. **Build duplex consensus** from the two SS consensus reads
//! 8. **Check duplex support** - reject when fewer than `min_duplex_length` positions have
//!    calls in both SS consensus reads (disagreements included), then apply the
//!    disagreement count/rate limits
//! 9. **Apply quality masking** based on single-strand vs duplex regions
//! 10. **Reverse complement** back if original R1s were on negative strand
//!
//! ## Critical Requirements
//!
//! - Reads must be **mapped** and **overlap** on the genome
//! - Uses genome alignment to synchronize reads for duplex calling
//! - Rejects unmapped, chimeric, or non-overlapping pairs
//!
//! ## Usage Example
//!
//! ```text
//! use fgumi_consensus::codec_caller::{CodecConsensusCaller, CodecConsensusOptions};
//!
//! let options = CodecConsensusOptions {
//!     min_reads_per_strand: 1,
//!     min_duplex_length: 1,
//!     ..Default::default()
//! };
//!
//! let mut caller = CodecConsensusCaller::new(
//!     "codec".to_string(),
//!     "RG1".to_string(),
//!     options,
//! );
//!
//! // Process reads - R1s and R2s from same molecule
//! let consensus = caller.consensus_reads_from_sam_records(reads)?;
//! ```
//!
//! ## Output Format
//!
//! - **Unmapped**: Output reads are unmapped fragments
//! - **Single fragment**: Not paired-end
//! - **Tags added** (similar to duplex):
//!   - `aD, bD, cD` - Max depth (int)
//!   - `aM, bM, cM` - Min depth (int)
//!   - `aE, bE, cE` - Error rate (float)
//!   - `ad, bd` - Per-base depth (short[])
//!   - `ae, be` - Per-base errors (short[])
//!   - `ac, bc` - Single-strand consensus bases (string)
//!   - `aq, bq` - Single-strand consensus qualities (string)

use crate::base_builder::TieRule;
use crate::caller::{
    ConsensusCaller, ConsensusCallingStats, ConsensusOutput,
    RejectionReason as CallerRejectionReason, clamp_combined_error_to_fgbio_short,
    clamp_per_base_to_fgbio_short, consensus_read_name_too_long_context, select_lowest_ranking,
    write_consensus_read_name,
};
use crate::phred::{MIN_PHRED, NO_CALL_BASE, NO_CALL_BASE_LOWER, PhredScore};
use crate::simple_umi::consensus_umis;
use crate::vanilla_caller::{
    VanillaConsensusRead, VanillaUmiConsensusCaller, VanillaUmiConsensusOptions,
};
use crate::{IndexedSourceRead, SourceRead, select_most_common_alignment_group};
use anyhow::{Context, Result};
use fgumi_dna::dna::reverse_complement;
use fgumi_raw_bam::hash::fgbio_read_name_rank;
use fgumi_raw_bam::{
    self as bam_fields, RawRecord, RawRecordView, SamTag, UnmappedSamBuilder, flags,
};
use fgumi_sam::realign_window::RealignWindow;
use noodles::sam::alignment::record::data::field::Tag;
use std::cmp::{max, min};
use std::collections::HashMap;
use thiserror::Error;

/// Typed errors returned by [`CodecConsensusCaller::consensus_reads_typed`].
///
/// The two `DuplexDisagreement*` variants are *recoverable rejects* — callers
/// (see `src/lib/commands/codec.rs`) drop the offending MI group and keep
/// processing. Any other failure is wrapped in [`CodecConsensusError::Other`]
/// and treated as fatal.
///
/// Discriminating these from genuine errors via [`Self::is_duplex_disagreement`]
/// avoids matching on `to_string()` substrings: see issue #338.
#[derive(Debug, Error)]
pub enum CodecConsensusError {
    /// Number of duplex disagreements exceeded `max_duplex_disagreements`.
    #[error("High duplex disagreement: {disagreements} disagreements")]
    DuplexDisagreementCount {
        /// Observed disagreement count.
        disagreements: usize,
    },
    /// Rate of duplex disagreements exceeded `max_duplex_disagreement_rate`.
    #[error("High duplex disagreement rate: {rate:.4}")]
    DuplexDisagreementRate {
        /// Observed disagreement rate, in [0.0, 1.0].
        rate: f64,
    },
    /// Any other failure during consensus calling (parsing, malformed records,
    /// option validation, etc.). Not recoverable by the call sites.
    ///
    /// The payload is an opaque [`anyhow::Error`]; downstream consumers should
    /// treat this variant as fatal and propagate it (e.g. via
    /// [`anyhow::Error::from`]) rather than introspect it further. Embedding
    /// `anyhow::Error` keeps the existing fgumi call sites zero-cost; if
    /// `fgumi-consensus` is ever consumed standalone this boundary may need to
    /// be revisited.
    #[error(transparent)]
    Other(#[from] anyhow::Error),
}

impl CodecConsensusError {
    /// Returns `true` if this error is a recoverable duplex-disagreement reject.
    #[must_use]
    pub fn is_duplex_disagreement(&self) -> bool {
        matches!(self, Self::DuplexDisagreementCount { .. } | Self::DuplexDisagreementRate { .. })
    }
}

/// Options for CODEC consensus calling
#[derive(Debug, Clone)]
pub struct CodecConsensusOptions {
    /// Minimum base quality to include in consensus
    pub min_input_base_quality: PhredScore,

    /// Pre-UMI error rate (Phred scale)
    pub error_rate_pre_umi: PhredScore,

    /// Post-UMI error rate (Phred scale)
    pub error_rate_post_umi: PhredScore,

    /// Minimum number of read pairs required to form consensus per strand
    pub min_reads_per_strand: usize,

    /// Maximum number of read pairs to use per strand (downsample if exceeded)
    ///
    /// `Some(0)` is not a meaningful cap: it retains no reads on either strand. The `codec`
    /// command rejects it at startup (`--max-reads` must be at least `--min-reads`, itself at
    /// least 1); a caller that sets it directly gets every family rejected as
    /// [`CallerRejectionReason::InsufficientReads`] rather than a panic.
    pub max_reads_per_strand: Option<usize>,

    /// Minimum positions with non-N calls in both oriented, padded SS consensuses, including
    /// disagreements. Checked after alignment phase/consensus-length validation and before
    /// disagreement limits. Legacy mode instead thresholds the reference window before SS calling.
    pub min_duplex_length: usize,

    /// Use fgbio's legacy `[negative.start, positive.end]` duplex overlap window instead of the
    /// corrected intersection `[max(starts), min(ends)]` (fgumi#761).
    ///
    /// The legacy window equals the intersection only when the positive alignment starts and
    /// ends no later than the negative alignment. On CODEC's short inserts strands *dovetail*
    /// (align past the far end of the other), and the legacy window overshoots past one read and
    /// rejects the pair as [`CallerRejectionReason::Dovetail`] even with no indel. `false` (the
    /// default) admits those pairs and thresholds supported SS query positions (fgbio#1174).
    /// `true` preserves the older reference-window threshold and dovetail rejection behavior.
    pub legacy_overlap_window: bool,

    /// Reduce quality of single-strand regions to this value (if set)
    pub single_strand_qual: Option<PhredScore>,

    /// Reduce quality of outer bases to this value (if set)
    pub outer_bases_qual: Option<PhredScore>,

    /// Number of outer bases to reduce quality for
    pub outer_bases_length: usize,

    /// Maximum number of duplex disagreements allowed
    pub max_duplex_disagreements: usize,

    /// Maximum duplex disagreement rate allowed (0.0-1.0)
    pub max_duplex_disagreement_rate: f64,

    /// Cell barcode tag (e.g., "CB")
    pub cell_tag: Option<Tag>,

    /// Whether to produce per-base tags (ad, ae, bd, be, etc.)
    pub produce_per_base_tags: bool,

    /// How near-ties between the two greatest base likelihoods are resolved.
    ///
    /// Forwarded to the single-strand caller; see [`TieRule`].
    pub tie_rule: TieRule,
}

impl Default for CodecConsensusOptions {
    fn default() -> Self {
        Self {
            min_input_base_quality: 10,
            error_rate_pre_umi: 45,
            error_rate_post_umi: 40,
            min_reads_per_strand: 1,
            max_reads_per_strand: None,
            min_duplex_length: 1,
            legacy_overlap_window: false,
            single_strand_qual: None,
            outer_bases_qual: None,
            outer_bases_length: 5,
            max_duplex_disagreements: usize::MAX,
            max_duplex_disagreement_rate: 1.0,
            cell_tag: None,
            produce_per_base_tags: false,
            tie_rule: TieRule::default(),
        }
    }
}

/// Statistics for CODEC consensus calling
#[derive(Debug, Clone, Default)]
pub struct CodecConsensusStats {
    /// Total input reads processed
    pub total_input_reads: u64,

    /// Total consensus reads generated
    pub consensus_reads_generated: u64,

    /// Total reads filtered/rejected
    pub reads_filtered: u64,

    /// Consensus reads rejected for high duplex disagreement
    pub consensus_reads_rejected_hdd: u64,

    /// Total consensus bases emitted
    pub consensus_bases_emitted: u64,

    /// Total duplex region bases emitted
    pub consensus_duplex_bases_emitted: u64,

    /// Total duplex disagreement bases
    pub duplex_disagreement_base_count: u64,

    /// Rejection reasons
    pub rejection_reasons: HashMap<CallerRejectionReason, usize>,
}

impl CodecConsensusStats {
    /// Calculates the duplex disagreement rate
    #[must_use]
    pub fn duplex_disagreement_rate(&self) -> f64 {
        if self.consensus_duplex_bases_emitted > 0 {
            #[expect(
                clippy::cast_precision_loss,
                reason = "acceptable precision loss for rate computation"
            )]
            {
                self.duplex_disagreement_base_count as f64
                    / self.consensus_duplex_bases_emitted as f64
            }
        } else {
            0.0
        }
    }
}

/// Single-strand consensus read (intermediate result for internal use only)
///
/// This struct is used internally by `CodecConsensusCaller` during duplex
/// consensus building. It is NOT exported from this module - external code
/// should use `VanillaConsensusRead` instead.
#[derive(Debug, Clone)]
struct SingleStrandConsensus {
    /// Consensus sequence bases
    bases: Vec<u8>,
    /// Consensus quality scores
    quals: Vec<PhredScore>,
    /// Per-base read depth
    depths: Vec<u16>,
    /// Per-base error count
    errors: Vec<u16>,
    /// Total raw read count
    raw_read_count: usize,
    /// Reference start position (1-based)
    ref_start: usize,
    /// Reference end position (1-based, inclusive)
    ref_end: usize,
    /// Whether the original reads were on the negative strand
    is_negative_strand: bool,
}

/// Per-molecule duplex base tallies produced while building a duplex consensus.
///
/// These are returned rather than folded straight into [`CodecConsensusStats`] so the caller can
/// apply them only *after* the consensus record has been serialized. A molecule whose output
/// fails to build — an over-long input-derived UMI makes `try_build_record` reject the read
/// name — emits nothing, so its duplex bases must not be counted, exactly as
/// `consensus_reads_generated`/`consensus_bases_emitted` are only bumped on the success path.
#[derive(Debug, Clone, Copy, Default)]
struct DuplexBaseTally {
    /// Duplex bases the molecule would contribute to `consensus_duplex_bases_emitted`.
    bases_emitted: u64,
    /// Duplex disagreements the molecule would contribute to `duplex_disagreement_base_count`.
    disagreement_bases: u64,
}

/// Unions the `rw` windows carried by `source_raws` into one tag value for the CODEC fragment.
///
/// The fragment is in R1's orientation, so R1 windows are used as-is and R2 windows have their
/// strand flipped; the result's strand is R1's whenever any R1 window is present. Returns
/// `Ok(None)` when no source read carries `rw`, or when the windows are on different contigs.
///
/// A cross-contig family (its windows span two contigs, which one window cannot describe) is
/// logged at debug level and gets no `rw`, so realign counts its consensus read as without a
/// window. It is not counted in the CODEC metrics: a new metrics column would change every
/// CODEC metrics file, including runs without `--realign-window`.
///
/// # Errors
///
/// Returns an error naming the read if a source read carries an unparseable `rw`.
fn union_realign_windows(source_raws: &[&[u8]]) -> Result<Option<Vec<u8>>> {
    let mut r1: Option<Option<RealignWindow<'_>>> = None;
    let mut r2: Option<Option<RealignWindow<'_>>> = None;
    for raw in source_raws {
        let Some((mut window, _)) = crate::source_window::parse_source_window(raw)? else {
            continue;
        };
        let slot = if RawRecordView::new(raw).flags() & flags::FIRST_SEGMENT != 0 {
            &mut r1
        } else {
            window.reverse = !window.reverse;
            &mut r2
        };
        *slot = Some(match slot.take() {
            None => Some(window),
            Some(acc) => acc.and_then(|acc| acc.union(&window)),
        });
    }
    let combined = match (r1, r2) {
        (None, None) => return Ok(None),
        (Some(w), None) | (None, Some(w)) => w,
        (Some(a), Some(b)) => a.zip(b).and_then(|(a, b)| a.union(&b)),
    };
    if combined.is_none() {
        log::debug!(
            "CODEC family of read '{}': its rw windows are on different contigs, so the \
             consensus read gets no rw",
            source_raws
                .first()
                .map(|raw| String::from_utf8_lossy(fgumi_raw_bam::read_name(raw)))
                .unwrap_or_default()
        );
    }
    Ok(combined.map(|w| {
        let mut value = Vec::new();
        w.write(&mut value);
        value
    }))
}

/// Convert a per-base depth/error array to the `i16` `Array[Short]` form fgbio
/// emits, saturating any value above the `Short` ceiling at `i16::MAX` (32767)
/// rather than letting a raw `as i16` cast wrap it to a negative value. Matches
/// the duplex caller's per-base tag encoding.
fn capped_short_array(values: &[u16]) -> Vec<i16> {
    values.iter().map(|&v| i16::try_from(v).unwrap_or(i16::MAX)).collect()
}

/// Precomputed clip metadata for a single record in the raw-byte codec pipeline.
///
/// Holds all information needed for filtering, overlap calculation, and
/// `SourceRead` construction without materializing a `RecordBuf`.
struct ClippedRecordInfo {
    /// Index into the original raw records vec.
    raw_idx: usize,
    /// Number of query bases to clip.
    clip_amount: usize,
    /// `true` ⟹ clip from start (negative-strand reads).
    clip_from_start: bool,
    /// Sequence length after clipping.
    clipped_seq_len: usize,
    /// CIGAR ops after clipping (raw u32 words).
    clipped_cigar: Vec<u32>,
    /// 1-based alignment start after clipping.
    adjusted_pos: usize,
    /// BAM flags.
    flags: u16,
}

/// CODEC consensus caller
///
/// Calls consensus from CODEC sequencing data where R1 and R2 from a single read-pair
/// sequence opposite strands of the same molecule.
pub struct CodecConsensusCaller {
    /// Prefix for consensus read names
    read_name_prefix: String,

    /// Read group ID for consensus reads
    read_group_id: String,

    /// Consensus calling options
    options: CodecConsensusOptions,

    /// Statistics tracker
    stats: CodecConsensusStats,

    /// Counter for consensus read naming
    consensus_counter: u64,

    /// Single-strand consensus caller (matches fgbio's ssCaller delegation pattern)
    /// CODEC delegates to `VanillaUmiConsensusCaller` for single-strand consensus building
    ss_caller: VanillaUmiConsensusCaller,

    /// Reusable builder for raw-byte BAM record output
    bam_builder: UnmappedSamBuilder,

    /// Reusable buffer holding the read name of the consensus record being built
    read_name_buf: Vec<u8>,

    /// Whether to store rejected reads (raw bytes) for output
    track_rejects: bool,

    /// Rejected raw BAM records (only populated when `track_rejects` is true)
    rejected_reads: Vec<Vec<u8>>,

    /// Per-group mark of which input records were rejected, indexed by position in the
    /// group's record slice. Sized at the top of [`Self::consensus_reads_raw`] and
    /// consumed by [`Self::drain_marked_rejects`]; left empty (so marking is a no-op)
    /// when `track_rejects` is false.
    reject_mask: Vec<bool>,
}

#[expect(
    clippy::similar_names,
    clippy::cast_precision_loss,
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss,
    reason = "consensus calling uses numeric casts for quality/position math and has domain-specific variable names"
)]
impl CodecConsensusCaller {
    /// Creates a new CODEC consensus caller
    ///
    /// # Arguments
    /// * `read_name_prefix` - Prefix for consensus read names
    /// * `read_group_id` - Read group ID for consensus reads
    /// * `options` - CODEC consensus calling options
    #[must_use]
    pub fn new(
        read_name_prefix: String,
        read_group_id: String,
        options: CodecConsensusOptions,
    ) -> Self {
        // Create VanillaUmiConsensusCaller for single-strand consensus building
        // Matches fgbio's ssCaller initialization in DuplexConsensusCaller:
        // - minReads = 1 (CODEC handles filtering itself)
        // - producePerBaseTags = true (needed for duplex consensus calculation)
        // - minConsensusBaseQuality = MIN (we handle quality masking ourselves)
        let ss_options = VanillaUmiConsensusOptions {
            tag: "MI".to_string(),
            error_rate_pre_umi: options.error_rate_pre_umi,
            error_rate_post_umi: options.error_rate_post_umi,
            min_input_base_quality: options.min_input_base_quality,
            min_reads: 1, // CODEC handles read filtering
            // Must stay `None`: codec applies its own `max_reads_per_strand` cap in
            // `consensus_reads_raw`, so `to_source_read_for_codec_raw` leaves `name_hash`
            // unstamped. Threading a cap here would make every rank tie and silently select by
            // input order. Pinned by `codec_single_strand_caller_never_downsamples`.
            max_reads: None,
            produce_per_base_tags: true,
            trim: false,
            min_consensus_base_quality: 0, // MIN - we handle quality masking
            cell_tag: None,
            methylation_mode: crate::MethylationMode::Disabled, // CODEC does not support methylation
            tie_rule: options.tie_rule,
        };

        let ss_caller = VanillaUmiConsensusCaller::new(
            "x".to_string(), // Temporary prefix (not used in final output)
            read_group_id.clone(),
            ss_options,
        );

        Self {
            read_name_prefix,
            read_group_id,
            options,
            stats: CodecConsensusStats::default(),
            consensus_counter: 0,
            ss_caller,
            bam_builder: UnmappedSamBuilder::new(),
            read_name_buf: Vec::new(),
            track_rejects: false,
            rejected_reads: Vec::new(),
            reject_mask: Vec::new(),
        }
    }

    /// Creates a new CODEC consensus caller with optional rejected-reads tracking.
    ///
    /// When `track_rejects` is `true`, raw BAM bytes of rejected reads are stored
    /// and can be retrieved via [`Self::rejected_reads`] / [`Self::take_rejected_reads`].
    #[must_use]
    pub fn new_with_rejects_tracking(
        read_name_prefix: String,
        read_group_id: String,
        options: CodecConsensusOptions,
        track_rejects: bool,
    ) -> Self {
        let mut caller = Self::new(read_name_prefix, read_group_id, options);
        caller.track_rejects = track_rejects;
        caller
    }

    /// Returns the statistics for this caller
    #[must_use]
    pub fn statistics(&self) -> &CodecConsensusStats {
        &self.stats
    }

    /// Clears all per-group state to prepare for reuse
    ///
    /// This resets statistics while preserving the caller's
    /// configuration and reusable components (consensus builder, RNG, etc.).
    pub fn clear(&mut self) {
        self.stats = CodecConsensusStats::default();
        self.ss_caller.clear();
        self.rejected_reads.clear();
        self.reject_mask.clear();
    }

    /// Returns a reference to the rejected reads (raw BAM bytes).
    #[must_use]
    pub fn rejected_reads(&self) -> &[Vec<u8>] {
        &self.rejected_reads
    }

    /// Clears the stored rejected reads.
    pub fn clear_rejected_reads(&mut self) {
        self.rejected_reads.clear();
    }

    /// Takes ownership of the stored rejected reads, leaving an empty vec.
    pub fn take_rejected_reads(&mut self) -> Vec<Vec<u8>> {
        std::mem::take(&mut self.rejected_reads)
    }

    /// Converts raw BAM bytes to `SourceRead` for CODEC consensus calling,
    /// applying virtual clipping.
    ///
    /// Simpler than vanilla's `create_source_read`: no quality masking,
    /// no trailing N removal, no quality trimming.
    fn to_source_read_for_codec_raw(
        raw: &[u8],
        original_idx: usize,
        clip_amount: usize,
        clip_from_start: bool,
        clipped_cigar: Option<&[u32]>,
    ) -> SourceRead {
        let view = RawRecordView::new(raw);
        let mut bases = view.sequence_vec();
        let mut quals = view.quality_scores().to_vec();
        let flg = view.flags();

        // Apply clipping: truncate bases and quals
        // Clamp clip_amount to avoid panic on malformed input (e.g., CIGAR/MC mismatch)
        let clip_amount = clip_amount.min(bases.len());
        if clip_amount > 0 {
            if clip_from_start {
                bases = bases[clip_amount..].to_vec();
                quals = quals[clip_amount..].to_vec();
            } else {
                let new_len = bases.len() - clip_amount;
                bases.truncate(new_len);
                quals.truncate(new_len);
            }
        }

        // Get simplified CIGAR — use pre-clipped CIGAR if available to avoid redundant work
        let mut simplified = if let Some(ops) = clipped_cigar {
            bam_fields::simplify_cigar_from_raw(ops)
        } else {
            let original_ops = bam_fields::get_cigar_ops(raw);
            let (clipped_ops, _) =
                bam_fields::clip_cigar_ops_raw(&original_ops, clip_amount, clip_from_start);
            bam_fields::simplify_cigar_from_raw(&clipped_ops)
        };

        let is_negative = flg & flags::REVERSE != 0;
        if is_negative {
            simplified.reverse();
            bases = reverse_complement(&bases);
            quals.reverse();
        }

        let rid = view.ref_id();
        let astart = i64::from(view.pos());
        let original_cigar = {
            let ops = bam_fields::get_cigar_ops(raw);
            bam_fields::cigar_from_raw(&ops)
        };

        SourceRead {
            original_idx,
            bases,
            quals,
            simplified_cigar: simplified,
            flags: flg,
            ref_id: rid,
            alignment_start: astart,
            original_cigar,
            // Left unstamped: these `SourceRead`s feed `ss_caller`, which is constructed with
            // `max_reads: None`, so `downsample_source_reads` never reads this field. Codec caps
            // earlier, in `consensus_reads_raw`. See the invariant note at that construction.
            name_hash: 0,
        }
    }

    /// Converts a `VanillaConsensusRead` to a `SingleStrandConsensus`.
    ///
    /// This bridges the delegation pattern: `CodecConsensusCaller` delegates to
    /// `VanillaUmiConsensusCaller` for single-strand consensus, then converts
    /// the result to CODEC's internal `SingleStrandConsensus` type.
    fn vanilla_to_single_strand(
        vcr: VanillaConsensusRead,
        is_negative_strand: bool,
        raw_read_count: usize,
    ) -> SingleStrandConsensus {
        let len = vcr.bases.len();
        SingleStrandConsensus {
            bases: vcr.bases,
            quals: vcr.quals,
            depths: vcr.depths,
            errors: vcr.errors,
            raw_read_count,
            ref_start: 0,
            ref_end: len.saturating_sub(1),
            is_negative_strand,
        }
    }

    /// Reverse complements a `SingleStrandConsensus`
    ///
    /// This converts the bases from the R2 orientation (reverse complement of reference)
    /// to the R1 orientation (matching reference).
    ///
    /// For CODEC (query-based consensus):
    /// - Bases, quals, depths, and errors are ALL reversed (they're in query space)
    /// - This ensures depths/errors stay aligned with the reversed bases
    fn reverse_complement_ss(ss: &SingleStrandConsensus) -> SingleStrandConsensus {
        SingleStrandConsensus {
            bases: reverse_complement(&ss.bases),
            quals: ss.quals.iter().copied().rev().collect(),
            // For CODEC query-based consensus, depths and errors must also be reversed
            // to stay aligned with the reversed bases
            depths: ss.depths.iter().copied().rev().collect(),
            errors: ss.errors.iter().copied().rev().collect(),
            raw_read_count: ss.raw_read_count,
            ref_start: ss.ref_start,
            ref_end: ss.ref_end,
            is_negative_strand: !ss.is_negative_strand,
        }
    }

    /// Calls consensus reads from raw BAM byte records for a single molecule.
    ///
    /// This is the primary entry point, working directly on raw bytes without
    /// materializing `RecordBuf`. Virtual clipping is computed and applied as
    /// offsets when extracting data for consensus.
    #[expect(
        clippy::too_many_lines,
        reason = "consensus pipeline has many sequential steps that are clearest in one function"
    )]
    fn consensus_reads_raw(
        &mut self,
        records: &[RawRecord],
    ) -> std::result::Result<ConsensusOutput, CodecConsensusError> {
        self.stats.total_input_reads += records.len() as u64;

        // Size the per-group reject mark before any rejection site can run. Left empty when
        // tracking is off, which makes `reject_records_at`'s marking a no-op.
        self.reject_mask.clear();
        if self.track_rejects {
            self.reject_mask.resize(records.len(), false);
        }

        if records.is_empty() {
            return Ok(ConsensusOutput::default());
        }

        // Extract MI tag from first record for naming
        let umi: Option<String> = RawRecordView::new(&records[0])
            .tags()
            .find_string(SamTag::MI)
            .map(|b| String::from_utf8_lossy(b).to_string());

        // Phase 1: Filter on raw bytes — keep paired, primary reads. FR classification is done
        // per *pair* in Phase 2 (see is_primary_fr_pair_raw), NOT per record: the per-record
        // is_fr_pair_raw check reads TLEN on its forward-strand arm, which can disagree with the
        // mate's CIGAR on dovetails (e.g. a leftmost-to-rightmost TLEN), and would silently drop
        // legitimate FR pairs (CODEC-01).
        let mut paired_indices: Vec<usize> = Vec::new();
        let mut frag_indices: Vec<usize> = Vec::new();
        for (i, raw) in records.iter().enumerate() {
            let flg = RawRecordView::new(raw).flags();
            if flg & flags::PAIRED == 0 {
                frag_indices.push(i);
                continue;
            }
            // Drop secondary/supplementary alignments (fgbio filters these out of the primary
            // pairs; they are not consensus input and are not counted as rejections).
            if flg & (flags::SECONDARY | flags::SUPPLEMENTARY) != 0 {
                continue;
            }
            paired_indices.push(i);
        }

        if !frag_indices.is_empty() {
            self.reject_records_at(frag_indices, CallerRejectionReason::FragmentRead);
        }

        if paired_indices.is_empty() {
            return Ok(ConsensusOutput::default());
        }

        // Phase 2: Group by name, pair R1/R2, compute clip amounts
        let mut by_name: HashMap<&[u8], Vec<usize>> = HashMap::new();
        let mut name_order: Vec<&[u8]> = Vec::new();
        for &idx in &paired_indices {
            let name = RawRecordView::new(&records[idx]).read_name();
            if !by_name.contains_key(name) {
                name_order.push(name);
            }
            by_name.entry(name).or_default().push(idx);
        }

        let mut r1_infos: Vec<ClippedRecordInfo> = Vec::new();
        let mut r2_infos: Vec<ClippedRecordInfo> = Vec::new();

        for name in name_order {
            let indices = by_name.get(name).expect("name from iteration");
            // A template must be exactly one primary FR pair. Anything else — a singleton
            // read-name bucket, or a pair that is not FR — is rejected and counted as
            // NotPrimaryFrPair, matching fgbio's per-pair `partition` (which sweeps degenerate
            // buckets in via its `case _ => false` arm). This is the counted reject that was
            // previously a silent `continue` (R2-CODEC-01).
            let is_primary_fr = indices.len() == 2
                && bam_fields::is_primary_fr_pair_raw(&records[indices[0]], &records[indices[1]]);
            if !is_primary_fr {
                self.reject_records_at(
                    indices.iter().copied(),
                    CallerRejectionReason::NotPrimaryFrPair,
                );
                continue;
            }

            let (i1, i2) = {
                let flg0 = RawRecordView::new(&records[indices[0]]).flags();
                if flg0 & flags::FIRST_SEGMENT != 0 {
                    (indices[0], indices[1])
                } else {
                    (indices[1], indices[0])
                }
            };

            // Compute overlap-clip amounts from the mate record in hand (not the MC tag), so
            // clipping still occurs when MC is absent — mirroring fgbio `updateMateCigars`, which
            // backfills the mate CIGAR from the in-group mate before clipping (CODEC3-04). The
            // mate boundary is soft-only, matching fgbio `mateUnSoftClippedStart/End` (CODEC3-03).
            let clip_r1 =
                bam_fields::num_bases_extending_past_mate_vs_mate_raw(&records[i1], &records[i2]);
            let clip_r2 =
                bam_fields::num_bases_extending_past_mate_vs_mate_raw(&records[i2], &records[i1]);

            // Build ClippedRecordInfo for R1
            let r1_info = Self::build_clipped_info(&records[i1], i1, clip_r1);
            // Build ClippedRecordInfo for R2
            let r2_info = Self::build_clipped_info(&records[i2], i2, clip_r2);

            r1_infos.push(r1_info);
            r2_infos.push(r2_info);
        }

        if r1_infos.is_empty() {
            return Ok(ConsensusOutput::default());
        }

        // Check we have enough reads
        if r1_infos.len() < self.options.min_reads_per_strand {
            self.reject_records_at(
                Self::strand_raw_indices(&r1_infos, &r2_infos),
                CallerRejectionReason::InsufficientReads,
            );
            return Ok(ConsensusOutput::default());
        }

        // Phase 3: Filter to most common alignment on ClippedRecordInfo
        let mut r1_infos = self.filter_to_most_common_alignment_raw(r1_infos);
        let mut r2_infos = self.filter_to_most_common_alignment_raw(r2_infos);

        if r1_infos.is_empty() || r2_infos.is_empty() {
            return Ok(ConsensusOutput::default());
        }

        if r1_infos.len() < self.options.min_reads_per_strand
            || r2_infos.len() < self.options.min_reads_per_strand
        {
            self.reject_records_at(
                Self::strand_raw_indices(&r1_infos, &r2_infos),
                CallerRejectionReason::InsufficientReads,
            );
            return Ok(ConsensusOutput::default());
        }

        // Downsample AFTER the alignment filter and the read-count check, and independently per
        // strand — the order fgbio uses (`CodecConsensusCaller.scala`: `filterToMostCommonAlignment`
        // then the `minReadsPerStrand` check, with the cap applied inside `ssCaller.consensusCall`).
        //
        // Capping first would sample across a family that still mixes alignment patterns, so the
        // majority pattern among the survivors could differ from the majority in the full family;
        // `filter_to_most_common_alignment_raw` would then cut the family a second time and could
        // drop it below `min_reads_per_strand`, rejecting a family fgbio consenses.
        //
        // Each strand is capped on its own ranks, so R1 and R2 need not retain the same templates.
        // That matches fgbio, and nothing downstream pairs the two lists by index: phase 4 takes
        // the longest of each independently, and phase 5 builds a separate single-strand consensus
        // from each.
        if let Some(max_reads) = self.options.max_reads_per_strand {
            // A cap of zero empties both strands, and phase 4's `expect("non-empty")` would then
            // panic on a family that reached here perfectly well-formed. The CLI cannot produce
            // it -- `codec --max-reads` is validated to be at least `--min-reads`, itself at
            // least 1 -- so this guards a programmatic caller that builds
            // `CodecConsensusOptions` directly, and it rejects the family for the thing that is
            // actually true of it: after the cap there are no reads left to consense.
            if max_reads == 0 {
                self.reject_records_at(
                    Self::strand_raw_indices(&r1_infos, &r2_infos),
                    CallerRejectionReason::InsufficientReads,
                );
                return Ok(ConsensusOutput::default());
            }
            // Count the reads the cap discards as Downsampled so `raw_reads_used` excludes
            // them rather than over-counting the downsampled reads as used (fgumi#724). This
            // mirrors how the codec caller already counts its other per-read rejections (e.g.
            // MinorityAlignment above); routing them individually to the `--rejects` output
            // waits on the codec's per-read reject-mask machinery (fgumi#751).
            let downsampled = Self::cap_infos_to_lowest_ranking(records, &mut r1_infos, max_reads)
                + Self::cap_infos_to_lowest_ranking(records, &mut r2_infos, max_reads);
            if downsampled > 0 {
                self.reject_records_count(downsampled, CallerRejectionReason::Downsampled);
            }
        }

        // Phase 4: Overlap/phase calculation on ClippedRecordInfo
        // Find longest R1 and R2 by reference length (reverse iter for first-max tie-break)
        let longest_r1 = r1_infos
            .iter()
            .rev()
            .max_by_key(|info| bam_fields::reference_length_from_cigar(&info.clipped_cigar))
            .expect("non-empty");
        let longest_r2 = r2_infos
            .iter()
            .rev()
            .max_by_key(|info| bam_fields::reference_length_from_cigar(&info.clipped_cigar))
            .expect("non-empty");

        let r1_is_negative = longest_r1.flags & flags::REVERSE != 0;
        let (longest_pos, longest_neg) =
            if r1_is_negative { (longest_r2, longest_r1) } else { (longest_r1, longest_r2) };

        let neg_start = longest_neg.adjusted_pos;
        let pos_start = longest_pos.adjusted_pos;
        let pos_ref_len =
            bam_fields::reference_length_from_cigar(&longest_pos.clipped_cigar) as usize;
        let pos_end = pos_start + pos_ref_len.saturating_sub(1);
        let neg_ref_len =
            bam_fields::reference_length_from_cigar(&longest_neg.clipped_cigar) as usize;
        let neg_end = neg_start + neg_ref_len.saturating_sub(1);

        // Phase and length lookups need a nonempty reference intersection (fgumi#761).
        // This is only an alignment anchor: soft-clipped query bases can also carry duplex
        // support, so the default minimum is checked after SS calling and padding (fgbio#1174).
        // Legacy mode preserves the older fgbio window and its reference-length threshold.
        let (inter_start, inter_end) = (neg_start.max(pos_start), pos_end.min(neg_end));
        let (overlap_start, overlap_end) = if self.options.legacy_overlap_window {
            (neg_start, pos_end)
        } else {
            (inter_start, inter_end)
        };
        let reference_overlap_length = overlap_end as i64 - overlap_start as i64 + 1;

        // Legacy mode keeps its historical gate exactly: a family whose longest R1 and R2 come
        // from different templates can have a nonempty legacy window but no intersection, and
        // the phase check below then rejects it as IndelErrorBetweenStrands, as before.
        let insufficient_overlap = if self.options.legacy_overlap_window {
            reference_overlap_length < self.options.min_duplex_length as i64
        } else {
            pos_ref_len == 0 || neg_ref_len == 0 || inter_end < inter_start
        };
        if insufficient_overlap {
            self.reject_records_at(
                Self::strand_raw_indices(&r1_infos, &r2_infos),
                CallerRejectionReason::InsufficientOverlap,
            );
            return Ok(ConsensusOutput::default());
        }

        // Preserve the legacy Dovetail classifier: its intersection reference-length, phase,
        // and consensus-length checks describe the historical window-only correction, not the
        // new supported-base filter. Default mode uses the intersection directly and keeps
        // genuine phase/length failures under IndelErrorBetweenStrands.
        let phase_ok =
            Self::check_overlap_phase_raw(longest_r1, longest_r2, overlap_start, overlap_end);
        let consensus_length = if phase_ok {
            Self::compute_consensus_length_raw(longest_pos, longest_neg, overlap_end)
        } else {
            None
        };
        let Some(consensus_length) = consensus_length else {
            let reason = if self.options.legacy_overlap_window
                && (inter_end as i64 - inter_start as i64 + 1)
                    >= self.options.min_duplex_length as i64
                && Self::check_overlap_phase_raw(longest_r1, longest_r2, inter_start, inter_end)
                && Self::compute_consensus_length_raw(longest_pos, longest_neg, inter_end).is_some()
            {
                CallerRejectionReason::Dovetail
            } else {
                CallerRejectionReason::IndelErrorBetweenStrands
            };
            self.reject_records_at(Self::strand_raw_indices(&r1_infos, &r2_infos), reason);
            return Ok(ConsensusOutput::default());
        };

        let r2_is_negative = longest_r2.flags & flags::REVERSE != 0;

        // Phase 5: Build SourceReads and call single-strand consensus
        let r1_is_neg_strand = r1_infos.first().is_some_and(|i| i.flags & flags::REVERSE != 0);
        let r1_source_reads: Vec<SourceRead> = r1_infos
            .iter()
            .enumerate()
            .map(|(idx, info)| {
                Self::to_source_read_for_codec_raw(
                    &records[info.raw_idx],
                    idx,
                    info.clip_amount,
                    info.clip_from_start,
                    Some(&info.clipped_cigar),
                )
            })
            .collect();

        let umi_str = umi.as_deref().unwrap_or("");
        let ss_r1 = match self.ss_caller.consensus_call(umi_str, r1_source_reads)? {
            Some(vcr) => Self::vanilla_to_single_strand(vcr, r1_is_neg_strand, r1_infos.len()),
            None => return Ok(ConsensusOutput::default()),
        };

        let r2_is_neg_strand = r2_infos.first().is_some_and(|i| i.flags & flags::REVERSE != 0);
        let r2_source_reads: Vec<SourceRead> = r2_infos
            .iter()
            .enumerate()
            .map(|(idx, info)| {
                Self::to_source_read_for_codec_raw(
                    &records[info.raw_idx],
                    idx,
                    info.clip_amount,
                    info.clip_from_start,
                    Some(&info.clipped_cigar),
                )
            })
            .collect();

        let ss_r2 = match self.ss_caller.consensus_call(umi_str, r2_source_reads)? {
            Some(vcr) => Self::vanilla_to_single_strand(vcr, r2_is_neg_strand, r2_infos.len()),
            None => return Ok(ConsensusOutput::default()),
        };

        if consensus_length < ss_r1.bases.len() || consensus_length < ss_r2.bases.len() {
            // fgbio labels this the `ClipOverlapFailed` reason (the consensus is
            // shorter than a single strand, so the overlapping ends could not be
            // clipped) rather than an indel error (CodecConsensusCaller.scala:243).
            self.reject_records_at(
                Self::strand_raw_indices(&r1_infos, &r2_infos),
                CallerRejectionReason::ClipOverlapFailed,
            );
            return Ok(ConsensusOutput::default());
        }

        // Orient and pad
        let (ss_r1_oriented, ss_r2_oriented) = if r1_is_negative {
            (Self::reverse_complement_ss(&ss_r1), ss_r2.clone())
        } else {
            (ss_r1.clone(), Self::reverse_complement_ss(&ss_r2))
        };

        let padded_r1 = Self::pad_consensus(&ss_r1_oriented, consensus_length, r1_is_negative);
        let padded_r2 = Self::pad_consensus(&ss_r2_oriented, consensus_length, r2_is_negative);

        let (consensus, duplex_tally) =
            Self::build_duplex_consensus_from_padded(&padded_r1, &padded_r2);

        // The builder counts non-N calls on BOTH strands, including disagreements whose
        // final duplex call is N. Reuse that count before applying disagreement filters.
        if !self.options.legacy_overlap_window
            && duplex_tally.bases_emitted < self.options.min_duplex_length as u64
        {
            self.reject_records_at(
                Self::strand_raw_indices(&r1_infos, &r2_infos),
                CallerRejectionReason::InsufficientOverlap,
            );
            return Ok(ConsensusOutput::default());
        }
        if let Err(e) = self.check_duplex_disagreement(&duplex_tally) {
            self.reject_records_at(
                Self::strand_raw_indices(&r1_infos, &r2_infos),
                CallerRejectionReason::HighDuplexDisagreement,
            );
            self.stats.consensus_reads_rejected_hdd += 1;
            return Err(e);
        }
        let consensus = self.mask_consensus_quals_query_based(consensus, &padded_r1, &padded_r2);
        let consensus =
            if r1_is_negative { Self::reverse_complement_ss(&consensus) } else { consensus };

        let (ss_for_ac, ss_for_bc) = if r1_is_negative {
            (Self::reverse_complement_ss(&padded_r1), Self::reverse_complement_ss(&padded_r2))
        } else {
            (padded_r1.clone(), padded_r2.clone())
        };

        // Phase 6: Build output from raw bytes
        // Collect raw record refs from filtered reads only (r1_infos/r2_infos)
        // for tags derived from consensus source reads (cell barcode, etc.)
        let all_paired_raws: Vec<&[u8]> = r1_infos
            .iter()
            .chain(r2_infos.iter())
            .map(|info| records[info.raw_idx].as_ref())
            .collect();

        let mut output = ConsensusOutput::default();
        self.build_output_record_into(
            &mut output,
            &consensus,
            &ss_for_ac,
            &ss_for_bc,
            umi.as_deref(),
            &all_paired_raws,
            records,
        )?;

        // Serialization succeeded: the record is emitted, so commit every emitted counter
        // together. The duplex tallies are applied here rather than inside
        // `build_duplex_consensus_from_padded` so an over-long-UMI failure above leaves them
        // at zero, consistent with `consensus_reads_generated`/`consensus_bases_emitted`.
        self.stats.consensus_duplex_bases_emitted += duplex_tally.bases_emitted;
        self.stats.duplex_disagreement_base_count += duplex_tally.disagreement_bases;
        self.stats.consensus_reads_generated += 1;
        self.stats.consensus_bases_emitted += consensus.bases.len() as u64;
        Ok(output)
    }

    /// Build `ClippedRecordInfo` for a single raw record.
    fn build_clipped_info(raw: &[u8], raw_idx: usize, clip_amount: usize) -> ClippedRecordInfo {
        let view = RawRecordView::new(raw);
        let flg = view.flags();
        let is_reverse = flg & flags::REVERSE != 0;
        let clip_from_start = is_reverse; // negative strand ⟹ clip from start

        let original_ops = bam_fields::get_cigar_ops(raw);
        let (clipped_cigar, ref_bases_consumed) =
            bam_fields::clip_cigar_ops_raw(&original_ops, clip_amount, clip_from_start);

        let original_seq_len = view.l_seq() as usize;
        let clipped_seq_len = original_seq_len.saturating_sub(clip_amount);

        // 1-based alignment start, adjusted for start-clipping
        let pos_0based = view.pos();
        debug_assert!(
            pos_0based >= 0,
            "build_clipped_info called on unmapped record (pos={pos_0based})"
        );
        let adjusted_pos = if clip_from_start {
            (pos_0based + 1) as usize + ref_bases_consumed
        } else {
            (pos_0based + 1) as usize
        };

        ClippedRecordInfo {
            raw_idx,
            clip_amount,
            clip_from_start,
            clipped_seq_len,
            clipped_cigar,
            adjusted_pos,
            flags: flg,
        }
    }

    /// Dummy `ClippedRecordInfo` used as a swap placeholder during downsample.
    fn dummy_info() -> ClippedRecordInfo {
        ClippedRecordInfo {
            raw_idx: 0,
            clip_amount: 0,
            clip_from_start: false,
            clipped_seq_len: 0,
            clipped_cigar: Vec::new(),
            adjusted_pos: 0,
            flags: 0,
        }
    }

    /// Which of `names` to keep when capping at `max_reads`, lowest-ranking first.
    ///
    /// The one implementation of codec's cap rule: rank each read name with
    /// [`fgumi_raw_bam::hash::fgbio_read_name_rank`], then hand the ranks to
    /// [`select_lowest_ranking`]. Every caller — `consensus_reads_raw` via
    /// [`Self::keep_indices_for_infos`], and the cap tests via the same function — goes through
    /// here, so a test cannot pass against a ranking that production does not use.
    ///
    /// Ranking here rather than stamping every `ClippedRecordInfo` at construction keeps the
    /// hash inside the caller's own `max_reads_per_strand` guard: an uncapped run — the default
    /// — does no hashing at all, and the rank cannot go stale or be left unstamped.
    fn keep_indices_by_name_rank<'a>(
        names: impl Iterator<Item = &'a [u8]>,
        max_reads: usize,
    ) -> Vec<usize> {
        let ranks: Vec<i32> = names.map(fgbio_read_name_rank).collect();
        select_lowest_ranking(&ranks, max_reads)
    }

    /// Which of `infos` to keep when capping at `max_reads`.
    ///
    /// The production form of [`Self::keep_indices_by_name_rank`]. A `ClippedRecordInfo` carries
    /// no read name, only a `raw_idx` back into `records`, so resolving that index is part of the
    /// rule and not incidental plumbing: resolving it wrongly — by position, or to a fixed record
    /// — makes every rank tie and selection falls back to input order, which is the behaviour
    /// this ranking replaces. Kept as a named function so that mapping is directly testable.
    fn keep_indices_for_infos(
        records: &[RawRecord],
        infos: &[ClippedRecordInfo],
        max_reads: usize,
    ) -> Vec<usize> {
        Self::keep_indices_by_name_rank(
            infos.iter().map(|info| RawRecordView::new(records[info.raw_idx].as_ref()).read_name()),
            max_reads,
        )
    }

    /// Reduces `infos` in place to the `max_reads` lowest-ranking records, keeping input order.
    ///
    /// A no-op when the strand is already at or below the cap.
    /// Caps `infos` to the `max_reads` lowest-ranking reads, returning the number discarded so
    /// the caller can count them as `Downsampled` rejections (fgumi#724).
    fn cap_infos_to_lowest_ranking(
        records: &[RawRecord],
        infos: &mut Vec<ClippedRecordInfo>,
        max_reads: usize,
    ) -> usize {
        if infos.len() <= max_reads {
            return 0;
        }
        let dropped = infos.len() - max_reads;
        let keep = Self::keep_indices_for_infos(records, infos, max_reads);
        // Move the survivors out rather than cloning: a clipped CIGAR owns a heap buffer, and
        // families reaching here are by definition larger than the cap.
        let mut kept: Vec<ClippedRecordInfo> =
            keep.iter().map(|&i| std::mem::replace(&mut infos[i], Self::dummy_info())).collect();
        std::mem::swap(infos, &mut kept);
        dropped
    }

    /// The raw-record indices behind both strands' reads, R1s first then R2s.
    ///
    /// Every whole-family reject reason counts `r1_infos.len() + r2_infos.len()` records;
    /// this is the same set expressed as indices, so [`Self::reject_records_at`] can also
    /// route them to the `--rejects` output. A `ClippedRecordInfo` is never shared between
    /// the two strands, so the indices cannot repeat.
    fn strand_raw_indices<'a>(
        r1_infos: &'a [ClippedRecordInfo],
        r2_infos: &'a [ClippedRecordInfo],
    ) -> impl Iterator<Item = usize> + 'a {
        r1_infos.iter().chain(r2_infos.iter()).map(|info| info.raw_idx)
    }

    /// Filter `ClippedRecordInfo`s to the most common alignment pattern.
    fn filter_to_most_common_alignment_raw(
        &mut self,
        infos: Vec<ClippedRecordInfo>,
    ) -> Vec<ClippedRecordInfo> {
        if infos.len() < 2 {
            return infos;
        }

        let mut indexed: Vec<IndexedSourceRead> = infos
            .iter()
            .enumerate()
            .map(|(i, info)| {
                let mut cigar = bam_fields::simplify_cigar_from_raw(&info.clipped_cigar);
                if info.flags & flags::REVERSE != 0 {
                    cigar.reverse();
                }
                (i, info.clipped_seq_len, cigar)
            })
            .collect();

        indexed.sort_by_key(|&(_, len, _)| std::cmp::Reverse(len));

        let best_indices = select_most_common_alignment_group(&indexed);

        let best_set: std::collections::HashSet<usize> = best_indices.into_iter().collect();

        // The minority reads are dropped from a family that usually still consenses, so
        // they must be routed to the --rejects output and not merely counted (#751).
        let rejected: Vec<usize> = infos
            .iter()
            .enumerate()
            .filter(|(i, _)| !best_set.contains(i))
            .map(|(_, info)| info.raw_idx)
            .collect();
        if !rejected.is_empty() {
            self.reject_records_at(rejected, CallerRejectionReason::MinorityAlignment);
        }

        infos
            .into_iter()
            .enumerate()
            .filter(|(i, _)| best_set.contains(i))
            .map(|(_, info)| info)
            .collect()
    }

    /// Phase check using `ClippedRecordInfo`.
    ///
    /// Mirrors `CodecConsensusCaller.scala:221-231`: the overlap is in phase when the two
    /// reads' query-space distances to the window's start and end agree.
    ///
    /// # Out-of-range boundaries
    ///
    /// fgbio reads the two boundaries with htsjdk's
    /// `SAMRecord.getReadPositionAtReferencePosition`, which returns `0` — a value, not
    /// "undefined" — for a reference position outside the alignment, and then does
    /// arithmetic on that `0`. The predicate mirrors that by substituting `0` for an
    /// out-of-range boundary rather than failing closed on it; failing closed instead
    /// banked families under `IndelErrorBetweenStrands` where fgbio reports
    /// `ClipOverlapFailed` (fulcrumgenomics/fgumi#749), with the verdicts agreeing
    /// throughout.
    ///
    /// In default mode the caller clamps the window to a nonempty reference intersection,
    /// independently of `min_duplex_length`, so both boundaries lie inside both reads — where
    /// every reference position resolves, deletions included,
    /// since the lookups pass `return_last_base_if_deleted`. The substitution is kept
    /// because this is a predicate over two arbitrary boundaries and has no business
    /// panicking on one, and because it is what makes it fgbio's predicate rather than a
    /// stricter one.
    fn check_overlap_phase_raw(
        r1: &ClippedRecordInfo,
        r2: &ClippedRecordInfo,
        overlap_start: usize,
        overlap_end: usize,
    ) -> bool {
        let r1s = bam_fields::read_pos_at_ref_pos_raw(
            &r1.clipped_cigar,
            r1.adjusted_pos,
            overlap_start,
            true,
        );
        let r2s = bam_fields::read_pos_at_ref_pos_raw(
            &r2.clipped_cigar,
            r2.adjusted_pos,
            overlap_start,
            true,
        );
        let r1e = bam_fields::read_pos_at_ref_pos_raw(
            &r1.clipped_cigar,
            r1.adjusted_pos,
            overlap_end,
            true,
        );
        let r2e = bam_fields::read_pos_at_ref_pos_raw(
            &r2.clipped_cigar,
            r2.adjusted_pos,
            overlap_end,
            true,
        );

        // htsjdk's out-of-range sentinel; see the doc comment above. Both differences are
        // between two non-negative `i64`s, so neither can overflow.
        let read_pos_or_sentinel =
            |pos: Option<usize>| -> i64 { pos.map_or(0, |p| i64::try_from(p).unwrap_or(i64::MAX)) };

        (read_pos_or_sentinel(r1s) - read_pos_or_sentinel(r2s))
            == (read_pos_or_sentinel(r1e) - read_pos_or_sentinel(r2e))
    }

    /// Compute consensus length from `ClippedRecordInfo`.
    fn compute_consensus_length_raw(
        pos_info: &ClippedRecordInfo,
        neg_info: &ClippedRecordInfo,
        overlap_end: usize,
    ) -> Option<usize> {
        let pos_read_pos = bam_fields::read_pos_at_ref_pos_raw(
            &pos_info.clipped_cigar,
            pos_info.adjusted_pos,
            overlap_end,
            false,
        )?;
        let neg_read_pos = bam_fields::read_pos_at_ref_pos_raw(
            &neg_info.clipped_cigar,
            neg_info.adjusted_pos,
            overlap_end,
            false,
        )?;

        Some(pos_read_pos + neg_info.clipped_seq_len - neg_read_pos)
    }

    /// Pads a single-strand consensus to a new length.
    /// If `pad_left` is true, pads on the left (prepends), otherwise on the right (appends).
    /// This matches fgbio's `VanillaConsensusRead.padded` method.
    ///
    /// # Lowercase 'n' for padding
    ///
    /// Uses lowercase 'n' (`NO_CALL_BASE_LOWER`) for padding bases to match fgbio behavior.
    /// These padded bases may be reverse complemented later (see `reverse_complement_ss`),
    /// and `dna::complement_base` preserves the lowercase 'n' through that operation.
    /// This is specific to CODEC - simplex/duplex use uppercase 'N' for no-call bases.
    fn pad_consensus(
        ss: &SingleStrandConsensus,
        new_length: usize,
        pad_left: bool,
    ) -> SingleStrandConsensus {
        let current_len = ss.bases.len();
        if new_length <= current_len {
            return ss.clone();
        }

        let pad_len = new_length - current_len;
        let pad_bases = vec![NO_CALL_BASE_LOWER; pad_len]; // Use lowercase 'n' to match fgbio
        let pad_quals = vec![0u8; pad_len];
        let pad_depths = vec![0u16; pad_len];
        let pad_errors = vec![0u16; pad_len];

        let (bases, quals, depths, errors) = if pad_left {
            (
                [pad_bases, ss.bases.clone()].concat(),
                [pad_quals, ss.quals.clone()].concat(),
                [pad_depths, ss.depths.clone()].concat(),
                [pad_errors, ss.errors.clone()].concat(),
            )
        } else {
            (
                [ss.bases.clone(), pad_bases].concat(),
                [ss.quals.clone(), pad_quals].concat(),
                [ss.depths.clone(), pad_depths].concat(),
                [ss.errors.clone(), pad_errors].concat(),
            )
        };

        SingleStrandConsensus {
            bases,
            quals,
            depths,
            errors,
            raw_read_count: ss.raw_read_count,
            ref_start: ss.ref_start,
            ref_end: ss.ref_end,
            is_negative_strand: ss.is_negative_strand,
        }
    }

    /// Builds duplex consensus from two query-based single-strand consensuses.
    /// The two SS consensuses should already be padded to the same length.
    ///
    /// Single-strand positions (where only one strand has data) preserve their
    /// original qualities from the single-strand consensus, matching fgbio's behavior.
    ///
    /// Returns the consensus together with the [`DuplexBaseTally`] it would
    /// contribute to `CodecConsensusStats`, without filtering disagreements. The deltas are
    /// returned rather than applied here so the caller can fold them in only after the output
    /// record is emitted (see
    /// `consensus_reads_raw`) — a molecule that computes a consensus but fails to write
    /// it must not advance the emitted-base counters.
    fn build_duplex_consensus_from_padded(
        ss_a: &SingleStrandConsensus,
        ss_b: &SingleStrandConsensus,
    ) -> (SingleStrandConsensus, DuplexBaseTally) {
        let len = ss_a.bases.len();
        assert_eq!(ss_b.bases.len(), len, "Padded consensuses must be the same length");

        let mut bases = vec![NO_CALL_BASE; len];
        let mut quals: Vec<PhredScore> = vec![MIN_PHRED; len];
        let mut depths = vec![0u16; len];
        let mut errors = vec![0u16; len];

        let mut duplex_disagreements = 0usize;
        let mut duplex_bases_count = 0usize;

        for pos_idx in 0..len {
            let ba = ss_a.bases[pos_idx];
            let qa = ss_a.quals[pos_idx];
            let da = ss_a.depths[pos_idx];
            let ea = ss_a.errors[pos_idx];

            let bb = ss_b.bases[pos_idx];
            let qb = ss_b.quals[pos_idx];
            let db = ss_b.depths[pos_idx];
            let eb = ss_b.errors[pos_idx];

            // Check if this is a duplex position (both strands have data)
            // Match fgbio's logic: only check if base is N/n (padding), not quality
            // fgbio doesn't check qual > 0 here - it uses whatever qualities are present
            let a_has_data = ba != NO_CALL_BASE && ba != NO_CALL_BASE_LOWER;
            let b_has_data = bb != NO_CALL_BASE && bb != NO_CALL_BASE_LOWER;

            let (duplex_base, duplex_qual, depth, error) = match (a_has_data, b_has_data) {
                (true, true) => {
                    // Both strands have a base at this position - duplex region
                    duplex_bases_count += 1;
                    let (raw_base, raw_qual) = if ba == bb {
                        // Agreement - sum qualities, cap to 93
                        (ba, min(93, u16::from(qa) + u16::from(qb)) as u8)
                    } else if qa > qb {
                        // Disagreement - take higher quality base, subtract qualities
                        duplex_disagreements += 1;
                        // Cap to minimum 2 (matching fgbio's PhredScore.cap)
                        (ba, max(MIN_PHRED, qa.saturating_sub(qb)))
                    } else if qb > qa {
                        duplex_disagreements += 1;
                        // Cap to minimum 2 (matching fgbio's PhredScore.cap)
                        (bb, max(MIN_PHRED, qb.saturating_sub(qa)))
                    } else {
                        // Equal quality disagreement
                        // IMPORTANT: fgbio sets rawBase = aBase (not N!) even though the final
                        // base will be masked to N due to low quality. The error calculation
                        // uses rawBase (aBase), not the final masked base.
                        duplex_disagreements += 1;
                        (ba, MIN_PHRED) // Use aBase (ba), not N!
                    };

                    // Mask to N if quality is MinValue (2), matching fgbio's logic
                    let (final_base, final_qual) = if raw_qual == MIN_PHRED {
                        (NO_CALL_BASE, MIN_PHRED)
                    } else {
                        (raw_base, raw_qual)
                    };

                    // Calculate errors matching fgbio's logic:
                    // - When bases agree: sum of both errors
                    // - When bases disagree: count errors from the chosen strand + non-errors from other strand
                    //   (because the non-errors from the other strand now disagree with the consensus)
                    // Sum in `i64` (each term is a `u16` per-base count) and saturate at the
                    // `Short` ceiling via the shared combine-step cap: single-strand errors are
                    // already Short-capped at push, so this is a defensive bound (a raw `ea + eb`
                    // on `u16` would overflow if a strand ever exceeded the ceiling).
                    let duplex_error = if ba == bb {
                        // Agreement: sum errors from both strands
                        i64::from(ea) + i64::from(eb)
                    } else if ba == raw_base {
                        // We chose A's base (including equal quality disagreements where fgbio uses aBase)
                        // Count A's errors + B's non-errors (which now disagree with consensus)
                        i64::from(ea) + i64::from(db.saturating_sub(eb))
                    } else {
                        // We chose B's base: count B's errors + A's non-errors
                        i64::from(eb) + i64::from(da.saturating_sub(ea))
                    };
                    let duplex_error = clamp_combined_error_to_fgbio_short(duplex_error);

                    // Per-base duplex depth = sum of each strand's per-base depth,
                    // each CAPPED at fgbio's `Short` ceiling first (fgbio's
                    // `min(da,32767) + min(db,32767)`). Capping before the sum both
                    // matches fgbio and keeps the total within u16 for very deep
                    // families (a raw `da + db` u16 sum can overflow past 65535).
                    let duplex_depth = u16::try_from(
                        clamp_per_base_to_fgbio_short(da) + clamp_per_base_to_fgbio_short(db),
                    )
                    .expect("two Short-capped depths sum to at most 65534, which fits u16");
                    (final_base, final_qual, duplex_depth, duplex_error)
                }
                (true, false) => {
                    // Only A has data - single-strand from A
                    // Mask to N if quality is MinValue (2), matching fgbio's behavior
                    if qa == MIN_PHRED {
                        (NO_CALL_BASE, MIN_PHRED, da, ea)
                    } else {
                        (ba, qa, da, ea)
                    }
                }
                (false, true) => {
                    // Only B has data - single-strand from B
                    // Mask to N if quality is MinValue (2), matching fgbio's behavior
                    if qb == MIN_PHRED {
                        (NO_CALL_BASE, MIN_PHRED, db, eb)
                    } else {
                        (bb, qb, db, eb)
                    }
                }
                (false, false) => {
                    // Neither has data - N
                    // fgbio still calculates errors for these positions:
                    // since both bases are the same (N == N), errors = a.errors + b.errors.
                    // Same shared combine-step cap as the duplex branch above.
                    let duplex_error =
                        clamp_combined_error_to_fgbio_short(i64::from(ea) + i64::from(eb));
                    (NO_CALL_BASE, MIN_PHRED, 0, duplex_error)
                }
            };

            // Apply fgbio's NoCall masking: if EITHER original strand base is NoCall (uppercase 'N'),
            // mask the final result to N. This is applied AFTER the rawBase calculation.
            // Note: fgbio only considers uppercase 'N' as NoCall, not lowercase 'n' (which is used for padding).
            let (duplex_base, duplex_qual) = if ba == NO_CALL_BASE || bb == NO_CALL_BASE {
                (NO_CALL_BASE, MIN_PHRED)
            } else {
                (duplex_base, duplex_qual)
            };

            bases[pos_idx] = duplex_base;
            quals[pos_idx] = duplex_qual;
            depths[pos_idx] = depth;
            errors[pos_idx] = error;
        }

        let tally = DuplexBaseTally {
            bases_emitted: duplex_bases_count as u64,
            disagreement_bases: duplex_disagreements as u64,
        };

        (
            SingleStrandConsensus {
                bases,
                quals,
                depths,
                errors,
                raw_read_count: ss_a.raw_read_count + ss_b.raw_read_count,
                ref_start: 0,
                ref_end: len.saturating_sub(1),
                is_negative_strand: ss_a.is_negative_strand,
            },
            tally,
        )
    }

    /// Checks disagreement limits independently of the minimum supported duplex length.
    /// Returns the recoverable count/rate error without changing emitted counters.
    fn check_duplex_disagreement(
        &self,
        tally: &DuplexBaseTally,
    ) -> std::result::Result<(), CodecConsensusError> {
        if tally.bases_emitted > 0 {
            if tally.disagreement_bases > self.options.max_duplex_disagreements as u64 {
                return Err(CodecConsensusError::DuplexDisagreementCount {
                    disagreements: tally.disagreement_bases as usize,
                });
            }
            let rate = tally.disagreement_bases as f64 / tally.bases_emitted as f64;
            if rate > self.options.max_duplex_disagreement_rate {
                return Err(CodecConsensusError::DuplexDisagreementRate { rate });
            }
        }
        Ok(())
    }

    /// Masks consensus qualities for query-based consensus, matching fgbio's
    /// `CodecConsensusCaller.maskCodecConsensusQuals`.
    ///
    /// Two masks are applied in fgbio's order:
    /// 1. **Outer bases** (`--outer-bases-qual`): the first/last `outer_bases_length` qualities are
    ///    **assigned** the outer quality (not `min`-ed) so the mask can raise as well as lower.
    /// 2. **Single-strand regions** (`--single-strand-qual`): positions where either padded strand
    ///    lacks coverage are assigned the single-strand quality. "Lacks coverage" is represented by
    ///    lowercase `n` padding (`NO_CALL_BASE_LOWER`) OR an uppercase `N` no-call, matching fgbio's
    ///    `a(i)∈{n,N} || b(i)∈{n,N}` check.
    ///
    /// Outer masking runs first so single-strand masking wins where the two regions overlap.
    fn mask_consensus_quals_query_based(
        &self,
        mut consensus: SingleStrandConsensus,
        padded_r1: &SingleStrandConsensus,
        padded_r2: &SingleStrandConsensus,
    ) -> SingleStrandConsensus {
        let len = consensus.quals.len();

        // 1. Outer bases: assign the outer quality to the first/last `outer_bases_length` bases.
        if self.options.outer_bases_length > 0
            && let Some(outer_qual) = self.options.outer_bases_qual
        {
            let last_idx = len.saturating_sub(1);
            for i in 0..min(self.options.outer_bases_length, len) {
                consensus.quals[i] = outer_qual;
                consensus.quals[last_idx - i] = outer_qual;
            }
        }

        // 2. Single-strand regions: assign the single-strand quality where either strand lacks
        //    coverage. Lowercase `n` padding must count here — otherwise the single-strand tails
        //    (the exact target of `--single-strand-qual`) are never masked (CODEC3-05).
        if let Some(ss_qual) = self.options.single_strand_qual {
            for idx in 0..len {
                let a = padded_r1.bases.get(idx).copied().unwrap_or(NO_CALL_BASE);
                let b = padded_r2.bases.get(idx).copied().unwrap_or(NO_CALL_BASE);
                let a_is_n = a == NO_CALL_BASE || a == NO_CALL_BASE_LOWER;
                let b_is_n = b == NO_CALL_BASE || b == NO_CALL_BASE_LOWER;
                if a_is_n || b_is_n {
                    consensus.quals[idx] = ss_qual;
                }
            }
        }

        consensus
    }

    /// Writes the read name of the next consensus record into the reusable buffer.
    ///
    /// Records carrying a UMI are named `"<prefix>:<umi>"`, matching the vanilla and duplex
    /// callers; records without one fall back to a running counter so every emitted name is
    /// still unique.
    fn write_read_name(&mut self, umi: Option<&str>) {
        self.consensus_counter += 1;
        if let Some(umi_str) = umi {
            write_consensus_read_name(&mut self.read_name_buf, &self.read_name_prefix, umi_str);
        } else {
            use std::io::Write as _;
            self.read_name_buf.clear();
            write!(&mut self.read_name_buf, "{}:{}", self.read_name_prefix, self.consensus_counter)
                .expect("writing to a Vec<u8> cannot fail");
        }
    }

    /// Builds the output record from the consensus and writes raw bytes into `output`.
    ///
    /// # Errors
    ///
    /// Returns an error if the `<prefix>:<UMI>` read name exceeds BAM's
    /// 254-byte limit, which an over-long input-derived `umi` can cause.
    #[expect(
        clippy::too_many_arguments,
        reason = "all_records needed separately from source_raws for UMI consensus"
    )]
    fn build_output_record_into(
        &mut self,
        output: &mut ConsensusOutput,
        consensus: &SingleStrandConsensus,
        ss_a: &SingleStrandConsensus,
        ss_b: &SingleStrandConsensus,
        umi: Option<&str>,
        source_raws: &[&[u8]],
        all_records: &[RawRecord],
    ) -> Result<()> {
        // Generate read name - use ':' delimiter to match fgbio format
        self.write_read_name(umi);

        // Codec always outputs unmapped fragments
        let flag = flags::UNMAPPED;

        // The UMI comes from the input BAM, so an over-long name is bad data, not a bug:
        // return an error rather than panicking partway through writing the output, naming
        // the offending read so the failing molecule is findable in a batch run.
        self.bam_builder
            .try_build_record(&self.read_name_buf, flag, &consensus.bases, &consensus.quals)
            .with_context(|| consensus_read_name_too_long_context(&self.read_name_buf))?;

        // RG tag
        self.bam_builder.append_string_tag(SamTag::RG, self.read_group_id.as_bytes());

        // MI tag
        if let Some(umi_str) = umi {
            self.bam_builder.append_string_tag(SamTag::MI, umi_str.as_bytes());
        }

        // Duplex consensus tags (cD, cM, cE)
        // fgbio calculates these from totalDepths = ab.depths + ba.depths (sum of SS depths),
        // NOT from the duplex consensus depths
        // fgbio caps each strand's per-base depth at the `Short` ceiling *before* summing
        // (`totalDepths(i) = min(abD_i,32767) + min(baD_i,32767)`), then derives cD/cM
        // (max/min) and the cE denominator (sum) from those capped values.
        let total_depths: Vec<i32> = ss_a
            .depths
            .iter()
            .zip(ss_b.depths.iter())
            .map(|(&a, &b)| clamp_per_base_to_fgbio_short(a) + clamp_per_base_to_fgbio_short(b))
            .collect();
        let total_depth = total_depths.iter().copied().max().unwrap_or(0);
        let min_depth = total_depths.iter().copied().min().unwrap_or(0);
        // Cap each per-base duplex error at the `Short` ceiling before summing, matching fgbio's
        // capped `duplexConsensus.errors` `Array[Short]` (cE = errors.sum / totalDepths.sum).
        let total_errors: usize =
            consensus.errors.iter().map(|&e| clamp_per_base_to_fgbio_short(e) as usize).sum();
        // Accumulate in `usize` (not `i32`), matching the aD/bD strand totals below and the
        // vanilla (`u64`) / duplex (`i64`) callers: each per-base value is Short-capped (<=65534),
        // so a very long consensus could otherwise overflow a 32-bit sum.
        let total_bases: usize = total_depths.iter().map(|&d| d as usize).sum();
        let error_rate =
            if total_bases > 0 { total_errors as f32 / total_bases as f32 } else { 0.0 };

        self.bam_builder.append_int_tag(SamTag::CD, total_depth);
        self.bam_builder.append_int_tag(SamTag::CM, min_depth);
        self.bam_builder.append_float_tag(SamTag::CE, error_rate);

        // AB strand tags (aD, aM, aE) -- per-base depth capped at the `Short` ceiling
        // before max/min/sum, matching fgbio's `abConsensus.depths` (`Array[Short]`).
        let a_depths_capped: Vec<i32> =
            ss_a.depths.iter().map(|&d| clamp_per_base_to_fgbio_short(d)).collect();
        let a_max_depth = a_depths_capped.iter().copied().max().unwrap_or(0);
        let a_min_depth = a_depths_capped.iter().copied().min().unwrap_or(0);
        // Per-base error also capped at the `Short` ceiling, matching fgbio's `abConsensus.errors`.
        let a_total_errors: usize =
            ss_a.errors.iter().map(|&e| clamp_per_base_to_fgbio_short(e) as usize).sum();
        let a_total_bases: usize = a_depths_capped.iter().map(|&d| d as usize).sum();
        let a_error_rate =
            if a_total_bases > 0 { a_total_errors as f32 / a_total_bases as f32 } else { 0.0 };

        self.bam_builder.append_int_tag(SamTag::AD, a_max_depth);
        self.bam_builder.append_int_tag(SamTag::AM, a_min_depth);
        self.bam_builder.append_float_tag(SamTag::AE, a_error_rate);

        // BA strand tags (bD, bM, bE) -- same per-base `Short`-ceiling cap as AB.
        let b_depths_capped: Vec<i32> =
            ss_b.depths.iter().map(|&d| clamp_per_base_to_fgbio_short(d)).collect();
        let b_max_depth = b_depths_capped.iter().copied().max().unwrap_or(0);
        let b_min_depth = b_depths_capped.iter().copied().min().unwrap_or(0);
        // Same `Short`-ceiling cap on the bE numerator as the AB strand above.
        let b_total_errors: usize =
            ss_b.errors.iter().map(|&e| clamp_per_base_to_fgbio_short(e) as usize).sum();
        let b_total_bases: usize = b_depths_capped.iter().map(|&d| d as usize).sum();
        let b_error_rate =
            if b_total_bases > 0 { b_total_errors as f32 / b_total_bases as f32 } else { 0.0 };

        self.bam_builder.append_int_tag(SamTag::BD, b_max_depth);
        self.bam_builder.append_int_tag(SamTag::BM, b_min_depth);
        self.bam_builder.append_float_tag(SamTag::BE, b_error_rate);

        // Per-base tags if enabled
        if self.options.produce_per_base_tags {
            // Per-base depth/error arrays - each value capped at fgbio's `Short`
            // ceiling (`Array[Short]`, i16::MAX = 32767) so a value above 32767
            // saturates rather than wrapping to a NEGATIVE i16 (see `capped_short_array`).
            // Mirrors the duplex caller and the scalar cD/aD/bD tags.
            let ad_array = capped_short_array(&ss_a.depths);
            let bd_array = capped_short_array(&ss_b.depths);
            self.bam_builder.append_i16_array_tag(SamTag::AD_BASES, &ad_array);
            self.bam_builder.append_i16_array_tag(SamTag::BD_BASES, &bd_array);

            let ae_array = capped_short_array(&ss_a.errors);
            let be_array = capped_short_array(&ss_b.errors);
            self.bam_builder.append_i16_array_tag(SamTag::AE_BASES, &ae_array);
            self.bam_builder.append_i16_array_tag(SamTag::BE_BASES, &be_array);

            // Single-strand consensus sequences
            self.bam_builder.append_string_tag(SamTag::AC, &ss_a.bases);
            self.bam_builder.append_string_tag(SamTag::BC_BASES, &ss_b.bases);

            // Single-strand consensus qualities - Phred+33 encoded
            self.bam_builder.append_phred33_string_tag(SamTag::AQ, &ss_a.quals);
            self.bam_builder.append_phred33_string_tag(SamTag::BQ, &ss_b.quals);
        }

        // Cell barcode tag - extract from the first source read carrying it.
        //
        // Unlike fgbio `CodecConsensusCaller` (which groups by MI only, then `require`s a single
        // distinct CB across the molecule and errors on conflict), fgumi groups reads by the
        // composite key `MI\tCB` (see `MiGroupIterator::with_cell_tag`, wired in `codec.rs`). Every
        // record reaching a single consensus group therefore already shares one cell barcode, so
        // fgbio's cross-barcode conflict guard is inapplicable here — an intentional single-cell
        // divergence, not a missing check (CODEC3-07). Because the group is CB-homogeneous, taking
        // the first present value is unambiguous.
        if let Some(cell_tag) = &self.options.cell_tag {
            let cell_tag_bytes: [u8; 2] = [cell_tag.as_ref()[0], cell_tag.as_ref()[1]];
            for raw in source_raws {
                if let Some(cell_bc) = RawRecordView::new(raw).tags().find_string(cell_tag_bytes)
                    && !cell_bc.is_empty()
                {
                    self.bam_builder.append_string_tag(cell_tag_bytes, cell_bc);
                    break;
                }
            }
        }

        // Realign-window tag: the union of the source reads' windows.
        if let Some(value) = union_realign_windows(source_raws)? {
            self.bam_builder.append_string_tag(SamTag::RW, &value);
        }

        // RX tag (UmiBases) - extract from all records in the MI group and build consensus.
        // This uses all_records (not just filtered source_raws) to match fgbio, which
        // includes reads excluded from sequence consensus (non-FR, etc.) when building the
        // UMI consensus. Unlike fgbio, where the group has a mapped pair, only the reads of
        // mapped pairs are used, as in simplex and duplex.
        let umi_source = crate::umi_source_filter(all_records.iter().map(RawRecord::flags));
        let umis: Vec<String> = all_records
            .iter()
            .filter(|raw| umi_source(raw.flags()))
            .filter_map(|raw| {
                RawRecordView::new(raw)
                    .tags()
                    .find_string(SamTag::RX)
                    .and_then(|b| String::from_utf8(b.to_vec()).ok())
            })
            .collect();

        if !umis.is_empty() {
            let consensus_umi = consensus_umis(&umis);
            if !consensus_umi.is_empty() {
                self.bam_builder.append_string_tag(SamTag::RX, consensus_umi.as_bytes());
            }
        }

        // Write the completed record with block_size prefix
        self.bam_builder.write_with_block_size(&mut output.data);
        output.count += 1;

        Ok(())
    }

    /// Rejects a count of records with the given reason (without storing the actual records)
    fn reject_records_count(&mut self, count: usize, reason: CallerRejectionReason) {
        *self.stats.rejection_reasons.entry(reason).or_insert(0) += count;
        self.stats.reads_filtered += count as u64;
    }

    /// Rejects the records at `indices` (positions in the group's record slice) with the
    /// given reason: counts them, and marks them for the `--rejects` output.
    ///
    /// Every counted rejection goes through here so the rejects BAM reconciles with
    /// `--stats` — a reason counted without marking is a read that `raw_reads_rejected`
    /// reports and the rejects BAM silently omits, which is what issue #751 describes.
    /// Marking is a no-op when reject tracking is off, because `reject_mask` is then empty.
    fn reject_records_at(
        &mut self,
        indices: impl IntoIterator<Item = usize>,
        reason: CallerRejectionReason,
    ) {
        let mut count = 0usize;
        for index in indices {
            count += 1;
            if let Some(marked) = self.reject_mask.get_mut(index) {
                *marked = true;
            } else {
                // Out of range is expected only when tracking is off, where the mask is
                // deliberately empty. With tracking on the mask spans the whole group, so an
                // out-of-range index would be a record counted in `--stats` and silently
                // omitted from the rejects BAM — the exact divergence this method prevents.
                debug_assert!(
                    !self.track_rejects,
                    "reject index {index} is outside the group's reject mask"
                );
            }
        }
        self.reject_records_count(count, reason);
    }

    /// Moves every record marked by [`Self::reject_records_at`] into the pending
    /// `--rejects` buffer, in input order, and resets the mark for the next group.
    ///
    /// Takes the group by value so the marked records' bytes are moved rather than copied.
    /// The buffer is drained by the caller after each group (single-threaded) or each batch
    /// (pipeline mode), so it never grows past what is already resident.
    fn drain_marked_rejects(&mut self, records: Vec<RawRecord>) {
        for (index, record) in records.into_iter().enumerate() {
            if self.reject_mask.get(index).copied().unwrap_or(false) {
                self.rejected_reads.push(record.into_inner());
            }
        }
        self.reject_mask.clear();
    }

    /// Calls consensus and returns a typed [`CodecConsensusError`] so callers can
    /// distinguish recoverable duplex disagreements (see
    /// [`CodecConsensusError::is_duplex_disagreement`]) from fatal failures
    /// without matching on `to_string()` substrings.
    ///
    /// # Errors
    ///
    /// Returns [`CodecConsensusError::DuplexDisagreementCount`] or
    /// [`CodecConsensusError::DuplexDisagreementRate`] when the consensus
    /// exceeds the configured disagreement thresholds (recoverable), or
    /// [`CodecConsensusError::Other`] for any other failure (fatal).
    pub fn consensus_reads_typed(
        &mut self,
        records: Vec<RawRecord>,
    ) -> std::result::Result<ConsensusOutput, CodecConsensusError> {
        let result = self.consensus_reads_raw(&records);
        // Route to the --rejects output exactly the records `consensus_reads_raw` counted
        // as rejected, whether the whole group failed, the group hit a (recoverable)
        // duplex disagreement, or individual reads were dropped from a group that still
        // consensed. Mirrors fgbio's `rejectRecords`, which tags, counts and writes the
        // same set in one step, so the rejects BAM and `--stats` cannot disagree (#751).
        //
        // This deliberately replaces a blanket "on `result.count == 0`, dump every record in
        // the group" pass. That pass covered the counted rejects only by coincidence (their
        // counts happen to sum to the group size), it double-wrote any read this method now
        // routes at its own site, and it also emitted reads nothing counted -- which is what
        // made the two outputs disagree in the first place. Records that reach the caller and
        // are neither used nor counted (secondary/supplementary alignments, which the `codec`
        // command already drops before grouping, and reads dropped by the `--max-reads` cap)
        // are therefore not written, matching fgbio, which leaves both outside its rejects
        // BAM as well.
        if self.track_rejects {
            self.drain_marked_rejects(records);
        }
        result
    }
}

/// Implementation of the `ConsensusCaller` trait for CODEC consensus calling.
///
/// This allows `CodecConsensusCaller` to be used polymorphically with other
/// consensus callers (e.g., `VanillaUmiConsensusCaller`, `DuplexConsensusCaller`).
/// The typed-error entry point is [`CodecConsensusCaller::consensus_reads_typed`].
impl ConsensusCaller for CodecConsensusCaller {
    fn consensus_reads(&mut self, records: Vec<RawRecord>) -> Result<ConsensusOutput> {
        self.consensus_reads_typed(records).map_err(anyhow::Error::from)
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "read counts will not exceed usize on any supported platform"
    )]
    fn total_reads(&self) -> usize {
        self.stats.total_input_reads as usize
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "read counts will not exceed usize on any supported platform"
    )]
    fn total_filtered(&self) -> usize {
        self.stats.reads_filtered as usize
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "read counts will not exceed usize on any supported platform"
    )]
    fn consensus_reads_constructed(&self) -> usize {
        self.stats.consensus_reads_generated as usize
    }

    #[expect(
        clippy::cast_possible_truncation,
        reason = "read counts will not exceed usize on any supported platform"
    )]
    fn statistics(&self) -> ConsensusCallingStats {
        ConsensusCallingStats {
            total_reads: self.stats.total_input_reads as usize,
            consensus_reads: self.stats.consensus_reads_generated as usize,
            filtered_reads: self.stats.reads_filtered as usize,
            rejection_reasons: self.stats.rejection_reasons.clone(),
            ..ConsensusCallingStats::new()
        }
    }

    fn log_statistics(&self) {
        let stats = &self.stats;
        log::info!("CODEC Consensus Calling Statistics:");
        log::info!("  Total input reads: {}", stats.total_input_reads);
        log::info!("  Consensus reads generated: {}", stats.consensus_reads_generated);
        log::info!("  Reads filtered: {}", stats.reads_filtered);
        log::info!("  Consensus bases emitted: {}", stats.consensus_bases_emitted);
        log::info!("  Duplex bases emitted: {}", stats.consensus_duplex_bases_emitted);
        log::info!("  Duplex disagreement rate: {:.4}%", stats.duplex_disagreement_rate() * 100.0);
        if !stats.rejection_reasons.is_empty() {
            log::info!("  Rejection reasons:");
            for (reason, count) in &stats.rejection_reasons {
                log::info!("    {reason:?}: {count}");
            }
        }
    }
}

/// Test-only bridge methods for calling the raw-byte pipeline with pre-built `RawRecord`s.
#[cfg(test)]
impl CodecConsensusCaller {
    /// Delegate a batch of already-built [`RawRecord`]s to `consensus_reads`.
    ///
    /// # Errors
    ///
    /// Returns an error if consensus calling fails on the provided records.
    pub fn consensus_reads_from_sam_records(
        &mut self,
        recs: Vec<RawRecord>,
    ) -> Result<ConsensusOutput> {
        self.consensus_reads(recs)
    }
}

#[cfg(test)]
#[expect(
    clippy::must_use_candidate,
    clippy::needless_pass_by_value,
    clippy::cast_sign_loss,
    reason = "test-only methods use owned values and numeric casts"
)]
impl CodecConsensusCaller {
    /// Test-only wrapper: filter `RawRecord`s to most common alignment,
    /// returning the surviving records (index-stable relative to the input).
    pub fn filter_to_most_common_alignment(&mut self, recs: Vec<RawRecord>) -> Vec<RawRecord> {
        let infos: Vec<ClippedRecordInfo> =
            recs.iter().enumerate().map(|(i, raw)| Self::build_clipped_info(raw, i, 0)).collect();
        let filtered = self.filter_to_most_common_alignment_raw(infos);
        filtered.into_iter().map(|info| recs[info.raw_idx].clone()).collect()
    }

    /// Test-only wrapper: `read_pos_at_ref_pos` on a `RawRecord`.
    pub fn read_pos_at_ref_pos(
        rec: &RawRecord,
        ref_pos: usize,
        return_last_base_if_deleted: bool,
    ) -> Option<usize> {
        let cigar_ops = bam_fields::get_cigar_ops(rec);
        let alignment_start = (RawRecordView::new(rec).pos() + 1) as usize; // 1-based
        bam_fields::read_pos_at_ref_pos_raw(
            &cigar_ops,
            alignment_start,
            ref_pos,
            return_last_base_if_deleted,
        )
    }

    /// Test-only wrapper: `check_overlap_phase` on `RawRecord`s.
    pub fn check_overlap_phase(
        &self,
        r1: &RawRecord,
        r2: &RawRecord,
        overlap_start: usize,
        overlap_end: usize,
    ) -> bool {
        let info1 = Self::build_clipped_info(r1, 0, 0);
        let info2 = Self::build_clipped_info(r2, 1, 0);
        Self::check_overlap_phase_raw(&info1, &info2, overlap_start, overlap_end)
    }

    /// Test-only wrapper: `to_source_read_for_codec` on a `RawRecord`.
    pub(crate) fn to_source_read_for_codec(rec: &RawRecord, original_idx: usize) -> SourceRead {
        Self::to_source_read_for_codec_raw(rec, original_idx, 0, false, None)
    }

    /// Test-only wrapper: `compute_codec_consensus_length` on two `RawRecord`s.
    pub fn compute_codec_consensus_length(
        pos_rec: &RawRecord,
        neg_rec: &RawRecord,
        overlap_end: usize,
    ) -> Option<usize> {
        let info_pos = Self::build_clipped_info(pos_rec, 0, 0);
        let info_neg = Self::build_clipped_info(neg_rec, 1, 0);
        Self::compute_consensus_length_raw(&info_pos, &info_neg, overlap_end)
    }
}

#[cfg(test)]
#[expect(
    clippy::similar_names,
    reason = "test variables use domain-specific names like r1/r2, ad/bd"
)]
mod tests {
    use super::*;
    use fgumi_raw_bam::{
        CigarKind, ParsedBamRecord, RawRecordView, SamBuilder, testutil::encode_op,
    };
    use fgumi_sam::clipper::cigar_utils;
    use noodles::sam::alignment::record::cigar::op::Kind;
    use rstest::rstest;

    #[test]
    fn test_codec_caller_creation() {
        let options = CodecConsensusOptions::default();
        let caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        assert_eq!(caller.read_name_prefix, "codec");
        assert_eq!(caller.read_group_id, "RG1");
    }

    #[test]
    fn test_codec_options_defaults() {
        let options = CodecConsensusOptions::default();
        assert_eq!(options.min_reads_per_strand, 1);
        assert_eq!(options.min_duplex_length, 1);
        assert_eq!(options.min_input_base_quality, 10);
        assert_eq!(options.error_rate_pre_umi, 45);
        assert_eq!(options.error_rate_post_umi, 40);
    }

    #[test]
    fn test_empty_input() {
        let options = CodecConsensusOptions::default();
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let output =
            caller.consensus_reads_from_sam_records(Vec::new()).expect("failed to get output");
        assert_eq!(output.count, 0);
        assert_eq!(caller.stats.total_input_reads, 0);
    }

    #[test]
    fn test_reverse_complement() {
        assert_eq!(reverse_complement(b"ACGT"), b"ACGT".to_vec());
        assert_eq!(reverse_complement(b"AAAA"), b"TTTT".to_vec());
        assert_eq!(reverse_complement(b"ACGTN"), b"NACGT".to_vec());
        assert_eq!(reverse_complement(b""), b"".to_vec());
    }

    #[test]
    fn test_stats_duplex_disagreement_rate() {
        let mut stats = CodecConsensusStats::default();
        assert!(stats.duplex_disagreement_rate().abs() < f64::EPSILON);

        stats.consensus_duplex_bases_emitted = 100;
        stats.duplex_disagreement_base_count = 5;
        assert!((stats.duplex_disagreement_rate() - 0.05).abs() < 1e-6);
    }

    /// Helper function to create a test paired read as a `RawRecord`.
    #[expect(
        clippy::too_many_arguments,
        clippy::cast_possible_truncation,
        clippy::cast_possible_wrap,
        clippy::cast_sign_loss,
        reason = "test helper needs all parameters and uses casts for BAM position math"
    )]
    fn create_test_paired_read(
        name: &str,
        seq: &[u8],
        qual: &[u8],
        is_first: bool,
        is_reverse: bool,
        mate_is_reverse: bool,
        ref_start: usize,
        cigar_ops: &[(Kind, usize)],
    ) -> RawRecord {
        // PROPERLY_PAIRED flag (0x2) is not in the flags module, define locally.
        const PROPERLY_PAIRED: u16 = 0x2;

        // Build flags
        let mut flg: u16 = flags::PAIRED | PROPERLY_PAIRED;
        if is_first {
            flg |= flags::FIRST_SEGMENT;
        } else {
            flg |= flags::LAST_SEGMENT;
        }
        if is_reverse {
            flg |= flags::REVERSE;
        }
        if mate_is_reverse {
            flg |= flags::MATE_REVERSE;
        }

        // Encode CIGAR ops and calculate reference length consumed
        let mut ref_len = 0usize;
        let raw_cigar: Vec<u32> = cigar_ops
            .iter()
            .map(|(kind, len)| {
                let op_code: u32 = match kind {
                    Kind::Match => 0,
                    Kind::Insertion => 1,
                    Kind::Deletion => 2,
                    Kind::Skip => 3,
                    Kind::SoftClip => 4,
                    Kind::HardClip => 5,
                    Kind::Pad => 6,
                    Kind::SequenceMatch => 7,
                    Kind::SequenceMismatch => 8,
                };
                match kind {
                    Kind::Match
                    | Kind::SequenceMatch
                    | Kind::SequenceMismatch
                    | Kind::Deletion
                    | Kind::Skip => {
                        ref_len += len;
                    }
                    _ => {}
                }
                encode_op(op_code, *len)
            })
            .collect();

        // Calculate mate position and template length for FR pair detection.
        // Use a typical insert size of 200bp.
        let insert_size: i32 = 200;
        let (mate_pos_0based, tlen) = if is_reverse {
            // Read on reverse strand: mate should be before this read
            let mate_1based = (ref_start as i32 - insert_size + ref_len as i32).max(1) as usize;
            ((mate_1based - 1) as i32, -insert_size)
        } else {
            // Read on positive strand: mate should be after this read
            let mate_1based = ((ref_start as i32) + insert_size - (ref_len as i32)).max(1) as usize;
            ((mate_1based - 1) as i32, insert_size)
        };

        let mut b = SamBuilder::new();
        b.read_name(name.as_bytes())
            .ref_id(0)
            .pos((ref_start - 1) as i32)
            .mapq(60)
            .flags(flg)
            .cigar_ops(&raw_cigar)
            .sequence(seq)
            .qualities(qual)
            .mate_ref_id(0)
            .mate_pos(mate_pos_0based)
            .template_length(tlen);
        b.add_string_tag(SamTag::MI, b"UMI123");
        b.build()
    }

    #[test]
    fn test_filter_to_most_common_alignment() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        let options = CodecConsensusOptions::default();
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Create 3 reads with same CIGAR and 1 with different
        let reads = vec![
            create_test_paired_read(
                "r1",
                b"ACGT",
                b"####",
                true,
                false,
                true,
                100,
                &[(Kind::Match, 4)],
            ),
            create_test_paired_read(
                "r2",
                b"ACGT",
                b"####",
                true,
                false,
                true,
                100,
                &[(Kind::Match, 4)],
            ),
            create_test_paired_read(
                "r3",
                b"ACGT",
                b"####",
                true,
                false,
                true,
                100,
                &[(Kind::Match, 4)],
            ),
            create_test_paired_read(
                "r4",
                b"ACGT",
                b"####",
                true,
                false,
                true,
                100,
                &[(Kind::Match, 2), (Kind::Deletion, 1), (Kind::Match, 2)],
            ),
        ];

        let filtered = caller.filter_to_most_common_alignment(reads);
        assert_eq!(filtered.len(), 3);
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::MinorityAlignment),
            Some(&1)
        );
    }

    /// Tests deterministic tie-breaking when two groups have equal sizes.
    /// With CIGAR-based tie-breaking, the group with the "smaller" CIGAR wins.
    /// CIGAR comparison is done element-by-element: first by length, then by operation kind.
    /// This matches fgbio's filterToMostCommonAlignment behavior with deterministic tie-breaking.
    #[test]
    fn test_filter_to_most_common_alignment_tie_breaking() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        let options = CodecConsensusOptions::default();
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Create two groups with equal sizes: 2 reads with 4M and 2 reads with 3M1D1M
        // Both have the same query length (4 bases).
        // With deterministic CIGAR-based tie-breaking:
        // - 4M = [(Match, 4)]
        // - 3M1D1M = [(Match, 3), (Deletion, 1), (Match, 1)]
        // Comparing first elements: length 3 < length 4, so 3M1D1M is "smaller" and wins.
        let reads = vec![
            create_test_paired_read(
                "r1_4M",
                b"ACGT",
                b"####",
                true,
                false,
                true,
                100,
                &[(Kind::Match, 4)],
            ),
            create_test_paired_read(
                "r2_4M",
                b"ACGT",
                b"####",
                true,
                false,
                true,
                100,
                &[(Kind::Match, 4)],
            ),
            create_test_paired_read(
                "r3_del",
                b"ACGT",
                b"####",
                true,
                false,
                true,
                100,
                &[(Kind::Match, 3), (Kind::Deletion, 1), (Kind::Match, 1)],
            ),
            create_test_paired_read(
                "r4_del",
                b"ACGT",
                b"####",
                true,
                false,
                true,
                100,
                &[(Kind::Match, 3), (Kind::Deletion, 1), (Kind::Match, 1)],
            ),
        ];

        let filtered = caller.filter_to_most_common_alignment(reads);
        // Both groups have size 2, so we expect 2 reads to be returned
        assert_eq!(filtered.len(), 2);
        // The 3M1D1M group should be selected due to deterministic CIGAR tie-breaking
        // (smaller CIGAR wins, and 3 < 4 in the first element comparison)
        // Verify that the filtered reads are the 3M1D1M reads (r3_del and r4_del)
        for read in &filtered {
            let view = RawRecordView::new(read);
            let ops: Vec<_> = view.cigar_ops_typed().collect();
            assert_eq!(ops.len(), 3, "Expected 3-op cigar (3M1D1M)");
            assert_eq!(ops[0].kind(), CigarKind::Match);
            assert_eq!(ops[0].len(), 3);
            assert_eq!(ops[1].kind(), CigarKind::Deletion);
            assert_eq!(ops[1].len(), 1);
            assert_eq!(ops[2].kind(), CigarKind::Match);
            assert_eq!(ops[2].len(), 1);
        }
        // 2 reads should be rejected
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::MinorityAlignment),
            Some(&2)
        );
    }

    /// Tests that CIGAR is reversed for negative strand reads before minority alignment filtering.
    /// This matches fgbio's toSourceReadForCodec behavior where the CIGAR is reversed for
    /// negative strand reads before filterToMostCommonAlignment.
    ///
    /// Without reversal:
    /// - Read A (3M1I2M): first element length = 3
    /// - Read B (2M1I3M): first element length = 2
    /// - 2 < 3, so Read B would win
    ///
    /// With reversal (both negative strand):
    /// - Read A reversed (2M1I3M): first element length = 2
    /// - Read B reversed (3M1I2M): first element length = 3
    /// - 2 < 3, so Read A wins
    #[test]
    fn test_filter_to_most_common_alignment_negative_strand_cigar_reversal() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        let options = CodecConsensusOptions::default();
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Create two groups with equal sizes, both on negative strand
        // The CIGAR reversal should affect which group wins the tie-breaker
        let reads = vec![
            // Group A: 3M1I2M on negative strand -> reversed to 2M1I3M
            create_test_paired_read(
                "r1_groupA",
                b"ACGTAC",
                b"######",
                true,
                true, // negative strand
                false,
                100,
                &[(Kind::Match, 3), (Kind::Insertion, 1), (Kind::Match, 2)],
            ),
            create_test_paired_read(
                "r2_groupA",
                b"ACGTAC",
                b"######",
                true,
                true, // negative strand
                false,
                100,
                &[(Kind::Match, 3), (Kind::Insertion, 1), (Kind::Match, 2)],
            ),
            // Group B: 2M1I3M on negative strand -> reversed to 3M1I2M
            create_test_paired_read(
                "r3_groupB",
                b"ACGTAC",
                b"######",
                true,
                true, // negative strand
                false,
                100,
                &[(Kind::Match, 2), (Kind::Insertion, 1), (Kind::Match, 3)],
            ),
            create_test_paired_read(
                "r4_groupB",
                b"ACGTAC",
                b"######",
                true,
                true, // negative strand
                false,
                100,
                &[(Kind::Match, 2), (Kind::Insertion, 1), (Kind::Match, 3)],
            ),
        ];

        let filtered = caller.filter_to_most_common_alignment(reads);

        // Both groups have size 2, so CIGAR-based tie-breaking kicks in
        assert_eq!(filtered.len(), 2);

        // With CIGAR reversal for negative strand:
        // - Group A's 3M1I2M -> reversed to 2M1I3M (first element = 2)
        // - Group B's 2M1I3M -> reversed to 3M1I2M (first element = 3)
        // Since 2 < 3, Group A wins (the 3M1I2M reads)
        // Without reversal, Group B would win
        for read in &filtered {
            let view = RawRecordView::new(read);
            let ops: Vec<_> = view.cigar_ops_typed().collect();
            assert_eq!(ops.len(), 3, "Expected 3-op cigar");
            // The original CIGAR should be 3M1I2M (Group A)
            assert_eq!(ops[0].kind(), CigarKind::Match);
            assert_eq!(ops[0].len(), 3, "Expected first element to be 3M (Group A won)");
            assert_eq!(ops[1].kind(), CigarKind::Insertion);
            assert_eq!(ops[1].len(), 1);
            assert_eq!(ops[2].kind(), CigarKind::Match);
            assert_eq!(ops[2].len(), 2);
        }

        // 2 reads from Group B should be rejected
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::MinorityAlignment),
            Some(&2)
        );
    }

    // ==========================================================================
    // Integration tests ported from fgbio CodecConsensusCallerTest
    // ==========================================================================

    /// Reference sequence for tests (from fgbio)
    const REF_BASES: &[u8] = b"TGGGTGTTGTTTGGGTTCCTGCTTAAAGAGCTACTGTTCTTCACAGAAACTTCCAACTCACCCAGACTGAGATTTGTACTGAGACTACGATCCACATGTTCAATATCTGATATCTGATGGGAAATAGGCTTTACTGAATTATCCATTTGGGCTGTAATTAATTTCAGTGATGAGCGGGAGATGTTGTTAGTTGTGCTCAGTAACTTTTTGATAGTAGCGGGAGTAGGAGTAAATCTTGTACTAATTAGTGAATATTCTGTTGATGGTGGCTGAAAATTTATAGCTACACAACCAAAAAAATAAAAAACGTTAGTCAATAGCATTTATAAATAGTCTTCTCTACCTGAAATATTTTACATTAAGTAATTCATTCCTTCATTTAGTATCTACACATGTCTAACATTGTAGTAGGAGCTGTGTACTAACAAGAAATCATGACACTGTTTCTGCCTTCAAGGAGCTTATAATCTTTTGGGGTACACAAGATAACCCAGAATGTTAAATAGTATAAAAGTCAAAGTACAATAATTTATTTCATTAAGATTTTGAAATGGCTAACAAACACCTGTTGATCACCTCATACACATGAGCCTCAAAACAAAGGAAAGCACAGCCCCTATGCCTGAGCAATTTAGAATATTGTCAAGGATAGAGACATGTGAGCCATTCACTATGAAACAATCATTGAGAACTACTACAAGAGTGATAAATATAAAATGAAACCTACAGAAACACAGAAGAGTAAGTAATTTTCCCTATAAAGAAGACAGGAACTAAATGTATAAGCAAAAATTGGGAAATTATATAAATGCTATTTTATATGAGAGGCAAAGAACCACAGGTCTAATAATTTTACAAATGTGATAAAATCAGATTTTATGTCCCCATCTTTCTTGACTGCTCAGCTAGAAATTAAAACATTTTTACACATCTTTTTGGCGGGGGCGGGGGGGATCATTATTTATTTCACCTGCCAAAATACTTCATTTCCTTATTGCACTTTTTTACTTCTTTGGTATGGAAAAATCTAACGGGTTTTAGAGTATGAACACATTTTAAGCAGTGATTAGATACGTTTTTCTTGTTATGCTTTCTATTGCAAATTTAGGATTTGATTTTGCACTGTCTTCATGCAAAGCTCTTCTCAAAGGTCTTAAAATATAAAAAACACTTAATGCTTCTCAAAGCATTAAGATTTTATGTAAATCAAACCAAAACCAGAAAAAGACAGAAGAAAATGAACCAAAAACAACAAAAATAATCCTTAACATAGTTGGCAACAAGTGCAATGAAAGATTTTT";

    /// The base [`create_fr_pair`] fills query-only CIGAR operations (insertions
    /// and soft clips) with, and pads with when a CIGAR runs past the end of
    /// [`REF_BASES`].
    ///
    /// It is deliberately a base [`REF_BASES`] does not open with, so a test
    /// whose subject is a soft clip can tell the clipped bases apart from the
    /// aligned ones in the emitted consensus.
    const PLACEHOLDER_BASE: u8 = b'A';
    const _: () = assert!(
        PLACEHOLDER_BASE != REF_BASES[0],
        "a leading soft clip would be indistinguishable from the reference span it precedes \
         if the placeholder matched the first reference base"
    );
    /// Last aligned reference offset in `test_make_consensus_soft_clipping`,
    /// which asserts a *trailing* soft clip as well as a leading one.
    const LAST_ALIGNED_REF_OFFSET: usize = 34;
    const _: () = assert!(
        PLACEHOLDER_BASE != REF_BASES[LAST_ALIGNED_REF_OFFSET],
        "a trailing soft clip would be indistinguishable from the reference span it follows if \
         the placeholder matched the last aligned reference base"
    );

    /// Helper to create an FR read pair similar to fgbio's SamBuilder.addPair
    ///
    /// Creates a properly oriented FR pair where:
    /// - R1 is `first_segment`, forward (unless strand1=Minus)
    /// - R2 is `last_segment`, reverse (unless strand2=Plus)
    /// - Both reads have proper mate information set
    #[expect(
        clippy::too_many_arguments,
        clippy::too_many_lines,
        clippy::cast_possible_truncation,
        clippy::cast_possible_wrap,
        reason = "test helper needs all parameters, many lines, and uses casts for BAM position math"
    )]
    fn create_fr_pair(
        name: &str,
        start1: usize,
        start2: usize,
        _read_length: usize,
        base_quality: u8,
        cigar1: &[(Kind, usize)],
        cigar2: &[(Kind, usize)],
        mi_tag: &str,
        rx_tag: Option<&str>,
        strand1_reverse: bool,
        strand2_reverse: bool,
    ) -> Vec<RawRecord> {
        // PROPERLY_PAIRED flag (0x2) is not in the flags module, define locally.
        const PROPERLY_PAIRED: u16 = 0x2;

        // Calculate reference end positions based on CIGAR
        let calc_ref_length = |cigar: &[(Kind, usize)]| -> usize {
            cigar
                .iter()
                .filter(|(k, _)| {
                    matches!(
                        k,
                        Kind::Match
                            | Kind::SequenceMatch
                            | Kind::SequenceMismatch
                            | Kind::Deletion
                            | Kind::Skip
                    )
                })
                .map(|(_, len)| *len)
                .sum()
        };

        let ref_len1 = calc_ref_length(cigar1);
        let ref_len2 = calc_ref_length(cigar2);

        // Get sequence for R1 and R2 based on positions
        let get_sequence = |start: usize, cigar: &[(Kind, usize)]| -> Vec<u8> {
            let mut seq = Vec::new();
            let mut ref_pos = start - 1; // Convert to 0-based
            for &(kind, len) in cigar {
                match kind {
                    Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                        // Consume both ref and read
                        let end = (ref_pos + len).min(REF_BASES.len());
                        if ref_pos < REF_BASES.len() {
                            seq.extend_from_slice(&REF_BASES[ref_pos..end]);
                            // Pad with the placeholder base if we ran past ref
                            let pad_len = (ref_pos + len).saturating_sub(end);
                            seq.resize(seq.len() + pad_len, PLACEHOLDER_BASE);
                        }
                        ref_pos += len;
                    }
                    Kind::Insertion | Kind::SoftClip => {
                        // Consume read only - add placeholder bases
                        seq.resize(seq.len() + len, PLACEHOLDER_BASE);
                    }
                    Kind::Deletion | Kind::Skip => {
                        // Consume ref only
                        ref_pos += len;
                    }
                    Kind::HardClip | Kind::Pad => {
                        // No change
                    }
                }
            }
            seq
        };

        // A BAM stores `SEQ` in *reference* orientation for every record, whatever
        // the strand — the aligner has already reverse-complemented a read that
        // mapped to the minus strand. `get_sequence` reads straight out of
        // `REF_BASES`, so the bases it returns are already in that orientation and
        // must be stored verbatim for both strands. Reverse-complementing the
        // minus-strand read here would point the two strands of a pair in opposite
        // directions and make their consensus almost entirely `N` (issue #763).
        let seq1 = get_sequence(start1, cigar1);
        let seq2 = get_sequence(start2, cigar2);

        let qual1 = vec![base_quality; seq1.len()];
        let qual2 = vec![base_quality; seq2.len()];

        // Encode CIGAR ops as raw u32 values
        let encode_cigar = |cigar: &[(Kind, usize)]| -> Vec<u32> {
            cigar
                .iter()
                .map(|(kind, len)| {
                    let op_code: u32 = match kind {
                        Kind::Match => 0,
                        Kind::Insertion => 1,
                        Kind::Deletion => 2,
                        Kind::Skip => 3,
                        Kind::SoftClip => 4,
                        Kind::HardClip => 5,
                        Kind::Pad => 6,
                        Kind::SequenceMatch => 7,
                        Kind::SequenceMismatch => 8,
                    };
                    encode_op(op_code, *len)
                })
                .collect()
        };

        let raw_cigar1 = encode_cigar(cigar1);
        let raw_cigar2 = encode_cigar(cigar2);

        // Calculate template length (insert size)
        // For FR pairs, template length should be positive for the leftmost read
        let template_len = if start1 <= start2 {
            (start2 + ref_len2 - start1) as i32
        } else {
            -((start1 + ref_len1 - start2) as i32)
        };

        // Build R1 flags
        let r1_flags = flags::PAIRED
            | PROPERLY_PAIRED
            | flags::FIRST_SEGMENT
            | if strand1_reverse { flags::REVERSE } else { 0 }
            | if strand2_reverse { flags::MATE_REVERSE } else { 0 };

        // Build R1
        let mut b1 = SamBuilder::new();
        b1.read_name(name.as_bytes())
            .flags(r1_flags)
            .ref_id(0)
            .pos((start1 - 1) as i32)
            .mapq(60)
            .cigar_ops(&raw_cigar1)
            .sequence(&seq1)
            .qualities(&qual1)
            .mate_ref_id(0)
            .mate_pos((start2 - 1) as i32)
            .template_length(template_len);
        b1.add_string_tag(SamTag::MI, mi_tag.as_bytes());
        if let Some(rx) = rx_tag {
            b1.add_string_tag(SamTag::RX, rx.as_bytes());
        }
        let r1 = b1.build();

        // Build R2 flags
        let r2_flags = flags::PAIRED
            | PROPERLY_PAIRED
            | flags::LAST_SEGMENT
            | if strand2_reverse { flags::REVERSE } else { 0 }
            | if strand1_reverse { flags::MATE_REVERSE } else { 0 };

        // Build R2
        let mut b2 = SamBuilder::new();
        b2.read_name(name.as_bytes())
            .flags(r2_flags)
            .ref_id(0)
            .pos((start2 - 1) as i32)
            .mapq(60)
            .cigar_ops(&raw_cigar2)
            .sequence(&seq2)
            .qualities(&qual2)
            .mate_ref_id(0)
            .mate_pos((start1 - 1) as i32)
            .template_length(-template_len);
        b2.add_string_tag(SamTag::MI, mi_tag.as_bytes());
        if let Some(rx) = rx_tag {
            b2.add_string_tag(SamTag::RX, rx.as_bytes());
        }
        let r2 = b2.build();

        vec![r1, r2]
    }

    /// Both strands of a [`create_fr_pair`] family are cut from the same
    /// stretch of [`REF_BASES`], so a family whose two reads align to the same
    /// reference span must consense back to exactly those reference bases, with
    /// no no-calls at all.
    ///
    /// This is the assertion the rest of the CODEC suite was missing (issue
    /// #763): every other test on this fixture checks consensus *length*,
    /// record counts or rejection reasons, so a consensus of the right size
    /// assembled from the wrong bases went unnoticed. It caught the fixture
    /// storing the reverse read's `SEQ` in read orientation — a BAM stores `SEQ`
    /// in reference orientation for every record — which made the two strands
    /// disagree at roughly three positions in four and turned most of the
    /// consensus into `N`.
    #[test]
    fn test_fixture_consensus_reproduces_the_reference_bases() {
        const START: usize = 200;
        const LENGTH: usize = 30;

        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Both reads align to exactly the same reference span, so every
        // consensus position is a duplex position: there is no single-strand
        // tail that could legitimately be masked to N.
        let reads = create_fr_pair(
            "read1",
            START,
            START,
            LENGTH,
            35,
            &[(Kind::Match, LENGTH)],
            &[(Kind::Match, LENGTH)],
            "hi",
            None,
            false, // R1 forward
            true,  // R2 reverse
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");
        assert_eq!(output.count, 1, "Should produce one consensus read");

        let records = ParsedBamRecord::parse_all(&output.data);
        let bases = &records[0].bases;
        let expected = &REF_BASES[START - 1..START - 1 + LENGTH];
        assert_eq!(
            String::from_utf8_lossy(bases),
            String::from_utf8_lossy(expected),
            "a wholly-overlapping family cut from REF_BASES must consense to those bases"
        );
        assert!(
            !bases.contains(&NO_CALL_BASE),
            "no position is single-stranded, so none may be a no-call"
        );
    }

    /// A degenerate position: every template observes `A`, `C` or `G` there at Q0, kept by
    /// `--min-input-base-quality 0` (codec rejects a Q0 post-UMI rate, so this is the only
    /// route). Every observation has a `−∞` correct term, so each single-strand builder calls
    /// the unobserved `T` (in reference orientation) with a `NaN` error probability, which
    /// fgbio maps to `PhredScore.cap(0)` = Q2 (`ConsensusCaller.scala:173`). Templates are R1
    /// at 1-30 forward and R2 at 11-40 reverse, so reference 11-30 is the duplex region.
    ///
    /// Expected values follow fgbio (`origin/main`). Codec inherits the duplex single-strand
    /// caller, whose `minConsensusBaseQuality = PhredScore.MinValue`
    /// (`DuplexConsensusCaller.scala:142`) keeps `(T, Q2)`, then pads each strand with `n` at
    /// Q0 (`CodecConsensusCaller.scala:251-252`) and combines them in `duplexConsensus`:
    ///
    /// * `duplex`: reference 15 is degenerate on both strands. They agree, so the quality is
    ///   `PhredScore.cap(2 + 2)` = Q4 (`DuplexConsensusCaller.scala:424`), not `MinValue`,
    ///   so it is kept (`:431`): `(T, Q4)`. fgumi's codec single-strand caller does not mask,
    ///   so before the `NaN` guard this was `(T, Q0 + Q0)` = `(T, Q0)`.
    /// * `single_strand`: reference 3 is degenerate on R1 only, against R2's `n` padding at
    ///   Q0. `aQual > bQual` gives `PhredScore.cap(2 - 0)` = `MinValue` (`:425`), which is
    ///   masked: `(N, Q2)`. Before the guard fgumi emitted `(T, Q0)`.
    #[rstest]
    #[case::duplex(15, true, (b'T', 4))]
    #[case::single_strand(3, false, (NO_CALL_BASE, MIN_PHRED))]
    fn test_degenerate_position_matches_fgbio(
        #[case] ref_pos: usize,
        #[case] on_r2: bool,
        #[case] expected: (u8, PhredScore),
    ) {
        const R1_START: usize = 1;
        const R2_START: usize = 11;
        let options = CodecConsensusOptions {
            min_input_base_quality: 0,
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let mut reads = Vec::new();
        for (i, base) in [b'A', b'C', b'G'].into_iter().enumerate() {
            let mut pair = create_fr_pair(
                &format!("read{i}"),
                R1_START,
                R2_START,
                30,
                35,
                &[(Kind::Match, 30)],
                &[(Kind::Match, 30)],
                "hi",
                Some("ACC-TGA"),
                false,
                true,
            );
            // Both records are fully aligned and store `SEQ` in reference orientation, so
            // read offset `ref_pos - start` is reference position `ref_pos` on either strand.
            let (r1, r2) = pair.split_at_mut(1);
            assert!(r1[0].is_first_segment() && r2[0].is_last_segment());
            r1[0].set_base(ref_pos - R1_START, base);
            r1[0].set_qual(ref_pos - R1_START, 0);
            if on_r2 {
                r2[0].set_base(ref_pos - R2_START, base);
                r2[0].set_qual(ref_pos - R2_START, 0);
            }
            reads.extend(pair);
        }

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");
        assert_eq!(output.count, 1);

        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];
        assert_eq!(consensus.bases.len(), 40, "the consensus spans reference 1-40");
        let index = ref_pos - R1_START;
        assert_eq!(
            (consensus.bases[index], consensus.quals[index]),
            expected,
            "bases {:?} quals {:?}",
            consensus.bases,
            consensus.quals
        );
    }

    /// Port of fgbio test: "make a consensus from two simple reads"
    ///
    /// Tests that a simple FR pair produces a consensus with correct structure
    /// and content. Positions covered by only one strand are *not* no-called:
    /// `build_duplex_consensus_from_padded` keeps the covering strand's base
    /// unless that strand's quality is `MIN_PHRED`, which a base quality of 35
    /// never reaches. The whole 40bp span is therefore assertable against the
    /// reference, single-strand tails included.
    #[test]
    fn test_make_consensus_from_simple_reads() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Create FR pair: R1 at pos 1, R2 at pos 11, both 30bp
        let reads = create_fr_pair(
            "read1",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "hi",
            Some("ACC-TGA"),
            false, // R1 forward
            true,  // R2 reverse
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(output.count, 1, "Should produce one consensus read");

        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];
        // Check read name format
        let name = String::from_utf8_lossy(&consensus.name);
        assert!(name.contains("hi"), "Consensus name should contain MI tag: {name}");

        // Consensus should cover from pos 1 to pos 40 (R1: 1-30, R2: 11-40),
        // reproducing the reference bases over that whole span.
        assert_eq!(
            String::from_utf8_lossy(&consensus.bases),
            String::from_utf8_lossy(&REF_BASES[0..40]),
            "Consensus should be the 40bp of reference the pair was cut from"
        );

        // Check RX tag is preserved (UmiBases consensus)
        let rx = consensus.get_string_tag(SamTag::RX).expect("RX tag not found in consensus");
        assert_eq!(&rx[..], b"ACC-TGA", "RX tag should be preserved");
    }

    /// A molecule whose consensus builds cleanly but cannot be serialized — an over-long
    /// input-derived UMI drives the `<prefix>:<UMI>` read name past BAM's 254-byte limit — must
    /// emit nothing AND leave every emitted counter at zero. The duplex tallies in particular
    /// are computed while building the consensus (before serialization), so a regression that
    /// folded them into `stats` eagerly would count duplex bases for a record that was never
    /// written, desyncing `--stats` from the output BAM.
    #[test]
    fn duplex_counters_stay_zero_when_read_name_serialization_fails() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // An FR pair that overlaps for its full length produces duplex bases (so the tallies are
        // non-zero), carried on an MI tag long enough that "codec:<umi>" exceeds 254 bytes.
        let over_long_umi = "N".repeat(300);
        let reads = create_fr_pair(
            "read1",
            1,
            1,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            &over_long_umi,
            None,
            false, // R1 forward
            true,  // R2 reverse
        );

        let Err(err) = caller.consensus_reads_from_sam_records(reads) else {
            panic!("an over-long UMI must fail to serialize the consensus record");
        };
        assert!(
            format!("{err:#}").contains("could not write the consensus record"),
            "error should name the un-writable consensus record, got: {err:#}",
        );

        assert_eq!(
            caller.stats.consensus_duplex_bases_emitted, 0,
            "no record was emitted, so no duplex bases may be counted",
        );
        assert_eq!(
            caller.stats.duplex_disagreement_base_count, 0,
            "no record was emitted, so no duplex disagreements may be counted",
        );
        assert_eq!(
            caller.stats.consensus_reads_generated, 0,
            "no record was emitted, so no consensus read may be counted",
        );
        assert_eq!(
            caller.stats.consensus_bases_emitted, 0,
            "no record was emitted, so no consensus bases may be counted",
        );
    }

    /// Port of fgbio test: "make a consensus where R1 has a deletion outside of the overlap region"
    ///
    /// The subject is that the deletion *shifts* the bases: R1's `5M2D25M`
    /// excises reference positions 6-7, so the consensus is the reference over
    /// 1-42 with those two bases removed — not the contiguous 40bp span 1-40 an
    /// implementation that ignored the deletion would emit. Asserting the
    /// excised sequence is what separates those two outcomes; the length is 40
    /// either way, so a length-only assertion cannot.
    ///
    /// The expected sequence spans the single-strand tails as well as the
    /// duplex middle, because a single-strand position is *not* no-called:
    /// `build_duplex_consensus_from_padded` keeps the covering strand's base
    /// unless that strand's quality is `MIN_PHRED`, which a base quality of 35
    /// never reaches.
    #[test]
    fn test_make_consensus_r1_deletion() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // R1 at pos 1 with 5M2D25M, R2 at pos 13 with 30M
        let reads = create_fr_pair(
            "read1",
            1,
            13,
            30,
            35,
            &[(Kind::Match, 5), (Kind::Deletion, 2), (Kind::Match, 25)],
            &[(Kind::Match, 30)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        // Should produce consensus
        assert_eq!(output.count, 1, "Should produce one consensus read");

        // R1 spans reference 1-32 but skips 6-7; R2 extends the span to 42.
        // The consensus is therefore reference 1-5 joined to reference 8-42.
        let expected = [&REF_BASES[0..5], &REF_BASES[7..42]].concat();
        let unshifted = &REF_BASES[0..40];
        assert_ne!(
            expected.as_slice(),
            unshifted,
            "fixture guard: the deleted bases must make the shifted and unshifted spans differ, \
             or this test could not observe the deletion"
        );

        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];
        assert_eq!(
            String::from_utf8_lossy(&consensus.bases),
            String::from_utf8_lossy(&expected),
            "the 2bp deletion must excise reference positions 6-7 from the consensus"
        );
    }

    /// Port of fgbio test: "not emit a consensus when the reads are an RF pair"
    #[test]
    fn test_not_emit_consensus_for_rf_pair() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // RF pair: R1 reverse at pos 100, R2 forward at pos 135
        let reads = create_fr_pair(
            "read1",
            100,
            135,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "hi",
            Some("ACC-TGA"),
            true,  // R1 reverse
            false, // R2 forward
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(output.count, 0, "Should not emit consensus for RF pair");
        // R2-CODEC-01: both records of the non-FR template are counted as NotPrimaryFrPair
        // (previously they were silently dropped with no rejection accounting).
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::NotPrimaryFrPair),
            Some(&2),
            "RF pair records should be counted as NotPrimaryFrPair"
        );
    }

    /// CODEC-01: a dovetail FR pair on which the per-record `is_fr_pair_raw` check is
    /// asymmetric (the forward read is assigned a non-positive TLEN and mis-classified NOT-FR)
    /// must pass FR classification and reach the consensus stage — it must NOT be dropped as a
    /// non-primary-FR template. (Whether the synthetic overhang geometry then yields a consensus
    /// depends on the unrelated overlap math; end-to-end consensus parity is covered by the
    /// fgbio-oracle fixture. The behavioral change here is: kept, not silently dropped.)
    #[test]
    fn test_dovetail_fr_pair_is_not_rejected_as_non_fr() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Dovetail: R1 forward @100 (100..149), R2 reverse @95 (95..144). The forward read's
        // 5' (100) is left of the reverse read's 5' (144) => genuinely FR, but because
        // start1 > start2 the helper gives R1 a negative TLEN, so the old per-record forward
        // check reported NOT FR and dropped the pair (both reads vanished with no accounting).
        let reads = create_fr_pair(
            "dt",
            100,
            95,
            50,
            35,
            &[(Kind::Match, 50)],
            &[(Kind::Match, 50)],
            "hi",
            Some("ACC-TGA"),
            false, // R1 forward
            true,  // R2 reverse
        );

        caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        // The per-pair classification keeps the dovetail: it is NOT counted as NotPrimaryFrPair
        // (the old per-record check would have dropped it here). This is the CODEC-01 fix.
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::NotPrimaryFrPair),
            None,
            "a genuine (dovetail) FR pair must not be dropped/counted as NotPrimaryFrPair"
        );
    }

    /// Port of fgbio `CodecConsensusCallerTest` "not throw on an FR dovetail pair whose aligned
    /// ends coincide" (~line 210 on fgbio main): the HEK293T geometry from fgumi #505, 129 bp
    /// reads, forward `68S53M8S` @ 96 (aligned 96..148), reverse `28S48M53S` @ 49 (aligned
    /// 49..96), `minReadsPerStrand=1`, `minDuplexLength=1`. The reverse read's aligned end
    /// equals the forward read's aligned start, a 5' tie that htsjdk 5.0.0
    /// `SamPairUtil.getPairOrientation` (`SamPairUtil.java:136`, `<=`) classifies FR, so fgbio's
    /// `isPrimaryFrPair` keeps the pair. It must not be dropped as `NotPrimaryFrPair` in either
    /// overlap-window mode. With the default (intersection) window it yields a consensus; under
    /// `--legacy-overlap-window` — fgbio's pre-#1174 window, in which the original fgbio test runs
    /// — the window `[49, 148]` reaches past both alignments, so the pair is rejected as a
    /// `Dovetail` (fgbio before #1174 bucketed it under `IndelErrorBetweenStrands`), not as
    /// non-FR.
    #[rstest]
    #[case::intersection_window(false, 1)]
    #[case::legacy_window(true, 0)]
    fn test_coincident_five_prime_dovetail_is_not_rejected_as_non_fr(
        #[case] legacy_overlap_window: bool,
        #[case] expected_count: usize,
    ) {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            legacy_overlap_window,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let reads = create_fr_pair(
            "dt",
            96,
            49,
            129,
            35,
            &[(Kind::SoftClip, 68), (Kind::Match, 53), (Kind::SoftClip, 8)],
            &[(Kind::SoftClip, 28), (Kind::Match, 48), (Kind::SoftClip, 53)],
            "hi",
            Some("ACC-TGA"),
            false, // R1 forward
            true,  // R2 reverse
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::NotPrimaryFrPair),
            None,
            "a dovetail FR pair with coincident 5' ends must not be counted as NotPrimaryFrPair"
        );
        // fgbio's test asserts only that no exception is thrown; the reads overlap at reference
        // position 96, which satisfies minDuplexLength=1, so the intersection window yields one
        // consensus, while the legacy window rejects the pair because it dovetails.
        assert_eq!(output.count, expected_count);
        if legacy_overlap_window {
            assert_eq!(
                caller.stats.rejection_reasons.get(&CallerRejectionReason::Dovetail),
                Some(&2),
                "the legacy window rejects the pair as a dovetail: {:?}",
                caller.stats.rejection_reasons
            );
        } else {
            assert!(
                caller.stats.rejection_reasons.is_empty(),
                "the intersection window keeps the pair: {:?}",
                caller.stats.rejection_reasons
            );
        }
    }

    /// Port of fgbio test: "not emit a consensus when there are insufficient reads"
    #[test]
    fn test_not_emit_consensus_insufficient_reads() {
        // With minReadsPerStrand=2, a single pair should fail
        let options2 = CodecConsensusOptions {
            min_reads_per_strand: 2,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller2 =
            CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options2);

        let reads = create_fr_pair(
            "read1",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        let output = caller2
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(output.count, 0, "Should not emit consensus with insufficient reads");

        // With minReadsPerStrand=1, it should succeed
        let options1 = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller1 =
            CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options1);

        let reads = create_fr_pair(
            "read1",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        let output = caller1
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(output.count, 1, "Should emit consensus with minReadsPerStrand=1");
    }

    /// Ordinary 30M pairs have 20 supported positions, matching their reference intersection.
    #[rstest]
    #[case::boundary(20, 1)]
    #[case::above_boundary(21, 0)]
    fn test_not_emit_consensus_insufficient_overlap(
        #[case] min_duplex_length: usize,
        #[case] expected_count: usize,
        #[values(false, true)] legacy_overlap_window: bool,
    ) {
        let options = CodecConsensusOptions {
            min_duplex_length,
            legacy_overlap_window,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".into(), "RG1".into(), options);
        let output = caller.consensus_reads_typed(duplex_disagreement_fixture(0)).unwrap();
        assert_eq!(output.count, expected_count);
        if expected_count == 0 {
            assert_eq!(
                caller.stats.rejection_reasons.get(&CallerRejectionReason::InsufficientOverlap),
                Some(&2)
            );
            assert_rejected_whole_family(&caller, &output, 2);
        } else {
            assert_eq!(ParsedBamRecord::parse_all(&output.data)[0].bases, REF_BASES[..40]);
            assert_eq!(caller.stats.consensus_duplex_bases_emitted, 20);
            assert!(caller.stats.rejection_reasons.is_empty());
        }
    }

    /// A molecule whose output record is rejected must not advance the duplex-base
    /// statistics: those counters describe *emitted* bases, so a family that computes a
    /// duplex consensus but then fails to write it (here because its input-derived read
    /// name overflows BAM's length limit) must leave `consensus_duplex_bases_emitted` and
    /// `duplex_disagreement_base_count` at zero. Regression for the pre-output increment,
    /// where the counters advanced before `build_output_record_into` ran.
    #[test]
    fn test_rejected_over_long_read_name_leaves_duplex_stats_unchanged() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // The consensus read name is `<prefix>:<MI>`; an MI tag far longer than BAM's
        // 254-byte read-name limit makes `try_build_record` reject the record, so
        // `build_output_record_into` errors out *after* the duplex consensus (and its
        // would-be statistics) have already been computed.
        let over_long_mi = "A".repeat(300);
        let reads = create_fr_pair(
            "read1",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            &over_long_mi,
            Some("ACC-TGA"),
            false,
            true,
        );

        let result = caller.consensus_reads_from_sam_records(reads);
        // Pin the *reason* for the error, not merely that one occurred: the regression is
        // meaningful only if the duplex consensus was built and then failed at the record
        // write. Asserting the read-name context guards against a future reorder that
        // rejected the pair earlier (leaving the counters at zero for an unrelated reason).
        // `ConsensusOutput` is not `Debug`, so destructure rather than `expect_err`.
        let Err(err) = result else {
            panic!("an over-long input-derived read name must abort the output write with an error")
        };
        assert!(
            err.to_string().contains("could not write the consensus record for read"),
            "error must come from the over-long consensus read name, got: {err}"
        );

        assert_eq!(
            caller.stats.consensus_duplex_bases_emitted, 0,
            "no record was emitted, so no duplex bases should be counted as emitted"
        );
        assert_eq!(
            caller.stats.duplex_disagreement_base_count, 0,
            "no record was emitted, so no duplex disagreement bases should be counted"
        );
    }

    /// Port of fgbio test: "not emit a consensus when the read pair has one mate unmapped"
    #[test]
    fn test_not_emit_consensus_unmapped_mate() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Create FR pair then mark R2 as unmapped
        let mut reads = create_fr_pair(
            "read1",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        // Mark R2 as unmapped
        let r2 = &mut reads[1];
        let new_flags = r2.flags() | flags::UNMAPPED;
        r2.view_mut().set_flags(new_flags);

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(output.count, 0, "Should not emit consensus when mate is unmapped");
    }

    /// Port of fgbio test: "emit the consensus in the orientation of R1"
    ///
    /// The claim is a *relationship* between two families, so it takes two to
    /// state it. Both cover the same reference span 1-40 with the same pair of
    /// 30bp `30M` reads at reference 1 and 11; they differ only in which mate
    /// sits on the minus strand. The R1-forward family must consense to the
    /// reference bases as read, and the R1-reverse family to the reverse
    /// complement of exactly that — bases and qualities alike, since
    /// `reverse_complement_ss` reverses both.
    ///
    /// That is a structural relationship, not a coincidence of this reference
    /// span: `consensus_reads_raw` builds one single-strand consensus per mate
    /// and folds them in a fixed order, so swapping which mate is R1 leaves the
    /// folded consensus untouched and changes only the final
    /// `if r1_is_negative { reverse_complement_ss(..) }`. The 40bp span is not
    /// a palindrome, so the two outcomes are distinguishable.
    ///
    /// The emitted record's flags cannot carry this: `build_output_record_into`
    /// writes a constant `UNMAPPED` flag for every CODEC consensus, so a
    /// `flag & REVERSE == 0` check holds no matter which strand R1 was on. The
    /// orientation lives in the bases, which is why they are what this asserts.
    #[test]
    fn test_emit_consensus_in_r1_orientation() {
        /// Reference start of the leftmost mate, which is the one on the plus
        /// strand of an FR pair.
        const PLUS_STRAND_START: usize = 1;
        /// Reference start of the rightmost mate, the one on the minus strand.
        const MINUS_STRAND_START: usize = 11;

        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };

        // Consenses one FR pair covering reference 1-40 and returns the emitted
        // record. The single parameter is which strand R1 sits on, so the start
        // and the strand flags cannot be set inconsistently: R1 takes the
        // leftmost start when forward and the rightmost when reverse, and R2
        // always takes the other.
        let consense_pair = |r1_reverse: bool| -> ParsedBamRecord {
            let mut caller =
                CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options.clone());
            let (r1_start, r2_start) = if r1_reverse {
                (MINUS_STRAND_START, PLUS_STRAND_START)
            } else {
                (PLUS_STRAND_START, MINUS_STRAND_START)
            };
            let reads = create_fr_pair(
                "read1",
                r1_start,
                r2_start,
                30,
                35,
                &[(Kind::Match, 30)],
                &[(Kind::Match, 30)],
                "hi",
                Some("ACC-TGA"),
                r1_reverse,
                !r1_reverse,
            );
            let output = caller
                .consensus_reads_from_sam_records(reads)
                .expect("consensus_reads_from_sam_records should succeed");
            assert_eq!(output.count, 1, "Should produce one consensus read");
            ParsedBamRecord::parse_all(&output.data)
                .pop()
                .expect("a count of one means one parsed record")
        };

        // R1 on the plus strand: the consensus reads out as the reference.
        let forward = consense_pair(false);
        assert_eq!(
            String::from_utf8_lossy(&forward.bases),
            String::from_utf8_lossy(&REF_BASES[0..40]),
            "with R1 on the plus strand the consensus is the reference span the pair was cut from"
        );

        // R1 on the minus strand: same span, mirrored to R1's orientation.
        let reverse = consense_pair(true);
        assert_eq!(
            String::from_utf8_lossy(&reverse.bases),
            String::from_utf8_lossy(&reverse_complement(&forward.bases)),
            "with R1 on the minus strand the consensus must be the reverse complement of the \
             R1-forward consensus of the same span"
        );
        let reversed_quals: Vec<u8> = forward.quals.iter().rev().copied().collect();
        assert_eq!(
            reverse.quals, reversed_quals,
            "the qualities must be reversed alongside the bases"
        );

        // Both records are emitted unmapped, so the flag says nothing about
        // orientation — asserted here to document why the bases carry it.
        assert_eq!(forward.flag, flags::UNMAPPED, "CODEC emits unmapped consensus fragments");
        assert_eq!(reverse.flag, flags::UNMAPPED, "CODEC emits unmapped consensus fragments");
    }

    /// Number of duplex positions in the [`duplex_disagreement_fixture`] pair:
    /// R1 covers reference positions 1-30 and R2 covers 11-40, so both strands
    /// carry a base over positions 11-30.
    ///
    /// Only these positions are counted by
    /// [`CodecConsensusCaller::build_duplex_consensus_from_padded`] — the ten
    /// single-strand bases on either side are neither duplex bases nor
    /// disagreements, so they cannot on their own trip a disagreement threshold.
    const DUPLEX_OVERLAP_LENGTH: usize = 20;

    /// Builds the FR pair the duplex-disagreement tests share, carrying exactly
    /// `disagreements` deliberate strand disagreements.
    ///
    /// R1 is forward at reference position 1 and R2 reverse at 11, both `30M`,
    /// so the two strands overlap over [`DUPLEX_OVERLAP_LENGTH`] positions.
    /// Each requested disagreement substitutes one base of R2 inside that
    /// overlap for a base the reference does not carry there, leaving R1 alone;
    /// both reads keep the same base quality, so the caller sees an
    /// equal-quality disagreement at each substituted position.
    ///
    /// Before issue #763 this fixture needed no substitutions to disagree: it
    /// stored R2's `SEQ` in read rather than reference orientation, so the two
    /// strands disagreed nearly everywhere by accident, and the tests below
    /// asserted a rejection they had never actually constructed.
    fn duplex_disagreement_fixture(disagreements: usize) -> Vec<RawRecord> {
        assert!(
            disagreements <= DUPLEX_OVERLAP_LENGTH,
            "the pair only overlaps over {DUPLEX_OVERLAP_LENGTH} positions"
        );

        let mut reads = create_fr_pair(
            "read1",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        // R2 starts at reference position 11 and is entirely aligned, so its read
        // offsets 0..DUPLEX_OVERLAP_LENGTH are exactly the overlap with R1, and
        // offset `i` reads reference position `11 + i` (`REF_BASES[10 + i]`).
        // The offsets are only the overlap for the reverse R2, so pin which
        // record is being substituted rather than trusting the position in the
        // returned vector.
        let r2 = &mut reads[1];
        assert!(
            r2.is_last_segment() && r2.is_reverse(),
            "the substituted record must be the reverse R2"
        );
        for offset in 0..disagreements {
            let reference_base = REF_BASES[10 + offset];
            let substitute = if reference_base == b'A' { b'C' } else { b'A' };
            r2.view_mut().set_base(offset, substitute);
        }

        reads
    }

    /// Port of fgbio test: "not emit a consensus when there are a lot of disagreements between strands"
    ///
    /// The same family — six deliberate strand disagreements over the twenty
    /// duplex positions — is emitted under permissive thresholds and rejected
    /// once the thresholds drop below what it carries, so the rejection is
    /// attributable to the thresholds and to nothing else.
    ///
    /// The rejecting half goes through `consensus_reads_typed` rather than
    /// `consensus_reads_from_sam_records` (which is a `map_err` over it) so the
    /// assertion can name *which* threshold fired instead of only that the call
    /// failed.
    #[test]
    fn test_not_emit_consensus_high_disagreement() {
        const DISAGREEMENTS: usize = 6;

        // Both thresholds sit above what the family carries (6 disagreements, a
        // rate of 6/20 = 0.3), so a consensus is emitted.
        let options_permissive = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            max_duplex_disagreements: 100,
            max_duplex_disagreement_rate: 1.0,
            ..Default::default()
        };
        let mut caller_permissive =
            CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options_permissive);

        let output = caller_permissive
            .consensus_reads_from_sam_records(duplex_disagreement_fixture(DISAGREEMENTS))
            .expect("consensus_reads_from_sam_records should succeed");
        assert_eq!(output.count, 1, "Should emit consensus with permissive settings");

        // Both thresholds now sit below what the family carries: 6 > 5 and
        // 0.3 > 0.05.
        let options_strict = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            max_duplex_disagreements: DISAGREEMENTS - 1,
            max_duplex_disagreement_rate: 0.05,
            ..Default::default()
        };
        let mut caller_strict =
            CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options_strict);

        let Err(err) =
            caller_strict.consensus_reads_typed(duplex_disagreement_fixture(DISAGREEMENTS))
        else {
            panic!("a family carrying {DISAGREEMENTS} disagreements should be rejected");
        };
        assert!(
            matches!(
                err,
                CodecConsensusError::DuplexDisagreementCount { disagreements: DISAGREEMENTS }
            ),
            "expected the count threshold to reject the family, got: {err:?}"
        );
    }

    /// Permissive disagreement thresholds that accept
    /// [`duplex_disagreement_fixture`], so it is consensus-called rather than
    /// rejected.
    fn permissive_disagreement_options() -> CodecConsensusOptions {
        CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            max_duplex_disagreements: usize::MAX,
            max_duplex_disagreement_rate: 1.0,
            ..Default::default()
        }
    }

    /// `consensus_bases_emitted` must total the bases of the consensus reads the
    /// caller actually emits, mirroring fgbio's `totalConsensusBases +=
    /// consensus.length` inside the accepted branch
    /// (`CodecConsensusCaller.scala:266`). The field existed, was merged across
    /// threads and was logged, but nothing ever incremented it, so it reported 0
    /// for every run.
    #[test]
    fn test_consensus_bases_emitted_totals_emitted_consensus_bases() {
        let mut caller = CodecConsensusCaller::new(
            "codec".to_string(),
            "RG1".to_string(),
            permissive_disagreement_options(),
        );

        let output = caller
            .consensus_reads_from_sam_records(duplex_disagreement_fixture(1))
            .expect("permissive thresholds should emit a consensus");
        assert_eq!(output.count, 1, "fixture should produce exactly one consensus read");

        let emitted_bases: u64 = ParsedBamRecord::parse_all(&output.data)
            .iter()
            .map(|record| record.bases.len() as u64)
            .sum();
        assert!(emitted_bases > 0, "fixture must emit a non-empty consensus");
        assert_eq!(
            caller.statistics().consensus_bases_emitted,
            emitted_bases,
            "consensus_bases_emitted must total the bases of the emitted consensus reads"
        );
    }

    /// A molecule rejected for high duplex disagreement emits no consensus, so it
    /// must contribute nothing to any of the three "emitted" base counters — fgbio
    /// increments `totalConsensusBases`, `totalDuplexBases` and `duplexErrorBases`
    /// only in the accepted branch, after the rejection check
    /// (`CodecConsensusCaller.scala:258-268`). Counting a reject would inflate
    /// `duplex_disagreement_rate` by exactly the molecules thrown out for
    /// disagreeing, which is the opposite of what that metric reports.
    ///
    /// Each case isolates one rejection trigger by making the other threshold
    /// permissive, so both early returns are covered.
    #[rstest]
    #[case::by_count(0, 1.0)]
    #[case::by_rate(usize::MAX, 0.0)]
    fn test_rejected_molecules_contribute_no_emitted_bases(
        #[case] max_duplex_disagreements: usize,
        #[case] max_duplex_disagreement_rate: f64,
    ) {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            max_duplex_disagreements,
            max_duplex_disagreement_rate,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let Err(err) = caller.consensus_reads_typed(duplex_disagreement_fixture(1)) else {
            panic!("zero-tolerance disagreement threshold should produce an error");
        };
        assert!(err.is_duplex_disagreement());

        let stats = caller.statistics();
        assert_eq!(
            stats.consensus_bases_emitted, 0,
            "a rejected molecule emits no consensus bases"
        );
        assert_eq!(
            stats.consensus_duplex_bases_emitted, 0,
            "a rejected molecule emits no duplex-supported bases"
        );
        assert_eq!(
            stats.duplex_disagreement_base_count, 0,
            "a rejected molecule's disagreements are not disagreements within emitted output"
        );
        assert!(
            stats.duplex_disagreement_rate().abs() < f64::EPSILON,
            "the rate must not be inflated by the molecules rejected for disagreeing"
        );
    }

    /// Verifies that `consensus_reads_typed` returns the typed
    /// [`CodecConsensusError::DuplexDisagreementCount`] variant when the
    /// count threshold is the limiting factor — the contract relied on by
    /// `src/lib/commands/codec.rs` (issue #338).
    #[test]
    fn test_consensus_reads_typed_disagreement_count() {
        // Permissive rate (1.0) ensures the count check at codec_caller.rs's
        // `duplex_disagreements > max_duplex_disagreements` is the only thing
        // that can fire; max=0 with >0 disagreements forces the Count variant.
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            max_duplex_disagreements: 0,
            max_duplex_disagreement_rate: 1.0,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // One deliberate disagreement is enough to exceed a zero-tolerance count.
        let Err(err) = caller.consensus_reads_typed(duplex_disagreement_fixture(1)) else {
            panic!("zero-tolerance count threshold should produce an error");
        };
        assert!(
            matches!(err, CodecConsensusError::DuplexDisagreementCount { disagreements: 1 }),
            "expected DuplexDisagreementCount reporting the one disagreement built into \
             the fixture, got: {err:?}"
        );
        assert!(err.is_duplex_disagreement());
    }

    /// Verifies that `consensus_reads_typed` returns the typed
    /// [`CodecConsensusError::DuplexDisagreementRate`] variant when the rate
    /// threshold is the limiting factor (count threshold set high enough to
    /// not fire first).
    #[test]
    fn test_consensus_reads_typed_disagreement_rate() {
        // One deliberate disagreement over the pair's duplex positions, which
        // exceeds a zero-tolerance rate. Written as a literal because
        // `DUPLEX_OVERLAP_LENGTH as f64` is a pedantic-clippy cast; the static
        // assertion below keeps the two from drifting apart.
        const EXPECTED_RATE: f64 = 1.0 / 20.0;
        const _: () = assert!(DUPLEX_OVERLAP_LENGTH == 20);

        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            max_duplex_disagreements: usize::MAX,
            max_duplex_disagreement_rate: 0.0,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let Err(err) = caller.consensus_reads_typed(duplex_disagreement_fixture(1)) else {
            panic!("zero-tolerance rate threshold should produce an error");
        };
        assert!(err.is_duplex_disagreement());
        let CodecConsensusError::DuplexDisagreementRate { rate } = err else {
            panic!("expected DuplexDisagreementRate, got: {err:?}");
        };
        assert!(
            (rate - EXPECTED_RATE).abs() < 1e-9,
            "expected one disagreement over {DUPLEX_OVERLAP_LENGTH} duplex positions \
             ({EXPECTED_RATE}), got {rate}"
        );
    }

    /// CODEC3-08: a high-duplex-disagreement reject is counted under the
    /// `HighDuplexDisagreement` reason and bumps the dedicated HDD counter, mirroring
    /// fgbio's `rejectRecords(..., HighDuplexDisagreement)` +
    /// `consensusReadsFilteredHighDisagreement += 1` (CodecConsensusCaller.scala:255-256).
    /// Before the fix the reject propagated uncounted, so both counters were zero. Each
    /// case isolates one trigger by making the other threshold permissive.
    #[rstest]
    #[case::by_count(0, 1.0)] // permissive rate leaves count as the only trigger
    #[case::by_rate(usize::MAX, 0.0)] // permissive count leaves rate as the only trigger
    fn test_high_duplex_disagreement_counted(
        #[case] max_duplex_disagreements: usize,
        #[case] max_duplex_disagreement_rate: f64,
    ) {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            max_duplex_disagreements,
            max_duplex_disagreement_rate,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // One deliberate disagreement exceeds either zero-tolerance threshold.
        let fixture = duplex_disagreement_fixture(1);
        let record_count = fixture.len();

        let Err(err) = caller.consensus_reads_typed(fixture) else {
            panic!("zero-tolerance disagreement threshold should produce an error");
        };
        assert!(err.is_duplex_disagreement());

        let stats = caller.statistics();
        assert_eq!(
            stats.rejection_reasons.get(&CallerRejectionReason::HighDuplexDisagreement),
            Some(&record_count),
            "all rejected records should be counted under HighDuplexDisagreement"
        );
        assert_eq!(
            stats.consensus_reads_rejected_hdd, 1,
            "the dedicated HDD counter should be incremented once per rejected molecule"
        );
    }

    /// CODEC3-08: with reject tracking enabled, the raw records of a
    /// high-duplex-disagreement molecule must be preserved for the `--rejects`
    /// output (fgbio routes these to its `rejectsWriter`). Before the fix the
    /// recoverable error propagated before the reads were stored, so the
    /// `--rejects` BAM silently dropped every HDD molecule.
    ///
    /// The `--rejects` contract is byte-for-byte preservation of the original
    /// input records, so this asserts the retained bytes equal the fixture's raw
    /// records verbatim (identity), not merely that the right *number* of records
    /// was kept — a length-only check would pass even if the records were
    /// truncated, reordered, or replaced.
    #[test]
    fn test_high_duplex_disagreement_tracks_rejects() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            max_duplex_disagreements: 0,
            max_duplex_disagreement_rate: 1.0,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new_with_rejects_tracking(
            "codec".to_string(),
            "RG1".to_string(),
            options,
            true,
        );

        // One deliberate disagreement exceeds the zero-tolerance count threshold.
        let fixture = duplex_disagreement_fixture(1);
        // Snapshot each input record's full raw bytes before the fixture is moved
        // into the caller, so we can assert byte-exact identity of the retained
        // rejects. `consensus_reads_typed` stores `RawRecord::into_inner()` in
        // input order, so the retained order matches this snapshot.
        let expected_bytes: Vec<Vec<u8>> =
            fixture.iter().map(|record| record.as_ref().to_vec()).collect();

        let Err(err) = caller.consensus_reads_typed(fixture) else {
            panic!("zero-tolerance count threshold should produce an error");
        };
        assert!(err.is_duplex_disagreement());
        assert_eq!(
            caller.rejected_reads(),
            expected_bytes.as_slice(),
            "every HDD record must be retained byte-for-byte (identity), in input order, \
             for the --rejects output"
        );
    }

    /// #751: a per-read rejection inside a molecule that *still* emits a consensus must
    /// reach the `--rejects` output, not merely bump a counter.
    ///
    /// Before the fix `rejected_reads` was appended to only when the whole group failed
    /// (`result.count == 0`) or hit a duplex disagreement, so `MinorityAlignment` — the
    /// most common rejection on real data — reported a non-zero `raw_reads_rejected` in
    /// `--stats` against a rejects BAM holding nothing at all. The two outputs must
    /// reconcile, so this asserts the retained bytes are exactly the minority template's
    /// records (identity, in input order), not merely that the count is right.
    #[test]
    fn test_minority_alignment_rejects_are_tracked_when_the_family_still_consenses() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new_with_rejects_tracking(
            "codec".to_string(),
            "RG1".to_string(),
            options,
            true,
        );

        // Four templates; `tpl3` carries a minority indel pattern on both strands while the
        // other three carry the majority ungapped one, so the family consenses from the
        // three survivors and `tpl3`'s two records are rejected for MinorityAlignment.
        let majority: Vec<(Kind, usize)> = vec![(Kind::Match, 30)];
        let minority: Vec<(Kind, usize)> =
            vec![(Kind::Match, 10), (Kind::Deletion, 2), (Kind::Match, 20)];
        let mut reads: Vec<RawRecord> = Vec::new();
        for i in 0..4 {
            let cigar = if i == 3 { &minority } else { &majority };
            reads.extend(create_fr_pair(
                &format!("tpl{i}"),
                1,
                11,
                30,
                35,
                cigar,
                cigar,
                "molecule1",
                Some("ACC-TGA"),
                false,
                true,
            ));
        }

        // Snapshot the minority template's raw bytes before `reads` is moved into the
        // caller; `consensus_reads_typed` retains rejects in input order.
        let expected_rejects: Vec<Vec<u8>> = reads
            .iter()
            .filter(|record| RawRecordView::new(record).read_name() == b"tpl3")
            .map(|record| record.as_ref().to_vec())
            .collect();
        assert_eq!(expected_rejects.len(), 2, "the minority template contributes R1 and R2");

        let output =
            caller.consensus_reads_typed(reads).expect("the majority reads must still consense");
        assert_eq!(output.count, 1, "the majority-alignment reads must still emit a consensus");

        assert_eq!(
            caller.statistics().rejection_reasons.get(&CallerRejectionReason::MinorityAlignment),
            Some(&2),
            "both minority records must be counted"
        );
        assert_eq!(
            caller.statistics().reads_filtered,
            2,
            "raw_reads_rejected is derived from reads_filtered"
        );
        assert_eq!(
            caller.rejected_reads(),
            expected_rejects.as_slice(),
            "the rejects output must hold exactly the counted records, byte-for-byte, so the \
             rejects BAM reconciles with --stats"
        );
    }

    /// #751: fragment reads are rejected per-read while the paired reads of the same
    /// molecule go on to consense, so they too must reach the `--rejects` output.
    #[test]
    fn test_fragment_read_rejects_are_tracked_when_the_family_still_consenses() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new_with_rejects_tracking(
            "codec".to_string(),
            "RG1".to_string(),
            options,
            true,
        );

        let mut reads = create_fr_pair(
            "tpl0",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "molecule1",
            Some("ACC-TGA"),
            false,
            true,
        );
        // An unpaired record in the same molecule: counted as FragmentRead, dropped before
        // pairing, and the FR pair still consenses.
        let mut fragment = SamBuilder::new();
        fragment
            .read_name(b"fragment")
            .flags(0)
            .ref_id(0)
            .pos(0)
            .mapq(60)
            .cigar_ops(&[encode_op(0, 30)])
            .sequence(&[b'A'; 30])
            .qualities(&[35; 30]);
        fragment.add_string_tag(SamTag::MI, b"molecule1");
        let fragment = fragment.build();
        let expected_reject = fragment.as_ref().to_vec();
        reads.push(fragment);

        let output = caller.consensus_reads_typed(reads).expect("the FR pair must still consense");
        assert_eq!(output.count, 1, "the FR pair must still emit a consensus");

        assert_eq!(
            caller.statistics().rejection_reasons.get(&CallerRejectionReason::FragmentRead),
            Some(&1),
            "the fragment must be counted"
        );
        assert_eq!(
            caller.rejected_reads(),
            std::slice::from_ref(&expected_reject),
            "the fragment must also reach the --rejects output"
        );
    }

    /// CODEC3-08: the `ClipOverlapFailed` reject (consensus shorter than a single
    /// strand — the overlapping ends could not be clipped, `CodecConsensusCaller.scala:243`)
    /// must be counted under its own reason and populate a metrics row under fgbio's
    /// verbatim label, *not* leak into `IndelErrorBetweenStrands` the way it did before
    /// the fix.
    ///
    /// The trigger is driven end to end through the production `consensus_length <
    /// ss.bases.len()` site, reusing [`window_end_past_r2_fixture`]: a family whose longest R1
    /// runs 30 bases past where its longest R2 stops aligning, so the consensus can only span
    /// the two strands' meeting region — shorter than the 100-base R1 single-strand consensus
    /// it would have to contain — and lands on `ClipOverlapFailed` with no indel anywhere in
    /// it. [`test_r1_running_past_r2_is_not_an_indel_error`] pins *which* reason that same
    /// fixture falls under; this test pins the *labeling* contract layered on top of it: the
    /// whole family is filtered, and the reason maps to fgbio's verbatim `ClipOverlapFailed`
    /// metrics label rather than a fallback.
    ///
    /// An earlier version of this test called `reject_records_count` directly and asserted that
    /// the tally had not leaked into `IndelErrorBetweenStrands`. Nothing in that test could have
    /// inserted the other reason, so the guard against the very mislabeling the test is named
    /// for could not fail (issue #771). Driving the real branch is what makes it a guard: before
    /// the fix this site passed `IndelErrorBetweenStrands`, and this fixture now reports it.
    #[test]
    fn test_clip_overlap_failed_counted_and_labeled() {
        let fixture = window_end_past_r2_fixture();
        let record_count = fixture.len();
        let (caller, output) = call_codec_family(fixture);

        let stats = caller.statistics();
        assert_eq!(output.count, 0, "a consensus shorter than a single strand must be rejected");
        // Every record of the rejected family is tallied under the reason, matching how the
        // caller passes `r1_infos.len() + r2_infos.len()` at the ClipOverlapFailed site.
        assert_eq!(
            stats.rejection_reasons.get(&CallerRejectionReason::ClipOverlapFailed),
            Some(&record_count),
            "the whole family must be tallied under ClipOverlapFailed"
        );
        // Regression guard: before the fix this reject was mislabeled as an indel error. The
        // fixture reaches the branch with no indel in it, so relabeling it makes this fail.
        assert!(
            !stats.rejection_reasons.contains_key(&CallerRejectionReason::IndelErrorBetweenStrands),
            "a clip-overlap reject must not leak into IndelErrorBetweenStrands; got {:?}",
            stats.rejection_reasons
        );
        assert_eq!(
            stats.reads_filtered,
            u64::try_from(record_count).expect("fixture size fits in u64"),
            "the filtered-reads total the metrics row is derived from must include the reject"
        );
        // The metrics row is emitted under the centralized reason; confirm it maps to
        // fgbio's verbatim `ClipOverlapFailed` label so the row populates, not a fallback.
        assert_eq!(
            CallerRejectionReason::ClipOverlapFailed.to_centralized(),
            fgumi_metrics::rejection::RejectionReason::ClipOverlapFailed,
            "ClipOverlapFailed must map to the fgbio-verbatim central reason for the metrics row"
        );
    }

    /// Builds a two-template CODEC family whose longest R1 and longest R2 come from
    /// *different* templates, so the longest R2 opens one base before the longest R1.
    ///
    /// - Template `tA`: R1 `200 50M` (200-249, positive), R2 `200 50M` (200-249, negative).
    /// - Template `tB`: R1 `199 40M` (199-238, positive), R2 `199 102M` (199-300, negative).
    ///
    /// Neither template is overlap-clipped — in each one the positive read already ends
    /// at or before its mate's un-soft-clipped end, and the negative read starts at its
    /// mate's un-soft-clipped start — so the alignments above are exactly what the
    /// caller sees. The longest R1 is `tA`'s (50 reference bases beats 40) and the
    /// longest R2 is `tB`'s (102 beats 50), so the two meet over `[200, 249]`, the whole
    /// of the longest R1.
    ///
    /// This is the everyday multi-template arrangement, not a contrivance: any family
    /// with more than one template can pick its longest R1 and longest R2 from
    /// different templates, and per-template overlap clipping says nothing about how
    /// two *different* templates line up against each other.
    fn cross_template_overlap_fixture() -> Vec<RawRecord> {
        let mut records = create_fr_pair(
            "tA",
            200,
            200,
            50,
            35,
            &[(Kind::Match, 50)],
            &[(Kind::Match, 50)],
            "mi",
            Some("ACC-TGA"),
            false,
            true,
        );
        records.extend(create_fr_pair(
            "tB",
            199,
            199,
            102,
            35,
            &[(Kind::Match, 40)],
            &[(Kind::Match, 102)],
            "mi",
            Some("ACC-TGA"),
            false,
            true,
        ));
        records
    }

    /// A family whose two strands are in register but cannot be laid out on one axis must
    /// be attributed the way fgbio attributes it — `ClipOverlapFailed`, not
    /// `IndelErrorBetweenStrands`.
    ///
    /// Over `[200, 249]` the two boundary differences of
    /// [`cross_template_overlap_fixture`] come out equal (`1 - 2 == 50 - 51`), so the
    /// phase check passes and the family is carried to the consensus-length branch, where
    /// the consensus (101) is shorter than the R2 single-strand consensus (102) and fgbio
    /// rejects it as `ClipOverlapFailed` (`CodecConsensusCaller.scala:245-247`). fgumi
    /// used to fail the phase check closed on a boundary outside the longest R1 and bank
    /// the family under `IndelErrorBetweenStrands` instead — the mirrored reason rows in
    /// fulcrumgenomics/fgumi#749.
    ///
    /// The verdict is identical either way, and the rest of this test pins that: the
    /// family is rejected exactly once, emits no consensus, and contributes all of its
    /// records to the filtered total. Only the bucket moves.
    #[test]
    fn test_clip_overlap_failed_attribution_matches_fgbio() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let fixture = cross_template_overlap_fixture();
        let record_count = fixture.len();

        let output = caller
            .consensus_reads_from_sam_records(fixture)
            .expect("the family is rejected, which is not an error");

        let stats = caller.statistics();
        assert_eq!(
            stats.rejection_reasons.get(&CallerRejectionReason::ClipOverlapFailed),
            Some(&record_count),
            "fgbio attributes this family to ClipOverlapFailed; every record must land there"
        );
        assert!(
            !stats.rejection_reasons.contains_key(&CallerRejectionReason::IndelErrorBetweenStrands),
            "an out-of-range overlap boundary must not be reported as an indel error"
        );

        // Attribution-only: the verdict and every total are what they were before the
        // reason moved buckets.
        assert_rejected_whole_family(&caller, &output, record_count);
    }

    /// Builds a CODEC family of `templates` read pairs that sequence through the insert and
    /// into the adapter, with a 1-base deletion three bases from the positive read's 3' end —
    /// the fulcrumgenomics/fgumi#752 shape.
    ///
    /// - positive: `2S124M1D3M` at 200 (reference span 200-327, the deletion at 324)
    /// - negative: `3S125M`     at 200 (reference span 200-324)
    ///
    /// The negative read's soft-only unclipped *reference* end is 324 — squarely inside the
    /// positive read's `1D`, where the positive read has no read position at all. Measuring the
    /// clip in query space from the last reference position the two reads share (324) instead
    /// gives the positive read 3 query bases past it against the negative read's 0, so it gives
    /// up 3 and keeps 126.
    fn indel_readthrough_family(templates: usize) -> Vec<RawRecord> {
        (0..templates)
            .flat_map(|i| {
                create_fr_pair(
                    &format!("t{i}"),
                    200,
                    200,
                    129,
                    35,
                    &[
                        (Kind::SoftClip, 2),
                        (Kind::Match, 124),
                        (Kind::Deletion, 1),
                        (Kind::Match, 3),
                    ],
                    &[(Kind::SoftClip, 3), (Kind::Match, 125)],
                    "mi",
                    Some("ACC-TGA"),
                    false,
                    true,
                )
            })
            .collect()
    }

    /// A read-through pair with an indel at the overlap boundary must survive to a consensus.
    ///
    /// The overlap clip is the first thing the caller computes, and the superseded
    /// reference-space arithmetic answered with the positive read's *entire* 129 bases here
    /// (the boundary landed inside its deletion, where the read has no position at all). The
    /// read was clipped away to nothing and the whole family was banked as a rejection. With
    /// the clip measured in query space it gives up 3 bases and the family calls normally.
    ///
    /// This is the end-to-end half of the fgumi#752 fix: the unit tests in
    /// `fgumi_raw_bam::overlap` pin the arithmetic, this pins what it costs a family to get it
    /// wrong.
    #[test]
    fn test_indel_at_overlap_boundary_still_calls_a_consensus() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let fixture = indel_readthrough_family(2);
        let record_count = fixture.len();

        let output =
            caller.consensus_reads_from_sam_records(fixture).expect("the family calls a consensus");

        let stats = caller.statistics();

        // Pin the emitted consensus, not merely its existence. This PR changes the
        // overlap-clip arithmetic; a regression that clips the wrong (still nonzero) number of
        // query bases would keep `count > 0` and zero rejections intact while silently shifting
        // the output. The family shares one MI, so it collapses to exactly one molecule; the
        // query-space clip fixes both the 127-base length and the reference-derived bases below,
        // and the superseded reference-space arithmetic would have produced a different record.
        let records = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(output.count, 1, "the single molecule must emit exactly one consensus record");
        assert_eq!(records.len(), 1, "exactly one consensus record must be serialized");
        assert_eq!(
            records[0].bases.len(),
            127,
            "the query-space overlap clip fixes the consensus length",
        );
        assert_eq!(
            &records[0].bases[..],
            b"AAGTAACTTTTTGATAGTAGCGGGAGTAGGAGTAAATCTTGTACTAATTAGTGAATATTCTGTTGATGGTGGCTGAAAATTTATAGCTACACAACCAAAAAAATAAAAAACGTTAGTCAATAGCATT",
            "the consensus bases are fixed by the fixture; a mis-placed clip shifts them",
        );

        assert_eq!(
            stats.rejection_reasons.values().sum::<usize>(),
            0,
            "no record may be rejected: nothing about this family is malformed"
        );
        assert_eq!(stats.reads_filtered, 0);
        assert_eq!(
            stats.total_input_reads,
            u64::try_from(record_count).expect("fixture size fits in u64")
        );
    }

    /// Builds a one-template CODEC family with the given forward/reverse geometry.
    ///
    /// Both reads are cut from the same shared reference bases, so the alignment geometry is
    /// the only variable between them.
    ///
    /// With the reverse read stored in reference orientation (fulcrumgenomics/fgumi#763, fixed
    /// by #768), a family with no strand disagreement consenses to the reference sequence over
    /// the region the two strands share — so the tests below assert the consensus *bases*, not
    /// merely its length. Positions only one strand covers — the soft-clip read-through edges —
    /// resolve to `N`.
    fn codec_template(
        pos_start: usize,
        pos_cigar: &[(Kind, usize)],
        neg_start: usize,
        neg_cigar: &[(Kind, usize)],
    ) -> Vec<RawRecord> {
        create_fr_pair(
            "t0",
            pos_start,
            neg_start,
            0, // read length: unused by the builder, which sizes each read from its CIGAR
            35,
            pos_cigar,
            neg_cigar,
            "mi",
            Some("ACC-TGA"),
            false, // forward read is R1
            true,  // reverse read is R2
        )
    }

    /// Runs a family through a caller whose thresholds accept a single template, returning the
    /// caller (for its statistics) alongside the output.
    fn call_codec_family(records: Vec<RawRecord>) -> (CodecConsensusCaller, ConsensusOutput) {
        call_codec_family_with_min_duplex_length(records, 1)
    }

    /// As [`call_codec_family`], with the duplex-overlap threshold under test.
    fn call_codec_family_with_min_duplex_length(
        records: Vec<RawRecord>,
        min_duplex_length: usize,
    ) -> (CodecConsensusCaller, ConsensusOutput) {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);
        let output = caller
            .consensus_reads_from_sam_records(records)
            .expect("a rejected family is not an error");
        (caller, output)
    }

    /// As [`call_codec_family`], but with the pre-fgbio#1174 legacy overlap behavior.
    fn call_codec_family_legacy_window(
        records: Vec<RawRecord>,
    ) -> (CodecConsensusCaller, ConsensusOutput) {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            legacy_overlap_window: true,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);
        let output = caller
            .consensus_reads_from_sam_records(records)
            .expect("a rejected family is not an error");
        (caller, output)
    }

    /// The dovetailed geometry of
    /// [`test_dovetailed_starts_without_an_indel_call_a_consensus`]: forward `2S126M` at 201
    /// (reference span 201-326) against reverse `3S127M` at 200 (200-326).
    fn dovetailed_start_template() -> Vec<RawRecord> {
        codec_template(
            201,
            &[(Kind::SoftClip, 2), (Kind::Match, 126)],
            200,
            &[(Kind::SoftClip, 3), (Kind::Match, 127)],
        )
    }

    /// Two strands that dovetail, with no indel anywhere, must consense.
    ///
    /// - forward: `2S126M` at 201 (reference span 201-326)
    /// - reverse: `3S127M` at 200 (reference span 200-326)
    ///
    /// The reverse read aligns one base further left than the forward read — the aligner took
    /// as matching a base the forward read soft-clipped — and that is the whole of the
    /// difference between them. Both CIGARs are pure matches, so no reading of the input makes
    /// the two strands disagree about an indel, and the family must not be counted as though
    /// they did (fulcrumgenomics/fgumi#761).
    #[test]
    fn test_dovetailed_starts_without_an_indel_call_a_consensus() {
        let (caller, output) = call_codec_family(dovetailed_start_template());

        let stats = caller.statistics();
        assert_eq!(output.count, 1, "an indel-free family must produce a consensus");
        assert_eq!(
            stats.rejection_reasons.values().sum::<usize>(),
            0,
            "neither CIGAR contains an indel, so nothing may be rejected"
        );
        let consensus = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(consensus.len(), 1, "exactly one consensus fragment");
        assert_eq!(
            consensus[0].bases.len(),
            128,
            "the reverse read gives up two bases to the overlap clip, leaving both strands 128"
        );
        // The consensus is the reference sequence the two strands share: `REF_BASES[200..326]`
        // for the 126 positions both align, bracketed by the soft-clip read-through edge. A
        // mis-placed clip would shift these bases while leaving the length intact.
        assert_eq!(
            &consensus[0].bases[..],
            b"ANTAACTTTTTGATAGTAGCGGGAGTAGGAGTAAATCTTGTACTAATTAGTGAATATTCTGTTGATGGTGGCTGAAAATTTATAGCTACACAACCAAAAAAATAAAAAACGTTAGTCAATAGCATTTA",
            "the consensus must be the reference sequence the two strands share",
        );
    }

    /// `--legacy-overlap-window` reproduces the rejection of a dovetailed pair by fgbio before
    /// fgbio#1174, but labels it honestly as [`CallerRejectionReason::Dovetail`] rather than
    /// `IndelErrorBetweenStrands`.
    ///
    /// [`dovetailed_start_template`] contains no indel, so the corrected default window
    /// consenses it ([`test_dovetailed_starts_without_an_indel_call_a_consensus`]). Under the
    /// legacy window the same family is rejected — but because it dovetails, not because of an
    /// indel — so its reason must be `Dovetail`, and nothing may land under
    /// `IndelErrorBetweenStrands`.
    #[test]
    fn test_legacy_overlap_window_labels_dovetail_rejection() {
        let records = dovetailed_start_template();
        let record_count = records.len();
        let (caller, output) = call_codec_family_legacy_window(records);

        let stats = caller.statistics();
        assert_eq!(output.count, 0, "the legacy window rejects a dovetailed pair");
        assert_eq!(
            stats.rejection_reasons.get(&CallerRejectionReason::Dovetail),
            Some(&record_count),
            "a dovetail with no indel must be counted as Dovetail: {:?}",
            stats.rejection_reasons
        );
        assert!(
            !stats.rejection_reasons.contains_key(&CallerRejectionReason::IndelErrorBetweenStrands),
            "no indel is present, so nothing may be counted under IndelErrorBetweenStrands: {:?}",
            stats.rejection_reasons
        );
        assert_rejected_whole_family(&caller, &output, record_count);
    }

    /// `Dovetail` is reserved for pairs the corrected window would have accepted. A pair that
    /// *both* dovetails and carries a real indel in the region both strands cover fails the
    /// intersection check too, so under `--legacy-overlap-window` it stays
    /// `IndelErrorBetweenStrands` — the same reason the default window gives it — not `Dovetail`.
    ///
    /// Reuses [`test_indel_inside_the_shared_region_is_still_rejected`]'s geometry: the reverse
    /// read starts one base left of the forward read (a dovetail), and the forward read carries a
    /// deletion in the middle of the shared region.
    #[test]
    fn test_legacy_overlap_window_keeps_indel_rejection_over_dovetail() {
        let records = codec_template(
            201,
            &[(Kind::SoftClip, 2), (Kind::Match, 60), (Kind::Deletion, 1), (Kind::Match, 67)],
            200,
            &[(Kind::SoftClip, 3), (Kind::Match, 124), (Kind::SoftClip, 2)],
        );
        let record_count = records.len();
        let (caller, output) = call_codec_family_legacy_window(records);

        let stats = caller.statistics();
        assert_eq!(
            stats.rejection_reasons.get(&CallerRejectionReason::IndelErrorBetweenStrands),
            Some(&record_count),
            "a real indel in the shared region is an indel error, not a dovetail: {:?}",
            stats.rejection_reasons
        );
        assert!(
            !stats.rejection_reasons.contains_key(&CallerRejectionReason::Dovetail),
            "a genuine indel must not be relabeled Dovetail under the legacy window: {:?}",
            stats.rejection_reasons
        );
        assert_rejected_whole_family(&caller, &output, record_count);
    }

    /// Both SS consensuses support all 40 query positions despite only 20 aligned reference
    /// positions in common (fgbio #1174). Legacy mode retains its historical reference gate.
    #[rstest]
    #[case::supported_30(false, 30, None)]
    #[case::supported_40(false, 40, None)]
    #[case::unsupported_41(false, 41, Some(CallerRejectionReason::InsufficientOverlap))]
    #[case::legacy_dovetail(true, 1, Some(CallerRejectionReason::Dovetail))]
    #[case::legacy_indel_classification(
        true,
        30,
        Some(CallerRejectionReason::IndelErrorBetweenStrands)
    )]
    #[case::legacy_reference_gate(true, 41, Some(CallerRejectionReason::InsufficientOverlap))]
    fn test_min_duplex_length_counts_supported_query_positions(
        #[case] legacy_overlap_window: bool,
        #[case] min_duplex_length: usize,
        #[case] rejection: Option<CallerRejectionReason>,
    ) {
        let mut records = codec_template(
            111,
            &[(Kind::SoftClip, 10), (Kind::Match, 30)],
            101,
            &[(Kind::Match, 30), (Kind::SoftClip, 10)],
        );
        for record in &mut records {
            for (offset, &base) in REF_BASES[100..140].iter().enumerate() {
                record.view_mut().set_base(offset, base);
            }
        }
        let options = CodecConsensusOptions {
            min_duplex_length,
            legacy_overlap_window,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".into(), "RG1".into(), options);
        let output = caller.consensus_reads_typed(records).unwrap();
        if let Some(reason) = rejection {
            assert_eq!(caller.stats.rejection_reasons.get(&reason), Some(&2));
            assert_rejected_whole_family(&caller, &output, 2);
        } else {
            assert_eq!(output.count, 1);
            assert_eq!(ParsedBamRecord::parse_all(&output.data)[0].bases, REF_BASES[100..140]);
            assert!(caller.stats.rejection_reasons.is_empty());
            assert_eq!(caller.stats.consensus_duplex_bases_emitted, 40);
        }
    }

    /// Low-quality inputs must first become SS no-calls; the union of SS no-call positions
    /// determines supported length, independently of the aligned reference span.
    #[rstest]
    #[case::no_calls_at_boundary(false, false, 27, 1)]
    #[case::no_calls_below_boundary(false, false, 28, 0)]
    #[case::low_quality_at_boundary(true, false, 27, 1)]
    #[case::low_quality_below_boundary(true, false, 28, 0)]
    #[case::legacy_no_calls(false, true, 28, 1)]
    #[case::legacy_low_quality(true, true, 28, 1)]
    fn test_min_duplex_length_excludes_ss_no_calls(
        #[case] low_quality: bool,
        #[case] legacy_overlap_window: bool,
        #[case] min_duplex_length: usize,
        #[case] expected_count: usize,
    ) {
        // Two inputs force the SS likelihood caller rather than its single-read fast path.
        // At Q0 the three unobserved bases tie, producing a genuine SS no-call.
        let mut records: Vec<_> = (0..2)
            .flat_map(|i| {
                create_fr_pair(
                    &format!("pair{i}"),
                    1,
                    1,
                    30,
                    35,
                    &[(Kind::Match, 30)],
                    &[(Kind::Match, 30)],
                    "mi",
                    None,
                    false,
                    true,
                )
            })
            .collect();
        for (record, offsets) in records.iter_mut().zip([[5, 10], [10, 15]].into_iter().cycle()) {
            for offset in offsets {
                if low_quality {
                    record.set_qual(offset, 0);
                } else {
                    record.view_mut().set_base(offset, b'N');
                }
            }
        }
        let options = CodecConsensusOptions {
            min_duplex_length,
            legacy_overlap_window,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".into(), "RG1".into(), options);
        let output = caller.consensus_reads_typed(records).unwrap();
        assert_eq!(output.count, expected_count);
        if expected_count == 0 {
            assert_eq!(
                caller.stats.rejection_reasons.get(&CallerRejectionReason::InsufficientOverlap),
                Some(&4)
            );
            assert_rejected_whole_family(&caller, &output, 4);
        } else {
            assert!(caller.stats.rejection_reasons.is_empty());
            assert_eq!(caller.stats.consensus_duplex_bases_emitted, 27);
            let mut expected = REF_BASES[..30].to_vec();
            for offset in [5, 10, 15] {
                expected[offset] = b'N';
            }
            assert_eq!(ParsedBamRecord::parse_all(&output.data)[0].bases, expected);
        }
    }

    #[rstest]
    #[case::missing_strand(true)]
    #[case::disjoint_support(false)]
    fn test_min_duplex_length_rejects_zero_supported_positions(#[case] missing_strand: bool) {
        let mut records = codec_template(1, &[(Kind::Match, 30)], 1, &[(Kind::Match, 30)]);
        for (strand, record) in records.iter_mut().enumerate() {
            for offset in 0..30 {
                if (missing_strand && strand == 0)
                    || (!missing_strand && (offset < 15) == (strand == 0))
                {
                    record.view_mut().set_base(offset, b'N');
                }
            }
        }
        let (caller, output) = call_codec_family(records);
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::InsufficientOverlap),
            Some(&2)
        );
        assert_rejected_whole_family(&caller, &output, 2);
    }

    /// Equal-quality disagreements count as supported even when the duplex call is N.
    /// Insufficient support takes precedence over both independent disagreement filters.
    #[rstest]
    #[case::supported_disagreement(20, 1, 0.05, None)]
    #[case::count_reject(20, 0, 1.0, Some(CallerRejectionReason::HighDuplexDisagreement))]
    #[case::rate_reject(20, 1, 0.049, Some(CallerRejectionReason::HighDuplexDisagreement))]
    #[case::length_before_count(21, 0, 1.0, Some(CallerRejectionReason::InsufficientOverlap))]
    #[case::length_before_rate(21, 1, 0.0, Some(CallerRejectionReason::InsufficientOverlap))]
    fn test_min_duplex_length_precedes_disagreement_filters(
        #[case] min_duplex_length: usize,
        #[case] max_duplex_disagreements: usize,
        #[case] max_duplex_disagreement_rate: f64,
        #[case] rejection: Option<CallerRejectionReason>,
    ) {
        let options = CodecConsensusOptions {
            min_duplex_length,
            max_duplex_disagreements,
            max_duplex_disagreement_rate,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".into(), "RG1".into(), options);
        let result = caller.consensus_reads_typed(duplex_disagreement_fixture(1));
        if let Some(reason) = rejection {
            assert_eq!(caller.stats.rejection_reasons.get(&reason), Some(&2));
            let high_disagreement = reason == CallerRejectionReason::HighDuplexDisagreement;
            assert_eq!(caller.stats.consensus_reads_rejected_hdd, u64::from(high_disagreement));
            if high_disagreement {
                assert!(result.err().expect("disagreement must reject").is_duplex_disagreement());
            } else {
                assert_rejected_whole_family(&caller, &result.unwrap(), 2);
            }
            assert_eq!(caller.stats.consensus_duplex_bases_emitted, 0);
            assert_eq!(caller.stats.duplex_disagreement_base_count, 0);
        } else {
            let output = result.unwrap();
            assert_eq!(output.count, 1);
            assert_eq!(ParsedBamRecord::parse_all(&output.data)[0].bases[10], b'N');
            assert_eq!(caller.stats.consensus_duplex_bases_emitted, 20);
            assert_eq!(caller.stats.duplex_disagreement_base_count, 1);
        }
    }

    /// Alignment validation precedes supported-length filtering in corrected mode, while
    /// legacy mode still applies its historical reference-length gate first.
    #[rstest]
    #[case::phase(false, false, CallerRejectionReason::IndelErrorBetweenStrands)]
    #[case::consensus_length(true, false, CallerRejectionReason::ClipOverlapFailed)]
    #[case::legacy_phase(false, true, CallerRejectionReason::InsufficientOverlap)]
    #[case::legacy_consensus_length(true, true, CallerRejectionReason::InsufficientOverlap)]
    fn test_alignment_checks_precede_supported_duplex_length(
        #[case] clip_failure: bool,
        #[case] legacy_overlap_window: bool,
        #[case] reason: CallerRejectionReason,
    ) {
        let records = if clip_failure {
            window_end_past_r2_fixture()
        } else {
            codec_template(
                201,
                &[(Kind::SoftClip, 2), (Kind::Match, 60), (Kind::Deletion, 1), (Kind::Match, 67)],
                200,
                &[(Kind::SoftClip, 3), (Kind::Match, 124), (Kind::SoftClip, 2)],
            )
        };
        let count = records.len();
        let options = CodecConsensusOptions {
            min_duplex_length: 1000,
            legacy_overlap_window,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".into(), "RG1".into(), options);
        let output = caller.consensus_reads_typed(records).unwrap();
        assert_eq!(caller.stats.rejection_reasons.get(&reason), Some(&count));
        assert_rejected_whole_family(&caller, &output, count);
    }

    #[rstest]
    #[case::adjacent(31)]
    #[case::separated(40)]
    fn test_min_duplex_length_zero_still_requires_reference_intersection(#[case] neg_start: usize) {
        let records = codec_template(1, &[(Kind::Match, 30)], neg_start, &[(Kind::Match, 30)]);
        let (caller, output) = call_codec_family_with_min_duplex_length(records, 0);
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::InsufficientOverlap),
            Some(&2)
        );
        assert_rejected_whole_family(&caller, &output, 2);
    }

    /// The longest R1 (`60M` at 100) and longest R2 (`50M` at 1) come from different
    /// templates, so the legacy window `[1, 159]` is nonempty while the two alignments do not
    /// intersect. Default mode rejects the empty intersection as insufficient overlap; legacy
    /// mode keeps the pre-fgbio#1174 outcome, where the window passes its length gate and the
    /// phase check then rejects the family as `IndelErrorBetweenStrands`.
    #[rstest]
    #[case::corrected(false, CallerRejectionReason::InsufficientOverlap)]
    #[case::legacy(true, CallerRejectionReason::IndelErrorBetweenStrands)]
    fn test_cross_template_empty_intersection_rejection_reason(
        #[case] legacy_overlap_window: bool,
        #[case] reason: CallerRejectionReason,
    ) {
        let mut records = create_fr_pair(
            "tA",
            1,
            1,
            0,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 50)],
            "mi",
            None,
            false,
            true,
        );
        records.extend(create_fr_pair(
            "tB",
            100,
            130,
            0,
            35,
            &[(Kind::Match, 60)],
            &[(Kind::Match, 30)],
            "mi",
            None,
            false,
            true,
        ));
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            legacy_overlap_window,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".into(), "RG1".into(), options);
        let output = caller.consensus_reads_typed(records).unwrap();
        assert_eq!(caller.stats.rejection_reasons.get(&reason), Some(&4));
        assert_rejected_whole_family(&caller, &output, 4);
    }

    /// A deletion outside the region the two strands share must not reject the family.
    ///
    /// - forward: `2S124M1D3M` at 201 (reference span 201-328, the deletion at 325)
    /// - reverse: `3S124M2S`   at 200 (reference span 200-323)
    ///
    /// This is the fulcrumgenomics/fgumi#761 shape, and it dovetails at *both* ends: the
    /// reverse read's alignment opens one base to the left of the forward read's, and the
    /// forward read's runs past the reverse read's close. The deletion sits at 325, two bases
    /// beyond where the reverse read stops aligning, so the two strands are in register over
    /// every reference position they both cover — the deletion is not evidence that they
    /// disagree.
    ///
    /// The consensus is 127 bases: overlap clipping gives each read up two bases (#752), and
    /// the clip leaves both strands the same number of query bases past the last reference
    /// position they share, so the two single-strand consensuses line up index for index with
    /// no padding.
    #[test]
    fn test_terminal_indel_outside_the_shared_region_calls_a_consensus() {
        let (caller, output) = call_codec_family(codec_template(
            201,
            &[(Kind::SoftClip, 2), (Kind::Match, 124), (Kind::Deletion, 1), (Kind::Match, 3)],
            200,
            &[(Kind::SoftClip, 3), (Kind::Match, 124), (Kind::SoftClip, 2)],
        ));

        let stats = caller.statistics();
        assert_eq!(output.count, 1, "the family must produce a consensus");
        assert_eq!(
            stats.rejection_reasons.values().sum::<usize>(),
            0,
            "the deletion lies outside the shared region, so nothing may be rejected"
        );
        let consensus = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(consensus.len(), 1, "exactly one consensus fragment");
        assert_eq!(
            consensus[0].bases.len(),
            127,
            "both strands keep 127 bases after the overlap clip, so the consensus is 127 long"
        );
        // The consensus is the reference sequence the two strands share, with the terminal
        // deletion skipped; the lone `N` is the single-strand edge past the reverse read's
        // close. A mis-placed clip would shift these bases while leaving the length intact.
        assert_eq!(
            &consensus[0].bases[..],
            b"ANTAACTTTTTGATAGTAGCGGGAGTAGGAGTAAATCTTGTACTAATTAGTGAATATTCTGTTGATGGTGGCTGAAAATTTATAGCTACACAACCAAAAAAATAAAAAACGTTAGTCAATAGCATNA",
            "the consensus must be the reference sequence the two strands share",
        );
    }

    /// The control the fix must not weaken: a deletion *inside* the shared region still
    /// rejects the family, because there the two strands really are out of register.
    ///
    /// - forward: `2S60M1D67M` at 201 (reference span 201-328, the deletion at 261)
    /// - reverse: `3S124M2S`   at 200 (reference span 200-323)
    ///
    /// The geometry is otherwise the sibling of
    /// [`test_terminal_indel_outside_the_shared_region_calls_a_consensus`]; only the
    /// deletion's position moves, from past the reverse read's aligned end to the middle of
    /// the region both strands cover.
    #[test]
    fn test_indel_inside_the_shared_region_is_still_rejected() {
        let records = codec_template(
            201,
            &[(Kind::SoftClip, 2), (Kind::Match, 60), (Kind::Deletion, 1), (Kind::Match, 67)],
            200,
            &[(Kind::SoftClip, 3), (Kind::Match, 124), (Kind::SoftClip, 2)],
        );
        let record_count = records.len();
        let (caller, output) = call_codec_family(records);

        let stats = caller.statistics();
        assert_eq!(
            stats.rejection_reasons.get(&CallerRejectionReason::IndelErrorBetweenStrands),
            Some(&record_count),
            "a deletion inside the shared region is a genuine disagreement between the strands"
        );
        assert_rejected_whole_family(&caller, &output, record_count);
    }

    /// Asserts the invariant this reordering must preserve: the family was rejected, no
    /// consensus came out of it, and every one of its records is accounted for — once —
    /// in the filtered total and across the rejection reasons.
    ///
    /// Only which reason holds the records is allowed to move, so the attribution tests
    /// share this and differ solely in the reason they expect.
    fn assert_rejected_whole_family(
        caller: &CodecConsensusCaller,
        output: &ConsensusOutput,
        record_count: usize,
    ) {
        let stats = caller.statistics();
        let expected = u64::try_from(record_count).expect("fixture size fits in u64");

        assert_eq!(output.count, 0, "the family is rejected, so no consensus is emitted");
        assert_eq!(stats.consensus_reads_generated, 0, "no consensus read may be constructed");
        assert_eq!(stats.total_input_reads, expected, "every input record must be accounted for");
        assert_eq!(
            stats.reads_filtered, expected,
            "the rejected total must still cover the whole family"
        );
        let total_rejected: usize = stats.rejection_reasons.values().sum();
        assert_eq!(
            total_rejected, record_count,
            "the family must be rejected exactly once, under exactly one reason"
        );
    }

    /// Builds a two-template CODEC family whose longest R1 closes long after its longest
    /// R2 — the mirror of [`cross_template_overlap_fixture`].
    ///
    /// - Template `tA`: R1 `100 100M` (100-199, positive), R2 `160 40M` (160-199, negative).
    /// - Template `tB`: R1 `120 30M` (120-149, positive), R2 `120 50M` (120-169, negative).
    ///
    /// As with the sibling fixture, no template is overlap-clipped. The longest R1 is
    /// `tA`'s (100 reference bases) and the longest R2 is `tB`'s (50 beats 40), so the two
    /// alignments meet only over `[120, 169]` and the longest R1 runs 30 bases past the
    /// longest R2's close. Not one of the four CIGARs carries an indel.
    fn window_end_past_r2_fixture() -> Vec<RawRecord> {
        let mut records = create_fr_pair(
            "tA",
            100,
            160,
            100,
            35,
            &[(Kind::Match, 100)],
            &[(Kind::Match, 40)],
            "mi",
            Some("ACC-TGA"),
            false,
            true,
        );
        records.extend(create_fr_pair(
            "tB",
            120,
            120,
            50,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 50)],
            "mi",
            Some("ACC-TGA"),
            false,
            true,
        ));
        records
    }

    /// A family the geometry cannot lay out on one axis is rejected — but not as an indel
    /// error, because it has no indel.
    ///
    /// The two alignments meet over `[120, 169]` and are in register throughout it, so the
    /// phase check passes. What defeats this family is the layout: the consensus can only
    /// run from the longest R1's start to the longest R2's end, 70 bases, which is shorter
    /// than the 100-base R1 single-strand consensus it would have to contain. That is
    /// `ClipOverlapFailed`, the reason fgbio gives when the consensus comes out shorter
    /// than a single strand (`CodecConsensusCaller.scala:245-247`).
    ///
    /// Before fulcrumgenomics/fgumi#761 the window ran to the longest R1's end, 30 bases
    /// past where the longest R2 stops aligning; the longest R2's query position there read
    /// as htsjdk's out-of-range `0`, the phase check failed, and this indel-free family was
    /// counted under `IndelErrorBetweenStrands`. The verdict is the same either way — the
    /// family is rejected and emits nothing, which [`assert_rejected_whole_family`] pins —
    /// so only the bucket moves, onto the reason that is true of it.
    #[test]
    fn test_r1_running_past_r2_is_not_an_indel_error() {
        let fixture = window_end_past_r2_fixture();
        let record_count = fixture.len();
        let (caller, output) = call_codec_family(fixture);

        let stats = caller.statistics();
        assert_eq!(
            stats.rejection_reasons.get(&CallerRejectionReason::ClipOverlapFailed),
            Some(&record_count),
            "the consensus is shorter than a single strand, which is ClipOverlapFailed"
        );
        assert!(
            !stats.rejection_reasons.contains_key(&CallerRejectionReason::IndelErrorBetweenStrands),
            "no CIGAR in this family has an indel, so none of it may be counted as one"
        );

        assert_rejected_whole_family(&caller, &output, record_count);
    }

    /// The phase check itself must mirror fgbio's arithmetic on htsjdk's out-of-range
    /// sentinel. `r1` covers 200-249 and `r2` covers 199-300, so the window start (199)
    /// is outside `r1`: htsjdk returns `0` there, and `0 - 1 == 50 - 51` puts the two
    /// reads in phase. Failing closed on the out-of-range boundary instead would send
    /// the family to `IndelErrorBetweenStrands` (fulcrumgenomics/fgumi#749).
    ///
    /// The boundaries are passed to the predicate directly, since the caller clamps its
    /// window to the two alignments and so no longer produces one
    /// (fulcrumgenomics/fgumi#761). This pins the predicate as fgbio's rather than a
    /// stricter one, for any boundary it is handed.
    #[test]
    fn test_check_overlap_phase_out_of_range_start_uses_fgbio_sentinel() {
        let options = CodecConsensusOptions::default();
        let caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let mut b1 = SamBuilder::new();
        b1.read_name(b"r1")
            .sequence(&[b'A'; 50])
            .qualities(&[30; 50])
            .pos(199) // 0-based (1-based position 200)
            .cigar_ops(&[encode_op(0, 50)]); // 50M
        let r1 = b1.build();

        let mut b2 = SamBuilder::new();
        b2.read_name(b"r2")
            .sequence(&[b'A'; 102])
            .qualities(&[30; 102])
            .pos(198) // 0-based (1-based position 199)
            .cigar_ops(&[encode_op(0, 102)]); // 102M
        let r2 = b2.build();

        assert!(
            caller.check_overlap_phase(&r1, &r2, 199, 249),
            "an overlap start outside r1 must be read as fgbio reads it (htsjdk's 0), not as a phase failure"
        );
    }

    /// Port of fgbio test: "make a consensus where R2 has a deletion outside of the overlap region"
    ///
    /// fgumi matches fgbio behavior: a 40bp consensus that *skips* the deleted
    /// region. Both halves of that matter, and only the second is interesting —
    /// an implementation that ignored R2's `25M5D5M` would also emit 40 bases,
    /// just the contiguous reference span 1-40. What distinguishes them is which
    /// bases occupy the final five positions, so this asserts the sequence —
    /// single-strand tails included, since a single-strand position keeps its
    /// covering strand's base rather than being no-called.
    #[test]
    fn test_make_consensus_r2_deletion() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // R1 at pos 1 with 30M, R2 at pos 11 with 25M5D5M
        // In fgbio: start1=1, start2=11, cigar1="30M", cigar2="25M5D5M"
        // R2 has a 5bp deletion outside the overlap region
        let reads = create_fr_pair(
            "read1",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 25), (Kind::Deletion, 5), (Kind::Match, 5)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        // Should produce consensus
        assert_eq!(output.count, 1, "Should produce one consensus read");

        // R1 covers reference 1-30 and R2 covers 11-35 then 41-45, so the
        // consensus is reference 1-35 joined to reference 41-45: 40 bases, with
        // the 5bp deletion (reference 36-40) excised.
        let expected = [&REF_BASES[0..35], &REF_BASES[40..45]].concat();
        let unshifted = &REF_BASES[0..40];
        assert_ne!(
            expected.as_slice(),
            unshifted,
            "fixture guard: the deleted bases must make the shifted and unshifted spans differ, \
             or this test could not observe the deletion"
        );

        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];
        assert_eq!(
            String::from_utf8_lossy(&consensus.bases),
            String::from_utf8_lossy(&expected),
            "the 5bp deletion must excise reference positions 36-40 from the consensus"
        );
    }

    /// Port of fgbio test: "make a consensus where the reads have soft-clipping outside of the overlap region"
    ///
    /// The subject is that soft-clipped bases are *retained* and therefore shift
    /// the aligned reference bases inward: R1's leading `5S` pushes reference
    /// position 1 to consensus offset 5, and R2's trailing `5S` adds five more
    /// bases past the aligned span. A length-only assertion cannot see that —
    /// 45 bases arranged in any order satisfy it — so this pins the layout by
    /// asserting the placeholder bases sit at the two ends with the reference
    /// span between them, single-strand tails included (a single-strand
    /// position keeps its covering strand's base rather than being no-called).
    #[test]
    fn test_make_consensus_soft_clipping() {
        /// Length of the soft clip on each read, and so of the placeholder run
        /// at each end of the consensus.
        const SOFT_CLIP_LENGTH: usize = 5;

        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // R1 at pos 1 with 5S25M (5bp soft-clip at start)
        // R2 at pos 11 with 25M5S (5bp soft-clip at end)
        // This creates a situation where:
        // - R1 aligned region: 1-25 (25bp aligned, 5bp soft-clipped at start)
        // - R2 aligned region: 11-35 (25bp aligned, 5bp soft-clipped at end)
        // - Overlap: 11-25 (15bp)
        // - Output should include soft-clipped bases from both ends
        let reads = create_fr_pair(
            "read1",
            1,
            11,
            30,
            35,
            &[(Kind::SoftClip, 5), (Kind::Match, 25)],
            &[(Kind::Match, 25), (Kind::SoftClip, 5)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        // Should produce consensus
        assert_eq!(output.count, 1, "Should produce one consensus read");

        // fgbio expects length 45: 5 (R1 soft-clip) + 35 (REF[0..35]) + 5 (R2 soft-clip).
        // The soft-clipped bases are the fixture's placeholder, which REF_BASES
        // does not open with, so their presence and position are observable.
        let expected = [
            &[PLACEHOLDER_BASE; SOFT_CLIP_LENGTH][..],
            &REF_BASES[0..35],
            &[PLACEHOLDER_BASE; SOFT_CLIP_LENGTH][..],
        ]
        .concat();

        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];
        assert_eq!(
            String::from_utf8_lossy(&consensus.bases),
            String::from_utf8_lossy(&expected),
            "the soft clips must be retained at both ends, shifting reference position 1 to \
             consensus offset {SOFT_CLIP_LENGTH}"
        );
    }

    /// Port of fgbio test: "make a consensus where both reads are soft-clipped at the same end and fully overlapped"
    ///
    /// Both strands carry the same `5S25M` at the same position, so the two
    /// claims in the name are separately assertable: the shared soft clip is
    /// retained at the front (bases), and the pair is *fully* overlapped, so
    /// there is no single-strand tail and every position is a duplex position
    /// (a single, uniform quality across the whole consensus, because the
    /// duplex-agreement rule sums both strands' qualities at every position —
    /// contrast `test_make_consensus_soft_clipping`, whose single-strand tails
    /// carry one strand's quality and so sit below its overlap).
    #[test]
    fn test_make_consensus_both_soft_clipped_same_end() {
        /// Length of the soft clip both reads share, and so of the placeholder
        /// run at the front of the consensus.
        const SOFT_CLIP_LENGTH: usize = 5;
        /// The quality every position carries. Pinned as well as asserted
        /// uniform, since uniformity alone would be satisfied by a fold that
        /// collapsed every position to one *wrong* value (`MIN_PHRED`, say).
        /// Each strand's single-read consensus attenuates the input quality of
        /// 35 by the default `error_rate_post_umi` of 40, giving 33, and duplex
        /// agreement sums the two strands: 33 + 33 = 66.
        const EXPECTED_DUPLEX_QUAL: PhredScore = 66;

        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Both R1 and R2 at pos 1 with 5S25M (both soft-clipped at start)
        // They are fully overlapped
        // In fgbio, R2's bases are set to match R1's soft-clipped sequence
        let reads = create_fr_pair(
            "read1",
            1,
            1,
            30,
            35,
            &[(Kind::SoftClip, 5), (Kind::Match, 25)],
            &[(Kind::SoftClip, 5), (Kind::Match, 25)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        // Should produce consensus
        assert_eq!(output.count, 1, "Should produce one consensus read");

        // fgbio expects length 30: 5 (soft-clip) + 25 (aligned)
        let expected = [&[PLACEHOLDER_BASE; SOFT_CLIP_LENGTH][..], &REF_BASES[0..25]].concat();

        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];
        assert_eq!(
            String::from_utf8_lossy(&consensus.bases),
            String::from_utf8_lossy(&expected),
            "the shared soft clip must be retained ahead of the 25bp aligned reference span"
        );
        let (&first_qual, rest) =
            consensus.quals.split_first().expect("a 30bp consensus has qualities");
        assert!(
            rest.iter().all(|&q| q == first_qual),
            "a fully overlapped pair has no single-strand tail, so every position is a duplex \
             position and carries the same quality; got {:?}",
            consensus.quals
        );
        assert_eq!(
            first_qual, EXPECTED_DUPLEX_QUAL,
            "every position is a duplex position, so each carries both strands' summed quality"
        );
    }

    /// Port of fgbio test: "not emit a consensus when the reads are a cross-chromosomal chimeric pair"
    ///
    /// The subject is `is_primary_fr_pair_raw`'s same-reference check, so the fixture has to
    /// reach it. The pair therefore *overlaps* (R1 at 1, R2 at 11, both `30M`): the geometry the
    /// suite's other fixtures use to produce a consensus, so the only thing standing between this
    /// family and an emitted record is the chromosome it was moved to. The old fixture used
    /// starts `100`/`135`, spanning 100-129 and 135-164 with no overlap at all, and was rejected
    /// as `InsufficientOverlap` in phase 4 — long after phase 2 had already dropped it. Deleting
    /// the two `set_ref_id` calls left that version green (issue #771).
    ///
    /// The rejection *reason* is asserted, not merely the absence of output: a family can fail to
    /// emit for a dozen reasons, and only one of them is the one this test is named for. It is
    /// `NotPrimaryFrPair` because the cross-chromosome check lives inside
    /// `is_primary_fr_pair_raw`, the same phase-2 gate `test_not_emit_consensus_for_rf_pair`
    /// pins for a non-FR orientation.
    #[test]
    fn test_not_emit_consensus_chimeric_pair() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };

        // R1 at 1 and R2 at 11, both 30M: 20 reference positions of overlap, so the pair clears
        // the `min_duplex_length` gate that rejected the old non-overlapping fixture.
        let build_pair = || {
            create_fr_pair(
                "read1",
                1,
                11,
                30,
                35,
                &[(Kind::Match, 30)],
                &[(Kind::Match, 30)],
                "hi",
                Some("ACC-TGA"),
                false,
                true,
            )
        };

        // Control: the same family, left on one chromosome, does emit a consensus. Without this
        // the test cannot distinguish "rejected for being chimeric" from "this fixture never
        // consenses" — which is exactly how the old fixture passed for the wrong reason.
        let mut control_caller =
            CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options.clone());
        let control = control_caller
            .consensus_reads_from_sam_records(build_pair())
            .expect("consensus_reads_from_sam_records should succeed");
        assert_eq!(
            control.count, 1,
            "fixture guard: the pair must consense while both reads are on one chromosome"
        );

        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);
        let mut reads = build_pair();

        // Modify R1 to be on a different reference (chromosome)
        reads[0].view_mut().set_ref_id(2); // Different chromosome
        // Update mate's reference for consistency
        reads[1].view_mut().set_mate_ref_id(2);

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        // Should not emit consensus for chimeric pairs
        assert_eq!(
            output.count, 0,
            "Should not emit consensus for cross-chromosomal chimeric pair"
        );
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::NotPrimaryFrPair),
            Some(&2),
            "both records of the chimeric template must be rejected by the same-reference check"
        );
        assert_eq!(
            caller.stats.rejection_reasons.len(),
            1,
            "the chimeric check must be the only thing that rejected this family; got {:?}",
            caller.stats.rejection_reasons
        );
    }

    /// Port of fgbio test: "not emit a consensus when R1's end lands in an indel in R2"
    ///
    /// fgumi now matches fgbio behavior: rejects pairs where overlap boundary lands in an indel.
    #[test]
    fn test_not_emit_consensus_r1_end_in_indel() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // R1 at pos 1 with 30M
        // R2 at pos 11 with 19M2D11M
        // R1 ends at position 30, which lands inside R2's deletion at position 30-31
        let reads = create_fr_pair(
            "read1",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 19), (Kind::Deletion, 2), (Kind::Match, 11)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        // fgbio rejects this because R1's end lands in an indel in R2
        // fgumi now implements this check and should also reject
        assert_eq!(
            output.count, 0,
            "Should not emit consensus when R1's end lands in an indel in R2"
        );
    }

    /// Port of fgbio test: "mask end qualities"
    ///
    /// `--outer-bases-qual` **assigns** its value to the outermost `--outer-bases-length`
    /// positions at each end, and leaves the interior alone. Both halves are asserted, per
    /// position: the ends must be exactly the masked quality, and every interior position must
    /// be above it.
    ///
    /// The earlier version asserted only `q <= 5` over the two ends and never looked at the
    /// interior, so masking *every* base to 0 — the one outcome a test named for masking *ends*
    /// exists to exclude — passed both of its loops (issue #771).
    #[test]
    fn test_mask_end_qualities() {
        // This tests the outer_bases_qual and outer_bases_length options
        // Create a consensus with outerBasesLength=7 and outerBasesQual=5
        const OUTER_LENGTH: usize = 7;
        const OUTER_QUAL: PhredScore = 5;
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            outer_bases_length: OUTER_LENGTH,
            outer_bases_qual: Some(OUTER_QUAL),
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Create a simple FR pair with high quality bases
        let reads = create_fr_pair(
            "read1",
            1,
            1,
            50,
            90, // High base quality
            &[(Kind::Match, 50)],
            &[(Kind::Match, 50)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(output.count, 1, "Should produce one consensus read");

        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];
        let quals = &consensus.quals;
        assert_eq!(
            quals.len(),
            50,
            "fixture guard: both reads span reference 1-50, so the consensus is 50 positions and \
             has an interior between the two masked ends"
        );

        let is_outer = |i: usize| i < OUTER_LENGTH || i >= quals.len() - OUTER_LENGTH;
        for (i, &q) in quals.iter().enumerate() {
            if is_outer(i) {
                assert_eq!(
                    q, OUTER_QUAL,
                    "outer base {i} must be assigned the outer-bases quality"
                );
            } else {
                // The half the old assertion missed: masking every position also satisfies "the
                // ends are at most 5".
                assert!(
                    q > OUTER_QUAL,
                    "interior base {i} is not an outer base and must keep its consensus \
                     quality, but has qual {q}"
                );
            }
        }
    }

    /// Port of fgbio test: "mask single stranded regions _and_ bases"
    ///
    /// `--single-strand-qual` masks the *quality* of every position only one
    /// strand covers, and leaves everything else alone. Both halves are pinned
    /// per position here: the two single-strand tails must be at the masked
    /// quality and the duplex middle must not, which is what says the mask
    /// landed on the right positions rather than on all of them or none.
    ///
    /// The bases are asserted too, and they are *not* no-calls: the mask only
    /// touches qualities, and `build_duplex_consensus_from_padded`'s
    /// single-strand branch keeps the covering strand's base unless that
    /// strand's quality is `MIN_PHRED`, which this fixture's base quality of 90
    /// never reaches.
    #[test]
    fn test_mask_single_stranded_regions() {
        // Consensus offsets, 0-based: R1 covers 0..30 (reference 1-30) and R2
        // covers 19..49 (reference 20-49), so 19..30 is duplex and the rest is
        // single-stranded.
        const SINGLE_STRAND_QUAL: PhredScore = 4;
        const DUPLEX: std::ops::Range<usize> = 19..30;
        const CONSENSUS_LENGTH: usize = 49;
        /// The quality every duplex position carries. Pinned rather than merely
        /// bounded below, so a capping or rounding regression that collapsed the
        /// middle to some other single value is still caught. The fixture's base
        /// quality of 90 saturates each strand's single-read consensus at the
        /// default `error_rate_post_umi` of 40, and duplex agreement sums the two
        /// strands: 40 + 40 = 80.
        const DUPLEX_QUAL: PhredScore = 80;

        // In fgbio, `maskCodecConsensusQuals` assigns `--single-strand-qual` to
        // every position one of the two padded strands does not cover. It
        // rewrites qualities only — the bases are left as the duplex fold
        // produced them.
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            single_strand_qual: Some(SINGLE_STRAND_QUAL),
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Create a pair where R1 and R2 don't fully overlap
        // R1: pos 1-30, R2: pos 20-49
        // Overlap region: 20-30 (duplex)
        // Single-strand regions: 1-19 (R1 only), 31-49 (R2 only)
        let reads = create_fr_pair(
            "read1",
            1,
            20,
            30,
            90, // High base quality
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "hi",
            Some("ACC-TGA"),
            false,
            true,
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(output.count, 1, "Should produce one consensus read");

        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];

        assert_eq!(
            String::from_utf8_lossy(&consensus.bases),
            String::from_utf8_lossy(&REF_BASES[0..CONSENSUS_LENGTH]),
            "masking single-strand qualities must not disturb the bases, which stay the \
             reference over the pair's whole span"
        );
        assert_eq!(
            consensus.quals.len(),
            CONSENSUS_LENGTH,
            "one quality per base over the pair's whole span"
        );

        for (offset, &qual) in consensus.quals.iter().enumerate() {
            if DUPLEX.contains(&offset) {
                assert_eq!(
                    qual, DUPLEX_QUAL,
                    "offset {offset} is covered by both strands, so it must escape the mask and \
                     carry both strands' summed quality"
                );
            } else {
                assert_eq!(
                    qual, SINGLE_STRAND_QUAL,
                    "offset {offset} is covered by one strand and must be masked to \
                     --single-strand-qual"
                );
            }
        }
    }

    /// Builds a `SingleStrandConsensus` for masking tests: `bases` + `quals`, everything else zeroed.
    fn ss_for_mask(bases: &[u8], quals: Vec<PhredScore>) -> SingleStrandConsensus {
        let len = bases.len();
        SingleStrandConsensus {
            bases: bases.to_vec(),
            quals,
            depths: vec![2; len],
            errors: vec![0; len],
            raw_read_count: 2,
            ref_start: 0,
            ref_end: len.saturating_sub(1),
            is_negative_strand: false,
        }
    }

    /// CODEC3-05: single-strand tails are padded with lowercase `n`; `--single-strand-qual`
    /// masking must fire on them (the previous code only matched uppercase `N`).
    #[test]
    fn test_mask_consensus_quals_masks_lowercase_n_single_strand_tails() {
        let options = CodecConsensusOptions {
            single_strand_qual: Some(20),
            outer_bases_qual: None,
            outer_bases_length: 0,
            ..CodecConsensusOptions::default()
        };
        let caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let consensus = ss_for_mask(b"ACGTA", vec![40, 40, 40, 40, 40]);
        // padded_r1 lacks coverage at 0,1 (lowercase 'n'); padded_r2 lacks coverage at 4.
        let padded_r1 = ss_for_mask(b"nnGTA", vec![0, 0, 40, 40, 40]);
        let padded_r2 = ss_for_mask(b"ACGTn", vec![40, 40, 40, 40, 0]);

        let masked = caller.mask_consensus_quals_query_based(consensus, &padded_r1, &padded_r2);
        // Single-strand positions {0,1,4} -> Q20; duplex positions {2,3} unchanged.
        assert_eq!(masked.quals, vec![20, 20, 40, 40, 20]);
    }

    /// CODEC3-06: outer masking is applied FIRST and ASSIGNS (not `min`), and single-strand
    /// masking (applied second) wins where the two regions overlap.
    #[test]
    fn test_mask_consensus_quals_outer_first_then_single_strand_wins() {
        let options = CodecConsensusOptions {
            single_strand_qual: Some(20),
            outer_bases_qual: Some(10),
            outer_bases_length: 2,
            ..CodecConsensusOptions::default()
        };
        let caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Position 1 starts at Q5 (below the Q10 outer quality) so this case distinguishes
        // assignment from `min`: outer masking assigning Q10 raises it to Q10, whereas
        // `min(Q5, Q10)` would leave it at Q5.
        let consensus = ss_for_mask(b"ACGTAC", vec![40, 5, 40, 40, 40, 40]);
        // Position 0 is single-strand (a='n'); the rest are duplex.
        let padded_r1 = ss_for_mask(b"nCGTAC", vec![0, 40, 40, 40, 40, 40]);
        let padded_r2 = ss_for_mask(b"ACGTAC", vec![40, 40, 40, 40, 40, 40]);

        let masked = caller.mask_consensus_quals_query_based(consensus, &padded_r1, &padded_r2);
        // Outer (len 2) assigns Q10 to {0,1,4,5} (position 1's Q5 is raised to Q10, proving
        // assignment rather than min); then single-strand assigns Q20 to {0}, winning over the
        // outer Q10 there. (The old min+single-strand-first order left position 0 at Q10.)
        assert_eq!(masked.quals, vec![20, 10, 40, 40, 10, 10]);
    }

    /// Test that uppercase 'N' (`NoCall`) from one strand masks the result to N,
    /// but lowercase 'n' (padding) does not mask the result.
    /// This matches fgbio's behavior where only uppercase 'N' is considered `NoCall`.
    #[test]
    fn test_nocall_masking_uppercase_n() {
        // Create two single-strand consensuses:
        // Position 0: Both have valid bases (A, A) - should agree
        // Position 1: Strand A has 'N' (uppercase NoCall), strand B has 'T' - should mask to N
        // Position 2: Strand A has 'A', strand B has 'N' (uppercase NoCall) - should mask to N
        // Position 3: Strand A has 'n' (lowercase padding), strand B has 'G' - should NOT mask, use G
        // Position 4: Strand A has 'C', strand B has 'n' (lowercase padding) - should NOT mask, use C
        let ss_a = SingleStrandConsensus {
            bases: b"ANAnC".to_vec(),
            quals: vec![40, 2, 40, 0, 40], // N has qual 2 (NoCallQual), n has qual 0 (padding)
            depths: vec![2, 0, 2, 0, 2],
            errors: vec![0, 0, 0, 0, 0],
            raw_read_count: 2,
            ref_start: 0,
            ref_end: 4,
            is_negative_strand: false,
        };

        let ss_b = SingleStrandConsensus {
            bases: b"ATNGn".to_vec(),
            quals: vec![40, 40, 2, 40, 0], // N has qual 2 (NoCallQual), n has qual 0 (padding)
            depths: vec![2, 2, 0, 2, 0],
            errors: vec![0, 0, 0, 0, 0],
            raw_read_count: 2,
            ref_start: 0,
            ref_end: 4,
            is_negative_strand: true,
        };

        let (duplex, _tally) =
            CodecConsensusCaller::build_duplex_consensus_from_padded(&ss_a, &ss_b);

        // Position 0: Both have A, should be A
        assert_eq!(duplex.bases[0], b'A', "Position 0: Both have A, should agree");

        // Position 1: A has N (uppercase), B has T -> should mask to N
        assert_eq!(
            duplex.bases[1], b'N',
            "Position 1: Strand A has uppercase N (NoCall), should mask to N"
        );

        // Position 2: A has A, B has N (uppercase) -> should mask to N
        assert_eq!(
            duplex.bases[2], b'N',
            "Position 2: Strand B has uppercase N (NoCall), should mask to N"
        );

        // Position 3: A has n (lowercase padding), B has G -> should NOT mask, use G
        assert_eq!(
            duplex.bases[3], b'G',
            "Position 3: Strand A has lowercase n (padding), should use strand B's base G"
        );

        // Position 4: A has C, B has n (lowercase padding) -> should NOT mask, use C
        assert_eq!(
            duplex.bases[4], b'C',
            "Position 4: Strand B has lowercase n (padding), should use strand A's base C"
        );
    }

    /// Regression (CLI CRITICAL): the per-base duplex depth must be the sum of each
    /// strand's per-base depth CAPPED at fgbio's `Short` ceiling first
    /// (`min(da,32767) + min(db,32767)`), not the raw `da + db`. A raw u16 sum both
    /// diverges from fgbio and OVERFLOWS u16 for very deep families — here
    /// `40000 + 40000 = 80000 > u16::MAX`, which panicked in debug before the fix.
    #[test]
    fn test_duplex_per_base_depth_caps_each_strand_before_summing() {
        // Both strands agree on both bases (drives the `da + db` agreement branch),
        // with per-base depths at/above the `Short` ceiling.
        let deep = SingleStrandConsensus {
            bases: b"AC".to_vec(),
            quals: vec![40, 40],
            depths: vec![40_000, u16::MAX], // 40000 > 32767; u16::MAX = 65535
            errors: vec![0, 0],
            raw_read_count: 40_000,
            ref_start: 0,
            ref_end: 1,
            is_negative_strand: false,
        };
        let ss_a = deep.clone();
        let ss_b = SingleStrandConsensus { is_negative_strand: true, ..deep };

        let (duplex, _tally) =
            CodecConsensusCaller::build_duplex_consensus_from_padded(&ss_a, &ss_b);

        // min(40000,32767)+min(40000,32767) = 32767+32767 = 65534, and
        // min(65535,32767)+min(65535,32767) = 65534 too — both fit u16 (no overflow).
        assert_eq!(
            duplex.depths,
            vec![65_534, 65_534],
            "per-base duplex depth must be the sum of Short-capped strand depths, not the raw \
             (overflowing) da + db"
        );
    }

    /// Defensive regression: the per-base combined duplex ERROR count must sum the two
    /// strands' per-base errors in a type wider than `u16` and saturate at fgbio's `Short`
    /// ceiling, so a strand value above the ceiling can never overflow the `u16` error store.
    /// The single-strand caller already Short-caps per-base errors at push, so this
    /// above-ceiling input (`errors = [40000, …]`) is a contract-level state the real
    /// pipeline does not produce — but a raw `ea + eb` on `u16` would still panic in debug
    /// (and wrap in release) on it. Companion of
    /// `test_duplex_per_base_depth_caps_each_strand_before_summing` for the error array.
    #[test]
    fn test_duplex_per_base_error_caps_before_summing() {
        // Both strands agree on both bases (drives the `ea + eb` agreement branch), each
        // carrying a per-base error above the `Short` ceiling (a contract-level input; the
        // single-strand caller would have capped these to 32767 at push).
        let deep = SingleStrandConsensus {
            bases: b"AC".to_vec(),
            quals: vec![40, 40],
            depths: vec![u16::MAX, u16::MAX],
            errors: vec![40_000, 40_000], // 40000 + 40000 = 80000 > u16::MAX
            raw_read_count: u16::MAX as usize,
            ref_start: 0,
            ref_end: 1,
            is_negative_strand: false,
        };
        let ss_a = deep.clone();
        let ss_b = SingleStrandConsensus { is_negative_strand: true, ..deep };

        let (duplex, _tally) =
            CodecConsensusCaller::build_duplex_consensus_from_padded(&ss_a, &ss_b);

        // min(40000+40000, 32767) = 32767 per base — capped at the Short ceiling, not the
        // (overflowing) raw u16 sum. The downstream cE numerator re-clamps to the same value.
        assert_eq!(
            duplex.errors,
            vec![32_767, 32_767],
            "per-base duplex error must be the Short-capped wide-int sum of the strand errors, \
             not the raw (overflowing) ea + eb"
        );
    }

    /// The emitted error-rate NUMERATORS (aE/bE/cE) must sum per-base errors capped at fgbio's
    /// `Short` ceiling, matching fgbio's capped `errors` `Array[Short]` — not just the depth
    /// denominators that #552 already capped. A per-base error above 32767 left uncapped inflates
    /// the rate past fgbio's value. Companion to the per-base depth-cap test above.
    #[test]
    fn test_codec_error_rate_numerator_caps_at_fgbio_short_ceiling() {
        let options = CodecConsensusOptions::default();
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // AB strand: first base's error count exceeds the Short ceiling; depths saturate too.
        let ss_a = SingleStrandConsensus {
            bases: b"ACGT".to_vec(),
            quals: vec![30, 30, 30, 30],
            depths: vec![40_000, 40_000, 40_000, 40_000], // capped denominator: 32767 each
            errors: vec![40_000, 0, 0, 0],                // first base's errors exceed the ceiling
            raw_read_count: 40_000,
            ref_start: 0,
            ref_end: 3,
            is_negative_strand: false,
        };
        // BA strand: below the ceiling, no errors.
        let ss_b = SingleStrandConsensus {
            bases: b"ACGT".to_vec(),
            quals: vec![30, 30, 30, 30],
            depths: vec![30_000, 30_000, 30_000, 30_000],
            errors: vec![0, 0, 0, 0],
            raw_read_count: 30_000,
            ref_start: 0,
            ref_end: 3,
            is_negative_strand: true,
        };
        // Duplex consensus: per-base error above the ceiling drives the cE numerator.
        let consensus = SingleStrandConsensus {
            bases: b"ACGT".to_vec(),
            quals: vec![30, 30, 30, 30],
            depths: vec![65_534, 65_534, 65_534, 65_534],
            errors: vec![40_000, 0, 0, 0],
            raw_read_count: 40_000,
            ref_start: 0,
            ref_end: 3,
            is_negative_strand: false,
        };

        let mut output = ConsensusOutput::default();
        caller
            .build_output_record_into(&mut output, &consensus, &ss_a, &ss_b, None, &[], &[])
            .expect("build_output_record_into should succeed");

        let records = ParsedBamRecord::parse_all(&output.data);
        let rec = &records[0];

        // aE = min(40000,32767) / (32767 * 4) = 32767 / 131068 = 0.25 (uncapped would be 0.3052).
        let ae = rec.get_float_tag(SamTag::AE).expect("aE present");
        let expected_ae = 32_767.0f32 / (32_767.0f32 * 4.0);
        assert!(
            (ae - expected_ae).abs() < 1e-6,
            "aE numerator must cap at the Short ceiling: expected {expected_ae}, got {ae}"
        );
        // bE strand has no errors → 0.
        assert_eq!(rec.get_float_tag(SamTag::BE), Some(0.0), "bE has no errors");
        // cE = min(40000,32767) / totalDepths.sum, totalDepths = (32767 + 30000) * 4.
        let ce = rec.get_float_tag(SamTag::CE).expect("cE present");
        let expected_ce = 32_767.0f32 / ((32_767.0f32 + 30_000.0f32) * 4.0);
        assert!(
            (ce - expected_ce).abs() < 1e-6,
            "cE numerator must cap at the Short ceiling: expected {expected_ce}, got {ce}"
        );
    }

    /// Regression: the combined-depth denominator for `cE` must accumulate in a type wider than
    /// `i32`. Each per-base `totalDepths` entry is Short-capped (`min(da,32767)+min(db,32767)` <=
    /// 65534), so a long consensus overflows a 32-bit sum (here `40_000 * 65_534 > i32::MAX`),
    /// which panicked in debug before the fix. Mirrors the vanilla (`u64`) / duplex (`i64`) callers.
    #[test]
    fn test_codec_ce_denominator_does_not_overflow_for_long_deep_consensus() {
        let options = CodecConsensusOptions::default();
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // A consensus long enough that summing the Short-capped per-base depths exceeds i32::MAX:
        // 40_000 bases * 65_534 = 2_621_360_000 > 2_147_483_647.
        let len = 40_000usize;
        let deep = |is_negative_strand: bool| SingleStrandConsensus {
            bases: vec![b'A'; len],
            quals: vec![40; len],
            depths: vec![u16::MAX; len], // clamps to 32_767 per strand
            errors: vec![0; len],
            raw_read_count: u16::MAX as usize,
            ref_start: 0,
            ref_end: len - 1,
            is_negative_strand,
        };
        let ss_a = deep(false);
        let ss_b = deep(true);
        let consensus = deep(false);

        let mut output = ConsensusOutput::default();
        caller
            .build_output_record_into(&mut output, &consensus, &ss_a, &ss_b, None, &[], &[])
            .expect(
                "build_output_record_into should succeed without overflowing the cE denominator",
            );

        let records = ParsedBamRecord::parse_all(&output.data);
        // No errors -> cE is exactly 0.0; the point is that the denominator was computed without
        // overflowing (an i32 sum would panic in debug before reaching this assertion).
        assert_eq!(
            records[0].get_float_tag(SamTag::CE),
            Some(0.0),
            "cE should be 0.0 for an error-free consensus"
        );
    }

    #[test]
    fn test_to_source_read_for_codec_positive_strand() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Create a forward strand read
        let read = create_test_paired_read(
            "read1",
            b"ACGT",
            &[30, 31, 32, 33],
            true,
            false, // forward strand
            true,
            100,
            &[(Kind::Match, 4)],
        );

        let source = CodecConsensusCaller::to_source_read_for_codec(&read, 0);

        // Forward strand: no revcomp, no reversal
        assert_eq!(source.bases, b"ACGT");
        assert_eq!(source.quals, vec![30, 31, 32, 33]);
        assert_eq!(source.original_idx, 0);
    }

    #[test]
    fn test_to_source_read_for_codec_negative_strand() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Create a reverse strand read
        let read = create_test_paired_read(
            "read1",
            b"ACGT",
            &[30, 31, 32, 33],
            true,
            true, // reverse strand
            false,
            100,
            &[(Kind::Match, 4)],
        );

        let source = CodecConsensusCaller::to_source_read_for_codec(&read, 1);

        // Reverse strand: revcomp bases, reverse quals
        assert_eq!(source.bases, b"ACGT"); // ACGT revcomp is ACGT (palindrome)
        assert_eq!(source.quals, vec![33, 32, 31, 30]); // reversed
        assert_eq!(source.original_idx, 1);
    }

    #[test]
    fn test_to_source_read_for_codec_negative_strand_non_palindrome() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Create a reverse strand read with non-palindromic sequence
        let read = create_test_paired_read(
            "read1",
            b"AACC", // revcomp is GGTT
            &[10, 20, 30, 40],
            true,
            true, // reverse strand
            false,
            100,
            &[(Kind::Match, 4)],
        );

        let source = CodecConsensusCaller::to_source_read_for_codec(&read, 2);

        // Reverse strand: revcomp bases (AACC -> GGTT), reverse quals
        assert_eq!(source.bases, b"GGTT");
        assert_eq!(source.quals, vec![40, 30, 20, 10]); // reversed
        assert_eq!(source.original_idx, 2);
    }

    #[test]
    fn test_to_source_read_clip_exceeds_sequence_length() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Create a 4bp read and clip more than 4bp - should not panic
        let read = create_test_paired_read(
            "read1",
            b"ACGT",
            &[30, 31, 32, 33],
            true,
            false, // forward strand
            true,
            100,
            &[(Kind::Match, 4)],
        );

        // Clip 10 bases from a 4bp read (clip_from_start = false)
        let source = CodecConsensusCaller::to_source_read_for_codec_raw(&read, 0, 10, false, None);
        assert!(source.bases.is_empty(), "Bases should be empty after over-clipping");
        assert!(source.quals.is_empty(), "Quals should be empty after over-clipping");

        // Clip 10 bases from start of a 4bp read (clip_from_start = true)
        let source = CodecConsensusCaller::to_source_read_for_codec_raw(&read, 0, 10, true, None);
        assert!(source.bases.is_empty(), "Bases should be empty after over-clipping from start");
    }

    #[test]
    fn test_to_source_read_clip_exact_sequence_length() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Clip exactly the sequence length - should produce empty but not panic
        let read = create_test_paired_read(
            "read1",
            b"ACGT",
            &[30, 31, 32, 33],
            true,
            false,
            true,
            100,
            &[(Kind::Match, 4)],
        );

        let source = CodecConsensusCaller::to_source_read_for_codec_raw(&read, 0, 4, false, None);
        assert!(source.bases.is_empty());
        assert!(source.quals.is_empty());
    }

    // ========================================================================
    // build_clipped_info tests
    // ========================================================================

    #[test]
    fn test_build_clipped_info_no_clip_forward() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        let read = create_test_paired_read(
            "read1",
            b"ACGTACGT",
            &[30; 8],
            true,
            false, // forward strand
            true,
            100, // 1-based pos -> 0-based = 99
            &[(Kind::Match, 8)],
        );
        let info = CodecConsensusCaller::build_clipped_info(&read, 0, 0);

        assert_eq!(info.raw_idx, 0);
        assert_eq!(info.clip_amount, 0);
        assert!(!info.clip_from_start, "Forward strand should not clip from start");
        assert_eq!(info.clipped_seq_len, 8);
        assert_eq!(info.adjusted_pos, 100); // 1-based
    }

    #[test]
    fn test_build_clipped_info_clip_from_end_forward() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        let read = create_test_paired_read(
            "read1",
            b"ACGTACGT",
            &[30; 8],
            true,
            false, // forward strand
            true,
            100,
            &[(Kind::Match, 8)],
        );
        let info = CodecConsensusCaller::build_clipped_info(&read, 5, 3);

        assert_eq!(info.raw_idx, 5);
        assert_eq!(info.clip_amount, 3);
        assert!(!info.clip_from_start, "Forward strand clips from end");
        assert_eq!(info.clipped_seq_len, 5); // 8 - 3
        assert_eq!(info.adjusted_pos, 100); // Position unchanged for end clipping
    }

    #[test]
    fn test_build_clipped_info_clip_from_start_reverse() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        let read = create_test_paired_read(
            "read1",
            b"ACGTACGT",
            &[30; 8],
            true,
            true, // reverse strand
            false,
            100,
            &[(Kind::Match, 8)],
        );
        let info = CodecConsensusCaller::build_clipped_info(&read, 2, 3);

        assert_eq!(info.raw_idx, 2);
        assert_eq!(info.clip_amount, 3);
        assert!(info.clip_from_start, "Reverse strand should clip from start");
        assert_eq!(info.clipped_seq_len, 5); // 8 - 3
        // Clipping three bases off the start of an all-`M` alignment moves the start by exactly
        // three reference positions. The old `> 100` accepted any forward move, including the
        // wrong one -- every other assertion in this test is exact, and this one now is too.
        assert_eq!(info.adjusted_pos, 103);
    }

    #[test]
    fn test_build_clipped_info_zero_clip_preserves_all() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        let read = create_test_paired_read(
            "read1",
            b"ACGT",
            &[30; 4],
            true,
            false,
            true,
            50,
            &[(Kind::Match, 4)],
        );
        let info = CodecConsensusCaller::build_clipped_info(&read, 0, 0);

        assert_eq!(info.clipped_seq_len, 4);
        assert_eq!(info.adjusted_pos, 50);
        // A zero clip preserves the CIGAR, so the single op must still be the input's `4M` --
        // asserting only `len() == 1` would hold for any one-op CIGAR the clipper substituted.
        assert_eq!(info.clipped_cigar, vec![encode_op(0, 4)]);
    }

    #[test]
    fn test_vanilla_to_single_strand_conversion() {
        let vcr = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C', b'G', b'T'],
            quals: vec![30, 31, 32, 33],
            depths: vec![5, 6, 7, 8],
            errors: vec![0, 1, 0, 1],
            source_reads: None,
            methylation: None,
        };

        let ss = CodecConsensusCaller::vanilla_to_single_strand(vcr.clone(), false, 10);

        assert_eq!(ss.bases, vcr.bases);
        assert_eq!(ss.quals, vcr.quals);
        assert_eq!(ss.depths, vcr.depths);
        assert_eq!(ss.errors, vcr.errors);
        assert_eq!(ss.raw_read_count, 10);
        assert!(!ss.is_negative_strand);
        assert_eq!(ss.ref_start, 0);
        assert_eq!(ss.ref_end, 3); // len - 1
    }

    #[test]
    fn test_vanilla_to_single_strand_negative_strand() {
        let vcr = VanillaConsensusRead {
            id: "test".to_string(),
            bases: vec![b'A', b'C'],
            quals: vec![30, 31],
            depths: vec![5, 6],
            errors: vec![0, 1],
            source_reads: None,
            methylation: None,
        };

        let ss = CodecConsensusCaller::vanilla_to_single_strand(vcr, true, 5);

        assert!(ss.is_negative_strand);
        assert_eq!(ss.raw_read_count, 5);
    }

    /// `statistics()` reports what the caller actually did, on each of its three counters.
    ///
    /// The earlier version constructed a caller, fed it nothing, and asserted three zeroes — a
    /// restatement of `CodecConsensusStats::default()`, which holds for a caller that tracks
    /// nothing at all (issue #771). The zeroes are kept as a starting point, but the counters are
    /// then moved: one family that consenses and one that does not, so
    /// `consensus_reads_generated` and `reads_filtered` are each driven off zero *separately* and
    /// cannot be satisfied by one accumulator standing in for the other.
    #[test]
    fn test_codec_statistics_tracking() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Initial statistics should be zero
        let stats = caller.statistics();
        assert_eq!(stats.total_input_reads, 0);
        assert_eq!(stats.consensus_reads_generated, 0);
        assert_eq!(stats.reads_filtered, 0);

        // A well-formed overlapping FR pair: consenses.
        let consensing = create_fr_pair(
            "kept",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "hi",
            None,
            false,
            true,
        );
        assert_eq!(
            caller
                .consensus_reads_from_sam_records(consensing)
                .expect("consensus_reads_from_sam_records should succeed")
                .count,
            1
        );

        // An RF pair: rejected as NotPrimaryFrPair, so it moves `reads_filtered` and not
        // `consensus_reads_generated`. The starts match `test_not_emit_consensus_for_rf_pair`'s,
        // which put the reverse read's 5' end left of the forward read's — the geometry that
        // makes the orientation genuinely RF rather than a dovetailed FR.
        let rejected = create_fr_pair(
            "dropped",
            100,
            135,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "hi",
            None,
            true,  // R1 reverse
            false, // R2 forward
        );
        assert_eq!(
            caller
                .consensus_reads_from_sam_records(rejected)
                .expect("consensus_reads_from_sam_records should succeed")
                .count,
            0
        );

        let stats = caller.statistics();
        assert_eq!(stats.total_input_reads, 4, "both pairs are counted as input");
        assert_eq!(stats.consensus_reads_generated, 1, "only the FR pair consensed");
        assert_eq!(stats.reads_filtered, 2, "both records of the RF pair were filtered");
        assert_eq!(
            stats.rejection_reasons.get(&CallerRejectionReason::NotPrimaryFrPair),
            Some(&2),
            "the reasons map must be carried through to the reported statistics"
        );
    }

    // ==========================================================================
    // Tests for CIGAR-based utility functions
    // ==========================================================================

    #[test]
    fn test_read_pos_at_ref_pos_simple_match() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Read at position 100 with 20M
        let read = create_test_paired_read(
            "read1",
            &[b'A'; 20],
            &[30; 20],
            true,
            false,
            true,
            100,
            &[(Kind::Match, 20)],
        );

        // Query position at ref_pos 100 (start) should be 1 (1-based)
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 100, false), Some(1));

        // Query position at ref_pos 105 should be 6 (1-based)
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 105, false), Some(6));

        // Query position at ref_pos 119 (end) should be 20 (1-based)
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 119, false), Some(20));

        // Position before alignment should return None
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 99, false), None);

        // Position after alignment should return None
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 120, false), None);
    }

    #[test]
    fn test_read_pos_at_ref_pos_with_insertion() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Read at position 100 with 10M5I10M (25 query bases, 20 ref bases)
        let read = create_test_paired_read(
            "read1",
            &[b'A'; 25],
            &[30; 25],
            true,
            false,
            true,
            100,
            &[(Kind::Match, 10), (Kind::Insertion, 5), (Kind::Match, 10)],
        );

        // Position in first match block
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 100, false), Some(1));
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 109, false), Some(10));

        // Position in second match block (after insertion)
        // ref_pos 110 maps to query position 16 (10 from first M + 5 from I + 1)
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 110, false), Some(16));
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 119, false), Some(25));
    }

    #[test]
    fn test_read_pos_at_ref_pos_with_deletion() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Read at position 100 with 10M5D10M (20 query bases, 25 ref bases)
        let read = create_test_paired_read(
            "read1",
            &[b'A'; 20],
            &[30; 20],
            true,
            false,
            true,
            100,
            &[(Kind::Match, 10), (Kind::Deletion, 5), (Kind::Match, 10)],
        );

        // Position in first match block
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 100, false), Some(1));
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 109, false), Some(10));

        // Position in deletion - should return None with return_last_base_if_deleted=false
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 110, false), None);
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 114, false), None);

        // Position in deletion with return_last_base_if_deleted=true - should return last base before deletion
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 110, true), Some(10));
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 114, true), Some(10));

        // Position in second match block (after deletion)
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 115, false), Some(11));
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 124, false), Some(20));
    }

    #[test]
    fn test_read_pos_at_ref_pos_with_soft_clip() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Read at position 100 with 5S15M (20 query bases, 15 ref bases)
        // Soft clips consume query but not reference
        let read = create_test_paired_read(
            "read1",
            &[b'A'; 20],
            &[30; 20],
            true,
            false,
            true,
            100,
            &[(Kind::SoftClip, 5), (Kind::Match, 15)],
        );

        // ref_pos 100 should map to query position 6 (after 5 soft-clipped bases)
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 100, false), Some(6));
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&read, 114, false), Some(20));
    }

    #[test]
    fn test_check_overlap_phase_compatible() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        let options = CodecConsensusOptions::default();
        let caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Two reads with compatible CIGARs (both 30M)
        let r1 = create_test_paired_read(
            "read1",
            &[b'A'; 30],
            &[30; 30],
            true,
            false,
            true,
            100,
            &[(Kind::Match, 30)],
        );
        let r2 = create_test_paired_read(
            "read2",
            &[b'A'; 30],
            &[30; 30],
            false,
            true,
            false,
            110,
            &[(Kind::Match, 30)],
        );

        // Overlap region: 110-129 (R2 start to R1 end)
        assert!(caller.check_overlap_phase(&r1, &r2, 110, 129));
    }

    /// A deletion carried by only one strand puts the two reads out of phase across the overlap,
    /// and `check_overlap_phase` must report that.
    ///
    /// The outcome is fully determined, not indeterminate as an earlier comment here claimed
    /// while the test discarded its result (issue #771). Over the overlap 100-129: R1's `30M`
    /// puts reference 100 at query 1 and reference 129 at query 30, while R2's `15M5D15M` puts
    /// reference 100 at query 1 and reference 129 at query 25, because the 5bp deletion
    /// (reference 115-119) consumes no query bases. The two offsets are `1 - 1 = 0` at the start
    /// and `30 - 25 = 5` at the end, so the phases differ and the answer is `false`.
    ///
    /// The `30M` control is what makes that attributable to the deletion: it is the same
    /// geometry with the indel removed, and it must be `true`. Without it the assertion could
    /// not tell a phase mismatch from a fixture that never reaches the comparison — a
    /// `read_pos_at_ref_pos_raw` returning `None` for any of the four lookups also yields
    /// `false`.
    #[test]
    fn test_check_overlap_phase_indel_mismatch() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        let options = CodecConsensusOptions::default();
        let caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // R1 with 30M, R2 with 15M5D15M
        let r1 = create_test_paired_read(
            "read1",
            &[b'A'; 30],
            &[30; 30],
            true,
            false,
            true,
            100,
            &[(Kind::Match, 30)],
        );
        let r2 = create_test_paired_read(
            "read2",
            &[b'A'; 30],
            &[30; 30],
            false,
            true,
            false,
            100,
            &[(Kind::Match, 15), (Kind::Deletion, 5), (Kind::Match, 15)],
        );

        assert!(
            !caller.check_overlap_phase(&r1, &r2, 100, 129),
            "R2's 5bp deletion shifts its query offset by 5 across the overlap, so the two \
             strands are out of phase"
        );

        // Control: the same pair with R2's deletion removed is in phase over the same overlap.
        let r2_no_indel = create_test_paired_read(
            "read2",
            &[b'A'; 30],
            &[30; 30],
            false,
            true,
            false,
            100,
            &[(Kind::Match, 30)],
        );
        assert!(
            caller.check_overlap_phase(&r1, &r2_no_indel, 100, 129),
            "fixture guard: without the deletion the same geometry is in phase, so the \
             rejection above is attributable to the indel and not to the overlap window"
        );
    }

    #[test]
    fn test_pad_consensus_right() {
        // Test padding on the right (positive strand)
        let ss = SingleStrandConsensus {
            bases: b"ACGT".to_vec(),
            quals: vec![30, 31, 32, 33],
            depths: vec![5, 6, 7, 8],
            errors: vec![0, 1, 0, 1],
            raw_read_count: 5,
            ref_start: 100,
            ref_end: 103,
            is_negative_strand: false,
        };

        let padded = CodecConsensusCaller::pad_consensus(&ss, 8, false);

        assert_eq!(padded.bases.len(), 8);
        assert_eq!(&padded.bases[0..4], b"ACGT");
        assert_eq!(&padded.bases[4..8], b"nnnn"); // lowercase n for padding
        assert_eq!(padded.quals[4..8], vec![0, 0, 0, 0]);
        assert_eq!(padded.depths[4..8], vec![0, 0, 0, 0]);
    }

    #[test]
    fn test_pad_consensus_left() {
        // Test padding on the left (negative strand)
        let ss = SingleStrandConsensus {
            bases: b"ACGT".to_vec(),
            quals: vec![30, 31, 32, 33],
            depths: vec![5, 6, 7, 8],
            errors: vec![0, 1, 0, 1],
            raw_read_count: 5,
            ref_start: 100,
            ref_end: 103,
            is_negative_strand: true,
        };

        let padded = CodecConsensusCaller::pad_consensus(&ss, 8, true);

        assert_eq!(padded.bases.len(), 8);
        assert_eq!(&padded.bases[0..4], b"nnnn"); // lowercase n for padding
        assert_eq!(&padded.bases[4..8], b"ACGT");
        assert_eq!(padded.quals[0..4], vec![0, 0, 0, 0]);
        assert_eq!(padded.depths[0..4], vec![0, 0, 0, 0]);
    }

    #[test]
    fn test_pad_consensus_no_padding_needed() {
        // Test when consensus is already the target length
        let ss = SingleStrandConsensus {
            bases: b"ACGT".to_vec(),
            quals: vec![30, 31, 32, 33],
            depths: vec![5, 6, 7, 8],
            errors: vec![0, 1, 0, 1],
            raw_read_count: 5,
            ref_start: 100,
            ref_end: 103,
            is_negative_strand: false,
        };

        let padded = CodecConsensusCaller::pad_consensus(&ss, 4, false);

        // Should return unchanged
        assert_eq!(padded.bases, ss.bases);
        assert_eq!(padded.quals, ss.quals);
    }

    #[test]
    fn test_pad_consensus_shorter_target() {
        // Test when target length is shorter than current (should return unchanged)
        let ss = SingleStrandConsensus {
            bases: b"ACGT".to_vec(),
            quals: vec![30, 31, 32, 33],
            depths: vec![5, 6, 7, 8],
            errors: vec![0, 1, 0, 1],
            raw_read_count: 5,
            ref_start: 100,
            ref_end: 103,
            is_negative_strand: false,
        };

        let padded = CodecConsensusCaller::pad_consensus(&ss, 2, false);

        // Should return unchanged since new_length <= current_len. The claim is "unchanged", so
        // every field is compared: a length alone would hold for a truncate-then-repad.
        assert_eq!(padded.bases, ss.bases);
        assert_eq!(padded.quals, ss.quals);
        assert_eq!(padded.depths, ss.depths);
        assert_eq!(padded.errors, ss.errors);
    }

    #[test]
    fn test_mask_consensus_quals_query_based_single_strand() {
        // Test query-based masking where padding indicates single-strand
        let options = CodecConsensusOptions { single_strand_qual: Some(10), ..Default::default() };
        let caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let consensus = SingleStrandConsensus {
            bases: b"ACGT".to_vec(),
            quals: vec![30, 30, 30, 30],
            depths: vec![5; 4],
            errors: vec![0; 4],
            raw_read_count: 5,
            ref_start: 0,
            ref_end: 3,
            is_negative_strand: false,
        };

        // R1 has N at position 0 (padding)
        let padded_r1 = SingleStrandConsensus {
            bases: b"NCGT".to_vec(),
            quals: vec![0, 30, 30, 30],
            depths: vec![0, 5, 5, 5],
            errors: vec![0; 4],
            raw_read_count: 5,
            ref_start: 0,
            ref_end: 3,
            is_negative_strand: false,
        };

        // R2 has N at position 3 (padding)
        let padded_r2 = SingleStrandConsensus {
            bases: b"ACGN".to_vec(),
            quals: vec![30, 30, 30, 0],
            depths: vec![5, 5, 5, 0],
            errors: vec![0; 4],
            raw_read_count: 5,
            ref_start: 0,
            ref_end: 3,
            is_negative_strand: true,
        };

        let masked = caller.mask_consensus_quals_query_based(consensus, &padded_r1, &padded_r2);

        // Position 0: R1 has N, so single-strand -> qual=10
        assert_eq!(masked.quals[0], 10);
        // Position 3: R2 has N, so single-strand -> qual=10
        assert_eq!(masked.quals[3], 10);
        // Positions 1-2: both have data, duplex -> keep original
        assert_eq!(masked.quals[1], 30);
        assert_eq!(masked.quals[2], 30);
    }

    #[test]
    fn test_is_cigar_prefix_exact_match() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Same CIGAR
        let a = vec![(Kind::Match, 50)];
        let b = vec![(Kind::Match, 50)];
        assert!(cigar_utils::is_cigar_prefix(&a, &b));
    }

    #[test]
    fn test_is_cigar_prefix_shorter_last_element() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // a is shorter in last element
        let a = vec![(Kind::Match, 40)];
        let b = vec![(Kind::Match, 50)];
        assert!(cigar_utils::is_cigar_prefix(&a, &b));
    }

    #[test]
    fn test_is_cigar_prefix_longer_not_prefix() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // a is longer than b - not a prefix
        let a = vec![(Kind::Match, 50)];
        let b = vec![(Kind::Match, 40)];
        assert!(!cigar_utils::is_cigar_prefix(&a, &b));
    }

    #[test]
    fn test_is_cigar_prefix_different_ops() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Different operations
        let a = vec![(Kind::Match, 50)];
        let b = vec![(Kind::Insertion, 50)];
        assert!(!cigar_utils::is_cigar_prefix(&a, &b));
    }

    #[test]
    fn test_is_cigar_prefix_complex() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Complex CIGAR with matching indels
        let a = vec![(Kind::Match, 25), (Kind::Deletion, 5), (Kind::Match, 20)];
        let b = vec![(Kind::Match, 25), (Kind::Deletion, 5), (Kind::Match, 30)];
        assert!(cigar_utils::is_cigar_prefix(&a, &b));

        // Different deletion length - not a prefix
        let c = vec![(Kind::Match, 25), (Kind::Deletion, 3), (Kind::Match, 20)];
        assert!(!cigar_utils::is_cigar_prefix(&c, &b));
    }

    /// `reverse_complement_ss` reverse-complements the bases and reverses everything else, so
    /// depths and errors stay attached to the base they were measured on.
    ///
    /// The fixture bases are `AACG`, deliberately not a palindrome. The earlier version used
    /// `ACGT`, whose reverse complement is itself, so the base assertion held for a function that
    /// did nothing at all to them — and `reverse_complement_ss` has no other non-palindromic
    /// test in the crate (issue #771). `AACG` also separates the two halves of the operation:
    /// reversing without complementing gives `GCAA` and complementing without reversing gives
    /// `TTGC`, both distinct from the correct `CGTT`.
    #[test]
    fn test_reverse_complement_ss_depths_errors_reversed() {
        // Verify that depths and errors are reversed along with bases/quals for CODEC
        let ss = SingleStrandConsensus {
            bases: b"AACG".to_vec(),
            quals: vec![10, 20, 30, 40],
            depths: vec![1, 2, 3, 4],
            errors: vec![5, 6, 7, 8],
            raw_read_count: 5,
            ref_start: 100,
            ref_end: 103,
            is_negative_strand: false,
        };

        let rc = CodecConsensusCaller::reverse_complement_ss(&ss);

        // Bases must be reversed *and* complemented: reversing alone would give `GCAA` and
        // complementing alone `TTGC`, so this one equality excludes both.
        assert_eq!(rc.bases, b"CGTT");

        // Quals should be reversed
        assert_eq!(rc.quals, vec![40, 30, 20, 10]);

        // For CODEC query-based consensus, depths and errors ARE reversed
        assert_eq!(rc.depths, vec![4, 3, 2, 1]);
        assert_eq!(rc.errors, vec![8, 7, 6, 5]);

        // Strand flag should be flipped
        assert!(rc.is_negative_strand);
    }

    /// With no cap configured, every read of the family reaches the consensus.
    ///
    /// This drives `consensus_reads_raw`'s own `if let Some(max_reads) = ...` guard, which is
    /// where production decides whether to cap. The earlier version of this test called a
    /// `#[cfg(test)]` `downsample_pairs` wrapper whose first statement was the mirror-image
    /// `let Some(max_reads) = ... else { return (r1s, r2s) }`, so it returned its own input
    /// before reaching any production code and could not have failed (issue #771).
    ///
    /// `aD`/`bD` are the per-strand maximum depths, so they count the reads that actually
    /// contributed. The capped half is the A/B that makes the uncapped half mean something:
    /// the same family under `--max-reads 3` must report 3, so "10" is the absence of a cap
    /// rather than a depth the fixture would report either way.
    #[test]
    fn codec_uncapped_family_contributes_every_read() {
        // `i32` because these are compared against `aD`/`bD`, which are BAM integer tags.
        const FAMILY_SIZE: i32 = 10;
        const CAP: i32 = 3;

        let depths_for = |max_reads_per_strand: Option<usize>| -> (Option<i32>, Option<i32>) {
            let options = CodecConsensusOptions {
                min_reads_per_strand: 1,
                min_duplex_length: 1,
                max_reads_per_strand,
                ..Default::default()
            };
            let mut caller =
                CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

            let mut reads: Vec<RawRecord> = Vec::new();
            for i in 0..FAMILY_SIZE {
                reads.extend(create_fr_pair(
                    &format!("q{i}"),
                    1,
                    11,
                    30,
                    35,
                    &[(Kind::Match, 30)],
                    &[(Kind::Match, 30)],
                    "mi",
                    Some("ACC-TGA"),
                    false,
                    true,
                ));
            }

            let output = caller
                .consensus_reads_from_sam_records(reads)
                .expect("consensus_reads_from_sam_records should succeed");
            assert_eq!(output.count, 1, "the family must consense at every cap tested here");
            let records = ParsedBamRecord::parse_all(&output.data);
            (records[0].get_int_tag(SamTag::AD), records[0].get_int_tag(SamTag::BD))
        };

        assert_eq!(
            depths_for(None),
            (Some(FAMILY_SIZE), Some(FAMILY_SIZE)),
            "with no cap every read of the family must contribute to its strand's consensus"
        );
        assert_eq!(
            depths_for(Some(CAP as usize)),
            (Some(CAP), Some(CAP)),
            "control: the same family under a cap reports the cap, so the uncapped depth above \
             is the absence of a cap and not a property of the fixture"
        );
    }

    /// Codec downsampling keeps the lowest-hashing read pairs, not a shuffled sample, so the
    /// retained subset is reproducible and matches fgbio's rule.
    ///
    /// Both strands go through [`CodecConsensusCaller::keep_indices_for_infos`] — the function
    /// `cap_infos_to_lowest_ranking`, and therefore `consensus_reads_raw`, calls — and each is
    /// capped from its **own** list, which is what production does. The earlier version called a
    /// `#[cfg(test)]` `downsample_pairs` wrapper that derived one index vector from R1 and
    /// applied it to R2, so its "R2 must keep the same templates as R1" assertion was a property
    /// of the wrapper and could not fail; worse, it stated as a contract something production
    /// does not promise (see `codec_caps_each_strand_from_its_own_filtered_set`, where the two
    /// strands deliberately retain different templates). Issue #771.
    ///
    /// The R2 arm is what carries the "lowest-hashing, not first-N" half of the claim: its list
    /// is built in the *reverse* of R1's, so the retained set must be the same three names while
    /// the retained positions are not. Selecting by input order would keep `{q0, q1, q2}` from
    /// R1 and `{q9, q8, q7}` from R2 — the two arms disagree, which is exactly what an
    /// order-dependent rule cannot survive.
    #[test]
    fn codec_downsampling_retains_lowest_hashing_pairs() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Ten templates named q0..q9; signed Murmur3(42) ranks (htsjdk-derived) put
        // q3 (-1135430185) < q2 (-974105965) < q0 (-593808727) lowest, so a cap of 3 keeps
        // exactly {q0, q2, q3} whatever order the list arrives in.
        const MAX_READS: usize = 3;
        let names: Vec<String> = (0..10).map(|i| format!("q{i}")).collect();

        let build = |ordered: &[String], is_first: bool, pos: usize| -> Vec<RawRecord> {
            ordered
                .iter()
                .map(|n| {
                    create_test_paired_read(
                        n,
                        &[b'A'; 20],
                        &[30; 20],
                        is_first,
                        !is_first,
                        is_first,
                        pos,
                        &[(Kind::Match, 20)],
                    )
                })
                .collect()
        };
        let reversed: Vec<String> = names.iter().rev().cloned().collect();
        let r1s = build(&names, true, 100);
        let r2s = build(&reversed, false, 110);

        // Cap each strand independently, exactly as `consensus_reads_raw` does.
        let kept_names = |recs: &[RawRecord]| -> Vec<String> {
            let infos: Vec<ClippedRecordInfo> = recs
                .iter()
                .enumerate()
                .map(|(i, rec)| CodecConsensusCaller::build_clipped_info(rec.as_ref(), i, 0))
                .collect();
            CodecConsensusCaller::keep_indices_for_infos(recs, &infos, MAX_READS)
                .into_iter()
                .map(|i| {
                    String::from_utf8(RawRecordView::new(recs[i].as_ref()).read_name().to_vec())
                        .expect("read names are ASCII")
                })
                .collect()
        };

        assert_eq!(
            kept_names(&r1s),
            vec!["q0", "q2", "q3"],
            "a cap of 3 must keep the three lowest-ranking templates, in input order"
        );
        assert_eq!(
            kept_names(&r2s),
            vec!["q3", "q2", "q0"],
            "the same three templates are kept from the reversed list — the cap ranks by read \
             name, not by position, and preserves the order it was given"
        );
    }

    /// The cap must rank each info by *its own* record, resolved through `raw_idx`.
    ///
    /// `infos` are deliberately built in the reverse of file order, so the correct answer is
    /// distinguishable from the two ways this mapping is plausibly broken. Records are named
    /// `q0..q9`, whose htsjdk-derived ranks put `q3 < q2 < q0` lowest, so a cap of 3 keeps the
    /// infos holding those three — positions 6, 7 and 9 under the reversal.
    ///
    /// Resolving by info position instead of `raw_idx` would rank `q0..q9` in order and keep
    /// `[0, 2, 3]`; resolving every info to one fixed record would tie every rank and keep
    /// `[0, 1, 2]`. Neither matches, so both fail here.
    #[test]
    fn codec_cap_ranks_each_info_by_its_own_record() {
        let records: Vec<RawRecord> = (0..10)
            .map(|i| {
                create_test_paired_read(
                    &format!("q{i}"),
                    &[b'A'; 20],
                    &[30; 20],
                    true,
                    false,
                    true,
                    100,
                    &[(Kind::Match, 20)],
                )
            })
            .collect();
        let infos: Vec<ClippedRecordInfo> = (0..10)
            .map(|i| CodecConsensusCaller::build_clipped_info(records[9 - i].as_ref(), 9 - i, 0))
            .collect();

        assert_eq!(
            CodecConsensusCaller::keep_indices_for_infos(&records, &infos, 3),
            vec![6, 7, 9]
        );
    }

    /// The cap runs after the alignment filter, so a minority-alignment sample cannot sink a
    /// family the majority pattern would consense.
    ///
    /// Ten templates `q0..q9` in one family, with `--max-reads 3` and `--min-reads 3`. Six carry
    /// the majority alignment (30M) and four a minority one (20M). The htsjdk-derived ranks put
    /// `q3 < q2 < q0` lowest, and the fixture deliberately places `q0` and `q2` in the minority
    /// group and `q3` in the majority group.
    ///
    /// Capping first — the order before fgumi#730 — samples `{q0, q2, q3}` across the whole
    /// family, whose own majority is then the two minority-alignment reads; the filter cuts the
    /// family to 2, which is below `--min-reads 3`, and the family is rejected. Filtering first,
    /// as fgbio does, keeps the six majority reads, clears the read-count check, and caps within
    /// that homogeneous set — so a consensus is produced.
    #[test]
    fn codec_cap_runs_after_the_alignment_filter() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 3,
            max_reads_per_strand: Some(3),
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // q0, q1, q2, q9 carry the minority alignment; q3..q8 the majority one.
        let minority = ["q0", "q1", "q2", "q9"];
        let mut reads: Vec<RawRecord> = Vec::new();
        for i in 0..10 {
            let name = format!("q{i}");
            let cigar: Vec<(Kind, usize)> = if minority.contains(&name.as_str()) {
                vec![(Kind::Match, 10), (Kind::Deletion, 2), (Kind::Match, 20)]
            } else {
                vec![(Kind::Match, 30)]
            };
            reads.extend(create_fr_pair(
                &name,
                1,
                11,
                30,
                35,
                &cigar,
                &cigar,
                "mi",
                Some("ACC-TGA"),
                false,
                true,
            ));
        }

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(
            output.count, 1,
            "filtering before capping must keep the majority-alignment reads and emit a consensus"
        );
    }

    /// fgumi#724: the reads the per-strand `--max-reads` cap discards must be counted as
    /// `Downsampled`, so `raw_reads_used` (derived from `reads_filtered`) excludes them rather
    /// than counting the downsampled reads as used. Six identical-alignment templates with a
    /// cap of three discard three R1s and three R2s — six reads in all.
    #[test]
    fn codec_downsampled_reads_are_counted_as_rejected() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            max_reads_per_strand: Some(3),
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // One family of six templates, all sharing the majority alignment, so the alignment
        // filter keeps all six and the cap draws three from each strand's six.
        let cigar: Vec<(Kind, usize)> = vec![(Kind::Match, 30)];
        let mut reads: Vec<RawRecord> = Vec::new();
        for i in 0..6 {
            reads.extend(create_fr_pair(
                &format!("q{i}"),
                1,
                11,
                30,
                35,
                &cigar,
                &cigar,
                "mi",
                Some("ACC-TGA"),
                false,
                true,
            ));
        }

        let output =
            caller.consensus_reads_from_sam_records(reads).expect("the survivors must consense");
        assert_eq!(output.count, 1, "the capped survivors must still emit a consensus");

        assert_eq!(
            caller.statistics().rejection_reasons.get(&CallerRejectionReason::Downsampled),
            Some(&6),
            "three R1 and three R2 reads are discarded by the cap and must be counted"
        );
        assert!(
            caller.statistics().reads_filtered >= 6,
            "reads_filtered must include the downsampled reads so raw_reads_used excludes them"
        );
    }

    /// Each strand is capped from its *own* filtered set, not from the templates the two
    /// strands happen to share.
    ///
    /// The sibling test above gives every template the same CIGAR on R1 and R2, so it passes
    /// whether the cap retains reads per strand or retains whole pairs. This one makes the two
    /// filters disagree: of twelve templates, `q0..q6` carry the majority alignment on R1 and
    /// `q5..q11` carry it on R2, so the filtered sets are seven each and overlap in only `q5`
    /// and `q6`.
    ///
    /// With `--max-reads 3` and `--min-reads 3`, per-strand capping draws three from each
    /// seven-member set and both strands reach the cap. Retaining pairs instead — which is
    /// what a single shared index vector across the two lists amounts to — can retain at most
    /// the two shared templates, which is below `--min-reads` and emits nothing. So `aD` and
    /// `bD` are the discriminating assertion here, not the record count alone.
    #[test]
    fn codec_caps_each_strand_from_its_own_filtered_set() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 3,
            max_reads_per_strand: Some(3),
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let majority: Vec<(Kind, usize)> = vec![(Kind::Match, 30)];
        let minority: Vec<(Kind, usize)> =
            vec![(Kind::Match, 10), (Kind::Deletion, 2), (Kind::Match, 20)];

        let mut reads: Vec<RawRecord> = Vec::new();
        for i in 0..12 {
            // R1 majority is q0..q6; R2 majority is q5..q11. Both are 7 of 12, so each is the
            // most common pattern on its own strand, and they share only q5 and q6.
            let r1_cigar = if i <= 6 { &majority } else { &minority };
            let r2_cigar = if i >= 5 { &majority } else { &minority };
            reads.extend(create_fr_pair(
                &format!("q{i}"),
                1,
                11,
                30,
                35,
                r1_cigar,
                r2_cigar,
                "mi",
                Some("ACC-TGA"),
                false,
                true,
            ));
        }

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(
            output.count, 1,
            "each strand has seven reads after its own filter, so both clear --min-reads 3"
        );
        let records = ParsedBamRecord::parse_all(&output.data);
        let consensus = &records[0];
        assert_eq!(
            consensus.get_int_tag(SamTag::AD),
            Some(3),
            "R1 must be capped from its own seven filtered reads, not from the two shared with R2"
        );
        assert_eq!(
            consensus.get_int_tag(SamTag::BD),
            Some(3),
            "R2 must be capped from its own seven filtered reads, not from the two shared with R1"
        );
    }

    /// A zero cap rejects the family instead of panicking.
    ///
    /// `cap_infos_to_lowest_ranking(_, _, 0)` empties both strands, and phase 4 takes the
    /// longest of each with `expect("non-empty")`. The `codec` command cannot reach this --
    /// `--max-reads` must be at least `--min-reads >= 1` -- so the guard exists for a caller
    /// that builds `CodecConsensusOptions` directly, which is the only way this crate can be
    /// handed a zero.
    #[test]
    fn codec_zero_cap_rejects_rather_than_panics() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            max_reads_per_strand: Some(0),
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        let reads = create_fr_pair(
            "q0",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "mi",
            Some("ACC-TGA"),
            false,
            true,
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("a zero cap must reject the family, not fail the call");

        assert_eq!(output.count, 0, "a cap of zero retains no reads, so no consensus is emitted");
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::InsufficientReads),
            Some(&2),
            "both reads of the family must be accounted for as rejected"
        );
    }

    /// Codec's single-strand caller must never downsample.
    ///
    /// Codec applies `max_reads_per_strand` itself in `consensus_reads_raw`, so
    /// `to_source_read_for_codec_raw` leaves `SourceRead::name_hash` at 0. Those zero ranks are
    /// only safe while unread: threading a cap into `ss_caller` would make every rank tie and
    /// `downsample_source_reads` would silently select by input order — reinstating exactly the
    /// order dependence the ranking removes. Holds even when the codec cap is set.
    #[test]
    fn codec_single_strand_caller_never_downsamples() {
        let caller = CodecConsensusCaller::new(
            "codec".to_string(),
            "RG1".to_string(),
            CodecConsensusOptions { max_reads_per_strand: Some(3), ..Default::default() },
        );
        assert!(
            caller.ss_caller.options.max_reads.is_none(),
            "codec's single-strand caller must not carry a cap while name_hash is left at 0"
        );
    }

    /// [`select_lowest_ranking`] is the single selection primitive behind the production
    /// `consensus_reads_raw` cap, so these cases pin the production rule directly.
    #[rstest]
    // Signed comparison: negative ranks sort below positive ones. Comparing as `u32` would
    // instead keep [2, 7], and `wrapping_abs` would keep [7] over [-9].
    #[case::signed_ranks_sort_below_positive(vec![7, -9, 2], 2, vec![1, 2])]
    // An all-tied input pins only that the first `max_reads` records survive. It provably
    // CANNOT detect a regression to `sort_unstable_by_key` — with uniform keys every ordering
    // is a valid sorted ordering — so the case below carries that duty.
    #[case::all_tied_keeps_the_first_max_reads(vec![5, 5, 5, 5], 2, vec![0, 1])]
    // Stability is load-bearing: mates share a read name and therefore a rank, so a cap landing
    // inside a tied pair must keep the end that arrived FIRST. This vector is the tripwire for a
    // regression to `sort_unstable_by_key`; a short vector cannot serve, because pdqsort falls
    // back to an (effectively stable) insertion sort on small slices. Eleven mate pairs with
    // alternating-sign ranks is the smallest divergent input found: the lowest rank (-9) is held
    // by the pair at indices 18/19, and unstable selection keeps 19 instead of 18.
    #[case::tie_split_keeps_the_first_arriving_end(
        vec![0, 0, -1, -1, 2, 2, -3, -3, 4, 4, -5, -5, 6, 6, -7, -7, 8, 8, -9, -9, 10, 10],
        1,
        vec![18]
    )]
    // At or below the cap nothing is dropped.
    #[case::at_cap_keeps_everything(vec![3, 1, 2], 3, vec![0, 1, 2])]
    #[case::below_cap_keeps_everything(vec![3, 1], 9, vec![0, 1])]
    // htsjdk-derived q0..q9 ranks: q3 < q2 < q0 are the three lowest.
    #[case::htsjdk_q_names(
        vec![
            -593_808_727, 303_033_695, -974_105_965, -1_135_430_185, 1_999_667_023,
            1_258_614_125, 1_143_495_474, -403_640_721, 680_071_392, 98_042_550,
        ],
        3,
        vec![0, 2, 3]
    )]
    fn test_select_lowest_ranking(
        #[case] ranks: Vec<i32>,
        #[case] max_reads: usize,
        #[case] expected: Vec<usize>,
    ) {
        assert_eq!(select_lowest_ranking(&ranks, max_reads), expected);
    }

    #[test]
    fn test_compute_codec_consensus_length() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // R1 (positive strand) at pos 100 with 30M
        // R2 (negative strand) at pos 110 with 30M
        // Overlap end is at position 129 (R1 end)
        let pos_read = create_test_paired_read(
            "pos",
            &[b'A'; 30],
            &[30; 30],
            true,
            false,
            true,
            100,
            &[(Kind::Match, 30)],
        );
        let neg_read = create_test_paired_read(
            "neg",
            &[b'A'; 30],
            &[30; 30],
            false,
            true,
            false,
            110,
            &[(Kind::Match, 30)],
        );

        // Overlap end at 129 (R1's end position)
        let length =
            CodecConsensusCaller::compute_codec_consensus_length(&pos_read, &neg_read, 129);

        // pos_read_pos at 129 = 30 (last base)
        // neg_read_pos at 129 = 20 (position 129-110+1 = 20)
        // neg_length = 30
        // consensus_length = 30 + 30 - 20 = 40
        assert_eq!(length, Some(40));
    }

    #[test]
    fn test_compute_codec_consensus_length_in_deletion() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        // Positive read with 15M5D15M
        let pos_read = create_test_paired_read(
            "pos",
            &[b'A'; 30],
            &[30; 30],
            true,
            false,
            true,
            100,
            &[(Kind::Match, 15), (Kind::Deletion, 5), (Kind::Match, 15)],
        );
        let neg_read = create_test_paired_read(
            "neg",
            &[b'A'; 30],
            &[30; 30],
            false,
            true,
            false,
            100,
            &[(Kind::Match, 30)],
        );

        // Overlap end at position 116 (inside the deletion of pos_read at 115-119)
        let length =
            CodecConsensusCaller::compute_codec_consensus_length(&pos_read, &neg_read, 116);

        // Should return None because position 116 is in a deletion
        assert!(length.is_none());
    }

    #[test]
    fn test_reject_records_tracking() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        let options = CodecConsensusOptions {
            min_reads_per_strand: 2, // Require 2 reads per strand
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Create single pair - should be rejected for insufficient reads
        let reads = create_fr_pair(
            "read1",
            100,
            110,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "UMI1",
            None,
            false,
            true,
        );

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(output.count, 0);
        assert!(
            caller.stats.rejection_reasons.contains_key(&CallerRejectionReason::InsufficientReads)
        );
        // The tracking-disabled half of the pair with
        // `test_rejected_reads_tracking_enabled`: the reason is counted either
        // way, but without tracking the records themselves are not retained.
        assert!(
            caller.rejected_reads().is_empty(),
            "rejects tracking is off, so no record bytes may be retained"
        );
    }

    /// With rejects tracking enabled, a family that produces no consensus has
    /// **every** one of its raw records retained byte-for-byte, in input order,
    /// for the `--rejects` output — the same contract
    /// `test_high_duplex_disagreement_tracks_rejects` pins on the disagreement
    /// path, here on the `InsufficientReads` path.
    ///
    /// The counters are asserted alongside, but they are not a substitute: they
    /// are bumped by `reject_records_count`, which runs whether or not tracking
    /// is on, so an `A || B` over the two would be satisfied by the counters
    /// even if the rejects buffer were never written. `test_reject_records_tracking`
    /// is the tracking-disabled half of the pair.
    #[test]
    fn test_rejected_reads_tracking_enabled() {
        use noodles::sam::alignment::record::cigar::op::Kind;

        /// A single pair cannot meet `min_reads_per_strand: 2`, so both of its
        /// records are rejected as `InsufficientReads`.
        const EXPECTED_REJECTS: usize = 2;

        let options = CodecConsensusOptions {
            min_reads_per_strand: 2, // Require 2 reads per strand
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new_with_rejects_tracking(
            "codec".to_string(),
            "RG1".to_string(),
            options,
            true, // Enable tracking
        );

        let reads = create_fr_pair(
            "read1",
            100,
            110,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "UMI1",
            None,
            false,
            true,
        );
        // Snapshot the input bytes before the fixture is moved into the caller.
        let expected_bytes: Vec<Vec<u8>> =
            reads.iter().map(|record| record.as_ref().to_vec()).collect();
        assert_eq!(expected_bytes.len(), EXPECTED_REJECTS, "the fixture is one pair");

        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");

        assert_eq!(output.count, 0);
        assert_eq!(
            caller.rejected_reads(),
            expected_bytes.as_slice(),
            "every rejected record must be retained byte-for-byte, in input order, for the \
             --rejects output"
        );
        assert_eq!(
            caller.statistics().reads_filtered,
            EXPECTED_REJECTS as u64,
            "both records of the pair are counted as filtered"
        );
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::InsufficientReads),
            Some(&EXPECTED_REJECTS),
            "both records are attributed to InsufficientReads"
        );
    }

    /// `clear_rejected_reads` empties a **populated** rejects buffer, and touches nothing else.
    ///
    /// The earlier version called it on a caller that had processed no records, so the buffer was
    /// already empty and a body of `{}` passed (issue #771). The buffer is filled first here, by
    /// rejecting a family the way `test_rejected_reads_tracking_enabled` does, so the call has
    /// something to do.
    ///
    /// The statistics are asserted to survive because that is what separates this method from
    /// [`CodecConsensusCaller::clear`], which empties the buffer *and* returns the stats to
    /// `Default`. A `clear_rejected_reads` implemented as `self.clear()` would empty the buffer
    /// and pass a test that only looked at the buffer.
    #[test]
    fn test_clear_rejected_reads() {
        let options = CodecConsensusOptions {
            min_reads_per_strand: 2, // one pair cannot meet this, so the family is rejected
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new_with_rejects_tracking(
            "codec".to_string(),
            "RG1".to_string(),
            options,
            true,
        );

        // Initially empty
        assert!(caller.rejected_reads().is_empty());

        let reads = create_fr_pair(
            "read1",
            1,
            11,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "UMI1",
            None,
            false,
            true,
        );
        let output = caller
            .consensus_reads_from_sam_records(reads)
            .expect("consensus_reads_from_sam_records should succeed");
        assert_eq!(output.count, 0, "the family must be rejected so the buffer is populated");
        assert_eq!(
            caller.rejected_reads().len(),
            2,
            "fixture guard: both records of the rejected pair must be retained, or the clear \
             below would have nothing to clear"
        );

        caller.clear_rejected_reads();
        assert!(caller.rejected_reads().is_empty(), "the rejects buffer must be emptied");
        assert_eq!(
            caller.stats.total_input_reads, 2,
            "clearing the rejects buffer must not reset the statistics -- that is `clear`"
        );
        assert_eq!(
            caller.stats.rejection_reasons.get(&CallerRejectionReason::InsufficientReads),
            Some(&2),
            "the rejection tally must survive a rejects-buffer clear"
        );
    }

    // ============================================================================
    // Tests for additional HIGH risk code paths
    // ============================================================================

    #[test]
    fn test_read_pos_at_ref_pos_with_hard_clip() {
        // Create a read with 2H5M2H CIGAR at position 100 (hard clips don't appear in seq)
        let mut b = SamBuilder::new();
        b.read_name(b"read1")
            .sequence(b"ACGTA") // 5 bases for 5M
            .qualities(&[30; 5])
            .pos(99) // 0-based (1-based position 100)
            .cigar_ops(&[encode_op(5, 2), encode_op(0, 5), encode_op(5, 2)]); // 2H5M2H
        let record = b.build();

        // Position 100 maps to query pos 1 (hard clips don't count)
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&record, 100, false), Some(1));
        // Position 104 maps to query pos 5
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&record, 104, false), Some(5));
    }

    #[test]
    fn test_read_pos_at_ref_pos_deletion_at_start() {
        // Create a read with 2D5M at position 100
        // Ref:   100 101 102 103 104 105 106
        // Query:   -   -   1   2   3   4   5
        let mut b = SamBuilder::new();
        b.read_name(b"read1")
            .sequence(b"ACGTA") // 5 bases for 5M
            .qualities(&[30; 5])
            .pos(99) // 0-based (1-based position 100)
            .cigar_ops(&[encode_op(2, 2), encode_op(0, 5)]); // 2D5M
        let record = b.build();

        // Position 100 is in deletion at start
        // return_last_base_if_deleted=true with query_offset=0 should return 1
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&record, 100, true), Some(1));
        assert_eq!(CodecConsensusCaller::read_pos_at_ref_pos(&record, 100, false), None);
    }

    #[test]
    fn test_check_overlap_phase_matching_cigars() {
        let options = CodecConsensusOptions::default();
        let caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Create two reads that overlap perfectly
        let mut b1 = SamBuilder::new();
        b1.read_name(b"r1")
            .sequence(&[b'A'; 50])
            .qualities(&[30; 50])
            .pos(99) // 0-based (1-based position 100)
            .cigar_ops(&[encode_op(0, 50)]); // 50M
        let r1 = b1.build();

        let mut b2 = SamBuilder::new();
        b2.read_name(b"r2")
            .sequence(&[b'A'; 50])
            .qualities(&[30; 50])
            .pos(119) // 0-based (1-based position 120)
            .cigar_ops(&[encode_op(0, 50)]); // 50M
        let r2 = b2.build();

        // Overlap region: 120-149
        assert!(caller.check_overlap_phase(&r1, &r2, 120, 149));
    }

    #[test]
    fn test_check_overlap_phase_deletion_mismatch() {
        let options = CodecConsensusOptions::default();
        let caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);

        // Create two reads where one has a deletion
        let mut b1 = SamBuilder::new();
        b1.read_name(b"r1")
            .sequence(&[b'A'; 50])
            .qualities(&[30; 50])
            .pos(99) // 0-based (1-based position 100)
            .cigar_ops(&[encode_op(0, 50)]); // 50M
        let r1 = b1.build();

        // r2 has a 2bp deletion in the overlap region
        let mut b2 = SamBuilder::new();
        b2.read_name(b"r2")
            .sequence(&[b'A'; 48]) // 15M + 33M = 48 bases (deletion doesn't consume query)
            .qualities(&[30; 48])
            .pos(119) // 0-based (1-based position 120)
            .cigar_ops(&[encode_op(0, 15), encode_op(2, 2), encode_op(0, 33)]); // 15M2D33M
        let r2 = b2.build();

        // Overlap region spans the deletion - phases should differ
        assert!(!caller.check_overlap_phase(&r1, &r2, 120, 149));
    }

    /// Regression: `create_fr_pair` used to compute TLEN only from `Kind::Match`,
    /// `Kind::Deletion`, and `Kind::Skip`, so CIGARs built from `=`/`X` produced
    /// a reference length of 0 and the wrong insert size. `Kind::SequenceMatch`
    /// and `Kind::SequenceMismatch` must yield the same TLEN as the equivalent
    /// `M` CIGAR.
    #[test]
    fn test_create_fr_pair_tlen_with_sequence_match_cigars() {
        let match_reads = create_fr_pair(
            "read_m",
            1,
            71,
            30,
            35,
            &[(Kind::Match, 30)],
            &[(Kind::Match, 30)],
            "mi1",
            None,
            false,
            true,
        );
        let eq_x_reads = create_fr_pair(
            "read_eqx",
            1,
            71,
            30,
            35,
            &[(Kind::SequenceMatch, 25), (Kind::SequenceMismatch, 5)],
            &[(Kind::SequenceMatch, 15), (Kind::SequenceMismatch, 15)],
            "mi1",
            None,
            false,
            true,
        );

        let match_r1_tlen = RawRecordView::new(match_reads[0].as_ref()).template_length();
        let eq_x_r1_tlen = RawRecordView::new(eq_x_reads[0].as_ref()).template_length();
        assert_eq!(
            match_r1_tlen, eq_x_r1_tlen,
            "TLEN must match between M and =/X CIGARs with identical reference consumption"
        );
        assert_eq!(match_r1_tlen, 100, "Expected TLEN=100 for start1=1, start2=71, ref_len=30");
    }

    /// Calls a CODEC family built from the dovetailed template, stamping the given `rw` on R1/R2.
    fn codec_family_rw(
        r1_rw: Option<&[u8]>,
        r2_rw: Option<&[u8]>,
    ) -> fgumi_raw_bam::ParsedBamRecord {
        let mut records = dovetailed_start_template();
        for rec in &mut records {
            let rw = if rec.flags() & flags::FIRST_SEGMENT != 0 { r1_rw } else { r2_rw };
            if let Some(rw) = rw {
                fgumi_raw_bam::update_string_tag(rec.as_mut_vec(), SamTag::RW, rw);
            }
        }
        let (_, output) = call_codec_family(records);
        assert_eq!(output.count, 1);
        fgumi_raw_bam::ParsedBamRecord::parse_all(&output.data).remove(0)
    }

    #[rstest]
    #[case::union_same_contig(
        Some(b"chr1:201-326:+".as_slice()),
        Some(b"chr1:200-330:-".as_slice()),
        Some(b"chr1:200-330:+".as_slice())
    )]
    #[case::only_r1(Some(b"chr1:201-326:+".as_slice()), None, Some(b"chr1:201-326:+".as_slice()))]
    #[case::only_r2(None, Some(b"chr1:200-330:-".as_slice()), Some(b"chr1:200-330:+".as_slice()))]
    #[case::r1_reverse(
        Some(b"chr1:201-326:-".as_slice()),
        Some(b"chr1:200-330:+".as_slice()),
        Some(b"chr1:200-330:-".as_slice())
    )]
    fn codec_unions_windows(
        #[case] r1_rw: Option<&[u8]>,
        #[case] r2_rw: Option<&[u8]>,
        #[case] expected: Option<&[u8]>,
    ) {
        let rec = codec_family_rw(r1_rw, r2_rw);
        assert_eq!(rec.get_string_tag(SamTag::RW).as_deref(), expected);
    }

    #[test]
    fn codec_cross_contig_omits_tag() {
        let rec = codec_family_rw(Some(b"chr1:201-326:+"), Some(b"chr2:200-330:-"));
        assert_eq!(rec.get_string_tag(SamTag::RW), None);
    }

    #[test]
    fn codec_unparseable_rw_errors() {
        let mut records = dovetailed_start_template();
        fgumi_raw_bam::update_string_tag(records[0].as_mut_vec(), SamTag::RW, b"garbage");
        let options = CodecConsensusOptions {
            min_reads_per_strand: 1,
            min_duplex_length: 1,
            ..Default::default()
        };
        let mut caller = CodecConsensusCaller::new("codec".to_string(), "RG1".to_string(), options);
        let Err(err) = caller.consensus_reads_from_sam_records(records) else {
            panic!("malformed rw must error");
        };
        assert!(format!("{err:#}").contains("invalid rw tag on read 't0'"), "{err:#}");
    }

    #[test]
    fn codec_no_rw_in_no_rw_out() {
        let rec = codec_family_rw(None, None);
        assert_eq!(rec.get_string_tag(SamTag::RW), None);
    }
}

// ============================================================================
// fgbio-oracle saturation tests (offline-pinned)
//
// These tests drive fgumi's own CODEC caller on a DEEP fixture and assert the
// emitted depth/error tags equal values CAPTURED FROM A REAL fgbio RUN on the
// exact same input BAM, rather than re-derived from the implementation's own
// formula. This closes the CodeRabbit finding that the hand-authored saturation
// tests above "repeat the implementation's expected formulas, so a shared
// misunderstanding of fgbio's cap-before-sum behavior would still pass".
//
// Equivalence: one `fgumi_sam::builder::SamBuilder` produces the fixture and
// writes ONE BAM. That exact file is (1) what the offline fgbio run consumes and
// (2) what the fgumi test reads back into `RawRecord`s. See the `#[ignore]`d
// `regen_*` tests to re-emit the fixture BAM for a fresh fgbio capture.
// ============================================================================
#[cfg(test)]
mod fgbio_oracle_saturation_tests {
    use super::*;
    use crate::oracle_test_support::{ExpectedOracleTags, records_from_builder, regen_write};
    use fgumi_raw_bam::ParsedBamRecord;
    use fgumi_sam::builder::{SamBuilder, Strand};
    use rstest::rstest;

    /// CODEC fixture: `n_pairs` FR read pairs on one molecule (single MI), each
    /// carrying the RX (raw UMI) tag fgbio requires. R1 is on the plus strand and
    /// R2 on the minus strand, both fully overlapping at position 100 with `bases`
    /// (`ACGT` is its own reverse-complement, so both strands store the same
    /// bytes). `r1_variant_bases`/`count` inject a disagreeing R1 sequence in the
    /// first `count` pairs to exercise the per-strand error numerator.
    fn build_codec_fixture(
        n_pairs: usize,
        bases: &str,
        r1_variant_bases: Option<&str>,
        variant_count: usize,
    ) -> SamBuilder {
        let mut b = SamBuilder::new();
        b.set_template_coordinate_sort_order();
        let quals = vec![40u8; bases.len()];
        for i in 0..n_pairs {
            let name = format!("p{i:07}");
            let r1_bases = match r1_variant_bases {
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
                .start2(100)
                .strand1(Strand::Plus)
                .strand2(Strand::Minus)
                .attr("MI", "mol1")
                .attr("RX", "ACC")
                .build();
        }
        b
    }

    /// A CODEC caller configured to match fgbio's `CallCodecConsensusReads` CLI,
    /// which always emits the per-base arrays (ad/bd/ae/be); the library default
    /// leaves them off, so the oracle assertions on those arrays would otherwise
    /// see absent tags.
    fn codec_caller() -> CodecConsensusCaller {
        let options = CodecConsensusOptions {
            produce_per_base_tags: true,
            ..CodecConsensusOptions::default()
        };
        CodecConsensusCaller::new("codec".to_string(), "A".to_string(), options)
    }

    // Note on the CODEC single-strand depths: every surviving primary FR pair
    // contributes exactly one R1 and one R2 with the same (mutually clip-normalized)
    // alignment, so aD (R1 depth) and bD (R2 depth) are structurally EQUAL. Hence the
    // CODEC saturation shape is aD == bD == 32767 → cD = 65534 (the cap-before-sum
    // boundary; an uncapped sum would overflow/wrap). The OPEN-interval mixed-strand
    // case (aD != bD) is exercised by the duplex caller, whose /A and /B strand read
    // sets are independent (see duplex_caller.rs fgbio_oracle_tests).

    /// fgumi's CODEC caller, driven on a DEEP fixture, must emit depth/error tags
    /// equal to values CAPTURED FROM A REAL fgbio RUN on the exact same input BAM.
    ///
    /// Oracle provenance — fgbio `4.0.1-de8e5d4-SNAPSHOT`, captured with (CLI
    /// defaults: `--error-rate-pre-umi 45 --error-rate-post-umi 40
    /// --min-input-base-quality 10 --min-read-pairs 1`, no `--max-read-pairs` so the
    /// deep families are NOT downsampled):
    ///
    /// ```text
    /// java -jar fgbio-4.0.1-de8e5d4-SNAPSHOT.jar CallCodecConsensusReads \
    ///   -i <fixture>.bam -o out.bam
    /// samtools view out.bam   # read aD/aM/aE/bD/bM/bE/cD/cM/cE and ad/bd/ae/be
    /// ```
    ///
    /// Re-emit `<fixture>.bam` with the matching `#[ignore]`d `regen_codec_*` test
    /// (`FGUMI_ORACLE_BAM_OUT=/path/to.bam cargo test ... -- --ignored`).
    #[rstest]
    // Depth saturation, equal strands: 33_000 identical FR pairs. Each strand's
    // per-base depth (33_000) caps to 32_767, so cD = 32_767 + 32_767 = 65_534.
    #[case::depth_saturation_equal_strands(
        33_000, "ACGT", None, 0,
        ExpectedOracleTags {
            cd: 65_534, cm: 65_534, ce: 0.0,
            ad: 32_767, am: 32_767, ae: 0.0,
            bd: 32_767, bm: 32_767, be: 0.0,
            ad_bases: vec![32_767; 4], bd_bases: vec![32_767; 4],
            ae_bases: vec![0; 4], be_bases: vec![0; 4],
        },
    )]
    // Error-numerator saturation: 73_000 R1 pairs, 33_000 disagreeing at base 0
    // (C) vs 40_000 majority (A). The per-base error count at base 0 is
    // 73_000 - 40_000 = 33_000, which caps to 32_767 (NOT wrapping to a negative
    // i16). aE = 32_767 / (32_767 * 8) = 0.125.
    #[case::error_numerator_saturation(
        73_000, "ACGTACGT", Some("CCGTACGT"), 33_000,
        ExpectedOracleTags {
            cd: 65_534, cm: 65_534, ce: 0.062_5,
            ad: 32_767, am: 32_767, ae: 0.125,
            bd: 32_767, bm: 32_767, be: 0.0,
            ad_bases: vec![32_767; 8], bd_bases: vec![32_767; 8],
            ae_bases: vec![32_767, 0, 0, 0, 0, 0, 0, 0], be_bases: vec![0; 8],
        },
    )]
    fn codec_saturation_matches_fgbio_oracle(
        #[case] n_pairs: usize,
        #[case] bases: &str,
        #[case] variant: Option<&str>,
        #[case] variant_count: usize,
        #[case] expected: ExpectedOracleTags,
    ) {
        let builder = build_codec_fixture(n_pairs, bases, variant, variant_count);
        let records = records_from_builder(&builder);
        let mut caller = codec_caller();
        let output =
            caller.consensus_reads_from_sam_records(records).expect("codec consensus succeeds");
        let parsed = ParsedBamRecord::parse_all(&output.data);
        assert_eq!(parsed.len(), 1, "one CODEC consensus fragment expected");
        expected.assert_matches(&parsed[0]);
    }

    /// Re-emit the CODEC depth-saturation fixture BAM for a fresh fgbio capture.
    #[test]
    #[ignore = "regen: writes the fixture BAM (set FGUMI_ORACLE_BAM_OUT), then run fgbio on it"]
    fn regen_codec_depth_saturation_fixture() {
        regen_write(&build_codec_fixture(33_000, "ACGT", None, 0));
    }

    /// Re-emit the CODEC error-saturation fixture BAM for a fresh fgbio capture.
    #[test]
    #[ignore = "regen: writes the fixture BAM (set FGUMI_ORACLE_BAM_OUT), then run fgbio on it"]
    fn regen_codec_error_saturation_fixture() {
        regen_write(&build_codec_fixture(73_000, "ACGTACGT", Some("CCGTACGT"), 33_000));
    }
}

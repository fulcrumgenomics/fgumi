#![deny(unsafe_code)]

//! Consensus calling and filtering for UMI-based molecular consensus reads
//!
//! This crate provides comprehensive functionality for generating consensus sequences
//! from reads grouped by Unique Molecular Identifiers (UMIs). It includes:
//!
//! - **Base-level consensus calling**: Building consensus bases from multiple reads
//! - **Duplex consensus**: Calling duplex consensus from paired single-strand consensuses
//! - **Simple UMI consensus**: Fast consensus for non-overlapping reads
//! - **Vanilla consensus**: Standard consensus without special features
//! - **Overlapping consensus**: Handling overlapping read pairs
//! - **Consensus filtering**: Quality-based filtering and masking of consensus reads
//! - **Consensus tags**: SAM tags for tracking consensus metrics

pub mod base_builder;
pub mod caller;
pub mod filter;
pub(crate) mod hashing;
pub(crate) mod modifications;
pub mod overlapping;
pub mod phred;
pub mod sequence;
pub mod simple_umi;
pub(crate) mod source_window;
pub mod tags;

#[cfg(feature = "simplex")]
pub(crate) mod mate_clip;

#[cfg(feature = "simplex")]
pub mod vanilla_caller;

#[cfg(feature = "duplex")]
pub mod duplex_caller;

#[cfg(feature = "codec")]
pub mod codec_caller;

#[cfg(feature = "simplex")]
pub mod methylation;

/// Shared helpers for the offline-pinned fgbio-oracle tests in the codec and
/// duplex caller modules. Test-only: depends on the `fgumi-bam-io`
/// and `tempfile` dev-dependencies, so it is gated behind `cfg(test)`. Gated on
/// `codec`/`duplex` too so it is not compiled (and flagged unused) when neither
/// caller that uses it is enabled.
#[cfg(all(test, any(feature = "codec", feature = "duplex")))]
mod oracle_test_support;

/// Methylation chemistry mode for consensus calling.
///
/// Controls how C→T conversions at reference cytosine positions are interpreted
/// during consensus calling and MM/ML tag generation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MethylationMode {
    /// No methylation-aware processing. C→T changes are treated as errors.
    #[default]
    Disabled,
    /// EM-Seq (enzymatic methyl-seq): unmethylated C is converted to T.
    /// C in read = methylated (protected), T in read = unmethylated (converted).
    EmSeq,
    /// TAPs/Illumina 5-base: methylated C is converted to T.
    /// C in read = unmethylated (not a target), T in read = methylated (converted).
    Taps,
}

impl MethylationMode {
    /// Returns true if any methylation mode is enabled.
    #[must_use]
    pub fn is_enabled(&self) -> bool {
        !matches!(self, Self::Disabled)
    }
}

/// Returns true for a paired read that is mapped and whose mate is mapped.
#[must_use]
pub fn is_mapped_pair(flags: u16) -> bool {
    use fgumi_raw_bam::flags::{MATE_UNMAPPED, PAIRED, UNMAPPED};
    flags & PAIRED != 0 && flags & (UNMAPPED | MATE_UNMAPPED) == 0
}

/// Returns true for a molecule, given the flags of its reads, that has a mapped paired read but no
/// fully mapped pair: one seen only through half-mapped pairs, once their unmapped reads are gone.
#[must_use]
pub fn is_rescuable(flags: impl IntoIterator<Item = u16>) -> bool {
    use fgumi_raw_bam::flags::{PAIRED, UNMAPPED};
    let mut has_mapped_read = false;
    for flags in flags {
        if is_mapped_pair(flags) {
            return false;
        }
        has_mapped_read |= flags & PAIRED != 0 && flags & UNMAPPED == 0;
    }
    has_mapped_read
}

/// Selects the reads whose UMIs build the consensus UMI: the reads of mapped pairs, or every
/// read when none is part of a mapped pair. Takes the flags of all the reads of the consensus.
///
/// fgbio uses the UMIs of every read. They are left out here because the UMI segment of a read
/// that did not map has no alignment to support it.
#[cfg(feature = "simplex")]
pub(crate) fn umi_source_filter(flags: impl IntoIterator<Item = u16>) -> impl Fn(u16) -> bool {
    let any_mapped_pair = flags.into_iter().any(is_mapped_pair);
    move |flags| !any_mapped_pair || is_mapped_pair(flags)
}

// Re-export commonly used items
pub use base_builder::{ConsensusBaseBuilder, TieRule};
pub use caller::{ConsensusCaller, calculate_error_rate, log_consensus_statistics};
#[allow(deprecated)] // `template_passes` stays re-exported for existing callers.
pub use filter::{
    ConsensusType, FilterConfig, FilterResult, FilterThresholds, compute_read_stats,
    count_no_calls, filter_duplex_read, filter_read, is_consensus, is_duplex_consensus,
    is_simplex_consensus, mask_bases, mask_duplex_bases, mean_base_quality, template_passes,
};
pub use overlapping::{
    AgreementStrategy, CorrectionStats, DisagreementStrategy, OverlappingBasesConsensusCaller,
    apply_overlapping_consensus,
};
pub use sequence::ConsensusSequence;

#[cfg(feature = "simplex")]
pub use vanilla_caller::{
    VanillaConsensusRead, VanillaUmiConsensusCaller, VanillaUmiConsensusOptions,
};

#[cfg(feature = "simplex")]
pub(crate) use vanilla_caller::{
    IndexedSourceRead, ReadType, SourceRead, select_most_common_alignment_group,
};

#[cfg(feature = "duplex")]
pub use duplex_caller::{DuplexConsensusCaller, DuplexConsensusRead};

#[cfg(feature = "codec")]
pub use codec_caller::{
    CodecConsensusCaller, CodecConsensusError, CodecConsensusOptions, CodecConsensusStats,
};

#[cfg(test)]
mod tests {
    use fgumi_raw_bam::flags::{MATE_UNMAPPED, PAIRED, UNMAPPED};
    use rstest::rstest;

    const MAPPED_PAIR: u16 = PAIRED;
    const MATE_UNMAPPED_READ: u16 = PAIRED | MATE_UNMAPPED;
    const UNMAPPED_READ: u16 = PAIRED | UNMAPPED;

    #[rstest]
    #[case::half_mapped_reads(&[MATE_UNMAPPED_READ, MATE_UNMAPPED_READ], true)]
    #[case::half_mapped_pair(&[MATE_UNMAPPED_READ, UNMAPPED_READ], true)]
    #[case::with_a_mapped_pair(&[MATE_UNMAPPED_READ, MAPPED_PAIR], false)]
    #[case::unmapped_reads(&[UNMAPPED_READ | MATE_UNMAPPED], false)]
    #[case::mapped_fragments(&[0], false)]
    #[case::empty(&[], false)]
    fn test_is_rescuable(#[case] flags: &[u16], #[case] rescuable: bool) {
        assert_eq!(super::is_rescuable(flags.iter().copied()), rescuable);
    }
}

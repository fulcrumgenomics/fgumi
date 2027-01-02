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

/// Drops the unmapped reads from `reads` if all of them are paired, some are mapped, and none is of a
/// fully mapped pair, and returns whether that is so. Otherwise keeps them all.
///
/// `reads` are all the reads of a molecule that the caller would use, so an unpaired read among them
/// keeps the molecule from being made only of half-mapped pairs. Fully unmapped pairs do not, and are
/// dropped too.
///
/// What it drops makes no difference to what it returns, so a second call on the same molecule
/// returns the same and drops nothing.
#[cfg(feature = "simplex")]
pub(crate) fn drop_unmapped_reads_of_half_mapped_pairs(
    reads: &mut Vec<fgumi_raw_bam::RawRecord>,
) -> bool {
    use fgumi_raw_bam::flags::PAIRED;
    let is_half_mapped = reads.iter().any(|read| !read.is_unmapped())
        && reads.iter().all(|read| read.flags() & PAIRED != 0 && !is_mapped_pair(read.flags()));
    if is_half_mapped {
        reads.retain(|read| !read.is_unmapped());
    }
    is_half_mapped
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

#[cfg(all(test, feature = "simplex"))]
mod tests {
    use super::*;
    use fgumi_raw_bam::{RawRecord, flags};
    use rstest::rstest;

    const MAPPED_PAIR: u16 = flags::PAIRED;
    const HALF: u16 = flags::PAIRED | flags::MATE_UNMAPPED;
    const MATE: u16 = flags::PAIRED | flags::UNMAPPED;
    const UNMAPPED_PAIR: u16 = flags::PAIRED | flags::UNMAPPED | flags::MATE_UNMAPPED;
    const FRAGMENT: u16 = 0;
    const UNMAPPED_FRAGMENT: u16 = flags::UNMAPPED;

    /// `kept` is the flags of the reads kept in a molecule made only of half-mapped pairs, and
    /// `None` for any other, which keeps them all.
    #[rstest]
    #[case::half_mapped_pairs(&[HALF, MATE, HALF, MATE], Some(&[HALF, HALF][..]))]
    #[case::unmapped_pair_beside_them(&[HALF, MATE, UNMAPPED_PAIR], Some(&[HALF][..]))]
    #[case::mapped_reads_alone(&[HALF, HALF], Some(&[HALF, HALF][..]))]
    #[case::mapped_pair_beside_them(&[HALF, MATE, MAPPED_PAIR, MAPPED_PAIR], None)]
    #[case::unmapped_pairs(&[UNMAPPED_PAIR, UNMAPPED_PAIR], None)]
    #[case::unpaired_reads(&[FRAGMENT, UNMAPPED_FRAGMENT], None)]
    #[case::mapped_unpaired_read_beside_them(&[FRAGMENT, HALF, MATE], None)]
    #[case::unmapped_unpaired_read_beside_them(&[HALF, MATE, UNMAPPED_FRAGMENT], None)]
    #[case::no_reads(&[], None)]
    fn unmapped_reads_are_dropped_from_molecules_of_half_mapped_pairs(
        #[case] molecule: &[u16],
        #[case] kept: Option<&[u16]>,
    ) {
        let mut reads: Vec<RawRecord> = molecule
            .iter()
            .map(|&flag| fgumi_raw_bam::make_bam_bytes(0, 0, flag, b"r", &[], 0, 0, 0, &[]).into())
            .collect();
        // The simplex chain and then the caller apply it, so a second call has to agree with the first.
        for _ in 0..2 {
            let rescued = drop_unmapped_reads_of_half_mapped_pairs(&mut reads);
            assert_eq!(rescued, kept.is_some());
            let flags: Vec<u16> = reads.iter().map(RawRecord::flags).collect();
            assert_eq!(flags, kept.unwrap_or(molecule));
        }
    }

    /// The callers drop the unmapped reads themselves, so that code which uses them without the
    /// `fgumi` commands cannot get an end built from unmapped reads and counted as a rescue.
    #[cfg(feature = "duplex")]
    #[rstest]
    fn callers_drop_the_unmapped_reads_of_a_rescued_molecule(
        #[values(true, false)] is_duplex: bool,
    ) {
        use fgumi_raw_bam::{RawRecordView, SamBuilder, testutil::encode_op};
        use fgumi_sam::SamTag;

        let read = |segment: u16, mapped: bool, bases: &[u8]| {
            let mut read = SamBuilder::new();
            read.read_name(b"q")
                .flags(segment | if mapped { HALF } else { MATE })
                .ref_id(0)
                .pos(500)
                .sequence(bases)
                .qualities(&[40; 10])
                .add_string_tag(SamTag::MI, b"0/A");
            if mapped {
                read.cigar_ops(&[encode_op(0, 10)]);
            }
            read.build()
        };
        let molecule = vec![
            read(flags::FIRST_SEGMENT, true, b"ACGTACGTAC"),
            read(flags::LAST_SEGMENT, false, b"GGGGGGGGGG"),
        ];
        let name = || "c".to_string();
        let mut caller: Box<dyn ConsensusCaller> = if is_duplex {
            let caller = DuplexConsensusCaller::new(
                name(),
                name(),
                vec![1, 1, 0],
                0,
                false,
                false,
                None,
                None,
                false,
                45,
                40,
            );
            Box::new(caller.unwrap().with_half_mapped_rescue(true))
        } else {
            let options = VanillaUmiConsensusOptions {
                min_reads: 1,
                min_consensus_base_quality: 2,
                ..Default::default()
            };
            let mut caller = VanillaUmiConsensusCaller::new(name(), name(), options);
            caller.set_rescue_half_mapped(true);
            Box::new(caller)
        };
        let output = caller.consensus_reads(molecule).unwrap();
        assert_eq!(output.count, 1);
        let record = RawRecordView::new(&output.data[4..]);
        assert_eq!(record.flags(), flags::UNMAPPED);
        assert_eq!(record.sequence_vec(), b"ACGTACGTAC");
        let stats = caller.statistics();
        assert_eq!(stats.half_mapped_molecules_rescued, 1);
        assert_eq!(stats.total_reads, 1);
    }
}

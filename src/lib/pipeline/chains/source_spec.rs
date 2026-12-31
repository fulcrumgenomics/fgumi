//! What feeds the chain.

use std::path::PathBuf;

use crate::read_structure::ReadStructure;
use anyhow::{Result, ensure};

/// The source feeding a chain. Variants encode the source shape; the
/// chain builder resolves each variant to the appropriate source step(s).
#[derive(Debug, Clone)]
pub enum SourceSpec {
    /// Single BAM file (or `-` for stdin). Used by standalone correct,
    /// sort, group, consensus, clip, filter, dedup, downsample, and by
    /// runall when `--start-from` lands at any of those stages.
    Bam(PathBuf),

    /// Two or more alignment inputs, read in command-line order under a
    /// reconciled header. For a chain that starts by sorting; construct with
    /// [`SourceSpec::alignment_files`]. Inputs need not already be sorted.
    AlignmentFiles { paths: Vec<PathBuf> },

    /// Paired BAMs joined by `ZipperMergeStep`. Used by standalone
    /// zipper and by `runall --start-from zipper`.
    PairedBams { unmapped: PathBuf, mapped: PathBuf, reference: PathBuf },

    /// FASTQ inputs feeding `fgumi extract`. Used by standalone extract
    /// and by `runall --start-from extract` (the latter unlocks in
    /// Phase 5).
    ///
    /// `paths` and `read_structures` are positional pairs and **must** be
    /// the same length: `read_structures[i]` describes `paths[i]`. Build
    /// this variant via [`SourceSpec::fastqs`] (which enforces the
    /// invariant) rather than a struct literal; [`SourceSpec::validate`]
    /// re-checks it for any spec that was constructed directly.
    Fastqs { paths: Vec<PathBuf>, read_structures: Vec<ReadStructure> },

    /// A single interleaved FASTQ stream (`R1, R2, R1, R2, …`, or `-` for
    /// stdin) that the chain de-interleaves into two logical reads. Used by
    /// `fgumi extract --interleaved`.
    ///
    /// Distinct from [`SourceSpec::Fastqs`] because interleaved input is one
    /// physical `path` carrying **two** `read_structures` — the R1/R2 pair —
    /// which would violate the `Fastqs` "one read structure per path"
    /// invariant. Build this via [`SourceSpec::interleaved_fastq`] (which
    /// enforces exactly two read structures); [`SourceSpec::validate`]
    /// re-checks it.
    InterleavedFastq { path: PathBuf, read_structures: Vec<ReadStructure> },

    /// SAM text file (or `-` for stdin). Standalone-only: runall never builds
    /// it (SAM reaches runall as `Bam` or `AlignmentFiles`, by content).
    Sam(PathBuf),

    /// Raw records from an in-process generator (`fgumi simulate`), read off a
    /// bounded channel by `RecordStreamSource`, under `header` (used as is: no
    /// `@PG` is added). The receiver is taken once, by the chain build; a
    /// second build of the same spec fails.
    RecordStream {
        /// The records' header (boxed: it dwarfs the other variants).
        header: Box<noodles::sam::Header>,
        /// The channel's receiving end, until the build takes it.
        stream: RecordStreamHandle,
    },
}

/// The take-once receiving end of a [`SourceSpec::RecordStream`].
pub type RecordStreamHandle = std::sync::Arc<
    parking_lot::Mutex<
        Option<crossbeam_channel::Receiver<fgumi_pipeline_io::source::RecordStreamItem>>,
    >,
>;

impl SourceSpec {
    /// The files the chain reads: every input path and, for a zipper source,
    /// its reference. A record stream reads none.
    #[must_use]
    pub fn input_paths(&self) -> Vec<&std::path::Path> {
        match self {
            Self::Bam(path) | Self::Sam(path) | Self::InterleavedFastq { path, .. } => {
                vec![path.as_path()]
            }
            Self::PairedBams { unmapped, mapped, reference } => {
                vec![unmapped.as_path(), mapped.as_path(), reference.as_path()]
            }
            Self::AlignmentFiles { paths } | Self::Fastqs { paths, .. } => {
                paths.iter().map(PathBuf::as_path).collect()
            }
            Self::RecordStream { .. } => Vec::new(),
        }
    }

    /// Constructs an ordered multi-input alignment source for a chain that starts by sorting.
    ///
    /// # Errors
    ///
    /// Returns an error unless at least two paths are supplied. A single input
    /// must use [`SourceSpec::Bam`] or [`SourceSpec::Sam`] instead.
    pub fn alignment_files(paths: Vec<PathBuf>) -> Result<Self> {
        let spec = Self::AlignmentFiles { paths };
        spec.validate()?;
        Ok(spec)
    }

    /// Constructs a [`SourceSpec::Fastqs`] source, enforcing that `paths`
    /// and `read_structures` are positional pairs of equal length.
    ///
    /// Prefer this over a `SourceSpec::Fastqs { .. }` struct literal so a
    /// mis-sized pairing fails here — at construction — rather than being
    /// pushed downstream into the chain builder.
    ///
    /// # Errors
    ///
    /// Returns an error if `paths.len() != read_structures.len()`.
    pub fn fastqs(paths: Vec<PathBuf>, read_structures: Vec<ReadStructure>) -> Result<Self> {
        let spec = Self::Fastqs { paths, read_structures };
        // Route through validate() so the length invariant lives in exactly one
        // place; a struct-literal Fastqs is re-checked by the same code.
        spec.validate()?;
        Ok(spec)
    }

    /// Constructs a [`SourceSpec::InterleavedFastq`] source, enforcing that
    /// the single interleaved `path` carries exactly two read structures
    /// (the R1/R2 pair the stream de-interleaves into).
    ///
    /// Prefer this over an `InterleavedFastq { .. }` struct literal so a
    /// wrong read-structure count fails here rather than downstream.
    ///
    /// # Errors
    ///
    /// Returns an error if `read_structures.len() != 2`.
    pub fn interleaved_fastq(path: PathBuf, read_structures: Vec<ReadStructure>) -> Result<Self> {
        let spec = Self::InterleavedFastq { path, read_structures };
        spec.validate()?;
        Ok(spec)
    }

    /// Re-checks structural invariants that the variant types cannot
    /// encode: an [`SourceSpec::AlignmentFiles`] source has at least two paths,
    /// a [`SourceSpec::Fastqs`] source has one read structure per path, and a
    /// [`SourceSpec::InterleavedFastq`] source has exactly two.
    /// Call this when accepting a `SourceSpec` that may have been built via a
    /// struct literal rather than [`SourceSpec::alignment_files`],
    /// [`SourceSpec::fastqs`] or [`SourceSpec::interleaved_fastq`].
    ///
    /// # Errors
    ///
    /// Returns an error if an `AlignmentFiles` source has fewer than two paths,
    /// a `Fastqs` source has diverging `paths` and `read_structures` lengths, or
    /// an `InterleavedFastq` source does not carry exactly two read structures.
    pub fn validate(&self) -> Result<()> {
        match self {
            Self::AlignmentFiles { paths } => {
                ensure!(paths.len() >= 2, "alignment-files source needs at least two input paths");
            }
            Self::Fastqs { paths, read_structures } => {
                ensure!(
                    paths.len() == read_structures.len(),
                    "FASTQ source is mis-sized: {} path(s) but {} read structure(s); \
                     each path needs exactly one read structure",
                    paths.len(),
                    read_structures.len(),
                );
            }
            Self::InterleavedFastq { read_structures, .. } => {
                ensure!(
                    read_structures.len() == 2,
                    "interleaved FASTQ source needs exactly two read structures \
                     (R1/R2); got {}",
                    read_structures.len(),
                );
            }
            Self::Bam(_) | Self::PairedBams { .. } | Self::Sam(_) | Self::RecordStream { .. } => {}
        }
        Ok(())
    }

    /// Returns `true` if this source is permissible inside runall.
    /// `Sam` and `RecordStream` are standalone-only.
    #[must_use]
    pub fn is_runall_compatible(&self) -> bool {
        match self {
            Self::Bam(_)
            | Self::AlignmentFiles { .. }
            | Self::PairedBams { .. }
            | Self::Fastqs { .. }
            | Self::InterleavedFastq { .. } => true,
            Self::Sam(_) | Self::RecordStream { .. } => false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[rstest::rstest]
    #[case::empty(0, false)]
    #[case::single(1, false)]
    #[case::multiple(2, true)]
    fn alignment_files_validates_count(#[case] count: usize, #[case] expected: bool) {
        let paths = (0..count).map(|i| PathBuf::from(format!("{i}.bam"))).collect();
        let result = SourceSpec::alignment_files(paths);
        assert_eq!(result.is_ok(), expected);
        if let Ok(source) = result {
            assert!(source.is_runall_compatible());
        }
    }

    #[test]
    fn runall_compatibility() {
        assert!(SourceSpec::Bam(PathBuf::from("a.bam")).is_runall_compatible());
        assert!(!SourceSpec::Sam(PathBuf::from("a.sam")).is_runall_compatible());
    }

    fn read_structure() -> ReadStructure {
        use std::str::FromStr;
        ReadStructure::from_str("8M+T").expect("valid read structure")
    }

    #[test]
    fn fastqs_constructor_accepts_matched_lengths() {
        let spec = SourceSpec::fastqs(
            vec![PathBuf::from("r1.fq"), PathBuf::from("r2.fq")],
            vec![read_structure(), read_structure()],
        )
        .expect("matched lengths should construct");
        assert!(spec.validate().is_ok());
    }

    #[test]
    fn fastqs_constructor_rejects_mismatched_lengths() {
        let err = SourceSpec::fastqs(
            vec![PathBuf::from("r1.fq"), PathBuf::from("r2.fq")],
            vec![read_structure()],
        )
        .expect_err("mismatched lengths should fail");
        assert!(err.to_string().contains("mis-sized"), "got: {err}");
    }

    #[test]
    fn validate_catches_mismatched_struct_literal() {
        // A directly-constructed (struct literal) mis-sized Fastqs source
        // is caught by validate(), even though the constructor was bypassed.
        let spec = SourceSpec::Fastqs {
            paths: vec![PathBuf::from("r1.fq")],
            read_structures: vec![read_structure(), read_structure()],
        };
        assert!(spec.validate().is_err());
    }

    #[test]
    fn validate_is_ok_for_non_fastq_sources() {
        assert!(SourceSpec::Bam(PathBuf::from("a.bam")).validate().is_ok());
        assert!(SourceSpec::Sam(PathBuf::from("a.sam")).validate().is_ok());
    }

    #[test]
    fn interleaved_constructor_accepts_exactly_two_read_structures() {
        let spec = SourceSpec::interleaved_fastq(
            PathBuf::from("interleaved.fq"),
            vec![read_structure(), read_structure()],
        )
        .expect("two read structures should construct");
        assert!(spec.validate().is_ok());
        assert!(spec.is_runall_compatible());
    }

    #[rstest::rstest]
    #[case::one(1)]
    #[case::three(3)]
    fn interleaved_constructor_rejects_non_two_read_structures(#[case] n: usize) {
        let err = SourceSpec::interleaved_fastq(
            PathBuf::from("interleaved.fq"),
            std::iter::repeat_with(read_structure).take(n).collect(),
        )
        .expect_err("only two read structures are valid");
        assert!(err.to_string().contains("exactly two read structures"), "got: {err}");
    }

    #[test]
    fn validate_catches_mismatched_interleaved_struct_literal() {
        let spec = SourceSpec::InterleavedFastq {
            path: PathBuf::from("interleaved.fq"),
            read_structures: vec![read_structure()],
        };
        assert!(spec.validate().is_err());
    }
}

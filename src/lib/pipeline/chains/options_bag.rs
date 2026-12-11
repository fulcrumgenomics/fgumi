//! Typed option bag for [`super::ChainSpec`].

use std::path::PathBuf;

// Re-export each command's options type so spec construction reads
// naturally at the call site. Each is imported from its existing
// home, not redefined.
pub use crate::aligner::AlignerOptions;
pub use crate::commands::clip::Clip;
#[cfg(feature = "consensus")]
pub use crate::commands::codec::CodecOptions;
pub use crate::commands::copy_umi::CopyUmiOptions;
pub use crate::commands::correct::CorrectOptions;
pub use crate::commands::dedup::DedupOptions;
#[cfg(feature = "consensus")]
pub use crate::commands::duplex::DuplexOptions;
#[cfg(feature = "consensus")]
pub use crate::commands::duplex_metrics::DuplexMetricsOptions;
pub use crate::commands::extract::ExtractOptions;
pub use crate::commands::fastq::FastqOptions;
pub use crate::commands::filter::FilterOptions;
pub use crate::commands::group::GroupOptions;
pub use crate::commands::realign::RealignOptions;
pub use crate::commands::retag::RetagOptions;
#[cfg(feature = "consensus")]
pub use crate::commands::simplex::SimplexOptions;
#[cfg(feature = "consensus")]
pub use crate::commands::simplex_metrics::SimplexMetricsOptions;
pub use crate::commands::sort::SortOptions;
pub use crate::commands::zipper::ZipperOptions;

/// Per-stage options for [`crate::pipeline::chains::Stage::Align`].
///
/// Bundles the aligner tuning knobs ([`AlignerOptions`]) with the two
/// additional parameters that `AlignerOptions::resolve` needs but
/// that `AlignerOptions` does not carry directly:
///
/// - `reference` — the reference FASTA path (required; used to locate
///   the accompanying `.dict` file and to validate aligner index files
///   in preset mode).
/// - `aligner_bin` — optional binary path override (preset mode only;
///   `None` in command mode).
///
/// Constructed by runall's `--start-from align` dispatch (T3b.3) and
/// by integration tests that exercise the chain builder directly.
pub struct AlignOptions {
    /// Per-stage aligner tuning: `--aligner::preset`, `--aligner::command`,
    /// `--aligner::threads`, `--aligner::chunk-size`.
    pub aligner: AlignerOptions,
    /// Reference FASTA path. Must have a `.dict` sibling (or
    /// `<ref>.dict` fallback). Passed to `AlignerOptions::resolve`.
    pub reference: PathBuf,
    /// Optional aligner binary override for preset mode (`--aligner-bin`
    /// in runall). Ignored in command mode.
    pub aligner_bin: Option<PathBuf>,
}

/// Per-stage option bag for [`crate::pipeline::chains::ChainSpec`].
///
/// Each field is `Option<T>` so callers fill in only the stages they
/// need. [`crate::pipeline::chains::build_for`] validates
/// that every stage in `spec.stages` has its matching options
/// present before constructing any chain steps.
///
/// Fifteen fields are wired: `CopyUmi`, `Correct`, `Zipper`, `Sort`, `Group`,
/// `Duplex`, `Codec`, `Dedup`, `Filter`, `Retag`, `Simplex`, `Align`, `Extract`,
/// and `Fastq` hold free-standing `<Command>Options` structs, while `Clip` holds
/// the command struct directly (`Clip`) — no separate `ClipOptions` is
/// extracted, because test code constructs it via `clap::Parser::parse_from`
/// and extracting a sub-struct would destabilise that surface. The remaining stage (`Downsample`) has no
/// slot yet; it is added incrementally in T2.19–T2.22.
#[derive(Default)]
pub struct StageOptionsBag {
    /// Molecular clipping policy requested for stages without their own flag
    /// (runall's `--include-hard-clips` for consensus inline metrics). `None`
    /// inherits the input's declaration.
    pub molecular_clipping_policy: Option<fgumi_raw_bam::ClippingPolicy>,
    pub copy_umi: Option<CopyUmiOptions>,
    pub correct: Option<CorrectOptions>,
    /// Zipper stage options. Also read by `Stage::Align`, whose fused
    /// align-and-merge takes its merge rules (`tags_to_*`, `skip_tc_tags`,
    /// `keep_aligner_qc_fail`) from here; the two stages never share a chain.
    pub zipper: Option<ZipperOptions>,
    pub sort: Option<SortOptions>,
    pub group: Option<GroupOptions>,
    #[cfg(feature = "consensus")]
    pub duplex: Option<DuplexOptions>,
    #[cfg(feature = "consensus")]
    pub codec: Option<CodecOptions>,
    /// Dedup options. Holds the free-standing `DedupOptions` struct, which
    /// `MarkDuplicates` flattens, so runall can re-expose the tuning knobs via
    /// `--dedup::*` through `MultiDedupOptions`.
    pub dedup: Option<DedupOptions>,
    /// Filter options. Holds the free-standing `FilterOptions` struct
    /// (same approach as Sort/Group/Correct), so runall can re-expose
    /// the tuning knobs via `--filter::*` through `MultiFilterOptions`.
    pub filter: Option<FilterOptions>,
    /// Clip options. Holds `Clip` directly.
    pub clip: Option<Clip>,
    /// Retag options. Holds the free-standing `RetagOptions` struct (operations
    /// + metrics path) — a pure per-record tag rewriter, un-feature-gated.
    pub retag: Option<RetagOptions>,
    /// Simplex options. Holds the free-standing `SimplexOptions` struct
    /// (same approach as Duplex/Codec), so runall can re-expose the tuning
    /// knobs via `--simplex::*` through `MultiSimplexOptions`.
    #[cfg(feature = "consensus")]
    pub simplex: Option<SimplexOptions>,
    /// Simplex-metrics options: the QC-only terminal stage (`Stage::Metrics`
    /// with the simplex slot filled). Carries the output prefix, `--min-reads`,
    /// and optional `--intervals`; no consensus calling. Duplex fills its own
    /// slot instead — the metrics stage picks simplex vs duplex by which of the
    /// two is `Some`.
    #[cfg(feature = "consensus")]
    pub simplex_metrics: Option<SimplexMetricsOptions>,
    /// Duplex-metrics options: the QC-only terminal stage (`Stage::Metrics` with
    /// the duplex slot filled). Carries the output prefix, AB/BA thresholds,
    /// duplex-UMI-counts flag, and optional `--intervals`. Simplex fills its own
    /// slot instead; the metrics stage picks duplex when this slot is `Some`.
    #[cfg(feature = "consensus")]
    pub duplex_metrics: Option<DuplexMetricsOptions>,
    /// Align (`AlignAndMerge`) options. Carries [`AlignerOptions`] +
    /// reference path + optional aligner-binary override.
    pub aligner: Option<AlignOptions>,
    /// Realign options: the consensus re-alignment's aligner (resolved like
    /// `aligner`'s) plus bwa's `-h` (`--xa-max-hits`).
    pub realign: Option<RealignOptions>,
    /// Extract options. Carries header-synthesis fields and behavior knobs
    /// for the FASTQ→unmapped-BAM extract stage (Phase 5 T5.3).
    pub extract: Option<ExtractOptions>,
    /// Fastq options. Carries flag filters, read-name suffix, and UMI-in-name
    /// config for the terminal BAM→FASTQ encode stage.
    pub fastq: Option<FastqOptions>,
    // Additional fields added during command migrations:
    //   - downsample (T2.13).
    // Cross-stage fields (read_group, methylation_mode, reference, …)
    // resolve in Phase 3 when runall lands on the façade.
}

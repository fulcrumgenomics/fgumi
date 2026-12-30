//! Declarative chain specification — input to [`super::build_for`].

use crate::commands::common::{
    BamIoOptions, CompressionOptions, QueueMemoryOptions, SchedulerOptions, ThreadingOptions,
};
use crate::pipeline::chains::{SinkSpec, SourceSpec, Stage, StageOptionsBag};
use fgumi_bam_io::ReadStreams;
use std::path::PathBuf;

/// A stage boundary an intermediate BAM can be written at.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SideBoundary {
    /// After the group stage: grouped, MI-tagged reads.
    Group,
    /// After the consensus stage (simplex, duplex or codec): the unfiltered,
    /// unaligned consensus reads.
    Consensus,
}

impl SideBoundary {
    /// Whether `stage` is the stage whose output this boundary is.
    #[must_use]
    pub fn is_output_of(self, stage: Stage) -> bool {
        match self {
            Self::Group => stage == Stage::Group,
            Self::Consensus => stage.is_consensus(),
        }
    }

    /// The stage's name as `--start-from`/`--stop-after` spell it, for messages.
    #[must_use]
    pub fn stage_name(self) -> &'static str {
        match self {
            Self::Group => "group",
            Self::Consensus => "consensus",
        }
    }

    /// What the file written at this boundary holds, for messages.
    #[must_use]
    pub fn output_noun(self) -> &'static str {
        match self {
            Self::Group => "grouped BAM",
            Self::Consensus => "unfiltered consensus BAM",
        }
    }
}

/// The order a side output's records are written in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SideOrder {
    /// As the boundary's stage produced them (template-coordinate for the
    /// grouped reads, the consensus caller's order for the consensus reads).
    #[default]
    AsProduced,
    /// Sorted by coordinate on the way to the file, by a second sort in the
    /// chain (`runall --group::output-order coordinate`). Only for the group
    /// boundary: the consensus reads are unmapped.
    Coordinate,
}

/// One opt-in intermediate output: a copy of the reads at a stage boundary,
/// written while they stream on to the next stage (`runall --group::output`,
/// `runall --consensus::output`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SideOutput {
    /// Where in the chain the reads are copied.
    pub boundary: SideBoundary,
    /// The file to write (`.cram` writes CRAM, with the `cram` feature).
    pub path: PathBuf,
    /// BGZF level for this file. A `.cram` file ignores it (CRAM uses
    /// htslib's codec defaults) and warns when it is not the default.
    pub compression_level: u32,
    /// The flag that asked for it, for messages (e.g. `--group::output`).
    pub flag: &'static str,
    /// The flag that set `compression_level` (e.g. `--group::compression-level`,
    /// or `--compression-level` when it is inherited), named by the CRAM warning.
    pub level_flag: &'static str,
    /// The order the records are written in (`--group::output-order`).
    pub order: SideOrder,
    /// Write an index beside the file (`--group::write-index`): a `.bai`, or
    /// a `.crai` for a `.cram` name. Coordinate order only.
    pub write_index: bool,
}

impl SideOutput {
    /// The index written beside the file when one was asked for: `.bai`, or
    /// `.crai` for a `.cram` name, with its sidecar path.
    #[must_use]
    pub fn index(&self) -> Option<(crate::pipeline::chains::sink_spec::IndexKind, PathBuf)> {
        use crate::pipeline::chains::sink_spec::IndexKind;
        self.write_index.then(|| {
            let kind = if fgumi_bam_io::is_cram_path(&self.path) {
                IndexKind::Crai
            } else {
                IndexKind::Bai
            };
            (kind, kind.sidecar(&self.path))
        })
    }

    /// How an output-collision error names the index sidecar: the flag that
    /// asked for it, with its kind. Only the grouped BAM can carry an index
    /// (`--group::write-index`).
    #[must_use]
    pub fn index_label(&self) -> &'static str {
        if fgumi_bam_io::is_cram_path(&self.path) {
            "--group::write-index (.crai sidecar)"
        } else {
            "--group::write-index (.bai sidecar)"
        }
    }
}

/// Declarative chain specification. Both standalone commands and
/// `runall` construct one of these and pass it to
/// [`crate::pipeline::chains::build_for`].
///
/// Construction is mechanical: parse CLI → fill in the relevant
/// `stage_opts` slots → set `source`/`sink`/`stages` based on input
/// shape and the requested operation → pass to `build_for`. Validators
/// inside `build_for` enforce ordering, mutual exclusions, and
/// stage-options presence.
pub struct ChainSpec {
    /// Ordered list of stages — must be a valid progression
    /// (validated by
    /// [`crate::pipeline::chains::validate::validate_stage_progression`]).
    pub stages: Vec<Stage>,
    pub source: SourceSpec,
    pub sink: SinkSpec,
    pub stage_opts: StageOptionsBag,
    pub threading: ThreadingOptions,
    pub compression: CompressionOptions,
    pub scheduler: SchedulerOptions,
    pub queue_memory: QueueMemoryOptions,
    /// When true, the BAM/SAM source is opened with a userspace async
    /// prefetch reader (`--async-reader`), overlapping disk I/O with compute.
    /// Inert for FASTQ sources: both FASTQ decode fronts read the extract
    /// options' `async_reader` instead (see [`Self::verify_crc`]). Ignored by
    /// the sort's chain-native input path, which reads positionally on the
    /// pool (see [`Self::read_streams`]).
    pub async_reader: bool,
    /// Byte budget of the read buffer for a streamed BAM/SAM source (stdin, a
    /// FIFO; see [`fgumi_bam_io::is_stream_input`]): a dedicated thread keeps
    /// reading the stream into up to this many bytes while the chain is busy, so
    /// the process writing it is not blocked
    /// ([`fgumi_bam_io::read_buffer::ReadBuffer`]). `0` reads the stream
    /// directly, as every command but `sort` does. Ignored for a regular file.
    /// When it applies, a sort stage's in-memory budget is reduced by it, so the
    /// caller sizes it out of that budget (`sort --read-buffer`); a buffer as
    /// large as that budget fails the chain build.
    pub read_buffer: usize,
    /// Concurrent positional-read policy for a seekable BGZF file source.
    /// `Fixed(1)` (the default every command but `sort` uses) is the plain
    /// sequential/async reader; `sort` sets this from its `--read-streams` flag,
    /// and any other value over a regular BGZF file selects the sort's
    /// chain-native input path (`PlanInputReads → PreadInputSlices →
    /// FrameBgzfBlocks`, built from [`fgumi_bam_io::pread`]'s primitives),
    /// which raises the device read queue depth on the worker pool.
    pub read_streams: ReadStreams,
    /// Whether the BAM source's BGZF decode verifies each block's CRC32. Set
    /// from the command's `--check-crc`/`--no-check-crc` policy (via
    /// [`crate::commands::common::BamIoOptions::effective_check_crc`]) so the
    /// chain reproduces the non-chain path's CRC behavior. Honored on both BAM
    /// decode fronts: the `BgzfDecompress` step and the sort arena front's
    /// `InflateToArena` (the only path standalone `fgumi sort` takes). Inert for
    /// the SAM source (no BGZF) and for FASTQ sources: both FASTQ decode fronts —
    /// the fused readers (`ChainBuilder::open_fastq_source`) and the all-file
    /// BGZF split (`ChainBuilder::build_bgzf_fastq_split`) — resolve their policy
    /// from the extract options' `check_crc`/`no_check_crc`, so a FASTQ command
    /// cannot leave the split out of sync with the flags it parsed.
    pub verify_crc: bool,
    /// For `@PG` line injection into the output header.
    pub command_line: String,
    /// Opt-in intermediate outputs, each written at its stage boundary while
    /// the reads stream on: at most one per boundary (the validator rejects a
    /// second). Empty for every caller but `runall`.
    pub side_outputs: Vec<SideOutput>,
}

/// The CLI option blocks every BAM-in/BAM-out single-stage command carries.
///
/// Exists so [`ChainSpec::single_stage`] can take them as one argument instead of
/// six positional ones; the fields are borrowed straight off the command struct.
pub struct SingleStageContext<'a> {
    pub io: &'a BamIoOptions,
    pub threading: &'a ThreadingOptions,
    pub compression: &'a CompressionOptions,
    pub scheduler: &'a SchedulerOptions,
    pub queue_memory: &'a QueueMemoryOptions,
    /// For `@PG` line injection into the output header.
    pub command_line: &'a str,
}

impl ChainSpec {
    /// The side output at `boundary`, if the run writes one (at most one per
    /// boundary; the validator rejects a second).
    #[must_use]
    pub fn side_output(&self, boundary: SideBoundary) -> Option<&SideOutput> {
        self.side_outputs.iter().find(|side| side.boundary == boundary)
    }

    /// Build the spec for a command that runs exactly one stage, BAM in to BAM out.
    ///
    /// `simplex`, `duplex`, and `codec` are all this shape, differing only in their
    /// [`Stage`] and which [`StageOptionsBag`] slot they fill. Constructing the
    /// full `ChainSpec` here rather than in each `execute` means a new field
    /// is wired once: previously each command hand-built the struct, so a
    /// field added to one and missed in the others left that command silently
    /// running on a default its siblings did not use.
    #[must_use]
    pub fn single_stage(
        stage: Stage,
        stage_opts: StageOptionsBag,
        ctx: &SingleStageContext<'_>,
    ) -> Self {
        Self {
            stages: vec![stage],
            source: SourceSpec::Bam(ctx.io.input.clone()),
            sink: SinkSpec::alignment(ctx.io.output.clone(), &ctx.io.output, false),
            stage_opts,
            threading: ctx.threading.clone(),
            compression: ctx.compression.clone(),
            scheduler: ctx.scheduler.clone(),
            queue_memory: ctx.queue_memory.clone(),
            async_reader: ctx.io.async_reader,
            read_buffer: 0,
            // Non-sort single-stage commands do not expose a read-stream knob;
            // keep the plain sequential/async reader. Only sort sets this.
            read_streams: ReadStreams::Fixed(1),
            verify_crc: ctx.io.effective_check_crc(),
            command_line: ctx.command_line.to_string(),
            side_outputs: Vec::new(),
        }
    }

    /// Build the spec for a metrics-only chain (`simplex-metrics` /
    /// `duplex-metrics`): one `Stage::Metrics`, BAM in, and **no** output BAM
    /// ([`SinkSpec::None`]). The stage records QC metrics into a per-thread
    /// accumulator and writes its own TSV files via a finalize hook, so there is
    /// nothing for `add_sink` to wire — the `SinkSpec::None` ↔ `Stage::Metrics`
    /// biconditional in the cross-stage validator enforces the pairing.
    ///
    /// The caller fills the matching metrics slot in `stage_opts`
    /// (`simplex_metrics` or `duplex_metrics`); `add_metrics` picks simplex vs
    /// duplex from which slot is present. `ctx.io.output` is ignored (metrics
    /// use their own `--output` prefix carried in the options), so this differs
    /// from [`Self::single_stage`] only in the sink.
    #[must_use]
    pub fn single_stage_metrics(stage_opts: StageOptionsBag, ctx: &SingleStageContext<'_>) -> Self {
        Self {
            stages: vec![Stage::Metrics],
            source: SourceSpec::Bam(ctx.io.input.clone()),
            sink: SinkSpec::None,
            stage_opts,
            threading: ctx.threading.clone(),
            compression: ctx.compression.clone(),
            scheduler: ctx.scheduler.clone(),
            queue_memory: ctx.queue_memory.clone(),
            async_reader: ctx.io.async_reader,
            read_buffer: 0,
            read_streams: ReadStreams::Fixed(1),
            verify_crc: ctx.io.effective_check_crc(),
            command_line: ctx.command_line.to_string(),
            side_outputs: Vec::new(),
        }
    }

    /// Whether this is the standalone sort chain (`[Stage::Sort]` only).
    ///
    /// Standalone sort no longer has a special build path — like every other
    /// chain it runs through `add_source` → sort stage (which wires the output
    /// writer itself) → `add_sink`. This
    /// predicate is the spec classifier for the sole-`[Sort]` layout: `add_sort`
    /// calls it (as `is_standalone_sort`) to honour `--sort::max-memory=auto`
    /// only when sort owns the whole memory budget, `validate` uses it, and
    /// `ChainBuilder::check_bai_addressable` uses it to tell a chain whose sink
    /// writes the source header carried through.
    #[must_use]
    pub fn is_sort_terminal(&self) -> bool {
        matches!(self.stages.as_slice(), [Stage::Sort])
    }
}

#[cfg(test)]
mod tests {
    use super::SideBoundary;
    use crate::pipeline::chains::Stage;
    use rstest::rstest;

    #[rstest]
    #[case::group_from_group(SideBoundary::Group, Stage::Group, "group", true)]
    #[case::group_not_from_simplex(SideBoundary::Group, Stage::Simplex, "group", false)]
    #[case::consensus_from_simplex(SideBoundary::Consensus, Stage::Simplex, "consensus", true)]
    #[case::consensus_from_duplex(SideBoundary::Consensus, Stage::Duplex, "consensus", true)]
    #[case::consensus_from_codec(SideBoundary::Consensus, Stage::Codec, "consensus", true)]
    #[case::consensus_not_from_group(SideBoundary::Consensus, Stage::Group, "consensus", false)]
    #[case::consensus_not_from_filter(SideBoundary::Consensus, Stage::Filter, "consensus", false)]
    fn side_boundary_names_its_stage(
        #[case] boundary: SideBoundary,
        #[case] stage: Stage,
        #[case] expected_name: &str,
        #[case] expected_is_output_of: bool,
    ) {
        assert_eq!(boundary.stage_name(), expected_name);
        assert_eq!(boundary.is_output_of(stage), expected_is_output_of);
    }

    /// What each boundary's file holds, as messages name it.
    #[rstest]
    #[case::group(SideBoundary::Group, "grouped BAM")]
    #[case::consensus(SideBoundary::Consensus, "unfiltered consensus BAM")]
    fn side_boundary_names_its_output(#[case] boundary: SideBoundary, #[case] expected: &str) {
        assert_eq!(boundary.output_noun(), expected);
    }
}

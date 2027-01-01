//! Fused multi-stage `runall` pipeline command.
//!
//! `runall` fuses a contiguous slice of the fgumi pipeline (extract, UMI
//! correction, alignment + zipper-merge, sort, and then either group and
//! consensus calling, optionally followed by filter, or UMI-aware duplicate
//! marking with dedup) into a single in-memory chain, so the intermediate BAMs
//! a sequential run of the standalone commands would write are not written
//! unless requested (`--group::output` writes the grouped BAM,
//! `--consensus::output` the unfiltered consensus BAM).
//!
//! This module currently defines the stage-selection vocabulary shared by the
//! rest of the command: [`RunAllMode`] (which consensus algorithm to run),
//! [`RunAllStage`] (the linear pipeline stage order used by `--start-from`),
//! and [`StopAfter`] (the `--stop-after`-only subset of [`RunAllStage`], which
//! excludes `align` because raw aligner output before the zipper-merge has
//! lost every original tag).

mod explain;

use std::path::PathBuf;

use anyhow::{Result, bail};
use clap::Parser;

use crate::assigner::Strategy;
use crate::commands::command::Command;
use crate::commands::common::{
    BamIoOptions, CompressionOptions, QueueMemoryOptions, ReadGroupOptions, RejectsOptions,
    SchedulerOptions, StatsOptions, ThreadingOptions, append_suffix,
};

pub use explain::{GivenArg, GivenArgs};

/// The record order of `runall --group::output`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, clap::ValueEnum)]
pub enum GroupOutputOrder {
    /// The order group writes (template-coordinate), as it streams on.
    TemplateCoordinate,
    /// Coordinate order, sorted by a second sort while the run goes on.
    Coordinate,
}

/// Consensus mode selector for `runall`. Controls which consensus
/// caller runs after the fused group + MI-grouping stages.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, clap::ValueEnum)]
pub enum RunAllMode {
    /// Single-strand consensus via `VanillaUmiConsensusCaller`. Pair
    /// with `--strategy adjacency` (or `identity`/`edit`).
    Simplex,
    /// CODEC duplex consensus via `CodecConsensusCaller`. Pair with
    /// `--strategy adjacency` (or `identity`/`edit`).
    Codec,
    /// Two-strand duplex consensus via `DuplexConsensusCaller`. Requires
    /// `--strategy paired` so MIs carry `/A`/`/B` suffixes.
    Duplex,
}

impl std::fmt::Display for RunAllMode {
    /// Lower-case the variant name so error messages match the CLI
    /// flag values the user typed (`--consensus simplex`, not
    /// `RunAllMode::Simplex`).
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let name = match self {
            Self::Simplex => "simplex",
            Self::Codec => "codec",
            Self::Duplex => "duplex",
        };
        f.write_str(name)
    }
}

/// Pipeline stage marker for the `--start-from` / `--stop-after`
/// runall stage flags. Stages are linearly ordered:
/// `Extract < Correct < AlignAndMerge < Zipper < Sort < Group <
/// Consensus < Filter` (see [`RunAllStage::ord`]), with `Dedup` an
/// alternative terminal branch after `Sort`: a chain ends at either `Dedup`
/// or the `Group < Consensus < Filter` branch, never both.
///
/// **Stage semantics — "the input is positioned AT this stage's
/// entry":**
///
/// * `Sort` — raw unsorted BAM, pre-sort. `--start-from sort`
///   includes the sort step. `--stop-after sort` writes the
///   sorted BAM and stops (apples-to-apples replacement for
///   standalone `fgumi sort`).
/// * `Group` — BAM is sorted by template-coordinate (output of
///   `fgumi sort`). `--start-from group` skips the sort step.
///   `--stop-after group` writes the grouped BAM (output of
///   `fgumi group`) and stops.
/// * `Consensus` — BAM is sorted and grouped (MI tags assigned,
///   output of `fgumi group`). `--start-from consensus` skips sort
///   and group. `--stop-after consensus` runs the consensus caller
///   chosen by `--consensus {simplex,duplex,codec}` and writes the
///   consensus BAM (output of `fgumi simplex`/`duplex`/`codec`). The
///   algorithm is selected by `--consensus`, not by a stage variant.
///
/// `AlignAndMerge` is a valid `--start-from` but not a valid
/// `--stop-after` (see [`StopAfter`]): raw aligner output before the
/// zipper-merge has lost every original tag.
///
/// **Case-insensitive parsing**: `sort`, `Sort`, `SORT` all match
/// because the `--start-from` / `--stop-after` flags use
/// `#[arg(value_enum, ignore_case = true)]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, clap::ValueEnum)]
#[clap(rename_all = "kebab-case")]
pub enum RunAllStage {
    /// Extract UMIs from FASTQ files and produce an unmapped BAM.
    /// `--start-from extract` accepts FASTQ files via
    /// `--extract::inputs` and read structures via
    /// `--extract::read-structures`. `--start-from extract --stop-after
    /// extract` runs the extract-only chain and writes the unmapped BAM
    /// (record-identical to standalone `fgumi extract`, with matching `@HD`
    /// `SO`/`GO`/`SS`, `@SQ`, and `@RG`; runall's `@PG` provenance differs, and
    /// `@HD` `VN` / `@CO` are not compared). Otherwise Extract feeds into
    /// Correct (when `--correct::umi-files` is set) or Align.
    Extract,
    /// Correct UMIs in an unmapped BAM against a fixed whitelist of
    /// expected sequences. `--start-from correct` accepts an
    /// unmapped BAM via `--input` and requires at least one of
    /// `--correct::umis` / `--correct::umi-files`. `--stop-after
    /// correct` writes the corrected unmapped BAM and exits.
    Correct,
    /// Align an unmapped BAM with UMIs through an external aligner
    /// subprocess (bwa-mem3 / bwa / user-supplied command), then merge
    /// the resulting alignments with the original unmapped reads via
    /// the zipper-merge logic — all streamed end-to-end. `--start-from
    /// align` accepts an unmapped BAM via `--input` and requires
    /// `--ref` (the aligner reference) plus one of
    /// `--aligner::preset` or `--aligner::command`. Earliest stop
    /// point reachable is `--stop-after zipper` (raw aligner output
    /// without merge is not a supported stop point because it loses
    /// every original tag).
    ///
    /// CLI value is `align` (short form for "align-and-merge" — the
    /// stage does both, but the user-facing name is the verb).
    #[clap(name = "align")]
    AlignAndMerge,
    /// Zip an unmapped BAM with an aligned BAM, transferring tags.
    /// `--start-from zipper` accepts a queryname-sorted unmapped BAM
    /// (via `--unmapped`) and a queryname-sorted mapped BAM (via
    /// `--input`); `--stop-after zipper` writes the merged BAM.
    /// Requires `--reference` (the same FASTA + `.dict` the standalone
    /// `fgumi zipper` requires).
    Zipper,
    /// Raw unsorted BAM. Includes the sort step when used as
    /// `--start-from sort`; writes sorted BAM and stops when used
    /// as `--stop-after sort`.
    Sort,
    /// Sorted BAM (template-coordinate). Includes group + MI tag
    /// assignment when used as `--start-from group`; writes
    /// grouped BAM and stops when used as `--stop-after group`.
    Group,
    /// Consensus calling. The algorithm (simplex / duplex / CODEC) is
    /// selected by `--consensus`, not by this stage. `--start-from
    /// consensus` accepts a grouped (MI-tagged) BAM; `--stop-after
    /// consensus` runs the chosen consensus caller and writes the
    /// consensus BAM (record-identical to `fgumi simplex` / `duplex` / `codec`,
    /// with matching `@HD` `SO`/`GO`/`SS`, `@SQ`, and `@RG`; runall's `@PG`
    /// provenance differs, and `@HD` `VN` / `@CO` are not compared).
    /// `--stop-after filter` fuses consensus → filter into one
    /// in-memory pipeline (the consensus BAM is not written unless
    /// `--consensus::output` asks for it).
    Consensus,
    /// Post-consensus filtering. `--start-from filter` accepts a
    /// consensus BAM (output of `fgumi simplex`/`duplex`/`codec`) via
    /// `--input`; `--stop-after filter` runs the filter stage and writes
    /// the filtered BAM (record-identical to standalone `fgumi filter`, with
    /// matching `@HD` `SO`/`GO`/`SS`, `@SQ`, and `@RG`; runall's `@PG`
    /// provenance differs, and `@HD` `VN` / `@CO` are not compared).
    /// Tunable via `--filter::*`. Filter is the last stage in the linear
    /// order — no stage follows it. It runs either as the filter self-pair
    /// (`--start-from filter --stop-after filter`, input = a consensus
    /// BAM) or fused after an upstream consensus caller in the same
    /// pipeline (`… → consensus → filter`), where the consensus output is
    /// decoded in-memory and streamed straight into filter.
    Filter,
    /// UMI-aware duplicate marking, an alternative terminal stage after `Sort`
    /// (a chain ends at either `dedup` or the group → consensus → filter
    /// branch, never both). `--start-from dedup` accepts a
    /// template-coordinate-sorted BAM (output of `fgumi sort`) via `--input`;
    /// `--stop-after dedup` runs dedup and writes the duplicate-marked (or, with
    /// `--dedup::remove-duplicates`, duplicate-removed) BAM, record-identical to
    /// standalone `fgumi dedup` (with matching `@HD` `SO`/`GO`/`SS`, `@SQ`, and
    /// `@RG`; runall's `@PG` provenance differs, and `@HD` `VN` / `@CO` are not
    /// compared). From any upstream start (`extract`, `correct`, `align`,
    /// `zipper`, `sort`) the sort feeds dedup in memory. Tunable via `--dedup::*`.
    Dedup,
}

/// The subset of [`RunAllStage`] values that are valid as `--stop-after`.
///
/// `align` (`AlignAndMerge`) is a valid `--start-from` but **not** a valid
/// `--stop-after`: raw aligner output before the zipper-merge has lost
/// every original tag (RX, QX, RG, …), so the earliest post-align stop
/// point is `zipper`. Giving `--stop-after` its own value-enum makes
/// `--help` list only the genuinely-valid stops and rejects
/// `--stop-after align` at the clap parse layer with a clear
/// "invalid value 'align'" error — instead of parsing it and failing
/// later at runtime validation.
///
/// Convert to [`RunAllStage`] with `RunAllStage::from(stop)` /
/// `stop.into()`; the two enums are kept in sync by
/// `stopafter_maps_to_runallstage_minus_align`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
#[clap(rename_all = "kebab-case")]
pub enum StopAfter {
    /// `--stop-after extract` — extract-only (FASTQ → unmapped BAM).
    Extract,
    /// `--stop-after correct` — write the corrected unmapped BAM.
    Correct,
    /// `--stop-after zipper` — merged-but-unsorted BAM (earliest
    /// post-align stop).
    Zipper,
    /// `--stop-after sort` — template-coordinate sorted BAM.
    Sort,
    /// `--stop-after group` — grouped (MI-tagged) BAM.
    Group,
    /// `--stop-after consensus` — consensus BAM (algorithm chosen by
    /// `--consensus`); same output as `fgumi simplex`/`duplex`/`codec`.
    Consensus,
    /// `--stop-after filter` — post-consensus filtered BAM (same output
    /// as `fgumi filter`). Tunable via `--filter::*`.
    Filter,
    /// `--stop-after dedup` — duplicate-marked BAM (same output as `fgumi
    /// dedup`); the alternative to the group → consensus → filter branch.
    /// Tunable via `--dedup::*`.
    Dedup,
}

impl From<StopAfter> for RunAllStage {
    fn from(stop: StopAfter) -> Self {
        match stop {
            StopAfter::Extract => Self::Extract,
            StopAfter::Correct => Self::Correct,
            StopAfter::Zipper => Self::Zipper,
            StopAfter::Sort => Self::Sort,
            StopAfter::Group => Self::Group,
            StopAfter::Consensus => Self::Consensus,
            StopAfter::Filter => Self::Filter,
            StopAfter::Dedup => Self::Dedup,
        }
    }
}

impl RunAllStage {
    /// Position in the linear stage order. `Extract = 0`,
    /// `Correct = 1`, `AlignAndMerge = 2`, `Zipper = 3`, `Sort = 4`,
    /// `Group = 5`, `Consensus = 6`, `Filter = 7`. Used to validate that
    /// `start_from <= stop_after` and that the chain is buildable.
    ///
    /// `Dedup = 5` shares `Group`'s rank: it is the first (and only) stage of
    /// the branch that replaces group → consensus → filter after `Sort`. The
    /// ordinal check alone would therefore accept a cross-branch pair such as
    /// `group → dedup`; `validate_stages_for` rejects those explicitly.
    #[must_use]
    pub fn ord(self) -> usize {
        match self {
            Self::Extract => 0,
            Self::Correct => 1,
            Self::AlignAndMerge => 2,
            Self::Zipper => 3,
            Self::Sort => 4,
            Self::Group => 5,
            Self::Consensus => 6,
            Self::Filter => 7,
            Self::Dedup => 5,
        }
    }

    /// `true` if this stage is on the group → consensus → filter branch, the
    /// alternative to [`RunAllStage::Dedup`] after `Sort`.
    #[must_use]
    pub fn is_consensus_branch(self) -> bool {
        matches!(self, Self::Group | Self::Consensus | Self::Filter)
    }

    /// `true` if this stage is the consensus stage. Used by the Group
    /// step-derivation exception (a consensus-start input is already
    /// MI-tagged, so no explicit Group stage is added).
    #[must_use]
    pub fn is_consensus(self) -> bool {
        matches!(self, Self::Consensus)
    }

    /// Validate that `self` (as `--start-from`) and `stop_after` form
    /// a buildable pipeline range.
    ///
    /// This is the sole ordering check for the `--start-from` /
    /// `--stop-after` pair. It rejects a pair that crosses from `dedup` to the
    /// group → consensus → filter branch or back (the two are alternatives
    /// after `sort`, and `dedup` shares `group`'s rank, so the ordinal alone
    /// would accept `group → dedup`), then enforces `self.ord() <=
    /// stop_after.ord()`, i.e. that the pipeline does not start later than it
    /// stops.
    ///
    /// # Errors
    ///
    /// Returns `Err` for a cross-branch pair, or if `self.ord() >
    /// stop_after.ord()`.
    pub fn validate_with(self, stop_after: Self) -> Result<()> {
        let crosses_branches = (stop_after == Self::Dedup && self.is_consensus_branch())
            || (self == Self::Dedup && stop_after.is_consensus_branch());
        if crosses_branches {
            bail!(
                "--start-from {self} --stop-after {stop_after} is not a valid chain: dedup is \
                 an alternative to the group → consensus → filter branch after sort, so a chain \
                 ends at either dedup or that branch, never both. Use --start-from \
                 extract|correct|align|zipper|sort|dedup with --stop-after dedup."
            );
        }
        if self.ord() > stop_after.ord() {
            bail!(
                "--start-from {self} comes after --stop-after {stop_after}; \
                 stop-after must be at or after start-from in the pipeline order \
                 (extract < correct < align < zipper < sort < group < consensus < filter, \
                 or sort < dedup)"
            );
        }
        Ok(())
    }
}

impl std::fmt::Display for RunAllStage {
    /// Lower-case the variant name so error messages match the CLI
    /// flag values the user typed (`--start-from sort`, not
    /// `--start-from Sort`).
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let name = match self {
            Self::Extract => "extract",
            Self::Correct => "correct",
            Self::AlignAndMerge => "align",
            Self::Zipper => "zipper",
            Self::Sort => "sort",
            Self::Group => "group",
            Self::Consensus => "consensus",
            Self::Filter => "filter",
            Self::Dedup => "dedup",
        };
        f.write_str(name)
    }
}

/// Validate that the `--strategy` chosen by the user is compatible
/// with the terminal consensus mode derived from `--stop-after`.
///
/// `Duplex` requires `Strategy::Paired` (MIs need `/A`/`/B` suffixes);
/// `Simplex` and `Codec` require any non-paired strategy. Error
/// messages name `--stop-after` (Display, lowercase) so the user
/// sees the flag they typed.
///
/// Free function so the error-message Display formatting is unit-testable
/// without constructing a full `RunAll`.
fn validate_strategy_for_mode(mode: RunAllMode, strategy: Strategy) -> Result<()> {
    match (mode, strategy) {
        (RunAllMode::Duplex, Strategy::Paired) => Ok(()),
        (RunAllMode::Duplex, _) => {
            bail!("--consensus duplex requires --strategy paired (so MIs carry /A and /B suffixes)")
        }
        (RunAllMode::Simplex | RunAllMode::Codec, Strategy::Paired) => {
            bail!("--consensus {mode} requires a non-paired strategy (identity/edit/adjacency)")
        }
        _ => Ok(()),
    }
}

/// Validate the `--start-from` / `--stop-after` pair against the
/// structural (linear-ordering) rules. Delegates to
/// [`RunAllStage::validate_with`]; consensus is no longer terminal-only
/// (it fuses into `consensus → filter`), so only the ordinal order is
/// enforced.
///
/// Historically this function also enforced "not yet implemented"
/// gates while #33 tasks 4-9 incrementally wired each combination;
/// those gates are all lifted now. The function is kept as the
/// runall-side entry point so future validation rules (e.g.
/// strategy/stage compatibility beyond what `validate_with`
/// expresses) have a clear home.
///
/// `RunAll::validate_stages` is the thin wrapper that calls this.
fn validate_stages_for(start_from: RunAllStage, stop_after: RunAllStage) -> Result<()> {
    // Rejects a pair crossing from dedup to the group → consensus → filter
    // branch, and a backwards pair.
    start_from.validate_with(stop_after)?;
    // `--stop-after align-and-merge` would mean "stop after the
    // alignment but before zipper-merge". The design dropped that
    // stop point because raw aligner output without the zipper-merge
    // loses every original tag (RX, QX, RG, etc.) and isn't useful.
    // Earliest stop point reachable from `--start-from align-and-merge`
    // is `--stop-after zipper`. `validate_with`'s linear-order check
    // would have let this combo through (ord 0 → ord 0 is structurally
    // valid as a self-pair), so we reject it explicitly here.
    if stop_after == RunAllStage::AlignAndMerge {
        bail!(
            "--stop-after align is not supported; raw aligner output \
             without zipper-merge loses every original tag (RX, QX, RG, ...). \
             Use `--stop-after zipper` for merged-but-unsorted output."
        );
    }
    Ok(())
}

/// The `--sort::order` a `runall` command line gave, `None` when it was left at
/// its default ([`MultiSortOptions`](crate::commands::sort::MultiSortOptions)'
/// `order` then holds the default, which the help shows).
///
/// The sort options are shared with standalone `fgumi sort` through one
/// generated struct whose `order` is not an `Option`, so this reads where the
/// value came from instead: a flattened group with no arguments of its own,
/// which clap hands the same matches as the sort options, so any clap parse of
/// `RunAll` fills it in.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SortOrderGiven(pub Option<crate::commands::sort::SortOrderArg>);

impl SortOrderGiven {
    /// The id clap gives `--sort::order` in [`crate::commands::sort::MultiSortOptions`].
    const ID: &'static str = "sort_order";
}

impl clap::FromArgMatches for SortOrderGiven {
    fn from_arg_matches(matches: &clap::ArgMatches) -> Result<Self, clap::Error> {
        let given = matches.value_source(Self::ID) == Some(clap::parser::ValueSource::CommandLine);
        let order = matches.get_one::<crate::commands::sort::SortOrderArg>(Self::ID);
        Ok(Self(order.copied().filter(|_| given)))
    }

    fn update_from_arg_matches(&mut self, matches: &clap::ArgMatches) -> Result<(), clap::Error> {
        let given = Self::from_arg_matches(matches)?;
        if given.0.is_some() {
            *self = given;
        }
        Ok(())
    }
}

impl clap::Args for SortOrderGiven {
    fn augment_args(cmd: clap::Command) -> clap::Command {
        cmd
    }

    fn augment_args_for_update(cmd: clap::Command) -> clap::Command {
        cmd
    }
}

/// The `--group::realign-window` a `runall` command line gave, `None` when it
/// was left at its default, read the same way as [`SortOrderGiven`]: the group
/// options are shared with standalone `fgumi group`, whose `--realign-window` is
/// a plain `bool`, so an explicit `false` is told apart from omission by where
/// clap's value came from. `--realign` turns an omitted flag on and rejects an
/// explicit `false`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RealignWindowGiven(pub Option<bool>);

impl RealignWindowGiven {
    /// The id clap gives `--group::realign-window` in
    /// [`crate::commands::group::MultiGroupOptions`].
    const ID: &'static str = "group_realign_window";
}

impl clap::FromArgMatches for RealignWindowGiven {
    fn from_arg_matches(matches: &clap::ArgMatches) -> Result<Self, clap::Error> {
        let given = matches.value_source(Self::ID) == Some(clap::parser::ValueSource::CommandLine);
        let value = matches.get_one::<bool>(Self::ID);
        Ok(Self(value.copied().filter(|_| given)))
    }

    fn update_from_arg_matches(&mut self, matches: &clap::ArgMatches) -> Result<(), clap::Error> {
        let given = Self::from_arg_matches(matches)?;
        if given.0.is_some() {
            *self = given;
        }
        Ok(())
    }
}

impl clap::Args for RealignWindowGiven {
    fn augment_args(cmd: clap::Command) -> clap::Command {
        cmd
    }

    fn augment_args_for_update(cmd: clap::Command) -> clap::Command {
        cmd
    }
}

/// The warning for a `--sort::order` that `stages`' sorts override, or `None`
/// when every sort in the chain runs in `order`, or when the user did not pass
/// `--sort::order` (`explicit` false: runall chooses every sort's order itself,
/// so its default is not the user's to be told about). The raw-read sort (any
/// `Sort` before `Realign`, or the only one without it) is template-coordinate;
/// the trailing sort after `Realign` is coordinate. With `side_coordinate`
/// (`--group::output-order coordinate`) the warning adds that the side output
/// is sorted by coordinate.
fn sort_order_override_warning(
    stages: &[crate::pipeline::chains::Stage],
    order: crate::commands::sort::SortOrderArg,
    explicit: bool,
    side_coordinate: bool,
) -> Option<String> {
    use crate::commands::sort::SortOrderArg;
    use crate::pipeline::chains::Stage;
    if !explicit {
        return None;
    }
    let realign_at = stages.iter().position(|s| *s == Stage::Realign);
    let raw_sort = stages
        .iter()
        .enumerate()
        .any(|(i, s)| *s == Stage::Sort && realign_at.is_none_or(|r| i < r));
    let trailing_sort = realign_at.is_some_and(|r| stages[r..].contains(&Stage::Sort));
    if !raw_sort && !trailing_sort {
        // Only the side sort reads the options: it sorts by coordinate.
        return (side_coordinate && order != SortOrderArg::Coordinate).then(|| {
            format!(
                "--sort::order {order:?} applies to no sort in this chain; the --group::output \
                 side output is sorted by coordinate (--group::output-order coordinate)"
            )
        });
    }
    let raw_ok = !raw_sort || order == SortOrderArg::TemplateCoordinate;
    let trailing_ok = !trailing_sort || order == SortOrderArg::Coordinate;
    if raw_ok && trailing_ok {
        return None;
    }
    let side = if side_coordinate {
        "; the --group::output side output is sorted by coordinate \
         (--group::output-order coordinate)"
    } else {
        ""
    };
    Some(match (raw_sort, trailing_sort) {
        (true, true) => format!(
            "--sort::order {order:?} is ignored; runall sorts the raw reads in \
             template-coordinate order and, with --realign, the re-aligned consensus reads by \
             coordinate{side}"
        ),
        (false, true) => format!(
            "--sort::order {order:?} is ignored; with --realign runall sorts the re-aligned \
             consensus reads by coordinate{side}"
        ),
        _ => format!(
            "--sort::order {order:?} is ignored; runall forces template-coordinate sort order \
             for its sort step{side}"
        ),
    })
}

/// The longest sequence of the FASTA `reference`, from its `.dict` (`@SQ`
/// `LN:` fields) or, without one, its `.fai` (the second column); `None` when
/// it has neither.
///
/// # Errors
///
/// When the `.dict` or `.fai` cannot be read, or a length does not parse.
fn longest_reference_length(reference: &std::path::Path) -> Result<Option<usize>> {
    use anyhow::Context;
    let parse = |len: &str, file: &std::path::Path| {
        len.trim()
            .parse::<usize>()
            .with_context(|| format!("invalid sequence length {len:?} in {}", file.display()))
    };
    if let Some(dict) = crate::reference::find_dict_path(reference) {
        let text = std::fs::read_to_string(&dict)
            .with_context(|| format!("failed to read {}", dict.display()))?;
        let mut longest = None;
        for line in text.lines().filter(|l| l.starts_with("@SQ\t")) {
            for field in line.split('\t') {
                if let Some(len) = field.strip_prefix("LN:") {
                    longest = longest.max(Some(parse(len, &dict)?));
                }
            }
        }
        return Ok(longest);
    }
    let mut fai = reference.as_os_str().to_owned();
    fai.push(".fai");
    let fai = PathBuf::from(fai);
    if !fai.is_file() {
        return Ok(None);
    }
    let text = std::fs::read_to_string(&fai)
        .with_context(|| format!("failed to read {}", fai.display()))?;
    let mut longest = None;
    for line in text.lines().filter(|l| !l.is_empty()) {
        let len = line.split('\t').nth(1).unwrap_or_default();
        longest = longest.max(Some(parse(len, &fai)?));
    }
    Ok(longest)
}

/// Derive the ordered [`Stage`](crate::pipeline::chains::Stage) list for a
/// given `(start_from, stop_after)` pair.
///
/// Free function so the stage-derivation logic is unit-testable without
/// constructing a full `RunAll` instance — same pattern as
/// [`validate_stages_for`]. `RunAll::derive_stages` is the thin wrapper
/// that reads `self` and calls this.
///
/// # Stage derivation rules
///
/// 1. **Correct**: included when `start_from == Correct`.
///    When `stop_after > Correct`, the chain always chains through AAM
///    (`Correct → Align` is the only supported downstream path; a corrected
///    unmapped BAM must be aligned before it can be sorted or grouped).
///
/// 2. **Align**: included when `start_from <= AlignAndMerge` AND
///    `stop_after >= Zipper`. `Stage::Align` encapsulates both the aligner
///    subprocess AND the zipper-merge; there is no separate
///    `--stop-after align` stop point (the validator rejects it).
///    Included when:
///    - `start_from == AlignAndMerge` (explicit AAM start), OR
///    - `start_from == Correct` and `stop_after > Correct` (correct feeds
///      into AAM as the mandatory next step).
///
/// 3. **Zipper**: included when `start_from == Zipper` (standalone zipper
///    start). Mutually exclusive with `Stage::Align` — both produce a merged
///    BAM from different source shapes.
///
/// 4. **Sort**: included when `start_from <= Sort` OR when `Align` /
///    `Zipper` is in the chain AND `stop_after >= Sort`.
///    **Sort-forcing rule**: `Stage::Align` and `Stage::Zipper` both emit
///    queryname-sorted output. Downstream `Stage::Group` requires
///    template-coordinate order — Sort is therefore mandatory between any
///    Align/Zipper stage and Group, even when `--start-from` is not `sort`.
///
/// 5. **Group**: included when `stop_after >= Group` AND `start_from` is NOT
///    a consensus stage. **Consensus-self-pair exception**: when
///    `start_from.is_consensus()`, the input BAM is already MI-tagged. The
///    standalone consensus chain builders handle MI-tag grouping internally
///    via `GroupByMi` — adding an explicit `Stage::Group` here would
///    double-group an already-grouped input. For all other start stages
///    (correct, align, zipper, sort, group), the Group step is required to
///    produce MI-tagged output before the consensus caller sees it.
///
/// 6. **Simplex / Duplex / Codec**: one of the three is appended when
///    `stop_after` names that consensus stage (terminal, mutually exclusive).
///
/// 7. **Dedup**: appended (as the terminal stage) when `stop_after == Dedup`,
///    in place of rules 5–6. The sort-forcing rule of rule 4 applies to it as
///    to Group, since dedup also needs template-coordinate order.
///
/// # Errors
///
/// Returns `Err` for any `(start, stop)` pair that `validate_stages` would
/// reject (should not be reached if `validate_stages` was called first), or
/// if the Stage derivation reaches a branch that is a programming error (e.g.
/// a non-consensus `stop` that makes it through all prior early-returns).
///
/// `RunAll::derive_stages` is the thin wrapper that calls this.
fn derive_stages_for(
    start_from: RunAllStage,
    stop_after: RunAllStage,
    extract_wants_correct: bool,
    consensus_mode: Option<RunAllMode>,
) -> Result<Vec<crate::pipeline::chains::Stage>> {
    use crate::pipeline::chains::Stage;

    // `validate_stages` must have been called before this; the assert
    // catches misuse in tests or future refactors.
    debug_assert!(
        validate_stages_for(start_from, stop_after).is_ok(),
        "derive_stages_for called with invalid (start={start_from}, stop={stop_after}); \
         validate_stages must run first"
    );

    let mut stages: Vec<Stage> = Vec::with_capacity(7);

    // ── Step 0: Extract ──────────────────────────────────────────────────
    // Included when the chain starts at Extract.
    if start_from == RunAllStage::Extract {
        stages.push(Stage::Extract);
        // extract → extract: extract-only chain (FASTQ → unmapped BAM).
        // The terminal Extract stage serialises and writes the unmapped
        // BAM directly; there are no downstream stages.
        if stop_after == RunAllStage::Extract {
            return Ok(stages);
        }
    }

    // Spec §6: an extract-start that stops at correct without a UMI source has
    // no buildable chain (Correct would be skipped, and the ordinal fall-through
    // would misreport "--consensus required"). Return the actionable error here
    // so the pure fn is total over every (start, stop, wants_correct, mode).
    if start_from == RunAllStage::Extract
        && stop_after == RunAllStage::Correct
        && !extract_wants_correct
    {
        bail!(
            "--start-from extract --stop-after correct requires \
             --correct::umi-files or --correct::umis"
        );
    }

    // ── Filter self-pair ─────────────────────────────────────────────────
    // `--start-from filter --stop-after filter`: input is a consensus BAM;
    // run only the (terminal) filter stage. No group/consensus steps apply
    // (the standalone filter chain handles its own queryname grouping when
    // `--filter::filter-by-template` is set), so short-circuit here. The
    // validator guarantees `start_from == Filter` implies
    // `stop_after == Filter` (filter is the last stage in the linear order).
    if start_from == RunAllStage::Filter {
        stages.push(Stage::Filter);
        return Ok(stages);
    }

    // ── Step 1: Correct ──────────────────────────────────────────────────
    // Included when the chain starts at Correct. Also included when the
    // chain starts at Extract AND the user supplied --correct::umi-files
    // or --correct::umis (the extract_wants_correct flag).
    // For a Correct self-pair there are no downstream stages; return early.
    if start_from == RunAllStage::Correct
        || (start_from == RunAllStage::Extract && extract_wants_correct)
    {
        stages.push(Stage::Correct);
        if stop_after == RunAllStage::Correct {
            return Ok(stages);
        }
        // `Correct → stop > Correct` always chains through AAM.
        // Any stop beyond Correct (Zipper, Sort, Group, consensus)
        // requires align-and-merge — a corrected unmapped BAM cannot
        // be fed directly to Sort (no query-coordinate BAM).
    }

    // ── Step 2: Align (AAM = align + zipper-merge, fused) ────────────────
    // `Stage::Align` covers both the aligner subprocess and the
    // zipper-merge; there is no separate `--stop-after align` stop point.
    // Included when:
    //   (a) start_from == AlignAndMerge (explicit AAM start), OR
    //   (b) start_from == Correct and stop_after > Correct (correct feeds
    //       into AAM — see Step 1 above).
    //   (c) start_from == Extract and stop_after > Correct (extract feeds
    //       into Align, possibly through Correct first).
    let includes_align = start_from == RunAllStage::AlignAndMerge
        || (start_from == RunAllStage::Correct && stop_after != RunAllStage::Correct)
        || (start_from == RunAllStage::Extract && stop_after.ord() > RunAllStage::Correct.ord());
    if includes_align {
        stages.push(Stage::Align);
        // `--stop-after zipper` stops after the AAM step (which includes
        // the zipper-merge internally). Return early.
        if stop_after == RunAllStage::Zipper {
            return Ok(stages);
        }
    }

    // ── Step 3: Zipper (standalone zipper start) ─────────────────────────
    // Mutually exclusive with `Stage::Align`. Included only when
    // `start_from == Zipper` (the user supplies separate mapped + unmapped
    // BAMs and the zipper-merge runs as the first step).
    let includes_zipper = start_from == RunAllStage::Zipper;
    if includes_zipper {
        stages.push(Stage::Zipper);
        if stop_after == RunAllStage::Zipper {
            return Ok(stages);
        }
    }

    // ── Step 4: Sort ──────────────────────────────────────────────────────
    // Sort-forcing rule: Sort is ALWAYS included when Align or Zipper
    // precede anything past Sort, because both produce queryname-sorted
    // output and downstream Group requires template-coordinate order.
    // Sort is also included when start_from == Sort (explicit sort start).
    let sort_forced =
        (includes_align || includes_zipper) && stop_after.ord() >= RunAllStage::Sort.ord();
    let sort_explicit = start_from == RunAllStage::Sort;
    if sort_forced || sort_explicit {
        stages.push(Stage::Sort);
    }
    if stop_after == RunAllStage::Sort {
        return Ok(stages);
    }

    // ── Step 5 (dedup branch): Dedup (terminal) ──────────────────────────
    // Dedup replaces the group → consensus → filter branch. Its input is the
    // template-coordinate-sorted BAM `sort` produces (in memory when the chain
    // includes the sort above, or the `--start-from dedup` input itself).
    if stop_after == RunAllStage::Dedup {
        stages.push(Stage::Dedup);
        return Ok(stages);
    }

    // ── Step 5: Group ─────────────────────────────────────────────────────
    // Included when stop_after >= Group AND start_from is NOT a consensus
    // stage. The consensus-self-pair exception: when start_from is already
    // a consensus stage (Simplex/Duplex/Codec), the input BAM is already
    // MI-tagged. The standalone consensus chain builder (build_simplex_chain
    // / build_duplex_chain / build_codec_chain) handles MI-tag grouping
    // internally via GroupByMi — it does NOT run GroupByPosition /
    // ProcessGroups / MiAssign. Adding an explicit Group stage here would
    // double-group an already-grouped input.
    //
    // For `--start-from group --stop-after {consensus}` or any upstream
    // start (sort, align, zipper, correct), Group IS required because the
    // input is not yet MI-tagged.
    let includes_group = !start_from.is_consensus()
        && (start_from == RunAllStage::Group || stop_after.ord() >= RunAllStage::Group.ord());
    if includes_group {
        stages.push(Stage::Group);
    }
    if stop_after == RunAllStage::Group {
        return Ok(stages);
    }

    // ── Step 6: Consensus ────────────────────────────────────────────────
    // Reached when stop_after is Consensus or Filter (all earlier stops
    // have returned, and the filter self-pair short-circuited above). The
    // chain stage is chosen by the `--consensus` algorithm. When
    // stop_after == Filter, consensus runs first, then Filter is appended
    // below (consensus → filter chain).
    debug_assert!(
        matches!(stop_after, RunAllStage::Consensus | RunAllStage::Filter),
        "derive_stages_for reached the consensus branch with unexpected \
         stop stage {stop_after}; validate_stages must run first"
    );
    let mode = consensus_mode.ok_or_else(|| {
        anyhow::anyhow!(
            "--consensus <simplex|duplex|codec> is required when --stop-after \
             reaches the consensus stage"
        )
    })?;
    match mode {
        RunAllMode::Simplex => stages.push(Stage::Simplex),
        RunAllMode::Duplex => stages.push(Stage::Duplex),
        RunAllMode::Codec => stages.push(Stage::Codec),
    }

    // ── Step 7: Filter (terminal) ────────────────────────────────────────
    // Appended after the consensus caller when `--stop-after filter` chains
    // consensus → filter. Filter is the last stage in the linear order, so
    // no stage follows it.
    if stop_after == RunAllStage::Filter {
        stages.push(Stage::Filter);
    }

    Ok(stages)
}

/// The warning for `--<mode>::rescue-half-mapped` in a run that goes on to align the consensus
/// reads: the aligner then reads pairs and unpaired reads from one interleaved input, in which it
/// can split a pair.
///
/// `fgumi realign` needs the window that `--realign` makes the group stage record, so the advice to
/// use it instead has to say how to get that window without `--realign`.
#[cfg(feature = "consensus")]
fn rescue_before_realign_warning(
    stages: &[crate::pipeline::chains::Stage],
    mode: &str,
) -> Option<String> {
    use crate::pipeline::chains::Stage;
    stages.contains(&Stage::Realign).then(|| {
        let (instead, window) = if stages.contains(&Stage::Group) {
            ("Replace --realign and its options with --group::realign-window", "")
        } else {
            (
                "Drop --realign and its options",
                "; this needs an input grouped with `fgumi group --realign-window`",
            )
        };
        format!(
            "--{mode}::rescue-half-mapped writes both pairs and unpaired consensus reads, and \
             --realign aligns them together, which can make the aligner split a pair into two \
             unpaired reads. {instead}, and align the pairs and the unpaired reads separately \
             with `fgumi realign`{window}"
        )
    })
}

/// The warning for `--consensus` on a dedup chain, which has no consensus stage:
/// dedup's grouping is set by `--dedup::*` (strategy, edits, …), not by
/// `--consensus` or `--group::*`.
fn dedup_ignores_consensus_warning(consensus: Option<RunAllMode>) -> Option<String> {
    consensus.map(|mode| {
        format!(
            "--consensus {mode} has no effect with --stop-after dedup, which calls no \
             consensus; dedup is configured by --dedup::* (e.g. --dedup::strategy), not by \
             --consensus or --group::*"
        )
    })
}

/// The warning for `--group::strategy` on a dedup chain, which runs no group
/// stage. `--group::strategy` is the one `--group::*` option a group stage
/// requires, so its presence is how a user configuring grouping through
/// `--group::*` is recognized.
fn dedup_ignores_group_warning(group_strategy: Option<Strategy>) -> Option<String> {
    group_strategy.map(|_| {
        "--group::strategy has no effect with --stop-after dedup, which runs no group stage; \
         set dedup's grouping with --dedup::* (e.g. --dedup::strategy), since --group::* \
         options do not configure it"
            .to_string()
    })
}

/// Fused runall command. Stages are selected by `--start-from` and
/// `--stop-after`; the accepted starts are
/// `{Extract, Correct, AlignAndMerge, Zipper, Sort, Group, Consensus,
/// Filter, Dedup}` (the consensus algorithm is chosen by `--consensus`, not by a
/// per-algorithm start value — `simplex`/`duplex`/`codec` are NOT accepted
/// start values) and the accepted stops are
/// `{Extract, Correct, Zipper, Sort, Group, Consensus, Filter, Dedup}`
/// (no `--stop-after align` — raw aligner output without zipper-merge
/// would lose every original tag). `Dedup` is an alternative terminal branch
/// after `Sort`, never combined with group/consensus/filter.
#[derive(Debug, Parser)]
#[command(
    name = "runall",
    about = "\x1b[38;5;166m[UTILITIES]\x1b[0m      \x1b[36mFused multi-stage pipeline (correct + align + zipper + sort + group + consensus or dedup, intermediates only on request)\x1b[0m",
    long_about = "\
Fuses extract, UMI correction, alignment + zipper-merge, sort, and either group \
and consensus calling (optionally followed by filter) or UMI-aware duplicate \
marking (dedup) into a single in-memory pipeline. Select the slice to run with \
`--start-from` and `--stop-after` (both required); the stages run in the fixed \
order extract < correct < align < zipper < sort < group < consensus < filter, \
or extract < correct < align < zipper < sort < dedup: dedup is an alternative \
to the group → consensus → filter branch, and a chain ends at one or the other, \
never both. Records flow directly between stages in \
memory, so the intermediate BAMs a sequential run would write are not written \
unless requested (see \"Intermediate Output Options\"). The \
record stream matches running the equivalent standalone commands in turn, as do \
the `@HD` `SO`/`GO`/`SS` fields, the `@SQ` dictionary, and the `@RG` records. The \
output is NOT byte-for-byte identical: the fused chain writes a single `@PG` \
record while the staged run writes one `@PG` per command, and `@HD` `VN` and \
`@CO` are not compared.

`--start-from` declares the state of the input and selects the upstream work:

* `extract` reads FASTQ via `--extract::inputs` / `--extract::read-structures` \
  (no `--input`).
* `correct` reads an unmapped BAM via `--input` and corrects UMIs against \
  `--correct::umis` / `--correct::umi-files`.
* `align` reads an unmapped BAM via `--input`, runs the aligner subprocess \
  (`--aligner::preset` or `--aligner::command`) against `--ref`, and \
  zipper-merges the result.
* `zipper` reads a queryname-sorted mapped BAM via `--input` plus the matching \
  unmapped BAM via `--unmapped` and the reference (`--ref` + `.dict`).
* `sort` reads a raw unsorted aligned BAM via `--input`, repeated to sort \
  several files together.
* `group` reads a template-coordinate-sorted BAM via `--input`.
* `consensus` reads a grouped (MI-tagged) BAM via `--input`.
* `filter` reads a consensus BAM via `--input`.
* `dedup` reads a template-coordinate-sorted BAM via `--input`.

`--group::output <PATH>` also writes the grouped BAM at the group boundary, \
the file `--stop-after group` would write, while the reads stream on to \
consensus (see \"Intermediate Output Options\"). With \
`--group::output-order coordinate` that file is sorted by coordinate (and \
indexed with `--group::write-index`) by a second sort that runs alongside \
the rest of the chain.

`--consensus::output <PATH>` also writes the unfiltered consensus BAM at the \
consensus boundary, the file `--stop-after consensus` would write, while the \
reads stream on to filter or `--realign`.

`--explain` prints the standalone commands equivalent to the run, as a shell \
script on stdout, and exits without running anything: one command per stage, \
each reading the file the previous one wrote, so the script writes every \
intermediate BAM the fused run skips.

`--stop-after dedup` produces the same BAM as `fgumi dedup` (tunable via \
`--dedup::*`), and from any start before it (`extract`, `correct`, `align`, \
`zipper`, `sort`) the sorted reads stream straight into dedup; the sorted BAM \
is not written (no flag writes it).

The consensus algorithm is chosen by `--consensus {simplex,duplex,codec}`, not \
by a stage name; `--stop-after consensus` produces the same BAM as the matching \
`fgumi {simplex,duplex,codec}` command. `--stop-after filter` fuses a \
post-consensus `fgumi filter` pass (tunable via `--filter::*`) into the same \
pipeline; the consensus BAM is not written unless `--consensus::output` asks \
for it. Tune any stage with its \
prefixed flags: `--sort::max-memory`, `--group::strategy`, `--duplex::min-reads`, \
`--dedup::remove-duplicates`, and so on.

`--stop-after align` is not allowed: raw aligner output before the zipper-merge \
has lost every original tag, so the earliest stop after `--start-from align` is \
`zipper`. The validator checks the requested stage range but cannot verify that \
the on-disk input actually matches `--start-from` — make sure it does.

A subprocess aligner runs in its own process group. On Linux and macOS, \
Ctrl-C, SIGTERM or SIGHUP sent to fgumi stops the run, terminates the \
aligner's group and removes temporary files before fgumi exits by that signal \
(see `fgumi --help`)."
)]
#[allow(clippy::struct_excessive_bools)] // CLI flags: each bool is a distinct user-facing option
pub struct RunAll {
    /// The arguments this command line gave, as typed, for `--explain`. It must
    /// be the first field: clap fills fields in order, and the option structs
    /// below take their values out of the parsed matches (as `sort_order_given`
    /// documents), so a later capture would see them gone.
    #[command(flatten)]
    pub given: GivenArgs,

    /// Input BAM/SAM file. Optional because runall's input contract is
    /// stage-dependent, unlike the standard single-required-BAM commands
    /// that flatten `BamIoOptions`: `--start-from extract` reads FASTQ
    /// from `--extract::inputs` (no `--input`); `--start-from zipper`
    /// pairs `--input` (mapped) with `--unmapped`; the BAM-source start
    /// stages (`correct`/`align`/`sort`/`group`/consensus) require
    /// `--input`. Presence is validated per start-stage in
    /// `RunAll::derive_source_spec`.
    ///
    /// With `--start-from sort`, repeat `--input` to sort several files
    /// together, as `fgumi sort` does. Every other start stage reads one.
    #[arg(short = 'i', long = "input", action = clap::ArgAction::Append, num_args = 1)]
    pub input: Vec<PathBuf>,

    /// Output BAM file.
    #[arg(short = 'o', long = "output")]
    pub output: PathBuf,

    /// Wrap the input in a userspace async prefetch reader: a background
    /// thread reads ahead so disk I/O overlaps decompression/compute.
    /// Defaults to off.
    #[arg(long = "async-reader", default_value_t = false, hide = true)]
    pub async_reader: bool,

    /// Optional output for rejected reads.
    #[command(flatten)]
    pub rejects_opts: RejectsOptions,

    /// Optional output for statistics.
    #[command(flatten)]
    pub stats_opts: StatsOptions,

    /// Read group and read name prefix options.
    #[command(flatten)]
    pub read_group: ReadGroupOptions,

    /// Threading options.
    #[command(flatten)]
    pub threading: ThreadingOptions,

    /// Compression options for output BAM.
    #[command(flatten)]
    pub compression: CompressionOptions,

    /// Scheduler and pipeline statistics options.
    #[command(flatten)]
    pub scheduler_opts: SchedulerOptions,

    /// Queue memory options.
    #[command(flatten)]
    pub queue_memory: QueueMemoryOptions,

    /// Methylation chemistry (requires --ref). Drives methylation-aware
    /// consensus calling. On a chain that includes align, the bwa-mem3 presets
    /// also align conversion-aware, against a `bwa-mem3 index --meth` index:
    /// `bwa-mem3 mem --meth` for `em-seq` and `bwa-mem3 mem --meth=taps` for
    /// `taps` (the `bwa` preset aligns `taps` plain and rejects `em-seq`).
    #[arg(long = "methylation-mode", value_enum)]
    pub methylation_mode: Option<crate::commands::common::MethylationModeArg>,

    /// Path to the reference FASTA file. Required when `--methylation-mode`
    /// is set (consensus stages), when `--start-from zipper` is used (zipper
    /// requires the FASTA + `.dict` to build the output BAM header from the
    /// reference dictionary), and whenever the derived stage chain includes
    /// `Stage::Align` (the aligner reference) — not only `--start-from
    /// align`, but also fused runs that reach align from an upstream start
    /// (e.g. `--start-from extract`/`--start-from correct` with a
    /// `--stop-after` past zipper). For those align-bearing upstream starts
    /// the reference is consumed by the align stage and is accepted without
    /// `--methylation-mode`.
    #[arg(long = "ref")]
    pub reference: Option<PathBuf>,

    // ───────── extract-side options (used only when --start-from=extract) ─────────
    /// Per-stage extract tuning, exposed as `--extract::inputs`,
    /// `--extract::read-structures`, `--extract::sample`,
    /// `--extract::library`, etc. via the `MultiExtractRunallOptions`
    /// companion struct (generated by `#[multi_options]` on
    /// `ExtractRunallOptions` in `commands::extract`).
    /// Ignored when `--start-from` is not `extract`.
    #[command(flatten)]
    pub extract_opts: crate::commands::extract::MultiExtractRunallOptions,

    // ───────── correct-side options (used only when --start-from <= correct) ─────────
    /// Per-stage UMI-correction tuning, exposed as `--correct::umis`,
    /// `--correct::umi-files`, `--correct::max-mismatches`,
    /// `--correct::min-distance`, `--correct::revcomp`, etc. via the
    /// `MultiCorrectOptions` companion struct (generated by
    /// `#[multi_options]` on `CorrectOptions` in `commands::correct`).
    /// `--correct::min-distance` is required when `--start-from
    /// correct` is selected (no default); at least one of
    /// `--correct::umis` / `--correct::umi-files` is required.
    /// Ignored when `--start-from` is not `correct`.
    #[command(flatten)]
    pub correct_opts: crate::commands::correct::MultiCorrectOptions,

    // ───────── aligner-side options (used whenever the chain includes Stage::Align) ─────────
    /// Per-stage aligner tuning, exposed as `--aligner::preset`,
    /// `--aligner::command`, `--aligner::threads`, `--aligner::chunk-size`
    /// via the `MultiAlignerOptions` companion struct (generated by
    /// `#[multi_options]` on `AlignerOptions` in `crate::aligner`).
    /// Used whenever the derived stage chain includes `Stage::Align` — not
    /// only on `--start-from=align`, but also on fused runs that reach align
    /// from an upstream start (e.g. `--start-from extract` or
    /// `--start-from correct` with a `--stop-after` past zipper). Ignored
    /// only when the chain has no align stage.
    #[command(flatten)]
    pub aligner_opts: crate::aligner::MultiAlignerOptions,

    /// Override path for the aligner binary (preset mode only). When
    /// unset, the preset's binary (`bwa-mem3` / `bwa`) is found via
    /// `which::which()` on `PATH`. Rejected with a clear error if
    /// `--aligner::command` is used (command mode owns its own
    /// binary). Used whenever the chain includes `Stage::Align` (see
    /// `--aligner::*` above); ignored only when the chain has no align stage.
    ///
    /// Note: this flag is at the runall top level (`--aligner-bin`),
    /// NOT inside the `--aligner::*` family. The `--aligner::*` flags
    /// are mode-orthogonal tuning knobs (chunk-size, threads); the
    /// binary identity is mode-shaped — command mode owns it inside
    /// `--aligner::command "..."`, preset mode owns it here. Putting
    /// the override in the `--aligner::*` family would suggest a
    /// non-existent `--aligner::bin` symmetry.
    #[arg(long = "aligner-bin")]
    pub aligner_bin: Option<PathBuf>,

    // ───────── zipper-side options (zipper start, and the fused align merge) ─────────
    /// Path to the unmapped BAM (required when `--start-from zipper`).
    /// The standalone `fgumi zipper` reads this via `-u`/`--unmapped`;
    /// runall surfaces it as a top-level flag because the
    /// `BamIoOptions`-shared `--input` already names the mapped BAM.
    /// Ignored when `--start-from` is not `zipper`.
    #[arg(long = "unmapped")]
    pub unmapped: Option<PathBuf>,

    /// Per-stage zipper tuning, exposed as `--zipper::tags-to-remove`,
    /// `--zipper::exclude-missing-reads`, `--zipper::skip-tc-tags`, etc. via the
    /// `MultiZipperOptions` companion struct (generated by
    /// `#[multi_options]` on `ZipperOptions` in `commands::zipper`).
    /// With `--start-from zipper` they configure the zipper stage; on any
    /// chain that aligns (`--start-from extract`, `correct` or `align`), the
    /// merge rules (`tags-to-*`, `skip-tc-tags`, `keep-aligner-qc-fail`)
    /// configure the fused align-and-merge. Ignored on any other chain.
    #[command(flatten)]
    pub zipper_opts: crate::commands::zipper::MultiZipperOptions,

    // ───────── group-side options ─────────
    /// The `--group::realign-window` given on the command line, or `None` when
    /// it was left at its default (see [`RealignWindowGiven`]). Like
    /// `sort_order_given`, it must come before `group_opts`, which takes the
    /// value out of the parsed matches.
    #[command(flatten)]
    pub realign_window_given: RealignWindowGiven,

    /// Per-stage group tuning, exposed as `--group::strategy`,
    /// `--group::edits`, `--group::min-map-q`, etc. via the
    /// `MultiGroupOptions` companion struct (generated by
    /// `#[multi_options]` on `GroupOptions` in `commands::group`).
    /// `--group::strategy` is required when `--start-from {sort,group}`
    /// is selected (no default).
    #[command(flatten)]
    pub group_opts: crate::commands::group::MultiGroupOptions,

    // ───────── codec-specific options (used only when --consensus=codec) ─────────
    /// Per-stage codec tuning, exposed as `--codec::min-duplex-length`,
    /// `--codec::single-strand-qual`, `--codec::outer-bases-qual`,
    /// `--codec::outer-bases-length`, `--codec::max-duplex-disagreements`,
    /// `--codec::max-duplex-disagreement-rate`. Ignored when `--consensus`
    /// is not `codec`.
    ///
    /// `--codec::allow-unmapped` is NOT exposed: PR A implemented spec
    /// §12.2 option (b) (`CodecOptions` carries a skipped, always-disabled
    /// `AllowUnmappedOptions`), so every runall codec stage runs with
    /// `allow_unmapped: false` — a known, deferred capability gap versus
    /// the standalone `fgumi codec` command.
    #[cfg(feature = "consensus")]
    #[command(flatten)]
    pub codec_opts: crate::commands::codec::MultiCodecOptions,

    // ───────── simplex-specific options (used only with --consensus simplex) ─────────
    /// Per-stage simplex tuning, exposed as `--simplex::error-rate-pre-umi`,
    /// `--simplex::min-reads`, `--simplex::max-reads`,
    /// `--simplex::min-input-base-quality`, etc. via the
    /// `MultiSimplexOptions` companion struct (generated by
    /// `#[multi_options]` on `SimplexOptions` in `commands::simplex`).
    /// `--simplex::min-reads` is required when `--consensus simplex` is
    /// selected (no default). Ignored unless the chain reaches the
    /// consensus stage with `--consensus simplex`.
    ///
    /// `--simplex::allow-unmapped` is NOT exposed: PR A implemented spec
    /// §12.2 option (b) (`SimplexOptions` carries a skipped, always-disabled
    /// `AllowUnmappedOptions`), so every runall simplex stage runs with
    /// `allow_unmapped: false` — a known, deferred capability gap versus
    /// the standalone `fgumi simplex` command.
    #[cfg(feature = "consensus")]
    #[command(flatten)]
    pub simplex_opts: crate::commands::simplex::MultiSimplexOptions,

    // ───────── duplex-specific options (used only with --consensus duplex) ─────────
    /// Per-stage duplex tuning, exposed as `--duplex::error-rate-pre-umi`,
    /// `--duplex::min-reads`, `--duplex::max-reads-per-strand`,
    /// `--duplex::consensus-call-overlapping-bases`, etc. via the
    /// `MultiDuplexOptions` companion struct. Ignored unless the chain
    /// reaches the consensus stage with `--consensus duplex`.
    ///
    /// `--duplex::allow-unmapped` is NOT exposed: PR A implemented spec
    /// §12.2 option (b) (`DuplexOptions` carries a skipped, always-disabled
    /// `AllowUnmappedOptions`), so every runall duplex stage runs with
    /// `allow_unmapped: false` — a known, deferred capability gap versus
    /// the standalone `fgumi duplex` command.
    #[cfg(feature = "consensus")]
    #[command(flatten)]
    pub duplex_opts: crate::commands::duplex::MultiDuplexOptions,

    // ───────── pipeline stage control ─────────
    /// Pipeline stage to start from: extract, correct, align, zipper, sort,
    /// group, consensus, filter, or dedup (required, case-insensitive).
    ///
    /// Declares the state of the input and selects the upstream work
    /// runall performs before the terminal `--stop-after` stage. See the
    /// command description for what each start stage reads (FASTQ for
    /// `extract`; `--input` plus, for `zipper`, `--unmapped`; a
    /// template-coordinate-sorted BAM for `group` or `dedup`; a grouped
    /// MI-tagged BAM for `consensus`; and so on).
    ///
    /// **Consensus-start chain:** `--start-from consensus` (with
    /// `--consensus {simplex,duplex,codec}`) runs the standalone consensus
    /// chain, which groups by the *existing* `MI` tag. It does NOT add a
    /// position-grouping stage — doing so would double-group an
    /// already-grouped input (see `derive_stages_for`'s
    /// consensus-self-pair exception).
    ///
    /// Case-insensitive. Must satisfy `start_from.ord() <=
    /// stop_after.ord()` (see [`RunAllStage::validate_with`]).
    #[arg(long = "start-from", value_enum, ignore_case = true)]
    pub start_from: RunAllStage,

    /// Pipeline stage to stop after: extract, correct, zipper, sort, group,
    /// consensus, filter, or dedup (required, case-insensitive).
    ///
    /// Determines the terminal stage of the chain. `--stop-after
    /// consensus` writes the consensus BAM produced by the caller chosen
    /// with `--consensus`; `--stop-after filter` fuses a post-consensus
    /// filter pass into the same pipeline; `--stop-after dedup` marks (or
    /// removes) duplicates instead of grouping and calling consensus, and
    /// cannot be combined with `--start-from group|consensus|filter`.
    ///
    /// `align` is intentionally not a valid stop: raw aligner output
    /// before the zipper-merge has lost every original tag, so the
    /// earliest stop after `--start-from align` is `zipper`. Must satisfy
    /// `start_from.ord() <= stop_after.ord()` (`RunAllStage::validate_with`);
    /// use `RunAll::stop_after_stage` to read this as a [`RunAllStage`].
    #[arg(long = "stop-after", value_enum, ignore_case = true)]
    pub stop_after: StopAfter,

    /// Consensus algorithm to run at the consensus stage: `simplex`,
    /// `duplex`, or `codec`. Required whenever the chain reaches the
    /// consensus stage (`--stop-after consensus`, or `--start-from
    /// consensus`). With `--start-from filter --realign` it names the input's
    /// consensus type: `duplex` re-aligns with the plain preset under
    /// `--methylation-mode`, and `simplex` or `codec` (single-strand input)
    /// rejects filter's methylation options, which check nothing on unaligned
    /// single-strand reads; ignored otherwise. `duplex` requires
    /// `--strategy paired`. Selects which standalone caller's output the
    /// run reproduces (`fgumi simplex` / `duplex` / `codec`).
    #[arg(long = "consensus", value_enum, ignore_case = true)]
    pub consensus_mode: Option<RunAllMode>,

    /// Print the standalone commands equivalent to this run, as a shell script
    /// on stdout, and exit without running anything.
    ///
    /// One command per stage, in order, each reading the file the previous one
    /// wrote; the raw-read align stage is printed as the pipe
    /// `fgumi fastq | <aligner> | fgumi zipper`. The intermediate files are named
    /// `<output>.<stage>.bam`, where `<output>` is `--output` without a `.bam`,
    /// `.sam` or `.cram` extension (`runall` when `--output` is stdout or
    /// `/dev/null`); `--group::output` and
    /// `--consensus::output`, when set, are used for those two files, so the
    /// script writes them too. Per-stage options are printed as typed, under
    /// their standalone names; values runall chooses (sort orders, metrics
    /// paths from `--all-metrics`, the aligner command line) are printed
    /// explicitly. Anything with no standalone form is explained in a `# NOTE:`
    /// line. The arguments are validated as for a run, but no input, reference
    /// or aligner needs to exist. Options given before `runall` (`--reference`,
    /// `--verbose`) are not echoed.
    #[arg(long = "explain", default_value_t = false)]
    pub explain: bool,

    /// The `--sort::order` given on the command line, or `None` when it was
    /// left at its default: runall chooses its sorts' orders itself and warns
    /// only about an order the user asked for. Read from runall's own parse
    /// (see [`SortOrderGiven`]), so every clap construction of `RunAll` agrees.
    /// It must come before `sort_opts`: clap fills fields in order, and
    /// `sort_opts` takes the value out of the parsed matches.
    #[command(flatten)]
    pub sort_order_given: SortOrderGiven,

    /// Per-stage sort tuning, exposed as `--sort::max-memory`,
    /// `--sort::tmp-dir`, etc. Consumed only when `--start-from sort`
    /// is selected; otherwise ignored. The full standalone option
    /// set of `fgumi sort` is mirrored here via the
    /// `#[multi_options]` macro — see `SortOptions` in
    /// `commands::sort` for the field list.
    #[command(flatten)]
    pub sort_opts: crate::commands::sort::MultiSortOptions,

    /// Per-stage filter tuning, exposed as `--filter::min-reads`,
    /// `--filter::max-read-error-rate`, `--filter::ref`, … Used when the
    /// chain reaches the filter stage (`--stop-after filter` or
    /// `--start-from filter`); otherwise ignored. The full standalone
    /// option set of `fgumi filter` is mirrored here via the
    /// `#[multi_options]` macro — see `FilterOptions` in
    /// `commands::filter` for the field list.
    #[command(flatten)]
    pub filter_opts: crate::commands::filter::MultiFilterOptions,

    /// Per-stage dedup tuning, exposed as `--dedup::strategy`,
    /// `--dedup::edits`, `--dedup::remove-duplicates`, `--dedup::metrics`, …
    /// Used when the chain reaches the dedup stage (`--stop-after dedup`);
    /// otherwise ignored. A dedup chain has no group stage, so `--group::*`
    /// options do not configure it (a `--group::strategy` there is warned
    /// about). The full standalone option set of `fgumi dedup` (all but its
    /// input/output and engine options) is mirrored here via the
    /// `#[multi_options]` macro — see `DedupOptions` in `commands::dedup` for
    /// the field list.
    #[command(flatten)]
    pub dedup_opts: crate::commands::dedup::MultiDedupOptions,

    /// Re-align the consensus reads at the end of the run, preferring each
    /// molecule's raw-read window: appends `realign` and a coordinate `sort`
    /// after the last stage. Valid only when the run ends at consensus or
    /// filter (`--stop-after consensus|filter`); with filter, filter runs
    /// first, on the unaligned consensus reads, and keeps, rejects and counts
    /// reads as it does without `--realign`. The group stage records each
    /// molecule's window (`--group::realign-window` is implied, and an explicit
    /// `--group::realign-window false` is an error); with
    /// `--start-from consensus|filter` the input reads must already carry it
    /// (`rw`). Realign uses the same `--aligner::*` selection, `--aligner-bin`
    /// and `--ref` as the align stage, and needs them even when the run does
    /// not align raw reads. Under `--methylation-mode`, duplex consensus reads
    /// are re-aligned with the plain preset (their sequence is the molecule's
    /// own), simplex ones conversion-aware (`--meth`, or `--meth=taps`); with
    /// `--start-from filter`, pass `--consensus duplex` for duplex input (and
    /// drop `--methylation-mode` unless a filter methylation option uses it).
    /// An `--aligner::command` runs as written, so do not put `--meth` in it
    /// for duplex input. See `fgumi realign`.
    #[arg(long = "realign", default_value_t = false)]
    pub realign: bool,

    /// bwa's `-h <primary>,<alt>` for the `--realign` stage only: the most
    /// alternative hits reported in `XA` (a single `<n>` sets both; `0` reports
    /// none). Only `XA` hits can be promoted to an in-window primary, so widening
    /// it widens the candidate set; bwa omits `XA` entirely when more than this
    /// many hits score near the best, so the most repetitive reads get no
    /// candidates. Requires `--realign`. Unset, the aligner keeps its default
    /// (bwa's `5,200`) and `--aligner::command` is left untouched. Set, `-h` goes
    /// right after the command's first `mem` word, or at its end (with a
    /// warning) when it has none; a command that already passes `-h` keeps its
    /// own (with a warning).
    #[arg(
        long = "realign::xa-max-hits",
        value_name = "PRIMARY[,ALT]",
        allow_hyphen_values = true,
        requires = "realign",
        help_heading = "Realign Options"
    )]
    pub realign_xa_max_hits: Option<crate::commands::realign::XaMaxHits>,

    /// Hold the whole `--ref` FASTA in memory for the `--realign` stage instead
    /// of reading it on demand. Realign reads the reference only to rescore the
    /// alignments it promotes, which are few, so by default it reads just those
    /// regions through the FASTA's `.fai` index instead of holding the whole
    /// FASTA (on hg38 the default measured about 3.3 GB lower peak memory, with
    /// identical output). A compressed (gzip or BGZF) FASTA, or one without a
    /// `.fai` (`samtools faidx`), cannot be read on demand: realign then loads it
    /// into memory (decompressing a compressed one) with a warning. When a
    /// methylation-aware consensus caller already holds the same `--ref` in
    /// memory, realign shares that copy either way. Output is identical either
    /// way. Requires `--realign`. See `fgumi realign --in-memory-reference`.
    #[arg(long = "realign::in-memory-reference", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true, help_heading = "Realign Options")]
    pub realign_in_memory_reference: bool,

    /// Keep a QC-fail flag (0x200) that the `--realign` stage's aligner set on a
    /// re-aligned consensus record, instead of overwriting it with the consensus
    /// read's flag (the default, as `fgumi zipper` does). The aligner's QC-fail stays
    /// on a record even when realign promotes an `XA` alternative onto it, since the
    /// aligner set the flag for its original placement. Requires `--realign`.
    /// See `fgumi realign --keep-aligner-qc-fail`; the align stage's equivalent is
    /// `--zipper::keep-aligner-qc-fail`.
    #[arg(long = "realign::keep-aligner-qc-fail", value_name = "true|false", default_value = "false", num_args = 0..=1, default_missing_value = "true", action = clap::ArgAction::Set, value_parser = clap::builder::BoolishValueParser::new(), hide_possible_values = true, help_heading = "Realign Options")]
    pub realign_keep_aligner_qc_fail: bool,

    /// Also write the grouped (MI-tagged) BAM to this path, in
    /// template-coordinate order, while the reads stream on to consensus.
    ///
    /// The file is what `--stop-after group` would write for the same upstream
    /// stages: the same records in the same order, and the same header except
    /// the `@PG` command line. It is not a copy of the input reads: group
    /// drops templates (mapping quality below `--group::min-map-q`, UMIs
    /// containing `N` or shorter than `--group::min-umi-length`, non-PF reads
    /// unless included, unmapped templates unless `--group::allow-unmapped`)
    /// and secondary and supplementary records. Under `--realign` the records
    /// carry the `rw` tag, matching `--stop-after group
    /// --group::realign-window`. A name ending in `.cram` writes CRAM (with
    /// the `cram` feature); unlike a BAM name, which is created with the other
    /// outputs before the run starts, a CRAM file is created when the first
    /// records reach its writer (or, with none, when group finishes). If the
    /// run fails before group finishes, the file lacks its
    /// end-of-file marker. Writing it slows the run: the grouped BAM is the
    /// largest BAM in the run, and it is serialized and compressed on the
    /// same worker pool. Requires a chain with a group stage that is not the
    /// last stage. With `--group::output-order coordinate` the same records
    /// are written sorted by coordinate instead (see that flag).
    #[arg(
        long = "group::output",
        value_name = "PATH",
        help_heading = "Intermediate Output Options"
    )]
    pub group_output: Option<PathBuf>,

    /// BGZF compression level for a BAM `--group::output` (0-12): the final
    /// file's level. Defaults to `--compression-level`. With
    /// `--group::output-order coordinate` the side sort's spill files follow
    /// `--sort::temp-compression`, not this level. A `.cram` `--group::output`
    /// uses htslib's CRAM codecs at their defaults and ignores it, warning
    /// when it is not 1.
    #[arg(
        long = "group::compression-level",
        value_name = "LEVEL",
        value_parser = clap::value_parser!(u32).range(0..=12),
        requires = "group_output",
        help_heading = "Intermediate Output Options"
    )]
    pub group_compression_level: Option<u32>,

    /// Record order of `--group::output`. `template-coordinate` (the default)
    /// writes the grouped reads as group produces them. `coordinate` sorts
    /// them while the run goes on, with a second sort that shares
    /// `--sort::max-memory`, the `--sort::*` spill settings and the sort
    /// threads with the run's other sorts; the main `--output` is unaffected.
    /// The coordinate-sorted file is complete only when the run ends, and its
    /// spill files need about as much temp space again as the raw-read sort.
    /// `coordinate` requires `--group::output`; the default is accepted
    /// without it.
    #[arg(
        long = "group::output-order",
        value_name = "ORDER",
        value_enum,
        help_heading = "Intermediate Output Options"
    )]
    pub group_output_order: Option<GroupOutputOrder>,

    /// Write an index beside a coordinate-sorted `--group::output`: a `.bai`
    /// for a BAM (`<path>.bai`), a `.crai` for a CRAM. Requires
    /// `--group::output` and `--group::output-order coordinate`.
    #[arg(
        long = "group::write-index",
        value_name = "true|false",
        default_value = "false",
        num_args = 0..=1,
        default_missing_value = "true",
        action = clap::ArgAction::Set,
        value_parser = clap::builder::BoolishValueParser::new(),
        hide_possible_values = true,
        help_heading = "Intermediate Output Options"
    )]
    pub group_write_index: bool,

    /// Also write the unfiltered consensus BAM to this path while the
    /// consensus reads stream on to filter (or to `--realign`).
    ///
    /// The file is what `--stop-after consensus` would write for the same
    /// upstream stages: the same records in the same order, and the same
    /// header except the `@PG` command line, for each of the three callers
    /// (`--consensus simplex|duplex|codec`). The reads are unaligned consensus
    /// reads; use the file to re-run `fgumi filter` with other thresholds
    /// without calling consensus again. It needs a stage after consensus:
    /// `--stop-after filter` (with or without `--realign`), or `--stop-after
    /// consensus --realign`, where it is the consensus BAM before
    /// re-alignment and `--output` is the re-aligned one. Under `--realign`
    /// the reads carry the `rw` tag, matching `--stop-after consensus
    /// --group::realign-window`. A name ending in `.cram` writes CRAM (with
    /// the `cram` feature); the reads are unmapped, so it needs no reference.
    /// A BAM name is created
    /// with the other outputs before the run starts; a CRAM file is created
    /// when the first records reach its writer (or, with none, when consensus
    /// finishes). If the run fails before consensus
    /// finishes, the file lacks its end-of-file marker. It is compressed on
    /// the same worker pool, and the copy adds one queue to the main path's
    /// share of the queue-memory budget.
    #[arg(
        long = "consensus::output",
        value_name = "PATH",
        help_heading = "Intermediate Output Options"
    )]
    pub consensus_output: Option<PathBuf>,

    /// BGZF compression level for a BAM `--consensus::output` (0-12). Defaults
    /// to `--compression-level`. A `.cram` `--consensus::output` uses
    /// htslib's CRAM codecs at their defaults and ignores it, warning when it
    /// is not 1.
    #[arg(
        long = "consensus::compression-level",
        value_name = "LEVEL",
        value_parser = clap::value_parser!(u32).range(0..=12),
        requires = "consensus_output",
        help_heading = "Intermediate Output Options"
    )]
    pub consensus_compression_level: Option<u32>,

    /// Convenience: fills in every applicable metrics-output option (group's
    /// `--metrics` prefix, correct's metrics, filter's stats, each present
    /// consensus stage's metrics, and dedup's metrics and family-size
    /// histogram) for every stage in this run, under
    /// `<PREFIX>.<stage>[.<suffix>]`, for any option the user did not already
    /// set explicitly. For group specifically, only `--metrics` (the prefix)
    /// is derived — its own fan-out already writes the complete canonical
    /// set (`<PREFIX>.group.family_sizes.txt`,
    /// `<PREFIX>.group.grouping_metrics.txt`,
    /// `<PREFIX>.group.position_group_sizes.txt`); `--all-metrics` does not
    /// separately derive `--group::family-size-histogram` or
    /// `--group::grouping-metrics`, since doing so would collide with (or
    /// near-duplicate) that same fan-out. Consensus stages also write their QC PDF:
    /// `<PREFIX>.simplex.simplex_qc.pdf` or `<PREFIX>.{duplex,codec}.duplex_qc.pdf`.
    /// Reject-stream flags
    /// (`--*::rejects`, `--rejects`) are never touched by this flag.
    ///
    /// Each suffix is appended to the whole prefix, dots included (`out.v1` →
    /// `out.v1.<suffix>`). A trailing path separator is dropped, so `out/` writes
    /// `out.<suffix>` beside `out`, not inside it. The prefix must name a file, not
    /// `.`, `..` or `/`.
    #[arg(long = "all-metrics")]
    pub all_metrics: Option<PathBuf>,
}

impl RunAll {
    /// Returns `true` if the user passed enough `--correct::*` flags to
    /// make Correct a load-bearing stage in an extract-fed chain.
    /// Concretely: at least one of `--correct::umi-files` or
    /// `--correct::umis` is non-empty. Used by `derive_stages` to
    /// decide whether to splice Correct between Extract and Align.
    #[must_use]
    pub(crate) fn extract_chain_wants_correct(&self) -> bool {
        !self.correct_opts.correct_umis.is_empty()
            || !self.correct_opts.correct_umi_files.is_empty()
    }

    /// Returns the consensus algorithm for this run, from `--consensus`.
    /// Errors (does not panic) if `--consensus` was omitted — it is required
    /// whenever the chain reaches the consensus stage. Only called on chains
    /// that actually reach consensus; `--stop-after sort`/`group`/`filter` are
    /// accepted stops that may not require it.
    ///
    pub(crate) fn require_consensus_mode(&self) -> Result<RunAllMode> {
        self.consensus_mode.ok_or_else(|| {
            anyhow::anyhow!(
                "--consensus <simplex|duplex|codec> is required when the chain \
                 reaches the consensus stage"
            )
        })
    }

    /// Reads `--stop-after` as a [`RunAllStage`] (`StopAfter` converts via
    /// [`From<StopAfter> for RunAllStage`]).
    #[must_use]
    pub(crate) fn stop_after_stage(&self) -> RunAllStage {
        self.stop_after.into()
    }

    /// Returns `self.input`, or an actionable error naming `--start-from`
    /// when it is absent. Used by every BAM-source `--start-from` stage
    /// (`correct`/`align`/`zipper`(mapped)/`sort`/`group`/`consensus`/`filter`).
    ///
    /// # Errors
    ///
    /// Returns `Err` if `--input` was not supplied, or was repeated.
    pub(crate) fn require_input(&self) -> Result<PathBuf> {
        if self.input.len() > 1 {
            bail!(
                "--input was given {} times, but --start-from {} reads one input; several \
                 inputs are read only with --start-from sort",
                self.input.len(),
                self.start_from
            );
        }
        self.input.first().cloned().ok_or_else(|| {
            anyhow::anyhow!(
                "--input is required with --start-from {} (the input BAM)",
                self.start_from
            )
        })
    }

    /// Returns the reference FASTA to thread into a methylation-consuming
    /// stage's `reference` slot, gated on `--methylation-mode` being set:
    /// `Some(self.reference.clone())` when methylation mode is requested,
    /// `None` otherwise (even if `--ref` was supplied — e.g. to feed an
    /// upstream align stage in the same chain).
    ///
    /// Called by [`Self::build_stage_options_bag`] to populate the
    /// `#[arg(skip)]` `reference` slot on the Simplex/Duplex consensus options
    /// structs, and to override the Filter stage's `reference` when methylation
    /// filtering is requested.
    #[must_use]
    pub(crate) fn methylation_reference(&self) -> Option<PathBuf> {
        if self.methylation_mode.is_some() { self.reference.clone() } else { None }
    }

    /// Validate the `--start-from` / `--stop-after` pair. Thin wrapper over
    /// the free function [`validate_stages_for`] so the ordering rules stay
    /// unit-testable without constructing a full `RunAll`.
    ///
    /// # Errors
    ///
    /// Returns `Err` under the same conditions as [`validate_stages_for`].
    pub(crate) fn validate_stages(&self) -> Result<()> {
        validate_stages_for(self.start_from, self.stop_after_stage())
    }

    /// Derive the ordered stage list for this run. Thin wrapper over the
    /// free function [`derive_stages_for`] so the derivation rules stay
    /// unit-testable without constructing a full `RunAll`.
    ///
    /// # Errors
    ///
    /// Returns `Err` under the same conditions as [`derive_stages_for`].
    pub(crate) fn derive_stages(&self) -> Result<Vec<crate::pipeline::chains::Stage>> {
        use crate::pipeline::chains::Stage;
        let mut stages = derive_stages_for(
            self.start_from,
            self.stop_after_stage(),
            self.extract_chain_wants_correct(),
            self.consensus_mode,
        )?;
        // Checked here rather than with clap's `requires`, which would reject the
        // bare boolean flag on its own (every boolean must parse alone as `true`).
        if self.realign_in_memory_reference && !self.realign {
            bail!(
                "--realign::in-memory-reference applies to the --realign stage, so it requires \
                 --realign"
            );
        }
        if self.realign_keep_aligner_qc_fail && !self.realign {
            bail!(
                "--realign::keep-aligner-qc-fail applies to the --realign stage, so it requires \
                 --realign"
            );
        }
        if self.realign {
            // `--realign` re-aligns consensus reads, filtered or not, so the run
            // must end at consensus or filter; it then appends realign and the
            // coordinate sort of the re-aligned reads.
            let ends_at_consensus_or_filter =
                stages.last().is_some_and(|s| s.is_consensus() || *s == Stage::Filter);
            if !ends_at_consensus_or_filter {
                bail!(
                    "--realign re-aligns consensus reads, so it requires a run that ends at \
                     consensus or filter (--stop-after consensus|filter); got --stop-after {}",
                    self.stop_after_stage()
                );
            }
            stages.extend([Stage::Realign, Stage::Sort]);
        }
        Ok(stages)
    }

    /// The align-like stages' aligner: the `--aligner::*` selection (with
    /// `--methylation-mode`), `--ref` and `--aligner-bin`. The raw-read align
    /// stage and the `--realign` stage share it.
    ///
    /// # Errors
    ///
    /// Returns an error if `--ref` is not set or the `--aligner::*` options
    /// fail validation.
    fn align_options(&self) -> Result<crate::pipeline::chains::options_bag::AlignOptions> {
        let reference = self.reference.clone().ok_or_else(|| {
            anyhow::anyhow!(
                "a runall chain that includes align or --realign requires --ref (the aligner \
                 reference FASTA with its index files alongside)"
            )
        })?;
        Ok(crate::pipeline::chains::options_bag::AlignOptions {
            aligner: self.aligner_options()?,
            reference,
            aligner_bin: self.aligner_bin.clone(),
        })
    }

    /// Build the [`SourceSpec`](crate::pipeline::chains::SourceSpec) for the
    /// `ChainSpec` derived from `--start-from`.
    ///
    /// | `--start-from`     | `SourceSpec` variant                                              |
    /// |--------------------|-------------------------------------------------------------------|
    /// | `extract`          | `Fastqs`/`InterleavedFastq` from `--extract::inputs`              |
    /// | `correct`          | `Bam(self.require_input()?)` — unmapped BAM feeding correct       |
    /// | `align`            | `Bam(self.require_input()?)` — unmapped BAM feeding AAM           |
    /// | `zipper`           | `PairedBams { unmapped, mapped: input, reference }`               |
    /// | `sort`             | `Bam`, or `AlignmentFiles` when `--input` is repeated             |
    /// | `group` / consensus / `filter` / `dedup` | `Bam(self.require_input()?)` — aligned BAM  |
    ///
    /// # Errors
    ///
    /// - `Extract` start with `--input` set is rejected (FASTQ paths come
    ///   from `--extract::inputs`, not `-i`/`--input`).
    /// - `Extract` start requires a non-empty `--extract::inputs` and
    ///   `--extract::read-structures` of matching length.
    /// - `Zipper` start requires `--unmapped` and `--ref`; returns `Err` if
    ///   either is absent.
    pub(crate) fn derive_source_spec(&self) -> Result<crate::pipeline::chains::SourceSpec> {
        use crate::pipeline::chains::SourceSpec;
        match self.start_from {
            RunAllStage::Extract => {
                // When --start-from extract, FASTQ paths come from
                // --extract::inputs, not from -i/--input.
                if !self.input.is_empty() {
                    bail!(
                        "when --start-from extract, pass --extract::inputs instead of \
                         -i/--input (--input is for BAM-source start-from values)"
                    );
                }
                let opts = self.extract_opts.clone().validate()?;
                anyhow::ensure!(
                    !opts.inputs.is_empty(),
                    "--extract::inputs is required when --start-from extract"
                );
                anyhow::ensure!(
                    !opts.read_structures.is_empty(),
                    "--extract::read-structures is required when --start-from extract"
                );
                // The equal-count check is only correct for the non-interleaved
                // (one FASTQ per read structure) shape. Interleaved packs both
                // reads of a pair into a single FASTQ, so it is 1 input + 2 read
                // structures. Mirror `build_stage_options_bag`'s Extract arm and
                // extract.rs so the two agree.
                if opts.interleaved {
                    anyhow::ensure!(
                        opts.inputs.len() == 1,
                        "--extract::interleaved requires exactly one --extract::inputs; got {}",
                        opts.inputs.len()
                    );
                    anyhow::ensure!(
                        opts.read_structures.len() == 2,
                        "--extract::interleaved requires exactly two \
                         --extract::read-structures; got {}",
                        opts.read_structures.len()
                    );
                    let path = opts.inputs.first().cloned().ok_or_else(|| {
                        anyhow::anyhow!("--extract::inputs is required when --start-from extract")
                    })?;
                    SourceSpec::interleaved_fastq(path, opts.read_structures)
                } else {
                    anyhow::ensure!(
                        opts.inputs.len() == opts.read_structures.len(),
                        "--extract::inputs and --extract::read-structures must have the same count"
                    );
                    SourceSpec::fastqs(opts.inputs, opts.read_structures)
                }
            }

            RunAllStage::Sort if self.input.len() > 1 => {
                SourceSpec::alignment_files(self.input.clone())
            }

            RunAllStage::Correct
            | RunAllStage::AlignAndMerge
            | RunAllStage::Sort
            | RunAllStage::Group
            | RunAllStage::Consensus
            | RunAllStage::Filter
            | RunAllStage::Dedup => Ok(SourceSpec::Bam(self.require_input()?)),

            RunAllStage::Zipper => {
                let unmapped = self.unmapped.clone().ok_or_else(|| {
                    anyhow::anyhow!(
                        "--unmapped is required with --start-from zipper (the second \
                         input BAM, queryname-sorted, that carries the source tags)"
                    )
                })?;
                let reference = self.reference.clone().ok_or_else(|| {
                    anyhow::anyhow!(
                        "--ref is required with --start-from zipper (the reference FASTA \
                         with an accompanying `.dict` for the output BAM header)"
                    )
                })?;
                Ok(SourceSpec::PairedBams { unmapped, mapped: self.require_input()?, reference })
            }
        }
    }

    /// Build the [`SinkSpec`](crate::pipeline::chains::SinkSpec) for the
    /// `ChainSpec`. Runall writes a plain BAM (`SinkSpec::Bam`), or CRAM
    /// when `--output` ends in `.cram` (`SinkSpec::Cram`, feature `cram`) —
    /// never an indexed sink, because runall does not expose a
    /// `--sort::write-index` flag.
    ///
    /// # Errors
    ///
    /// Currently infallible; returns `Result` for API symmetry with the
    /// other `derive_*` helpers.
    pub(crate) fn derive_sink_spec(&self) -> Result<crate::pipeline::chains::SinkSpec> {
        Ok(crate::pipeline::chains::SinkSpec::alignment(self.output.clone(), &self.output, false))
    }

    /// The intermediate outputs this run writes (`--group::output`, then
    /// `--consensus::output`), for the chain spec. Opens no file.
    pub(crate) fn side_outputs(&self) -> Vec<crate::pipeline::chains::SideOutput> {
        use crate::pipeline::chains::{SideBoundary, SideOutput};
        let side =
            |boundary: SideBoundary,
             path: Option<&PathBuf>,
             own_level: Option<u32>,
             flag: &'static str,
             own_level_flag: &'static str,
             (order, write_index): (crate::pipeline::chains::SideOrder, bool)| {
                path.map(|path| SideOutput {
                    boundary,
                    path: path.clone(),
                    compression_level: own_level.unwrap_or(self.compression.compression_level),
                    flag,
                    level_flag: if own_level.is_some() {
                        own_level_flag
                    } else {
                        "--compression-level"
                    },
                    order,
                    write_index,
                })
            };
        let group_order = match self.group_output_order {
            Some(GroupOutputOrder::Coordinate) => crate::pipeline::chains::SideOrder::Coordinate,
            Some(GroupOutputOrder::TemplateCoordinate) | None => {
                crate::pipeline::chains::SideOrder::AsProduced
            }
        };
        [
            side(
                SideBoundary::Group,
                self.group_output.as_ref(),
                self.group_compression_level,
                "--group::output",
                "--group::compression-level",
                (group_order, self.group_write_index),
            ),
            side(
                SideBoundary::Consensus,
                self.consensus_output.as_ref(),
                self.consensus_compression_level,
                "--consensus::output",
                "--consensus::compression-level",
                (crate::pipeline::chains::SideOrder::AsProduced, false),
            ),
        ]
        .into_iter()
        .flatten()
        .collect()
    }

    /// Argument-only checks for the intermediate outputs; touches no file.
    /// The output's stage must run and not be the last stage, and its path
    /// must be a file (not a standard stream). Collisions with other outputs
    /// and inputs are checked with the rest of the run's write targets; a
    /// `.cram` name without the `cram` feature is refused by the chain
    /// validator, as for a rejects file. `--group::output-order coordinate` and a
    /// true `--group::write-index` need `--group::output` (the default order is
    /// accepted without it, as is a false index flag); the index needs the
    /// coordinate order and a file other than the null device.
    fn validate_side_outputs(&self, stages: &[crate::pipeline::chains::Stage]) -> Result<()> {
        if self.group_output.is_none() {
            if self.group_output_order == Some(GroupOutputOrder::Coordinate) {
                bail!("--group::output-order coordinate requires --group::output");
            }
            if self.group_write_index {
                bail!("--group::write-index requires --group::output");
            }
        }
        for side in self.side_outputs() {
            crate::pipeline::chains::validate::validate_side_output_stage(
                side.flag,
                side.boundary,
                stages,
            )
            .map_err(|e| {
                if stages.iter().any(|s| side.boundary.is_output_of(*s)) {
                    // The stage is last: say how to put a stage after it.
                    if side.boundary == crate::pipeline::chains::SideBoundary::Consensus {
                        return anyhow::anyhow!(
                            "{e} (add --stop-after filter, or --realign, so a stage runs after \
                             consensus)"
                        );
                    }
                    return e;
                }
                let chain = stages
                    .iter()
                    .map(|s| format!("{s:?}").to_lowercase())
                    .collect::<Vec<_>>()
                    .join(" → ");
                let stage = side.boundary.stage_name();
                anyhow::anyhow!(
                    "{e} (derived chain: {chain}; it includes {stage} only when it starts at or \
                     before {stage}, stops at or after it, and does not take the dedup branch)"
                )
            })?;
            if names_a_standard_stream(&side.path) {
                bail!(
                    "{} cannot be a standard stream ({}): give it a file path",
                    side.flag,
                    side.path.display()
                );
            }
            if side.write_index {
                if side.order != crate::pipeline::chains::SideOrder::Coordinate {
                    bail!(
                        "--group::write-index requires --group::output-order coordinate: an \
                         index needs coordinate-sorted records"
                    );
                }
                if side.path == std::path::Path::new("/dev/null")
                    || crate::commands::common::is_null_device(&side.path)
                {
                    bail!(
                        "--group::write-index cannot index {} ({}): it is the null device",
                        side.path.display(),
                        side.flag
                    );
                }
            }
        }
        Ok(())
    }

    /// Refuses, before anything is written, a `.bai` on a side output whose
    /// header will come from `--ref` (a chain that aligns, or starts at
    /// `zipper`) when the reference has a sequence longer than a `.bai` can
    /// index; otherwise the inline indexer would refuse only when the header
    /// arrives, mid-run, leaving a truncated side BAM. The lengths are read
    /// from the reference's `.dict`, else its `.fai`; with neither the check
    /// is left to the indexer.
    ///
    /// # Errors
    ///
    /// The shared BAI-limit error ([`fgumi_bam_io::bai_reference_too_long`]),
    /// or an unreadable `.dict` / `.fai`.
    fn check_side_index_reference_lengths(
        &self,
        stages: &[crate::pipeline::chains::Stage],
    ) -> Result<()> {
        use crate::pipeline::chains::Stage;
        use crate::pipeline::chains::sink_spec::IndexKind;
        let header_from_reference =
            self.start_from == RunAllStage::Zipper || stages.contains(&Stage::Align);
        let Some(reference) = self.reference.as_deref().filter(|_| header_from_reference) else {
            return Ok(());
        };
        for side in self.side_outputs() {
            if !matches!(side.index(), Some((IndexKind::Bai, _))) {
                continue;
            }
            if let Some(longest) = longest_reference_length(reference)?
                && longest > fgumi_bam_io::BAI_MAX_REFERENCE_LENGTH
            {
                bail!("{}", fgumi_bam_io::bai_reference_too_long(&side.path));
            }
        }
        Ok(())
    }

    /// The sort options of the run's sorts, resolved once: the raw-read sort
    /// (template-coordinate), `--realign`'s trailing sort and the
    /// `--group::output-order coordinate` side sort (both by coordinate; the
    /// chain builder sets their order) read the one bag slot.
    ///
    /// # Errors
    ///
    /// Returns an error if the `--sort::*` options do not validate, or the
    /// chain's aligner options do not resolve.
    fn resolve_sort_options(
        &self,
        stages: &[crate::pipeline::chains::Stage],
    ) -> Result<crate::commands::sort::SortOptions> {
        use crate::commands::common::MemoryLimit;
        use crate::commands::sort::{
            DEFAULT_SORT_MAX_MEMORY, SortOrderArg, TMP_DIRS_ENV, resolve_tmp_dirs,
        };
        use crate::pipeline::chains::Stage;

        let mut sort_opts = self.sort_opts.clone().validate()?;
        // Runall's raw-read sort always produces template-coordinate
        // output — the only order compatible with downstream Group —
        // and the trailing `--realign` sort always sorts by coordinate.
        // Warn before overriding a user-supplied order so the override
        // is not silent (mirrors the max-memory warn below); the
        // default order is runall's own choice and is not warned about.
        let side_coordinate = self.group_output.is_some()
            && self.group_output_order == Some(GroupOutputOrder::Coordinate);
        if let Some(warning) = sort_order_override_warning(
            stages,
            sort_opts.order,
            self.sort_order_given.0.is_some(),
            side_coordinate,
        ) {
            log::warn!("{warning}");
        }
        sort_opts.order = SortOrderArg::TemplateCoordinate;
        sort_opts.tmp_dirs =
            resolve_tmp_dirs(&sort_opts.tmp_dirs, std::env::var(TMP_DIRS_ENV).ok().as_deref());
        // --sort::max-memory=auto bails in any non-sole-[Sort] chain
        // (builder.rs:2560), so override auto -> the standalone
        // 768 MiB default when sort is fused with other stages. Use
        // the exact expression SortOptions::default() uses so the
        // value cannot diverge from the standalone default.
        if stages != [Stage::Sort] && sort_opts.max_memory == MemoryLimit::Auto {
            log::warn!(
                "--sort::max-memory auto is not supported in a fused runall \
                     chain; using {DEFAULT_SORT_MAX_MEMORY}"
            );
            sort_opts.max_memory = crate::commands::common::parse_memory(DEFAULT_SORT_MAX_MEMORY)
                .expect("valid default");
        }
        // Same contract as standalone sort: `--sort::sort-threads` /
        // `--sort::merge-threads` are caps within the pool the chain
        // will run — `--threads`, raised by a zipper / subprocess
        // aligner floor (`chain_worker_floor`, the prediction
        // `add_sort` debug-asserts against the built pool). Warn here
        // (once per run, naming the `--sort::` flags) — the chain
        // builder only logs the effective split at debug.
        let threads = self.threading.num_threads();
        // The aligner the floor is predicted from: the align stage's,
        // or the realign stage's (the same `--aligner::*` selection),
        // which may come after this sort in `stages`.
        let chain_aligner = stages
            .iter()
            .any(|s| matches!(s, Stage::Align | Stage::Realign))
            .then(|| self.align_options())
            .transpose()?;
        let pool = threads.max(crate::pipeline::chains::builder::chain_worker_floor(
            stages,
            chain_aligner.as_ref(),
        ));
        crate::commands::common::PhaseThreads::resolve_in_pool(
            threads,
            pool,
            sort_opts.sort_threads,
            sort_opts.merge_threads,
        )
        .warn_if_clamped(
            "sort::",
            crate::commands::common::PhaseThreads::budget_scales_per_thread(
                sort_opts.max_memory,
                sort_opts.memory_per_thread,
            ),
        );
        // Inherent cross-field check (mirrors the Codec/Extract
        // branches below): reject `--sort::temp-codec zstd` paired
        // with `--sort::temp-compression 0` here, before the chain
        // builder wires `SpillBlockCompress`, rather than failing
        // lazily on the first spill. The macro-generated
        // `MultiSortOptions::validate` only converts staged-required
        // fields; it does not run this check.
        sort_opts.validate_spill_settings()?;
        Ok(sort_opts)
    }

    /// Whether an enabled alignment output or a reopenable input uses a CRAM
    /// reference. Do not open streams here: consuming their prefix would lose it
    /// before the chain reads the source. Streams are checked after normal source
    /// classification, before any output is opened.
    ///
    /// Under [`FileChecks::None`] (`--explain`) the input is CRAM only by its
    /// name: its first bytes are not read.
    fn cram_consumes_reference(
        &self,
        stages: &[crate::pipeline::chains::Stage],
        checks: FileChecks,
    ) -> bool {
        #[cfg(feature = "cram")]
        {
            use crate::pipeline::chains::Stage;

            let correct_rejects = stages
                .contains(&Stage::Correct)
                .then(|| self.correct_rejects_source().map(|(path, _)| path))
                .flatten();
            let consensus_rejects = stages
                .iter()
                .any(|stage| stage.is_consensus())
                .then_some(self.rejects_opts.rejects.as_ref())
                .flatten();
            let filter_rejects = stages
                .contains(&Stage::Filter)
                .then_some(self.filter_opts.filter_rejects.as_ref())
                .flatten();
            // A side output counts only when its stage runs (else the flag is
            // dead and `validate_side_outputs` rejects it).
            let side_outputs = self.side_outputs();
            let live_side_outputs = side_outputs
                .iter()
                .filter(|side| stages.iter().any(|stage| side.boundary.is_output_of(*stage)))
                .map(|side| &side.path);
            if [Some(&self.output), correct_rejects.as_ref(), consensus_rejects, filter_rejects]
                .into_iter()
                .flatten()
                .chain(live_side_outputs)
                .any(|path| fgumi_bam_io::is_cram_path(path))
            {
                return true;
            }
            // The source's own classification, so an input is CRAM here exactly
            // when the chain reads it as CRAM (including a CRAM named `*.bam`).
            self.input.iter().any(|path| match checks {
                FileChecks::All => crate::pipeline::steps::source::regular_file_is_cram(path),
                FileChecks::None => fgumi_bam_io::is_cram_path(path),
            })
        }
        #[cfg(not(feature = "cram"))]
        {
            let _ = (stages, checks);
            false
        }
    }

    /// Whether the `--realign` stage re-aligns duplex consensus reads: the chain
    /// calls duplex consensus, or it starts after consensus (`--start-from
    /// filter`) and `--consensus duplex` says what its input is.
    fn realign_input_is_duplex(&self, stages: &[crate::pipeline::chains::Stage]) -> bool {
        use crate::pipeline::chains::Stage;
        stages.contains(&Stage::Duplex)
            || (!stages.iter().any(|s| s.is_consensus())
                && self.consensus_mode == Some(RunAllMode::Duplex))
    }

    /// The `--realign` stage's aligner: [`Self::align_options`], except that
    /// duplex consensus reads align with the plain (non-`--meth`) preset whatever
    /// `--methylation-mode` is. A duplex read's SEQ is the molecule's sequence
    /// (its methylation is carried by `MM`/`ML`), so, as the methylation guide
    /// prescribes, it aligns with a standard aligner; simplex consensus keeps
    /// its conversions and so keeps `--meth` (EM-seq) or `--meth=taps` (TAPS).
    /// The raw-read align stage is unaffected.
    ///
    /// # Errors
    ///
    /// As [`Self::align_options`].
    fn realign_align_options(
        &self,
        stages: &[crate::pipeline::chains::Stage],
    ) -> Result<crate::pipeline::chains::options_bag::AlignOptions> {
        let mut options = self.align_options()?;
        if self.realign_input_is_duplex(stages) {
            options.aligner.methylation_mode = fgumi_consensus::MethylationMode::Disabled;
        }
        Ok(options)
    }

    /// Validate the align-stage CLI surface without executing the chain.
    /// Runs the same [`crate::aligner::AlignerOptions::resolve`] path the
    /// eventual align step uses, so a misconfigured invocation fails before
    /// any input is read AND produces the same error message users will see
    /// at execute time.
    ///
    /// Called from [`Command::execute`] whenever the derived stage list
    /// contains `Stage::Align`.
    ///
    /// # Errors
    ///
    /// - `--ref` not set (the aligner needs a reference path).
    /// - No sequence-dictionary file (`.dict`) found next to `--ref`.
    /// - `--aligner::preset` and `--aligner::command` both unset, or both
    ///   set, or a preset-only flag paired with command mode, or preset-mode
    ///   index files missing, or a command-mode template missing `{ref}`, or
    ///   `--methylation-mode em-seq` with the `bwa` preset, or a bwa-mem3 preset
    ///   under `--methylation-mode` without the `bwa-mem3 index --meth` files
    ///   (delegated to [`crate::aligner::AlignerOptions::resolve`]).
    ///
    /// Under [`FileChecks::None`] (`--explain`) nothing on disk is checked: a
    /// missing `.dict` is pushed onto `notes` instead of failing, and each
    /// aligner is checked from its arguments alone
    /// ([`crate::aligner::AlignerOptions::explain_command`]).
    fn validate_align_and_merge(
        &self,
        stages: &[crate::pipeline::chains::Stage],
        checks: FileChecks,
        notes: &mut Vec<String>,
    ) -> Result<()> {
        use crate::pipeline::chains::Stage;
        let reference = self.reference.as_ref().ok_or_else(|| {
            anyhow::anyhow!(
                "a runall chain that includes align or --realign requires --ref (the aligner \
                 reference FASTA with its index files alongside)"
            )
        })?;
        // The downstream zipper-merge step needs a `.dict` file alongside
        // the reference FASTA (used to populate the output BAM header).
        // Validate up front so a missing `.dict` fails before the aligner
        // runs — saves potentially hours of CPU.
        if crate::reference::find_dict_path(reference).is_none() {
            if checks == FileChecks::None {
                let needs: Vec<&str> = [
                    (stages.contains(&Stage::Align), "fgumi zipper"),
                    (stages.contains(&Stage::Realign), "fgumi realign"),
                ]
                .into_iter()
                .filter_map(|(used, command)| used.then_some(command))
                .collect();
                notes.push(format!(
                    "no sequence-dictionary file found next to --ref {}: {} and the run fail \
                     without it (samtools dict {} -o {}.dict)",
                    reference.display(),
                    needs.join(" and "),
                    reference.display(),
                    reference.display(),
                ));
            } else {
                bail!(
                    "no sequence-dictionary file found next to --ref {} \
                 (expected `<ref>.dict` or `<ref-without-extension>.dict`). \
                 Generate one with `samtools dict {} -o <ref>.dict` before running \
                 a runall chain that includes align or --realign.",
                    reference.display(),
                    reference.display(),
                );
            }
        }
        let top_threads = self.threading.num_threads();
        // Reject incompatible realignment before resolving either stage: raw
        // STAR resolution would otherwise validate an index and create scratch.
        let realign_aligner = stages
            .contains(&Stage::Realign)
            .then(|| self.realign_align_options(stages).map(|options| options.aligner))
            .transpose()?;
        if let Some(aligner) = &realign_aligner {
            aligner.check_realign_support()?;
        }
        // Resolve each align-like stage's aligner as the stage bag will: the
        // raw-read align stage's, and the realign stage's (plain for duplex).
        let aligner_bin = self.aligner_bin.as_deref();
        if stages.contains(&Stage::Align) {
            let aligner = self.aligner_options()?;
            match checks {
                FileChecks::All => {
                    let _resolved = aligner.resolve(reference, top_threads, aligner_bin)?;
                }
                FileChecks::None => {
                    let _explained =
                        aligner.explain_command(reference, top_threads, aligner_bin)?;
                }
            }
        }
        if let Some(aligner) = realign_aligner {
            match checks {
                FileChecks::All => {
                    let _resolved = aligner.resolve(reference, top_threads, aligner_bin)?;
                }
                FileChecks::None => {
                    let _explained =
                        aligner.explain_command(reference, top_threads, aligner_bin)?;
                }
            }
        }
        Ok(())
    }

    /// The validated `--aligner::*` options, carrying `--methylation-mode` so a
    /// bwa-mem3 preset aligns conversion-aware (bwa-mem3 `--meth`, or
    /// `--meth=taps`) for the methylation consensus callers downstream. Both the up-front validation and the
    /// stage bag go through here, so they resolve the same aligner.
    ///
    /// # Errors
    ///
    /// Returns an error if the `--aligner::*` options fail validation.
    fn aligner_options(&self) -> Result<crate::aligner::AlignerOptions> {
        let mut aligner = self.aligner_opts.clone().validate()?;
        aligner.methylation_mode =
            crate::commands::common::resolve_methylation_mode(self.methylation_mode);
        Ok(aligner)
    }

    /// Returns the derived path for one stage's single-file metrics option
    /// under `--all-metrics`, or `None` if `--all-metrics` was not set.
    ///
    /// # Errors
    ///
    /// Returns an error if the `--all-metrics` prefix does not name a file.
    fn derived_metrics_path(&self, stage: &str, suffix: &str) -> Result<Option<PathBuf>> {
        self.all_metrics
            .as_ref()
            .map(|prefix| append_suffix(prefix, &format!("{stage}.{suffix}")))
            .transpose()
    }

    /// Warn about output flags this chain will not honor: a top-level
    /// `--stats` / `--rejects` nothing consumes, or one that leaves correct's
    /// UMI rejects uncaptured, and a `--correct::rejects` that no correct stage
    /// reads or that the top-level `--rejects` overrides. Warn (not bail),
    /// matching the A7 convention: the run is valid, just missing an output the
    /// user expected on the wrong flag. Hints name a per-stage flag only for a
    /// stage this chain runs and a flag the user has not already set.
    fn warn_dead_output_flags(
        &self,
        stages: &[crate::pipeline::chains::Stage],
        chain_reaches_consensus: bool,
    ) {
        use crate::pipeline::chains::Stage;

        // Surface a warning if --rejects is set on a chained correct run that
        // reaches consensus while --correct::rejects is not. There the top-level
        // --rejects is the consensus stage's rejects file, so correct's UMI
        // rejects would go uncaptured (see `correct_rejects_source`). A chain
        // that reaches no consensus is covered by the A7 warning below.
        if stages.contains(&Stage::Correct)
            && chain_reaches_consensus
            && self.rejects_opts.rejects.is_some()
            && self.correct_opts.correct_rejects_path.is_none()
        {
            log::warn!(
                "--rejects with --start-from {} --stop-after {} collects only the consensus \
             stage's rejects, not correct's UMI rejects. Use --correct::rejects to capture \
             UMI rejects.",
                self.start_from,
                self.stop_after_stage()
            );
        }

        // A7: warn on top-level --stats / --rejects that the derived chain
        // never consumes, so a silently-dead flag does not mislead. Top-level
        // --stats is cloned only into consensus stages; top-level --rejects is
        // wired only into a correct self-pair or a consensus stage. Point the
        // user at the per-stage flag that would capture what they wanted, but
        // only for a stage this chain runs and a flag they have not already set.
        // Use warn (not bail) — the run is still valid, just missing the output
        // the user expected on the wrong flag.
        let has_filter = stages.contains(&Stage::Filter);
        if self.stats_opts.stats.is_some() && !chain_reaches_consensus {
            // `--all-metrics` derives the filter stats path, so it counts as set.
            let hint = if has_filter
                && self.filter_opts.filter_stats.is_none()
                && self.all_metrics.is_none()
            {
                " Use --filter::stats to capture filter statistics."
            } else {
                ""
            };
            log::warn!(
                "--stats is consumed only by the consensus stage; it is dead on a runall chain \
             that reaches no consensus stage.{hint}"
            );
        }
        if self.rejects_opts.rejects.is_some()
            && !chain_reaches_consensus
            && self.stop_after_stage() != RunAllStage::Correct
        {
            let mut hints = Vec::new();
            if stages.contains(&Stage::Correct) && self.correct_opts.correct_rejects_path.is_none()
            {
                hints.push("--correct::rejects to capture UMI rejects");
            }
            if has_filter && self.filter_opts.filter_rejects.is_none() {
                hints.push("--filter::rejects to capture filter rejects");
            }
            let hint = if hints.is_empty() {
                String::new()
            } else {
                format!(" Use {}.", hints.join(" or "))
            };
            log::warn!(
                "--rejects is wired nowhere on this runall chain (it is consumed only by a correct \
             self-pair or a consensus stage).{hint}"
            );
        }
        // Same silent-dead shape for the per-stage flag: `--correct::rejects`
        // is read only by a correct stage, which this chain may not include
        // (a later --start-from, or an extract chain without --correct::umis /
        // --correct::umi-files).
        if self.correct_opts.correct_rejects_path.is_some() && !stages.contains(&Stage::Correct) {
            log::warn!(
                "--correct::rejects is wired nowhere on this runall chain: it includes no correct \
             stage, so no UMI rejects file will be written."
            );
        }
        // On a correct self-pair the top-level --rejects takes precedence, so a
        // different --correct::rejects alongside it is dead too.
        if self.stop_after_stage() == RunAllStage::Correct
            && let (Some(top), Some(per_stage)) =
                (&self.rejects_opts.rejects, &self.correct_opts.correct_rejects_path)
            && !crate::commands::common::paths_refer_to_same_file(top, per_stage)
        {
            log::warn!(
                "--correct::rejects {} is ignored: on a correct self-pair the top-level \
             --rejects {} takes precedence.",
                per_stage.display(),
                top.display()
            );
        }
    }

    /// The rejects file the correct stage opens, paired with the flag that
    /// supplied it — the single source for both the options bag and the
    /// output-collision guard's label.
    ///
    /// A correct self-pair (`--stop-after correct`) prefers the top-level
    /// `--rejects`, falling back to `--correct::rejects`. A chained correct
    /// reads only `--correct::rejects`: on such a chain the top-level
    /// `--rejects` belongs to the consensus stage, and routing it into correct
    /// too would open two writers on one file. `add_correct` wires the 2-output
    /// rejects step at either stage position, so both cases capture UMI rejects.
    fn correct_rejects_source(&self) -> Option<(PathBuf, &'static str)> {
        if self.stop_after_stage() == RunAllStage::Correct
            && let Some(path) = &self.rejects_opts.rejects
        {
            return Some((path.clone(), "--rejects"));
        }
        self.correct_opts.correct_rejects_path.clone().map(|path| (path, "--correct::rejects"))
    }

    /// Returns the derived PREFIX (not a full filename) for one stage's
    /// metrics option that is itself a prefix the stage's own writer fans
    /// out from (group's `metrics_prefix`, and each consensus stage's
    /// `metrics`).
    ///
    /// # Errors
    ///
    /// Returns an error if the `--all-metrics` prefix does not name a file.
    fn derived_metrics_prefix(&self, stage: &str) -> Result<Option<PathBuf>> {
        self.all_metrics.as_ref().map(|prefix| append_suffix(prefix, stage)).transpose()
    }

    /// Build the [`StageOptionsBag`](crate::pipeline::chains::StageOptionsBag)
    /// for the `ChainSpec` derived from the active stages in
    /// [`Self::derive_stages`].
    ///
    /// Each active stage's options slot is populated; inactive slots remain
    /// `None`. Fields annotated `#[arg(skip)]` on the per-stage options
    /// structs are populated here using the same logic the existing
    /// single-stage `execute_*_only` paths apply.
    ///
    /// # Option-population rules by stage
    ///
    /// * **Correct** — validates `MultiCorrectOptions`, then sets
    ///   `rejects_path`:
    ///   - Self-pair (`--stop-after correct`): honors the top-level
    ///     `--rejects`, falling back to `--correct::rejects`.
    ///   - Cross-stage (correct feeds AAM): honors `--correct::rejects` only.
    ///
    ///   See [`Self::correct_rejects_source`], which both this arm and the
    ///   output-collision guard read.
    ///
    /// * **Align** — constructs
    ///   [`AlignOptions`](crate::pipeline::chains::options_bag::AlignOptions)
    ///   from `--aligner::*` + `--aligner-bin` + `--ref`. Requires `--ref` to
    ///   be set.
    ///
    /// * **Zipper** — validates `MultiZipperOptions`. No `#[arg(skip)]` fields.
    ///
    /// * **Sort** — validates `MultiSortOptions`, forces
    ///   `order = TemplateCoordinate` (runall's raw-read sort always feeds
    ///   downstream group; the trailing sort `--realign` adds is switched to
    ///   coordinate order by the chain builder), resolves
    ///   `tmp_dirs` against `FGUMI_TMP_DIRS`, and — when sort is fused with
    ///   another stage — overrides an explicit `--sort::max-memory auto` to
    ///   the standalone 768 MiB default (auto-detection is not supported in a
    ///   fused chain). Finally runs the inherent
    ///   [`crate::commands::sort::SortOptions::validate_spill_settings`]
    ///   cross-field check (rejects `--sort::temp-codec zstd` with
    ///   `--sort::temp-compression 0`) before the chain builder wires the spill
    ///   compressor.
    ///
    /// * **Group** — validates `MultiGroupOptions`, then computes
    ///   `effective_strategy` / `effective_edits` via
    ///   [`crate::commands::group::GroupOptions::resolve_strategy_and_edits`].
    ///   The family-size-histogram / grouping-metrics / metrics-prefix outputs
    ///   flow through unmodified, producing the same output as standalone
    ///   `group` given the same flags.
    ///
    /// * **Simplex** / **Duplex** — validate the per-mode `Multi<X>`, then
    ///   populate the cross-cutting `#[arg(skip)]` fields
    ///   (`rejects_opts`/`stats_opts`/`read_group`/`methylation_mode`/
    ///   `reference`) from `self`.
    ///
    /// * **Codec** — rejects `--methylation-mode` up front (codec has no
    ///   methylation support), validates `MultiCodecOptions`, runs the
    ///   inherent numeric-bounds `CodecOptions::validate`, then populates
    ///   `rejects_opts`/`stats_opts`/`read_group`.
    ///
    /// * **Extract** — validates `MultiExtractRunallOptions`, runs the
    ///   inherent `ExtractRunallOptions::validate` (the 2 macro-dropped
    ///   conflicts), then the interleaved-vs-count check, template-count
    ///   validation, non-empty-read-structure check, and
    ///   `ExtractOptions::validate` (reserved-tag + store-umi-quals).
    ///
    /// * **Filter** — validates `MultiFilterOptions`. No cross-stage
    ///   rewiring is needed: filter is always terminal in a runall chain.
    ///
    /// * **Dedup** — validates `MultiDedupOptions`, runs the same flag-combination
    ///   checks as standalone `fgumi dedup`
    ///   ([`crate::commands::dedup::DedupOptions::validate_combinations`]), and
    ///   derives the metrics and family-size-histogram paths from `--all-metrics`
    ///   when they were not set. Dedup is always terminal in a runall chain.
    ///
    /// # Errors
    ///
    /// Returns `Err` if any per-stage `validate()` call fails (e.g. missing
    /// required option like `--group::strategy` or `--correct::min-distance`),
    /// if `Stage::Align` is present but `--ref` is absent, if
    /// `--methylation-mode` is combined with `Stage::Codec`, or if `stages`
    /// contains a stage `derive_stages` never emits for a runall chain (an
    /// internal-error bail naming the unexpected stage).
    pub(crate) fn build_stage_options_bag(
        &self,
        stages: &[crate::pipeline::chains::Stage],
    ) -> Result<crate::pipeline::chains::StageOptionsBag> {
        use crate::pipeline::chains::{Stage, StageOptionsBag};

        let mut bag = StageOptionsBag::default();

        for &stage in stages {
            match stage {
                Stage::Correct => {
                    let mut opts = self.correct_opts.clone().validate()?;
                    if opts.metrics.is_none() {
                        opts.metrics = self.derived_metrics_path("correct", "metrics.txt")?;
                    }
                    opts.rejects_path = self.correct_rejects_source().map(|(path, _)| path);
                    bag.correct = Some(opts);
                }

                Stage::Align => {
                    bag.aligner = Some(self.align_options()?);
                    // The fused align-and-merge runs the same per-template
                    // merge as `--start-from zipper`, so the `--zipper::*`
                    // merge rules apply to it too; Align and Zipper never share
                    // a chain, so the bag's zipper slot is free to carry them.
                    let zipper = self.zipper_opts.clone().validate()?;
                    bag.zipper = Some(zipper);
                }

                Stage::Zipper => {
                    let opts = self.zipper_opts.clone().validate()?;
                    bag.zipper = Some(opts);
                }

                Stage::Sort => {
                    // A `--realign` chain may hold two sorts (the raw-read sort and
                    // the trailing coordinate sort of the re-aligned reads); both
                    // read the one `bag.sort` (the chain builder sorts the one after
                    // realign by coordinate), so resolve and warn only once.
                    if bag.sort.is_some() {
                        continue;
                    }
                    bag.sort = Some(self.resolve_sort_options(stages)?);
                }

                Stage::Group => {
                    let mut group_opts = self.group_opts.clone().validate()?;
                    // Mirror GroupReadsByUmi::execute: compute
                    // effective_strategy / effective_edits via the shared
                    // helper. The family-size-histogram / grouping-metrics /
                    // metrics-prefix outputs flow through unmodified, same as
                    // standalone `group`.
                    let (effective_strategy, effective_edits) =
                        group_opts.resolve_strategy_and_edits();
                    group_opts.effective_strategy = effective_strategy;
                    group_opts.effective_edits = effective_edits;
                    // `--index-threshold always` asserts indexing will happen;
                    // reject it when the resolved strategy/edits can never index,
                    // matching standalone `fgumi group` (group.rs
                    // GroupReadsByUmi::validate) rather than silently ignoring it.
                    crate::commands::common::validate_index_threshold(
                        group_opts.index_threshold,
                        effective_strategy,
                        effective_edits,
                    )?;
                    // `--all-metrics` only derives `metrics_prefix` here, not
                    // `family_size_histogram`/`grouping_metrics`: the prefix's
                    // own fan-out (`write_metrics_for_chain`, group.rs) already
                    // writes the complete canonical set —
                    // `<prefix>.family_sizes.txt`, `<prefix>.grouping_metrics.txt`,
                    // `<prefix>.position_group_sizes.txt` (Task 1's pinned
                    // filenames). Deriving the other two as well would collide
                    // with (`grouping_metrics.txt`) or near-duplicate
                    // (`family_size_histogram.txt` vs. the prefix's
                    // `family_sizes.txt`) that same output. Explicit
                    // `--group::family-size-histogram` /
                    // `--group::grouping-metrics` are untouched either way —
                    // this only decides what `--all-metrics` derives.
                    if group_opts.metrics_prefix.is_none() {
                        group_opts.metrics_prefix = self.derived_metrics_prefix("group")?;
                    }
                    // `--realign` chooses each consensus read's primary inside its
                    // molecule's raw-read window, which group records (`rw`).
                    // An omitted flag is turned on; an explicit `false` contradicts
                    // `--realign` and is rejected rather than silently overridden.
                    if self.realign {
                        match self.realign_window_given.0 {
                            Some(false) => bail!(
                                "--realign requires the realign window; drop \
                                 --group::realign-window false"
                            ),
                            Some(true) => {}
                            None => {
                                log::info!("--realign implies --group::realign-window");
                                group_opts.realign_window = true;
                            }
                        }
                    }
                    bag.group = Some(group_opts);
                }

                #[cfg(feature = "consensus")]
                Stage::Simplex => {
                    let mut opts = self.simplex_opts.clone().validate()?;
                    opts.rejects_opts.clone_from(&self.rejects_opts);
                    opts.stats_opts.clone_from(&self.stats_opts);
                    opts.read_group.clone_from(&self.read_group);
                    opts.methylation_mode =
                        crate::commands::common::resolve_methylation_mode(self.methylation_mode);
                    opts.reference = self.methylation_reference();
                    opts.validate_half_mapped_rescue("--simplex::rescue-half-mapped")?;
                    if opts.rescue_half_mapped
                        && let Some(warning) = rescue_before_realign_warning(stages, "simplex")
                    {
                        log::warn!("{warning}");
                    }
                    if opts.metrics.is_none() {
                        opts.metrics = self.derived_metrics_prefix("simplex")?;
                    }
                    bag.simplex = Some(opts);
                }

                #[cfg(feature = "consensus")]
                Stage::Duplex => {
                    let mut opts = self.duplex_opts.clone().validate()?;
                    // Pre-flight the same guards the standalone `fgumi duplex` and
                    // `add_duplex` (builder.rs) apply (DuplexOptions::validate_numeric),
                    // so a degenerate config fails while the bag is assembled, before
                    // `build_for` sets up any earlier stage of the chain.
                    opts.validate_numeric()?;
                    opts.rejects_opts.clone_from(&self.rejects_opts);
                    opts.stats_opts.clone_from(&self.stats_opts);
                    opts.read_group.clone_from(&self.read_group);
                    opts.methylation_mode =
                        crate::commands::common::resolve_methylation_mode(self.methylation_mode);
                    opts.reference = self.methylation_reference();
                    if opts.rescue_half_mapped
                        && let Some(warning) = rescue_before_realign_warning(stages, "duplex")
                    {
                        log::warn!("{warning}");
                    }
                    if opts.metrics.is_none() {
                        opts.metrics = self.derived_metrics_prefix("duplex")?;
                    }
                    bag.duplex = Some(opts);
                }

                #[cfg(feature = "consensus")]
                Stage::Codec => {
                    // Codec does not support methylation calling — fail loud
                    // rather than silently dropping the flag.
                    if self.methylation_mode.is_some() {
                        bail!(
                            "--methylation-mode is not supported with codec consensus; \
                             it is valid only for simplex/duplex"
                        );
                    }
                    // Validate the `--codec::*` flags into CodecOptions, then
                    // run the numeric/semantic checks (min-reads, qual
                    // ceilings, disagreement-rate, …) that standalone `fgumi
                    // codec` runs — otherwise runall would accept degenerate
                    // configs the standalone command rejects.
                    let mut opts = self.codec_opts.clone().validate()?;
                    opts.validate()?;
                    opts.rejects_opts.clone_from(&self.rejects_opts);
                    opts.stats_opts.clone_from(&self.stats_opts);
                    opts.read_group.clone_from(&self.read_group);
                    if opts.metrics.is_none() {
                        opts.metrics = self.derived_metrics_prefix("codec")?;
                    }
                    bag.codec = Some(opts);
                }

                Stage::Extract => {
                    use crate::commands::extract::validate_template_count;

                    let opts = self.extract_opts.clone().validate()?; // -> ExtractRunallOptions
                    opts.validate()?; // the 2 macro-dropped conflicts
                    let rs = &opts.read_structures;
                    if opts.interleaved {
                        anyhow::ensure!(
                            opts.inputs.len() == 1,
                            "--extract::interleaved requires exactly one --extract::inputs; got {}",
                            opts.inputs.len()
                        );
                        anyhow::ensure!(
                            rs.len() == 2,
                            "--extract::interleaved requires exactly two \
                             --extract::read-structures; got {}",
                            rs.len()
                        );
                    } else {
                        anyhow::ensure!(
                            opts.inputs.len() == rs.len(),
                            "--extract::inputs and --extract::read-structures must have the \
                             same count"
                        );
                    }
                    validate_template_count(rs)?;
                    for (i, r) in rs.iter().enumerate() {
                        anyhow::ensure!(
                            !r.segments().is_empty(),
                            "Read structure {} is empty",
                            i + 1
                        );
                    }
                    let mut extract_options = opts.to_extract_options();
                    // The top-level `--async-reader` ("wrap the input") covers a
                    // FASTQ input too: merge it with `--extract::async-reader`,
                    // which both FASTQ decode fronts read.
                    extract_options.async_reader |= self.async_reader;
                    extract_options.validate()?; // reserved-tag + store-umi-quals
                    bag.extract = Some(extract_options);
                }

                Stage::Filter => {
                    // `--filter::rejects` / `--filter::stats` flow through the
                    // projected FilterOptions unchanged. Filter is *also* a
                    // methylation-consuming stage: `--filter::min-conversion-fraction`
                    // reads the resolved `methylation_mode` (and the `reference`),
                    // and `--filter::require-strand-methylation-agreement` /
                    // `--filter::min-methylation-depth` read the `reference`; so
                    // thread the top-level cross-stage
                    // `--methylation-mode` / `--ref` into the projected options
                    // exactly as the Simplex/Duplex arms do. This must happen
                    // before the chain builder runs `filter.validate_parameters()`
                    // (builder.rs add_filter); otherwise the fused stage sees
                    // `MethylationMode::Disabled` and rejects a legitimately-set
                    // `--methylation-mode`. (On a filter self-pair the up-front guard
                    // only lets `--methylation-mode` reach here when a methylation
                    // option is set; after a consensus stage it rejects those options,
                    // so there the injected mode and reference go unused.)
                    let mut filter_opts = self.filter_opts.clone().validate()?;
                    filter_opts.methylation_mode =
                        crate::commands::common::resolve_methylation_mode(self.methylation_mode);
                    // `methylation_reference()` yields `Some(--ref)` only when
                    // methylation is requested; leave the projected `--filter::ref`
                    // untouched otherwise (it still feeds the mapped-read NM/UQ/MD
                    // path when a user supplies it directly).
                    if let Some(reference) = self.methylation_reference() {
                        filter_opts.reference = Some(reference);
                    }
                    // Derive the filter stats path from `--all-metrics <PREFIX>` when
                    // `--filter::stats` was not set explicitly.
                    if filter_opts.stats.is_none() {
                        filter_opts.stats = self.derived_metrics_path("filter", "stats.txt")?;
                    }
                    bag.filter = Some(filter_opts);
                }

                Stage::Realign => {
                    bag.realign = Some(crate::commands::realign::RealignOptions {
                        align: self.realign_align_options(stages)?,
                        xa_max_hits: self.realign_xa_max_hits,
                        xa_max_hits_option: "--realign::xa-max-hits",
                        in_memory_reference: self.realign_in_memory_reference,
                        keep_aligner_qc_fail: self.realign_keep_aligner_qc_fail,
                    });
                }

                Stage::Dedup => {
                    if let Some(warning) = dedup_ignores_consensus_warning(self.consensus_mode) {
                        log::warn!("{warning}");
                    }
                    if let Some(warning) =
                        dedup_ignores_group_warning(self.group_opts.group_strategy)
                    {
                        log::warn!("{warning}");
                    }
                    let mut dedup_opts = self.dedup_opts.clone().validate()?;
                    // The same pre-flight checks standalone `fgumi dedup` runs
                    // (min-umi-length, --no-umi with paired, --index-threshold
                    // always), so runall accepts exactly the flags it does.
                    dedup_opts.validate_combinations()?;
                    // `--all-metrics <PREFIX>` derives the metrics file and the
                    // family-size histogram when not set explicitly. The
                    // duplication ladder is an opt-in diagnostic with its own
                    // recorder cost, so it is left to `--dedup::duplication-ladder`.
                    if dedup_opts.metrics.is_none() {
                        dedup_opts.metrics = self.derived_metrics_path("dedup", "metrics.txt")?;
                    }
                    if dedup_opts.family_size_histogram.is_none() {
                        dedup_opts.family_size_histogram =
                            self.derived_metrics_path("dedup", "family_sizes.txt")?;
                    }
                    bag.dedup = Some(dedup_opts);
                }

                // Stages runall never derives — a programming error if they appear.
                Stage::Clip
                | Stage::Downsample
                | Stage::Fastq
                | Stage::CopyUmi
                | Stage::Metrics
                | Stage::Retag => bail!(
                    "internal error: build_stage_options_bag encountered unexpected \
                     stage {stage:?} in a runall chain; this is a bug in derive_stages"
                ),
                // When built without the consensus feature, the
                // Simplex/Duplex/Codec arms above are compiled out; keep the
                // match exhaustive (mirrors validate.rs).
                #[cfg(not(feature = "consensus"))]
                Stage::Simplex | Stage::Duplex | Stage::Codec => {
                    bail!("Stage {stage:?} requires building fgumi with the `consensus` feature")
                }
            }
        }
        // A coordinate-sorted `--group::output` needs sort options even when
        // the chain has no sort stage (`--start-from group`); a chain that has
        // one shares its slot with the side sort.
        if bag.sort.is_none()
            && self.group_output.is_some()
            && self.group_output_order == Some(GroupOutputOrder::Coordinate)
            && stages.contains(&Stage::Group)
        {
            bag.sort = Some(self.resolve_sort_options(stages)?);
        }

        Ok(bag)
    }
}

/// Everything [`RunAll::plan`] decides from the arguments before the chain is
/// built: the chain spec, and the files the run reads and writes.
#[allow(clippy::struct_excessive_bools)] // each bool is a distinct decision of the plan
struct RunPlan {
    /// The chain to build: the derived stages, source, sink, option bag and
    /// side outputs, and the run-wide options. Its `command_line` is empty;
    /// the run sets it.
    pub spec: crate::pipeline::chains::ChainSpec,
    /// `--ref` is accepted only if the input turns out to be CRAM.
    pub ref_needs_cram_input: bool,
    /// Every file the chain writes, with the flag that named it.
    pub write_targets: Vec<(PathBuf, &'static str)>,
    /// Every file the chain reads, with the flag that named it.
    pub read_targets: Vec<(PathBuf, &'static str)>,
    /// Whether filter consumes `--methylation-mode` (a methylation filter that
    /// reads the mode or, with `--ref`, the reference).
    pub filter_consumes_methylation: bool,
    /// Whether the `--realign` stage re-aligns duplex consensus reads.
    pub realign_input_is_duplex: bool,
    /// What `--explain` says about the checks it could not make; empty for a run.
    pub notes: Vec<String>,
}

/// Which checks [`RunAll::plan`] may make against the filesystem.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FileChecks {
    /// A run: everything.
    All,
    /// `--explain`: nothing that needs an input, a reference or an aligner to
    /// exist. Path identities (for the collision guards) are still compared.
    None,
}

impl RunAll {
    /// Validates the arguments and decides everything the run needs before the
    /// chain is built, in the order a run checks them.
    ///
    /// # Errors
    ///
    /// Returns an error for any invalid argument combination, a missing input,
    /// or an output that collides with another output or aliases an input.
    fn plan(&self, checks: FileChecks) -> Result<RunPlan> {
        use crate::pipeline::chains::Stage;

        let mut notes = Vec::new();
        // stdin is supported: the input flows into `SourceSpec::Bam`/`Fastqs`
        // and is opened once via `InputSource::open` (BGZF/SAM auto-detected,
        // stdin-aware). runall reads the source exactly once per run, so a
        // streamed `-` works for every start stage.

        self.validate_stages()?;
        // Before anything reads an input: only a sort reads several.
        if self.input.len() > 1
            && !matches!(self.start_from, RunAllStage::Sort | RunAllStage::Extract)
        {
            self.require_input()?;
        }
        crate::pipeline::steps::source::spliced_alignment::validate_single_stdin(&self.input)?;

        if checks == FileChecks::All {
            log::info!(
                "Starting runall (--start-from {} --stop-after {})",
                self.start_from,
                self.stop_after_stage()
            );
            for input in &self.input {
                log::info!("Input: {}", input.display());
            }
            log::info!("Output: {}", self.output.display());
            if self.input.len() > 1 {
                log::info!("CRC verify: on (multiple inputs)");
            }
        }

        // Derive the ordered stage list for this (start_from, stop_after) pair.
        let stages = self.derive_stages()?;
        // A side output whose stage cannot write it is reported under its own
        // flag first, before the `--ref` checks below (which ignore it).
        self.validate_side_outputs(&stages)?;
        if checks == FileChecks::All {
            self.check_side_index_reference_lengths(&stages)?;
        }

        // `--ref` pairs with `--methylation-mode` for the consensus stages, but
        // it is also legitimately consumed *without* methylation when the
        // derived chain includes `Stage::Align` (the aligner reference) or
        // starts at `zipper` (the FASTA + `.dict` for the output BAM header),
        // or reads/writes CRAM (the codec reference).
        // For any other chain `--ref` is dead, so reject it without
        // `--methylation-mode` rather than silently ignore it. Keyed on the
        // derived chain — not the start stage — so a fused `extract`/`correct →
        // … → align` run is exempted while a non-aligning chain (e.g.
        // `correct → correct`) is not. This must run after `derive_stages()`.
        let ref_is_consumed_without_methylation = self.start_from == RunAllStage::Zipper
            || stages.contains(&Stage::Align)
            || stages.contains(&Stage::Realign)
            || (self.reference.is_some() && self.cram_consumes_reference(&stages, checks));
        let ref_needs_cram_input = !ref_is_consumed_without_methylation
            && self.reference.is_some()
            && self.methylation_mode.is_none();
        let defer_reference_validation = cfg!(feature = "cram")
            && self.input.iter().any(|path| {
                fgumi_bam_io::is_stdin_path(path) || fgumi_bam_io::is_stream_input(path)
            });
        if ref_needs_cram_input {
            // A run reads the input's first bytes to see whether it is CRAM
            // (`cram_consumes_reference`), or for stdin or a FIFO defers the
            // check until the chain reads them; `--explain` does neither, so
            // it reports what the answer would change instead of failing.
            // Without the `cram` feature, or without an input, no input can be
            // CRAM.
            if checks == FileChecks::All {
                if !defer_reference_validation {
                    bail!("--ref requires --methylation-mode to be set");
                }
            } else if !cfg!(feature = "cram") || self.input.is_empty() {
                bail!("--ref requires --methylation-mode to be set");
            } else {
                notes.push(
                    "--ref is used only if --input is CRAM; otherwise the run fails with \
                     \"--ref requires --methylation-mode to be set\""
                        .to_string(),
                );
            }
        }

        // Symmetric guard for the *other* flag: in runall, `--methylation-mode`
        // is wired into the simplex/duplex consensus stages (see the
        // `simplex_opts`/`duplex_opts` bag population in
        // `build_stage_options_bag`; codec rejects it with its own message),
        // filter's methylation filters, and a bwa-mem3 preset align
        // (conversion-aware alignment; see `align_consumes_methylation` below).
        // On a chain that reaches none of those (e.g. `group → group`,
        // `correct → sort`, or a command-mode or TAPS `bwa` align that stops
        // before consensus) it is dead — silently ignored — so reject it rather
        // than mislead.
        let chain_reaches_consensus = stages.iter().any(|s| s.is_consensus());
        // The raw-read align stage or the `--realign` stage: both align with the
        // `--aligner::*` selection, need `--ref`, and are validated alike.
        let chain_includes_align =
            stages.iter().any(|s| matches!(s, Stage::Align | Stage::Realign));
        // `--methylation-mode` on a simplex/duplex chain requires `--ref`: the
        // consensus stage consumes the FASTA (via `methylation_reference()`), and
        // the standalone contract (`--methylation-mode` doc, "requires --ref")
        // demands it. Without this guard a non-align `group → simplex` run with
        // `--methylation-mode` but no `--ref` slips through (the dead-consensus
        // guard below does not fire because the chain *does* reach consensus),
        // and `build_stage_options_bag()` then threads `methylation_mode =
        // Some(...)` with `reference = None` into the stage — deferring the
        // failure to a later, less actionable path. Codec is excluded (it
        // rejects `--methylation-mode` outright below), and align chains are
        // exempt (`validate_align_and_merge` owns the more specific message).
        let chain_uses_methylation_capable_consensus =
            stages.iter().any(|s| matches!(s, Stage::Simplex | Stage::Duplex));
        if self.methylation_mode.is_some()
            && chain_uses_methylation_capable_consensus
            && !chain_includes_align
            && self.reference.is_none()
        {
            bail!("--methylation-mode requires --ref to be set");
        }
        // Filter consumes `--methylation-mode` through its methylation filters.
        // `--filter::min-conversion-fraction` reads the resolved mode. The depth and agreement
        // masks read only the reference, which `--methylation-mode` supplies to filter from the
        // top-level `--ref` (see `methylation_reference`); with only `--filter::ref` the flag
        // does nothing for them. A filter chain keeps the flag live only in those cases —
        // otherwise `--methylation-mode` would be silently inert on the filter stage, which is
        // exactly the silent-ignore this guard rejects.
        let filter = &self.filter_opts;
        let filter_masks_set = !filter.filter_min_methylation_depth.is_empty()
            || filter.filter_require_strand_methylation_agreement;
        let filter_consumes_methylation = stages.contains(&Stage::Filter)
            && (filter.filter_min_conversion_fraction.is_some()
                || (filter_masks_set && self.reference.is_some()));
        // A consensus caller writes cu/ct only with --methylation-mode, so after a consensus
        // stage without it filter's methylation options would find no counts on any record and
        // check nothing. (A chain starting at filter may read records that already carry them.)
        if stages.contains(&Stage::Filter)
            && chain_reaches_consensus
            && self.methylation_mode.is_none()
            && (filter_masks_set || filter.filter_min_conversion_fraction.is_some())
        {
            bail!(
                "filter's methylation options (--filter::min-conversion-fraction, \
                 --filter::min-methylation-depth, --filter::require-strand-methylation-agreement) \
                 need cu/ct methylation counts, which only the simplex and duplex callers write, \
                 with --methylation-mode; set --methylation-mode and --ref"
            );
        }
        // runall cannot re-align between the consensus caller and filter (filter follows the
        // caller directly), so after a consensus stage filter reads unaligned records. Duplex
        // records carry their methylation sites in their own SEQ (the molecule's sequence) and
        // are filtered unaligned, but a single-strand consensus's sites come from the
        // reference, so on its unaligned records the methylation filters check nothing.
        if filter_consumes_methylation
            && chain_reaches_consensus
            && !stages.contains(&Stage::Duplex)
        {
            bail!(
                "filter's methylation options (--filter::min-conversion-fraction, \
                 --filter::min-methylation-depth, --filter::require-strand-methylation-agreement) \
                 need single-strand consensus records aligned to the reference, but on this chain \
                 filter reads the consensus caller's unaligned output; re-align the consensus \
                 reads, then run `runall --start-from filter` or `fgumi filter` on the aligned BAM"
            );
        }
        // `--start-from filter --realign`: filter still runs before realign, on the
        // unaligned consensus reads. `--consensus` names the input's consensus type there:
        // on single-strand input (`--consensus simplex` or `codec`) the reference-based
        // methylation options check nothing (filter counts those reads as unaligned), so
        // they are rejected as after a simplex stage. Without `--consensus` runall cannot
        // see the input's type, so it warns instead.
        if filter_consumes_methylation
            && self.realign
            && !chain_reaches_consensus
            && self.consensus_mode.is_some_and(|mode| mode != RunAllMode::Duplex)
        {
            bail!(
                "filter's methylation options (--filter::min-conversion-fraction, \
                 --filter::min-methylation-depth, --filter::require-strand-methylation-agreement) \
                 need single-strand consensus records aligned to the reference, but with \
                 --start-from filter --realign filter runs before realign, on the unaligned \
                 consensus reads; run `fgumi filter` after `fgumi realign` instead"
            );
        }
        if filter_consumes_methylation
            && self.realign
            && !chain_reaches_consensus
            && self.consensus_mode.is_none()
        {
            log::warn!(
                "with --start-from filter --realign, filter runs on the unaligned consensus \
                 reads before realign: for single-strand (simplex) consensus input its \
                 methylation options check nothing (the reads have no reference placement); \
                 run `fgumi filter` after `fgumi realign` instead, or pass --consensus duplex if \
                 the input is duplex consensus"
            );
        }
        // A preset align consumes the mode too: the bwa-mem3 presets align
        // conversion-aware (bwa-mem3 --meth, or --meth=taps). `bwa` aligns TAPS
        // plain (EM-seq is consumed only to be rejected by its validation), and
        // `--aligner::command` runs its own command with its own flags, so
        // neither consumes TAPS. The `--realign` stage aligns duplex consensus
        // plain whatever the mode (see `realign_align_options`), so it consumes
        // the mode only for other input.
        let aligns_with_methylation = stages.contains(&Stage::Align)
            || (stages.contains(&Stage::Realign) && !self.realign_input_is_duplex(&stages));
        let mode = crate::commands::common::resolve_methylation_mode(self.methylation_mode);
        let preset = self.aligner_opts.aligner_preset;
        let align_consumes_methylation =
            aligns_with_methylation && preset.is_some_and(|p| p.consumes_methylation(mode));
        // Narrower: the align actually runs conversion-aware (a bwa-mem3 preset).
        // `bwa` under EM-seq consumes the mode only to be rejected by validation.
        let align_is_conversion_aware =
            aligns_with_methylation && preset.is_some_and(|p| p.meth_flags(mode).is_some());
        let chain_consumes_methylation =
            chain_reaches_consensus || filter_consumes_methylation || align_consumes_methylation;
        if self.methylation_mode.is_some() && !chain_consumes_methylation {
            bail!(
                "--methylation-mode is consumed only by the consensus stages, filter's \
                 methylation filters (--min-conversion-fraction, --min-methylation-depth, \
                 --require-strand-methylation-agreement), and a bwa-mem3 preset align \
                 (--aligner::preset bwa-mem3 or bwa-mem3-inproc, which aligns \
                 conversion-aware; the bwa preset aligns taps reads plain, so does not \
                 consume it); it is dead on a runall chain that reaches none of them"
            );
        }

        // D12: log auto-inserted stages for extract-fed chains so users
        // understand the chain expansion rules.
        if self.start_from == RunAllStage::Extract {
            if stages.contains(&Stage::Correct) {
                log::info!(
                    "Including Stage::Correct between Extract and downstream \
                     (because --correct::umi-files or --correct::umis is set)"
                );
            }
            if stages.contains(&Stage::Align) {
                log::info!(
                    "Including Stage::Align between Extract and downstream \
                     (FASTQ source requires alignment)"
                );
            }
            if stages.contains(&Stage::Sort) && self.start_from != RunAllStage::Sort {
                let next = if stages.contains(&Stage::Dedup) { "Dedup" } else { "Group" };
                log::info!(
                    "Including Stage::Sort between Align and {next} \
                     (template-coordinate sort precedes {next})"
                );
            }
        }

        // The realign stage merges with zipper's `Consensus` reverse/revcomp sets
        // whatever `--zipper::tags-to-*` say: its primary selection relies on the
        // per-base consensus tags being reversed on the reverse strand. Those
        // options apply only to the raw-read merge (the align or zipper stage).
        if self.realign {
            let zipper = self.zipper_opts.clone().validate()?;
            let aligns_raw_reads = stages.iter().any(|s| matches!(s, Stage::Align | Stage::Zipper));
            if !zipper.tags_to_reverse.is_empty() || !zipper.tags_to_revcomp.is_empty() {
                let effect = if aligns_raw_reads {
                    "they apply only to the raw-read align/zipper stage's merge"
                } else {
                    "this run does not align raw reads, so they have no effect"
                };
                log::warn!(
                    "--zipper::tags-to-reverse / --zipper::tags-to-revcomp do not change the \
                     --realign stage, which always reverses and reverse-complements the per-base \
                     consensus tags (zipper's Consensus sets) of reverse-strand reads; {effect}"
                );
            }
            // Likewise `--zipper::keep-aligner-qc-fail`: the realign stage's merge
            // takes `--realign::keep-aligner-qc-fail` instead.
            if zipper.keep_aligner_qc_fail {
                let effect = if aligns_raw_reads {
                    "it applies only to the raw-read align/zipper stage's merge"
                } else {
                    "this run does not align raw reads, so it has no effect"
                };
                log::warn!(
                    "--zipper::keep-aligner-qc-fail does not change the --realign stage; use \
                     --realign::keep-aligner-qc-fail to keep a QC-fail flag its aligner set; \
                     {effect}"
                );
            }
        }

        // `--start-from filter --realign` cannot see whether its consensus input is
        // simplex or duplex; under `--methylation-mode` a bwa-mem3 preset re-aligns
        // conversion-aware unless `--consensus duplex` says the input is duplex.
        if self.realign
            && !chain_reaches_consensus
            && self.consensus_mode.is_none()
            && align_is_conversion_aware
        {
            // Duplex re-aligns plain, so without a filter methylation option
            // nothing would consume the mode and the guard above would reject it.
            let drop_mode = if filter_consumes_methylation {
                ""
            } else {
                " and drop --methylation-mode, which nothing else in this run consumes"
            };
            log::warn!(
                "--realign with --start-from filter and --methylation-mode re-aligns the \
                 consensus reads conversion-aware (bwa-mem3 --meth or --meth=taps), which suits \
                 simplex consensus; if the input is duplex consensus, pass --consensus duplex so \
                 it aligns with the plain preset{drop_mode}"
            );
        }

        // Duplex consensus re-aligns with the plain preset, but an `--aligner::command`
        // runs as written: if it passes bwa-mem3's `--meth`, realign aligns the duplex
        // reads bisulfite-aware anyway. The command is read as `BwaScoring::from_command`
        // reads it (the words after `mem`, up to a `|`, `;`, `&&` or `||`, without
        // interpreting shell quoting, which `fgumi realign --help` documents).
        if self.realign
            && self.realign_input_is_duplex(&stages)
            && self
                .aligner_opts
                .aligner_command
                .as_deref()
                .is_some_and(crate::aligner::command_passes_meth)
        {
            log::warn!(
                "--realign re-aligns duplex consensus reads with --aligner::command as written, \
                 and that command passes --meth: duplex reads (whose sequence is the molecule's \
                 own) should align with a standard aligner, so use a command without --meth or \
                 a preset"
            );
        }

        // Align-stage pre-flight: run `validate_align_and_merge` so that
        // aligner option conflicts (preset vs command, missing --ref,
        // --methylation-mode with AAM) are caught before the pipeline starts.
        if chain_includes_align {
            self.validate_align_and_merge(&stages, checks, &mut notes).map_err(|e| {
                if self.realign {
                    e.context(
                        "the --realign stage aligns the consensus reads with the same \
                         --aligner::* selection, --aligner-bin and --ref as the align stage",
                    )
                } else {
                    e
                }
            })?;
        }

        // Cross-stage validation: when Group feeds a consensus stage, the
        // group strategy must be compatible with the consensus mode (e.g.
        // duplex requires `--strategy paired`).
        let has_group = stages.contains(&Stage::Group);
        let has_consensus = stages.iter().any(|s| s.is_consensus());
        if has_group && has_consensus {
            let consensus_mode = self.require_consensus_mode()?;
            let group_opts = self.group_opts.clone().validate()?;
            validate_strategy_for_mode(consensus_mode, group_opts.strategy)?;
            // Log group/consensus summary banner (mirrors old fused dispatcher).
            log::info!("Strategy: {:?}, edits: {}", group_opts.strategy, group_opts.edits);
        }

        self.warn_dead_output_flags(&stages, chain_reaches_consensus);

        // Validate the input BAM exists, once every earlier guard (stage
        // ordering, --ref/--methylation-mode, align pre-flight) has already
        // passed — those checks are pure CLI-argument reasoning and should
        // fail before we require any file to be present on disk.
        // `--start-from extract` has no `--input` (FASTQ comes from
        // `--extract::inputs`, validated in `derive_source_spec`), so this is
        // conditional.
        if checks == FileChecks::All {
            for input in &self.input {
                BamIoOptions::new(input, &self.output).validate()?;
            }
            if self.input.len() > 1 {
                crate::pipeline::steps::source::spliced_alignment::validate_paths(&self.input)?;
            }
        }

        // The pieces of the ChainSpec, from the derived stages and the
        // spec-construction helpers.
        let verify_crc = match self.input.as_slice() {
            [input] => BamIoOptions::new(input, &self.output).effective_check_crc(),
            // Several inputs verify by default, streams included, as in
            // `fgumi sort`.
            [_, _, ..] => true,
            // FASTQ source: inert. Both FASTQ decode fronts resolve their CRC
            // policy from `--extract::check-crc` / `--extract::no-check-crc`
            // (see `ChainBuilder::open_fastq_source` / `build_bgzf_fastq_split`).
            [] => true,
        };
        let source = self.derive_source_spec()?;
        let sink = self.derive_sink_spec()?;
        let stage_opts = self.build_stage_options_bag(&stages)?;

        // A1: reject an --output that collides with any rejects/stats path the
        // derived chain will actually open as a *second* writer. Two writers on
        // one file silently corrupt it (see `reject_output_collisions` in
        // common.rs). Enumerate only the writer paths the bag actually wired —
        // reading them off the populated `stage_opts` so the guard fires on the
        // exact paths the chain will open. `--input`/`--unmapped` are read-only
        // and exempt here (the input-aliasing guard below covers them);
        // stdin/`-`/`/dev/null` are handled inside the guard.
        let mut write_targets: Vec<(PathBuf, &'static str)> =
            vec![(self.output.clone(), "--output")];
        // Name the flag that actually supplied correct's rejects path (see
        // `correct_rejects_source`), so the collision message points at the flag
        // the user really typed. Held in a local that outlives the borrow.
        let correct_rejects =
            stages.contains(&Stage::Correct).then(|| self.correct_rejects_source()).flatten();
        if let Some((path, label)) = &correct_rejects {
            write_targets.push((path.clone(), *label));
        }
        #[cfg(feature = "consensus")]
        {
            // Only one consensus stage is ever wired, but enumerate all three
            // uniformly; the absent bags contribute nothing.
            for rejects in [
                stage_opts.simplex.as_ref().and_then(|o| o.rejects_opts.rejects.as_ref()),
                stage_opts.duplex.as_ref().and_then(|o| o.rejects_opts.rejects.as_ref()),
                stage_opts.codec.as_ref().and_then(|o| o.rejects_opts.rejects.as_ref()),
            ]
            .into_iter()
            .flatten()
            {
                write_targets.push((rejects.clone(), "--rejects"));
            }
            for stats in [
                stage_opts.simplex.as_ref().and_then(|o| o.stats_opts.stats.as_ref()),
                stage_opts.duplex.as_ref().and_then(|o| o.stats_opts.stats.as_ref()),
                stage_opts.codec.as_ref().and_then(|o| o.stats_opts.stats.as_ref()),
            ]
            .into_iter()
            .flatten()
            {
                write_targets.push((stats.clone(), "--stats"));
            }
        }
        if let Some(filter) = stage_opts.filter.as_ref() {
            if let Some(rejects) = filter.rejects.as_ref() {
                write_targets.push((rejects.clone(), "--filter::rejects"));
            }
            if let Some(stats) = filter.stats.as_ref() {
                write_targets.push((stats.clone(), "--filter::stats"));
            }
        }

        // Metrics outputs the chain will open as writers, alongside the BAM. A
        // `--output` (or another registered path) landing on one of these would
        // let the metrics writer and the BAM writer corrupt the same file, so
        // register every *effective* metrics path (see `metrics_write_targets`).
        // These are COMPUTED paths (a prefix fanned out), so the helper hands
        // back owned `PathBuf`s.
        let metrics_targets = metrics_write_targets(&stage_opts)?;
        for (path, label) in &metrics_targets {
            write_targets.push((path.clone(), *label));
        }
        let side_outputs = self.side_outputs();
        for side in &side_outputs {
            write_targets.push((side.path.clone(), side.flag));
            if side.write_index
                && let Some((_, sidecar)) = side.index()
            {
                write_targets.push((sidecar, side.index_label()));
            }
        }
        let borrowed_write_targets: Vec<(&std::path::Path, &str)> =
            write_targets.iter().map(|(path, label)| (path.as_path(), *label)).collect();
        crate::commands::common::reject_output_collisions(&borrowed_write_targets)?;
        // A write target aliasing any file the chain reads would truncate it
        // before (or while) it is read — including a rejects path, which the
        // chain opens before the source drains.
        let read_targets = read_targets(&source, &stage_opts, self.reference.as_deref());
        crate::commands::common::reject_writes_aliasing_inputs(
            &read_targets,
            &borrowed_write_targets,
        )?;
        let read_targets: Vec<(PathBuf, &'static str)> =
            read_targets.into_iter().map(|(path, label)| (path.to_path_buf(), label)).collect();
        let realign_input_is_duplex = self.realign_input_is_duplex(&stages);

        let spec = crate::pipeline::chains::ChainSpec {
            stages,
            source,
            sink,
            stage_opts,
            threading: self.threading.clone(),
            compression: self.compression.clone(),
            scheduler: self.scheduler_opts.clone(),
            queue_memory: self.queue_memory.clone(),
            async_reader: self.async_reader,
            read_buffer: 0,
            read_streams: fgumi_bam_io::ReadStreams::Fixed(1),
            verify_crc,
            command_line: String::new(),
            side_outputs,
        };

        Ok(RunPlan {
            spec,
            ref_needs_cram_input,
            write_targets,
            read_targets,
            filter_consumes_methylation,
            realign_input_is_duplex,
            notes,
        })
    }
}

impl RunAll {
    /// `--explain`: validates the arguments without reading a file, and prints
    /// the equivalent standalone commands to stdout.
    ///
    /// # Errors
    ///
    /// Any argument error a run reports, a derived intermediate file that is one
    /// of the run's own files, or a failure writing to stdout (other than a
    /// closed pipe, which ends the output quietly).
    fn print_explanation(&self) -> Result<()> {
        use std::io::Write;

        let script = explain::script(self)?;
        let stdout = std::io::stdout();
        let mut out = stdout.lock();
        match out.write_all(script.as_bytes()).and_then(|()| out.flush()) {
            Err(e) if e.kind() == std::io::ErrorKind::BrokenPipe => Ok(()),
            result => Ok(result?),
        }
    }
}

impl Command for RunAll {
    fn execute(&self, command_line: &str) -> Result<()> {
        if self.explain {
            return self.print_explanation();
        }

        let timer = crate::logging::OperationTimer::new(&format!(
            "runall (--start-from {} --stop-after {})",
            self.start_from,
            self.stop_after_stage()
        ));

        let RunPlan { mut spec, ref_needs_cram_input, .. } = self.plan(FileChecks::All)?;
        spec.command_line = command_line.to_string();

        crate::pipeline::chains::build::build_for_with_source_validation(spec, |source_is_cram| {
            if ref_needs_cram_input && !source_is_cram {
                bail!("--ref requires --methylation-mode to be set");
            }
            Ok(())
        })?
        .run()
        .map_err(|error| {
            use crate::commands::sort::{is_key_lane_error, several_inputs_key_lane_advice};
            if !is_key_lane_error(&error) {
                return error;
            }
            // The error names `fgumi sort`'s flag, which runall spells differently.
            let error = error.context("in runall, --key-types is --sort::key-types");
            if self.input.len() > 1 {
                error.context(several_inputs_key_lane_advice("--sort::key-types"))
            } else {
                error
            }
        })?;

        timer.log_completion(0);
        log::info!("runall completed successfully");
        Ok(())
    }
}

/// Whether `path` names a standard stream or another open descriptor rather
/// than a file: `-` (via [`fgumi_bam_io::paths::is_stdout_path`]), or a
/// descriptor alias (`/dev/stdout`, `/dev/stderr`, `/dev/stdin`, `/dev/fd/N`,
/// `/proc/<pid>/fd/N`) however it is spelled or reached: through `.`, `..`
/// or doubled separators, a symlink to it, or a symlinked parent directory
/// (via [`fgumi_metrics::writer::routes_through_kernel_path`], which the
/// metrics writer uses to the same end). The null device is not one.
fn names_a_standard_stream(path: &std::path::Path) -> bool {
    fgumi_bam_io::paths::is_stdout_path(path)
        || fgumi_metrics::writer::routes_through_kernel_path(path)
}

/// Every file the derived chain reads, each labelled with the flag that named
/// it, for the write-vs-input aliasing guard. The source files come off the
/// built `source`, so this cannot drift from what the chain opens; the rest are
/// the per-stage read-only files the bag wired: the reference(s), the UMI
/// whitelists and the consensus metrics interval lists.
fn read_targets<'a>(
    source: &'a crate::pipeline::chains::SourceSpec,
    stage_opts: &'a crate::pipeline::chains::StageOptionsBag,
    reference: Option<&'a std::path::Path>,
) -> Vec<(&'a std::path::Path, &'static str)> {
    use crate::pipeline::chains::SourceSpec;

    let mut targets: Vec<(&std::path::Path, &'static str)> = match source {
        SourceSpec::Bam(path) | SourceSpec::Sam(path) => vec![(path.as_path(), "--input")],
        SourceSpec::AlignmentFiles { paths } => {
            paths.iter().map(|path| (path.as_path(), "--input")).collect()
        }
        SourceSpec::RecordStream { .. } => Vec::new(),
        SourceSpec::PairedBams { unmapped, mapped, reference: _ } => {
            vec![(mapped.as_path(), "--input"), (unmapped.as_path(), "--unmapped")]
        }
        SourceSpec::Fastqs { paths, .. } => {
            paths.iter().map(|path| (path.as_path(), "--extract::inputs")).collect()
        }
        SourceSpec::InterleavedFastq { path, .. } => vec![(path.as_path(), "--extract::inputs")],
    };
    if let Some(reference) = reference {
        targets.push((reference, "--ref"));
    }
    if let Some(filter_ref) = stage_opts.filter.as_ref().and_then(|f| f.reference.as_deref())
        && Some(filter_ref) != reference
    {
        targets.push((filter_ref, "--filter::ref"));
    }
    if let Some(correct) = stage_opts.correct.as_ref() {
        targets.extend(correct.umi_files.iter().map(|p| (p.as_path(), "--correct::umi-files")));
    }
    #[cfg(feature = "consensus")]
    for (intervals, label) in [
        (stage_opts.simplex.as_ref().and_then(|o| o.intervals.as_ref()), "--simplex::intervals"),
        (stage_opts.duplex.as_ref().and_then(|o| o.intervals.as_ref()), "--duplex::intervals"),
        (stage_opts.codec.as_ref().and_then(|o| o.intervals.as_ref()), "--codec::intervals"),
    ] {
        if let Some(path) = intervals {
            targets.push((path.as_path(), label));
        }
    }
    targets
}

/// The metrics output paths the derived chain will open as writers, for the
/// `--output` collision guard (a `--output` that lands on one of these would let
/// the metrics writer and the BAM writer corrupt the same file).
///
/// Mirrors the standalone commands' own guards (group's `execute`, the consensus
/// metrics writers). Group's `--metrics` prefix and each consensus stage's
/// `--metrics` prefix fan out to several canonical files, so these are COMPUTED
/// paths returned as owned `PathBuf`s; consensus fan-outs reuse the writers' own
/// path helpers (`{simplex,duplex}_metrics_paths`) so this never drifts from the
/// files actually written. Codec shares the duplex file set.
fn metrics_write_targets(
    stage_opts: &crate::pipeline::chains::StageOptionsBag,
) -> Result<Vec<(PathBuf, &'static str)>> {
    let mut targets: Vec<(PathBuf, &'static str)> = Vec::new();
    if let Some(metrics) = stage_opts.correct.as_ref().and_then(|c| c.metrics.as_ref()) {
        targets.push((metrics.clone(), "--correct::metrics"));
    }
    if let Some(dedup) = stage_opts.dedup.as_ref() {
        for output in dedup.metrics_outputs() {
            targets.push((output.path.to_path_buf(), output.runall_flag));
        }
    }
    if let Some(group) = stage_opts.group.as_ref() {
        if let Some(path) = group.family_size_histogram.as_ref() {
            targets.push((path.clone(), "--group::family-size-histogram"));
        }
        if let Some(path) = group.grouping_metrics.as_ref() {
            targets.push((path.clone(), "--group::grouping-metrics"));
        }
        // The `--metrics` prefix fans out to the three canonical group files
        // (see group's `write_metrics_for_chain` / `execute`).
        if let Some(prefix) = group.metrics_prefix.as_ref() {
            for path in crate::commands::group::group_metrics_paths(prefix)? {
                targets.push((path, "--group::metrics"));
            }
        }
    }
    #[cfg(feature = "consensus")]
    {
        if let Some(prefix) = stage_opts.simplex.as_ref().and_then(|o| o.metrics.as_ref()) {
            for path in crate::inline_metrics_collector::simplex_metrics_paths(prefix)? {
                targets.push((path, "--simplex::metrics"));
            }
        }
        if let Some(prefix) = stage_opts.duplex.as_ref().and_then(|o| o.metrics.as_ref()) {
            for path in crate::inline_metrics_collector::duplex_metrics_paths(prefix)? {
                targets.push((path, "--duplex::metrics"));
            }
        }
        if let Some(prefix) = stage_opts.codec.as_ref().and_then(|o| o.metrics.as_ref()) {
            for path in crate::inline_metrics_collector::duplex_metrics_paths(prefix)? {
                targets.push((path, "--codec::metrics"));
            }
        }
    }
    Ok(targets)
}

#[cfg(test)]
mod execute_tests {
    use super::*;
    use clap::Parser;

    fn run(args: &[&str]) -> anyhow::Result<()> {
        RunAll::try_parse_from(std::iter::once("runall").chain(args.iter().copied()))
            .unwrap()
            .execute("runall test")
    }

    #[test]
    fn rejects_ref_without_methylation_on_nonalign_chain() {
        let e = run(&[
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "o.bam",
            "--group::strategy",
            "adjacency",
            "--ref",
            "ref.fa",
        ])
        .unwrap_err()
        .to_string();
        assert!(e.contains("--ref requires --methylation-mode"), "got: {e}");
    }

    /// Rejects are alignment outputs too: a CRAM rejects destination consumes
    /// the reference even when the primary destination is BAM.
    #[cfg(feature = "cram")]
    #[rstest::rstest]
    #[case::filter("filter", "--filter::rejects")]
    #[case::correct("correct", "--rejects")]
    #[case::correct_stage_option("correct", "--correct::rejects")]
    fn cram_rejects_consume_reference(#[case] stage: &str, #[case] rejects_flag: &str) {
        let error = run(&[
            "--start-from",
            stage,
            "--stop-after",
            stage,
            "-i",
            "missing-input.bam",
            "-o",
            "out.bam",
            "--ref",
            "ref.fa",
            rejects_flag,
            "rejects.cram",
        ])
        .unwrap_err()
        .to_string();
        assert!(
            !error.contains("--ref requires --methylation-mode"),
            "CRAM rejects consume --ref: {error}"
        );
        assert!(error.contains("missing-input.bam"), "validation proceeds to the input: {error}");
    }

    /// With only `--filter::ref` supplying the reference, the depth and agreement masks never
    /// read `--methylation-mode`, so the dead-flag guard must reject it.
    #[rstest::rstest]
    #[case::min_methylation_depth(&["--filter::min-methylation-depth", "3"])]
    #[case::require_strand_methylation_agreement(&[
        "--filter::require-strand-methylation-agreement"
    ])]
    fn filter_mask_with_only_filter_ref_rejects_methylation_mode(#[case] option: &[&str]) {
        let mut args = vec![
            "--start-from",
            "filter",
            "--stop-after",
            "filter",
            "-i",
            "in.bam",
            "-o",
            "o.bam",
            "--filter::min-reads",
            "1",
            "--filter::ref",
            "filter_ref.fa",
            "--methylation-mode",
            "em-seq",
        ];
        args.extend_from_slice(option);
        let e = run(&args).unwrap_err().to_string();
        assert!(e.contains("dead on a runall chain"), "guard must fire: {e}");
    }

    /// A filter self-pair with `--methylation-mode` AND a methylation filter option must NOT
    /// be rejected by the dead-flag guard: each option needs the reference, which runall
    /// passes to filter only with `--methylation-mode`, and `--min-conversion-fraction` also
    /// reads the mode. The run still errors (the input path does not exist), but it must get
    /// past the guard (audit A1 / HIGH). The needle is a substring of the CURRENT guard
    /// message, so narrowing the guard back to one option makes this assertion fail.
    #[rstest::rstest]
    #[case::min_conversion_fraction(&["--filter::min-conversion-fraction", "0.5"])]
    #[case::min_methylation_depth(&["--filter::min-methylation-depth", "3"])]
    #[case::require_strand_methylation_agreement(&[
        "--filter::require-strand-methylation-agreement"
    ])]
    fn filter_methylation_option_passes_the_dead_flag_guard(#[case] option: &[&str]) {
        let mut args = vec![
            "--start-from",
            "filter",
            "--stop-after",
            "filter",
            "-i",
            "in.bam",
            "-o",
            "o.bam",
            "--filter::min-reads",
            "1",
            "--methylation-mode",
            "em-seq",
            "--ref",
            "ref.fa",
        ];
        args.extend_from_slice(option);
        let e = run(&args).unwrap_err().to_string();
        assert!(!e.contains("dead on a runall chain"), "guard wrongly fired: {e}");
        assert!(!e.contains("requires --methylation-mode to be set"), "premature reject: {e}");

        // The run above stops at the missing input, so check filter's options directly: the
        // reference reaches filter and its parameters validate.
        let mut parse_args = vec!["runall"];
        parse_args.extend_from_slice(&args);
        let r = RunAll::try_parse_from(parse_args).expect("valid args");
        let f = r
            .build_stage_options_bag(&[crate::pipeline::chains::Stage::Filter])
            .unwrap()
            .filter
            .unwrap();
        assert_eq!(f.reference.as_deref(), Some(std::path::Path::new("ref.fa")));
        f.validate_parameters().expect("filter's methylation options validate");
    }

    /// After a consensus stage filter reads the caller's unaligned output (runall cannot
    /// re-align in between). A single-strand consensus's methylation sites come from the
    /// reference, so after simplex the methylation options could check nothing: rejected. A
    /// duplex record's sites are in its own SEQ, so after duplex they are accepted (this run then
    /// stops at the missing input).
    #[rstest::rstest]
    #[case::conversion_fraction_after_simplex("simplex", &["--filter::min-conversion-fraction", "0.5"], true)]
    #[case::depth_after_simplex("simplex", &["--filter::min-methylation-depth", "3"], true)]
    #[case::agreement_after_simplex("simplex", &["--filter::require-strand-methylation-agreement"], true)]
    #[case::conversion_fraction_after_duplex("duplex", &["--filter::min-conversion-fraction", "0.5"], false)]
    #[case::depth_after_duplex("duplex", &["--filter::min-methylation-depth", "3"], false)]
    #[case::agreement_after_duplex("duplex", &["--filter::require-strand-methylation-agreement"], false)]
    fn filter_methylation_option_after_consensus(
        #[case] consensus: &str,
        #[case] option: &[&str],
        #[case] rejected: bool,
    ) {
        let strategy = if consensus == "duplex" { "paired" } else { "adjacency" };
        let mut args = vec![
            "--start-from",
            "group",
            "--stop-after",
            "filter",
            "--consensus",
            consensus,
            "--group::strategy",
            strategy,
            "-i",
            "in.bam",
            "-o",
            "o.bam",
            "--filter::min-reads",
            "1",
            "--methylation-mode",
            "em-seq",
            "--ref",
            "ref.fa",
        ];
        args.extend_from_slice(option);
        let e = run(&args).unwrap_err().to_string();
        assert_eq!(
            e.contains("need single-strand consensus records aligned to the reference"),
            rejected,
            "got: {e}"
        );
    }

    /// A consensus caller writes `cu`/`ct` only with `--methylation-mode`, so on a chain where
    /// filter follows a consensus stage without it, filter's methylation options would find no
    /// counts on any record and do nothing: rejected up front.
    #[rstest::rstest]
    #[case::depth_after_duplex("duplex", &["--filter::min-methylation-depth", "3"])]
    #[case::agreement_after_duplex("duplex", &["--filter::require-strand-methylation-agreement"])]
    #[case::conversion_fraction_after_duplex("duplex", &["--filter::min-conversion-fraction", "0.5"])]
    #[case::depth_after_simplex("simplex", &["--filter::min-methylation-depth", "3"])]
    fn filter_methylation_option_after_consensus_without_methylation_mode(
        #[case] consensus: &str,
        #[case] option: &[&str],
    ) {
        let strategy = if consensus == "duplex" { "paired" } else { "adjacency" };
        let mut args = vec![
            "--start-from",
            "group",
            "--stop-after",
            "filter",
            "--consensus",
            consensus,
            "--group::strategy",
            strategy,
            "-i",
            "in.bam",
            "-o",
            "o.bam",
            "--filter::min-reads",
            "1",
        ];
        args.extend_from_slice(option);
        let e = run(&args).unwrap_err().to_string();
        assert!(e.contains("need cu/ct methylation counts"), "got: {e}");
    }

    #[test]
    fn bare_filter_methylation_is_rejected_as_inert() {
        // Conversely, `--methylation-mode` on a filter chain with NO
        // methylation filter option set is silently inert, so the guard MUST reject it up front
        // rather than accept a no-op flag. Locks the guard against being widened too
        // far — the exact regression the gauntlet caught in the first cut of this fix.
        let e = run(&[
            "--start-from",
            "filter",
            "--stop-after",
            "filter",
            "-i",
            "in.bam",
            "-o",
            "o.bam",
            "--filter::min-reads",
            "1",
            "--methylation-mode",
            "em-seq",
        ])
        .unwrap_err()
        .to_string();
        assert!(e.contains("dead on a runall chain"), "guard should reject the inert flag: {e}");
    }

    /// On a chain that aligns but reaches neither consensus nor filter, a
    /// bwa-mem3 preset align consumes `--methylation-mode` (it aligns with
    /// bwa-mem3 `--meth` or `--meth=taps`), so the dead-flag guard lets it
    /// through and the run fails later, at the missing `.dict`. The `bwa` preset
    /// aligns TAPS plain, and a command-mode align never reads the mode (the
    /// command picks its own flags), so there the flag is dead.
    #[rstest::rstest]
    #[case::emseq_preset_aligns_bisulfite_aware(
        &["--aligner::preset", "bwa-mem3"],
        "em-seq",
        "no sequence-dictionary file"
    )]
    #[case::emseq_inproc_preset_aligns_bisulfite_aware(
        &["--aligner::preset", "bwa-mem3-inproc"],
        "em-seq",
        "no sequence-dictionary file"
    )]
    #[case::taps_preset_aligns_meth_taps(
        &["--aligner::preset", "bwa-mem3"],
        "taps",
        "no sequence-dictionary file"
    )]
    #[case::taps_inproc_preset_aligns_meth_taps(
        &["--aligner::preset", "bwa-mem3-inproc"],
        "taps",
        "no sequence-dictionary file"
    )]
    #[case::taps_bwa_preset_aligns_plain(&["--aligner::preset", "bwa"], "taps", "dead on a runall chain")]
    #[case::taps_command_mode_ignores_it(
        &["--aligner::command", "bwa-mem3 mem --meth=taps -p {ref} /dev/stdin"],
        "taps",
        "dead on a runall chain"
    )]
    #[case::emseq_command_mode_ignores_it(
        &["--aligner::command", "bwa-mem3 mem --meth -p {ref} /dev/stdin"],
        "em-seq",
        "dead on a runall chain"
    )]
    // `bwa` under EM-seq is consumed (to be rejected by its validation, which
    // runs after the `.dict` check), not dead.
    #[case::emseq_bwa_preset_is_not_dead(
        &["--aligner::preset", "bwa"],
        "em-seq",
        "no sequence-dictionary file"
    )]
    fn align_chain_consumes_methylation_mode_for_bwa_mem3_presets(
        #[case] aligner: &[&str],
        #[case] mode: &str,
        #[case] expected: &str,
    ) {
        let mut args = vec![
            "--start-from",
            "align",
            "--stop-after",
            "sort",
            "-i",
            "in.bam",
            "-o",
            "o.bam",
            "--ref",
            "ref.fa",
            "--methylation-mode",
            mode,
        ];
        args.extend_from_slice(aligner);
        let e = run(&args).unwrap_err().to_string();
        assert!(e.contains(expected), "expected {expected:?}; got: {e}");
    }

    #[test]
    fn rejects_stop_after_align_at_clap_layer() {
        // StopAfter has no `align` variant → clap rejects it before execute().
        assert!(
            RunAll::try_parse_from([
                "runall",
                "--start-from",
                "align",
                "--stop-after",
                "align",
                "-i",
                "i.bam",
                "-o",
                "o.bam"
            ])
            .is_err()
        );
    }
}

#[cfg(test)]
mod source_tests {
    use super::*;
    use crate::pipeline::chains::SourceSpec;
    use clap::Parser;

    fn parse(args: &[&str]) -> RunAll {
        RunAll::try_parse_from(std::iter::once("runall").chain(args.iter().copied())).unwrap()
    }

    #[test]
    fn bam_start_uses_input() {
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
        ]);
        assert!(matches!(r.derive_source_spec().unwrap(), SourceSpec::Bam(_)));
    }

    #[test]
    fn extract_start_rejects_input() {
        let r = parse(&[
            "--start-from",
            "extract",
            "--stop-after",
            "extract",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--extract::inputs",
            "r1.fq",
            "--extract::read-structures",
            "+T",
            "--extract::sample",
            "s",
            "--extract::library",
            "l",
        ]);
        let err = r.derive_source_spec().unwrap_err().to_string();
        assert!(err.contains("--extract::inputs instead of"), "got: {err}");
    }

    #[test]
    fn zipper_start_requires_unmapped_and_ref() {
        let r = parse(&[
            "--start-from",
            "zipper",
            "--stop-after",
            "zipper",
            "-i",
            "mapped.bam",
            "-o",
            "out.bam",
        ]);
        assert!(r.derive_source_spec().unwrap_err().to_string().contains("--unmapped is required"));
    }
}

#[cfg(test)]
mod derive_tests {
    use super::*;
    use crate::assigner::Strategy;
    use crate::pipeline::chains::Stage;
    use RunAllStage::*;
    use rstest::rstest;

    #[rstest]
    // ── self-pairs ──
    #[case::extract_only(Extract, Extract, false, None, vec![Stage::Extract])]
    #[case::correct_only(Correct, Correct, false, None, vec![Stage::Correct])]
    #[case::sort_only(Sort, Sort, false, None, vec![Stage::Sort])]
    #[case::group_only(Group, Group, false, None, vec![Stage::Group])]
    #[case::filter_only(Filter, Filter, false, None, vec![Stage::Filter])]
    // ── extract-fed fan-out ──
    #[case::extract_to_group_no_umi(
        Extract, Group, false, None,
        vec![Stage::Extract, Stage::Align, Stage::Sort, Stage::Group])]
    #[case::extract_to_group_with_umi(
        Extract, Group, true, None,
        vec![Stage::Extract, Stage::Correct, Stage::Align, Stage::Sort, Stage::Group])]
    #[case::extract_to_zipper_allowed(
        Extract, Zipper, false, None,
        vec![Stage::Extract, Stage::Align])] // §6: ALLOW; align satisfies a zipper stop
    #[case::extract_to_simplex(
        Extract, Consensus, false, Some(RunAllMode::Simplex),
        vec![Stage::Extract, Stage::Align, Stage::Sort, Stage::Group, Stage::Simplex])]
    // ── correct-fed ──
    #[case::correct_to_sort(
        Correct, Sort, false, None,
        vec![Stage::Correct, Stage::Align, Stage::Sort])]
    // ── sort/group/consensus fed ──
    #[case::sort_to_group(Sort, Group, false, None, vec![Stage::Sort, Stage::Group])]
    #[case::sort_to_duplex(
        Sort, Consensus, false, Some(RunAllMode::Duplex),
        vec![Stage::Sort, Stage::Group, Stage::Duplex])]
    #[case::group_to_codec(
        Group, Consensus, false, Some(RunAllMode::Codec),
        vec![Stage::Group, Stage::Codec])]
    #[case::group_to_consensus_to_filter(
        Group, Filter, false, Some(RunAllMode::Simplex),
        vec![Stage::Group, Stage::Simplex, Stage::Filter])]
    // ── consensus self-pair: NO Stage::Group (already MI-tagged) ──
    #[case::consensus_self_pair(
        Consensus, Consensus, false, Some(RunAllMode::Simplex),
        vec![Stage::Simplex])]
    // ── zipper start ──
    #[case::zipper_to_sort(Zipper, Sort, false, None, vec![Stage::Zipper, Stage::Sort])]
    // ── dedup branch: sort feeds dedup, never group/consensus ──
    #[case::dedup_only(Dedup, Dedup, false, None, vec![Stage::Dedup])]
    #[case::sort_to_dedup(Sort, Dedup, false, None, vec![Stage::Sort, Stage::Dedup])]
    #[case::zipper_to_dedup(
        Zipper, Dedup, false, None, vec![Stage::Zipper, Stage::Sort, Stage::Dedup])]
    #[case::align_to_dedup(
        AlignAndMerge, Dedup, false, None, vec![Stage::Align, Stage::Sort, Stage::Dedup])]
    #[case::correct_to_dedup(
        Correct, Dedup, false, None,
        vec![Stage::Correct, Stage::Align, Stage::Sort, Stage::Dedup])]
    #[case::extract_to_dedup_no_umi(
        Extract, Dedup, false, None,
        vec![Stage::Extract, Stage::Align, Stage::Sort, Stage::Dedup])]
    #[case::extract_to_dedup_with_umi(
        Extract, Dedup, true, None,
        vec![Stage::Extract, Stage::Correct, Stage::Align, Stage::Sort, Stage::Dedup])]
    #[case::dedup_ignores_consensus_mode(
        Sort, Dedup, false, Some(RunAllMode::Simplex), vec![Stage::Sort, Stage::Dedup])]
    fn derive_stages_matches_spec(
        #[case] start: RunAllStage,
        #[case] stop: RunAllStage,
        #[case] wants_correct: bool,
        #[case] mode: Option<RunAllMode>,
        #[case] expected: Vec<Stage>,
    ) {
        let got = derive_stages_for(start, stop, wants_correct, mode).expect("derives");
        assert_eq!(got, expected);
    }

    #[rstest]
    #[case::extract_correct_no_umi(Extract, Correct, false, None)]
    fn derive_stages_errors(
        #[case] start: RunAllStage,
        #[case] stop: RunAllStage,
        #[case] wants_correct: bool,
        #[case] mode: Option<RunAllMode>,
    ) {
        let err = derive_stages_for(start, stop, wants_correct, mode).unwrap_err().to_string();
        assert!(err.contains("--correct::umi-files or --correct::umis"), "got: {err}");
    }

    #[rstest]
    #[case::backwards(Group, Sort)]
    #[case::dedup_backwards_to_sort(Dedup, Sort)]
    #[case::dedup_backwards_to_extract(Dedup, Extract)]
    fn validate_stages_rejects_backwards(#[case] start: RunAllStage, #[case] stop: RunAllStage) {
        let err = validate_stages_for(start, stop).unwrap_err().to_string();
        assert!(err.contains(&format!("--start-from {start} comes after")), "got: {err}");
    }

    /// `dedup` is an alternative to the group → consensus → filter branch: a
    /// chain that starts on one branch and stops on the other is rejected with
    /// a message naming the rule, even where the shared ordinal would allow it.
    #[rstest]
    #[case::group_to_dedup(Group, Dedup)]
    #[case::consensus_to_dedup(Consensus, Dedup)]
    #[case::filter_to_dedup(Filter, Dedup)]
    #[case::dedup_to_group(Dedup, Group)]
    #[case::dedup_to_consensus(Dedup, Consensus)]
    #[case::dedup_to_filter(Dedup, Filter)]
    fn validate_stages_rejects_crossing_the_dedup_branch(
        #[case] start: RunAllStage,
        #[case] stop: RunAllStage,
    ) {
        let err = validate_stages_for(start, stop).unwrap_err().to_string();
        assert!(
            err.contains("dedup is an alternative to the group → consensus → filter branch"),
            "got: {err}"
        );
    }

    /// `--group::strategy` on a dedup chain is warned about (it has no effect);
    /// without it, no warning.
    #[rstest]
    #[case::none(None, None)]
    #[case::edit(Some(Strategy::Edit), Some("--group::strategy has no effect"))]
    fn dedup_ignores_group_warning_names_the_flag(
        #[case] strategy: Option<Strategy>,
        #[case] expected: Option<&str>,
    ) {
        let got = dedup_ignores_group_warning(strategy);
        match expected {
            None => assert!(got.is_none(), "got: {got:?}"),
            Some(needle) => {
                let got = got.expect("a warning");
                assert!(got.contains(needle) && got.contains("--dedup::strategy"), "got: {got}");
            }
        }
    }

    /// `--consensus` on a dedup chain is warned about (it has no effect); no
    /// `--consensus`, no warning.
    #[rstest]
    #[case::none(None, None)]
    #[case::simplex(Some(RunAllMode::Simplex), Some("--consensus simplex has no effect"))]
    fn dedup_ignores_consensus_warning_names_the_flag(
        #[case] consensus: Option<RunAllMode>,
        #[case] expected: Option<&str>,
    ) {
        let got = dedup_ignores_consensus_warning(consensus);
        match expected {
            Some(needle) => assert!(got.as_deref().is_some_and(|w| w.contains(needle)), "{got:?}"),
            None => assert_eq!(got, None),
        }
    }

    #[rstest]
    fn validate_stages_accepts_every_dedup_start(
        #[values(Extract, Correct, AlignAndMerge, Zipper, Sort, Dedup)] start: RunAllStage,
    ) {
        validate_stages_for(start, Dedup).expect("a dedup chain from an upstream start is valid");
    }

    #[rstest]
    #[case::duplex_needs_paired(RunAllMode::Duplex, Strategy::Adjacency, true)]
    #[case::duplex_paired_ok(RunAllMode::Duplex, Strategy::Paired, false)]
    #[case::simplex_paired_rejected(RunAllMode::Simplex, Strategy::Paired, true)]
    #[case::simplex_adjacency_ok(RunAllMode::Simplex, Strategy::Adjacency, false)]
    fn strategy_for_mode(#[case] mode: RunAllMode, #[case] strat: Strategy, #[case] is_err: bool) {
        assert_eq!(validate_strategy_for_mode(mode, strat).is_err(), is_err);
    }
}

#[cfg(test)]
mod bag_tests {
    use super::*;
    use crate::assigner::Strategy;
    use crate::commands::sort::SortOrderArg;
    use crate::pipeline::chains::Stage;
    use clap::Parser;

    fn parse(args: &[&str]) -> RunAll {
        RunAll::try_parse_from(std::iter::once("runall").chain(args.iter().copied())).unwrap()
    }

    /// The per-stage forms of the consensus flags fgbio's duplex / CODEC callers
    /// cannot honor are gone from `runall` too, so they fail to parse instead
    /// of being accepted and ignored; `--duplex::trim` and the simplex forms
    /// remain.
    #[rstest::rstest]
    #[case::duplex_min_consensus_base_quality("--duplex::min-consensus-base-quality", false)]
    #[case::codec_min_consensus_base_quality("--codec::min-consensus-base-quality", false)]
    #[case::codec_trim("--codec::trim", false)]
    #[case::duplex_trim("--duplex::trim", true)]
    #[case::simplex_trim("--simplex::trim", true)]
    #[case::simplex_min_consensus_base_quality("--simplex::min-consensus-base-quality", true)]
    fn consensus_flags_parse_only_where_honored(#[case] flag: &str, #[case] parses: bool) {
        let value = if flag.ends_with("trim") { "true" } else { "30" };
        let args = [
            "runall",
            "--start-from",
            "group",
            "--stop-after",
            "consensus",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            flag,
            value,
        ];
        match RunAll::try_parse_from(args) {
            Ok(_) => assert!(parses, "{flag} must be rejected"),
            Err(err) => {
                assert!(!parses, "{flag} must parse: {err}");
                assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument, "{err}");
            }
        }
    }

    /// The runall forms of zipper knobs the chain never reads fail to parse
    /// rather than being accepted and ignored.
    #[rstest::rstest]
    #[case::buffer("--zipper::buffer")]
    #[case::bwa_chunk_size("--zipper::bwa-chunk-size")]
    fn runall_rejects_dead_zipper_flags(#[case] flag: &str) {
        let err = RunAll::try_parse_from([
            "runall",
            "--start-from",
            "zipper",
            "--stop-after",
            "zipper",
            "-i",
            "mapped.bam",
            "--unmapped",
            "unmapped.bam",
            "--ref",
            "ref.fa",
            "-o",
            "out.bam",
            flag,
            "99",
        ])
        .expect_err("the flag must be rejected");
        assert_eq!(err.kind(), clap::error::ErrorKind::UnknownArgument, "{flag}: {err}");
    }

    #[test]
    fn sort_order_is_forced_template_coordinate() {
        let r = parse(&[
            "--start-from",
            "sort",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--sort::order",
            "coordinate",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Sort, Stage::Group]).unwrap();
        assert_eq!(bag.sort.unwrap().order, SortOrderArg::TemplateCoordinate);
    }

    #[test]
    fn group_effective_strategy_resolved() {
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--group::edits",
            "1",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Group]).unwrap();
        let g = bag.group.unwrap();
        assert_eq!(g.effective_strategy, Strategy::Adjacency);
        assert_eq!(g.effective_edits, 1);
    }

    #[test]
    fn filter_receives_top_level_methylation_and_ref() {
        // A fused chain that reaches filter must thread the top-level
        // --methylation-mode / --ref into the filter stage exactly as the
        // Simplex/Duplex arms do; otherwise the chain builder's
        // `filter.validate_parameters()` sees MethylationMode::Disabled and
        // rejects a legitimately-set --methylation-mode (audit A1 / HIGH).
        let r = parse(&[
            "--start-from",
            "filter",
            "--stop-after",
            "filter",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--filter::min-reads",
            "1",
            "--filter::min-conversion-fraction",
            "0.5",
            "--methylation-mode",
            "em-seq",
            "--ref",
            "ref.fa",
        ]);
        let f = r.build_stage_options_bag(&[Stage::Filter]).unwrap().filter.unwrap();
        assert_eq!(f.methylation_mode, fgumi_consensus::MethylationMode::EmSeq);
        assert_eq!(f.reference.as_deref(), Some(std::path::Path::new("ref.fa")));
    }

    #[test]
    fn filter_without_methylation_leaves_mode_disabled() {
        // Without --methylation-mode the injected mode stays Disabled and the
        // top-level --ref is not forced onto the filter stage (methylation_reference
        // returns None), so a non-methylation filter chain is unaffected.
        let r = parse(&[
            "--start-from",
            "filter",
            "--stop-after",
            "filter",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--filter::min-reads",
            "1",
        ]);
        let f = r.build_stage_options_bag(&[Stage::Filter]).unwrap().filter.unwrap();
        assert_eq!(f.methylation_mode, fgumi_consensus::MethylationMode::Disabled);
        assert_eq!(f.reference, None);
    }

    #[test]
    fn filter_ref_flag_supplies_reference_when_no_top_level_ref() {
        // When methylation is requested but only the projected `--filter::ref`
        // is given (no top-level `--ref`), `methylation_reference()` returns None,
        // so the injection leaves the projected reference in place rather than
        // clobbering it — the alternative reference source stays usable.
        let r = parse(&[
            "--start-from",
            "filter",
            "--stop-after",
            "filter",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--filter::min-reads",
            "1",
            "--filter::min-conversion-fraction",
            "0.5",
            "--filter::ref",
            "filter_ref.fa",
            "--methylation-mode",
            "em-seq",
        ]);
        let f = r.build_stage_options_bag(&[Stage::Filter]).unwrap().filter.unwrap();
        assert_eq!(f.methylation_mode, fgumi_consensus::MethylationMode::EmSeq);
        assert_eq!(f.reference.as_deref(), Some(std::path::Path::new("filter_ref.fa")));
    }

    #[test]
    fn fused_sort_max_memory_auto_is_overridden_to_fixed() {
        let r = parse(&[
            "--start-from",
            "sort",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--sort::max-memory",
            "auto",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Sort, Stage::Group]).unwrap();
        assert!(matches!(
            bag.sort.unwrap().max_memory,
            crate::commands::common::MemoryLimit::Fixed(_)
        ));
    }

    #[test]
    fn sort_rejects_zstd_with_zero_temp_compression() {
        // The inherent `SortOptions::validate_spill_settings` cross-field check
        // must run in the runall sort branch, rejecting the invalid zstd/level-0 pairing before
        // the chain builder wires the spill compressor (rather than failing
        // lazily on the first spill).
        let r = parse(&[
            "--start-from",
            "sort",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--sort::temp-codec",
            "zstd",
            "--sort::temp-compression",
            "0",
        ]);
        let Err(err) = r.build_stage_options_bag(&[Stage::Sort, Stage::Group]) else {
            panic!("expected --sort::temp-codec zstd + --sort::temp-compression 0 to be rejected");
        };
        let err = err.to_string();
        assert!(
            err.contains("--temp-compression 0 is only supported with --temp-codec bgzf"),
            "got: {err}"
        );
    }

    #[cfg(feature = "consensus")]
    #[test]
    fn codec_rejects_methylation_mode() {
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "consensus",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--consensus",
            "codec",
            "--codec::min-reads",
            "1",
            "--methylation-mode",
            "em-seq",
        ]);
        let Err(err) = r.build_stage_options_bag(&[Stage::Codec]) else {
            panic!("expected --methylation-mode + codec to be rejected");
        };
        let err = err.to_string();
        assert!(err.contains("not supported with codec consensus"), "got: {err}");
    }

    #[cfg(not(feature = "consensus"))]
    #[test]
    fn consensus_stages_rejected_without_consensus_feature() {
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
        ]);
        for stage in [Stage::Simplex, Stage::Duplex, Stage::Codec] {
            let Err(err) = r.build_stage_options_bag(&[stage]) else {
                panic!("expected {stage:?} to be rejected without the consensus feature");
            };
            let err = err.to_string();
            assert!(err.contains("requires building fgumi with the `consensus` feature"));
        }
    }

    // ── `--all-metrics` fill-in (Task 13) ──────────────────────────────────
    //
    // These exercise `build_stage_options_bag` directly rather than the full
    // pipeline: no BAM I/O, no pipeline execution, so they cannot trip the
    // pre-existing T1 inline-metrics-tap bug the integration-level
    // `all_metrics_fills_in_every_applicable_stage_present_in_the_chain` test
    // (`tests/integration/test_group_metrics_fused_parity.rs`) had to route
    // around (see that test's doc comment) — they instead give direct,
    // deterministic coverage of every stage arm's fill-in line, including
    // `Stage::Duplex`, which the integration test cannot exercise safely.

    /// `--all-metrics` derives ONLY `metrics_prefix` for group —
    /// `family_size_histogram`/`grouping_metrics` are left `None` (fix
    /// round 1: deriving those too collided with, or near-duplicated,
    /// `metrics_prefix`'s own fan-out; see the `Stage::Group` arm's
    /// comment in `build_stage_options_bag`). The stage name is appended to the
    /// whole prefix, dots kept, and a trailing separator is dropped (`all/` →
    /// `all.group`, not a hidden `all/.group`).
    #[rstest::rstest]
    #[case::plain("all", "all.group")]
    #[case::trailing_separator("all/", "all.group")]
    #[case::dotted_with_trailing_separator("dir/all.v1/", "dir/all.v1.group")]
    fn all_metrics_fills_only_group_metrics_prefix(#[case] prefix: &str, #[case] expected: &str) {
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--all-metrics",
            prefix,
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Group]).unwrap();
        let g = bag.group.unwrap();
        assert_eq!(g.family_size_histogram, None);
        assert_eq!(g.grouping_metrics, None);
        assert_eq!(g.metrics_prefix.unwrap().as_os_str(), expected);
    }

    /// An `--all-metrics` prefix that names no file is rejected while the options bag is
    /// built, before any stage runs, rather than deriving dot-named metrics files.
    #[rstest::rstest]
    #[case::cur_dir(".")]
    #[case::parent_dir("out/..")]
    #[case::root("/")]
    fn all_metrics_rejects_a_prefix_that_names_no_file(#[case] prefix: &str) {
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--all-metrics",
            prefix,
        ]);
        let Err(err) = r.build_stage_options_bag(&[Stage::Group]) else {
            panic!("--all-metrics {prefix} must be rejected");
        };
        assert_eq!(
            err.to_string(),
            format!(
                "output prefix '{prefix}' does not name a file: it must end in a file name \
                 (e.g. `out` or `dir/out`), not `.`, `..` or a root"
            )
        );
    }

    #[test]
    fn all_metrics_never_overwrites_an_explicit_group_metrics_prefix() {
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--group::metrics",
            "explicit",
            "--all-metrics",
            "all",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Group]).unwrap();
        assert_eq!(bag.group.unwrap().metrics_prefix, Some(PathBuf::from("explicit")));
    }

    #[test]
    fn all_metrics_fills_correct_metrics() {
        let r = parse(&[
            "--start-from",
            "correct",
            "--stop-after",
            "correct",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--correct::min-distance",
            "1",
            "--correct::umis",
            "AAAA",
            "--all-metrics",
            "all",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Correct]).unwrap();
        assert_eq!(bag.correct.unwrap().metrics, Some(PathBuf::from("all.correct.metrics.txt")));
    }

    /// Build the correct bag for `--start-from correct --stop-after <stop>`
    /// with the given optional top-level `--rejects` and `--correct::rejects`,
    /// returning the `rejects_path` the chain's correct step will open.
    fn correct_rejects_path(
        stop: &str,
        top_level: Option<&str>,
        per_stage: Option<&str>,
    ) -> Option<PathBuf> {
        let mut args = vec![
            "--start-from",
            "correct",
            "--stop-after",
            stop,
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--correct::min-distance",
            "1",
            "--correct::umis",
            "AAAA",
        ];
        if let Some(path) = top_level {
            args.extend(["--rejects", path]);
        }
        if let Some(path) = per_stage {
            args.extend(["--correct::rejects", path]);
        }
        let r = parse(&args);
        r.build_stage_options_bag(&[Stage::Correct]).unwrap().correct.unwrap().rejects_path
    }

    /// A chained correct (here feeding align/zipper) must honor
    /// `--correct::rejects`: the fused chain wires the same 2-output rejects
    /// step the self-pair does, so dropping it silently lost a requested file.
    #[test]
    fn chained_correct_honors_per_stage_rejects() {
        assert_eq!(
            correct_rejects_path("zipper", None, Some("umi_rejects.bam")),
            Some(PathBuf::from("umi_rejects.bam"))
        );
    }

    /// On a chained run the top-level `--rejects` belongs to the consensus
    /// stage, so it must not be routed into correct (two writers on one file),
    /// with or without a `--correct::rejects` alongside it.
    #[test]
    fn chained_correct_ignores_top_level_rejects() {
        assert_eq!(correct_rejects_path("zipper", Some("rejects.bam"), None), None);
        assert_eq!(
            correct_rejects_path("zipper", Some("rejects.bam"), Some("umi_rejects.bam")),
            Some(PathBuf::from("umi_rejects.bam"))
        );
    }

    /// The self-pair keeps its documented precedence: top-level `--rejects`
    /// first, falling back to `--correct::rejects`.
    #[test]
    fn self_pair_correct_prefers_top_level_rejects() {
        assert_eq!(
            correct_rejects_path("correct", Some("rejects.bam"), Some("umi_rejects.bam")),
            Some(PathBuf::from("rejects.bam"))
        );
        assert_eq!(
            correct_rejects_path("correct", None, Some("umi_rejects.bam")),
            Some(PathBuf::from("umi_rejects.bam"))
        );
    }

    #[test]
    fn all_metrics_fills_filter_stats() {
        let r = parse(&[
            "--start-from",
            "filter",
            "--stop-after",
            "filter",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--filter::min-reads",
            "1",
            "--all-metrics",
            "all",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Filter]).unwrap();
        assert_eq!(bag.filter.unwrap().stats, Some(PathBuf::from("all.filter.stats.txt")));
    }

    /// The `runall` arguments of a `--start-from dedup --stop-after dedup` run, plus `extra`.
    fn dedup_args<'a>(extra: &[&'a str]) -> Vec<&'a str> {
        let mut args =
            vec!["--start-from", "dedup", "--stop-after", "dedup", "-i", "in.bam", "-o", "out.bam"];
        args.extend_from_slice(extra);
        args
    }

    /// Every `--dedup::*` flag reaches the bag's dedup options, and an omitted one
    /// keeps standalone `fgumi dedup`'s default.
    #[test]
    fn dedup_flags_reach_the_stage_options() {
        use fgumi_umi::IndexThreshold;
        let defaults = parse(&dedup_args(&[])).build_stage_options_bag(&[Stage::Dedup]).unwrap();
        let defaults = defaults.dedup.expect("dedup slot filled");
        assert_eq!(defaults.strategy, Strategy::Adjacency);
        assert_eq!(defaults.edits, 1);
        assert_eq!(defaults.min_map_q, 0);
        assert!(!defaults.remove_duplicates);
        assert_eq!(defaults.ladder_interval, 1_000_000);
        assert!(defaults.metrics.is_none());

        let r = parse(&dedup_args(&[
            "--dedup::strategy",
            "edit",
            "--dedup::edits",
            "2",
            "--dedup::min-umi-length",
            "3",
            "--dedup::min-map-q",
            "20",
            "--dedup::remove-duplicates",
            "--dedup::include-unmapped",
            "--dedup::include-invalid-umis",
            "--dedup::include-non-pf-reads",
            "--dedup::index-threshold",
            "never",
            "--dedup::metrics",
            "m.txt",
            "--dedup::family-size-histogram",
            "h.txt",
            "--dedup::duplication-ladder",
            "l.txt",
            "--dedup::ladder-interval",
            "7",
            "--dedup::sample",
            "s1",
        ]));
        let dedup = r.build_stage_options_bag(&[Stage::Dedup]).unwrap().dedup.unwrap();
        assert_eq!(dedup.strategy, Strategy::Edit);
        assert_eq!(dedup.edits, 2);
        assert_eq!(dedup.min_umi_length, Some(3));
        assert_eq!(dedup.min_map_q, 20);
        assert!(dedup.remove_duplicates);
        assert!(dedup.include_unmapped);
        assert!(dedup.include_invalid_umis);
        assert!(dedup.include_non_pf_reads);
        assert_eq!(dedup.index_threshold, IndexThreshold::Never);
        assert_eq!(dedup.metrics, Some(PathBuf::from("m.txt")));
        assert_eq!(dedup.family_size_histogram, Some(PathBuf::from("h.txt")));
        assert_eq!(dedup.duplication_ladder, Some(PathBuf::from("l.txt")));
        assert_eq!(dedup.ladder_interval, 7);
        assert_eq!(dedup.sample.as_deref(), Some("s1"));

        let no_umi = parse(&dedup_args(&["--dedup::no-umi"]));
        assert!(no_umi.build_stage_options_bag(&[Stage::Dedup]).unwrap().dedup.unwrap().no_umi);
    }

    /// runall's dedup options equal standalone `fgumi dedup`'s for the same
    /// flags, field for field (compared through `Debug`), with every flag set and
    /// with none: a generated mapping that drops, renames or hard-codes a field
    /// fails here, including fields added later.
    #[rstest::rstest]
    #[case::none(&[])]
    #[case::all(&[
        "strategy", "edit", "edits", "2", "min-umi-length", "3", "min-map-q", "20",
        "remove-duplicates", "true", "include-unmapped", "true", "include-invalid-umis", "true",
        "include-non-pf-reads", "true", "index-threshold", "never", "metrics", "m.txt",
        "family-size-histogram", "h.txt", "duplication-ladder", "l.txt", "ladder-interval", "7",
        "sample", "s1", "verify", "true",
    ])]
    #[case::no_umi(&["no-umi", "true"])]
    fn dedup_options_match_standalone_dedup(#[case] flag_values: &[&str]) {
        use clap::Parser as _;
        let pairs: Vec<(&str, &str)> =
            flag_values.chunks(2).map(|pair| (pair[0], pair[1])).collect();
        let runall_flags: Vec<String> =
            pairs.iter().flat_map(|(f, v)| [format!("--dedup::{f}"), (*v).to_string()]).collect();
        let standalone_flags: Vec<String> =
            pairs.iter().flat_map(|(f, v)| [format!("--{f}"), (*v).to_string()]).collect();

        let runall_args: Vec<&str> = runall_flags.iter().map(String::as_str).collect();
        let bag_dedup =
            parse(&dedup_args(&runall_args)).build_stage_options_bag(&[Stage::Dedup]).unwrap();
        let standalone = crate::commands::dedup::MarkDuplicates::try_parse_from(
            ["dedup", "-i", "in.bam", "-o", "out.bam"]
                .into_iter()
                .chain(standalone_flags.iter().map(String::as_str)),
        )
        .unwrap();
        assert_eq!(format!("{:?}", bag_dedup.dedup.unwrap()), format!("{:?}", standalone.opts));
    }

    /// runall's dedup stage rejects the same flag combinations standalone
    /// `fgumi dedup` does, before any file is opened.
    #[rstest::rstest]
    #[case::no_umi_with_paired(
        &["--dedup::no-umi", "--dedup::strategy", "paired"],
        "--no-umi cannot be used with --strategy paired"
    )]
    #[case::index_threshold_always_with_identity(
        &["--dedup::strategy", "identity", "--dedup::index-threshold", "always"],
        "--index-threshold always cannot be honoured with --strategy identity"
    )]
    #[case::zero_min_umi_length(
        &["--dedup::min-umi-length", "0"],
        "--min-umi-length must be at least 1"
    )]
    fn dedup_rejects_the_standalone_invalid_combinations(
        #[case] extra: &[&str],
        #[case] needle: &str,
    ) {
        let r = parse(&dedup_args(extra));
        let Err(err) = r.build_stage_options_bag(&[Stage::Dedup]) else {
            panic!("{extra:?} must be rejected");
        };
        let err = format!("{err:#}");
        assert!(err.contains(needle), "expected {needle:?} in: {err}");
    }

    /// `--all-metrics` derives dedup's metrics file and family-size histogram,
    /// never overrides an explicit flag, and leaves the opt-in ladder alone.
    #[rstest::rstest]
    #[case::derived(&[], "all.dedup.metrics.txt", "all.dedup.family_sizes.txt")]
    #[case::explicit_wins(&["--dedup::metrics", "mine.txt"], "mine.txt",
        "all.dedup.family_sizes.txt")]
    fn all_metrics_fills_dedup_metrics(
        #[case] extra: &[&str],
        #[case] metrics: &str,
        #[case] histogram: &str,
    ) {
        let mut args = dedup_args(extra);
        args.extend(["--all-metrics", "all"]);
        let dedup = parse(&args).build_stage_options_bag(&[Stage::Dedup]).unwrap().dedup.unwrap();
        assert_eq!(dedup.metrics, Some(PathBuf::from(metrics)));
        assert_eq!(dedup.family_size_histogram, Some(PathBuf::from(histogram)));
        assert!(dedup.duplication_ladder.is_none());
    }

    /// Dedup's metrics outputs are registered for the `--output` collision guard.
    #[test]
    fn metrics_write_targets_registers_dedup_outputs() {
        let r = parse(&dedup_args(&[
            "--dedup::metrics",
            "m.txt",
            "--dedup::family-size-histogram",
            "h.txt",
            "--dedup::duplication-ladder",
            "l.txt",
        ]));
        let bag = r.build_stage_options_bag(&[Stage::Dedup]).unwrap();
        let targets: Vec<(String, &str)> = metrics_write_targets(&bag)
            .unwrap()
            .into_iter()
            .map(|(path, label)| (path.display().to_string(), label))
            .collect();
        assert_eq!(
            targets,
            vec![
                ("m.txt".to_string(), "--dedup::metrics"),
                ("h.txt".to_string(), "--dedup::family-size-histogram"),
                ("l.txt".to_string(), "--dedup::duplication-ladder"),
            ]
        );
    }

    #[cfg(feature = "consensus")]
    #[test]
    fn all_metrics_fills_each_consensus_stages_metrics_prefix() {
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "consensus",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "paired",
            "--consensus",
            "duplex",
            "--duplex::min-reads",
            "1,1,0",
            "--simplex::min-reads",
            "1",
            "--codec::min-reads",
            "1",
            "--all-metrics",
            "all",
        ]);
        assert_eq!(
            r.build_stage_options_bag(&[Stage::Simplex]).unwrap().simplex.unwrap().metrics,
            Some(PathBuf::from("all.simplex"))
        );
        assert_eq!(
            r.build_stage_options_bag(&[Stage::Duplex]).unwrap().duplex.unwrap().metrics,
            Some(PathBuf::from("all.duplex"))
        );
        assert_eq!(
            r.build_stage_options_bag(&[Stage::Codec]).unwrap().codec.unwrap().metrics,
            Some(PathBuf::from("all.codec"))
        );
    }

    // ── metrics_write_targets: the --output collision guard registers EVERY
    //    effective metrics path (group + consensus prefix fan-outs, correct),
    //    not just rejects/stats. A `--output` on any of these would let two
    //    writers corrupt one file, so all must be visible to
    //    `reject_output_collisions`.

    /// Collect just the paths `metrics_write_targets` returns, as strings.
    fn target_paths(bag: &crate::pipeline::chains::StageOptionsBag) -> Vec<String> {
        metrics_write_targets(bag)
            .unwrap()
            .into_iter()
            .map(|(p, _)| p.display().to_string())
            .collect()
    }

    #[test]
    fn metrics_write_targets_empty_when_no_metrics_requested() {
        // A plain group run with no metrics flags registers no metrics targets.
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Group]).unwrap();
        assert!(metrics_write_targets(&bag).unwrap().is_empty());
    }

    #[test]
    fn metrics_write_targets_registers_correct_metrics() {
        let r = parse(&[
            "--start-from",
            "correct",
            "--stop-after",
            "correct",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--correct::min-distance",
            "1",
            "--correct::umis",
            "AAAA",
            "--all-metrics",
            "all",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Correct]).unwrap();
        assert_eq!(target_paths(&bag), vec!["all.correct.metrics.txt".to_string()]);
    }

    #[test]
    fn metrics_write_targets_registers_the_group_prefix_fanout() {
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--all-metrics",
            "all",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Group]).unwrap();
        // The `--metrics` prefix (`all.group`) fans out to all three canonical
        // group files — each must be registered so `--output` cannot land on one.
        assert_eq!(
            target_paths(&bag),
            vec![
                "all.group.family_sizes.txt".to_string(),
                "all.group.grouping_metrics.txt".to_string(),
                "all.group.position_group_sizes.txt".to_string(),
            ]
        );
    }

    #[test]
    fn metrics_write_targets_registers_explicit_group_metrics_flags() {
        // Explicit `--group::family-size-histogram` / `--group::grouping-metrics`
        // are separate outputs from the `--metrics` prefix and must also register.
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--group::family-size-histogram",
            "fs.txt",
            "--group::grouping-metrics",
            "gm.txt",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Group]).unwrap();
        assert_eq!(target_paths(&bag), vec!["fs.txt".to_string(), "gm.txt".to_string()]);
    }

    #[cfg(feature = "consensus")]
    #[test]
    fn metrics_write_targets_registers_the_simplex_prefix_fanout() {
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "consensus",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "paired",
            "--consensus",
            "simplex",
            "--simplex::min-reads",
            "1",
            "--all-metrics",
            "all",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Simplex]).unwrap();
        assert_eq!(
            target_paths(&bag),
            vec![
                "all.simplex.family_sizes.txt".to_string(),
                "all.simplex.umi_counts.txt".to_string(),
                "all.simplex.simplex_yield_metrics.txt".to_string(),
                "all.simplex.simplex_qc.pdf".to_string(),
            ]
        );
    }

    #[cfg(feature = "consensus")]
    #[test]
    fn metrics_write_targets_registers_the_duplex_prefix_fanout_superset() {
        // Duplex (and codec, which shares the writer) fans out to the full set,
        // including the conditional `duplex_umi_counts.txt` — the guard registers
        // the superset so a colliding `--output` is rejected regardless.
        let r = parse(&[
            "--start-from",
            "group",
            "--stop-after",
            "consensus",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--group::strategy",
            "paired",
            "--consensus",
            "duplex",
            "--duplex::min-reads",
            "1,1,0",
            "--all-metrics",
            "all",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Duplex]).unwrap();
        assert_eq!(
            target_paths(&bag),
            vec![
                "all.duplex.family_sizes.txt".to_string(),
                "all.duplex.duplex_family_sizes.txt".to_string(),
                "all.duplex.umi_counts.txt".to_string(),
                "all.duplex.duplex_umi_counts.txt".to_string(),
                "all.duplex.duplex_yield_metrics.txt".to_string(),
                "all.duplex.duplex_qc.pdf".to_string(),
            ]
        );
    }

    #[test]
    fn all_metrics_never_overwrites_an_explicit_correct_metrics_flag() {
        let r = parse(&[
            "--start-from",
            "correct",
            "--stop-after",
            "correct",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--correct::min-distance",
            "1",
            "--correct::umis",
            "AAAA",
            "--correct::metrics",
            "explicit.txt",
            "--all-metrics",
            "all",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Correct]).unwrap();
        assert_eq!(bag.correct.unwrap().metrics, Some(PathBuf::from("explicit.txt")));
    }

    #[test]
    fn all_metrics_leaves_a_stage_absent_from_the_chain_untouched() {
        // `--all-metrics` is set and `--correct::*` is fully configured, but
        // this call only asks for `Stage::Filter` — chain-scoped fill-in must
        // not populate `bag.correct` at all (it is never even visited).
        let r = parse(&[
            "--start-from",
            "correct",
            "--stop-after",
            "filter",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--correct::min-distance",
            "1",
            "--correct::umis",
            "AAAA",
            "--filter::min-reads",
            "1",
            "--all-metrics",
            "all",
        ]);
        let bag = r.build_stage_options_bag(&[Stage::Filter]).unwrap();
        assert!(
            bag.correct.is_none(),
            "a stage not passed to build_stage_options_bag is untouched"
        );
        assert_eq!(bag.filter.unwrap().stats, Some(PathBuf::from("all.filter.stats.txt")));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runallstage_ord_is_linear() {
        assert!(RunAllStage::Extract.ord() < RunAllStage::Correct.ord());
        assert!(RunAllStage::Correct.ord() < RunAllStage::AlignAndMerge.ord());
        assert!(RunAllStage::AlignAndMerge.ord() < RunAllStage::Zipper.ord());
        assert!(RunAllStage::Zipper.ord() < RunAllStage::Sort.ord());
        assert!(RunAllStage::Sort.ord() < RunAllStage::Group.ord());
        assert!(RunAllStage::Group.ord() < RunAllStage::Consensus.ord());
        assert!(RunAllStage::Consensus.ord() < RunAllStage::Filter.ord());
        // Dedup branches off after sort, sharing group's rank.
        assert!(RunAllStage::Sort.ord() < RunAllStage::Dedup.ord());
        assert_eq!(RunAllStage::Dedup.ord(), RunAllStage::Group.ord());
    }

    #[test]
    fn stopafter_maps_to_runallstage_minus_align() {
        // StopAfter has exactly RunAllStage minus AlignAndMerge; every StopAfter
        // round-trips to a RunAllStage that is NOT AlignAndMerge.
        for stop in [
            StopAfter::Extract,
            StopAfter::Correct,
            StopAfter::Zipper,
            StopAfter::Sort,
            StopAfter::Group,
            StopAfter::Consensus,
            StopAfter::Filter,
            StopAfter::Dedup,
        ] {
            let s: RunAllStage = stop.into();
            assert_ne!(s, RunAllStage::AlignAndMerge);
        }
    }

    /// The reverse of `stopafter_maps_to_runallstage_minus_align`: every
    /// `RunAllStage` variant EXCEPT `AlignAndMerge` has a corresponding
    /// `StopAfter` variant that round-trips back to it via `RunAllStage::from`.
    ///
    /// Enumerates all `RunAllStage` variants in a fixed array and maps each to
    /// its `StopAfter` counterpart through an EXHAUSTIVE match (no wildcard
    /// arm) — so if a new `RunAllStage` variant is ever added without also
    /// adding a matching `StopAfter` variant (and updating this match), this
    /// test fails to compile rather than silently passing.
    #[test]
    fn every_runallstage_except_align_has_a_stopafter() {
        let variants = [
            RunAllStage::Extract,
            RunAllStage::Correct,
            RunAllStage::AlignAndMerge,
            RunAllStage::Zipper,
            RunAllStage::Sort,
            RunAllStage::Group,
            RunAllStage::Consensus,
            RunAllStage::Filter,
            RunAllStage::Dedup,
        ];
        for stage in variants {
            let stop_after: Option<StopAfter> = match stage {
                RunAllStage::Extract => Some(StopAfter::Extract),
                RunAllStage::Correct => Some(StopAfter::Correct),
                RunAllStage::AlignAndMerge => None,
                RunAllStage::Zipper => Some(StopAfter::Zipper),
                RunAllStage::Sort => Some(StopAfter::Sort),
                RunAllStage::Group => Some(StopAfter::Group),
                RunAllStage::Consensus => Some(StopAfter::Consensus),
                RunAllStage::Filter => Some(StopAfter::Filter),
                RunAllStage::Dedup => Some(StopAfter::Dedup),
            };
            match stop_after {
                Some(stop) => {
                    assert_eq!(
                        RunAllStage::from(stop),
                        stage,
                        "{stage} should round-trip through its StopAfter counterpart"
                    );
                }
                None => {
                    assert_eq!(
                        stage,
                        RunAllStage::AlignAndMerge,
                        "only AlignAndMerge should have no StopAfter counterpart"
                    );
                }
            }
        }
    }

    #[test]
    fn display_matches_cli_values() {
        assert_eq!(RunAllStage::AlignAndMerge.to_string(), "align");
        assert_eq!(RunAllStage::Consensus.to_string(), "consensus");
        assert_eq!(RunAllMode::Simplex.to_string(), "simplex");
    }

    /// Drift guard: the hand-written `Display` impls must agree with the CLI
    /// value names clap derives from `#[derive(ValueEnum)]` + the
    /// `rename_all = "kebab-case"` / `#[clap(name = ...)]` attributes. Error
    /// messages use `Display`, so a variant whose `Display` string diverged
    /// from what the flag actually accepts would name a value the user cannot
    /// type. This pins the two together for every variant.
    #[test]
    fn display_matches_clap_value_names() {
        use clap::ValueEnum;
        for stage in [
            RunAllStage::Extract,
            RunAllStage::Correct,
            RunAllStage::AlignAndMerge,
            RunAllStage::Zipper,
            RunAllStage::Sort,
            RunAllStage::Group,
            RunAllStage::Consensus,
            RunAllStage::Filter,
            RunAllStage::Dedup,
        ] {
            let clap_name = stage.to_possible_value().expect("stage is a real value-enum variant");
            assert_eq!(
                stage.to_string(),
                clap_name.get_name(),
                "RunAllStage::{stage:?} Display drifted from its clap value name"
            );
        }
        for mode in [RunAllMode::Simplex, RunAllMode::Codec, RunAllMode::Duplex] {
            let clap_name = mode.to_possible_value().expect("mode is a real value-enum variant");
            assert_eq!(
                mode.to_string(),
                clap_name.get_name(),
                "RunAllMode::{mode:?} Display drifted from its clap value name"
            );
        }
    }

    #[test]
    fn validate_with_rejects_start_after_stop() {
        assert!(RunAllStage::Group.validate_with(RunAllStage::Sort).is_err());
        assert!(RunAllStage::Sort.validate_with(RunAllStage::Group).is_ok());
    }
}

#[cfg(test)]
mod realign_tests {
    use super::*;
    use crate::commands::sort::SortOrderArg;
    use crate::pipeline::chains::Stage;
    use clap::Parser;
    use fgumi_consensus::MethylationMode;
    use rstest::rstest;

    fn parse(args: &[&str]) -> RunAll {
        RunAll::try_parse_from(std::iter::once("runall").chain(args.iter().copied())).unwrap()
    }

    /// `runall <args> -i in.bam -o out.bam`.
    fn parse_io(args: &[&str]) -> RunAll {
        let mut all = args.to_vec();
        all.extend_from_slice(&["-i", "in.bam", "-o", "out.bam"]);
        parse(&all)
    }

    #[rstest]
    #[case::consensus_self_pair(
        &["--start-from", "consensus", "--stop-after", "consensus", "--consensus", "simplex"],
        vec![Stage::Simplex, Stage::Realign, Stage::Sort]
    )]
    #[case::group_to_consensus(
        &["--start-from", "group", "--stop-after", "consensus", "--consensus", "duplex"],
        vec![Stage::Group, Stage::Duplex, Stage::Realign, Stage::Sort]
    )]
    #[case::sort_to_consensus(
        &["--start-from", "sort", "--stop-after", "consensus", "--consensus", "codec"],
        vec![Stage::Sort, Stage::Group, Stage::Codec, Stage::Realign, Stage::Sort]
    )]
    fn realign_after_consensus_chain(#[case] args: &[&str], #[case] expected: Vec<Stage>) {
        let mut args = args.to_vec();
        args.push("--realign");
        assert_eq!(parse_io(&args).derive_stages().unwrap(), expected);
    }

    #[rstest]
    #[case::filter_self_pair(
        &["--start-from", "filter", "--stop-after", "filter"],
        vec![Stage::Filter, Stage::Realign, Stage::Sort]
    )]
    #[case::consensus_to_filter(
        &["--start-from", "consensus", "--stop-after", "filter", "--consensus", "simplex"],
        vec![Stage::Simplex, Stage::Filter, Stage::Realign, Stage::Sort]
    )]
    #[case::group_to_filter(
        &["--start-from", "group", "--stop-after", "filter", "--consensus", "simplex"],
        vec![Stage::Group, Stage::Simplex, Stage::Filter, Stage::Realign, Stage::Sort]
    )]
    fn realign_after_filter_chain(#[case] args: &[&str], #[case] expected: Vec<Stage>) {
        let mut args = args.to_vec();
        args.push("--realign");
        assert_eq!(parse_io(&args).derive_stages().unwrap(), expected);
    }

    /// `--realign` re-aligns consensus reads, so a run that stops before
    /// consensus is rejected.
    #[rstest]
    #[case::group("group", "group")]
    #[case::sort("sort", "sort")]
    #[case::sort_to_group("sort", "group")]
    #[case::correct("correct", "correct")]
    fn realign_rejected_when_run_ends_before_consensus(#[case] start: &str, #[case] stop: &str) {
        let r = parse_io(&["--start-from", start, "--stop-after", stop, "--realign"]);
        let err = r.derive_stages().unwrap_err().to_string();
        assert!(err.contains("--realign"), "got: {err}");
        assert!(err.contains("consensus or filter"), "got: {err}");
    }

    /// With `--realign`, filter's methylation filters follow the same rule as without it:
    /// accepted after duplex consensus (its sites are in its own SEQ), rejected after
    /// simplex (its sites come from the reference, which unaligned reads lack).
    #[rstest]
    #[case::duplex_agreement("duplex", &["--filter::require-strand-methylation-agreement"], None)]
    #[case::duplex_conversion("duplex", &["--filter::min-conversion-fraction", "0.5"], None)]
    #[case::simplex_agreement(
        "simplex",
        &["--filter::require-strand-methylation-agreement"],
        Some("aligned to the reference")
    )]
    #[case::simplex_conversion(
        "simplex",
        &["--filter::min-conversion-fraction", "0.5"],
        Some("aligned to the reference")
    )]
    fn realign_methylation_filters_follow_non_realign_rule(
        #[case] consensus: &str,
        #[case] option: &[&str],
        #[case] expected_err: Option<&str>,
    ) {
        let mut args = vec![
            "runall",
            "--start-from",
            "group",
            "--stop-after",
            "filter",
            "--consensus",
            consensus,
            "--group::strategy",
            if consensus == "duplex" { "paired" } else { "adjacency" },
            "--filter::min-reads",
            "1",
            "--methylation-mode",
            "em-seq",
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
            "--realign",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
        ];
        args.extend_from_slice(option);
        let result = RunAll::try_parse_from(args).unwrap().execute("runall test");
        let err = result.err().map(|e| format!("{e:#}")).unwrap_or_default();
        // Accepted: validation of the methylation options passes, and the run
        // fails later, on the missing sequence dictionary of the absent `--ref`.
        let msg = expected_err.unwrap_or("no sequence-dictionary file found next to --ref");
        assert!(err.contains(msg), "got: {err}");
    }

    #[rstest]
    #[case::with_realign(true)]
    #[case::without_realign(false)]
    fn realign_enables_group_window(#[case] realign: bool) {
        let mut args = vec![
            "--start-from",
            "group",
            "--stop-after",
            "consensus",
            "--consensus",
            "simplex",
            "--group::strategy",
            "adjacency",
            "--simplex::min-reads",
            "1",
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
        ];
        if realign {
            args.push("--realign");
        }
        let r = parse_io(&args);
        let stages = r.derive_stages().unwrap();
        let bag = r.build_stage_options_bag(&stages).unwrap();
        assert_eq!(bag.group.unwrap().realign_window, realign);
        assert_eq!(bag.realign.is_some(), realign);
    }

    /// `--realign` needs group's window: an omitted `--group::realign-window` is
    /// turned on, an explicit `true` stays on, and an explicit `false` is an error
    /// rather than silently overridden. Without `--realign` the flag is used as given.
    #[rstest]
    #[case::realign_omitted(true, None, Ok(true))]
    #[case::realign_explicit_true(true, Some("true"), Ok(true))]
    #[case::realign_explicit_false(true, Some("false"), Err("drop --group::realign-window false"))]
    #[case::no_realign_omitted(false, None, Ok(false))]
    #[case::no_realign_explicit_true(false, Some("true"), Ok(true))]
    #[case::no_realign_explicit_false(false, Some("false"), Ok(false))]
    fn realign_resolves_explicit_group_window(
        #[case] realign: bool,
        #[case] window: Option<&str>,
        #[case] expected: Result<bool, &str>,
    ) {
        let mut args = vec![
            "--start-from",
            "group",
            "--stop-after",
            "consensus",
            "--consensus",
            "simplex",
            "--group::strategy",
            "adjacency",
            "--simplex::min-reads",
            "1",
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
        ];
        if realign {
            args.push("--realign");
        }
        if let Some(value) = window {
            args.extend_from_slice(&["--group::realign-window", value]);
        }
        let r = parse_io(&args);
        assert_eq!(r.realign_window_given, RealignWindowGiven(window.map(|v| v == "true")));
        let stages = r.derive_stages().unwrap();
        let got = r.build_stage_options_bag(&stages).map(|bag| bag.group.unwrap().realign_window);
        match (got, expected) {
            (Ok(on), Ok(want)) => assert_eq!(on, want),
            (Err(e), Err(needle)) => {
                let msg = format!("{e:#}");
                assert!(msg.contains(needle), "{msg}");
                assert!(msg.contains("--realign requires the realign window"), "{msg}");
            }
            (got, want) => panic!("got {got:?}, want {want:?}"),
        }
    }

    /// The realign stage reuses the `--aligner::*` selection, `--ref` and
    /// `--aligner-bin`, and takes `--realign::xa-max-hits`.
    #[test]
    fn realign_bag_carries_aligner_and_xa_max_hits() {
        let r = parse_io(&[
            "--start-from",
            "consensus",
            "--stop-after",
            "consensus",
            "--consensus",
            "simplex",
            "--simplex::min-reads",
            "1",
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
            "--aligner-bin",
            "/opt/bwa-mem3",
            "--realign",
            "--realign::xa-max-hits",
            "20,300",
        ]);
        let stages = r.derive_stages().unwrap();
        let realign = r.build_stage_options_bag(&stages).unwrap().realign.unwrap();
        assert_eq!(realign.align.reference, PathBuf::from("ref.fa"));
        assert_eq!(realign.align.aligner_bin, Some(PathBuf::from("/opt/bwa-mem3")));
        assert_eq!(realign.align.aligner.preset, Some(crate::aligner::AlignerPreset::BwaMem3));
        assert_eq!(
            realign.xa_max_hits,
            Some(crate::commands::realign::XaMaxHits { primary: 20, alt: 300 })
        );
        assert_eq!(realign.xa_max_hits_option, "--realign::xa-max-hits");
    }

    /// An `--aligner::command` runs as written, so one passing `--meth` would
    /// re-align duplex consensus bisulfite-aware: runall warns; a command
    /// without it, or simplex input, does not.
    #[rstest]
    #[case::duplex_meth("duplex", "bwa-mem3 mem --meth -p {ref} /dev/stdin", true)]
    #[case::duplex_meth_chemistry("duplex", "bwa-mem3 mem --meth=emseq -p {ref} /dev/stdin", true)]
    #[case::duplex_plain("duplex", "bwa-mem3 mem -p {ref} /dev/stdin", false)]
    #[case::simplex_meth("simplex", "bwa-mem3 mem --meth -p {ref} /dev/stdin", false)]
    fn realign_warns_on_duplex_meth_command(
        #[case] consensus: &str,
        #[case] command: &str,
        #[case] warns: bool,
    ) {
        use crate::commands::common::test_log_capture::{capture_logs, captured};

        let (strategy, min_reads) = if consensus == "duplex" {
            ("paired", "--duplex::min-reads")
        } else {
            ("adjacency", "--simplex::min-reads")
        };
        let r = parse_io(&[
            "--start-from",
            "group",
            "--stop-after",
            "consensus",
            "--consensus",
            consensus,
            "--group::strategy",
            strategy,
            min_reads,
            "1",
            "--ref",
            "ref.fa",
            "--aligner::command",
            command,
            "--realign",
        ]);
        let _session = capture_logs();
        // Fails later, past the warning, on the missing reference.
        let err = format!("{:#}", r.execute("runall test").expect_err("no ref.fa"));
        assert!(err.contains(PAST_VALIDATION), "{err}");
        let warned = captured().iter().any(|line| line.contains("and that command passes --meth"));
        assert_eq!(warned, warns);
    }

    /// Under `--methylation-mode` (EM-seq or TAPS), the realign stage aligns
    /// duplex consensus reads with the plain preset (their SEQ is the molecule's
    /// sequence) and simplex consensus reads, which keep their conversions,
    /// conversion-aware; the raw-read align stage keeps the mode either way.
    /// With `--start-from filter`, `--consensus` says what the input consensus is.
    #[rstest]
    #[case::simplex(&[
        "--start-from", "group", "--stop-after", "consensus", "--consensus", "simplex",
        "--group::strategy", "adjacency", "--simplex::min-reads", "1",
    ], true, false)]
    #[case::duplex(&[
        "--start-from", "group", "--stop-after", "consensus", "--consensus", "duplex",
        "--group::strategy", "paired", "--duplex::min-reads", "1",
    ], false, false)]
    #[case::duplex_with_raw_align(&[
        "--start-from", "align", "--stop-after", "consensus", "--consensus", "duplex",
        "--group::strategy", "paired", "--duplex::min-reads", "1",
    ], false, true)]
    #[case::simplex_with_raw_align(&[
        "--start-from", "align", "--stop-after", "consensus", "--consensus", "simplex",
        "--group::strategy", "adjacency", "--simplex::min-reads", "1",
    ], true, true)]
    #[case::filter_duplex(&[
        "--start-from", "filter", "--stop-after", "filter", "--consensus", "duplex",
        "--filter::min-reads", "1",
    ], false, false)]
    #[case::filter_unspecified(&[
        "--start-from", "filter", "--stop-after", "filter", "--filter::min-reads", "1",
    ], true, false)]
    fn realign_aligns_duplex_consensus_without_meth(
        #[case] args: &[&str],
        #[case] realign_keeps_mode: bool,
        #[case] aligns_raw_reads: bool,
        #[values(("em-seq", MethylationMode::EmSeq), ("taps", MethylationMode::Taps))] mode: (
            &str,
            MethylationMode,
        ),
    ) {
        let (mode_arg, mode) = mode;
        let mut args = args.to_vec();
        args.extend_from_slice(&[
            "--methylation-mode",
            mode_arg,
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
            "--realign",
        ]);
        let r = parse_io(&args);
        let stages = r.derive_stages().unwrap();
        let bag = r.build_stage_options_bag(&stages).unwrap();
        let realign_mode = if realign_keeps_mode { mode } else { MethylationMode::Disabled };
        assert_eq!(bag.realign.unwrap().align.aligner.methylation_mode, realign_mode);
        let align_mode = aligns_raw_reads.then_some(mode);
        assert_eq!(bag.aligner.map(|a| a.aligner.methylation_mode), align_mode);
    }

    /// `--start-from filter --realign` cannot tell simplex from duplex input, so
    /// when a bwa-mem3 preset would re-align conversion-aware it warns to pass
    /// `--consensus duplex` for duplex input; an `--aligner::command` runs as
    /// written and `--consensus` settles it, so neither warns. Nor does the `bwa`
    /// preset, which aligns TAPS plain and is rejected for EM-seq. When no filter
    /// methylation option consumes `--methylation-mode`, the warning also says to
    /// drop it, since the duplex re-align leaves it unused
    /// (`start_from_filter_realign_methylation_mode_dead_on_duplex` shows the
    /// guard rejecting `--consensus duplex` without that).
    ///
    /// `warns` is `None` when nothing is warned, else `Some(advises_drop)`.
    #[rstest]
    #[case::emseq_preset("em-seq", &["--aligner::preset", "bwa-mem3"], Some(true))]
    #[case::taps_preset("taps", &["--aligner::preset", "bwa-mem3"], Some(true))]
    #[case::taps_preset_methylation_filter(
        "taps",
        &["--aligner::preset", "bwa-mem3", "--filter::min-methylation-depth", "1"],
        Some(false)
    )]
    #[case::taps_duplex(
        "taps",
        &["--aligner::preset", "bwa-mem3", "--consensus", "duplex",
          "--filter::min-methylation-depth", "1"],
        None
    )]
    #[case::taps_command(
        "taps",
        &["--aligner::command", "bwa-mem3 mem --meth=taps -p {ref} /dev/stdin",
          "--filter::min-methylation-depth", "1"],
        None
    )]
    #[case::emseq_command(
        "em-seq",
        &["--aligner::command", "bwa-mem3 mem --meth -p {ref} /dev/stdin",
          "--filter::min-methylation-depth", "1"],
        None
    )]
    #[case::taps_bwa_preset(
        "taps",
        &["--aligner::preset", "bwa", "--filter::min-methylation-depth", "1"],
        None
    )]
    // Consumed by the align (which its validation rejects, after the `.dict`
    // check this test stops at), so it needs no filter option to pass the guard.
    #[case::emseq_bwa_preset("em-seq", &["--aligner::preset", "bwa"], None)]
    fn start_from_filter_realign_warns_when_input_type_is_unknown(
        #[case] mode: &str,
        #[case] extra: &[&str],
        #[case] warns: Option<bool>,
    ) {
        use crate::commands::common::test_log_capture::{capture_logs, captured};

        let mut args = vec![
            "--start-from",
            "filter",
            "--stop-after",
            "filter",
            "--filter::min-reads",
            "1",
            "--methylation-mode",
            mode,
            "--ref",
            "ref.fa",
            "--realign",
        ];
        args.extend_from_slice(extra);
        let r = parse_io(&args);
        let _session = capture_logs();
        let err = format!("{:#}", r.execute("runall test").expect_err("no ref.fa"));
        assert!(err.contains(PAST_VALIDATION), "{err}");
        let warning = captured()
            .into_iter()
            .find(|line| line.contains("pass --consensus duplex so it aligns"));
        let advises_drop = warning.map(|line| {
            line.contains("and drop --methylation-mode, which nothing else in this run consumes")
        });
        assert_eq!(advises_drop, warns);
    }

    /// A `--sort::order` the user passed that the chain's sorts override is
    /// warned about, naming the order each sort actually uses; one that every
    /// sort uses is not, and neither is the default order (not passed), which
    /// runall overrides on every `--realign` chain.
    #[rstest]
    #[case::raw_sort_only(&[Stage::Sort, Stage::Group, Stage::Simplex], SortOrderArg::Coordinate,
        true, Some("runall forces template-coordinate sort order for its sort step"))]
    #[case::raw_sort_matches(
        &[Stage::Sort, Stage::Group], SortOrderArg::TemplateCoordinate, true, None
    )]
    #[case::trailing_sort_only(&[Stage::Simplex, Stage::Realign, Stage::Sort],
        SortOrderArg::Queryname, true,
        Some("with --realign runall sorts the re-aligned consensus reads by coordinate"))]
    #[case::trailing_sort_matches(
        &[Stage::Filter, Stage::Realign, Stage::Sort], SortOrderArg::Coordinate, true, None
    )]
    #[case::both_sorts(
        &[Stage::Sort, Stage::Group, Stage::Simplex, Stage::Realign, Stage::Sort],
        SortOrderArg::Coordinate,
        true,
        Some("sorts the raw reads in template-coordinate order and, with --realign, the \
              re-aligned consensus reads by coordinate")
    )]
    #[case::default_trailing_sort_only(
        &[Stage::Simplex, Stage::Realign, Stage::Sort], SortOrderArg::TemplateCoordinate, false,
        None
    )]
    #[case::default_both_sorts(
        &[Stage::Sort, Stage::Group, Stage::Simplex, Stage::Realign, Stage::Sort],
        SortOrderArg::TemplateCoordinate,
        false,
        None
    )]
    #[case::default_raw_sort_only(
        &[Stage::Sort, Stage::Group], SortOrderArg::TemplateCoordinate, false, None
    )]
    fn sort_order_override_warning_names_the_orders_used(
        #[case] stages: &[Stage],
        #[case] order: SortOrderArg,
        #[case] explicit: bool,
        #[case] expected: Option<&str>,
    ) {
        let got = sort_order_override_warning(stages, order, explicit, false);
        match expected {
            Some(needle) => assert!(got.as_deref().is_some_and(|w| w.contains(needle)), "{got:?}"),
            None => assert_eq!(got, None),
        }
    }

    /// With a coordinate-sorted side output, an overridden `--sort::order
    /// coordinate` warning says the side output is sorted by coordinate; a
    /// matching order still draws no warning.
    #[rstest]
    #[case::raw_sort_coordinate(&[Stage::Sort, Stage::Group, Stage::Simplex],
        SortOrderArg::Coordinate,
        Some("for its sort step; the --group::output side output is sorted by coordinate"))]
    #[case::both_sorts_queryname(
        &[Stage::Sort, Stage::Group, Stage::Simplex, Stage::Realign, Stage::Sort],
        SortOrderArg::Queryname,
        Some("re-aligned consensus reads by coordinate; the --group::output side output is \
              sorted by coordinate (--group::output-order coordinate)")
    )]
    #[case::raw_sort_matches(
        &[Stage::Sort, Stage::Group, Stage::Simplex], SortOrderArg::TemplateCoordinate, None
    )]
    #[case::side_sort_only(&[Stage::Group, Stage::Simplex, Stage::Filter],
        SortOrderArg::TemplateCoordinate,
        Some("applies to no sort in this chain; the --group::output side output is sorted by \
              coordinate"))]
    #[case::side_sort_only_coordinate(
        &[Stage::Group, Stage::Simplex, Stage::Filter], SortOrderArg::Coordinate, None
    )]
    fn sort_order_override_warning_names_a_coordinate_side_output(
        #[case] stages: &[Stage],
        #[case] order: SortOrderArg,
        #[case] expected: Option<&str>,
    ) {
        let got = sort_order_override_warning(stages, order, true, true);
        match expected {
            Some(needle) => assert!(got.as_deref().is_some_and(|w| w.contains(needle)), "{got:?}"),
            None => assert_eq!(got, None),
        }
    }

    /// Parsing records a `--sort::order` the user passed, even one equal to
    /// the default, and none when it was left at its default, whether `RunAll`
    /// is parsed directly or as a subcommand.
    #[rstest]
    #[case::default(&[], None)]
    #[case::explicit_default_value(
        &["--sort::order", "template-coordinate"],
        Some(SortOrderArg::TemplateCoordinate)
    )]
    #[case::explicit_other(&["--sort::order", "coordinate"], Some(SortOrderArg::Coordinate))]
    fn parsing_records_an_explicit_sort_order(
        #[case] extra: &[&str],
        #[case] expected: Option<SortOrderArg>,
    ) {
        let mut args =
            vec!["--start-from", "group", "--stop-after", "group", "-i", "in.bam", "-o", "out.bam"];
        args.extend_from_slice(extra);
        assert_eq!(parse(&args).sort_order_given, SortOrderGiven(expected));

        #[derive(clap::Parser)]
        struct Cli {
            #[command(subcommand)]
            command: Sub,
        }
        #[derive(clap::Subcommand)]
        enum Sub {
            #[command(name = "runall")]
            RunAll(Box<RunAll>),
        }
        let mut nested = vec!["fgumi", "runall"];
        nested.extend_from_slice(&args);
        let Sub::RunAll(r) = Cli::try_parse_from(nested).expect("valid args").command;
        assert_eq!(r.sort_order_given, SortOrderGiven(expected));
    }

    /// The error a runall `--realign` test run reaches once validation has
    /// passed: `ref.fa` does not exist, so its sequence dictionary is missing.
    const PAST_VALIDATION: &str = "no sequence-dictionary file found next to --ref";

    /// `--start-from filter --realign` with filter's methylation options: with
    /// `--consensus simplex` (or `codec`) the input is single-strand, on whose
    /// unaligned reads they check nothing, so they are rejected; without
    /// `--consensus` runall cannot tell and warns; `--consensus duplex` accepts
    /// them. Runs that pass validation fail later, on the missing `ref.fa`.
    #[rstest]
    #[case::unspecified(&[], true, PAST_VALIDATION)]
    #[case::duplex(&["--consensus", "duplex"], false, PAST_VALIDATION)]
    #[case::simplex(
        &["--consensus", "simplex"],
        false,
        "with --start-from filter --realign filter runs before realign"
    )]
    #[case::codec(
        &["--consensus", "codec"],
        false,
        "with --start-from filter --realign filter runs before realign"
    )]
    fn start_from_filter_realign_warns_on_methylation_masks(
        #[case] extra: &[&str],
        #[case] warns: bool,
        #[case] error: &str,
    ) {
        use crate::commands::common::test_log_capture::{capture_logs, captured};

        let mut args = vec![
            "--start-from",
            "filter",
            "--stop-after",
            "filter",
            "--filter::min-reads",
            "1",
            "--filter::min-methylation-depth",
            "2",
            "--methylation-mode",
            "em-seq",
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
            "--realign",
        ];
        args.extend_from_slice(extra);
        let r = parse_io(&args);
        let _session = capture_logs();
        let err = format!("{:#}", r.execute("runall test").expect_err("no ref.fa"));
        assert!(err.contains(error), "{err}");
        let warned =
            captured().iter().any(|line| line.contains("its methylation options check nothing"));
        assert_eq!(warned, warns);
    }

    /// The `--realign` stage aligns duplex consensus plain, so on a
    /// `--start-from filter` chain whose filter has no methylation options,
    /// `--methylation-mode` (EM-seq or TAPS) with `--consensus duplex` reaches no
    /// stage and is rejected as dead; without `--consensus` realign aligns
    /// conversion-aware and consumes it.
    #[rstest]
    #[case::duplex(&["--consensus", "duplex"], "--methylation-mode is consumed only by")]
    #[case::unspecified(&[], PAST_VALIDATION)]
    fn start_from_filter_realign_methylation_mode_dead_on_duplex(
        #[case] extra: &[&str],
        #[case] error: &str,
        #[values("em-seq", "taps")] mode: &str,
    ) {
        let mut args = vec![
            "--start-from",
            "filter",
            "--stop-after",
            "filter",
            "--filter::min-reads",
            "1",
            "--methylation-mode",
            mode,
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
            "--realign",
        ];
        args.extend_from_slice(extra);
        let err = format!("{:#}", parse_io(&args).execute("runall test").expect_err("no ref.fa"));
        assert!(err.contains(error), "{err}");
    }

    /// A reference with a `.dict` and a `bwa-mem3 index --meth --meth-only`
    /// index ([`crate::aligner::METH_ONLY_INDEX_FILES`]), plus an executable `--aligner-bin` stand-in.
    /// Returns `(reference, binary)`.
    fn meth_only_reference_and_binary(dir: &std::path::Path) -> (String, String) {
        let fasta = dir.join("ref.fa");
        std::fs::write(&fasta, ">chr1\nACGT\n").unwrap();
        std::fs::write(dir.join("ref.dict"), "@SQ\tSN:chr1\tLN:4\n").unwrap();
        for ext in crate::aligner::METH_ONLY_INDEX_FILES {
            std::fs::write(dir.join(format!("ref.fa{ext}")), b"x").unwrap();
        }
        let bin = dir.join("mock-bwa-mem3");
        std::fs::write(&bin, b"#!/bin/sh\n").unwrap();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            std::fs::set_permissions(&bin, std::fs::Permissions::from_mode(0o755)).unwrap();
        }
        (fasta.to_str().unwrap().to_string(), bin.to_str().unwrap().to_string())
    }

    /// `--start-from align --consensus duplex` under `--methylation-mode mode`
    /// with the `bwa-mem3` preset, against `reference` and the `binary`
    /// stand-in, adding `extra`.
    fn methylation_duplex_chain(
        mode: &str,
        reference: &str,
        binary: &str,
        extra: &[&str],
    ) -> RunAll {
        let mut args = vec![
            "--start-from",
            "align",
            "--stop-after",
            "consensus",
            "--consensus",
            "duplex",
            "--group::strategy",
            "paired",
            "--duplex::min-reads",
            "1",
            "--methylation-mode",
            mode,
            "--ref",
            reference,
            "--aligner::preset",
            "bwa-mem3",
            "--aligner-bin",
            binary,
        ];
        args.extend_from_slice(extra);
        parse_io(&args)
    }

    /// `--realign` re-aligns duplex consensus reads plain (without `--meth`),
    /// which needs the plain `<ref>.bwt.2bit.64`, so a `--meth-only` index is
    /// rejected at startup, naming that file, even though the EM-seq or TAPS
    /// align stage alone accepts it.
    #[rstest]
    #[case::emseq("em-seq")]
    #[case::taps("taps")]
    fn methylation_duplex_realign_rejects_a_meth_only_index_at_startup(#[case] mode: &str) {
        let tmp = tempfile::tempdir().unwrap();
        let (reference, binary) = meth_only_reference_and_binary(tmp.path());
        let r = methylation_duplex_chain(mode, &reference, &binary, &["--realign"]);
        let err = format!("{:#}", r.execute("runall test").expect_err("no plain index"));
        assert!(err.contains("ref.fa.bwt.2bit.64 "), "names the plain index; got: {err}");
        assert!(err.contains("the --realign stage aligns the consensus"), "got: {err}");
    }

    /// Without `--realign`, the same chain's EM-seq or TAPS align stage (which
    /// aligns with `bwa-mem3 mem --meth` or `--meth=taps`) passes the align
    /// preflight against a `--meth-only` index.
    #[rstest]
    #[case::emseq("em-seq")]
    #[case::taps("taps")]
    fn methylation_duplex_align_accepts_a_meth_only_index(#[case] mode: &str) {
        let tmp = tempfile::tempdir().unwrap();
        let (reference, binary) = meth_only_reference_and_binary(tmp.path());
        let r = methylation_duplex_chain(mode, &reference, &binary, &[]);
        let stages = r.derive_stages().unwrap();
        assert!(stages.contains(&Stage::Align) && !stages.contains(&Stage::Realign), "{stages:?}");
        r.validate_align_and_merge(&stages, FileChecks::All, &mut Vec::new()).unwrap();
    }

    /// `--zipper::tags-to-*` do not reach the realign stage's merge (it always
    /// uses zipper's `Consensus` sets), so runall says so when they are set.
    #[rstest]
    #[case::no_zipper_tags("group", &[], None)]
    #[case::realign_only("group", &["--zipper::tags-to-reverse", "cd"], Some("have no effect"))]
    #[case::with_raw_align(
        "align",
        &["--zipper::tags-to-revcomp", "ac"],
        Some("apply only to the raw-read align/zipper stage's merge")
    )]
    #[case::with_zipper(
        "zipper",
        &["--zipper::tags-to-reverse", "cd"],
        Some("apply only to the raw-read align/zipper stage's merge")
    )]
    fn realign_warns_on_zipper_tag_options(
        #[case] start_from: &str,
        #[case] zipper: &[&str],
        #[case] expected: Option<&str>,
    ) {
        use crate::commands::common::test_log_capture::{capture_logs, captured};

        let mut args = vec![
            "--start-from",
            start_from,
            "--stop-after",
            "consensus",
            "--consensus",
            "simplex",
            "--group::strategy",
            "adjacency",
            "--simplex::min-reads",
            "1",
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
            "--realign",
        ];
        args.extend_from_slice(zipper);
        let r = parse_io(&args);
        let _session = capture_logs();
        // Fails later, past the warning, on the missing reference.
        let err = format!("{:#}", r.execute("runall test").expect_err("no ref.fa"));
        assert!(err.contains(PAST_VALIDATION), "{err}");
        let warnings: Vec<String> = captured()
            .into_iter()
            .filter(|line| line.contains("--zipper::tags-to-reverse / --zipper::tags-to-revcomp"))
            .collect();
        match expected {
            Some(needle) => {
                assert_eq!(warnings.len(), 1, "{warnings:?}");
                assert!(warnings[0].contains(needle), "{warnings:?}");
            }
            None => assert!(warnings.is_empty(), "{warnings:?}"),
        }
    }

    /// `--zipper::keep-aligner-qc-fail` does not reach the realign stage's merge
    /// (it takes `--realign::keep-aligner-qc-fail`), so runall says so when it is
    /// set alongside `--realign`.
    #[rstest]
    #[case::unset("group", &[], None)]
    #[case::realign_only("group", &["--zipper::keep-aligner-qc-fail"], Some("has no effect"))]
    #[case::with_raw_align(
        "align",
        &["--zipper::keep-aligner-qc-fail"],
        Some("applies only to the raw-read align/zipper stage's merge")
    )]
    #[case::realign_option_only("group", &["--realign::keep-aligner-qc-fail"], None)]
    fn realign_warns_on_zipper_keep_aligner_qc_fail(
        #[case] start_from: &str,
        #[case] extra: &[&str],
        #[case] expected: Option<&str>,
    ) {
        use crate::commands::common::test_log_capture::{capture_logs, captured};

        let mut args = vec![
            "--start-from",
            start_from,
            "--stop-after",
            "consensus",
            "--consensus",
            "simplex",
            "--group::strategy",
            "adjacency",
            "--simplex::min-reads",
            "1",
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
            "--realign",
        ];
        args.extend_from_slice(extra);
        let r = parse_io(&args);
        let _session = capture_logs();
        // Fails later, past the warning, on the missing reference.
        let err = format!("{:#}", r.execute("runall test").expect_err("no ref.fa"));
        assert!(err.contains(PAST_VALIDATION), "{err}");
        let warnings: Vec<String> = captured()
            .into_iter()
            .filter(|line| line.contains("--zipper::keep-aligner-qc-fail does not change"))
            .collect();
        match expected {
            Some(needle) => {
                assert_eq!(warnings.len(), 1, "{warnings:?}");
                assert!(warnings[0].contains(needle), "{warnings:?}");
                assert!(warnings[0].contains("--realign::keep-aligner-qc-fail"), "{warnings:?}");
            }
            None => assert!(warnings.is_empty(), "{warnings:?}"),
        }
    }

    /// `--start-from consensus --realign` needs `--ref` and the `--aligner::*`
    /// selection just as an align stage does (`{ref}` names a FASTA with a
    /// `.dict` beside it).
    /// The error says the aligner is needed for `--realign`, not only which flag.
    #[rstest]
    #[case::no_ref(
        &["--aligner::preset", "bwa-mem3"],
        &["requires --ref (the aligner reference FASTA", "the --realign stage aligns the consensus"]
    )]
    #[case::no_aligner(
        &["--ref", "{ref}"],
        &["aligning requires one of `--aligner::preset`", "the --realign stage aligns the consensus"]
    )]
    fn realign_requires_aligner_options(#[case] extra: &[&str], #[case] needles: &[&str]) {
        let tmp = tempfile::tempdir().unwrap();
        let fasta = tmp.path().join("ref.fa");
        std::fs::write(&fasta, ">chr1\nACGT\n").unwrap();
        std::fs::write(tmp.path().join("ref.dict"), "@SQ\tSN:chr1\tLN:4\n").unwrap();
        let fasta = fasta.to_str().unwrap().to_string();
        let extra: Vec<&str> =
            extra.iter().map(|a| if *a == "{ref}" { fasta.as_str() } else { a }).collect();
        let mut args = vec![
            "runall",
            "--start-from",
            "consensus",
            "--stop-after",
            "consensus",
            "--consensus",
            "simplex",
            "--simplex::min-reads",
            "1",
            "--realign",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
        ];
        args.extend_from_slice(&extra);
        let err = RunAll::try_parse_from(args).unwrap().execute("runall test").unwrap_err();
        let err = format!("{err:#}");
        for needle in needles {
            assert!(err.contains(needle), "missing {needle}: {err}");
        }
    }

    /// A negative `--realign::xa-max-hits` given as its own word reaches the
    /// value's own message (clap would otherwise read `-1,5` as an unknown
    /// option), prefixed with the flag.
    #[test]
    fn realign_xa_max_hits_rejects_a_negative_value() {
        let err = RunAll::try_parse_from([
            "runall",
            "--start-from",
            "consensus",
            "--stop-after",
            "consensus",
            "--realign",
            "--realign::xa-max-hits",
            "-1,5",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
        ])
        .expect_err("negative value");
        let rendered = err.to_string();
        assert!(rendered.contains("--realign::xa-max-hits"), "{rendered}");
        assert!(rendered.contains("'-1' is not a non-negative integer"), "{rendered}");
    }

    /// `--realign::xa-max-hits` is a `--realign` option: given alone it is a
    /// usage error rather than silently ignored.
    #[rstest]
    #[case::without_realign(&[], false)]
    #[case::with_realign(&["--realign"], true)]
    fn realign_xa_max_hits_requires_realign(#[case] extra: &[&str], #[case] ok: bool) {
        let mut args = vec![
            "runall",
            "--start-from",
            "group",
            "--stop-after",
            "consensus",
            "--consensus",
            "simplex",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--realign::xa-max-hits",
            "3,3",
        ];
        args.extend_from_slice(extra);
        let parsed = RunAll::try_parse_from(args);
        assert_eq!(parsed.is_ok(), ok, "{:?}", parsed.as_ref().err());
        if let Err(e) = parsed {
            assert_eq!(e.kind(), clap::error::ErrorKind::MissingRequiredArgument, "got: {e}");
        }
    }

    /// `--realign::in-memory-reference` reaches the realign stage's options (off
    /// by default), and like the other `--realign::*` options needs `--realign`
    /// (checked when the stages are derived, so the bare flag still parses).
    #[rstest]
    #[case::unset(&["--realign"], Some(false))]
    #[case::bare(&["--realign", "--realign::in-memory-reference"], Some(true))]
    #[case::explicit_false(
        &["--realign", "--realign::in-memory-reference", "false"],
        Some(false)
    )]
    #[case::without_realign(&["--realign::in-memory-reference"], None)]
    fn realign_in_memory_reference_reaches_the_stage(
        #[case] extra: &[&str],
        #[case] expected: Option<bool>,
    ) {
        let mut args = vec![
            "runall",
            "--start-from",
            "consensus",
            "--stop-after",
            "consensus",
            "--consensus",
            "simplex",
            "--simplex::min-reads",
            "1",
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
        ];
        args.extend_from_slice(extra);
        let r = RunAll::try_parse_from(args).expect("parse");
        let Some(expected) = expected else {
            let err = r.derive_stages().expect_err("needs --realign").to_string();
            assert!(err.contains("requires --realign"), "{err}");
            return;
        };
        let stages = r.derive_stages().unwrap();
        let realign = r.build_stage_options_bag(&stages).unwrap().realign.unwrap();
        assert_eq!(realign.in_memory_reference, expected);
    }

    /// `--realign::keep-aligner-qc-fail` reaches the realign stage's options (off
    /// by default), and like the other `--realign::*` options needs `--realign`.
    #[rstest]
    #[case::unset(&["--realign"], Some(false))]
    #[case::bare(&["--realign", "--realign::keep-aligner-qc-fail"], Some(true))]
    #[case::explicit_false(
        &["--realign", "--realign::keep-aligner-qc-fail", "false"],
        Some(false)
    )]
    #[case::without_realign(&["--realign::keep-aligner-qc-fail"], None)]
    fn realign_keep_aligner_qc_fail_reaches_the_stage(
        #[case] extra: &[&str],
        #[case] expected: Option<bool>,
    ) {
        let mut args = vec![
            "runall",
            "--start-from",
            "consensus",
            "--stop-after",
            "consensus",
            "--consensus",
            "simplex",
            "--simplex::min-reads",
            "1",
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "bwa-mem3",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
        ];
        args.extend_from_slice(extra);
        let r = RunAll::try_parse_from(args).expect("parse");
        let Some(expected) = expected else {
            let err = r.derive_stages().expect_err("needs --realign").to_string();
            assert!(err.contains("--realign::keep-aligner-qc-fail"), "{err}");
            assert!(err.contains("requires --realign"), "{err}");
            return;
        };
        let stages = r.derive_stages().unwrap();
        let realign = r.build_stage_options_bag(&stages).unwrap().realign.unwrap();
        assert_eq!(realign.keep_aligner_qc_fail, expected);
    }

    /// Without `--realign` the derived chain and its options are exactly as before.
    #[rstest]
    #[case::consensus(
        &["--start-from", "group", "--stop-after", "consensus", "--consensus", "simplex"],
        &[Stage::Group, Stage::Simplex],
    )]
    #[case::filter(
        &["--start-from", "group", "--stop-after", "filter", "--consensus", "simplex"],
        &[Stage::Group, Stage::Simplex, Stage::Filter],
    )]
    #[case::sort_to_filter(
        &["--start-from", "sort", "--stop-after", "filter", "--consensus", "simplex"],
        &[Stage::Sort, Stage::Group, Stage::Simplex, Stage::Filter],
    )]
    fn no_realign_chain_unchanged(#[case] args: &[&str], #[case] expected: &[Stage]) {
        let mut args = args.to_vec();
        args.extend_from_slice(&[
            "--group::strategy",
            "adjacency",
            "--simplex::min-reads",
            "1",
            "--filter::min-reads",
            "1",
        ]);
        let r = parse_io(&args);
        let stages = r.derive_stages().unwrap();
        assert_eq!(stages, expected);
        let bag = r.build_stage_options_bag(&stages).unwrap();
        assert!(bag.realign.is_none());
        assert!(!bag.group.unwrap().realign_window);
    }
}

#[cfg(test)]
mod side_output_tests {
    use super::*;
    use crate::pipeline::chains::{SideBoundary, SideOutput};
    use clap::Parser;
    use clap::error::ErrorKind;
    use rstest::rstest;
    use std::path::Path;

    /// `runall --start-from sort --stop-after consensus --consensus simplex
    /// -i in.bam -o out.bam <extra>`.
    fn parse_sort_to_simplex(extra: &[&str]) -> Result<RunAll, clap::Error> {
        let mut args = vec![
            "runall",
            "--start-from",
            "sort",
            "--stop-after",
            "consensus",
            "--consensus",
            "simplex",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
        ];
        args.extend_from_slice(extra);
        RunAll::try_parse_from(args)
    }

    /// `--group::output` and `--group::compression-level` parse as documented;
    /// the level needs the output and stays in 0-12. `Err` holds the parse
    /// error's kind and a substring of its text.
    #[rstest]
    #[case::output_only(&["--group::output", "g.bam"], Ok(None))]
    #[case::level_0(&["--group::output", "g.bam", "--group::compression-level", "0"], Ok(Some(0)))]
    #[case::level_12(&["--group::output", "g.bam", "--group::compression-level", "12"], Ok(Some(12)))]
    #[case::level_without_output(
        &["--group::compression-level", "5"],
        Err((ErrorKind::MissingRequiredArgument, "--group::output"))
    )]
    #[case::level_out_of_range(
        &["--group::output", "g.bam", "--group::compression-level", "13"],
        Err((ErrorKind::ValueValidation, "13 is not in 0..=12"))
    )]
    fn group_side_output_flags_parse(
        #[case] extra: &[&str],
        #[case] expected: Result<Option<u32>, (ErrorKind, &str)>,
    ) {
        match (parse_sort_to_simplex(extra), expected) {
            (Ok(r), Ok(level)) => {
                assert_eq!(r.group_output, Some(PathBuf::from("g.bam")));
                assert_eq!(r.group_compression_level, level);
            }
            (Err(e), Err((kind, needle))) => {
                assert_eq!(e.kind(), kind, "{e}");
                assert!(e.to_string().contains(needle), "{e}");
            }
            (got, want) => {
                panic!("expected {want:?}, got {:?}", got.map(|_| ()).map_err(|e| e.to_string()))
            }
        }
    }

    /// `--consensus::output` and `--consensus::compression-level` parse as
    /// documented; the level needs the output and stays in 0-12. `Err` holds
    /// the parse error's kind and a substring of its text.
    #[rstest]
    #[case::output_only(&["--consensus::output", "c.bam"], Ok(None))]
    #[case::level_0(
        &["--consensus::output", "c.bam", "--consensus::compression-level", "0"],
        Ok(Some(0))
    )]
    #[case::level_12(
        &["--consensus::output", "c.bam", "--consensus::compression-level", "12"],
        Ok(Some(12))
    )]
    #[case::level_without_output(
        &["--consensus::compression-level", "5"],
        Err((ErrorKind::MissingRequiredArgument, "--consensus::output"))
    )]
    #[case::level_out_of_range(
        &["--consensus::output", "c.bam", "--consensus::compression-level", "13"],
        Err((ErrorKind::ValueValidation, "13 is not in 0..=12"))
    )]
    fn consensus_side_output_flags_parse(
        #[case] extra: &[&str],
        #[case] expected: Result<Option<u32>, (ErrorKind, &str)>,
    ) {
        match (parse_sort_to_simplex(extra), expected) {
            (Ok(r), Ok(level)) => {
                assert_eq!(r.consensus_output, Some(PathBuf::from("c.bam")));
                assert_eq!(r.consensus_compression_level, level);
            }
            (Err(e), Err((kind, needle))) => {
                assert_eq!(e.kind(), kind, "{e}");
                assert!(e.to_string().contains(needle), "{e}");
            }
            (got, want) => {
                panic!("expected {want:?}, got {:?}", got.map(|_| ()).map_err(|e| e.to_string()))
            }
        }
    }

    /// The spec carries one side output per flag (group first), each at its
    /// own level or else the run's `--compression-level` (naming the flag that
    /// set it); none without the flags. Expected entries are `(boundary, path,
    /// level, flag, level flag)`.
    #[rstest]
    #[case::no_flag(&[], &[])]
    #[case::group_run_level(
        &["--group::output", "g.bam"],
        &[(SideBoundary::Group, "g.bam", 1, "--group::output", "--compression-level")]
    )]
    #[case::group_run_level_set(
        &["--compression-level", "5", "--group::output", "g.bam"],
        &[(SideBoundary::Group, "g.bam", 5, "--group::output", "--compression-level")]
    )]
    #[case::group_own_level(
        &["--compression-level", "5", "--group::output", "g.bam", "--group::compression-level", "9"],
        &[(SideBoundary::Group, "g.bam", 9, "--group::output", "--group::compression-level")]
    )]
    #[case::consensus_run_level(
        &["--compression-level", "5", "--consensus::output", "c.bam"],
        &[(SideBoundary::Consensus, "c.bam", 5, "--consensus::output", "--compression-level")]
    )]
    #[case::consensus_own_level(
        &["--compression-level", "5", "--consensus::output", "c.bam",
          "--consensus::compression-level", "9"],
        &[(SideBoundary::Consensus, "c.bam", 9, "--consensus::output",
           "--consensus::compression-level")]
    )]
    #[case::both(
        &["--consensus::output", "c.bam", "--consensus::compression-level", "9",
          "--group::output", "g.bam", "--group::compression-level", "0"],
        &[(SideBoundary::Group, "g.bam", 0, "--group::output", "--group::compression-level"),
          (SideBoundary::Consensus, "c.bam", 9, "--consensus::output",
           "--consensus::compression-level")]
    )]
    fn side_outputs_reach_the_spec(
        #[case] extra: &[&str],
        #[case] expected: &[(SideBoundary, &str, u32, &'static str, &'static str)],
    ) {
        let r = parse_sort_to_simplex(extra).unwrap();
        let expected: Vec<SideOutput> = expected
            .iter()
            .map(|&(boundary, path, compression_level, flag, level_flag)| SideOutput {
                boundary,
                path: PathBuf::from(path),
                compression_level,
                flag,
                level_flag,
                order: crate::pipeline::chains::SideOrder::AsProduced,
                write_index: false,
            })
            .collect();
        assert_eq!(r.side_outputs(), expected);
    }

    /// Names of a standard stream or descriptor, however spelled, are refused;
    /// files and the null device are not. Any name under a descriptor
    /// directory counts (`/dev/fd/x` cannot be a file either).
    #[rstest]
    #[case::dash("-", true)]
    #[case::dev_stdout("/dev/stdout", true)]
    #[case::dev_stderr("/dev/stderr", true)]
    #[case::dev_stdin("/dev/stdin", true)]
    #[case::dev_fd("/dev/fd/1", true)]
    #[case::proc_self_fd("/proc/self/fd/2", true)]
    #[case::proc_pid_fd("/proc/1234/fd/1", true)]
    #[case::dot_segment("/dev/./stdout", true)]
    #[case::double_slash("//dev/stdout", true)]
    #[case::dev_fd_not_a_number("/dev/fd/x", true)]
    #[case::file("out.bam", false)]
    #[case::null_device("/dev/null", false)]
    fn names_a_standard_stream_table(#[case] path: &str, #[case] expected: bool) {
        assert_eq!(names_a_standard_stream(Path::new(path)), expected);
    }

    /// A symlink to `/dev/stdout`, or a path through a symlink to `/dev`,
    /// names stdout too; a symlink to a file does not.
    #[cfg(unix)]
    #[rstest]
    #[case::link_to_stdout("/dev/stdout", "link", true)]
    #[case::through_linked_dir("/dev", "link/stdout", true)]
    #[case::link_to_file("{dir}/g.bam", "link", false)]
    fn names_a_standard_stream_through_symlinks(
        #[case] target: &str,
        #[case] path: &str,
        #[case] expected: bool,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let target = target.replace("{dir}", tmp.path().to_str().unwrap());
        std::os::unix::fs::symlink(target, tmp.path().join("link")).unwrap();
        assert_eq!(names_a_standard_stream(&tmp.path().join(path)), expected);
    }

    /// A header-only, template-coordinate BAM in `dir`.
    fn fixture(dir: &Path) -> PathBuf {
        let input = dir.join("in.bam");
        let header: noodles::sam::Header =
            "@HD\tVN:1.6\tSO:unsorted\tGO:query\tSS:template-coordinate\n@SQ\tSN:chr1\tLN:1000\n"
                .parse()
                .unwrap();
        fgumi_bam_io::create_raw_bam_writer(&input, &header, 1, 1).unwrap().finish().unwrap();
        input
    }

    const SORT_TO_SIMPLEX: &[&str] = &[
        "--start-from",
        "sort",
        "--stop-after",
        "consensus",
        "--consensus",
        "simplex",
        "--simplex::min-reads",
        "1",
        "--group::strategy",
        "adjacency",
    ];
    const SORT_TO_FILTER: &[&str] = &[
        "--start-from",
        "sort",
        "--stop-after",
        "filter",
        "--consensus",
        "simplex",
        "--simplex::min-reads",
        "1",
        "--filter::min-reads",
        "1",
        "--group::strategy",
        "adjacency",
    ];

    /// `--group::output` is refused, before any file is touched, when it
    /// cannot be written as asked. `{dir}` in an argument is the test's
    /// directory, `{input}` the input BAM in it; `-o` is `{dir}/out.bam`. The
    /// explanation of when the chain includes group is given only when it
    /// does not.
    #[rstest]
    #[case::start_from_consensus(
        &["--start-from", "consensus", "--stop-after", "consensus", "--consensus", "simplex"],
        "{dir}/g.bam",
        "no group stage"
    )]
    #[case::start_from_filter(&["--start-from", "filter", "--stop-after", "filter"], "{dir}/g.bam", "no group stage")]
    #[case::stop_after_dedup(&["--start-from", "sort", "--stop-after", "dedup"], "{dir}/g.bam", "no group stage")]
    #[case::stop_after_sort(&["--start-from", "sort", "--stop-after", "sort"], "{dir}/g.bam", "no group stage")]
    #[case::stop_after_group(
        &["--start-from", "sort", "--stop-after", "group"],
        "{dir}/g.bam",
        "the grouped BAM is --output"
    )]
    #[case::dash(SORT_TO_SIMPLEX, "-", "--group::output cannot be a standard stream")]
    #[case::dev_stdout(
        SORT_TO_SIMPLEX,
        "/dev/stdout",
        "--group::output cannot be a standard stream"
    )]
    #[case::dev_fd(SORT_TO_SIMPLEX, "/dev/fd/1", "--group::output cannot be a standard stream")]
    #[case::output(SORT_TO_SIMPLEX, "{dir}/out.bam", "--output and --group::output both write to")]
    #[case::output_dot_segment(
        SORT_TO_SIMPLEX,
        "{dir}/./out.bam",
        "--output and --group::output both write to"
    )]
    #[case::rejects(
        &[SORT_TO_SIMPLEX, &["--rejects", "{dir}/r.bam"]].concat(),
        "{dir}/r.bam",
        "--rejects and --group::output both write to"
    )]
    #[case::stats(
        &[SORT_TO_SIMPLEX, &["--stats", "{dir}/s.txt"]].concat(),
        "{dir}/s.txt",
        "--stats and --group::output both write to"
    )]
    #[case::filter_rejects(
        &[SORT_TO_FILTER, &["--filter::rejects", "{dir}/fr.bam"]].concat(),
        "{dir}/fr.bam",
        "--filter::rejects and --group::output both write to"
    )]
    #[case::filter_stats(
        &[SORT_TO_FILTER, &["--filter::stats", "{dir}/fs.txt"]].concat(),
        "{dir}/fs.txt",
        "--filter::stats and --group::output both write to"
    )]
    #[case::group_metrics_fan_out(
        &[SORT_TO_SIMPLEX, &["--group::metrics", "{dir}/m"]].concat(),
        "{dir}/m.grouping_metrics.txt",
        "--group::metrics and --group::output both write to"
    )]
    #[case::all_metrics(
        &[SORT_TO_SIMPLEX, &["--all-metrics", "{dir}/all"]].concat(),
        "{dir}/all.group.family_sizes.txt",
        "and --group::output both write to"
    )]
    #[case::input(SORT_TO_SIMPLEX, "{input}", "is the same file as --input")]
    fn group_output_is_rejected(
        #[case] chain: &[&str],
        #[case] side: &str,
        #[case] expected: &str,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let err = side_output_error(tmp.path(), chain, "--group::output", side);
        assert!(err.contains(expected), "expected {expected:?} in: {err}");
        assert!(err.contains("--group::output"), "the error names the flag: {err}");
        let explained = err.contains("it includes group only when");
        assert_eq!(explained, expected == "no group stage", "{err}");
        assert!(!tmp.path().join("out.bam").exists(), "no output is created");
    }

    /// `--group::write-index` takes an optional boolean; `--group::output-order`
    /// takes one of the two orders.
    #[rstest]
    #[case::bare_index(&["--group::write-index"], Some((None, true)))]
    #[case::index_eq_true(&["--group::write-index=true"], Some((None, true)))]
    #[case::index_true(&["--group::write-index", "true"], Some((None, true)))]
    #[case::index_false(&["--group::write-index", "false"], Some((None, false)))]
    #[case::absent(&[], Some((None, false)))]
    #[case::coordinate(
        &["--group::output-order", "coordinate"],
        Some((Some(GroupOutputOrder::Coordinate), false))
    )]
    #[case::template_coordinate(
        &["--group::output-order", "template-coordinate"],
        Some((Some(GroupOutputOrder::TemplateCoordinate), false))
    )]
    #[case::unknown_order(&["--group::output-order", "queryname"], None)]
    fn group_output_order_flags_parse(
        #[case] extra: &[&str],
        #[case] expected: Option<(Option<GroupOutputOrder>, bool)>,
    ) {
        match (parse_sort_to_simplex(extra), expected) {
            (Ok(r), Some(expected)) => {
                assert_eq!((r.group_output_order, r.group_write_index), expected);
            }
            (Err(_), None) => {}
            (got, expected) => panic!("{extra:?}: expected {expected:?}, got {got:?}"),
        }
    }

    /// The `--group::output-order` / `--group::write-index` errors, before any
    /// file is touched. `{dir}` is the test's directory, `{input}` the input
    /// BAM in it, and `-o` is `{dir}/out.bam` unless the arguments give one.
    /// Every error contains each of `expected`.
    #[rstest]
    #[case::order_without_output(
        &["--group::output-order", "coordinate"],
        &["--group::output-order coordinate requires --group::output"]
    )]
    #[case::index_without_output(
        &["--group::write-index"],
        &["--group::write-index", "--group::output"]
    )]
    #[case::index_without_coordinate(
        &["--group::output", "{dir}/g.bam", "--group::write-index"],
        &["--group::output-order coordinate"]
    )]
    #[case::index_with_template_order(
        &["--group::output", "{dir}/g.bam", "--group::output-order", "template-coordinate",
          "--group::write-index"],
        &["--group::output-order coordinate"]
    )]
    #[case::null_device_indexed(
        &["--group::output", "/dev/null", "--group::output-order", "coordinate",
          "--group::write-index"],
        &["null device"]
    )]
    #[case::stdout_dash(
        &["--group::output", "-", "--group::output-order", "coordinate"],
        &["standard stream"]
    )]
    #[case::stdout_dev(
        &["--group::output", "/dev/stdout", "--group::output-order", "coordinate",
          "--group::write-index"],
        &["standard stream"]
    )]
    #[case::stdout_fd(
        &["--group::output", "/dev/fd/1", "--group::output-order", "coordinate"],
        &["standard stream"]
    )]
    #[case::stdout_proc(
        &["--group::output", "/proc/self/fd/1", "--group::output-order", "coordinate"],
        &["standard stream"]
    )]
    #[case::sidecar_is_output(
        &["-o", "{dir}/g.bam.bai", "--group::output", "{dir}/g.bam", "--group::output-order",
          "coordinate", "--group::write-index"],
        &["--output", "--group::write-index (.bai sidecar)"]
    )]
    #[case::sidecar_is_rejects(
        &["--rejects", "{dir}/g.bam.bai", "--group::output", "{dir}/g.bam",
          "--group::output-order", "coordinate", "--group::write-index"],
        &["--rejects", "--group::write-index (.bai sidecar)"]
    )]
    #[case::sidecar_is_filter_stats(
        &["--filter::stats", "{dir}/g.bam.bai", "--group::output", "{dir}/g.bam",
          "--group::output-order", "coordinate", "--group::write-index"],
        &["--filter::stats", "--group::write-index (.bai sidecar)"]
    )]
    #[case::sidecar_is_a_metrics_file(
        &["--group::family-size-histogram", "{dir}/g.bam.bai", "--group::output",
          "{dir}/g.bam", "--group::output-order", "coordinate", "--group::write-index"],
        &["--group::family-size-histogram", "--group::write-index (.bai sidecar)"]
    )]
    #[case::sidecar_is_the_consensus_output(
        &["--consensus::output", "{dir}/g.bam.bai", "--group::output", "{dir}/g.bam",
          "--group::output-order", "coordinate", "--group::write-index"],
        &["--consensus::output", "--group::write-index (.bai sidecar)"]
    )]
    #[case::sidecar_is_the_input(
        &["--group::output", "{dir}/g.bam", "--group::output-order", "coordinate",
          "--group::write-index", "-i", "{dir}/g.bam.bai"],
        &["--input", "--group::write-index (.bai sidecar)"]
    )]
    fn group_output_order_is_rejected(#[case] extra: &[&str], #[case] expected: &[&str]) {
        let tmp = tempfile::tempdir().unwrap();
        let err = group_order_plan(tmp.path(), SORT_TO_FILTER, extra)
            .err()
            .map(|e| format!("{e:#}"))
            .expect("the arguments are refused");
        for want in expected {
            assert!(err.contains(want), "expected {want:?} in: {err}");
        }
        assert!(!tmp.path().join("out.bam").exists(), "no output is created");
    }

    /// With no group stage the stage rule is the error, not the order's.
    #[test]
    fn group_output_order_without_a_group_stage_is_rejected() {
        let tmp = tempfile::tempdir().unwrap();
        let err = group_order_plan(
            tmp.path(),
            FROM_CONSENSUS_TO_CONSENSUS,
            &["--group::output", "{dir}/g.bam", "--group::output-order", "coordinate"],
        )
        .err()
        .map(|e| format!("{e:#}"))
        .expect("the arguments are refused");
        assert!(err.contains("no group stage"), "{err}");
    }

    /// A symlink to `/dev/stdout`, or a path through a symlink to `/dev`, is
    /// a standard stream for a coordinate-sorted, indexed `--group::output`
    /// too.
    #[cfg(unix)]
    #[rstest]
    #[case::link_to_stdout("/dev/stdout", "link")]
    #[case::through_linked_dir("/dev", "link/stdout")]
    fn coordinate_group_output_through_a_symlink_to_stdout_is_rejected(
        #[case] target: &str,
        #[case] path: &str,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        std::os::unix::fs::symlink(target, tmp.path().join("link")).unwrap();
        let side = format!("{{dir}}/{path}");
        let err = group_order_plan(
            tmp.path(),
            SORT_TO_FILTER,
            &[
                "--group::output",
                &side,
                "--group::output-order",
                "coordinate",
                "--group::write-index",
            ],
        )
        .err()
        .map(|e| format!("{e:#}"))
        .expect("the arguments are refused");
        assert!(err.contains("standard stream"), "{err}");
    }

    /// `runall <chain> -i {input} -o {dir}/out.bam <extra>`, planned without
    /// file checks, in `dir`; an `-i` or `-o` in `extra` replaces the default
    /// (an `-i` file is a copy of the fixture).
    fn group_order_plan(dir_path: &Path, chain: &[&str], extra: &[&str]) -> Result<RunPlan> {
        let dir = dir_path.to_str().unwrap();
        let input = fixture(dir_path);
        let input = input.to_str().unwrap();
        let fill = |a: &str| a.replace("{dir}", dir).replace("{input}", input);
        if let Some(i) = extra.iter().position(|a| *a == "-i") {
            std::fs::copy(input, fill(extra[i + 1])).unwrap();
        }
        let mut args: Vec<String> = vec!["runall".to_string()];
        args.extend(chain.iter().map(|a| fill(a)));
        if !extra.contains(&"-i") {
            args.extend(["-i".to_string(), input.to_string()]);
        }
        if !extra.contains(&"-o") {
            args.extend(["-o".to_string(), format!("{dir}/out.bam")]);
        }
        args.extend(extra.iter().map(|a| fill(a)));
        RunAll::try_parse_from(&args).expect("the arguments parse").plan(FileChecks::None)
    }

    /// Accepted `--group::output-order` / `--group::write-index` combinations
    /// reach the spec's group side output; a coordinate order fills the sort
    /// slot (with the fused default memory when the chain has no sort stage),
    /// and an index registers its sidecar as a write target.
    #[rstest]
    #[case::false_index_needs_nothing(SORT_TO_FILTER, &["--group::write-index", "false"], None)]
    #[case::default_order_needs_nothing(
        SORT_TO_FILTER,
        &["--group::output-order", "template-coordinate"],
        None
    )]
    #[case::explicit_template_order(
        SORT_TO_FILTER,
        &["--group::output", "{dir}/g.bam", "--group::output-order", "template-coordinate"],
        Some((crate::pipeline::chains::SideOrder::AsProduced, false))
    )]
    #[case::coordinate(
        SORT_TO_FILTER,
        &["--group::output", "{dir}/g.bam", "--group::output-order", "coordinate"],
        Some((crate::pipeline::chains::SideOrder::Coordinate, false))
    )]
    #[case::coordinate_indexed(
        SORT_TO_FILTER,
        &["--group::output", "{dir}/g.bam", "--group::output-order", "coordinate",
          "--group::write-index"],
        Some((crate::pipeline::chains::SideOrder::Coordinate, true))
    )]
    #[case::null_device_unindexed(
        SORT_TO_FILTER,
        &["--group::output", "/dev/null", "--group::output-order", "coordinate"],
        Some((crate::pipeline::chains::SideOrder::Coordinate, false))
    )]
    #[case::coordinate_from_group_start(
        GROUP_TO_FILTER,
        &["--group::output", "{dir}/g.bam", "--group::output-order", "coordinate",
          "--group::write-index"],
        Some((crate::pipeline::chains::SideOrder::Coordinate, true))
    )]
    #[case::coordinate_with_realign(
        SORT_TO_FILTER,
        &["--realign", "--aligner::preset", "bwa-mem3", "--ref", "{dir}/ref.fa",
          "--group::output", "{dir}/g.bam", "--group::output-order", "coordinate",
          "--group::write-index"],
        Some((crate::pipeline::chains::SideOrder::Coordinate, true))
    )]
    fn group_output_order_is_accepted(
        #[case] chain: &[&str],
        #[case] extra: &[&str],
        #[case] expected: Option<(crate::pipeline::chains::SideOrder, bool)>,
    ) {
        use crate::pipeline::chains::{SideBoundary, SideOrder};
        let tmp = tempfile::tempdir().unwrap();
        let plan = group_order_plan(tmp.path(), chain, extra).expect("the arguments are accepted");
        let group = plan.spec.side_outputs.iter().find(|s| s.boundary == SideBoundary::Group);
        assert_eq!(group.map(|s| (s.order, s.write_index)), expected);
        let Some(group) = group else { return };
        if group.order == SideOrder::Coordinate {
            let sort = plan.spec.stage_opts.sort.as_ref().expect("the side sort has options");
            if chain == GROUP_TO_FILTER {
                assert_eq!(
                    sort.max_memory,
                    crate::commands::common::parse_memory(
                        crate::commands::sort::DEFAULT_SORT_MAX_MEMORY
                    )
                    .unwrap()
                );
            }
        }
        let sidecar = group.index().map(|(_, sidecar)| sidecar);
        let registered = sidecar.as_ref().is_some_and(|sidecar| {
            plan.write_targets.iter().any(|(path, label)| {
                path == sidecar && *label == "--group::write-index (.bai sidecar)"
            })
        });
        assert_eq!(registered, group.write_index, "{:?}", plan.write_targets);
    }

    /// How a test reference describes its sequence lengths.
    #[derive(Clone, Copy, Debug)]
    enum RefIndex {
        /// A `<name>.dict` beside the FASTA.
        Dict,
        /// Only a `<fasta>.fai`.
        Fai,
        /// Neither.
        None,
    }

    /// Writes `ref.fa` in `dir` with a `.dict` or `.fai` naming `lengths`.
    fn reference_with_lengths(dir: &Path, index: RefIndex, lengths: &[usize]) -> PathBuf {
        use std::fmt::Write as _;
        let fasta = dir.join("ref.fa");
        std::fs::write(&fasta, ">chr1\nACGT\n").unwrap();
        match index {
            RefIndex::Dict => {
                let mut text = String::from("@HD\tVN:1.6\n");
                for (i, len) in lengths.iter().enumerate() {
                    writeln!(text, "@SQ\tSN:chr{i}\tLN:{len}\tM5:0").unwrap();
                }
                std::fs::write(dir.join("ref.dict"), text).unwrap();
            }
            RefIndex::Fai => {
                let mut text = String::new();
                for (i, len) in lengths.iter().enumerate() {
                    writeln!(text, "chr{i}\t{len}\t6\t60\t61").unwrap();
                }
                std::fs::write(dir.join("ref.fa.fai"), text).unwrap();
            }
            RefIndex::None => {}
        }
        fasta
    }

    /// The longest sequence is read from the `.dict`, else the `.fai`, and is
    /// unknown with neither.
    #[rstest]
    #[case::dict(RefIndex::Dict, &[1000, (1 << 29) + 1, 5], Some((1 << 29) + 1))]
    #[case::fai(RefIndex::Fai, &[1 << 29, 7], Some(1 << 29))]
    #[case::neither(RefIndex::None, &[], None)]
    fn longest_reference_length_reads_the_dict_or_fai(
        #[case] index: RefIndex,
        #[case] lengths: &[usize],
        #[case] expected: Option<usize>,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let fasta = reference_with_lengths(tmp.path(), index, lengths);
        assert_eq!(longest_reference_length(&fasta).unwrap(), expected);
    }

    /// An indexed BAM side output on an aligning chain (or one starting at
    /// `zipper`) is refused before the run when the reference has a sequence
    /// longer than a `.bai` can index, in the shared BAI-limit words; one at
    /// the limit, an unindexed or CRAM side output, and a chain whose header
    /// does not come from `--ref` are accepted.
    #[rstest]
    #[case::too_long_from_align(EXTRACT_TO_FILTER_ARGS, "g.bam", true, (1 << 29) + 1, true)]
    #[case::too_long_from_zipper(ZIPPER_TO_FILTER_ARGS, "g.bam", true, (1 << 29) + 1, true)]
    #[case::at_the_limit(EXTRACT_TO_FILTER_ARGS, "g.bam", true, 1 << 29, false)]
    #[case::unindexed(EXTRACT_TO_FILTER_ARGS, "g.bam", false, (1 << 29) + 1, false)]
    #[case::cram(EXTRACT_TO_FILTER_ARGS, "g.cram", true, (1 << 29) + 1, false)]
    #[case::header_from_the_input(SORT_TO_FILTER, "g.bam", true, (1 << 29) + 1, false)]
    fn a_side_index_beyond_the_bai_limit_is_refused_before_the_run(
        #[case] chain: &[&str],
        #[case] side: &str,
        #[case] write_index: bool,
        #[case] longest: usize,
        #[case] refused: bool,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let fasta = reference_with_lengths(tmp.path(), RefIndex::Dict, &[100, longest]);
        let fill = |a: &str| a.replace("{dir}", tmp.path().to_str().unwrap());
        let mut args: Vec<String> = vec!["runall".into()];
        args.extend(chain.iter().map(|a| fill(a)));
        args.extend(["-o".into(), fill("{dir}/out.bam")]);
        args.extend(["--ref".into(), fasta.to_str().unwrap().into()]);
        args.extend(["--group::output".into(), fill(&format!("{{dir}}/{side}"))]);
        args.extend(["--group::output-order".into(), "coordinate".into()]);
        if write_index {
            args.push("--group::write-index".into());
        }
        let run = RunAll::try_parse_from(&args).expect("the arguments parse");
        let stages = run.derive_stages().unwrap();
        let result = run.check_side_index_reference_lengths(&stages);
        if refused {
            let err = result.expect_err("the reference is too long for a .bai").to_string();
            assert_eq!(err, fgumi_bam_io::bai_reference_too_long(&tmp.path().join(side)), "{err}");
        } else {
            result.expect("the side output is accepted");
        }
    }

    /// An extract-to-filter chain that aligns (`{dir}` is the test directory).
    const EXTRACT_TO_FILTER_ARGS: &[&str] = &[
        "--start-from",
        "extract",
        "--stop-after",
        "filter",
        "--consensus",
        "simplex",
        "--extract::inputs",
        "{dir}/r1.fq",
        "{dir}/r2.fq",
        "--extract::read-structures",
        "8M+T",
        "+T",
        "--extract::sample",
        "s",
        "--extract::library",
        "l",
        "--aligner::preset",
        "bwa-mem3",
    ];

    /// A zipper-to-filter chain (`{dir}` is the test directory).
    const ZIPPER_TO_FILTER_ARGS: &[&str] = &[
        "--start-from",
        "zipper",
        "--stop-after",
        "filter",
        "--consensus",
        "simplex",
        "-i",
        "{dir}/mapped.bam",
        "--unmapped",
        "{dir}/unmapped.bam",
    ];

    const GROUP_TO_FILTER: &[&str] = &[
        "--start-from",
        "group",
        "--stop-after",
        "filter",
        "--consensus",
        "simplex",
        "--simplex::min-reads",
        "1",
        "--filter::min-reads",
        "1",
        "--group::strategy",
        "adjacency",
    ];

    /// The side sort reads the run's sort slot: the coordinate flags do not
    /// change it.
    #[test]
    fn the_side_sort_slot_is_the_run_s_sort_slot() {
        let tmp = tempfile::tempdir().unwrap();
        let sort_flags = ["--sort::temp-compression", "3", "--sort::max-memory", "100M"];
        let slot = |extra: &[&str]| {
            let args = [&sort_flags[..], extra].concat();
            let plan = group_order_plan(tmp.path(), SORT_TO_FILTER, &args).unwrap();
            format!("{:?}", plan.spec.stage_opts.sort)
        };
        let without = slot(&[]);
        let with = slot(&[
            "--group::output",
            "{dir}/g.bam",
            "--group::output-order",
            "coordinate",
            "--group::write-index",
        ]);
        assert!(without.starts_with("Some("), "{without}");
        assert_eq!(with, without);
    }

    /// An output spelled through a symlink to its directory collides with
    /// `--output` all the same.
    #[cfg(unix)]
    #[test]
    fn group_output_through_a_symlinked_dir_is_rejected() {
        let tmp = tempfile::tempdir().unwrap();
        std::os::unix::fs::symlink(tmp.path(), tmp.path().join("link")).unwrap();
        let err =
            side_output_error(tmp.path(), SORT_TO_SIMPLEX, "--group::output", "{dir}/link/out.bam");
        assert!(err.contains("--output and --group::output both write to"), "{err}");
        assert!(!tmp.path().join("out.bam").exists(), "no output is created");
    }

    /// The error `runall <chain> -i {input} -o {dir}/out.bam <flag> <side>`
    /// fails with, in `dir` (see [`group_output_is_rejected`]).
    fn side_output_error(dir_path: &Path, chain: &[&str], flag: &str, side: &str) -> String {
        let dir = dir_path.to_str().unwrap();
        let input = fixture(dir_path);
        let input = input.to_str().unwrap();
        let fill = |a: &str| a.replace("{dir}", dir).replace("{input}", input);
        let mut args: Vec<String> = vec!["runall".to_string()];
        args.extend(chain.iter().map(|a| fill(a)));
        args.extend([
            "-i".to_string(),
            input.to_string(),
            "-o".to_string(),
            format!("{dir}/out.bam"),
        ]);
        args.extend([flag.to_string(), fill(side)]);
        let r = RunAll::try_parse_from(&args).expect("the arguments parse");
        format!("{:#}", r.execute("runall test").expect_err("the side output is refused"))
    }

    const FROM_CONSENSUS_TO_CONSENSUS: &[&str] =
        &["--start-from", "consensus", "--stop-after", "consensus", "--consensus", "simplex"];

    /// `--consensus::output` is refused, before any file is touched, when it
    /// cannot be written as asked; the error names the flag. `{dir}` in an
    /// argument is the test's directory, `{input}` the input BAM in it; `-o`
    /// is `{dir}/out.bam`. The explanation of when the chain includes
    /// consensus is given only when it does not (`explains_chain`), and the
    /// hint to add a stage after consensus only when consensus is last
    /// (`hints_a_next_stage`).
    #[rstest]
    #[case::start_from_filter(
        &["--start-from", "filter", "--stop-after", "filter"],
        "{dir}/c.bam", "no consensus stage", true, false
    )]
    #[case::stop_after_dedup(
        &["--start-from", "sort", "--stop-after", "dedup"],
        "{dir}/c.bam", "no consensus stage", true, false
    )]
    #[case::stop_after_group(
        &["--start-from", "sort", "--stop-after", "group"],
        "{dir}/c.bam", "no consensus stage", true, false
    )]
    #[case::stop_after_sort(
        &["--start-from", "sort", "--stop-after", "sort"],
        "{dir}/c.bam", "no consensus stage", true, false
    )]
    #[case::consensus_last_from_sort(
        SORT_TO_SIMPLEX,
        "{dir}/c.bam",
        "the unfiltered consensus BAM is --output",
        false,
        true
    )]
    #[case::consensus_last_from_consensus(
        FROM_CONSENSUS_TO_CONSENSUS,
        "{dir}/c.bam",
        "the unfiltered consensus BAM is --output",
        false,
        true
    )]
    #[case::dash(
        SORT_TO_FILTER,
        "-",
        "--consensus::output cannot be a standard stream",
        false,
        false
    )]
    #[case::dev_stdout(
        SORT_TO_FILTER,
        "/dev/stdout",
        "--consensus::output cannot be a standard stream",
        false,
        false
    )]
    #[case::dev_fd(
        SORT_TO_FILTER,
        "/dev/fd/1",
        "--consensus::output cannot be a standard stream",
        false,
        false
    )]
    #[case::dot_segment(
        SORT_TO_FILTER,
        "/dev/./stdout",
        "--consensus::output cannot be a standard stream",
        false,
        false
    )]
    #[case::output(
        SORT_TO_FILTER,
        "{dir}/out.bam",
        "--output and --consensus::output both write to",
        false,
        false
    )]
    #[case::output_dot_segment(
        SORT_TO_FILTER,
        "{dir}/./out.bam",
        "--output and --consensus::output both write to",
        false,
        false
    )]
    #[case::rejects(
        &[SORT_TO_FILTER, &["--rejects", "{dir}/r.bam"]].concat(),
        "{dir}/r.bam", "--rejects and --consensus::output both write to", false, false
    )]
    #[case::stats(
        &[SORT_TO_FILTER, &["--stats", "{dir}/s.txt"]].concat(),
        "{dir}/s.txt", "--stats and --consensus::output both write to", false, false
    )]
    #[case::filter_rejects(
        &[SORT_TO_FILTER, &["--filter::rejects", "{dir}/fr.bam"]].concat(),
        "{dir}/fr.bam", "--filter::rejects and --consensus::output both write to", false, false
    )]
    #[case::filter_stats(
        &[SORT_TO_FILTER, &["--filter::stats", "{dir}/fs.txt"]].concat(),
        "{dir}/fs.txt", "--filter::stats and --consensus::output both write to", false, false
    )]
    #[case::group_metrics_fan_out(
        &[SORT_TO_FILTER, &["--group::metrics", "{dir}/m"]].concat(),
        "{dir}/m.grouping_metrics.txt", "--group::metrics and --consensus::output both write to",
        false, false
    )]
    #[case::all_metrics(
        &[SORT_TO_FILTER, &["--all-metrics", "{dir}/all"]].concat(),
        "{dir}/all.group.family_sizes.txt", "and --consensus::output both write to", false, false
    )]
    #[case::group_output(
        &[SORT_TO_FILTER, &["--group::output", "{dir}/side.bam"]].concat(),
        "{dir}/side.bam", "--group::output and --consensus::output both write to", false, false
    )]
    #[case::input(SORT_TO_FILTER, "{input}", "is the same file as --input", false, false)]
    fn consensus_output_is_rejected(
        #[case] chain: &[&str],
        #[case] side: &str,
        #[case] expected: &str,
        #[case] explains_chain: bool,
        #[case] hints_a_next_stage: bool,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let err = side_output_error(tmp.path(), chain, "--consensus::output", side);
        assert!(err.contains(expected), "expected {expected:?} in: {err}");
        assert!(err.contains("--consensus::output"), "the error names the flag: {err}");
        assert_eq!(err.contains("derived chain:"), explains_chain, "{err}");
        assert_eq!(
            err.contains("add --stop-after filter, or --realign"),
            hints_a_next_stage,
            "{err}"
        );
        assert!(!tmp.path().join("out.bam").exists(), "no output is created");
    }

    /// A `--consensus::output` spelled through a symlink (to `/dev/stdout`, or
    /// to the directory of `--output`) is refused all the same.
    #[cfg(unix)]
    #[rstest]
    #[case::link_to_stdout("/dev/stdout", "{dir}/link", "cannot be a standard stream")]
    #[case::linked_output_dir(
        "{dir}",
        "{dir}/link/out.bam",
        "--output and --consensus::output both write to"
    )]
    fn consensus_output_through_a_symlink_is_rejected(
        #[case] target: &str,
        #[case] side: &str,
        #[case] expected: &str,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let target = target.replace("{dir}", tmp.path().to_str().unwrap());
        std::os::unix::fs::symlink(target, tmp.path().join("link")).unwrap();
        let err = side_output_error(tmp.path(), SORT_TO_FILTER, "--consensus::output", side);
        assert!(err.contains(expected), "expected {expected:?} in: {err}");
        assert!(err.contains("--consensus::output"), "{err}");
        assert!(!tmp.path().join("out.bam").exists(), "no output is created");
    }

    /// `--consensus::output` is accepted wherever a stage runs after
    /// consensus, for each caller (argument checks only: no reference or
    /// aligner is needed).
    #[rstest]
    #[case::sort_to_filter(SORT_TO_FILTER)]
    #[case::sort_to_filter_realign(&[SORT_TO_FILTER, &["--realign"]].concat())]
    #[case::sort_to_consensus_realign(&[SORT_TO_SIMPLEX, &["--realign"]].concat())]
    #[case::group_to_filter_simplex(
        &["--start-from", "group", "--stop-after", "filter", "--consensus", "simplex"]
    )]
    #[case::group_to_filter_duplex(
        &["--start-from", "group", "--stop-after", "filter", "--consensus", "duplex",
          "--group::strategy", "paired"]
    )]
    #[case::group_to_filter_codec(
        &["--start-from", "group", "--stop-after", "filter", "--consensus", "codec"]
    )]
    #[case::consensus_to_filter(
        &["--start-from", "consensus", "--stop-after", "filter", "--consensus", "simplex"]
    )]
    #[case::with_group_output(&[SORT_TO_FILTER, &["--group::output", "g.bam"]].concat())]
    fn consensus_output_is_accepted(#[case] chain: &[&str]) {
        let mut args = vec!["runall"];
        args.extend_from_slice(chain);
        args.extend(["-i", "in.bam", "-o", "out.bam", "--consensus::output", "c.bam"]);
        let r = RunAll::try_parse_from(&args).expect("the arguments parse");
        let stages = r.derive_stages().expect("the chain derives");
        r.validate_side_outputs(&stages).expect("--consensus::output is accepted");
    }

    /// Without the `cram` feature a `.cram` side output is refused by the
    /// chain validator, before any file is created, in `add_sink`'s words.
    #[cfg(not(feature = "cram"))]
    #[rstest]
    #[case::group(SORT_TO_SIMPLEX, "--group::output", "g.cram")]
    #[case::consensus(SORT_TO_FILTER, "--consensus::output", "c.cram")]
    fn side_output_cram_needs_the_cram_feature(
        #[case] chain: &[&str],
        #[case] flag: &str,
        #[case] name: &str,
    ) {
        let tmp = tempfile::tempdir().unwrap();
        let input = fixture(tmp.path());
        let side = tmp.path().join(name);
        let out = tmp.path().join("out.bam");
        let mut args: Vec<String> = vec!["runall".to_string()];
        args.extend(chain.iter().map(|a| (*a).to_string()));
        args.extend([
            "-i".to_string(),
            input.display().to_string(),
            "-o".to_string(),
            out.display().to_string(),
            flag.to_string(),
            side.display().to_string(),
        ]);
        let r = RunAll::try_parse_from(&args).unwrap();
        let err = format!("{:#}", r.execute("runall test").unwrap_err());
        assert!(
            err.contains(&crate::pipeline::chains::validate::cram_requires_feature(&side)),
            "{err}"
        );
        assert!(!side.exists());
        assert!(!out.exists(), "the run must fail before creating the primary output");
    }

    /// A side output whose stage is not in the chain is reported under its own
    /// flag even with `--ref` and no `--methylation-mode`: the dead side
    /// output, not the `--ref` pairing, is the mistake to name.
    #[rstest]
    #[case::consensus_cram(
        &["--start-from", "sort", "--stop-after", "group"],
        "--consensus::output",
        "c.cram"
    )]
    #[case::group_cram(
        &["--start-from", "consensus", "--stop-after", "filter", "--consensus", "simplex"],
        "--group::output",
        "g.cram"
    )]
    fn dead_side_output_error_wins_over_the_ref_pairing_error(
        #[case] chain: &[&str],
        #[case] flag: &str,
        #[case] side: &str,
    ) {
        let mut args = vec!["runall"];
        args.extend_from_slice(chain);
        args.extend(["-i", "in.bam", "-o", "out.bam", "--ref", "ref.fa", flag, side]);
        let r = RunAll::try_parse_from(&args).unwrap();
        let err = format!("{:#}", r.execute("runall test").unwrap_err());
        assert!(err.starts_with(&format!("{flag}: the derived chain has no ")), "{err}");
        assert!(!err.contains("--methylation-mode"), "{err}");
    }

    /// A `.cram` side output consumes `--ref` (as a `.cram` `--output` does),
    /// so `--ref` without `--methylation-mode` is accepted when only the side
    /// output is CRAM; a `.bam` one does not, nor does a side output whose
    /// stage is not in the chain (the flag is dead).
    #[cfg(feature = "cram")]
    #[rstest]
    #[case::group_cram(SORT_TO_SIMPLEX, "--group::output", "g.cram", true)]
    #[case::group_bam(SORT_TO_SIMPLEX, "--group::output", "g.bam", false)]
    #[case::consensus_cram(SORT_TO_FILTER, "--consensus::output", "c.cram", true)]
    #[case::consensus_bam(SORT_TO_FILTER, "--consensus::output", "c.bam", false)]
    #[case::consensus_cram_without_consensus(
        &["--start-from", "sort", "--stop-after", "group"],
        "--consensus::output",
        "c.cram",
        false
    )]
    fn cram_side_output_counts_as_consuming_the_reference(
        #[case] chain: &[&str],
        #[case] flag: &str,
        #[case] side: &str,
        #[case] expected: bool,
    ) {
        let mut args = vec!["runall"];
        args.extend_from_slice(chain);
        args.extend(["-i", "in.bam", "-o", "out.bam", "--ref", "ref.fa", flag, side]);
        let r = RunAll::try_parse_from(&args).unwrap();
        let stages = r.derive_stages().unwrap();
        assert_eq!(r.cram_consumes_reference(&stages, FileChecks::All), expected);
    }
}

#[cfg(test)]
mod plan_tests {
    use std::path::Path;

    use clap::Parser;
    use rstest::rstest;

    use super::*;

    /// `runall <args>` with `{dir}` replaced by `dir`.
    fn parse_in(dir: &Path, args: &[&str]) -> RunAll {
        let mut argv = vec!["runall".to_string()];
        argv.extend(args.iter().map(|a| a.replace("{dir}", &dir.display().to_string())));
        RunAll::try_parse_from(argv).expect("valid args")
    }

    /// Each `--start-from`, with every path naming a file that does not exist.
    #[rstest]
    #[case::extract(&["--start-from", "extract", "--stop-after", "zipper", "--extract::inputs",
        "{dir}/r1.fq", "{dir}/r2.fq", "--extract::read-structures", "8M+T", "+T",
        "--extract::sample", "s", "--extract::library", "l", "--aligner::preset", "bwa-mem3",
        "--ref", "{dir}/ref.fa"])]
    #[case::correct(&["--start-from", "correct", "--stop-after", "correct", "-i", "{dir}/in.bam",
        "--correct::umi-files", "{dir}/umis.txt", "--correct::min-distance", "1",
        "--correct::max-mismatches", "1"])]
    #[case::align(&["--start-from", "align", "--stop-after", "zipper", "-i", "{dir}/in.bam",
        "--aligner::preset", "bwa-mem3", "--ref", "{dir}/ref.fa"])]
    #[case::zipper(&["--start-from", "zipper", "--stop-after", "zipper", "-i", "{dir}/in.bam",
        "--unmapped", "{dir}/u.bam", "--ref", "{dir}/ref.fa"])]
    #[case::sort(&["--start-from", "sort", "--stop-after", "sort", "-i", "{dir}/in.bam"])]
    #[case::group(&["--start-from", "group", "--stop-after", "group", "-i", "{dir}/in.bam",
        "--group::strategy", "adjacency"])]
    #[case::consensus(&["--start-from", "consensus", "--stop-after", "consensus", "--consensus",
        "simplex", "-i", "{dir}/in.bam", "--simplex::min-reads", "1"])]
    #[case::filter(&["--start-from", "filter", "--stop-after", "filter", "-i", "{dir}/in.bam",
        "--filter::min-reads", "1", "--filter::ref", "{dir}/ref.fa"])]
    #[case::dedup(&["--start-from", "dedup", "--stop-after", "dedup", "-i", "{dir}/in.bam"])]
    fn plan_without_file_checks_needs_no_files(#[case] args: &[&str]) {
        let dir = tempfile::tempdir().unwrap();
        let mut args = args.to_vec();
        args.extend(["-o", "{dir}/out.bam"]);
        let run = parse_in(dir.path(), &args);
        run.plan(FileChecks::None).expect("explain needs no file");
        assert!(run.plan(FileChecks::All).is_err(), "a run needs the files");
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0, "nothing was created");
    }

    #[rstest]
    #[case::align_chain(
        &["--start-from", "align", "--stop-after", "zipper", "-i", "in.bam", "-o", "out.bam",
            "--aligner::preset", "bwa-mem3", "--ref", "{dir}/ref.fa"],
        vec!["no sequence-dictionary file found next to --ref {dir}/ref.fa: fgumi zipper and the \
              run fail without it (samtools dict {dir}/ref.fa -o {dir}/ref.fa.dict)"]
    )]
    #[case::sort_chain(&["--start-from", "sort", "--stop-after", "sort", "-i", "in.bam", "-o",
        "out.bam"], vec![])]
    fn plan_notes_a_missing_dict(#[case] args: &[&str], #[case] expected: Vec<&str>) {
        let dir = tempfile::tempdir().unwrap();
        let plan = parse_in(dir.path(), args).plan(FileChecks::None).unwrap();
        let expected: Vec<String> = expected
            .iter()
            .map(|n| n.replace("{dir}", &dir.path().display().to_string()))
            .collect();
        assert_eq!(plan.notes, expected);
    }

    /// Argument errors are the same whether or not files are checked (the
    /// inputs exist, so only the argument error can fail either). `--ref`
    /// without `--methylation-mode` is not here: with `cram`, whether it fails
    /// depends on the input's content, which explain does not read (see
    /// `explain`'s `ref_only_if_cram`).
    #[rstest]
    #[case::backwards_stages(&["--start-from", "group", "--stop-after", "sort", "-i",
        "{dir}/in.bam"])]
    #[case::group_output_on_last_stage(&["--start-from", "group", "--stop-after", "group", "-i",
        "{dir}/in.bam", "--group::strategy", "adjacency", "--group::output", "{dir}/g.bam"])]
    #[case::realign_stopping_at_group(&["--start-from", "group", "--stop-after", "group", "-i",
        "{dir}/in.bam", "--group::strategy", "adjacency", "--realign", "--aligner::preset",
        "bwa-mem3", "--ref", "{dir}/ref.fa"])]
    #[case::output_is_rejects(&["--start-from", "group", "--stop-after", "consensus",
        "--consensus", "simplex", "-i", "{dir}/in.bam", "--group::strategy", "adjacency",
        "--simplex::min-reads", "1", "--rejects", "{dir}/out.bam"])]
    #[case::missing_group_strategy(&["--start-from", "group", "--stop-after", "group", "-i",
        "{dir}/in.bam"])]
    #[case::preset_and_command(&["--start-from", "align", "--stop-after", "zipper", "-i",
        "{dir}/in.bam", "--ref", "{dir}/ref.fa", "--aligner::preset", "bwa-mem3",
        "--aligner::command", "x {ref}"])]
    fn plan_argument_errors_do_not_depend_on_file_checks(#[case] args: &[&str]) {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("in.bam"), b"x").unwrap();
        std::fs::write(dir.path().join("ref.fa"), b">chr1\nACGT\n").unwrap();
        std::fs::write(dir.path().join("ref.fa.dict"), b"@HD\tVN:1.6\n").unwrap();
        let mut args = args.to_vec();
        args.extend(["-o", "{dir}/out.bam"]);
        let run = parse_in(dir.path(), &args);
        // The whole chain, so a shared context over different causes differs.
        let all = format!("{:#}", run.plan(FileChecks::All).err().expect("an argument error"));
        let none = format!("{:#}", run.plan(FileChecks::None).err().expect("an argument error"));
        assert_eq!(none, all);
    }
}

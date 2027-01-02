//! `fgumi runall --explain`: the standalone commands equivalent to a run.
//!
//! `RunAll::plan` validates the arguments as a run does (without reading a
//! file), and the chain spec it builds passes the build's own argument checks;
//! `explain` turns the plan into an `Explanation` (one `Block` per stage, each
//! holding the `ShellCommand`s it runs), and `render` prints it as a shell
//! script. Three sources fill each command, in this order of authority:
//!
//! 1. values runall forces or derives (sort orders, `--all-metrics` paths, the
//!    aligner command line), read from the validated plan;
//! 2. the per-stage flags the user typed (`--<stage>::<name>`), printed as
//!    `--<name>` on that stage's command;
//! 3. the top-level flags the user typed, on each command that takes them.
//!
//! Every `runall` argument is accounted for by `classify`; one with no
//! standalone form is explained in a `# NOTE:` line.

use std::collections::HashSet;
use std::ffi::{OsStr, OsString};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::LazyLock;

use anyhow::{Context as _, Result, bail};
use clap::CommandFactory;

use super::{FileChecks, RunAll, RunPlan};
use crate::pipeline::chains::{SideBoundary, SourceSpec, Stage};

/// The script `runall --explain` prints for `run`.
///
/// # Errors
///
/// Any argument error a run reports (without reading a file), a derived
/// intermediate file that is one of the run's own files, or a value the
/// script cannot hold.
pub(super) fn script(run: &RunAll) -> Result<String> {
    render(&explained(run)?)
}

/// `run`, validated as a run validates it before reading a file, and
/// explained.
fn explained(run: &RunAll) -> Result<Explanation> {
    let plan = run.plan(FileChecks::None)?;
    crate::pipeline::chains::validate::validate_spec(&plan.spec)?;
    crate::pipeline::chains::validate::validate_stage_arguments(&plan.spec)?;
    let explanation = explain(run, &plan)?;
    // After `explain`: the derived intermediates are write targets too.
    explanation.check_intermediates(&plan)?;
    Ok(explanation)
}

// ============================================================================
// The arguments as typed
// ============================================================================

/// One argument the command line gave: its clap id and the raw values of each
/// occurrence, in order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GivenArg {
    /// The argument's clap id.
    pub id: String,
    /// The raw values of each occurrence, as typed.
    pub occurrences: Vec<Vec<OsString>>,
}

/// The arguments a `runall` command line gave (not defaults, not environment).
///
/// Filled by clap like [`crate::commands::runall::SortOrderGiven`]: a flattened
/// group with no arguments of its own, which clap hands the whole matches.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct GivenArgs(pub Vec<GivenArg>);

impl GivenArgs {
    /// The argument with clap id `id`, if the command line gave it.
    #[must_use]
    pub fn get(&self, id: &str) -> Option<&GivenArg> {
        self.0.iter().find(|arg| arg.id == id)
    }
}

/// The ids of `runall`'s argument groups (clap's derive adds one per flattened
/// struct). The matches list a group that was given, with the ids of its given
/// members as its values; it is not an argument, so it is not captured.
static RUNALL_GROUP_IDS: LazyLock<HashSet<String>> = LazyLock::new(|| {
    RunAll::command().get_groups().map(|group| group.get_id().to_string()).collect()
});

impl clap::FromArgMatches for GivenArgs {
    fn from_arg_matches(matches: &clap::ArgMatches) -> Result<Self, clap::Error> {
        let mut given = Vec::new();
        for id in matches.ids() {
            let id = id.as_str();
            if RUNALL_GROUP_IDS.contains(id)
                || matches.value_source(id) != Some(clap::parser::ValueSource::CommandLine)
            {
                continue;
            }
            if let Ok(Some(occurrences)) = matches.try_get_raw_occurrences(id) {
                given.push(GivenArg {
                    id: id.to_string(),
                    occurrences: occurrences
                        .map(|values| values.map(std::ffi::OsStr::to_os_string).collect())
                        .collect(),
                });
            }
        }
        Ok(Self(given))
    }

    fn update_from_arg_matches(&mut self, matches: &clap::ArgMatches) -> Result<(), clap::Error> {
        let given = Self::from_arg_matches(matches)?;
        if !given.0.is_empty() {
            *self = given;
        }
        Ok(())
    }
}

impl clap::Args for GivenArgs {
    fn augment_args(cmd: clap::Command) -> clap::Command {
        cmd
    }

    fn augment_args_for_update(cmd: clap::Command) -> clap::Command {
        cmd
    }
}

// ============================================================================
// The standalone commands, and what each runall argument becomes
// ============================================================================

/// The standalone commands explain prints.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Tool {
    Extract,
    Correct,
    Fastq,
    Zipper,
    Sort,
    Group,
    #[cfg(feature = "consensus")]
    Simplex,
    #[cfg(feature = "consensus")]
    Duplex,
    #[cfg(feature = "consensus")]
    Codec,
    Filter,
    Realign,
    Dedup,
}

impl Tool {
    /// Every tool.
    const ALL: &'static [Tool] = &[
        Tool::Extract,
        Tool::Correct,
        Tool::Fastq,
        Tool::Zipper,
        Tool::Sort,
        Tool::Group,
        #[cfg(feature = "consensus")]
        Tool::Simplex,
        #[cfg(feature = "consensus")]
        Tool::Duplex,
        #[cfg(feature = "consensus")]
        Tool::Codec,
        Tool::Filter,
        Tool::Realign,
        Tool::Dedup,
    ];

    /// The `fgumi` subcommand name.
    fn subcommand(self) -> &'static str {
        match self {
            Tool::Extract => "extract",
            Tool::Correct => "correct",
            Tool::Fastq => "fastq",
            Tool::Zipper => "zipper",
            Tool::Sort => "sort",
            Tool::Group => "group",
            #[cfg(feature = "consensus")]
            Tool::Simplex => "simplex",
            #[cfg(feature = "consensus")]
            Tool::Duplex => "duplex",
            #[cfg(feature = "consensus")]
            Tool::Codec => "codec",
            Tool::Filter => "filter",
            Tool::Realign => "realign",
            Tool::Dedup => "dedup",
        }
    }

    /// The standalone command's own parser, named as `fgumi` names it.
    fn command(self) -> clap::Command {
        let command = match self {
            Tool::Extract => crate::commands::extract::Extract::command(),
            Tool::Correct => crate::commands::correct::CorrectUmis::command(),
            Tool::Fastq => crate::commands::fastq::Fastq::command(),
            Tool::Zipper => crate::commands::zipper::Zipper::command(),
            Tool::Sort => crate::commands::sort::Sort::command(),
            Tool::Group => crate::commands::group::GroupReadsByUmi::command(),
            #[cfg(feature = "consensus")]
            Tool::Simplex => crate::commands::simplex::Simplex::command(),
            #[cfg(feature = "consensus")]
            Tool::Duplex => crate::commands::duplex::Duplex::command(),
            #[cfg(feature = "consensus")]
            Tool::Codec => crate::commands::codec::Codec::command(),
            Tool::Filter => crate::commands::filter::Filter::command(),
            Tool::Realign => crate::commands::realign::Realign::command(),
            Tool::Dedup => crate::commands::dedup::MarkDuplicates::command(),
        };
        command.name(self.subcommand())
    }
}

/// The long names each tool accepts, computed once from the tools' parsers.
static TOOL_LONGS: LazyLock<Vec<(Tool, HashSet<String>)>> = LazyLock::new(|| {
    Tool::ALL
        .iter()
        .map(|&tool| {
            let longs = tool
                .command()
                .get_arguments()
                .filter_map(|arg| arg.get_long().map(str::to_string))
                .collect();
            (tool, longs)
        })
        .collect()
});

/// The long names of the scheduler options (`SchedulerOptions`).
static SCHEDULER_LONGS: LazyLock<HashSet<String>> = LazyLock::new(|| {
    use clap::Args;
    crate::commands::common::SchedulerOptions::augment_args(clap::Command::new("scheduler"))
        .get_arguments()
        .filter_map(|arg| arg.get_long().map(str::to_string))
        .collect()
});

/// Whether `tool` accepts `--<long>`.
fn tool_has(tool: Tool, long: &str) -> bool {
    TOOL_LONGS.iter().any(|(t, longs)| *t == tool && longs.contains(long))
}

/// Every tool that accepts `--<long>`, under that name.
fn tools_having(long: &str) -> Vec<(Tool, String)> {
    Tool::ALL
        .iter()
        .filter(|&&tool| tool_has(tool, long))
        .map(|&tool| (tool, long.to_string()))
        .collect()
}

/// `tools`, each under `long`.
fn on(tools: &[Tool], long: &str) -> Vec<(Tool, String)> {
    tools.iter().map(|&tool| (tool, long.to_string())).collect()
}

/// The tools that take the queue-memory options (`--max-memory`,
/// `--memory-reserve`, `--memory-per-thread`) with runall's meaning. `fgumi
/// sort`'s `--max-memory` is its sort buffer (`--sort::max-memory`), and `fgumi
/// zipper` has none.
const QUEUE_MEMORY_TOOLS: &[Tool] = &[
    Tool::Extract,
    Tool::Correct,
    Tool::Fastq,
    Tool::Group,
    #[cfg(feature = "consensus")]
    Tool::Simplex,
    #[cfg(feature = "consensus")]
    Tool::Duplex,
    #[cfg(feature = "consensus")]
    Tool::Codec,
    Tool::Filter,
    Tool::Dedup,
    Tool::Realign,
];

/// The note for `--pipeline-trace-out` and `--pipeline-telemetry-out`.
const TRACE_OUT_NOTE: &str =
    "each command would overwrite the same file; pass it to the one command you want traced";

/// What explain does with one `runall` argument.
#[derive(Debug, PartialEq, Eq)]
enum ArgRole {
    /// `--<prefix>::<name>`: printed as `--<long>` on `tool` when typed.
    Stage { tool: Tool, long: String },
    /// Printed on each listed tool under its long name, when typed.
    TopLevel { on: Vec<(Tool, String)> },
    /// Printed by the stage builders, from the plan, on the commands of the
    /// stages the run gives it to; a `# NOTE:` says when no stage takes it.
    PlanDriven,
    /// Shapes the command list or is placed by position; never printed as itself.
    Structural,
    /// Rendered into the aligner's command line, or (on `fgumi realign`) passed
    /// through under its own name.
    Aligner,
    /// No standalone form: the note printed when it is typed.
    RunallOnly(&'static str),
}

/// What explain does with the `runall` argument `arg`, by its long name;
/// `None` for an argument this table does not know (a test fails on it).
fn classify(arg: &clap::Arg) -> Option<ArgRole> {
    let long = arg.get_long()?;
    let role = match long {
        "input"
        | "output"
        | "unmapped"
        | "start-from"
        | "stop-after"
        | "consensus"
        | "realign"
        | "explain"
        | "all-metrics"
        | "group::output"
        | "consensus::output"
        | "group::compression-level"
        | "group::output-order"
        | "group::write-index"
        | "consensus::compression-level"
        | "help" => ArgRole::Structural,
        "threads" => ArgRole::TopLevel { on: on(Tool::ALL, "threads") },
        "compression-level" => ArgRole::TopLevel {
            on: on(
                &Tool::ALL.iter().copied().filter(|&t| t != Tool::Fastq).collect::<Vec<_>>(),
                "compression-level",
            ),
        },
        "max-memory" | "memory-reserve" | "memory-per-thread" => {
            ArgRole::TopLevel { on: on(QUEUE_MEMORY_TOOLS, long) }
        }
        "pipeline-trace-out" | "pipeline-telemetry-out" => ArgRole::RunallOnly(TRACE_OUT_NOTE),
        "rejects" | "stats" | "read-name-prefix" | "read-group-id" | "methylation-mode" | "ref"
        | "aligner-bin" => ArgRole::PlanDriven,
        "async-reader" => ArgRole::TopLevel { on: tools_having(long) },
        _ if SCHEDULER_LONGS.contains(long) => ArgRole::TopLevel { on: tools_having(long) },
        _ if long.starts_with("aligner::") => ArgRole::Aligner,
        _ => {
            let (prefix, name) = long.split_once("::")?;
            let tool = match prefix {
                "extract" => Tool::Extract,
                "correct" => Tool::Correct,
                "zipper" => Tool::Zipper,
                "sort" => Tool::Sort,
                "group" => Tool::Group,
                #[cfg(feature = "consensus")]
                "simplex" => Tool::Simplex,
                #[cfg(feature = "consensus")]
                "duplex" => Tool::Duplex,
                #[cfg(feature = "consensus")]
                "codec" => Tool::Codec,
                "filter" => Tool::Filter,
                "realign" => Tool::Realign,
                "dedup" => Tool::Dedup,
                _ => return None,
            };
            ArgRole::Stage { tool, long: name.to_string() }
        }
    };
    Some(role)
}

// ============================================================================
// The model
// ============================================================================

/// The script explain prints.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Explanation {
    /// The stages, as the header's `# Stages:` line names them.
    stages: Vec<String>,
    /// The intermediate files the commands write that the fused run does not,
    /// each with the stage that writes it.
    intermediates: Vec<(PathBuf, &'static str)>,
    /// `# NOTE:` lines for the whole script.
    notes: Vec<String>,
    /// The `mktemp -d` template of the scratch directory the script creates
    /// at its start and removes when it exits, when it needs one.
    work_dir: Option<PathBuf>,
    /// One block per stage, after any block that prepares for it.
    blocks: Vec<Block>,
}

/// One stage's commands, or the commands that prepare for one.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Block {
    /// The `# <title>` comment.
    title: String,
    /// `# NOTE:` lines for this block.
    notes: Vec<String>,
    /// The commands, connected by pipes when there is more than one.
    pipeline: Vec<ShellCommand>,
}

/// One command of a block.
#[derive(Debug, Clone, PartialEq, Eq)]
enum ShellCommand {
    /// `fgumi <subcommand> <options…>`; each option is a flag with its values.
    Fgumi { tool: Tool, options: Vec<(String, Vec<OsString>)> },
    /// Shell text printed as is (the aligner).
    Shell(String),
}

/// Where one stage's output goes: what its command writes and the next reads.
#[derive(Debug, Clone, PartialEq, Eq)]
struct BoundaryOutput {
    /// What the stage's command writes and the next stage's reads.
    path: PathBuf,
    /// `Some` only for a side output with its own compression level.
    compression_level: Option<u32>,
    /// Whether `path` is an intermediate the fused run does not write (not a
    /// side output it writes too).
    derived: bool,
    /// What the header must say about this boundary.
    note: Option<String>,
    /// A coordinate-sorted side output (`--group::output-order coordinate`):
    /// the stage writes the derived `path`, and a `fgumi sort` block after the
    /// stage's turns it into this side output.
    then_sort: Option<crate::pipeline::chains::SideOutput>,
}

/// The prefix of a path in the script's scratch directory: a NUL, which no
/// path given on the command line can hold, so only explain makes one.
/// [`script_word`] prints it as [`crate::aligner::EXPLAIN_SCRIPT_WORK_DIR`].
const IN_WORK_DIR: &str = "\0work_dir/";

/// The stem of the intermediate file names when `--output` cannot name them:
/// `runall` in the script's scratch directory.
const STREAM_OUTPUT_STEM: &str = "\0work_dir/runall";

/// The stem of the intermediate file names, from `--output`.
fn output_stem(output: &Path) -> &Path {
    if output_is_not_a_file(output) { Path::new(STREAM_OUTPUT_STEM) } else { output }
}

/// The part of `text` after [`IN_WORK_DIR`], when `text` is in the script's
/// scratch directory.
fn in_work_dir(text: &str) -> Option<&str> {
    text.strip_prefix(IN_WORK_DIR)
}

/// Whether `path` is in the script's scratch directory.
fn is_in_work_dir(path: &Path) -> bool {
    path.to_str().is_some_and(|text| in_work_dir(text).is_some())
}

/// `text` as one shell word, a path in the script's scratch directory as
/// `"$work_dir"/<name>`.
fn script_word(text: &str) -> String {
    match in_work_dir(text) {
        Some(name) => format!("{}/{}", crate::aligner::EXPLAIN_SCRIPT_WORK_DIR, quote(name)),
        None => quote(text),
    }
}

/// `path` for a `#` line: a path in the script's scratch directory as
/// `$work_dir/<name>`.
fn script_display(path: &Path) -> String {
    match path.to_str().and_then(in_work_dir) {
        Some(name) => format!("$work_dir/{name}"),
        None => path.display().to_string(),
    }
}

/// The `mktemp -d` template of the script's scratch directory: beside
/// `--output` (so a file moved from it to an intermediate is renamed, never
/// copied over), or in the current directory when `--output` names no file.
fn work_dir_template(output: &Path) -> PathBuf {
    if output_is_not_a_file(output) {
        PathBuf::from("runall.work.XXXXXX")
    } else {
        output.with_file_name(format!("{}.work.XXXXXX", file_stem(output)))
    }
}

/// Whether `--output` is a standard stream or the null device (however it is
/// spelled or reached, e.g. `/dev//null` or a symlink to it), so it cannot name
/// the intermediate files.
fn output_is_not_a_file(output: &Path) -> bool {
    super::names_a_standard_stream(output)
        || output == Path::new("/dev/null")
        || crate::commands::common::is_null_device(output)
}

/// `<stem>.<stage>.bam` beside `output` (see [`file_stem`]).
fn intermediate_path(output: &Path, stage: &str) -> PathBuf {
    output.with_file_name(format!("{}.{stage}.bam", file_stem(output)))
}

/// `output`'s file name minus one trailing `.bam`, `.sam` or `.cram` (in any
/// case), else the whole name.
fn file_stem(output: &Path) -> String {
    let name = output.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let lower = name.to_ascii_lowercase();
    [".bam", ".sam", ".cram"]
        .iter()
        .find_map(|ext| lower.strip_suffix(ext).map(|s| &name[..s.len()]))
        .filter(|s| !s.is_empty())
        .unwrap_or(&name)
        .to_string()
}

/// The runall stage name of `stage`, as intermediate names use it.
fn stage_name(stage: Stage) -> &'static str {
    match stage {
        Stage::Extract => "extract",
        Stage::Correct => "correct",
        // The align pipe's output is what `fgumi zipper` writes.
        Stage::Align | Stage::Zipper => "zipper",
        Stage::Sort => "sort",
        Stage::Group => "group",
        Stage::Simplex | Stage::Duplex | Stage::Codec => "consensus",
        Stage::Filter => "filter",
        Stage::Realign => "realign",
        Stage::Dedup => "dedup",
        Stage::Clip
        | Stage::Downsample
        | Stage::Fastq
        | Stage::CopyUmi
        | Stage::Metrics
        | Stage::Retag => "unexpected",
    }
}

/// Where the stage at `index` writes, and so what the next stage reads.
///
/// A side output (`--group::output`, `--consensus::output`) is that file,
/// except the null device, which the next command could not read back (the
/// stage writes a derived intermediate instead, with a note). A side output
/// that exists and is not a regular file (a FIFO, a device) is rejected: the
/// fused run streams on past it, but the next command would have to read it
/// back. A CRAM side output gets a note: reading it back is lossy. A
/// coordinate-sorted side output is a derived intermediate, which the next
/// command reads and a `fgumi sort` block sorts into the side output, so
/// none of those rules apply to it.
///
/// # Errors
///
/// A side output that is an existing non-regular file other than the null
/// device.
fn boundary_output(run: &RunAll, plan: &RunPlan, index: usize) -> Result<BoundaryOutput> {
    let stage = plan.spec.stages[index];
    let derived = BoundaryOutput {
        path: intermediate_path(output_stem(&run.output), stage_name(stage)),
        compression_level: None,
        derived: true,
        note: None,
        then_sort: None,
    };
    let Some(side) = plan.spec.side_outputs.iter().find(|side| side.boundary.is_output_of(stage))
    else {
        return Ok(derived);
    };
    if side.order == crate::pipeline::chains::SideOrder::Coordinate {
        return Ok(BoundaryOutput { then_sort: Some(side.clone()), ..derived });
    }
    if side.path == Path::new("/dev/null") || crate::commands::common::is_null_device(&side.path) {
        let note = format!(
            "{} is the null device: the {} command writes {} instead, for the next command \
             to read",
            side.flag,
            stage_name(stage),
            script_display(&derived.path)
        );
        return Ok(BoundaryOutput { note: Some(note), ..derived });
    }
    if std::fs::metadata(&side.path).is_ok_and(|meta| !meta.is_file()) {
        bail!(
            "--explain cannot print {} {}: it is not a regular file, and the next command \
             would have to read it back (the fused run streams on past it); name a regular file",
            side.flag,
            side.path.display()
        );
    }
    let own_level = match side.boundary {
        SideBoundary::Group => run.group_compression_level,
        SideBoundary::Consensus => run.consensus_compression_level,
    };
    let note = fgumi_bam_io::is_cram_path(&side.path).then(|| {
        format!(
            "{} {} is CRAM, and the next command reads it back: a CRAM round trip is not \
             lossless (MD/NM are regenerated, unmapped records lose MAPQ and CIGAR, aux tag \
             order changes), so later records can differ from the fused run's, which passes \
             them on in memory; name a .bam file to reproduce the run exactly",
            side.flag,
            side.path.display()
        )
    });
    Ok(BoundaryOutput {
        path: side.path.clone(),
        compression_level: own_level,
        derived: false,
        note,
        then_sort: None,
    })
}

// ============================================================================
// Building the explanation
// ============================================================================

/// A typed per-stage flag.
struct StageArg {
    /// Its runall name (`group::strategy`).
    runall_long: String,
    /// The one command it is printed on.
    tool: Tool,
    /// Its name on that command (`strategy`).
    long: String,
    /// The values of each occurrence.
    occurrences: Vec<Vec<OsString>>,
    /// Whether it is a `SetTrue` flag (printed without a value).
    set_true: bool,
}

/// A typed top-level flag.
struct TopArg {
    /// Its runall name.
    long: String,
    /// The commands that take it, with its name on each (empty for a
    /// plan-driven flag).
    on: Vec<(Tool, String)>,
    /// The values of each occurrence.
    occurrences: Vec<Vec<OsString>>,
    /// Whether it is a `SetTrue` flag (printed without a value).
    set_true: bool,
    /// Whether the stage builders place it from the plan
    /// ([`ArgRole::PlanDriven`]).
    plan_driven: bool,
}

/// The typed arguments, classified, in `RunAll::command()` definition order.
struct Typed {
    /// The per-stage flags.
    stage: Vec<StageArg>,
    /// The top-level flags.
    top: Vec<TopArg>,
    /// `(runall long, occurrences)` of the `--aligner::*` flags.
    aligner: Vec<(String, Vec<Vec<OsString>>)>,
    /// `(runall long, note)`.
    runall_only: Vec<(String, &'static str)>,
}

impl Typed {
    fn new(given: &GivenArgs) -> Result<Self> {
        let command = RunAll::command();
        let mut typed = Typed {
            stage: Vec::new(),
            top: Vec::new(),
            aligner: Vec::new(),
            runall_only: Vec::new(),
        };
        for arg in command.get_arguments() {
            let Some(given) = given.get(arg.get_id().as_str()) else { continue };
            let Some(long) = arg.get_long() else { continue };
            let set_true = matches!(arg.get_action(), clap::ArgAction::SetTrue);
            // clap splits a delimited value (`--duplex::min-reads 3,1,1`) before
            // it is captured; the standalone command takes it as typed.
            let occurrences = match arg.get_value_delimiter() {
                Some(delimiter) => {
                    given.occurrences.iter().map(|values| join_values(values, delimiter)).collect()
                }
                None => given.occurrences.clone(),
            };
            match classify(arg) {
                Some(ArgRole::Stage { tool, long: standalone }) => {
                    typed.stage.push(StageArg {
                        runall_long: long.to_string(),
                        tool,
                        long: standalone,
                        occurrences,
                        set_true,
                    });
                }
                Some(ArgRole::TopLevel { on }) => {
                    let long = long.to_string();
                    typed.top.push(TopArg { long, on, occurrences, set_true, plan_driven: false });
                }
                Some(ArgRole::PlanDriven) => {
                    let long = long.to_string();
                    let on = Vec::new();
                    typed.top.push(TopArg { long, on, occurrences, set_true, plan_driven: true });
                }
                Some(ArgRole::Aligner) => typed.aligner.push((long.to_string(), occurrences)),
                Some(ArgRole::RunallOnly(note)) => typed.runall_only.push((long.to_string(), note)),
                Some(ArgRole::Structural) => {}
                None => {
                    bail!("internal error: --explain does not know the runall argument --{long}")
                }
            }
        }
        Ok(typed)
    }

    /// Whether the per-stage flag printed on `tool` as `--<long>` was typed.
    fn stage_typed(&self, tool: Tool, long: &str) -> bool {
        self.stage.iter().any(|arg| arg.tool == tool && arg.long == long)
    }

    /// The last raw value of the per-stage flag `--<runall_long>`, if typed.
    fn stage_value(&self, runall_long: &str) -> Option<OsString> {
        self.stage
            .iter()
            .find(|arg| arg.runall_long == runall_long)
            .and_then(|arg| arg.occurrences.last()?.last().cloned())
    }

    /// The last value of the last occurrence of the top-level flag `--<long>`,
    /// if typed.
    fn top_value(&self, long: &str) -> Option<OsString> {
        self.top
            .iter()
            .find(|arg| arg.long == long)
            .and_then(|arg| arg.occurrences.last()?.last().cloned())
    }
}

/// One occurrence's `values`, joined by `delimiter` into the one value typed.
fn join_values(values: &[OsString], delimiter: char) -> Vec<OsString> {
    if values.is_empty() {
        return Vec::new();
    }
    let mut joined = OsString::new();
    for (i, value) in values.iter().enumerate() {
        if i > 0 {
            joined.push(delimiter.encode_utf8(&mut [0; 4]));
        }
        joined.push(value);
    }
    vec![joined]
}

/// A `fgumi` command under construction: options in the order they are added,
/// the first for a flag winning over a later one for the same flag.
struct CommandBuilder {
    tool: Tool,
    options: Vec<(String, Vec<OsString>)>,
}

impl CommandBuilder {
    fn new(tool: Tool) -> Self {
        Self { tool, options: Vec::new() }
    }

    fn has(&self, flag: &str) -> bool {
        self.options.iter().any(|(f, _)| f == flag)
    }

    /// Adds `--<long> <values>` unless `--<long>` is already set.
    fn set(&mut self, long: &str, values: &[&OsStr]) {
        let flag = format!("--{long}");
        if !self.has(&flag) {
            self.options.push((flag, values.iter().map(|v| v.to_os_string()).collect()));
        }
    }

    fn set_path(&mut self, long: &str, path: &Path) {
        self.set(long, &[path.as_os_str()]);
    }

    /// Adds the flag once per path, for a flag that repeats.
    fn add_paths(&mut self, long: &str, paths: &[PathBuf]) {
        let flag = format!("--{long}");
        for path in paths {
            self.options.push((flag.clone(), vec![path.clone().into_os_string()]));
        }
    }

    fn set_str(&mut self, long: &str, value: &str) {
        self.set(long, &[OsStr::new(value)]);
    }

    /// Adds every occurrence of a typed flag, unless the flag is already set.
    fn set_typed(&mut self, long: &str, occurrences: &[Vec<OsString>], set_true: bool) {
        let flag = format!("--{long}");
        if self.has(&flag) {
            return;
        }
        for values in occurrences {
            let values = if set_true { Vec::new() } else { values.clone() };
            self.options.push((flag.clone(), values));
        }
    }

    fn finish(self) -> ShellCommand {
        ShellCommand::Fgumi { tool: self.tool, options: self.options }
    }
}

/// What every command of the script shares.
struct Context<'a> {
    run: &'a RunAll,
    plan: &'a RunPlan,
    typed: Typed,
    /// Whether `--async-reader` has been placed (it goes on the first command only).
    async_reader_placed: bool,
}

impl Context<'_> {
    /// Adds the typed per-stage flags for `builder`'s tool.
    fn add_stage_flags(&self, builder: &mut CommandBuilder) {
        for StageArg { tool, long, occurrences, set_true, .. } in &self.typed.stage {
            if *tool == builder.tool {
                builder.set_typed(long, occurrences, *set_true);
            }
        }
    }

    /// Adds the typed top-level flags `builder`'s tool takes, and the
    /// compression level (`own_level` for a side output with its own).
    fn add_top_level(&mut self, builder: &mut CommandBuilder, own_level: Option<u32>) {
        let first = !self.async_reader_placed;
        for TopArg { long, on, occurrences, set_true, plan_driven } in &self.typed.top {
            if *plan_driven {
                continue;
            }
            let Some((_, standalone)) = on.iter().find(|(tool, _)| *tool == builder.tool) else {
                continue;
            };
            if long == "async-reader" && !first {
                continue;
            }
            if long == "compression-level" && own_level.is_some() {
                continue;
            }
            builder.set_typed(standalone, occurrences, *set_true);
        }
        if let Some(level) = own_level {
            builder.set_str("compression-level", &level.to_string());
        }
        self.async_reader_placed = true;
    }

    /// The typed value of a top-level flag, as given.
    fn top_value(&self, long: &str) -> Option<OsString> {
        self.typed.top_value(long)
    }
}

/// Whether `path` is stdin by any name, `/dev/fd/0` included.
fn names_stdin(path: &Path) -> bool {
    fgumi_bam_io::is_stdin_path(path) || fgumi_metrics::writer::kernel_alias_fd(path) == Some(0)
}

/// Whether `path` names a descriptor this process was given, other than stdin.
/// The shell that runs the script has no such descriptor.
fn names_other_descriptor(path: &Path) -> bool {
    fgumi_metrics::writer::kernel_alias_fd(path).is_some_and(|fd| fd != 0)
}

/// Rejects FASTQ inputs the script's `fgumi extract` could not read: a
/// descriptor of this process, and stdin under two names.
fn check_fastq_inputs(source: &SourceSpec) -> Result<()> {
    let inputs = match source {
        SourceSpec::Fastqs { paths, .. } => paths.as_slice(),
        SourceSpec::InterleavedFastq { path, .. } => std::slice::from_ref(path),
        _ => return Ok(()),
    };
    if let Some(input) = inputs.iter().find(|input| names_other_descriptor(input)) {
        bail!(
            "--explain cannot print the extract stage for --extract::inputs {}: it names a \
             descriptor of this process, which the script cannot read; give the input as a file \
             or a FIFO",
            input.display()
        );
    }
    if inputs.iter().filter(|input| names_stdin(input)).count() > 1 {
        bail!(
            "--explain cannot print the extract stage: --extract::inputs names stdin more than \
             once, and the script can read it only once"
        );
    }
    Ok(())
}

/// Builds the explanation of `run` from its validated `plan`.
///
/// # Errors
///
/// Returns an error if a stage has no standalone command (an internal error),
/// the aligner's arguments are invalid, or a side output cannot be reproduced.
fn explain(run: &RunAll, plan: &RunPlan) -> Result<Explanation> {
    check_fastq_inputs(&plan.spec.source)?;
    let mut cx = Context { run, plan, typed: Typed::new(&run.given)?, async_reader_placed: false };
    let mut blocks = Vec::new();
    let mut stage_labels = Vec::new();
    let mut intermediates = Vec::new();
    let mut boundary_notes = Vec::new();
    let stages = &plan.spec.stages;
    let last = stages.len().saturating_sub(1);
    // Only the first command can read several: a sort of repeated `--input`s.
    let mut input: Vec<PathBuf> = run.input.clone();
    let mut seen_realign = false;
    let mut align_needs_work_dir = false;

    for (index, &stage) in stages.iter().enumerate() {
        let boundary = (index != last).then(|| boundary_output(run, plan, index)).transpose()?;
        let output = boundary.as_ref().map_or_else(|| run.output.clone(), |b| b.path.clone());
        let own_level = boundary.as_ref().and_then(|b| b.compression_level);
        let block = match stage {
            Stage::Extract => {
                simple_block(&mut cx, "extract", Tool::Extract, &[], &output, own_level, |_, _| {
                    Ok(())
                })
            }
            Stage::Correct => simple_block(
                &mut cx,
                "correct",
                Tool::Correct,
                &input,
                &output,
                own_level,
                |cx, b| {
                    let correct = cx.plan.spec.stage_opts.correct.as_ref();
                    if let Some(rejects) = correct.and_then(|c| c.rejects_path.as_ref()) {
                        b.set_path("rejects", rejects);
                    }
                    if !cx.typed.stage_typed(Tool::Correct, "metrics")
                        && let Some(metrics) = correct.and_then(|c| c.metrics.as_ref())
                    {
                        b.set_path("metrics", metrics);
                    }
                    Ok(())
                },
            ),
            Stage::Align => {
                align_block(&mut cx, input.first().map(PathBuf::as_path), &output, own_level).map(
                    |align| {
                        align_needs_work_dir = align.needs_work_dir;
                        if let Some(copy) = align.input_copy {
                            intermediates.push((copy, "input"));
                        }
                        blocks.extend(align.setup);
                        align.block
                    },
                )
            }
            Stage::Zipper => simple_block(
                &mut cx,
                "zipper",
                Tool::Zipper,
                &input,
                &output,
                own_level,
                |cx, b| {
                    if let Some(unmapped) = &cx.run.unmapped {
                        b.set_path("unmapped", unmapped);
                    }
                    if let Some(reference) = &cx.run.reference {
                        b.set_path("reference", reference);
                    }
                    Ok(())
                },
            ),
            Stage::Sort => {
                // The order the chain builder sorts by: the bag's for the
                // raw-read sort, the builder's own after realign.
                let (title, order) = if seen_realign {
                    let order =
                        crate::pipeline::chains::builder::SORT_ORDER_AFTER_REALIGN.flag_value();
                    (format!("sort ({order})"), order)
                } else {
                    let order = cx
                        .plan
                        .spec
                        .stage_opts
                        .sort
                        .as_ref()
                        .context("the plan has no sort options for its sort stage")?
                        .order
                        .flag_value();
                    ("sort".to_string(), order)
                };
                simple_block(&mut cx, &title, Tool::Sort, &input, &output, own_level, |cx, b| {
                    b.set_str("order", order);
                    set_fused_sort_memory(cx, b);
                    Ok(())
                })
            }
            Stage::Group => {
                simple_block(&mut cx, "group", Tool::Group, &input, &output, own_level, |cx, b| {
                    let group = cx.plan.spec.stage_opts.group.as_ref();
                    if group.is_some_and(|g| g.realign_window)
                        && !cx.typed.stage_typed(Tool::Group, "realign-window")
                    {
                        b.set_str("realign-window", "true");
                    }
                    if !cx.typed.stage_typed(Tool::Group, "metrics")
                        && let Some(prefix) = group.and_then(|g| g.metrics_prefix.as_ref())
                    {
                        b.set_path("metrics", prefix);
                    }
                    Ok(())
                })
            }
            #[cfg(feature = "consensus")]
            Stage::Simplex | Stage::Duplex | Stage::Codec => {
                consensus_block(&mut cx, stage, &input, &output, own_level)
            }
            Stage::Filter => simple_block(
                &mut cx,
                "filter",
                Tool::Filter,
                &input,
                &output,
                own_level,
                |cx, b| {
                    let filter = cx.plan.spec.stage_opts.filter.as_ref();
                    let typed_ref = cx.typed.stage_value("filter::ref");
                    if let Some(reference) = filter.and_then(|f| f.reference.as_ref())
                        && typed_ref.as_deref() != Some(reference.as_os_str())
                    {
                        b.set_path("ref", reference);
                    }
                    if cx.plan.filter_consumes_methylation
                        && let Some(mode) = cx.top_value("methylation-mode")
                    {
                        b.set("methylation-mode", &[mode.as_os_str()]);
                    }
                    if !cx.typed.stage_typed(Tool::Filter, "stats")
                        && let Some(stats) = filter.and_then(|f| f.stats.as_ref())
                    {
                        b.set_path("stats", stats);
                    }
                    Ok(())
                },
            ),
            Stage::Realign => {
                seen_realign = true;
                simple_block(
                    &mut cx,
                    "realign",
                    Tool::Realign,
                    &input,
                    &output,
                    own_level,
                    |cx, b| {
                        if let Some(reference) = &cx.run.reference {
                            b.set_path("ref", reference);
                        }
                        for (long, occurrences) in &cx.typed.aligner {
                            b.set_typed(long, occurrences, false);
                        }
                        if let Some(bin) = &cx.run.aligner_bin {
                            b.set_path("aligner-bin", bin);
                        }
                        if !cx.plan.realign_input_is_duplex
                            && let Some(mode) = cx.top_value("methylation-mode")
                        {
                            b.set("methylation-mode", &[mode.as_os_str()]);
                        }
                        Ok(())
                    },
                )
            }
            Stage::Dedup => {
                simple_block(&mut cx, "dedup", Tool::Dedup, &input, &output, own_level, |cx, b| {
                    let dedup = cx.plan.spec.stage_opts.dedup.as_ref();
                    if !cx.typed.stage_typed(Tool::Dedup, "metrics")
                        && let Some(metrics) = dedup.and_then(|d| d.metrics.as_ref())
                    {
                        b.set_path("metrics", metrics);
                    }
                    if !cx.typed.stage_typed(Tool::Dedup, "family-size-histogram")
                        && let Some(histogram) =
                            dedup.and_then(|d| d.family_size_histogram.as_ref())
                    {
                        b.set_path("family-size-histogram", histogram);
                    }
                    Ok(())
                })
            }
            #[cfg(not(feature = "consensus"))]
            Stage::Simplex | Stage::Duplex | Stage::Codec => {
                bail!("Stage {stage:?} requires building fgumi with the `consensus` feature")
            }
            Stage::Clip
            | Stage::Downsample
            | Stage::Fastq
            | Stage::CopyUmi
            | Stage::Metrics
            | Stage::Retag => bail!(
                "internal error: --explain encountered unexpected stage {stage:?} in a runall \
                 chain; this is a bug in derive_stages"
            ),
        }?;
        stage_labels.push(stage_label(stage, &block));
        blocks.push(block);
        if let Some(boundary) = boundary {
            if let Some(side) = &boundary.then_sort {
                blocks.push(side_sort_block(&mut cx, &boundary.path, side));
            }
            if boundary.derived {
                intermediates.push((boundary.path.clone(), stage_name(stage)));
            }
            boundary_notes.extend(boundary.note);
            input = vec![boundary.path];
        }
    }

    let mut notes = header_notes(&cx, &blocks)?;
    notes.extend(boundary_notes);
    let work_dir = (align_needs_work_dir
        || intermediates.iter().any(|(path, _)| is_in_work_dir(path)))
    .then(|| work_dir_template(&run.output));
    Ok(Explanation { stages: stage_labels, intermediates, notes, work_dir, blocks })
}

/// A fused sort cannot size itself (`auto`): runall uses the standalone
/// default instead, so a sort block given `--sort::max-memory auto` says so.
fn set_fused_sort_memory(cx: &Context<'_>, b: &mut CommandBuilder) {
    let typed_auto = cx.typed.stage_value("sort::max-memory").is_some_and(|v| {
        crate::commands::common::parse_memory(&v.to_string_lossy())
            .is_ok_and(|m| m == crate::commands::common::MemoryLimit::Auto)
    });
    let fused_value = cx.plan.spec.stage_opts.sort.as_ref().map(|s| s.max_memory);
    if typed_auto && fused_value.is_some_and(|m| m != crate::commands::common::MemoryLimit::Auto) {
        b.set_str("max-memory", crate::commands::sort::DEFAULT_SORT_MAX_MEMORY);
    }
}

/// The block that sorts the stage's derived file `input` into the
/// coordinate-sorted side output `side`: `fgumi sort --order coordinate`,
/// with `--write-index` when asked, the side output's own compression level
/// when it has one, and the run's `--sort::*` flags a standalone sort takes
/// (never `--sort::order`: the order is the side output's).
fn side_sort_block(
    cx: &mut Context<'_>,
    input: &Path,
    side: &crate::pipeline::chains::SideOutput,
) -> Block {
    let mut b = CommandBuilder::new(Tool::Sort);
    b.set_path("input", input);
    b.set_path("output", &side.path);
    b.set_str("order", "coordinate");
    if side.write_index {
        b.set("write-index", &[]);
    }
    set_fused_sort_memory(cx, &mut b);
    cx.add_stage_flags(&mut b);
    let own_level = match side.boundary {
        SideBoundary::Group => cx.run.group_compression_level,
        SideBoundary::Consensus => cx.run.consensus_compression_level,
    };
    cx.add_top_level(&mut b, own_level);
    Block {
        title: format!("sort ({}, coordinate)", side.flag),
        notes: Vec::new(),
        pipeline: vec![b.finish()],
    }
}

/// The stage's name on the header's `# Stages:` line.
fn stage_label(stage: Stage, block: &Block) -> String {
    match stage {
        Stage::Align => "align".to_string(),
        _ => block.title.clone(),
    }
}

/// A block with one `fgumi` command: an `--input` per file the tool reads,
/// `--output`, then what `extra` adds, the typed per-stage flags, and the
/// top-level flags.
fn simple_block(
    cx: &mut Context<'_>,
    title: &str,
    tool: Tool,
    input: &[PathBuf],
    output: &Path,
    own_level: Option<u32>,
    extra: impl FnOnce(&Context<'_>, &mut CommandBuilder) -> Result<()>,
) -> Result<Block> {
    let mut builder = CommandBuilder::new(tool);
    builder.add_paths("input", input);
    // Zipper's `--unmapped` and `--reference` follow `--input`.
    if tool == Tool::Zipper {
        extra(cx, &mut builder)?;
        builder.set_path("output", output);
    } else {
        builder.set_path("output", output);
        extra(cx, &mut builder)?;
    }
    cx.add_stage_flags(&mut builder);
    cx.add_top_level(&mut builder, own_level);
    Ok(Block { title: title.to_string(), notes: Vec::new(), pipeline: vec![builder.finish()] })
}

/// The consensus block: the caller's command, with the rejects, stats and
/// metrics paths the plan wired and the reference a methylation caller reads.
#[cfg(feature = "consensus")]
fn consensus_block(
    cx: &mut Context<'_>,
    stage: Stage,
    input: &[PathBuf],
    output: &Path,
    own_level: Option<u32>,
) -> Result<Block> {
    let bag = &cx.plan.spec.stage_opts;
    let (tool, caller, rejects, stats, metrics, reference) = match stage {
        Stage::Simplex => {
            let o = bag.simplex.as_ref();
            (
                Tool::Simplex,
                "simplex",
                o.and_then(|o| o.rejects_opts.rejects.clone()),
                o.and_then(|o| o.stats_opts.stats.clone()),
                o.and_then(|o| o.metrics.clone()),
                o.and_then(|o| o.reference.clone()),
            )
        }
        Stage::Duplex => {
            let o = bag.duplex.as_ref();
            (
                Tool::Duplex,
                "duplex",
                o.and_then(|o| o.rejects_opts.rejects.clone()),
                o.and_then(|o| o.stats_opts.stats.clone()),
                o.and_then(|o| o.metrics.clone()),
                o.and_then(|o| o.reference.clone()),
            )
        }
        _ => {
            let o = bag.codec.as_ref();
            (
                Tool::Codec,
                "codec",
                o.and_then(|o| o.rejects_opts.rejects.clone()),
                o.and_then(|o| o.stats_opts.stats.clone()),
                o.and_then(|o| o.metrics.clone()),
                None,
            )
        }
    };
    let title = format!("consensus ({caller})");
    simple_block(cx, &title, tool, input, output, own_level, |cx, b| {
        if let Some(rejects) = &rejects {
            b.set_path("rejects", rejects);
        }
        if let Some(stats) = &stats {
            b.set_path("stats", stats);
        }
        for long in ["read-name-prefix", "read-group-id"] {
            if let Some(value) = cx.top_value(long) {
                b.set(long, &[value.as_os_str()]);
            }
        }
        if let Some(reference) = &reference {
            if let Some(mode) = cx.top_value("methylation-mode") {
                b.set("methylation-mode", &[mode.as_os_str()]);
            }
            b.set_path("ref", reference);
        }
        if !cx.typed.stage_typed(tool, "metrics")
            && let Some(metrics) = &metrics
        {
            b.set_path("metrics", metrics);
        }
        Ok(())
    })
}

/// The note on saving a streamed stdin input for the align stage.
const STDIN_COPY_NOTE: &str = "this reads the script's stdin: run the script as `bash \
     <script> < <input>` or `<command> | bash <script>`, not on bash's own stdin";

/// The align stage's blocks.
struct AlignBlocks {
    /// What runs first: saving a streamed input, and the aligner's setup.
    setup: Vec<Block>,
    /// The file a streamed input is saved to, when it is.
    input_copy: Option<PathBuf>,
    /// Whether these commands use the script's scratch directory.
    needs_work_dir: bool,
    /// The raw-read align block: `fgumi fastq | <aligner> | fgumi zipper`.
    block: Block,
}

/// The align stage's blocks. The align pipe reads its input twice (`fgumi
/// fastq --input` and `fgumi zipper --unmapped`), so a streamed input (stdin
/// or a FIFO), which the fused run reads once, is first saved to
/// `<stem>.input.bam`: stdin with `cat`, read from the script's own stdin, and
/// a FIFO with `cat -- <fifo>`, so it must be fed again. The copy is written in
/// the script's scratch directory and moved into place, so a rerun fed the
/// copy itself reads it whole before it is replaced.
///
/// # Errors
///
/// No `--ref`, an aligner that cannot be explained, or an input that is a
/// descriptor of this process (`/dev/fd/N`, `/proc/self/fd/N`) other than
/// stdin, which does not exist in the shell that runs the script.
fn align_block(
    cx: &mut Context<'_>,
    input: Option<&Path>,
    output: &Path,
    own_level: Option<u32>,
) -> Result<AlignBlocks> {
    let run = cx.run;
    let Some(reference) = run.reference.as_deref() else {
        bail!(
            "a runall chain that includes align or --realign requires --ref (the aligner \
             reference FASTA with its index files alongside)"
        );
    };
    let Some(input) = input else {
        bail!("internal error: --explain found no input for the align stage");
    };
    let aligner = run.aligner_options()?.explain_command(
        reference,
        run.threading.num_threads(),
        run.aligner_bin.as_deref(),
    )?;

    let reads_stdin = names_stdin(input);
    if names_other_descriptor(input) {
        bail!(
            "--explain cannot print the align stage for --input {}: it names a descriptor of \
             this process, which the script cannot read; give the input as a file, a FIFO \
             or stdin (-)",
            input.display()
        );
    }

    let mut setup = Vec::new();
    let streamed = reads_stdin || fgumi_bam_io::is_stream_input(input);
    let input_copy = streamed.then(|| intermediate_path(output_stem(&run.output), "input"));
    if let Some(copy) = &input_copy {
        let copy_text = copy.to_str().ok_or_else(|| non_utf8(copy, "an intermediate file"))?;
        let cat = if reads_stdin {
            "cat".to_string()
        } else {
            let input_text =
                input.to_str().ok_or_else(|| non_utf8(input, "the align stage's --input"))?;
            format!("cat -- {}", quote(input_text))
        };
        let shell = if in_work_dir(copy_text).is_some() {
            // Already a fresh file of this execution: nothing can be reading it.
            format!("{cat} > {}", script_word(copy_text))
        } else {
            let staged = format!("{}/input.bam", crate::aligner::EXPLAIN_SCRIPT_WORK_DIR);
            format!("{cat} > {staged}\nmv -f -- {staged} {}", quote(copy_text))
        };
        let notes = if reads_stdin { vec![STDIN_COPY_NOTE.to_string()] } else { Vec::new() };
        setup.push(Block {
            title: "save the streamed input (fgumi fastq and fgumi zipper both read it)"
                .to_string(),
            notes,
            pipeline: vec![ShellCommand::Shell(shell)],
        });
    }
    let unmapped = input_copy.as_deref().unwrap_or(input);
    let needs_work_dir = input_copy.is_some() || !aligner.setup.is_empty();
    if !aligner.setup.is_empty() {
        setup.push(Block {
            title: "create the aligner's scratch directory".to_string(),
            notes: Vec::new(),
            pipeline: aligner.setup.into_iter().map(ShellCommand::Shell).collect(),
        });
    }

    let mut fastq = CommandBuilder::new(Tool::Fastq);
    fastq.set_path("input", unmapped);
    // runall feeds the aligner read names without a /1 /2 suffix.
    fastq.set_str(
        "no-read-suffix",
        if crate::pipeline::steps::align::subprocess::FEED_NO_READ_SUFFIX {
            "true"
        } else {
            "false"
        },
    );
    if aligner.input_format == crate::commands::fastq::UnalignedReadFormat::Sam {
        fastq.set_str("format", "sam");
    }
    cx.add_top_level(&mut fastq, None);

    let mut zipper = CommandBuilder::new(Tool::Zipper);
    zipper.set_path("unmapped", unmapped);
    zipper.set_path("reference", reference);
    zipper.set_path("output", output);
    cx.add_stage_flags(&mut zipper);
    cx.add_top_level(&mut zipper, own_level);

    let block = Block {
        title: "align (fgumi fastq | aligner | fgumi zipper)".to_string(),
        notes: aligner.notes,
        pipeline: vec![fastq.finish(), ShellCommand::Shell(aligner.shell), zipper.finish()],
    };
    Ok(AlignBlocks { setup, input_copy, needs_work_dir, block })
}

/// The `--aligner::*` flags that only tune how runall feeds the aligner.
const FEEDING_ONLY_ALIGNER_FLAGS: &[&str] = &[
    "aligner::max-read-ahead",
    "aligner::sub-batch-templates",
    "aligner::dedup-reads",
    "aligner::startup-timeout",
];

/// The header's `# NOTE:` lines.
fn header_notes(cx: &Context<'_>, blocks: &[Block]) -> Result<Vec<String>> {
    let mut notes = cx.plan.notes.clone();
    let stages = &cx.plan.spec.stages;
    let tools: Vec<Tool> = blocks
        .iter()
        .flat_map(|b| &b.pipeline)
        .filter_map(|c| match c {
            ShellCommand::Fgumi { tool, .. } => Some(*tool),
            ShellCommand::Shell(_) => None,
        })
        .fold(Vec::new(), |mut acc, tool| {
            if !acc.contains(&tool) {
                acc.push(tool);
            }
            acc
        });

    for StageArg { runall_long, tool, .. } in &cx.typed.stage {
        if !tools.contains(tool) {
            let prefix = runall_long.split_once("::").map_or(runall_long.as_str(), |(p, _)| p);
            notes.push(format!("--{runall_long} is ignored: this chain has no {prefix} stage"));
        }
    }
    for (long, note) in &cx.typed.runall_only {
        notes.push(format!("--{long}: {note}"));
    }
    for TopArg { long, on, plan_driven, .. } in &cx.typed.top {
        if *plan_driven {
            if !plan_driven_flag_is_used(cx, long, blocks) {
                notes.push(format!("--{long} is ignored: no stage of this chain takes it"));
            }
            continue;
        }
        let candidates: Vec<Tool> = if long == "async-reader" {
            tools.first().copied().into_iter().collect()
        } else {
            tools.clone()
        };
        let (homonym, absent): (Vec<Tool>, Vec<Tool>) = candidates
            .iter()
            .copied()
            .filter(|tool| !on.iter().any(|(t, _)| t == tool))
            .partition(|tool| tool_has(*tool, long));
        let names = |tools: &[Tool]| {
            tools.iter().map(|t| format!("fgumi {}", t.subcommand())).collect::<Vec<_>>().join(", ")
        };
        if !absent.is_empty() {
            let they = if absent.len() == 1 { "it has" } else { "they have" };
            notes.push(format!(
                "--{long} is not passed to {}: {they} no such option",
                names(&absent)
            ));
        }
        if !homonym.is_empty() {
            let theirs = if homonym.len() == 1 { "its" } else { "their" };
            notes.push(format!(
                "--{long} is not passed to {}: {theirs} --{long} is a different option",
                names(&homonym)
            ));
        }
    }
    let (has_align, has_realign) =
        (stages.contains(&Stage::Align), stages.contains(&Stage::Realign));
    if !cx.typed.aligner.is_empty() && !has_align && !has_realign {
        for (long, _) in &cx.typed.aligner {
            notes.push(format!("--{long} is ignored: this chain has no align or realign stage"));
        }
    } else if has_align && !cx.typed.aligner.is_empty() {
        let aligner = cx.run.aligner_options()?;
        // `--aligner::chunk-size` reaches bwa's `-K`; a command and STAR set
        // their own batching, so for them it only sizes runall's feed.
        let chunk_size_unused = aligner.command.is_some()
            || aligner.preset == Some(crate::aligner::AlignerPreset::Star);
        for (long, _) in &cx.typed.aligner {
            let unused = FEEDING_ONLY_ALIGNER_FLAGS.contains(&long.as_str())
                || (chunk_size_unused && long == "aligner::chunk-size");
            if unused {
                notes.push(if has_realign {
                    format!(
                        "--{long} tunes how runall feeds the aligner: the align pipe has no \
                         standalone form for it (fgumi realign takes it)"
                    )
                } else {
                    format!(
                        "--{long} tunes how runall feeds the aligner and has no standalone form"
                    )
                });
            }
        }
    }
    if output_is_not_a_file(&cx.run.output) {
        notes.push(format!(
            "--output is {}, so the intermediate files are named runall.<stage>.bam in \
             $work_dir, a scratch directory the script creates in the current directory and \
             removes when it exits",
            cx.run.output.display()
        ));
    }
    let names_cram = blocks.iter().flat_map(|b| &b.pipeline).any(|c| match c {
        ShellCommand::Fgumi { options, .. } => options
            .iter()
            .flat_map(|(_, values)| values)
            .any(|v| fgumi_bam_io::is_cram_path(Path::new(v))),
        ShellCommand::Shell(_) => false,
    });
    if names_cram {
        notes.push(
            "a command here reads or writes CRAM: give it the reference as `fgumi --reference \
             <fasta> <subcommand> ...` (options given before runall are not echoed here)"
                .to_string(),
        );
    }
    Ok(notes)
}

/// Whether a stage of the chain takes the plan-driven flag `--<long>`.
/// `--ref` and `--methylation-mode` always are: the run rejects either where
/// no stage takes it (see `RunAll::plan`).
fn plan_driven_flag_is_used(cx: &Context<'_>, long: &str, blocks: &[Block]) -> bool {
    let stages = &cx.plan.spec.stages;
    match long {
        "ref" | "methylation-mode" => true,
        "aligner-bin" => stages.contains(&Stage::Align) || stages.contains(&Stage::Realign),
        "read-name-prefix" | "read-group-id" => stages.iter().any(|stage| stage.is_consensus()),
        // `--rejects` and `--stats`: printed by the stages the plan gave them to.
        _ => {
            let flag = format!("--{long}");
            let value = cx.top_value(long);
            blocks.iter().flat_map(|b| &b.pipeline).any(|command| match command {
                ShellCommand::Fgumi { options, .. } => {
                    options.iter().any(|(f, values)| *f == flag && values.last() == value.as_ref())
                }
                ShellCommand::Shell(_) => false,
            })
        }
    }
}

impl Explanation {
    /// Rejects a derived intermediate file that is also one of the run's own
    /// files: an output (the collision guard) or an input. One in the
    /// script's scratch directory is new to each execution, so it cannot be.
    ///
    /// # Errors
    ///
    /// Names the intermediate and the flag it collides with.
    fn check_intermediates(&self, plan: &RunPlan) -> Result<()> {
        let named: Vec<(&Path, String)> = self
            .intermediates
            .iter()
            .filter(|(path, _)| !is_in_work_dir(path))
            .map(|(path, stage)| {
                (path.as_path(), format!("the --explain intermediate for {stage}"))
            })
            .collect();
        let mut targets: Vec<(&Path, &str)> =
            plan.write_targets.iter().map(|(p, l)| (p.as_path(), *l)).collect();
        targets.extend(named.iter().map(|(p, l)| (*p, l.as_str())));
        crate::commands::common::reject_output_collisions(&targets)?;
        for (path, label) in &named {
            for (input, input_flag) in &plan.read_targets {
                if fgumi_bam_io::is_stdin_path(input) {
                    continue;
                }
                // Unlike `reject_writes_aliasing_inputs`, neither file need
                // exist: explain reads nothing, so the paths are compared as named.
                if crate::commands::common::paths_refer_to_same_file(input, path) {
                    return Err(crate::commands::common::output_aliases_input(
                        path, label, input, input_flag,
                    ));
                }
            }
        }
        Ok(())
    }
}

// ============================================================================
// Rendering
// ============================================================================

/// `word` as one shell word (see [`crate::aligner::shell_word`]).
fn quote(word: &str) -> String {
    crate::aligner::shell_word(word)
}

/// The words of one option as its standalone command takes them: `--flag
/// <values...>`, or `--flag=<value>` for a single value starting with `-`,
/// which the parser would otherwise read as a flag (runall took it only in that
/// form).
///
/// # Errors
///
/// A value starting with `-` among several, which no form can carry.
fn option_words(flag: &str, values: &[OsString]) -> Result<Vec<OsString>> {
    let hyphenated = |value: &OsString| value.len() > 1 && value.as_encoded_bytes()[0] == b'-';
    match values {
        [value] if hyphenated(value) => {
            let mut word = OsString::from(format!("{flag}="));
            word.push(value);
            Ok(vec![word])
        }
        _ if values.iter().any(hyphenated) => bail!(
            "--explain cannot print {flag}: a value starting with '-' among several values \
             has no standalone form"
        ),
        _ => Ok(std::iter::once(OsString::from(flag)).chain(values.iter().cloned()).collect()),
    }
}

/// Writes `# <text>`.
///
/// # Errors
///
/// `text` holds a newline or carriage return (from a path on the command
/// line), which would end the comment and leave the rest as a command.
fn comment(out: &mut String, text: &str) -> Result<()> {
    if text.contains(['\n', '\r']) {
        bail!(
            "--explain cannot print {text:?} in a comment line: it holds a newline or \
             carriage return"
        );
    }
    writeln!(out, "# {text}").expect("writing to a String cannot fail");
    Ok(())
}

/// The script for `explanation`.
///
/// # Errors
///
/// Returns an error if a value is not valid UTF-8, naming its flag, or a
/// comment line would hold a newline.
fn render(explanation: &Explanation) -> Result<String> {
    let mut out = String::new();
    out.push_str("#!/usr/bin/env bash\n");
    comment(&mut out, "fgumi runall --explain: the standalone commands equivalent to this run.")?;
    comment(&mut out, &format!("Stages: {}", explanation.stages.join(" -> ")))?;
    let intermediates = if explanation.intermediates.is_empty() {
        "none".to_string()
    } else {
        explanation
            .intermediates
            .iter()
            .map(|(p, _)| {
                p.to_str().map(script_word).ok_or_else(|| non_utf8(p, "an intermediate file"))
            })
            .collect::<Result<Vec<_>>>()?
            .join(", ")
    };
    comment(
        &mut out,
        &format!("Intermediate files the fused run does not write: {intermediates}"),
    )?;
    comment(
        &mut out,
        "Headers differ from the fused run only in @PG: each command adds its own record.",
    )?;
    for note in &explanation.notes {
        comment(&mut out, &format!("NOTE: {note}"))?;
    }
    out.push_str("set -euo pipefail\n");
    if let Some(template) = &explanation.work_dir {
        let template =
            template.to_str().ok_or_else(|| non_utf8(template, "the scratch directory"))?;
        out.push('\n');
        comment(
            &mut out,
            "a scratch directory for this execution of the script, removed when it exits",
        )?;
        // The variable `crate::aligner::EXPLAIN_SCRIPT_WORK_DIR` expands.
        writeln!(out, "work_dir=\"$(mktemp -d -- {})\"", quote(template))
            .expect("writing to a String cannot fail");
        out.push_str("trap 'rm -rf -- \"$work_dir\"' EXIT\n");
    }
    for block in &explanation.blocks {
        out.push('\n');
        comment(&mut out, &block.title)?;
        for note in &block.notes {
            comment(&mut out, &format!("NOTE: {note}"))?;
        }
        let mut lines: Vec<String> = Vec::new();
        for (i, command) in block.pipeline.iter().enumerate() {
            let (lead, indent) = if i == 0 { ("", "  ") } else { ("  | ", "    ") };
            match command {
                ShellCommand::Shell(text) => lines.push(format!("{lead}{text}")),
                ShellCommand::Fgumi { tool, options } => {
                    lines.push(format!("{lead}fgumi {}", tool.subcommand()));
                    for (flag, values) in options {
                        let mut line = indent.to_string();
                        for (j, word) in option_words(flag, values)?.iter().enumerate() {
                            let text = word.to_str().ok_or_else(|| {
                                non_utf8(
                                    Path::new(word),
                                    &format!("{flag} of fgumi {}", tool.subcommand()),
                                )
                            })?;
                            if j > 0 {
                                line.push(' ');
                            }
                            line.push_str(&script_word(text));
                        }
                        lines.push(line);
                    }
                }
            }
        }
        out.push_str(&lines.join(" \\\n"));
        out.push('\n');
    }
    Ok(out)
}

/// The error for a value that cannot be printed.
fn non_utf8(value: &Path, what: &str) -> anyhow::Error {
    anyhow::anyhow!("--explain cannot print {what}: {} is not valid UTF-8", value.display())
}

#[cfg(test)]
mod tests {
    use std::ffi::OsString;

    use clap::{CommandFactory, Parser};
    use rstest::rstest;

    use super::*;

    /// `fgumi runall ...` parsed the way `main` parses it: as a subcommand.
    fn parse(args: &[&str]) -> RunAll {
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
        let mut argv = vec!["fgumi", "runall"];
        argv.extend_from_slice(args);
        let Sub::RunAll(run) = Cli::try_parse_from(argv).expect("valid args").command;
        *run
    }

    fn os(values: &[&str]) -> Vec<OsString> {
        values.iter().map(OsString::from).collect()
    }

    const BASE: &[&str] =
        &["--start-from", "group", "--stop-after", "group", "-i", "in.bam", "-o", "out.bam"];

    #[rstest]
    #[case::nothing_extra(&[], vec![])]
    #[case::value(
        &["--group::strategy", "adjacency"],
        vec![("group_strategy", vec![vec!["adjacency"]])]
    )]
    // clap records a bare boolish flag's `default_missing_value` as typed.
    #[case::bare_boolish(
        &["--group::allow-unmapped"],
        vec![("group_allow_unmapped", vec![vec!["true"]])]
    )]
    #[case::boolish_with_value(
        &["--group::allow-unmapped", "false"],
        vec![("group_allow_unmapped", vec![vec!["false"]])]
    )]
    #[case::plain_bool(&["--explain"], vec![("explain", vec![vec!["true"]])])]
    #[case::multi_value(
        &["--extract::inputs", "a.fq", "b.fq"],
        vec![("extract_inputs", vec![vec!["a.fq", "b.fq"]])]
    )]
    #[case::repeated(
        &["--zipper::tags-to-remove", "AS", "--zipper::tags-to-remove", "XS"],
        vec![("zipper_tags_to_remove", vec![vec!["AS"], vec!["XS"]])]
    )]
    fn given_args_capture_only_what_was_typed(
        #[case] extra: &[&str],
        #[case] expected: Vec<(&str, Vec<Vec<&str>>)>,
    ) {
        let mut args = BASE.to_vec();
        args.extend_from_slice(extra);
        let run = parse(&args);
        let mut expected_args = vec![
            GivenArg { id: "input".to_string(), occurrences: vec![os(&["in.bam"])] },
            GivenArg { id: "output".to_string(), occurrences: vec![os(&["out.bam"])] },
        ];
        expected_args.extend(expected.into_iter().map(|(id, occurrences)| GivenArg {
            id: id.to_string(),
            occurrences: occurrences.iter().map(|v| os(v)).collect(),
        }));
        expected_args.extend([
            GivenArg { id: "start_from".to_string(), occurrences: vec![os(&["group"])] },
            GivenArg { id: "stop_after".to_string(), occurrences: vec![os(&["group"])] },
        ]);
        let mut actual = run.given.0.clone();
        actual.sort_by(|a, b| a.id.cmp(&b.id));
        expected_args.sort_by(|a, b| a.id.cmp(&b.id));
        assert_eq!(actual, expected_args);
    }

    /// Defaults are not captured.
    #[test]
    fn defaults_are_not_captured() {
        let run = parse(BASE);
        assert_eq!(run.given.get("compression_level"), None);
        assert_eq!(run.given.get("sort_order"), None);
        assert_eq!(run.given.get("explain"), None);
    }

    #[test]
    fn every_runall_argument_is_classified() {
        let command = RunAll::command();
        let mut count = 0;
        for arg in command.get_arguments() {
            assert!(
                classify(arg).is_some(),
                "runall argument {:?} (--{}) is not classified: add it to the table in \
                 runall/explain.rs",
                arg.get_id(),
                arg.get_long().unwrap_or("")
            );
            count += 1;
        }
        // Guard against a vacuous pass: runall has 183 arguments.
        assert!(count >= 180, "only {count} runall arguments were walked");
    }

    #[test]
    fn stage_flags_exist_on_their_standalone_command() {
        let mut runall = RunAll::command();
        runall.build();
        let mut tools: Vec<(Tool, clap::Command)> = Tool::ALL
            .iter()
            .map(|&tool| {
                let mut command = tool.command();
                command.build();
                (tool, command)
            })
            .collect();
        let find = |tools: &mut Vec<(Tool, clap::Command)>, tool: Tool, long: &str| {
            tools
                .iter_mut()
                .find(|(t, _)| *t == tool)
                .and_then(|(_, c)| c.get_arguments().find(|a| a.get_long() == Some(long)).cloned())
        };
        let mut problems = Vec::new();
        for arg in runall.get_arguments() {
            let runall_long = arg.get_long().unwrap_or("");
            match classify(arg) {
                Some(ArgRole::Stage { tool, long }) => match find(&mut tools, tool, &long) {
                    None => problems.push(format!(
                        "--{runall_long}: fgumi {} has no --{long}",
                        tool.subcommand()
                    )),
                    Some(standalone) => {
                        if std::mem::discriminant(standalone.get_action())
                            != std::mem::discriminant(arg.get_action())
                        {
                            problems.push(format!(
                                "--{runall_long}: action {:?} but fgumi {} --{long} has {:?}",
                                arg.get_action(),
                                tool.subcommand(),
                                standalone.get_action()
                            ));
                        }
                        // Every value count runall accepts must parse standalone.
                        let (Some(ours), Some(theirs)) =
                            (arg.get_num_args(), standalone.get_num_args())
                        else {
                            unreachable!("built commands have num_args")
                        };
                        if ours.min_values() < theirs.min_values()
                            || ours.max_values() > theirs.max_values()
                        {
                            problems.push(format!(
                                "--{runall_long}: num_args {:?} but fgumi {} --{long} has {:?}",
                                arg.get_num_args(),
                                tool.subcommand(),
                                standalone.get_num_args()
                            ));
                        }
                        // A delimited value is printed rejoined, as typed.
                        if arg.get_value_delimiter() != standalone.get_value_delimiter() {
                            problems.push(format!(
                                "--{runall_long}: value delimiter {:?} but fgumi {} --{long} \
                                 has {:?}",
                                arg.get_value_delimiter(),
                                tool.subcommand(),
                                standalone.get_value_delimiter()
                            ));
                        }
                    }
                },
                Some(ArgRole::PlanDriven) => {
                    let placed = PLAN_DRIVEN_PLACEMENT
                        .iter()
                        .find(|(flag, _)| *flag == runall_long)
                        .map(|(_, placed)| *placed);
                    let Some(placed) = placed else {
                        problems.push(format!("--{runall_long}: not in PLAN_DRIVEN_PLACEMENT"));
                        continue;
                    };
                    for (tool, long) in placed {
                        if find(&mut tools, *tool, long).is_none() {
                            problems.push(format!(
                                "--{runall_long}: fgumi {} has no --{long}",
                                tool.subcommand()
                            ));
                        }
                    }
                }
                Some(ArgRole::TopLevel { on }) => {
                    for (tool, long) in on {
                        if find(&mut tools, tool, &long).is_none() {
                            problems.push(format!(
                                "--{runall_long}: fgumi {} has no --{long}",
                                tool.subcommand()
                            ));
                        }
                    }
                }
                _ => {}
            }
        }
        assert!(problems.is_empty(), "mismatches:\n{}", problems.join("\n"));
    }

    /// Where the stage builders print each plan-driven flag, and under what
    /// name: checked against the standalone parsers above.
    const PLAN_DRIVEN_PLACEMENT: &[(&str, &[(Tool, &str)])] = &[
        (
            "rejects",
            &[
                (Tool::Correct, "rejects"),
                #[cfg(feature = "consensus")]
                (Tool::Simplex, "rejects"),
                #[cfg(feature = "consensus")]
                (Tool::Duplex, "rejects"),
                #[cfg(feature = "consensus")]
                (Tool::Codec, "rejects"),
            ],
        ),
        (
            "stats",
            &[
                #[cfg(feature = "consensus")]
                (Tool::Simplex, "stats"),
                #[cfg(feature = "consensus")]
                (Tool::Duplex, "stats"),
                #[cfg(feature = "consensus")]
                (Tool::Codec, "stats"),
            ],
        ),
        (
            "read-name-prefix",
            &[
                #[cfg(feature = "consensus")]
                (Tool::Simplex, "read-name-prefix"),
                #[cfg(feature = "consensus")]
                (Tool::Duplex, "read-name-prefix"),
                #[cfg(feature = "consensus")]
                (Tool::Codec, "read-name-prefix"),
            ],
        ),
        (
            "read-group-id",
            &[
                #[cfg(feature = "consensus")]
                (Tool::Simplex, "read-group-id"),
                #[cfg(feature = "consensus")]
                (Tool::Duplex, "read-group-id"),
                #[cfg(feature = "consensus")]
                (Tool::Codec, "read-group-id"),
            ],
        ),
        (
            "methylation-mode",
            &[
                #[cfg(feature = "consensus")]
                (Tool::Simplex, "methylation-mode"),
                #[cfg(feature = "consensus")]
                (Tool::Duplex, "methylation-mode"),
                (Tool::Filter, "methylation-mode"),
                (Tool::Realign, "methylation-mode"),
            ],
        ),
        (
            "ref",
            &[
                (Tool::Zipper, "reference"),
                #[cfg(feature = "consensus")]
                (Tool::Simplex, "ref"),
                #[cfg(feature = "consensus")]
                (Tool::Duplex, "ref"),
                (Tool::Filter, "ref"),
                (Tool::Realign, "ref"),
            ],
        ),
        ("aligner-bin", &[(Tool::Realign, "aligner-bin")]),
    ];

    #[rstest]
    #[case::extract(Tool::Extract)]
    #[case::correct(Tool::Correct)]
    #[case::fastq(Tool::Fastq)]
    #[case::zipper(Tool::Zipper)]
    #[case::sort(Tool::Sort)]
    #[case::group(Tool::Group)]
    #[cfg_attr(feature = "consensus", case::simplex(Tool::Simplex))]
    #[cfg_attr(feature = "consensus", case::duplex(Tool::Duplex))]
    #[cfg_attr(feature = "consensus", case::codec(Tool::Codec))]
    #[case::filter(Tool::Filter)]
    #[case::realign(Tool::Realign)]
    #[case::dedup(Tool::Dedup)]
    fn tool_commands_parse_their_name(#[case] tool: Tool) {
        assert_eq!(tool.command().get_name(), tool.subcommand());
    }

    /// The `runall` argument with long name `long`.
    fn runall_arg(long: &str) -> clap::Arg {
        RunAll::command()
            .get_arguments()
            .find(|a| a.get_long() == Some(long))
            .unwrap_or_else(|| panic!("runall has no --{long}"))
            .clone()
    }

    fn tools_on(pairs: &[(Tool, &str)]) -> ArgRole {
        ArgRole::TopLevel { on: pairs.iter().map(|(t, l)| (*t, (*l).to_string())).collect() }
    }

    #[rstest]
    #[case::input("input", ArgRole::Structural)]
    #[case::output("output", ArgRole::Structural)]
    #[case::unmapped("unmapped", ArgRole::Structural)]
    #[case::start_from("start-from", ArgRole::Structural)]
    #[case::stop_after("stop-after", ArgRole::Structural)]
    #[case::consensus("consensus", ArgRole::Structural)]
    #[case::realign("realign", ArgRole::Structural)]
    #[case::explain("explain", ArgRole::Structural)]
    #[case::all_metrics("all-metrics", ArgRole::Structural)]
    #[case::group_output("group::output", ArgRole::Structural)]
    #[case::consensus_output("consensus::output", ArgRole::Structural)]
    #[case::group_level("group::compression-level", ArgRole::Structural)]
    #[case::group_order("group::output-order", ArgRole::Structural)]
    #[case::group_index("group::write-index", ArgRole::Structural)]
    #[case::consensus_level("consensus::compression-level", ArgRole::Structural)]
    #[cfg_attr(feature = "consensus", case::threads("threads", tools_on(&[
        (Tool::Extract, "threads"), (Tool::Correct, "threads"), (Tool::Fastq, "threads"),
        (Tool::Zipper, "threads"), (Tool::Sort, "threads"), (Tool::Group, "threads"),
        (Tool::Simplex, "threads"), (Tool::Duplex, "threads"), (Tool::Codec, "threads"),
        (Tool::Filter, "threads"), (Tool::Realign, "threads"), (Tool::Dedup, "threads"),
    ])))]
    #[cfg_attr(feature = "consensus", case::compression_level("compression-level", tools_on(&[
        (Tool::Extract, "compression-level"), (Tool::Correct, "compression-level"),
        (Tool::Zipper, "compression-level"), (Tool::Sort, "compression-level"),
        (Tool::Group, "compression-level"), (Tool::Simplex, "compression-level"),
        (Tool::Duplex, "compression-level"), (Tool::Codec, "compression-level"),
        (Tool::Filter, "compression-level"), (Tool::Realign, "compression-level"),
        (Tool::Dedup, "compression-level"),
    ])))]
    #[cfg_attr(feature = "consensus", case::queue_memory_skips_sort("max-memory", tools_on(&[
        (Tool::Extract, "max-memory"), (Tool::Correct, "max-memory"), (Tool::Fastq, "max-memory"),
        (Tool::Group, "max-memory"), (Tool::Simplex, "max-memory"), (Tool::Duplex, "max-memory"),
        (Tool::Codec, "max-memory"), (Tool::Filter, "max-memory"), (Tool::Dedup, "max-memory"),
        (Tool::Realign, "max-memory"),
    ])))]
    #[case::trace_out("pipeline-trace-out", ArgRole::RunallOnly(TRACE_OUT_NOTE))]
    #[case::telemetry_out("pipeline-telemetry-out", ArgRole::RunallOnly(TRACE_OUT_NOTE))]
    #[case::rejects("rejects", ArgRole::PlanDriven)]
    #[case::stats("stats", ArgRole::PlanDriven)]
    #[case::read_name_prefix("read-name-prefix", ArgRole::PlanDriven)]
    #[case::read_group_id("read-group-id", ArgRole::PlanDriven)]
    #[case::methylation_mode("methylation-mode", ArgRole::PlanDriven)]
    #[case::reference("ref", ArgRole::PlanDriven)]
    #[case::aligner_bin("aligner-bin", ArgRole::PlanDriven)]
    #[case::aligner_preset("aligner::preset", ArgRole::Aligner)]
    #[case::realign_xa("realign::xa-max-hits", ArgRole::Stage { tool: Tool::Realign, long: "xa-max-hits".to_string() })]
    #[case::group_strategy("group::strategy", ArgRole::Stage { tool: Tool::Group, long: "strategy".to_string() })]
    #[case::sort_max_memory("sort::max-memory", ArgRole::Stage { tool: Tool::Sort, long: "max-memory".to_string() })]
    #[case::zipper_tags("zipper::tags-to-remove", ArgRole::Stage { tool: Tool::Zipper, long: "tags-to-remove".to_string() })]
    fn classification_table(#[case] long: &str, #[case] expected: ArgRole) {
        assert_eq!(classify(&runall_arg(long)), Some(expected));
    }

    #[rstest]
    #[case::bam("out.bam", "out.group.bam")]
    #[case::dotted_dir("dir/sample.v1.bam", "dir/sample.v1.group.bam")]
    #[case::upper_cram("out.CRAM", "out.group.bam")]
    #[case::no_extension("out", "out.group.bam")]
    #[case::other_extension("out.txt", "out.txt.group.bam")]
    fn intermediate_path_table(#[case] output: &str, #[case] expected: &str) {
        assert_eq!(intermediate_path(Path::new(output), "group"), PathBuf::from(expected));
    }

    /// `runall <args> --explain`'s explanation, with `{dir}` in `args` replaced
    /// by `dir`.
    fn explained_in(dir: &Path, args: &[&str]) -> Result<Explanation> {
        let args: Vec<String> =
            args.iter().map(|a| a.replace("{dir}", &dir.display().to_string())).collect();
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        super::explained(&parse(&args))
    }

    fn explained(args: &[&str]) -> Explanation {
        let dir = tempfile::tempdir().unwrap();
        explained_in(dir.path(), args).expect("valid invocation")
    }

    /// Each command of each block as words: `fgumi <sub>` options become
    /// `[sub, flag, values..., flag, ...]`; shell text is one word.
    fn words(explanation: &Explanation) -> Vec<(String, Vec<Vec<String>>)> {
        explanation
            .blocks
            .iter()
            .map(|block| {
                let commands = block
                    .pipeline
                    .iter()
                    .map(|command| match command {
                        ShellCommand::Shell(text) => vec![text.clone()],
                        ShellCommand::Fgumi { tool, options } => {
                            let mut w = vec![tool.subcommand().to_string()];
                            for (flag, values) in options {
                                w.push(flag.clone());
                                w.extend(values.iter().map(|v| v.to_string_lossy().into_owned()));
                            }
                            w
                        }
                    })
                    .collect();
                (block.title.clone(), commands)
            })
            .collect()
    }

    const SIMPLEX_FROM_GROUP: &[&str] = &[
        "--start-from",
        "group",
        "--consensus",
        "simplex",
        "-i",
        "in.bam",
        "-o",
        "out.bam",
        "--group::strategy",
        "adjacency",
        "--simplex::min-reads",
        "1",
    ];
    const ALIGN: &[&str] = &["--aligner::preset", "bwa-mem3", "--ref", "ref.fa"];
    const EXTRACT: &[&str] = &[
        "--start-from",
        "extract",
        "--extract::inputs",
        "r1.fq",
        "r2.fq",
        "--extract::read-structures",
        "8M+T",
        "+T",
        "--extract::sample",
        "s",
        "--extract::library",
        "l",
    ];

    fn chain(parts: &[&[&str]]) -> Vec<&'static str> {
        parts
            .iter()
            .flat_map(|p| {
                p.iter().map(|s| -> &'static str { Box::leak(s.to_string().into_boxed_str()) })
            })
            .collect()
    }

    /// Every printed `fgumi` command parses with that command's own parser.
    #[rstest]
    #[case::extract_only(chain(&[EXTRACT, &["-o", "out.bam", "--stop-after", "extract"]]), &["extract"])]
    #[case::extract_to_zipper(chain(&[EXTRACT, ALIGN, &["-o", "out.bam", "--stop-after", "zipper"]]), &["extract", "align (fgumi fastq | aligner | fgumi zipper)"])]
    #[case::extract_correct_to_sort(chain(&[EXTRACT, ALIGN, &["-o", "out.bam", "--stop-after", "sort", "--correct::umis", "AAAAAAAA", "--correct::min-distance", "1", "--correct::max-mismatches", "1"]]), &["extract", "correct", "align (fgumi fastq | aligner | fgumi zipper)", "sort"])]
    #[case::correct_only(vec!["--start-from", "correct", "--stop-after", "correct", "-i", "in.bam", "-o", "out.bam", "--correct::umis", "AAAA", "--correct::min-distance", "1", "--correct::max-mismatches", "1", "--rejects", "r.bam"], &["correct"])]
    #[case::align_to_group(chain(&[ALIGN, &["--start-from", "align", "--stop-after", "group", "-i", "in.bam", "-o", "out.bam", "--group::strategy", "adjacency"]]), &["align (fgumi fastq | aligner | fgumi zipper)", "sort", "group"])]
    #[case::align_command_mode(vec!["--start-from", "align", "--stop-after", "zipper", "-i", "in.bam", "-o", "out.bam", "--ref", "ref.fa", "--aligner::command", "bwa mem -p {ref} /dev/stdin"], &["align (fgumi fastq | aligner | fgumi zipper)"])]
    #[case::align_star(vec!["--start-from", "align", "--stop-after", "zipper", "-i", "in.bam", "-o", "out.bam", "--ref", "ref.fa", "--aligner::preset", "star", "--aligner::index", "star"], &["create the aligner's scratch directory", "align (fgumi fastq | aligner | fgumi zipper)"])]
    #[case::zipper_to_sort(vec!["--start-from", "zipper", "--stop-after", "sort", "-i", "in.bam", "--unmapped", "u.bam", "--ref", "ref.fa", "-o", "out.bam", "--zipper::tags-to-remove", "AS"], &["zipper", "sort"])]
    #[case::sort_only(vec!["--start-from", "sort", "--stop-after", "sort", "-i", "in.bam", "-o", "out.bam", "--sort::max-memory", "auto"], &["sort"])]
    #[case::sort_to_dedup(vec!["--start-from", "sort", "--stop-after", "dedup", "-i", "in.bam", "-o", "out.bam", "--dedup::remove-duplicates", "--all-metrics", "m"], &["sort", "dedup"])]
    #[case::group_to_simplex(chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus"]]), &["group", "consensus (simplex)"])]
    #[case::group_to_duplex_filter(vec!["--start-from", "group", "--stop-after", "filter", "--consensus", "duplex", "-i", "in.bam", "-o", "out.bam", "--group::strategy", "paired", "--duplex::min-reads", "1", "--filter::min-reads", "1", "--group::output", "g.bam", "--group::compression-level", "0", "--consensus::output", "c.bam", "--consensus::compression-level", "9"], &["group", "consensus (duplex)", "filter"])]
    #[case::group_to_codec(vec!["--start-from", "group", "--stop-after", "consensus", "--consensus", "codec", "-i", "in.bam", "-o", "out.bam", "--group::strategy", "adjacency", "--rejects", "r.bam", "--stats", "s.txt"], &["group", "consensus (codec)"])]
    #[case::consensus_to_filter(vec!["--start-from", "consensus", "--stop-after", "filter", "--consensus", "simplex", "-i", "in.bam", "-o", "out.bam", "--simplex::min-reads", "1", "--filter::min-reads", "1", "--all-metrics", "m"], &["consensus (simplex)", "filter"])]
    #[case::filter_only(vec!["--start-from", "filter", "--stop-after", "filter", "-i", "in.bam", "-o", "out.bam", "--filter::min-reads", "1"], &["filter"])]
    #[case::realign_after_consensus(chain(&[SIMPLEX_FROM_GROUP, ALIGN, &["--stop-after", "consensus", "--realign"]]), &["group", "consensus (simplex)", "realign", "sort (coordinate)"])]
    #[case::realign_after_filter(chain(&[SIMPLEX_FROM_GROUP, ALIGN, &["--stop-after", "filter", "--filter::min-reads", "1", "--realign", "--realign::xa-max-hits", "10", "--realign::in-memory-reference"]]), &["group", "consensus (simplex)", "filter", "realign", "sort (coordinate)"])]
    #[case::filter_realign(chain(&[ALIGN, &["--start-from", "filter", "--stop-after", "filter", "-i", "in.bam", "-o", "out.bam", "--filter::min-reads", "1", "--realign", "--consensus", "duplex", "--methylation-mode", "em-seq", "--filter::min-conversion-fraction", "0.5"]]), &["filter", "realign", "sort (coordinate)"])]
    #[case::methylation_simplex(chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus", "--methylation-mode", "em-seq", "--ref", "ref.fa"]]), &["group", "consensus (simplex)"])]
    #[case::methylation_duplex(vec!["--start-from", "group", "--stop-after", "filter", "--consensus", "duplex", "-i", "in.bam", "-o", "out.bam", "--group::strategy", "paired", "--duplex::min-reads", "1", "--filter::min-reads", "1", "--methylation-mode", "taps", "--ref", "ref.fa", "--filter::min-conversion-fraction", "0.5"], &["group", "consensus (duplex)", "filter"])]
    #[case::tiered_duplex_and_filter(vec!["--start-from", "group", "--stop-after", "filter", "--consensus", "duplex", "-i", "in.bam", "-o", "out.bam", "--group::strategy", "paired", "--duplex::min-reads", "3,1,1", "--filter::min-reads", "3,1,1", "--filter::max-read-error-rate", "0.025,0.1,0.1", "--filter::max-base-error-rate", "0.1,0.2", "--filter::min-methylation-depth", "3,2,1", "--methylation-mode", "taps", "--ref", "ref.fa"], &["group", "consensus (duplex)", "filter"])]
    #[case::delimited_zipper_tags(vec!["--start-from", "zipper", "--stop-after", "zipper", "-i", "in.bam", "--unmapped", "u.bam", "--ref", "ref.fa", "-o", "out.bam", "--zipper::tags-to-remove", "AS,XS", "--zipper::tags-to-reverse", "a1,b1", "--zipper::tags-to-revcomp", "c1,d1"], &["zipper"])]
    #[case::hyphen_values(vec!["--start-from", "group", "--stop-after", "consensus", "--consensus", "simplex", "-i=-in.bam", "-o=-out.bam", "--group::strategy", "adjacency", "--simplex::min-reads", "1", "--read-name-prefix=-pfx", "--read-group-id=-rg"], &["group", "consensus (simplex)"])]
    #[case::coordinate_side_output(chain(&[SORT_TO_SIMPLEX, COORDINATE_GROUP_OUTPUT]), &["sort", "group", "sort (--group::output, coordinate)", "consensus (simplex)"])]
    #[case::coordinate_side_output_indexed(chain(&[SORT_TO_SIMPLEX, COORDINATE_GROUP_OUTPUT, &["--group::write-index"]]), &["sort", "group", "sort (--group::output, coordinate)", "consensus (simplex)"])]
    #[case::coordinate_side_output_with_level(chain(&[SORT_TO_SIMPLEX, COORDINATE_GROUP_OUTPUT, &["--group::compression-level", "0", "--compression-level", "3"]]), &["sort", "group", "sort (--group::output, coordinate)", "consensus (simplex)"])]
    #[case::coordinate_side_output_from_group(chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus"], COORDINATE_GROUP_OUTPUT, &["--group::write-index"]]), &["group", "sort (--group::output, coordinate)", "consensus (simplex)"])]
    #[case::coordinate_side_output_null_device(chain(&[SORT_TO_SIMPLEX, &["--group::output", "/dev/null", "--group::output-order", "coordinate"]]), &["sort", "group", "sort (--group::output, coordinate)", "consensus (simplex)"])]
    #[case::coordinate_side_output_with_sort_flags(chain(&[SORT_TO_SIMPLEX, COORDINATE_GROUP_OUTPUT, SORT_FLAGS]), &["sort", "group", "sort (--group::output, coordinate)", "consensus (simplex)"])]
    #[case::top_level_everywhere(chain(&[EXTRACT, ALIGN, &["-o", "out.bam", "--stop-after", "dedup", "--threads", "3", "--compression-level", "2", "--max-memory", "1G", "--memory-per-thread", "false", "--deadlock-timeout", "30", "--async-reader"]]), &["extract", "align (fgumi fastq | aligner | fgumi zipper)", "sort", "dedup"])]
    fn explained_commands_parse_with_their_own_parser(
        #[case] args: Vec<&str>,
        #[case] titles: &[&str],
    ) {
        let mut args = args;
        args.push("--explain");
        let explanation = explained(&args);
        let actual: Vec<&str> = explanation.blocks.iter().map(|b| b.title.as_str()).collect();
        assert_eq!(actual, titles);
        for block in &explanation.blocks {
            for command in &block.pipeline {
                let ShellCommand::Fgumi { tool, options } = command else { continue };
                let mut argv: Vec<OsString> = vec![format!("fgumi-{}", tool.subcommand()).into()];
                for (flag, values) in options {
                    argv.extend(option_words(flag, values).expect("printable option"));
                }
                if let Err(e) = tool.command().try_get_matches_from(&argv) {
                    panic!("{argv:?} does not parse: {e}");
                }
            }
        }
    }

    type Blocks = Vec<(&'static str, Vec<Vec<&'static str>>)>;

    const SORT_TO_SIMPLEX: &[&str] = &[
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
        "--group::strategy",
        "adjacency",
        "--simplex::min-reads",
        "1",
    ];
    const COORDINATE_GROUP_OUTPUT: &[&str] =
        &["--group::output", "g.bam", "--group::output-order", "coordinate"];
    /// The `--sort::*` flags a standalone sort takes, and `--sort::order`,
    /// which it does not get.
    const SORT_FLAGS: &[&str] = &[
        "--sort::tmp-dir",
        "tmp",
        "--sort::max-memory",
        "100M",
        "--sort::temp-compression",
        "3",
        "--sort::max-temp-files",
        "50",
        "--sort::sort-threads",
        "2",
        "--sort::order",
        "queryname",
    ];

    #[rstest]
    #[case::side_outputs_become_the_intermediates(
        chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "filter", "--filter::min-reads", "1",
            "--group::output", "g.bam", "--group::compression-level", "0",
            "--consensus::output", "c.bam", "--consensus::compression-level", "9",
            "--compression-level", "3"]]),
        vec![
            ("group", vec![vec!["group", "--input", "in.bam", "--output", "g.bam",
                "--strategy", "adjacency", "--compression-level", "0"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "g.bam", "--output", "c.bam",
                "--min-reads", "1", "--compression-level", "9"]]),
            ("filter", vec![vec!["filter", "--input", "c.bam", "--output", "out.bam",
                "--min-reads", "1", "--compression-level", "3"]]),
        ]
    )]
    #[case::realign(
        vec!["--start-from", "sort", "--stop-after", "consensus", "--consensus", "simplex",
            "-i", "in.bam", "-o", "out.bam", "--group::strategy", "adjacency",
            "--simplex::min-reads", "1", "--realign", "--aligner::preset", "bwa-mem3",
            "--ref", "ref.fa", "--sort::tmp-dir", "tmp"],
        vec![
            ("sort", vec![vec!["sort", "--input", "in.bam", "--output", "out.sort.bam",
                "--order", "template-coordinate", "--tmp-dir", "tmp"]]),
            ("group", vec![vec!["group", "--input", "out.sort.bam", "--output", "out.group.bam",
                "--realign-window", "true", "--strategy", "adjacency"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.consensus.bam", "--min-reads", "1"]]),
            ("realign", vec![vec!["realign", "--input", "out.consensus.bam",
                "--output", "out.realign.bam", "--ref", "ref.fa", "--aligner::preset", "bwa-mem3"]]),
            ("sort (coordinate)", vec![vec!["sort", "--input", "out.realign.bam",
                "--output", "out.bam", "--order", "coordinate", "--tmp-dir", "tmp"]]),
        ]
    )]
    #[case::fused_auto_memory(
        vec!["--start-from", "sort", "--stop-after", "group", "-i", "in.bam", "-o", "out.bam",
            "--group::strategy", "adjacency", "--sort::max-memory", "auto"],
        vec![
            ("sort", vec![vec!["sort", "--input", "in.bam", "--output", "out.sort.bam",
                "--order", "template-coordinate", "--max-memory", "768M"]]),
            ("group", vec![vec!["group", "--input", "out.sort.bam", "--output", "out.bam",
                "--strategy", "adjacency"]]),
        ]
    )]
    #[case::several_sort_inputs(
        vec!["--start-from", "sort", "--stop-after", "group", "-i", "a.bam", "-i", "b.bam",
            "-o", "out.bam", "--group::strategy", "adjacency"],
        vec![
            ("sort", vec![vec!["sort", "--input", "a.bam", "--input", "b.bam",
                "--output", "out.sort.bam", "--order", "template-coordinate"]]),
            ("group", vec![vec!["group", "--input", "out.sort.bam", "--output", "out.bam",
                "--strategy", "adjacency"]]),
        ]
    )]
    #[case::sole_sort_keeps_auto(
        vec!["--start-from", "sort", "--stop-after", "sort", "-i", "in.bam", "-o", "out.bam",
            "--sort::max-memory", "auto"],
        vec![
            ("sort", vec![vec!["sort", "--input", "in.bam", "--output", "out.bam",
                "--order", "template-coordinate", "--max-memory", "auto"]]),
        ]
    )]
    #[case::all_metrics(
        chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "filter", "--filter::min-reads", "1",
            "--all-metrics", "m"]]),
        vec![
            ("group", vec![vec!["group", "--input", "in.bam", "--output", "out.group.bam",
                "--metrics", "m.group", "--strategy", "adjacency"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.consensus.bam", "--metrics", "m.simplex", "--min-reads", "1"]]),
            ("filter", vec![vec!["filter", "--input", "out.consensus.bam", "--output", "out.bam",
                "--stats", "m.filter.stats.txt", "--min-reads", "1"]]),
        ]
    )]
    #[case::all_metrics_keeps_a_typed_metrics_flag(
        chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus", "--all-metrics", "m",
            "--group::metrics", "gm"]]),
        vec![
            ("group", vec![vec!["group", "--input", "in.bam", "--output", "out.group.bam",
                "--strategy", "adjacency", "--metrics", "gm"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.bam", "--metrics", "m.simplex", "--min-reads", "1"]]),
        ]
    )]
    #[case::correct_self_pair_rejects(
        vec!["--start-from", "correct", "--stop-after", "correct", "-i", "in.bam", "-o", "out.bam",
            "--correct::umis", "AAAA", "--correct::min-distance", "1",
            "--correct::max-mismatches", "1", "--rejects", "r.bam"],
        vec![
            ("correct", vec![vec!["correct", "--input", "in.bam", "--output", "out.bam",
                "--rejects", "r.bam", "--max-mismatches", "1", "--min-distance", "1",
                "--umis", "AAAA"]]),
        ]
    )]
    #[case::chained_correct_rejects(
        chain(&[EXTRACT, ALIGN, &["-o", "out.bam", "--stop-after", "consensus",
            "--consensus", "simplex", "--group::strategy", "adjacency",
            "--simplex::min-reads", "1", "--correct::umis", "AAAAAAAA",
            "--correct::min-distance", "1", "--correct::max-mismatches", "1",
            "--correct::rejects", "cr.bam", "--rejects", "r.bam"]]),
        vec![
            ("extract", vec![vec!["extract", "--output", "out.extract.bam", "--inputs", "r1.fq",
                "r2.fq", "--read-structures", "8M+T", "+T", "--sample", "s", "--library", "l"]]),
            ("correct", vec![vec!["correct", "--input", "out.extract.bam",
                "--output", "out.correct.bam", "--rejects", "cr.bam", "--max-mismatches", "1",
                "--min-distance", "1", "--umis", "AAAAAAAA"]]),
            ("align (fgumi fastq | aligner | fgumi zipper)", vec![
                vec!["fastq", "--input", "out.correct.bam", "--no-read-suffix", "true"],
                vec!["bwa-mem3 mem --bam=0 -p -K 150000000 -t 1 ref.fa /dev/stdin"],
                vec!["zipper", "--unmapped", "out.correct.bam", "--reference", "ref.fa",
                    "--output", "out.zipper.bam"],
            ]),
            ("sort", vec![vec!["sort", "--input", "out.zipper.bam", "--output", "out.sort.bam",
                "--order", "template-coordinate"]]),
            ("group", vec![vec!["group", "--input", "out.sort.bam", "--output", "out.group.bam",
                "--strategy", "adjacency"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.bam", "--rejects", "r.bam", "--min-reads", "1"]]),
        ]
    )]
    #[case::align_pipe_from_extract(
        chain(&[EXTRACT, ALIGN, &["-o", "out.bam", "--stop-after", "zipper",
            "--zipper::tags-to-remove", "AS", "--threads", "2"]]),
        vec![
            ("extract", vec![vec!["extract", "--output", "out.extract.bam", "--inputs", "r1.fq",
                "r2.fq", "--read-structures", "8M+T", "+T", "--sample", "s", "--library", "l",
                "--threads", "2"]]),
            ("align (fgumi fastq | aligner | fgumi zipper)", vec![
                vec!["fastq", "--input", "out.extract.bam", "--no-read-suffix", "true",
                    "--threads", "2"],
                vec!["bwa-mem3 mem --bam=0 -p -K 150000000 -t 2 ref.fa /dev/stdin"],
                vec!["zipper", "--unmapped", "out.extract.bam", "--reference", "ref.fa",
                    "--output", "out.bam", "--tags-to-remove", "AS", "--threads", "2"],
            ]),
        ]
    )]
    #[case::zipper_start(
        vec!["--start-from", "zipper", "--stop-after", "zipper", "-i", "in.bam",
            "--unmapped", "u.bam", "--ref", "ref.fa", "-o", "out.bam"],
        vec![
            ("zipper", vec![vec!["zipper", "--input", "in.bam", "--unmapped", "u.bam",
                "--reference", "ref.fa", "--output", "out.bam"]]),
        ]
    )]
    // A delimited value is printed as one word, as typed.
    #[case::tiered_thresholds(
        vec!["--start-from", "group", "--stop-after", "filter", "--consensus", "duplex",
            "-i", "in.bam", "-o", "out.bam", "--group::strategy", "paired",
            "--duplex::min-reads", "3,1,1", "--filter::min-reads", "3,1,1",
            "--filter::max-read-error-rate", "0.025,0.1,0.1"],
        vec![
            ("group", vec![vec!["group", "--input", "in.bam", "--output", "out.group.bam",
                "--strategy", "paired"]]),
            ("consensus (duplex)", vec![vec!["duplex", "--input", "out.group.bam",
                "--output", "out.consensus.bam", "--min-reads", "3,1,1"]]),
            ("filter", vec![vec!["filter", "--input", "out.consensus.bam", "--output", "out.bam",
                "--min-reads", "3,1,1", "--max-read-error-rate", "0.025,0.1,0.1"]]),
        ]
    )]
    #[case::delimited_and_repeated_tags(
        vec!["--start-from", "zipper", "--stop-after", "zipper", "-i", "in.bam",
            "--unmapped", "u.bam", "--ref", "ref.fa", "-o", "out.bam",
            "--zipper::tags-to-remove", "AS,XS", "--zipper::tags-to-remove", "NM"],
        vec![
            ("zipper", vec![vec!["zipper", "--input", "in.bam", "--unmapped", "u.bam",
                "--reference", "ref.fa", "--output", "out.bam", "--tags-to-remove", "AS,XS",
                "--tags-to-remove", "NM"]]),
        ]
    )]
    // The plan-driven flags land on the commands of the stages that take them.
    #[case::methylation_duplex_prefix_group_stats_rejects(
        vec!["--start-from", "group", "--stop-after", "filter", "--consensus", "duplex",
            "-i", "in.bam", "-o", "out.bam", "--group::strategy", "paired",
            "--duplex::min-reads", "1", "--filter::min-reads", "1", "--methylation-mode", "taps",
            "--ref", "ref.fa", "--filter::min-conversion-fraction", "0.5", "-p", "pre",
            "-R", "RG1", "--stats", "s.txt", "--rejects", "r.bam"],
        vec![
            ("group", vec![vec!["group", "--input", "in.bam", "--output", "out.group.bam",
                "--strategy", "paired"]]),
            ("consensus (duplex)", vec![vec!["duplex", "--input", "out.group.bam",
                "--output", "out.consensus.bam", "--rejects", "r.bam", "--stats", "s.txt",
                "--read-name-prefix", "pre", "--read-group-id", "RG1",
                "--methylation-mode", "taps", "--ref", "ref.fa", "--min-reads", "1"]]),
            ("filter", vec![vec!["filter", "--input", "out.consensus.bam", "--output", "out.bam",
                "--ref", "ref.fa", "--methylation-mode", "taps", "--min-reads", "1",
                "--min-conversion-fraction", "0.5"]]),
        ]
    )]
    #[case::dedup_all_metrics(
        vec!["--start-from", "sort", "--stop-after", "dedup", "-i", "in.bam", "-o", "out.bam",
            "--all-metrics", "m"],
        vec![
            ("sort", vec![vec!["sort", "--input", "in.bam", "--output", "out.sort.bam",
                "--order", "template-coordinate"]]),
            ("dedup", vec![vec!["dedup", "--input", "out.sort.bam", "--output", "out.bam",
                "--metrics", "m.dedup.metrics.txt",
                "--family-size-histogram", "m.dedup.family_sizes.txt"]]),
        ]
    )]
    #[case::correct_all_metrics(
        vec!["--start-from", "correct", "--stop-after", "correct", "-i", "in.bam", "-o", "out.bam",
            "--correct::umis", "AAAA", "--correct::min-distance", "1",
            "--correct::max-mismatches", "1", "--all-metrics", "m"],
        vec![
            ("correct", vec![vec!["correct", "--input", "in.bam", "--output", "out.bam",
                "--metrics", "m.correct.metrics.txt", "--max-mismatches", "1",
                "--min-distance", "1", "--umis", "AAAA"]]),
        ]
    )]
    // Simplex reads realign conversion-aware (`--methylation-mode` on realign).
    #[case::realign_simplex_methylation_aligner_bin(
        vec!["--start-from", "consensus", "--stop-after", "consensus", "--consensus", "simplex",
            "-i", "in.bam", "-o", "out.bam", "--simplex::min-reads", "1", "--realign",
            "--aligner::preset", "bwa-mem3", "--ref", "ref.fa", "--aligner-bin", "/opt/bwa-mem3",
            "--methylation-mode", "em-seq"],
        vec![
            ("consensus (simplex)", vec![vec!["simplex", "--input", "in.bam",
                "--output", "out.consensus.bam", "--methylation-mode", "em-seq", "--ref", "ref.fa",
                "--min-reads", "1"]]),
            ("realign", vec![vec!["realign", "--input", "out.consensus.bam",
                "--output", "out.realign.bam", "--ref", "ref.fa", "--aligner::preset", "bwa-mem3",
                "--aligner-bin", "/opt/bwa-mem3", "--methylation-mode", "em-seq"]]),
            ("sort (coordinate)", vec![vec!["sort", "--input", "out.realign.bam",
                "--output", "out.bam", "--order", "coordinate"]]),
        ]
    )]
    // Duplex reads realign with the plain aligner (no `--methylation-mode`).
    #[case::realign_duplex_methylation(
        vec!["--start-from", "consensus", "--stop-after", "consensus", "--consensus", "duplex",
            "-i", "in.bam", "-o", "out.bam", "--duplex::min-reads", "1", "--realign",
            "--aligner::preset", "bwa-mem3", "--ref", "ref.fa", "--methylation-mode", "em-seq"],
        vec![
            ("consensus (duplex)", vec![vec!["duplex", "--input", "in.bam",
                "--output", "out.consensus.bam", "--methylation-mode", "em-seq", "--ref", "ref.fa",
                "--min-reads", "1"]]),
            ("realign", vec![vec!["realign", "--input", "out.consensus.bam",
                "--output", "out.realign.bam", "--ref", "ref.fa", "--aligner::preset", "bwa-mem3"]]),
            ("sort (coordinate)", vec![vec!["sort", "--input", "out.realign.bam",
                "--output", "out.bam", "--order", "coordinate"]]),
        ]
    )]
    // The align pipe reads its input twice, so a stdin input is saved first.
    #[case::stdin_align_input_is_saved(
        vec!["--start-from", "align", "--stop-after", "zipper", "-i", "-", "-o", "out.bam",
            "--ref", "ref.fa", "--aligner::preset", "bwa-mem3"],
        vec![
            ("save the streamed input (fgumi fastq and fgumi zipper both read it)",
                vec![vec!["cat > \"$work_dir\"/input.bam\n\
                    mv -f -- \"$work_dir\"/input.bam out.input.bam"]]),
            ("align (fgumi fastq | aligner | fgumi zipper)", vec![
                vec!["fastq", "--input", "out.input.bam", "--no-read-suffix", "true"],
                vec!["bwa-mem3 mem --bam=0 -p -K 150000000 -t 1 ref.fa /dev/stdin"],
                vec!["zipper", "--unmapped", "out.input.bam", "--reference", "ref.fa",
                    "--output", "out.bam"],
            ]),
        ]
    )]
    // The next command cannot read the null device back: a derived file instead.
    #[case::null_device_side_output(
        chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus", "--group::output",
            "/dev/null", "--group::compression-level", "0"]]),
        vec![
            ("group", vec![vec!["group", "--input", "in.bam", "--output", "out.group.bam",
                "--strategy", "adjacency"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.bam", "--min-reads", "1"]]),
        ]
    )]
    // A coordinate-sorted side output: group writes the derived intermediate,
    // which the next stage reads and a sort block sorts into the side output.
    #[case::coordinate(
        chain(&[SORT_TO_SIMPLEX, COORDINATE_GROUP_OUTPUT]),
        vec![
            ("sort", vec![vec!["sort", "--input", "in.bam", "--output", "out.sort.bam",
                "--order", "template-coordinate"]]),
            ("group", vec![vec!["group", "--input", "out.sort.bam", "--output",
                "out.group.bam", "--strategy", "adjacency"]]),
            ("sort (--group::output, coordinate)", vec![vec!["sort", "--input",
                "out.group.bam", "--output", "g.bam", "--order", "coordinate"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.bam", "--min-reads", "1"]]),
        ]
    )]
    #[case::coordinate_indexed(
        chain(&[SORT_TO_SIMPLEX, COORDINATE_GROUP_OUTPUT, &["--group::write-index"]]),
        vec![
            ("sort", vec![vec!["sort", "--input", "in.bam", "--output", "out.sort.bam",
                "--order", "template-coordinate"]]),
            ("group", vec![vec!["group", "--input", "out.sort.bam", "--output",
                "out.group.bam", "--strategy", "adjacency"]]),
            ("sort (--group::output, coordinate)", vec![vec!["sort", "--input",
                "out.group.bam", "--output", "g.bam", "--order", "coordinate",
                "--write-index"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.bam", "--min-reads", "1"]]),
        ]
    )]
    // The side output's level is on its sort; group writes at the run's.
    #[case::coordinate_with_level(
        chain(&[SORT_TO_SIMPLEX, COORDINATE_GROUP_OUTPUT, &["--group::compression-level", "0",
            "--compression-level", "3"]]),
        vec![
            ("sort", vec![vec!["sort", "--input", "in.bam", "--output", "out.sort.bam",
                "--order", "template-coordinate", "--compression-level", "3"]]),
            ("group", vec![vec!["group", "--input", "out.sort.bam", "--output",
                "out.group.bam", "--strategy", "adjacency", "--compression-level", "3"]]),
            ("sort (--group::output, coordinate)", vec![vec!["sort", "--input",
                "out.group.bam", "--output", "g.bam", "--order", "coordinate",
                "--compression-level", "0"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.bam", "--min-reads", "1", "--compression-level", "3"]]),
        ]
    )]
    #[case::coordinate_from_group_start(
        chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus"], COORDINATE_GROUP_OUTPUT]),
        vec![
            ("group", vec![vec!["group", "--input", "in.bam", "--output", "out.group.bam",
                "--strategy", "adjacency"]]),
            ("sort (--group::output, coordinate)", vec![vec!["sort", "--input",
                "out.group.bam", "--output", "g.bam", "--order", "coordinate"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.bam", "--min-reads", "1"]]),
        ]
    )]
    // The sort writes the null device: nothing reads it back.
    #[case::coordinate_null_device(
        chain(&[SORT_TO_SIMPLEX, &["--group::output", "/dev/null", "--group::output-order",
            "coordinate"]]),
        vec![
            ("sort", vec![vec!["sort", "--input", "in.bam", "--output", "out.sort.bam",
                "--order", "template-coordinate"]]),
            ("group", vec![vec!["group", "--input", "out.sort.bam", "--output",
                "out.group.bam", "--strategy", "adjacency"]]),
            ("sort (--group::output, coordinate)", vec![vec!["sort", "--input",
                "out.group.bam", "--output", "/dev/null", "--order", "coordinate"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.bam", "--min-reads", "1"]]),
        ]
    )]
    // Both sorts take the run's `--sort::*` flags; neither takes
    // `--sort::order`.
    #[case::coordinate_with_sort_flags(
        chain(&[SORT_TO_SIMPLEX, COORDINATE_GROUP_OUTPUT, SORT_FLAGS]),
        vec![
            ("sort", vec![vec!["sort", "--input", "in.bam", "--output", "out.sort.bam",
                "--order", "template-coordinate", "--max-memory", "100M", "--tmp-dir", "tmp",
                "--sort-threads", "2", "--temp-compression", "3", "--max-temp-files", "50"]]),
            ("group", vec![vec!["group", "--input", "out.sort.bam", "--output",
                "out.group.bam", "--strategy", "adjacency"]]),
            ("sort (--group::output, coordinate)", vec![vec!["sort", "--input",
                "out.group.bam", "--output", "g.bam", "--order", "coordinate", "--max-memory",
                "100M", "--tmp-dir", "tmp", "--sort-threads", "2", "--temp-compression", "3",
                "--max-temp-files", "50"]]),
            ("consensus (simplex)", vec![vec!["simplex", "--input", "out.group.bam",
                "--output", "out.bam", "--min-reads", "1"]]),
        ]
    )]
    #[case::star_scratch_directory(
        vec!["--start-from", "align", "--stop-after", "zipper", "-i", "in.bam", "-o", "out.bam",
            "--ref", "ref.fa", "--aligner::preset", "star", "--aligner::index", "idx"],
        vec![
            ("create the aligner's scratch directory",
                vec![vec!["mkdir -- \"$work_dir\"/star"]]),
            ("align (fgumi fastq | aligner | fgumi zipper)", vec![
                vec!["fastq", "--input", "in.bam", "--no-read-suffix", "true", "--format", "sam"],
                vec!["'STAR' --runMode alignReads --runThreadN 1 --genomeDir 'idx' \
                    --readFilesType SAM PE --readFilesIn /dev/stdin --readNameSeparator none \
                    --outStd SAM --outSAMtype SAM --outSAMorder PairedKeepInputOrder \
                    --outSAMunmapped Within --outTmpDir \"$work_dir\"/star/tmp \
                    --outFileNamePrefix \"$work_dir\"/star/"],
                vec!["zipper", "--unmapped", "in.bam", "--reference", "ref.fa",
                    "--output", "out.bam"],
            ]),
        ]
    )]
    fn explained_blocks(#[case] args: Vec<&str>, #[case] expected: Blocks) {
        let actual = words(&explained(&args));
        let expected: Vec<(String, Vec<Vec<String>>)> = expected
            .into_iter()
            .map(|(title, commands)| {
                (
                    title.to_string(),
                    commands
                        .into_iter()
                        .map(|c| c.into_iter().map(str::to_string).collect())
                        .collect(),
                )
            })
            .collect();
        assert_eq!(actual, expected);
    }

    /// A temporary directory holding `ref.fa` and its `ref.fa.dict`.
    fn dir_with_dict() -> tempfile::TempDir {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("ref.fa"), b">chr1\nACGT\n").unwrap();
        std::fs::write(dir.path().join("ref.fa.dict"), b"@HD\tVN:1.6\n").unwrap();
        dir
    }

    const GROUP_ONLY: &[&str] = &[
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
    ];
    const SORT_TO_GROUP: &[&str] = &[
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
    ];
    const ALIGN_ONLY: &[&str] =
        &["--start-from", "align", "--stop-after", "zipper", "-i", "in.bam", "-o", "out.bam"];

    /// One row per `# NOTE:` explain prints, and a neighbouring invocation
    /// where it is absent. `{dir}` names a directory holding `ref.fa` and its
    /// `.dict`.
    #[rstest]
    #[case::missing_dict(
        chain(&[ALIGN_ONLY, &["--aligner::preset", "bwa-mem3", "--ref", "{dir}/none.fa"]]),
        vec!["no sequence-dictionary file found next to --ref {dir}/none.fa: fgumi zipper and \
              the run fail without it (samtools dict {dir}/none.fa -o {dir}/none.fa.dict)"],
        vec![]
    )]
    #[case::missing_dict_realign(
        chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus", "--realign",
            "--aligner::preset", "bwa-mem3", "--ref", "{dir}/none.fa"]]),
        vec!["no sequence-dictionary file found next to --ref {dir}/none.fa: fgumi realign and \
              the run fail without it (samtools dict {dir}/none.fa -o {dir}/none.fa.dict)"],
        vec![]
    )]
    #[case::dict_present(
        chain(&[ALIGN_ONLY, &["--aligner::preset", "bwa-mem3", "--ref", "{dir}/ref.fa"]]),
        vec![],
        vec![]
    )]
    #[case::stage_flag_for_absent_stage(
        vec!["--start-from", "group", "--stop-after", "consensus", "--consensus", "duplex", "-i",
            "in.bam", "-o", "out.bam", "--group::strategy", "paired", "--simplex::min-reads", "1"],
        vec!["--simplex::min-reads is ignored: this chain has no simplex stage"],
        vec![]
    )]
    #[case::stage_flag_for_present_stage(
        chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus"]]),
        vec![],
        vec![]
    )]
    #[case::async_reader_not_on_sort(
        chain(&[SORT_TO_GROUP, &["--async-reader"]]),
        vec!["--async-reader is not passed to fgumi sort: it has no such option"],
        vec![]
    )]
    #[case::queue_memory_not_on_sort(
        chain(&[SORT_TO_GROUP, &["--max-memory", "1G"]]),
        vec!["--max-memory is not passed to fgumi sort: its --max-memory is a different option"],
        vec![]
    )]
    #[case::queue_memory_on_group(chain(&[GROUP_ONLY, &["--max-memory", "1G"]]), vec![], vec![])]
    #[case::trace_out_runall_only(
        chain(&[GROUP_ONLY, &["--pipeline-trace-out", "t.json"]]),
        vec!["--pipeline-trace-out: each command would overwrite the same file; pass it to the \
              one command you want traced"],
        vec![]
    )]
    #[case::pipeline_stats_passed(chain(&[GROUP_ONLY, &["--pipeline-stats"]]), vec![], vec![])]
    #[case::aligner_chunk_size_in_command_mode(
        chain(&[ALIGN_ONLY, &["--ref", "{dir}/ref.fa", "--aligner::command",
            "bwa mem -p {ref} /dev/stdin", "--aligner::chunk-size", "1000"]]),
        vec!["--aligner::chunk-size tunes how runall feeds the aligner and has no standalone form"],
        vec![]
    )]
    #[case::aligner_chunk_size_with_preset(
        chain(&[ALIGN_ONLY, &["--ref", "{dir}/ref.fa", "--aligner::preset", "bwa-mem3",
            "--aligner::chunk-size", "1000"]]),
        vec![],
        vec![]
    )]
    #[case::stdout_output(
        vec!["--start-from", "sort", "--stop-after", "group", "-i", "in.bam", "-o", "-",
            "--group::strategy", "adjacency"],
        vec!["--output is -, so the intermediate files are named runall.<stage>.bam in \
              $work_dir, a scratch directory the script creates in the current directory and \
              removes when it exits"],
        vec![]
    )]
    #[case::file_output(SORT_TO_GROUP.to_vec(), vec![], vec![])]
    #[case::cram_reference(
        vec!["--start-from", "group", "--stop-after", "group", "-i", "in.cram", "-o", "out.bam",
            "--group::strategy", "adjacency"],
        vec!["a command here reads or writes CRAM: give it the reference as `fgumi --reference \
              <fasta> <subcommand> ...` (options given before runall are not echoed here)"],
        vec![]
    )]
    #[case::star_scratch(
        chain(&[ALIGN_ONLY, &["--ref", "{dir}/ref.fa", "--aligner::preset", "star",
            "--aligner::index", "star"]]),
        vec![],
        vec![crate::aligner::STAR_EXPLAIN_NOTE]
    )]
    #[case::plan_driven_flags_without_a_stage(
        chain(&[GROUP_ONLY, &["--rejects", "r.bam", "--stats", "s.txt", "-p", "P", "-R", "X"]]),
        vec![
            "--rejects is ignored: no stage of this chain takes it",
            "--stats is ignored: no stage of this chain takes it",
            "--read-name-prefix is ignored: no stage of this chain takes it",
            "--read-group-id is ignored: no stage of this chain takes it",
        ],
        vec![]
    )]
    #[case::plan_driven_flags_taken(
        chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus", "--rejects", "r.bam",
            "--stats", "s.txt", "-p", "P", "-R", "X"]]),
        vec![],
        vec![]
    )]
    #[case::aligner_flags_without_align_or_realign(
        chain(&[GROUP_ONLY, &["--aligner::preset", "bwa-mem3", "--aligner-bin", "/x/bwa",
            "--aligner::threads", "4"]]),
        vec![
            "--aligner-bin is ignored: no stage of this chain takes it",
            "--aligner::preset is ignored: this chain has no align or realign stage",
            "--aligner::threads is ignored: this chain has no align or realign stage",
        ],
        vec![]
    )]
    #[case::feeding_only_with_align_and_realign(
        chain(&[EXTRACT, &["--aligner::preset", "bwa-mem3", "--ref", "{dir}/ref.fa", "-o",
            "out.bam", "--stop-after", "consensus", "--consensus", "simplex",
            "--group::strategy", "adjacency", "--simplex::min-reads", "1", "--realign",
            "--aligner::max-read-ahead", "10"]]),
        vec!["--aligner::max-read-ahead tunes how runall feeds the aligner: the align pipe has \
              no standalone form for it (fgumi realign takes it)"],
        vec![]
    )]
    #[case::feeding_only_with_align(
        chain(&[ALIGN_ONLY, &["--ref", "{dir}/ref.fa", "--aligner::preset", "bwa-mem3",
            "--aligner::max-read-ahead", "10"]]),
        vec!["--aligner::max-read-ahead tunes how runall feeds the aligner and has no \
              standalone form"],
        vec![]
    )]
    #[case::aligner_chunk_size_with_star(
        chain(&[ALIGN_ONLY, &["--ref", "{dir}/ref.fa", "--aligner::preset", "star",
            "--aligner::index", "star", "--aligner::chunk-size", "1000"]]),
        vec!["--aligner::chunk-size tunes how runall feeds the aligner and has no standalone form"],
        vec![crate::aligner::STAR_EXPLAIN_NOTE]
    )]
    #[case::null_device_side_output(
        chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus", "--group::output",
            "/dev/null"]]),
        vec!["--group::output is the null device: the group command writes out.group.bam \
              instead, for the next command to read"],
        vec![]
    )]
    #[case::stdin_align_input(
        vec!["--start-from", "align", "--stop-after", "zipper", "-i", "-", "-o", "out.bam",
            "--ref", "{dir}/ref.fa", "--aligner::preset", "bwa-mem3"],
        vec![],
        vec![STDIN_COPY_NOTE]
    )]
    #[case::null_device_output_respelled(
        vec!["--start-from", "sort", "--stop-after", "group", "-i", "in.bam", "-o", "/dev//null",
            "--group::strategy", "adjacency"],
        vec!["--output is /dev//null, so the intermediate files are named runall.<stage>.bam \
              in $work_dir, a scratch directory the script creates in the current directory and \
              removes when it exits"],
        vec![]
    )]
    #[cfg_attr(unix, case::null_device_output_through_a_symlink(
        vec!["--start-from", "sort", "--stop-after", "group", "-i", "in.bam", "-o", "{dir}/null",
            "--group::strategy", "adjacency"],
        vec!["--output is {dir}/null, so the intermediate files are named runall.<stage>.bam \
              in $work_dir, a scratch directory the script creates in the current directory and \
              removes when it exits"],
        vec![]
    ))]
    #[cfg_attr(unix, case::null_device_side_output_through_a_symlink(
        chain(&[SIMPLEX_FROM_GROUP, &["--stop-after", "consensus", "--group::output",
            "{dir}/null"]]),
        vec!["--group::output is the null device: the group command writes out.group.bam \
              instead, for the next command to read"],
        vec![]
    ))]
    fn explained_notes(
        #[case] args: Vec<&str>,
        #[case] header: Vec<&str>,
        #[case] align_block: Vec<&str>,
    ) {
        let dir = dir_with_dict();
        // `{dir}/null` is another name for the null device.
        #[cfg(unix)]
        std::os::unix::fs::symlink("/dev/null", dir.path().join("null")).unwrap();
        let mut args = args;
        args.push("--explain");
        let explanation = explained_in(dir.path(), &args).expect("valid invocation");
        let fill = |v: Vec<&str>| -> Vec<String> {
            v.iter().map(|n| n.replace("{dir}", &dir.path().display().to_string())).collect()
        };
        assert_eq!(explanation.notes, fill(header));
        let block_notes: Vec<String> =
            explanation.blocks.iter().flat_map(|b| b.notes.clone()).collect();
        assert_eq!(block_notes, fill(align_block));
    }

    /// A typed `--sort::order` is dropped: runall chooses every sort's order
    /// (and warns about the one typed).
    #[test]
    fn sort_order_dropped() {
        let explanation = explained(&chain(&[SORT_TO_GROUP, &["--sort::order", "coordinate"]]));
        assert_eq!(
            words(&explanation)[0].1,
            vec![vec![
                "sort",
                "--input",
                "in.bam",
                "--output",
                "out.sort.bam",
                "--order",
                "template-coordinate"
            ]]
        );
        assert_eq!(explanation.notes, Vec::<String>::new());
    }

    /// `--ref` on a chain that consumes it only for CRAM input: explain cannot
    /// see whether the input is CRAM (a run reads a file's first bytes, or
    /// defers the check for stdin or a FIFO), so it says what the answer
    /// changes.
    #[cfg(feature = "cram")]
    #[rstest]
    #[case::file("in.bam")]
    #[case::stdin("-")]
    #[case::dev_stdin("/dev/stdin")]
    #[cfg_attr(unix, case::fifo("{dir}/in.fifo"))]
    fn ref_only_if_cram(#[case] input: &str) {
        let dir = tempfile::tempdir().unwrap();
        #[cfg(unix)]
        {
            let fifo = dir.path().join("in.fifo");
            let status = std::process::Command::new("mkfifo").arg(&fifo).status().unwrap();
            assert!(status.success(), "mkfifo {} failed: {status}", fifo.display());
        }
        let args = [
            "--start-from",
            "group",
            "--stop-after",
            "group",
            "-i",
            input,
            "-o",
            "out.bam",
            "--group::strategy",
            "adjacency",
            "--ref",
            "r.fa",
        ];
        let explanation = explained_in(dir.path(), &args).expect("valid invocation");
        assert_eq!(
            explanation.notes,
            vec![
                "--ref is used only if --input is CRAM; otherwise the run fails with \"--ref \
                  requires --methylation-mode to be set\""
            ]
        );
    }

    /// Without the `cram` feature no input can be CRAM, so explain fails as
    /// the run does.
    #[cfg(not(feature = "cram"))]
    #[test]
    fn ref_without_methylation_fails_without_cram() {
        let dir = tempfile::tempdir().unwrap();
        let err = explained_in(dir.path(), &chain(&[GROUP_ONLY, &["--ref", "r.fa"]])).unwrap_err();
        assert_eq!(err.to_string(), "--ref requires --methylation-mode to be set");
    }

    /// A CRAM side output read back by the next command: the round trip is
    /// lossy, which the script says.
    #[cfg(feature = "cram")]
    #[test]
    fn cram_side_output_read_back() {
        let explanation = explained(&chain(&[
            SIMPLEX_FROM_GROUP,
            &["--stop-after", "consensus", "--group::output", "g.cram"],
        ]));
        assert_eq!(words(&explanation)[1].1[0][2], "g.cram");
        assert_eq!(
            explanation.notes.last().map(String::as_str),
            Some(
                "--group::output g.cram is CRAM, and the next command reads it back: a CRAM \
                 round trip is not lossless (MD/NM are regenerated, unmapped records lose MAPQ \
                 and CIGAR, aux tag order changes), so later records can differ from the fused \
                 run's, which passes them on in memory; name a .bam file to reproduce the run \
                 exactly"
            )
        );
    }

    /// A coordinate-sorted CRAM side output is not read back (the next
    /// command reads the derived intermediate), so there is no round-trip
    /// note.
    #[cfg(feature = "cram")]
    #[test]
    fn coordinate_cram_side_output_is_not_read_back() {
        let explanation = explained(&chain(&[
            SIMPLEX_FROM_GROUP,
            &["--stop-after", "consensus", "--group::output", "g.cram"],
            &["--group::output-order", "coordinate"],
        ]));
        let blocks = words(&explanation);
        assert_eq!(blocks[1].1[0][..5], ["sort", "--input", "out.group.bam", "--output", "g.cram"]);
        assert_eq!(blocks[2].1[0][2], "out.group.bam");
        assert!(
            explanation.notes.iter().all(|n| !n.contains("CRAM round trip")),
            "{:?}",
            explanation.notes
        );
    }

    /// A coordinate-sorted side output's derived file is an intermediate
    /// the fused run does not write, from group.
    #[test]
    fn coordinate_side_output_names_the_derived_intermediate() {
        let explanation = explained(&chain(&[SORT_TO_SIMPLEX, COORDINATE_GROUP_OUTPUT]));
        assert_eq!(
            explanation.intermediates,
            vec![
                (PathBuf::from("out.sort.bam"), "sort"),
                (PathBuf::from("out.group.bam"), "group"),
            ]
        );
    }

    /// A side output that exists and is not a regular file (here a
    /// directory) cannot be read back by the next command; a coordinate one
    /// is not read back, so explain accepts it (the run's own checks still
    /// apply).
    #[test]
    fn non_regular_coordinate_side_output_is_accepted() {
        let dir = tempfile::tempdir().unwrap();
        let explanation = explained_in(
            dir.path(),
            &chain(&[
                SIMPLEX_FROM_GROUP,
                &["--stop-after", "consensus", "--group::output", "{dir}"],
                &["--group::output-order", "coordinate"],
            ]),
        )
        .expect("a coordinate side output is not read back");
        assert_eq!(words(&explanation)[1].1[0][4], dir.path().display().to_string());
    }

    /// A side output that exists and is not a regular file (here a
    /// directory) cannot be read back by the next command.
    #[test]
    fn non_regular_side_output_is_rejected() {
        let dir = tempfile::tempdir().unwrap();
        let err = explained_in(
            dir.path(),
            &chain(&[
                SIMPLEX_FROM_GROUP,
                &["--stop-after", "consensus", "--group::output", "{dir}"],
            ]),
        )
        .unwrap_err();
        assert_eq!(
            format!("{err:#}"),
            format!(
                "--explain cannot print --group::output {}: it is not a regular file, and the \
                 next command would have to read it back (the fused run streams on past it); \
                 name a regular file",
                dir.path().display()
            )
        );
    }

    #[cfg(feature = "aligner-bwa-mem3")]
    #[test]
    fn inproc_preset_note() {
        let dir = dir_with_dict();
        let explanation = explained_in(
            dir.path(),
            &chain(&[
                ALIGN_ONLY,
                &["--ref", "{dir}/ref.fa", "--aligner::preset", "bwa-mem3-inproc"],
            ]),
        )
        .unwrap();
        assert_eq!(explanation.notes, Vec::<String>::new());
        assert_eq!(explanation.blocks[0].notes, vec![crate::aligner::INPROC_EXPLAIN_NOTE]);
    }

    const SNAPSHOT_ARGS: &[&str] = &[
        "--start-from",
        "sort",
        "--stop-after",
        "filter",
        "--consensus",
        "simplex",
        "-i",
        "in.bam",
        "-o",
        "out.bam",
        "--group::strategy",
        "adjacency",
        "--simplex::min-reads",
        "1",
        "--filter::min-reads",
        "1",
        "--consensus::output",
        "cons.bam",
        "--threads",
        "4",
        "--explain",
    ];

    /// The script for the documented example.
    const SNAPSHOT: &str = "\
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: sort -> group -> consensus (simplex) -> filter
# Intermediate files the fused run does not write: out.sort.bam, out.group.bam
# Headers differ from the fused run only in @PG: each command adds its own record.
set -euo pipefail

# sort
fgumi sort \\
  --input in.bam \\
  --output out.sort.bam \\
  --order template-coordinate \\
  --threads 4

# group
fgumi group \\
  --input out.sort.bam \\
  --output out.group.bam \\
  --strategy adjacency \\
  --threads 4

# consensus (simplex)
fgumi simplex \\
  --input out.group.bam \\
  --output cons.bam \\
  --min-reads 1 \\
  --threads 4

# filter
fgumi filter \\
  --input cons.bam \\
  --output out.bam \\
  --min-reads 1 \\
  --threads 4
";

    #[rstest]
    #[case::sort_to_filter(SNAPSHOT_ARGS.to_vec(), SNAPSHOT)]
    #[case::align_pipe(
        vec!["--start-from", "extract", "--stop-after", "zipper", "-o", "out.bam",
            "--extract::inputs", "r1.fq", "r2.fq", "--extract::read-structures", "8M+T", "+T",
            "--extract::sample", "s", "--extract::library", "l", "--aligner::preset", "bwa-mem3",
            "--ref", "{dir}/ref.fa", "--threads", "2"],
        "\
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: extract -> align
# Intermediate files the fused run does not write: out.extract.bam
# Headers differ from the fused run only in @PG: each command adds its own record.
set -euo pipefail

# extract
fgumi extract \\
  --output out.extract.bam \\
  --inputs r1.fq r2.fq \\
  --read-structures 8M+T +T \\
  --sample s \\
  --library l \\
  --threads 2

# align (fgumi fastq | aligner | fgumi zipper)
fgumi fastq \\
  --input out.extract.bam \\
  --no-read-suffix true \\
  --threads 2 \\
  | bwa-mem3 mem --bam=0 -p -K 150000000 -t 2 {dir}/ref.fa /dev/stdin \\
  | fgumi zipper \\
    --unmapped out.extract.bam \\
    --reference {dir}/ref.fa \\
    --output out.bam \\
    --threads 2
"
    )]
    #[case::command_mode_pipe(
        chain(&[ALIGN_ONLY, &["--ref", "{dir}/ref.fa", "--aligner::command",
            "bwa mem -p -t {threads} {ref} /dev/stdin | samtools view -b - # done"]]),
        "\
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: align
# Intermediate files the fused run does not write: none
# Headers differ from the fused run only in @PG: each command adds its own record.
set -euo pipefail

# align (fgumi fastq | aligner | fgumi zipper)
fgumi fastq \\
  --input in.bam \\
  --no-read-suffix true \\
  | /bin/bash -c 'bwa mem -p -t 1 {dir}/ref.fa /dev/stdin | samtools view -b - # done' \\
  | fgumi zipper \\
    --unmapped in.bam \\
    --reference {dir}/ref.fa \\
    --output out.bam
"
    )]
    #[case::notes(
        vec!["--start-from", "align", "--stop-after", "zipper", "-i", "in.bam", "-o", "out.bam",
            "--ref", "{dir}/ref.fa", "--aligner::preset", "star", "--aligner::index", "star",
            "--pipeline-trace-out", "t.json"],
        "\
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: align
# Intermediate files the fused run does not write: none
# Headers differ from the fused run only in @PG: each command adds its own record.
# NOTE: --pipeline-trace-out: each command would overwrite the same file; pass it to the one command you want traced
set -euo pipefail

# a scratch directory for this execution of the script, removed when it exits
work_dir=\"$(mktemp -d -- out.work.XXXXXX)\"
trap 'rm -rf -- \"$work_dir\"' EXIT

# create the aligner's scratch directory
mkdir -- \"$work_dir\"/star

# align (fgumi fastq | aligner | fgumi zipper)
# NOTE: runall runs STAR in a scratch directory it creates and removes; these commands run it in $work_dir/star, which the script removes with its scratch directory when it exits
fgumi fastq \\
  --input in.bam \\
  --no-read-suffix true \\
  --format sam \\
  | 'STAR' --runMode alignReads --runThreadN 1 --genomeDir 'star' --readFilesType SAM PE --readFilesIn /dev/stdin --readNameSeparator none --outStd SAM --outSAMtype SAM --outSAMorder PairedKeepInputOrder --outSAMunmapped Within --outTmpDir \"$work_dir\"/star/tmp --outFileNamePrefix \"$work_dir\"/star/ \\
  | fgumi zipper \\
    --unmapped in.bam \\
    --reference {dir}/ref.fa \\
    --output out.bam
"
    )]
    // Intermediates of a stdout run go to a scratch directory each execution
    // of the script creates for itself, so concurrent runs never share them.
    #[case::stdout_output(
        vec!["--start-from", "sort", "--stop-after", "group", "-i", "in.bam", "-o", "-",
            "--group::strategy", "adjacency"],
        "\
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: sort -> group
# Intermediate files the fused run does not write: \"$work_dir\"/runall.sort.bam
# Headers differ from the fused run only in @PG: each command adds its own record.
# NOTE: --output is -, so the intermediate files are named runall.<stage>.bam in $work_dir, a scratch directory the script creates in the current directory and removes when it exits
set -euo pipefail

# a scratch directory for this execution of the script, removed when it exits
work_dir=\"$(mktemp -d -- runall.work.XXXXXX)\"
trap 'rm -rf -- \"$work_dir\"' EXIT

# sort
fgumi sort \\
  --input in.bam \\
  --output \"$work_dir\"/runall.sort.bam \\
  --order template-coordinate

# group
fgumi group \\
  --input \"$work_dir\"/runall.sort.bam \\
  --output - \\
  --strategy adjacency
"
    )]
    // A saved stdin copy is written in the scratch directory and moved into
    // place, so a rerun fed the copy itself does not truncate it.
    #[case::stdin_copy(
        vec!["--start-from", "align", "--stop-after", "zipper", "-i", "-", "-o", "o/out.bam",
            "--ref", "{dir}/ref.fa", "--aligner::preset", "bwa-mem3"],
        "\
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: align
# Intermediate files the fused run does not write: o/out.input.bam
# Headers differ from the fused run only in @PG: each command adds its own record.
set -euo pipefail

# a scratch directory for this execution of the script, removed when it exits
work_dir=\"$(mktemp -d -- o/out.work.XXXXXX)\"
trap 'rm -rf -- \"$work_dir\"' EXIT

# save the streamed input (fgumi fastq and fgumi zipper both read it)
# NOTE: this reads the script's stdin: run the script as `bash <script> < <input>` or `<command> | bash <script>`, not on bash's own stdin
cat > \"$work_dir\"/input.bam
mv -f -- \"$work_dir\"/input.bam o/out.input.bam

# align (fgumi fastq | aligner | fgumi zipper)
fgumi fastq \\
  --input o/out.input.bam \\
  --no-read-suffix true \\
  | bwa-mem3 mem --bam=0 -p -K 150000000 -t 1 {dir}/ref.fa /dev/stdin \\
  | fgumi zipper \\
    --unmapped o/out.input.bam \\
    --reference {dir}/ref.fa \\
    --output o/out.bam
"
    )]
    // A coordinate-sorted, indexed side output: its own sort block.
    #[case::coordinate_side_output(
        vec!["--start-from", "group", "--stop-after", "consensus", "--consensus", "simplex",
            "-i", "in.bam", "-o", "out.bam", "--group::strategy", "adjacency",
            "--simplex::min-reads", "1", "--group::output", "g.bam", "--group::output-order",
            "coordinate", "--group::write-index"],
        "\
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: group -> consensus (simplex)
# Intermediate files the fused run does not write: out.group.bam
# Headers differ from the fused run only in @PG: each command adds its own record.
set -euo pipefail

# group
fgumi group \\
  --input in.bam \\
  --output out.group.bam \\
  --strategy adjacency

# sort (--group::output, coordinate)
fgumi sort \\
  --input out.group.bam \\
  --output g.bam \\
  --order coordinate \\
  --write-index

# consensus (simplex)
fgumi simplex \\
  --input out.group.bam \\
  --output out.bam \\
  --min-reads 1
"
    )]
    // A single value starting with `-` (typed in `=` form) is printed in
    // `=` form, which the standalone parser reads as the value.
    #[case::hyphen_values(
        vec!["--start-from", "sort", "--stop-after", "group", "-i=-in.bam", "-o=-out.bam",
            "--group::strategy", "adjacency", "--read-group-id=-rg"],
        "\
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: sort -> group
# Intermediate files the fused run does not write: -out.sort.bam
# Headers differ from the fused run only in @PG: each command adds its own record.
# NOTE: --read-group-id is ignored: no stage of this chain takes it
set -euo pipefail

# sort
fgumi sort \\
  --input=-in.bam \\
  --output=-out.sort.bam \\
  --order template-coordinate

# group
fgumi group \\
  --input=-out.sort.bam \\
  --output=-out.bam \\
  --strategy adjacency
"
    )]
    #[case::quoting(
        vec!["--start-from", "sort", "--stop-after", "group", "-i", "my in.bam", "-o",
            "it's/out.bam", "--group::strategy", "adjacency"],
        "\
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: sort -> group
# Intermediate files the fused run does not write: 'it'\\''s/out.sort.bam'
# Headers differ from the fused run only in @PG: each command adds its own record.
set -euo pipefail

# sort
fgumi sort \\
  --input 'my in.bam' \\
  --output 'it'\\''s/out.sort.bam' \\
  --order template-coordinate

# group
fgumi group \\
  --input 'it'\\''s/out.sort.bam' \\
  --output 'it'\\''s/out.bam' \\
  --strategy adjacency
"
    )]
    fn render_snapshots(#[case] args: Vec<&str>, #[case] expected: &str) {
        let dir = dir_with_dict();
        let explanation = explained_in(dir.path(), &args).unwrap();
        let expected = expected.replace("{dir}", &dir.path().display().to_string());
        assert_eq!(render(&explanation).unwrap(), expected);
    }

    /// A newline or carriage return would end a `#` comment line and leave the
    /// rest of it as a command, so explain fails instead.
    #[rstest]
    #[case::output_in_the_intermediates_line(
        vec!["--start-from", "sort", "--stop-after", "group", "-i", "in.bam",
            "-o", "x\necho INJECTED #.bam", "--group::strategy", "adjacency"],
        "--explain cannot print \"Intermediate files the fused run does not write: \
         'x\\necho INJECTED #.sort.bam'\" in a comment line: it holds a newline or carriage \
         return"
    )]
    #[case::reference_in_the_dict_note(
        vec!["--start-from", "align", "--stop-after", "zipper", "-i", "in.bam", "-o", "out.bam",
            "--ref", "nl\recho INJECTED; #.fa", "--aligner::preset", "star",
            "--aligner::index", "idx"],
        "--explain cannot print \"NOTE: no sequence-dictionary file found next to --ref \
         nl\\recho INJECTED; #.fa: fgumi zipper and the run fail without it (samtools dict \
         nl\\recho INJECTED; #.fa -o nl\\recho INJECTED; #.fa.dict)\" in a comment line: it \
         holds a newline or carriage return"
    )]
    fn render_rejects_line_breaks_in_comments(#[case] args: Vec<&str>, #[case] expected: &str) {
        let explanation = explained(&args);
        assert_eq!(render(&explanation).unwrap_err().to_string(), expected);
    }

    #[rstest]
    #[case::single_hyphen_value(&["-pfx"], vec!["--flag=-pfx"])]
    #[case::stdin_is_a_plain_value(&["-"], vec!["--flag", "-"])]
    #[case::plain_values(&["a", "b"], vec!["--flag", "a", "b"])]
    #[case::no_value(&[], vec!["--flag"])]
    fn option_words_table(#[case] values: &[&str], #[case] expected: Vec<&str>) {
        assert_eq!(option_words("--flag", &os(values)).unwrap(), os(&expected));
    }

    /// The align stage reads its input twice, so a streamed input is saved
    /// first: stdin (by any name) from the script's own stdin, a FIFO by name.
    /// Another descriptor of this process does not exist in the script's shell.
    /// `{dir}` holds `ref.fa`, its `.dict` and the FIFO `in.fifo`.
    #[rstest]
    #[case::stdin("-", Ok("cat > \"$work_dir\"/input.bam\n{MOVE}"))]
    #[case::dev_stdin("/dev/stdin", Ok("cat > \"$work_dir\"/input.bam\n{MOVE}"))]
    #[case::dev_fd_0("/dev/fd/0", Ok("cat > \"$work_dir\"/input.bam\n{MOVE}"))]
    #[cfg_attr(
        unix,
        case::fifo("{dir}/in.fifo", Ok("cat -- {dir}/in.fifo > \"$work_dir\"/input.bam\n{MOVE}"))
    )]
    #[case::dev_fd("/dev/fd/5", Err("/dev/fd/5"))]
    #[case::proc_self_fd("/proc/self/fd/5", Err("/proc/self/fd/5"))]
    fn align_streamed_input(#[case] input: &str, #[case] expected: Result<&str, &str>) {
        let dir = dir_with_dict();
        #[cfg(unix)]
        {
            let fifo = dir.path().join("in.fifo");
            let status = std::process::Command::new("mkfifo").arg(&fifo).status().unwrap();
            assert!(status.success(), "mkfifo {} failed: {status}", fifo.display());
        }
        let result = explained_in(
            dir.path(),
            &[
                "--start-from",
                "align",
                "--stop-after",
                "zipper",
                "-i",
                input,
                "-o",
                "out.bam",
                "--ref",
                "{dir}/ref.fa",
                "--aligner::preset",
                "bwa-mem3",
            ],
        );
        let fill = |text: &str| {
            text.replace("{dir}", &dir.path().display().to_string())
                .replace("{MOVE}", "mv -f -- \"$work_dir\"/input.bam out.input.bam")
        };
        match expected {
            Ok(shell) => assert_eq!(words(&result.unwrap())[0].1, vec![vec![fill(shell)]]),
            Err(input) => assert_eq!(
                result.unwrap_err().to_string(),
                format!(
                    "--explain cannot print the align stage for --input {}: it names a \
                     descriptor of this process, which the script cannot read; give the input \
                     as a file, a FIFO or stdin (-)",
                    fill(input)
                )
            ),
        }
    }

    /// An extract input must be one the script's shell can read.
    #[rstest]
    #[case::descriptor(&["/dev/fd/3", "b.fq"], "give the input as a file or a FIFO")]
    #[case::proc_descriptor(&["a.fq", "/proc/self/fd/4"], "give the input as a file or a FIFO")]
    #[case::stdin_twice(&["/dev/fd/0", "/dev/fd/0"], "names stdin more than once")]
    fn extract_inputs_the_script_cannot_read(#[case] inputs: &[&str], #[case] expected: &str) {
        let mut args =
            vec!["--start-from", "extract", "--stop-after", "extract", "--extract::inputs"];
        args.extend(inputs);
        args.extend(["--extract::read-structures", "8M+T", "+T", "--extract::sample", "s"]);
        args.extend(["--extract::library", "l", "-o", "out.bam"]);
        let error = explained_in(Path::new("."), &args).unwrap_err().to_string();
        assert!(error.contains(expected), "{error}");
        assert!(error.contains("--extract::inputs"), "{error}");
    }

    /// A sole extract input may be stdin by any name.
    #[rstest]
    #[case::dash("-")]
    #[case::dev_fd_0("/dev/fd/0")]
    fn extract_from_stdin_is_explained(#[case] input: &str) {
        let explanation = explained(&[
            "--start-from",
            "extract",
            "--stop-after",
            "extract",
            "--extract::inputs",
            input,
            "--extract::read-structures",
            "8M+T",
            "--extract::sample",
            "s",
            "--extract::library",
            "l",
            "-o",
            "out.bam",
        ]);
        assert!(words(&explanation)[0].1[0].iter().any(|word| word == input));
    }

    #[test]
    fn option_words_rejects_a_hyphen_value_among_several() {
        assert_eq!(
            option_words("--flag", &os(&["a", "-b"])).unwrap_err().to_string(),
            "--explain cannot print --flag: a value starting with '-' among several values has \
             no standalone form"
        );
    }

    /// A derived intermediate that is one of the run's own files is rejected
    /// with the collision guard's message.
    #[rstest]
    #[case::rejects(
        &["--start-from", "sort", "--stop-after", "consensus", "--consensus", "simplex",
            "--simplex::min-reads", "1", "--rejects", "{dir}/out.sort.bam"],
        Some("--rejects and the --explain intermediate for sort both write to {dir}/out.sort.bam: \
              two outputs on one destination would overwrite each other byte for byte, or \
              interleave on a shared stream, and either way nothing can read the result; give \
              one a different path")
    )]
    #[case::group_metrics_file(
        &["--start-from", "sort", "--stop-after", "consensus", "--consensus", "simplex",
            "--simplex::min-reads", "1", "--group::family-size-histogram", "{dir}/out.group.bam"],
        Some("--group::family-size-histogram and the --explain intermediate for group both write \
              to {dir}/out.group.bam: two outputs on one destination would overwrite each other \
              byte for byte, or interleave on a shared stream, and either way nothing can read \
              the result; give one a different path")
    )]
    #[case::input(
        &["--start-from", "sort", "--stop-after", "consensus", "--consensus", "simplex",
            "--simplex::min-reads", "1", "-i", "{dir}/out.group.bam"],
        Some("the --explain intermediate for group '{dir}/out.group.bam' is the same file as \
              --input '{dir}/out.group.bam'; choose a different path")
    )]
    #[case::no_collision(
        &["--start-from", "sort", "--stop-after", "consensus", "--consensus", "simplex",
            "--simplex::min-reads", "1"],
        None
    )]
    fn explain_rejects_an_intermediate_that_is_a_run_file(
        #[case] args: &[&str],
        #[case] expected: Option<&str>,
    ) {
        let dir = tempfile::tempdir().unwrap();
        let mut args = args.to_vec();
        if !args.contains(&"-i") {
            args.extend(["-i", "{dir}/in.bam"]);
        }
        args.extend(["-o", "{dir}/out.bam", "--group::strategy", "adjacency"]);
        let result = explained_in(dir.path(), &args).err().map(|e| e.to_string());
        let expected = expected.map(|e| e.replace("{dir}", &dir.path().display().to_string()));
        assert_eq!(result, expected);
    }

    #[test]
    fn render_ends_with_one_newline() {
        let script = render(&explained(SNAPSHOT_ARGS)).unwrap();
        assert!(script.ends_with("4\n") && !script.ends_with("\n\n"), "{script:?}");
    }

    #[rstest]
    #[case::alphanumeric("abcXYZ019", "abcXYZ019")]
    #[case::punctuation("_@%+=:,./-", "_@%+=:,./-")]
    #[case::space("a b", "'a b'")]
    #[case::tab("a\tb", "'a\tb'")]
    #[case::dollar("$HOME", "'$HOME'")]
    #[case::star("*.bam", "'*.bam'")]
    #[case::tilde("~/x", "'~/x'")]
    #[case::semicolon("a;b", "'a;b'")]
    #[case::quote("it's", "'it'\\''s'")]
    #[case::empty("", "''")]
    #[case::non_ascii("é", "'é'")]
    fn bare_words_are_not_quoted(#[case] word: &str, #[case] expected: &str) {
        assert_eq!(quote(word), expected);
    }
}

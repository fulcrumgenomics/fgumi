//! `fgumi runall --consensus::output`: the unfiltered consensus BAM written
//! at the consensus boundary of a fused chain while the reads stream on to
//! filter (or `--realign`).
//!
//! The side output must equal what `runall --stop-after consensus` writes for
//! the same upstream stages (records in order, and the header except the
//! `@PG` command line), and it must not perturb the main `--output`.

use std::path::{Path, PathBuf};

use noodles::sam::alignment::RecordBuf;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_has_bgzf_eof;
use crate::helpers::bam_generator::{create_minimal_header, create_umi_family_at_pos, write_bam};
use crate::helpers::cli::utf8_path as p;
use crate::helpers::read_bam_output;
use crate::test_runall_command::{create_codec_umi_pair, fgumi_with_env, run_ok, run_ok_with_env};
use crate::test_runall_group_output::{
    Aligner, Input, Runtime, assert_headers_match, assert_side_compression_level, compressed_body,
    many_positions_bam, unsorted_bam,
};

/// [`unsorted_bam`] put through `fgumi sort --order template-coordinate`, so a
/// chain can start at `group` (no sort stage).
fn sorted_bam(dir: &Path) -> PathBuf {
    let unsorted = unsorted_bam(dir);
    let sorted = dir.join("sorted.bam");
    run_ok(
        ["sort", "-i", p(&unsorted), "-o", p(&sorted), "--order", "template-coordinate"],
        "fixture setup: fgumi sort",
    );
    sorted
}

/// A template-coordinate-sorted BAM of two families, one of three reads and
/// one of a single read: with `--simplex::min-reads 1` both get a consensus
/// read, and `--filter::min-reads 2` drops the single-read one.
fn mixed_depth_sorted_bam(dir: &Path) -> PathBuf {
    let header = create_minimal_header("chr1", 10_000);
    let mut records = Vec::new();
    records.extend(create_umi_family_at_pos("ACGT", 3, "deep", "ACGTACGTACGT", 30, 800));
    records.extend(create_umi_family_at_pos("TGCA", 1, "single", "TGCATGCATGCA", 30, 200));
    let unsorted = dir.join("mixed_unsorted.bam");
    write_bam(&unsorted, &header, &records);
    let sorted = dir.join("mixed_sorted.bam");
    run_ok(
        ["sort", "-i", p(&unsorted), "-o", p(&sorted), "--order", "template-coordinate"],
        "fixture setup: fgumi sort (mixed depth)",
    );
    sorted
}

/// A template-coordinate-sorted BAM of CODEC-shaped pairs: two molecules (one
/// UMI each) of three overlapping pairs, at two positions.
pub(crate) fn codec_sorted_bam(dir: &Path) -> PathBuf {
    let header = create_minimal_header("chr1", 10_000);
    let mut records = Vec::new();
    for (molecule, start, umi) in [("m1", 500, "ACGT"), ("m2", 1_500, "TTGG")] {
        for i in 0..3 {
            let (r1, r2) = create_codec_umi_pair(
                &format!("{molecule}_{i}"),
                b"ACGTACGTAC",
                &[30; 10],
                start,
                umi,
            );
            records.extend([r1, r2]);
        }
    }
    let unsorted = dir.join("codec_unsorted.bam");
    write_bam(&unsorted, &header, &records);
    let sorted = dir.join("codec_sorted.bam");
    run_ok(
        ["sort", "-i", p(&unsorted), "-o", p(&sorted), "--order", "template-coordinate"],
        "fixture setup: fgumi sort (codec)",
    );
    sorted
}

/// The run's input, and the arguments that point `runall` at it.
#[derive(Clone, Copy, Debug)]
enum ConsensusInput {
    /// One of the group-output test's inputs.
    Shared(Input),
    /// [`sorted_bam`], via `-i`.
    Sorted,
    /// [`codec_sorted_bam`], via `-i`.
    Codec,
    /// [`mixed_depth_sorted_bam`], via `-i`.
    MixedDepth,
    /// The input, grouped by `runall <chain>` (a `--stop-after group` chain)
    /// in setup, via `-i`: the input of a `--start-from consensus` chain.
    Grouped(&'static ConsensusInput, &'static [&'static str]),
}

impl ConsensusInput {
    /// Writes the input under `dir` and returns its `runall` arguments, or
    /// `None` when it needs `bwa-mem3` and none is on `PATH`.
    fn setup(self, dir: &Path) -> Option<Vec<String>> {
        let input = |path: PathBuf| Some(vec!["-i".to_string(), p(&path).to_string()]);
        match self {
            Self::Shared(input) => {
                input.setup(dir, "consensus_output_matches_stop_after_consensus")
            }
            Self::Sorted => input(sorted_bam(dir)),
            Self::Codec => input(codec_sorted_bam(dir)),
            Self::MixedDepth => input(mixed_depth_sorted_bam(dir)),
            Self::Grouped(base, chain) => {
                let base_args = base.setup(dir)?;
                let grouped = dir.join("grouped_input.bam");
                let mut args: Vec<String> = vec!["runall".into()];
                args.extend(chain.iter().map(ToString::to_string));
                args.extend(base_args);
                args.extend(["-o".into(), p(&grouped).into()]);
                run_ok(&args, "fixture setup: runall --stop-after group");
                input(grouped)
            }
        }
    }
}

/// What a case checks beyond record and header identity with its reference.
/// Each flag is an independent check a case opts into.
#[allow(clippy::struct_excessive_bools)]
#[derive(Clone, Copy, Debug, Default)]
struct Checks {
    /// The reference has no records (otherwise it must have some).
    empty: bool,
    /// Every side record carries `rw`.
    realign_window: bool,
    /// Every side record is unmapped, with no reference sequence.
    unmapped: bool,
    /// A standalone consensus command and its arguments (besides `-i`/`-o`)
    /// whose output must also equal the side output.
    standalone: Option<(&'static str, &'static [&'static str])>,
    /// The fused run also writes `--group::output`, which must equal this
    /// `--stop-after group` chain's output.
    group_output: Option<&'static [&'static str]>,
    /// Filter drops some consensus reads: `--output` has fewer records than
    /// the side output (but some), so the side output is unfiltered.
    filter_drops: bool,
    /// At [`Runtime::OneThread`] the fused single-thread driver runs the
    /// chain (no sort, no aligner); otherwise it falls back to a one-worker
    /// pool.
    fused: bool,
}

const GROUP_TO_FILTER_SIMPLEX: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const GROUP_TO_SIMPLEX: &[&str] = &[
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
];
/// [`GROUP_TO_FILTER_SIMPLEX`] with a `--simplex::min-reads` no family meets.
const GROUP_TO_FILTER_SIMPLEX_MIN_READS_99: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "99",
    "--filter::min-reads",
    "1",
];
/// [`GROUP_TO_FILTER_SIMPLEX`] with a `--filter::min-reads` a single-read
/// family's consensus fails.
const GROUP_TO_FILTER_SIMPLEX_FILTER_MIN_READS_2: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "2",
];
/// [`GROUP_TO_SIMPLEX`] with a `--simplex::min-reads` no family meets.
const GROUP_TO_SIMPLEX_MIN_READS_99: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "consensus",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "99",
];
const GROUP_ONLY_ADJACENCY: &[&str] =
    &["--start-from", "group", "--stop-after", "group", "--group::strategy", "adjacency"];
const GROUP_TO_FILTER_DUPLEX: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "filter",
    "--consensus",
    "duplex",
    "--group::strategy",
    "paired",
    "--group::edits",
    "1",
    "--duplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const GROUP_TO_DUPLEX: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "consensus",
    "--consensus",
    "duplex",
    "--group::strategy",
    "paired",
    "--group::edits",
    "1",
    "--duplex::min-reads",
    "1",
];
const GROUP_ONLY_PAIRED: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "group",
    "--group::strategy",
    "paired",
    "--group::edits",
    "1",
];
const GROUP_TO_FILTER_CODEC: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "filter",
    "--consensus",
    "codec",
    "--group::strategy",
    "identity",
    "--group::edits",
    "0",
    "--filter::min-reads",
    "1",
];
const GROUP_TO_CODEC: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "consensus",
    "--consensus",
    "codec",
    "--group::strategy",
    "identity",
    "--group::edits",
    "0",
];
const GROUP_ONLY_IDENTITY: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "group",
    "--group::strategy",
    "identity",
    "--group::edits",
    "0",
];
const CONSENSUS_TO_FILTER_SIMPLEX: &[&str] = &[
    "--start-from",
    "consensus",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const CONSENSUS_ONLY_SIMPLEX: &[&str] = &[
    "--start-from",
    "consensus",
    "--stop-after",
    "consensus",
    "--consensus",
    "simplex",
    "--simplex::min-reads",
    "1",
];
const CONSENSUS_TO_FILTER_DUPLEX: &[&str] = &[
    "--start-from",
    "consensus",
    "--stop-after",
    "filter",
    "--consensus",
    "duplex",
    "--duplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const CONSENSUS_ONLY_DUPLEX: &[&str] = &[
    "--start-from",
    "consensus",
    "--stop-after",
    "consensus",
    "--consensus",
    "duplex",
    "--duplex::min-reads",
    "1",
];
const CONSENSUS_TO_FILTER_CODEC: &[&str] = &[
    "--start-from",
    "consensus",
    "--stop-after",
    "filter",
    "--consensus",
    "codec",
    "--filter::min-reads",
    "1",
];
const CONSENSUS_ONLY_CODEC: &[&str] =
    &["--start-from", "consensus", "--stop-after", "consensus", "--consensus", "codec"];
pub(crate) const SORT_TO_FILTER_SIMPLEX: &[&str] = &[
    "--start-from",
    "sort",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const SORT_TO_SIMPLEX: &[&str] = &[
    "--start-from",
    "sort",
    "--stop-after",
    "consensus",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
];
const SORT_TO_GROUP: &[&str] =
    &["--start-from", "sort", "--stop-after", "group", "--group::strategy", "adjacency"];
const EXTRACT_TO_FILTER_SIMPLEX: &[&str] = &[
    "--start-from",
    "extract",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const EXTRACT_TO_SIMPLEX: &[&str] = &[
    "--start-from",
    "extract",
    "--stop-after",
    "consensus",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
];
const EXTRACT_TO_SIMPLEX_REALIGN_WINDOW: &[&str] = &[
    "--start-from",
    "extract",
    "--stop-after",
    "consensus",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
    "--group::realign-window",
    "true",
];

/// The side output equals `--stop-after consensus` on the same upstream
/// chain, ends with a BGZF EOF block, and leaves the main `--output`
/// unchanged, on every runtime.
///
/// At [`Runtime::OneThread`] the fused single-thread driver runs only on a
/// chain with no detached step: the cases with `fused` set (no sort, no
/// aligner), which the run's debug log confirms. The rest (a sort's spill
/// writer, a subprocess aligner) fall back to a one-worker pool
/// (`should_fuse_single_thread`).
#[rstest]
#[case::simplex_group_start(
    ConsensusInput::Sorted,
    GROUP_TO_FILTER_SIMPLEX,
    GROUP_TO_SIMPLEX,
    Checks { fused: true, unmapped: true, ..Checks::default() },
)]
#[case::duplex_group_start(
    ConsensusInput::Shared(Input::PairedSorted),
    GROUP_TO_FILTER_DUPLEX,
    GROUP_TO_DUPLEX,
    Checks { fused: true, unmapped: true, ..Checks::default() },
)]
#[case::codec_group_start(
    ConsensusInput::Codec,
    GROUP_TO_FILTER_CODEC,
    GROUP_TO_CODEC,
    Checks { fused: true, unmapped: true, ..Checks::default() },
)]
#[case::simplex_consensus_start(
    ConsensusInput::Grouped(&ConsensusInput::Sorted, GROUP_ONLY_ADJACENCY),
    CONSENSUS_TO_FILTER_SIMPLEX,
    CONSENSUS_ONLY_SIMPLEX,
    Checks { fused: true, standalone: Some(("simplex", &["--min-reads", "1"])), ..Checks::default() },
)]
#[case::duplex_consensus_start(
    ConsensusInput::Grouped(&ConsensusInput::Shared(Input::PairedSorted), GROUP_ONLY_PAIRED),
    CONSENSUS_TO_FILTER_DUPLEX,
    CONSENSUS_ONLY_DUPLEX,
    Checks { fused: true, standalone: Some(("duplex", &["--min-reads", "1"])), ..Checks::default() },
)]
#[case::codec_consensus_start(
    ConsensusInput::Grouped(&ConsensusInput::Codec, GROUP_ONLY_IDENTITY),
    CONSENSUS_TO_FILTER_CODEC,
    CONSENSUS_ONLY_CODEC,
    Checks { fused: true, standalone: Some(("codec", &[])), ..Checks::default() },
)]
// Several consensus blocks reach the side branch (5 `TeeConsensus` items at
// `--threads 4`, observed 2026-12-09; pinned by
// `many_positions_input_tees_several_consensus_blocks`).
#[case::sort_start_many_batches(
    ConsensusInput::Shared(Input::ManyPositions),
    SORT_TO_FILTER_SIMPLEX,
    SORT_TO_SIMPLEX,
    Checks::default()
)]
// The header identity proves the side file takes the consensus header, not
// the aligner's.
#[case::align_chain(
    ConsensusInput::Shared(Input::Fastq(Aligner::StandIn)),
    EXTRACT_TO_FILTER_SIMPLEX,
    EXTRACT_TO_SIMPLEX,
    Checks::default()
)]
#[case::align_chain_bwa_mem3(
    ConsensusInput::Shared(Input::Fastq(Aligner::BwaMem3)),
    EXTRACT_TO_FILTER_SIMPLEX,
    EXTRACT_TO_SIMPLEX,
    Checks::default()
)]
#[case::realign_after_consensus(
    ConsensusInput::Shared(Input::Fastq(Aligner::StandIn)),
    &[EXTRACT_TO_SIMPLEX, &["--realign"]].concat(),
    EXTRACT_TO_SIMPLEX_REALIGN_WINDOW,
    Checks { realign_window: true, unmapped: true, ..Checks::default() },
)]
#[case::realign_after_filter(
    ConsensusInput::Shared(Input::Fastq(Aligner::StandIn)),
    &[EXTRACT_TO_FILTER_SIMPLEX, &["--realign"]].concat(),
    EXTRACT_TO_SIMPLEX_REALIGN_WINDOW,
    Checks { realign_window: true, unmapped: true, ..Checks::default() },
)]
#[case::both_side_outputs(
    ConsensusInput::Shared(Input::Unsorted),
    SORT_TO_FILTER_SIMPLEX,
    SORT_TO_SIMPLEX,
    Checks { group_output: Some(SORT_TO_GROUP), ..Checks::default() },
)]
#[case::empty_input(
    ConsensusInput::Shared(Input::Empty),
    GROUP_TO_FILTER_SIMPLEX,
    GROUP_TO_SIMPLEX,
    Checks { fused: true, empty: true, ..Checks::default() },
)]
#[case::no_consensus_reads(
    ConsensusInput::Sorted,
    GROUP_TO_FILTER_SIMPLEX_MIN_READS_99,
    GROUP_TO_SIMPLEX_MIN_READS_99,
    Checks { fused: true, empty: true, ..Checks::default() },
)]
// Filter drops a consensus read the side output keeps.
#[case::filter_drops_a_read(
    ConsensusInput::MixedDepth,
    GROUP_TO_FILTER_SIMPLEX_FILTER_MIN_READS_2,
    GROUP_TO_SIMPLEX,
    Checks { fused: true, filter_drops: true, ..Checks::default() },
)]
fn consensus_output_matches_stop_after_consensus(
    #[case] input: ConsensusInput,
    #[case] fused: &[&str],
    #[case] reference: &[&str],
    #[case] checks: Checks,
    #[values(Runtime::OneThread, Runtime::OneThreadTraced, Runtime::FourThreads)] runtime: Runtime,
) {
    let tmp = TempDir::new().unwrap();
    let Some(input_args) = input.setup(tmp.path()) else {
        return;
    };
    let side = tmp.path().join("side.bam");
    let group_side = tmp.path().join("group_side.bam");
    let main = tmp.path().join("main.bam");
    let plain = tmp.path().join("plain.bam");
    let expected = tmp.path().join("expected_consensus.bam");
    let expected_grouped = tmp.path().join("expected_grouped.bam");

    let run = |chain: &[&str], output: &Path, extra: &[&str], context: &str| {
        let mut args: Vec<String> = vec!["runall".into()];
        args.extend(chain.iter().map(ToString::to_string));
        args.extend(input_args.iter().cloned());
        args.extend(["-o".into(), p(output).into(), "--threads".into(), runtime.threads().into()]);
        args.extend(extra.iter().map(ToString::to_string));
        // The engine logs at debug level when it runs the fused driver.
        let mut envs = runtime.envs().to_vec();
        envs.push(("RUST_LOG", "info,fgumi_pipeline_core::builder=debug"));
        run_ok_with_env(&args, &envs, &format!("{context} ({runtime:?})"))
    };
    let mut side_args = vec!["--consensus::output", p(&side)];
    if checks.group_output.is_some() {
        side_args.extend(["--group::output", p(&group_side)]);
    }
    let output = run(fused, &main, &side_args, "runall with --consensus::output");
    if matches!(runtime, Runtime::OneThread) {
        let ran_fused =
            String::from_utf8_lossy(&output.stderr).contains("Using fused single-thread pipeline");
        assert_eq!(ran_fused, checks.fused, "the fused single-thread driver ran");
    }
    run(fused, &plain, &[], "runall without --consensus::output");
    run(reference, &expected, &[], "runall --stop-after consensus");

    let (side_header, side_records) = read_bam_output(&side);
    let (expected_header, expected_records) = read_bam_output(&expected);
    assert_eq!(expected_records.is_empty(), checks.empty, "reference record count");
    assert_eq!(side_records, expected_records, "side output records");
    assert_headers_match(&side_header, &expected_header);
    assert_has_bgzf_eof(&side);

    let (main_header, main_records) = read_bam_output(&main);
    let (plain_header, plain_records) = read_bam_output(&plain);
    assert_eq!(main_records, plain_records, "--consensus::output must not change --output");
    assert_headers_match(&main_header, &plain_header);
    if checks.filter_drops {
        assert!(!main_records.is_empty(), "filter keeps some consensus reads");
        assert!(
            main_records.len() < side_records.len(),
            "the side output keeps the reads filter drops: {} main vs {} side",
            main_records.len(),
            side_records.len()
        );
    }

    if checks.realign_window {
        let rw = fgumi_lib::sam::SamTag::RW.to_noodles_tag();
        assert!(
            side_records.iter().all(|r: &RecordBuf| r.data().get(&rw).is_some()),
            "every side record carries rw"
        );
    }
    if checks.unmapped {
        assert!(
            side_records
                .iter()
                .all(|r| r.flags().is_unmapped() && r.reference_sequence_id().is_none()),
            "every side record is unmapped"
        );
    }
    if let Some((command, command_args)) = checks.standalone {
        let standalone = tmp.path().join("standalone_consensus.bam");
        let mut args = vec![command, &input_args[0], &input_args[1], "-o", p(&standalone)];
        args.extend_from_slice(command_args);
        run_ok(args, &format!("standalone fgumi {command}"));
        let (_, standalone_records) = read_bam_output(&standalone);
        assert_eq!(side_records, standalone_records, "side output vs standalone fgumi {command}");
    }
    if let Some(group_chain) = checks.group_output {
        run(group_chain, &expected_grouped, &[], "runall --stop-after group");
        let (group_header, group_records) = read_bam_output(&group_side);
        let (expected_group_header, expected_group_records) = read_bam_output(&expected_grouped);
        assert!(!expected_group_records.is_empty(), "the grouped reference has records");
        assert_eq!(group_records, expected_group_records, "--group::output records");
        assert_headers_match(&group_header, &expected_group_header);
        assert_has_bgzf_eof(&group_side);
    }
}

/// `--consensus::compression-level` changes only the side file's
/// compression (see [`assert_side_compression_level`]), on a many-position
/// input so the consensus body is large enough for the size comparison.
#[rstest]
#[case::unset(None)]
#[case::level_0(Some("0"))]
#[case::level_9(Some("9"))]
fn consensus_output_compression_level(#[case] level: Option<&str>) {
    let tmp = TempDir::new().unwrap();
    let input = many_positions_bam(tmp.path());
    assert_side_compression_level(
        SORT_TO_FILTER_SIMPLEX,
        &input,
        "--consensus::output",
        "--consensus::compression-level",
        level,
    );
}

/// `--group::compression-level` does not reach the consensus side output:
/// with both side outputs at different levels, the consensus file's
/// compressed records are the bytes `--consensus::compression-level` alone
/// gives.
#[test]
fn consensus_output_compression_level_is_independent_of_the_group_level() {
    let tmp = TempDir::new().unwrap();
    let input = many_positions_bam(tmp.path());
    let run = |tag: &str, extra: &[&str]| -> Vec<u8> {
        let side = tmp.path().join(format!("{tag}_consensus.bam"));
        let main = tmp.path().join(format!("{tag}_main.bam"));
        let mut args: Vec<String> = vec!["runall".into()];
        args.extend(SORT_TO_FILTER_SIMPLEX.iter().map(ToString::to_string));
        args.extend(["-i".into(), p(&input).into(), "-o".into(), p(&main).into()]);
        args.extend(["--threads".into(), "1".into()]);
        args.extend(["--consensus::output".into(), p(&side).into()]);
        args.extend(["--consensus::compression-level".into(), "9".into()]);
        args.extend(extra.iter().map(ToString::to_string));
        run_ok(&args, &format!("runall ({tag})"));
        compressed_body(&side)
    };
    let group = tmp.path().join("grouped.bam");
    let alone = run("alone", &[]);
    let both = run("both", &["--group::output", p(&group), "--group::compression-level", "0"]);
    assert!(!alone.is_empty(), "the consensus side output has records");
    assert!(alone == both, "the group level must not change the consensus side output");
}

/// A side path in a missing directory fails the run at build, naming the
/// path, before `--output` (or a valid `--group::output`) is created.
#[rstest]
#[case::consensus_only(false)]
#[case::with_group_output(true)]
fn consensus_output_in_a_missing_directory_fails_before_any_output(#[case] group_output: bool) {
    let tmp = TempDir::new().unwrap();
    let input = unsorted_bam(tmp.path());
    let main = tmp.path().join("main.bam");
    let side = tmp.path().join("missing").join("side.bam");
    let group = tmp.path().join("grouped.bam");
    let mut args: Vec<String> = vec!["runall".into()];
    args.extend(SORT_TO_FILTER_SIMPLEX.iter().map(ToString::to_string));
    args.extend(["-i".into(), p(&input).into(), "-o".into(), p(&main).into()]);
    args.extend(["--consensus::output".into(), p(&side).into()]);
    if group_output {
        args.extend(["--group::output".into(), p(&group).into()]);
    }
    let output = fgumi_with_env(&args, &[]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "the run must fail: {stderr}");
    assert!(stderr.contains(p(&side)), "stderr must name {}: {stderr}", side.display());
    assert!(!main.exists(), "--output must not be created");
    assert!(!side.exists(), "--consensus::output must not be created");
    assert!(!group.exists(), "--group::output must not be left behind");
}

/// Without the `cram` feature a `.cram` side path is rejected before any file
/// is created.
#[cfg(not(feature = "cram"))]
#[test]
fn consensus_output_cram_is_rejected_without_the_feature() {
    let tmp = TempDir::new().unwrap();
    let input = unsorted_bam(tmp.path());
    let main = tmp.path().join("main.bam");
    let side = tmp.path().join("side.cram");
    let mut args: Vec<String> = vec!["runall".into()];
    args.extend(SORT_TO_FILTER_SIMPLEX.iter().map(ToString::to_string));
    args.extend(["-i".into(), p(&input).into(), "-o".into(), p(&main).into()]);
    args.extend(["--consensus::output".into(), p(&side).into()]);
    let output = fgumi_with_env(&args, &[]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "the run must fail: {stderr}");
    assert!(
        stderr.contains("requires fgumi built with `--features cram`"),
        "the error is the CRAM-feature refusal: {stderr}"
    );
    assert!(!main.exists(), "--output must not be created");
    assert!(!side.exists(), "--consensus::output must not be created");
}

/// The step names of a run's end-of-run pipeline stats table, in step order,
/// each with the number of items it made progress on.
fn stats_steps(stderr: &str) -> Vec<(String, u64)> {
    let mut lines = stderr.lines().skip_while(|l| !l.contains("Pipeline stats ("));
    let mut steps = Vec::new();
    let Some(_) = lines.next() else { return steps };
    for line in lines {
        let Some((_, rest)) = line.split_once("fgumi_pipeline_core::builder]") else { break };
        let fields: Vec<&str> = rest.split_whitespace().collect();
        if fields.first() == Some(&"step") || fields.first().is_some_and(|f| f.starts_with('(')) {
            continue;
        }
        match fields.as_slice() {
            [name, _tries, progress, ..] if progress.parse::<u64>().is_ok() => {
                steps.push(((*name).to_string(), progress.parse().unwrap()));
            }
            _ => break,
        }
    }
    steps
}

/// The `sort_start_many_batches` input really reaches the side branch as
/// several consensus blocks (so that case checks order across blocks): the
/// end-of-run stats show `TeeConsensus` making progress on more than one.
#[test]
fn many_positions_input_tees_several_consensus_blocks() {
    let tmp = TempDir::new().unwrap();
    let input = many_positions_bam(tmp.path());
    let mut args: Vec<String> = vec!["runall".into()];
    args.extend(SORT_TO_FILTER_SIMPLEX.iter().map(ToString::to_string));
    args.extend(["-i".into(), p(&input).into()]);
    args.extend(["-o".into(), p(&tmp.path().join("out.bam")).into()]);
    args.extend(["--threads".into(), "4".into()]);
    args.extend(["--consensus::output".into(), p(&tmp.path().join("c.bam")).into()]);
    let output = run_ok_with_env(
        &args,
        &[("RUST_LOG", "info"), ("FGUMI_PIPELINE_STATS", "1")],
        "runall --consensus::output (stats)",
    );
    let steps = stats_steps(&String::from_utf8_lossy(&output.stderr));
    let (_, blocks) =
        steps.iter().find(|(name, _)| name == "TeeConsensus").expect("TeeConsensus in the stats");
    assert!(*blocks > 1, "the side branch sees several consensus blocks: {steps:?}");
}

mod chain_shape {
    use super::*;

    /// The `sort → group → simplex → filter` step names with no side output:
    /// the sort front of the group-output test's `SORT_GROUP_SIMPLEX` and the
    /// group → simplex → filter tail captured on the builder before the
    /// consensus tee existed (`GROUP_SIMPLEX_FILTER_STEPS` in the builder's
    /// tests). A change here changes the default path.
    const SORT_GROUP_SIMPLEX_FILTER: &[&str] = &[
        "ReadBgzfBlocks",
        "ReadBlocks",
        "InflateToArena",
        "FindTemplateBoundaries",
        "ExtractTemplateKeys",
        "SortTemplateRun",
        "SpillGather",
        "SpillBlockCompress",
        "SpillWrite",
        "SpillReadPlanner",
        "PreadSpillSlices",
        "SortSpillDecompress",
        "ConsolidateRuns",
        "SpillBlockCompressConsolidation",
        "WriteConsolidatedRun",
        "SortMerge",
        "MergeWork",
        "DecodeFromRecords",
        "GroupByPosition",
        "GroupAssign",
        "JoinHalfMapped",
        "GroupFinish",
        "MiAssignGroups",
        "TemplatesToMiGroups",
        "SimplexConsensus",
        "DecodeRecords",
        "AssembleTemplates",
        "FilterProcess",
        "BgzfCompress",
        "WriteBgzfFile",
    ];

    /// The `sort → group → simplex → filter` run's step names (from its
    /// end-of-run stats table) with `extra` side-output arguments.
    fn sort_group_simplex_filter_steps(extra: &[&str]) -> Vec<String> {
        let tmp = TempDir::new().unwrap();
        let input = unsorted_bam(tmp.path());
        let mut args: Vec<String> = vec!["runall".into()];
        args.extend(SORT_TO_FILTER_SIMPLEX.iter().map(ToString::to_string));
        args.extend(["-i".into(), p(&input).into()]);
        args.extend(["-o".into(), p(&tmp.path().join("out.bam")).into()]);
        args.extend(extra.iter().map(|a| a.replace("{dir}", p(tmp.path()))));
        let output = run_ok_with_env(&args, &[("RUST_LOG", "info")], "runall chain shape");
        stats_steps(&String::from_utf8_lossy(&output.stderr))
            .into_iter()
            .map(|(name, _)| name)
            .collect()
    }

    /// With no side output the chain is the pre-feature shape; each side
    /// output adds exactly its tee and the tee's `BgzfCompress` and
    /// `WriteBgzfFile`, right after the stage it copies, and nothing else.
    #[rstest]
    #[case::none(&[], &[])]
    #[case::consensus(&["--consensus::output", "{dir}/c.bam"], &[("TeeConsensus", "SimplexConsensus")])]
    #[case::both(
        &["--consensus::output", "{dir}/c.bam", "--group::output", "{dir}/g.bam"],
        &[("TeeGroups", "MiAssignGroups"), ("TeeConsensus", "SimplexConsensus")]
    )]
    fn side_outputs_add_only_their_tees(#[case] extra: &[&str], #[case] tees: &[(&str, &str)]) {
        let mut steps = sort_group_simplex_filter_steps(extra);
        for (tee, after) in tees {
            let at = steps.iter().position(|n| n == tee).expect("the tee is wired");
            assert_eq!(steps[at - 1], *after, "{tee} follows {after}: {steps:?}");
            let side: Vec<String> = steps.drain(at..at + 3).collect();
            assert_eq!(side, [*tee, "BgzfCompress", "WriteBgzfFile"], "the tee and its writer");
        }
        assert_eq!(steps, SORT_GROUP_SIMPLEX_FILTER, "only the tees and their writers are added");
    }

    /// On `--stop-after consensus --realign` the tee and its writer sit
    /// between the consensus step and the `DecodeRecords` feeding realign, so
    /// the side file is the consensus before re-alignment.
    #[test]
    fn consensus_tee_sits_before_realign() {
        let tmp = TempDir::new().unwrap();
        let input_args = Input::Fastq(Aligner::StandIn)
            .setup(tmp.path(), "consensus_tee_sits_before_realign")
            .expect("the stand-in aligner needs no tools");
        let mut args: Vec<String> = vec!["runall".into()];
        args.extend(EXTRACT_TO_SIMPLEX.iter().map(ToString::to_string));
        args.push("--realign".into());
        args.extend(input_args);
        args.extend(["-o".into(), p(&tmp.path().join("out.bam")).into()]);
        args.extend(["--consensus::output".into(), p(&tmp.path().join("c.bam")).into()]);
        let output = run_ok_with_env(&args, &[("RUST_LOG", "info")], "runall --realign shape");
        let steps: Vec<String> = stats_steps(&String::from_utf8_lossy(&output.stderr))
            .into_iter()
            .map(|(name, _)| name)
            .collect();
        let at = steps.iter().position(|n| n == "TeeConsensus").expect("the tee is wired");
        assert_eq!(
            &steps[at - 1..at + 4],
            ["SimplexConsensus", "TeeConsensus", "BgzfCompress", "WriteBgzfFile", "DecodeRecords"],
            "{steps:?}"
        );
    }
}

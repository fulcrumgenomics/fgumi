//! `fgumi runall --consensus::output`: the unfiltered consensus BAM written
//! at the consensus boundary of a fused chain while the reads stream on to
//! filter (or `--realign`).
//!
//! The side output must equal what `runall --stop-after consensus` writes for
//! the same upstream stages (records in order, and the header except the
//! `@PG` command line), and it must not perturb the main `--output`.

use std::path::{Path, PathBuf};

use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_has_bgzf_eof;
use crate::helpers::cli::utf8_path as p;
use crate::helpers::read_bam_output;
use crate::test_runall_command::{run_ok, run_ok_with_env};
use crate::test_runall_group_output::{Runtime, assert_headers_match, unsorted_bam};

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

/// The run's input, and the arguments that point `runall` at it.
#[derive(Clone, Copy, Debug)]
enum ConsensusInput {
    /// [`sorted_bam`], via `-i`.
    Sorted,
}

impl ConsensusInput {
    /// Writes the input under `dir` and returns its `runall` arguments.
    fn setup(self, dir: &Path) -> Vec<String> {
        match self {
            Self::Sorted => vec!["-i".to_string(), p(&sorted_bam(dir)).to_string()],
        }
    }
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

/// The side output equals `--stop-after consensus` on the same upstream
/// chain, ends with a BGZF EOF block, and leaves the main `--output`
/// unchanged, on every runtime.
#[rstest]
#[case::simplex_group_start(ConsensusInput::Sorted, GROUP_TO_FILTER_SIMPLEX, GROUP_TO_SIMPLEX)]
fn consensus_output_matches_stop_after_consensus(
    #[case] input: ConsensusInput,
    #[case] fused: &[&str],
    #[case] reference: &[&str],
    #[values(Runtime::OneThread, Runtime::OneThreadTraced, Runtime::FourThreads)] runtime: Runtime,
) {
    let tmp = TempDir::new().unwrap();
    let input_args = input.setup(tmp.path());
    let side = tmp.path().join("side.bam");
    let main = tmp.path().join("main.bam");
    let plain = tmp.path().join("plain.bam");
    let expected = tmp.path().join("expected_consensus.bam");

    let run = |chain: &[&str], output: &Path, extra: &[&str], context: &str| {
        let mut args: Vec<String> = vec!["runall".into()];
        args.extend(chain.iter().map(ToString::to_string));
        args.extend(input_args.iter().cloned());
        args.extend(["-o".into(), p(output).into(), "--threads".into(), runtime.threads().into()]);
        args.extend(extra.iter().map(ToString::to_string));
        run_ok_with_env(&args, runtime.envs(), &format!("{context} ({runtime:?})"));
    };
    run(fused, &main, &["--consensus::output", p(&side)], "runall with --consensus::output");
    run(fused, &plain, &[], "runall without --consensus::output");
    run(reference, &expected, &[], "runall --stop-after consensus");

    let (side_header, side_records) = read_bam_output(&side);
    let (expected_header, expected_records) = read_bam_output(&expected);
    assert!(!expected_records.is_empty(), "the reference has records");
    assert_eq!(side_records, expected_records, "side output records");
    assert_headers_match(&side_header, &expected_header);
    assert_has_bgzf_eof(&side);

    let (main_header, main_records) = read_bam_output(&main);
    let (plain_header, plain_records) = read_bam_output(&plain);
    assert_eq!(main_records, plain_records, "--consensus::output must not change --output");
    assert_headers_match(&main_header, &plain_header);
}

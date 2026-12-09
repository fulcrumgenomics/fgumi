//! `fgumi runall --group::output`: the grouped (MI-tagged) BAM written at the
//! group boundary of a fused chain while the reads stream on to consensus.
//!
//! The side output must equal what `runall --stop-after group` writes for the
//! same upstream stages (records in order, and the header except the `@PG`
//! command line), and it must not perturb the main `--output`.

use std::ffi::OsStr;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_has_bgzf_eof;
use crate::helpers::bam_generator::{create_minimal_header, create_umi_family_at_pos, write_bam};
use crate::helpers::cli::utf8_path as p;
use crate::helpers::read_bam_output;

/// Runs the built `fgumi` binary with `args`.
fn fgumi<I, S>(args: I) -> Output
where
    I: IntoIterator<Item = S>,
    S: AsRef<OsStr>,
{
    Command::new(env!("CARGO_BIN_EXE_fgumi")).args(args).output().expect("failed to spawn fgumi")
}

/// Runs `fgumi` with `args`, panicking with `context` and stderr on failure.
fn run_ok<I, S>(args: I, context: &str) -> Output
where
    I: IntoIterator<Item = S>,
    S: AsRef<OsStr>,
{
    let output = fgumi(args);
    assert!(
        output.status.success(),
        "{context} failed (status {:?}): stderr={}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

/// A small mapped, UMI-tagged BAM with three families at distinct positions,
/// out of template-coordinate order so `sort` has work to do.
fn unsorted_bam(dir: &Path) -> PathBuf {
    let header = create_minimal_header("chr1", 10_000);
    let mut records = Vec::new();
    records.extend(create_umi_family_at_pos("ACGT", 3, "fam_a", "ACGTACGTACGT", 30, 800));
    records.extend(create_umi_family_at_pos("TGCA", 3, "fam_b", "TGCATGCATGCA", 30, 200));
    records.extend(create_umi_family_at_pos("GGCC", 3, "fam_c", "GGCCGGCCGGCC", 30, 500));
    let path = dir.join("unsorted.bam");
    write_bam(&path, &header, &records);
    path
}

/// The header fields a side output must share with the reference BAM: `@HD`
/// `SO`/`GO`/`SS`, `@SQ` and `@RG`.
fn assert_headers_match(actual: &noodles::sam::Header, expected: &noodles::sam::Header) {
    use noodles::sam::header::record::value::map::header::tag::{
        GROUP_ORDER, SORT_ORDER, SUBSORT_ORDER,
    };
    let sort_fields = |h: &noodles::sam::Header| {
        h.header().map(|hd| {
            let other = hd.other_fields();
            [SORT_ORDER, GROUP_ORDER, SUBSORT_ORDER].map(|t| other.get(&t).map(|v| v.to_vec()))
        })
    };
    assert_eq!(sort_fields(actual), sort_fields(expected), "@HD SO/GO/SS differ");
    assert_eq!(actual.reference_sequences(), expected.reference_sequences(), "@SQ differs");
    assert_eq!(actual.read_groups(), expected.read_groups(), "@RG differs");
}

/// `args` with `-i input -o output` appended.
fn with_io(args: &[&str], input: &Path, output: &Path) -> Vec<String> {
    let mut all: Vec<String> = vec!["runall".to_string()];
    all.extend(args.iter().map(|a| (*a).to_string()));
    all.extend(["-i".into(), p(input).into(), "-o".into(), p(output).into()]);
    all
}

/// The side output equals `--stop-after group` on the same upstream chain, ends
/// with a BGZF EOF block, and leaves the main `--output` unchanged.
#[rstest]
#[case::sort_start(
    &["--start-from", "sort", "--stop-after", "consensus", "--consensus", "simplex",
      "--group::strategy", "adjacency", "--simplex::min-reads", "1"],
    &["--start-from", "sort", "--stop-after", "group", "--group::strategy", "adjacency"],
)]
fn group_output_matches_stop_after_group(#[case] fused: &[&str], #[case] reference: &[&str]) {
    let tmp = TempDir::new().unwrap();
    let input = unsorted_bam(tmp.path());
    let side = tmp.path().join("side.bam");
    let main = tmp.path().join("main.bam");
    let plain = tmp.path().join("plain.bam");
    let expected = tmp.path().join("expected_grouped.bam");

    let mut args = with_io(fused, &input, &main);
    args.extend(["--group::output".into(), p(&side).into()]);
    run_ok(&args, "runall with --group::output");
    run_ok(with_io(fused, &input, &plain), "runall without --group::output");
    run_ok(with_io(reference, &input, &expected), "runall --stop-after group");

    let (side_header, side_records) = read_bam_output(&side);
    let (expected_header, expected_records) = read_bam_output(&expected);
    assert!(!expected_records.is_empty(), "the reference has records");
    assert_eq!(side_records, expected_records, "side output records");
    assert_headers_match(&side_header, &expected_header);
    assert_has_bgzf_eof(&side);

    let (_, main_records) = read_bam_output(&main);
    let (_, plain_records) = read_bam_output(&plain);
    assert!(!plain_records.is_empty(), "the main output has records");
    assert_eq!(main_records, plain_records, "--group::output must not change --output");
}

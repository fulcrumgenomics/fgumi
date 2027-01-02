//! End-to-end determinism tests for the `retag` command on the chain builder.
//!
//! retag always routes through the declarative chain builder (the legacy serial
//! path is retired). These assert the output is independent of the worker count:
//! a no-`--threads` run (the chain at a single worker) produces identical output
//! records + normalized header and an identical `--metrics` TSV to a
//! `--threads N` run. `--threads 1` is exercised explicitly as a distinct
//! single-worker configuration. (Byte-parity against the pre-removal serial
//! binary lives in `test_retag_cutover_parity.rs`.)

use clap::Parser;
use fgumi_lib::commands::command::Command;
use fgumi_lib::commands::retag::Retag;
use fgumi_lib::sam::SamTag;
use fgumi_raw_bam::{RawRecord, SamBuilder};
use rstest::rstest;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

use crate::helpers::bam_generator::{create_minimal_header, write_bam};
use crate::helpers::cli::{
    assert_failed_run_reports_nothing, logged_count, run_and_capture_logs, utf8_path,
};
use crate::helpers::read_bam_output;

/// A minimal mapped record with the given name and optional RX/BX tags. Sequence
/// and quals are fixed filler — retag only rewrites tags.
fn rec(name: &str, rx: Option<&str>, bx: Option<&str>) -> RawRecord {
    let mut b = SamBuilder::new();
    b.read_name(name.as_bytes())
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .flags(0)
        .ref_id(0)
        .pos(99)
        .mapq(60)
        .cigar_ops(&[4 << 4]);
    if let Some(v) = rx {
        b.add_string_tag(SamTag::RX, v.as_bytes());
    }
    if let Some(v) = bx {
        b.add_string_tag("BX".parse::<SamTag>().unwrap(), v.as_bytes());
    }
    b.build()
}

/// Write `records` to a BAM in `dir/<name>` and return its path.
fn write_input(dir: &Path, name: &str, records: &[RawRecord]) -> PathBuf {
    let path = dir.join(name);
    let header = create_minimal_header("chr1", 10_000);
    write_bam(&path, &header, records);
    path
}

/// A mixed input: records with RX, one with a pre-existing BX (to exercise
/// overwrite), and one with no RX (to exercise `src_missing`).
fn mixed_input(dir: &Path, count: usize) -> PathBuf {
    let mut records = Vec::with_capacity(count);
    for i in 0..count {
        match i % 4 {
            0 => records.push(rec(&format!("r{i}"), Some("ACGT"), None)),
            1 => records.push(rec(&format!("r{i}"), Some("TTTT"), Some("OLD"))),
            2 => records.push(rec(&format!("r{i}"), None, None)),
            _ => records.push(rec(&format!("r{i}"), Some("GGCC"), None)),
        }
    }
    write_input(dir, "in.bam", &records)
}

/// Parse + run `retag`. `threads = None` omits `--threads` (the chain at a
/// single worker); `Some(n)` passes `--threads n`. Both take the chain.
fn run_retag(
    input: &Path,
    output: &Path,
    threads: Option<usize>,
    ops: &[&str],
    metrics: Option<&Path>,
) -> anyhow::Result<()> {
    let mut args: Vec<String> = vec![
        "retag".into(),
        "-i".into(),
        input.display().to_string(),
        "-o".into(),
        output.display().to_string(),
    ];
    if let Some(t) = threads {
        args.push("--threads".into());
        args.push(t.to_string());
    }
    if let Some(m) = metrics {
        args.push("-M".into());
        args.push(m.display().to_string());
    }
    args.extend(ops.iter().map(|s| (*s).to_string()));
    let cmd = Retag::try_parse_from(args).expect("failed to parse retag args");
    cmd.execute("retag test")
}

// ── worker-count invariance: record + header ───────────────────────────────

#[rstest]
#[case::threads_1(1)]
#[case::threads_2(2)]
#[case::threads_4(4)]
fn output_matches_across_worker_counts(#[case] threads: usize) {
    let dir = TempDir::new().unwrap();
    let input = mixed_input(dir.path(), 40);
    // Fan RX out to BX and CB, then drop RX — exercises applied/overwritten/missing
    // across three positional ops.
    let ops = ["RX::copy::BX", "RX::copy::CB", "RX::delete"];

    let single_worker_out = dir.path().join("single_worker.bam");
    run_retag(&input, &single_worker_out, None, &ops, None).expect("single-worker run");

    let multi_worker_out = dir.path().join("multi_worker.bam");
    run_retag(&input, &multi_worker_out, Some(threads), &ops, None).expect("multi-worker run");

    let single_worker = read_bam_output(&single_worker_out);
    let multi_worker = read_bam_output(&multi_worker_out);
    assert_eq!(single_worker.1.len(), 40, "all records emitted");
    assert_eq!(
        multi_worker, single_worker,
        "--threads {threads} output must match the single-worker run"
    );
}

// ── --metrics TSV byte-parity ──────────────────────────────────────────────

#[rstest]
#[case::threads_1(1)]
#[case::threads_2(2)]
#[case::threads_4(4)]
fn metrics_match_across_worker_counts(#[case] threads: usize) {
    let dir = TempDir::new().unwrap();
    let input = mixed_input(dir.path(), 40);
    let ops = ["RX::copy::BX", "RX::move::CB"];

    let single_worker_out = dir.path().join("single_worker.bam");
    let single_worker_m = dir.path().join("single_worker.tsv");
    run_retag(&input, &single_worker_out, None, &ops, Some(&single_worker_m))
        .expect("single-worker run");

    let multi_worker_out = dir.path().join("multi_worker.bam");
    let multi_worker_m = dir.path().join("multi_worker.tsv");
    run_retag(&input, &multi_worker_out, Some(threads), &ops, Some(&multi_worker_m))
        .expect("multi-worker run");

    let single_worker_tsv =
        std::fs::read_to_string(&single_worker_m).expect("read single-worker tsv");
    let multi_worker_tsv = std::fs::read_to_string(&multi_worker_m).expect("read multi-worker tsv");
    assert_eq!(
        multi_worker_tsv, single_worker_tsv,
        "--metrics TSV must be byte-identical across worker counts"
    );
    // Non-vacuous: at least one op actually applied to some records.
    assert!(
        single_worker_tsv.lines().any(|l| {
            let cols: Vec<&str> = l.split('\t').collect();
            cols.len() >= 3 && cols[2].parse::<u64>().is_ok_and(|n| n > 0)
        }),
        "expected a non-zero records_applied somewhere in the metrics:\n{single_worker_tsv}"
    );
}

// ── warn-on-zero-match: a never-matching op reports records_applied == 0 ────

#[rstest]
#[case::threads_1(1)]
#[case::threads_2(2)]
fn zero_match_op_consistent_across_worker_counts(#[case] threads: usize) {
    let dir = TempDir::new().unwrap();
    let input = mixed_input(dir.path(), 20);
    // `ZZ` is present on no record, so this op matches zero records at any worker count.
    let ops = ["ZZ::delete"];

    let single_worker_out = dir.path().join("single_worker.bam");
    let single_worker_m = dir.path().join("single_worker.tsv");
    run_retag(&input, &single_worker_out, None, &ops, Some(&single_worker_m))
        .expect("single-worker run");

    let multi_worker_out = dir.path().join("multi_worker.bam");
    let multi_worker_m = dir.path().join("multi_worker.tsv");
    run_retag(&input, &multi_worker_out, Some(threads), &ops, Some(&multi_worker_m))
        .expect("multi-worker run");

    let single_worker_tsv = std::fs::read_to_string(&single_worker_m).unwrap();
    let multi_worker_tsv = std::fs::read_to_string(&multi_worker_m).unwrap();
    assert_eq!(
        multi_worker_tsv, single_worker_tsv,
        "zero-match metrics must match across worker counts"
    );
    // The durable observable of the warn: records_applied == 0 for the op.
    // TSV columns: operation, kind, records_applied, dst_overwritten, src_missing.
    let zz_row = single_worker_tsv
        .lines()
        .find(|l| l.starts_with("ZZ::delete\t"))
        .unwrap_or_else(|| panic!("metrics should carry the ZZ::delete row:\n{single_worker_tsv}"));
    let fields: Vec<&str> = zz_row.split('\t').collect();
    assert_eq!(
        fields.get(2).copied(),
        Some("0"),
        "records_applied must be 0 for a zero-match op, got row: {zz_row}"
    );
    // A zero-match op changes no records, so both outputs must equal the INPUT
    // record-for-record -- not merely each other. Identical corruption on both
    // worker paths would satisfy a self-comparison but not this contract.
    // (Headers legitimately differ by retag's own @PG line, so compare records.)
    let (_, input_records) = read_bam_output(&input);
    let (_, single_records) = read_bam_output(&single_worker_out);
    let (_, multi_records) = read_bam_output(&multi_worker_out);
    assert_eq!(
        single_records, input_records,
        "zero-match op must leave records unchanged (single worker)"
    );
    assert_eq!(
        multi_records, input_records,
        "zero-match op must leave records unchanged ({threads} workers)"
    );
}

// ── empty input: zero-record parity (degenerate boundary for the hooks) ─────

#[rstest]
#[case::threads_1(1)]
#[case::threads_4(4)]
fn empty_input_consistent_across_worker_counts(#[case] threads: usize) {
    let dir = TempDir::new().unwrap();
    // Header-only BAM: exercises the finalize hooks' zero-record path.
    let input = write_input(dir.path(), "empty.bam", &[]);
    let ops = ["RX::copy::BX", "ZZ::delete"];

    let single_worker_out = dir.path().join("single_worker.bam");
    let single_worker_m = dir.path().join("single_worker.tsv");
    run_retag(&input, &single_worker_out, None, &ops, Some(&single_worker_m))
        .expect("single-worker run");

    let multi_worker_out = dir.path().join("multi_worker.bam");
    let multi_worker_m = dir.path().join("multi_worker.tsv");
    run_retag(&input, &multi_worker_out, Some(threads), &ops, Some(&multi_worker_m))
        .expect("multi-worker run");

    // Header-only output, identical across worker counts.
    assert_eq!(read_bam_output(&multi_worker_out), read_bam_output(&single_worker_out));
    // Metrics TSVs byte-identical (all counts zero at any worker count).
    let single_worker_tsv = std::fs::read_to_string(&single_worker_m).unwrap();
    assert_eq!(
        std::fs::read_to_string(&multi_worker_m).unwrap(),
        single_worker_tsv,
        "empty-input metrics must match across worker counts"
    );
    // Empty input is the degenerate boundary: every op's counts must be exactly
    // 0. Parity alone does not pin this -- both paths could agree on a non-zero
    // count. TSV columns: operation, kind, records_applied, dst_overwritten,
    // src_missing.
    for op in ops {
        let row = single_worker_tsv
            .lines()
            .find(|l| l.starts_with(&format!("{op}\t")))
            .unwrap_or_else(|| panic!("metrics should carry the {op} row:\n{single_worker_tsv}"));
        let fields: Vec<&str> = row.split('\t').collect();
        assert_eq!(
            (fields.get(2).copied(), fields.get(3).copied(), fields.get(4).copied()),
            (Some("0"), Some("0"), Some("0")),
            "empty-input op {op} must report records_applied/dst_overwritten/src_missing all 0, \
             got row: {row}"
        );
    }
}

// ── multi-batch: enough records to cross pipeline batch boundaries ──────────

#[test]
fn multi_batch_consistent_across_worker_counts() {
    let dir = TempDir::new().unwrap();
    let input = mixed_input(dir.path(), 5_000);
    let ops = ["RX::copy::BX", "RX::delete"];

    let single_worker_out = dir.path().join("single_worker.bam");
    let single_worker_m = dir.path().join("single_worker.tsv");
    run_retag(&input, &single_worker_out, None, &ops, Some(&single_worker_m))
        .expect("single-worker run");

    let multi_worker_out = dir.path().join("multi_worker.bam");
    let multi_worker_m = dir.path().join("multi_worker.tsv");
    run_retag(&input, &multi_worker_out, Some(4), &ops, Some(&multi_worker_m))
        .expect("multi-worker run");

    assert_eq!(
        read_bam_output(&multi_worker_out),
        read_bam_output(&single_worker_out),
        "multi-batch multi-worker output must match the single-worker run"
    );
    assert_eq!(
        std::fs::read_to_string(&multi_worker_m).unwrap(),
        std::fs::read_to_string(&single_worker_m).unwrap(),
        "multi-batch summed metrics must match across worker counts"
    );
}

// ── pair: NanoSeq own/mate barcode tags → one R1-first paired RX ────────────

/// A mapped mate of a NanoSeq-style template: `rb` holds this read's barcode and
/// `mb` its mate's (the tags a shared `NanoSeq` CRAM carries after `extract_tags.py`).
fn nanoseq_mate(name: &str, flags: u16, rb: &str, mb: &str) -> RawRecord {
    let mut b = SamBuilder::new();
    b.read_name(name.as_bytes())
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .flags(flags)
        .ref_id(0)
        .pos(99)
        .mapq(60)
        .cigar_ops(&[4 << 4])
        .add_string_tag("rb".parse::<SamTag>().unwrap(), rb.as_bytes())
        .add_string_tag("mb".parse::<SamTag>().unwrap(), mb.as_bytes());
    b.build()
}

#[rstest]
#[case::single_worker(None)]
#[case::threads_2(Some(2))]
fn pair_writes_the_same_r1_first_rx_on_both_mates(#[case] threads: Option<usize>) {
    use fgumi_raw_bam::flags::{FIRST_SEGMENT, LAST_SEGMENT, PAIRED};
    use noodles::sam::alignment::record::data::field::Tag;
    use noodles::sam::alignment::record_buf::data::field::Value;

    let dir = TempDir::new().unwrap();
    // The two mates from fulcrumgenomics/fgumi#984: R1 rb=GTT/mb=CTA, R2 rb=CTA/mb=GTT.
    let input = write_input(
        dir.path(),
        "in.bam",
        &[
            nanoseq_mate("t1", PAIRED | LAST_SEGMENT, "CTA", "GTT"),
            nanoseq_mate("t1", PAIRED | FIRST_SEGMENT, "GTT", "CTA"),
        ],
    );
    let output = dir.path().join("out.bam");
    let metrics = dir.path().join("retag.tsv");

    run_retag(
        &input,
        &output,
        threads,
        &["rb,mb::pair::RX", "rb::delete", "mb::delete"],
        Some(&metrics),
    )
    .expect("retag run");

    let (_, records) = read_bam_output(&output);
    assert_eq!(records.len(), 2);
    for record in &records {
        let data = record.data();
        let tag = |s: &str| Tag::from(s.parse::<SamTag>().unwrap());
        assert_eq!(data.get(&Tag::from(SamTag::RX)), Some(&Value::String("GTT-CTA".into())));
        assert!(data.get(&tag("rb")).is_none(), "rb deleted");
        assert!(data.get(&tag("mb")).is_none(), "mb deleted");
    }

    // TSV columns: operation, kind, records_applied, dst_overwritten, src_missing.
    let tsv = std::fs::read_to_string(&metrics).unwrap();
    assert!(tsv.lines().any(|l| l == "rb,mb::pair::RX\tpair\t2\t0\t0"), "pair row:\n{tsv}");
}

#[rstest]
#[case::single_worker(None)]
#[case::threads_2(Some(2))]
fn pair_fails_on_a_non_string_source(#[case] threads: Option<usize>) {
    let dir = TempDir::new().unwrap();
    let mut b = SamBuilder::new();
    b.read_name(b"read1")
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .flags(0)
        .add_string_tag("rb".parse::<SamTag>().unwrap(), b"GTT")
        .add_int_tag("mb".parse::<SamTag>().unwrap(), 7);
    let input = write_input(dir.path(), "in.bam", &[b.build()]);
    let output = dir.path().join("out.bam");

    let err = run_retag(&input, &output, threads, &["rb,mb::pair::RX"], None)
        .expect_err("a non-string pair source must fail the run");
    let msg = format!("{err:#}");
    assert!(msg.contains("requires string (Z) source tags"), "unexpected error: {msg}");
    assert!(msg.contains("tag 'mb' on read 'read1'"), "error names the tag and read: {msg}");
}

/// A run that fails part-way does not write its `--metrics` file, leaves an earlier run's file
/// alone, and logs its partial counts but no completion line.
#[rstest]
fn a_failed_retag_writes_no_metrics(
    #[values(false, true)] existing: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let path = |name: &str| dir.path().join(name);
    let (input, metrics) = (mixed_input(dir.path(), 20_000), path("metrics.txt"));
    let stderr = assert_failed_run_reports_nothing(
        &[
            "retag",
            "-i",
            utf8_path(&input),
            "-o",
            "/dev/stdout",
            "--metrics",
            utf8_path(&metrics),
            "RX::copy::BX",
            "--compression-level",
            "0",
            "--threads",
            threads,
        ],
        std::slice::from_ref(&metrics),
        existing,
    );
    assert!(logged_count(&stderr, "Records processed: ") > 0, "{stderr}");
}

/// A successful run logs its completion lines without `--metrics` too.
#[test]
fn a_successful_retag_logs_completion_without_metrics() {
    let dir = TempDir::new().unwrap();
    let (input, output) = (mixed_input(dir.path(), 40), dir.path().join("out.bam"));
    let stderr = run_and_capture_logs("retag", &input, &output, &["RX::copy::BX"]);
    assert!(stderr.contains("Rewriting tags completed: 40 "), "{stderr}");
}

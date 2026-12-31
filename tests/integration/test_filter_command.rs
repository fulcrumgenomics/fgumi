//! End-to-end tests for the filter command.
//!
//! These tests invoke `Filter::execute()` in-process and validate:
//! 1. Basic consensus read filtering
//! 2. Rejected reads output
//! 3. Statistics output

use clap::Parser;
use fgumi_lib::commands::command::Command;
use fgumi_lib::commands::filter::Filter;
use fgumi_lib::sam::SamTag;
use fgumi_metrics::filter_stats::FilterStatsMetrics;
use fgumi_metrics::writer::read_metrics_auto;
use fgumi_raw_bam::{RawRecord, SamBuilder as RawSamBuilder, flags};
use noodles::bam;
use noodles::sam::alignment::io::Write as AlignmentWrite;
use rstest::rstest;
use std::fs;
use std::path::Path;
use tempfile::TempDir;

use crate::helpers::bam_generator::{
    create_coordinate_sorted_header, create_minimal_header, create_test_reference,
};

/// Convert a raw BAM record to a `RecordBuf` using the given header.
///
/// Used to bridge the raw-byte builder API with the noodles BAM writer for test
/// file creation. Mapped records reference the header's sequence dictionary by
/// index, so callers must pass the same header they use to write the BAM.
fn to_record_buf(
    raw: &RawRecord,
    header: &noodles::sam::Header,
) -> noodles::sam::alignment::RecordBuf {
    fgumi_raw_bam::raw_record_to_record_buf(raw, header)
        .expect("raw_record_to_record_buf should succeed in test")
}

/// Create a consensus BAM with the given header and consensus-tagged records.
fn create_consensus_bam_with_header(
    path: &Path,
    header: &noodles::sam::Header,
    records: Vec<RawRecord>,
) {
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(header).expect("Failed to write header");

    for record in records {
        writer
            .write_alignment_record(header, &to_record_buf(&record, header))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// Create a consensus BAM with a query-grouped (template-coordinate) header.
fn create_consensus_bam(path: &Path, records: Vec<RawRecord>) {
    let header = create_minimal_header("chr1", 10000);
    create_consensus_bam_with_header(path, &header, records);
}

/// Create a consensus **SAM** (text) file with the same minimal header as
/// [`create_consensus_bam`]. A SAM source routes the filter chain through the
/// owned `DecodedRecordBatch` path rather than the BAM decode-free `RecordBatch`
/// fast path, so this backs the decoded/raw parity test.
fn create_consensus_sam(path: &Path, records: Vec<RawRecord>) {
    let header = create_minimal_header("chr1", 10000);
    let file = fs::File::create(path).expect("Failed to create SAM file");
    let mut writer = noodles::sam::io::Writer::new(file);
    writer.write_header(&header).expect("Failed to write SAM header");
    for record in records {
        writer
            .write_alignment_record(&header, &to_record_buf(&record, &header))
            .expect("Failed to write SAM record");
    }
}

/// Two mapped-consensus records with CD/CE per-base tags that pass `filter`
/// (`cons1` depth 10, `cons2` depth 5). Shared by the query-grouped writer and
/// the coordinate-sorted guard test.
fn filter_consensus_records() -> Vec<RawRecord> {
    let r1 = {
        let mut b = RawSamBuilder::new();
        b.read_name(b"cons1")
            .ref_id(0)
            .pos(99)
            .mapq(60)
            .cigar_ops(&[8 << 4]) // 8M
            .sequence(b"ACGTACGT")
            .qualities(&[35; 8]);
        b.add_int_tag(SamTag::CD, 10).add_float_tag(SamTag::CE, 0.0_f32);
        b.add_array_u16(SamTag::CD_BASES, &[10; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        b.build()
    };
    let r2 = {
        let mut b = RawSamBuilder::new();
        b.read_name(b"cons2")
            .ref_id(0)
            .pos(199)
            .mapq(60)
            .cigar_ops(&[8 << 4]) // 8M
            .sequence(b"ACGTACGT")
            .qualities(&[35; 8]);
        b.add_int_tag(SamTag::CD, 5).add_float_tag(SamTag::CE, 0.0_f32);
        b.add_array_u16(SamTag::CD_BASES, &[5; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        b.build()
    };
    vec![r1, r2]
}

/// Write a small mapped-consensus BAM (two reads with CD/CE per-base tags that
/// pass `filter`). Shared by `test_filter_command` and the stdin parity test.
pub(crate) fn write_filter_consensus_bam(path: &Path) {
    create_consensus_bam(path, filter_consensus_records());
}

/// Write the same passing consensus reads, but with a header carrying only `@SQ`
/// (no `@HD` line) -- mirrors the header-less inputs `filter` must normalize.
fn write_headerless_consensus_bam(path: &Path) {
    use noodles::sam::header::record::value::Map;
    use noodles::sam::header::record::value::map::ReferenceSequence;

    let header = noodles::sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(
                std::num::NonZero::new(10000).expect("non-zero reference length"),
            ),
        )
        .build();
    assert!(header.header().is_none(), "precondition: input must lack @HD");

    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create BAM file"));
    writer.write_header(&header).expect("Failed to write header");
    for record in filter_consensus_records() {
        writer
            .write_alignment_record(&header, &to_record_buf(&record, &header))
            .expect("Failed to write record");
    }
    writer.try_finish().expect("Failed to finish BAM");
}

/// Test basic filter command with passing reads.
#[test]
fn test_filter_command_basic() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    write_filter_consensus_bam(&input_bam);

    let cmd = Filter::try_parse_from([
        "filter",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--ref",
        ref_path.to_str().unwrap(),
        "--min-reads",
        "1",
        "--max-no-call-fraction",
        "1.0",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse filter args");
    cmd.execute("fgumi filter").expect("Filter command failed");
    assert!(output_bam.exists(), "Output BAM not created");

    // Verify output has records (reads may have masked bases but should still be present)
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let _header = reader.read_header().unwrap();
    let count = reader.records().count();
    assert_eq!(count, 2, "Both reads should be present in output");
}

/// FILT3-02: filter must reject coordinate-sorted (non-query-grouped) input,
/// matching fgbio's `Bams.requireQueryGrouped`. On coordinate-sorted input a
/// template's mates scatter, every read degrades to its own "template", and the
/// both-primaries-pass logic silently corrupts the result — so we hard-fail.
#[test]
fn test_filter_rejects_coordinate_sorted_input() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    // Same consensus records as write_filter_consensus_bam, but a coordinate header.
    let header = create_coordinate_sorted_header("chr1", 10000);
    create_consensus_bam_with_header(&input_bam, &header, filter_consensus_records());

    let cmd = Filter::try_parse_from([
        "filter",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--ref",
        ref_path.to_str().unwrap(),
        "--min-reads",
        "1",
        "--max-no-call-fraction",
        "1.0",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse filter args");

    let err = cmd.execute("fgumi filter").expect_err("must reject coordinate-sorted input");
    let msg = err.to_string();
    assert!(msg.contains("queryname sorted or query grouped"), "unexpected error message: {msg}");
}

/// FILT3-02: filter must reject header-less input. A header-less BAM synthesizes
/// `@HD VN:1.6 SO:unsorted` (via `ensure_hd_record`), which is neither queryname
/// sorted nor query grouped, so `require_query_grouped` rejects it — matching
/// fgbio's `Bams.requireQueryGrouped`. The `@HD` synthesis itself is still exercised
/// end-to-end by `correct`/`review` (which have no query-grouped guard).
#[test]
fn test_filter_rejects_headerless_input() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    write_headerless_consensus_bam(&input_bam);

    let cmd = Filter::try_parse_from([
        "filter",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--ref",
        ref_path.to_str().unwrap(),
        "--min-reads",
        "1",
        "--max-no-call-fraction",
        "1.0",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse filter args");

    let err = cmd.execute("fgumi filter").expect_err("must reject header-less input");
    let msg = err.to_string();
    assert!(msg.contains("queryname sorted or query grouped"), "unexpected error message: {msg}");
}

/// Test filter command with a read that fails due to low depth.
///
/// The read's consensus depth (cD tag) is below --min-reads, so the read-level check
/// rejects it before any base is masked.
#[test]
fn test_filter_command_rejects_low_depth() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let rejects_bam = temp_dir.path().join("rejects.bam");
    let ref_path = create_test_reference(temp_dir.path());

    // Good read: per-base depth 10 (all above min-reads=3), no bases masked
    let good = {
        let mut b = RawSamBuilder::new();
        b.read_name(b"good")
            .ref_id(0)
            .pos(99)
            .mapq(60)
            .cigar_ops(&[8 << 4]) // 8M
            .sequence(b"ACGTACGT")
            .qualities(&[35; 8]);
        b.add_int_tag(SamTag::CD, 10).add_float_tag(SamTag::CE, 0.0_f32);
        b.add_array_u16(SamTag::CD_BASES, &[10; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        b.build()
    };

    // Low-depth read: depth 1 (below min-reads=3), rejected before masking
    let low_depth = {
        let mut b = RawSamBuilder::new();
        b.read_name(b"low_depth")
            .ref_id(0)
            .pos(199)
            .mapq(60)
            .cigar_ops(&[8 << 4]) // 8M
            .sequence(b"ACGTACGT")
            .qualities(&[35; 8]);
        b.add_int_tag(SamTag::CD, 1).add_float_tag(SamTag::CE, 0.0_f32);
        b.add_array_u16(SamTag::CD_BASES, &[1; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        b.build()
    };

    create_consensus_bam(&input_bam, vec![good, low_depth]);

    let cmd = Filter::try_parse_from([
        "filter",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--ref",
        ref_path.to_str().unwrap(),
        "--min-reads",
        "3",
        "--rejects",
        rejects_bam.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse filter args");
    cmd.execute("fgumi filter").expect("Filter command with rejects failed");
    assert!(output_bam.exists(), "Output BAM not created");
    assert!(rejects_bam.exists(), "Rejects BAM not created");

    // Verify the good read passed and the low-depth read was rejected
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let _header = reader.read_header().unwrap();
    let output_count = reader.records().count();
    assert_eq!(output_count, 1, "Only the good read should pass filtering");

    assert_rejects_are_input_records(&input_bam, &rejects_bam, "low_depth");
}

/// Asserts `rejects` holds exactly the record of `input` named `name`, as it was read: the read
/// fails the read-level check, so it is rejected before any base is masked (it was written as
/// `NNNNNNNN` when masking came first).
fn assert_rejects_are_input_records(input: &Path, rejects: &Path, name: &str) {
    let (_, input_records) = crate::helpers::read_bam_output(input);
    let (_, rejected) = crate::helpers::read_bam_output(rejects);
    let expected: Vec<_> =
        input_records.into_iter().filter(|r| r.name().is_some_and(|n| *n == *name)).collect();
    assert_eq!(expected.len(), 1, "input must hold one {name} record");
    assert_eq!(rejected, expected, "--rejects must hold {name} exactly as it was read");
}

/// Test filter command with statistics output.
#[test]
fn test_filter_command_with_stats() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let stats_path = temp_dir.path().join("stats.txt");
    let ref_path = create_test_reference(temp_dir.path());

    let record = {
        let mut b = RawSamBuilder::new();
        b.read_name(b"cons1")
            .ref_id(0)
            .pos(99)
            .mapq(60)
            .cigar_ops(&[8 << 4]) // 8M
            .sequence(b"ACGTACGT")
            .qualities(&[35; 8]);
        b.add_int_tag(SamTag::CD, 10)
            .add_int_tag(SamTag::CM, 8)
            .add_float_tag(SamTag::CE, 0.005_f32);
        b.build()
    };

    create_consensus_bam(&input_bam, vec![record]);

    let cmd = Filter::try_parse_from([
        "filter",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--ref",
        ref_path.to_str().unwrap(),
        "--min-reads",
        "1",
        "--stats",
        stats_path.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse filter args");
    cmd.execute("fgumi filter").expect("Filter command with stats failed");
    assert!(stats_path.exists(), "Stats file not created");
    let content = fs::read_to_string(&stats_path).expect("Failed to read stats file");
    assert!(!content.trim().is_empty(), "Stats file should not be empty");
    assert!(content.contains("total_reads"), "Stats should contain total_reads");
}

/// Test filter command without --ref on unmapped consensus reads.
///
/// When all reads are unmapped (e.g. pre-alignment consensus pipeline), the reference
/// is never consulted for tag regeneration, so --ref should be optional.
#[test]
fn test_filter_command_no_ref_unmapped_reads() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    // Create unmapped consensus reads with good per-base tags
    let r1 = {
        let mut b = RawSamBuilder::new();
        b.read_name(b"cons1").flags(flags::UNMAPPED).sequence(b"ACGTACGT").qualities(&[35; 8]);
        b.add_int_tag(SamTag::CD, 10).add_float_tag(SamTag::CE, 0.0_f32);
        b.add_array_u16(SamTag::CD_BASES, &[10; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        b.build()
    };

    let r2 = {
        let mut b = RawSamBuilder::new();
        b.read_name(b"cons2").flags(flags::UNMAPPED).sequence(b"ACGTACGT").qualities(&[35; 8]);
        b.add_int_tag(SamTag::CD, 5).add_float_tag(SamTag::CE, 0.0_f32);
        b.add_array_u16(SamTag::CD_BASES, &[5; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        b.build()
    };

    create_consensus_bam(&input_bam, vec![r1, r2]);

    // Run filter WITHOUT --ref
    let cmd = Filter::try_parse_from([
        "filter",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--min-reads",
        "1",
        "--max-no-call-fraction",
        "1.0",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse filter args");
    cmd.execute("fgumi filter").expect("Filter command without --ref failed");
    assert!(output_bam.exists(), "Output BAM not created");

    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let _header = reader.read_header().unwrap();
    let count = reader.records().count();
    assert_eq!(count, 2, "Both unmapped reads should pass filtering without --ref");
}

/// Test filter command without --ref, with --rejects output for unmapped reads.
///
/// One good unmapped read and one low-depth unmapped read. The good read should
/// pass and the low-depth read should be rejected.
#[test]
fn test_filter_command_no_ref_with_rejects() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let rejects_bam = temp_dir.path().join("rejects.bam");

    // Good unmapped read: per-base depth 10 (above min-reads=3)
    let good = {
        let mut b = RawSamBuilder::new();
        b.read_name(b"good").flags(flags::UNMAPPED).sequence(b"ACGTACGT").qualities(&[35; 8]);
        b.add_int_tag(SamTag::CD, 10).add_float_tag(SamTag::CE, 0.0_f32);
        b.add_array_u16(SamTag::CD_BASES, &[10; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        b.build()
    };

    // Low-depth unmapped read: depth 1 (below min-reads=3), rejected before masking
    let low_depth = {
        let mut b = RawSamBuilder::new();
        b.read_name(b"low_depth").flags(flags::UNMAPPED).sequence(b"ACGTACGT").qualities(&[35; 8]);
        b.add_int_tag(SamTag::CD, 1).add_float_tag(SamTag::CE, 0.0_f32);
        b.add_array_u16(SamTag::CD_BASES, &[1; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        b.build()
    };

    create_consensus_bam(&input_bam, vec![good, low_depth]);

    // Run filter WITHOUT --ref, with --rejects
    let cmd = Filter::try_parse_from([
        "filter",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--min-reads",
        "3",
        "--rejects",
        rejects_bam.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse filter args");
    cmd.execute("fgumi filter").expect("Filter command without --ref with rejects failed");
    assert!(output_bam.exists(), "Output BAM not created");
    assert!(rejects_bam.exists(), "Rejects BAM not created");

    // Verify the good read passed
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let _header = reader.read_header().unwrap();
    let output_count = reader.records().count();
    assert_eq!(output_count, 1, "Only the good read should pass filtering");

    // Verify the low-depth read was rejected
    assert_rejects_are_input_records(&input_bam, &rejects_bam, "low_depth");
}

/// Test that filter command without --ref fails when given mapped reads.
///
/// Mapped reads require the reference for NM/UQ/MD tag regeneration after base masking.
/// The command should fail with a clear error rather than emit stale tags.
#[test]
fn test_filter_command_no_ref_mapped_reads_fails() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");

    // Create a mapped consensus read (has ref_id, alignment_start, cigar)
    let mapped = {
        let mut b = RawSamBuilder::new();
        b.read_name(b"mapped_read")
            .ref_id(0)
            .pos(99)
            .mapq(60)
            .cigar_ops(&[8 << 4]) // 8M
            .sequence(b"ACGTACGT")
            .qualities(&[35; 8]);
        b.add_int_tag(SamTag::CD, 10).add_float_tag(SamTag::CE, 0.0_f32);
        b.add_array_u16(SamTag::CD_BASES, &[10; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        b.build()
    };

    create_consensus_bam(&input_bam, vec![mapped]);

    // Run filter WITHOUT --ref on mapped reads — should fail
    let cmd = Filter::try_parse_from([
        "filter",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--min-reads",
        "1",
        "--max-no-call-fraction",
        "1.0",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse filter args");
    let result = cmd.execute("fgumi filter");
    assert!(result.is_err(), "Filter command should fail for mapped reads without --ref");
    let err_msg = format!("{:#}", result.unwrap_err());
    assert!(
        err_msg.contains("--ref is required"),
        "Error should mention --ref requirement, got: {err_msg}"
    );
}

/// A template whose R1 fails a read-level check (`--min-reads 3`, R1 depth 1) and whose R2 has
/// bases but no base qualities (`QUAL` `*`): `--filter-by-template` stops evaluating at R1, but
/// R2 must still fail the run with the error naming it rather than be written to `--rejects`
/// with the rejected template. Covers the standalone command (single worker and `--threads`) and
/// the `runall` filter stage, which share the template filter.
#[rstest]
#[case::filter(&["filter"])]
#[case::filter_threads(&["filter", "--threads", "4"])]
#[case::runall(&["runall", "--start-from", "filter", "--stop-after", "filter"])]
fn test_filter_template_errors_on_missing_base_qualities_after_failed_read(
    #[case] command: &[&str],
) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let rejects_bam = temp_dir.path().join("rejects.bam");

    // Unmapped, so no `--ref` is needed (`runall` takes `--ref` only with `--methylation-mode`).
    // An empty quality slice makes the builder write `0xFF` for every base (`QUAL` `*`).
    let member = |flag: u16, depth: i32, quals: &[u8]| {
        let per_base = u16::try_from(depth).unwrap();
        let mut b = RawSamBuilder::new();
        b.read_name(b"t").flags(flag | flags::UNMAPPED).sequence(b"ACGTACGT").qualities(quals);
        b.add_int_tag(SamTag::CD, depth).add_float_tag(SamTag::CE, 0.0_f32);
        b.add_array_u16(SamTag::CD_BASES, &[per_base; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        b.build()
    };
    let r1 = member(flags::PAIRED | flags::FIRST_SEGMENT, 1, &[35; 8]);
    let r2 = member(flags::PAIRED | flags::LAST_SEGMENT, 10, &[]);
    create_consensus_bam(&input_bam, vec![r1, r2]);

    let is_runall = command[0] == "runall";
    let opt =
        |name: &str| if is_runall { format!("--filter::{name}") } else { format!("--{name}") };
    let mut args: Vec<String> = command.iter().map(|a| (*a).to_string()).collect();
    args.extend([
        "--input".to_string(),
        input_bam.to_str().unwrap().to_string(),
        "--output".to_string(),
        output_bam.to_str().unwrap().to_string(),
        opt("min-reads"),
        "3".to_string(),
        opt("filter-by-template"),
        "true".to_string(),
        opt("rejects"),
        rejects_bam.to_str().unwrap().to_string(),
    ]);
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(&args)
        .output()
        .expect("failed to spawn fgumi");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "{args:?} must fail; stderr={stderr}");
    assert!(
        stderr.contains(
            "record 't' has bases but no base qualities (QUAL '*'); filter requires base \
             qualities, so the run is stopped and the record is not written to the output or \
             the rejects. Ensure the input carries base qualities (consensus reads from fgumi \
             always do)."
        ),
        "unexpected stderr: {stderr}"
    );
}

/// On stdin `filter` finds out what its input is from the bytes. A BAM that was compressed again
/// with gzip keeps its BGZF blocks inside the gzip member, so one without the BGZF EOF marker
/// fails, named `stdin`. SAM, and BAM bytes that gzip holds without BGZF framing, have no marker
/// to miss. Plain BAM, from a file and on stdin, is the `missing_eof_marker` axis of
/// `test_input_source_matrix`.
#[rstest]
#[case::sam("input.sam", false)]
#[case::gzipped_unframed_bam("gzip_unframed.bam", false)]
#[case::gzipped_bam("gzip_bgzf.bam", false)]
#[case::gzipped_bam_without_marker("gzip_bgzf_no_marker.bam", true)]
fn test_filter_fails_when_the_bgzf_eof_marker_is_missing(
    #[case] input_name: &str,
    #[case] fails: bool,
) {
    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::alignment::record::data::field::Tag;

    let gzip = |bytes: &[u8]| {
        let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        std::io::Write::write_all(&mut gzip, bytes).unwrap();
        gzip.finish().unwrap()
    };
    let temp_dir = TempDir::new().unwrap();
    let ref_path = create_test_reference(temp_dir.path());
    let bam_path = temp_dir.path().join("input.bam");
    write_filter_consensus_bam(&bam_path);
    create_consensus_sam(&temp_dir.path().join("input.sam"), filter_consensus_records());
    let no_marker_path = temp_dir.path().join("no_marker.bam");
    crate::helpers::write_without_bgzf_eof(&bam_path, &no_marker_path);
    let bam_bytes = fs::read(&bam_path).unwrap();
    let mut unframed = Vec::new();
    std::io::copy(&mut noodles::bgzf::io::Reader::new(&bam_bytes[..]), &mut unframed).unwrap();
    fs::write(temp_dir.path().join("gzip_unframed.bam"), gzip(&unframed)).unwrap();
    fs::write(temp_dir.path().join("gzip_bgzf.bam"), gzip(&bam_bytes)).unwrap();
    let no_marker = gzip(&fs::read(&no_marker_path).unwrap());
    fs::write(temp_dir.path().join("gzip_bgzf_no_marker.bam"), no_marker).unwrap();

    let input = temp_dir.path().join(input_name);
    let output_bam = temp_dir.path().join("output.bam");
    let mut command = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"));
    command.arg("filter").arg("--input").arg("-");
    command.arg("--output").arg(&output_bam).arg("--ref").arg(&ref_path);
    command.args(["--min-reads", "1", "--max-no-call-fraction", "1.0"]);
    command.stdin(fs::File::open(&input).unwrap());
    let output = command.output().expect("failed to spawn fgumi");

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert_eq!(output.status.success(), !fails, "{stderr}");
    crate::helpers::assert_missing_eof_marker_error(
        &stderr,
        fails.then_some("stdin").as_slice(),
        input_name,
    );
    if fails {
        crate::helpers::check_no_finished_output(&output_bam).expect("no finished output");
        return;
    }
    // Nothing is masked here, so each record comes out as it went in, in order, apart from the
    // alignment tags `filter` regenerates from `--ref`. Compared as SAM text because SAM input
    // does not keep the BAM integer width of a tag.
    let (header, expected) = crate::helpers::read_bam_output(&bam_path);
    let (_, mut records) = crate::helpers::read_bam_output(&output_bam);
    for record in &mut records {
        for tag in [SamTag::NM, SamTag::UQ, SamTag::MD].map(Tag::from) {
            assert!(record.data_mut().remove(&tag).is_some(), "{tag:?} not regenerated");
        }
    }
    let to_sam = |records: &[RecordBuf]| {
        let mut writer = noodles::sam::io::Writer::new(Vec::new());
        for record in records {
            writer.write_alignment_record(&header, record).expect("write SAM record");
        }
        String::from_utf8(writer.into_inner()).expect("SAM is UTF-8")
    };
    assert_eq!(to_sam(&records), to_sam(&expected));
}

//////////////////////////////////////////////////////////////////////////////
// Worker-count-independence tests: filter always runs on the declarative chain
// builder (the legacy single-threaded path is retired), so a no-`--threads` run
// (the chain at a single worker) must produce output identical to a `--threads N`
// run. Byte-parity against the pre-removal binary lives in
// `test_filter_cutover_parity.rs`.
//////////////////////////////////////////////////////////////////////////////

/// Run `filter` on `input` writing `output`, with `extra` args appended
/// (e.g. `--threads`, `--rejects`, `--stats`, `--filter-by-template`). Always
/// passes `--ref` (mapped fixtures need it for tag regeneration) and
/// `--min-reads 3`, so a low-depth read is rejected by the read-level check
/// (before any masking). Asserts the run succeeds.
fn filter_run(input: &Path, output: &Path, ref_path: &Path, extra: &[&str]) {
    let mut args = vec![
        "filter",
        "--input",
        input.to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
        "--ref",
        ref_path.to_str().unwrap(),
        "--min-reads",
        "3",
        "--compression-level",
        "1",
    ];
    args.extend_from_slice(extra);
    Filter::try_parse_from(args)
        .expect("failed to parse filter args")
        .execute("fgumi filter")
        .unwrap_or_else(|e| panic!("filter run failed: {e:#}"));
}

/// Read a BAM's records back as decoded `RecordBuf`s, for record-for-record
/// comparison (order-sensitive, catches drops/dupes/reorders that a bare count
/// would miss).
/// Assert two filter outputs (a single-worker run and a multi-threaded chain
/// run) are equivalent at the SAM level: identical records AND identical
/// normalized headers. Comparing records alone would miss a chain regression
/// that dropped or changed a header record (`@HD`/`@SQ`/`@RG`/`@CO`);
/// `read_bam_output` normalizes the `@PG` `CL` field that legitimately differs
/// by `--threads` so that comparison does not false-positive. `ctx` labels the
/// stream (e.g. `"kept"`, `"rejects"`) in the failure messages.
fn assert_outputs_match(single_worker: &Path, chain: &Path, ctx: &str) {
    let (single_worker_header, expected) = crate::helpers::read_bam_output(single_worker);
    let (chain_header, actual) = crate::helpers::read_bam_output(chain);
    // Non-vacuous: an empty expected stream would make `actual == expected`
    // pass on two equally-broken (empty) outputs.
    assert!(!expected.is_empty(), "single-worker {ctx} output must be non-empty");
    assert_eq!(actual, expected, "{ctx} output must match record-for-record");
    // Guard against a vacuous header comparison: if a regression dropped `@HD`
    // on both paths, header equality could still hold on two broken headers.
    assert!(single_worker_header.header().is_some(), "single-worker {ctx} output must declare @HD");
    assert_eq!(
        chain_header, single_worker_header,
        "{ctx} output header must match the single-worker run (complete normalized header)"
    );
}

/// Build `n` two-mate templates (R1/R2 sharing a read name, both mapped
/// primaries). Even-indexed templates have both mates at passing depth
/// (`cD 10 >= --min-reads 3`); odd-indexed templates have a passing R1 but a
/// failing (`cD 1 < --min-reads 3`, rejected unmasked) R2. This is what makes
/// both filter step factories do genuinely non-trivial, non-vacuous work:
/// - filter-by-template mode drops the *whole* odd template (fgbio's
///   "all primaries must pass" rule), so both mates of an odd template are
///   rejected even though R1 alone would have passed;
/// - single-read mode keeps every R1 and drops only the failing R2s.
fn build_mixed_depth_templates(n: usize) -> Vec<RawRecord> {
    let mut records = Vec::with_capacity(n * 2);
    for i in 0..i32::try_from(n).expect("n fits in i32") {
        let name = format!("t{i}");
        let pos = 100 + i * 20;
        let r2_depth: u16 = if i % 2 == 0 { 10 } else { 1 };

        let mut r1 = RawSamBuilder::new();
        r1.read_name(name.as_bytes())
            .flags(flags::PAIRED | flags::FIRST_SEGMENT)
            .ref_id(0)
            .pos(pos)
            .mapq(60)
            .cigar_ops(&[8 << 4]) // 8M
            .sequence(b"ACGTACGT")
            .qualities(&[35; 8]);
        r1.add_int_tag(SamTag::CD, 10).add_float_tag(SamTag::CE, 0.0_f32);
        r1.add_array_u16(SamTag::CD_BASES, &[10; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        records.push(r1.build());

        let mut r2 = RawSamBuilder::new();
        r2.read_name(name.as_bytes())
            .flags(flags::PAIRED | flags::LAST_SEGMENT)
            .ref_id(0)
            .pos(pos + 8)
            .mapq(60)
            .cigar_ops(&[8 << 4]) // 8M
            .sequence(b"ACGTACGT")
            .qualities(&[35; 8]);
        r2.add_int_tag(SamTag::CD, i32::from(r2_depth)).add_float_tag(SamTag::CE, 0.0_f32);
        r2.add_array_u16(SamTag::CD_BASES, &[r2_depth; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        records.push(r2.build());
    }
    records
}

/// A `--threads N` run produces output identical to a no-`--threads` run (the
/// chain at a single worker), for both `--threads 1` (the minimal chain engine)
/// and `--threads 4` (genuinely parallel), and for both `filter-by-template`
/// step factories (template mode groups via `GroupByQueryname` before
/// filtering; single-read mode filters each record independently -- distinct
/// step factories in `chains/commands/filter.rs`). `build_mixed_depth_templates`
/// guarantees a non-vacuous mix of passing and rejected reads in every case.
#[rstest]
#[case::threads1_template(1, true)]
#[case::threads4_template(4, true)]
#[case::threads1_single_read(1, false)]
#[case::threads4_single_read(4, false)]
fn test_filter_chain_matches_single_threaded(
    #[case] threads: usize,
    #[case] filter_by_template: bool,
) {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let ref_path = create_test_reference(temp_dir.path());
    create_consensus_bam(&input_bam, build_mixed_depth_templates(8));

    let template_flag = if filter_by_template { "true" } else { "false" };
    let threads_str = threads.to_string();

    let single_worker_out = temp_dir.path().join("single_worker.bam");
    filter_run(&input_bam, &single_worker_out, &ref_path, &["--filter-by-template", template_flag]);

    let chain_out = temp_dir.path().join("chain.bam");
    filter_run(
        &input_bam,
        &chain_out,
        &ref_path,
        &["--filter-by-template", template_flag, "--threads", &threads_str],
    );

    // Compare the COMPLETE normalized header (not just `@HD`): `read_bam_output`
    // normalizes the `@PG` command-line field that legitimately differs by
    // `--threads`, so a chain regression that changed `@RG`/`@SQ`/`@CO` or any
    // other header record — not only sort order — is caught too.
    let (single_worker_header, expected) = crate::helpers::read_bam_output(&single_worker_out);
    let (chain_header, actual) = crate::helpers::read_bam_output(&chain_out);
    // Non-vacuous: filtering must actually drop records, or a pass-through
    // regression on BOTH paths would satisfy `actual == expected` silently.
    // `build_mixed_depth_templates(8)` = 16 records; template mode drops the 4
    // odd templates whole (keeps 8), single-read mode drops only the 4 failing
    // R2s (keeps 12).
    let expected_kept = if filter_by_template { 8 } else { 12 };
    assert_eq!(
        expected.len(),
        expected_kept,
        "single-worker run must keep exactly {expected_kept} of 16 records \
         (filter_by_template={filter_by_template})"
    );
    assert_eq!(
        actual, expected,
        "chain (threads={threads}, filter_by_template={filter_by_template}) output must match \
         the single-worker chain record-for-record"
    );
    // Guard against a vacuous header comparison: if a regression dropped `@HD` on
    // both paths, the header equality could still pass on two equally-broken
    // headers, so assert the single-worker run actually declares `@HD` first.
    assert!(single_worker_header.header().is_some(), "single-worker output must declare @HD");
    assert_eq!(
        chain_header, single_worker_header,
        "chain (threads={threads}, filter_by_template={filter_by_template}) output header must \
         match the single-worker chain (complete normalized header, not just @HD)"
    );
}

/// Header carrying two `@RG` lines with distinct `LB` values, for
/// `test_filter_chain_matches_single_threaded_with_rg_and_cb_variation`. The
/// `source_group_key_config` perf fix routes the chain filter's first stage to a
/// `name_hash_only` `GroupKeyConfig`, which never resolves a per-record library
/// index or walks the CIGAR for position during decode. This fixture varies the
/// `@RG`/`LB` (library index) and position fields precisely so a regression that
/// made those fields load-bearing for filtering — despite the skip — would change
/// the output and be caught. The per-template `CB` tag is incidental fixture
/// realism, not a discriminating input.
fn create_consensus_header_with_read_groups(
    ref_name: &str,
    ref_len: usize,
) -> noodles::sam::Header {
    use bstr::BString;
    use noodles::sam::header::record::value::Map;
    use noodles::sam::header::record::value::map::Map as HeaderRecordMap;
    use noodles::sam::header::record::value::map::header::tag::Tag as HeaderTag;
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    use noodles::sam::header::record::value::map::{
        Header as HeaderRecord, ReadGroup, ReferenceSequence,
    };
    use std::num::NonZeroUsize;

    let mut header_builder = HeaderRecordMap::<HeaderRecord>::builder();
    for &(tag_bytes, value) in
        &[(*b"SO", "unsorted"), (*b"GO", "query"), (*b"SS", "template-coordinate")]
    {
        let HeaderTag::Other(tag) = HeaderTag::from(tag_bytes) else { unreachable!() };
        header_builder = header_builder.insert(tag, value);
    }
    let header_map = header_builder.build().expect("valid header map");

    let reference_sequence = Map::<ReferenceSequence>::new(
        NonZeroUsize::new(ref_len).expect("reference length must be non-zero"),
    );

    let rg_a = Map::<ReadGroup>::builder()
        .insert(rg_tag::LIBRARY, String::from("libA"))
        .build()
        .expect("building read group RG1 should succeed");
    let rg_b = Map::<ReadGroup>::builder()
        .insert(rg_tag::LIBRARY, String::from("libB"))
        .build()
        .expect("building read group RG2 should succeed");

    noodles::sam::Header::builder()
        .set_header(header_map)
        .add_reference_sequence(BString::from(ref_name), reference_sequence)
        .add_read_group(BString::from("RG1"), rg_a)
        .add_read_group(BString::from("RG2"), rg_b)
        .build()
}

/// Like [`build_mixed_depth_templates`], but each mate additionally carries an
/// `RG` tag (alternating `RG1`/`RG2`, so both `@RG` lines in
/// [`create_consensus_header_with_read_groups`] are exercised) and a `CB` tag
/// that varies per template (`CB{i}`). Same mixed pass/fail depth pattern, so
/// filtering still does non-trivial work.
fn build_mixed_depth_templates_with_rg_and_cb(n: usize) -> Vec<RawRecord> {
    let mut records = Vec::with_capacity(n * 2);
    for i in 0..i32::try_from(n).expect("n fits in i32") {
        let name = format!("t{i}");
        let pos = 100 + i * 20;
        let r2_depth: u16 = if i % 2 == 0 { 10 } else { 1 };
        let rg_id: &[u8] = if i % 2 == 0 { b"RG1" } else { b"RG2" };
        let cb = format!("CB{i}");

        let mut r1 = RawSamBuilder::new();
        r1.read_name(name.as_bytes())
            .flags(flags::PAIRED | flags::FIRST_SEGMENT)
            .ref_id(0)
            .pos(pos)
            .mapq(60)
            .cigar_ops(&[8 << 4]) // 8M
            .sequence(b"ACGTACGT")
            .qualities(&[35; 8]);
        r1.add_int_tag(SamTag::CD, 10).add_float_tag(SamTag::CE, 0.0_f32);
        r1.add_array_u16(SamTag::CD_BASES, &[10; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        r1.add_string_tag(SamTag::RG, rg_id).add_string_tag(SamTag::CB, cb.as_bytes());
        records.push(r1.build());

        let mut r2 = RawSamBuilder::new();
        r2.read_name(name.as_bytes())
            .flags(flags::PAIRED | flags::LAST_SEGMENT)
            .ref_id(0)
            .pos(pos + 8)
            .mapq(60)
            .cigar_ops(&[8 << 4]) // 8M
            .sequence(b"ACGTACGT")
            .qualities(&[35; 8]);
        r2.add_int_tag(SamTag::CD, i32::from(r2_depth)).add_float_tag(SamTag::CE, 0.0_f32);
        r2.add_array_u16(SamTag::CD_BASES, &[r2_depth; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
        r2.add_string_tag(SamTag::RG, rg_id).add_string_tag(SamTag::CB, cb.as_bytes());
        records.push(r2.build());
    }
    records
}

/// A `--threads 4` run matches the single-worker run record-for-record when the
/// input carries per-template `@RG`/`LB` and position variation (both runs take
/// the chain post-cutover, so this is a worker-count-invariance check, not a
/// chain-vs-legacy one). `test_filter_chain_matches_single_threaded` already
/// covers the `threads`/`filter_by_template` matrix on RG-free, single-position
/// records; this test's unique contribution is holding that invariance with the
/// RG/position fields present in the input.
///
/// It does NOT by itself guard `source_group_key_config`'s `name_hash_only` skip
/// (the perf routing that stops computing library index/position during decode
/// for `Stage::Filter`): post-cutover both runs here take that same skip, so a bug
/// in it would change both sides equally. That invariant is pinned directly at the
/// decode consumer by
/// `decode::tests::name_hash_only_matches_full_key_grouping_when_rg_and_position_vary`.
/// The per-template `CB` tag below is incidental fixture realism; the decode config
/// never extracts `CB`.
#[test]
fn test_filter_chain_matches_single_threaded_with_rg_and_cb_variation() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let ref_path = create_test_reference(temp_dir.path());
    let header = create_consensus_header_with_read_groups("chr1", 10000);
    create_consensus_bam_with_header(
        &input_bam,
        &header,
        build_mixed_depth_templates_with_rg_and_cb(8),
    );

    let single_worker_out = temp_dir.path().join("single_worker.bam");
    filter_run(&input_bam, &single_worker_out, &ref_path, &["--filter-by-template", "true"]);

    let chain_out = temp_dir.path().join("chain.bam");
    filter_run(
        &input_bam,
        &chain_out,
        &ref_path,
        &["--filter-by-template", "true", "--threads", "4"],
    );

    let (single_worker_header, expected) = crate::helpers::read_bam_output(&single_worker_out);
    let (chain_header, actual) = crate::helpers::read_bam_output(&chain_out);
    // Non-vacuous: filter-by-template drops the 4 odd templates whole (keeps 8
    // of 16), same as the RG/CB-free matrix test.
    assert_eq!(
        expected.len(),
        8,
        "single-worker run must keep exactly 8 of 16 records with RG/CB variation present"
    );
    assert_eq!(
        actual, expected,
        "chain output must match the single-worker chain record-for-record with RG/CB variation \
         present, proving source_group_key_config's name_hash_only skip for Stage::Filter \
         changes no output"
    );
    assert_eq!(
        chain_header, single_worker_header,
        "chain output header must match the single-worker chain with RG/CB variation present"
    );
}

/// The `--rejects` output BAM matches record-for-record between the chain and
/// single-worker runs, not just the kept output. Template mode over
/// `build_mixed_depth_templates` rejects both mates of every odd-indexed
/// template (8 records across 4 templates), so the rejects comparison is
/// non-vacuous.
#[test]
fn test_filter_chain_rejects_bam_matches_single_worker() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let ref_path = create_test_reference(temp_dir.path());
    create_consensus_bam(&input_bam, build_mixed_depth_templates(8));

    let single_worker_out = temp_dir.path().join("single_worker.bam");
    let single_worker_rejects = temp_dir.path().join("single_worker.rejects.bam");
    filter_run(
        &input_bam,
        &single_worker_out,
        &ref_path,
        &["--rejects", single_worker_rejects.to_str().unwrap()],
    );

    let chain_out = temp_dir.path().join("chain.bam");
    let chain_rejects = temp_dir.path().join("chain.rejects.bam");
    filter_run(
        &input_bam,
        &chain_out,
        &ref_path,
        &["--rejects", chain_rejects.to_str().unwrap(), "--threads", "4"],
    );

    // Compare records AND the complete normalized header for both streams.
    assert_outputs_match(&single_worker_out, &chain_out, "kept");
    assert_outputs_match(&single_worker_rejects, &chain_rejects, "rejects");
}

/// The `--rejects` output matches record-for-record between the chain and
/// single-worker runs in **single-record** mode (`--filter-by-template false`),
/// which routes a BAM source through the decode-free `RecordBatch` fast path
/// (`build_filter_step_single_with_rejects_raw`). Single-record mode keeps every
/// R1 and drops only the failing R2s, so both the kept and rejected streams are
/// non-vacuous. This is the end-to-end guard for the with-rejects fast path
/// (the kept-only fast path is covered by the parameterized threads test).
#[test]
fn test_filter_chain_rejects_single_record_bam_matches_single_worker() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let ref_path = create_test_reference(temp_dir.path());
    create_consensus_bam(&input_bam, build_mixed_depth_templates(8));

    let single_worker_out = temp_dir.path().join("single_worker.bam");
    let single_worker_rejects = temp_dir.path().join("single_worker.rejects.bam");
    filter_run(
        &input_bam,
        &single_worker_out,
        &ref_path,
        &["--filter-by-template", "false", "--rejects", single_worker_rejects.to_str().unwrap()],
    );

    let chain_out = temp_dir.path().join("chain.bam");
    let chain_rejects = temp_dir.path().join("chain.rejects.bam");
    filter_run(
        &input_bam,
        &chain_out,
        &ref_path,
        &[
            "--filter-by-template",
            "false",
            "--rejects",
            chain_rejects.to_str().unwrap(),
            "--threads",
            "4",
        ],
    );

    // Compare records AND the complete normalized header for both streams.
    assert_outputs_match(&single_worker_out, &chain_out, "kept");
    assert_outputs_match(&single_worker_rejects, &chain_rejects, "rejects");
}

/// A SAM source routes single-record filter through the owned `DecodedRecordBatch`
/// builders (`build_filter_step_single_no_rejects` / `_with_rejects`), not the BAM
/// decode-free `RecordBatch` fast path (`on_fast_path` is false when the chain tail
/// is `DecodedRecordBatch`). This drives that decoded path in both no-rejects and
/// with-rejects single-record mode and guards that its output is deterministic
/// across thread counts (single-worker vs a 4-thread chain), mirroring the BAM
/// fast-path parity test.
///
/// The comparison keeps the input encoding constant (SAM on both sides): a
/// BAM-vs-SAM comparison would spuriously differ because the SAM text round-trip
/// normalizes integer aux tags to their minimal width (`cD:i:10` reparses as
/// `Int8`, while the BAM source preserves the original `Int32`) — a source-encoding
/// artifact upstream of the filter, not a filter difference.
#[test]
fn test_filter_single_record_sam_decoded_path_deterministic_across_threads() {
    let temp_dir = TempDir::new().unwrap();
    let ref_path = create_test_reference(temp_dir.path());
    let input_sam = temp_dir.path().join("input.sam");
    create_consensus_sam(&input_sam, build_mixed_depth_templates(8));

    // --- no-rejects single-record mode: single-worker vs 4-thread chain ---
    let sw_kept = temp_dir.path().join("sw.kept.bam");
    let chain_kept = temp_dir.path().join("chain.kept.bam");
    filter_run(&input_sam, &sw_kept, &ref_path, &["--filter-by-template", "false"]);
    filter_run(
        &input_sam,
        &chain_kept,
        &ref_path,
        &["--filter-by-template", "false", "--threads", "4"],
    );
    assert_outputs_match(&sw_kept, &chain_kept, "SAM decoded kept");

    // --- with-rejects single-record mode: single-worker vs 4-thread chain ---
    let sw_kept2 = temp_dir.path().join("sw2.kept.bam");
    let sw_rej = temp_dir.path().join("sw.rejects.bam");
    let chain_kept2 = temp_dir.path().join("chain2.kept.bam");
    let chain_rej = temp_dir.path().join("chain.rejects.bam");
    filter_run(
        &input_sam,
        &sw_kept2,
        &ref_path,
        &["--filter-by-template", "false", "--rejects", sw_rej.to_str().unwrap()],
    );
    filter_run(
        &input_sam,
        &chain_kept2,
        &ref_path,
        &[
            "--filter-by-template",
            "false",
            "--rejects",
            chain_rej.to_str().unwrap(),
            "--threads",
            "4",
        ],
    );
    assert_outputs_match(&sw_rej, &chain_rej, "SAM decoded rejects");
    assert_outputs_match(&sw_kept2, &chain_kept2, "SAM decoded kept (with-rejects mode)");
}

/// The `--stats` file is byte-identical between the chain and single-worker runs.
#[test]
fn test_filter_chain_stats_file_matches_single_worker() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let ref_path = create_test_reference(temp_dir.path());
    create_consensus_bam(&input_bam, build_mixed_depth_templates(8));

    let single_worker_out = temp_dir.path().join("single_worker.bam");
    let single_worker_stats = temp_dir.path().join("single_worker.stats.txt");
    filter_run(
        &input_bam,
        &single_worker_out,
        &ref_path,
        &["--stats", single_worker_stats.to_str().unwrap()],
    );

    let chain_out = temp_dir.path().join("chain.bam");
    let chain_stats = temp_dir.path().join("chain.stats.txt");
    filter_run(
        &input_bam,
        &chain_out,
        &ref_path,
        &["--stats", chain_stats.to_str().unwrap(), "--threads", "4"],
    );

    let single_worker_content =
        fs::read_to_string(&single_worker_stats).expect("read single-worker stats");
    let chain_content = fs::read_to_string(&chain_stats).expect("read chain stats");
    assert!(
        !single_worker_content.trim().is_empty(),
        "single-worker stats file should not be empty"
    );
    assert!(single_worker_content.contains("total_reads"), "stats should contain total_reads");
    // Non-vacuous: the stats must record that filtering actually rejected reads,
    // or a pass-through regression on both paths would still byte-match.
    let stats: Vec<FilterStatsMetrics> = read_metrics_auto(&single_worker_stats)
        .expect("stats file must parse as FilterStatsMetrics");
    assert_eq!(stats.len(), 1, "stats must hold exactly one row:\n{single_worker_content}");
    let failed = stats[0].failed_reads;
    assert!(failed > 0, "filtering must reject at least one read; stats:\n{single_worker_content}");
    assert_eq!(
        single_worker_content, chain_content,
        "stats file must be byte-identical across chain and single-worker modes"
    );
}

/// Build a query-grouped BAM with `n` **paired** templates: each template `t{i}`
/// is two mates (R1/R2) sharing a query name, both mapped primaries, both
/// passing consensus reads (`cD 10 >= --min-reads 3`). Two properties make this
/// a genuine multi-batch / carry-over exercise (a one-record-per-name fixture
/// triggers neither):
/// - The `2 * n` records span multiple byte-aligned input record-batches
///   (`DecompressedBlock`s are record-aligned but NOT template-aligned), so some
///   template's two mates land in consecutive input batches — exercising
///   `GroupByQueryname`'s cross-input-batch `current_template` carry-over
///   (`pipeline/steps/group/queryname.rs`), which a single-record-per-name
///   fixture never triggers (every group flushes within one batch).
/// - The `n` templates also push past `GroupByQueryname`'s 1000-template
///   `DEFAULT_TARGET_BATCH_COUNT`, so its output-emit boundary is crossed too.
fn create_multi_batch_filter_input(path: &Path, n: usize) {
    let mut records = Vec::with_capacity(n * 2);
    for i in 0..i32::try_from(n).expect("n fits in i32") {
        let name = format!("t{i}");
        let pos = 100 + i;
        for (flag, mate_pos) in [
            (flags::PAIRED | flags::FIRST_SEGMENT, pos),
            (flags::PAIRED | flags::LAST_SEGMENT, pos + 8),
        ] {
            let mut b = RawSamBuilder::new();
            b.read_name(name.as_bytes())
                .flags(flag)
                .ref_id(0)
                .pos(mate_pos)
                .mapq(60)
                .cigar_ops(&[8 << 4]) // 8M
                .sequence(b"ACGTACGT")
                .qualities(&[35; 8]);
            b.add_int_tag(SamTag::CD, 10).add_float_tag(SamTag::CE, 0.0_f32);
            b.add_array_u16(SamTag::CD_BASES, &[10; 8]).add_array_u16(SamTag::CE_BASES, &[0; 8]);
            records.push(b.build());
        }
    }
    create_consensus_bam(path, records);
}

/// The chain's multi-worker run (`--threads 4`) must match the single-worker
/// run across `GroupByQueryname`'s batch machinery: both its cross-input-batch
/// `current_template` carry-over (a paired template whose two mates land in
/// consecutive input record-batches) AND its 1000-template output-emit boundary.
/// `create_multi_batch_filter_input(1200)` emits 1200 paired templates (2400
/// records) to exercise both -- the small-fixture parity tests above (well under
/// one batch, single-record templates) exercise neither. Compare `--threads 4`
/// output record-for-record against the single-worker run.
#[test]
fn test_filter_chain_threads4_matches_single_threaded_multi_batch() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let ref_path = create_test_reference(temp_dir.path());
    create_multi_batch_filter_input(&input_bam, 1200);

    let single_worker_out = temp_dir.path().join("single_worker.bam");
    filter_run(&input_bam, &single_worker_out, &ref_path, &[]);

    let chain_out = temp_dir.path().join("chain.bam");
    filter_run(&input_bam, &chain_out, &ref_path, &["--threads", "4"]);

    let (single_worker_header, expected) = crate::helpers::read_bam_output(&single_worker_out);
    let (chain_header, actual) = crate::helpers::read_bam_output(&chain_out);
    // 1200 paired templates, all passing -> all 2400 records kept on both paths.
    assert_eq!(
        expected.len(),
        2400,
        "expected all 2400 records (1200 paired passing templates) in the single-worker output"
    );
    assert_eq!(
        actual, expected,
        "chain (--threads 4) output must match the single-worker chain record-for-record \
         across GroupByQueryname input-batch carry-over and output-emit boundaries"
    );
    // Compare the complete normalized header too, so a chain regression that
    // changed a header record (not just record order/content) is caught.
    assert!(single_worker_header.header().is_some(), "single-worker output must declare @HD");
    assert_eq!(
        chain_header, single_worker_header,
        "chain (--threads 4) output header must match the single-worker run (complete normalized header)"
    );
}

/// FILT3-02 with `--threads 4`: mirrors `test_filter_rejects_coordinate_sorted_input`
/// (a no-`--threads` run) but at four workers, proving the `require_query_grouped`
/// guard in `add_filter` (builder.rs) rejects coordinate-sorted input regardless of
/// worker count (the chain is the only filter execution path).
#[test]
fn test_filter_chain_rejects_coordinate_sorted_input() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    let header = create_coordinate_sorted_header("chr1", 10000);
    create_consensus_bam_with_header(&input_bam, &header, filter_consensus_records());

    let cmd = Filter::try_parse_from([
        "filter",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--ref",
        ref_path.to_str().unwrap(),
        "--min-reads",
        "1",
        "--max-no-call-fraction",
        "1.0",
        "--compression-level",
        "1",
        "--threads",
        "4",
    ])
    .expect("failed to parse filter args");

    let err = cmd
        .execute("fgumi filter")
        .expect_err("chain path must also reject coordinate-sorted input");
    let msg = err.to_string();
    assert!(msg.contains("queryname sorted or query grouped"), "unexpected error message: {msg}");
}

/// FILT3-02 header-less variant with `--threads 4`: mirrors
/// `test_filter_rejects_headerless_input` (a no-`--threads` run) but at four
/// workers. The chain synthesizes `@HD VN:1.6 SO:unsorted` for header-less input
/// via `ensure_hd_record` in `ChainBuilder::new` (before `add_pg_record`), and
/// `require_query_grouped` rejects `SO:unsorted`, so header-less input is rejected
/// with the same message regardless of worker count. Pins header-less rejection so
/// a future header-handling refactor cannot silently break it.
#[test]
fn test_filter_chain_rejects_headerless_input() {
    let temp_dir = TempDir::new().unwrap();
    let input_bam = temp_dir.path().join("input.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    write_headerless_consensus_bam(&input_bam);

    let cmd = Filter::try_parse_from([
        "filter",
        "--input",
        input_bam.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--ref",
        ref_path.to_str().unwrap(),
        "--min-reads",
        "1",
        "--max-no-call-fraction",
        "1.0",
        "--compression-level",
        "1",
        "--threads",
        "4",
    ])
    .expect("failed to parse filter args");

    let err =
        cmd.execute("fgumi filter").expect_err("chain path must also reject header-less input");
    let msg = err.to_string();
    assert!(msg.contains("queryname sorted or query grouped"), "unexpected error message: {msg}");
}

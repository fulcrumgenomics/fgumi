//! End-to-end CLI tests for the zipper command.
//!
//! These tests invoke `Zipper::execute()` in-process, except
//! `test_zipper_bam_stdin_input`, which exercises the `std::io::stdin()` pipe
//! path inside zipper and only exists at the process boundary, and
//! `test_zipper_refuses_a_pair_aligned_as_two_unpaired_reads`, which checks the
//! exit status and error text that a user sees.

use clap::Parser;
use fgumi_lib::commands::command::Command as FgumiCommand;
use fgumi_lib::commands::zipper::Zipper;
use fgumi_lib::sam::SamTag;
use fgumi_raw_bam::{RawRecord, SamBuilder, flags};
use noodles::bam;
use noodles::sam;
use noodles::sam::alignment::io::Write as AlignmentWrite;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::RecordBuf;
use noodles::sam::alignment::record_buf::data::field::Value;
use rstest::rstest;
use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};
use tempfile::TempDir;

use crate::helpers::bam_generator::{
    create_minimal_header, create_test_reference, to_record_buf, write_bam,
};
use crate::helpers::read_bam_output;

/// Create a queryname-sorted unmapped BAM with UMI tags (RX/QX).
fn create_unmapped_bam(path: &Path, records: &[RawRecord]) {
    let header = sam::Header::default();
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create unmapped BAM"));
    writer.write_header(&header).expect("Failed to write header");
    for record in records {
        writer
            .write_alignment_record(&header, &to_record_buf(record))
            .expect("Failed to write record");
    }
    writer.finish(&header).expect("Failed to finish BAM");
}

/// Create a mapped SAM file with aligned reads (same read names as unmapped).
fn create_mapped_sam(path: &Path, header: &sam::Header, records: &[RawRecord]) {
    let file = fs::File::create(path).expect("Failed to create mapped SAM");
    let mut writer = sam::io::Writer::new(file);
    writer.write_header(header).expect("Failed to write header");
    for record in records {
        writer
            .write_alignment_record(header, &to_record_buf(record))
            .expect("Failed to write record");
    }
}

/// Create a mapped BAM file with aligned reads (same read names as unmapped).
fn create_mapped_bam(path: &Path, header: &sam::Header, records: &[RawRecord]) {
    let mut writer =
        bam::io::Writer::new(fs::File::create(path).expect("Failed to create mapped BAM"));
    writer.write_header(header).expect("Failed to write header");
    for record in records {
        writer
            .write_alignment_record(header, &to_record_buf(record))
            .expect("Failed to write record");
    }
    writer.finish(header).expect("Failed to finish BAM");
}

/// An unmapped record with the given `RX` tag, for the mate-completeness tests.
fn unmapped_read(name: &str, segment_flags: u16, umi: &str) -> RawRecord {
    let mut b = SamBuilder::new();
    b.read_name(name.as_bytes())
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        .flags(flags::UNMAPPED | segment_flags)
        .add_string_tag(SamTag::RX, umi.as_bytes());
    b.build()
}

/// An aligned 8 bp record on chr1, without tags.
fn aligned_read(name: &str, segment_flags: u16) -> RawRecord {
    let mut b = SamBuilder::new();
    b.read_name(name.as_bytes())
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        .flags(segment_flags)
        .ref_id(0)
        .pos(99)
        .mapq(60)
        .cigar_ops(&[8 << 4]); // 8M
    b.build()
}

const R1: u16 = flags::PAIRED | flags::FIRST_SEGMENT;
const R2: u16 = flags::PAIRED | flags::LAST_SEGMENT;

/// Input whose tags `zipper` cannot copy to every aligned read is an error, not
/// output with untagged reads. `ungrouped_pairs` is the unmapped file that lists all
/// R1s before all R2s: it used to exit 0 with each R2 written twice, once aligned
/// without tags and once unmapped.
#[rstest]
#[case::ungrouped_pairs(
    &[("q1", R1), ("q2", R1), ("q1", R2), ("q2", R2)],
    &[("q1", R1), ("q1", R2), ("q2", R1), ("q2", R2)],
    &["Unmapped read 'q1' R", "is flagged as paired, but its mate"]
)]
#[case::lone_r1(&[("q1", R1)], &[("q1", 0)], &["Unmapped read 'q1' R1 is flagged as paired"])]
#[case::lone_r2(&[("q1", R2)], &[("q1", 0)], &["Unmapped read 'q1' R2 is flagged as paired"])]
#[case::lone_r2_not_aligned(
    &[("q1", R2), ("q2", R1), ("q2", R2)],
    &[("q2", R1), ("q2", R2)],
    &["Unmapped read 'q1' R2 is flagged as paired"]
)]
#[case::aligned_r2_of_a_fragment(
    &[("q1", 0)],
    &[("q1", R1), ("q1", R2)],
    &["Mapped read 'q1' R2 has no matching read in the unmapped input"]
)]
fn test_zipper_rejects_reads_it_cannot_tag(
    #[case] unmapped: &[(&str, u16)],
    #[case] mapped: &[(&str, u16)],
    #[case] expected: &[&str],
    #[values("1", "2", "4")] threads: &str,
    #[values(false, true)] exclude_missing_reads: bool,
) {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let mapped_bam = temp_dir.path().join("mapped.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());
    let unmapped: Vec<_> = unmapped.iter().map(|&(n, f)| unmapped_read(n, f, "AACCGGTT")).collect();
    let mapped: Vec<_> = mapped.iter().map(|&(n, f)| aligned_read(n, f)).collect();
    write_bam(&unmapped_bam, &sam::Header::default(), &unmapped);
    write_bam(&mapped_bam, &create_minimal_header("chr1", 10_000), &mapped);

    let mut args = vec![
        "zipper",
        "--input",
        mapped_bam.to_str().unwrap(),
        "--unmapped",
        unmapped_bam.to_str().unwrap(),
        "--reference",
        ref_path.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--threads",
        threads,
    ];
    if exclude_missing_reads {
        args.push("--exclude-missing-reads");
    }
    let error = Zipper::try_parse_from(args)
        .expect("failed to parse zipper args")
        .execute("fgumi zipper")
        .expect_err("zipper must reject this input");
    let error = format!("{error:#}");
    for needle in expected {
        assert!(error.contains(needle), "missing {needle:?} in: {error}");
    }
}

/// Input with complete pairs is accepted, and each aligned read gets its own read's tags:
/// a pair with a supplementary, a pair the aligner did not report, an unpaired read, and
/// a pair with only its R2 aligned (its R1 is not written, as in fgbio `ZipperBams`).
#[rstest]
fn test_zipper_accepts_complete_pairs_and_fragments(#[values("1", "2", "4")] threads: &str) {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let mapped_bam = temp_dir.path().join("mapped.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());
    let unmapped: Vec<_> = [
        ("q1", R1, "AAAA"),
        ("q1", R2, "CCCC"),
        ("q2", R1, "GGGG"),
        ("q2", R2, "TTTT"),
        ("q3", 0, "ACAC"),
        ("q4", R1, "GTGT"),
        ("q4", R2, "CACA"),
    ]
    .map(|(name, flags, umi)| unmapped_read(name, flags, umi))
    .into();
    let mapped: Vec<_> =
        [("q1", R1), ("q1", R2), ("q1", R2 | flags::SUPPLEMENTARY), ("q3", 0), ("q4", R2)]
            .map(|(n, f)| aligned_read(n, f))
            .into();
    write_bam(&unmapped_bam, &sam::Header::default(), &unmapped);
    write_bam(&mapped_bam, &create_minimal_header("chr1", 10_000), &mapped);

    Zipper::try_parse_from([
        "zipper",
        "--input",
        mapped_bam.to_str().unwrap(),
        "--unmapped",
        unmapped_bam.to_str().unwrap(),
        "--reference",
        ref_path.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--threads",
        threads,
    ])
    .expect("failed to parse zipper args")
    .execute("fgumi zipper")
    .expect("zipper must accept complete input");

    let (_, records) = read_bam_output(&output_bam);
    let written: Vec<_> = records
        .iter()
        .map(|r| {
            let flags = r.flags();
            let umi = match r.data().get(&Tag::from(SamTag::RX)) {
                Some(Value::String(umi)) => umi.to_string(),
                other => panic!("RX should be a string, got {other:?}"),
            };
            let name = r.name().expect("read name").to_string();
            (name, flags.is_unmapped(), flags.is_last_segment(), flags.is_supplementary(), umi)
        })
        .collect();
    let expected = [
        ("q1", false, false, false, "AAAA"),
        ("q1", false, true, false, "CCCC"),
        ("q1", false, true, true, "CCCC"),
        ("q2", true, false, false, "GGGG"),
        ("q2", true, true, false, "TTTT"),
        ("q3", false, false, false, "ACAC"),
        ("q4", false, true, false, "CACA"),
    ]
    .map(|(name, unmapped, last, supplementary, umi)| {
        (name.to_string(), unmapped, last, supplementary, umi.to_string())
    });
    assert_eq!(written, expected);
}

/// `runall --start-from align` rejects a lone mate before it reaches the aligner.
#[rstest]
#[case::lone_r1(R1, "R1")]
#[case::lone_r2(R2, "R2")]
fn test_runall_align_rejects_a_lone_mate(#[case] segment_flags: u16, #[case] segment: &str) {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());
    write_bam(
        &unmapped_bam,
        &sam::Header::default(),
        &[unmapped_read("q1", segment_flags, "AACCGGTT")],
    );

    let aligner = r"cat > /dev/null; printf '@SQ\tSN:chr1\tLN:10000\nq1\t0\tchr1\t100\t60\t8M\t*\t0\t0\tACGTACGT\t????????\n' # {ref}";
    let output = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["runall", "--start-from", "align", "--stop-after", "zipper"])
        .arg("-i")
        .arg(&unmapped_bam)
        .arg("--ref")
        .arg(&ref_path)
        .arg("-o")
        .arg(&output_bam)
        .args(["--aligner::command", aligner])
        .output()
        .expect("failed to run fgumi runall");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "runall must reject a lone mate:\n{stderr}");
    // The writer that feeds the aligner reports it, not the merge that follows.
    let expected =
        format!("align-and-merge writer: Unmapped read 'q1' {segment} is flagged as paired");
    assert!(stderr.contains(&expected), "missing {expected:?} in:\n{stderr}");
}

/// `runall --start-from zipper` rejects a lone mate, as `fgumi zipper` does.
#[rstest]
#[case::lone_r1(R1, "R1")]
#[case::lone_r2(R2, "R2")]
fn test_runall_zipper_rejects_a_lone_mate(#[case] segment_flags: u16, #[case] segment: &str) {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let mapped_bam = temp_dir.path().join("mapped.bam");
    let ref_path = create_test_reference(temp_dir.path());
    let unmapped = unmapped_read("q1", segment_flags, "AACCGGTT");
    write_bam(&unmapped_bam, &sam::Header::default(), &[unmapped]);
    write_bam(&mapped_bam, &create_minimal_header("chr1", 10_000), &[aligned_read("q1", 0)]);

    let output = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["runall", "--start-from", "zipper", "--stop-after", "zipper"])
        .arg("-i")
        .arg(&mapped_bam)
        .arg("--unmapped")
        .arg(&unmapped_bam)
        .arg("--ref")
        .arg(&ref_path)
        .arg("-o")
        .arg(temp_dir.path().join("output.bam"))
        .output()
        .expect("failed to run fgumi runall");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "runall must reject a lone mate:\n{stderr}");
    let expected = format!("Unmapped read 'q1' {segment} is flagged as paired");
    assert!(stderr.contains(&expected), "missing {expected:?} in:\n{stderr}");
}

/// Test basic zipper merge — unmapped tags are transferred to mapped reads.
#[test]
fn test_zipper_basic_merge() {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let mapped_sam = temp_dir.path().join("mapped.sam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    // Unmapped reads with RX/QX tags
    let unmapped_records = vec![
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read1")
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .flags(flags::UNMAPPED)
                .add_string_tag(SamTag::RX, b"AACCGGTT")
                .add_string_tag(SamTag::QX, b"IIIIIIII");
            b.build()
        },
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read2")
                .sequence(b"TGCATGCA")
                .qualities(&[30; 8])
                .flags(flags::UNMAPPED)
                .add_string_tag(SamTag::RX, b"GGTTCCAA")
                .add_string_tag(SamTag::QX, b"IIIIIIII");
            b.build()
        },
    ];
    create_unmapped_bam(&unmapped_bam, &unmapped_records);

    // Mapped reads (same names, aligned to chr1)
    let mapped_header = create_minimal_header("chr1", 10000);
    let mapped_records = vec![
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read1")
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[8 << 4]); // 8M
            b.build()
        },
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read2")
                .sequence(b"TGCATGCA")
                .qualities(&[30; 8])
                .ref_id(0)
                .pos(199)
                .mapq(60)
                .cigar_ops(&[8 << 4]); // 8M
            b.build()
        },
    ];
    create_mapped_sam(&mapped_sam, &mapped_header, &mapped_records);

    let cmd = Zipper::try_parse_from([
        "zipper",
        "--input",
        mapped_sam.to_str().unwrap(),
        "--unmapped",
        unmapped_bam.to_str().unwrap(),
        "--reference",
        ref_path.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse zipper args");
    cmd.execute("fgumi zipper").expect("Zipper command failed");
    assert!(output_bam.exists(), "Output BAM not created");

    // Verify output records have UMI tags transferred
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let header = reader.read_header().unwrap();
    let records: Vec<RecordBuf> = reader.record_bufs(&header).map(|r| r.unwrap()).collect();
    assert_eq!(records.len(), 2, "Should have 2 records in output");

    let rx_tag = Tag::from(SamTag::RX);
    for record in &records {
        assert!(record.data().get(&rx_tag).is_some(), "Output record should have RX tag");
    }
}

/// Test zipper with `--tags-to-remove` strips specified tags.
#[test]
fn test_zipper_tag_removal() {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let mapped_sam = temp_dir.path().join("mapped.sam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    // Unmapped read with RX and a custom tag XY
    let unmapped_records = vec![{
        let mut b = SamBuilder::new();
        b.read_name(b"read1")
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8])
            .flags(flags::UNMAPPED)
            .add_string_tag(SamTag::RX, b"AACCGGTT")
            .add_string_tag(b"XY", b"REMOVE_ME");
        b.build()
    }];
    create_unmapped_bam(&unmapped_bam, &unmapped_records);

    let mapped_header = create_minimal_header("chr1", 10000);
    let mapped_records = vec![{
        let mut b = SamBuilder::new();
        b.read_name(b"read1")
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8])
            .ref_id(0)
            .pos(99)
            .mapq(60)
            .cigar_ops(&[8 << 4]); // 8M
        b.build()
    }];
    create_mapped_sam(&mapped_sam, &mapped_header, &mapped_records);

    let cmd = Zipper::try_parse_from([
        "zipper",
        "--input",
        mapped_sam.to_str().unwrap(),
        "--unmapped",
        unmapped_bam.to_str().unwrap(),
        "--reference",
        ref_path.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--tags-to-remove",
        "XY",
        "--compression-level",
        "1",
    ])
    .expect("failed to parse zipper args");
    cmd.execute("fgumi zipper").expect("Zipper command with --tags-to-remove failed");

    // Verify XY tag was removed but RX tag was kept
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let header = reader.read_header().unwrap();
    let records: Vec<RecordBuf> = reader.record_bufs(&header).map(|r| r.unwrap()).collect();
    assert_eq!(records.len(), 1);

    let rx_tag = Tag::from(SamTag::RX);
    let xy_tag = Tag::from(SamTag::new(b'X', b'Y'));
    assert!(records[0].data().get(&rx_tag).is_some(), "RX tag should be present");
    assert!(records[0].data().get(&xy_tag).is_none(), "XY tag should have been removed");
}

/// Test zipper errors with non-zero exit code for missing input file.
#[test]
fn test_zipper_missing_input() {
    let temp_dir = TempDir::new().unwrap();
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    let missing_mapped = temp_dir.path().join("missing.mapped.sam");
    let missing_unmapped = temp_dir.path().join("missing.unmapped.bam");

    let cmd = Zipper::try_parse_from([
        "zipper",
        "--input",
        missing_mapped.to_str().unwrap(),
        "--unmapped",
        missing_unmapped.to_str().unwrap(),
        "--reference",
        ref_path.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
    ])
    .expect("failed to parse zipper args");
    assert!(cmd.execute("fgumi zipper").is_err(), "Zipper should fail for nonexistent input");
}

/// Test zipper accepts BAM as mapped input (--input).
#[test]
fn test_zipper_bam_mapped_input() {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let mapped_bam = temp_dir.path().join("mapped.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    let unmapped_records = vec![
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read1")
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .flags(flags::UNMAPPED)
                .add_string_tag(SamTag::RX, b"AACCGGTT")
                .add_string_tag(SamTag::QX, b"IIIIIIII");
            b.build()
        },
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read2")
                .sequence(b"TGCATGCA")
                .qualities(&[30; 8])
                .flags(flags::UNMAPPED)
                .add_string_tag(SamTag::RX, b"GGTTCCAA")
                .add_string_tag(SamTag::QX, b"IIIIIIII");
            b.build()
        },
    ];
    create_unmapped_bam(&unmapped_bam, &unmapped_records);

    let mapped_header = create_minimal_header("chr1", 10000);
    let mapped_records = vec![
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read1")
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[8 << 4]); // 8M
            b.build()
        },
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read2")
                .sequence(b"TGCATGCA")
                .qualities(&[30; 8])
                .ref_id(0)
                .pos(199)
                .mapq(60)
                .cigar_ops(&[8 << 4]); // 8M
            b.build()
        },
    ];
    create_mapped_bam(&mapped_bam, &mapped_header, &mapped_records);

    let cmd = Zipper::try_parse_from([
        "zipper",
        "--input",
        mapped_bam.to_str().unwrap(),
        "--unmapped",
        unmapped_bam.to_str().unwrap(),
        "--reference",
        ref_path.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--compression-level",
        "1",
    ])
    .expect("failed to parse zipper args");
    cmd.execute("fgumi zipper").expect("Zipper command failed with BAM input");
    assert!(output_bam.exists(), "Output BAM not created");

    // Verify output records have UMI tags transferred
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let header = reader.read_header().unwrap();
    let records: Vec<RecordBuf> = reader.record_bufs(&header).map(|r| r.unwrap()).collect();
    assert_eq!(records.len(), 2, "Should have 2 records in output");

    let rx_tag = Tag::from(SamTag::RX);
    for record in &records {
        assert!(record.data().get(&rx_tag).is_some(), "Output record should have RX tag");
    }
}

/// Test zipper accepts BAM piped to stdin (auto-detected via BGZF magic bytes).
///
/// Common in nf-core / Galaxy pipelines that produce BAM from intermediate steps
/// (e.g. `bwameth.py | samtools view -b | fgumi zipper`). Without auto-detection,
/// fgumi treats stdin as SAM text and crashes with a confusing
/// "invalid flags / lexical parse error" error from the SAM parser misreading
/// BGZF binary bytes.
#[test]
fn test_zipper_bam_stdin_input() {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let mapped_bam = temp_dir.path().join("mapped.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    let unmapped_records = vec![
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read1")
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .flags(flags::UNMAPPED)
                .add_string_tag(SamTag::RX, b"AACCGGTT")
                .add_string_tag(SamTag::QX, b"IIIIIIII");
            b.build()
        },
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read2")
                .sequence(b"TGCATGCA")
                .qualities(&[30; 8])
                .flags(flags::UNMAPPED)
                .add_string_tag(SamTag::RX, b"GGTTCCAA")
                .add_string_tag(SamTag::QX, b"IIIIIIII");
            b.build()
        },
    ];
    create_unmapped_bam(&unmapped_bam, &unmapped_records);

    let mapped_header = create_minimal_header("chr1", 10000);
    let mapped_records = vec![
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read1")
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .ref_id(0)
                .pos(99)
                .mapq(60)
                .cigar_ops(&[8 << 4]); // 8M
            b.build()
        },
        {
            let mut b = SamBuilder::new();
            b.read_name(b"read2")
                .sequence(b"TGCATGCA")
                .qualities(&[30; 8])
                .ref_id(0)
                .pos(199)
                .mapq(60)
                .cigar_ops(&[8 << 4]); // 8M
            b.build()
        },
    ];
    create_mapped_bam(&mapped_bam, &mapped_header, &mapped_records);

    // Pipe the BAM bytes into the child's stdin; do NOT pass --input so that
    // the default ("-") triggers the stdin code path.
    let bam_bytes = fs::read(&mapped_bam).expect("read mapped BAM bytes");
    let mut child = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args([
            "zipper",
            "--unmapped",
            unmapped_bam.to_str().unwrap(),
            "--reference",
            ref_path.to_str().unwrap(),
            "--output",
            output_bam.to_str().unwrap(),
            "--compression-level",
            "1",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("Failed to spawn zipper command");

    child
        .stdin
        .as_mut()
        .expect("Failed to open child stdin")
        .write_all(&bam_bytes)
        .expect("Failed to write BAM bytes to stdin");

    let output = child.wait_with_output().expect("Failed to wait for zipper");

    assert!(
        output.status.success(),
        "Zipper command failed with BAM on stdin: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert!(output_bam.exists(), "Output BAM not created");

    // Verify output records have UMI tags transferred
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let header = reader.read_header().unwrap();
    let records: Vec<RecordBuf> = reader.record_bufs(&header).map(|r| r.unwrap()).collect();
    assert_eq!(records.len(), 2, "Should have 2 records in output");

    let rx_tag = Tag::from(SamTag::RX);
    for record in &records {
        assert!(record.data().get(&rx_tag).is_some(), "Output record should have RX tag");
    }
}

/// QC-fail (0x200) transfer, with and without `--keep-aligner-qc-fail`, under both
/// thread settings of standalone zipper (`--threads 1` reads inline; `--threads 4`
/// adds reader threads; both merge through the same `process_raw`). The
/// `runall --start-from zipper` chain path is covered in `test_runall_command.rs`.
///
/// `read1` was flagged QC-fail by the aligner but passed in the unmapped BAM,
/// `read2` failed in the unmapped BAM only, and `read3` was flagged by neither.
/// By default zipper copies the unmapped read's flag (fgbio `ZipperBams` parity),
/// clearing `read1`; with `--keep-aligner-qc-fail` the two flags are combined, so `read1`
/// stays QC-fail.
#[rstest::rstest]
fn test_zipper_keep_aligner_qc_fail(
    #[values(false, true)] keep_aligner_qc_fail: bool,
    #[values("1", "4")] threads: &str,
) {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let mapped_sam = temp_dir.path().join("mapped.sam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    // (name, unmapped QC-fail, aligner QC-fail)
    let reads: [(&[u8], bool, bool); 3] =
        [(b"read1", false, true), (b"read2", true, false), (b"read3", false, false)];
    let qc = |fail: bool| if fail { flags::QC_FAIL } else { 0 };

    let unmapped_records: Vec<RawRecord> = reads
        .iter()
        .map(|&(name, unmapped_fail, _)| {
            let mut b = SamBuilder::new();
            b.read_name(name)
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .flags(flags::UNMAPPED | qc(unmapped_fail))
                .add_string_tag(SamTag::RX, b"AACCGGTT");
            b.build()
        })
        .collect();
    create_unmapped_bam(&unmapped_bam, &unmapped_records);

    let mapped_header = create_minimal_header("chr1", 10000);
    let mapped_records: Vec<RawRecord> = reads
        .iter()
        .zip([99, 199, 299])
        .map(|(&(name, _, aligner_fail), pos)| {
            let mut b = SamBuilder::new();
            b.read_name(name)
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .flags(qc(aligner_fail))
                .ref_id(0)
                .pos(pos)
                .mapq(60)
                .cigar_ops(&[8 << 4]); // 8M
            b.build()
        })
        .collect();
    create_mapped_sam(&mapped_sam, &mapped_header, &mapped_records);

    let mut args = vec![
        "zipper",
        "--input",
        mapped_sam.to_str().unwrap(),
        "--unmapped",
        unmapped_bam.to_str().unwrap(),
        "--reference",
        ref_path.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--compression-level",
        "1",
        "--threads",
        threads,
    ];
    if keep_aligner_qc_fail {
        args.push("--keep-aligner-qc-fail");
    }
    let cmd = Zipper::try_parse_from(args).expect("failed to parse zipper args");
    cmd.execute("fgumi zipper").expect("Zipper command failed");

    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let header = reader.read_header().unwrap();
    let mut observed: Vec<(String, bool)> = reader
        .record_bufs(&header)
        .map(|r| {
            let r = r.unwrap();
            (r.name().unwrap().to_string(), r.flags().is_qc_fail())
        })
        .collect();
    observed.sort();
    let expected = vec![
        ("read1".to_string(), keep_aligner_qc_fail),
        ("read2".to_string(), true),
        ("read3".to_string(), false),
    ];
    assert_eq!(observed, expected);
}

/// A pair written as two unpaired reads, as `bwa mem -p` writes one that it splits between two
/// batches, fails the run on every execution path, with an error that names the read and says why.
#[rstest::rstest]
fn test_zipper_refuses_a_pair_aligned_as_two_unpaired_reads(
    #[values("1", "2", "4")] threads: &str,
) {
    let record = |name: &[u8], flag: u16, pos: Option<i32>| {
        let mut b = SamBuilder::new();
        b.read_name(name).sequence(b"ACGTACGT").qualities(&[30; 8]).flags(flag);
        if let Some(pos) = pos {
            b.ref_id(0).pos(pos).mapq(60).cigar_ops(&[8 << 4]);
        }
        b.build()
    };
    let unmapped_pair = flags::PAIRED | flags::UNMAPPED | flags::MATE_UNMAPPED;
    let unmapped = [
        record(b"single", flags::UNMAPPED, None),
        record(b"split", unmapped_pair | flags::FIRST_SEGMENT, None),
        record(b"split", unmapped_pair | flags::LAST_SEGMENT, None),
    ];
    let mapped = [
        record(b"single", 0, Some(99)),
        record(b"split", 0, Some(99)),
        record(b"split", flags::REVERSE, Some(299)),
    ];
    let dir = TempDir::new().unwrap();
    let (unmapped_bam, mapped_sam) = (dir.path().join("u.bam"), dir.path().join("m.sam"));
    create_unmapped_bam(&unmapped_bam, &unmapped);
    create_mapped_sam(&mapped_sam, &create_minimal_header("chr1", 10000), &mapped);
    let output = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .arg("zipper")
        .arg("--input")
        .arg(&mapped_sam)
        .arg("--unmapped")
        .arg(&unmapped_bam)
        .arg("--reference")
        .arg(create_test_reference(dir.path()))
        .arg("--output")
        .arg(dir.path().join("out.bam"))
        .args(["--threads", threads])
        .output()
        .expect("failed to run fgumi zipper");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "{stderr}");
    assert!(stderr.contains("R1 records for read 'split'"), "{stderr}");
    assert!(stderr.contains("https://github.com/lh3/bwa/issues/403"), "{stderr}");
}

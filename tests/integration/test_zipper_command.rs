//! End-to-end CLI tests for the zipper command.
//!
//! These tests invoke `Zipper::execute()` in-process, except
//! `test_zipper_bam_stdin_input`, which exercises the `std::io::stdin()` pipe
//! path inside zipper and only exists at the process boundary, and
//! `test_zipper_refuses_a_pair_aligned_as_two_unpaired_reads`,
//! `test_zipper_sort_order_warning` and `test_runall_align_sort_order_warning`,
//! which check the exit status and messages that a user sees.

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
use rstest::rstest;
use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};
use tempfile::TempDir;

use crate::helpers::bam_generator::{
    create_minimal_header, create_test_reference, to_record_buf, write_bam,
};
use crate::helpers::cutover::{decompressed_records_without_pg, fnv1a};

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

/// Builds the inputs for the half-mapped stamping tests: a full pair ("full", ends at
/// 100 and 307) and a half-mapped pair ("half", R1 mapped at 500, R2 unmapped), with `half_tc`
/// (when given) on both unmapped records of "half", as an unmapped BAM reverted from earlier
/// zipper output may carry. Returns `(unmapped_bam, mapped_sam, reference)`.
fn half_mapped_inputs_with(
    dir: &Path,
    half_tc: Option<[i32; 6]>,
) -> (std::path::PathBuf, std::path::PathBuf, std::path::PathBuf) {
    let unmapped_bam = dir.join("unmapped.bam");
    let mapped_sam = dir.join("mapped.sam");
    let ref_path = create_test_reference(dir);
    let paired = flags::PAIRED;

    let unmapped_rec = |name: &[u8], seg: u16, rx: &[u8]| {
        let mut b = SamBuilder::new();
        b.read_name(name)
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8])
            .flags(paired | seg | flags::UNMAPPED | flags::MATE_UNMAPPED)
            .add_string_tag(SamTag::RX, rx);
        if let Some(tc) = half_tc.filter(|_| name == b"half") {
            b.add_array_i32(SamTag::TC, &tc);
        }
        b.build()
    };
    create_unmapped_bam(
        &unmapped_bam,
        &[
            unmapped_rec(b"full", flags::FIRST_SEGMENT, b"AACC"),
            unmapped_rec(b"full", flags::LAST_SEGMENT, b"AACC"),
            unmapped_rec(b"half", flags::FIRST_SEGMENT, b"GGTT"),
            unmapped_rec(b"half", flags::LAST_SEGMENT, b"GGTT"),
        ],
    );

    let mapped = |name: &[u8], f: u16, pos: i32| {
        let mut b = SamBuilder::new();
        b.read_name(name).sequence(b"ACGTACGT").qualities(&[30; 8]).flags(f).ref_id(0).pos(pos);
        if f & flags::UNMAPPED == 0 {
            b.mapq(60).cigar_ops(&[8 << 4]);
        }
        b.build()
    };
    create_mapped_sam(
        &mapped_sam,
        &create_minimal_header("chr1", 10000),
        &[
            mapped(b"full", paired | flags::FIRST_SEGMENT | flags::MATE_REVERSE, 99),
            mapped(b"full", paired | flags::LAST_SEGMENT | flags::REVERSE, 299),
            mapped(b"half", paired | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED, 499),
            mapped(b"half", paired | flags::LAST_SEGMENT | flags::UNMAPPED, 499),
        ],
    );
    (unmapped_bam, mapped_sam, ref_path)
}

/// A record's name and its `tc` array, if any.
type NameTc = (String, Option<Vec<i32>>);

/// Reads a BAM into its header and `(name, tc)` per record, in file order.
fn read_name_tc(path: &Path) -> (sam::Header, Vec<NameTc>) {
    use noodles::sam::alignment::record_buf::data::field::{Value, value::Array};
    let mut reader = bam::io::Reader::new(fs::File::open(path).unwrap());
    let header = reader.read_header().unwrap();
    let tc_tag = Tag::from(SamTag::TC);
    let records = reader
        .record_bufs(&header)
        .map(|r| {
            let r = r.unwrap();
            let tc = match r.data().get(&tc_tag) {
                Some(Value::Array(Array::Int32(v))) => Some(v.clone()),
                Some(other) => panic!("unexpected tc value {other:?}"),
                None => None,
            };
            (r.name().unwrap().to_string(), tc)
        })
        .collect();
    (header, records)
}

/// Compares complete decoded records, excluding only metadata zipper intentionally rewrites.
fn assert_zipper_preserves_records(mapped_sam: &Path, output_bam: &Path) {
    let expected: Vec<_> = if mapped_sam.extension().is_some_and(|ext| ext == "sam") {
        let mut input =
            sam::io::Reader::new(std::io::BufReader::new(fs::File::open(mapped_sam).unwrap()));
        let header = input.read_header().unwrap();
        input.record_bufs(&header).map(Result::unwrap).collect()
    } else {
        let mut input = bam::io::Reader::new(fs::File::open(mapped_sam).unwrap());
        let header = input.read_header().unwrap();
        input.record_bufs(&header).map(Result::unwrap).collect()
    };
    let mut output = bam::io::Reader::new(fs::File::open(output_bam).unwrap());
    let header = output.read_header().unwrap();
    let actual: Vec<_> = output.record_bufs(&header).map(Result::unwrap).collect();
    let normalize = |mut record: sam::alignment::RecordBuf| {
        for tag in [SamTag::TC, SamTag::RX, SamTag::MC, SamTag::MQ, SamTag::MS, SamTag::PG] {
            record.data_mut().remove(&tag.to_noodles_tag());
        }
        *record.mate_reference_sequence_id_mut() = None;
        *record.mate_alignment_start_mut() = None;
        *record.template_length_mut() = 0;
        let f = record.flags().bits() & !(flags::MATE_UNMAPPED | flags::MATE_REVERSE);
        *record.flags_mut() = sam::alignment::record::Flags::from_bits_truncate(f);
        if f & flags::UNMAPPED != 0 {
            *record.reference_sequence_id_mut() = None;
            *record.alignment_start_mut() = None;
        }
        record
    };
    let mut remaining: Vec<_> = expected.into_iter().map(normalize).collect();
    for record in actual.into_iter().map(normalize) {
        let index =
            remaining.iter().position(|r| *r == record).expect("unexpected or duplicated record");
        remaining.remove(index);
    }
    assert!(remaining.is_empty(), "lost records: {remaining:?}");
}

/// A two-contig reference (`chr1`, `chr2`, 10 kb each), with its `.fai` and `.dict`.
fn create_two_contig_reference(dir: &Path) -> std::path::PathBuf {
    let ref_path = dir.join("ref.fa");
    let seq = "ACGTACGT".repeat(1250);
    fs::write(&ref_path, format!(">chr1\n{seq}\n>chr2\n{seq}\n")).unwrap();
    fs::write(
        dir.join("ref.fa.fai"),
        "chr1\t10000\t6\t10000\t10001\nchr2\t10000\t10013\t10000\t10001\n",
    )
    .unwrap();
    fs::write(
        dir.join("ref.dict"),
        "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:10000\n@SQ\tSN:chr2\tLN:10000\n",
    )
    .unwrap();
    ref_path
}

/// A query-grouped mapped-input header with the contigs of [`create_two_contig_reference`].
fn two_contig_header() -> sam::Header {
    "@HD\tVN:1.6\tSO:unsorted\tGO:query\n@SQ\tSN:chr1\tLN:10000\n@SQ\tSN:chr2\tLN:10000\n"
        .parse()
        .unwrap()
}

/// Builds the inputs for the cross-contig stamping tests, on two contigs: a full pair ("full",
/// chr1, ends at 100 and 307), a half-mapped pair ("half", R1 mapped at chr1:500, R2 unmapped)
/// and a cross-contig pair ("cross": R1 forward at chr2:201, R2 reverse with its 5' end at
/// chr1:807, and a supplementary R1 at chr1:3001). Returns `(unmapped_bam, mapped_sam,
/// reference)`.
fn cross_contig_inputs(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf, std::path::PathBuf) {
    let unmapped_bam = dir.join("unmapped.bam");
    let mapped_sam = dir.join("mapped.sam");
    let ref_path = create_two_contig_reference(dir);
    let paired = flags::PAIRED;

    let unmapped_rec = |name: &[u8], seg: u16, rx: &[u8]| {
        let mut b = SamBuilder::new();
        b.read_name(name)
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8])
            .flags(paired | seg | flags::UNMAPPED | flags::MATE_UNMAPPED)
            .add_string_tag(SamTag::RX, rx);
        b.build()
    };
    let mut unmapped = Vec::new();
    let templates: [(&[u8], &[u8]); 3] =
        [(b"full", b"AACC"), (b"half", b"GGTT"), (b"cross", b"CATG")];
    for (name, rx) in templates {
        unmapped.push(unmapped_rec(name, flags::FIRST_SEGMENT, rx));
        unmapped.push(unmapped_rec(name, flags::LAST_SEGMENT, rx));
    }
    create_unmapped_bam(&unmapped_bam, &unmapped);

    let mapped = |name: &[u8], f: u16, ref_id: i32, pos: i32| {
        let mut b = SamBuilder::new();
        b.read_name(name)
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8])
            .flags(f)
            .ref_id(ref_id)
            .pos(pos);
        if f & flags::UNMAPPED == 0 {
            b.mapq(60).cigar_ops(&[8 << 4]);
        }
        b.build()
    };
    let (r1, r2) = (paired | flags::FIRST_SEGMENT, paired | flags::LAST_SEGMENT);
    create_mapped_sam(
        &mapped_sam,
        &two_contig_header(),
        &[
            mapped(b"full", r1 | flags::MATE_REVERSE, 0, 99),
            mapped(b"full", r2 | flags::REVERSE, 0, 299),
            mapped(b"half", r1 | flags::MATE_UNMAPPED, 0, 499),
            mapped(b"half", r2 | flags::UNMAPPED, 0, 499),
            mapped(b"cross", r1 | flags::MATE_REVERSE, 1, 200),
            mapped(b"cross", r2 | flags::REVERSE, 0, 799),
            mapped(b"cross", r1 | flags::MATE_REVERSE | flags::SUPPLEMENTARY, 0, 3000),
        ],
    );
    (unmapped_bam, mapped_sam, ref_path)
}

#[rstest::rstest]
#[case::missing_mate(5)]
#[case::missing_supplementary(6)]
#[should_panic(expected = "unexpected or duplicated record")]
fn zipper_record_identity_rejects_duplicated_primary(#[case] replaced: usize) {
    let dir = TempDir::new().unwrap();
    let inputs = cross_contig_inputs(dir.path());
    let mut reader =
        sam::io::Reader::new(std::io::BufReader::new(fs::File::open(&inputs.1).unwrap()));
    let header = reader.read_header().unwrap();
    let mut records: Vec<_> = reader.record_bufs(&header).map(Result::unwrap).collect();
    records[replaced] = records[4].clone();
    let output = dir.path().join("duplicated.bam");
    let mut writer = bam::io::Writer::new(fs::File::create(&output).unwrap());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_alignment_record(&header, record).unwrap();
    }
    writer.try_finish().unwrap();
    assert_zipper_preserves_records(&inputs.1, &output);
}

/// The "first" `tc` of the half-mapped pair in [`cross_contig_inputs`].
const HALF_FIRST_TC: [i32; 6] = [0, 500, 0, -1, 0, 0];
/// The "cross-first" `tc` of the cross-contig pair in [`cross_contig_inputs`]: lower end
/// chr1:807 reverse, far end chr2:201 forward, with the cross-first marker (4) on the far strand.
const CROSS_FIRST_TC: [i32; 6] = [0, 807, 1, 1, 201, 4];
/// The plain `tc` the cross-contig pair's supplementary carries without stamping.
const CROSS_PLAIN_TC: [i32; 6] = [0, 807, 1, 1, 201, 0];

/// The log line zipper writes when `--skip-tc-tags` turns stamping off.
const SKIP_TC_LOG: &str =
    "--skip-tc-tags writes no tc, so half-mapped templates and cross-contig pairs are not stamped";

#[rstest::rstest]
#[case::half_mapped_skip([0, 500, 0, -1, 0, 0], true, true)]
#[case::half_mapped_regenerated([0, 500, 0, -1, 0, 0], true, false)]
#[case::cross_first_skip([0, 500, 0, 1, 700, 4], false, true)]
#[case::cross_first_regenerated([0, 500, 0, 1, 700, 4], false, false)]
#[case::carried_skip([0, 500, 0, 1, 700, 8], false, true)]
#[case::carried_regenerated([0, 500, 0, 1, 700, 8], false, false)]
fn zipper_inherited_placement_skip_policy(
    #[case] tc: [i32; 6],
    #[case] half_mapped: bool,
    #[case] skip: bool,
    #[values(flags::FIRST_SEGMENT, flags::LAST_SEGMENT)] segment: u16,
    #[values(flags::SUPPLEMENTARY, flags::SECONDARY)] nonprimary: u16,
    #[values("1", "4")] threads: &str,
    #[values(false, true)] redundant_opt_out: bool,
) {
    let dir = TempDir::new().unwrap();
    let reference = create_two_contig_reference(dir.path());
    let unmapped = dir.path().join("unmapped.bam");
    let mapped = dir.path().join("mapped.bam");
    let output = dir.path().join("out.bam");
    let mate_segment =
        if segment == flags::FIRST_SEGMENT { flags::LAST_SEGMENT } else { flags::FIRST_SEGMENT };
    let record = |name: &[u8], f: u16, tid: i32, pos: i32, stamp: bool| {
        let mut b = SamBuilder::new();
        b.read_name(name)
            .flags(flags::PAIRED | f)
            .ref_id(tid)
            .pos(pos)
            .sequence(b"ACGTACGT")
            .qualities(&[30; 8]);
        if f & flags::UNMAPPED == 0 {
            b.cigar_ops(&[8 << 4]).mapq(60);
        }
        if stamp {
            b.add_array_i32(SamTag::TC, &tc);
        }
        b.build()
    };
    let mut u = Vec::new();
    for name in [b"before".as_slice(), b"inherited", b"spacer"] {
        for seg in [flags::FIRST_SEGMENT, flags::LAST_SEGMENT] {
            u.push(record(name, seg | flags::UNMAPPED | flags::MATE_UNMAPPED, -1, -1, false));
        }
    }
    create_unmapped_bam(&unmapped, &u);
    let mate_unmapped = if half_mapped { flags::MATE_UNMAPPED } else { 0 };
    let records = vec![
        record(b"before", flags::FIRST_SEGMENT, 0, 99, false),
        record(b"before", flags::LAST_SEGMENT, 0, 299, false),
        record(b"inherited", segment | mate_unmapped, 0, 499, true),
        record(
            b"inherited",
            mate_segment | if half_mapped { flags::UNMAPPED } else { 0 },
            1,
            699,
            true,
        ),
        record(b"inherited", segment | mate_unmapped | nonprimary, 0, 899, true),
        record(b"spacer", flags::FIRST_SEGMENT, 0, 599, false),
        record(b"spacer", flags::LAST_SEGMENT, 0, 799, false),
    ];
    crate::helpers::bam_generator::write_bam(&mapped, &two_contig_header(), &records);
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_fgumi"));
    cmd.args(["zipper", "-i"])
        .arg(&mapped)
        .arg("-u")
        .arg(&unmapped)
        .arg("-r")
        .arg(&reference)
        .arg("-o")
        .arg(&output)
        .args(["--threads", threads]);
    if skip {
        cmd.arg("--skip-tc-tags");
    }
    if redundant_opt_out {
        cmd.arg("--no-half-mapped-join");
    }
    let result = cmd.output().unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    if skip {
        assert!(!result.status.success(), "incoherent placement accepted: {stderr}");
        for text in ["inherited", "--skip-tc-tags", "regenerate"] {
            assert!(stderr.contains(text), "missing {text}: {stderr}");
        }
    } else {
        assert!(result.status.success(), "{stderr}");
        assert_zipper_preserves_records(&mapped, &output);
        // The inherited tc is replaced by this run's stamp on the primaries, or removed from them
        // without stamping; the nonprimary's is regenerated either way.
        let (plain_end, stamped_end) = if half_mapped {
            ([i32::MAX, i32::MAX, 0], [-1, 0, 0])
        } else {
            ([1, 700, 0], [1, 700, 4])
        };
        let with_far_end = |far: [i32; 3]| Some([0, 500, 0, far[0], far[1], far[2]]);
        let (primary_tc, nonprimary_tc) = if redundant_opt_out {
            (None, with_far_end(plain_end))
        } else {
            (with_far_end(stamped_end), with_far_end(stamped_end))
        };
        let (_, emitted) = crate::helpers::read_bam_output(&output);
        assert_eq!(emitted.len(), records.len());
        for record in &emitted {
            let expected = match record.name().map(ToString::to_string).as_deref() {
                Some("inherited") if record.flags().bits() & nonprimary != 0 => nonprimary_tc,
                Some("inherited") => primary_tc,
                _ => None,
            };
            assert_emitted_tc(record, expected);
        }
        let sorted = dir.path().join("sorted.bam");
        let dedup = dir.path().join("dedup.bam");
        for (command, input, output, extra) in [
            ("sort", &output, &sorted, vec!["--order", "template-coordinate"]),
            ("dedup", &sorted, &dedup, vec!["--no-umi", "--verify"]),
        ] {
            let result = Command::new(env!("CARGO_BIN_EXE_fgumi"))
                .arg(command)
                .arg("-i")
                .arg(input)
                .arg("-o")
                .arg(output)
                .args(extra)
                .output()
                .unwrap();
            assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stderr));
        }
        let (_, mut before) = crate::helpers::merge_fixtures::read_raw(&output);
        // `sort` finds no half-mapped template at a cross-first pair's far end, and marks its tc.
        for record in &mut before {
            fgumi_raw_bam::mark_half_mapped_far_end(record, |_| true);
        }
        let (_, after) = crate::helpers::merge_fixtures::read_raw(&dedup);
        let without_mi = |records: Vec<Vec<u8>>| {
            let mut records: Vec<_> = records
                .into_iter()
                .map(|mut r| {
                    fgumi_raw_bam::remove_tag(&mut r, SamTag::MI);
                    r
                })
                .collect();
            records.sort();
            records
        };
        assert_eq!(without_mi(after), without_mi(before));
    }
}

/// Runs `fgumi zipper` on the inputs at `dir` (from [`cross_contig_inputs`]) with `extra`,
/// writing `output`, and returns its stderr.
fn run_zipper_bin(
    inputs: &(std::path::PathBuf, std::path::PathBuf, std::path::PathBuf),
    output: &Path,
    extra: &[&str],
) -> String {
    let (unmapped_bam, mapped_sam, ref_path) = inputs;
    let out = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .env("RUST_LOG", "info")
        .arg("zipper")
        .arg("--input")
        .arg(mapped_sam)
        .arg("--unmapped")
        .arg(unmapped_bam)
        .arg("--reference")
        .arg(ref_path)
        .arg("--output")
        .arg(output)
        .args(["--compression-level", "1"])
        .args(extra)
        .output()
        .expect("run fgumi zipper");
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(out.status.success(), "fgumi zipper {extra:?} failed: {stderr}");
    stderr
}

/// Checks the emitted tag against the requested array or absence.
fn assert_emitted_tc(record: &RecordBuf, expected: Option<[i32; 6]>) {
    use sam::alignment::record_buf::data::field::{Value, value::Array};
    let actual = record.data().get(&SamTag::TC.to_noodles_tag());
    let expected = expected.map(|tc| Value::Array(Array::Int32(tc.to_vec())));
    assert_eq!(actual, expected.as_ref(), "emitted tc for {:?}", record.name());
}

#[rstest::rstest]
#[case::malformed_is_not_absent([0, 500, 0, 1, 700, 16], None)]
#[case::unexpected_joined_is_not_cross_first([0, 807, 1, 1, 201, 6], Some(CROSS_FIRST_TC))]
#[should_panic(expected = "emitted tc")]
fn emitted_tc_assertion_rejects_altered_tags(
    #[case] actual: [i32; 6],
    #[case] expected: Option<[i32; 6]>,
) {
    use sam::alignment::record_buf::data::field::{Value, value::Array};
    let mut record = RecordBuf::default();
    record
        .data_mut()
        .insert(SamTag::TC.to_noodles_tag(), Value::Array(Array::Int32(actual.to_vec())));
    assert_emitted_tc(&record, expected);
}

/// zipper stamps by default: the half-mapped pair takes the "first" `tc` on both records, the
/// cross-contig pair the "cross-first" `tc` on both primaries and its supplementary.
/// `--no-half-mapped-join` stamps neither form (the supplementary keeps its plain `tc`);
/// `--skip-tc-tags` writes no `tc` at all and says so, and with `--no-half-mapped-join` as well it
/// is accepted, as the opt-out is then redundant. Covers the serial path (`--threads 1`) and the
/// chain path (`--threads 4`).
#[rstest::rstest]
#[case::default(&[], Some(HALF_FIRST_TC), Some(CROSS_FIRST_TC), Some(CROSS_FIRST_TC), false)]
#[case::opt_out(&["--no-half-mapped-join"], None, None, Some(CROSS_PLAIN_TC), false)]
#[case::skip_tc_tags(&["--skip-tc-tags"], None, None, None, true)]
#[case::skip_tc_tags_and_opt_out(
    &["--skip-tc-tags", "--no-half-mapped-join"],
    None,
    None,
    None,
    true
)]
fn zipper_stamps_by_default(
    #[case] extra: &[&str],
    #[case] half_tc: Option<[i32; 6]>,
    #[case] cross_primary_tc: Option<[i32; 6]>,
    #[case] cross_supp_tc: Option<[i32; 6]>,
    #[case] logs_skip: bool,
    #[values("1", "4")] threads: &str,
) {
    let temp_dir = TempDir::new().unwrap();
    let inputs = cross_contig_inputs(temp_dir.path());
    let output_bam = temp_dir.path().join("output.bam");
    let mut args = extra.to_vec();
    args.extend(["--threads", threads]);
    let stderr = run_zipper_bin(&inputs, &output_bam, &args);

    assert_eq!(stderr.contains(SKIP_TC_LOG), logs_skip, "skip log line in stderr: {stderr}");
    assert_zipper_preserves_records(&inputs.1, &output_bam);
    let (header, records) = read_name_tc(&output_bam);
    assert!(header.comments().is_empty(), "zipper added a header comment");
    assert_eq!(records.len(), 7);
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let header = reader.read_header().unwrap();
    for record in reader.record_bufs(&header).map(Result::unwrap) {
        let name = record.name().unwrap().to_string();
        let expected = match name.as_str() {
            "full" => None,
            "half" => half_tc,
            "cross" if record.flags().is_supplementary() => cross_supp_tc,
            "cross" => cross_primary_tc,
            other => panic!("unexpected read {other}"),
        };
        assert_emitted_tc(&record, expected);
    }
}

/// After the default zipper and `fgumi sort --order template-coordinate`, chr1 holds the
/// half-mapped pair first, then the cross-contig pair whose lower end is on chr1 (with its
/// supplementary), then the full pair. Without stamping, the full pair would come first and the
/// half-mapped pair last.
#[test]
fn cross_contig_pair_sorts_at_lower_contig_head() {
    let temp_dir = TempDir::new().unwrap();
    let inputs = cross_contig_inputs(temp_dir.path());
    let zipped = temp_dir.path().join("zipped.bam");
    let sorted = temp_dir.path().join("sorted.bam");
    run_zipper_bin(&inputs, &zipped, &[]);

    let status = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["sort", "-i"])
        .arg(&zipped)
        .arg("-o")
        .arg(&sorted)
        .args(["--order", "template-coordinate"])
        .status()
        .expect("run fgumi sort");
    assert!(status.success(), "fgumi sort failed");

    let (_, records) = read_name_tc(&sorted);
    let names: Vec<&str> = records.iter().map(|(n, _)| n.as_str()).collect();
    assert_eq!(names, ["half", "half", "cross", "cross", "cross", "full", "full"]);
    assert_zipper_preserves_records(&inputs.1, &sorted);
}

/// A `tc` the unmapped input carries on a half-mapped template (here a stale "first" form placing
/// it at 9001) never reaches the output's primaries: with `--no-half-mapped-join` or
/// `--skip-tc-tags` they carry no `tc` and sort at the contig's end as they did before stamping;
/// by default they carry this run's stamp and sort first.
#[rstest::rstest]
#[case::default(&[], Some(vec![0, 500, 0, -1, 0, 0]), ["half", "half", "full", "full"])]
#[case::opt_out(&["--no-half-mapped-join"], None, ["full", "full", "half", "half"])]
#[case::skip_tc_tags(&["--skip-tc-tags"], None, ["full", "full", "half", "half"])]
fn test_zipper_replaces_a_stale_tc_on_half_mapped_primaries(
    #[case] extra: &[&str],
    #[case] expected_half_tc: Option<Vec<i32>>,
    #[case] sorted_names: [&str; 4],
) {
    let temp_dir = TempDir::new().unwrap();
    let (unmapped_bam, mapped_sam, ref_path) =
        half_mapped_inputs_with(temp_dir.path(), Some([0, 9001, 0, -1, 0, 0]));
    let zipped = temp_dir.path().join("zipped.bam");
    let sorted = temp_dir.path().join("sorted.bam");
    let mut args = vec![
        "zipper",
        "--input",
        mapped_sam.to_str().unwrap(),
        "--unmapped",
        unmapped_bam.to_str().unwrap(),
        "--reference",
        ref_path.to_str().unwrap(),
        "--output",
        zipped.to_str().unwrap(),
        "--compression-level",
        "1",
    ];
    args.extend_from_slice(extra);
    Zipper::try_parse_from(args).unwrap().execute("fgumi zipper").expect("zipper failed");

    let (_, records) = read_name_tc(&zipped);
    for (name, tc) in records.iter().filter(|(name, _)| name == "half") {
        assert_eq!(tc, &expected_half_tc, "tc of {name}");
    }

    let status = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["sort", "-i"])
        .arg(&zipped)
        .arg("-o")
        .arg(&sorted)
        .args(["--order", "template-coordinate"])
        .status()
        .expect("run fgumi sort");
    assert!(status.success(), "fgumi sort failed");
    let (_, records) = read_name_tc(&sorted);
    let names: Vec<&str> = records.iter().map(|(n, _)| n.as_str()).collect();
    assert_eq!(names, sorted_names);
    assert_zipper_preserves_records(&mapped_sam, &zipped);
    assert_zipper_preserves_records(&mapped_sam, &sorted);
}

/// A pin template: its name, then each record's `(segment flags, ref ID, 0-based position)`.
type PinTemplate = (&'static str, &'static [(u16, i32, i32)]);

/// The cross-contig templates of [`pin_inputs`], R1 and R2 first. Both primaries are mapped;
/// R1 is forward and R2 reverse, and a third record, when present, is a supplementary or
/// secondary.
const PIN_CROSS_CONTIG: [PinTemplate; 4] = [
    ("x00", &[(flags::FIRST_SEGMENT, 0, 200), (flags::LAST_SEGMENT, 1, 400)]),
    (
        "x01",
        &[
            (flags::FIRST_SEGMENT, 1, 300),
            (flags::LAST_SEGMENT, 0, 900),
            (flags::FIRST_SEGMENT | flags::SUPPLEMENTARY, 0, 5000),
        ],
    ),
    (
        "x02",
        &[
            (flags::FIRST_SEGMENT, 0, 700),
            (flags::LAST_SEGMENT, 1, 100),
            (flags::LAST_SEGMENT | flags::SECONDARY, 0, 6000),
        ],
    ),
    (
        "x03",
        &[
            (flags::FIRST_SEGMENT, 1, 50),
            (flags::LAST_SEGMENT, 0, 50),
            (flags::LAST_SEGMENT | flags::SUPPLEMENTARY, 1, 7000),
        ],
    ),
];

/// Inputs for the opt-out pin, on two contigs: 40 templates on chr1 cycling through a full pair,
/// a half-mapped pair with R1 mapped (and a secondary R1), one with R2 mapped, a full pair with a
/// supplementary R1, and a pair with both reads unmapped; then the cross-contig pairs of
/// [`PIN_CROSS_CONTIG`]. Returns `(unmapped_bam, mapped_sam, reference)`.
fn pin_inputs(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf, std::path::PathBuf) {
    let unmapped_bam = dir.join("unmapped.bam");
    let mapped_sam = dir.join("mapped.sam");
    let ref_path = create_two_contig_reference(dir);
    let paired = flags::PAIRED;
    let umis: [&[u8]; 3] = [b"AACC-GGTT", b"ACGT-TTGA", b"CATG-GACT"];
    let names: Vec<String> = (0..40)
        .map(|i| format!("t{i:02}"))
        .chain(PIN_CROSS_CONTIG.iter().map(|(name, _)| (*name).to_string()))
        .collect();

    let mut unmapped = Vec::new();
    for (i, name) in names.iter().enumerate() {
        for seg in [flags::FIRST_SEGMENT, flags::LAST_SEGMENT] {
            let mut b = SamBuilder::new();
            b.read_name(name.as_bytes())
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .flags(paired | seg | flags::UNMAPPED | flags::MATE_UNMAPPED)
                .add_string_tag(SamTag::RX, umis[i % 3]);
            unmapped.push(b.build());
        }
    }
    create_unmapped_bam(&unmapped_bam, &unmapped);

    let record = |name: &str, f: u16, pos: i32| {
        let mut b = SamBuilder::new();
        b.read_name(name.as_bytes()).sequence(b"ACGTACGT").qualities(&[30; 8]).flags(f);
        if f & flags::UNMAPPED == 0 {
            b.ref_id(0).pos(pos).mapq(60).cigar_ops(&[8 << 4]);
        }
        b.build()
    };
    let (r1, r2) = (paired | flags::FIRST_SEGMENT, paired | flags::LAST_SEGMENT);
    let mut mapped = Vec::new();
    for (i, name) in names.iter().take(40).enumerate() {
        let lower = 100 + 50 * i32::try_from(i).unwrap();
        let upper = lower + 200;
        match i % 5 {
            0 | 3 => {
                mapped.push(record(name, r1 | flags::MATE_REVERSE, lower));
                mapped.push(record(name, r2 | flags::REVERSE, upper));
                if i % 5 == 3 {
                    let supp = r1 | flags::MATE_REVERSE | flags::SUPPLEMENTARY;
                    mapped.push(record(name, supp, upper + 3000));
                }
            }
            1 => {
                mapped.push(record(name, r1 | flags::MATE_UNMAPPED, lower));
                mapped.push(record(name, r2 | flags::UNMAPPED, lower));
                mapped.push(record(name, r1 | flags::MATE_UNMAPPED | flags::SECONDARY, upper));
            }
            2 => {
                mapped.push(record(name, r1 | flags::UNMAPPED, upper));
                mapped.push(record(name, r2 | flags::REVERSE | flags::MATE_UNMAPPED, upper));
            }
            _ => {
                mapped.push(record(name, r1 | flags::UNMAPPED | flags::MATE_UNMAPPED, 0));
                mapped.push(record(name, r2 | flags::UNMAPPED | flags::MATE_UNMAPPED, 0));
            }
        }
    }
    for (name, records) in PIN_CROSS_CONTIG {
        for &(seg, ref_id, pos) in records {
            let strand =
                if seg & flags::LAST_SEGMENT == 0 { flags::MATE_REVERSE } else { flags::REVERSE };
            let mut b = SamBuilder::new();
            b.read_name(name.as_bytes())
                .sequence(b"ACGTACGT")
                .qualities(&[30; 8])
                .flags(paired | seg | strand)
                .ref_id(ref_id)
                .pos(pos)
                .mapq(60)
                .cigar_ops(&[8 << 4]);
            mapped.push(b.build());
        }
    }
    create_mapped_sam(&mapped_sam, &two_contig_header(), &mapped);
    (unmapped_bam, mapped_sam, ref_path)
}

/// With `--no-half-mapped-join`, zipper's output (records and header, without `@PG`) is
/// byte-identical to the output before stamping was added (`fa142b46f`), on the serial path and
/// the chain path. The expected digest was produced once by that build of `fgumi zipper` on these
/// exact inputs.
#[rstest::rstest]
#[case::serial("1")]
#[case::chain("4")]
fn opt_out_output_is_byte_identical_to_the_pre_join_fixture(#[case] threads: &str) {
    let temp_dir = TempDir::new().unwrap();
    let (unmapped_bam, mapped_sam, ref_path) = pin_inputs(temp_dir.path());
    let output_bam = temp_dir.path().join("output.bam");
    Zipper::try_parse_from([
        "zipper",
        "--input",
        mapped_sam.to_str().unwrap(),
        "--unmapped",
        unmapped_bam.to_str().unwrap(),
        "--reference",
        ref_path.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--threads",
        threads,
        "--no-half-mapped-join",
    ])
    .unwrap()
    .execute("fgumi zipper")
    .expect("zipper failed");
    let bytes = decompressed_records_without_pg(&output_bam);
    assert_eq!(
        (bytes.len(), fnv1a(&bytes)),
        BASE_ZIPPER_DIGEST,
        "output differs from the output before stamping was added (fa142b46f)"
    );
}

/// `(length, FNV-1a)` of the base (`fa142b46f`) zipper's decompressed output (without
/// `@PG`) for the inputs above.
const BASE_ZIPPER_DIGEST: (usize, u64) = (8_626, 0xaa71_6655_01ff_d13d);

/// Returns `header` with the `@CO` lines `comments` appended.
fn with_comments(header: &sam::Header, comments: &[&str]) -> sam::Header {
    let mut header = header.clone();
    for comment in comments {
        header.comments_mut().push((*comment).into());
    }
    header
}

/// zipper copies the unmapped input's `@CO` lines, then the mapped input's, unchanged and in
/// order, and adds none of its own, with or without stamping. A leftover
/// `fgumi:half-mapped-first` line (written by earlier builds of this feature) passes through like
/// any other comment.
#[rstest::rstest]
fn zipper_passes_header_comments_through(
    #[values(&[][..], &["--no-half-mapped-join"][..])] extra: &[&str],
    #[values("1", "4")] threads: &str,
) {
    let temp_dir = TempDir::new().unwrap();
    let (unmapped_bam, mapped_sam, ref_path) = half_mapped_inputs_with(temp_dir.path(), None);
    let unmapped_comments = ["unmapped one", "fgumi:half-mapped-first"];
    let mapped_comments = ["mapped one", "mapped two"];

    let mut reader = bam::io::Reader::new(fs::File::open(&unmapped_bam).unwrap());
    let header = reader.read_header().unwrap();
    let records: Vec<RecordBuf> = reader.record_bufs(&header).map(Result::unwrap).collect();
    let header = with_comments(&header, &unmapped_comments);
    let mut writer = bam::io::Writer::new(fs::File::create(&unmapped_bam).unwrap());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_alignment_record(&header, record).unwrap();
    }
    // Close the file before zipper reads it.
    writer.finish(&header).unwrap();
    drop(writer);

    let mut reader =
        sam::io::Reader::new(std::io::BufReader::new(fs::File::open(&mapped_sam).unwrap()));
    let header = reader.read_header().unwrap();
    let records: Vec<RecordBuf> = reader.record_bufs(&header).map(Result::unwrap).collect();
    let header = with_comments(&header, &mapped_comments);
    let mut writer = sam::io::Writer::new(fs::File::create(&mapped_sam).unwrap());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_alignment_record(&header, record).unwrap();
    }
    drop(writer);

    let output_bam = temp_dir.path().join("output.bam");
    run_zipper_bin(
        &(unmapped_bam, mapped_sam, ref_path),
        &output_bam,
        &[extra, &["--threads", threads][..]].concat(),
    );
    let (header, records) = read_name_tc(&output_bam);
    let comments: Vec<String> = header.comments().iter().map(ToString::to_string).collect();
    assert_eq!(comments, [unmapped_comments, mapped_comments].concat());
    assert_eq!(records.len(), 4);
}

/// The sort-order warning follows what each input's header declares, on both the
/// serial (`--threads 1`) and chain (`--threads 4`) paths. The unmapped file must
/// declare that it is sorted or grouped by read name. The mapped file, whose header
/// comes from the aligner, is only reported when it declares a conflicting order.
#[rstest]
#[case::both_queryname("SO:queryname", "SO:queryname", &[])]
#[case::both_query_grouped("SO:unsorted\tGO:query", "SO:unsorted\tGO:query", &[])]
#[case::aligner_header_unsorted("SO:unsorted\tGO:query", "SO:unsorted", &[])]
#[case::aligner_header_without_order("SO:unsorted\tGO:query", "", &[])]
#[case::unmapped_unsorted("SO:unsorted", "SO:unsorted", &["unmapped"])]
#[case::unmapped_coordinate("SO:coordinate", "SO:queryname", &["unmapped"])]
#[case::mapped_coordinate("SO:queryname", "SO:coordinate", &["mapped"])]
#[case::both_coordinate_go_query("SO:coordinate\tGO:query", "SO:coordinate\tGO:query", &["unmapped", "mapped"])]
fn test_zipper_sort_order_warning(
    #[case] unmapped_order: &str,
    #[case] mapped_order: &str,
    #[case] expected_warned: &[&str],
    #[values("1", "4")] threads: &str,
) {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let mapped_bam = temp_dir.path().join("mapped.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());

    let header_from = |order: &str, rest: &str| -> sam::Header {
        let separator = if order.is_empty() { "" } else { "\t" };
        format!("@HD\tVN:1.6{separator}{order}\n{rest}").parse().expect("valid SAM header")
    };
    let mut unmapped = SamBuilder::new();
    unmapped
        .read_name(b"read1")
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        .flags(flags::UNMAPPED)
        .add_string_tag(SamTag::RX, b"AACCGGTT");
    write_bam(&unmapped_bam, &header_from(unmapped_order, ""), &[unmapped.build()]);
    let mut mapped = SamBuilder::new();
    mapped
        .read_name(b"read1")
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        .ref_id(0)
        .pos(99)
        .mapq(60)
        .cigar_ops(&[8 << 4]); // 8M
    let mapped_header = header_from(mapped_order, "@SQ\tSN:chr1\tLN:10000\n");
    write_bam(&mapped_bam, &mapped_header, &[mapped.build()]);

    let output = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .env("RUST_LOG", "info")
        .arg("zipper")
        .arg("--input")
        .arg(&mapped_bam)
        .arg("--unmapped")
        .arg(&unmapped_bam)
        .arg("--reference")
        .arg(&ref_path)
        .arg("--output")
        .arg(&output_bam)
        .args(["--threads", threads])
        .output()
        .expect("failed to run fgumi zipper");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "zipper failed:\n{stderr}");

    let warned: Vec<&str> = ["unmapped", "mapped"]
        .into_iter()
        .filter(|name| {
            stderr.lines().any(|line| {
                line.contains("WARN")
                    && line.contains(&format!(" {name} file "))
                    && line.contains("sorted or grouped by read name")
            })
        })
        .collect();
    assert_eq!(warned, expected_warned, "unexpected sort-order warnings:\n{stderr}");
    assert_eq!(
        stderr.matches("your output may be incorrect").count(),
        expected_warned.len(),
        "unexpected number of sort-order warnings:\n{stderr}"
    );
}

/// `runall --start-from align` applies the same check to its unmapped input. The
/// stand-in aligner drains its input, then prints one aligned read.
#[rstest]
#[case::query_grouped("SO:unsorted\tGO:query", 0)]
#[case::unsorted("SO:unsorted", 1)]
#[case::coordinate("SO:coordinate", 1)]
fn test_runall_align_sort_order_warning(#[case] order: &str, #[case] expected_warnings: usize) {
    let temp_dir = TempDir::new().unwrap();
    let unmapped_bam = temp_dir.path().join("unmapped.bam");
    let output_bam = temp_dir.path().join("output.bam");
    let ref_path = create_test_reference(temp_dir.path());
    let header: sam::Header = format!("@HD\tVN:1.6\t{order}\n").parse().expect("valid SAM header");
    let mut unmapped = SamBuilder::new();
    unmapped
        .read_name(b"read1")
        .sequence(b"ACGTACGT")
        .qualities(&[30; 8])
        .flags(flags::UNMAPPED)
        .add_string_tag(SamTag::RX, b"AACCGGTT");
    write_bam(&unmapped_bam, &header, &[unmapped.build()]);

    let aligner = r"cat > /dev/null; printf '@SQ\tSN:chr1\tLN:10000\nread1\t0\tchr1\t100\t60\t8M\t*\t0\t0\tACGTACGT\t????????\n' # {ref}";
    let output = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .env("RUST_LOG", "info")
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
    assert!(output.status.success(), "runall failed:\n{stderr}");

    let warnings = stderr
        .lines()
        .filter(|line| {
            line.contains("WARN")
                && line.contains(" unmapped file ")
                && line.contains("sorted or grouped by read name")
        })
        .count();
    assert_eq!(warnings, expected_warnings, "unexpected sort-order warnings:\n{stderr}");
}

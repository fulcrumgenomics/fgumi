//! End-to-end CLI tests for the zipper command.
//!
//! These tests invoke `Zipper::execute()` in-process, except
//! `test_zipper_bam_stdin_input`, which exercises the `std::io::stdin()` pipe
//! path inside zipper and only exists at the process boundary.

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
use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};
use tempfile::TempDir;

use crate::helpers::bam_generator::{create_minimal_header, create_test_reference, to_record_buf};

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

/// One record of the split-pair fixtures: unmapped with an `RX` of `rx` if `pos` is `None`, else
/// aligned 8M at `pos` (0-based) with any extra `tags`.
fn split_fixture_record(
    name: &[u8],
    flag: u16,
    pos: Option<i32>,
    rx: &[u8],
    tags: &[(SamTag, &[u8])],
) -> RawRecord {
    let mut b = SamBuilder::new();
    b.read_name(name).sequence(b"ACGTACGT").qualities(&[30; 8]).flags(flag);
    match pos {
        Some(pos) => {
            b.ref_id(0).pos(pos).mapq(60).cigar_ops(&[8 << 4]);
        }
        None => {
            b.add_string_tag(SamTag::RX, rx);
        }
    }
    for (tag, value) in tags {
        b.add_string_tag(*tag, value);
    }
    b.build()
}

/// Runs the `fgumi zipper` binary on `unmapped` and `mapped` and returns, for each output record,
/// its name, flags without the proper-pair bit, and `RX`, with the run's log.
fn zip_records(
    unmapped: &[RawRecord],
    mapped: &[RawRecord],
    threads: &str,
) -> (Vec<(String, u16, Option<String>)>, String) {
    let dir = TempDir::new().unwrap();
    let (unmapped_bam, mapped_sam, output_bam) =
        (dir.path().join("u.bam"), dir.path().join("m.sam"), dir.path().join("out.bam"));
    let reference = create_test_reference(dir.path());
    create_unmapped_bam(&unmapped_bam, unmapped);
    create_mapped_sam(&mapped_sam, &create_minimal_header("chr1", 10000), mapped);
    let args = [
        "zipper",
        "--input",
        mapped_sam.to_str().unwrap(),
        "--unmapped",
        unmapped_bam.to_str().unwrap(),
        "--reference",
        reference.to_str().unwrap(),
        "--output",
        output_bam.to_str().unwrap(),
        "--threads",
        threads,
    ];
    let log = crate::helpers::cli::run_args_and_capture_logs(
        &args.iter().map(std::ffi::OsStr::new).collect::<Vec<_>>(),
    );
    let mut reader = bam::io::Reader::new(fs::File::open(&output_bam).unwrap());
    let header = reader.read_header().unwrap();
    let records = reader
        .record_bufs(&header)
        .map(|r| {
            let r = r.unwrap();
            let rx = match r.data().get(&Tag::from(SamTag::RX)) {
                Some(noodles::sam::alignment::record_buf::data::field::Value::String(rx)) => {
                    Some(rx.to_string())
                }
                _ => None,
            };
            (r.name().unwrap().to_string(), r.flags().bits() & !flags::PROPER_PAIR, rx)
        })
        .collect();
    (records, log)
}

const R1: u16 = flags::PAIRED | flags::FIRST_SEGMENT;
const R2: u16 = flags::PAIRED | flags::LAST_SEGMENT;
const UNMAPPED_R1: u16 = R1 | flags::UNMAPPED | flags::MATE_UNMAPPED;
const UNMAPPED_R2: u16 = R2 | flags::UNMAPPED | flags::MATE_UNMAPPED;

/// An unpaired read and pairs in one input, one pair aligned by `bwa mem -p` as two unpaired
/// reads because a chunk boundary fell between its reads, are merged on both execution paths:
/// the split pair as two unpaired reads, as `runall` merges it, with one warning that counts it.
/// A supplementary record of the first read, written after the second read, keeps the first
/// read's tags because its `SA` tag points to the first read.
#[rstest::rstest]
fn test_zipper_merges_a_pair_the_aligner_split_into_unpaired_reads(
    #[values("1", "4")] threads: &str,
) {
    let rec = split_fixture_record;
    let unmapped = [
        rec(b"frag", flags::UNMAPPED, None, b"FFFF", &[]),
        rec(b"split", UNMAPPED_R1, None, b"AAAA", &[]),
        rec(b"split", UNMAPPED_R2, None, b"CCCC", &[]),
        rec(b"pair", UNMAPPED_R1, None, b"GGGG", &[]),
        rec(b"pair", UNMAPPED_R2, None, b"GGGG", &[]),
    ];
    let supplementary = flags::SUPPLEMENTARY;
    let mapped = [
        rec(b"frag", 0, Some(99), b"", &[]),
        rec(b"split", 0, Some(99), b"", &[]),
        rec(b"split", flags::REVERSE, Some(299), b"", &[]),
        rec(b"split", supplementary, Some(599), b"", &[(SamTag::SA, b"chr1,100,+,8M,60,0;")]),
        rec(b"pair", R1 | flags::MATE_REVERSE, Some(99), b"", &[]),
        rec(b"pair", R2 | flags::REVERSE, Some(299), b"", &[]),
    ];
    let (records, log) = zip_records(&unmapped, &mapped, threads);
    let rx = |rx: &str| Some(rx.to_string());
    let expected = [
        ("frag", 0, rx("FFFF")),
        ("split", 0, rx("AAAA")),
        ("split", supplementary, rx("AAAA")),
        ("split", flags::REVERSE, rx("CCCC")),
        ("pair", R1 | flags::MATE_REVERSE, rx("GGGG")),
        ("pair", R2 | flags::REVERSE, rx("GGGG")),
    ]
    .map(|(name, flags, rx)| (name.to_string(), flags, rx));
    assert_eq!(records, expected);
    assert_eq!(log.matches("1 pairs were aligned as two unpaired reads").count(), 1, "{log}");
}

/// A pair of which the aligner wrote only one read, unpaired, is merged as before: the one read,
/// with no other written and no split-pair warning.
#[rstest::rstest]
fn test_zipper_does_not_split_a_pair_with_one_read_aligned(#[values("1", "4")] threads: &str) {
    let rec = split_fixture_record;
    let unmapped = [
        rec(b"one", UNMAPPED_R1, None, b"AAAA", &[]),
        rec(b"one", UNMAPPED_R2, None, b"AAAA", &[]),
        rec(b"next", UNMAPPED_R1, None, b"CCCC", &[]),
        rec(b"next", UNMAPPED_R2, None, b"CCCC", &[]),
    ];
    let mapped = [
        rec(b"one", 0, Some(99), b"", &[]),
        rec(b"next", R1 | flags::MATE_REVERSE, Some(99), b"", &[]),
        rec(b"next", R2 | flags::REVERSE, Some(299), b"", &[]),
    ];
    let (records, log) = zip_records(&unmapped, &mapped, threads);
    let names: Vec<_> = records.iter().map(|(name, _, _)| name.as_str()).collect();
    assert_eq!(names, ["one", "next", "next"]);
    assert!(!log.contains("pairs were aligned as two unpaired reads"), "{log}");
}

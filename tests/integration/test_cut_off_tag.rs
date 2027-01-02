//! `group` and `dedup` on a BAM whose read has a broken tag where the new `MI` goes.
//!
//! The commands must stop and name the read and the tag. Writing the record anyway
//! would leave that read without its molecule ID in output that looks complete.

use crate::helpers::bam_generator::create_minimal_header;
use crate::helpers::cutover::{current_bin, run_in};
use crate::helpers::merge_fixtures::{read_raw, write_raw_bam};
use fgumi_raw_bam::{SamBuilder, SamTag, aux_data_slice, find_string_tag, flags, testutil};
use rstest::rstest;
use std::path::Path;
use tempfile::TempDir;

/// One end of a proper pair, its raw aux block ending in `tail`.
fn read(name: &[u8], first: bool, pos: i32, mate_pos: i32, tail: &[u8]) -> Vec<u8> {
    let (end, strand) = if first {
        (flags::FIRST_SEGMENT, flags::MATE_REVERSE)
    } else {
        (flags::LAST_SEGMENT, flags::REVERSE)
    };
    let mut b = SamBuilder::new();
    b.read_name(name)
        .flags(flags::PAIRED | flags::PROPER_PAIR | end | strand)
        .ref_id(0)
        .pos(pos)
        .mapq(60)
        .cigar_ops(&[testutil::encode_op(0, 10)])
        .sequence(b"ACGTACGTAC")
        .qualities(&[30; 10])
        .mate_ref_id(0)
        .mate_pos(mate_pos)
        .template_length(if first { 110 } else { -110 })
        .add_string_tag(SamTag::RX, b"ACGT")
        .add_string_tag(SamTag::MC, b"10M")
        .add_int_tag(SamTag::MQ, 60);
    let mut record = b.build().into_inner();
    record.extend_from_slice(tail);
    record
}

/// Runs `command` on two pairs, the first read of `q1` carrying `tail`.
fn run(command: &str, dir: &Path, tail: &[u8]) -> std::process::Output {
    let records = [
        read(b"q1", true, 100, 200, tail),
        read(b"q1", false, 200, 100, b""),
        read(b"q2", true, 500, 600, b""),
        read(b"q2", false, 600, 500, b""),
    ];
    write_raw_bam(&dir.join("in.bam"), &create_minimal_header("chr1", 10_000), &records);
    run_in(
        &current_bin(),
        dir,
        &[command, "--input", "in.bam", "--output", "out.bam", "--strategy", "identity"],
        &[],
    )
}

/// A read whose last tag is cut off fails the command with the read and the tag, whether
/// the tag is the `MI` being replaced or another one a new `MI` would be written after.
#[rstest]
#[case::integer_mi(b"MIi\x01\x02", "MI")]
#[case::string_mi(b"MIZ12", "MI")]
#[case::other_tag(b"XXi\x01\x02", "XX")]
fn test_cut_off_tag_fails_the_command(
    #[case] tail: &[u8],
    #[case] tag: &str,
    #[values("group", "dedup")] command: &str,
) {
    let dir = TempDir::new().expect("tempdir");

    let output = run(command, dir.path(), tail);

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "{command} must fail:\n{stderr}");
    let expected = format!(
        "Read 'q1': the {tag} tag is cut off at the end of the record. The input BAM is corrupt."
    );
    assert!(stderr.contains(&expected), "expected {expected:?} in:\n{stderr}");
    assert!(!stderr.contains("panicked"), "{command} must not panic:\n{stderr}");
}

/// A complete integer `MI` is not broken: it is replaced with the string molecule ID.
#[rstest]
fn test_complete_integer_mi_is_replaced(#[values("group", "dedup")] command: &str) {
    let dir = TempDir::new().expect("tempdir");
    let tail = [b"MIi", &100_000i32.to_le_bytes()[..]].concat();

    let output = run(command, dir.path(), &tail);

    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let (_, records) = read_raw(&dir.path().join("out.bam"));
    let mis: Vec<_> = records
        .iter()
        .map(|r| (fgumi_raw_bam::read_name(r), find_string_tag(aux_data_slice(r), SamTag::MI)))
        .collect();
    let mi_of = |name: &[u8]| -> Vec<_> {
        mis.iter().filter(|(n, _)| *n == name).map(|(_, mi)| *mi).collect()
    };
    let (q1, q2) = (mi_of(b"q1"), mi_of(b"q2"));
    assert_eq!((q1.len(), q2.len()), (2, 2));
    assert!(q1[0].is_some() && q1[0] == q1[1], "both q1 mates share a string MI: {q1:?}");
    assert!(q2[0].is_some() && q2[0] == q2[1], "both q2 mates share a string MI: {q2:?}");
    assert_ne!(q1[0], q2[0]);
}

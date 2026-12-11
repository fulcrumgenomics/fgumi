//! Coordinate-policy changes preserve reads and consistently determine molecular families.

use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsString;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use clap::Parser;
use fgumi_lib::commands::command::Command as FgumiCommand;
use fgumi_lib::commands::group::GroupReadsByUmi;
use fgumi_lib::commands::sort::Sort;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record_buf::data::field::Value;
use rstest::rstest;
use tempfile::TempDir;

/// R1 and R2 starts shared by both templates unless a case moves them.
const STARTS: [[u32; 2]; 2] = [[100, 200], [100, 200]];

/// Two FR pairs, A (`baseline`) and B (`clipped`), with `[R1, R2]` CIGARs and the
/// `[R1, R2]` alignment starts in `starts` (A first).
fn input_sam(
    dir: &Path,
    baseline: [&str; 2],
    clipped: [&str; 2],
    starts: [[u32; 2]; 2],
) -> PathBuf {
    let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n");
    for ((name, cigars), [r1, r2]) in [("A", baseline), ("B", clipped)].into_iter().zip(starts) {
        for (flag, pos, cigar, mate_pos, mate_cigar) in
            [(99, r1, cigars[0], r2, cigars[1]), (147, r2, cigars[1], r1, cigars[0])]
        {
            let ops = fgumi_raw_bam::parse_cigar_string_ops(cigar).expect("valid CIGAR");
            let len = fgumi_raw_bam::query_length_from_cigar(&ops);
            writeln!(
                sam,
                "{name}\t{flag}\tchr1\t{pos}\t60\t{cigar}\t=\t{mate_pos}\t0\t{}\t{}\tMC:Z:{mate_cigar}\tRX:Z:AAA",
                "A".repeat(len),
                "I".repeat(len),
            )
            .unwrap();
        }
    }
    let path = dir.join("input.sam");
    std::fs::write(&path, sam).unwrap();
    path
}

/// Compare every SAM field, preserving multiplicities but ignoring order and assigned MI.
fn records_without_mi(sam: &str) -> Vec<Vec<String>> {
    let mut records: Vec<_> = sam
        .lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| {
            let mut fields: Vec<String> = line.split('\t').map(str::to_owned).collect();
            let mut tags: Vec<_> = fields
                .split_off(11)
                .into_iter()
                .filter(|field| !field.starts_with("MI:"))
                .collect();
            tags.sort();
            fields.extend(tags);
            fields
        })
        .collect();
    records.sort();
    records
}

fn verify_and_group(original_sam: &Path, input: &Path, output: &Path, include_hard_clips: bool) {
    let mut verify_args: Vec<OsString> = vec![
        "sort".into(),
        "-i".into(),
        input.into(),
        "--verify".into(),
        "--order".into(),
        "template-coordinate".into(),
    ];
    if include_hard_clips {
        verify_args.push("--include-hard-clips".into());
    }
    Sort::try_parse_from(verify_args).unwrap().execute("fgumi sort").unwrap();
    let mut group_args: Vec<OsString> = vec![
        "group".into(),
        "-i".into(),
        input.into(),
        "-o".into(),
        output.into(),
        "--strategy".into(),
        "identity".into(),
        "--edits".into(),
        "0".into(),
        "--threads".into(),
        "1".into(),
        "--verify".into(),
    ];
    if include_hard_clips {
        group_args.push("--include-hard-clips".into());
    }
    GroupReadsByUmi::try_parse_from(group_args).unwrap().execute("fgumi group").unwrap();
    let (header, records) = crate::helpers::read_bam_output(output);
    let mut molecules: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for record in &records {
        let name = record.name().expect("read name").to_string();
        let mi = match record.data().get(&fgumi_raw_bam::SamTag::MI.to_noodles_tag()) {
            Some(Value::String(mi)) => mi.to_string(),
            other => panic!("expected assigned MI tag, got {other:?}"),
        };
        molecules.entry(name).or_default().insert(mi);
    }
    assert_eq!(molecules.len(), 2, "{molecules:?}");
    assert!(molecules.values().all(|mis| mis.len() == 1), "a template split: {molecules:?}");
    let mis: Vec<_> = molecules.values().flatten().collect();
    assert_eq!(
        mis[0] == mis[1],
        !include_hard_clips,
        "the two templates share a molecule only under soft-only coordinates: {molecules:?}"
    );
    let mut writer = noodles::sam::io::Writer::new(Vec::new());
    for record in &records {
        writer.write_alignment_record(&header, record).unwrap();
    }
    let actual = String::from_utf8(writer.into_inner()).unwrap();
    let original = std::fs::read_to_string(original_sam).unwrap();
    assert_eq!(
        records_without_mi(&actual),
        records_without_mi(&original),
        "sort and group must preserve both original templates and their alignment data"
    );
}

// The `*_soft_only` cases differ in POS so that only counting B's soft clips gives
// both templates one 5' start (95 forward, 214 reverse).
#[rstest]
#[case::forward_hard(["10M", "10M"], ["5H10M", "10M"], STARTS)]
#[case::reverse_hard(["10M", "10M"], ["10M", "10M5H"], STARTS)]
#[case::forward_mixed(["5S10M", "10M"], ["10H5S10M", "10M"], STARTS)]
#[case::reverse_mixed(["10M", "10M5S"], ["10M", "10M5S10H"], STARTS)]
#[case::forward_soft_only(["10M", "10M"], ["10H5S10M", "10M"], [[95, 200], [100, 200]])]
#[case::reverse_soft_only(["10M", "10M"], ["10M", "10M5S10H"], [[100, 205], [100, 200]])]
fn molecular_hard_clips_sort_and_group(
    #[case] baseline: [&str; 2],
    #[case] clipped: [&str; 2],
    #[case] starts: [[u32; 2]; 2],
    #[values(false, true)] include_hard_clips: bool,
) {
    let dir = TempDir::new().unwrap();
    let input = input_sam(dir.path(), baseline, clipped, starts);
    let sorted = dir.path().join("sorted.bam");
    let mut args: Vec<OsString> = vec![
        "sort".into(),
        "-i".into(),
        input.as_os_str().into(),
        "-o".into(),
        sorted.clone().into(),
        "--order".into(),
        "template-coordinate".into(),
        "--threads".into(),
        "1".into(),
    ];
    if include_hard_clips {
        args.push("--include-hard-clips".into());
    }
    Sort::try_parse_from(args).unwrap().execute("fgumi sort").unwrap();
    verify_and_group(&input, &sorted, &dir.path().join("grouped.bam"), include_hard_clips);
}

// The `*_soft_only` cases differ in POS so that only counting B's soft clips gives
// both templates one 5' start (95 forward, 214 reverse).
#[rstest]
#[case::forward_hard(["10M", "10M"], ["5H10M", "10M"], STARTS)]
#[case::reverse_hard(["10M", "10M"], ["10M", "10M5H"], STARTS)]
#[case::forward_mixed(["5S10M", "10M"], ["10H5S10M", "10M"], STARTS)]
#[case::reverse_mixed(["10M", "10M5S"], ["10M", "10M5S10H"], STARTS)]
#[case::forward_soft_only(["10M", "10M"], ["10H5S10M", "10M"], [[95, 200], [100, 200]])]
#[case::reverse_soft_only(["10M", "10M"], ["10M", "10M5S10H"], [[100, 205], [100, 200]])]
#[ignore = "requires samtools 1.23.2 or later"]
fn molecular_hard_clips_accept_samtools_order(
    #[case] baseline: [&str; 2],
    #[case] clipped: [&str; 2],
    #[case] starts: [[u32; 2]; 2],
) {
    let version = Command::new("samtools").arg("--version").output().expect("samtools available");
    assert!(version.status.success());
    let version = String::from_utf8_lossy(&version.stdout);
    let version = version.split_whitespace().nth(1).expect("samtools version");
    let mut fields = version
        .split('.')
        .map(|s| s.split(|c: char| !c.is_ascii_digit()).next().unwrap().parse::<u32>().unwrap());
    let parsed = (fields.next().unwrap(), fields.next().unwrap_or(0), fields.next().unwrap_or(0));
    if parsed < (1, 23, 2) {
        eprintln!("skipping hard-clip interoperability test: samtools {version} predates 1.23.2");
        return;
    }
    let dir = TempDir::new().unwrap();
    let input = input_sam(dir.path(), baseline, clipped, starts);
    let sorted = dir.path().join("samtools.bam");
    let result = Command::new("samtools")
        .arg("sort")
        .arg("--template-coordinate")
        .arg("-o")
        .arg(&sorted)
        .arg(&input)
        .output()
        .unwrap();
    assert!(result.status.success(), "{}", String::from_utf8_lossy(&result.stderr));
    verify_and_group(&input, &sorted, &dir.path().join("grouped.bam"), false);
}

//! `group` and `dedup` key a half-mapped template (one primary mapped, its mate unmapped) at its
//! mapped end, as `fgumi sort` keys it, whichever of its two primaries comes first. The unmapped
//! read's `MC` gives that end, so a read without it stops both.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use fgumi_lib::sam::SamTag;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record_buf::data::field::Value;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::cli::{run_and_capture_logs, run_args_and_capture_logs, utf8_path as p};
use crate::helpers::read_bam_output;

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n\
                      @SQ\tSN:chr1\tLN:1000000\n\
                      @RG\tID:A\tSM:s\tLB:l1\n";

/// A half-mapped template on chr1: its reads are 10 bases long, the mapped one with `cigar`.
#[derive(Debug, Clone, Copy)]
struct Half {
    name: &'static str,
    /// Whether R1 (rather than R2) is mapped.
    r1_mapped: bool,
    /// Whether the mapped read is reverse.
    reverse: bool,
    /// The 1-based leftmost position of the mapped read, where the unmapped read is placed.
    pos: u32,
    cigar: &'static str,
    umi: &'static str,
    /// Whether the unmapped read carries `MC` (and `MQ`).
    mc: bool,
}

/// A half-mapped template with an unclipped `10M` mapped read.
const fn half(
    name: &'static str,
    r1_mapped: bool,
    reverse: bool,
    pos: u32,
    umi: &'static str,
    mc: bool,
) -> Half {
    Half { name, r1_mapped, reverse, pos, cigar: "10M", umi, mc }
}

/// The SAM text of `templates`, each written with its mapped read first.
fn templates_sam(templates: &[Half]) -> String {
    let mut sam = HEADER.to_string();
    for t in templates {
        let (mapped_flag, unmapped_flag) = match (t.r1_mapped, t.reverse) {
            (true, false) => (73, 133),
            (true, true) => (89, 165),
            (false, false) => (137, 69),
            (false, true) => (153, 101),
        };
        let mc = if t.mc { format!("\tMC:Z:{}\tMQ:i:60", t.cigar) } else { String::new() };
        for (flag, mapq, cigar, tags) in
            [(mapped_flag, 60, t.cigar, String::new()), (unmapped_flag, 0, "*", mc)]
        {
            writeln!(
                sam,
                "{name}\t{flag}\tchr1\t{pos}\t{mapq}\t{cigar}\tchr1\t{pos}\t0\tACGTACGTAC\t\
                 IIIIIIIIII\tRG:Z:A\tRX:Z:{umi}{tags}",
                name = t.name,
                pos = t.pos,
                umi = t.umi
            )
            .unwrap();
        }
    }
    sam
}

/// Sorts `sam` by template coordinate with `fgumi sort`.
pub(crate) fn sorted(dir: &TempDir, sam: &str) -> PathBuf {
    let (unsorted, sorted) = (dir.path().join("in.sam"), dir.path().join("sorted.bam"));
    fs::write(&unsorted, sam).unwrap();
    run_args_and_capture_logs(
        &["sort", "-i", p(&unsorted), "-o", p(&sorted), "--order", "template-coordinate"]
            .map(std::ffi::OsStr::new),
    );
    sorted
}

/// Writes `input` to `output` with the records of each template together, in the order its first
/// record has, and its R1 first, as `group` writes them.
fn r1_first(input: &Path, output: &Path) {
    let mut reader =
        noodles::bam::io::Reader::new(std::io::BufReader::new(fs::File::open(input).unwrap()));
    let header = reader.read_header().unwrap();
    let mut templates: Vec<Vec<RecordBuf>> = Vec::new();
    for record in reader.record_bufs(&header) {
        let record = record.unwrap();
        match templates.iter_mut().find(|t| t[0].name() == record.name()) {
            Some(template) => template.push(record),
            None => templates.push(vec![record]),
        }
    }
    let mut writer = noodles::bam::io::Writer::new(fs::File::create(output).unwrap());
    writer.write_header(&header).unwrap();
    for mut template in templates {
        template.sort_by_key(|r| !r.flags().is_first_segment());
        for record in &template {
            writer.write_alignment_record(&header, record).unwrap();
        }
    }
    writer.try_finish().unwrap();
}

/// The names of the templates of `path` in the order of their first record, each with whether its
/// unmapped read comes first.
pub(crate) fn read_orders(path: &Path) -> Vec<(String, bool)> {
    let mut orders: Vec<(String, bool)> = Vec::new();
    for record in read_bam_output(path).1 {
        let name = record.name().expect("a name").to_string();
        if !orders.iter().any(|(n, _)| *n == name) {
            orders.push((name, record.flags().is_unmapped()));
        }
    }
    orders
}

/// The whole `MI` of each template in `path`, strand suffix included, which all its records agree
/// on.
fn full_mi_by_template(path: &Path) -> BTreeMap<String, String> {
    let mut mis: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for record in read_bam_output(path).1 {
        let name = record.name().expect("a name").to_string();
        let mi = match record.data().get(&SamTag::MI.to_noodles_tag()) {
            Some(Value::String(mi)) => mi.to_string(),
            other => panic!("{name}: no string MI: {other:?}"),
        };
        mis.entry(name).or_default().insert(mi);
    }
    mis.into_iter()
        .map(|(name, mis)| {
            assert_eq!(mis.len(), 1, "{name}: its records disagree on MI: {mis:?}");
            (name, mis.into_iter().next().unwrap())
        })
        .collect()
}

/// The molecule (`MI` without its `/A` or `/B` suffix) of each template in `path`, whose records
/// agree on the whole `MI`.
pub(crate) fn mi_by_template(path: &Path) -> BTreeMap<String, String> {
    full_mi_by_template(path)
        .into_iter()
        .map(|(name, mi)| (name, mi.split('/').next().unwrap().to_string()))
        .collect()
}

/// Checks that templates `a` and `b` of `path` are the two strands of one duplex molecule: one
/// base `MI`, one with the suffix `/A` and the other `/B` (whichever has which).
pub(crate) fn assert_two_strands_of_one_molecule(path: &Path, a: &str, b: &str) {
    let mis = full_mi_by_template(path);
    let (a, b) = [a, b].map(|name| mis[name].split_once('/').expect("a strand suffix")).into();
    assert_eq!(a.0, b.0, "{mis:?}");
    assert_eq!(BTreeSet::from([a.1, b.1]), BTreeSet::from(["A", "B"]), "{mis:?}");
}

/// An R2-mapped template (`u`) and an R1-mapped one (`v`) with one mapped end and complementary
/// UMIs are one duplex molecule under `--strategy paired` (`group` and `dedup` alike), whichever
/// of their primaries comes first: as `fgumi sort` writes them, and with each template's R1 first,
/// as `group` writes them (so `u`'s unmapped read is first).
#[rstest]
fn templates_at_one_mapped_end_are_one_molecule_whatever_their_read_order(
    #[values(false, true)] reverse: bool,
    #[values("group", "dedup")] command: &str,
    #[values(false, true)] r1_first_order: bool,
) {
    let dir = TempDir::new().unwrap();
    let templates = [
        half("u", false, reverse, 301, "CCCC-AAAA", true),
        half("v", true, reverse, 301, "AAAA-CCCC", true),
    ];
    let mut input = sorted(&dir, &templates_sam(&templates));
    if r1_first_order {
        let rewritten = dir.path().join("r1_first.bam");
        r1_first(&input, &rewritten);
        input = rewritten;
        let orders = read_orders(&input);
        assert!(orders.contains(&("u".to_string(), true)), "{orders:?}");
        assert!(orders.contains(&("v".to_string(), false)), "{orders:?}");
    }
    let output = dir.path().join("out.bam");
    run_and_capture_logs(command, &input, &output, &["--strategy", "paired"]);
    assert_eq!(read_bam_output(&output).1.len(), 4, "every record is written");
    assert_two_strands_of_one_molecule(&output, "u", "v");
}

/// An unmapped read without `MC` whose mate is mapped stops `group` and `dedup` with an error that
/// names it and `fgumi zipper`, whether the sort left its mate next to it or put another template
/// between them (`split`).
#[rstest]
#[case::forward(&[half("b", true, false, 5000, "CCCC-CCCC", false)], false)]
#[case::reverse(&[half("b", false, true, 5000, "CCCC-CCCC", false)], false)]
#[case::reverse_split(
    &[
        half("b", false, true, 5000, "CCCC-CCCC", false),
        half("between", true, false, 5005, "ACGT-ACGT", true),
    ],
    true
)]
#[case::forward_clipped_split(
    &[
        Half { cigar: "2S8M", ..half("b", true, false, 6000, "CCCC-CCCC", false) },
        half("between", true, false, 5999, "ACGT-ACGT", true),
    ],
    true
)]
fn an_unmapped_read_without_mc_is_an_error_naming_zipper(
    #[case] templates: &[Half],
    #[case] split: bool,
    #[values("group", "dedup")] command: &str,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = sorted(&dir, &templates_sam(templates));
    let at: Vec<usize> = read_bam_output(&input)
        .1
        .iter()
        .enumerate()
        .filter(|(_, r)| r.name().is_some_and(|n| n == "b".as_bytes()))
        .map(|(i, _)| i)
        .collect();
    assert_eq!(at[1] - at[0] > 1, split, "{at:?}");

    let result = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args([command, "--strategy", "paired", "--threads", threads, "-i", p(&input), "-o"])
        .arg(dir.path().join("out.bam"))
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success(), "{stderr}");
    for text in ["read 'b' is unmapped", "no MC tag", "`fgumi zipper`"] {
        assert!(stderr.contains(text), "missing {text}: {stderr}");
    }
}

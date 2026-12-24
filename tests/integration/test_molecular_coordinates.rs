//! Molecular 5' coordinates count terminal soft clips and ignore hard clips in every
//! command, so hard clipping never splits a family or separates a template's records.

use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsStr;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use fgumi_raw_bam::{RawRecord, RawRecordView, SamTag, flags};
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::merge_fixtures::{read_raw, write_raw_bam};

/// Runs `fgumi` with `args`, requiring success.
fn fgumi<S: AsRef<OsStr>>(args: &[S]) {
    let output = Command::new(env!("CARGO_BIN_EXE_fgumi")).args(args).output().expect("run fgumi");
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
}

fn path_str(path: &Path) -> &str {
    path.to_str().expect("UTF-8 path")
}

/// Writes a SAM file of `rows` on a 1 kb `chr1`, with `hd` as the rest of the `@HD` line.
fn write_sam(path: &Path, hd: &str, rows: &str) {
    let sam = format!("@HD\tVN:1.6\t{hd}\n@SQ\tSN:chr1\tLN:1000\n{rows}");
    std::fs::write(path, sam).expect("write SAM");
}

/// One SAM row on `chr1`, with SEQ sized to `cigar` and every base at quality `qual`.
fn row(name: &str, flag: u16, at: (u32, &str), mate: (u32, &str), qual: &str) -> String {
    let ops = fgumi_raw_bam::parse_cigar_string_ops(at.1).expect("valid CIGAR");
    let len = fgumi_raw_bam::query_length_from_cigar(&ops);
    format!(
        "{name}\t{flag}\tchr1\t{}\t60\t{}\t=\t{}\t0\t{}\t{}\tMC:Z:{}\tRX:Z:AAA\n",
        at.0,
        at.1,
        mate.0,
        "A".repeat(len),
        qual.repeat(len),
        mate.1,
    )
}

/// A template's `[R1, R2]` alignments, each `(start, CIGAR)`; R1 forward, R2 reverse.
type Pair = [(u32, &'static str); 2];

/// The two primary rows of an FR pair, R1 first.
fn pair_rows(name: &str, [r1, r2]: Pair) -> String {
    row(name, 99, r1, r2, "I") + &row(name, 147, r2, r1, "I")
}

/// A record with the duplicate flag and `MI` removed, all that `group` and `dedup` change.
fn unmarked(bytes: &[u8]) -> Vec<u8> {
    let mut record = RawRecord::from(bytes.to_vec());
    record.set_flags(record.flags() & !flags::DUPLICATE);
    fgumi_raw_bam::remove_tag(record.as_mut_vec(), SamTag::MI);
    record.as_ref().to_vec()
}

/// Asserts `output` holds exactly the records of `input`, ignoring order, `MI` and
/// duplicate marking.
fn assert_same_records(input: &[Vec<u8>], output: &[Vec<u8>]) {
    let sorted = |records: &[Vec<u8>]| {
        let mut records: Vec<_> = records.iter().map(|r| unmarked(r)).collect();
        records.sort();
        records
    };
    assert_eq!(sorted(output), sorted(input), "every input record is kept unchanged");
}

/// Verifies the template-coordinate order of `sorted` and groups it by identity UMI,
/// asserting that templates A and B land in one molecule and no record is lost.
fn assert_one_family(sorted: &Path, dir: &Path) {
    let grouped = dir.join("grouped.bam");
    let (sorted_str, grouped_str) = (path_str(sorted), path_str(&grouped));
    fgumi(&["sort", "--verify", "--order", "template-coordinate", "-i", sorted_str]);
    fgumi(&[
        "group",
        "--verify",
        "--strategy",
        "identity",
        "--edits",
        "0",
        "-i",
        sorted_str,
        "-o",
        grouped_str,
    ]);
    let records = read_raw(&grouped).1;
    assert_same_records(&read_raw(sorted).1, &records);
    let mut molecules: BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>> = BTreeMap::new();
    for record in &records {
        let mi = fgumi_raw_bam::find_string_tag_in_record(record, SamTag::MI).expect("MI");
        let names = molecules.entry(mi.to_vec()).or_default();
        names.insert(fgumi_raw_bam::read_name(record).to_vec());
    }
    let families: Vec<_> = molecules.into_values().collect();
    assert_eq!(families, [BTreeSet::from([b"A".to_vec(), b"B".to_vec()])]);
}

fn fgumi_sort(input: &Path, dir: &Path) -> PathBuf {
    let sorted = dir.join("sorted.bam");
    let (input, output) = (path_str(input), path_str(&sorted));
    fgumi(&["sort", "--order", "template-coordinate", "-i", input, "-o", output]);
    sorted
}

/// Sorts with samtools, or returns `None` for a version that still counts hard clips.
fn samtools_sort(input: &Path, dir: &Path) -> Option<PathBuf> {
    let version = Command::new("samtools").arg("--version").output().expect("run samtools");
    let version = String::from_utf8_lossy(&version.stdout);
    let version = version.split_whitespace().nth(1).expect("samtools version");
    let mut fields = version.split(['.', '-']).map(|field| field.parse::<u32>().unwrap_or(0));
    let parsed: [u32; 3] = std::array::from_fn(|_| fields.next().unwrap_or(0));
    if parsed < [1, 23, 2] {
        eprintln!("skipping: samtools {version} predates 1.23.2 and counts hard clips");
        return None;
    }
    let sorted = dir.join("samtools.bam");
    let output = Command::new("samtools")
        .args(["sort", "--template-coordinate", "-o", path_str(&sorted), path_str(input)])
        .output()
        .expect("run samtools sort");
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    Some(sorted)
}

/// Templates that differ only in hard clipping sort and group as one family. The
/// `*_soft_counts` cases start B elsewhere, so it joins A only if B's soft clips count.
#[rstest]
#[case::forward_hard([(100, "10M"), (200, "10M")], [(100, "5H10M"), (200, "10M")])]
#[case::reverse_hard([(100, "10M"), (200, "10M")], [(100, "10M"), (200, "10M5H")])]
#[case::forward_mixed([(100, "5S10M"), (200, "10M")], [(100, "10H5S10M"), (200, "10M")])]
#[case::reverse_mixed([(100, "10M"), (200, "10M5S")], [(100, "10M"), (200, "10M5S10H")])]
#[case::forward_soft_counts([(95, "10M"), (200, "10M")], [(100, "10H5S10M"), (200, "10M")])]
#[case::reverse_soft_counts([(100, "10M"), (205, "10M")], [(100, "10M"), (200, "10M5S10H")])]
#[case::before_reference_start([(3, "5S10M"), (200, "10M")], [(3, "10H5S10M"), (200, "10M")])]
fn hard_clips_do_not_split_a_family(#[case] a: Pair, #[case] b: Pair) {
    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.sam");
    write_sam(&input, "SO:unsorted", &(pair_rows("A", a) + &pair_rows("B", b)));
    assert_one_family(&fgumi_sort(&input, dir.path()), dir.path());
}

/// Order written by samtools 1.23.2 or later, which ignores hard clips too, passes
/// `--verify` and groups into the same family.
#[rstest]
#[case::forward_mixed([(100, "5S10M"), (200, "10M")], [(100, "10H5S10M"), (200, "10M")])]
#[case::reverse_mixed([(100, "10M"), (200, "10M5S")], [(100, "10M"), (200, "10M5S10H")])]
#[case::forward_soft_counts([(95, "10M"), (200, "10M")], [(100, "10H5S10M"), (200, "10M")])]
#[case::reverse_soft_counts([(100, "10M"), (205, "10M")], [(100, "10M"), (200, "10M5S10H")])]
#[ignore = "requires samtools 1.23.2 or later"]
fn samtools_order_is_accepted(#[case] a: Pair, #[case] b: Pair) {
    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.sam");
    write_sam(&input, "SO:unsorted", &(pair_rows("A", a) + &pair_rows("B", b)));
    if let Some(sorted) = samtools_sort(&input, dir.path()) {
        assert_one_family(&sorted, dir.path());
    }
}

/// The template-coordinate order samtools 1.23.2 and later writes, spelled out so the check
/// runs without samtools. Counting hard clips would put B first: in `forward` B's R1 5' end
/// would be 97, not 102, against A's 100; in `reverse` A's R2 5' end would be 212, not 209,
/// against B's 211.
#[rstest]
#[case::forward([(100, "10M"), (200, "10M")], [(102, "5H10M"), (200, "10M")])]
#[case::reverse([(100, "10M"), (200, "10M3H")], [(100, "10M"), (202, "10M")])]
fn soft_only_order_passes_verify(#[case] a: Pair, #[case] b: Pair) {
    let dir = TempDir::new().expect("temp dir");
    let input = dir.path().join("input.sam");
    let hd = "SO:unsorted\tGO:query\tSS:unsorted:template-coordinate";
    write_sam(&input, hd, &(pair_rows("A", a) + &pair_rows("B", b)));
    fgumi(&["sort", "--verify", "--order", "template-coordinate", "-i", path_str(&input)]);
}

/// A secondary or supplementary of a hard-clipped primary keeps its template through
/// zipper, sort and dedup. A and B are duplicates only when hard clips are ignored. C sorts
/// between A's hard-inclusive 5' end (92) and its soft-only one (97), so a `tc` that counted
/// hard clips would separate A's extra records from its primaries and dedup would drop them.
#[rstest]
fn zipper_sort_dedup_keeps_records_of_a_hard_clipped_primary(#[values("1", "4")] threads: &str) {
    let dir = TempDir::new().expect("temp dir");
    let file = |name: &str| dir.path().join(name);
    let reference = file("ref.fa");
    std::fs::write(&reference, format!(">chr1\n{}\n", "A".repeat(1000))).expect("write FASTA");
    std::fs::write(file("ref.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n").expect("write dict");

    let (mut mapped_rows, mut unmapped_rows) = (String::new(), String::new());
    let clipped = [(100, "5H3S10M"), (200, "10M4S6H")];
    let soft_only = [(100, "3S10M"), (200, "10M4S")];
    for (name, [r1, r2], qual) in
        [("A", clipped, "I"), ("B", soft_only, "5"), ("C", [(95, "13M"), (200, "14M")], "I")]
    {
        for (flag, len) in [(77, 13), (141, 14)] {
            let (seq, quals) = ("A".repeat(len), qual.repeat(len));
            writeln!(
                unmapped_rows,
                "{name}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq}\t{quals}\tRX:Z:AAA"
            )
            .expect("write to string");
        }
        mapped_rows += &row(name, 99, r1, r2, qual);
        if name != "C" {
            mapped_rows += &row(name, 355, (700, "13M"), r2, qual);
        }
        mapped_rows += &row(name, 147, r2, r1, qual);
        if name != "C" {
            mapped_rows += &row(name, 2195, (800, "14M"), r1, qual);
        }
    }
    let (mapped, unmapped_sam, unmapped) =
        (file("mapped.sam"), file("unmapped.sam"), file("unmapped.bam"));
    write_sam(&mapped, "SO:queryname", &mapped_rows);
    write_sam(&unmapped_sam, "SO:queryname", &unmapped_rows);
    let (header, records) = read_raw(&unmapped_sam);
    write_raw_bam(&unmapped, &header, &records);

    let zipped = file("zipped.bam");
    fgumi(&[
        "zipper",
        "-i",
        path_str(&mapped),
        "-u",
        path_str(&unmapped),
        "-r",
        path_str(&reference),
        "-o",
        path_str(&zipped),
        "--threads",
        threads,
    ]);
    let original = read_raw(&zipped).1;
    let stamps: Vec<_> = original
        .iter()
        .filter_map(|r| {
            fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::aux_data_slice(r))
        })
        .collect();
    assert_eq!(stamps, [[0, 97, 0, 0, 213, 1]; 4], "tc of A's and B's extra records");

    let (sorted, deduped) = (fgumi_sort(&zipped, dir.path()), file("deduped.bam"));
    fgumi(&[
        "dedup",
        "--no-umi",
        "--verify",
        "-i",
        path_str(&sorted),
        "-o",
        path_str(&deduped),
        "--threads",
        threads,
    ]);
    let output = read_raw(&deduped).1;
    assert_same_records(&original, &output);
    let duplicates: Vec<_> = output
        .iter()
        .filter(|r| RawRecordView::new(r).flags() & flags::DUPLICATE != 0)
        .map(|r| fgumi_raw_bam::read_name(r))
        .collect();
    assert_eq!(duplicates, [b"B"; 4], "B's four records duplicate A's");
}

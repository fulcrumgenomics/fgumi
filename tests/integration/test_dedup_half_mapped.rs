//! Half-mapped pairs that are copies of a fully mapped pair, which `dedup` marks as duplicates.
//!
//! Every input is written as SAM and sorted with `fgumi sort --order template-coordinate`.

use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsStr;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use fgumi_lib::sam::SamTag;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record_buf::data::field::Value;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_bam_sorted;
use crate::helpers::cli::{run_and_capture_logs, run_args_and_capture_logs, utf8_path as p};
use crate::helpers::cutover::decompressed_records_without_pg;
use crate::helpers::read_bam_output;

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n\
                      @SQ\tSN:chr1\tLN:1000000\n\
                      @SQ\tSN:chr2\tLN:1000000\n\
                      @SQ\tSN:chr3\tLN:1000000\n\
                      @RG\tID:A\tSM:s\tLB:l1\n\
                      @RG\tID:B\tSM:s\tLB:l2\n";

const PAIRED: &[&str] = &["--strategy", "paired"];
const IDENTITY: &[&str] = &["--strategy", "identity"];
const ADJACENCY: &[&str] = &["--strategy", "adjacency"];
const EDIT: &[&str] = &["--strategy", "edit"];
const NO_UMI: &[&str] = &["--strategy", "identity", "--no-umi"];

/// Where a read maps: contig, 1-based position, and whether it is on the reverse strand. Reads
/// are 10 bases long, so a reverse read's unclipped 5' position is 9 bases to the right.
type Site = (&'static str, u32, bool);

const LOWER: Site = ("chr1", 501, false);
const UPPER: Site = ("chr1", 701, true);

#[derive(Clone)]
struct Pair {
    name: String,
    r1: Option<Site>,
    r2: Option<Site>,
    umi: String,
    cell: Option<&'static str>,
    read_group: &'static str,
    mapq: u8,
    quality: char,
    extra_flags: u16,
    mate_cigar: bool,
}

impl Pair {
    fn new(name: &str, r1: Option<Site>, r2: Option<Site>, umi: &str) -> Self {
        Self {
            name: name.to_string(),
            r1,
            r2,
            umi: umi.to_string(),
            cell: None,
            read_group: "A",
            mapq: 60,
            quality: 'I',
            extra_flags: 0,
            mate_cigar: true,
        }
    }

    /// A fully mapped pair with R1 at `LOWER` and R2 at `UPPER`.
    fn full(umi: &str) -> Self {
        Self::new("full", Some(LOWER), Some(UPPER), umi)
    }

    /// A fully mapped pair with R1 at `UPPER` and R2 at `LOWER`.
    fn flipped(umi: &str) -> Self {
        Self::new("full", Some(UPPER), Some(LOWER), umi)
    }

    /// A pair with only R1 mapped.
    fn r1_only(site: Site, umi: &str) -> Self {
        Self::new("half", Some(site), None, umi)
    }

    /// A pair with only R2 mapped.
    fn r2_only(site: Site, umi: &str) -> Self {
        Self::new("half", None, Some(site), umi)
    }

    fn named(mut self, name: &str) -> Self {
        self.name = name.to_string();
        self
    }

    fn cell(mut self, cell: &'static str) -> Self {
        self.cell = Some(cell);
        self
    }

    fn read_group(mut self, read_group: &'static str) -> Self {
        self.read_group = read_group;
        self
    }

    fn mapq(mut self, mapq: u8) -> Self {
        self.mapq = mapq;
        self
    }

    fn quality(mut self, quality: char) -> Self {
        self.quality = quality;
        self
    }

    fn extra_flags(mut self, flags: u16) -> Self {
        self.extra_flags = flags;
        self
    }

    fn without_mate_cigar(mut self) -> Self {
        self.mate_cigar = false;
        self
    }

    fn write_sam(&self, sam: &mut String) {
        for (own, mate, segment) in [(self.r1, self.r2, 0x40), (self.r2, self.r1, 0x80)] {
            let mut flags = 0x1 | segment | self.extra_flags;
            if own.is_none() {
                flags |= 0x4;
            }
            if mate.is_none() {
                flags |= 0x8;
            }
            if own.is_some_and(|(_, _, reverse)| reverse) {
                flags |= 0x10;
            }
            if mate.is_some_and(|(_, _, reverse)| reverse) {
                flags |= 0x20;
            }
            let place = own.or(mate).map_or(("*", 0), |(contig, pos, _)| (contig, pos));
            let mate_place = mate.or(own).map_or(("*", 0), |(contig, pos, _)| (contig, pos));
            let (mapq, cigar) = if own.is_some() { (self.mapq, "10M") } else { (0, "*") };
            write!(
                sam,
                "{}\t{flags}\t{}\t{}\t{mapq}\t{cigar}\t{}\t{}\t0\tACGTACGTAC\t{}\tRG:Z:{}\tRX:Z:{}",
                self.name,
                place.0,
                place.1,
                mate_place.0,
                mate_place.1,
                self.quality.to_string().repeat(10),
                self.read_group,
                self.umi,
            )
            .unwrap();
            if let Some(cell) = self.cell {
                write!(sam, "\tCB:Z:{cell}").unwrap();
            }
            if mate.is_some() {
                if self.mate_cigar {
                    sam.push_str("\tMC:Z:10M");
                }
                write!(sam, "\tMQ:i:{}", self.mapq).unwrap();
            }
            sam.push('\n');
        }
    }
}

fn run(args: &[&str]) -> String {
    run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>())
}

fn sort(input: &Path, output: &Path, args: &[&str]) -> String {
    let mut all = vec!["sort", "-i", p(input), "-o", p(output), "--order", "template-coordinate"];
    all.extend(args);
    run(&all)
}

fn sort_sam(dir: &TempDir, sam: &str) -> PathBuf {
    let (unsorted, sorted) = (dir.path().join("in.sam"), dir.path().join("in.bam"));
    fs::write(&unsorted, sam).unwrap();
    sort(&unsorted, &sorted, &[]);
    sorted
}

fn sam_of(pairs: &[Pair]) -> String {
    let mut sam = HEADER.to_string();
    for pair in pairs {
        pair.write_sam(&mut sam);
    }
    sam
}

fn run_command(command: &str, input: &Path, output: &Path, args: &[&str]) {
    run_and_capture_logs(command, input, output, &[args, &["--verify"]].concat());
}

fn run_dedup(input: &Path, output: &Path, args: &[&str]) {
    run_command("dedup", input, output, args);
}

fn dedup(sam: &str, args: &[&str]) -> Vec<RecordBuf> {
    output_of("dedup", sam, args)
}

/// Sorts `sam`, runs `command` on it with one and four threads, requires the same bytes from
/// both, and returns the records written.
fn output_of(command: &str, sam: &str, args: &[&str]) -> Vec<RecordBuf> {
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, sam);
    let outputs = ["1", "4"].map(|threads| {
        let output = dir.path().join(format!("out.{threads}.bam"));
        run_command(command, &input, &output, &[args, &["--threads", threads]].concat());
        output
    });
    assert_eq!(
        decompressed_records_without_pg(&outputs[0]),
        decompressed_records_without_pg(&outputs[1]),
        "the output must not depend on --threads"
    );
    assert_bam_sorted(&outputs[0], "template-coordinate", Some("mi"));
    read_bam_output(&outputs[0]).1
}

fn name_of(record: &RecordBuf) -> String {
    record.name().expect("named record").to_string()
}

fn mi_of(record: &RecordBuf) -> Option<String> {
    match record.data().get(&SamTag::MI.to_noodles_tag())? {
        Value::String(mi) => Some(mi.to_string()),
        other => panic!("MI is not a string: {other:?}"),
    }
}

/// The names of the templates marked as duplicates, all records of which must be marked.
fn marked(records: &[RecordBuf]) -> BTreeSet<String> {
    let names = |duplicate: bool| -> BTreeSet<String> {
        records.iter().filter(|r| r.flags().is_duplicate() == duplicate).map(name_of).collect()
    };
    assert!(names(true).is_disjoint(&names(false)), "a template is marked in part");
    names(true)
}

/// Whether the template called `half` is marked, which must be the only one marked.
fn is_marked(pairs: &[Pair], args: &[&str]) -> bool {
    let records = dedup(&sam_of(pairs), args);
    assert!(records.iter().all(|r| mi_of(r).is_some()));
    let marked = marked(&records);
    assert!(marked.iter().all(|name| name == "half"), "{marked:?}");
    !marked.is_empty()
}

#[rstest]
fn copies_of_either_end_are_marked(
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY, NO_UMI)] args: &[&str],
) {
    let full = Pair::full("AAAA-CCCC");
    assert!(is_marked(&[full.clone(), Pair::r1_only(LOWER, "AAAA-CCCC")], args), "lower end");
    assert!(is_marked(&[full, Pair::r2_only(UPPER, "AAAA-CCCC")], args), "upper end");
}

/// Five full pairs and three half-mapped templates at each end leave one template unmarked.
#[rstest]
fn a_deep_family_keeps_one_full_pair(
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY, NO_UMI)] args: &[&str],
) {
    let mut pairs: Vec<Pair> =
        (0..5).map(|i| Pair::full("ACGTACGTA-TTGCAAGCT").named(&format!("full{i}"))).collect();
    for i in 0..3 {
        let lower = Pair::r1_only(LOWER, "ACGTACGTA-TTGCAAGCT");
        let upper = Pair::r2_only(UPPER, "ACGTACGTA-TTGCAAGCT");
        pairs.extend([lower.named(&format!("lower{i}")), upper.named(&format!("upper{i}"))]);
    }
    let records = dedup(&sam_of(&pairs), args);
    assert_eq!(records.len(), 22);
    let unmarked: BTreeSet<String> =
        records.iter().filter(|r| !r.flags().is_duplicate()).map(name_of).collect();
    assert_eq!(unmarked.len(), 1, "{unmarked:?}");
    assert!(unmarked.iter().all(|name| name.starts_with("full")));
}

/// A pair is never marked because of a half-mapped template, whatever their scores.
#[rstest]
fn a_pair_is_kept_over_a_better_half_mapped_template(
    #[values(PAIRED, IDENTITY, NO_UMI)] args: &[&str],
) {
    let pairs = [Pair::full("AAAA-CCCC").quality('#'), Pair::r1_only(LOWER, "AAAA-CCCC")];
    assert!(is_marked(&pairs, args));
}

#[rstest]
#[case::other_umi(Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "GGGG-CCCC"))]
#[case::umi_of_the_other_end(Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "CCCC-AAAA"))]
#[case::no_umi_on_the_mapped_end(Pair::full("-CCCC"), Pair::r1_only(LOWER, "-CCCC"))]
#[case::other_position(Pair::full("AAAA-CCCC"), Pair::r1_only(("chr1", 502, false), "AAAA-CCCC"))]
#[case::other_strand(Pair::full("AAAA-CCCC"), Pair::r1_only(("chr1", 492, true), "AAAA-CCCC"))]
#[case::other_contig(Pair::full("AAAA-CCCC"), Pair::r1_only(("chr2", 501, false), "AAAA-CCCC"))]
#[case::other_library(
    Pair::full("AAAA-CCCC"),
    Pair::r1_only(LOWER, "AAAA-CCCC").read_group("B")
)]
#[case::other_cell(
    Pair::full("AAAA-CCCC").cell("ACGT"),
    Pair::r1_only(LOWER, "AAAA-CCCC").cell("TTTT")
)]
#[case::no_cell(Pair::full("AAAA-CCCC").cell("ACGT"), Pair::r1_only(LOWER, "AAAA-CCCC"))]
fn a_half_mapped_template_with_a_different_end_is_not_marked(
    #[case] full: Pair,
    #[case] half: Pair,
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY)] args: &[&str],
) {
    assert!(!is_marked(&[full, half], args));
}

#[rstest]
#[case::library(Pair::read_group, "A", "B")]
#[case::cell(Pair::cell, "AAAA", "ACGT")]
fn copies_are_found_within_a_library_and_cell(
    #[case] set: fn(Pair, &'static str) -> Pair,
    #[case] other: &'static str,
    #[case] own: &'static str,
    #[values(PAIRED, NO_UMI)] args: &[&str],
) {
    let pairs = [
        set(Pair::full("AAAA-CCCC").named("elsewhere"), other),
        set(Pair::full("AAAA-CCCC"), own),
        set(Pair::r1_only(LOWER, "AAAA-CCCC"), own),
    ];
    assert!(is_marked(&pairs, args));
}

#[rstest]
#[case::low_mapping_quality(Pair::full("AAAA-CCCC").mapq(0))]
#[case::qc_fail(Pair::full("AAAA-CCCC").extra_flags(0x200))]
#[case::n_in_umi(Pair::full("AAAA-CCNC"))]
fn a_filtered_pair_marks_nothing(#[case] filtered: Pair) {
    let args = [PAIRED, &["--min-map-q", "1"]].concat();
    assert!(!is_marked(&[filtered, Pair::r1_only(LOWER, "AAAA-CCCC")], &args));
}

#[rstest]
#[case::r1_end(Pair::r1_only(LOWER, "AAAA-CCCC"))]
#[case::r2_end_on_a_later_contig(Pair::r2_only(("chr3", 801, true), "AAAA-CCCC"))]
fn both_ends_of_an_inter_contig_pair_are_known(#[case] half: Pair) {
    let full = Pair::new("full", Some(LOWER), Some(("chr3", 801, true)), "AAAA-CCCC");
    let (lower, upper) = (Some(("chr2", 501, false)), Some(("chr2", 701, true)));
    let between = Pair::new("between", lower, upper, "AAAA-CCCC");
    assert!(is_marked(&[full, between, half], PAIRED));
}

/// A half-mapped R2 is where the pair has its R1, so they are from opposite strands. With UMIs,
/// strands are deduplicated separately whatever the strategy. Without, like Picard, they are not.
#[rstest]
#[case::paired(PAIRED, false)]
#[case::identity(IDENTITY, false)]
#[case::edit(EDIT, false)]
#[case::adjacency(ADJACENCY, false)]
#[case::no_umi(NO_UMI, true)]
fn opposite_strands_are_separate_only_with_umis(
    #[case] args: &[&str],
    #[case] strands_together: bool,
) {
    let other_strand = [Pair::full("AAAA-CCCC"), Pair::r2_only(LOWER, "CCCC-AAAA")];
    assert_eq!(is_marked(&other_strand, args), strands_together);

    let same_strand = [Pair::flipped("CCCC-AAAA"), Pair::r2_only(LOWER, "CCCC-AAAA")];
    assert!(is_marked(&same_strand, args));

    let both_mapped = [Pair::full("AAAA-CCCC"), Pair::flipped("CCCC-AAAA").named("half")];
    assert_eq!(marked(&dedup(&sam_of(&both_mapped), args)).len(), usize::from(strands_together));
}

#[rstest]
#[case::exact("AAAACC", 0, true)]
#[case::one_mismatch_not_allowed("AAAACT", 0, false)]
#[case::one_mismatch_allowed("AAAACT", 1, true)]
#[case::two_mismatches_not_allowed("AAAATT", 1, false)]
#[case::two_mismatches_allowed("AAAATT", 2, true)]
#[case::longer("AAAACCG", 1, false)]
#[case::lower_case("aaaacc", 0, true)]
fn umis_are_compared_within_the_edits(
    #[case] umi: &str,
    #[case] edits: u32,
    #[case] expected: bool,
    #[values("paired", "edit", "adjacency")] strategy: &str,
) {
    let edits = edits.to_string();
    let half = Pair::r1_only(LOWER, &format!("{umi}-GGGGGG"));
    let full = Pair::full("AAAACC-GGGGGG");
    assert_eq!(is_marked(&[full, half], &["--strategy", strategy, "--edits", &edits]), expected);
}

#[rstest]
#[case::same("AAAACCCC", true)]
#[case::lower_case("aaaacccc", true)]
#[case::one_mismatch("AAAACCCT", false)]
#[case::shorter("AAAACCC", false)]
#[case::long("ACGTTACGTTACGTTACGTT", true)]
fn a_single_umi_is_compared_whole(#[case] umi: &str, #[case] expected: bool) {
    let full = if umi.len() > 8 { umi } else { "AAAACCCC" };
    assert_eq!(is_marked(&[Pair::full(full), Pair::r1_only(LOWER, umi)], IDENTITY), expected);
}

#[test]
fn long_umis_are_compared_base_by_base() {
    let pairs = [Pair::full("ACGTTACGTTACGTTACGTT"), Pair::r1_only(LOWER, "ACGTTACGTTACGTTACGTA")];
    assert!(!is_marked(&pairs, IDENTITY));
    assert!(is_marked(&pairs, ADJACENCY));
}

/// With `--min-umi-length`, single UMIs are compared over the length of the shorter one.
#[rstest]
#[case::shorter("ACGTAC", true)]
#[case::longer("ACGTACGTAC", true)]
#[case::shorter_and_different("ACGTCC", false)]
fn single_umis_are_truncated_under_min_umi_length(
    #[case] umi: &str,
    #[case] expected: bool,
    #[values("identity", "adjacency")] strategy: &str,
) {
    let args = ["--strategy", strategy, "--edits", "0", "--min-umi-length", "6"];
    assert_eq!(is_marked(&[Pair::full("ACGTACGT"), Pair::r1_only(LOWER, umi)], &args), expected);
}

/// UMIs are compared only with UMIs whose dash-delimited segments have the same lengths, except
/// under `--min-umi-length`, which compares their bases.
#[rstest]
#[case::whole_and_segments("ACGTCCCC", &[], false)]
#[case::other_segment_lengths("ACG-TCCCC", &[], false)]
#[case::same_bases("ACGTCCCC", &["--min-umi-length", "8"], true)]
#[case::segment_bases_only("ACGTTTTT", &["--min-umi-length", "4"], false)]
fn umis_are_compared_with_the_same_dash_layout(
    #[case] umi: &str,
    #[case] extra: &[&str],
    #[case] expected: bool,
    #[values("edit", "adjacency")] strategy: &str,
) {
    let args = [&["--strategy", strategy, "--edits", "1"], extra].concat();
    assert_eq!(is_marked(&[Pair::full("ACGT-CCCC"), Pair::r1_only(LOWER, umi)], &args), expected);
}

/// A UMI of three or more segments is compared whole, with its dashes in the same places.
#[rstest]
#[case::same("AA-CC-GG", true)]
#[case::two_mismatches("AA-CC-TT", true)]
#[case::dash_moved("AAC-C-GG", false)]
fn umis_of_more_than_two_segments_are_compared_whole(#[case] umi: &str, #[case] expected: bool) {
    let args = ["--strategy", "edit", "--edits", "2"];
    assert_eq!(is_marked(&[Pair::full("AA-CC-GG"), Pair::r1_only(LOWER, umi)], &args), expected);
}

/// The ends of a pair whose reads are on one strand are told apart by position.
#[rstest]
#[case::r1_at_its_end(Pair::r1_only(("chr1", 501, false), "AAAACCCC"), true)]
#[case::r2_at_its_end(Pair::r2_only(("chr1", 701, false), "AAAACCCC"), true)]
#[case::r1_at_the_r2_end(Pair::r1_only(("chr1", 701, false), "AAAACCCC"), false)]
fn the_ends_of_a_pair_on_one_strand_are_told_apart(#[case] half: Pair, #[case] expected: bool) {
    let full =
        Pair::new("full", Some(("chr1", 501, false)), Some(("chr1", 701, false)), "AAAACCCC");
    assert_eq!(is_marked(&[full, half], IDENTITY), expected);
}

/// Dedup warns once when the ends it keeps take more than `--max-memory`.
#[test]
fn ends_beyond_max_memory_are_warned_about() {
    let dir = TempDir::new().unwrap();
    let input =
        sort_sam(&dir, &sam_of(&[Pair::full("AAAACCCC"), Pair::r1_only(LOWER, "AAAACCCC")]));
    let output = dir.path().join("out.bam");
    let args = ["--max-memory", "1K", "--memory-per-thread", "false"];
    let logs = run_and_capture_logs("dedup", &input, &output, &args);
    assert_eq!(logs.matches("more than --max-memory").count(), 1, "{logs}");
}

/// Matching by way of another half-mapped template would join UMIs two edits apart.
#[test]
fn matches_are_not_chained() {
    let args = ["--strategy", "edit", "--edits", "1"];
    let pairs = [
        Pair::full("AAAAAA-CCCCCC"),
        Pair::r1_only(LOWER, "AAAAAT-CCCCCC").named("near").quality('5'),
        Pair::r1_only(LOWER, "AAAATT-CCCCCC").named("far"),
    ];
    assert_eq!(marked(&dedup(&sam_of(&pairs), &args)), BTreeSet::from(["near".to_string()]));
}

/// Families of half-mapped templates that match no pair keep their best template.
#[rstest]
fn half_mapped_templates_without_a_pair_are_deduplicated_with_each_other(
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY, NO_UMI)] args: &[&str],
    #[values(true, false)] elsewhere: bool,
) {
    let mut pairs = vec![
        Pair::r1_only(LOWER, "GGGG-TTTT").named("worse").quality('5'),
        Pair::r1_only(LOWER, "GGGG-TTTT").named("better"),
    ];
    if elsewhere {
        let (r1, r2) = (Some(("chr1", 502, false)), Some(UPPER));
        pairs.push(Pair::new("full", r1, r2, "GGGG-TTTT"));
    }
    let records = dedup(&sam_of(&pairs), args);
    assert_eq!(marked(&records), BTreeSet::from(["worse".to_string()]));
    let mis: BTreeSet<_> = records.iter().filter(|r| name_of(r) != "full").map(mi_of).collect();
    assert_eq!(mis.len(), 1, "one family");
}

/// A family that is a copy of a pair is marked whole.
#[test]
fn a_family_of_copies_is_marked_whole() {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("worse").quality('5'),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("better"),
    ];
    let both = BTreeSet::from(["better", "worse"].map(String::from));
    assert_eq!(marked(&dedup(&sam_of(&pairs), IDENTITY)), both);
}

#[test]
fn unpaired_and_unmapped_templates_are_not_marked() {
    let mut sam =
        sam_of(&[Pair::full("AAAA-CCCC"), Pair::new("unmapped", None, None, "AAAA-CCCC")]);
    sam.push_str(
        "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC\n",
    );
    let records = dedup(&sam, &["--strategy", "identity", "--include-unmapped"]);
    assert_eq!(records.len(), 5);
    assert!(marked(&records).is_empty());
}

#[test]
fn a_pair_without_mc_is_still_an_error() {
    let dir = TempDir::new().unwrap();
    let no_mc = Pair::full("AAAA-CCCC").named("half").without_mate_cigar();
    let input = sort_sam(&dir, &sam_of(&[Pair::full("AAAA-CCCC"), no_mc]));
    let output = dir.path().join("out.bam");
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["dedup", "-i", p(&input), "-o", p(&output), "--strategy", "identity"])
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("requires MC tags"));
}

/// A mapped read whose unmapped mate is absent from the input is still half of a pair.
#[test]
fn a_half_mapped_template_without_its_unmapped_record_is_marked() {
    let mut sam = sam_of(&[Pair::full("AAAA-CCCC")]);
    sam.push_str(
        "half\t73\tchr1\t501\t60\t10M\t=\t501\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC\n",
    );
    assert_eq!(marked(&dedup(&sam, PAIRED)).len(), 1);
}

/// The end is the unclipped 5' position, so a soft-clipped copy still matches.
#[test]
fn clipped_ends_match_by_unclipped_position() {
    let mut sam = sam_of(&[Pair::full("AAAA-CCCC")]);
    let tail = "ACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC";
    writeln!(sam, "half\t73\tchr1\t504\t60\t3S7M\t=\t504\t0\t{tail}").unwrap();
    writeln!(sam, "half\t133\tchr1\t504\t0\t*\t=\t504\t0\t{tail}\tMC:Z:3S7M").unwrap();
    assert_eq!(marked(&dedup(&sam, PAIRED)).len(), 1);
}

/// Secondary and supplementary records of a copy are marked and removed with it.
#[test]
fn all_records_of_a_copy_go_with_it() {
    let mut sam = sam_of(&[Pair::full("AAAA-CCCC")]);
    let tail = "ACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC";
    let tc = "tc:B:i,0,501,0,2147483647,2147483647,0";
    writeln!(sam, "half\t73\tchr1\t501\t60\t10M\t=\t501\t0\t{tail}").unwrap();
    writeln!(sam, "half\t133\tchr1\t501\t0\t*\t=\t501\t0\t{tail}\tMC:Z:10M\tMQ:i:60").unwrap();
    writeln!(sam, "half\t2121\tchr2\t9001\t60\t10M\tchr1\t501\t0\t{tail}\t{tc}").unwrap();
    writeln!(sam, "half\t329\tchr3\t9001\t0\t10M\tchr1\t501\t0\t{tail}\t{tc}").unwrap();

    let records = dedup(&sam, PAIRED);
    assert_eq!(records.len(), 6);
    assert_eq!(marked(&records), BTreeSet::from(["half".to_string()]));

    let removed = dedup(&sam, &["--strategy", "paired", "--remove-duplicates"]);
    assert_eq!(removed.len(), 2);
    assert!(removed.iter().all(|r| name_of(r) == "full"));
}

/// Pairs and half-mapped templates at many positions, so that they fall in different batches.
#[test]
fn copies_in_other_batches_are_marked_at_any_thread_count() {
    let mut pairs = Vec::new();
    for i in 0..600u32 {
        let contig = ["chr1", "chr2", "chr3"][(i % 3) as usize];
        let lower = Some((contig, 1_000 + 37 * i, false));
        let upper = Some((contig, 1_300 + 37 * i, true));
        pairs.push(Pair::new(&format!("full{i}"), lower, upper, "ACGTAC-TGCATG"));
        pairs.push(match i % 3 {
            0 => Pair::new(&format!("copy{i}"), lower, None, "ACGTAC-TGCATG"),
            1 => Pair::new(&format!("copy{i}"), None, upper, "ACGTAC-TGCATG"),
            _ => Pair::new(&format!("other{i}"), lower, None, "GTGTGT-TGCATG"),
        });
    }
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs));
    let outputs = ["1", "2", "8"].map(|threads| {
        let output = dir.path().join(format!("{threads}.bam"));
        run_dedup(&input, &output, &["--strategy", "paired", "--threads", threads]);
        output
    });
    let bytes = outputs.each_ref().map(|output| decompressed_records_without_pg(output));
    assert_eq!(bytes[0], bytes[1]);
    assert_eq!(bytes[0], bytes[2]);

    let marked = marked(&read_bam_output(&outputs[2]).1);
    assert_eq!(marked.len(), 400);
    assert!(marked.iter().all(|name| name.starts_with("copy")));
}

/// Reads the aggregate metrics row as column name to value.
fn metrics(path: &Path) -> BTreeMap<String, String> {
    let text = fs::read_to_string(path).unwrap();
    let header: Vec<&str> = text.lines().next().unwrap().split('\t').collect();
    let row = text.lines().find(|line| line.contains("All Reads")).expect("aggregate row");
    header.iter().zip(row.split('\t')).map(|(k, v)| ((*k).to_string(), v.to_string())).collect()
}

#[rstest]
fn copies_are_counted_as_duplicate_orphans(
    #[values(false, true)] remove: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("copy"),
        Pair::r1_only(LOWER, "GGGG-CCCC").named("other"),
    ];
    let input = sort_sam(&dir, &sam_of(&pairs));
    let file = |name: &str| dir.path().join(name);
    let (output, counts, families) = (file("out.bam"), file("m.txt"), file("f.txt"));
    let mut args = vec!["--strategy", "identity", "--threads", threads];
    args.extend(["--metrics", p(&counts), "--family-size-histogram", p(&families)]);
    if remove {
        args.push("--remove-duplicates");
    }
    run_dedup(&input, &output, &args);

    let names: BTreeSet<String> = read_bam_output(&output).1.iter().map(name_of).collect();
    assert_eq!(names.contains("copy"), !remove);
    assert!(names.contains("full") && names.contains("other"));

    let counts = metrics(&counts);
    for (column, expected) in [
        ("filtered_templates", "0"),
        ("total_templates", "3"),
        ("unique_templates", "2"),
        ("duplicate_templates", "1"),
        ("total_reads", "6"),
        ("unique_reads", "4"),
        ("duplicate_reads", "2"),
        ("mapped_pairs", "1"),
        ("duplicate_pairs", "0"),
        ("mapped_orphans", "2"),
        ("duplicate_orphans", "1"),
        ("unmapped_pairs", "2"),
    ] {
        assert_eq!(counts[column], expected, "{column}");
    }
    let families = fs::read_to_string(&families).unwrap();
    assert!(families.lines().nth(1).unwrap().starts_with("1\t3\t"), "{families}");
}

/// Where the pairs of two duplicate sets have the template's end and UMI, it is a copy of neither,
/// unless there are no UMIs to tell them apart.
#[rstest]
#[case::paired(PAIRED, false)]
#[case::identity(IDENTITY, false)]
#[case::no_umi(NO_UMI, true)]
fn an_ambiguous_end_is_marked_only_without_umis(#[case] args: &[&str], #[case] expected: bool) {
    let longer = Pair::new("longer", Some(LOWER), Some(("chr1", 801, true)), "AAAA-CCCC");
    let pairs = [Pair::full("AAAA-CCCC"), longer, Pair::r1_only(LOWER, "AAAA-CCCC")];
    assert_eq!(is_marked(&pairs, args), expected);
}

/// A template as close to the UMIs of two sets of pairs at one position is a copy of neither.
#[rstest]
fn two_sets_as_close_are_not_bridged(#[values(PAIRED, ADJACENCY)] args: &[&str]) {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::full("GGTT-CCCC").named("other"),
        Pair::r2_only(UPPER, "AATT-CCCC"),
    ];
    assert!(!is_marked(&pairs, &[args, &["--edits", "2"]].concat()));
    let closer = [Pair::full("AAAA-CCCC"), Pair::full("GGTT-CCCC").named("other")];
    let closer = [&closer[..], &[Pair::r2_only(UPPER, "AAAT-CCCC")]].concat();
    assert!(is_marked(&closer, &[args, &["--edits", "2"]].concat()));
}

/// The read that did not map still read its UMI segment, so a template is a copy only if its whole
/// UMI is within `--edits` of the pairs', and the whole UMI breaks a tie at the mapped end.
#[rstest]
#[case::mapped_end_only(Pair::r1_only(LOWER, "AATTAA-GGGGGG"), &["AAAAAA-CCCCCC"], false)]
#[case::tie_at_the_mapped_end(
    Pair::r1_only(LOWER, "AAAAAA-GGGGGG"),
    &["AAAAAA-CCCCCC", "AAAAAA-GGGGGG"],
    true
)]
#[case::closer_in_all(
    Pair::r1_only(LOWER, "AAAAAA-CCCCCT"),
    &["AAAAAA-CCCCCC", "AAAAAA-CCTTTT"],
    true
)]
#[case::as_close_in_all(
    Pair::r1_only(LOWER, "AAAAAA-CCCCTT"),
    &["AAAAAA-CCCCCC", "AAAAAA-CCTTTT"],
    false
)]
fn the_whole_umi_is_compared(
    #[case] half: Pair,
    #[case] molecules_at_end: &[&str],
    #[case] expected: bool,
) {
    let mut pairs: Vec<Pair> = molecules_at_end
        .iter()
        .enumerate()
        .map(|(i, known)| Pair::full(known).named(&format!("full{i}")))
        .collect();
    pairs.push(half);
    assert_eq!(is_marked(&pairs, &["--strategy", "paired", "--edits", "2"]), expected);
}

/// Input in the template-coordinate order of another tool or an earlier version, where half-mapped
/// templates come after the pairs of their contig, is marked alike.
#[test]
fn input_sorted_by_another_tool() {
    let dir = TempDir::new().unwrap();
    let header = HEADER.replace("SO:unsorted", "SO:unsorted\tGO:query\tSS:template-coordinate");
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::new("later", Some(("chr1", 601, false)), Some(UPPER), "GGGG-TTTT"),
        Pair::r1_only(LOWER, "AAAA-CCCC"),
    ];
    let input = dir.path().join("other.sam");
    fs::write(&input, sam_of(&pairs).replace(HEADER, &header)).unwrap();
    let deduped = dir.path().join("dedup.bam");
    run_and_capture_logs("dedup", &input, &deduped, PAIRED);
    assert_eq!(marked(&read_bam_output(&deduped).1), BTreeSet::from(["half".to_string()]));
}

/// `runall` ending at its dedup stage marks the same templates as `sort` then `dedup`, with and
/// without cell barcodes.
#[rstest]
fn runall_dedup_marks_copies(
    #[values(false, true)] cells: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let mut pairs = Vec::new();
    for i in 0..300u32 {
        let contig = ["chr1", "chr2"][(i % 2) as usize];
        let lower = Some((contig, 1_000 + 37 * i, false));
        let upper = Some((contig, 1_300 + 37 * i, true));
        let umi = ["ACGTAC-TGCATG", "CATCAT-GGATCC"][(i / 5 % 2) as usize];
        let cell = ["AAAA", "CCCC"][(i % 3 % 2) as usize];
        let mut group = vec![Pair::new(&format!("full{i}"), lower, upper, umi)];
        match i % 3 {
            0 => group.push(Pair::new(&format!("copy{i}"), lower, None, umi)),
            1 => group.push(Pair::new(&format!("copy{i}"), None, upper, umi)),
            _ => group.push(Pair::new(&format!("other{i}"), lower, None, "GTGTGT-GTGTGT")),
        }
        pairs.extend(group.into_iter().map(|pair| if cells { pair.cell(cell) } else { pair }));
    }
    let unsorted = file("in.sam");
    fs::write(&unsorted, sam_of(&pairs)).unwrap();
    let (sorted, staged, fused) = (file("sorted.bam"), file("staged.bam"), file("fused.bam"));
    sort(&unsorted, &sorted, &[]);
    run_dedup(&sorted, &staged, &["--strategy", "paired", "--threads", threads]);
    let mut args = vec!["runall", "--start-from", "sort", "--stop-after", "dedup"];
    args.extend(["-i", p(&unsorted), "-o", p(&fused), "--threads", threads]);
    args.extend(["--dedup::strategy", "paired"]);
    run(&args);
    let expected = marked(&read_bam_output(&staged).1);
    assert_eq!(expected.len(), 200);
    assert!(expected.iter().all(|name| name.starts_with("copy")));
    assert_eq!(marked(&read_bam_output(&fused).1), expected);
}

/// A fully mapped pair whose other record is absent from the input has both ends, the other from
/// its `MC` tag.
#[rstest]
fn a_pair_without_its_mate_record_has_both_ends(
    #[values(0, 1)] kept: usize,
    #[values(true, false)] lower: bool,
    #[values(PAIRED, NO_UMI)] args: &[&str],
) {
    let mut full = String::new();
    Pair::full("AAAA-CCCC").write_sam(&mut full);
    let half =
        if lower { Pair::r1_only(LOWER, "AAAA-CCCC") } else { Pair::r2_only(UPPER, "AAAA-CCCC") };
    let mut sam = sam_of(&[half]);
    writeln!(sam, "{}", full.lines().nth(kept).unwrap()).unwrap();
    assert_eq!(marked(&dedup(&sam, args)), BTreeSet::from(["half".to_string()]));
}

/// Reads a TSV as rows of column name to value.
fn tsv_rows(path: &Path) -> Vec<BTreeMap<String, String>> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|line| {
            header.iter().zip(line.split('\t')).map(|(k, v)| ((*k).to_string(), v.to_string()))
        })
        .map(Iterator::collect)
        .collect()
}

#[test]
fn the_duplication_ladder_counts_copies() {
    let dir = TempDir::new().unwrap();
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("copy"),
        Pair::r1_only(LOWER, "GGGG-CCCC").named("other"),
    ];
    let input = sort_sam(&dir, &sam_of(&pairs));
    let (output, ladder) = (dir.path().join("out.bam"), dir.path().join("ladder.txt"));
    let args =
        ["--strategy", "paired", "--duplication-ladder", p(&ladder), "--ladder-interval", "1"];
    run_dedup(&input, &output, &args);
    let rows = tsv_rows(&ladder);
    let last = rows.last().expect("a ladder row");
    assert_eq!(last["templates_seen"], "3");
    assert!((last["duplicate_fraction"].parse::<f64>().unwrap() - 1.0 / 3.0).abs() < 1e-6);
}

/// Templates passed through untouched neither mark copies nor are marked as copies.
#[rstest]
#[case::unmapped("--include-unmapped")]
#[case::invalid_umis("--include-invalid-umis")]
fn copies_are_marked_among_templates_passed_through(#[case] flag: &str) {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC"),
        Pair::new("unmapped", None, None, "AAAA-CCCC"),
        Pair::r1_only(LOWER, "AANA-CCCC").named("invalid"),
        Pair::new(
            "invalid_pair",
            Some(("chr2", 501, false)),
            Some(("chr2", 701, true)),
            "GGNG-TTTT",
        ),
        Pair::r2_only(("chr2", 701, true), "GGAG-TTTT").named("near_invalid"),
    ];
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs));
    let output = dir.path().join("out.bam");
    run_dedup(&input, &output, &["--strategy", "paired", "--edits", "1", flag]);
    let records = read_bam_output(&output).1;
    let names: BTreeSet<String> = records.iter().map(name_of).collect();
    assert_eq!(names.contains("unmapped"), flag == "--include-unmapped");
    assert_eq!(names.contains("invalid"), flag == "--include-invalid-umis");
    assert_eq!(marked(&records), BTreeSet::from(["half".to_string()]));
}

/// Pairs of several libraries and cells at the same positions, in one batch, mark only copies of
/// their own library and cell.
#[test]
fn libraries_and_cells_at_one_position_mark_their_own_copies() {
    let mut pairs = Vec::new();
    for (i, (read_group, cell)) in
        [("A", "AAAA"), ("A", "CCCC"), ("B", "AAAA"), ("B", "CCCC")].into_iter().enumerate()
    {
        let umi = ["AAAA-CCCC", "GGGG-TTTT"][i % 2];
        let other = ["GGGG-TTTT", "AAAA-CCCC"][i % 2];
        let full = Pair::full(umi).named(&format!("full{i}"));
        let copy = Pair::r1_only(LOWER, umi).named(&format!("copy{i}"));
        let other = Pair::r2_only(UPPER, other).named(&format!("other{i}"));
        for pair in [full, copy, other] {
            pairs.push(pair.read_group(read_group).cell(cell));
        }
    }
    let marked = marked(&dedup(&sam_of(&pairs), PAIRED));
    let expected: BTreeSet<String> = (0..4).map(|i| format!("copy{i}")).collect();
    assert_eq!(marked, expected);
}

/// Copies before a long tail of unmapped templates are marked, and the memory held for the ends of
/// fully mapped pairs is logged.
#[test]
fn copies_are_marked_before_a_long_unmapped_tail() {
    let mut pairs = vec![Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")];
    pairs.extend((0..5_000).map(|i| Pair::new(&format!("u{i}"), None, None, "AAAA-CCCC")));
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs));
    let output = dir.path().join("out.bam");
    let args = ["--strategy", "paired", "--include-unmapped", "--threads", "4"];
    let logs = run_and_capture_logs("dedup", &input, &output, &args);
    let records = read_bam_output(&output).1;
    assert_eq!(records.len(), 10_004);
    assert_eq!(marked(&records), BTreeSet::from(["half".to_string()]));
    assert!(logs.contains("Most memory held for the ends of fully mapped pairs"), "{logs}");
}

#[test]
fn no_half_mapped_copies_leaves_copies_unmarked() {
    let pairs = [Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")];
    assert!(is_marked(&pairs, PAIRED));
    assert!(!is_marked(&pairs, &[PAIRED, &["--no-half-mapped-copies"]].concat()));

    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs));
    let output = dir.path().join("out.bam");
    let logs = run_and_capture_logs("dedup", &input, &output, &["--no-half-mapped-copies"]);
    assert!(!logs.contains("ends of fully mapped pairs"), "{logs}");
}

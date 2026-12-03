//! Half-mapped pairs that are copies of a fully mapped pair: `group` gives them its molecule and
//! writes them there, `sort` keeps them there, and consensus uses only their mapped read.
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
use crate::helpers::bam_generator::write_bam;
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

const PARALLEL_PAIRED: &[&str] = &["--strategy", "paired", "--parallel-group-min-templates", "0"];

const PARALLEL_ADJACENCY: &[&str] =
    &["--strategy", "adjacency", "--parallel-group-min-templates", "0"];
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

    fn without_mate_cigar(mut self) -> Self {
        self.mate_cigar = false;
        self
    }

    fn write_sam(&self, sam: &mut String) {
        for (own, mate, segment) in [(self.r1, self.r2, 0x40), (self.r2, self.r1, 0x80)] {
            let mut flags = 0x1 | segment;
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
                "I".repeat(10),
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

fn dedup(sam: &str, args: &[&str]) -> Vec<RecordBuf> {
    output_of("dedup", sam, args)
}

fn group(sam: &str, args: &[&str]) -> Vec<RecordBuf> {
    output_of("group", sam, args)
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

/// The molecule identifier of the template called `name`, which all its records must have.
fn mi_of_template(records: &[RecordBuf], name: &str) -> String {
    let mis: BTreeSet<_> =
        records.iter().filter(|r| name_of(r) == name).map(|r| mi_of(r).expect("an MI")).collect();
    assert_eq!(mis.len(), 1, "{name}: {mis:?}");
    mis.into_iter().next().unwrap()
}

/// The templates of each molecule, both strands together, and whether its records are contiguous.
fn molecules(records: &[RecordBuf]) -> BTreeSet<BTreeSet<String>> {
    let base = |r: &RecordBuf| mi_of(r).expect("an MI").split('/').next().unwrap().to_string();
    let mut molecules: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut last = None;
    for record in records {
        let base = base(record);
        if last.as_ref() != Some(&base) {
            assert!(!molecules.contains_key(&base), "molecule {base} is not contiguous");
        }
        molecules.entry(base.clone()).or_default().insert(name_of(record));
        last = Some(base);
    }
    molecules.into_values().collect()
}

fn names(names: &[&str]) -> BTreeSet<String> {
    names.iter().map(ToString::to_string).collect()
}

fn deep_family() -> Vec<Pair> {
    let mut pairs: Vec<Pair> =
        (0..5).map(|i| Pair::full("ACGTACGTA-TTGCAAGCT").named(&format!("full{i}"))).collect();
    for i in 0..3 {
        let lower = Pair::r1_only(LOWER, "ACGTACGTA-TTGCAAGCT");
        let upper = Pair::r2_only(UPPER, "ACGTACGTA-TTGCAAGCT");
        pairs.extend([lower.named(&format!("lower{i}")), upper.named(&format!("upper{i}"))]);
    }
    pairs
}

#[rstest]
fn group_gives_copies_their_molecule(
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY, NO_UMI)] args: &[&str],
) {
    let full = Pair::full("AAAA-CCCC");
    for half in [Pair::r1_only(LOWER, "AAAA-CCCC"), Pair::r2_only(UPPER, "AAAA-CCCC")] {
        let records = group(&sam_of(&[full.clone(), half]), args);
        assert_eq!(records.len(), 4, "both records of the copy are kept");
        assert_eq!(mi_of_template(&records, "half"), mi_of_template(&records, "full"));
    }
    assert_eq!(molecules(&group(&sam_of(&deep_family()), args)).len(), 1);
}

#[rstest]
#[case::other_umi(Pair::r1_only(LOWER, "GGGG-CCCC"))]
#[case::other_position(Pair::r1_only(("chr1", 502, false), "AAAA-CCCC"))]
#[case::other_strand(Pair::r1_only(("chr1", 492, true), "AAAA-CCCC"))]
#[case::other_contig(Pair::r1_only(("chr2", 501, false), "AAAA-CCCC"))]
#[case::other_library(Pair::r1_only(LOWER, "AAAA-CCCC").read_group("B"))]
fn group_keeps_other_half_mapped_templates_apart(
    #[case] half: Pair,
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY)] args: &[&str],
) {
    let records = group(&sam_of(&[Pair::full("AAAA-CCCC"), half]), args);
    assert_eq!(molecules(&records), BTreeSet::from([names(&["full"]), names(&["half"])]));
}

#[test]
fn group_keeps_cells_apart() {
    let full = Pair::full("AAAA-CCCC");
    let half = Pair::r1_only(LOWER, "AAAA-CCCC").cell("TTTT");
    let pairs = [full.clone().cell("ACGT"), half.clone()];
    assert_eq!(molecules(&group(&sam_of(&pairs), PAIRED)).len(), 2);
    assert_eq!(molecules(&group(&sam_of(&[full.cell("TTTT"), half]), PAIRED)).len(), 1);
}

/// Where two pairs with different second ends match equally, `group` keeps the template apart and
/// `dedup` does not mark it.
#[rstest]
fn an_ambiguous_end_stays_on_its_own(#[values(PAIRED, IDENTITY)] args: &[&str]) {
    let longer = Pair::new("longer", Some(LOWER), Some(("chr1", 801, true)), "AAAA-CCCC");
    let sam = sam_of(&[Pair::full("AAAA-CCCC"), longer, Pair::r1_only(LOWER, "AAAA-CCCC")]);
    let records = group(&sam, args);
    let alone = BTreeSet::from([names(&["full"]), names(&["longer"]), names(&["half"])]);
    assert_eq!(molecules(&records), alone);
    assert!(records.iter().all(|r| r.data().get(&SamTag::TC.to_noodles_tag()).is_none()));
    assert!(marked(&dedup(&sam, args)).is_empty());
}

/// As above, but the template is from the other strand, which only `--no-umi` ignores.
#[rstest]
#[case::paired(PAIRED, false)]
#[case::adjacency(ADJACENCY, false)]
#[case::no_umi(NO_UMI, true)]
fn an_ambiguous_end_of_the_other_strand(#[case] args: &[&str], #[case] expected: bool) {
    let longer = Pair::new("longer", Some(LOWER), Some(("chr1", 801, true)), "AAAA-CCCC");
    let pairs = [Pair::full("AAAA-CCCC"), longer, Pair::r2_only(LOWER, "CCCC-AAAA")];
    assert_eq!(is_marked(&pairs, args), expected);
}

/// Two molecules of one position match equally, so `group` joins the template to neither.
#[rstest]
fn two_molecules_are_not_bridged(
    #[values(PAIRED, ADJACENCY, PARALLEL_PAIRED, PARALLEL_ADJACENCY)] args: &[&str],
) {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::full("GGTT-CCCC").named("other"),
        Pair::r2_only(UPPER, "AATT-CCCC"),
    ];
    let sam = sam_of(&pairs);
    let args = [args, &["--edits", "2"]].concat();
    let alone = BTreeSet::from([names(&["full"]), names(&["other"]), names(&["half"])]);
    assert_eq!(molecules(&group(&sam, &args)), alone);
    assert!(marked(&dedup(&sam, &[&args[..2], &["--edits", "2"]].concat())).is_empty());
}

/// Copies neither seed molecules nor count towards the assignment of fully mapped pairs.
#[rstest]
fn copies_do_not_change_the_other_molecules(
    #[values("paired", "edit", "adjacency", "identity")] strategy: &str,
) {
    let mut pairs = Vec::new();
    for (i, (umi, count)) in
        [("AAAAAA", 3), ("AAAAAT", 2), ("AAAATT", 1), ("AATTTT", 2)].into_iter().enumerate()
    {
        let of = |j: i32| Pair::full(&format!("{umi}-CCCCCC")).named(&format!("full{i}.{j}"));
        pairs.extend((0..count).map(of));
    }
    let args = ["--strategy", strategy, "--edits", "1"];
    let without = molecules(&group(&sam_of(&pairs), &args));
    for (i, umi) in ["AAAATT"; 9].into_iter().enumerate() {
        pairs.push(Pair::r1_only(LOWER, &format!("{umi}-CCCCCC")).named(&format!("half{i}")));
    }
    let with: BTreeSet<BTreeSet<String>> = molecules(&group(&sam_of(&pairs), &args))
        .into_iter()
        .map(|names| names.into_iter().filter(|name| name.starts_with("full")).collect())
        .filter(|names: &BTreeSet<String>| !names.is_empty())
        .collect();
    assert_eq!(with, without);
}

/// A filtered pair is in no molecule, so the template beside it is grouped on its own.
#[test]
fn a_copy_of_a_filtered_pair_is_kept() {
    let sam = sam_of(&[Pair::full("AAAA-CCCC").mapq(0), Pair::r1_only(LOWER, "AAAA-CCCC")]);
    assert_eq!(molecules(&group(&sam, PAIRED)), BTreeSet::from([names(&["half"])]));
}

/// Families with no fully mapped pair, as at a breakpoint, are grouped as before.
#[rstest]
fn half_mapped_families_are_grouped_alone(
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY, NO_UMI)] args: &[&str],
) {
    let pairs: Vec<Pair> = (0..3)
        .map(|i| Pair::r1_only(LOWER, "AAAA-CCCC").named(&format!("half{i}")))
        .chain([Pair::new("full", Some(("chr1", 502, false)), Some(UPPER), "AAAA-CCCC")])
        .collect();
    let records = group(&sam_of(&pairs), args);
    let halves = names(&["half0", "half1", "half2"]);
    assert_eq!(molecules(&records), BTreeSet::from([halves, names(&["full"])]));
}

/// Pairs that share a start but not an end are told apart by UMI, and their copies do not
/// interleave with one another's groups.
#[rstest]
fn copies_do_not_split_the_groups_around_them(#[values(PAIRED, ADJACENCY)] args: &[&str]) {
    let mut pairs = Vec::new();
    let mut expected = BTreeSet::new();
    for (end, umi) in ["ACGTAC", "CGTACA", "GTACAC", "TACACG", "AAGGTT"].into_iter().enumerate() {
        let upper = ("chr1", 701 + u32::try_from(end).unwrap(), true);
        let mut molecule = BTreeSet::new();
        for i in 0..4 {
            let (full, copy) = (format!("full{end}.{i}"), format!("copy{end}.{i}"));
            let umi = |other: &str| format!("{umi}-{other}");
            pairs.push(Pair::new(&full, Some(LOWER), Some(upper), &umi("CCCCCC")));
            pairs.push(Pair::r1_only(LOWER, &umi("CCCCCC")).named(&copy));
            molecule.extend([full, copy]);
        }
        expected.insert(molecule);
    }
    assert_eq!(molecules(&group(&sam_of(&pairs), args)), expected);
}

/// A pair in another library or cell does not make an end ambiguous.
#[rstest]
#[case::library(Pair::read_group, "A", "B")]
#[case::cell(Pair::cell, "AAAA", "ACGT")]
fn copies_are_grouped_within_a_library_and_cell(
    #[case] set: fn(Pair, &'static str) -> Pair,
    #[case] other: &'static str,
    #[case] own: &'static str,
) {
    let elsewhere = Pair::new("elsewhere", Some(LOWER), Some(("chr1", 801, true)), "AAAA-CCCC");
    let pairs = [
        set(elsewhere, other),
        set(Pair::full("AAAA-CCCC"), own),
        set(Pair::r1_only(LOWER, "AAAA-CCCC"), own),
    ];
    assert_eq!(
        molecules(&group(&sam_of(&pairs), PAIRED)),
        BTreeSet::from([names(&["elsewhere"]), names(&["full", "half"])])
    );
}

/// The strand suffix follows the copy's own orientation, so it can be the other strand's only read.
#[test]
fn an_opposite_strand_copy_is_the_other_strand_of_the_molecule() {
    for (full, half) in [
        (Pair::full("AAAA-CCCC"), Pair::r2_only(LOWER, "CCCC-AAAA")),
        (Pair::full("AAAA-CCCC"), Pair::r1_only(UPPER, "CCCC-AAAA")),
        (Pair::flipped("CCCC-AAAA"), Pair::r1_only(LOWER, "AAAA-CCCC")),
        (Pair::full("CCCC-AAAA"), Pair::r2_only(LOWER, "AAAA-CCCC")),
    ] {
        let alone = mi_of_template(&group(&sam_of(std::slice::from_ref(&full)), PAIRED), "full");
        let both = group(&sam_of(&[full.clone(), half.clone()]), PAIRED);
        assert_eq!(mi_of_template(&both, "full"), alone);
        let other = if alone.ends_with("/A") { "0/B" } else { "0/A" };
        assert_eq!(mi_of_template(&both, "half"), other);

        // What the copy would have got if its other read had mapped.
        let flipped = if full.r1 == Some(LOWER) {
            Pair::flipped(&full.umi.split('-').rev().collect::<Vec<_>>().join("-"))
        } else {
            Pair::full(&full.umi.split('-').rev().collect::<Vec<_>>().join("-"))
        };
        let mapped = group(&sam_of(&[full, flipped.named("half")]), PAIRED);
        assert_eq!(mi_of_template(&mapped, "half"), other);
    }
    for args in [IDENTITY, EDIT, ADJACENCY, NO_UMI] {
        let pairs = [Pair::full("AAAA-CCCC"), Pair::r2_only(LOWER, "CCCC-AAAA")];
        assert_eq!(molecules(&group(&sam_of(&pairs), args)).len(), 2, "{args:?}");
    }
}

fn int_tag(record: &RecordBuf, tag: SamTag) -> Option<i64> {
    record.data().get(&tag.to_noodles_tag()).and_then(Value::as_int)
}

/// Consensus depth counts the mapped reads of copies and nothing else, and the consensus UMI is
/// that of the fully mapped pairs.
#[cfg(feature = "consensus")]
#[rstest]
#[case::deep(deep_family(), [8, 8], "ACGTACGTA-TTGCAAGCT")]
#[case::mini(vec![Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")], [2, 1], "AAAA-CCCC")]
fn consensus_uses_the_mapped_reads_of_copies(
    #[case] pairs: Vec<Pair>,
    #[case] depths: [i64; 2],
    #[case] umi: &str,
    #[values("true", "false")] allow_unmapped: &str,
) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (grouped, called) = (file("grouped.bam"), file("called.bam"));
    run_command("group", &sort_sam(&dir, &sam_of(&pairs)), &grouped, IDENTITY_FOR_SIMPLEX);
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    run(&["simplex", "-i", p(&grouped), "-o", p(&called), "--min-reads", "1", &unmapped]);
    let records = read_bam_output(&called).1;
    assert_eq!(records.len(), 2, "one consensus pair");
    for (record, depth) in records.iter().zip(depths) {
        assert_eq!(int_tag(record, SamTag::CD), Some(depth));
        match record.data().get(&SamTag::RX.to_noodles_tag()) {
            Some(Value::String(rx)) => assert_eq!(rx.to_string(), umi),
            other => panic!("no UMI: {other:?}"),
        }
    }
}

const IDENTITY_FOR_SIMPLEX: &[&str] = &["--strategy", "identity"];

/// Pairs at many positions with copies, ambiguous copies and lone half-mapped templates.
fn many_templates() -> Vec<Pair> {
    let mut pairs = Vec::new();
    for i in 0..900u32 {
        let contig = ["chr1", "chr2", "chr3"][(i % 3) as usize];
        let lower = Some((contig, 1_000 + 37 * (i / 2), false));
        let upper = Some((contig, 1_300 + 37 * i, true));
        let umi = ["ACGTAC-TGCATG", "CATCAT-GGATCC"][(i / 5 % 2) as usize];
        for j in 0..=(i % 2) {
            pairs.push(Pair::new(&format!("full{i}.{j}"), lower, upper, umi));
        }
        match i % 4 {
            0 | 1 => {
                let (r1, r2) = if i % 4 == 0 { (lower, None) } else { (None, upper) };
                pairs.push(Pair::new(&format!("half{i}"), r1, r2, umi));
            }
            2 => pairs.push(Pair::new(&format!("half{i}"), lower, None, "GTGTGT-GTGTGT")),
            _ => {}
        }
    }
    pairs
}

/// The molecule with the closest UMI gets the template, whatever its second end is.
#[rstest]
#[case::exact_over_close("AAAACC", &["AAAACC", "AAAACT"], Some(0))]
#[case::exact_over_close_in_any_order("AAAACT", &["AAAACC", "AAAACT"], Some(1))]
#[case::close_over_far("AAAAGT", &["AACCGT", "AAACGT"], Some(1))]
#[case::one_error("AAAACG", &["AAAACC", "TTTTTT"], Some(0))]
#[case::two_as_close("AAAACC", &["AAAACG", "AAAACT"], None)]
#[case::two_errors("AAAAGG", &["AAAACC", "TTTTTT"], None)]
fn the_closest_molecule_wins(
    #[case] umi: &str,
    #[case] molecules_at_end: &[&str],
    #[case] expected: Option<usize>,
    #[values("paired", "adjacency", "edit")] strategy: &str,
) {
    let mut pairs = Vec::new();
    for (i, known) in molecules_at_end.iter().enumerate() {
        let far = 701 + 100 * u32::try_from(i).unwrap();
        let full = Pair::new("", Some(LOWER), Some(("chr1", far, true)), "");
        for j in 0..3 {
            let mut pair = full.clone().named(&format!("full{i}.{j}"));
            pair.umi = format!("{known}-CCCCCC");
            pairs.push(pair);
        }
    }
    pairs.push(Pair::r1_only(LOWER, &format!("{umi}-CCCCCC")));
    let args = ["--strategy", strategy, "--edits", "1"];
    let records = group(&sam_of(&pairs), &args);
    let half = mi_of_template(&records, "half");
    for i in 0..molecules_at_end.len() {
        let full = mi_of_template(&records, &format!("full{i}.0"));
        assert_eq!(half == full, expected == Some(i), "{i}: {half} {full}");
    }
}

/// The read that did not map still read its UMI segment, so a copy joins a molecule only if its
/// whole UMI is within `--edits` of the molecule's, and the whole UMI breaks a tie at the mapped
/// end. `dedup` marks a copy within `--edits` of any molecule.
#[rstest]
#[case::mapped_end_only(Pair::r1_only(LOWER, "AATTAA-GGGGGG"), &["AAAAAA-CCCCCC"], None)]
#[case::tie_at_the_mapped_end(
    Pair::r1_only(LOWER, "AAAAAA-GGGGGG"),
    &["AAAAAA-CCCCCC", "AAAAAA-GGGGGG"],
    Some(1)
)]
#[case::closer_in_all(
    Pair::r1_only(LOWER, "AAAAAA-CCCCCT"),
    &["AAAAAA-CCCCCC", "AAAAAA-CCTTTT"],
    Some(0)
)]
#[case::as_close_in_all(
    Pair::r1_only(LOWER, "AAAAAA-CCCCTT"),
    &["AAAAAA-CCCCCC", "AAAAAA-CCTTTT"],
    None
)]
#[case::other_strand(
    Pair::r2_only(LOWER, "GGGGGG-AAAAAA"),
    &["AAAAAA-GGGGGG", "AAAAAA-CCCCCC"],
    Some(0)
)]
fn the_whole_umi_is_compared(
    #[case] half: Pair,
    #[case] molecules_at_end: &[&str],
    #[case] expected: Option<usize>,
) {
    let args = ["--strategy", "paired", "--edits", "2"];
    let mut pairs: Vec<Pair> = molecules_at_end
        .iter()
        .enumerate()
        .map(|(i, known)| Pair::full(known).named(&format!("full{i}")))
        .collect();
    pairs.push(half);
    let records = group(&sam_of(&pairs), &args);
    let half = mi_of_template(&records, "half");
    for i in 0..molecules_at_end.len() {
        let full = mi_of_template(&records, &format!("full{i}"));
        let base = |mi: &str| mi.split('/').next().unwrap().to_string();
        assert_eq!(base(&half) == base(&full), expected == Some(i), "{i}: {half} {full}");
    }
}

/// A UMI with an error on the mapped end joins within `--edits`, as it would had both reads mapped.
#[rstest]
#[case(0, false)]
#[case(1, true)]
fn an_umi_error_joins_within_the_edits(#[case] edits: u32, #[case] expected: bool) {
    let dir = TempDir::new().unwrap();
    let (grouped, again) = (dir.path().join("grouped.bam"), dir.path().join("again.bam"));
    let pairs = [Pair::full("AAAACC-CCCCCC"), Pair::r1_only(LOWER, "AAAACT-CCCCCC")];
    let args = ["--strategy", "paired", "--edits", &edits.to_string()];
    run_command("group", &sort_sam(&dir, &sam_of(&pairs)), &grouped, &args);
    run_command("group", &grouped, &again, &args);
    for output in [&grouped, &again] {
        let records = read_bam_output(output).1;
        let joined = mi_of_template(&records, "half") == mi_of_template(&records, "full");
        assert_eq!(joined, expected);
    }
}

/// A copy has its molecule's template coordinate, on both its records; no other record has one.
#[test]
fn copies_carry_the_template_coordinate() {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r2_only(UPPER, "AAAA-CCCC").named("copy"),
        Pair::r1_only(("chr2", 501, false), "AAAA-CCCC").named("alone"),
    ];
    for record in group(&sam_of(&pairs), PAIRED) {
        let tc = record.data().get(&SamTag::TC.to_noodles_tag()).map(|tc| format!("{tc:?}"));
        match name_of(&record).as_str() {
            "copy" => assert_eq!(tc.unwrap(), "Array(Int32([0, 501, 0, 0, 710, 1]))"),
            _ => assert_eq!(tc, None),
        }
    }
}

/// The family sizes are those of the output.
#[rstest]
fn family_sizes_count_copies(#[values("1", "4")] threads: &str) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (grouped, sizes, metrics) = (file("out.bam"), file("sizes.txt"), file("metrics.txt"));
    let mut args = vec!["--strategy", "adjacency", "--threads", threads];
    args.extend(["--family-size-histogram", p(&sizes), "--grouping-metrics", p(&metrics)]);
    run_command("group", &sort_sam(&dir, &sam_of(&many_templates())), &grouped, &args);

    let mut families: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for record in read_bam_output(&grouped).1 {
        families.entry(mi_of(&record).unwrap()).or_default().insert(name_of(&record));
    }
    let mut expected: BTreeMap<String, u64> = BTreeMap::new();
    for family in families.values() {
        *expected.entry(family.len().to_string()).or_default() += 1;
    }
    let text = fs::read_to_string(&sizes).unwrap();
    let written: BTreeMap<String, u64> = text
        .lines()
        .skip(1)
        .map(|line| line.split('\t').collect::<Vec<_>>())
        .map(|fields| (fields[0].to_string(), fields[1].parse().unwrap()))
        .collect();
    assert_eq!(written, expected);
    assert!(expected.len() > 2, "{expected:?}");
    let records: usize = many_templates().len() * 2;
    let metrics = fs::read_to_string(&metrics).unwrap();
    assert!(metrics.lines().nth(1).unwrap().starts_with(&records.to_string()), "{metrics}");
}

/// The records a copy's molecule is written with, whatever the output is.
#[rstest]
fn the_output_does_not_depend_on_how_it_is_written(
    #[values("paired", "adjacency")] strategy: &str,
) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let sorted = sort_sam(&dir, &sam_of(&many_templates()));
    let args = ["--strategy", strategy, "--threads", "4"];
    let written = file("file.bam");
    let log = run_and_capture_logs("group", &sorted, &written, &args);
    assert!(log.contains("Half-mapped templates in the molecule"), "{log}");
    let expected = decompressed_records_without_pg(&written);
    assert!(fs::read(&written).unwrap().ends_with(&fgumi_lib::bgzf_reader::BGZF_EOF));

    let streamed = file("stream.bam");
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["group", "-i", p(&sorted), "-o", "-"])
        .args(args)
        .output()
        .unwrap();
    assert!(output.status.success());
    fs::write(&streamed, output.stdout).unwrap();
    assert!(decompressed_records_without_pg(&streamed) == expected);
}

/// A CRAM output has the same molecules in the same order.
#[cfg(feature = "cram")]
#[test]
fn cram_output_has_copies_in_their_molecules() {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (reference, cram, bam) = (file("ref.fa"), file("out.cram"), file("out.bam"));
    let bases = "A".repeat(1_000_000);
    fs::write(&reference, ["chr1", "chr2", "chr3"].map(|c| format!(">{c}\n{bases}\n")).concat())
        .unwrap();
    let run_with_reference = |args: &[&str]| {
        let output = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
            .args(["--reference", p(&reference)])
            .args(args)
            .output()
            .unwrap();
        assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    };
    let sorted = sort_sam(&dir, &sam_of(&many_templates()));
    for output in [&cram, &bam] {
        let args = ["group", "-i", p(&sorted), "-o", p(output), "--strategy", "adjacency"];
        run_with_reference(&args);
    }
    let read = |input: &Path| {
        let records = file("records.bam");
        run_with_reference(&["downsample", "-f", "1.0", "-i", p(input), "-o", p(&records)]);
        let records = read_bam_output(&records).1;
        records.iter().map(|r| (name_of(r), mi_of(r), r.flags().bits())).collect::<Vec<_>>()
    };
    assert_eq!(read(&cram), read(&bam));
}

/// `fgumi sort` keeps the copies in their molecules, and grouping its output changes nothing.
#[rstest]
fn sorting_again_keeps_copies_in_their_molecules(
    #[values("paired", "adjacency", "identity")] strategy: &str,
) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let args = ["--strategy", strategy];
    let sorted = sort_sam(&dir, &sam_of(&many_templates()));
    let (grouped, resorted, again) = (file("grouped.bam"), file("resorted.bam"), file("again.bam"));
    run_command("group", &sorted, &grouped, &args);
    let records = read_bam_output(&grouped).1;
    let copies = records.iter().filter(|r| r.data().get(&SamTag::TC.to_noodles_tag()).is_some());
    assert!(copies.count() > 100);

    let shuffled = file("shuffled.bam");
    run(&["sort", "-i", p(&grouped), "-o", p(&shuffled), "--order", "queryname"]);
    for input in [&grouped, &shuffled] {
        for (threads, memory) in [("1", "768M"), ("4", "768M"), ("4", "1M")] {
            sort(input, &resorted, &["--threads", threads, "--max-memory", memory]);
            assert_bam_sorted(&resorted, "template-coordinate", Some("mi"));
            assert_eq!(molecules(&read_bam_output(&resorted).1), molecules(&records));
        }
    }
    run_command("group", &resorted, &again, &args);
    assert_eq!(molecules(&read_bam_output(&again).1), molecules(&records));
    run_command("dedup", &resorted, &again, &args);
    assert_eq!(
        marked(&read_bam_output(&again).1),
        marked(&dedup(&sam_of(&many_templates()), &args))
    );
}

/// `records` with those of half-mapped templates after the rest, as another tool sorts them.
fn as_other_tools_sort(records: Vec<RecordBuf>) -> Vec<RecordBuf> {
    let (halves, mut rest): (Vec<_>, Vec<_>) =
        records.into_iter().partition(|record| name_of(record).starts_with("half"));
    rest.extend(halves);
    rest
}

fn write_records(path: &Path, header: &noodles::sam::Header, records: &[RecordBuf]) {
    let raw: Vec<_> = records
        .iter()
        .map(|r| fgumi_raw_bam::encode_record_buf_to_raw(r, header).unwrap())
        .collect();
    write_bam(path, header, &raw);
}

fn three_molecules() -> Vec<Pair> {
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::full("AAAA-CCCC").named("full2"),
        Pair::r1_only(LOWER, "AAAA-CCCC"),
        Pair::full("GGGG-CCCC").named("other"),
        Pair::new("later", Some(("chr1", 601, false)), Some(UPPER), "AAAA-CCCC"),
    ]
}

/// The commands that read the records of a molecule together, with the options they need.
#[cfg(feature = "consensus")]
const MOLECULE_READERS: &[&[&str]] = &[
    &["simplex", "--min-reads", "1"],
    &["duplex", "--min-reads", "1,1,0"],
    &["codec", "--min-reads", "1"],
    &["downsample", "--fraction", "1.0"],
];

#[cfg(feature = "consensus")]
fn read_molecules(reader: &[&str], input: &Path, output: &Path) -> Result<(), String> {
    let args = [&reader[..1], &["-i", p(input), "-o", p(output)], &reader[1..]].concat();
    let output =
        std::process::Command::new(env!("CARGO_BIN_EXE_fgumi")).args(args).output().unwrap();
    let log = String::from_utf8_lossy(&output.stderr).into_owned();
    if output.status.success() { Ok(()) } else { Err(log) }
}

/// Copies that another tool has sorted away from their molecule are an error, wherever the
/// molecule is, and sorting with `fgumi sort` puts it right.
#[cfg(feature = "consensus")]
#[rstest]
fn copies_away_from_their_molecule_are_an_error(#[values(1, 2, 3)] molecules_kept: usize) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (grouped, output) = (file("grouped.bam"), file("output.bam"));
    let sam = sam_of(&three_molecules());
    run_command("group", &sort_sam(&dir, &sam), &grouped, PAIRED);
    let (header, mut records) = read_bam_output(&grouped);
    records.retain(|record| match name_of(record).as_str() {
        "other" => molecules_kept > 1,
        "later" => molecules_kept > 2,
        _ => true,
    });
    let moved = file("moved.bam");
    write_records(&moved, &header, &as_other_tools_sort(records));
    for reader in MOLECULE_READERS {
        read_molecules(reader, &grouped, &output).unwrap();
        // Beside the last molecule, the copy is in place.
        let found = read_molecules(reader, &moved, &output);
        assert_eq!(found.is_ok(), molecules_kept == 1, "{reader:?}: {found:?}");
        if let Err(log) = found {
            assert!(log.contains("Run `fgumi sort --order template-coordinate`"), "{log}");
        }
    }
    let sorted = file("sorted.bam");
    sort(&moved, &sorted, &[]);
    for reader in MOLECULE_READERS {
        read_molecules(reader, &sorted, &output).unwrap();
    }
}

/// The metrics count fully mapped templates only, so it does not matter to them where copies are.
#[cfg(feature = "consensus")]
#[rstest]
fn metrics_do_not_depend_on_copies(
    #[values("simplex-metrics", "duplex-metrics")] command: &str,
    #[values("grouped", "moved", "without")] input: &str,
) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let grouped = file("grouped.bam");
    run_command("group", &sort_sam(&dir, &sam_of(&three_molecules())), &grouped, PAIRED);
    let (header, mut records) = read_bam_output(&grouped);
    match input {
        "moved" => records = as_other_tools_sort(records),
        "without" => records.retain(|record| name_of(record) != "half"),
        _ => {}
    }
    let changed = file("changed.bam");
    write_records(&changed, &header, &records);
    for (input, prefix) in [(&grouped, "expected"), (&changed, "found")] {
        read_molecules(&[command], input, &file(prefix)).unwrap();
    }
    for suffix in [".family_sizes.txt", ".umi_counts.txt"] {
        let read = |prefix: &str| fs::read_to_string(file(&format!("{prefix}{suffix}"))).unwrap();
        assert_eq!(read("found"), read("expected"));
    }
}

/// A copy whose pairs are not in the input is in order, so it is a molecule of its own.
#[cfg(feature = "consensus")]
#[test]
fn a_subset_without_the_pairs_of_a_copy_is_read() {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (grouped, subset, output) = (file("grouped.bam"), file("subset.bam"), file("output.bam"));
    let mut pairs = three_molecules();
    pairs.push(Pair::new("first", Some(("chr1", 401, false)), Some(UPPER), "AAAA-CCCC"));
    run_command("group", &sort_sam(&dir, &sam_of(&pairs)), &grouped, PAIRED);
    let (header, mut records) = read_bam_output(&grouped);
    records.retain(|record| !["full", "full2"].contains(&name_of(record).as_str()));
    assert!(records.iter().any(|record| name_of(record) == "half"));
    write_records(&subset, &header, &records);
    for reader in MOLECULE_READERS {
        read_molecules(reader, &subset, &output).unwrap();
    }
    run(&["simplex", "-i", p(&subset), "-o", p(&output), "--min-reads", "1"]);
    assert_eq!(read_bam_output(&output).1.len(), 6, "the other three molecules");
}

/// Merging sorted files keeps copies in their molecules.
#[test]
fn merged_files_stay_in_order() {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let grouped = file("grouped.bam");
    let args = ["--strategy", "adjacency"];
    run_command("group", &sort_sam(&dir, &sam_of(&many_templates())), &grouped, &args);
    let (header, records) = read_bam_output(&grouped);
    let (halves, rest): (Vec<_>, Vec<_>) =
        records.iter().cloned().partition(|record| name_of(record).starts_with("half"));
    for (name, records) in [("halves", halves), ("rest", rest)] {
        let (part, sorted) = (file("part.bam"), file(&format!("{name}.bam")));
        write_records(&part, &header, &records);
        sort(&part, &sorted, &[]);
    }
    let merged = file("merged.bam");
    let order = ["merge", "--order", "template-coordinate", "-o", p(&merged)];
    run(&[&order[..], &[p(&file("halves.bam")), p(&file("rest.bam"))]].concat());
    assert_bam_sorted(&merged, "template-coordinate", Some("mi"));
    assert_eq!(molecules(&read_bam_output(&merged).1), molecules(&records));
}

/// Input in template-coordinate order from another tool is grouped and marked alike.
#[test]
fn input_sorted_by_another_tool() {
    let dir = TempDir::new().unwrap();
    let header = HEADER.replace("SO:unsorted", "SO:unsorted\tGO:query\tSS:template-coordinate");
    let body = sam_of(&[Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")]);
    let input = dir.path().join("other.sam");
    fs::write(&input, body.replace(HEADER, &header)).unwrap();
    let (grouped, deduped) = (dir.path().join("group.bam"), dir.path().join("dedup.bam"));
    run_command("group", &input, &grouped, PAIRED);
    run_command("dedup", &input, &deduped, PAIRED);
    assert_eq!(molecules(&read_bam_output(&grouped).1), BTreeSet::from([names(&["full", "half"])]));
    assert_eq!(marked(&read_bam_output(&deduped).1), names(&["half"]));
}

/// `--realign-window` gives a copy's read the window of its segment.
#[test]
fn copies_have_the_realign_window_of_their_segment() {
    let dir = TempDir::new().unwrap();
    let grouped = dir.path().join("grouped.bam");
    let pairs = [Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")];
    let args = ["--strategy", "paired", "--realign-window"];
    run_command("group", &sort_sam(&dir, &sam_of(&pairs)), &grouped, &args);
    let windows: Vec<_> = read_bam_output(&grouped)
        .1
        .iter()
        .map(|record| record.data().get(&SamTag::RW.to_noodles_tag()).map(|rw| format!("{rw:?}")))
        .collect();
    assert_eq!(windows[0], windows[2]);
    assert!(windows[0].is_some() && windows[0] != windows[1] && windows[3].is_none());
}

/// A fused `runall` gives the same records as the separate commands, from sorting or from grouping,
/// with and without half-mapped templates.
#[cfg(feature = "consensus")]
#[rstest]
fn runall_matches_separate_commands(
    #[values("1", "4")] threads: &str,
    #[values(true, false)] half_mapped: bool,
    #[values("simplex", "duplex")] consensus: &str,
) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let unsorted = file("in.sam");
    let mut pairs = many_templates();
    pairs.retain(|pair| half_mapped || !pair.name.starts_with("half"));
    fs::write(&unsorted, sam_of(&pairs)).unwrap();
    let strategy = if consensus == "duplex" { "paired" } else { "adjacency" };
    let (sorted, grouped, called) = (file("sorted.bam"), file("grouped.bam"), file("called.bam"));
    let (rejected, sizes) = (file("rejected.bam"), file("sizes.txt"));
    sort(&unsorted, &sorted, &[]);
    let args = ["--strategy", strategy, "--family-size-histogram", p(&sizes)];
    run_command("group", &sorted, &grouped, &args);
    let min_reads = if consensus == "duplex" { "1,1,0" } else { "1" };
    let mut args = vec![consensus, "-i", p(&grouped), "-o", p(&called), "--min-reads", min_reads];
    args.extend(["--rejects", p(&rejected)]);
    run(&args);

    let fused = |from: &str, input: &Path, stop: &[&str], output: &Path| {
        let mut args = vec!["runall", "--start-from", from, "-i", p(input), "-o", p(output)];
        args.extend(["--threads", threads, "--group::strategy", strategy]);
        args.extend(stop);
        run(&args);
        read_bam_output(output).1
    };
    for (from, input) in [("sort", &unsorted), ("group", &sorted)] {
        let stop = ["--stop-after", "group"];
        let output = file("fused.group.bam");
        assert_eq!(fused(from, input, &stop, &output), read_bam_output(&grouped).1);

        let min_reads_option = format!("--{consensus}::min-reads");
        let (fused_rejected, fused_sizes) = (file("fused.rejected.bam"), file("fused.sizes.txt"));
        let mut stop = vec!["--stop-after", "consensus", "--consensus", consensus];
        stop.extend([&min_reads_option, min_reads]);
        stop.extend(["--rejects", p(&fused_rejected)]);
        stop.extend(["--group::family-size-histogram", p(&fused_sizes)]);
        let output = file("fused.bam");
        assert_eq!(fused(from, input, &stop, &output), read_bam_output(&called).1);
        assert_eq!(read_bam_output(&fused_rejected).1, read_bam_output(&rejected).1);
        assert_eq!(fs::read(&fused_sizes).unwrap(), fs::read(&sizes).unwrap());
    }
}

/// A fused `runall` finds the half-mapped templates when one is the first record of its input.
#[cfg(feature = "consensus")]
#[rstest]
fn runall_sees_a_half_mapped_first_record(#[values("in.sam", "in.bam")] input: &str) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let pairs = [Pair::r1_only(LOWER, "AAAA-CCCC"), Pair::full("AAAA-CCCC")];
    let (sam, bam, output) = (file("in.sam"), file("in.bam"), file("out.bam"));
    let input = file(input);
    fs::write(&sam, sam_of(&pairs)).unwrap();
    run(&["sort", "-i", p(&sam), "-o", p(&bam), "--order", "coordinate"]);
    let mut args = vec!["runall", "--start-from", "sort", "--stop-after", "consensus"];
    args.extend(["-i", p(&input), "-o", p(&output), "--consensus", "simplex"]);
    args.extend(["--group::strategy", "adjacency", "--simplex::min-reads", "1"]);
    run(&args);
    let depths: Vec<_> =
        read_bam_output(&output).1.iter().map(|r| int_tag(r, SamTag::CD)).collect();
    assert_eq!(depths, [Some(2), Some(1)]);
}

/// Without `MC` on its unmapped read, a copy still sorts and groups as one template, whichever read
/// mapped, and sorting and grouping its output again keeps it in its molecule.
#[rstest]
#[case::r1(Pair::r1_only(LOWER, "AAAA-CCCC"))]
#[case::r2(Pair::r2_only(UPPER, "AAAA-CCCC"))]
fn a_copy_without_mc_stays_whole(#[case] half: Pair) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::full("AAAA-CCCC").named("full1"),
        Pair::full("AAAA-CCCC").named("full2"),
        half.without_mate_cigar(),
    ];
    let (grouped, resorted, again) = (file("grouped.bam"), file("resorted.bam"), file("again.bam"));
    run_command("group", &sort_sam(&dir, &sam_of(&pairs)), &grouped, PAIRED);
    let records = read_bam_output(&grouped).1;
    assert_eq!(records.len(), 8);
    let expected = BTreeSet::from([names(&["full", "full1", "full2", "half"])]);
    assert_eq!(molecules(&records), expected);
    sort(&grouped, &resorted, &[]);
    run_command("group", &resorted, &again, PAIRED);
    let records = read_bam_output(&again).1;
    assert_eq!(records.len(), 8);
    assert_eq!(molecules(&records), expected);
}

/// With little memory for the groups held for copies, the oldest are written before the input
/// passes their ends, and copies read after that are grouped on their own.
#[test]
fn groups_are_written_early_to_stay_within_memory() {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("lower"),
        Pair::r2_only(UPPER, "AAAA-CCCC").named("upper"),
    ];
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs));
    let output = dir.path().join("out.bam");
    let args = [PAIRED, &["--max-memory", "1K", "--memory-per-thread", "false"]].concat();
    let log = run_and_capture_logs("group", &input, &output, &args);
    assert!(log.contains("1 position groups were written before the input passed"), "{log}");
    assert!(log.contains("read after their pairs were written: 2"), "{log}");
    let expected = BTreeSet::from([names(&["full"]), names(&["lower"]), names(&["upper"])]);
    assert_eq!(molecules(&read_bam_output(&output).1), expected);
}

/// A molecule longer than `--half-mapped-window` is written without waiting for copies of its
/// upper end, which are grouped on their own; copies of its lower end still join it.
#[rstest]
#[case::within(&["--half-mapped-window", "300"], true)]
#[case::beyond(&["--half-mapped-window", "100"], false)]
fn copies_of_the_upper_end_join_within_the_window(#[case] args: &[&str], #[case] joins: bool) {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("lower"),
        Pair::r2_only(UPPER, "AAAA-CCCC").named("upper"),
    ];
    let records = group(&sam_of(&pairs), &[PAIRED, args].concat());
    let expected = if joins {
        BTreeSet::from([names(&["full", "lower", "upper"])])
    } else {
        BTreeSet::from([names(&["full", "lower"]), names(&["upper"])])
    };
    assert_eq!(molecules(&records), expected);
}

/// Input sorted the way of earlier versions and other tools, with half-mapped templates after the
/// pairs of their contig, is grouped: the copies that come after their window stay on their own,
/// with a warning.
#[test]
fn copies_sorted_after_their_window_stay_on_their_own() {
    let dir = TempDir::new().unwrap();
    let header = HEADER.replace("SO:unsorted", "SO:unsorted\tGO:query\tSS:template-coordinate");
    let later = Pair::new(
        "later",
        Some(("chr1", 20_001, false)),
        Some(("chr1", 20_201, true)),
        "GGGG-TTTT",
    );
    let pairs = [Pair::full("AAAA-CCCC"), later, Pair::r1_only(LOWER, "AAAA-CCCC")];
    let input = dir.path().join("old.sam");
    fs::write(&input, sam_of(&pairs).replace(HEADER, &header)).unwrap();
    let grouped = dir.path().join("group.bam");
    let log = run_and_capture_logs("group", &input, &grouped, PAIRED);
    assert!(log.contains("Sort the input with this version"), "{log}");
    assert!(log.contains("read after their pairs were written: 1"), "{log}");
    let expected = BTreeSet::from([names(&["full"]), names(&["later"]), names(&["half"])]);
    assert_eq!(molecules(&read_bam_output(&grouped).1), expected);

    let sorted = dir.path().join("sorted.bam");
    sort(&input, &sorted, &[]);
    run_command("group", &sorted, &grouped, PAIRED);
    let expected = BTreeSet::from([names(&["full", "half"]), names(&["later"])]);
    assert_eq!(molecules(&read_bam_output(&grouped).1), expected);
}

/// The records written do not depend on the number of threads.
#[rstest]
fn the_output_does_not_depend_on_the_threads(#[values("paired", "adjacency")] strategy: &str) {
    let dir = TempDir::new().unwrap();
    let sorted = sort_sam(&dir, &sam_of(&many_templates()));
    let outputs = ["1", "2", "8"].map(|threads| {
        let output = dir.path().join(format!("{threads}.bam"));
        run_command("group", &sorted, &output, &["--strategy", strategy, "--threads", threads]);
        decompressed_records_without_pg(&output)
    });
    assert!(outputs[0] == outputs[1] && outputs[0] == outputs[2]);
}

/// Along a deep contig, only the position groups within the window of the input are held.
#[test]
fn held_groups_do_not_grow_with_the_contig() {
    let mut pairs = Vec::new();
    for i in 0..4_000u32 {
        let lower = Some(("chr1", 1_000 + 50 * i, false));
        let upper = Some(("chr1", 1_250 + 50 * i, true));
        for j in 0..3 {
            pairs.push(Pair::new(&format!("full{i}.{j}"), lower, upper, "ACGTAC-TGCATG"));
        }
        pairs.push(Pair::new(&format!("half{i}"), lower, None, "ACGTAC-TGCATG"));
    }
    let dir = TempDir::new().unwrap();
    let sorted = sort_sam(&dir, &sam_of(&pairs));
    let grouped = dir.path().join("grouped.bam");
    let log = run_and_capture_logs("group", &sorted, &grouped, &["--strategy", "paired"]);
    let held: usize = log
        .lines()
        .find_map(|line| line.split("Most held for half-mapped templates: ").nth(1))
        .and_then(|held| held.split(' ').next())
        .expect("the most groups held")
        .parse()
        .unwrap();
    assert!(held < 100, "{held}");
    let records = read_bam_output(&grouped).1;
    assert_eq!(molecules(&records).len(), 4_000);
}

/// A fused `runall` with cell barcodes gives the records of `sort` then `group`.
#[test]
fn runall_with_cells_matches_separate_commands() {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let index = |name: &str| {
        let digits = name.trim_start_matches(char::is_alphabetic).split('.').next().unwrap();
        digits.parse::<usize>().unwrap()
    };
    let pairs: Vec<Pair> = many_templates()
        .into_iter()
        .map(|pair| {
            let cell = ["AAAA", "CCCC"][index(&pair.name) % 2];
            pair.cell(cell)
        })
        .collect();
    let unsorted = file("in.sam");
    fs::write(&unsorted, sam_of(&pairs)).unwrap();
    let (sorted, grouped, fused) = (file("sorted.bam"), file("grouped.bam"), file("fused.bam"));
    sort(&unsorted, &sorted, &[]);
    run_command("group", &sorted, &grouped, &["--strategy", "adjacency"]);
    let mut args = vec!["runall", "--start-from", "sort", "--stop-after", "group"];
    args.extend(["-i", p(&unsorted), "-o", p(&fused), "--group::strategy", "adjacency"]);
    run(&args);
    assert_eq!(read_bam_output(&fused).1, read_bam_output(&grouped).1);
}

/// The number of read bases a CIGAR string such as `3S7M` holds.
fn read_length(cigar: &str) -> usize {
    let mut length = 0;
    let mut count = 0;
    for c in cigar.chars() {
        if let Some(digit) = c.to_digit(10) {
            count = count * 10 + digit as usize;
        } else {
            if matches!(c, 'M' | 'I' | 'S' | '=' | 'X') {
                length += count;
            }
            count = 0;
        }
    }
    length
}

/// The SAM records of a template `name` in read group `A` with the UMI `umi`: R1 at `r1` and R2 at
/// `r2`, each a contig, 1-based alignment start, CIGAR and whether it is reversed, or unmapped.
fn template(
    name: &str,
    r1: Option<(&str, u32, &str, bool)>,
    r2: Option<(&str, u32, &str, bool)>,
    umi: &str,
) -> String {
    let mut sam = String::new();
    for (own, mate, segment) in [(r1, r2, 0x40), (r2, r1, 0x80)] {
        let mut flags = 0x1 | segment;
        flags |= if own.is_none() { 0x4 } else { 0 } | if mate.is_none() { 0x8 } else { 0 };
        flags |= if own.is_some_and(|o| o.3) { 0x10 } else { 0 };
        flags |= if mate.is_some_and(|m| m.3) { 0x20 } else { 0 };
        let place = own.or(mate).expect("a mapped read");
        let mate_place = mate.or(own).expect("a mapped read");
        let (mapq, cigar) = own.map_or((0, "*"), |o| (60, o.2));
        let length = read_length(place.2);
        let (seq, qual) = ("A".repeat(length), "I".repeat(length));
        write!(
            sam,
            "{name}\t{flags}\t{}\t{}\t{mapq}\t{cigar}\t{}\t{}\t0\t{seq}\t{qual}\tRG:Z:A\tRX:Z:{umi}",
            place.0, place.1, mate_place.0, mate_place.1
        )
        .unwrap();
        if let Some(mate) = mate {
            write!(sam, "\tMC:Z:{}\tMQ:i:60", mate.2).unwrap();
        }
        sam.push('\n');
    }
    sam
}

fn sam_with(templates: &[String]) -> String {
    HEADER.to_string() + &templates.concat()
}

/// A family of half-mapped templates at different alignment starts stays together through sorting
/// and grouping again.
#[test]
fn a_family_at_different_starts_stays_together_when_sorted_again() {
    let umi = "AAAA-CCCC";
    let templates = [
        template("a", Some(("chr1", 501, "10M", false)), None, umi),
        template("b", Some(("chr1", 504, "3S7M", false)), None, umi),
    ];
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (grouped, resorted, again) = (file("grouped.bam"), file("resorted.bam"), file("again.bam"));
    run_command("group", &sort_sam(&dir, &sam_with(&templates)), &grouped, PAIRED);
    let records = read_bam_output(&grouped).1;
    let expected = BTreeSet::from([names(&["a", "b"])]);
    assert_eq!(molecules(&records), expected);
    let shuffled = file("shuffled.bam");
    run(&["sort", "-i", p(&grouped), "-o", p(&shuffled), "--order", "queryname"]);
    sort(&shuffled, &resorted, &[]);
    assert_bam_sorted(&resorted, "template-coordinate", Some("mi"));
    assert_eq!(molecules(&read_bam_output(&resorted).1), expected);
    run_command("group", &resorted, &again, PAIRED);
    assert_eq!(molecules(&read_bam_output(&again).1), expected);
}

/// Half-mapped templates that copy no pair are in one family when their unclipped 5' ends are the
/// same, whatever their alignment starts, and in two when only their alignment starts are.
#[rstest]
fn families_of_half_mapped_templates_are_keyed_by_their_unclipped_end(
    #[values(PAIRED, ADJACENCY)] args: &[&str],
    #[values(false, true)] sorted_by_another_tool: bool,
) {
    let umi = "AAAA-CCCC";
    let mut templates = vec![
        template("a", Some(("chr1", 501, "10M", false)), None, umi),
        template("b", Some(("chr1", 501, "3S7M", false)), None, umi),
        template("c", Some(("chr1", 504, "3S7M", false)), None, umi),
        template("d", Some(("chr1", 601, "10M", true)), None, umi),
        template("e", Some(("chr1", 604, "3S7M", true)), None, umi),
    ];
    let records = if sorted_by_another_tool {
        let later = Some(("chr1", 20_001, "10M", false));
        templates
            .insert(0, template("later", later, Some(("chr1", 20_201, "10M", true)), "GGGG-TTTT"));
        let dir = TempDir::new().unwrap();
        let header = HEADER.replace("SO:unsorted", "SO:unsorted\tGO:query\tSS:template-coordinate");
        let order = ["later", "b", "a", "c", "d", "e"];
        let by_name: BTreeMap<String, String> = templates
            .iter()
            .map(|t| (t.split('\t').next().unwrap().to_string(), t.clone()))
            .collect();
        let body: String = order.iter().map(|name| by_name[*name].clone()).collect();
        let input = dir.path().join("other.sam");
        fs::write(&input, header + &body).unwrap();
        let output = dir.path().join("out.bam");
        run_and_capture_logs("group", &input, &output, args);
        read_bam_output(&output).1
    } else {
        group(&sam_with(&templates), args)
    };
    let mi = |name: &str| mi_of_template(&records, name);
    assert_eq!(mi("a"), mi("c"), "same 5' end, other starts");
    assert_ne!(mi("a"), mi("b"), "other 5' ends, same start");
    assert_eq!(mi("d"), mi("e"), "same 5' end of reverse reads");

    if !sorted_by_another_tool {
        let marked = marked(&dedup(&sam_with(&templates), args));
        assert_eq!(marked.len(), 2, "{marked:?}");
        assert!(!marked.contains("b"));
        assert!(marked.contains("a") != marked.contains("c"));
        assert!(marked.contains("d") != marked.contains("e"));
    }
}

/// Soft-clipped and reverse reads of other lengths join the molecule with their unclipped ends.
#[rstest]
fn clipped_reads_of_other_lengths_join_by_their_unclipped_ends(
    #[values(PAIRED, ADJACENCY)] args: &[&str],
) {
    let umi = "AAAA-CCCC";
    let templates = [
        template(
            "full",
            Some(("chr1", 505, "4S11M", false)),
            Some(("chr1", 701, "15M", true)),
            umi,
        ),
        template("lower", Some(("chr1", 501, "10M", false)), None, umi),
        template("upper", None, Some(("chr1", 704, "9M3S", true)), umi),
    ];
    let records = group(&sam_with(&templates), args);
    let base = |name: &str| mi_of_template(&records, name).split('/').next().unwrap().to_string();
    assert_eq!(base("lower"), base("full"));
    assert_eq!(base("upper"), base("full"));
    let marked = marked(&dedup(&sam_with(&templates), args));
    assert_eq!(marked, names(&["lower", "upper"]));
}

/// A read soft-clipped by more than the clip allowance is read after its molecule is written, so
/// it stays on its own, with a warning.
#[test]
fn a_clip_beyond_the_allowance_stays_on_its_own() {
    let umi = "AAAA-CCCC";
    let templates = [
        template("full", Some(("chr1", 501, "10M", false)), Some(("chr1", 701, "10M", true)), umi),
        template("half", Some(("chr1", 1_801, "1300S10M", false)), None, umi),
    ];
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_with(&templates));
    let output = dir.path().join("out.bam");
    let log = run_and_capture_logs("group", &input, &output, PAIRED);
    assert!(log.contains("soft-clipped more than 1000 bases"), "{log}");
    let records = read_bam_output(&output).1;
    assert_ne!(mi_of_template(&records, "half"), mi_of_template(&records, "full"));
}

/// A half-mapped template that sorts before the pair it copies, many batches before, is still put
/// into its molecule by `group` and marked by `dedup`, with one thread or four.
#[test]
fn a_copy_sorted_well_before_its_pair_is_found() {
    let umi = "AAAA-CCCC";
    let mut templates = vec![
        template("full", Some(("chr1", 601, "10M", true)), Some(("chr1", 801, "10M", false)), umi),
        template("half", Some(("chr1", 601, "10M", true)), None, umi),
    ];
    for i in 0..3_000u32 {
        let lower = Some(("chr1", 605, "10M", false));
        let upper = Some(("chr1", 1_000 + i, "10M", true));
        templates.push(template(&format!("filler{i}"), lower, upper, "GGGG-TTTT"));
    }
    let sam = sam_with(&templates);
    let records = group(&sam, PAIRED);
    let base = |name: &str| mi_of_template(&records, name).split('/').next().unwrap().to_string();
    assert_eq!(base("half"), base("full"));
    let marked = marked(&dedup(&sam, PAIRED));
    assert!(marked.contains("half"), "{marked:?}");
    assert!(!marked.contains("full"));
}

/// Contigs whose indices share their low 16 bits, as the sort key keeps them, do not mix their
/// molecules.
#[test]
fn contigs_beyond_65535_keep_their_molecules_apart() {
    let mut header = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for i in 0..=65_536u32 {
        writeln!(header, "@SQ\tSN:c{i}\tLN:100000").unwrap();
    }
    header.push_str("@RG\tID:A\tSM:s\tLB:l1\n");
    let mut body = String::new();
    for (contig, umi) in [("c0", "AAAA-CCCC"), ("c65536", "AAAA-CCCC")] {
        let (lower, upper) = (Some((contig, 501, "10M", false)), Some((contig, 701, "10M", true)));
        body.push_str(&template(&format!("full_{contig}"), lower, upper, umi));
        body.push_str(&template(&format!("half_{contig}"), lower, None, umi));
    }
    let records = group(&(header.clone() + &body), PAIRED);
    let base = |name: &str| mi_of_template(&records, name).split('/').next().unwrap().to_string();
    assert_eq!(base("half_c0"), base("full_c0"));
    assert_eq!(base("half_c65536"), base("full_c65536"));
    assert_ne!(base("full_c0"), base("full_c65536"));
    assert_eq!(marked(&dedup(&(header + &body), PAIRED)), names(&["half_c0", "half_c65536"]));
}

/// A copy moved after a later molecule and then an earlier one is still out of place: the input
/// order is `p1, p1b, far, y, c1`.
#[cfg(feature = "consensus")]
#[test]
fn a_copy_after_a_later_and_then_an_earlier_molecule_is_an_error() {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let umi = "AAAA-CCCC";
    let (lower, upper) = (Some(("chr1", 501, "10M", false)), Some(("chr1", 701, "10M", true)));
    let templates = [
        template("p1", lower, upper, umi),
        template("p1b", lower, upper, umi),
        template("c1", lower, None, umi),
        template(
            "far",
            Some(("chr1", 5_001, "10M", false)),
            Some(("chr1", 5_201, "10M", true)),
            umi,
        ),
        template("y", Some(("chr1", 400, "10M", false)), None, "GGGG-TTTT"),
    ];
    let grouped = file("grouped.bam");
    run_command("group", &sort_sam(&dir, &sam_with(&templates)), &grouped, PAIRED);
    let (header, records) = read_bam_output(&grouped);
    let rank = |record: &RecordBuf| {
        ["p1", "p1b", "far", "y", "c1"].iter().position(|name| *name == name_of(record))
    };
    let mut moved = records;
    moved.sort_by_key(|record| rank(record));
    let input = file("moved.bam");
    write_records(&input, &header, &moved);
    for reader in MOLECULE_READERS {
        let found = read_molecules(reader, &input, &file("out.bam"));
        let log = found.expect_err("a copy out of place");
        assert!(log.contains("Run `fgumi sort --order template-coordinate`"), "{reader:?}: {log}");
    }
}

/// A family of half-mapped templates with one unclipped end but several alignment starts is
/// written together, its records next to each other, so that sorting it again keeps it together
/// and calling consensus gives at most one consensus read per MI and segment.
#[cfg(feature = "consensus")]
#[test]
fn a_family_across_alignment_starts_makes_one_consensus() {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let umi = "AAAA-CCCC";
    let mut templates = vec![
        template("a", Some(("chr1", 501, "10M", false)), None, umi),
        template("c", Some(("chr1", 504, "3S7M", false)), None, umi),
        template("d", Some(("chr1", 601, "10M", true)), None, umi),
        template("e", Some(("chr1", 604, "3S7M", true)), None, umi),
    ];
    for i in 0..5u32 {
        let pos = 502 + i % 2;
        let between =
            template(&format!("x{i}"), Some(("chr1", pos, "10M", false)), None, "GGGG-TTTT");
        templates.push(between);
    }
    let grouped = file("grouped.bam");
    run_command("group", &sort_sam(&dir, &sam_with(&templates)), &grouped, PAIRED);
    let records = read_bam_output(&grouped).1;
    assert_eq!(mi_of_template(&records, "a"), mi_of_template(&records, "c"));
    assert_eq!(mi_of_template(&records, "d"), mi_of_template(&records, "e"));
    molecules(&records);

    assert_bam_sorted(&grouped, "template-coordinate", Some("mi"));
    let sorted = file("sorted.bam");
    sort(&grouped, &sorted, &[]);
    assert_eq!(molecules(&read_bam_output(&sorted).1), molecules(&records));
    for (reader, args) in
        [("simplex", &["--min-reads", "1"][..]), ("duplex", &["--min-reads", "1,1,0"])]
    {
        let output = file(&format!("{reader}.bam"));
        let all = [&[reader, "-i", p(&sorted), "-o", p(&output)][..], args].concat();
        run(&all);
        let consensus = read_bam_output(&output).1;
        let mut seen: BTreeMap<(String, bool), usize> = BTreeMap::new();
        for record in &consensus {
            let mi = mi_of(record).expect("an MI").split('/').next().unwrap().to_string();
            *seen.entry((mi, record.flags().is_last_segment())).or_insert(0) += 1;
        }
        assert!(seen.values().all(|&count| count == 1), "{reader}: {seen:?}");
    }
}

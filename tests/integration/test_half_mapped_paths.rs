//! One table of half-mapped scenarios through every path: `sort | dedup`, `sort | group | dedup`,
//! and each of those with a command run again on its own output.
//!
//! `group` joins a copy to its molecule and `dedup` marks it, by the same definition of a copy, so
//! the two paths mark the same templates. They differ in one case, which the table gives apart: a
//! template as close to two molecules as to any. `dedup` marks it, since it is a copy of one of
//! them; `group` leaves it out of both, and `dedup` on that output keeps it unmarked, since
//! nothing in the file says it was tied.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use fgoxide::io::DelimFile;
use fgumi_lib::metrics::DeduplicationMetrics;
use noodles::sam::alignment::RecordBuf;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_bam_sorted;
use crate::helpers::bam_generator::write_bam;
use crate::helpers::cli::{run_and_capture_logs, utf8_path as p};
use crate::helpers::half_mapped::{
    ADJACENCY, CROSS_FAR, CROSS_LOWER, EDIT, HEADER, IDENTITY, LOWER, NO_UMI, OPT_OUT, PAIRED,
    Site, UPPER, dedup_half_mapped, first_tc, five_prime, mi_of, molecule_inventory, molecules,
    name_of, names, record_inventory_unmarked, tc_text, tid,
};
use crate::helpers::read_bam_output;

/// A template: its name, where R1 and R2 map, its UMI, and the base quality of its reads (which
/// decides which of a family `dedup` keeps).
type Row = (&'static str, Option<Site>, Option<Site>, &'static str, char);

const HIGH: char = 'I';
const LOW: char = '5';

/// A second upper end for pairs with their lower end at [`LOWER`].
const FURTHER: Site = ("chr1", 801, true);

/// The SAM text of `rows`, stamped as `fgumi zipper` stamps them.
fn sam_of(rows: &[Row]) -> String {
    let mut sam = HEADER.to_string();
    for &(name, r1, r2, umi, quality) in rows {
        let tc = match (r1, r2) {
            (Some(one), Some(two)) if one.0 != two.0 => {
                let (lower, far) = if tid(one.0) < tid(two.0) { (one, two) } else { (two, one) };
                let [tid1, pos1, strand1, ..] = first_tc(lower);
                let strand2 = i32::from(far.2) | 4;
                Some([tid1, pos1, strand1, tid(far.0), five_prime(far), strand2])
            }
            (Some(_), Some(_)) => None,
            (one, two) => Some(first_tc(one.or(two).expect("a mapped read"))),
        };
        let tc = tc.map(|tc| format!("\ttc:B:i,{}", tc_text(tc))).unwrap_or_default();
        for (segment, own, mate) in [(0x40, r1, r2), (0x80, r2, r1)] {
            let mut flag = 0x1 | segment;
            // An unmapped read is placed at its mate.
            let (contig, pos, reverse) = own.or(mate).expect("a mapped read");
            let (mate_contig, mate_pos, mate_reverse) = mate.or(own).expect("a mapped read");
            flag |= if own.is_none() { 0x4 } else { u16::from(reverse) * 0x10 };
            flag |= if mate.is_none() { 0x8 } else { u16::from(mate_reverse) * 0x20 };
            let (mapq, cigar) = if own.is_some() { (60, "10M") } else { (0, "*") };
            let mc = if mate.is_some() { "\tMC:Z:10M" } else { "" };
            writeln!(
                sam,
                "{name}\t{flag}\t{contig}\t{pos}\t{mapq}\t{cigar}\t{mate_contig}\t{mate_pos}\t0\t\
                 ACGTACGTAC\t{qualities}\tRG:Z:A\tRX:Z:{umi}{mc}{tc}",
                qualities = quality.to_string().repeat(10),
            )
            .unwrap();
        }
    }
    sam
}

/// Runs `fgumi {command}` on `input` with `args`, naming its output `name` in `dir`.
fn step(dir: &Path, name: &str, command: &str, input: &Path, args: &[&str]) -> PathBuf {
    let output = dir.join(format!("{name}.bam"));
    run_and_capture_logs(command, input, &output, args);
    output
}

fn records(path: &Path) -> Vec<RecordBuf> {
    read_bam_output(path).1
}

/// The templates marked as duplicates, every record of each marked alike.
fn marked(records: &[RecordBuf]) -> BTreeSet<String> {
    let having = |mark: bool| -> BTreeSet<String> {
        records.iter().filter(|r| r.flags().is_duplicate() == mark).map(name_of).collect()
    };
    let marked = having(true);
    assert!(marked.is_disjoint(&having(false)), "a template is marked in part");
    marked
}

/// The pairs and the half-mapped templates of `rows`.
fn split(rows: &[Row]) -> (Vec<Row>, Vec<Row>) {
    rows.iter().copied().partition(|row| row.1.is_some() && row.2.is_some())
}

/// Every path marks `expected` (and also `tied`, where no `group` ran), and running a command
/// again on its own output changes nothing. `joined` are the half-mapped templates `group` puts in
/// the molecule of a pair.
#[rstest]
#[case::copies_at_both_ends(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("lower", Some(LOWER), None, "AAAA-CCCC", HIGH),
        ("upper", None, Some(UPPER), "AAAA-CCCC", HIGH),
        ("other", Some(LOWER), None, "GGGG-CCCC", HIGH),
    ],
    PAIRED, &["lower", "upper"], &[], &["lower", "upper"],
)]
#[case::a_pair_is_kept_over_a_better_copy(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", LOW),
        ("copy", Some(LOWER), None, "AAAA-CCCC", HIGH),
    ],
    ADJACENCY, &["copy"], &[], &["copy"],
)]
#[case::a_marked_pair_beside_its_copy(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("again", Some(LOWER), Some(UPPER), "AAAA-CCCC", LOW),
        ("copy", Some(LOWER), None, "AAAA-CCCC", HIGH),
    ],
    PAIRED, &["again", "copy"], &[], &["copy"],
)]
#[case::a_chain_of_errors(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAAAA-CCCCCC", HIGH),
        ("near", Some(LOWER), None, "AAAAAT-CCCCCC", LOW),
        ("next", Some(LOWER), None, "AAAATT-CCCCCC", HIGH),
        ("last", Some(LOWER), None, "AAATTT-CCCCCC", LOW),
        ("apart", Some(LOWER), None, "GGGTTT-CCCCCC", LOW),
    ],
    EDIT, &["last", "near", "next"], &[], &["last", "near", "next"],
)]
// `near` is the best of the half-mapped family it leads, and the only copy: with two templates of
// its own UMI, the rest of the family is no error of the pair's. Without `near`, `best` is kept.
#[case::the_best_of_a_family_is_a_copy(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAAAA-CCCCCC", HIGH),
        ("near", Some(LOWER), None, "AAAAAT-CCCCCC", HIGH),
        ("best", Some(LOWER), None, "AAAATT-CCCCCC", '?'),
        ("worse", Some(LOWER), None, "AAAATT-CCCCCC", LOW),
    ],
    ADJACENCY, &["near", "worse"], &[], &["near"],
)]
#[case::the_best_of_a_duplex_family_is_a_copy(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAAAA-CCCCCC", HIGH),
        ("near", Some(LOWER), None, "AAAAAT-CCCCCC", HIGH),
        ("best", Some(LOWER), None, "AAAATT-CCCCCC", '?'),
        ("worse", Some(LOWER), None, "AAAATT-CCCCCC", LOW),
    ],
    PAIRED, &["near", "worse"], &[], &["near"],
)]
#[case::a_tie(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("further", Some(LOWER), Some(FURTHER), "AAAA-CCCC", HIGH),
        ("tied", Some(LOWER), None, "AAAA-CCCC", HIGH),
    ],
    PAIRED, &[], &["tied"], &[],
)]
#[case::a_tie_beside_a_copy(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("further", Some(LOWER), Some(FURTHER), "TTTT-CCCC", HIGH),
        ("tied", Some(LOWER), None, "AATT-CCCC", HIGH),
        ("copy", Some(LOWER), None, "AAAT-CCCC", HIGH),
    ],
    &["--strategy", "edit", "--edits", "2"], &["copy"], &["tied"], &["copy"],
)]
#[case::copies_of_nothing(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("kept", Some(LOWER), None, "GGGG-TTTT", HIGH),
        ("worse", Some(LOWER), None, "GGGG-TTTT", LOW),
        ("alone", None, Some(FURTHER), "AAAA-CCCC", LOW),
    ],
    IDENTITY, &["worse"], &[], &[],
)]
#[case::a_pair_across_contigs(
    &[
        ("cross", Some(CROSS_LOWER), Some(CROSS_FAR), "AAAA-CCCC", HIGH),
        ("near", Some(("chr3", 4_000, false)), Some(("chr3", 4_500, true)), "GGGG-TTTT", HIGH),
        ("lower", Some(CROSS_LOWER), None, "AAAA-CCCC", HIGH),
        ("far", None, Some(CROSS_FAR), "AAAA-CCCC", HIGH),
        ("chained", None, Some(CROSS_FAR), "AAAT-CCCC", HIGH),
    ],
    ADJACENCY, &["chained", "far", "lower"], &[], &["chained", "far", "lower"],
)]
#[case::a_tie_at_the_far_end(
    &[
        ("cross", Some(CROSS_LOWER), Some(CROSS_FAR), "AAAA-CCCC", HIGH),
        ("near", Some(("chr3", 4_000, false)), Some(CROSS_FAR), "AAAA-CCCC", HIGH),
        ("tied", None, Some(CROSS_FAR), "AAAA-CCCC", HIGH),
    ],
    ADJACENCY, &[], &["tied"], &[],
)]
// `group` puts them in the pair's molecule, on the strand it does not have, where they are no
// copies of the pair but of each other, end by end.
#[case::templates_of_the_other_strand(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("low.kept", None, Some(LOWER), "CCCC-AAAA", HIGH),
        ("low.worse", None, Some(LOWER), "CCCC-AAAA", LOW),
        ("up.kept", Some(UPPER), None, "CCCC-AAAA", LOW),
    ],
    PAIRED, &["low.worse"], &[], &["low.kept", "low.worse", "up.kept"],
)]
// As above, as close to two molecules: still no copy of a pair, as neither has one on its strand.
#[case::a_tie_on_the_other_strand(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("further", Some(LOWER), Some(FURTHER), "AAAA-CCCC", HIGH),
        ("tied", None, Some(LOWER), "CCCC-AAAA", HIGH),
    ],
    PAIRED, &[], &[], &[],
)]
// One of the two molecules has a pair on its strand.
#[case::a_tie_with_a_pair_on_one_strand(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("further", Some(FURTHER), Some(LOWER), "CCCC-AAAA", HIGH),
        ("tied", None, Some(LOWER), "CCCC-AAAA", HIGH),
    ],
    PAIRED, &[], &["tied"], &[],
)]
// Both ends of the pair are at one position and strand, so both of its reads are there, of one
// strand.
#[case::a_pair_with_both_ends_at_one_place(
    &[
        ("full", Some(LOWER), Some(LOWER), "AAAA-CCCC", HIGH),
        ("copy", Some(LOWER), None, "AAAA-CCCC", LOW),
        ("other", Some(LOWER), None, "CCCC-AAAA", LOW),
    ],
    PAIRED, &["copy"], &[], &["copy", "other"],
)]
#[case::an_r2_copy_of_a_pair_with_both_ends_at_one_place(
    &[
        ("full", Some(LOWER), Some(LOWER), "AAAA-CCCC", HIGH),
        ("copy", None, Some(LOWER), "AAAA-CCCC", LOW),
        ("other", None, Some(LOWER), "CCCC-AAAA", LOW),
    ],
    PAIRED, &["copy"], &[], &["copy", "other"],
)]
// Either strand of a UMI that reads the same swapped is the pair's.
#[case::a_palindromic_umi_with_both_ends_at_one_place(
    &[
        ("full", Some(LOWER), Some(LOWER), "AAAA-AAAA", HIGH),
        ("r1.copy", Some(LOWER), None, "AAAA-AAAA", LOW),
        ("r2.copy", None, Some(LOWER), "AAAA-AAAA", LOW),
    ],
    PAIRED, &["r1.copy", "r2.copy"], &[], &["r1.copy", "r2.copy"],
)]
#[case::both_strands_have_a_pair(
    &[
        ("top", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("bottom", Some(UPPER), Some(LOWER), "CCCC-AAAA", HIGH),
        ("top.copy", Some(LOWER), None, "AAAA-CCCC", HIGH),
        ("bottom.copy", Some(UPPER), None, "CCCC-AAAA", HIGH),
    ],
    PAIRED, &["bottom.copy", "top.copy"], &[], &["bottom.copy", "top.copy"],
)]
#[case::no_umis(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", LOW),
        ("copy", Some(LOWER), None, "GGGG-TTTT", HIGH),
        ("alone", None, Some(FURTHER), "AAAA-CCCC", LOW),
    ],
    NO_UMI, &["copy"], &[], &["copy"],
)]
fn every_path_marks_the_same_templates(
    #[case] rows: &[Row],
    #[case] args: &[&str],
    #[case] expected: &[&str],
    #[case] tied: &[&str],
    #[case] joined: &[&str],
    #[values(false, true)] reversed: bool,
) {
    let dir = TempDir::new().unwrap();
    let dir = dir.path();
    let mut rows = rows.to_vec();
    if reversed {
        rows.reverse();
    }
    let sam = dir.join("in.sam");
    fs::write(&sam, sam_of(&rows)).unwrap();
    let input = step(dir, "sorted", "sort", &sam, &["--order", "template-coordinate"]);

    let deduped = dir.join("d.bam");
    let logs = run_and_capture_logs("dedup", &input, &deduped, args);
    let logged = dedup_half_mapped(&logs).expect("the join is on");
    assert_eq!(logged.ambiguous, tied.len() as u64, "the marked ties logged: {logged:?}");
    let grouped = step(dir, "g", "group", &input, args);
    let grouped_deduped = step(dir, "gd", "dedup", &grouped, args);
    let after_group = names(expected);
    let direct: BTreeSet<String> = after_group.union(&names(tied)).cloned().collect();
    let given = record_inventory_unmarked(&records(&input));
    for path in [&deduped, &grouped, &grouped_deduped] {
        assert_eq!(record_inventory_unmarked(&records(path)), given, "{}", p(path));
    }
    assert_eq!(marked(&records(&deduped)), direct, "sort | dedup");
    assert_eq!(marked(&records(&grouped_deduped)), after_group, "sort | group | dedup");

    // The counts are those of the marks, and the marked templates are the ones removed.
    let metrics = dir.join("metrics.txt");
    let removing = ["--remove-duplicates", "--metrics", p(&metrics)];
    let removed = records(&step(dir, "r", "dedup", &input, &[args, &removing].concat()));
    let kept: Vec<RecordBuf> =
        records(&input).into_iter().filter(|r| !direct.contains(&name_of(r))).collect();
    assert_eq!(
        record_inventory_unmarked(&removed),
        record_inventory_unmarked(&kept),
        "what --remove-duplicates keeps"
    );
    let metrics: Vec<DeduplicationMetrics> = DelimFile::default().read_tsv(&metrics).unwrap();
    let is_half = |name: &&String| {
        rows.iter().any(|row| row.0 == name.as_str() && (row.1.is_none() || row.2.is_none()))
    };
    assert_eq!(metrics.len(), 2, "a row for the one library and one for all reads");
    let [kept, dropped] = [rows.len() - direct.len(), direct.len()].map(|n| n as u64);
    let dropped_halves = direct.iter().filter(is_half).count() as u64;
    for row in &metrics {
        let templates = [row.total_templates, row.unique_templates, row.duplicate_templates];
        assert_eq!(templates, [kept + dropped, kept, dropped], "templates");
        assert_eq!([row.unique_reads, row.duplicate_reads], [2 * kept, 2 * dropped], "reads");
        assert_eq!(row.duplicate_orphans, dropped_halves, "orphans");
    }

    // `group`'s molecules: the pairs' with what it joined, and no copy anywhere else.
    let (pairs, half_mapped) = split(&rows);
    let with_a_pair: BTreeSet<String> = molecules(&records(&grouped))
        .into_iter()
        .filter(|molecule| pairs.iter().any(|pair| molecule.contains(pair.0)))
        .flatten()
        .filter(|name| half_mapped.iter().any(|half| half.0 == name))
        .collect();
    assert_eq!(with_a_pair, names(joined), "what group joined");

    // A command run again on its own output changes nothing.
    for (name, command, once) in
        [("d", "dedup", &deduped), ("gd", "dedup", &grouped_deduped), ("g", "group", &grouped)]
    {
        let twice = step(dir, &format!("{name}.again"), command, once, args);
        assert_eq!(
            molecule_inventory(&records(&twice)),
            molecule_inventory(&records(once)),
            "{command} again on {name}"
        );
    }
    let regrouped = step(dir, "ggd", "dedup", &dir.join("g.again.bam"), args);
    let regrouped = records(&regrouped);
    assert_eq!(record_inventory_unmarked(&regrouped), given, "sort | group | group | dedup");
    assert_eq!(marked(&regrouped), after_group, "sort | group | group | dedup");

    // The pairs are grouped and marked as if no half-mapped template were there.
    let pairs_sam = dir.join("pairs.sam");
    fs::write(&pairs_sam, sam_of(&pairs)).unwrap();
    let alone = step(dir, "pairs", "sort", &pairs_sam, &["--order", "template-coordinate"]);
    let alone = records(&step(dir, "pairs.d", "dedup", &alone, args));
    let of_pairs: Vec<RecordBuf> = records(&deduped)
        .into_iter()
        .filter(|r| pairs.iter().any(|pair| pair.0 == name_of(r)))
        .collect();
    assert_eq!(molecules(&of_pairs), molecules(&alone), "the molecules of the pairs");
    assert_eq!(marked(&of_pairs), marked(&alone), "the marked pairs");
}

/// Joining loses no consensus pair: a molecule of pairs that gives a consensus pair without the
/// join gives one with it, at every depth asked for, and the joined copies add depth.
#[rstest]
#[case::one_pair(1)]
#[case::two_pairs(2)]
#[case::four_pairs(4)]
fn joining_loses_no_consensus_pair(
    #[case] pairs: usize,
    #[values(PAIRED, ADJACENCY)] args: &[&str],
    #[values(1, 2, 4)] min_reads: usize,
) {
    const NAMES: [&str; 4] = ["p0", "p1", "p2", "p3"];
    let mut rows: Vec<Row> = NAMES[..pairs]
        .iter()
        .map(|&name| (name, Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH))
        .collect();
    rows.push(("lower", Some(LOWER), None, "AAAA-CCCC", HIGH));
    rows.push(("upper", None, Some(UPPER), "AAAA-CCCC", HIGH));
    let dir = TempDir::new().unwrap();
    let dir = dir.path();
    let sam = dir.join("in.sam");
    fs::write(&sam, sam_of(&rows)).unwrap();
    let input = step(dir, "sorted", "sort", &sam, &["--order", "template-coordinate"]);
    let min_reads = min_reads.to_string();
    let consensus_pairs = |name: &str, extra: &[&str]| {
        let grouped = step(dir, name, "group", &input, &[args, extra].concat());
        let called =
            step(dir, &format!("{name}.c"), "simplex", &grouped, &["--min-reads", &min_reads]);
        let called = records(&called);
        assert!(called.iter().all(|r| mi_of(r).is_some()), "{}", p(&grouped));
        let one_segment =
            |r: &RecordBuf| r.flags().is_first_segment() != r.flags().is_last_segment();
        assert!(called.iter().all(one_segment), "{name}: a record is not R1 or R2 alone");
        let named = |segment: fn(&RecordBuf) -> bool| -> Vec<String> {
            let mut names: Vec<_> = called.iter().filter(|r| segment(r)).map(name_of).collect();
            names.sort_unstable();
            names
        };
        let first = named(|r| r.flags().is_first_segment());
        assert_eq!(first, named(|r| r.flags().is_last_segment()), "{name}: a read has no mate");
        assert_eq!(
            first.len(),
            first.iter().collect::<BTreeSet<_>>().len(),
            "{name}: a name is used twice"
        );
        first.len()
    };
    let (joined, apart) = (consensus_pairs("join", &[]), consensus_pairs("apart", OPT_OUT));
    let min_reads: usize = min_reads.parse().unwrap();
    assert_eq!(apart, usize::from(pairs >= min_reads), "without the join");
    // With both copies, each end has one read more.
    assert_eq!(joined, usize::from(pairs + 1 >= min_reads), "with the join");
}

/// Reads with no read group (`-`) and with `LB:unknown` are one library to `dedup` and two to the
/// sort, so a held group can have templates before and after another library's fragment at its end.
/// The output is in order, and a lone mate that kept its stamp is deduplicated with the fragment
/// next to it, whichever of the two each is in. (A file that also has a read group with no `LB` is
/// not joined.)
#[rstest]
// The molecule numbered first (by its UMI) is the later in the sort.
#[case::a_held_group(
    "a\t73\t-\tGGGGGG\t*\na\t133\t-\tGGGGGG\t10M\nz\t73\tU\tAAAAAA\t*\nz\t133\tU\tAAAAAA\t10M\n\
     f\t0\tM\tTTTTTT\t-\n",
    &[]
)]
#[case::a_lone_mate_of_no_library(
    "a\t73\t-\tGGGGGG\t*\nz\t0\tU\tGGGGGG\t-\n",
    &["z"]
)]
#[case::a_lone_mate_apart_from_the_fragment(
    "a\t73\t-\tGGGGGG\t*\nf\t0\tM\tTTTTTT\t-\nz\t0\tU\tGGGGGG\t-\n",
    &[]
)]
fn unnamed_libraries_are_written_in_order(#[case] reads: &str, #[case] expected: &[&str]) {
    let mut sam = HEADER.to_string();
    sam.push_str("@RG\tID:U\tSM:s\tLB:unknown\n@RG\tID:M\tSM:s\tLB:mm\n");
    for read in reads.lines() {
        let [name, flag, library, umi, mc] = read.split('\t').collect::<Vec<_>>()[..] else {
            panic!("five columns: {read}")
        };
        let (mapq, cigar) = if flag == "133" { (0, "*") } else { (60, "10M") };
        let read_group = if library == "-" { String::new() } else { format!("RG:Z:{library}\t") };
        let (mate, tags) = match mc {
            "-" => ("*\t0", String::new()),
            "*" => ("=\t501", "\ttc:B:i,0,501,0,-1,0,0".to_string()),
            mc => ("=\t501", format!("\tMC:Z:{mc}\ttc:B:i,0,501,0,-1,0,0")),
        };
        writeln!(
            sam,
            "{name}\t{flag}\tchr1\t501\t{mapq}\t{cigar}\t{mate}\t0\tACGTACGTAC\tIIIIIIIIII\t\
             {read_group}RX:Z:{umi}{tags}",
        )
        .unwrap();
    }
    // A pair, without which the contig's half-mapped templates and fragments come as one group.
    sam.push_str(
        "p\t97\tchr1\t501\t60\t10M\t=\t701\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:M\tRX:Z:CCCCCC\tMC:Z:10M\n\
         p\t145\tchr1\t701\t60\t10M\t=\t501\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:M\tRX:Z:CCCCCC\tMC:Z:10M\n",
    );
    let dir = TempDir::new().unwrap();
    let dir = dir.path();
    let path = dir.join("in.sam");
    fs::write(&path, sam).unwrap();
    let input = step(dir, "sorted", "sort", &path, &["--order", "template-coordinate"]);
    let deduped = step(dir, "d", "dedup", &input, IDENTITY);
    assert_bam_sorted(&deduped, "template-coordinate", Some("mi"));
    let deduped = records(&deduped);
    assert_eq!(
        record_inventory_unmarked(&deduped),
        record_inventory_unmarked(&records(&input)),
        "each record is written once"
    );
    assert_eq!(marked(&deduped), names(expected));
}

/// A lone mate `group` placed in a pair's molecule before its unmapped read was removed is no copy
/// of the pair: `dedup` marks it only as a duplicate of another lone mate at the same end, and it
/// links no half-mapped template to the pair. Running `dedup` again changes nothing.
#[rstest]
#[case::better_than_the_pair(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", LOW),
        ("lone", Some(LOWER), None, "AAAA-CCCC", HIGH),
    ],
    PAIRED, &["lone"], &[],
)]
#[case::worse_than_the_pair(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("lone", Some(LOWER), None, "AAAA-CCCC", LOW),
    ],
    ADJACENCY, &["lone"], &[],
)]
#[case::no_umi(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", LOW),
        ("lone", Some(LOWER), None, "AAAA-CCCC", HIGH),
    ],
    NO_UMI, &["lone"], &[],
)]
#[case::beside_a_copy(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("copy", Some(LOWER), None, "AAAA-CCCC", HIGH),
        ("lone", Some(LOWER), None, "AAAA-CCCC", LOW),
    ],
    PAIRED, &["lone"], &["copy"],
)]
#[case::two_at_one_end(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("better", Some(LOWER), None, "AAAA-CCCC", HIGH),
        ("worse", Some(LOWER), None, "AAAA-CCCC", LOW),
    ],
    PAIRED, &["better", "worse"], &["worse"],
)]
#[case::one_at_each_end(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAA-CCCC", HIGH),
        ("lower", Some(LOWER), None, "AAAA-CCCC", HIGH),
        ("upper", None, Some(UPPER), "AAAA-CCCC", LOW),
    ],
    IDENTITY, &["lower", "upper"], &[],
)]
// `next` is within the edits of `near` only.
#[case::links_nothing(
    &[
        ("full", Some(LOWER), Some(UPPER), "AAAAAA-CCCCCC", HIGH),
        ("near", Some(LOWER), None, "AAAAAT-CCCCCC", HIGH),
        ("next", Some(LOWER), None, "AAAATT-CCCCCC", LOW),
    ],
    EDIT, &["near"], &[],
)]
fn a_placed_lone_mate_is_no_copy(
    #[case] rows: &[Row],
    #[case] args: &[&str],
    #[case] lone: &[&str],
    #[case] expected: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let dir = dir.path();
    let sam = dir.join("in.sam");
    fs::write(&sam, sam_of(rows)).unwrap();
    let input = step(dir, "sorted", "sort", &sam, &["--order", "template-coordinate"]);
    let (header, grouped) = read_bam_output(&step(dir, "g", "group", &input, args));
    let placed = molecules(&grouped);
    assert_eq!(placed.len(), 1, "group joins every template to the pair");

    // Without the unmapped read of each of `lone`.
    let filtered: Vec<RecordBuf> = grouped
        .into_iter()
        .filter(|r| !(r.flags().is_unmapped() && lone.contains(&name_of(r).as_str())))
        .collect();
    assert_eq!(filtered.len(), 2 * rows.len() - lone.len());
    let raw: Vec<_> = filtered
        .iter()
        .map(|r| fgumi_raw_bam::encode_record_buf_to_raw(r, &header).unwrap())
        .collect();
    let path = dir.join("lone.bam");
    write_bam(&path, &header, &raw);

    let once = step(dir, "d", "dedup", &path, args);
    assert_bam_sorted(&once, "template-coordinate", Some("mi"));
    let deduped = records(&once);
    assert_eq!(record_inventory_unmarked(&deduped), record_inventory_unmarked(&filtered));
    assert_eq!(marked(&deduped), names(expected));
    let twice = records(&step(dir, "d.again", "dedup", &once, args));
    assert_eq!(molecule_inventory(&twice), molecule_inventory(&deduped), "dedup again");
}

/// Half-mapped templates that `group` joined to a pair, and that a stricter `dedup` finds to copy
/// nothing, are deduplicated with each other end by end: two at the ends of one pair are never
/// duplicates of each other, whatever their UMIs, also where both ends are on one strand.
#[rstest]
#[case::one_at_each_end(&[("lower", true, HIGH), ("upper", false, LOW)], &[])]
#[case::two_at_one_end(
    &[("better", true, HIGH), ("worse", true, LOW), ("upper", false, LOW)],
    &["worse"],
)]
fn placed_templates_that_copy_nothing_are_deduplicated_end_by_end(
    #[case] halves: &[(&'static str, bool, char)],
    #[case] expected: &[&str],
    #[values("edit", "paired")] strategy: &str,
    #[values(false, true)] one_strand: bool,
) {
    let upper = Some((UPPER.0, UPPER.1, !one_strand));
    // Three pairs, so that `paired` takes two templates for errors of them.
    let mut rows: Vec<Row> = [("full", HIGH), ("full.2", LOW), ("full.3", LOW)]
        .map(|(name, quality)| (name, Some(LOWER), upper, "AAAA-CCCC", quality))
        .to_vec();
    rows.extend(halves.iter().map(|&(name, at_lower, quality)| {
        let (r1, r2) = if at_lower { (Some(LOWER), None) } else { (None, upper) };
        (name, r1, r2, "AAAT-CCCC", quality)
    }));
    let dir = TempDir::new().unwrap();
    let dir = dir.path();
    let sam = dir.join("in.sam");
    fs::write(&sam, sam_of(&rows)).unwrap();
    let input = step(dir, "sorted", "sort", &sam, &["--order", "template-coordinate"]);
    let grouped = step(dir, "g", "group", &input, &["--strategy", strategy, "--edits", "1"]);
    assert_eq!(molecules(&records(&grouped)).len(), 1, "group joins every template to the pairs");

    let strict = ["--strategy", strategy, "--edits", "0"];
    let once = step(dir, "d", "dedup", &grouped, &strict);
    assert_bam_sorted(&once, "template-coordinate", Some("mi"));
    let deduped = records(&once);
    assert_eq!(record_inventory_unmarked(&deduped), record_inventory_unmarked(&records(&grouped)));
    let expected: BTreeSet<String> =
        names(expected).union(&names(&["full.2", "full.3"])).cloned().collect();
    assert_eq!(marked(&deduped), expected);
    assert_eq!(molecules(&deduped).len(), 3, "the pairs', and one at each end");
    let twice = records(&step(dir, "d.again", "dedup", &once, &strict));
    assert_eq!(molecule_inventory(&twice), molecule_inventory(&deduped), "dedup again");
}

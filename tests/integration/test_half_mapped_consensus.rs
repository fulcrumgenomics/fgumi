//! Consensus calling of molecules that have half-mapped pairs, with or without fully mapped ones, or
//! in which a strand has reads left at one end only.

use std::ffi::OsStr;
use std::fmt::Write as _;
use std::fs;

use fgoxide::io::{DelimFile, DelimFileReader};
use fgumi_lib::sam::SamTag;
use fgumi_metrics::consensus::ConsensusKvMetric;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::data::field::value::Array;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_rx_tag;
use crate::helpers::cli::{run_args_and_capture_logs, utf8_path as p};
use crate::helpers::read_bam_output;

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\tGO:query\tSS:template-coordinate\n\
                      @SQ\tSN:chr1\tLN:1000000\n\
                      @SQ\tSN:chr2\tLN:1000000\n\
                      @RG\tID:A\tSM:s\tLB:l1\n";

/// The reads of a pair: both mapped, or only the lower or upper one.
#[derive(Clone, Copy, PartialEq)]
enum Ends {
    Both,
    Lower,
    Upper,
}

/// A pair in molecule 0, whose R1 is the lower read if it is of strand A.
fn pair(name: &str, strand: &str, umi: &str, ends: Ends) -> String {
    pair_in("0", name, strand, umi, ends)
}

/// A pair in molecule `mi`, whose R1 is the lower read if it is of strand A.
fn pair_in(mi: &str, name: &str, strand: &str, umi: &str, ends: Ends) -> String {
    let mut sam = String::new();
    for (segment, is_lower) in [(0x40, strand == "A"), (0x80, strand == "B")] {
        let is_mapped = |lower: bool| match ends {
            Ends::Both => true,
            Ends::Lower => lower,
            Ends::Upper => !lower,
        };
        let (own, mate) = (is_mapped(is_lower), is_mapped(!is_lower));
        let pos = |lower: bool| if lower { 501 } else { 701 };
        let mut flags = 0x1 | segment;
        for (is_set, bit) in
            [(!own, 0x4), (!mate, 0x8), (own && !is_lower, 0x10), (mate && is_lower, 0x20)]
        {
            flags |= if is_set { bit } else { 0 };
        }
        let place = pos(if own { is_lower } else { !is_lower });
        let mate_place = pos(if mate { !is_lower } else { is_lower });
        let (mapq, cigar) = if own { (60, "10M") } else { (0, "*") };
        let (bases, quals) = ("ACGTACGTAC", "IIIIIIIIII");
        write!(
            sam,
            "{name}\t{flags}\tchr1\t{place}\t{mapq}\t{cigar}\t=\t{mate_place}\t0\t{bases}\t{quals}\
             \tRG:Z:A\tRX:Z:{umi}\tMI:Z:{mi}/{strand}"
        )
        .unwrap();
        sam.push_str(if mate { "\tMC:Z:10M\tMQ:i:60\n" } else { "\n" });
    }
    sam
}

/// Calls `command` on `pairs` alone, with `--threads 4`, and through `runall` (which does not
/// take `--allow-unmapped=true`), checks that all agree, and returns the consensus reads.
fn call(command: &str, pairs: &[String], args: &[&str]) -> Vec<RecordBuf> {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.sam");
    fs::write(&input, HEADER.to_string() + &pairs.concat()).unwrap();
    let run = |name: &str, args: &[&str]| {
        let output = dir.path().join(name);
        let args = [args, &["-i", p(&input), "-o", p(&output)]].concat();
        run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>());
        read_bam_output(&output).1
    };
    let records = run("out.bam", &[&[command], args].concat());
    let threaded = run("threads.bam", &[&[command, "--threads", "4"], args].concat());
    assert_eq!(threaded, records, "--threads 4");
    if !args.contains(&"--allow-unmapped=true") {
        let stage = [
            "runall",
            "--start-from",
            "consensus",
            "--stop-after",
            "consensus",
            "--consensus",
            command,
        ];
        let options: Vec<String> = args
            .iter()
            .filter(|arg| !arg.starts_with("--allow-unmapped"))
            .map(|arg| {
                arg.strip_prefix("--").map_or((*arg).to_string(), |o| format!("--{command}::{o}"))
            })
            .collect();
        let options: Vec<&str> = options.iter().map(String::as_str).collect();
        assert_eq!(run("runall.bam", &[&stage[..], &options].concat()), records, "runall");
    }
    records
}

/// The names and flags of `records`, sorted.
fn names_and_flags(records: &[RecordBuf]) -> Vec<(String, u16)> {
    let mut reads: Vec<_> =
        records.iter().map(|r| (r.name().unwrap().to_string(), r.flags().bits())).collect();
    reads.sort();
    reads
}

fn depth(record: &RecordBuf, tag: SamTag) -> i64 {
    record.data().get(&tag.to_noodles_tag()).and_then(Value::as_int).unwrap_or(0)
}

fn per_base(record: &RecordBuf, tag: SamTag) -> Option<Vec<i16>> {
    match record.data().get(&tag.to_noodles_tag()) {
        Some(Value::Array(Array::Int16(values))) => Some(values.clone()),
        None => None,
        other => panic!("{tag:?} is not an int16 array: {other:?}"),
    }
}

/// The unmapped read of a half-mapped pair adds no depth where the molecule has a mapped one.
#[rstest]
fn unmapped_reads_add_nothing_to_a_pair(
    #[values("true", "false")] allow_unmapped: &str,
    #[values("simplex", "duplex")] command: &str,
) {
    let pairs = [
        pair("full", "A", "AAAA-CCCC", Ends::Both),
        pair("half1", "A", "AAAA-CCCC", Ends::Lower),
        pair("half2", "A", "AAAA-CCCC", Ends::Lower),
    ];
    let min_reads = if command == "duplex" { "1,1,0" } else { "1" };
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    let records = call(command, &pairs, &["--min-reads", min_reads, &unmapped]);
    let depths: Vec<_> = records.iter().map(|r| depth(r, SamTag::CD)).collect();
    assert_eq!(depths, [3, 1]);
}

/// The consensus UMI does not use the UMI segment of a read that did not map.
#[rstest]
fn the_consensus_umi_is_that_of_the_pairs(#[values("simplex", "duplex", "codec")] command: &str) {
    let pairs: Vec<String> = if command == "codec" {
        let halves = (0..3).map(|i| codec_pair(&format!("half{i}"), "AAAA-GTGT", true));
        [codec_pair("full", "AAAA-CCCC", false)].into_iter().chain(halves).collect()
    } else {
        let halves = (0..3).map(|i| pair(&format!("half{i}"), "A", "AAAA-GTGT", Ends::Lower));
        [pair("full", "A", "AAAA-CCCC", Ends::Both)].into_iter().chain(halves).collect()
    };
    let min_reads = if command == "duplex" { "1,1,0" } else { "1" };
    let records = call(command, &pairs, &["--min-reads", min_reads]);
    assert_eq!(records.len(), if command == "codec" { 1 } else { 2 });
    for record in records {
        assert_rx_tag(&record, "AAAA-CCCC");
    }
}

/// Nor does a duplex UMI use that segment where the half-mapped pairs are of the other strand.
#[rstest]
#[case::strand_a("A", "AAAA-CCCC", "GTGT-AAAA")]
#[case::strand_b("B", "CCCC-AAAA", "AAAA-GTGT")]
fn the_duplex_umi_is_that_of_the_pairs_of_the_other_strand(
    #[case] full_strand: &str,
    #[case] full_umi: &str,
    #[case] half_umi: &str,
) {
    let half_strand = if full_strand == "A" { "B" } else { "A" };
    let mut pairs = vec![pair("full", full_strand, full_umi, Ends::Both)];
    pairs.extend((0..3).map(|i| pair(&format!("half{i}"), half_strand, half_umi, Ends::Lower)));
    if full_strand == "B" {
        pairs.rotate_left(1);
    }
    let records = call("duplex", &pairs, &["--min-reads", "1,1,0"]);
    assert_eq!(records.len(), 2);
    for record in records {
        assert_rx_tag(&record, "AAAA-CCCC");
    }
}

/// Half-mapped pairs of the strand that has no fully mapped pair give their end duplex support.
///
/// The expected `[aD, bD]` of R1, the lower end, and R2, the upper end, are given for a molecule
/// whose fully mapped pairs are of strand A and of strand B. A read called from one strand has
/// that strand's tags in `a*`, as in fgbio.
#[rstest]
#[case::none(&[], "1,1,0", Some([[[2, 0], [2, 0]], [[2, 0], [2, 0]]]))]
#[case::lower_end(&[Ends::Lower], "1,1,0", Some([[[2, 1], [2, 0]], [[1, 2], [2, 0]]]))]
#[case::upper_end(&[Ends::Upper], "1,1,0", Some([[[2, 0], [2, 1]], [[2, 0], [1, 2]]]))]
#[case::both_ends(&[Ends::Lower, Ends::Upper], "1,1,0", Some([[[2, 1], [2, 1]], [[1, 2], [1, 2]]]))]
#[case::none_where_two_strands_are_needed(&[], "2,1,1", None)]
#[case::one_end_where_two_strands_are_needed(&[Ends::Lower], "2,1,1", None)]
#[case::both_ends_where_two_strands_are_needed(
    &[Ends::Lower, Ends::Upper],
    "2,1,1",
    Some([[[2, 1], [2, 1]], [[1, 2], [1, 2]]])
)]
#[case::too_few_reads(&[Ends::Lower], "3,1,0", None)]
#[case::too_few_reads_upper_end(&[Ends::Upper], "3,1,0", None)]
fn half_mapped_pairs_give_one_end_duplex_support(
    #[case] ends: &[Ends],
    #[case] min_reads: &str,
    #[case] expected: Option<[[[i64; 2]; 2]; 2]>,
    #[values("A", "B")] full_strand: &str,
    #[values("true", "false")] allow_unmapped: &str,
) {
    let half_strand = if full_strand == "A" { "B" } else { "A" };
    let umi = |strand: &str| if strand == "A" { "AAAA-CCCC" } else { "CCCC-AAAA" };
    let mut pairs: Vec<_> = ["full1", "full2"]
        .iter()
        .map(|name| pair(name, full_strand, umi(full_strand), Ends::Both))
        .collect();
    for (i, ends) in ends.iter().enumerate() {
        pairs.push(pair(&format!("half{i}"), half_strand, umi(half_strand), *ends));
    }
    if full_strand == "B" {
        pairs.rotate_left(2);
    }
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    let records = call("duplex", &pairs, &["--min-reads", min_reads, &unmapped]);
    let expected = expected.map_or(Vec::new(), |[a_full, b_full]| {
        if full_strand == "A" { a_full.to_vec() } else { b_full.to_vec() }
    });
    assert_eq!(records.len(), expected.len());
    // R1 is the lower end, except in a molecule of strand B alone, where it is that of the /B R1s.
    let mut sequences = [&b"ACGTACGTAC"[..], b"GTACGTACGT"];
    if full_strand == "B" && ends.is_empty() {
        sequences.reverse();
    }
    for ((record, flags), sequence) in records.iter().zip([77, 141]).zip(sequences) {
        assert_eq!(record.flags().bits(), flags);
        assert_eq!(record.sequence().as_ref(), sequence);
    }
    for (record, [a, b]) in records.iter().zip(expected) {
        assert_eq!([depth(record, SamTag::AD), depth(record, SamTag::BD)], [a, b]);
        for (tag, depth) in [(SamTag::AD_BASES, a), (SamTag::BD_BASES, b)] {
            let expected = (depth > 0).then(|| vec![i16::try_from(depth).unwrap(); 10]);
            assert_eq!(per_base(record, tag), expected, "{tag:?}");
        }
    }
}

/// A half-mapped read that disagrees with the other strand lowers the quality of its end only.
///
/// The expected values are those of fgbio 4.1.0 `CallDuplexConsensusReads --min-reads 1 1 0` on
/// these reads without the unmapped one.
#[test]
fn a_disagreeing_half_mapped_read_lowers_the_quality_of_its_end() {
    let pairs = [
        pair("full1", "A", "AAAA-CCCC", Ends::Both),
        pair("full2", "A", "AAAA-CCCC", Ends::Both),
        pair("half", "B", "CCCC-AAAA", Ends::Lower).replace("ACGTACGTAC", "ACGTTCGTAC"),
    ];
    let records = call("duplex", &pairs, &["--min-reads", "1,1,0"]);
    let [r1, r2] = &records[..] else { panic!("{} records", records.len()) };
    assert_eq!(r1.sequence().as_ref(), b"ACGTACGTAC");
    assert_eq!(r1.quality_scores().as_ref(), [81, 81, 81, 81, 9, 81, 81, 81, 81, 81]);
    assert_eq!(r2.sequence().as_ref(), b"GTACGTACGT");
    assert_eq!(r2.quality_scores().as_ref(), [45; 10]);
    for (record, [ae, be, ce]) in [(r1, [0.0, 0.0, 1.0 / 30.0]), (r2, [0.0; 3])] {
        for (tag, expected) in [(SamTag::AE, ae), (SamTag::BE, be), (SamTag::CE, ce)] {
            match record.data().get(&tag.to_noodles_tag()) {
                Some(Value::Float(rate)) => assert!((rate - expected).abs() < 1e-6, "{tag:?}"),
                other => panic!("{tag:?} is not a float: {other:?}"),
            }
        }
    }
    for (record, tag, expected) in [
        (r1, SamTag::AE_BASES, Some(vec![0; 10])),
        (r1, SamTag::BE_BASES, Some(vec![0; 10])),
        (r2, SamTag::AE_BASES, Some(vec![0; 10])),
        (r2, SamTag::BE_BASES, None),
    ] {
        assert_eq!(per_base(record, tag), expected, "{tag:?}");
    }
}

/// A fully mapped pair in molecule 0 with the given CIGARs for its lower and upper reads.
fn pair_with_cigars(name: &str, strand: &str, [lower, upper]: [&str; 2]) -> String {
    let umi = if strand == "A" { "AAAA-CCCC" } else { "CCCC-AAAA" };
    let with_cigars = |line: &str| {
        let is_lower = line.contains("\tchr1\t501\t");
        let (own, mate) = if is_lower { (lower, upper) } else { (upper, lower) };
        line.replace("\t60\t10M\t", &format!("\t60\t{own}\t"))
            .replace("MC:Z:10M", &format!("MC:Z:{mate}"))
            + "\n"
    };
    pair(name, strand, umi, Ends::Both).lines().map(with_cigars).collect()
}

/// An end that alignment filtering leaves with reads of one strand is called from that strand, as
/// in fgbio, whatever happens at the other end.
///
/// The expected `[aD, bD]` are those of R1, the lower end, and R2, the upper end.
#[rstest]
#[case::one_strand_loses_the_lower_end(
    &[("A", ["10M", "10M"]), ("A", ["10M", "10M"]), ("B", ["5M1D5M", "10M"])],
    [[2, 0], [2, 1]]
)]
#[case::one_strand_loses_the_upper_end(
    &[("A", ["10M", "10M"]), ("A", ["10M", "10M"]), ("B", ["10M", "5M1D5M"])],
    [[2, 1], [2, 0]]
)]
#[case::the_first_strand_loses_the_lower_end(
    &[("A", ["10M", "10M"]), ("B", ["5M1D5M", "10M"]), ("B", ["5M1D5M", "10M"])],
    [[2, 0], [1, 2]]
)]
#[case::the_first_strand_loses_the_upper_end(
    &[("A", ["10M", "10M"]), ("B", ["10M", "5M1D5M"]), ("B", ["10M", "5M1D5M"])],
    [[1, 2], [2, 0]]
)]
#[case::the_first_strand_loses_both_ends(
    &[("A", ["10M", "10M"]), ("B", ["5M1D5M", "5M1D5M"]), ("B", ["5M1D5M", "5M1D5M"])],
    [[2, 0], [2, 0]]
)]
#[case::the_first_strand_loses_the_lower_end_and_the_second_the_upper(
    &[
        ("A", ["10M", "10M"]),
        ("A", ["10M", "10M"]),
        ("B", ["5M1D5M", "4M1D6M"]),
        ("B", ["5M1D5M", "5M1D5M"]),
        ("B", ["5M1D5M", "6M1D4M"]),
    ],
    [[3, 0], [2, 0]]
)]
#[case::the_first_strand_loses_the_upper_end_and_the_second_the_lower(
    &[
        ("B", ["10M", "10M"]),
        ("B", ["10M", "10M"]),
        ("A", ["5M1D5M", "4M1D6M"]),
        ("A", ["5M1D5M", "5M1D5M"]),
        ("A", ["5M1D5M", "6M1D4M"]),
    ],
    [[3, 0], [2, 0]]
)]
fn an_end_left_with_one_strand_by_an_indel_is_called(
    #[case] cigars: &[(&str, [&str; 2])],
    #[case] expected: [[i64; 2]; 2],
) {
    let pairs: Vec<_> = cigars
        .iter()
        .enumerate()
        .map(|(i, (strand, cigars))| pair_with_cigars(&format!("q{i}"), strand, *cigars))
        .collect();
    let records = call("duplex", &pairs, &["--min-reads", "2,1,0"]);
    let depths: Vec<_> =
        records.iter().map(|r| [depth(r, SamTag::AD), depth(r, SamTag::BD)]).collect();
    assert_eq!(depths, expected);
    let bases: Vec<_> = records.iter().map(|r| r.sequence().as_ref().to_vec()).collect();
    assert_eq!(bases, [b"ACGTACGTAC".to_vec(), b"GTACGTACGT".to_vec()]);
    assert!(call("duplex", &pairs, &["--min-reads", "2,1,1"]).is_empty());
}

/// An end where every base of a strand's reads is below `--min-input-base-quality` is called from
/// the other strand, as in fgbio.
#[rstest]
#[case::lower("\tchr1\t501\t", [[1, 0], [1, 1]])]
#[case::upper("\tchr1\t701\t", [[1, 1], [1, 0]])]
fn an_end_left_with_one_strand_by_low_quality_is_called(
    #[values("A", "B")] low_quality_strand: &str,
    #[case] low_quality_end: &str,
    #[case] expected: [[i64; 2]; 2],
) {
    let pairs = [("A", "AAAA-CCCC"), ("B", "CCCC-AAAA")].map(|(strand, umi)| {
        let lines = pair(strand, strand, umi, Ends::Both);
        let lines = lines.lines().map(|line| {
            let is_low = strand == low_quality_strand && line.contains(low_quality_end);
            line.replace("IIIIIIIIII", if is_low { "##########" } else { "IIIIIIIIII" }) + "\n"
        });
        lines.collect::<String>()
    });
    let records = call("duplex", &pairs, &["--min-reads", "1,1,0"]);
    let depths: Vec<_> =
        records.iter().map(|r| [depth(r, SamTag::AD), depth(r, SamTag::BD)]).collect();
    assert_eq!(depths, expected);
    let bases: Vec<_> = records.iter().map(|r| r.sequence().as_ref().to_vec()).collect();
    assert_eq!(bases, [b"ACGTACGTAC".to_vec(), b"GTACGTACGT".to_vec()]);
}

/// The bases of every unmapped read of [`half_mapped`], which no mapped read has.
const UNMAPPED_BASES: &str = "GGGGGTTTTT";

/// A half-mapped pair of molecule 0 with the `mapped` end mapped. Its unmapped read has its own
/// bases, so that a consensus shows which of the reads it was built from.
fn half_mapped(name: &str, strand: &str, mapped: Ends) -> String {
    let umi = if strand == "A" { "AAAA-CCCC" } else { "CCCC-AAAA" };
    let unmapped_bases = |line: &str| {
        let is_unmapped = line.contains("\t0\t*\t");
        line.replace("ACGTACGTAC", if is_unmapped { UNMAPPED_BASES } else { "ACGTACGTAC" }) + "\n"
    };
    pair(name, strand, umi, mapped).lines().map(unmapped_bases).collect()
}

/// [`half_mapped`] pairs named `q0`, `q1`, ... in order.
fn half_mapped_pairs(templates: &[(&str, Ends)]) -> Vec<String> {
    let pairs = templates.iter().enumerate();
    pairs.map(|(i, (strand, ends))| half_mapped(&format!("q{i}"), strand, *ends)).collect()
}

/// The bases and depths of each consensus read: `[cD, 0]` in simplex and `[aD, bD]` in duplex.
fn bases_and_depths(command: &str, records: &[RecordBuf]) -> Vec<(String, [i64; 2])> {
    let depths = records.iter().map(|record| {
        if command == "duplex" {
            [depth(record, SamTag::AD), depth(record, SamTag::BD)]
        } else {
            [depth(record, SamTag::CD), 0]
        }
    });
    bases(records).into_iter().zip(depths).collect()
}

/// The consensus of the lower and upper end where it is built from mapped reads.
const LOWER: &str = "ACGTACGTAC";
const UPPER: &str = "GTACGTACGT";

/// A molecule made only of half-mapped pairs is called as a pair, with or without
/// `--allow-unmapped`. Unmapped reads are combined only with each other: at each end the larger of
/// the mapped and unmapped reads is used, and the mapped reads where they are equally many.
///
/// `expected` is the bases and depths of R1 and R2. R1 is the lower end, except in a molecule of
/// strand B alone. An end called from one strand has that strand's depth in `aD`.
#[rstest]
#[case::r1_mapped(
    "simplex", "2", &[("A", Ends::Lower); 2], [(LOWER, [2, 0]), (UNMAPPED_BASES, [2, 0])]
)]
#[case::r2_mapped(
    "simplex", "2", &[("A", Ends::Upper); 2], [(UNMAPPED_BASES, [2, 0]), (UPPER, [2, 0])]
)]
#[case::single_pair(
    "simplex", "1", &[("A", Ends::Lower)], [(LOWER, [1, 0]), (UNMAPPED_BASES, [1, 0])]
)]
#[case::opposite_ends_tie(
    "simplex", "1", &[("A", Ends::Lower), ("A", Ends::Upper)], [(LOWER, [1, 0]), (UPPER, [1, 0])]
)]
#[case::opposite_ends_r1_majority(
    "simplex", "1", &[("A", Ends::Lower), ("A", Ends::Upper), ("A", Ends::Lower)],
    [(LOWER, [2, 0]), (UNMAPPED_BASES, [2, 0])]
)]
#[case::opposite_ends_r2_majority(
    "simplex", "1", &[("A", Ends::Upper), ("A", Ends::Lower), ("A", Ends::Upper)],
    [(UNMAPPED_BASES, [2, 0]), (UPPER, [2, 0])]
)]
#[case::max_reads(
    "simplex --max-reads 2", "1", &[("A", Ends::Lower); 3],
    [(LOWER, [2, 0]), (UNMAPPED_BASES, [2, 0])]
)]
#[case::strand_a_r1_mapped(
    "duplex", "1,1,0", &[("A", Ends::Lower); 2], [(LOWER, [2, 0]), (UNMAPPED_BASES, [2, 0])]
)]
#[case::strand_a_r2_mapped(
    "duplex", "1,1,0", &[("A", Ends::Upper); 2], [(UNMAPPED_BASES, [2, 0]), (UPPER, [2, 0])]
)]
#[case::strand_b_r1_mapped(
    "duplex", "1,1,0", &[("B", Ends::Upper); 2], [(UPPER, [2, 0]), (UNMAPPED_BASES, [2, 0])]
)]
#[case::strand_b_r2_mapped(
    "duplex", "1,1,0", &[("B", Ends::Lower); 2], [(UNMAPPED_BASES, [2, 0]), (LOWER, [2, 0])]
)]
#[case::both_strands_lower_mapped(
    "duplex", "3,2,1", &[("A", Ends::Lower), ("A", Ends::Lower), ("B", Ends::Lower)],
    [(LOWER, [2, 1]), (UNMAPPED_BASES, [2, 1])]
)]
#[case::both_strands_upper_mapped(
    "duplex", "3,2,1", &[("A", Ends::Upper), ("B", Ends::Upper), ("B", Ends::Upper)],
    [(UNMAPPED_BASES, [1, 2]), (UPPER, [1, 2])]
)]
#[case::strands_with_opposite_ends_tie(
    "duplex", "1,1,0", &[("A", Ends::Lower), ("B", Ends::Upper)],
    [(LOWER, [1, 0]), (UPPER, [1, 0])]
)]
#[case::strands_with_opposite_ends_majority(
    "duplex", "1,1,0", &[("A", Ends::Lower), ("A", Ends::Lower), ("B", Ends::Upper)],
    [(LOWER, [2, 0]), (UNMAPPED_BASES, [2, 0])]
)]
#[case::one_strand_with_both_ends(
    "duplex", "2,1,1", &[("A", Ends::Lower), ("A", Ends::Upper), ("B", Ends::Lower)],
    [(LOWER, [1, 1]), (UNMAPPED_BASES, [1, 1])]
)]
#[case::the_other_strand_with_both_ends(
    "duplex", "2,1,1", &[("A", Ends::Lower), ("B", Ends::Lower), ("B", Ends::Upper)],
    [(LOWER, [1, 1]), (UNMAPPED_BASES, [1, 1])]
)]
#[case::duplex_max_reads(
    "duplex --max-reads-per-strand 1", "1,1,1",
    &[("A", Ends::Lower), ("A", Ends::Lower), ("B", Ends::Lower)],
    [(LOWER, [1, 1]), (UNMAPPED_BASES, [1, 1])]
)]
fn a_molecule_of_half_mapped_pairs_is_called_as_a_pair(
    #[case] command: &str,
    #[case] min_reads: &str,
    #[case] templates: &[(&str, Ends)],
    #[case] expected: [(&str, [i64; 2]); 2],
    #[values("true", "false")] allow_unmapped: &str,
) {
    let (command, max_reads) = command.split_once(' ').unwrap_or((command, ""));
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    let mut args = vec!["--min-reads", min_reads];
    args.extend(max_reads.split_whitespace());
    args.push(&unmapped);

    let records = call(command, &half_mapped_pairs(templates), &args);

    let expected = expected.map(|(bases, depths)| (bases.to_string(), depths));
    assert_eq!(bases_and_depths(command, &records), expected);
    let flags: Vec<_> = records.iter().map(|r| r.flags().bits()).collect();
    assert_eq!(flags, [77, 141]);
}

/// A molecule with too few half-mapped pairs for `--min-reads` is still not called.
#[rstest]
#[case::simplex("simplex", "2", &[("A", Ends::Lower)])]
#[case::simplex_opposite_ends("simplex", "2", &[("A", Ends::Lower), ("A", Ends::Upper)])]
#[case::duplex_one_strand("duplex", "1", &[("A", Ends::Lower); 2])]
#[case::duplex_opposite_ends("duplex", "1", &[("A", Ends::Lower), ("B", Ends::Upper)])]
fn a_molecule_of_too_few_half_mapped_pairs_is_not_called(
    #[case] command: &str,
    #[case] min_reads: &str,
    #[case] templates: &[(&str, Ends)],
) {
    assert!(call(command, &half_mapped_pairs(templates), &["--min-reads", min_reads]).is_empty());
}

/// The strand flag of an unmapped read says nothing about how the molecule aligns, so strands that
/// disagree in it alone are not taken for a UMI collision.
#[rstest]
#[case::lower_mapped(Ends::Lower, [LOWER, UNMAPPED_BASES])]
#[case::upper_mapped(Ends::Upper, [UNMAPPED_BASES, UPPER])]
fn the_strand_of_an_unmapped_read_is_ignored(#[case] ends: Ends, #[case] expected: [&str; 2]) {
    // Flagging the unmapped read of strand B as reversed reverses its bases.
    let flag_reversed = |line: &str| {
        let mut fields: Vec<_> = line.split('\t').map(str::to_string).collect();
        let flags: u16 = fields[1].parse().unwrap();
        if flags & 0x4 == 0 {
            fields[1] = (flags | 0x20).to_string();
        } else {
            fields[1] = (flags | 0x10).to_string();
            fields[9] = reverse_complement(&fields[9]);
        }
        fields.join("\t") + "\n"
    };
    let reversed = half_mapped("q1", "B", ends).lines().map(flag_reversed).collect();
    let pairs = [half_mapped("q0", "A", ends), reversed];
    let records = call("duplex", &pairs, &["--min-reads", "2,1,1"]);
    assert_eq!(
        bases_and_depths("duplex", &records),
        expected.map(|bases| (bases.to_string(), [1, 1]))
    );
}

/// A pair in molecule 0 with neither read mapped.
fn unmapped_pair(name: &str, strand: &str) -> String {
    let reads = [(77, "CCCCCCCCCC"), (141, "CCCCCCCCCC")];
    let line = |(flags, bases)| {
        format!(
            "{name}\t{flags}\t*\t0\t0\t*\t*\t0\t0\t{bases}\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC\tMI:Z:0/{strand}\n"
        )
    };
    reads.map(line).concat()
}

/// Fully unmapped pairs still need `--allow-unmapped`, alone or beside half-mapped pairs. They
/// never displace a mapped read, however many they are, but are combined with the unmapped reads of
/// an end at which no read mapped.
#[rstest]
#[case::alone(0, "false", &[])]
#[case::alone_allowed(0, "true", &[("CCCCCCCCCC", [2, 0]), ("CCCCCCCCCC", [2, 0])])]
#[case::beside_a_half_mapped_pair(1, "false", &[(LOWER, [1, 0]), (UNMAPPED_BASES, [1, 0])])]
#[case::beside_a_half_mapped_pair_allowed(
    1, "true", &[(LOWER, [1, 0]), ("CCCCCCCCCC", [3, 0])]
)]
fn fully_unmapped_pairs_need_allow_unmapped(
    #[case] halves: usize,
    #[case] allow_unmapped: &str,
    #[case] expected: &[(&str, [i64; 2])],
    #[values("simplex", "duplex")] command: &str,
) {
    let mut pairs = half_mapped_pairs(&vec![("A", Ends::Lower); halves]);
    pairs.extend(["u0", "u1"].map(|name| unmapped_pair(name, "A")));
    let min_reads = if command == "duplex" { "1,1,0" } else { "1" };
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    let records = call(command, &pairs, &["--min-reads", min_reads, &unmapped]);
    let expected: Vec<_> = expected.iter().map(|(b, d)| ((*b).to_string(), *d)).collect();
    assert_eq!(bases_and_depths(command, &records), expected);
}

/// Both reads of a half-mapped pair are counted, and written to `--rejects` where they are not
/// used. The bases and depths of the consensus are the same with and without `--metrics`.
///
/// `codec` needs pairs with both reads mapped, so it calls nothing and rejects both reads, as fgbio
/// does.
#[rstest]
#[case::simplex(
    "simplex", "1", &[("A", Ends::Lower); 2], &[(LOWER, [2, 0]), (UNMAPPED_BASES, [2, 0])], &[]
)]
#[case::simplex_minority(
    "simplex", "1", &[("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Upper)],
    &[(LOWER, [2, 0]), (UNMAPPED_BASES, [2, 0])],
    &[("q2", 101), ("q2", 153)]
)]
#[case::duplex(
    "duplex", "2,1,1", &[("A", Ends::Lower), ("B", Ends::Lower)],
    &[(LOWER, [1, 1]), (UNMAPPED_BASES, [1, 1])], &[]
)]
#[case::duplex_minority(
    "duplex", "2,1,1", &[("A", Ends::Lower), ("B", Ends::Lower), ("A", Ends::Upper)],
    &[(LOWER, [1, 1]), (UNMAPPED_BASES, [1, 1])],
    &[("q2", 101), ("q2", 153)]
)]
#[case::codec(
    "codec", "1", &[("A", Ends::Lower); 2], &[],
    &[("q0", 73), ("q0", 133), ("q1", 73), ("q1", 133)]
)]
fn the_reads_of_half_mapped_pairs_are_accounted_for(
    #[case] command: &str,
    #[case] min_reads: &str,
    #[case] templates: &[(&str, Ends)],
    #[case] called: &[(&str, [i64; 2])],
    #[case] rejected: &[(&str, u16)],
    #[values(None, Some("4"))] threads: Option<&str>,
    #[values(true, false)] metrics: bool,
) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (input, output) = (file("in.sam"), file("out.bam"));
    let (rejects, stats, metrics_prefix) = (file("rejects.bam"), file("stats.tsv"), file("qc"));
    let pairs: String = half_mapped_pairs(templates).concat();
    fs::write(&input, HEADER.to_string() + &pairs).unwrap();
    let mut args = vec![command, "-i", p(&input), "-o", p(&output), "--min-reads", min_reads];
    args.extend(["--rejects", p(&rejects), "--stats", p(&stats)]);
    if metrics {
        args.extend(["--metrics", p(&metrics_prefix)]);
    }
    args.extend(threads.iter().flat_map(|threads| ["--threads", threads]));

    run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>());

    let called: Vec<_> = called.iter().map(|(b, d)| ((*b).to_string(), *d)).collect();
    assert_eq!(bases_and_depths(command, &read_bam_output(&output).1), called);
    let rejected: Vec<_> = rejected.iter().map(|(n, f)| ((*n).to_string(), *f)).collect();
    assert_eq!(names_and_flags(&read_bam_output(&rejects).1), rejected);
    let stats: Vec<ConsensusKvMetric> = DelimFile::default().read_tsv(&stats).unwrap();
    let stat = |key: &str| {
        let row = stats.iter().find(|row| row.key == key);
        row.unwrap_or_else(|| panic!("no {key}")).value.clone()
    };
    assert_eq!(stat("raw_reads_considered"), (2 * templates.len()).to_string());
    assert_eq!(stat("raw_reads_rejected"), rejected.len().to_string());
}

/// Where an indel removes one strand's mapped reads from a molecule made only of half-mapped pairs,
/// that end is called from the other strand, and the unmapped end from both, as in fgbio.
#[rstest]
#[case::strand_b_lost("A", [[2, 0], [2, 1]])]
#[case::strand_a_lost("B", [[2, 0], [1, 2]])]
fn half_mapped_pairs_alone_are_called_where_an_indel_removes_a_strand(
    #[case] kept_strand: &str,
    #[case] expected: [[i64; 2]; 2],
) {
    let lost_strand = if kept_strand == "A" { "B" } else { "A" };
    let pairs = [
        half_mapped("kept1", kept_strand, Ends::Lower),
        half_mapped("kept2", kept_strand, Ends::Lower),
        half_mapped("lost", lost_strand, Ends::Lower).replace("10M", "5M1D5M"),
    ];
    let records = call("duplex", &pairs, &["--min-reads", "1,1,0"]);
    let expected = [(LOWER.to_string(), expected[0]), (UNMAPPED_BASES.to_string(), expected[1])];
    assert_eq!(bases_and_depths("duplex", &records), expected);
    for record in &records {
        assert_rx_tag(record, "AAAA-CCCC");
    }
}

/// A one-end duplex read whose name does not fit in a record fails the run with that read named.
#[test]
fn a_one_end_read_name_that_does_not_fit_fails() {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.sam");
    let pairs = [
        pair("full1", "A", "AAAA-CCCC", Ends::Both),
        pair("full2", "A", "AAAA-CCCC", Ends::Both),
        pair("half1", "B", "CCCC-AAAA", Ends::Lower),
    ];
    fs::write(&input, HEADER.to_string() + &pairs.concat()).unwrap();
    let prefix = "p".repeat(300);
    let output = dir.path().join("out.bam");
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["duplex", "--min-reads", "1,1,0", "--read-name-prefix", &prefix])
        .args(["-i", p(&input), "-o", p(&output)])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success());
    assert!(stderr.contains("could not write the consensus record for read 'pppp"), "{stderr}");
}

/// R1 and R2 of a codec pair in molecule 0, overlapping at 501, or only R1 mapped if `half`.
fn codec_pair(name: &str, umi: &str, half: bool) -> String {
    let tail = format!("IIIIIIIIII\tRG:Z:A\tRX:Z:{umi}\tMI:Z:0");
    if half {
        format!(
            "{name}\t73\tchr1\t501\t60\t10M\t=\t501\t0\tACGTACGTAC\t{tail}\n\
             {name}\t133\tchr1\t501\t0\t*\t=\t501\t0\tTTTTTTTTTT\t{tail}\tMC:Z:10M\tMQ:i:60\n"
        )
    } else {
        format!(
            "{name}\t99\tchr1\t501\t60\t10M\t=\t501\t10\tACGTACGTAC\t{tail}\tMC:Z:10M\tMQ:i:60\n\
             {name}\t147\tchr1\t501\t60\t10M\t=\t501\t-10\tACGTACGTAC\t{tail}\tMC:Z:10M\tMQ:i:60\n"
        )
    }
}

/// As in simplex and duplex, the unmapped read of a half-mapped pair is used neither in the codec
/// call of a molecule with fully mapped pairs nor in its rejects, with or without
/// `--allow-unmapped`.
#[test]
fn codec_drops_unmapped_reads_of_a_molecule_with_pairs() {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let input = file("in.sam");
    let pairs = [
        codec_pair("full1", "AAAA-CCCC", false),
        codec_pair("full2", "AAAA-CCCC", false),
        codec_pair("half", "AAAA-CCCC", true),
    ];
    fs::write(&input, HEADER.to_string() + &pairs.concat()).unwrap();
    let called = |allow_unmapped: &str| {
        let (output, rejects) = (file("out.bam"), file("rejects.bam"));
        let unmapped = format!("--allow-unmapped={allow_unmapped}");
        let args = ["codec", "-i", p(&input), "-o", p(&output), "--rejects", p(&rejects)];
        let args = [&args[..], &["--min-reads", "1", &unmapped]].concat();
        run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>());
        (read_bam_output(&output).1, read_bam_output(&rejects).1)
    };
    let expected = called("false");
    assert_eq!(expected.0.len(), 1, "one codec consensus read");
    assert_eq!(names_and_flags(&expected.1), [("half".to_string(), 73)]);
    assert_eq!(called("true"), expected);
}

/// A molecule whose one-end call falls short of `--min-reads` at the end called from one strand is
/// rejected whole, less the unmapped read it drops. The half-mapped read is an R1, so the molecule
/// passes the check of its raw R1 count and is rejected by that of the consensus depth.
#[rstest]
#[case::below_the_minimum(
    "3,2,0",
    &[],
    &[("full1", 97), ("full1", 145), ("full2", 97), ("full2", 145), ("half", 89)]
)]
#[case::at_the_minimum("2,2,0", &[("l1:0", 77), ("l1:0", 141)], &[])]
fn a_one_end_call_below_the_minimum_is_rejected(
    #[case] min_reads: &str,
    #[case] called: &[(&str, u16)],
    #[case] rejected: &[(&str, u16)],
) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (input, output, rejects) = (file("in.sam"), file("out.bam"), file("rejects.bam"));
    let pairs = [
        pair("full1", "A", "AAAA-CCCC", Ends::Both),
        pair("full2", "A", "AAAA-CCCC", Ends::Both),
        pair("half", "B", "CCCC-AAAA", Ends::Upper),
    ];
    fs::write(&input, HEADER.to_string() + &pairs.concat()).unwrap();
    let args = ["duplex", "-i", p(&input), "-o", p(&output), "--rejects", p(&rejects)];
    let args = [&args[..], &["--min-reads", min_reads, "--allow-unmapped=true"]].concat();
    run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>());
    for (file, expected) in [(&output, called), (&rejects, rejected)] {
        let expected: Vec<_> = expected.iter().map(|(n, f)| ((*n).to_string(), *f)).collect();
        assert_eq!(names_and_flags(&read_bam_output(file).1), expected);
    }
}

/// The unmapped reads dropped from a molecule with a fully mapped pair are left out of the
/// statistics, metrics and rejects, with or without `--allow-unmapped`.
#[rstest]
fn dropped_unmapped_reads_are_not_counted(
    #[values("simplex", "duplex", "codec")] command: &str,
    #[values(None, Some("4"))] threads: Option<&str>,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.sam");
    let pairs = if command == "codec" {
        vec![
            codec_pair("full1", "AAAA-CCCC", false),
            codec_pair("full2", "AAAA-CCCC", false),
            codec_pair("half", "AAAA-CCCC", true),
        ]
    } else {
        vec![
            pair("full1", "A", "AAAA-CCCC", Ends::Both),
            pair("full2", "A", "AAAA-CCCC", Ends::Both),
            pair("half1", "A", "AAAA-CCCC", Ends::Lower),
            pair("half2", "A", "AAAA-CCCC", Ends::Upper),
        ]
    };
    fs::write(&input, HEADER.to_string() + &pairs.concat()).unwrap();
    let outputs = |allow_unmapped: &str| {
        let out = dir.path().join(allow_unmapped);
        fs::create_dir(&out).unwrap();
        let path = |name: &str| out.join(name);
        let (output, rejects, stats, metrics) =
            (path("out.bam"), path("rejects.bam"), path("stats.tsv"), path("metrics"));
        let unmapped = format!("--allow-unmapped={allow_unmapped}");
        let mut args = vec![command, "-i", p(&input), "-o", p(&output), "--rejects", p(&rejects)];
        args.extend([
            "--stats",
            p(&stats),
            "--metrics",
            p(&metrics),
            "--min-reads",
            "1",
            &unmapped,
        ]);
        if let Some(threads) = threads {
            args.extend(["--threads", threads]);
        }
        run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>());
        let mut files: Vec<_> = fs::read_dir(&out)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .filter(|file| file.extension() != Some(OsStr::new("bam")))
            .map(|file| (file.file_name().unwrap().to_owned(), fs::read(&file).unwrap()))
            .collect();
        files.sort();
        (read_bam_output(&output).1, read_bam_output(&rejects).1, files)
    };
    let expected = outputs("false");
    assert!(expected.2.len() > 1, "stats and metrics files: {:?}", expected.2);
    assert_eq!(outputs("true"), expected);
}

/// The sequence of the molecules of [`fragment`], long enough for any read of them.
const INSERT: &str = "ACCTCTCCATCTGACCCAAGATTGTGCTTGTTCAATTCTTCTTAACGTGATAACAGAATCAAACCTGCCAGGCGGTCGTC\
                      TGATGCAACGTAGCTTACGG";
const ADAPTER: &str = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACG";

fn reverse_complement(bases: &str) -> String {
    String::from_utf8(fgumi_dna::dna::reverse_complement(bases.as_bytes())).unwrap()
}

/// A template of 60-base reads in molecule 0, from a fragment of `length` bases that starts at
/// chr1:501. Reads longer than the fragment run into adapter, which is soft-clipped. R1 is the
/// lower read if it is of strand A. A half-mapped template has only the reads of `ends` mapped.
fn fragment(name: &str, strand: &str, length: usize, ends: Ends) -> String {
    const READ: usize = 60;
    let umi = if strand == "A" { "AAAA-CCCC" } else { "CCCC-AAAA" };
    let sequenced = |bases: String| (bases + ADAPTER)[..READ].to_string();
    let lower_bases = sequenced(INSERT[..length].to_string());
    let upper_bases = reverse_complement(&sequenced(reverse_complement(&INSERT[..length])));
    let aligned = length.min(READ);
    let clipped = READ - aligned;
    let (lower_cigar, upper_cigar) = if clipped == 0 {
        (format!("{READ}M"), format!("{READ}M"))
    } else {
        (format!("{aligned}M{clipped}S"), format!("{clipped}S{aligned}M"))
    };
    let upper_pos = 501 + length - aligned;
    let mut sam = String::new();
    for (segment, is_lower) in [(0x40, strand == "A"), (0x80, strand == "B")] {
        let (is_mapped, mate_is_mapped) = match ends {
            Ends::Both => (true, true),
            Ends::Lower => (is_lower, !is_lower),
            Ends::Upper => (!is_lower, is_lower),
        };
        let place = |lower: bool| if lower { 501 } else { upper_pos };
        let (pos, mate_pos) = match (is_mapped, mate_is_mapped) {
            (true, true) => (place(is_lower), place(!is_lower)),
            (true, false) => (place(is_lower), place(is_lower)),
            _ => (place(!is_lower), place(!is_lower)),
        };
        let mut flags = 0x1 | segment;
        for (is_set, bit) in [
            (!is_mapped, 0x4),
            (!mate_is_mapped, 0x8),
            (is_mapped && !is_lower, 0x10),
            (mate_is_mapped && is_lower, 0x20),
        ] {
            flags |= if is_set { bit } else { 0 };
        }
        let (cigar, mate_cigar, bases) = if is_lower {
            (&lower_cigar, &upper_cigar, &lower_bases)
        } else {
            (&upper_cigar, &lower_cigar, &upper_bases)
        };
        let (mapq, cigar) = if is_mapped { (60, cigar.as_str()) } else { (0, "*") };
        write!(
            sam,
            "{name}\t{flags}\tchr1\t{pos}\t{mapq}\t{cigar}\t=\t{mate_pos}\t0\t{bases}\t{}\
             \tRG:Z:A\tRX:Z:{umi}\tMI:Z:0/{strand}",
            "I".repeat(READ)
        )
        .unwrap();
        if mate_is_mapped {
            write!(sam, "\tMC:Z:{mate_cigar}\tMQ:i:60").unwrap();
        }
        sam.push('\n');
    }
    sam
}

/// The bases of `records`.
fn bases(records: &[RecordBuf]) -> Vec<String> {
    records.iter().map(|r| String::from_utf8(r.sequence().as_ref().to_vec()).unwrap()).collect()
}

/// The depth at each base of `record`, a consensus of `command`: in all, or for `duplex` that of
/// each strand.
fn depths(command: &str, record: &RecordBuf) -> [Vec<i16>; 2] {
    let tags = if command == "duplex" {
        [SamTag::AD_BASES, SamTag::BD_BASES]
    } else {
        [SamTag::CD_BASES, SamTag::BD_BASES]
    };
    tags.map(|tag| per_base(record, tag).unwrap_or_else(|| vec![0; record.sequence().len()]))
}

/// The read of a half-mapped template that joins full pairs is trimmed where their fragment ends,
/// so it does not extend the consensus into adapter, and `filter --min-reads 2` keeps the consensus
/// of the two pairs. It still adds its depth, to every base of the consensus.
///
/// (A duplex read is as long as the shorter of its strands, so there a half-mapped read of the
/// strand without pairs never extended it; it must not shorten it either.)
///
/// `expected` is the length and depth of the consensus reads at the lower and upper end. The depth
/// is `[cD, 0]` in simplex and `[aD, bD]` in duplex.
#[rstest]
#[case::short_fragment("simplex", 40, &[("A", Ends::Lower)], [(40, [3, 0]), (40, [2, 0])])]
#[case::short_fragment_upper_end("simplex", 40, &[("A", Ends::Upper)], [(40, [2, 0]), (40, [3, 0])])]
#[case::short_fragment_both_ends(
    "simplex", 40, &[("A", Ends::Lower), ("A", Ends::Upper)], [(40, [3, 0]), (40, [3, 0])]
)]
#[case::long_fragment("simplex", 80, &[("A", Ends::Lower)], [(60, [3, 0]), (60, [2, 0])])]
#[case::duplex_same_strand("duplex", 40, &[("A", Ends::Lower)], [(40, [3, 0]), (40, [2, 0])])]
#[case::duplex_same_strand_upper_end("duplex", 40, &[("A", Ends::Upper)], [(40, [2, 0]), (40, [3, 0])])]
#[case::duplex_other_strand("duplex", 40, &[("B", Ends::Lower)], [(40, [2, 1]), (40, [2, 0])])]
#[case::duplex_other_strand_upper_end("duplex", 40, &[("B", Ends::Upper)], [(40, [2, 0]), (40, [2, 1])])]
#[case::duplex_long_fragment("duplex", 80, &[("B", Ends::Lower)], [(60, [2, 1]), (60, [2, 0])])]
fn a_half_mapped_read_does_not_extend_the_consensus_past_the_fragment(
    #[case] command: &str,
    #[case] length: usize,
    #[case] halves: &[(&str, Ends)],
    #[case] expected: [(usize, [i16; 2]); 2],
) {
    let mut pairs: Vec<_> =
        ["full1", "full2"].iter().map(|n| fragment(n, "A", length, Ends::Both)).collect();
    for (i, (strand, ends)) in halves.iter().enumerate() {
        pairs.push(fragment(&format!("half{i}"), strand, length, *ends));
    }
    let (min_reads, filter_min_reads) =
        if command == "duplex" { ("1,1,0", "2,1,0") } else { ("1", "2") };

    let records = call(command, &pairs, &["--min-reads", min_reads]);

    let insert = &INSERT[..length];
    let [(lower, _), (upper, _)] = expected;
    let expected_bases =
        [insert[..lower].to_string(), reverse_complement(insert)[..upper].to_string()];
    assert_eq!(bases(&records), expected_bases);
    let depths: Vec<_> = records.iter().map(|r| depths(command, r)).collect();
    assert_eq!(depths, expected.map(|(len, depth)| depth.map(|d| vec![d; len])));
    assert_eq!(names_and_flags(&filter(command, &pairs, min_reads, filter_min_reads)).len(), 2);
}

/// In duplex the pairs of either strand show where the fragment ends. The only full pair is of
/// strand B and has no usable base at one end, so that end is called from the half-mapped read of
/// strand A alone, which must still be trimmed.
#[rstest]
#[case::lower_end(Ends::Lower)]
#[case::upper_end(Ends::Upper)]
fn a_half_mapped_read_is_trimmed_at_the_fragment_end_of_the_other_strands_pair(#[case] end: Ends) {
    // A pair of strand B has its R1, which is listed first, at the upper end.
    let low_quality_line = usize::from(end == Ends::Lower);
    let full: String = fragment("full", "B", 40, Ends::Both)
        .lines()
        .enumerate()
        .map(|(i, line)| {
            if i == low_quality_line {
                line.replace(&"I".repeat(60), &"#".repeat(60))
            } else {
                line.into()
            }
        })
        .map(|line| line + "\n")
        .collect();
    let pairs = [full, fragment("half", "A", 40, end)];
    // The overlapping bases of the pair's good read would raise the qualities of the other.
    let args = ["--min-reads", "1,1,0", "--consensus-call-overlapping-bases=false"];

    let records = call("duplex", &pairs, &args);

    let insert = &INSERT[..40];
    assert_eq!(bases(&records), [insert.to_string(), reverse_complement(insert)]);
    let depths: Vec<_> = records.iter().map(|r| depths("duplex", r)).collect();
    let one_strand = [vec![1; 40], vec![0; 40]];
    assert_eq!(depths, [one_strand.clone(), one_strand]);
}

/// Calls `command` on `pairs` and returns what `filter --min-reads` keeps of it.
fn filter(command: &str, pairs: &[String], min_reads: &str, filter: &str) -> Vec<RecordBuf> {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (input, consensus, output) = (file("in.sam"), file("cons.bam"), file("out.bam"));
    fs::write(&input, HEADER.to_string() + &pairs.concat()).unwrap();
    let run = |args: &[&str]| {
        run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>());
    };
    run(&[command, "--min-reads", min_reads, "-i", p(&input), "-o", p(&consensus)]);
    run(&["filter", "--min-reads", filter, "-i", p(&consensus), "-o", p(&output)]);
    read_bam_output(&output).1
}

/// With no fragment end to go by, a half-mapped read keeps all its bases, as before.
///
/// `lower_depth` is the depth of every base at the lower end, which has the half-mapped read and,
/// beside a full pair, that pair's read.
#[rstest]
#[case::no_full_pair(|| fragment("half2", "A", 40, Ends::Upper), 1)]
#[case::mate_on_another_contig(|| {
    fragment("full", "A", 40, Ends::Both).replace("\t=\t", "\tchr2\t")
}, 2)]
#[case::malformed_mc(|| fragment("full", "A", 40, Ends::Both).replace("MC:Z:", "MC:Z:Q"), 2)]
fn a_half_mapped_read_is_not_trimmed_without_a_fragment_end(
    #[case] other: fn() -> String,
    #[case] lower_depth: i16,
    #[values("simplex", "duplex")] command: &str,
) {
    let pairs = [fragment("half", "A", 40, Ends::Lower), other()];
    let min_reads = if command == "duplex" { "1,1,0" } else { "1" };
    let records = call(command, &pairs, &["--min-reads", min_reads]);
    let depths: Vec<_> = records.iter().map(|r| depths(command, r)[0].clone()).collect();
    assert_eq!(depths, [vec![lower_depth; 60], vec![1; 60]]);
}

/// Where one pair and one half-mapped template disagree about an indel, the pair's read is used.
/// Two half-mapped templates still outvote it.
#[rstest]
#[case::tie(1, "ACGTACGTAC")]
#[case::outvoted(2, "ACGTTCGTAC")]
fn a_full_pair_wins_an_alignment_tie(
    #[case] halves: usize,
    #[case] expected: &str,
    // In simplex the strands are separate molecules.
    #[values(("simplex", "A"), ("duplex", "A"), ("duplex", "B"))] (command, half_strand): (
        &str,
        &str,
    ),
) {
    let umi = if half_strand == "A" { "AAAA-CCCC" } else { "CCCC-AAAA" };
    let mut pairs = vec![pair("full", "A", "AAAA-CCCC", Ends::Both)];
    // A smaller CIGAR, which would win a tie between two pairs.
    pairs.extend((0..halves).map(|i| {
        pair(&format!("half{i}"), half_strand, umi, Ends::Lower)
            .replace("10M", "5M1D5M")
            .replace("ACGTACGTAC", "ACGTTCGTAC")
    }));
    let min_reads = if command == "duplex" { "1,1,0" } else { "1" };
    let records = call(command, &pairs, &["--min-reads", min_reads]);
    assert_eq!(bases(&records), [expected, "GTACGTACGT"]);
}

/// A template of molecule 0: its strand, its mapped ends, and whether its lower read has a deletion.
type Template = (&'static str, Ends, bool);

/// Where two alignments tie in duplex, a molecule is called as it would be without its half-mapped
/// templates: the same bases, or no call where the pairs alone give none. That holds even if the
/// alignment that loses has reads of both strands, which a half-mapped read gave it.
///
/// `called` tells whether the molecule is called with `--min-reads 1`, which needs both strands at
/// both ends. With `1,1,0` it always is. `lower` is the lower consensus read; the one with the
/// deletion, which is the smaller CIGAR, has a T at its fifth base.
#[rstest]
#[case::half_mapped_adds_the_second_strand_to_the_other_alignment(
    &[("A", Ends::Both, true), ("A", Ends::Both, true), ("B", Ends::Both, false)],
    &[("A", Ends::Lower, false)],
    false, "ACGTTCGTAC"
)]
#[case::half_mapped_of_the_strand_without_pairs(
    &[("A", Ends::Both, false), ("A", Ends::Both, false), ("A", Ends::Both, true)],
    &[("B", Ends::Lower, true), ("B", Ends::Upper, false)],
    false, "ACGTACGTAC"
)]
#[case::both_alignments_on_both_strands(
    &[("A", Ends::Both, false), ("B", Ends::Both, false)],
    &[("A", Ends::Lower, true), ("B", Ends::Lower, true)],
    true, "ACGTACGTAC"
)]
#[case::pairs_on_both_strands_win(
    &[("A", Ends::Both, false), ("B", Ends::Both, false), ("A", Ends::Both, true)],
    &[("B", Ends::Lower, true)],
    true, "ACGTACGTAC"
)]
fn a_duplex_alignment_tie_is_decided_as_by_the_pairs_alone(
    #[case] full: &[Template],
    #[case] half: &[Template],
    #[case] called: bool,
    #[case] lower: &str,
    #[values("1", "1,1,0")] min_reads: &str,
) {
    let templates: Vec<_> = full
        .iter()
        .chain(half)
        .enumerate()
        .map(|(i, &(strand, ends, deletion))| {
            let umi = if strand == "A" { "AAAA-CCCC" } else { "CCCC-AAAA" };
            let place = |line: &str| {
                if deletion && line.contains("\tchr1\t501\t60\t") {
                    line.replace("\t10M\t", "\t5M1D5M\t").replace("ACGTACGTAC", "ACGTTCGTAC")
                } else if deletion {
                    line.replace("MC:Z:10M", "MC:Z:5M1D5M")
                } else {
                    line.to_string()
                }
            };
            let lines = pair(&format!("q{i}"), strand, umi, ends);
            lines.lines().map(|line| place(line) + "\n").collect::<String>()
        })
        .collect();
    let args = ["--min-reads", min_reads];

    let with_half_mapped = bases(&call("duplex", &templates, &args));

    let expected: &[&str] =
        if called || min_reads == "1,1,0" { &[lower, "GTACGTACGT"] } else { &[] };
    assert_eq!(with_half_mapped, expected);
    assert_eq!(bases(&call("duplex", &templates[..full.len()], &args)), expected, "pairs alone");
}

/// Two templates with one UMI at one position, one with only R1 mapped and one with only R2, are
/// not the two ends of a molecule: `group` keeps them apart, so `simplex` calls each as a pair of
/// its own, one read from its mapped read and the other from its unmapped one. It writes no pair
/// whose reads are both from the mapped end.
///
/// `mapped` and `unmapped` are the bases of those reads in sequencing order.
#[rstest]
#[case::forward([[73, 133], [69, 137]], "ACGTACGTAC", "GGGGGTTTTT")]
#[case::reverse_with_bwa_mate_strand([[121, 181], [117, 185]], "GTACGTACGT", "AAAAACCCCC")]
fn mapped_r1_and_mapped_r2_at_one_end_give_no_false_pair(
    #[case] flags: [[u16; 2]; 2],
    #[case] mapped: &str,
    #[case] unmapped: &str,
    #[values(&["--strategy", "adjacency"], &["--no-umi", "--strategy", "identity"])]
    group_args: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let [input, grouped, output, rejects] =
        ["in.sam", "grouped.bam", "out.bam", "rejects.bam"].map(|name| dir.path().join(name));
    let mut sam = HEADER.to_string();
    for (name, flags) in ["r1_mapped", "r2_mapped"].iter().zip(flags) {
        for flags in flags {
            let (mapq, cigar, bases, mate) = if flags & 0x4 == 0 {
                (60, "10M", "ACGTACGTAC", "MQ:i:0")
            } else {
                (0, "*", "GGGGGTTTTT", "MC:Z:10M\tMQ:i:60")
            };
            writeln!(
                sam,
                "{name}\t{flags}\tchr1\t501\t{mapq}\t{cigar}\t=\t501\t0\t{bases}\tIIIIIIIIII\
                 \tRG:Z:A\tRX:Z:ACGTACGT\t{mate}"
            )
            .unwrap();
        }
    }
    fs::write(&input, sam).unwrap();
    let run = |args: &[&str]| {
        run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>());
    };
    run(&[&["group", "-i", p(&input), "-o", p(&grouped)], group_args].concat());
    run(&[
        "simplex",
        "-i",
        p(&grouped),
        "-o",
        p(&output),
        "--min-reads",
        "1",
        "--rejects",
        p(&rejects),
    ]);

    // `group` numbers the template with R2 mapped first.
    let consensus = read_bam_output(&output).1;
    let expected = [("l1:0", 77), ("l1:0", 141), ("l1:1", 77), ("l1:1", 141)];
    assert_eq!(names_and_flags(&consensus), expected.map(|(name, f)| (name.to_string(), f)));
    assert_eq!(bases(&consensus), [unmapped, mapped, mapped, unmapped]);
    assert_eq!(names_and_flags(&read_bam_output(&rejects).1), []);
}

const RESCUE: &str = "--rescue-half-mapped";

/// The SAM flags of `records`.
fn flags(records: &[RecordBuf]) -> Vec<u16> {
    records.iter().map(|record| record.flags().bits()).collect()
}

/// The duplex UMI of a read of `strand`.
fn umi(strand: &str) -> &'static str {
    if strand == "A" { "AAAA-CCCC" } else { "CCCC-AAAA" }
}

/// `--rescue-half-mapped` changes nothing for a molecule that has a fully mapped pair.
#[rstest]
#[case::simplex_one_end("simplex", &[("A", Ends::Lower), ("A", Ends::Lower)], "1")]
#[case::simplex_both_ends("simplex", &[("A", Ends::Lower), ("A", Ends::Upper)], "1")]
#[case::duplex_one_end("duplex", &[("B", Ends::Lower)], "1,1,0")]
#[case::duplex_both_ends("duplex", &[("B", Ends::Lower), ("B", Ends::Upper)], "2,1,1")]
#[case::duplex_too_few("duplex", &[("B", Ends::Lower)], "3,1,0")]
fn rescue_leaves_molecules_with_a_mapped_pair_unchanged(
    #[case] command: &str,
    #[case] half: &[(&str, Ends)],
    #[case] min_reads: &str,
    #[values("true", "false")] allow_unmapped: &str,
) {
    let mut pairs = vec![pair("full", "A", umi("A"), Ends::Both)];
    pairs.extend(half_mapped_pairs(half));
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    let args = ["--min-reads", min_reads, &unmapped];
    let expected = call(command, &pairs, &args);
    assert_eq!(call(command, &pairs, &[&args[..], &[RESCUE]].concat()), expected);
}

/// With `--rescue-half-mapped`, a simplex molecule made only of half-mapped pairs is called from its
/// mapped reads alone: as a pair where they cover both ends, and as one unpaired read where they cover one end, the other end
/// being rejected if it has too few reads.
#[rstest]
#[case::lower_end(&[Ends::Lower, Ends::Lower], "1", &[4], &[2])]
#[case::upper_end(&[Ends::Upper, Ends::Upper, Ends::Upper], "1", &[4], &[3])]
#[case::both_ends(&[Ends::Lower, Ends::Upper], "1", &[77, 141], &[1, 1])]
#[case::both_ends_too_few(&[Ends::Lower, Ends::Upper], "2", &[], &[])]
#[case::one_end_with_enough(&[Ends::Lower, Ends::Upper, Ends::Lower], "2", &[4], &[2])]
fn simplex_rescues_molecules_of_half_mapped_pairs(
    #[case] ends: &[Ends],
    #[case] min_reads: &str,
    #[case] expected_flags: &[u16],
    #[case] expected_depths: &[i64],
    #[values("true", "false")] allow_unmapped: &str,
) {
    let pairs = half_mapped_pairs(&ends.iter().map(|ends| ("A", *ends)).collect::<Vec<_>>());
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    let records = call("simplex", &pairs, &["--min-reads", min_reads, &unmapped, RESCUE]);
    assert_eq!(flags(&records), expected_flags);
    let depths: Vec<_> = records.iter().map(|r| depth(r, SamTag::CD)).collect();
    assert_eq!(depths, expected_depths);
    for record in &records {
        assert_eq!(record.mate_reference_sequence_id(), None);
        assert_eq!(record.mate_alignment_start(), None);
    }
}

/// With `--rescue-half-mapped`, a duplex molecule made only of half-mapped pairs is called from its
/// mapped reads alone, end by end, each end from both strands where both have reads there and from one strand otherwise, subject to `--min-reads`.
/// The expected flags and `[aD, bD]` of each consensus read are given: an end called from one
/// strand, `/A` or `/B`, has its depths in the `a*` tags.
#[rstest]
#[case::one_strand_one_end(&[("A", Ends::Lower), ("A", Ends::Lower)], "1,1,0", &[(4, [2, 0])])]
#[case::other_strand_one_end(&[("B", Ends::Upper)], "1,1,0", &[(4, [1, 0])])]
#[case::one_strand_where_two_are_needed(&[("A", Ends::Lower)], "1,1,1", &[])]
#[case::both_strands_one_end(&[("A", Ends::Lower), ("B", Ends::Lower)], "2,1,1", &[(4, [1, 1])])]
#[case::both_strands_too_few(&[("A", Ends::Lower), ("B", Ends::Lower)], "3,2,1", &[])]
#[case::one_strand_each_end(
    &[("A", Ends::Lower), ("B", Ends::Upper)],
    "1,1,0",
    &[(77, [1, 0]), (141, [1, 0])]
)]
#[case::one_strand_each_end_where_two_are_needed(
    &[("A", Ends::Lower), ("B", Ends::Upper)],
    "1,1,1",
    &[]
)]
#[case::duplex_end_beside_a_single_strand_end(
    &[("A", Ends::Lower), ("A", Ends::Upper), ("B", Ends::Lower)],
    "1,1,1",
    &[(4, [1, 1])]
)]
#[case::duplex_end_and_single_strand_end(
    &[("A", Ends::Lower), ("A", Ends::Upper), ("B", Ends::Lower)],
    "1,1,0",
    &[(77, [1, 1]), (141, [1, 0])]
)]
#[case::one_strand_both_ends(
    &[("A", Ends::Lower), ("A", Ends::Upper)],
    "1,1,0",
    &[(77, [1, 0]), (141, [1, 0])]
)]
#[case::other_strand_both_ends(
    &[("B", Ends::Lower), ("B", Ends::Upper)],
    "1,1,0",
    &[(77, [1, 0]), (141, [1, 0])]
)]
#[case::one_strand_uneven_ends(
    &[("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Upper)],
    "3,3,0",
    &[(4, [3, 0])]
)]
#[case::both_strands_uneven_ends(
    &[
        ("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Upper),
        ("B", Ends::Lower), ("B", Ends::Lower), ("B", Ends::Lower), ("B", Ends::Upper),
    ],
    "6,3,3",
    &[(4, [3, 3])]
)]
fn duplex_rescues_molecules_of_half_mapped_pairs(
    #[case] half: &[(&str, Ends)],
    #[case] min_reads: &str,
    #[case] expected: &[(u16, [i64; 2])],
    #[values("true", "false")] allow_unmapped: &str,
) {
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    let records =
        call("duplex", &half_mapped_pairs(half), &["--min-reads", min_reads, &unmapped, RESCUE]);
    let observed: Vec<_> = records
        .iter()
        .map(|r| (r.flags().bits(), [depth(r, SamTag::AD), depth(r, SamTag::BD)]))
        .collect();
    assert_eq!(observed, expected);
    for (record, (_, [a, b])) in records.iter().zip(expected) {
        for (tag, depth) in [(SamTag::AD_BASES, *a), (SamTag::BD_BASES, *b)] {
            let expected = (depth > 0).then(|| vec![i16::try_from(depth).unwrap(); 10]);
            assert_eq!(per_base(record, tag), expected, "{tag:?}");
        }
    }
}

/// Writes `pairs` with the shared header, runs `args` on them with `--rejects` and `--stats`, and
/// returns the consensus reads, the rejected reads and the statistics.
fn call_with_stats(
    pairs: &[String],
    args: &[&str],
    dir: &std::path::Path,
) -> (Vec<RecordBuf>, Vec<RecordBuf>, String) {
    let path = |name: &str| dir.join(name);
    fs::write(path("in.sam"), HEADER.to_string() + &pairs.concat()).unwrap();
    let (input, output, rejects, stats) =
        (path("in.sam"), path("out.bam"), path("rejects.bam"), path("stats.tsv"));
    let files = ["-i", p(&input), "-o", p(&output), "--rejects", p(&rejects), "--stats", p(&stats)];
    let args = [args, &files[..]].concat();
    run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>());
    let stats = fs::read_to_string(&stats).unwrap();
    (read_bam_output(&output).1, read_bam_output(&rejects).1, stats)
}

/// The value of `key` in a `--stats` file, if it has that row.
fn stat(stats: &str, key: &str) -> Option<u64> {
    let text = Box::new(std::io::Cursor::new(stats.to_owned().into_bytes()));
    DelimFileReader::<ConsensusKvMetric>::new(text, b'\t', false)
        .unwrap()
        .map(Result::unwrap)
        .find(|row| row.key == key)
        .map(|row| row.value.parse().unwrap())
}

/// Rescued molecules and their unpaired reads are counted in the statistics, which still add up:
/// every considered read is either used or rejected, and every rejected read is written to
/// `--rejects`.
#[rstest]
fn rescued_molecules_are_counted(
    #[values("simplex", "duplex")] command: &str,
    #[values(None, Some("4"))] threads: Option<&str>,
) {
    let mut pairs: Vec<String> = if command == "duplex" {
        [("A", Ends::Lower), ("A", Ends::Upper), ("B", Ends::Lower)]
            .iter()
            .enumerate()
            .map(|(i, (strand, ends))| pair_in("0", &format!("h{i}"), strand, umi(strand), *ends))
            .collect()
    } else {
        [Ends::Lower, Ends::Upper, Ends::Lower]
            .iter()
            .enumerate()
            .map(|(i, ends)| pair_in("0", &format!("h{i}"), "A", umi("A"), *ends))
            .collect()
    };
    let second = if command == "duplex" { "B" } else { "A" };
    for (mi, ends) in [("1", Ends::Both), ("2", Ends::Lower)] {
        pairs.push(pair_in(mi, &format!("{mi}a"), "A", umi("A"), ends));
        pairs.push(pair_in(mi, &format!("{mi}b"), second, umi(second), ends));
    }
    let min_reads = if command == "duplex" { "2,1,1" } else { "2" };
    let mut args = vec![command, "--min-reads", min_reads, RESCUE];
    args.extend(threads.map(|threads| ["--threads", threads]).into_iter().flatten());
    let dir = TempDir::new().unwrap();
    let (records, rejects, stats) = call_with_stats(&pairs, &args, dir.path());

    assert_eq!(flags(&records), [4, 77, 141, 4]);
    // The one read at the end without enough reads, which is the R2 of a strand A pair.
    assert_eq!(names_and_flags(&rejects), [("h1".to_string(), 153)]);
    assert_eq!(stat(&stats, "raw_reads_rejected_for_insufficient_support"), Some(1));
    assert_eq!(stat(&stats, "half_mapped_molecules_rescued"), Some(2));
    assert_eq!(stat(&stats, "half_mapped_fragments_emitted"), Some(2));
    assert_eq!(stat(&stats, "consensus_reads_emitted"), Some(records.len() as u64));
    assert_eq!(stat(&stats, "raw_reads_considered"), Some(9));
    assert_eq!(stat(&stats, "raw_reads_rejected"), Some(rejects.len() as u64));
    assert_eq!(stat(&stats, "raw_reads_used"), Some(9 - rejects.len() as u64));
}

/// A molecule called at both ends is counted, but gives no unpaired read.
#[rstest]
#[case::simplex("simplex", "1")]
#[case::duplex("duplex", "1,1,0")]
fn a_molecule_rescued_as_a_pair_is_counted(#[case] command: &str, #[case] min_reads: &str) {
    let pairs = half_mapped_pairs(&[("A", Ends::Lower), ("A", Ends::Upper)]);
    let (records, _, stats) = outputs(&pairs, command, &["--min-reads", min_reads, RESCUE]);
    assert_eq!(flags(&records), [77, 141]);
    assert_eq!(stat(&stats, "half_mapped_molecules_rescued"), Some(1));
    assert_eq!(stat(&stats, "half_mapped_fragments_emitted"), Some(0));
}

/// The log summary says how many molecules the flag called, if any.
#[rstest]
#[case::rescued(&[RESCUE], Some("2 (1 as unpaired reads)"))]
#[case::default(&[], None)]
fn the_log_says_how_many_molecules_were_rescued(
    #[case] flag: &[&str],
    #[case] expected: Option<&str>,
    #[values("simplex", "duplex")] command: &str,
) {
    let dir = TempDir::new().unwrap();
    let (input, output) = (dir.path().join("in.sam"), dir.path().join("out.bam"));
    let pairs = [
        pair_in("0", "q0", "A", umi("A"), Ends::Lower),
        pair_in("1", "q1", "A", umi("A"), Ends::Lower),
        pair_in("1", "q2", "A", umi("A"), Ends::Upper),
    ];
    fs::write(&input, HEADER.to_string() + &pairs.concat()).unwrap();
    let min_reads = if command == "duplex" { "1,1,0" } else { "1" };
    let args = [command, "-i", p(&input), "-o", p(&output), "--min-reads", min_reads];
    let logs = run_args_and_capture_logs(&[&args[..], flag].concat().map_os());
    let message = "Half-mapped molecules called from mapped reads alone: ";
    let logged = logs.lines().find_map(|line| line.split_once(message)).map(|(_, counts)| counts);
    assert_eq!(logged, expected);
}

/// Without the flag the statistics have no rescue rows.
#[test]
fn statistics_have_no_rescue_rows_without_the_flag() {
    let pairs = half_mapped_pairs(&[("A", Ends::Lower), ("A", Ends::Upper)]);
    let dir = TempDir::new().unwrap();
    let (records, _, stats) = call_with_stats(&pairs, &["simplex", "--min-reads", "1"], dir.path());
    assert_eq!(records.len(), 2);
    assert_eq!(stat(&stats, "half_mapped_molecules_rescued"), None);
    assert_eq!(stat(&stats, "half_mapped_fragments_emitted"), None);
}

/// The aligned SAM of `consensus` as a single-end and paired aligner would write it: lower-end
/// reads forward at 501 and upper-end reads reverse at 701, pairs as proper pairs.
fn aligned_sam(consensus: &[RecordBuf]) -> String {
    let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:10000\n");
    for record in consensus {
        let name = record.name().unwrap().to_string();
        let bases: Vec<u8> = record.sequence().as_ref().to_vec();
        let lower = bases == b"ACGTACGTAC";
        let (pos, mate_pos) = if lower { (501, 701) } else { (701, 501) };
        let bits = record.flags().bits();
        let flag = match (bits & 0x1 != 0, lower) {
            (false, true) => 0,
            (false, false) => 16,
            (true, _) => (bits & 0xc0) | 0x1 | 0x2 | if lower { 0x20 } else { 0x10 },
        };
        let (mate, tlen) = if bits & 0x1 == 0 {
            ("*\t0".to_string(), 0)
        } else {
            (format!("=\t{mate_pos}"), if lower { 210 } else { -210 })
        };
        writeln!(
            sam,
            "{name}\t{flag}\tchr1\t{pos}\t60\t10M\t{mate}\t{tlen}\tACGTACGTAC\tIIIIIIIIII"
        )
        .unwrap();
    }
    sam
}

/// Consensus output that mixes pairs with rescued unpaired reads goes through `zipper`, `filter`
/// and `sort` once re-aligned, keeping each read's pairing and consensus tags.
#[rstest]
fn rescued_reads_survive_zipper_filter_and_sort(#[values("simplex", "duplex")] command: &str) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let mut pairs = vec![
        pair_in("0", "h1", "A", umi("A"), Ends::Lower),
        pair_in("0", "h2", "B", umi("B"), Ends::Lower),
        pair_in("1", "f1", "A", umi("A"), Ends::Both),
        pair_in("1", "f2", "B", umi("B"), Ends::Both),
        pair_in("2", "u1", "A", umi("A"), Ends::Upper),
    ];
    if command == "simplex" {
        pairs.retain(|sam| !sam.contains("/B"));
    }
    fs::write(file("in.sam"), HEADER.to_string() + &pairs.concat()).unwrap();
    let min_reads = if command == "duplex" { "1,1,0" } else { "1" };
    let consensus = file("consensus.bam");
    let input = file("in.sam");
    let args = [command, "-i", p(&input), "-o", p(&consensus), "--min-reads", min_reads];
    run_args_and_capture_logs(&[&args[..], &[RESCUE]].concat().map_os());
    let consensus_reads = read_bam_output(&consensus).1;
    assert_eq!(flags(&consensus_reads), [4, 77, 141, 4]);

    let reference = crate::helpers::bam_generator::create_test_reference(dir.path());
    let aligned = file("aligned.sam");
    fs::write(&aligned, aligned_sam(&consensus_reads)).unwrap();
    let (zipped, filtered, sorted) = (file("zipped.bam"), file("filtered.bam"), file("sorted.bam"));
    let steps: [&[&str]; 4] = [
        &[
            "zipper",
            "--input",
            p(&aligned),
            "--unmapped",
            p(&consensus),
            "--reference",
            p(&reference),
            "--output",
            p(&zipped),
        ],
        &["filter", "-i", p(&zipped), "-o", p(&filtered), "--ref", p(&reference), "-M", min_reads],
        &["sort", "-i", p(&filtered), "-o", p(&sorted), "--order", "template-coordinate"],
        &["sort", "-i", p(&sorted), "--verify", "--order", "template-coordinate"],
    ];
    for step in steps {
        run_args_and_capture_logs(&step.map_os());
    }

    let fastq = file("consensus.fq");
    run_args_and_capture_logs(&["fastq", "-i", p(&consensus), "-o", p(&fastq)].map_os());
    let fastq = fs::read_to_string(&fastq).unwrap();
    let suffixes: Vec<_> = fastq
        .lines()
        .step_by(4)
        .map(|name| name.rsplit_once('/').map_or("", |(_, suffix)| suffix))
        .collect();
    assert_eq!(suffixes.len(), 4, "{fastq}");
    assert_eq!(suffixes.iter().filter(|s| matches!(**s, "1" | "2")).count(), 2, "{fastq}");

    let mut checked = vec![zipped, filtered, sorted];
    if cfg!(feature = "simulate") {
        let replay = file("replay.bam");
        sam_to_bam(&aligned, &replay);
        let aligner = format!(
            "{} simulate aligner --replay-bam {} {{ref}}",
            env!("CARGO_BIN_EXE_fgumi"),
            replay.display()
        );
        let runall = file("runall.bam");
        let args = [
            "runall",
            "--start-from",
            "align",
            "--stop-after",
            "zipper",
            "--input",
            p(&consensus),
            "--ref",
            p(&reference),
            "--aligner::command",
            &aligner,
            "--output",
            p(&runall),
        ];
        run_args_and_capture_logs(&args.map_os());
        checked.push(runall);
    }
    for path in &checked {
        let mut records = read_bam_output(path).1;
        records.sort_by_key(|r| (r.name().unwrap().to_string(), r.flags().bits()));
        let observed: Vec<_> = records
            .iter()
            .map(|r| {
                let mi = r.data().get(&SamTag::MI.to_noodles_tag()).cloned();
                (r.flags().bits(), r.alignment_start().map(usize::from), mi, depth(r, SamTag::CD))
            })
            .collect();
        let mi = |mi: &str| {
            let mi = if command == "simplex" { format!("{mi}/A") } else { mi.to_string() };
            Some(Value::String(mi.into()))
        };
        let depth = if command == "duplex" { 2 } else { 1 };
        let expected = vec![
            (0, Some(501), mi("0"), depth),
            (99, Some(501), mi("1"), depth),
            (147, Some(701), mi("1"), depth),
            (16, Some(701), mi("2"), 1),
        ];
        assert_eq!(observed, expected, "{}", path.display());
    }
}

/// Writes the SAM file `sam` as the BAM file `bam`.
fn sam_to_bam(sam: &std::path::Path, bam: &std::path::Path) {
    write_bam(sam, &[], bam);
}

/// Writes the header and reads of the SAM file `sam`, then `records`, as the BAM file `bam`.
fn write_bam(sam: &std::path::Path, records: &[RecordBuf], bam: &std::path::Path) {
    use noodles::sam::alignment::io::Write as _;
    let mut reader =
        noodles::sam::io::Reader::new(std::io::BufReader::new(fs::File::open(sam).unwrap()));
    let header = reader.read_header().unwrap();
    let mut writer = noodles::bam::io::Writer::new(fs::File::create(bam).unwrap());
    writer.write_header(&header).unwrap();
    for record in reader.record_bufs(&header) {
        writer.write_alignment_record(&header, &record.unwrap()).unwrap();
    }
    for record in records {
        writer.write_alignment_record(&header, record).unwrap();
    }
    writer.try_finish().unwrap();
}

/// Converts command-line arguments for [`run_args_and_capture_logs`].
trait MapOs {
    fn map_os(&self) -> Vec<&OsStr>;
}

impl MapOs for [&str] {
    fn map_os(&self) -> Vec<&OsStr> {
        self.iter().map(OsStr::new).collect()
    }
}

impl MapOs for Vec<&str> {
    fn map_os(&self) -> Vec<&OsStr> {
        self.as_slice().map_os()
    }
}

/// Every duplex molecule the rescue calls is counted, as a pair or as one unpaired read, and the
/// reads of an end that falls short of `--min-reads` are rejected.
#[rstest]
#[case::one_strand_both_ends(&[("A", Ends::Lower), ("A", Ends::Upper)], "1,1,0", [1, 0, 0])]
#[case::one_strand_uneven_ends(
    &[("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Upper)],
    "3,3,0",
    [1, 1, 1]
)]
#[case::both_strands_uneven_ends(
    &[
        ("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Upper),
        ("B", Ends::Lower), ("B", Ends::Lower), ("B", Ends::Lower), ("B", Ends::Upper),
    ],
    "6,3,3",
    [1, 1, 2]
)]
fn duplex_rescues_are_counted(
    #[case] half: &[(&str, Ends)],
    #[case] min_reads: &str,
    #[case] counts: [u64; 3],
) {
    let [rescued, fragments, rejected] = counts;
    let dir = TempDir::new().unwrap();
    let args = ["duplex", "--min-reads", min_reads, RESCUE];
    let (records, rejects, stats) = call_with_stats(&half_mapped_pairs(half), &args, dir.path());
    assert_eq!(stat(&stats, "half_mapped_molecules_rescued"), Some(rescued));
    assert_eq!(stat(&stats, "half_mapped_fragments_emitted"), Some(fragments));
    assert_eq!(stat(&stats, "consensus_reads_emitted"), Some(records.len() as u64));
    assert_eq!(stat(&stats, "raw_reads_rejected"), Some(rejected));
    assert_eq!(rejects.len() as u64, rejected);
}

/// The header for the one-contig [`create_test_reference`].
///
/// [`create_test_reference`]: crate::helpers::bam_generator::create_test_reference
fn one_contig_header() -> String {
    HEADER.replace("@SQ\tSN:chr2\tLN:1000000\n", "")
}

/// In methylation mode a rescued duplex read has the methylation counts and calls of its end. Every
/// C of the reference (every G on the other strand) is unconverted in both reads.
#[rstest]
#[case::lower_end_of_strand_a("A", Ends::Lower, 'C', "C+m?,0,0,0;")]
#[case::upper_end_of_strand_a("A", Ends::Upper, 'G', "G-m?,0,0,0;")]
#[case::lower_end_of_strand_b("B", Ends::Lower, 'G', "G-m?,0,0;")]
#[case::upper_end_of_strand_b("B", Ends::Upper, 'C', "C+m?,0,0;")]
fn rescued_duplex_reads_carry_methylation_counts(
    #[case] strand: &str,
    #[case] end: Ends,
    #[case] cytosine: char,
    #[case] calls: &str,
) {
    let dir = TempDir::new().unwrap();
    let reference = crate::helpers::bam_generator::create_test_reference(dir.path());
    let pairs = half_mapped_pairs(&[(strand, end); 2]);
    let (input, output) = (dir.path().join("in.sam"), dir.path().join("out.bam"));
    fs::write(&input, one_contig_header() + &pairs.concat()).unwrap();
    let args = ["duplex", "-i", p(&input), "-o", p(&output), "--min-reads", "1,1,0", RESCUE];
    let args = [&args[..], &["--methylation-mode", "em-seq", "--ref", p(&reference)]].concat();
    run_args_and_capture_logs(&args.map_os());
    let records = read_bam_output(&output).1;
    assert_eq!(flags(&records), [4]);
    let sequence = if end == Ends::Lower { LOWER } else { UPPER };
    assert_eq!(bases(&records), [sequence]);
    let counts = sequence.chars().map(|base| if base == cytosine { 2 } else { 0 }).collect();
    assert_eq!(per_base(&records[0], SamTag::CU), Some(counts));
    assert_eq!(per_base(&records[0], SamTag::CT), Some(vec![0; 10]));
    let mm = records[0].data().get(&SamTag::MM.to_noodles_tag());
    assert_eq!(mm, Some(&Value::String(calls.into())));
}

/// `zipper`, `filter` and `clip` treat a duplex read called from one end like the same read of a
/// pair: a duplex read holds the sequence of the molecule, so nothing depends on whether it is an
/// R1 or an R2, which an unpaired read does not say.
///
/// Strand A reads show `ACGTATGTAT` where the reference has `ACGTACGTAC`, and strand B reads
/// `ACGTACATAC`.
#[rstest]
#[case::strand_a_r1(&[("A", Ends::Lower); 2], "1,1,0")]
#[case::strand_a_r2(&[("A", Ends::Upper); 2], "1,1,0")]
#[case::strand_b_r1(&[("B", Ends::Upper); 2], "1,1,0")]
#[case::strand_b_r2(&[("B", Ends::Lower); 2], "1,1,0")]
#[case::both_strands_r1(&[("A", Ends::Lower), ("B", Ends::Lower)], "1,1,1")]
#[case::both_strands_r2(&[("A", Ends::Upper), ("B", Ends::Upper)], "1,1,1")]
fn methylation_of_rescued_duplex_reads_survives_filter_and_clip(
    #[case] templates: &[(&str, Ends)],
    #[case] min_reads: &str,
) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let reference = crate::helpers::bam_generator::create_test_reference(dir.path());
    let pairs: Vec<String> = half_mapped_pairs(templates)
        .iter()
        .zip(templates)
        .map(|(sam, (strand, _))| {
            sam.replace(LOWER, if *strand == "A" { "ACGTATGTAT" } else { "ACGTACATAC" })
        })
        .collect();
    fs::write(file("in.sam"), one_contig_header() + &pairs.concat()).unwrap();
    let is_lower = templates[0].1 == Ends::Lower;
    let is_r1 = is_lower == templates.iter().any(|(strand, _)| *strand == "A");
    let methylation = ["--methylation-mode", "em-seq", "--ref", p(&reference)];

    let results = [(None, if is_r1 { 73 } else { 137 }), (Some(RESCUE), 0)].map(|(flag, bits)| {
        let run = |args: &[&str]| run_args_and_capture_logs(&args.map_os());
        let [input, consensus, aligned] = ["in.sam", "cons.bam", "aligned.sam"].map(file);
        let [zipped, filtered, clipped] = ["zipped.bam", "filtered.bam", "clipped.bam"].map(file);
        let args = ["duplex", "-i", p(&input), "-o", p(&consensus), "--min-reads", min_reads];
        run(&[&args[..], &methylation, flag.as_slice()].concat());
        let consensus_reads = read_bam_output(&consensus).1;
        // Only the end with mapped reads aligns. `zipper` writes the other read, if any, unmapped.
        let index = usize::from(flag.is_none() && !is_r1);
        let read = &bases(&consensus_reads)[index];
        let (bits, pos, read) = if is_lower {
            (bits, 501, read.clone())
        } else {
            (bits | 0x10, 701, reverse_complement(read))
        };
        let name = consensus_reads[index].name().unwrap();
        fs::write(
            &aligned,
            format!(
                "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:10000\n\
                 {name}\t{bits}\tchr1\t{pos}\t60\t10M\t*\t0\t0\t{read}\tIIIIIIIIII\n"
            ),
        )
        .unwrap();
        run(&[
            "zipper",
            "--input",
            p(&aligned),
            "--unmapped",
            p(&consensus),
            "--reference",
            p(&reference),
            "--output",
            p(&zipped),
            "--tags-to-reverse",
            "Consensus",
            "--tags-to-revcomp",
            "Consensus",
        ]);
        let args = ["filter", "-i", p(&zipped), "-o", p(&filtered), "-M", min_reads];
        let options = ["--min-methylation-depth", "1", "--filter-by-template", "false"];
        run(&[&args[..], &options, &methylation].concat());
        let args = ["clip", "-i", p(&zipped), "-o", p(&clipped), "-r", p(&reference)];
        run(&[&args[..], &["--clip-overlapping-reads"]].concat());
        [filtered, clipped].map(|path| {
            let mut reads = read_bam_output(&path).1;
            reads.retain(|read| !read.flags().is_unmapped());
            let [read] = &reads[..] else { panic!("{} reads", reads.len()) };
            let nm = depth(read, SamTag::NM);
            let md = read.data().get(&SamTag::MD.to_noodles_tag()).cloned();
            let counts = [SamTag::CU, SamTag::CT].map(|tag| per_base(read, tag));
            (bases(&reads), read.quality_scores().as_ref().to_vec(), nm, md, counts)
        })
    });

    let [default, rescued] = results;
    for (default, rescued) in default.into_iter().zip(rescued) {
        assert_eq!(rescued, default);
        assert_eq!((&rescued.0[..], rescued.2), (&[LOWER.to_string()][..], 0));
    }
}

/// Turning `--metrics` on, with or without `--rejects`, does not change what the flag calls.
#[rstest]
fn rescue_does_not_depend_on_metrics(
    #[values("simplex", "duplex")] command: &str,
    #[values(true, false)] rejects: bool,
) {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (input, metrics, rejected) = (file("in.sam"), file("qc"), file("rejects.bam"));
    let pairs = half_mapped_pairs(&[("A", Ends::Lower), ("A", Ends::Upper), ("A", Ends::Lower)]);
    fs::write(&input, HEADER.to_string() + &pairs.concat()).unwrap();
    let min_reads = if command == "duplex" { "2,2,0" } else { "2" };
    let [with, without] = [true, false].map(|has_metrics| {
        let output = file("out.bam");
        let mut args = vec![command, "-i", p(&input), "-o", p(&output), "--min-reads", min_reads];
        args.push(RESCUE);
        if has_metrics {
            args.extend(["--metrics", p(&metrics)]);
        }
        if rejects {
            args.extend(["--rejects", p(&rejected)]);
        }
        run_args_and_capture_logs(&args.map_os());
        let rejected = rejects.then(|| names_and_flags(&read_bam_output(&rejected).1));
        (read_bam_output(&output).1, rejected)
    });
    assert_eq!(with, without);
    assert_eq!(flags(&with.0), [4]);
    assert_eq!(with.1, rejects.then(|| vec![("q1".to_string(), 153)]));
}

/// A rescued duplex read counts each base of both strands that differs from the duplex consensus.
///
/// All three strand B reads do at the third base, but not with the same base. The counts of the two
/// single-strand consensus reads alone would give two errors.
#[test]
fn errors_of_a_rescued_read_count_both_strands() {
    let templates = ["A", "A", "A", "B", "B", "B"].map(|strand| (strand, Ends::Lower));
    let mut pairs = half_mapped_pairs(&templates);
    for (pair, bases) in pairs[3..].iter_mut().zip(["ACCTACGTAC", "ACTTACGTAC", "ACTTACGTAC"]) {
        *pair = pair.replace(LOWER, bases).replace("IIIIIIIIII", "++++++++++");
    }
    let default = call("duplex", &pairs, &["--min-reads", "6,3,3"]);
    let rescued = call("duplex", &pairs, &["--min-reads", "6,3,3", RESCUE]);
    assert_eq!(flags(&rescued), [4]);
    assert_eq!(rescued[0].data(), default[0].data());
    let rate = rescued[0].data().get(&SamTag::CE.to_noodles_tag());
    assert!(
        matches!(rate, Some(Value::Float(rate)) if (rate - 3.0 / 60.0).abs() < 1e-6),
        "{rate:?}"
    );
}

/// Rescued reads keep the cell barcode.
#[rstest]
fn rescued_reads_keep_the_cell_barcode(
    #[values("simplex", "duplex")] command: &str,
    #[values("A", "B")] strand: &str,
    #[values(Ends::Lower, Ends::Upper)] end: Ends,
) {
    let pairs: Vec<String> = half_mapped_pairs(&[(strand, end); 2])
        .iter()
        .map(|sam| sam.replace("\tRG:Z:A", "\tRG:Z:A\tCB:Z:ACGT"))
        .collect();
    let min_reads = if command == "duplex" { "1,1,0" } else { "1" };
    let records = call(command, &pairs, &["--min-reads", min_reads, RESCUE]);
    let [record] = &records[..] else { panic!("{} records", records.len()) };
    let barcode = record.data().get(&SamTag::CB.to_noodles_tag());
    assert_eq!(barcode, Some(&Value::String("ACGT".into())));
}

/// `simplex` refuses the flag with `--methylation-mode`, as `filter` and `clip` could not tell which
/// strand an unpaired simplex read comes from.
#[rstest]
#[case::standalone(&["simplex", "--min-reads", "1", RESCUE], "--rescue-half-mapped")]
#[case::runall(
    &["runall", "--start-from", "consensus", "--stop-after", "consensus", "--consensus", "simplex",
      "--simplex::min-reads", "1", "--simplex::rescue-half-mapped"],
    "--simplex::rescue-half-mapped"
)]
fn simplex_rescue_is_refused_in_methylation_mode(#[case] args: &[&str], #[case] flag: &str) {
    let dir = TempDir::new().unwrap();
    let reference = crate::helpers::bam_generator::create_test_reference(dir.path());
    let (input, output) = (dir.path().join("in.sam"), dir.path().join("out.bam"));
    let pairs = half_mapped_pairs(&[("A", Ends::Lower)]);
    fs::write(&input, one_contig_header() + &pairs.concat()).unwrap();
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(args)
        .args(["--methylation-mode", "em-seq", "--ref", p(&reference)])
        .args(["-i", p(&input), "-o", p(&output)])
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success());
    let message = format!("{flag} cannot be used with --methylation-mode");
    assert!(stderr.contains(&message), "{stderr}");
    assert!(!output.exists());
}

/// `runall` warns that the flag makes it align pairs and unpaired reads together, if it goes on to
/// align the consensus reads. The warning says how to align them with `fgumi realign` instead, which
/// needs the window that `--realign` makes group record: a run that groups has to be told to, and
/// the input of one that does not must already have it.
///
/// `advice` is the part of the warning that depends on the run.
#[rstest]
#[case::from_group(
    "group", &["--realign"], Some("Replace --realign and its options with --group::realign-window")
)]
#[case::from_sort(
    "sort", &["--realign"], Some("Replace --realign and its options with --group::realign-window")
)]
#[case::from_consensus(
    "consensus",
    &["--realign"],
    Some("this needs an input grouped with `fgumi group --realign-window`")
)]
#[case::no_realign("group", &[], None)]
#[case::as_advised("group", &["--group::realign-window"], None)]
fn runall_warns_when_it_aligns_rescued_reads(
    #[case] start: &str,
    #[case] realign: &[&str],
    #[case] advice: Option<&str>,
    #[values("simplex", "duplex")] command: &str,
    #[values(true, false)] rescue: bool,
) {
    let [min_reads, flag] =
        ["min-reads", "rescue-half-mapped"].map(|o| format!("--{command}::{o}"));
    let strategy = if command == "duplex" { "paired" } else { "adjacency" };
    let mut args = vec!["runall", "--explain", "--start-from", start, "--stop-after", "consensus"];
    args.extend(["--consensus", command, &min_reads, "1", "-i", "in.bam", "-o", "out.bam"]);
    if start != "consensus" {
        args.extend(["--group::strategy", strategy]);
    }
    args.extend(realign);
    if realign == ["--realign"] {
        args.extend(["--aligner::preset", "bwa-mem3", "--ref", "ref.fa"]);
    }
    args.extend(rescue.then_some(flag.as_str()));
    let logs = run_args_and_capture_logs(&args.map_os());
    let warning = format!("{flag} writes both pairs and unpaired consensus reads");
    let expected = advice.filter(|_| rescue);
    assert_eq!(logs.contains(&warning), expected.is_some(), "{logs}");
    for text in ["Replace --realign", "this needs an input"] {
        assert_eq!(logs.contains(text), expected.is_some_and(|e| e.starts_with(text)), "{logs}");
    }
    assert!(logs.contains(expected.unwrap_or_default()), "{logs}");
}

/// A simplex molecule with too few mapped reads is rejected without its unmapped ones, which are
/// not counted.
#[rstest]
#[case::more_than_its_mapped_reads("3")]
#[case::more_than_all_its_reads("5")]
fn a_small_simplex_molecule_is_rejected_without_its_unmapped_reads(#[case] min_reads: &str) {
    let pairs = half_mapped_pairs(&[("A", Ends::Lower); 2]);
    let (records, rejects, stats) = outputs(&pairs, "simplex", &["--min-reads", min_reads, RESCUE]);
    assert_eq!(records, []);
    let expected = ["q0", "q1"].map(|name| (name.to_string(), 73));
    assert_eq!(names_and_flags(&rejects), expected);
    assert_eq!(stat(&stats, "raw_reads_considered"), Some(2));
}

/// An unpaired read in molecule 0, mapped at the lower end or unmapped.
fn unpaired_read(mapped: bool) -> String {
    let place = if mapped { "0\tchr1\t501\t60\t10M" } else { "4\t*\t0\t0\t*" };
    format!("f\t{place}\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC\tMI:Z:0/A\n")
}

/// `simplex` calls unpaired reads, so a molecule that holds one is not made only of half-mapped
/// pairs, and the flag leaves it as it is by default: its output, rejects and statistics.
#[rstest]
#[case::mapped_r1_only(true, Ends::Lower)]
#[case::mapped_r2_only(true, Ends::Upper)]
#[case::unmapped_r1_only(false, Ends::Lower)]
#[case::unmapped_r2_only(false, Ends::Upper)]
fn simplex_does_not_rescue_a_molecule_with_an_unpaired_read(
    #[case] mapped: bool,
    #[case] end: Ends,
    #[values("1", "2", "4")] min_reads: &str,
) {
    let mut reads = vec![unpaired_read(mapped)];
    reads.extend(half_mapped_pairs(&[("A", end); 2]));
    let args = ["--min-reads", min_reads, "--allow-unmapped=true"];
    let default = outputs(&reads, "simplex", &args);
    let expected: &[u16] = match min_reads {
        "1" => &[4, 77, 141],
        "2" => &[77, 141],
        _ => &[],
    };
    assert_eq!(flags(&default.0), expected);
    let rescued = outputs(&reads, "simplex", &[&args[..], &[RESCUE]].concat());
    assert_eq!(rescued, default);
}

/// `duplex` rejects unpaired reads and calls the molecule without them, so there they make no
/// difference to what the flag does.
#[rstest]
#[case::mapped(true)]
#[case::unmapped(false)]
fn duplex_rescues_a_molecule_with_an_unpaired_read(
    #[case] mapped: bool,
    #[values(Ends::Lower, Ends::Upper)] end: Ends,
    #[values("A", "B")] strand: &str,
) {
    let pairs = half_mapped_pairs(&[(strand, end); 2]);
    let args = ["--min-reads", "1,1,0", "--allow-unmapped=true", RESCUE];
    let (expected, _, _) = outputs(&pairs, "duplex", &args);
    assert_eq!(flags(&expected), [4]);
    let reads = [&[unpaired_read(mapped)][..], &pairs].concat();
    let (records, rejects, stats) = outputs(&reads, "duplex", &args);
    assert_eq!(records, expected);
    assert_eq!(names_and_flags(&rejects), [("f".to_string(), if mapped { 0 } else { 4 })]);
    assert_eq!(stat(&stats, "raw_reads_considered"), Some(3));
    assert_eq!(stat(&stats, "raw_reads_rejected_for_non_paired_reads"), Some(1));
    assert_eq!(stat(&stats, "raw_reads_used"), Some(2));
}

/// The simplex output for a molecule that has an unpaired read beside half-mapped pairs can be
/// split into pairs and unpaired reads, aligned, zipped and filtered with the flag too.
#[rstest]
fn zipper_and_filter_accept_a_molecule_with_an_unpaired_read(
    #[values(true, false)] mapped: bool,
    #[values(Ends::Lower, Ends::Upper)] end: Ends,
) {
    let mut reads = vec![unpaired_read(mapped)];
    reads.extend(half_mapped_pairs(&[("A", end); 2]));
    let records = call("simplex", &reads, &["--min-reads", "1", "--allow-unmapped=true", RESCUE]);
    let dir = TempDir::new().unwrap();
    let reference = crate::helpers::bam_generator::create_test_reference(dir.path());
    for paired in [true, false] {
        let file = |name: &str| dir.path().join(name);
        let (aligned, sam, unmapped) = (file("aligned.sam"), file("un.sam"), file("un.bam"));
        let (zipped, filtered) = (file("zipped.bam"), file("filtered.bam"));
        let part: Vec<RecordBuf> =
            records.iter().filter(|r| r.flags().is_segmented() == paired).cloned().collect();
        fs::write(&sam, one_contig_header()).unwrap();
        write_bam(&sam, &part, &unmapped);
        fs::write(&aligned, aligned_sam(&part)).unwrap();
        run_args_and_capture_logs(
            &[
                "zipper",
                "--input",
                p(&aligned),
                "--unmapped",
                p(&unmapped),
                "--reference",
                p(&reference),
                "--output",
                p(&zipped),
            ]
            .map_os(),
        );
        let args = ["filter", "-i", p(&zipped), "-o", p(&filtered), "--ref", p(&reference)];
        run_args_and_capture_logs(&[&args[..], &["-M", "1"]].concat().map_os());
        let reads: Vec<_> = read_bam_output(&filtered).1;
        let depths: Vec<_> = reads.iter().map(|read| depth(read, SamTag::CD)).collect();
        // `aligned_sam` places both reads of a pair by their bases.
        let (expected, depth) = match (paired, end) {
            (false, _) => (&[0][..], 1),
            (true, Ends::Upper) => (&[115, 179][..], 2),
            (true, _) => (&[99, 147][..], 2),
        };
        assert_eq!(flags(&reads), expected);
        assert_eq!(depths, vec![depth; expected.len()]);
        for read in &reads {
            assert_eq!(read.name(), part[0].name());
            let mi = read.data().get(&SamTag::MI.to_noodles_tag());
            assert_eq!(mi, Some(&Value::from("0/A")));
        }
    }
}

/// The output, rejects and statistics of `command` on `pairs`.
fn outputs(
    pairs: &[String],
    command: &str,
    args: &[&str],
) -> (Vec<RecordBuf>, Vec<RecordBuf>, String) {
    call_with_stats(pairs, &[&[command], args].concat(), TempDir::new().unwrap().path())
}

/// Turning the flag off is the default, in the output, rejects and statistics.
#[rstest]
#[case::simplex("simplex", "2", &[("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Upper)])]
#[case::duplex("duplex", "1,1,0", &[("A", Ends::Lower), ("B", Ends::Lower), ("B", Ends::Upper)])]
fn rescue_is_off_by_default(
    #[case] command: &str,
    #[case] min_reads: &str,
    #[case] templates: &[(&str, Ends)],
    #[values("1", "4")] threads: &str,
) {
    let pairs = half_mapped_pairs(templates);
    let args = ["--min-reads", min_reads, "--threads", threads];
    let default = outputs(&pairs, command, &args);
    assert_eq!(flags(&default.0), [77, 141]);
    let off = outputs(&pairs, command, &[&args[..], &["--rescue-half-mapped=false"]].concat());
    assert_eq!(off, default);
}

/// With the flag, no unmapped read is used at any end, however many there are: the bases are those
/// of the mapped reads, and only these count in the depths.
///
/// `expected` is the flags, bases and depths of each read, as in
/// [`a_molecule_of_half_mapped_pairs_is_called_as_a_pair`]. R1 is the end that the mapped reads give
/// by default: the lower one, except in a molecule of strand B alone.
#[rstest]
#[case::r1_mapped("simplex", "2", &[("A", Ends::Lower); 2], &[(4, LOWER, [2, 0])])]
#[case::r2_mapped("simplex", "2", &[("A", Ends::Upper); 2], &[(4, UPPER, [2, 0])])]
#[case::opposite_ends(
    "simplex", "1", &[("A", Ends::Lower), ("A", Ends::Upper)],
    &[(77, LOWER, [1, 0]), (141, UPPER, [1, 0])]
)]
#[case::opposite_ends_unmapped_majority(
    "simplex", "1", &[("A", Ends::Lower), ("A", Ends::Upper), ("A", Ends::Lower)],
    &[(77, LOWER, [2, 0]), (141, UPPER, [1, 0])]
)]
#[case::one_end_short(
    "simplex", "2", &[("A", Ends::Upper), ("A", Ends::Lower), ("A", Ends::Upper)],
    &[(4, UPPER, [2, 0])]
)]
#[case::strand_a_r1_mapped("duplex", "1,1,0", &[("A", Ends::Lower); 2], &[(4, LOWER, [2, 0])])]
#[case::strand_a_r2_mapped("duplex", "1,1,0", &[("A", Ends::Upper); 2], &[(4, UPPER, [2, 0])])]
#[case::strand_b_r1_mapped("duplex", "1,1,0", &[("B", Ends::Upper); 2], &[(4, UPPER, [2, 0])])]
#[case::strand_b_r2_mapped("duplex", "1,1,0", &[("B", Ends::Lower); 2], &[(4, LOWER, [2, 0])])]
#[case::strand_a_opposite_ends(
    "duplex", "1,1,0", &[("A", Ends::Lower), ("A", Ends::Upper)],
    &[(77, LOWER, [1, 0]), (141, UPPER, [1, 0])]
)]
#[case::strand_b_opposite_ends(
    "duplex", "1,1,0", &[("B", Ends::Lower), ("B", Ends::Upper)],
    &[(77, UPPER, [1, 0]), (141, LOWER, [1, 0])]
)]
#[case::strand_b_opposite_ends_one_short(
    "duplex", "2,2,0", &[("B", Ends::Lower), ("B", Ends::Upper), ("B", Ends::Lower)],
    &[(4, LOWER, [2, 0])]
)]
#[case::both_strands(
    "duplex", "3,2,1", &[("A", Ends::Upper), ("B", Ends::Upper), ("B", Ends::Upper)],
    &[(4, UPPER, [1, 2])]
)]
#[case::strands_at_opposite_ends(
    "duplex", "1,1,0", &[("A", Ends::Lower), ("A", Ends::Lower), ("B", Ends::Upper)],
    &[(77, LOWER, [2, 0]), (141, UPPER, [1, 0])]
)]
fn rescued_ends_are_built_from_mapped_reads_alone(
    #[case] command: &str,
    #[case] min_reads: &str,
    #[case] templates: &[(&str, Ends)],
    #[case] expected: &[(u16, &str, [i64; 2])],
    #[values("true", "false")] allow_unmapped: &str,
) {
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    let args = ["--min-reads", min_reads, &unmapped, RESCUE];
    let pairs = half_mapped_pairs(templates);

    let records = call(command, &pairs, &args);

    let reads: Vec<_> =
        flags(&records).into_iter().zip(bases_and_depths(command, &records)).collect();
    let expected: Vec<_> = expected
        .iter()
        .map(|(flag, bases, depths)| (*flag, ((*bases).to_string(), *depths)))
        .collect();
    assert_eq!(reads, expected);
    // As in any duplex read, the UMI of the strand that gives R1 comes first.
    let rx = umi(if templates.iter().any(|(strand, _)| *strand == "A") { "A" } else { "B" });
    for record in &records {
        assert_rx_tag(record, rx);
    }

    // No field or tag of the consensus depends on the unmapped reads, their UMIs included.
    let other_unmapped = |line: &str| {
        let line = if line.contains("\t0\t*\t") {
            line.replace(UNMAPPED_BASES, "CATCATCATC")
                .replace("IIIIIIIIII", "5555555555")
                .replace("AAAA-CCCC", "GGGG-GGGG")
                .replace("CCCC-AAAA", "GGGG-GGGG")
        } else {
            line.to_string()
        };
        line + "\n"
    };
    let changed: Vec<String> =
        pairs.iter().map(|sam| sam.lines().map(other_unmapped).collect()).collect();
    assert_ne!(changed, pairs);
    assert_eq!(call(command, &changed, &args), records);
}

/// The use the flag is meant for: several pairs of a molecule whose mates fall in inserted sequence
/// that the reference does not have. By default the consensus is a pair, and its second read is the
/// inserted sequence. With the flag only the aligned end is written, with the same bases,
/// qualities, depths and errors as in the pair.
#[rstest]
#[case::simplex("simplex", "3", &["A", "A", "A"])]
#[case::duplex("duplex", "4,3,1", &["A", "A", "A", "B"])]
fn mates_in_inserted_sequence_are_kept_by_default_and_dropped_by_rescue(
    #[case] command: &str,
    #[case] min_reads: &str,
    #[case] strands: &[&str],
) {
    const INSERTED: &str = "TTGACCATGA";
    let pairs: Vec<String> = strands
        .iter()
        .enumerate()
        .map(|(i, strand)| {
            // One read at the aligned end disagrees, so that there are errors to compare.
            let sam = half_mapped(&format!("q{i}"), strand, Ends::Lower);
            let sam = sam.replace(UNMAPPED_BASES, INSERTED);
            if i == 0 { sam.replace(LOWER, "ACGTTCGTAC") } else { sam }
        })
        .collect();
    let default = call(command, &pairs, &["--min-reads", min_reads]);
    assert_eq!(flags(&default), [77, 141]);
    assert_eq!(bases(&default), [LOWER, INSERTED]);

    let rescued = call(command, &pairs, &["--min-reads", min_reads, RESCUE]);

    assert_eq!(flags(&rescued), [4]);
    assert_eq!(bases(&rescued), [LOWER]);
    assert_eq!(rescued[0].name(), default[0].name());
    assert_eq!(rescued[0].quality_scores(), default[0].quality_scores());
    assert_eq!(rescued[0].data(), default[0].data());
}

/// Every mapped read of a duplex molecule called with the flag is either used or rejected, and the
/// statistics give the true reason: too few reads, reads of one strand alone where `--min-reads`
/// asks for both, or an alignment that the other reads do not share.
///
/// `rejected` names the rejected reads in order, and `reasons` has the counts for insufficient
/// support, a single strand and a minority alignment.
#[rstest]
#[case::too_few("2,1,0", &[("A", Ends::Lower)], &[], &["q0"], [1, 0, 0])]
#[case::one_strand("1,1,1", &[("A", Ends::Lower); 3], &[], &["q0", "q1", "q2"], [0, 3, 0])]
#[case::one_strand_b("1,1,1", &[("B", Ends::Lower); 2], &[], &["q0", "q1"], [0, 2, 0])]
#[case::too_few_of_one_strand("4,3,1", &[("A", Ends::Lower); 3], &[], &["q0", "q1", "q2"], [3, 0, 0])]
#[case::one_strand_at_each_end(
    "1,1,1", &[("A", Ends::Lower), ("B", Ends::Upper)], &[], &["q0", "q1"], [0, 2, 0]
)]
#[case::each_end_for_its_own_reason(
    "2,2,1", &[("A", Ends::Upper), ("A", Ends::Lower), ("A", Ends::Lower)], &[],
    &["q0", "q1", "q2"], [1, 2, 0]
)]
#[case::other_strand_too_few(
    "4,2,2", &[("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Lower), ("B", Ends::Lower)], &[],
    &["q0", "q1", "q2", "q3"], [4, 0, 0]
)]
#[case::one_end_called(
    "2,1,1", &[("A", Ends::Upper), ("A", Ends::Lower), ("B", Ends::Lower), ("A", Ends::Upper)],
    &[], &["q0", "q3"], [0, 2, 0]
)]
#[case::minority_alignment_and_one_strand(
    "1,1,1", &[("A", Ends::Lower), ("A", Ends::Lower), ("B", Ends::Lower)], &[2],
    &["q2", "q0", "q1"], [0, 2, 1]
)]
fn rescue_rejects_reads_for_the_true_reason(
    #[case] min_reads: &str,
    #[case] templates: &[(&str, Ends)],
    #[case] with_indel: &[usize],
    #[case] rejected: &[&str],
    #[case] reasons: [u64; 3],
    #[values("1", "4")] threads: &str,
) {
    let mut pairs = half_mapped_pairs(templates);
    for &i in with_indel {
        pairs[i] = pairs[i].replace("10M", "5M1D5M");
    }
    let args = ["--min-reads", min_reads, "--threads", threads, RESCUE];
    let (records, rejects, stats) = outputs(&pairs, "duplex", &args);

    let names: Vec<_> = rejects.iter().map(|read| read.name().unwrap().to_string()).collect();
    assert_eq!(names, rejected);
    let observed = ["insufficient_support", "single_strand_only", "minority_alignment"]
        .map(|reason| stat(&stats, &format!("raw_reads_rejected_for_{reason}")).unwrap());
    assert_eq!(observed, reasons);
    // A molecule with enough reads of which neither end is called in the end is not a rescued one.
    let rescued = stat(&stats, "half_mapped_molecules_rescued").unwrap_or(0);
    assert_eq!(rescued, u64::from(!records.is_empty()));
    let used: i64 = records.iter().map(|r| depth(r, SamTag::AD) + depth(r, SamTag::BD)).sum();
    let used = u64::try_from(used).unwrap();
    assert_eq!(stat(&stats, "raw_reads_considered"), Some(templates.len() as u64));
    assert_eq!(stat(&stats, "raw_reads_rejected"), Some(rejected.len() as u64));
    assert_eq!(stat(&stats, "raw_reads_used"), Some(used));
    assert_eq!(used + rejected.len() as u64, templates.len() as u64);
}

/// Where neither end of a duplex molecule has enough mapped reads for `--min-reads`, its reads are
/// rejected for that before anything else is checked, as by default: a read without base qualities
/// does not fail the run, and strands that disagree are not counted as a collision.
///
/// `edit` is a replacement to make in the reads, `rejected` has the flags of the rejected reads, and
/// `reasons` has the counts for insufficient support and a single strand.
#[rstest]
#[case::no_qualities("6,3,3", &[("A", Ends::Lower)], ("IIIIIIIIII", "*"), &[73], [1, 0])]
#[case::no_qualities_one_strand("1,1,1", &[("A", Ends::Lower)], ("IIIIIIIIII", "*"), &[73], [0, 1])]
#[case::no_qualities_one_strand_upper("1,1,1", &[("B", Ends::Upper)], ("IIIIIIIIII", "*"), &[89], [0, 1])]
#[case::collision("6,3,3", &[("A", Ends::Lower), ("B", Ends::Lower)], ("\t137\t", "\t153\t"), &[73, 153], [2, 0])]
#[case::no_usable_base("6,3,3", &[("A", Ends::Lower)], ("IIIIIIIIII", "##########"), &[73], [1, 0])]
#[case::minority_alignment(
    "6,3,3", &[("A", Ends::Lower), ("A", Ends::Lower), ("B", Ends::Lower)],
    ("\t137\tchr1\t501\t60\t10M", "\t137\tchr1\t501\t60\t5M1D5M"), &[73, 73, 137], [3, 0]
)]
fn a_molecule_too_small_at_both_ends_is_rejected_for_that(
    #[case] min_reads: &str,
    #[case] templates: &[(&str, Ends)],
    #[case] edit: (&str, &str),
    #[case] rejected: &[u16],
    #[case] reasons: [u64; 2],
) {
    let pairs: Vec<String> =
        half_mapped_pairs(templates).iter().map(|sam| sam.replace(edit.0, edit.1)).collect();
    assert_ne!(pairs, half_mapped_pairs(templates));
    let (records, rejects, stats) = outputs(&pairs, "duplex", &["--min-reads", min_reads, RESCUE]);
    assert_eq!(records, []);
    let rejected = rejected.iter().enumerate().map(|(i, flag)| (format!("q{i}"), *flag));
    assert_eq!(names_and_flags(&rejects), rejected.collect::<Vec<_>>());
    let observed = ["insufficient_support", "single_strand_only"]
        .map(|reason| stat(&stats, &format!("raw_reads_rejected_for_{reason}")).unwrap());
    assert_eq!(observed, reasons);
    assert_eq!(stat(&stats, "raw_reads_rejected"), Some(templates.len() as u64));
    assert_eq!(stat(&stats, "raw_reads_used"), Some(0));
}

/// Mapped reads that would be enough for `--min-reads` but disagree on the strand of their end are
/// rejected as a collision of two molecules, as by default.
#[test]
fn a_rescued_molecule_whose_strands_disagree_is_a_collision() {
    let pairs: Vec<String> = half_mapped_pairs(&[("A", Ends::Lower), ("B", Ends::Lower)])
        .iter()
        .map(|sam| sam.replace("\t137\t", "\t153\t"))
        .collect();
    let (records, rejects, stats) = outputs(&pairs, "duplex", &["--min-reads", "2,1,1", RESCUE]);
    assert_eq!(records, []);
    let expected = [("q0", 73), ("q1", 153)].map(|(name, flag)| (name.to_string(), flag));
    assert_eq!(names_and_flags(&rejects), expected);
    assert_eq!(stat(&stats, "raw_reads_rejected_for_potential_umi_collision"), Some(2));
    assert_eq!(stat(&stats, "raw_reads_rejected"), Some(2));
}

/// Unmapped reads have no say in which end is R1 with the flag. Where the only /A reads are a fully
/// unmapped pair, the molecule is called as one of /B alone, whose R1 is the end of the /B R1s. By
/// default it is called as one of both strands.
#[rstest]
#[case::default(&[], [LOWER, UNMAPPED_BASES], "AAAA-CCCC")]
#[case::rescue(&[RESCUE], [UPPER, LOWER], "CCCC-AAAA")]
fn r1_of_a_molecule_whose_strand_a_is_unmapped(
    #[case] rescue: &[&str],
    #[case] expected: [&str; 2],
    #[case] rx: &str,
) {
    let mut pairs =
        half_mapped_pairs(&[("B", Ends::Lower), ("B", Ends::Lower), ("B", Ends::Upper)]);
    pairs.push(unmapped_pair("u0", "A"));
    let args = [&["--min-reads", "1,1,0", "--allow-unmapped=true"], rescue].concat();
    let records = call("duplex", &pairs, &args);
    assert_eq!(flags(&records), [77, 141]);
    assert_eq!(bases(&records), expected);
    for record in &records {
        assert_rx_tag(record, rx);
    }
}

/// `single_strand_only` counts reads of molecules called with the flag alone. Any other molecule that
/// has one strand left at an end, where `--min-reads` asks for both, is rejected for insufficient
/// support, whether the flag is given or not.
#[rstest]
fn a_molecule_of_mapped_pairs_is_not_rejected_for_a_single_strand(
    #[values(&[], &[RESCUE])] rescue: &[&str],
) {
    let pairs = [("A", "10M"), ("A", "10M"), ("B", "5M1D5M")];
    let pairs: Vec<String> = pairs
        .iter()
        .enumerate()
        .map(|(i, (strand, lower))| pair_with_cigars(&format!("q{i}"), strand, [lower, "10M"]))
        .collect();
    let args = [&["--min-reads", "1,1,1"], rescue].concat();
    let (records, _, stats) = outputs(&pairs, "duplex", &args);
    assert_eq!(records, []);
    let observed = ["insufficient_support", "single_strand_only", "minority_alignment"]
        .map(|reason| stat(&stats, &format!("raw_reads_rejected_for_{reason}")).unwrap());
    assert_eq!(observed, [5, 0, 1]);
}

/// A mapped paired read of molecule 0 with the given flags.
fn stray_read(flags: u16, strand: &str) -> String {
    let umi = umi(strand);
    format!(
        "stray\t{flags}\tchr1\t501\t60\t10M\t=\t501\t0\tACGTACGTAC\tIIIIIIIIII\
         \tRG:Z:A\tRX:Z:{umi}\tMI:Z:0/{strand}\n"
    )
}

/// A mapped paired read that is neither an R1 nor an R2, or both, belongs to no end. It is rejected
/// once and changes neither the reads called from the rest of the molecule nor why others are
/// rejected, whichever strand it is of.
///
/// `expected` is the flags of the consensus reads, and `rejected` names the other rejected reads.
#[rstest]
#[case::alone("1,1,0", &[], &[], &[])]
#[case::strand_a_lower("1,1,0", &[("A", Ends::Lower); 2], &[4], &[])]
#[case::strand_a_upper("1,1,0", &[("A", Ends::Upper); 2], &[4], &[])]
#[case::strand_b_lower("1,1,0", &[("B", Ends::Lower); 2], &[4], &[])]
#[case::strand_b_upper("1,1,0", &[("B", Ends::Upper); 2], &[4], &[])]
#[case::both_ends("1,1,0", &[("B", Ends::Lower), ("B", Ends::Upper)], &[77, 141], &[])]
#[case::both_strands("2,1,1", &[("A", Ends::Lower), ("B", Ends::Lower)], &[4], &[])]
#[case::one_end_rejected(
    "2,2,0", &[("A", Ends::Lower), ("A", Ends::Lower), ("A", Ends::Upper)], &[4], &["q2"]
)]
#[case::too_small("6,3,3", &[("A", Ends::Lower), ("B", Ends::Lower)], &[], &["q0", "q1"])]
#[case::one_short("2,2,0", &[("A", Ends::Lower)], &[], &["q0"])]
fn a_read_that_is_not_one_of_r1_and_r2_is_rejected(
    #[case] min_reads: &str,
    #[case] templates: &[(&str, Ends)],
    #[case] expected: &[u16],
    #[case] rejected: &[&str],
    #[values(9, 201)] stray_flag: u16,
    #[values("A", "B")] stray_strand: &str,
) {
    let stray = stray_read(stray_flag, stray_strand);
    let pairs = half_mapped_pairs(templates);
    let reads = [&[stray][..], &pairs].concat();
    let args = ["--min-reads", min_reads, RESCUE];

    let (records, rejects, stats) = outputs(&reads, "duplex", &args);

    assert_eq!(flags(&records), expected);
    if !pairs.is_empty() {
        assert_eq!(records, outputs(&pairs, "duplex", &args).0);
    }
    let names: Vec<_> = rejects.iter().map(|read| read.name().unwrap().to_string()).collect();
    assert_eq!(names, [&["stray"], rejected].concat());
    let count = names.len() as u64;
    assert_eq!(stat(&stats, "raw_reads_rejected"), Some(count));
    assert_eq!(stat(&stats, "raw_reads_rejected_for_insufficient_support"), Some(count));
    assert_eq!(stat(&stats, "raw_reads_considered"), Some(reads.len() as u64));
    assert_eq!(stat(&stats, "raw_reads_used"), Some(reads.len() as u64 - count));
}

/// By default such a read is not singled out, and counts as used if the molecule is called.
#[test]
fn a_read_that_is_neither_r1_nor_r2_is_not_rejected_by_default() {
    let mut reads = vec![stray_read(9, "A")];
    reads.extend(half_mapped_pairs(&[("A", Ends::Lower); 2]));
    let (records, rejects, stats) = outputs(&reads, "duplex", &["--min-reads", "1,1,0"]);
    assert_eq!(flags(&records), [77, 141]);
    assert_eq!(rejects, []);
    assert_eq!(stat(&stats, "raw_reads_used"), Some(5));
}

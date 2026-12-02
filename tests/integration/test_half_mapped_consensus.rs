//! Consensus calling of molecules that have both fully mapped and half-mapped pairs.

use std::ffi::OsStr;
use std::fmt::Write as _;
use std::fs;

use fgumi_lib::sam::SamTag;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::data::field::value::Array;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::cli::{run_args_and_capture_logs, utf8_path as p};
use crate::helpers::read_bam_output;

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\tGO:query\tSS:template-coordinate\n\
                      @SQ\tSN:chr1\tLN:1000000\n\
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
    assert!(!records.is_empty());
    for record in records {
        match record.data().get(&SamTag::RX.to_noodles_tag()) {
            Some(Value::String(umi)) => assert_eq!(umi.to_string(), "AAAA-CCCC"),
            other => panic!("no UMI: {other:?}"),
        }
    }
}

/// Half-mapped pairs of the strand that has no fully mapped pair give their end duplex support.
///
/// The expected `[aD, bD]` of R1, the lower end, and R2, the upper end, are given for a molecule
/// whose fully mapped pairs are of strand A and of strand B. Each strand keeps its own tags on
/// both reads, except in a molecule of one strand, whose tags are the `a*` ones as in fgbio.
#[rstest]
#[case::none(&[], "1,1,0", Some([[[2, 0], [2, 0]], [[2, 0], [2, 0]]]))]
#[case::lower_end(&[Ends::Lower], "1,1,0", Some([[[2, 1], [2, 0]], [[1, 2], [0, 2]]]))]
#[case::upper_end(&[Ends::Upper], "1,1,0", Some([[[2, 0], [2, 1]], [[0, 2], [1, 2]]]))]
#[case::both_ends(&[Ends::Lower, Ends::Upper], "1,1,0", Some([[[2, 1], [2, 1]], [[1, 2], [1, 2]]]))]
#[case::none_where_two_strands_are_needed(&[], "2,1,1", None)]
#[case::one_end_where_two_strands_are_needed(&[Ends::Lower], "2,1,1", None)]
#[case::both_ends_where_two_strands_are_needed(
    &[Ends::Lower, Ends::Upper],
    "2,1,1",
    Some([[[2, 1], [2, 1]], [[1, 2], [1, 2]]])
)]
#[case::too_few_reads(&[Ends::Lower], "3,1,0", None)]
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
    for (record, [a, b]) in records.iter().zip(expected) {
        assert_eq!([depth(record, SamTag::AD), depth(record, SamTag::BD)], [a, b]);
        for (tag, depth) in [(SamTag::AD_BASES, a), (SamTag::BD_BASES, b)] {
            let expected = (depth > 0).then(|| vec![i16::try_from(depth).unwrap(); 10]);
            assert_eq!(per_base(record, tag), expected, "{tag:?}");
        }
    }
}

/// A molecule made only of half-mapped pairs is not called from one end of a strand, even where
/// its strands together cover both ends.
#[rstest]
fn half_mapped_pairs_alone_give_no_one_end_duplex_support(
    #[values("A", "B")] two_end_strand: &str,
) {
    let one_end_strand = if two_end_strand == "A" { "B" } else { "A" };
    let umi = |strand: &str| if strand == "A" { "AAAA-CCCC" } else { "CCCC-AAAA" };
    let pairs = [
        pair("half1", two_end_strand, umi(two_end_strand), Ends::Lower),
        pair("half2", two_end_strand, umi(two_end_strand), Ends::Upper),
        pair("half3", one_end_strand, umi(one_end_strand), Ends::Lower),
    ];
    assert!(call("duplex", &pairs, &["--min-reads", "1,1,0"]).is_empty());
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

/// As in simplex and duplex, `--allow-unmapped` does not let the unmapped read of a half-mapped
/// pair into the codec call of a molecule with fully mapped pairs, or into its rejects.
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
    assert_eq!(expected.1.len(), 1, "the mapped read of the half-mapped pair");
    assert_eq!(called("true"), expected);
}

/// A molecule whose one-end call from both strands falls short of `--min-reads` is rejected
/// whole, as it is with no half-mapped pairs, less the unmapped read it drops.
#[test]
fn a_one_end_call_below_the_minimum_is_rejected() {
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let (input, output, rejects) = (file("in.sam"), file("out.bam"), file("rejects.bam"));
    let pairs = [
        pair("full1", "A", "AAAA-CCCC", Ends::Both),
        pair("full2", "A", "AAAA-CCCC", Ends::Both),
        pair("half", "B", "CCCC-AAAA", Ends::Lower),
    ];
    fs::write(&input, HEADER.to_string() + &pairs.concat()).unwrap();
    for (min_reads, called) in [("3,2,0", false), ("2,2,0", true)] {
        let args = ["duplex", "-i", p(&input), "-o", p(&output), "--rejects", p(&rejects)];
        let args = [&args[..], &["--min-reads", min_reads, "--allow-unmapped=true"]].concat();
        run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>());
        assert_eq!(read_bam_output(&output).1.len(), if called { 2 } else { 0 }, "{min_reads}");
        assert_eq!(read_bam_output(&rejects).1.len(), if called { 0 } else { 5 }, "{min_reads}");
    }
}

/// The unmapped reads `--allow-unmapped` admits and then drops from a molecule with a mapped pair
/// are left out of the statistics, metrics and rejects, as without the flag.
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
            .map(|file| (file.file_name().unwrap().to_owned(), fs::read_to_string(&file).unwrap()))
            .collect();
        files.sort();
        (read_bam_output(&output).1, read_bam_output(&rejects).1, files)
    };
    let expected = outputs("false");
    assert!(expected.2.len() > 1, "stats and metrics files: {:?}", expected.2);
    assert_eq!(outputs("true"), expected);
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

/// The half-mapped pairs of molecule 0, named by their position in `halves`.
fn halves(halves: &[(&str, Ends)]) -> Vec<String> {
    let pairs = halves.iter().enumerate();
    pairs.map(|(i, (strand, ends))| pair(&format!("half{i}"), strand, umi(strand), *ends)).collect()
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
    pairs.extend(halves(half));
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    let args = ["--min-reads", min_reads, &unmapped];
    let expected = call(command, &pairs, &args);
    assert_eq!(call(command, &pairs, &[&args[..], &[RESCUE]].concat()), expected);
}

/// A simplex molecule seen only as half-mapped pairs is called from its mapped reads: as a pair
/// where they cover both ends, and as one unpaired read where they cover one end, the other end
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
    let pairs = halves(&ends.iter().map(|ends| ("A", *ends)).collect::<Vec<_>>());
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

/// Without the flag, the one-end molecules the rescue calls are rejected, or with
/// `--allow-unmapped` called with their unmapped mates.
#[rstest]
fn without_rescue_one_end_molecules_are_rejected_or_called_with_unmapped_mates(
    #[values("simplex", "duplex")] command: &str,
    #[values("true", "false")] allow_unmapped: &str,
) {
    let pairs = halves(&[("A", Ends::Lower), ("A", Ends::Lower)]);
    let min_reads = if command == "duplex" { "1,1,0" } else { "1" };
    let unmapped = format!("--allow-unmapped={allow_unmapped}");
    let records = call(command, &pairs, &["--min-reads", min_reads, &unmapped]);
    let expected: &[u16] = if allow_unmapped == "true" { &[77, 141] } else { &[] };
    assert_eq!(flags(&records), expected);
}

/// A duplex molecule seen only as half-mapped pairs is called end by end, each end from both
/// strands where both have reads there and from one strand otherwise, subject to `--min-reads`.
/// The expected flags and `[aD, bD]` of each consensus read are given.
#[rstest]
#[case::one_strand_one_end(&[("A", Ends::Lower), ("A", Ends::Lower)], "1,1,0", &[(4, [2, 0])])]
#[case::other_strand_one_end(&[("B", Ends::Upper)], "1,1,0", &[(4, [0, 1])])]
#[case::one_strand_where_two_are_needed(&[("A", Ends::Lower)], "1,1,1", &[])]
#[case::both_strands_one_end(&[("A", Ends::Lower), ("B", Ends::Lower)], "2,1,1", &[(4, [1, 1])])]
#[case::both_strands_too_few(&[("A", Ends::Lower), ("B", Ends::Lower)], "3,2,1", &[])]
#[case::one_strand_each_end(
    &[("A", Ends::Lower), ("B", Ends::Upper)],
    "1,1,0",
    &[(77, [1, 0]), (141, [0, 1])]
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
    &[(77, [0, 1]), (141, [0, 1])]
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
    let records = call("duplex", &halves(half), &["--min-reads", min_reads, &unmapped, RESCUE]);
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
    stats.lines().find_map(|line| {
        let mut fields = line.split('\t');
        (fields.next() == Some(key)).then(|| fields.next().unwrap().parse().unwrap())
    })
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
    assert_eq!(rejects.len(), 1, "the one read at the end without enough reads");
    assert_eq!(stat(&stats, "half_mapped_molecules_rescued"), Some(2));
    assert_eq!(stat(&stats, "half_mapped_fragments_emitted"), Some(2));
    assert_eq!(stat(&stats, "consensus_reads_emitted"), Some(records.len() as u64));
    assert_eq!(stat(&stats, "raw_reads_considered"), Some(9));
    assert_eq!(stat(&stats, "raw_reads_rejected"), Some(rejects.len() as u64));
    assert_eq!(stat(&stats, "raw_reads_used"), Some(9 - rejects.len() as u64));
}

/// Without the flag the statistics have no rescue rows.
#[test]
fn statistics_have_no_rescue_rows_without_the_flag() {
    let pairs = halves(&[("A", Ends::Lower), ("A", Ends::Upper)]);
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
    use noodles::sam::alignment::io::Write as _;
    let mut reader =
        noodles::sam::io::Reader::new(std::io::BufReader::new(fs::File::open(sam).unwrap()));
    let header = reader.read_header().unwrap();
    let mut writer = noodles::bam::io::Writer::new(fs::File::create(bam).unwrap());
    writer.write_header(&header).unwrap();
    for record in reader.record_bufs(&header) {
        writer.write_alignment_record(&header, &record.unwrap()).unwrap();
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
    let (records, rejects, stats) = call_with_stats(&halves(half), &args, dir.path());
    assert_eq!(stat(&stats, "half_mapped_molecules_rescued"), Some(rescued));
    assert_eq!(stat(&stats, "half_mapped_fragments_emitted"), Some(fragments));
    assert_eq!(stat(&stats, "consensus_reads_emitted"), Some(records.len() as u64));
    assert_eq!(stat(&stats, "raw_reads_rejected"), Some(rejected));
    assert_eq!(rejects.len() as u64, rejected);
}

/// In methylation mode a rescued unpaired read carries the per-base methylation counts.
#[rstest]
fn rescued_reads_carry_methylation_counts(#[values("simplex", "duplex")] command: &str) {
    let dir = TempDir::new().unwrap();
    let reference = crate::helpers::bam_generator::create_test_reference(dir.path());
    let pairs = halves(&[("A", Ends::Lower), ("A", Ends::Lower)]);
    let min_reads = if command == "duplex" { "1,1,0" } else { "1" };
    let args = [command, "--min-reads", min_reads, RESCUE, "--methylation-mode", "em-seq", "--ref"];
    let (records, _, _) =
        call_with_stats(&pairs, &[&args[..], &[p(&reference)]].concat(), dir.path());
    assert_eq!(flags(&records), [4]);
    for tag in [SamTag::CU, SamTag::CT] {
        assert!(per_base(&records[0], tag).is_some(), "{tag:?}");
    }
}

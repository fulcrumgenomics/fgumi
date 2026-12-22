//! Consensus calling of molecules that have both fully mapped and half-mapped pairs, or in which a
//! strand has reads left at one end only.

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
             \tRG:Z:A\tRX:Z:{umi}\tMI:Z:0/{strand}"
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
#[case::the_first_strand_loses_an_end(
    &[("A", ["10M", "10M"]), ("B", ["5M1D5M", "10M"]), ("B", ["5M1D5M", "10M"])],
    [[2, 0], [1, 2]]
)]
#[case::the_first_strand_loses_both_ends(
    &[("A", ["10M", "10M"]), ("B", ["5M1D5M", "5M1D5M"]), ("B", ["5M1D5M", "5M1D5M"])],
    [[2, 0], [2, 0]]
)]
#[case::each_strand_loses_an_end(
    &[
        ("A", ["10M", "10M"]),
        ("A", ["10M", "10M"]),
        ("B", ["5M1D5M", "4M1D6M"]),
        ("B", ["5M1D5M", "5M1D5M"]),
        ("B", ["5M1D5M", "6M1D4M"]),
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
    assert!(stderr.contains("could not write the consensus record for read"), "{stderr}");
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

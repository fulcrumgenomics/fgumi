//! Template-coordinate order on headers with many reference sequences. A header with up to
//! `TidLayout::NARROW_MAX_REFS` references keys each tid in 16 bits; a larger one uses a wider
//! key. Either way `sort`, `merge`, `--verify` and the other commands that key records by
//! template coordinate must accept the header and order records by their full tids.

use std::cmp::Ordering;
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};
use std::process::Command;

use bstr::BString;
use fgumi_raw_bam::{RawRecord, RawRecordView, SamBuilder, SamTag, flags};
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::ReferenceSequence;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_bam_sorted;
use crate::helpers::bam_generator::transcode_bam_to_sam;
use crate::helpers::bam_generator::write_bam;
use crate::helpers::chain_spec::logged_count;
use crate::helpers::cli::run_and_capture_logs;
use crate::helpers::merge_fixtures::{merge_cli, read_raw};
use fgumi_sort::{SortOrder, create_output_header};

/// Read length; every read is `READ_LEN`M, so its unclipped 5' end is its start when forward
/// and `start + READ_LEN - 1` when reverse.
const READ_LEN: i32 = 10;

fn header_with_refs(n: usize) -> noodles::sam::Header {
    let mut builder = noodles::sam::Header::builder();
    for i in 0..n {
        builder = builder.add_reference_sequence(
            BString::from(format!("c{i}")),
            Map::<ReferenceSequence>::new(NonZeroUsize::new(100_000_000).expect("nonzero")),
        );
    }
    builder.build()
}

/// The read groups `header_with_libraries` declares, with their libraries: `LIBRARIES[i]` is
/// read group `rg{i}`. Libraries order alphabetically in the key, after a record with no read
/// group.
const LIBRARIES: [&str; 2] = ["libA", "libB"];

/// `header_with_refs(n)` plus one read group per entry of `LIBRARIES`.
fn header_with_libraries(n: usize) -> noodles::sam::Header {
    use noodles::sam::header::record::value::map::ReadGroup;
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    let mut header = header_with_refs(n);
    for (i, library) in LIBRARIES.iter().enumerate() {
        let read_group = Map::<ReadGroup>::builder()
            .insert(rg_tag::LIBRARY, String::from(*library))
            .build()
            .expect("a read group with only LB is valid");
        header.read_groups_mut().insert(BString::from(format!("rg{i}")), read_group);
    }
    header
}

/// One end of a pair: its tid, alignment start and strand.
#[derive(Clone, Copy)]
struct End {
    tid: i32,
    pos: i32,
    reverse: bool,
}

impl End {
    /// The unclipped 5' position the template key orders by.
    fn five_prime(self) -> i32 {
        if self.reverse { self.pos + READ_LEN - 1 } else { self.pos }
    }
}

/// A mapped pair: the template's name, its two ends (R1, R2) and the index into `LIBRARIES` of
/// its read group, if it has one.
struct Pair {
    name: String,
    r1: End,
    r2: End,
    library: Option<usize>,
}

impl Pair {
    /// The library ordinal the key orders by: 0 without a read group, else one past the
    /// library's alphabetical rank (`LIBRARIES` is sorted).
    fn library_ordinal(&self) -> usize {
        self.library.map_or(0, |i| i + 1)
    }
}

/// Pairs whose ends lie on tids 0, `n/2` and `n-1` in every combination, so mates cross the
/// narrow layout's tid range. No two pairs share a coordinate, so the order is fully defined
/// without fgumi's name-hash tie-breaker.
fn pairs(n_refs: usize) -> Vec<Pair> {
    let n = i32::try_from(n_refs).expect("ref count fits i32");
    let tids = [0, n / 2, n - 1];
    let mut out = Vec::new();
    for (a, &tid_a) in tids.iter().enumerate() {
        for (b, &tid_b) in tids.iter().enumerate() {
            for k in 0..2 {
                let i = i32::try_from(out.len()).expect("small");
                out.push(Pair {
                    name: format!("p{a}{b}{k}"),
                    r1: End { tid: tid_a, pos: 100 + 37 * i, reverse: (i % 3) == 1 },
                    r2: End { tid: tid_b, pos: 1_000 + 53 * i, reverse: (i % 2) == 0 },
                    library: None,
                });
            }
        }
    }
    out
}

/// `count` pairs over tids 0, `n/2` and `n-1` (cycling through every combination), each at
/// its own coordinate, enough records to make a sort under a tiny memory budget spill.
fn many_pairs(n_refs: usize, count: usize) -> Vec<Pair> {
    let n = i32::try_from(n_refs).expect("ref count fits i32");
    let tids = [0, n / 2, n - 1];
    (0..count)
        .map(|k| {
            let i = i32::try_from(k).expect("count fits i32");
            Pair {
                name: format!("m{k}"),
                r1: End { tid: tids[k % 3], pos: 100 + 37 * i, reverse: (i % 3) == 1 },
                r2: End { tid: tids[(k / 3) % 3], pos: 200 + 53 * i, reverse: (i % 2) == 0 },
                library: None,
            }
        })
        .collect()
}

/// Pairs that share a coordinate on `(tid1, tid2)` and differ only in a strand or the library,
/// so their order is decided by the strand and library fields of the key alone: a pair with
/// the lower end reverse, the reference pair (forward, reverse) in library A, the same pair in
/// library B, and the pair with both ends forward.
fn tied_pairs(tid1: i32, tid2: i32, tag: &str) -> Vec<Pair> {
    // Ends at unclipped 5' positions 500 (lower) and 800 (upper) whatever their strand.
    let end = |tid: i32, five_prime: i32, reverse: bool| End {
        tid,
        pos: if reverse { five_prime - READ_LEN + 1 } else { five_prime },
        reverse,
    };
    let pair = |name: &str, lower_reverse: bool, upper_reverse: bool, library: usize| Pair {
        name: format!("{tag}{name}"),
        r1: end(tid1, 500, lower_reverse),
        r2: end(tid2, 800, upper_reverse),
        library: Some(library),
    };
    vec![
        pair("fwd_rev_libB", false, true, 1),
        pair("fwd_fwd_libA", false, false, 0),
        pair("fwd_rev_libA", false, true, 0),
        pair("rev_rev_libA", true, true, 0),
    ]
}

/// One record of `pair`: R1 when `first`, else R2. Carries `MC` so the key knows the mate's
/// unclipped end, and `RX` so the UMI commands accept it.
fn record(pair: &Pair, first: bool) -> RawRecord {
    let (me, mate) = if first { (pair.r1, pair.r2) } else { (pair.r2, pair.r1) };
    let mut flag = flags::PAIRED | if first { flags::FIRST_SEGMENT } else { flags::LAST_SEGMENT };
    if me.reverse {
        flag |= flags::REVERSE;
    }
    if mate.reverse {
        flag |= flags::MATE_REVERSE;
    }
    let len = usize::try_from(READ_LEN).expect("small");
    let mut b = SamBuilder::new();
    b.read_name(pair.name.as_bytes())
        .ref_id(me.tid)
        .pos(me.pos)
        .mapq(60)
        .flags(flag)
        .mate_ref_id(mate.tid)
        .mate_pos(mate.pos)
        .cigar_ops(&[u32::try_from(READ_LEN).expect("small") << 4])
        .sequence(&b"ACGTACGTAC"[..len])
        .qualities(&[30u8; 10][..len])
        .add_string_tag(SamTag::MC, format!("{READ_LEN}M").as_bytes())
        .add_string_tag(SamTag::RX, b"ACGT");
    if let Some(i) = pair.library {
        b.add_string_tag(SamTag::RG, format!("rg{i}").as_bytes());
    }
    b.build()
}

/// The template-coordinate order of `pairs`' records, computed from full `i32` tids: by
/// (tid1, tid2, pos1, pos2, strand1, strand2) of the pair's lower and upper ends, reverse
/// strand first, then the library, then the template, then its lower end before its upper
/// end. Returns each record as (name, is R1).
fn expected_order(pairs: &[Pair]) -> Vec<(String, bool)> {
    type SortKey = (i32, i32, i32, i32, bool, bool, usize, String, bool);
    let mut keyed: Vec<(SortKey, (String, bool))> = Vec::new();
    for pair in pairs {
        let lower_is_r1 =
            match (pair.r1.tid, pair.r1.five_prime()).cmp(&(pair.r2.tid, pair.r2.five_prime())) {
                Ordering::Less => true,
                Ordering::Greater => false,
                Ordering::Equal => !pair.r1.reverse,
            };
        let (lo, hi) = if lower_is_r1 { (pair.r1, pair.r2) } else { (pair.r2, pair.r1) };
        for first in [true, false] {
            let is_upper = first != lower_is_r1;
            let key = (
                lo.tid,
                hi.tid,
                lo.five_prime(),
                hi.five_prime(),
                !lo.reverse,
                !hi.reverse,
                pair.library_ordinal(),
                pair.name.clone(),
                is_upper,
            );
            keyed.push((key, (pair.name.clone(), first)));
        }
    }
    keyed.sort_by(|a, b| a.0.cmp(&b.0));
    keyed.into_iter().map(|(_, id)| id).collect()
}

/// The (name, is R1) of every record in `path`, in file order.
fn order_of(path: &Path) -> Vec<(String, bool)> {
    let (_, records) = read_raw(path);
    records
        .iter()
        .map(|r| {
            let v = RawRecordView::new(r);
            let name = String::from_utf8(v.read_name().to_vec()).expect("utf-8 name");
            (name, v.flags() & flags::FIRST_SEGMENT != 0)
        })
        .collect()
}

/// Write `pairs`' records to `path` in reverse template order, R2 before R1, so the sort has
/// work to do.
fn write_unsorted(path: &Path, header: &noodles::sam::Header, pairs: &[&Pair]) {
    let records: Vec<RawRecord> =
        pairs.iter().rev().flat_map(|p| [record(p, false), record(p, true)]).collect();
    write_bam(path, header, &records);
}

fn run(cmd: &mut Command) {
    let result = cmd.output().expect("run fgumi");
    assert!(
        result.status.success(),
        "{cmd:?} failed\nstderr: {}",
        String::from_utf8_lossy(&result.stderr)
    );
}

fn sort(input: &Path, output: &Path) {
    run_and_capture_logs("sort", input, output, &["--order", "template-coordinate"]);
}

fn verify(input: &Path) {
    assert_bam_sorted(input, "template-coordinate", None);
}

#[rstest]
#[case::at_narrow_max(65_535)]
#[case::one_past_narrow_max(65_536)]
#[case::seventy_thousand(70_000)]
fn sorts_template_coordinate_with_many_references(#[case] n_refs: usize) {
    let dir = TempDir::new().expect("tempdir");
    let header = header_with_refs(n_refs);
    let pairs = pairs(n_refs);
    let input = dir.path().join("in.bam");
    let output = dir.path().join("out.bam");
    write_unsorted(&input, &header, &pairs.iter().collect::<Vec<_>>());

    sort(&input, &output);
    verify(&output);
    assert_eq!(order_of(&output), expected_order(&pairs));
}

#[rstest]
#[case::at_narrow_max(65_535)]
#[case::one_past_narrow_max(65_536)]
#[case::seventy_thousand(70_000)]
fn merges_template_coordinate_with_many_references(#[case] n_refs: usize) {
    let dir = TempDir::new().expect("tempdir");
    let header = header_with_refs(n_refs);
    let pairs = pairs(n_refs);
    let mut sorted = Vec::new();
    for part in 0..2 {
        let input = dir.path().join(format!("in{part}.bam"));
        let output = dir.path().join(format!("sorted{part}.bam"));
        let half: Vec<&Pair> = pairs.iter().skip(part).step_by(2).collect();
        write_unsorted(&input, &header, &half);
        sort(&input, &output);
        sorted.push(output);
    }
    let merged = dir.path().join("merged.bam");
    merge_cli(&sorted, &merged, "template-coordinate", 2);

    verify(&merged);
    assert_eq!(order_of(&merged), expected_order(&pairs));
}

/// SAM input takes the sort's record-buffer front rather than the BAM block front; with a
/// header past the narrow layout's reference count it must give the same order.
#[test]
fn sorts_sam_input_with_many_references() {
    let dir = TempDir::new().expect("tempdir");
    let header = header_with_refs(PAST_NARROW_REFS);
    let pairs = pairs(PAST_NARROW_REFS);
    let bam = dir.path().join("in.bam");
    let sam = dir.path().join("in.sam");
    let output = dir.path().join("out.bam");
    write_unsorted(&bam, &header, &pairs.iter().collect::<Vec<_>>());
    transcode_bam_to_sam(&bam, &sam);

    sort(&sam, &output);
    verify(&output);
    assert_eq!(order_of(&output), expected_order(&pairs));
}

/// With 65,536 references the last tid is 65,535, the 16-bit value of the unmapped-mate
/// sentinel. A pair with its upper end on that tid sorts before a pair on the same tid1 whose
/// mate is unmapped, whatever their positions; 16-bit tids tie the two and order them by
/// position instead.
#[test]
fn last_tid_sorts_before_an_unmapped_mate() {
    let dir = TempDir::new().expect("tempdir");
    let header = header_with_refs(65_536);
    let mapped = Pair {
        name: "mapped".to_string(),
        r1: End { tid: 0, pos: 2_000, reverse: false },
        r2: End { tid: 65_535, pos: 100, reverse: true },
        library: None,
    };
    let half = |first: bool| {
        let mut flag = flags::PAIRED | flags::MATE_UNMAPPED;
        flag |= if first { flags::FIRST_SEGMENT } else { flags::LAST_SEGMENT | flags::UNMAPPED };
        let mut b = SamBuilder::new();
        b.read_name(b"half").ref_id(0).pos(1_000).flags(flag).mate_ref_id(0).mate_pos(1_000);
        b.sequence(b"ACGTACGTAC").qualities(&[30u8; 10]).add_string_tag(SamTag::RX, b"ACGT");
        if first {
            b.mapq(60).cigar_ops(&[u32::try_from(READ_LEN).expect("small") << 4]);
        }
        b.build()
    };
    let input = dir.path().join("in.bam");
    let output = dir.path().join("out.bam");
    let records = [half(true), half(false), record(&mapped, false), record(&mapped, true)];
    write_bam(&input, &header, &records);

    sort(&input, &output);
    verify(&output);
    let expected = [("mapped", true), ("mapped", false), ("half", true), ("half", false)]
        .map(|(name, first)| (name.to_string(), first));
    assert_eq!(order_of(&output), expected);
}

/// Write `pairs`' records to `path` in the reference order `expected_order` computes, under a
/// header advertising template-coordinate order, so the commands that check that order read a
/// file no fgumi sort produced.
fn write_in_reference_order(path: &Path, header: &noodles::sam::Header, pairs: &[Pair]) {
    let header = create_output_header(SortOrder::TemplateCoordinate, header);
    let records: Vec<RawRecord> = expected_order(pairs)
        .iter()
        .map(|(name, first)| {
            let pair = pairs.iter().find(|p| &p.name == name).expect("named pair");
            record(pair, *first)
        })
        .collect();
    write_bam(path, &header, &records);
}

/// Past the narrow layout's reference count: tid 65,536's low 16 bits are tid 0's.
const PAST_NARROW_REFS: usize = 70_000;

/// A file in `dir`, in reference template-coordinate order, whose header is past the narrow
/// layout's reference count.
fn reference_ordered_with_many_refs(dir: &Path) -> PathBuf {
    let path = dir.join("ordered.bam");
    write_in_reference_order(&path, &header_with_refs(PAST_NARROW_REFS), &pairs(PAST_NARROW_REFS));
    path
}

/// A file in `dir` advertising template-coordinate order that is out of order only by full
/// tids: a pair on tid 65,536 precedes a pair on tid 1 at the same positions. 16-bit tids
/// key the first pair as tid 0 and would accept the file.
fn misordered_past_narrow_tids(dir: &Path) -> PathBuf {
    let pair = |name: &str, tid: i32| Pair {
        name: name.to_string(),
        r1: End { tid, pos: 100, reverse: false },
        r2: End { tid, pos: 500, reverse: true },
        library: None,
    };
    let (high, low) = (pair("high", 65_536), pair("low", 1));
    let records =
        [record(&high, true), record(&high, false), record(&low, true), record(&low, false)];
    let header =
        create_output_header(SortOrder::TemplateCoordinate, &header_with_refs(PAST_NARROW_REFS));
    let path = dir.join("misordered.bam");
    write_bam(&path, &header, &records);
    path
}

/// The arguments that run each order check on an input file (`-i` or the compared files
/// follow), and the stderr text it rejects a misordered file with.
fn order_check(check: &str) -> (Vec<&'static str>, &'static str) {
    match check {
        "sort_verify" => (
            vec!["sort", "--order", "template-coordinate", "--verify", "-i"],
            "NOT correctly sorted",
        ),
        "group_verify" => (
            vec!["group", "--strategy", "identity", "--verify", "-i"],
            "not in template-coordinate sort order",
        ),
        "dedup_verify" => {
            (vec!["dedup", "--verify", "-i"], "not in template-coordinate sort order")
        }
        other => panic!("unknown order check {other}"),
    }
}

/// Run `check` on `input`; `group` and `dedup` also need an output.
fn run_order_check(check: &str, input: &Path, dir: &Path) -> std::process::Output {
    let (args, _) = order_check(check);
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_fgumi"));
    cmd.args(args).arg(input);
    if check != "sort_verify" {
        cmd.arg("-o").arg(dir.join("out.bam"));
    }
    cmd.output().expect("run fgumi")
}

/// The template-coordinate order checks accept a file in reference order whose header is past
/// the narrow layout's reference count, and reject one that is out of order only by full tids.
#[rstest]
fn order_checks_use_full_tids(
    #[values("sort_verify", "group_verify", "dedup_verify")] check: &str,
) {
    let dir = TempDir::new().expect("tempdir");
    let ordered = reference_ordered_with_many_refs(dir.path());
    let accepted = run_order_check(check, &ordered, dir.path());
    assert!(
        accepted.status.success(),
        "{check} rejected a file in reference order:\n{}",
        String::from_utf8_lossy(&accepted.stderr)
    );

    let misordered = misordered_past_narrow_tids(dir.path());
    let rejected = run_order_check(check, &misordered, dir.path());
    let stderr = String::from_utf8_lossy(&rejected.stderr);
    assert!(!rejected.status.success(), "{check} accepted a misordered file:\n{stderr}");
    let (_, message) = order_check(check);
    assert!(stderr.contains(message), "{check} failed for another reason:\n{stderr}");
}

/// `compare bams`, checking template-coordinate order, accepts a file in reference order whose
/// header is past the narrow layout's reference count.
#[cfg(feature = "compare")]
#[rstest]
#[case::compare_content(&["--mode", "content"])]
#[case::compare_sort(&["--command", "sort"])]
fn compare_accepts_many_references(#[case] args: &[&str]) {
    let dir = TempDir::new().expect("tempdir");
    let ordered = reference_ordered_with_many_refs(dir.path());
    run(Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["compare", "bams"])
        .arg(&ordered)
        .arg(&ordered)
        .args(args));
}

/// `compare bams`, checking template-coordinate order, rejects a file that is out of order
/// only by full tids, reporting the one violation: the low pair's R1 after the high pair's R2.
/// The sort engine prints its count on stdout; content mode fails with it on stderr.
#[cfg(feature = "compare")]
#[rstest]
#[case::compare_content(&["--mode", "content"], "1 record(s) violate the declared")]
#[case::compare_sort(&["--command", "sort"], "bam1 sort-order violations: 1")]
fn compare_rejects_misordered_full_tids(#[case] args: &[&str], #[case] message: &str) {
    let dir = TempDir::new().expect("tempdir");
    let misordered = misordered_past_narrow_tids(dir.path());
    let result = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["compare", "bams"])
        .arg(&misordered)
        .arg(&misordered)
        .args(args)
        .output()
        .expect("run fgumi compare");
    let output = [result.stdout, result.stderr].concat();
    let output = String::from_utf8_lossy(&output);
    assert!(!result.status.success(), "compare accepted a misordered file:\n{output}");
    assert!(output.contains(message), "{output}");
}

/// A sort under a tiny memory budget spills many runs and merges them (consolidating when
/// `--max-temp-files` binds); with a header past the narrow layout's reference count the
/// spilled and merged keys must still give the in-memory reference order.
#[rstest]
#[case::one_thread("1", "64", false)]
#[case::four_threads("4", "64", false)]
#[case::consolidated("4", "2", true)]
fn sorts_many_references_through_spilled_runs(
    #[case] threads: &str,
    #[case] max_temp_files: &str,
    #[case] consolidates: bool,
) {
    let dir = TempDir::new().expect("tempdir");
    let n_refs = PAST_NARROW_REFS;
    let header = header_with_refs(n_refs);
    let pairs = many_pairs(n_refs, 50_000);
    let input = dir.path().join("in.bam");
    let output = dir.path().join("out.bam");
    write_unsorted(&input, &header, &pairs.iter().collect::<Vec<_>>());

    let stderr = run_and_capture_logs(
        "sort",
        &input,
        &output,
        &[
            "--order",
            "template-coordinate",
            "--threads",
            threads,
            "--max-temp-files",
            max_temp_files,
            // The budget must hold the 70,000-reference header; the records need several runs.
            "--max-memory",
            "4M",
            "--memory-per-thread",
            "false",
        ],
    );
    let runs = logged_count(&stderr, "Spill runs:").expect("the sort must spill");
    assert!(runs > 2, "the sort must spill more than two runs:\n{stderr}");
    assert_eq!(stderr.contains("Consolidating "), consolidates, "{stderr}");

    verify(&output);
    assert_eq!(order_of(&output), expected_order(&pairs));
}

/// Templates at one coordinate that differ only in a strand or the library sort by those
/// fields through the real sort, whatever lanes `--key-types` keeps: under the wide layout the
/// strands and library share the cell-barcode lane, which every key type keeps.
#[rstest]
fn sorts_ties_by_strand_and_library_with_many_references(
    #[values(None, Some("none"), Some("mi"), Some("full"))] key_types: Option<&str>,
) {
    let dir = TempDir::new().expect("tempdir");
    let n_refs = PAST_NARROW_REFS;
    let n = i32::try_from(n_refs).expect("fits");
    let header = header_with_libraries(n_refs);
    let mut pairs = tied_pairs(n - 1, n - 1, "same_");
    pairs.extend(tied_pairs(n / 2, n - 1, "cross_"));
    let input = dir.path().join("in.bam");
    let output = dir.path().join("out.bam");
    write_unsorted(&input, &header, &pairs.iter().collect::<Vec<_>>());

    let mut args = vec!["--order", "template-coordinate"];
    if let Some(key_types) = key_types {
        args.extend(["--key-types", key_types]);
    }
    run_and_capture_logs("sort", &input, &output, &args);
    verify(&output);

    let expected = expected_order(&pairs);
    let names: Vec<&str> = expected.iter().step_by(2).map(|(name, _)| name.as_str()).collect();
    assert_eq!(
        names,
        [
            "cross_rev_rev_libA",
            "cross_fwd_rev_libA",
            "cross_fwd_rev_libB",
            "cross_fwd_fwd_libA",
            "same_rev_rev_libA",
            "same_fwd_rev_libA",
            "same_fwd_rev_libB",
            "same_fwd_fwd_libA",
        ],
        "the reference order puts the lower tid pair, then reverse strands, then library A first"
    );
    assert_eq!(order_of(&output), expected);
}

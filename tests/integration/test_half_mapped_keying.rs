//! `group` and `dedup` key a half-mapped template (one primary mapped, its mate unmapped) at its
//! mapped end, as `fgumi sort` keys it, whichever of its two primaries comes first: given `MC`, the
//! unmapped read is keyed at its mate's unclipped 5' end; without it, it is held until its mate
//! gives it its key. A template whose two primaries other templates separate (without `MC`, a
//! template-coordinate sort places the unmapped read at its mate's leftmost position) is joined
//! within a bounded window; a read whose other primary does not come in time is grouped on its
//! own, counted in a warning.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use fgumi_lib::sam::SamTag;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record_buf::data::field::Value;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_bam_sorted;
use crate::helpers::cli::{run_and_capture_logs, run_args_and_capture_logs, utf8_path as p};
use crate::helpers::read_bam_output;

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n\
                      @SQ\tSN:chr1\tLN:1000000\n\
                      @RG\tID:A\tSM:s\tLB:l1\n";

/// A half-mapped template on chr1: its reads are 10 bases long, the mapped one with `cigar`.
#[derive(Debug, Clone, Copy)]
struct Half {
    /// The `RNAME` of the unmapped read: `chr1`, placed with its mate, or `*`, with no placement
    /// of its own (`POS` 0), only its mate's.
    unmapped_rname: &'static str,
    /// A supplementary record of the mapped read, if any, with `tc` (required by `dedup`) giving
    /// the template's one-primary coordinate: its mapped read's unclipped 5' end, this 1-based
    /// position.
    supplementary: Option<u32>,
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
    Half {
        unmapped_rname: "chr1",
        supplementary: None,
        name,
        r1_mapped,
        reverse,
        pos,
        cigar: "10M",
        umi,
        mc,
    }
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
        let unmapped_at = if t.unmapped_rname == "*" {
            "*\t0".to_string()
        } else {
            format!("{}\t{}", t.unmapped_rname, t.pos)
        };
        let mapped_at = format!("chr1\t{}", t.pos);
        let mut records = vec![
            (mapped_flag, mapped_at.as_str(), 60, t.cigar, String::new()),
            (unmapped_flag, unmapped_at.as_str(), 0, "*", mc),
        ];
        if let Some(five_prime) = t.supplementary {
            let tc = format!(
                "\ttc:B:i,0,{five_prime},{},{max},{max},0",
                u8::from(t.reverse),
                max = i32::MAX
            );
            records.push((mapped_flag | 0x800, mapped_at.as_str(), 60, t.cigar, tc));
        }
        for (flag, at, mapq, cigar, tags) in records {
            writeln!(
                sam,
                "{}\t{flag}\t{at}\t{mapq}\t{cigar}\tchr1\t{}\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\t\
                 RX:Z:{}{tags}",
                t.name, t.pos, t.umi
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

/// Every record of `path` as text, sorted, without the tags and flag `group` and `dedup` assign
/// (`MI`, `tc` and the duplicate flag). With `given_mc`, each unmapped read without `MC` has its
/// mate's CIGAR as `MC`, as both commands give it.
fn inventory(path: &Path, given_mc: bool) -> Vec<String> {
    let mut records = read_bam_output(path).1;
    let name = |r: &RecordBuf| r.name().expect("a name").to_string();
    let cigars: BTreeMap<String, String> = records
        .iter()
        .filter(|r| !r.flags().is_unmapped() && !r.flags().is_supplementary())
        .map(|r| {
            let ops = r.cigar().as_ref().iter();
            let op = |op: &noodles::sam::alignment::record::cigar::Op| {
                format!("{}{}", op.len(), char::from(b"MIDNSHP=X"[op.kind() as usize]))
            };
            (name(r), ops.map(op).collect())
        })
        .collect();
    let mc = SamTag::MC.to_noodles_tag();
    let mut entries: Vec<String> = records
        .iter_mut()
        .map(|record| {
            let mate = cigars.get(&name(record));
            if let Some(cigar) = mate.filter(|_| given_mc && record.flags().is_unmapped())
                && record.data().get(&mc).is_none()
            {
                record.data_mut().insert(mc, Value::String(cigar.as_str().into()));
            }
            let assigned = [SamTag::MI, SamTag::TC].map(SamTag::to_noodles_tag);
            let mut tags: Vec<_> = record
                .data()
                .iter()
                .filter(|(tag, _)| !assigned.contains(tag))
                .map(|(tag, value)| (tag, value.clone()))
                .collect();
            tags.sort_by_key(|(tag, _)| *tag);
            *record.data_mut() = tags.into_iter().collect();
            record.flags_mut().remove(noodles::sam::alignment::record::Flags::DUPLICATE);
            format!("{record:?}")
        })
        .collect();
    entries.sort();
    entries
}

/// An R2-mapped template (`u`) and an R1-mapped one (`v`) with one mapped end and complementary
/// UMIs are one duplex molecule under `--strategy paired` (`group` and `dedup` alike), whichever
/// of their primaries comes first: as `fgumi sort` writes them, and with
/// each template's R1 first, as `group` writes them (so `u`'s unmapped read is first). Given
/// `MC` the unmapped read is keyed at its mate's end; without it, it is held until its mate gives
/// it that key (forward, the sort keeps each template's reads together; reverse, it places both
/// unmapped reads before both mapped ones, at their leftmost position). The unmapped
/// read of `u` used to be keyed by its own placement when it came first (as a pair given `MC`,
/// at position 0 without), so `u` and `v` were two position groups and two molecules.
#[rstest]
#[case::with_mc_reverse(true, true)]
#[case::with_mc_forward(false, true)]
#[case::without_mc_forward(false, false)]
#[case::without_mc_reverse(true, false)]
fn templates_at_one_mapped_end_are_one_molecule_whatever_their_read_order(
    #[case] reverse: bool,
    #[case] mc: bool,
    #[values("group", "dedup")] command: &str,
    #[values(false, true)] r1_first_order: bool,
) {
    let dir = TempDir::new().unwrap();
    let templates = [
        half("u", false, reverse, 301, "CCCC-AAAA", mc),
        half("v", true, reverse, 301, "AAAA-CCCC", mc),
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
    assert_eq!(inventory(&output, false), inventory(&input, true), "each record is unchanged");
    assert_two_strands_of_one_molecule(&output, "u", "v");
}

/// The names of the records of `path`, in order.
fn record_names(path: &Path) -> Vec<String> {
    read_bam_output(path).1.iter().map(|r| r.name().expect("a name").to_string()).collect()
}

/// Runs `command` on `input` with `extra` arguments, returning the output and the log.
fn run(
    dir: &TempDir,
    command: &str,
    input: &Path,
    label: &str,
    extra: &[&str],
) -> (PathBuf, String) {
    let output = dir.path().join(format!("{command}.{label}.bam"));
    let mut args = vec!["--strategy", "paired"];
    args.extend_from_slice(extra);
    let log = run_and_capture_logs(command, input, &output, &args);
    (output, log)
}

/// The `(name, flag)` of each record of `path`, sorted.
fn name_flags(path: &Path) -> Vec<(String, u16)> {
    let mut records: Vec<(String, u16)> = read_bam_output(path)
        .1
        .iter()
        .map(|r| (r.name().expect("a name").to_string(), u16::from(r.flags())))
        .collect();
    records.sort();
    records
}

/// The indexes in `path` of the records of template `name`.
fn positions_of(path: &Path, name: &str) -> Vec<usize> {
    record_names(path).iter().enumerate().filter(|(_, n)| *n == name).map(|(i, _)| i).collect()
}

/// The `MC` of each unmapped record of `path`, by name.
fn unmapped_mc(path: &Path) -> BTreeMap<String, Option<String>> {
    read_bam_output(path)
        .1
        .iter()
        .filter(|r| r.flags().is_unmapped())
        .map(|r| {
            let mc = match r.data().get(&SamTag::MC.to_noodles_tag()) {
                Some(Value::String(mc)) => Some(mc.to_string()),
                None => None,
                other => panic!("a non-string MC: {other:?}"),
            };
            (r.name().expect("a name").to_string(), mc)
        })
        .collect()
}

/// The warnings `group` and `dedup` give for reads left without their mate.
const UNMAPPED_LEFT: &str = "unmapped read(s) of half-mapped templates";
const MAPPED_LEFT: &str = "mapped read(s) of half-mapped templates were not followed";

/// The log line of `group` and `dedup` that counts the half-mapped templates they joined.
const JOINED: &str = "half-mapped template(s) whose two primaries the input had apart";

/// Checks that `command` writes `input` (template-coordinate sorted) with every record of the
/// template `name` (`records` of them) together, its unmapped read given `mc`, in sorted order,
/// that it logs exactly one join if `joined` (none otherwise) and no read left without its mate,
/// and that it writes the same records whatever the threads and memory budget. Every record of
/// `input` is written, but for its secondary and supplementary records under `group`, which drops
/// them.
fn assert_joined(
    dir: &TempDir,
    command: &str,
    input: &Path,
    name: &str,
    records: usize,
    mc: &str,
    joined: bool,
) {
    let (output, log) = run(dir, command, input, "default", &[]);
    let mut expected = name_flags(input);
    if command == "group" {
        expected.retain(|(_, flag)| flag & (0x100 | 0x800) == 0);
    }
    assert_eq!(name_flags(&output), expected, "every record is written");
    let mut records_expected = inventory(input, true);
    if command == "group" {
        records_expected.retain(|record| !record.contains("SUPPLEMENTARY"));
    }
    assert_eq!(inventory(&output, false), records_expected, "each record is unchanged");
    let positions = positions_of(&output, name);
    assert_eq!(positions.len(), records, "{:?}", record_names(&output));
    assert!(
        positions.windows(2).all(|w| w[0] + 1 == w[1]),
        "the template's records are together: {:?}",
        record_names(&output)
    );
    let mcs = unmapped_mc(&output);
    assert_eq!(mcs[name].as_deref(), Some(mc), "{mcs:?}");
    assert!(mcs.values().all(Option::is_some), "every unmapped read has MC: {mcs:?}");
    assert_bam_sorted(&output, "template-coordinate", None);
    let joins: Vec<&str> = log.lines().filter(|line| line.contains(JOINED)).collect();
    if joined {
        assert_eq!(joins.len(), 1, "{log}");
        assert!(joins[0].contains(&format!("Joined 1 {JOINED}")), "{log}");
    } else {
        assert!(joins.is_empty(), "{log}");
    }
    assert!(!log.contains(UNMAPPED_LEFT) && !log.contains(MAPPED_LEFT), "{log}");

    for (label, extra) in [
        ("threads1", &["--threads", "1"][..]),
        ("threads4", &["--threads", "4", "--max-memory", "1"][..]),
    ] {
        let (other, _) = run(dir, command, input, label, extra);
        assert_eq!(
            read_bam_output(&other).1,
            read_bam_output(&output).1,
            "{command} {label} differs from the single-worker run"
        );
    }
}

/// A half-mapped template whose unmapped read has no `MC` is separated by `fgumi sort` from its
/// mapped mate when another template's key falls between them: the unmapped read sorts at its
/// mate's leftmost position, before a reverse mate's end (`b`, with `between` at 5005), or after
/// the start of a forward mate clipped at its start (`c`, unclipped 5' end 5998, with `mid` at
/// 5999). `group` and `dedup` join the two, as if they were next to each other, giving the
/// unmapped read its mate's `MC`: every record is written, the template's records together, in
/// template-coordinate order, and the same output whatever the threads and memory budget. Alone,
/// the unmapped read was a template the filter dropped as unmapped (14 records in, 13 out). A
/// supplementary record of the mapped read ties with it, so another sorter may place it after
/// the unmapped read or before the mapped read (`fgumi sort` keeps it after the mapped read):
/// after, it goes with the joined read; before, it does not decide which read comes first nor
/// end the wait, even when the mapped read's 5' end lies past the unmapped read's window (`b`
/// across a 100-base deletion). `dedup` keeps it (left behind, it was a template without
/// primaries, which `dedup` dropped, or it lost the unmapped read); `group` drops it.
#[rstest]
#[case::unmapped_read_first(
    &[
        half("b", false, true, 5000, "CCCC-CCCC", false),
        half("between", true, false, 5005, "ACGT-ACGT", true),
    ],
    Placement::AsSorted,
    "b",
    "10M",
)]
#[case::unmapped_read_first_its_mates_supplementary_before_the_mate(
    &[
        Half { supplementary: Some(5009), ..half("b", false, true, 5000, "CCCC-CCCC", false) },
        half("between", true, false, 5005, "ACGT-ACGT", true),
    ],
    Placement::BeforeTheMappedRead,
    "b",
    "10M",
)]
#[case::unmapped_read_first_its_mates_supplementary_before_the_mate_past_the_window(
    &[
        Half {
            cigar: "5M100D5M",
            supplementary: Some(5109),
            ..half("b", false, true, 5000, "CCCC-CCCC", false)
        },
        half("between", true, false, 5005, "ACGT-ACGT", true),
    ],
    Placement::BeforeTheMappedRead,
    "b",
    "5M100D5M",
)]
#[case::mapped_read_first(
    &[
        Half { cigar: "2S8M", ..half("c", true, false, 6000, "CCCC-CCCC", false) },
        half("mid", true, false, 5999, "ACGT-ACGT", true),
    ],
    Placement::AsSorted,
    "c",
    "2S8M",
)]
#[case::mapped_read_first_its_supplementary_after_its_mate(
    &[
        Half {
            cigar: "2S8M",
            supplementary: Some(5998),
            ..half("c", true, false, 6000, "CCCC-CCCC", false)
        },
        half("mid", true, false, 5999, "ACGT-ACGT", true),
    ],
    Placement::AfterTheTemplate,
    "c",
    "2S8M",
)]
#[case::mapped_read_first_its_supplementary_before_it(
    &[
        Half {
            cigar: "2S8M",
            supplementary: Some(5998),
            ..half("c", true, false, 6000, "CCCC-CCCC", false)
        },
        half("mid", true, false, 5999, "ACGT-ACGT", true),
    ],
    Placement::BeforeTheMappedRead,
    "c",
    "2S8M",
)]
#[case::mapped_read_first_its_mate_unplaced(
    &[
        Half { cigar: "2S8M", unmapped_rname: "*", ..half("c", true, false, 6000, "CCCC-CCCC", false) },
        half("mid", true, false, 5999, "ACGT-ACGT", true),
    ],
    Placement::AsSorted,
    "c",
    "2S8M",
)]
fn a_half_mapped_template_whose_reads_are_apart_is_joined(
    #[case] templates: &[Half],
    #[case] placement: Placement,
    #[case] apart: &str,
    #[case] mc: &str,
    #[values("group", "dedup")] command: &str,
) {
    let dir = TempDir::new().unwrap();
    let mut input = sorted(&dir, &templates_sam(templates));
    if placement != Placement::AsSorted {
        let reordered = dir.path().join("supplementary_moved.bam");
        move_supplementary(&input, &reordered, apart, placement);
        input = reordered;
    }
    let all = positions_of(&input, apart);
    let separated = all.windows(2).any(|w| w[0] + 1 != w[1]);
    assert!(separated, "the sort separates the template: {:?}", record_names(&input));
    // `group` drops the supplementary record.
    let records = if command == "group" { 2 } else { all.len() };
    assert_joined(&dir, command, &input, apart, records, mc, true);
}

/// A half-mapped template whose unmapped read (without `MC`) comes right before its mapped mate is
/// grouped with it, however far past the window the mate's 5' end lies (`b`, reverse across a
/// 100-base deletion: 5109, past 5000 plus twice the longest read), and when the unmapped read
/// has no placement of its own (`RNAME` `*`). Both used to lose the unmapped read: the mate's
/// position ended its wait before the mate could take it.
#[rstest]
#[case::past_the_window(&[
    Half { cigar: "5M100D5M", ..half("b", false, true, 5000, "CCCC-CCCC", false) },
    half("far", true, false, 9000, "ACGT-ACGT", true),
], "5M100D5M")]
#[case::unplaced(&[
    Half { unmapped_rname: "*", ..half("b", false, true, 5000, "CCCC-CCCC", false) },
    half("far", true, false, 9000, "ACGT-ACGT", true),
], "10M")]
fn a_half_mapped_template_whose_mate_comes_next_is_grouped_together(
    #[case] templates: &[Half],
    #[case] mc: &str,
    #[values("group", "dedup")] command: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = sorted(&dir, &templates_sam(templates));
    assert_eq!(positions_of(&input, "b"), [0, 1], "{:?}", record_names(&input));
    assert_eq!(read_orders(&input)[0], ("b".to_string(), true), "the unmapped read is first");
    assert_joined(&dir, command, &input, "b", 2, mc, false);
}

/// Where a test places the supplementary record of a template, which ties with its mapped read.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Placement {
    /// Where `fgumi sort` places it, right after the mapped read (or there is none).
    AsSorted,
    /// Right after the template's last primary.
    AfterTheTemplate,
    /// Right before the template's mapped read.
    BeforeTheMappedRead,
}

/// Writes `input` to `output` with the supplementary record of template `name` moved to
/// `placement`, which is not [`Placement::AsSorted`].
fn move_supplementary(input: &Path, output: &Path, name: &str, placement: Placement) {
    let (header, mut records) = read_bam_output(input);
    let of = |r: &RecordBuf| r.name().is_some_and(|n| n == name.as_bytes());
    let at = records.iter().position(|r| of(r) && r.flags().is_supplementary()).expect("present");
    let supplementary = records.remove(at);
    let to = match placement {
        Placement::AsSorted => unreachable!("a template placed as sorted moves nothing"),
        Placement::AfterTheTemplate => records.iter().rposition(of).expect("the primaries") + 1,
        Placement::BeforeTheMappedRead => {
            records.iter().position(|r| of(r) && !r.flags().is_unmapped()).expect("mapped")
        }
    };
    records.insert(to, supplementary);
    let mut writer = noodles::bam::io::Writer::new(fs::File::create(output).unwrap());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_alignment_record(&header, record).unwrap();
    }
    writer.try_finish().unwrap();
}

/// A half-mapped read whose other primary does not come in time is grouped on its own (as on
/// main), and counted in one warning of its kind, the other kind absent: the unmapped read of
/// `b`, whose reverse mate spans a 100-base deletion so ends past twice the longest read (20
/// bases) from the unmapped read's position, with `between` past that window; an unmapped read
/// (`o`) whose mapped mate is missing; and a mapped read (`c`, forward) whose unmapped mate is
/// missing. Alone, an unmapped read is a template `group` and `dedup` drop as unmapped, as on
/// main, counted in their metrics and the warning; every other record is written.
#[rstest]
#[case::window_overrun(
    &[
        Half { cigar: "5M100D5M", ..half("b", false, true, 5000, "CCCC-CCCC", false) },
        half("between", true, false, 5050, "ACGT-ACGT", true),
    ],
    None,
    Some(("b", 101)),
    UNMAPPED_LEFT,
)]
#[case::unmapped_read_whose_mate_is_missing(
    &[
        half("o", false, true, 5000, "CCCC-CCCC", false),
        half("between", true, false, 5005, "ACGT-ACGT", true),
    ],
    Some(("o", 153)),
    Some(("o", 101)),
    UNMAPPED_LEFT,
)]
#[case::mapped_read_whose_mate_is_missing(
    &[
        Half { cigar: "2S8M", ..half("c", true, false, 6000, "CCCC-CCCC", false) },
        half("mid", true, false, 5999, "ACGT-ACGT", true),
    ],
    Some(("c", 133)),
    None,
    MAPPED_LEFT,
)]
fn a_half_mapped_read_without_its_mate_in_time_is_grouped_alone(
    #[case] templates: &[Half],
    #[case] missing: Option<(&str, u16)>,
    #[case] dropped: Option<(&str, u16)>,
    #[case] warning: &str,
    #[values("group", "dedup")] command: &str,
) {
    let dir = TempDir::new().unwrap();
    let sam: String = templates_sam(templates)
        .lines()
        .filter(|line| {
            missing.is_none_or(|(name, flag)| !line.starts_with(&format!("{name}\t{flag}\t")))
        })
        .fold(String::new(), |mut sam, line| {
            writeln!(sam, "{line}").unwrap();
            sam
        });
    let input = sorted(&dir, &sam);
    assert_eq!(record_names(&input).len(), names_len(templates) - usize::from(missing.is_some()));

    let (output, log) = run(&dir, command, &input, "default", &[]);
    assert_eq!(log.matches(warning).count(), 1, "one warning of its kind: {log}");
    let other = if warning == UNMAPPED_LEFT { MAPPED_LEFT } else { UNMAPPED_LEFT };
    assert!(!log.contains(other), "no warning of the other kind: {log}");
    assert!(!log.contains("Joined"), "{log}");
    let mut expected = name_flags(&input);
    if let Some((name, flag)) = dropped {
        let at = expected.iter().position(|(n, f)| n == name && *f == flag).expect("in the input");
        expected.remove(at);
    }
    assert_eq!(name_flags(&output), expected, "{command}: the lone unmapped read alone is dropped");
    // The dropped read is the only one without its input record in the output.
    let (written, given) = (inventory(&output, false), inventory(&input, true));
    let missing: Vec<&String> = given.iter().filter(|record| !written.contains(record)).collect();
    assert_eq!(missing.len(), usize::from(dropped.is_some()), "{missing:?}");
    assert_eq!(written.len() + missing.len(), given.len(), "each record is unchanged");
    assert_bam_sorted(&output, "template-coordinate", None);
}

/// The records `templates` write: two per template.
fn names_len(templates: &[Half]) -> usize {
    templates.len() * 2
}

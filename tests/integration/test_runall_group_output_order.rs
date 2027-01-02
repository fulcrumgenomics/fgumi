//! `fgumi runall --group::output-order coordinate [--group::write-index]`: the
//! grouped BAM sorted by coordinate (and indexed) by a second sort that runs
//! beside the chain.
//!
//! The coordinate file must equal `fgumi sort --order coordinate` applied to
//! the template-coordinate side output of the same chain, its index must
//! answer region queries as the standalone sort's does, and neither may
//! perturb the main `--output`.

use std::path::{Path, PathBuf};

use fgumi_lib::sam::SamTag;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::header::record::value::map::header::tag as hd_tag;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_has_bgzf_eof;
use crate::helpers::bam_generator::{create_minimal_header, create_umi_family_at_pos, write_bam};
use crate::helpers::cli::utf8_path as p;
use crate::helpers::read_bam_output;
use crate::test_runall_command::{fgumi_with_env, run_ok, run_ok_with_env};
use crate::test_runall_group_output::{
    Aligner, Input, Runtime, assert_headers_match, compressed_body, has_aligner_pg,
};
use crate::test_sort_wiring_parity::{UNMAPPED_QUERY, bai_query_results, many_families_bam};

/// Families in the spilling input ([`many_families_bam`]): enough for every
/// sort of a chain to spill at least three chunks under [`SPILL_MEMORY`].
const FAMILIES: usize = 6_000;

/// Families in the input that makes the main sort write more runs than a
/// 96-file share holds at `--sort::max-memory 4K`.
const CONSOLIDATING_FAMILIES: usize = 60_000;

/// The `--sort::max-memory` that makes every sort of a [`FAMILIES`] chain spill.
const SPILL_MEMORY: &str = "16K";

const SORT_TO_FILTER: &[&str] = &[
    "--start-from",
    "sort",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
/// [`SORT_TO_FILTER`] keeping fully unmapped templates.
const SORT_TO_FILTER_UNMAPPED: &[&str] = &[
    "--start-from",
    "sort",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--group::allow-unmapped",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const GROUP_DUPLEX_FILTER: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "filter",
    "--consensus",
    "duplex",
    "--group::strategy",
    "paired",
    "--group::edits",
    "1",
    "--duplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const GROUP_SIMPLEX_FILTER: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const EXTRACT_TO_FILTER: &[&str] = &[
    "--start-from",
    "extract",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const EXTRACT_TO_FILTER_REALIGN: &[&str] = &[
    "--start-from",
    "extract",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
    "--realign",
];

/// The input of a case: one of the group-output suite's, a
/// [`many_families_bam`] large enough for every sort to spill, or
/// [`families_with_unplaced_bam`] (for a chain with `--group::allow-unmapped`).
#[derive(Clone, Copy, Debug)]
enum Source {
    Tg(Input),
    ManyFamilies,
    WithUnplaced,
}

/// Families of unplaced (unmapped, no position) reads in
/// [`families_with_unplaced_bam`].
const UNPLACED_FAMILIES: usize = 40;

/// [`FAMILIES`] placed two-read UMI families on `chr1` followed by
/// [`UNPLACED_FAMILIES`] families of unmapped reads with no reference or
/// position, which a coordinate sort puts last and an index returns only
/// from its unmapped query.
fn families_with_unplaced_bam(dir: &Path) -> PathBuf {
    let header = create_minimal_header("chr1", 10 * FAMILIES + 1_000);
    let umis = ["ACGT", "TGCA", "GGCC"];
    let mut records: Vec<_> = (0..FAMILIES)
        .rev()
        .flat_map(|i| {
            create_umi_family_at_pos(
                umis[i % 3],
                2,
                &format!("fam{i}"),
                "ACGTACGTACGT",
                30,
                100 + i * 10,
            )
        })
        .collect();
    for i in 0..UNPLACED_FAMILIES {
        let mut family = create_umi_family_at_pos(
            umis[i % 3],
            2,
            &format!("unplaced{i}"),
            "ACGTACGTACGT",
            30,
            1,
        );
        for record in &mut family {
            let mut b = fgumi_raw_bam::SamBuilder::new();
            b.read_name(record.read_name())
                .ref_id(-1)
                .pos(-1)
                .mapq(0)
                .flags(fgumi_raw_bam::flags::UNMAPPED)
                .sequence(b"ACGTACGTACGT")
                .qualities(&[30; 12]);
            b.add_string_tag(SamTag::RX, umis[i % 3].as_bytes());
            *record = b.build();
        }
        records.extend(family);
    }
    let path = dir.join("families_with_unplaced.bam");
    write_bam(&path, &header, &records);
    path
}

impl Source {
    /// The run's input arguments, written under `dir`, or `None` when the
    /// case needs `bwa-mem3` and none is on `PATH`.
    fn setup(self, dir: &Path, test: &str) -> Option<Vec<String>> {
        match self {
            Self::Tg(input) => input.setup(dir, test),
            Self::ManyFamilies => {
                Some(vec!["-i".to_string(), p(&many_families_bam(dir, FAMILIES)).to_string()])
            }
            Self::WithUnplaced => {
                Some(vec!["-i".to_string(), p(&families_with_unplaced_bam(dir)).to_string()])
            }
        }
    }
}

/// The sort memory a case runs at.
#[derive(Clone, Copy, Debug)]
enum Memory {
    /// The default `--sort::max-memory`.
    Default,
    /// [`SPILL_MEMORY`], with `--sort::sort-stats`; every sort must spill at
    /// least three chunks when the input is [`Source::ManyFamilies`].
    Spills,
}

/// The `--group::output` arguments asking for a coordinate-sorted, indexed
/// side output at `path`.
fn coordinate_indexed(path: &Path) -> Vec<String> {
    vec![
        "--group::output".into(),
        p(path).into(),
        "--group::output-order".into(),
        "coordinate".into(),
        "--group::write-index".into(),
    ]
}

/// Runs `runall <chain> <input> -o <output> <extra>` and returns its stderr.
fn runall(
    chain: &[&str],
    input: &[String],
    output: &Path,
    extra: &[String],
    envs: &[(&str, &str)],
    context: &str,
) -> String {
    let mut args: Vec<String> = vec!["runall".into()];
    args.extend(chain.iter().map(ToString::to_string));
    args.extend(input.iter().cloned());
    args.extend(["-o".into(), p(output).into()]);
    args.extend(extra.iter().cloned());
    let out = run_ok_with_env(&args, envs, context);
    String::from_utf8_lossy(&out.stderr).into_owned()
}

/// The sorted chunks each `Spill runs: R from C chunks` line reports, one per
/// sort that logs its diagnostics.
fn spilled_chunks_per_sort(stderr: &str) -> Vec<usize> {
    stderr
        .lines()
        .filter_map(|l| l.split_once(" from ").map(|(_, rest)| rest))
        .filter_map(|rest| rest.strip_suffix(')')?.split_once(" chunks (")?.0.parse().ok())
        .collect()
}

/// Each region query through `bai` on `bam`, answered instead by scanning the
/// file's records and keeping those that overlap the region.
fn scanned_query_results(bam: &Path, bai: &Path) -> Vec<(String, Vec<RecordBuf>)> {
    let (header, records) = read_bam_output(bam);
    bai_query_results(bam, bai)
        .into_iter()
        .map(|(region, _)| {
            let kept = records.iter().filter(|r| in_query(&header, r, &region)).cloned().collect();
            (region, kept)
        })
        .collect()
}

/// Whether `record` is in the query `name` as an index returns it: for
/// [`UNMAPPED_QUERY`] an unplaced record (no reference sequence), else a
/// placed record overlapping the region `name` parses as.
fn in_query(header: &noodles::sam::Header, record: &RecordBuf, name: &str) -> bool {
    if name == UNMAPPED_QUERY {
        return record.reference_sequence_id().is_none();
    }
    let parsed: noodles::core::Region = name.parse().expect("a query region");
    let Some(id) = record.reference_sequence_id() else { return false };
    let (record_name, _) = header.reference_sequences().get_index(id).unwrap();
    if record_name.as_slice() != parsed.name() {
        return false;
    }
    let Some(start) = record.alignment_start() else { return false };
    let end = record.alignment_end().unwrap_or(start);
    let interval = parsed.interval();
    interval.start().is_none_or(|s| end >= s) && interval.end().is_none_or(|e| start <= e)
}

/// The coordinate file equals `fgumi sort --order coordinate --write-index`
/// applied to the template-coordinate side output of the same chain: the
/// same records in the same order, a coordinate header with the side
/// output's `@SQ`/`@RG`/`@PG`, an index that answers every region query as
/// the standalone sort's and as a scan does; it passes `fgumi sort --verify`;
/// and `--output` is the same with the coordinate side output, the
/// template-coordinate one and none.
#[rstest]
#[case::sort_group_simplex(Source::ManyFamilies, SORT_TO_FILTER, false)]
#[case::unplaced_reads(Source::WithUnplaced, SORT_TO_FILTER_UNMAPPED, false)]
#[case::group_duplex_filter(Source::Tg(Input::PairedSorted), GROUP_DUPLEX_FILTER, false)]
#[case::align_chain(Source::Tg(Input::Fastq(Aligner::BwaMem3)), EXTRACT_TO_FILTER, true)]
#[case::align_chain_stand_in(Source::Tg(Input::Fastq(Aligner::StandIn)), EXTRACT_TO_FILTER, true)]
#[case::realign(Source::Tg(Input::Fastq(Aligner::BwaMem3)), EXTRACT_TO_FILTER_REALIGN, true)]
#[case::empty_input(Source::Tg(Input::Empty), GROUP_SIMPLEX_FILTER, false)]
fn coordinate_group_output_matches_a_sort_of_the_grouped_bam(
    #[case] source: Source,
    #[case] chain: &[&str],
    #[case] aligner_pg: bool,
    #[values(Runtime::OneThread, Runtime::OneThreadTraced, Runtime::FourThreads)] runtime: Runtime,
    #[values(Memory::Default, Memory::Spills)] memory: Memory,
) {
    let tmp = TempDir::new().unwrap();
    let test = "coordinate_group_output_matches_a_sort_of_the_grouped_bam";
    let Some(input) = source.setup(tmp.path(), test) else { return };
    let dir = |name: &str| tmp.path().join(name);
    let mut common: Vec<String> = vec!["--threads".into(), runtime.threads().into()];
    if let Memory::Spills = memory {
        common.extend(["--sort::max-memory".into(), SPILL_MEMORY.into()]);
        common.push("--sort::sort-stats".into());
    }
    let with = |extra: Vec<String>| [common.clone(), extra].concat();
    let context = format!("{runtime:?}, {memory:?}");

    let (tc, co) = (dir("tc.bam"), dir("co.bam"));
    runall(
        chain,
        &input,
        &dir("main_tc.bam"),
        &with(vec!["--group::output".into(), p(&tc).into()]),
        runtime.envs(),
        &format!("template-coordinate side output ({context})"),
    );
    let stderr = runall(
        chain,
        &input,
        &dir("main_co.bam"),
        &with(coordinate_indexed(&co)),
        runtime.envs(),
        &format!("coordinate side output ({context})"),
    );
    runall(
        chain,
        &input,
        &dir("main_none.bam"),
        &with(Vec::new()),
        runtime.envs(),
        &format!("no side output ({context})"),
    );
    if matches!((source, memory), (Source::ManyFamilies, Memory::Spills)) {
        let chunks = spilled_chunks_per_sort(&stderr);
        assert!(
            chunks.len() >= 2 && chunks.iter().all(|&c| c >= 3),
            "every sort spills at least three chunks: {chunks:?}\n{stderr}"
        );
    }

    // 1. The standalone sort of the template-coordinate side output.
    let standalone = dir("standalone.bam");
    run_ok(
        ["sort", "-i", p(&tc), "-o", p(&standalone), "--order", "coordinate", "--write-index"],
        "standalone fgumi sort of the template-coordinate side output",
    );
    let (co_header, co_records) = read_bam_output(&co);
    let (tc_header, tc_records) = read_bam_output(&tc);
    let (_, standalone_records) = read_bam_output(&standalone);
    assert_eq!(co_records, standalone_records, "coordinate file vs standalone sort");
    assert_has_bgzf_eof(&co);

    // 2. The same records as the template-coordinate side output.
    let key = |r: &RecordBuf| format!("{r:?}");
    let mut co_keys: Vec<String> = co_records.iter().map(key).collect();
    let mut tc_keys: Vec<String> = tc_records.iter().map(key).collect();
    co_keys.sort();
    tc_keys.sort();
    assert_eq!(co_keys, tc_keys, "the coordinate file holds the grouped records");

    // 3. The header.
    let hd = co_header.header().expect("@HD");
    let field = |tag| hd.other_fields().get(&tag).map(ToString::to_string);
    assert_eq!(field(hd_tag::SORT_ORDER).as_deref(), Some("coordinate"), "SO:coordinate");
    assert_eq!(field(hd_tag::GROUP_ORDER), None, "no GO");
    assert_eq!(field(hd_tag::SUBSORT_ORDER), None, "no SS");
    assert_eq!(co_header.reference_sequences(), tc_header.reference_sequences(), "@SQ");
    assert_eq!(co_header.read_groups(), tc_header.read_groups(), "@RG");
    assert_eq!(co_header.programs(), tc_header.programs(), "@PG");
    if aligner_pg {
        assert!(has_aligner_pg(&co_header), "aligner @PG");
    }

    // 4. The index answers every region query as the standalone sort's
    // index does, and as a scan of the file does.
    let co_bai = dir("co.bam.bai");
    let standalone_bai = dir("standalone.bam.bai");
    let queried = bai_query_results(&co, &co_bai);
    assert_eq!(queried, bai_query_results(&standalone, &standalone_bai), "index queries");
    assert_eq!(queried, scanned_query_results(&co, &co_bai), "index queries vs a scan");
    let unmapped = queried.iter().find(|(name, _)| name == UNMAPPED_QUERY).map(|(_, r)| r.len());
    if let Source::WithUnplaced = source {
        assert!(unmapped.is_some_and(|n| n > 0), "the unmapped query returns the unplaced reads");
    }

    // 5. `--output` does not depend on the side output.
    let (main_co_header, main_co) = read_bam_output(&dir("main_co.bam"));
    let (main_tc_header, main_tc) = read_bam_output(&dir("main_tc.bam"));
    let (main_none_header, main_none) = read_bam_output(&dir("main_none.bam"));
    assert_eq!(main_co, main_none, "--output with the coordinate side output");
    assert_eq!(main_tc, main_none, "--output with the template-coordinate side output");
    assert_headers_match(&main_co_header, &main_none_header);
    assert_headers_match(&main_tc_header, &main_none_header);

    // 6. The file is coordinate-sorted.
    run_ok(["sort", "-i", p(&co), "--verify", "--order", "coordinate"], "fgumi sort --verify");
}

/// `--group::compression-level` sets the coordinate file's final level only:
/// the records are the same at every level, level 0 stores the side file's
/// blocks while `--output` is deflated, unset compresses as the run's
/// `--compression-level`, and the main sort's spills do not depend on it.
#[rstest]
#[case::unset(None)]
#[case::level_0(Some("0"))]
#[case::level_9(Some("9"))]
fn coordinate_group_output_compression_level(#[case] level: Option<&str>) {
    const RUN_LEVEL: &str = "6";
    let tmp = TempDir::new().unwrap();
    let input = vec!["-i".to_string(), p(&many_families_bam(tmp.path(), FAMILIES)).to_string()];
    // Returns (side compressed body, main compressed body, side records,
    // spill lines).
    let run = |tag: &str, side_level: Option<&str>| {
        let side = tmp.path().join(format!("{tag}_side.bam"));
        let main = tmp.path().join(format!("{tag}_main.bam"));
        let mut extra = coordinate_indexed(&side);
        extra.extend(
            [
                "--threads",
                "1",
                "--compression-level",
                RUN_LEVEL,
                "--sort::max-memory",
                SPILL_MEMORY,
                "--sort::sort-stats",
                "--max-memory",
                "1M",
            ]
            .map(String::from),
        );
        if let Some(level) = side_level {
            extra.extend(["--group::compression-level".into(), level.into()]);
        }
        let stderr = runall(SORT_TO_FILTER, &input, &main, &extra, &[], tag);
        // One `Spill runs:` line per sort; the main sort's comes first. The
        // side sort's chunk count follows the gate's limits, so it varies
        // with timing, not with the level.
        let spill_lines: Vec<String> = stderr
            .lines()
            .map(|l| l.split_once("] ").map_or(l, |(_, rest)| rest))
            .filter(|l| l.starts_with("Spill runs:"))
            .map(|l| l.split(" (").next().unwrap_or(l).to_string())
            .collect();
        (compressed_body(&side), compressed_body(&main), read_bam_output(&side).1, spill_lines)
    };
    let (unset_side, unset_main, unset_records, unset_spills) = run("unset", None);
    let (side, main, records, spills) = run("case", level);
    assert!(!records.is_empty(), "the side output has records");
    assert_eq!(records, unset_records, "records do not depend on the level");
    assert!(main == unset_main, "--output does not depend on --group::compression-level");
    assert_eq!(spills.len(), 2, "both sorts log their spills: {spills:?}");
    assert_eq!(spills[0], unset_spills[0], "the main sort's spills do not depend on the level");
    match level {
        None => {
            let (explicit_side, ..) = run("explicit", Some(RUN_LEVEL));
            assert!(unset_side == explicit_side, "unset means the run's --compression-level");
        }
        Some("0") => {
            let side_types = first_deflate_block_types(&side);
            assert!(!side_types.is_empty(), "the side file has data members");
            assert!(
                side_types.iter().all(|&t| t == 0),
                "level 0 stores every block: {side_types:?}"
            );
            let main_types = first_deflate_block_types(&main);
            assert!(!main_types.is_empty(), "--output has data members");
            assert!(main_types.iter().all(|&t| t != 0), "--output is deflated: {main_types:?}");
        }
        Some(_) => {
            let (level_0_side, ..) = run("level_0", Some("0"));
            assert!(side.len() < level_0_side.len(), "level 9 is smaller than level 0");
        }
    }
}

/// The BTYPE (0 stored, 1 fixed, 2 dynamic Huffman) of the first deflate
/// block of every data member of the BGZF blocks `body`, walked by each
/// member's validated `BSIZE`; the EOF member (no data, `ISIZE` 0) is skipped.
fn first_deflate_block_types(body: &[u8]) -> Vec<u8> {
    // A BGZF member: a 12-byte gzip header, the 6-byte `BC` extra field, the
    // deflate data, then CRC32 and ISIZE (4 bytes each).
    const DEFLATE_START: usize = 18;
    let mut types = Vec::new();
    let mut at = 0;
    while at < body.len() {
        let member = &body[at..];
        let size = fgumi_bgzf::header::block_size_checked(member).expect("a BGZF member header");
        assert!(size <= member.len() && size > DEFLATE_START + 8, "a whole BGZF member at {at}");
        let isize = fgumi_bgzf::reader::uncompressed_size(&member[..size]).expect("ISIZE");
        if isize > 0 {
            // BFINAL is bit 0 of the first byte; BTYPE bits 1-2.
            types.push((member[DEFLATE_START] >> 1) & 0b11);
        }
        at += size;
    }
    types
}

/// One `Sort run limit (<label>): L bytes (upstream holds H of M)` line.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct LimitLine {
    limit: u64,
    held: u64,
    budget: u64,
}

/// The `Sort run limit (<label>)` lines of `stderr`, in order.
fn limit_lines(stderr: &str, label: &str) -> Vec<LimitLine> {
    let prefix = format!("Sort run limit ({label}): ");
    stderr
        .lines()
        .filter_map(|l| l.split_once(&prefix).map(|(_, rest)| rest))
        .map(|rest| {
            let (limit, rest) = rest.split_once(" bytes (upstream holds ").unwrap();
            let (held, rest) = rest.split_once(" of ").unwrap();
            let budget = rest.strip_suffix(')').unwrap();
            LimitLine {
                limit: limit.parse().unwrap(),
                held: held.parse().unwrap(),
                budget: budget.parse().unwrap(),
            }
        })
        .collect()
}

/// The early limit a gate over `budget` bytes gives a downstream sort.
fn early_limit(budget: u64) -> u64 {
    (budget / 16).clamp(1, 512 << 20)
}

/// The `Sort merge mode:` lines of `stderr` (`range` or `serial`), in order.
fn merge_modes(stderr: &str) -> Vec<String> {
    stderr
        .lines()
        .filter_map(|l| l.split_once("Sort merge mode: ").map(|(_, rest)| rest))
        .map(|rest| rest.split([' ', '(']).next().unwrap().to_string())
        .collect()
}

/// How the gate sizes the side sort's runs.
#[derive(Clone, Copy, Debug)]
enum GateCase {
    /// Main merges by range, spilling its last run.
    Range,
    /// `FGUMI_SORT_SERIAL_MERGE=1`: main merges serially and spills its last
    /// run because one is already on disk.
    Serial,
    /// Main holds its whole input in one run.
    SingleRunMain,
}

/// The side sort reads its run limits from the gate: each logged limit is
/// the gate's rule for one downstream sort at the memory main held when the
/// run started, and the limits never fall. When main first holds memory and
/// when it releases it depends on how far group has got, so the cases pin the
/// main merge's mode, not the order of the reads. Nor does the log show the
/// release: the side sort reads the gate only when it starts a run, so a read
/// after main's merge finishes needs a side run to start after that, which
/// depends on scheduling (with a single-run main the side sort may start its
/// only run before main's merge is done). The gate unit tests
/// (`sort::tests::gate` in `fgumi-pipeline-io`) check the release directly.
#[rstest]
#[case::range(GateCase::Range)]
#[case::serial(GateCase::Serial)]
#[case::single_run_main(GateCase::SingleRunMain)]
fn the_gate_sizes_the_side_sort(#[case] case: GateCase) {
    let tmp = TempDir::new().unwrap();
    let input = vec!["-i".to_string(), p(&many_families_bam(tmp.path(), FAMILIES)).to_string()];
    let memory = match case {
        GateCase::Range | GateCase::Serial => SPILL_MEMORY,
        GateCase::SingleRunMain => "768M",
    };
    let run = |tag: &str, side: bool, envs: &[(&str, &str)]| {
        let mut extra: Vec<String> =
            ["--threads", "4", "--sort::sort-stats", "--sort::max-memory", memory]
                .map(String::from)
                .to_vec();
        if side {
            extra.extend(coordinate_indexed(&tmp.path().join(format!("{tag}_side.bam"))));
        }
        let main = tmp.path().join(format!("{tag}_main.bam"));
        runall(SORT_TO_FILTER, &input, &main, &extra, envs, tag)
    };
    let serial: &[(&str, &str)] = &[("FGUMI_SORT_SERIAL_MERGE", "1")];
    let envs = match case {
        GateCase::Serial => serial,
        GateCase::Range | GateCase::SingleRunMain => &[],
    };
    let stderr = run("side", true, envs);
    let lines = limit_lines(&stderr, "group-output-sort");
    assert!(!lines.is_empty(), "the side sort logs its run limits:\n{stderr}");
    for line in &lines {
        let early = early_limit(line.budget);
        let rule = early.min(line.budget).max(1).max(line.budget - line.held);
        assert_eq!(line.limit, rule, "the gate's rule for one downstream sort: {line:?}");
    }
    assert!(lines.windows(2).all(|w| w[0].limit <= w[1].limit), "the limits never fall: {lines:?}");
    let modes = merge_modes(&stderr);
    match case {
        GateCase::Range => {
            assert_eq!(modes.first().map(String::as_str), Some("range"), "main: {modes:?}");
        }
        GateCase::Serial => {
            assert!(modes.iter().all(|m| m == "serial"), "{modes:?}");
            // A gated main spills its last run when one is already on disk.
            let without = run("none", false, envs);
            let main_chunks = |s: &str| spilled_chunks_per_sort(s).first().copied().unwrap();
            assert_eq!(
                main_chunks(&stderr),
                main_chunks(&without) + 1,
                "gated main spills its last run too"
            );
            // The side output does not depend on the main merge's mode.
            run("range", true, &[]);
            assert!(
                compressed_body(&tmp.path().join("side_side.bam"))
                    == compressed_body(&tmp.path().join("range_side.bam")),
                "the side output is the same under either main merge"
            );
        }
        GateCase::SingleRunMain => {
            assert!(spilled_chunks_per_sort(&stderr).iter().all(|&c| c == 0), "{stderr}");
        }
    }
}

/// `--sort::max-memory` of [`a_realign_chain_with_a_side_sort`], and in bytes.
const REALIGN_SORT_MEMORY: &str = "256MiB";
const REALIGN_SORT_MEMORY_BYTES: u64 = 256 << 20;

/// With `--realign`, the side sort and the trailing sort share the gate as two
/// downstream sorts, and `--output` is the same with and without the side
/// output; without a side output no sort reads a gate.
#[rstest]
#[case::with_a_side_sort(true)]
#[case::without_a_side_output(false)]
fn a_realign_chain_with_a_side_sort(#[case] side: bool) {
    let tmp = TempDir::new().unwrap();
    let Some(input) =
        Input::Fastq(Aligner::StandIn).setup(tmp.path(), "a_realign_chain_with_a_side_sort")
    else {
        return;
    };
    let run = |tag: &str, with_side: bool| {
        // The sorts' memory is set, not per thread, so each logged limit can
        // be checked against the sort's own cap as well as the gate's rule.
        let mut extra: Vec<String> = [
            "--threads",
            "4",
            "--sort::sort-stats",
            "--sort::max-memory",
            REALIGN_SORT_MEMORY,
            "--sort::memory-per-thread",
            "false",
        ]
        .map(String::from)
        .to_vec();
        if with_side {
            extra.extend(coordinate_indexed(&tmp.path().join(format!("{tag}_side.bam"))));
        }
        let main = tmp.path().join(format!("{tag}_main.bam"));
        let stderr = runall(EXTRACT_TO_FILTER_REALIGN, &input, &main, &extra, &[], tag);
        (stderr, read_bam_output(&main).1)
    };
    let (stderr, main) = run("case", side);
    let (_, plain) = run("plain", false);
    assert_eq!(main, plain, "--output does not depend on the side output");
    if side {
        // Each downstream sort reads its own limit at the hold it saw: the
        // gate's rule for one of two downstream sorts, at most the sort's
        // own memory limit (`--sort::max-memory`: a FASTQ source has no
        // read buffer to take out of it).
        let cap = REALIGN_SORT_MEMORY_BYTES;
        for label in ["realign-sort", "group-output-sort"] {
            let lines = limit_lines(&stderr, label);
            assert!(!lines.is_empty(), "the {label} reads the gate:\n{stderr}");
            for line in &lines {
                assert_eq!(line.budget, cap, "{label}: the gate's budget is --sort::max-memory");
                let early = early_limit(line.budget);
                let floor = early.min(line.budget / 2).max(1);
                let rule = floor.max(line.budget.saturating_sub(line.held) / 2);
                assert_eq!(
                    line.limit,
                    rule.min(cap),
                    "{label}: the rule for one of two downstream sorts, capped: {line:?}"
                );
            }
        }
    } else {
        assert!(!stderr.contains("Sort run limit ("), "no sort reads a gate:\n{stderr}");
    }
}

/// Families in [`far_mates_bam`]'s input: enough pairs for both the main and
/// the side sort to write more runs than a 96-file share at `--sort::max-memory 4K`.
const FAR_MATE_FAMILIES: usize = 30_000;

/// `families` two-pair UMI families whose mates lie half the reference apart:
/// R1 forward at `100 + 10 i`, R2 reverse `5 families + 1000` bp later, in
/// descending family order. Group emits each template's records together, so
/// the side sort's input alternates between the two halves of the reference
/// and every chunk starts a new run, which a coordinate sort must consolidate.
fn far_mates_bam(dir: &Path, families: usize) -> PathBuf {
    let offset = 5 * families + 1_000;
    let header = create_minimal_header("chr1", 16 * families + 2_000);
    let umis = ["ACGT", "TGCA", "GGCC"];
    let seq = b"ACGTACGTACGT";
    let pos = |p: usize| i32::try_from(p).unwrap();
    let mut records = Vec::new();
    for i in (0..families).rev() {
        let (r1, r2) = (100 + 10 * i, 100 + 10 * i + offset);
        let tlen = pos(r2 + seq.len() - r1);
        for k in 0..2 {
            let name = format!("far{i}_{k}");
            for (first, at, mate_at, flags, tlen) in [
                (true, r1, r2, fgumi_raw_bam::flags::MATE_REVERSE, tlen),
                (false, r2, r1, fgumi_raw_bam::flags::REVERSE, -tlen),
            ] {
                let segment = if first {
                    fgumi_raw_bam::flags::FIRST_SEGMENT
                } else {
                    fgumi_raw_bam::flags::LAST_SEGMENT
                };
                let mut b = fgumi_raw_bam::SamBuilder::new();
                b.read_name(name.as_bytes())
                    .ref_id(0)
                    .pos(pos(at - 1))
                    .mapq(60)
                    .flags(fgumi_raw_bam::flags::PAIRED | segment | flags)
                    .mate_ref_id(0)
                    .mate_pos(pos(mate_at - 1))
                    .template_length(tlen)
                    .cigar_ops(&[u32::try_from(seq.len()).unwrap() << 4])
                    .sequence(seq)
                    .qualities(&[30; 12]);
                b.add_string_tag(SamTag::RX, umis[i % 3].as_bytes());
                b.add_string_tag(SamTag::MC, b"12M");
                records.push(b.build());
            }
        }
    }
    let path = dir.join("far_mates.bam");
    write_bam(&path, &header, &records);
    path
}

/// The input of a low-limit case.
#[derive(Clone, Copy, Debug)]
enum LowLimitInput {
    /// [`many_families_bam`]: the main sort consolidates; the side sort's
    /// input arrives nearly in coordinate order, so its chunks extend one run.
    Families,
    /// [`far_mates_bam`]: the main and the side sort both consolidate, so
    /// both hold temp files (the side sort spills while main merges).
    FarMates,
    /// The stand-in aligner's FASTQ with `--realign`: too small to spill.
    StandInRealign,
}

/// The runs each `Spill runs: R from C chunks` line reports, one per sort
/// that spilled.
fn spill_runs_per_sort(stderr: &str) -> Vec<usize> {
    stderr
        .lines()
        .filter_map(|l| l.split_once("Spill runs: ")?.1.split_once(" from ")?.0.parse().ok())
        .collect()
}

/// The `Consolidating ` lines of a chain with a main sort and one sort
/// downstream of it (the side sort, or the trailing sort after realign), as
/// (the main sort's, the downstream sort's): split at the first `Sort merge
/// mode:` line, the main sort's merge. Main starts every consolidation before
/// its merge, and the downstream sort sees no input until that merge feeds
/// the stages after it, so every consolidation before the line is main's and
/// every one after it the downstream sort's.
fn consolidations_per_sort(stderr: &str) -> [usize; 2] {
    let mut counts = [0, 0];
    let mut side = false;
    for line in stderr.lines() {
        if line.contains("Sort merge mode: ") {
            side = true;
        } else if line.contains("Consolidating ") {
            counts[usize::from(side)] += 1;
        }
    }
    counts
}

/// Under a low open-file limit the sorts of one chain split the descriptors
/// and complete, writing what the same run writes at the default limit; the
/// sorts that write more runs than their share consolidate. An explicit
/// `--sort::max-temp-files` the split cannot give fails at startup and
/// creates no output.
#[cfg(unix)]
#[rstest]
#[case::side(LowLimitInput::Families, None, Some("sort 96, group-output-sort 96"))]
#[case::side_spills_too(LowLimitInput::FarMates, None, Some("sort 96, group-output-sort 96"))]
#[case::side_and_trailing(
    LowLimitInput::StandInRealign,
    None,
    Some("sort 96, group-output-sort 48, realign-sort 48")
)]
#[case::explicit_too_large(LowLimitInput::Families, Some("150"), None)]
fn descriptors_are_shared_under_a_low_limit(
    #[case] source: LowLimitInput,
    #[case] explicit: Option<&str>,
    #[case] expected: Option<&str>,
) {
    let tmp = TempDir::new().unwrap();
    let input: Vec<String> = match source {
        LowLimitInput::StandInRealign => {
            let Some(input) = Input::Fastq(Aligner::StandIn)
                .setup(tmp.path(), "descriptors_are_shared_under_a_low_limit")
            else {
                return;
            };
            input
        }
        LowLimitInput::Families => vec![
            "-i".to_string(),
            p(&many_families_bam(tmp.path(), CONSOLIDATING_FAMILIES)).to_string(),
        ],
        LowLimitInput::FarMates => {
            vec!["-i".to_string(), p(&far_mates_bam(tmp.path(), FAR_MATE_FAMILIES)).to_string()]
        }
    };
    let realign = matches!(source, LowLimitInput::StandInRealign);
    let chain = if realign { EXTRACT_TO_FILTER_REALIGN } else { SORT_TO_FILTER };
    let command = |tag: &str| -> (Vec<String>, PathBuf, PathBuf) {
        let main = tmp.path().join(format!("{tag}_main.bam"));
        let side = tmp.path().join(format!("{tag}_side.bam"));
        let mut args: Vec<String> = vec!["runall".into()];
        args.extend(chain.iter().map(ToString::to_string));
        args.extend(input.iter().cloned());
        args.extend(["-o".into(), p(&main).into()]);
        args.extend(coordinate_indexed(&side));
        args.extend(
            ["--threads", "2", "--sort::max-memory", "4K", "--sort::sort-stats"].map(String::from),
        );
        if let Some(n) = explicit {
            args.extend(["--sort::max-temp-files".into(), n.into()]);
        }
        (args, main, side)
    };
    let (args, main, side) = command("low");
    let out = fgumi_under_ulimit_256(&args);
    let stderr = String::from_utf8_lossy(&out.stderr);
    if let Some(limits) = expected {
        assert!(out.status.success(), "the run completes under ulimit -n 256:\n{stderr}");
        assert!(stderr.contains(&format!("Max temp files: {limits}")), "{stderr}");
        assert!(!stderr.contains("Too many open files"), "{stderr}");
        let consolidations = consolidations_per_sort(&stderr);
        let runs = spill_runs_per_sort(&stderr);
        match source {
            LowLimitInput::Families => {
                assert!(consolidations[0] > 0, "the main sort consolidates:\n{stderr}");
            }
            LowLimitInput::FarMates => {
                assert!(
                    runs.len() == 2 && runs.iter().all(|&r| r > 96),
                    "both sorts write more runs than their 96-file share: runs {runs:?}\n{stderr}"
                );
                for (sort, (&r, &c)) in
                    ["main", "side"].iter().zip(runs.iter().zip(&consolidations))
                {
                    assert!(
                        c > 0,
                        "the {sort} sort writes {r} runs, more than its 96-file share, and \
                         consolidates: {c} consolidations\n{stderr}"
                    );
                }
            }
            LowLimitInput::StandInRealign => {}
        }
        let (default_args, default_main, default_side) = command("default");
        run_ok(&default_args, "the same run at the default limit");
        assert_eq!(read_bam_output(&main).1, read_bam_output(&default_main).1, "--output");
        assert_eq!(read_bam_output(&side).1, read_bam_output(&default_side).1, "side");
    } else {
        assert!(!out.status.success(), "the limit cannot be honoured:\n{stderr}");
        assert!(stderr.contains("ulimit -n"), "the error says what to raise:\n{stderr}");
        assert!(!main.exists() && !side.exists(), "no output is created");
    }
}

/// Runs `fgumi <args>` under `ulimit -n 256`. The paths and arguments are
/// passed to the shell as positional parameters, never as shell source, and
/// `exec` applies the limit to fgumi itself.
#[cfg(unix)]
fn fgumi_under_ulimit_256<S: AsRef<std::ffi::OsStr>>(args: &[S]) -> std::process::Output {
    std::process::Command::new("sh")
        .args(["-c", r#"ulimit -n 256 && exec "$0" "$@""#, env!("CARGO_BIN_EXE_fgumi")])
        .args(args)
        .output()
        .unwrap()
}

/// The temp-file limit a standalone sort logs (`Max temp files: N ...`).
#[cfg(unix)]
fn standalone_temp_file_limit(stderr: &str) -> usize {
    stderr
        .lines()
        .find_map(|l| l.split_once("Max temp files: ")?.1.split([' ', '(']).next()?.parse().ok())
        .unwrap_or_else(|| panic!("no temp-file limit line:\n{stderr}"))
}

/// Without a coordinate side output, raw-read merge overlaps trailing-sort
/// ingest and consolidation. Both sorts must consolidate within one descriptor
/// budget, and produce the same records as a run at the default soft limit.
#[cfg(unix)]
#[rstest]
#[case::no_side_auto(256, false, None, Some(96))]
#[case::as_produced_auto(256, true, None, Some(96))]
#[case::explicit_peak_fits(256, false, Some("96"), Some(96))]
#[case::explicit_peak_too_large(256, false, Some("97"), None)]
#[case::auto_floor_warns(80, false, None, Some(16))]
fn realign_sorts_share_descriptors_under_a_low_limit(
    #[case] soft: usize,
    #[case] side: bool,
    #[case] explicit: Option<&str>,
    #[case] expected: Option<usize>,
) {
    let tmp = TempDir::new().unwrap();
    let input = far_mates_bam(tmp.path(), FAR_MATE_FAMILIES);
    let length = 16 * FAR_MATE_FAMILIES + 2_000;
    let reference = tmp.path().join("ref.fa");
    std::fs::write(&reference, format!(">chr1\n{}\n", "ACGT".repeat(length / 4))).unwrap();
    std::fs::write(
        reference.with_extension("dict"),
        format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{length}\n"),
    )
    .unwrap();
    std::fs::write(
        reference.with_extension("fa.fai"),
        format!("chr1\t{length}\t6\t{length}\t{}\n", length + 1),
    )
    .unwrap();
    // Fixed, far-apart placements make each coordinate-sort chunk start a new
    // run. The reads are their own reverse complement, so echoing SEQ is valid.
    let aligner = format!(
        "awk 'BEGIN {{ OFS = \"\\t\"; print \"@HD\", \"VN:1.6\"; \
         print \"@SQ\", \"SN:chr1\", \"LN:{length}\" }} \
         NR % 4 == 1 {{ name = substr($1, 2) }} NR % 4 == 2 {{ seq = $0 }} \
         NR % 4 == 0 {{ n++; cigar = length(seq) \"M\"; \
         if (n % 2) print name, 99, \"chr1\", 101, 60, cigar, \"=\", 300001, 299912, seq, $0; \
         else print name, 147, \"chr1\", 300001, 60, cigar, \"=\", 101, -299912, seq, $0 }}' \
         # {{ref}}"
    );
    let command = |tag: &str| {
        let main = tmp.path().join(format!("{tag}_main.bam"));
        let side_path = tmp.path().join(format!("{tag}_side.bam"));
        let mut args: Vec<String> = vec!["runall".into()];
        args.extend(SORT_TO_FILTER.iter().map(ToString::to_string));
        args.extend(
            [
                "--realign",
                "--ref",
                p(&reference),
                "--aligner::command",
                &aligner,
                "-i",
                p(&input),
                "-o",
                p(&main),
                "--threads",
                "2",
                "--sort::max-memory",
                "4K",
                "--sort::tmp-dir",
                p(tmp.path()),
                "--sort::sort-stats",
                "--max-memory",
                "1M",
            ]
            .map(String::from),
        );
        if side {
            args.extend(["--group::output".into(), p(&side_path).into()]);
        }
        if let Some(n) = explicit {
            args.extend(["--sort::max-temp-files".into(), n.into()]);
        }
        (args, main, side_path)
    };
    let (args, main, side_path) = command("low");
    let quoted: Vec<_> = args.iter().map(|a| format!("'{}'", a.replace('\'', "'\\''"))).collect();
    let script =
        format!("ulimit -n {soft} && exec '{}' {}", env!("CARGO_BIN_EXE_fgumi"), quoted.join(" "));
    let out = std::process::Command::new("sh").args(["-c", &script]).output().unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    let Some(limit) = expected else {
        assert!(!out.status.success(), "the peak exceeds the budget:\n{stderr}");
        for want in ["--sort::max-temp-files 97", "194", "192", "ulimit -n"] {
            assert!(stderr.contains(want), "{want} not in {stderr}");
        }
        assert!(!main.exists() && !side_path.exists(), "no output is created");
        return;
    };
    assert!(out.status.success(), "the run completes under ulimit -n {soft}:\n{stderr}");
    assert!(
        stderr.contains(&format!("Max temp files: sort {limit}, realign-sort {limit}")),
        "{stderr}"
    );
    assert_eq!(
        stderr.contains("hold 32 temp files open at once, more than the 16"),
        soft == 80,
        "floored shares warn about overrunning the budget:\n{stderr}"
    );
    let merge_start = stderr.find("Sort merge mode:").expect("raw-read merge starts");
    let merge_end =
        stderr.find("Sort merge complete: 120000 records").expect("raw-read merge ends");
    assert!(
        stderr[merge_start..merge_end].contains("Consolidating "),
        "the trailing sort consolidates while the raw-read sort merges:\n{stderr}"
    );
    assert!(!stderr.contains("os error 24"), "{stderr}");
    let runs = spill_runs_per_sort(&stderr);
    assert!(
        runs.len() == 2 && runs.iter().all(|&r| r > limit),
        "both sorts exceed their {limit}-file share: runs {runs:?}\n{stderr}"
    );
    let consolidations = consolidations_per_sort(&stderr);
    for (sort, (&r, &c)) in ["raw-read", "trailing"].iter().zip(runs.iter().zip(&consolidations)) {
        assert!(
            c > 0,
            "the {sort} sort writes {r} runs, more than its {limit}-file share, and \
             consolidates: {c} consolidations\n{stderr}"
        );
    }
    let (default_args, default_main, default_side) = command("default");
    run_ok(&default_args, "realign at the default open-file limit");
    let records = read_bam_output(&main).1;
    assert_eq!(records.len(), 2 * FAR_MATE_FAMILIES, "one consensus pair per family");
    assert_eq!(records, read_bam_output(&default_main).1, "--output");
    if side {
        assert_eq!(read_bam_output(&side_path).1, read_bam_output(&default_side).1, "side");
    }
}

/// Without realignment or a side output the chain's one sort keeps the whole
/// single-sort temp-file limit under `ulimit -n 256`, the standalone sort's:
/// it does not log a shared split, and its runs, more than the 96 a shared
/// split would give it and no more than the standalone sort's limit, are
/// merged without consolidation.
#[cfg(unix)]
#[test]
fn no_side_output_keeps_the_single_sort_limit() {
    let tmp = TempDir::new().unwrap();
    let input = many_families_bam(tmp.path(), CONSOLIDATING_FAMILIES);
    let main = tmp.path().join("main.bam");
    let standalone = fgumi_under_ulimit_256(&[
        "sort",
        "-i",
        p(&input),
        "-o",
        p(&tmp.path().join("standalone.bam")),
        "--order",
        "template-coordinate",
        "--max-memory",
        "4K",
    ]);
    let standalone_stderr = String::from_utf8_lossy(&standalone.stderr);
    assert!(standalone.status.success(), "{standalone_stderr}");
    let limit = standalone_temp_file_limit(&standalone_stderr);
    let mut args: Vec<&str> = vec!["runall"];
    args.extend(SORT_TO_FILTER);
    args.extend(["-i", p(&input), "-o", p(&main), "--threads", "2"]);
    args.extend(["--sort::max-memory", "4K", "--sort::sort-stats"]);
    let out = fgumi_under_ulimit_256(&args);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(!stderr.contains("shared from the open-file limit"), "{stderr}");
    let runs = spill_runs_per_sort(&stderr);
    assert!(
        runs.len() == 1 && runs[0] > 96 && runs[0] <= limit,
        "one sort writes more runs than a 96-file share and no more than the standalone \
         limit {limit}: {runs:?}\n{stderr}"
    );
    assert!(!stderr.contains("Consolidating "), "the sort consolidates under {limit}:\n{stderr}");
}

/// Every record of the CRAM stream `reader`, decoded slice by slice in
/// stream order (no sort repairs the order).
#[cfg(feature = "cram")]
fn cram_stream_records(mut reader: fgumi_htslib::CramReader) -> Vec<RecordBuf> {
    let header: noodles::sam::Header = reader.header_text().parse().expect("a CRAM header");
    let mut records = Vec::new();
    while let Some(slice) = reader.next_slice().expect("a CRAM slice") {
        let decoded = slice.decode().expect("a decoded slice");
        let mut framed = noodles::bam::io::Reader::from(&decoded.bytes[..]);
        for record in framed.records() {
            let record = record.expect("a framed record");
            records.push(RecordBuf::try_from_alignment_record(&header, &record).unwrap());
        }
    }
    records
}

/// One `.crai` line: reference id, alignment start and span, the
/// container's byte offset in the CRAM, and the slice's byte offset (from the
/// end of the container header) and size.
#[cfg(feature = "cram")]
#[derive(Clone, Copy, Debug)]
struct CraiEntry {
    reference: i64,
    start: i64,
    span: i64,
    container: u64,
    slice_offset: u64,
    slice_size: u64,
}

/// The entries of the gzipped `.crai` at `path`, each line of six fields.
#[cfg(feature = "cram")]
fn crai_entries(path: &Path) -> Vec<CraiEntry> {
    let mut text = String::new();
    std::io::Read::read_to_string(
        &mut flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap()),
        &mut text,
    )
    .expect("the .crai loads");
    text.lines()
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            assert_eq!(fields.len(), 6, "a .crai line of six fields: {line:?}");
            CraiEntry {
                reference: fields[0].parse().unwrap(),
                start: fields[1].parse().unwrap(),
                span: fields[2].parse().unwrap(),
                container: fields[3].parse().unwrap(),
                slice_offset: fields[4].parse().unwrap(),
                slice_size: fields[5].parse().unwrap(),
            }
        })
        .collect()
}

/// Reads a CRAM ITF8 (`max_bytes` 5) or LTF8 (`max_bytes` 9) integer from
/// `bytes` at `*at`, advancing `*at` past it.
#[cfg(feature = "cram")]
fn read_cram_varint(bytes: &[u8], at: &mut usize, max_bytes: u32) -> u64 {
    let first = bytes[*at];
    *at += 1;
    let extra = first.leading_ones().min(max_bytes - 1);
    if max_bytes == 5 && extra == 4 {
        // ITF8's fifth byte contributes only its low four bits.
        let mut value = u64::from(first & 0x0F);
        for _ in 0..3 {
            value = (value << 8) | u64::from(bytes[*at]);
            *at += 1;
        }
        value = (value << 4) | u64::from(bytes[*at] & 0x0F);
        *at += 1;
        return value;
    }
    let mut value = u64::from(first & 0xFFu8.checked_shr(extra + 1).unwrap_or(0));
    for _ in 0..extra {
        value = (value << 8) | u64::from(bytes[*at]);
        *at += 1;
    }
    value
}

/// The slices of the CRAM 3 container at byte `offset` of `cram`: each one's
/// `(offset, size)` in bytes from the end of the container header, from the
/// header's landmarks (each slice runs to the next landmark, the last to the
/// end of the container).
#[cfg(feature = "cram")]
fn container_slices(cram: &[u8], offset: u64) -> Vec<(u64, u64)> {
    assert_eq!(cram[4], 3, "a CRAM 3 file (its container headers end with a CRC32)");
    let mut at = usize::try_from(offset).unwrap();
    let length = u64::from(u32::from_le_bytes(cram[at..at + 4].try_into().unwrap()));
    at += 4;
    for _ in 0..4 {
        read_cram_varint(cram, &mut at, 5); // reference, start, span, records
    }
    for _ in 0..2 {
        read_cram_varint(cram, &mut at, 9); // record counter, bases
    }
    read_cram_varint(cram, &mut at, 5); // blocks
    let landmarks: Vec<u64> = (0..read_cram_varint(cram, &mut at, 5))
        .map(|_| read_cram_varint(cram, &mut at, 5))
        .collect();
    let mut ends: Vec<u64> = landmarks.iter().skip(1).copied().collect();
    ends.push(length);
    landmarks.iter().zip(ends).map(|(&start, end)| (start, end - start)).collect()
}

/// Whether `record` lies on reference 0 and overlaps `[start, end]` (1-based).
#[cfg(feature = "cram")]
fn overlaps(record: &RecordBuf, start: i64, end: i64) -> bool {
    let (Some(0), Some(first)) = (record.reference_sequence_id(), record.alignment_start()) else {
        return false;
    };
    let last = record.alignment_end().unwrap_or(first);
    i64::try_from(usize::from(first)).unwrap() <= end
        && i64::try_from(usize::from(last)).unwrap() >= start
}

/// A record's retained content: name, flags, position, mapping quality,
/// CIGAR, mate position, template length, bases and quality scores. Tags are
/// left out: a CRAM round trip regenerates them.
#[cfg(feature = "cram")]
fn record_key(record: &RecordBuf) -> String {
    format!(
        "{:?} {:?} {:?}:{:?} {:?} {:?} {:?}:{:?} {} {:?} {:?}",
        record.name(),
        record.flags(),
        record.reference_sequence_id(),
        record.alignment_start(),
        record.mapping_quality(),
        record.cigar(),
        record.mate_reference_sequence_id(),
        record.mate_alignment_start(),
        record.template_length(),
        record.sequence(),
        record.quality_scores(),
    )
}

/// A coordinate-sorted CRAM side output holds the BAM side output's records
/// (their content but tags: a CRAM round trip regenerates tags) in the same
/// order, read sequentially from the file; its `.crai` names, for every
/// entry, a slice of the container it points at; and the index retrieves a
/// region: decoding from the first container the index names for the
/// region returns the records a sequential scan finds there, for a region of
/// a middle container and for regions chosen from the scan alone (the first
/// and last positions reference 0's records cover, and the median record's
/// start).
#[cfg(feature = "cram")]
#[rstest]
#[case::sort_chain(Source::ManyFamilies, SORT_TO_FILTER)]
#[case::align_chain(Source::Tg(Input::Fastq(Aligner::StandIn)), EXTRACT_TO_FILTER)]
fn coordinate_group_output_cram(#[case] source: Source, #[case] chain: &[&str]) {
    let tmp = TempDir::new().unwrap();
    let Some(input) = source.setup(tmp.path(), "coordinate_group_output_cram") else {
        return;
    };
    let (bam, cram) = (tmp.path().join("co.bam"), tmp.path().join("co.cram"));
    runall(chain, &input, &tmp.path().join("main_bam.bam"), &coordinate_indexed(&bam), &[], "bam");
    runall(
        chain,
        &input,
        &tmp.path().join("main_cram.bam"),
        &coordinate_indexed(&cram),
        &[],
        "cram",
    );

    // 1. The file, read sequentially, holds the BAM side output's records in
    // its order.
    let scanned =
        cram_stream_records(fgumi_htslib::CramReader::open(&cram, None).expect("open the CRAM"));
    let bam_keys: Vec<String> = read_bam_output(&bam).1.iter().map(record_key).collect();
    assert!(!bam_keys.is_empty(), "the side output has records");
    let cram_keys: Vec<String> = scanned.iter().map(record_key).collect();
    assert_eq!(cram_keys, bam_keys, "CRAM records vs BAM records, in file order");

    // 2. The index retrieves a populated region of a middle container.
    let crai = tmp.path().join("co.cram.crai");
    assert!(crai.exists(), "the .crai is written");
    let entries = crai_entries(&crai);
    let bytes = std::fs::read(&cram).unwrap();
    for entry in &entries {
        let slices = container_slices(&bytes, entry.container);
        assert!(
            slices.contains(&(entry.slice_offset, entry.slice_size)),
            "the .crai entry {entry:?} names a slice of its container: {slices:?}"
        );
    }
    let placed: Vec<CraiEntry> = entries.iter().copied().filter(|e| e.reference == 0).collect();
    assert!(!placed.is_empty(), "the .crai indexes reference 0: {entries:?}");
    let middle = placed[placed.len() / 2];
    // From the middle record that starts inside the container's span to the
    // span's midpoint (or that record's start, if later).
    let position = |r: &RecordBuf| i64::try_from(usize::from(r.alignment_start()?)).ok();
    let starts: Vec<i64> = scanned
        .iter()
        .filter(|r| r.reference_sequence_id() == Some(0))
        .filter_map(position)
        .filter(|&at| at >= middle.start && at < middle.start + middle.span)
        .collect();
    assert!(!starts.is_empty(), "the container {middle:?} holds records");
    let start = starts[starts.len() / 2];
    let end = start.max(middle.start + middle.span / 2);
    let first_container = entries.iter().map(|e| e.container).min().unwrap();
    // The records a reader that seeks through the index finds overlapping
    // `lo..=hi` on reference 0: the file definition and header container,
    // then the containers from the first one the index names for the window
    // on (none when no entry covers it), filtered to the window.
    let to_usize = |offset: u64| usize::try_from(offset).unwrap();
    let indexed_container = |lo: i64, hi: i64| {
        placed.iter().filter(|e| e.start <= hi && e.start + e.span > lo).map(|e| e.container).min()
    };
    let query = |lo: i64, hi: i64| -> Vec<String> {
        let Some(from) = indexed_container(lo, hi) else {
            return Vec::new();
        };
        let mut stream = bytes[..to_usize(first_container)].to_vec();
        stream.extend_from_slice(&bytes[to_usize(from)..]);
        let reader = fgumi_htslib::CramReader::from_reader(
            Box::new(std::io::Cursor::new(stream)),
            "indexed query",
            None,
        )
        .expect("the indexed container offset starts a container");
        cram_stream_records(reader).iter().filter(|r| overlaps(r, lo, hi)).map(record_key).collect()
    };
    let scan = |lo: i64, hi: i64| -> Vec<String> {
        scanned.iter().filter(|r| overlaps(r, lo, hi)).map(record_key).collect()
    };
    let from = indexed_container(start, end).expect("an entry overlaps its own container's region");
    if let Source::ManyFamilies = source {
        assert!(from > first_container, "the query skips a container: {entries:?}");
    }
    // 3. Windows chosen from the sequential scan alone, not from the index:
    // the first and the last position a reference-0 record covers, and the
    // median record's start, each answered through the index as the scan
    // answers it. An entry whose span stops short of its records loses them
    // here even when its offsets name a real slice.
    // The span each reference-0 record covers (an unmapped record placed
    // beside its mate covers none).
    let spans: Vec<(i64, i64)> = scanned
        .iter()
        .filter(|r| r.reference_sequence_id() == Some(0))
        .filter_map(|r| Some((position(r)?, i64::try_from(usize::from(r.alignment_end()?)).ok()?)))
        .filter(|&(from, to)| from <= to)
        .collect();
    let first = spans.iter().map(|&(from, _)| from).min().expect("reference 0 has records");
    let last = spans.iter().map(|&(_, to)| to).max().expect("reference 0 has records");
    let middle_start = {
        let mut starts: Vec<i64> = spans.iter().map(|&(from, _)| from).collect();
        starts.sort_unstable();
        starts[starts.len() / 2]
    };
    let windows = [(start, end), (first, first), (last, last), (middle_start, middle_start)];
    for (lo, hi) in windows {
        let expected = scan(lo, hi);
        assert!(!expected.is_empty(), "the region {lo}-{hi} holds records");
        assert_eq!(query(lo, hi), expected, "the .crai query of {lo}-{hi} vs a sequential scan");
    }
}

/// Without the `cram` feature a `.cram` coordinate side output is refused.
#[cfg(not(feature = "cram"))]
#[test]
fn coordinate_group_output_cram_is_rejected_without_the_feature() {
    let tmp = TempDir::new().unwrap();
    let input = many_families_bam(tmp.path(), 30);
    let mut args: Vec<String> = vec!["runall".into()];
    args.extend(SORT_TO_FILTER.iter().map(ToString::to_string));
    args.extend(["-i".into(), p(&input).into(), "-o".into(), p(&tmp.path().join("m.bam")).into()]);
    args.extend(coordinate_indexed(&tmp.path().join("co.cram")));
    let out = fgumi_with_env(&args, &[]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "{stderr}");
    assert!(stderr.contains("requires fgumi built with `--features cram`"), "{stderr}");
}

/// How the main sort merges in a one-worker run.
#[derive(Clone, Copy, Debug)]
enum MainMerge {
    /// The merge chooses (range when eligible).
    Default,
    /// `FGUMI_SORT_SERIAL_MERGE=1`.
    Serial,
}

/// On one worker (instrumented, so the run is not fused), with spilling
/// sorts and a small queue budget that keeps the side edges full, the run
/// completes; `--output` is the run's without the side output, and the side
/// output is the four-thread run's.
#[rstest]
#[case::default_merge(MainMerge::Default)]
#[case::serial_merge(MainMerge::Serial)]
fn a_side_sort_completes_on_one_worker(#[case] merge: MainMerge) {
    let tmp = TempDir::new().unwrap();
    let input = vec!["-i".to_string(), p(&many_families_bam(tmp.path(), FAMILIES)).to_string()];
    let mut envs: Vec<(&'static str, &'static str)> = Runtime::OneThreadTraced.envs().to_vec();
    if let MainMerge::Serial = merge {
        envs.push(("FGUMI_SORT_SERIAL_MERGE", "1"));
    }
    // Spawn the run and kill it at the deadline, so a wedged side sort fails
    // the test without being left running.
    let run = |tag: &str, threads: &str, side: bool, envs: &[(&str, &str)]| {
        let mut command = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"));
        command.arg("runall").args(SORT_TO_FILTER).args(&input);
        command.args(["-o", p(&tmp.path().join(format!("{tag}_main.bam")))]);
        command.args(["--threads", threads, "--sort::max-memory", SPILL_MEMORY]);
        command.args(["--max-memory", "1M"]);
        if side {
            command.args(coordinate_indexed(&tmp.path().join(format!("{tag}_side.bam"))));
        }
        command.envs(envs.iter().copied());
        let mut child = command
            .stdout(std::process::Stdio::null())
            .stderr(std::process::Stdio::piped())
            .spawn()
            .expect("spawn fgumi runall");
        let mut child_stderr = child.stderr.take().expect("stderr piped");
        let stderr_reader = std::thread::spawn(move || {
            let mut text = String::new();
            let _ = std::io::Read::read_to_string(&mut child_stderr, &mut text);
            text
        });
        let status = crate::helpers::wait_or_kill(&mut child, std::time::Duration::from_mins(2));
        let stderr = stderr_reader.join().unwrap_or_default();
        let status = status
            .unwrap_or_else(|| panic!("{tag}: a one-worker side sort wedged (killed):\n{stderr}"));
        assert!(status.success(), "{tag} failed (status {status:?}): stderr={stderr}");
    };
    run("one", "1", true, &envs);
    run("plain", "1", false, &envs);
    run("four", "4", true, &[]);
    let path = |name: &str| tmp.path().join(name);
    assert_eq!(
        read_bam_output(&path("one_main.bam")).1,
        read_bam_output(&path("plain_main.bam")).1,
        "--output does not depend on the side output"
    );
    assert_eq!(
        read_bam_output(&path("one_side.bam")).1,
        read_bam_output(&path("four_side.bam")).1,
        "the side output does not depend on the worker count"
    );
}

/// The worker pool a traced run reports (`pool utilisation: ... across N
/// workers`).
fn pool_workers(stderr: &str) -> usize {
    stderr
        .lines()
        .find_map(|l| l.split_once(" across ")?.1.split_once(" workers")?.0.parse().ok())
        .unwrap_or_else(|| panic!("no pool line:\n{stderr}"))
}

/// A coordinate side output runs on the chain's own pool: the traced run
/// reports the same worker count with and without it. (Its steps take the
/// main sort's driver labels; the builder's
/// `side_sort_leaves_the_main_chain_alone` pins those, which the trace does
/// not print.)
#[rstest]
#[case::sort_group_simplex(Source::ManyFamilies, SORT_TO_FILTER)]
#[case::realign(Source::Tg(Input::Fastq(Aligner::StandIn)), EXTRACT_TO_FILTER_REALIGN)]
fn a_side_sort_adds_no_threads(#[case] source: Source, #[case] chain: &[&str]) {
    let tmp = TempDir::new().unwrap();
    let Some(input) = source.setup(tmp.path(), "a_side_sort_adds_no_threads") else { return };
    let envs = [("FGUMI_PIPELINE_TRACE", "summary")];
    let run = |tag: &str, side: bool| {
        let mut extra: Vec<String> = vec!["--threads".into(), "3".into()];
        if side {
            extra.extend(coordinate_indexed(&tmp.path().join(format!("{tag}_side.bam"))));
        }
        runall(chain, &input, &tmp.path().join(format!("{tag}_main.bam")), &extra, &envs, tag)
    };
    assert_eq!(pool_workers(&run("side", true)), pool_workers(&run("plain", false)));
}

/// A side output on a full device fails the run with the side write's
/// error, after the sorts spilled, and the sorts leave no spill files
/// behind.
#[cfg(target_os = "linux")]
#[test]
fn a_failed_side_sink_fails_the_run() {
    let tmp = TempDir::new().unwrap();
    let input = many_families_bam(tmp.path(), FAMILIES);
    let spill = tmp.path().join("spill");
    std::fs::create_dir(&spill).unwrap();
    let mut args: Vec<String> = vec!["runall".into()];
    args.extend(SORT_TO_FILTER.iter().map(ToString::to_string));
    args.extend(["-i".into(), p(&input).into(), "-o".into(), p(&tmp.path().join("m.bam")).into()]);
    args.extend(["--sort::tmp-dir".into(), p(&spill).into()]);
    args.extend(["--sort::max-memory".into(), SPILL_MEMORY.into(), "--sort::sort-stats".into()]);
    args.extend(
        ["--group::output", "/dev/full", "--group::output-order", "coordinate"].map(String::from),
    );
    let out = fgumi_with_env(&args, &[]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "{stderr}");
    assert!(stderr.contains("No space left on device"), "the side write fails:\n{stderr}");
    let chunks = spilled_chunks_per_sort(&stderr);
    assert!(chunks.iter().any(|&c| c > 0), "a sort spilled before the failure:\n{stderr}");
    assert_eq!(std::fs::read_dir(&spill).unwrap().count(), 0, "spill left behind:\n{stderr}");
}

/// A run that fails reading its input, after the outputs are opened, removes a
/// stale index of the coordinate side output: no `.bai` describes a file the
/// run did not finish.
#[test]
fn a_stale_index_is_removed() {
    let tmp = TempDir::new().unwrap();
    let whole = std::fs::read(many_families_bam(tmp.path(), FAMILIES)).unwrap();
    // Truncated mid-file: the header reads, a later record does not.
    let input = tmp.path().join("truncated.bam");
    std::fs::write(&input, &whole[..whole.len() / 2]).unwrap();
    let side = tmp.path().join("g.bam");
    let stale = tmp.path().join("g.bam.bai");
    std::fs::write(&stale, b"an earlier run's index").unwrap();
    let mut args: Vec<String> = vec!["runall".into()];
    args.extend(SORT_TO_FILTER.iter().map(ToString::to_string));
    args.extend(["-i".into(), p(&input).into(), "-o".into(), p(&tmp.path().join("m.bam")).into()]);
    args.extend(coordinate_indexed(&side));
    let out = fgumi_with_env(&args, &[]);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "a truncated input fails the run:\n{stderr}");
    assert!(
        stderr.contains(crate::helpers::MISSING_EOF_MARKER),
        "reading the truncated input fails the run:\n{stderr}"
    );
    assert!(side.exists(), "the side BAM was opened before the failure:\n{stderr}");
    assert!(!stale.exists(), "the stale index is removed:\n{stderr}");
}

/// The descriptors a chain with a coordinate-sorted side output keeps back
/// from its sorts' temp files. Mirrors `CHAIN_FD_RESERVE` in
/// `src/lib/pipeline/chains/builder.rs`, which is `pub(crate)` and so not
/// reachable from the integration tests; change both together.
const CHAIN_FD_RESERVE: usize = 64;

/// A stand-in aligner for `chr1` of [`write_reserve_reference`]: every
/// interleaved pair is a mapped FR pair at fixed positions, with `MC`.
const RESERVE_STAND_IN_ALIGNER: &str = "awk 'BEGIN { OFS = \"\\t\"; \
    print \"@HD\", \"VN:1.6\"; print \"@SQ\", \"SN:chr1\", \"LN:4000\"; \
    print \"@PG\", \"ID:bwa\", \"PN:bwa\", \"VN:stand-in\" } \
    NR % 4 == 1 { name = substr($1, 2) } NR % 4 == 2 { seq = $0 } \
    NR % 4 == 0 { n++; cigar = length(seq) \"M\"; \
    if (n % 2) print name, 99, \"chr1\", 101, 60, cigar, \"=\", 251, 186, seq, $0, \"MC:Z:\" cigar; \
    else print name, 147, \"chr1\", 251, 60, cigar, \"=\", 101, -186, seq, $0, \"MC:Z:\" cigar }' \
    # {ref}";

/// A 4000-bp `chr1` FASTA with its `.fai` and `.dict`.
fn write_reserve_reference(dir: &Path) -> PathBuf {
    let len = 4000;
    let mut state = 0x5eed_u64;
    let sequence: String = (0..len)
        .map(|_| {
            state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            char::from(b"ACGT"[usize::try_from(state >> 62).unwrap()])
        })
        .collect();
    let fasta = dir.join("ref.fa");
    std::fs::write(&fasta, format!(">chr1\n{sequence}\n")).unwrap();
    std::fs::write(dir.join("ref.fa.fai"), format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1))
        .unwrap();
    std::fs::write(dir.join("ref.dict"), format!("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{len}\n")).unwrap();
    fasta
}

/// A paired FASTQ of `n` templates with 4-base UMIs drawn from 64
/// molecules, 36 template bases each.
fn write_reserve_fastq(dir: &Path, n: usize) -> (PathBuf, PathBuf) {
    use std::fmt::Write as _;
    let umi =
        |i: usize| -> String { (0..4).map(|k| char::from(b"ACGT"[(i >> (2 * k)) & 3])).collect() };
    let template = "ACGTTGCAAGCTTCGAACGTTGCAAGCTTCGAACGT";
    let qual = "I".repeat(40);
    let (mut r1, mut r2) = (String::new(), String::new());
    for i in 0..n {
        let molecule = i % 64;
        writeln!(r1, "@t{i}\n{}{template}\n+\n{qual}", umi(molecule)).unwrap();
        writeln!(r2, "@t{i}\n{}{template}\n+\n{qual}", umi(molecule + 64)).unwrap();
    }
    let paths = (dir.join("r1.fq"), dir.join("r2.fq"));
    std::fs::write(&paths.0, r1).unwrap();
    std::fs::write(&paths.1, r2).unwrap();
    paths
}

/// The paths of the descriptors process `pid` has open (`/proc/<pid>/fd` on
/// Linux, `lsof` elsewhere), or `None` once it has exited.
#[cfg(unix)]
fn open_descriptors(pid: u32) -> Option<Vec<String>> {
    if cfg!(target_os = "linux") {
        let entries = std::fs::read_dir(format!("/proc/{pid}/fd")).ok()?;
        return Some(
            entries
                .filter_map(Result::ok)
                .map(|e| {
                    std::fs::read_link(e.path())
                        .map(|p| p.display().to_string())
                        .unwrap_or_default()
                })
                .collect(),
        );
    }
    let out = std::process::Command::new("lsof")
        .args(["-n", "-P", "-p", &pid.to_string(), "-F", "fn"])
        .output()
        .expect("lsof runs");
    let mut fds: Vec<String> = Vec::new();
    let mut numeric = false;
    for line in String::from_utf8_lossy(&out.stdout).lines() {
        if let Some(fd) = line.strip_prefix('f') {
            numeric = fd.parse::<u32>().is_ok();
            if numeric {
                fds.push(String::new());
            }
        } else if let Some(name) = line.strip_prefix('n')
            && numeric
            && let Some(last) = fds.last_mut()
        {
            *last = name.to_string();
        }
    }
    (!fds.is_empty()).then_some(fds)
}

/// Samples `child`'s open descriptors until it exits, as (descriptors other
/// than files under `spill_dir`, files under it) per sample, and returns its
/// exit status with the samples. Kills it and panics with its stderr (at
/// `stderr_path`) if it runs for more than 120 s.
#[cfg(unix)]
fn sample_descriptors(
    child: &mut std::process::Child,
    stderr_path: &Path,
    spill_dir: &str,
) -> (std::process::ExitStatus, Vec<(usize, usize)>) {
    let pid = child.id();
    let mut samples: Vec<(usize, usize)> = Vec::new();
    let deadline = std::time::Instant::now() + std::time::Duration::from_mins(2);
    let status = loop {
        if let Some(status) = child.try_wait().unwrap() {
            break status;
        }
        if std::time::Instant::now() > deadline {
            let _ = child.kill();
            let _ = child.wait();
            panic!(
                "the run did not finish within 120 s:\n{}",
                std::fs::read_to_string(stderr_path).unwrap_or_default()
            );
        }
        if let Some(fds) = open_descriptors(pid) {
            let spill = fds.iter().filter(|p| p.contains(spill_dir)).count();
            samples.push((fds.len() - spill, spill));
        }
        // Paces the `/proc` reads; an `lsof` call takes far longer.
        std::thread::sleep(std::time::Duration::from_millis(1));
    };
    (status, samples)
}

/// `--sort::max-temp-files` of [`the_widest_chain_fits_the_descriptor_reserve`]:
/// fixed, so the run limits the spill files are measured against do not
/// depend on the host's open-file limit.
#[cfg(unix)]
const RESERVE_TEMP_FILES: &str = "16";

/// Each sort's temp-file limit in the `Max temp files: sort A,
/// group-output-sort B, …` line of `stderr`, in order.
#[cfg(unix)]
fn temp_file_limits(stderr: &str) -> Vec<usize> {
    stderr
        .lines()
        .find_map(|l| l.split_once("Max temp files: ").map(|(_, rest)| rest))
        .and_then(|rest| rest.split_once(" (").map(|(limits, _)| limits))
        .map(|limits| {
            limits.split(", ").map(|s| s.rsplit_once(' ').unwrap().1.parse().unwrap()).collect()
        })
        .unwrap_or_default()
}

/// The widest chain the stand-in aligner allows (FASTQ through filter with
/// `--realign`, `--rejects`, `--stats`, group metrics, both side outputs, the
/// grouped one coordinate-sorted and indexed), run as a subprocess whose open
/// descriptors are sampled from outside ([`sample_descriptors`]) until it exits: at
/// every sample, the descriptors other than the spill files the sorts' run
/// limits cover (the standard streams, and any spill file open beyond those
/// limits, included) fit the chain's reserve with a quarter to spare. The
/// samples must include one with spill files open, so the sampling covered
/// the sorts' work.
#[cfg(unix)]
#[test]
fn the_widest_chain_fits_the_descriptor_reserve() {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    let spill = dir.join("spill");
    std::fs::create_dir(&spill).unwrap();
    let spill_dir = std::fs::canonicalize(&spill).unwrap().display().to_string();
    let reference = write_reserve_reference(dir);
    let (r1, r2) = write_reserve_fastq(dir, 100_000);
    let path = |name: &str| dir.join(name).display().to_string();
    let mut args: Vec<String> = [
        "runall",
        "--start-from",
        "extract",
        "--stop-after",
        "filter",
        "--consensus",
        "simplex",
        "--realign",
        "--group::strategy",
        "adjacency",
        "--simplex::min-reads",
        "1",
        "--filter::min-reads",
        "1",
        "--extract::read-structures",
        "4M+T",
        "4M+T",
        "--extract::sample",
        "s1",
        "--extract::library",
        "lib1",
        "--aligner::command",
        RESERVE_STAND_IN_ALIGNER,
        "--sort::max-memory",
        "1M",
        "--sort::max-temp-files",
        RESERVE_TEMP_FILES,
        "--sort::sort-stats",
        "--threads",
        "4",
        "--group::output-order",
        "coordinate",
        "--group::write-index",
    ]
    .map(String::from)
    .to_vec();
    args.extend(["--extract::inputs".into(), p(&r1).into(), p(&r2).into()]);
    args.extend([
        "--ref".into(),
        p(&reference).into(),
        "--sort::tmp-dir".into(),
        spill_dir.clone(),
    ]);
    for (flag, name) in [
        ("-o", "out.bam"),
        ("--rejects", "rejects.bam"),
        ("--stats", "stats.txt"),
        ("--group::metrics", "group"),
        ("--group::output", "g.bam"),
        ("--consensus::output", "c.bam"),
    ] {
        args.extend([flag.to_string(), path(name)]);
    }
    let stderr_path = dir.join("stderr.txt");
    let mut child = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(&args)
        .env("RUST_LOG", "info")
        .stdin(std::process::Stdio::null())
        .stdout(std::process::Stdio::null())
        .stderr(std::fs::File::create(&stderr_path).unwrap())
        .spawn()
        .expect("spawn fgumi");
    let (status, samples) = sample_descriptors(&mut child, &stderr_path, &spill_dir);
    let stderr = std::fs::read_to_string(&stderr_path).unwrap();
    assert!(status.success(), "the run succeeds:\n{stderr}");
    assert!(dir.join("g.bam.bai").exists(), "the side output is indexed");
    assert!(stderr.contains("Spill runs: "), "the sorts spill:\n{stderr}");
    assert!(samples.iter().any(|&(_, spill)| spill > 0), "a sample saw spill files open");
    // The sorts' run limits cover that many spill files; any open beyond
    // them (a consolidation's output, a transient reader or writer) is the
    // reserve's to cover.
    let limits = temp_file_limits(&stderr);
    assert_eq!(limits.len(), 3, "the three sorts' limits are logged:\n{stderr}");
    let covered: usize = limits.iter().sum();
    let charged = |&(other, spill): &(usize, usize)| other + spill.saturating_sub(covered);
    let peak = samples.iter().map(charged).max().unwrap();
    let ceiling = CHAIN_FD_RESERVE * 3 / 4;
    let spilling = samples.iter().filter(|&&(_, spill)| spill > 0).count();
    let peak_spill = samples.iter().map(|&(_, spill)| spill).max().unwrap();
    eprintln!(
        "peak {peak} descriptors beyond the {covered} spill files the run limits cover (ceiling \
         {ceiling}); {} samples, {spilling} with spill files open, at most {peak_spill}",
        samples.len()
    );
    assert!(
        peak <= ceiling,
        "{peak} descriptors beyond the {covered} spill files the run limits cover, over {ceiling} \
         (the reserve {CHAIN_FD_RESERVE} less a quarter); {} samples",
        samples.len()
    );
}

//! Before/after parity of every chain that wires a sort: the same command, run
//! by a baseline binary (`FGUMI_BASELINE_BIN`) and by the binary under test
//! ([`current_bin`]), must write the same outputs through the same steps.
//!
//! This is the byte-level oracle for refactors of the sort's wiring (the
//! sort-sink refactor, and later changes that promise no behaviour change):
//! it reads nothing of the code under test, only what the two binaries write.
//!
//! Each case runs both binaries from their own working directory (`before/`,
//! `after/`) with identical relative output arguments and `argv[0] = fgumi`,
//! so the `@PG CL` lines agree. When the outputs' `@PG VN`s agree (both
//! binaries built from `git archive` exports, which carry no commit hash, so
//! both stamp the bare package version) every output BAM and `.bai` must be
//! byte-identical. Otherwise (`--version` cannot tell: it omits the hash) the
//! BAMs are compared decompressed with `@PG` removed, and each `.bai` by the
//! records region queries through it return. CRAM bytes are not
//! reproducible, so a CRAM output is compared as decoded records. Both runs
//! must show the row's regime, and every BAM output must hold records.
//!
//! With `FGUMI_BASELINE_BIN` unset, each case runs the binary under test only:
//! it must succeed, show its regime, write the same records (decompressed,
//! `@PG` removed) as the same case at `--threads 1`, and pass
//! `fgumi sort --verify` for its order where the row names one. That half
//! checks determinism and order, not equality with the old wiring; the
//! existing sort suites cover the order of every sort path.

use std::path::{Path, PathBuf};

use noodles::sam::alignment::RecordBuf;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::bam_generator::{create_minimal_header, create_umi_family_at_pos, write_bam};
use crate::helpers::cutover::{
    baseline_bin, current_bin, decompressed_records_without_pg, pg_versions, run_in,
    stats_step_names,
};
use crate::helpers::zipper::zipper_inputs;
use crate::test_runall_command::{write_duplex_umi_fastq, write_unique_reference};
use crate::test_runall_group_output::{Aligner, EXTRACT_TO_SIMPLEX, Input, STAND_IN_ALIGNER};
use crate::test_sort_cutover_parity::{diverse_header, diverse_unsorted_records};

/// How much of the input the sort holds, set by its memory budget and temp-file
/// limit; checked against the run's log.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Regime {
    /// The default budget: no temporary chunk is written.
    InMemory,
    /// A budget small enough for several spill runs at every thread count.
    Spills,
    /// As `Spills`, with `--max-temp-files` at its minimum, so runs are
    /// consolidated.
    Consolidates,
}

/// Which merge the sort is allowed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Merge {
    /// The merge chooses (range mode when the run indexes allow it).
    Default,
    /// `FGUMI_SORT_SERIAL_MERGE=1`.
    Serial,
}

/// The `--max-memory` (per thread) that makes the standalone input below
/// spill at least three runs at `--threads 8` while each run stays large
/// enough for the final run to spill, so a coordinate or template-coordinate
/// sort merges by range.
const SPILL_MEMORY: &str = "200K";

/// Pairs in the standalone sort input ([`diverse_unsorted_records`]).
const STANDALONE_PAIRS: usize = 30_000;

/// The `--sort::max-memory` that makes the runall rows' raw-read sort spill.
const RUNALL_SPILL_MEMORY: &str = "16K";

/// Families in the runall sort rows' input ([`many_families_bam`]).
const FAMILIES: usize = 6_000;

/// Reads in the zipper row's input ([`zipper_inputs`]), enough for its sort
/// to spill under [`RUNALL_SPILL_MEMORY`].
const ZIPPER_READS: usize = 6_000;

/// One command run on both binaries.
struct Row {
    /// The arguments, relative to the run's working directory for outputs; the
    /// inputs are absolute paths into the shared directory.
    args: Vec<String>,
    /// The outputs to compare, relative to the run's working directory.
    outputs: &'static [&'static str],
    /// Extra environment (the merge override).
    env: Vec<(&'static str, &'static str)>,
    /// The regime the run must show, if the row names one.
    regime: Option<Regime>,
    /// The merge the row forces.
    merge: Merge,
    /// The run must log `Sort merge mode: range`.
    expect_range: bool,
    /// The run logs the sort diagnostics (`--sort-stats` or
    /// `--sort::sort-stats` is in `args`).
    sort_stats: bool,
    /// The sorts the chain wires; under [`Regime::Spills`] each must spill.
    sorts: usize,
    /// The `--order` the first output is sorted by, checked with
    /// `fgumi sort --verify`.
    verify_order: Option<String>,
}

/// The diagnostic lines the two runs must agree on, with the log prefix
/// stripped, sorted (they are logged from different threads): the
/// `Sort merge mode:` line, the spill gather's `Spill runs: R from C chunks`
/// line, and the standalone sort's `=== Summary ===` counts (`Records
/// processed:`, `Records written:`, `Spill runs:`, `Merge sources:`, and the
/// count of `Consolidations:` without its time). Every other `--sort-stats`
/// line carries a duration, a share of time or a scheduling-dependent count.
/// Found by running one binary twice on the spilling and consolidating rows
/// (the self-comparison run, `FGUMI_CURRENT_BIN` = `FGUMI_BASELINE_BIN`).
fn timing_free_diagnostics(stderr: &str) -> Vec<String> {
    const KEPT: &[&str] = &[
        "Sort merge mode:",
        "Spill runs:",
        "Records processed:",
        "Records written:",
        "Merge sources:",
        "Consolidations:",
    ];
    let mut lines: Vec<String> = stderr
        .lines()
        .map(|l| l.split_once("] ").map_or(l, |(_, rest)| rest))
        .filter(|l| KEPT.iter().any(|k| l.starts_with(k)))
        .map(|l| match l.strip_prefix("Consolidations:") {
            Some(rest) => {
                format!("Consolidations:{}", rest.split(" (").next().expect("a count"))
            }
            None => l.to_string(),
        })
        .collect();
    lines.sort();
    lines
}

/// The sorted chunks each `Spill runs: R from C chunks` line of `stderr`
/// reports as spilled, one line per sort that logs its diagnostics. Chunks,
/// not runs: a chunk that continues the previous one's order extends its run.
fn spilled_chunks_per_sort(stderr: &str) -> Vec<usize> {
    stderr
        .lines()
        .filter_map(|l| l.split_once(" from ").map(|(_, rest)| rest))
        .filter_map(|rest| rest.strip_suffix(')')?.split_once(" chunks (")?.0.parse().ok())
        .collect()
}

/// How many consolidation jobs `SpillWrite` started.
fn consolidations(stderr: &str) -> usize {
    stderr.lines().filter(|l| l.contains("spill_write] Consolidating ")).count()
}

/// Asserts that the run whose log is `stderr` happened in `row`'s regime and merge.
fn assert_regime(row: &Row, stderr: &str, context: &str) {
    match row.regime {
        Some(Regime::InMemory) => {
            let chunks = spilled_chunks_per_sort(stderr);
            assert!(
                chunks.iter().all(|&c| c == 0),
                "{context}: expected no spilled chunk, got {chunks:?}:\n{stderr}"
            );
        }
        Some(Regime::Spills) => {
            // Every sort of the chain, not only the one that spills most.
            let chunks = spilled_chunks_per_sort(stderr);
            let spilled = chunks.iter().filter(|&&c| c >= 2).count();
            assert!(
                spilled >= row.sorts,
                "{context}: expected each of {} sorts to spill >= 2 chunks, got {chunks:?}:\n{stderr}",
                row.sorts
            );
        }
        Some(Regime::Consolidates) => {
            let jobs = consolidations(stderr);
            assert!(jobs >= 1, "{context}: expected a consolidation, got {jobs}:\n{stderr}");
        }
        None => {}
    }
    if !row.sort_stats {
        return;
    }
    let merge_mode: Vec<&str> = stderr
        .lines()
        .filter_map(|l| l.split_once("] ").map(|(_, rest)| rest))
        .filter(|l| l.starts_with("Sort merge mode: "))
        .collect();
    assert!(!merge_mode.is_empty(), "{context}: no `Sort merge mode:` line:\n{stderr}");
    let spilled = matches!(row.regime, Some(Regime::Spills | Regime::Consolidates));
    if row.merge == Merge::Serial && spilled {
        assert_eq!(
            merge_mode,
            vec!["Sort merge mode: serial (forced by FGUMI_SORT_SERIAL_MERGE)"; row.sorts],
            "{context}"
        );
    }
    if row.expect_range {
        assert!(
            merge_mode.iter().all(|l| l.starts_with("Sort merge mode: range ")),
            "{context}: {merge_mode:?}"
        );
    }
}

/// Runs `bin` on `row` (at `threads`) in `dir`, asserting it exits 0; returns stderr.
fn run_row(bin: &Path, dir: &Path, row: &Row, threads: usize, context: &str) -> String {
    std::fs::create_dir_all(dir).unwrap();
    let threads = threads.to_string();
    let mut args: Vec<&str> = row.args.iter().map(String::as_str).collect();
    args.extend(["--threads", threads.as_str()]);
    let mut env = vec![("FGUMI_PIPELINE_STATS", "1"), ("RUST_LOG", "info")];
    env.extend(row.env.iter().copied());
    let out = run_in(bin, dir, &args, &env);
    let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
    assert!(
        out.status.success(),
        "{context}: `{} {}` failed:\n{stderr}",
        bin.display(),
        args.join(" ")
    );
    stderr
}

/// The records of an output, for comparison across binaries: a BAM's
/// decompressed bytes with `@PG` removed, a CRAM's decoded records.
fn comparable(path: &Path) -> Vec<u8> {
    if path.extension().is_some_and(|e| e == "cram") {
        return cram_records(path);
    }
    decompressed_records_without_pg(path)
}

/// A CRAM's records, decoded to BAM record bytes in file order.
#[cfg(feature = "cram")]
fn cram_records(path: &Path) -> Vec<u8> {
    let mut reader = fgumi_htslib::CramReader::open(path, None).unwrap();
    let mut bytes = Vec::new();
    while let Some(slice) = reader.next_slice().unwrap() {
        bytes.extend_from_slice(&slice.decode().unwrap().bytes);
    }
    bytes
}

/// Without the `cram` feature no row writes CRAM.
#[cfg(not(feature = "cram"))]
fn cram_records(path: &Path) -> Vec<u8> {
    unreachable!("no CRAM output without the cram feature: {}", path.display())
}

/// Whether the output path `name` ends in the extension `ext`.
fn has_extension(name: &str, ext: &str) -> bool {
    Path::new(name).extension().is_some_and(|e| e == ext)
}

/// Whether the output `name` is an index sidecar (`.bai`, `.crai`), compared
/// as bytes only, never as records.
fn is_index(name: &str) -> bool {
    has_extension(name, "bai") || has_extension(name, "crai")
}

/// Whether the BAM at `path` holds at least one record.
fn bam_has_records(path: &Path) -> bool {
    let mut reader = noodles::bam::io::reader::Builder.build_from_path(path).unwrap();
    reader.read_header().unwrap();
    reader.records().next().is_some()
}

/// The name [`bai_query_results`] gives its unmapped query: `*`, which no
/// reference sequence can be named, so it never reads as a region.
pub(crate) const UNMAPPED_QUERY: &str = "*";

/// What region queries through the `.bai` at `bai` return from the BAM at
/// `bam`: for each reference, the whole sequence and eight windows tiling it,
/// then the unmapped records (named [`UNMAPPED_QUERY`]), each as the region
/// and its records in order. Two indexes that agree on these index the same
/// records the same way.
pub(crate) fn bai_query_results(bam: &Path, bai: &Path) -> Vec<(String, Vec<RecordBuf>)> {
    use noodles::core::{Position, Region};
    let index = noodles::bam::bai::fs::read(bai).unwrap();
    let mut reader = noodles::bam::io::indexed_reader::Builder::default()
        .set_index(index)
        .build_from_path(bam)
        .unwrap();
    let header = reader.read_header().unwrap();
    let records = |results: &mut dyn Iterator<Item = std::io::Result<noodles::bam::Record>>| {
        results
            .map(|r| RecordBuf::try_from_alignment_record(&header, &r.unwrap()).unwrap())
            .collect::<Vec<_>>()
    };
    let mut regions = Vec::new();
    for (name, reference) in header.reference_sequences() {
        let name = name.to_string();
        let len = usize::from(reference.length());
        regions.push(Region::new(name.clone(), ..));
        let step = len.div_ceil(8).max(1);
        for start in (1..=len).step_by(step) {
            let end = (start + step - 1).min(len);
            let interval = Position::new(start).unwrap()..=Position::new(end).unwrap();
            regions.push(Region::new(name.clone(), interval));
        }
    }
    let mut out = Vec::new();
    for region in regions {
        let mut query = reader.query(&header, &region).unwrap().records();
        out.push((region.to_string(), records(&mut query)));
    }
    let mut unmapped = reader.query_unmapped().unwrap();
    out.push((UNMAPPED_QUERY.to_string(), records(&mut unmapped)));
    out
}

/// Asserts that every BAM output of `row` in `dir` holds records, and that
/// the first is sorted as `row.verify_order` says (`fgumi sort --verify`).
fn assert_outputs_sorted(bin: &Path, dir: &Path, row: &Row, context: &str) {
    for output in row.outputs.iter().filter(|o| has_extension(o, "bam")) {
        assert!(bam_has_records(&dir.join(output)), "{context}: {output} holds no record");
    }
    if let Some(order) = &row.verify_order {
        let output = row.outputs[0];
        let args = ["sort", "--verify", "-i", output, "--order", order.as_str()];
        let out = run_in(bin, dir, &args, &[]);
        assert!(
            out.status.success(),
            "{context}: {output} is not in {order} order:\n{}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

/// Runs `row` on the baseline and current binaries and asserts they agree (see
/// the module doc). Without a baseline, runs the current binary at `threads`
/// and at 1 and asserts the outputs agree.
fn assert_unchanged(root: &Path, row: &Row, threads: usize, test: &str) {
    let current = current_bin();
    let context = format!("{test} --threads {threads}");
    let Some(baseline) = baseline_bin() else {
        eprintln!(
            "SKIP baseline half of {test}: FGUMI_BASELINE_BIN is unset or does not name an \
             existing file"
        );
        let after = root.join("after");
        let stderr = run_row(&current, &after, row, threads, &context);
        assert_regime(row, &stderr, &context);
        assert_outputs_sorted(&current, &after, row, &context);
        if threads != 1 {
            let one = root.join("one_thread");
            run_row(&current, &one, row, 1, &format!("{test} --threads 1"));
            for output in row.outputs.iter().filter(|o| !is_index(o)) {
                assert_eq!(
                    comparable(&after.join(output)),
                    comparable(&one.join(output)),
                    "{context}: {output} differs from the --threads 1 run"
                );
            }
        }
        return;
    };
    let (before_dir, after_dir) = (root.join("before"), root.join("after"));
    let before = run_row(&baseline, &before_dir, row, threads, &format!("{context} (baseline)"));
    let after = run_row(&current, &after_dir, row, threads, &context);
    assert_regime(row, &before, &format!("{context} (baseline)"));
    assert_regime(row, &after, &context);
    assert_outputs_sorted(&current, &after_dir, row, &context);
    // Byte identity holds only when both stamp the same `@PG VN`.
    let versions = |dir: &Path| -> Vec<Vec<String>> {
        row.outputs
            .iter()
            .filter(|o| has_extension(o, "bam"))
            .map(|o| pg_versions(&dir.join(o)))
            .collect()
    };
    let strict = versions(&before_dir) == versions(&after_dir);
    for output in row.outputs {
        let (b, a) = (before_dir.join(output), after_dir.join(output));
        let is_cram = has_extension(output, "cram") || has_extension(output, "crai");
        if strict && !is_cram {
            assert!(
                std::fs::read(&b).unwrap() == std::fs::read(&a).unwrap(),
                "{context}: {output} is not byte-identical to the baseline's"
            );
        } else if has_extension(output, "bai") {
            let bam = |dir: &Path| dir.join(output.strip_suffix(".bai").expect("a .bai name"));
            assert_eq!(
                bai_query_results(&bam(&after_dir), &a),
                bai_query_results(&bam(&before_dir), &b),
                "{context}: {output} indexes differently"
            );
        } else if !is_index(output) {
            assert_eq!(comparable(&a), comparable(&b), "{context}: {output} differs");
        }
    }
    assert_eq!(
        stats_step_names(&after),
        stats_step_names(&before),
        "{context}: the steps the chain ran differ"
    );
    assert_eq!(
        timing_free_diagnostics(&after),
        timing_free_diagnostics(&before),
        "{context}: the sort diagnostics differ"
    );
}

/// Writes the standalone sort input (BAM, or SAM when `sam`) into `dir`.
fn standalone_input(dir: &Path, sam: bool) -> PathBuf {
    let bam = dir.join("in.bam");
    // The mapped pairs reversed, so no order (natural queryname included)
    // finds the input's chunks already in order and extends one run with them.
    // The unmapped pairs stay last: the first record must carry a cell barcode.
    let mut records = diverse_unsorted_records(STANDALONE_PAIRS);
    records[..2 * STANDALONE_PAIRS].reverse();
    write_bam(&bam, &diverse_header(), &records);
    if !sam {
        return bam;
    }
    let sam_path = dir.join("in.sam");
    let mut reader = noodles::bam::io::reader::Builder.build_from_path(&bam).unwrap();
    let header = reader.read_header().unwrap();
    let mut writer = noodles::sam::io::Writer::new(std::io::BufWriter::new(
        std::fs::File::create(&sam_path).unwrap(),
    ));
    writer.write_header(&header).unwrap();
    for record in reader.records() {
        noodles::sam::alignment::io::Write::write_alignment_record(
            &mut writer,
            &header,
            &record.unwrap(),
        )
        .unwrap();
    }
    std::io::Write::flush(writer.get_mut()).unwrap();
    sam_path
}

/// A mapped, UMI-tagged BAM of `families` two-read families at distinct
/// positions, in descending position order: the runall rows' input, large
/// enough for the raw-read sort to spill several runs under
/// [`RUNALL_SPILL_MEMORY`].
pub(crate) fn many_families_bam(dir: &Path, families: usize) -> PathBuf {
    let header = create_minimal_header("chr1", 10 * families + 1_000);
    let umis = ["ACGT", "TGCA", "GGCC"];
    let records: Vec<_> = (0..families)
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
    let path = dir.join("families.bam");
    write_bam(&path, &header, &records);
    path
}

/// The `runall` input arguments of the `--realign` row: a paired FASTQ of
/// `molecules` duplex molecules over a unique reference, aligned by the
/// stand-in aligner, enough reads for the raw-read sort to spill.
fn realign_input(dir: &Path, molecules: usize) -> Vec<String> {
    let (reference, sequence) = write_unique_reference(dir, 4000);
    let bases = ["A", "C", "G", "T"];
    let umi = |i: usize| (0..4).map(|k| bases[(i >> (2 * k)) % 4]).collect::<String>();
    let owned: Vec<(usize, String, String)> =
        (0..molecules).map(|i| ((i * 7) % 3_600, umi(i), umi(i + 97))).collect();
    let refs: Vec<(usize, &str, &str)> =
        owned.iter().map(|(p, a, b)| (*p, a.as_str(), b.as_str())).collect();
    let (r1, r2) = write_duplex_umi_fastq(dir, &sequence, &refs);
    [
        "--extract::inputs",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
        "--extract::read-structures",
        "4M+T",
        "4M+T",
        "--extract::sample",
        "s1",
        "--extract::library",
        "lib1",
        "--ref",
        reference.to_str().unwrap(),
        "--aligner::command",
        STAND_IN_ALIGNER,
    ]
    .iter()
    .map(ToString::to_string)
    .collect()
}

/// Standalone `fgumi sort`, every order × regime × thread count × merge.
#[rstest]
fn standalone_sort_is_unchanged(
    #[values("coordinate", "queryname", "queryname::natural", "template-coordinate")] order: &str,
    #[values(Regime::InMemory, Regime::Spills, Regime::Consolidates)] regime: Regime,
    #[values(1, 4, 8)] threads: usize,
    #[values(Merge::Default, Merge::Serial)] merge: Merge,
) {
    let tmp = TempDir::new().unwrap();
    let input = standalone_input(tmp.path(), false);
    let mut args: Vec<String> =
        ["sort", "-i", input.to_str().unwrap(), "-o", "out.bam", "--order", order, "--sort-stats"]
            .iter()
            .map(ToString::to_string)
            .collect();
    match regime {
        Regime::InMemory => {}
        Regime::Spills => args.extend(["--max-memory".into(), SPILL_MEMORY.into()]),
        Regime::Consolidates => args.extend([
            "--max-memory".into(),
            SPILL_MEMORY.into(),
            "--max-temp-files".into(),
            "2".into(),
        ]),
    }
    let range_order = matches!(order, "coordinate" | "template-coordinate");
    let row = Row {
        args,
        outputs: &["out.bam"],
        env: if merge == Merge::Serial { vec![("FGUMI_SORT_SERIAL_MERGE", "1")] } else { vec![] },
        regime: Some(regime),
        merge,
        expect_range: merge == Merge::Default && regime != Regime::InMemory && range_order,
        sort_stats: true,
        sorts: 1,
        verify_order: Some(order.to_string()),
    };
    let test = format!("standalone_sort_is_unchanged[{order}, {regime:?}, {merge:?}]");
    assert_unchanged(tmp.path(), &row, threads, &test);
}

/// The other chains that wire a sort, one row each.
#[derive(Clone, Copy, Debug)]
enum Caller {
    /// `fgumi sort` over SAM input, template-coordinate.
    SortSam,
    /// `fgumi sort --order coordinate --write-index` (the `.bai` too).
    SortIndex,
    /// `fgumi sort -o out.cram`.
    #[cfg(feature = "cram")]
    SortCram,
    /// `fgumi simulate mapped-reads`, sorted through a record-stream source.
    #[cfg(feature = "simulate")]
    SimulateSorted,
    /// `runall --start-from sort --stop-after group`, spilling.
    RunallSortToGroup,
    /// `runall --start-from sort --stop-after dedup`.
    RunallSortToDedup,
    /// `runall --start-from sort --stop-after filter --consensus simplex`.
    RunallSortToFilter,
    /// `runall --start-from zipper --stop-after sort`: a terminal sort that is
    /// not standalone.
    RunallZipperToSort,
    /// `runall --start-from extract --stop-after consensus` with the stand-in aligner.
    RunallExtractToSimplex,
    /// `runall --start-from extract --stop-after consensus --realign`: a
    /// raw-read sort and a trailing sort, both spilling.
    RunallRealign,
}

impl Caller {
    /// Writes the row's inputs into `dir` and returns the row.
    #[allow(clippy::too_many_lines)]
    fn row(self, dir: &Path) -> Row {
        let strings = |args: &[&str]| args.iter().map(ToString::to_string).collect::<Vec<_>>();
        let row = |args: Vec<String>, outputs, regime| Row {
            args,
            outputs,
            env: Vec::new(),
            regime,
            merge: Merge::Default,
            expect_range: false,
            sort_stats: true,
            sorts: 1,
            verify_order: None,
        };
        let families = || {
            let path = many_families_bam(dir, FAMILIES);
            vec!["-i".to_string(), path.to_str().unwrap().to_string()]
        };
        let runall = |input: Vec<String>, chain: &[&str], extra: &[&str], regime| {
            let mut args = strings(&["runall"]);
            args.extend(strings(chain));
            args.extend(input);
            args.extend(strings(&["-o", "out.bam", "--sort::sort-stats"]));
            args.extend(strings(extra));
            row(args, &["out.bam"] as &'static [&'static str], regime)
        };
        let mut built = match self {
            Self::SortSam => {
                let input = standalone_input(dir, true);
                row(
                    strings(&[
                        "sort",
                        "-i",
                        input.to_str().unwrap(),
                        "-o",
                        "out.bam",
                        "--order",
                        "template-coordinate",
                        "--sort-stats",
                    ]),
                    &["out.bam"],
                    None,
                )
            }
            Self::SortIndex => {
                let input = standalone_input(dir, false);
                row(
                    strings(&[
                        "sort",
                        "-i",
                        input.to_str().unwrap(),
                        "-o",
                        "out.bam",
                        "--order",
                        "coordinate",
                        "--write-index",
                        "--max-memory",
                        SPILL_MEMORY,
                        "--sort-stats",
                    ]),
                    &["out.bam", "out.bam.bai"],
                    Some(Regime::Spills),
                )
            }
            #[cfg(feature = "cram")]
            Self::SortCram => {
                let input = standalone_input(dir, false);
                row(
                    strings(&[
                        "sort",
                        "-i",
                        input.to_str().unwrap(),
                        "-o",
                        "out.cram",
                        "--order",
                        "coordinate",
                        "--sort-stats",
                    ]),
                    &["out.cram"],
                    None,
                )
            }
            #[cfg(feature = "simulate")]
            Self::SimulateSorted => {
                let (reference, _) = write_unique_reference(dir, 20_000);
                let mut r = row(
                    strings(&[
                        "simulate",
                        "mapped-reads",
                        "-o",
                        "out.bam",
                        "--truth",
                        "truth.tsv",
                        "--reference",
                        reference.to_str().unwrap(),
                        "--num-molecules",
                        "2000",
                        "--seed",
                        "42",
                        "--max-memory",
                        "1M",
                    ]),
                    &["out.bam"],
                    None,
                );
                r.sort_stats = false;
                r
            }
            Self::RunallSortToGroup => runall(
                families(),
                &[
                    "--start-from",
                    "sort",
                    "--stop-after",
                    "group",
                    "--group::strategy",
                    "adjacency",
                ],
                &["--sort::max-memory", RUNALL_SPILL_MEMORY],
                Some(Regime::Spills),
            ),
            Self::RunallSortToDedup => {
                runall(families(), &["--start-from", "sort", "--stop-after", "dedup"], &[], None)
            }
            Self::RunallSortToFilter => runall(
                families(),
                &[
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
                ],
                &[],
                None,
            ),
            Self::RunallZipperToSort => {
                let inputs = zipper_inputs(dir, ZIPPER_READS);
                row(
                    strings(&[
                        "runall",
                        "--start-from",
                        "zipper",
                        "--stop-after",
                        "sort",
                        "-i",
                        inputs.mapped.to_str().unwrap(),
                        "--unmapped",
                        inputs.unmapped.to_str().unwrap(),
                        "--ref",
                        inputs.reference.to_str().unwrap(),
                        "-o",
                        "out.bam",
                        "--sort::merge-threads",
                        "1",
                        "--sort::sort-stats",
                    ]),
                    &["out.bam"],
                    None,
                )
            }
            Self::RunallExtractToSimplex => {
                let input = Input::Fastq(Aligner::StandIn).setup(dir, "sort_callers_are_unchanged");
                runall(
                    input.expect("the stand-in aligner needs no tool"),
                    EXTRACT_TO_SIMPLEX,
                    &[],
                    None,
                )
            }
            Self::RunallRealign => runall(
                realign_input(dir, 1_200),
                // Stopping after consensus, not filter: the filter rejects
                // every consensus read of this input, which would leave the
                // trailing sort nothing to sort.
                &[
                    "--start-from",
                    "extract",
                    "--stop-after",
                    "consensus",
                    "--consensus",
                    "simplex",
                    "--realign",
                    "--group::strategy",
                    "adjacency",
                    "--simplex::min-reads",
                    "1",
                ],
                &["--sort::max-memory", RUNALL_SPILL_MEMORY],
                Some(Regime::Spills),
            ),
        };
        built.verify_order = match self {
            Self::SortSam => Some("template-coordinate".to_string()),
            Self::SortIndex => Some("coordinate".to_string()),
            _ => None,
        };
        if matches!(self, Self::RunallRealign) {
            built.sorts = 2;
        }
        built
    }
}

/// Every other caller of the sort wiring, at one and four threads.
#[rstest]
#[case::sort_sam(Caller::SortSam)]
#[case::sort_index(Caller::SortIndex)]
#[cfg_attr(feature = "cram", case::sort_cram(Caller::SortCram))]
#[cfg_attr(feature = "simulate", case::simulate_sorted(Caller::SimulateSorted))]
#[case::runall_sort_to_group(Caller::RunallSortToGroup)]
#[case::runall_sort_to_dedup(Caller::RunallSortToDedup)]
#[case::runall_sort_to_filter(Caller::RunallSortToFilter)]
#[case::runall_zipper_to_sort(Caller::RunallZipperToSort)]
#[case::runall_extract_to_simplex(Caller::RunallExtractToSimplex)]
#[case::runall_realign(Caller::RunallRealign)]
fn sort_callers_are_unchanged(#[case] caller: Caller, #[values(1, 4)] threads: usize) {
    let tmp = TempDir::new().unwrap();
    let row = caller.row(tmp.path());
    assert_unchanged(tmp.path(), &row, threads, &format!("sort_callers_are_unchanged[{caller:?}]"));
}

/// The fused `runall` rows with every sort spilling (`--sort::max-memory`
/// [`RUNALL_SPILL_MEMORY`]), under the default and the serial merge: each
/// sort of the chain, the `--realign` trailing sort included, spills, and
/// merges the spilled runs as before.
#[rstest]
#[case::runall_sort_to_group(Caller::RunallSortToGroup)]
#[case::runall_sort_to_dedup(Caller::RunallSortToDedup)]
#[case::runall_sort_to_filter(Caller::RunallSortToFilter)]
#[case::runall_zipper_to_sort(Caller::RunallZipperToSort)]
#[case::runall_extract_to_simplex(Caller::RunallExtractToSimplex)]
#[case::runall_realign(Caller::RunallRealign)]
fn fused_sort_callers_spill_unchanged(
    #[case] caller: Caller,
    #[values(Merge::Default, Merge::Serial)] merge: Merge,
    #[values(1, 4)] threads: usize,
) {
    let tmp = TempDir::new().unwrap();
    let mut row = caller.row(tmp.path());
    if matches!(caller, Caller::RunallExtractToSimplex) {
        // Its row's two molecules never spill: the `--realign` row's input.
        row.args = ["runall"]
            .iter()
            .chain(EXTRACT_TO_SIMPLEX)
            .map(ToString::to_string)
            .chain(realign_input(tmp.path(), 1_200))
            .chain(["-o", "out.bam", "--sort::sort-stats"].map(String::from))
            .collect();
    }
    if !row.args.iter().any(|a| a == "--sort::max-memory") {
        row.args.extend(["--sort::max-memory".to_string(), RUNALL_SPILL_MEMORY.to_string()]);
    }
    row.regime = Some(Regime::Spills);
    row.merge = merge;
    if merge == Merge::Serial {
        row.env.push(("FGUMI_SORT_SERIAL_MERGE", "1"));
    }
    let test = format!("fused_sort_callers_spill_unchanged[{caller:?}, {merge:?}]");
    assert_unchanged(tmp.path(), &row, threads, &test);
}

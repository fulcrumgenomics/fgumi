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
//! BAMs are compared decompressed with only fgumi's `@PG VN`s normalized (a
//! missing, extra or otherwise changed `@PG` record, another program's version
//! included, still differs), and each `.bai` by the records region queries
//! through it return. CRAM bytes are not reproducible, so a CRAM output is
//! compared as its decoded header (fgumi's `@PG VN`s normalized) and decoded
//! records. Both runs must show the row's regime, and every BAM output must
//! hold records.
//!
//! With `FGUMI_BASELINE_BIN` unset, each case runs the binary under test only
//! (set, it must name an existing file, or the case fails):
//! it must succeed, show its regime, write the same records (decompressed,
//! `@PG` removed: its `CL` names the thread count) as the same case at
//! `--threads 1`, and pass
//! `fgumi sort --verify` for its order where the row names one (a CRAM
//! output: coordinate order and `SO:coordinate` in its header). That half
//! checks determinism and order, not equality with the old wiring; the
//! existing sort suites cover the order of every sort path. Either way, the
//! first output must hold the records the row's generated input says it
//! should ([`Identity`]), and every `.bai` must locate every record of its
//! BAM.

use std::ffi::OsString;
use std::path::{Path, PathBuf};

use fgumi_raw_bam::flags::{FIRST_SEGMENT, LAST_SEGMENT};
use noodles::sam::alignment::RecordBuf;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::bam_generator::{create_minimal_header, create_umi_family_at_pos, write_bam};
use crate::helpers::cutover::{
    current_bin, decompressed_records_with_pg_versions_normalized, decompressed_records_without_pg,
    normalize_pg_versions, pg_versions, run_in, stats_step_names, strip_pg_lines,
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

/// Duplex molecules in the `--realign` row's input ([`realign_input`]).
const REALIGN_MOLECULES: usize = 1_200;

/// The `FGUMI_BASELINE_BIN` the parity cases compare against, from the
/// variable's value `var`: `None` when it is unset; an error naming the path
/// when it is set but names no existing file, so a typo fails the case
/// instead of silently dropping the baseline comparison.
fn resolve_baseline(var: Option<OsString>) -> Result<Option<PathBuf>, String> {
    let Some(var) = var else { return Ok(None) };
    let path = PathBuf::from(var);
    if path.is_file() {
        Ok(Some(path))
    } else {
        Err(format!("FGUMI_BASELINE_BIN={} does not name an existing file", path.display()))
    }
}

/// [`resolve_baseline`] of the environment's `FGUMI_BASELINE_BIN`.
///
/// # Panics
///
/// Panics if the variable is set but names no existing file.
fn configured_baseline() -> Option<PathBuf> {
    resolve_baseline(std::env::var_os("FGUMI_BASELINE_BIN")).unwrap_or_else(|e| panic!("{e}"))
}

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
    /// Which records the first output must hold, known from the row's
    /// generated input rather than from either binary's output.
    identity: Identity,
}

/// The records a row's first output must hold, derived from the fixture the
/// row generated: the oracle that catches a deterministic wrong record (one
/// duplicated, another dropped) that keeps the record count, the order and
/// agreement across thread counts.
enum Identity {
    /// Exactly the records of this BAM, byte for byte, in any order (a sort
    /// only permutes its input).
    SameRecords(PathBuf),
    /// Records with exactly these [`read_key`]s (read name and segment), as
    /// a multiset: R1 written twice in place of R1 and R2 differs.
    Reads(Vec<(Vec<u8>, u16)>),
    /// Records with exactly the read names of the truth TSV at this path
    /// (relative to the run's directory), each once as the first segment and
    /// once as the last.
    #[cfg(feature = "simulate")]
    TruthNames(&'static str),
    /// Consensus reads with exactly these [`ConsensusKey`]s, as a multiset.
    Consensus(Vec<ConsensusKey>),
}

/// What identifies a consensus read independently of how the caller names
/// it: the UMI of the source molecule (`RX`), the segment
/// (`FIRST_SEGMENT`/`LAST_SEGMENT` bits) and, when the row's input gives each
/// molecule its own bases, the read's bases.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct ConsensusKey {
    umi: Vec<u8>,
    segment: u16,
    bases: Option<Vec<u8>>,
}

/// The first/last-segment bits of a record's flags.
fn segment(record: &[u8]) -> u16 {
    fgumi_raw_bam::RawRecordView::new(record).flags() & (FIRST_SEGMENT | LAST_SEGMENT)
}

/// A record's read name and segment.
fn read_key(record: &[u8]) -> (Vec<u8>, u16) {
    (fgumi_raw_bam::read_name(record).to_vec(), segment(record))
}

/// The [`read_key`]s of the BAM at `path`, for a row whose output must hold
/// its records under another encoding (parsed from SAM, or CRAM-regenerated
/// tags).
fn read_keys(path: &Path) -> Identity {
    Identity::Reads(output_records(path).iter().map(|r| read_key(r)).collect())
}

/// The record bodies (no `block_size`) of the BAM or CRAM output at `path`,
/// in file order.
fn output_records(path: &Path) -> Vec<Vec<u8>> {
    if path.extension().is_some_and(|e| e == "cram") {
        let framed = cram_records(path);
        let mut records = Vec::new();
        let mut rest = framed.as_slice();
        while !rest.is_empty() {
            let (len, tail) = rest.split_at(4);
            let len = usize::try_from(u32::from_le_bytes(len.try_into().unwrap())).unwrap();
            records.push(tail[..len].to_vec());
            rest = &tail[len..];
        }
        return records;
    }
    let (mut reader, _) = fgumi_bam_io::create_raw_bam_reader(path, 1).unwrap();
    let mut record = fgumi_raw_bam::RawRecord::default();
    let mut records = Vec::new();
    while reader.read_record(&mut record).unwrap() != 0 {
        records.push(AsRef::<[u8]>::as_ref(&record).to_vec());
    }
    records
}

/// Asserts that the output at `path` (of a run in `dir`) holds the records
/// `identity` names. `dir` is read only for `Identity::TruthNames`
/// (feature `simulate`).
#[cfg_attr(not(feature = "simulate"), allow(unused_variables))]
fn assert_identity(identity: &Identity, dir: &Path, path: &Path, context: &str) {
    let records = output_records(path);
    let name = path.display();
    match identity {
        Identity::SameRecords(input) => {
            let mut want = output_records(input);
            let mut got = records;
            want.sort();
            got.sort();
            assert!(got == want, "{context}: {name} does not hold exactly the input's records");
        }
        Identity::Reads(keys) => {
            let mut want = keys.clone();
            let mut got: Vec<_> = records.iter().map(|r| read_key(r)).collect();
            want.sort();
            got.sort();
            assert!(
                got == want,
                "{context}: {name} does not hold exactly the expected (read name, segment)s"
            );
        }
        #[cfg(feature = "simulate")]
        Identity::TruthNames(truth) => {
            let text = std::fs::read_to_string(dir.join(truth)).unwrap();
            let mut want: Vec<(Vec<u8>, u16)> = text
                .lines()
                .skip(1)
                .map(|l| l.split('\t').next().expect("a read name").as_bytes().to_vec())
                .flat_map(|n| [(n.clone(), FIRST_SEGMENT), (n, LAST_SEGMENT)])
                .collect();
            let mut got: Vec<_> = records.iter().map(|r| read_key(r)).collect();
            want.sort();
            got.sort();
            assert!(
                got == want,
                "{context}: {name} does not hold each truth read name once as R1 and once as R2"
            );
        }
        Identity::Consensus(keys) => {
            let with_bases = keys.iter().any(|k| k.bases.is_some());
            let mut want = keys.clone();
            let mut got: Vec<ConsensusKey> = records
                .iter()
                .map(|r| ConsensusKey {
                    umi: fgumi_raw_bam::find_string_tag_in_record(r, fgumi_raw_bam::SamTag::RX)
                        .unwrap_or_else(|| panic!("{context}: {name}: a record without RX"))
                        .to_vec(),
                    segment: segment(r),
                    bases: with_bases.then(|| fgumi_raw_bam::extract_sequence(r)),
                })
                .collect();
            want.sort();
            got.sort();
            if got != want {
                let missing: Vec<_> = want.iter().filter(|k| !got.contains(k)).take(5).collect();
                let extra: Vec<_> = got.iter().filter(|k| !want.contains(k)).take(5).collect();
                panic!(
                    "{context}: {name} holds {} consensus reads, not the {} expected; \
                     missing (first 5): {missing:?}; unexpected (first 5): {extra:?}",
                    got.len(),
                    want.len()
                );
            }
        }
    }
}

/// Asserts that the `.bai` at `bai` locates every record of the BAM at
/// `bam`, in file order: each reference's records by a whole-reference
/// query (in header order), then the unplaced unmapped records.
fn assert_bai_locates_every_record(bam: &Path, bai: &Path, context: &str) {
    use fgumi_raw_bam::indexed_reader::IndexedRawBamReader;
    let index = noodles::bam::bai::fs::read(bai)
        .unwrap_or_else(|e| panic!("{context}: {} does not parse: {e}", bai.display()));
    let mut reader = IndexedRawBamReader::from_path(bam, index).unwrap();
    let header = reader.read_header().unwrap();
    let names: Vec<String> = header.reference_sequences().keys().map(ToString::to_string).collect();
    let mut located = Vec::new();
    for name in names {
        let region: noodles::core::Region = name.parse().unwrap();
        for record in reader.query(&header, &region).unwrap() {
            located.push(AsRef::<[u8]>::as_ref(&record.unwrap()).to_vec());
        }
    }
    for record in reader.query_unmapped().unwrap() {
        located.push(AsRef::<[u8]>::as_ref(&record.unwrap()).to_vec());
    }
    assert!(
        located == output_records(bam),
        "{context}: {} does not locate every record of {}",
        bai.display(),
        bam.display()
    );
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

/// The header and records of an output, for comparison across binaries
/// given the same arguments: a BAM's decompressed bytes with fgumi's `@PG VN`s
/// normalized (any other `@PG` difference, a missing record included, still
/// differs), a CRAM's decoded header text (likewise normalized) followed by
/// its decoded records.
fn comparable(path: &Path) -> Vec<u8> {
    if path.extension().is_some_and(|e| e == "cram") {
        let mut bytes = normalize_pg_versions(&cram_header_text(path)).into_bytes();
        bytes.extend(cram_records(path));
        return bytes;
    }
    decompressed_records_with_pg_versions_normalized(path)
}

/// As [`comparable`], but with the `@PG` lines removed: for comparing two
/// runs of one binary whose arguments (`--threads`) differ, so whose `@PG
/// CL`s necessarily differ.
fn comparable_across_arguments(path: &Path) -> Vec<u8> {
    if path.extension().is_some_and(|e| e == "cram") {
        let mut bytes = strip_pg_lines(&cram_header_text(path)).into_bytes();
        bytes.extend(cram_records(path));
        return bytes;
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

/// A CRAM's decoded SAM header text.
#[cfg(feature = "cram")]
fn cram_header_text(path: &Path) -> String {
    fgumi_htslib::CramReader::open(path, None).unwrap().header_text().to_string()
}

/// Without the `cram` feature no row writes CRAM.
#[cfg(not(feature = "cram"))]
fn cram_records(path: &Path) -> Vec<u8> {
    unreachable!("no CRAM output without the cram feature: {}", path.display())
}

/// Without the `cram` feature no row writes CRAM.
#[cfg(not(feature = "cram"))]
fn cram_header_text(path: &Path) -> String {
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

/// Asserts that every BAM output of `row` in `dir` holds records, that the
/// first holds the records `row.identity` names and is sorted as
/// `row.verify_order` says (`fgumi sort --verify`), that every CRAM output's
/// decoded records are in coordinate order and its header says so
/// (`@HD SO:coordinate`), and that every `.bai` locates every record of its
/// BAM.
fn assert_outputs_sorted(bin: &Path, dir: &Path, row: &Row, context: &str) {
    for output in row.outputs.iter().filter(|o| has_extension(o, "cram")) {
        let path = dir.join(output);
        assert_coordinate_order(&output_records(&path), &format!("{context}: {output}"));
        let header = cram_header_text(&path);
        let hd = header.lines().find(|l| l.starts_with("@HD")).unwrap_or_default();
        assert!(
            hd.split('\t').any(|field| field == "SO:coordinate"),
            "{context}: {output}'s header does not say SO:coordinate: {hd:?}"
        );
    }
    for output in row.outputs.iter().filter(|o| has_extension(o, "bam")) {
        assert!(bam_has_records(&dir.join(output)), "{context}: {output} holds no record");
    }
    assert_identity(&row.identity, dir, &dir.join(row.outputs[0]), context);
    for output in row.outputs.iter().filter(|o| has_extension(o, "bai")) {
        let bam = dir.join(output.strip_suffix(".bai").expect("a .bai name"));
        assert_bai_locates_every_record(&bam, &dir.join(output), context);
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

/// Asserts that `records` (BAM record bytes, no length prefix) hold at least
/// one record and are in coordinate order: by reference index, then position,
/// with unplaced records (reference index -1) last.
fn assert_coordinate_order(records: &[Vec<u8>], context: &str) {
    assert!(!records.is_empty(), "{context}: no record");
    let key = |record: &[u8]| {
        let field = |at: usize| i32::from_le_bytes(record[at..at + 4].try_into().unwrap());
        // `-1` (unplaced) as `u32::MAX` sorts after every reference.
        (field(0).cast_unsigned(), field(4).cast_unsigned())
    };
    if let Some(i) = records.windows(2).position(|pair| key(&pair[1]) < key(&pair[0])) {
        panic!(
            "{context}: record {} ({:?}) sorts before record {i} ({:?})",
            i + 1,
            key(&records[i + 1]),
            key(&records[i])
        );
    }
}

/// Runs `row` on the baseline and current binaries and asserts they agree (see
/// the module doc). Without a baseline, runs the current binary at `threads`
/// and at 1 and asserts the outputs agree.
fn assert_unchanged(root: &Path, row: &Row, threads: usize, test: &str) {
    let current = current_bin();
    let context = format!("{test} --threads {threads}");
    let Some(baseline) = configured_baseline() else {
        eprintln!("SKIP baseline half of {test}: FGUMI_BASELINE_BIN is unset");
        let after = root.join("after");
        let stderr = run_row(&current, &after, row, threads, &context);
        assert_regime(row, &stderr, &context);
        assert_outputs_sorted(&current, &after, row, &context);
        if threads != 1 {
            let one = root.join("one_thread");
            run_row(&current, &one, row, 1, &format!("{test} --threads 1"));
            for output in row.outputs.iter().filter(|o| !is_index(o)) {
                assert_eq!(
                    comparable_across_arguments(&after.join(output)),
                    comparable_across_arguments(&one.join(output)),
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

/// The UMIs of [`many_families_bam`]'s families, by family index modulo 3.
const FAMILY_UMIS: [&str; 3] = ["ACGT", "TGCA", "GGCC"];

/// The `len` base-4 digits of `n`, least significant first, as bases.
fn base4(n: usize, len: usize) -> String {
    const BASES: [char; 4] = ['A', 'C', 'G', 'T'];
    (0..len).map(|k| BASES[(n >> (2 * k)) % 4]).collect()
}

/// The bases of every read of family `i` of [`many_families_bam`]: distinct
/// per family, so each family's consensus read is identified by its bases.
fn family_bases(i: usize) -> String {
    base4(i, 12)
}

/// A mapped, UMI-tagged BAM of `families` two-read families at distinct
/// positions, in descending position order: the runall rows' input, large
/// enough for the raw-read sort to spill several runs under
/// [`RUNALL_SPILL_MEMORY`]. Family `i` is `fam{i}_0` and `fam{i}_1`, UMI
/// `FAMILY_UMIS[i % 3]`, bases [`family_bases`]`(i)`.
pub(crate) fn many_families_bam(dir: &Path, families: usize) -> PathBuf {
    let header = create_minimal_header("chr1", 10 * families + 1_000);
    let records: Vec<_> = (0..families)
        .rev()
        .flat_map(|i| {
            create_umi_family_at_pos(
                FAMILY_UMIS[i % 3],
                2,
                &format!("fam{i}"),
                &family_bases(i),
                30,
                100 + i * 10,
            )
        })
        .collect();
    let path = dir.join("families.bam");
    write_bam(&path, &header, &records);
    path
}

/// A 7-base UMI for `n` < 4096: six base-4 digits and their sum modulo 4,
/// so two distinct codes differ in at least two bases and `adjacency` never
/// merges them.
fn umi_code(n: usize) -> String {
    assert!(n < 4096, "{n} needs more than six base-4 digits");
    let digits: usize = (0..6).map(|k| (n >> (2 * k)) % 4).sum();
    format!("{}{}", base4(n, 6), base4(digits % 4, 1))
}

/// The R1 and R2 UMIs of the `--realign` row's molecule `i`: codes from
/// disjoint ranges, so no strand's paired UMI (`a-b`, or `b-a` for the other
/// strand) is within one edit of another's.
fn realign_umis(i: usize) -> (String, String) {
    (umi_code(i), umi_code(i + 2048))
}

/// The `runall` input arguments of the `--realign` row: a paired FASTQ of
/// `molecules` duplex molecules ([`realign_umis`]) over a unique reference,
/// aligned by the stand-in aligner, enough reads for the raw-read sort to
/// spill.
fn realign_input(dir: &Path, molecules: usize) -> Vec<String> {
    let (reference, sequence) = write_unique_reference(dir, 4000);
    let owned: Vec<(usize, String, String)> = (0..molecules)
        .map(|i| {
            let (a, b) = realign_umis(i);
            ((i * 7) % 3_600, a, b)
        })
        .collect();
    let refs: Vec<(usize, &str, &str)> =
        owned.iter().map(|(p, a, b)| (*p, a.as_str(), b.as_str())).collect();
    let (r1, r2) = write_duplex_umi_fastq(dir, &sequence, &refs);
    [
        "--extract::inputs",
        r1.to_str().unwrap(),
        r2.to_str().unwrap(),
        "--extract::read-structures",
        "7M+T",
        "7M+T",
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
        identity: Identity::SameRecords(input.clone()),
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
            identity: Identity::Reads(Vec::new()),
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
                realign_input(dir, REALIGN_MOLECULES),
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
        // A CRAM output's coordinate order is checked on its decoded records
        // (`assert_outputs_sorted`): `fgumi sort --verify` reads BAM only.
        built.verify_order = match self {
            Self::SortSam | Self::RunallZipperToSort => Some("template-coordinate".to_string()),
            Self::SortIndex | Self::RunallRealign => Some("coordinate".to_string()),
            _ => None,
        };
        if matches!(self, Self::RunallRealign) {
            built.sorts = 2;
        }
        built.identity = self.identity(dir);
        built
    }
}

impl Caller {
    /// The records the row's first output must hold, from the inputs
    /// [`Self::row`] wrote into `dir`.
    fn identity(self, dir: &Path) -> Identity {
        let names = |names: Vec<String>| {
            Identity::Reads(names.into_iter().map(|n| (n.into_bytes(), 0)).collect())
        };
        // `many_families_bam`'s two fragment reads per family.
        let family_reads = || {
            names((0..FAMILIES).flat_map(|i| [format!("fam{i}_0"), format!("fam{i}_1")]).collect())
        };
        // A consensus pair (R1 and R2) for each strand of each duplex
        // molecule `(r1_umi, r2_umi)`: strand A carries `r1_umi-r2_umi`,
        // strand B `r2_umi-r1_umi`, and `adjacency` keeps the two apart.
        let duplex_pairs = |umis: Vec<(String, String)>| {
            Identity::Consensus(
                umis.iter()
                    .flat_map(|(a, b)| [format!("{a}-{b}"), format!("{b}-{a}")])
                    .flat_map(|umi| {
                        [FIRST_SEGMENT, LAST_SEGMENT].map(|segment| ConsensusKey {
                            umi: umi.clone().into_bytes(),
                            segment,
                            bases: None,
                        })
                    })
                    .collect(),
            )
        };
        match self {
            // Parsed from SAM, so compared by name and segment rather than bytes.
            Self::SortSam => read_keys(&dir.join("in.bam")),
            Self::SortIndex => Identity::SameRecords(dir.join("in.bam")),
            // CRAM regenerates `MD`/`NM`, so compared by name and segment.
            #[cfg(feature = "cram")]
            Self::SortCram => read_keys(&dir.join("in.bam")),
            #[cfg(feature = "simulate")]
            Self::SimulateSorted => Identity::TruthNames("truth.tsv"),
            // Grouping and duplicate marking keep every read.
            Self::RunallSortToGroup | Self::RunallSortToDedup => family_reads(),
            // One fragment consensus read per family (each family is one
            // molecule), with the family's UMI and bases.
            Self::RunallSortToFilter => Identity::Consensus(
                (0..FAMILIES)
                    .map(|i| ConsensusKey {
                        umi: FAMILY_UMIS[i % 3].as_bytes().to_vec(),
                        segment: 0,
                        bases: Some(family_bases(i).into_bytes()),
                    })
                    .collect(),
            ),
            // `zipper_inputs`' fragment reads, each once.
            Self::RunallZipperToSort => {
                names((0..ZIPPER_READS).map(|i| format!("read{i:06}")).collect())
            }
            // `Input::Fastq`'s two duplex molecules.
            Self::RunallExtractToSimplex => duplex_pairs(
                [("AAAA", "CCCC"), ("GGGG", "TTTT")]
                    .map(|(a, b)| (a.to_string(), b.to_string()))
                    .to_vec(),
            ),
            // The stand-in aligner places every read, so every molecule of
            // `realign_input` yields its consensus pairs.
            Self::RunallRealign => duplex_pairs((0..REALIGN_MOLECULES).map(realign_umis).collect()),
        }
    }
}

/// `FGUMI_BASELINE_BIN` unset drops the baseline comparison; set, it must
/// name an existing file, else the case fails naming the path.
#[rstest]
#[case::unset(None, Ok(false))]
#[case::existing(Some("CURRENT"), Ok(true))]
#[case::missing(
    Some("/no/such/fgumi"),
    Err("FGUMI_BASELINE_BIN=/no/such/fgumi does not name an existing file")
)]
fn resolve_baseline_fails_on_a_missing_configured_file(
    #[case] var: Option<&str>,
    #[case] expected: Result<bool, &str>,
) {
    let current = current_bin();
    let var = var.map(|v| if v == "CURRENT" { current.clone().into_os_string() } else { v.into() });
    let resolved = resolve_baseline(var);
    assert_eq!(
        resolved.as_ref().map(Option::is_some).map_err(String::as_str),
        expected,
        "{resolved:?}"
    );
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
            .chain(realign_input(tmp.path(), REALIGN_MOLECULES))
            .chain(["-o", "out.bam", "--sort::sort-stats"].map(String::from))
            .collect();
        row.identity = Caller::RunallRealign.identity(tmp.path());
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

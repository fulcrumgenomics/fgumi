//! `fgumi runall --group::output`: the grouped (MI-tagged) BAM written at the
//! group boundary of a fused chain while the reads stream on to consensus.
//!
//! The side output must equal what `runall --stop-after group` writes for the
//! same upstream stages (records in order, and the header except the `@PG`
//! command line), and it must not perturb the main `--output`.

use std::io::Read as _;
use std::path::{Path, PathBuf};

use noodles::sam::alignment::RecordBuf;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::{assert_bam_sorted, assert_has_bgzf_eof};
use crate::helpers::bam_generator::{
    create_minimal_header, create_umi_family_at_pos, ungrouped_duplex_read_pair, write_bam,
};
use crate::helpers::cli::utf8_path as p;
use crate::helpers::read_bam_output;
use crate::helpers::{build_aligner_index, bwa_mem3_or_skip};
use crate::test_group_command::{write_library_named_unknown_bam, write_one_mate_cell_bam};
use crate::test_runall_command::{
    fgumi_with_env, run_ok, run_ok_with_env, write_duplex_umi_fastq, write_unique_reference,
};

/// A stand-in aligner for [`write_unique_reference`]'s `chr1` (no index
/// needed): it reports every interleaved pair as a mapped FR pair at fixed
/// positions, with `MC`, and its header carries a `bwa` `@PG` and an `@CO`, so
/// an align chain runs, and carries the aligner's header provenance, without
/// a real aligner on `PATH`.
pub(crate) const STAND_IN_ALIGNER: &str = "awk 'BEGIN { OFS = \"\\t\"; \
    print \"@HD\", \"VN:1.6\"; print \"@SQ\", \"SN:chr1\", \"LN:4000\"; \
    print \"@PG\", \"ID:bwa\", \"PN:bwa\", \"VN:stand-in\"; \
    print \"@CO\", \"stand-in aligner header\" } \
    NR % 4 == 1 { name = substr($1, 2) } NR % 4 == 2 { seq = $0 } \
    NR % 4 == 0 { n++; cigar = length(seq) \"M\"; \
    if (n % 2) print name, 99, \"chr1\", 101, 60, cigar, \"=\", 251, 186, seq, $0, \"MC:Z:\" cigar; \
    else print name, 147, \"chr1\", 251, 60, cigar, \"=\", 101, -186, seq, $0, \"MC:Z:\" cigar }' \
    # {ref}";

/// A small mapped, UMI-tagged BAM with three families at distinct positions,
/// out of template-coordinate order so `sort` has work to do.
pub(crate) fn unsorted_bam(dir: &Path) -> PathBuf {
    let header = create_minimal_header("chr1", 10_000);
    let mut records = Vec::new();
    records.extend(create_umi_family_at_pos("ACGT", 3, "fam_a", "ACGTACGTACGT", 30, 800));
    records.extend(create_umi_family_at_pos("TGCA", 3, "fam_b", "TGCATGCATGCA", 30, 200));
    records.extend(create_umi_family_at_pos("GGCC", 3, "fam_c", "GGCCGGCCGGCC", 30, 500));
    let path = dir.join("unsorted.bam");
    write_bam(&path, &header, &records);
    path
}

/// A mapped, UMI-tagged BAM of 300 families at distinct positions, in
/// descending position order: more position groups than one group batch
/// holds, so the side branch sees several batches.
pub(crate) fn many_positions_bam(dir: &Path) -> PathBuf {
    let header = create_minimal_header("chr1", 100_000);
    let umis = ["ACGT", "TGCA", "GGCC"];
    let records: Vec<_> = (0..300usize)
        .rev()
        .flat_map(|i| {
            create_umi_family_at_pos(
                umis[i % 3],
                2,
                &format!("fam{i}"),
                "ACGTACGTACGT",
                30,
                100 + i * 50,
            )
        })
        .collect();
    let path = dir.join("many_positions.bam");
    write_bam(&path, &header, &records);
    path
}

/// A template-coordinate-sorted BAM of two duplex molecules (three pairs per
/// strand), the input of a `--group::strategy paired` duplex chain.
pub(crate) fn paired_sorted_bam(dir: &Path) -> PathBuf {
    let header = create_minimal_header("chr1", 10_000);
    let mut records = Vec::new();
    for (molecule, start) in [("m1", 1_000), ("m2", 4_000)] {
        for i in 0..3 {
            for (strand, b_strand) in [("a", false), ("b", true)] {
                let name = format!("{molecule}_{strand}{i}");
                let umi = if b_strand { "CCCC-AAAA" } else { "AAAA-CCCC" };
                let (r1, r2) =
                    ungrouped_duplex_read_pair(&name, umi, "ACGTACGTAC", 30, start, b_strand);
                records.extend([r1, r2]);
            }
        }
    }
    let unsorted = dir.join("paired_unsorted.bam");
    write_bam(&unsorted, &header, &records);
    let sorted = dir.join("paired_sorted.bam");
    run_ok(["sort", "-i", p(&unsorted), "-o", p(&sorted)], "fixture setup: fgumi sort");
    sorted
}

/// A BAM with a header (template-coordinate, as group expects) and no records.
pub(crate) fn empty_bam(dir: &Path) -> PathBuf {
    let path = dir.join("empty.bam");
    write_bam(&path, &create_minimal_header("chr1", 10_000), &[]);
    path
}

/// The header a side output must share with the reference BAM: the whole
/// `@HD` record (`VN`, `SO`, `GO`, `SS` and any other field), `@SQ`, `@RG`, the
/// `@PG` records (the same IDs in the same order, with the same fields;
/// [`read_bam_output`] has already normalized their command lines) and the
/// `@CO` lines.
pub(crate) fn assert_headers_match(actual: &noodles::sam::Header, expected: &noodles::sam::Header) {
    assert_eq!(actual.header(), expected.header(), "@HD differs");
    assert_eq!(actual.reference_sequences(), expected.reference_sequences(), "@SQ differs");
    assert_eq!(actual.read_groups(), expected.read_groups(), "@RG differs");
    assert_eq!(
        actual.programs().as_ref().keys().collect::<Vec<_>>(),
        expected.programs().as_ref().keys().collect::<Vec<_>>(),
        "@PG IDs or their order differ"
    );
    assert_eq!(actual.programs(), expected.programs(), "@PG fields differ (CL aside)");
    assert_eq!(actual.comments(), expected.comments(), "@CO differs");
}

/// Whether `header` carries an `@PG` written by the aligner (`ID` or `PN`
/// naming bwa).
pub(crate) fn has_aligner_pg(header: &noodles::sam::Header) -> bool {
    use noodles::sam::header::record::value::map::program::tag::NAME;
    header.programs().as_ref().iter().any(|(id, program)| {
        id.starts_with(b"bwa")
            || program.other_fields().get(&NAME).is_some_and(|name| name.starts_with(b"bwa"))
    })
}

/// Which aligner an [`Input::Fastq`] chain runs.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Aligner {
    /// [`STAND_IN_ALIGNER`]: always available.
    StandIn,
    /// A real `bwa-mem3` (skipped when it is not on `PATH`, unless
    /// `FGUMI_BWA_MEM3_REQUIRE_TOOLS` is set).
    BwaMem3,
}

/// The run's input, and the arguments that point `runall` at it.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Input {
    /// [`unsorted_bam`], via `-i`.
    Unsorted,
    /// [`many_positions_bam`], via `-i`.
    ManyPositions,
    /// [`paired_sorted_bam`], via `-i`.
    PairedSorted,
    /// [`write_one_mate_cell_bam`], via `-i`.
    OneMateCell,
    /// [`write_library_named_unknown_bam`], via `-i`.
    LibraryNamedUnknown,
    /// [`empty_bam`], via `-i`.
    Empty,
    /// A paired FASTQ of two duplex molecules over a unique reference
    /// (`--extract::inputs`, `--ref`, `--aligner::command`).
    Fastq(Aligner),
}

impl Input {
    /// Writes the input under `dir` and returns its `runall` arguments, or
    /// `None` when it needs `bwa-mem3` and none is on `PATH` (the skip notice
    /// names `test`, the calling test).
    pub(crate) fn setup(self, dir: &Path, test: &str) -> Option<Vec<String>> {
        let input = |path: PathBuf| Some(vec!["-i".to_string(), p(&path).to_string()]);
        match self {
            Self::Unsorted => input(unsorted_bam(dir)),
            Self::ManyPositions => input(many_positions_bam(dir)),
            Self::PairedSorted => input(paired_sorted_bam(dir)),
            Self::OneMateCell => {
                let path = dir.join("one_mate_cell.bam");
                write_one_mate_cell_bam(&path);
                input(path)
            }
            Self::LibraryNamedUnknown => {
                let path = dir.join("library_named_unknown.bam");
                write_library_named_unknown_bam(&path);
                input(path)
            }
            Self::Empty => input(empty_bam(dir)),
            Self::Fastq(aligner) => {
                let (reference, sequence) = write_unique_reference(dir, 4000);
                let command = match aligner {
                    Aligner::StandIn => STAND_IN_ALIGNER.to_string(),
                    Aligner::BwaMem3 => {
                        if !bwa_mem3_or_skip(test) {
                            return None;
                        }
                        build_aligner_index(&reference, "bwa-mem3");
                        "bwa-mem3 mem -p {ref} /dev/stdin".to_string()
                    }
                };
                let molecules = [(500usize, "AAAA", "CCCC"), (2000usize, "GGGG", "TTTT")];
                let (r1, r2) = write_duplex_umi_fastq(dir, &sequence, &molecules);
                let args = [
                    "--extract::inputs",
                    p(&r1),
                    p(&r2),
                    "--extract::read-structures",
                    "4M+T",
                    "4M+T",
                    "--extract::sample",
                    "s1",
                    "--extract::library",
                    "lib1",
                    "--ref",
                    p(&reference),
                    "--aligner::command",
                    &command,
                ];
                Some(args.iter().map(ToString::to_string).collect())
            }
        }
    }
}

/// The runtime a case requests; each label names the request, not the
/// driver that ends up running it.
///
/// - `OneThread`: `--threads 1`. This runs the fused single-thread driver
///   only on a chain with no detached step: a chain with a sort (its spill
///   writer) or a subprocess aligner is detached, so it falls back to a
///   one-worker pool (`should_fuse_single_thread`).
/// - `OneThreadTraced`: `--threads 1` with pipeline tracing on, which declines
///   fusing, so it always runs a one-worker pool.
/// - `FourThreads`: `--threads 4`, a four-worker pool.
///
/// In [`group_output_matches_stop_after_group`] only the `group_start`,
/// `one_mate_cell_barcode` and `empty_input_group_start` cases (no sort, no
/// aligner) run the tee on the fused driver at `OneThread`.
#[derive(Clone, Copy, Debug)]
pub(crate) enum Runtime {
    OneThread,
    OneThreadTraced,
    FourThreads,
}

impl Runtime {
    /// The `--threads` value the runtime requests.
    pub(crate) fn threads(self) -> &'static str {
        match self {
            Self::OneThread | Self::OneThreadTraced => "1",
            Self::FourThreads => "4",
        }
    }

    /// `FGUMI_PIPELINE_TRACE` turns instrumentation on, and
    /// `should_fuse_single_thread` declines fusing when it is on.
    pub(crate) fn envs(self) -> &'static [(&'static str, &'static str)] {
        match self {
            Self::OneThreadTraced => &[("FGUMI_PIPELINE_TRACE", "summary")],
            Self::OneThread | Self::FourThreads => &[],
        }
    }
}

/// What a case checks beyond record and header identity with its reference.
#[derive(Clone, Copy, Debug, Default)]
struct Checks {
    /// The reference has no records (otherwise it must have some).
    empty: bool,
    /// The aligner's `@PG` is in the side output and the reference. (The main
    /// output is a consensus BAM, whose header carries no input `@PG`; that it
    /// is unchanged by the side output is checked for every case.)
    aligner_pg: bool,
    /// Every side record carries `rw`.
    realign_window: bool,
    /// Standalone `fgumi group` arguments whose output must also equal the side output.
    standalone_group: Option<&'static [&'static str]>,
}

const SORT_TO_SIMPLEX: &[&str] = &[
    "--start-from",
    "sort",
    "--stop-after",
    "consensus",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
];
const SORT_TO_GROUP: &[&str] =
    &["--start-from", "sort", "--stop-after", "group", "--group::strategy", "adjacency"];
const GROUP_TO_SIMPLEX: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "consensus",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
];
const GROUP_ONLY: &[&str] =
    &["--start-from", "group", "--stop-after", "group", "--group::strategy", "adjacency"];
pub(crate) const EXTRACT_TO_SIMPLEX: &[&str] = &[
    "--start-from",
    "extract",
    "--stop-after",
    "consensus",
    "--consensus",
    "simplex",
    "--group::strategy",
    "adjacency",
    "--simplex::min-reads",
    "1",
];
const EXTRACT_TO_GROUP: &[&str] =
    &["--start-from", "extract", "--stop-after", "group", "--group::strategy", "adjacency"];

/// The side output equals `--stop-after group` on the same upstream chain, is in
/// template-coordinate order, ends with a BGZF EOF block, and leaves the main
/// `--output` unchanged, on every runtime.
#[rstest]
#[case::sort_start(Input::Unsorted, SORT_TO_SIMPLEX, SORT_TO_GROUP, Checks::default())]
#[case::sort_start_many_batches(
    Input::ManyPositions,
    SORT_TO_SIMPLEX,
    SORT_TO_GROUP,
    Checks::default()
)]
#[case::group_start(
    Input::PairedSorted,
    &["--start-from", "group", "--stop-after", "filter", "--consensus", "duplex",
      "--group::strategy", "paired", "--group::edits", "1", "--duplex::min-reads", "1",
      "--filter::min-reads", "1"],
    &["--start-from", "group", "--stop-after", "group", "--group::strategy", "paired",
      "--group::edits", "1"],
    Checks { standalone_group: Some(&["--strategy", "paired", "--edits", "1"]), ..Checks::default() },
)]
#[case::one_mate_cell_barcode(Input::OneMateCell, GROUP_TO_SIMPLEX, GROUP_ONLY, Checks::default())]
#[case::library_named_unknown_sort_start(
    Input::LibraryNamedUnknown,
    SORT_TO_SIMPLEX,
    SORT_TO_GROUP,
    Checks::default()
)]
#[case::align_chain(
    Input::Fastq(Aligner::StandIn),
    EXTRACT_TO_SIMPLEX,
    EXTRACT_TO_GROUP,
    Checks { aligner_pg: true, ..Checks::default() },
)]
#[case::align_chain_bwa_mem3(
    Input::Fastq(Aligner::BwaMem3),
    EXTRACT_TO_SIMPLEX,
    EXTRACT_TO_GROUP,
    Checks { aligner_pg: true, ..Checks::default() },
)]
#[case::realign(
    Input::Fastq(Aligner::StandIn),
    &["--start-from", "extract", "--stop-after", "filter", "--consensus", "simplex", "--realign",
      "--group::strategy", "adjacency", "--simplex::min-reads", "1", "--filter::min-reads", "1"],
    &["--start-from", "extract", "--stop-after", "group", "--group::strategy", "adjacency",
      "--group::realign-window", "true"],
    Checks { aligner_pg: true, realign_window: true, ..Checks::default() },
)]
#[case::empty_input(Input::Empty, SORT_TO_SIMPLEX, SORT_TO_GROUP, Checks { empty: true, ..Checks::default() })]
#[case::empty_input_group_start(
    Input::Empty,
    GROUP_TO_SIMPLEX,
    GROUP_ONLY,
    Checks { empty: true, ..Checks::default() },
)]
fn group_output_matches_stop_after_group(
    #[case] input: Input,
    #[case] fused: &[&str],
    #[case] reference: &[&str],
    #[case] checks: Checks,
    #[values(Runtime::OneThread, Runtime::OneThreadTraced, Runtime::FourThreads)] runtime: Runtime,
) {
    let tmp = TempDir::new().unwrap();
    let Some(input_args) = input.setup(tmp.path(), "group_output_matches_stop_after_group") else {
        return;
    };
    let side = tmp.path().join("side.bam");
    let main = tmp.path().join("main.bam");
    let plain = tmp.path().join("plain.bam");
    let expected = tmp.path().join("expected_grouped.bam");

    let run = |chain: &[&str], output: &Path, extra: &[&str], context: &str| {
        let mut args: Vec<String> = vec!["runall".into()];
        args.extend(chain.iter().map(ToString::to_string));
        args.extend(input_args.iter().cloned());
        args.extend(["-o".into(), p(output).into(), "--threads".into(), runtime.threads().into()]);
        args.extend(extra.iter().map(ToString::to_string));
        run_ok_with_env(&args, runtime.envs(), &format!("{context} ({runtime:?})"));
    };
    run(fused, &main, &["--group::output", p(&side)], "runall with --group::output");
    run(fused, &plain, &[], "runall without --group::output");
    run(reference, &expected, &[], "runall --stop-after group");

    let (side_header, side_records) = read_bam_output(&side);
    let (expected_header, expected_records) = read_bam_output(&expected);
    assert_eq!(expected_records.is_empty(), checks.empty, "reference record count");
    assert_eq!(side_records, expected_records, "side output records");
    assert_headers_match(&side_header, &expected_header);
    assert_has_bgzf_eof(&side);
    assert_bam_sorted(&side, "template-coordinate", Some("mi,cb"));

    let (main_header, main_records) = read_bam_output(&main);
    let (plain_header, plain_records) = read_bam_output(&plain);
    assert_eq!(main_records, plain_records, "--group::output must not change --output");
    assert_headers_match(&main_header, &plain_header);

    if checks.aligner_pg {
        assert!(has_aligner_pg(&side_header), "aligner @PG missing from the side output");
        assert!(has_aligner_pg(&expected_header), "aligner @PG missing from the reference");
    }
    if checks.realign_window {
        let rw = fgumi_lib::sam::SamTag::RW.to_noodles_tag();
        assert!(
            side_records.iter().all(|r: &RecordBuf| r.data().get(&rw).is_some()),
            "every side record carries rw"
        );
    }
    if let Some(group_args) = checks.standalone_group {
        let standalone = tmp.path().join("standalone_grouped.bam");
        let mut args = vec!["group", &input_args[0], &input_args[1], "-o", p(&standalone)];
        args.extend_from_slice(group_args);
        run_ok(args, "standalone fgumi group");
        let (_, standalone_records) = read_bam_output(&standalone);
        assert_eq!(side_records, standalone_records, "side output vs standalone fgumi group");
    }
}

/// The compressed bytes of a BAM's records: the BGZF blocks after the ones that
/// hold the header. Whole files differ between runs with different arguments,
/// because the `@PG` command line is in the header. The header's
/// extent is read from the decompressed `l_text`/`n_ref` fields, since a
/// reader's virtual offset cannot tell a block holding only header bytes from
/// one the records share.
pub(crate) fn compressed_body(path: &Path) -> Vec<u8> {
    let data = std::fs::read(path).unwrap();
    let mut blocks = Vec::new(); // (byte range in the file, decompressed size)
    let mut at = 0;
    while at < data.len() {
        let block = &data[at..];
        let bsize = fgumi_bgzf::header::block_size_checked(block).expect("a BGZF block header");
        assert!(bsize <= block.len(), "a BGZF block runs past the end of {}", path.display());
        let isize = fgumi_bgzf::reader::uncompressed_size(&block[..bsize]).expect("ISIZE");
        blocks.push((at..at + bsize, isize as u64));
        at += bsize;
    }
    let mut text = Vec::new();
    flate2::read::MultiGzDecoder::new(&data[..]).read_to_end(&mut text).unwrap();
    let u32_at = |i: usize| u32::from_le_bytes(text[i..i + 4].try_into().unwrap()) as usize;
    let mut header_len = 8 + u32_at(4);
    let n_ref = u32_at(header_len);
    header_len += 4;
    for _ in 0..n_ref {
        header_len += 4 + u32_at(header_len) + 4;
    }
    let mut consumed = 0u64;
    let mut body = Vec::new();
    for (range, decompressed) in blocks {
        if consumed >= header_len as u64 {
            body.extend_from_slice(&data[range]);
        }
        consumed += decompressed;
    }
    body
}

/// `--group::compression-level` changes only the side file's compression:
/// records are the same at every level, level 0 is larger than level 9, the
/// main output's compressed records are byte-identical, and unset compresses
/// the side records to the same bytes as the run's `--compression-level` (a
/// non-default level, so it cannot pass by matching the default).
#[rstest]
#[case::unset(None)]
#[case::level_0(Some("0"))]
#[case::level_9(Some("9"))]
fn group_output_compression_level(#[case] level: Option<&str>) {
    let tmp = TempDir::new().unwrap();
    let input = unsorted_bam(tmp.path());
    assert_side_compression_level(
        SORT_TO_SIMPLEX,
        &input,
        "--group::output",
        "--group::compression-level",
        level,
    );
}

/// A side output's own compression level (`level_flag`, or unset) changes
/// only that file's compression, on `runall <chain> -i <input>` with the side
/// output `output_flag`: records are the same at every level, level 0 is
/// larger than level 9, the main output's compressed records are
/// byte-identical, and unset compresses the side records to the same bytes as
/// the run's `--compression-level` (a non-default level, so it cannot pass by
/// matching the default).
pub(crate) fn assert_side_compression_level(
    chain: &[&str],
    input: &Path,
    output_flag: &str,
    level_flag: &str,
    level: Option<&str>,
) {
    const RUN_LEVEL: &str = "6";
    let tmp = TempDir::new().unwrap();

    // Returns (side compressed body, main compressed body, side records).
    let run = |tag: &str, side_level: Option<&str>| -> (Vec<u8>, Vec<u8>, Vec<RecordBuf>) {
        let side = tmp.path().join(format!("{tag}_side.bam"));
        let main = tmp.path().join(format!("{tag}_main.bam"));
        let mut args: Vec<String> = vec!["runall".into()];
        args.extend(chain.iter().map(ToString::to_string));
        args.extend(["-i".into(), p(input).into(), "-o".into(), p(&main).into()]);
        args.extend([
            "--threads".into(),
            "1".into(),
            "--compression-level".into(),
            RUN_LEVEL.into(),
        ]);
        args.extend([output_flag.into(), p(&side).into()]);
        if let Some(level) = side_level {
            args.extend([level_flag.into(), level.into()]);
        }
        run_ok(&args, &format!("runall {level_flag} {side_level:?}"));
        (compressed_body(&side), compressed_body(&main), read_bam_output(&side).1)
    };

    let (unset_side, unset_main, unset_records) = run("unset", None);
    let (side, main, records) = run("case", level);
    assert!(!records.is_empty(), "the side output has records");
    assert_eq!(records, unset_records, "records do not depend on the level");
    assert!(main == unset_main, "the main output does not depend on {level_flag}");
    match level {
        None => {
            let (explicit_side, _, _) = run("explicit", Some(RUN_LEVEL));
            assert!(unset_side == explicit_side, "unset means the run's --compression-level");
            let (default_side, _, _) = run("default", Some("1"));
            assert!(unset_side != default_side, "the run's level is not the default level");
        }
        Some("0") => {
            let (level_9_side, _, _) = run("level_9", Some("9"));
            assert!(
                side.len() > level_9_side.len(),
                "level 0 ({}) must be larger than level 9 ({})",
                side.len(),
                level_9_side.len()
            );
        }
        Some(_) => {
            let (level_0_side, _, _) = run("level_0", Some("0"));
            assert!(
                side.len() < level_0_side.len(),
                "level 9 ({}) must be smaller than level 0 ({})",
                side.len(),
                level_0_side.len()
            );
        }
    }
}

/// A side path in a missing directory fails the run at build, naming the
/// path, before the main `--output` is created.
#[test]
fn group_output_in_a_missing_directory_fails_before_any_output() {
    let tmp = TempDir::new().unwrap();
    let input = unsorted_bam(tmp.path());
    let main = tmp.path().join("main.bam");
    let side = tmp.path().join("missing").join("side.bam");
    let mut args: Vec<String> = vec!["runall".into()];
    args.extend(SORT_TO_SIMPLEX.iter().map(ToString::to_string));
    args.extend(["-i".into(), p(&input).into(), "-o".into(), p(&main).into()]);
    args.extend(["--group::output".into(), p(&side).into()]);
    let output = fgumi_with_env(&args, &[]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "the run must fail: {stderr}");
    assert!(stderr.contains(p(&side)), "stderr must name {}: {stderr}", side.display());
    assert!(!main.exists(), "--output must not be created");
    assert!(!side.exists(), "--group::output must not be created");
}

/// Without the `cram` feature a `.cram` side path is rejected before any file
/// is created.
#[cfg(not(feature = "cram"))]
#[test]
fn group_output_cram_is_rejected_without_the_feature() {
    let tmp = TempDir::new().unwrap();
    let input = unsorted_bam(tmp.path());
    let main = tmp.path().join("main.bam");
    let side = tmp.path().join("side.cram");
    let mut args: Vec<String> = vec!["runall".into()];
    args.extend(SORT_TO_SIMPLEX.iter().map(ToString::to_string));
    args.extend(["-i".into(), p(&input).into(), "-o".into(), p(&main).into()]);
    args.extend(["--group::output".into(), p(&side).into()]);
    let output = fgumi_with_env(&args, &[]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "the run must fail: {stderr}");
    assert!(
        stderr.contains("requires fgumi built with `--features cram`"),
        "the error is the CRAM-feature refusal: {stderr}"
    );
    assert!(!main.exists(), "--output must not be created");
    assert!(!side.exists(), "--group::output must not be created");
}

mod chain_shape {
    use fgumi_lib::commands::common::{
        CompressionOptions, QueueMemoryOptions, SchedulerOptions, ThreadingOptions,
    };
    use fgumi_lib::commands::group::GroupOptions;
    use fgumi_lib::commands::simplex::SimplexOptions;
    use fgumi_lib::commands::sort::SortOptions;
    use fgumi_lib::pipeline::chains::{
        ChainSpec, SideBoundary, SideOutput, SinkSpec, SourceSpec, Stage, StageOptionsBag,
        build_for,
    };
    use tempfile::TempDir;

    use crate::helpers::bam_generator::{create_minimal_header, write_bam};

    /// The `sort → group → simplex` step names with no side output. Captured
    /// before stage tees existed, updated for the default half-mapped join; a
    /// change here changes the default path.
    const SORT_GROUP_SIMPLEX: &[&str] = &[
        "ReadBgzfBlocks",
        "ReadBlocks",
        "InflateToArena",
        "FindTemplateBoundaries",
        "ExtractTemplateKeys",
        "SortTemplateRun",
        "SpillGather",
        "SpillBlockCompress",
        "SpillWrite",
        "SpillReadPlanner",
        "PreadSpillSlices",
        "SortSpillDecompress",
        "ConsolidateRuns",
        "SpillBlockCompressConsolidation",
        "WriteConsolidatedRun",
        "SortMerge",
        "MergeWork",
        "DecodeFromRecords",
        "GroupByPosition",
        "GroupAssign",
        "JoinHalfMapped",
        "GroupFinish",
        "MiAssignGroups",
        "TemplatesToMiGroups",
        "SimplexConsensus",
        "BgzfCompress",
        "WriteBgzfFile",
    ];

    /// The step-name token of each `dag()` step line, in step order.
    fn dag_step_names(dag: &str) -> Vec<String> {
        dag.lines()
            .filter(|l| l.trim_start().starts_with('['))
            .map(|l| l.split_whitespace().nth(1).unwrap_or("").to_string())
            .collect()
    }

    /// The `dag()` step names of a `sort → group → simplex` chain, with a
    /// `--group::output` when `side`.
    fn sort_group_simplex_steps(side: bool, no_join: bool) -> Vec<String> {
        let dir = TempDir::new().unwrap();
        let input = dir.path().join("in.bam");
        write_bam(&input, &create_minimal_header("chr1", 10_000), &[]);
        let side_outputs = if side {
            vec![SideOutput {
                boundary: SideBoundary::Group,
                path: dir.path().join("grouped.bam"),
                compression_level: 1,
                flag: "--group::output",
                level_flag: "--compression-level",
                order: fgumi_lib::pipeline::chains::SideOrder::AsProduced,
                write_index: false,
            }]
        } else {
            Vec::new()
        };
        let spec = ChainSpec {
            stages: vec![Stage::Sort, Stage::Group, Stage::Simplex],
            source: SourceSpec::Bam(input),
            sink: SinkSpec::Bam(dir.path().join("out.bam")),
            stage_opts: StageOptionsBag {
                sort: Some(SortOptions::default()),
                group: Some(GroupOptions {
                    no_half_mapped_join: no_join,
                    ..GroupOptions::default()
                }),
                simplex: Some(SimplexOptions::default()),
                ..Default::default()
            },
            threading: ThreadingOptions { threads: None },
            compression: CompressionOptions::default(),
            scheduler: SchedulerOptions::default(),
            queue_memory: QueueMemoryOptions::default(),
            async_reader: false,
            read_buffer: 0,
            read_streams: fgumi_bam_io::ReadStreams::Fixed(1),
            verify_crc: true,
            command_line: "fgumi runall <chain shape test>".to_string(),
            side_outputs,
        };
        dag_step_names(&build_for(spec).expect("chain builds").pipeline.dag())
    }

    /// With no side output the chain is unchanged; with `--group::output` the
    /// only added steps are `TeeGroups` and, right after it, its
    /// `BgzfCompress` and `WriteBgzfFile`; every other step keeps its place.
    #[test]
    fn no_side_output_chain_shape_is_unchanged() {
        let without = sort_group_simplex_steps(false, false);
        assert_eq!(without, SORT_GROUP_SIMPLEX, "default-path chain shape");

        let mut with = sort_group_simplex_steps(true, false);
        let tee = with.iter().position(|n| n == "TeeGroups").expect("the tee is wired");
        let side: Vec<String> = with.drain(tee..tee + 3).collect();
        assert_eq!(side, ["TeeGroups", "BgzfCompress", "WriteBgzfFile"], "the tee and its writer");
        assert_eq!(with, SORT_GROUP_SIMPLEX, "--group::output adds only the tee and its writer");
    }

    /// Opting out retains the unsplit process step, with or without a side output.
    #[rstest::rstest]
    #[case::without_side_output(false)]
    #[case::with_side_output(true)]
    fn opt_out_keeps_group_process(#[case] side: bool) {
        let mut actual = sort_group_simplex_steps(side, true);
        if side {
            let tee = actual.iter().position(|n| n == "TeeGroups").expect("the tee is wired");
            let branch: Vec<String> = actual.drain(tee..tee + 3).collect();
            assert_eq!(branch, ["TeeGroups", "BgzfCompress", "WriteBgzfFile"]);
        }
        let mut expected: Vec<&str> = SORT_GROUP_SIMPLEX.to_vec();
        let assign = expected.iter().position(|n| *n == "GroupAssign").expect("default assigns");
        expected.splice(assign..assign + 3, ["GroupProcess"]);
        assert_eq!(actual, expected, "opt-out changes only the group processing spine");
    }
}

//! `fgumi runall --explain`: the printed standalone commands, run with `bash`,
//! reproduce the fused run record for record; explain needs no file, touches
//! no file, fails as the run fails, and prints only the script on stdout.

use std::path::{Path, PathBuf};
use std::process::Command;

use noodles::sam::alignment::RecordBuf;
use rstest::rstest;

use crate::helpers::cli::utf8_path as p;
use crate::helpers::read_bam_output;
use crate::test_runall_command::{fgumi_with_env, run_ok};
use crate::test_runall_consensus_output::codec_sorted_bam;
use crate::test_runall_group_output::{Aligner, Input, unsorted_bam};

/// `fgumi runall <args> --explain`: its stdout (the script). Asserts exit 0.
fn explain(args: &[String]) -> String {
    let mut words = vec!["runall".to_string()];
    words.extend_from_slice(args);
    words.push("--explain".to_string());
    let output = run_ok(&words, "runall --explain");
    String::from_utf8(output.stdout).expect("the script is UTF-8")
}

/// Runs `script` with `bash` in `dir`, the built `fgumi` first on `PATH`;
/// asserts exit 0.
fn run_script(script: &str, dir: &Path, context: &str) {
    run_script_with_stdin(script, dir, None, context);
}

/// [`run_script`], with the script's stdin read from `stdin` (else empty);
/// returns its output.
fn run_script_with_stdin(
    script: &str,
    dir: &Path,
    stdin: Option<&Path>,
    context: &str,
) -> std::process::Output {
    let bin = Path::new(env!("CARGO_BIN_EXE_fgumi")).parent().expect("binary directory");
    let path = format!("{}:{}", bin.display(), std::env::var("PATH").unwrap_or_default());
    // An absolute path: with `PATH` changed and a bare name, std forks and
    // looks the program up in the child, which can crash after fork in a test
    // binary linking bwa-mem3's C++ runtime (`aligner-bwa-mem3`).
    let bash = which::which("bash").expect("bash on PATH");
    let stdin = match stdin {
        Some(path) => std::process::Stdio::from(std::fs::File::open(path).expect("open stdin")),
        None => std::process::Stdio::null(),
    };
    let output = Command::new(bash)
        .arg("-c")
        .arg(script)
        .current_dir(dir)
        .env("PATH", path)
        .stdin(stdin)
        .output()
        .expect("spawn bash");
    assert!(
        output.status.success(),
        "{context}: the explained script failed ({})\n--- script ---\n{script}\n--- stderr ---\n{}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );
    output
}

/// The names in `dir`, sorted.
fn listing(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

/// The run's input.
#[derive(Clone, Copy, Debug)]
enum Source {
    /// One of PR 1's inputs.
    Input(Input),
    /// A grouped BAM made by `runall --stop-after group` on [`unsorted_bam`].
    Grouped,
    /// A simplex consensus BAM made by `runall --stop-after consensus` on
    /// [`unsorted_bam`].
    Consensus,
    /// [`codec_sorted_bam`], via `-i`.
    Codec,
    /// The inputs of a `--start-from zipper` run: the stand-in aligner's SAM
    /// (`-i`) for the unmapped BAM `runall --stop-after extract` makes from
    /// the [`Input::Fastq`] reads (`--unmapped`), and `--ref`.
    Zipper,
}

impl Source {
    /// Writes the input under `dir` and returns its arguments, or `None` when
    /// the test is skipped (see [`Input::setup`]).
    fn setup(self, dir: &Path, test: &str) -> Option<Vec<String>> {
        let made_by = |stop: &[&str], name: &str| {
            let unsorted = unsorted_bam(dir);
            let path = dir.join(name);
            let mut argv =
                vec!["runall", "--start-from", "sort", "-i", p(&unsorted), "-o", p(&path)];
            argv.extend_from_slice(&["--group::strategy", "adjacency"]);
            argv.extend_from_slice(stop);
            run_ok(&argv, "fixture setup: runall");
            Some(vec!["-i".to_string(), p(&path).to_string()])
        };
        match self {
            Self::Input(input) => input.setup(dir, test),
            Self::Grouped => made_by(&["--stop-after", "group"], "grouped.bam"),
            Self::Consensus => made_by(
                &[
                    "--stop-after",
                    "consensus",
                    "--consensus",
                    "simplex",
                    "--simplex::min-reads",
                    "1",
                ],
                "consensus.bam",
            ),
            Self::Codec => Some(vec!["-i".to_string(), p(&codec_sorted_bam(dir)).to_string()]),
            Self::Zipper => {
                let fastq_args = Input::Fastq(Aligner::StandIn).setup(dir, test)?;
                let at = |flag: &str| fastq_args.iter().position(|a| a == flag).expect(flag);
                let reference = fastq_args[at("--ref") + 1].clone();
                let aligner = fastq_args[at("--aligner::command") + 1].replace("{ref}", &reference);
                let unmapped = dir.join("unmapped.bam");
                let mut argv = vec!["runall", "--start-from", "extract", "--stop-after", "extract"];
                argv.extend(fastq_args[..at("--ref")].iter().map(String::as_str));
                argv.extend(["-o", p(&unmapped)]);
                run_ok(&argv, "fixture setup: runall --stop-after extract");
                // What runall feeds the aligner: interleaved FASTQ, no mate suffix.
                let fastq = run_ok(
                    ["fastq", "--input", p(&unmapped), "--no-read-suffix", "true"],
                    "fixture setup: fgumi fastq",
                );
                let reads = dir.join("reads.fq");
                std::fs::write(&reads, fastq.stdout).unwrap();
                let mapped = dir.join("mapped.sam");
                let status = Command::new(which::which("bash").expect("bash on PATH"))
                    .arg("-c")
                    .arg(&aligner)
                    .stdin(std::fs::File::open(&reads).unwrap())
                    .stdout(std::fs::File::create(&mapped).unwrap())
                    .status()
                    .expect("spawn the stand-in aligner");
                assert!(status.success(), "fixture setup: the stand-in aligner failed: {status}");
                Some(
                    ["-i", p(&mapped), "--unmapped", p(&unmapped), "--ref", reference.as_str()]
                        .map(str::to_string)
                        .to_vec(),
                )
            }
        }
    }
}

/// Asserts two BAMs hold equal records in equal order and the same `@HD`,
/// `@SQ`, `@RG` and `@CO` (not `@PG`, the one permitted difference).
fn assert_same_bam(actual: &Path, expected: &Path, context: &str) {
    let (actual_header, actual_records): (_, Vec<RecordBuf>) = read_bam_output(actual);
    let (expected_header, expected_records) = read_bam_output(expected);
    assert!(!expected_records.is_empty(), "{context}: the fused run wrote no records");
    assert_eq!(actual_records, expected_records, "{context}: records differ");
    assert_eq!(actual_header.header(), expected_header.header(), "{context}: @HD differs");
    assert_eq!(
        actual_header.reference_sequences(),
        expected_header.reference_sequences(),
        "{context}: @SQ differs"
    );
    assert_eq!(
        actual_header.read_groups(),
        expected_header.read_groups(),
        "{context}: @RG differs"
    );
    assert_eq!(actual_header.comments(), expected_header.comments(), "{context}: @CO differs");
}

/// Asserts two BAMs hold equal records in equal order; both may be empty (a
/// rejects file usually is) unless `non_empty`.
fn assert_same_records(actual: &Path, expected: &Path, non_empty: bool, context: &str) {
    assert!(actual.is_file(), "{context}: the script wrote no {}", actual.display());
    let (_, actual_records): (_, Vec<RecordBuf>) = read_bam_output(actual);
    let (_, expected_records): (_, Vec<RecordBuf>) = read_bam_output(expected);
    assert!(
        !non_empty || !expected_records.is_empty(),
        "{context}: the fused run wrote no records to {}",
        expected.display()
    );
    assert_eq!(actual_records, expected_records, "{context}: records differ");
}

/// The metrics files under `dir` (named `m.*`), sorted, with their contents.
fn metrics_files(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut files: Vec<(String, Vec<u8>)> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|path| path.file_name().unwrap().to_string_lossy().starts_with("m."))
        .map(|path| {
            (
                path.file_name().unwrap().to_string_lossy().into_owned(),
                std::fs::read(&path).unwrap(),
            )
        })
        .collect();
    files.sort();
    files
}

/// The lines of the script's block titled `# <title>`.
fn block<'a>(script: &'a str, title: &str) -> Vec<&'a str> {
    let header = format!("# {title}");
    script
        .split("\n\n")
        .find(|b| b.lines().next() == Some(header.as_str()))
        .unwrap_or_else(|| panic!("no block {title} in\n{script}"))
        .lines()
        .collect()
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
    "--all-metrics",
    "{out}/m",
];
const GROUP_TO_DUPLEX_FILTER: &[&str] = &[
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
    "--group::output",
    "{out}/grouped.bam",
    "--consensus::output",
    "{out}/consensus.bam",
    "--group::compression-level",
    "0",
    "--consensus::compression-level",
    "9",
];
const SORT_TO_DEDUP: &[&str] = &["--start-from", "sort", "--stop-after", "dedup"];
const SORT_TO_DEDUP_ALL_METRICS: &[&str] =
    &["--start-from", "sort", "--stop-after", "dedup", "--all-metrics", "{out}/m"];
/// The plan-driven top-level flags on the consensus command: the read-name
/// prefix and read group change every record, the stats and rejects are compared.
const SORT_TO_SIMPLEX_TOP_LEVEL: &[&str] = &[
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
    "--read-name-prefix",
    "pre",
    "--read-group-id",
    "RG1",
    "--stats",
    "{out}/m.stats.txt",
    "--rejects",
    "{out}/rejects.bam",
];
/// Tiered (comma-delimited) thresholds, printed as typed.
const GROUP_TO_DUPLEX_FILTER_TIERED: &[&str] = &[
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
    "1,1,0",
    "--filter::min-reads",
    "1,1,0",
    "--filter::max-read-error-rate",
    "0.5,0.5",
];
/// `TTTT` is not a known UMI, so the second molecule goes to the rejects.
const EXTRACT_CORRECT_TO_SIMPLEX: &[&str] = &[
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
    "--correct::umis",
    "AAAA",
    "--correct::umis",
    "CCCC",
    "--correct::umis",
    "GGGG",
    "--correct::max-mismatches",
    "1",
    "--correct::min-distance",
    "1",
    "--correct::rejects",
    "{out}/rejects.bam",
    "--all-metrics",
    "{out}/m",
];
const CONSENSUS_TO_FILTER: &[&str] = &[
    "--start-from",
    "consensus",
    "--stop-after",
    "filter",
    "--consensus",
    "simplex",
    "--simplex::min-reads",
    "1",
    "--filter::min-reads",
    "1",
];
const FILTER_ONLY: &[&str] =
    &["--start-from", "filter", "--stop-after", "filter", "--filter::min-reads", "1"];
const EXTRACT_TO_SIMPLEX: &[&str] = &[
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
const EXTRACT_TO_ZIPPER: &[&str] = &["--start-from", "extract", "--stop-after", "zipper"];
const EXTRACT_TO_FILTER_REALIGN: &[&str] = &[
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
];

const GROUP_TO_CODEC_FILTER: &[&str] = &[
    "--start-from",
    "group",
    "--stop-after",
    "filter",
    "--consensus",
    "codec",
    "--group::strategy",
    "identity",
    "--group::edits",
    "0",
    "--filter::min-reads",
    "1",
];
const ZIPPER_TO_SORT: &[&str] = &["--start-from", "zipper", "--stop-after", "sort"];

/// The printed commands, run in turn, write the fused run's output (and side
/// outputs, rejects and metrics), record for record.
#[rstest]
#[case::sort_to_simplex(Source::Input(Input::Unsorted), SORT_TO_SIMPLEX, &["sort", "group"], &[], &[], None, false)]
#[case::sort_to_filter_many_batches(Source::Input(Input::ManyPositions), SORT_TO_FILTER, &["sort", "group", "consensus"], &[], &[], None, false)]
#[case::group_to_duplex_filter_both_side_outputs(Source::Input(Input::PairedSorted), GROUP_TO_DUPLEX_FILTER, &[], &["grouped.bam", "consensus.bam"], &[], None, false)]
#[case::group_to_duplex_filter_tiered(Source::Input(Input::PairedSorted), GROUP_TO_DUPLEX_FILTER_TIERED, &["group", "consensus"], &[], &[], None, false)]
#[case::sort_to_dedup(Source::Input(Input::Unsorted), SORT_TO_DEDUP, &["sort"], &[], &[], None, false)]
#[case::sort_to_dedup_all_metrics(Source::Input(Input::Unsorted), SORT_TO_DEDUP_ALL_METRICS, &["sort"], &[], &[], None, false)]
#[case::sort_to_simplex_top_level(Source::Input(Input::Unsorted), SORT_TO_SIMPLEX_TOP_LEVEL, &["sort", "group"], &[], &[("rejects.bam", false)], None, false)]
#[case::consensus_start_to_filter(Source::Grouped, CONSENSUS_TO_FILTER, &["consensus"], &[], &[], None, false)]
#[case::filter_self_pair(Source::Consensus, FILTER_ONLY, &[], &[], &[], None, false)]
#[case::extract_to_zipper_stand_in(Source::Input(Input::Fastq(Aligner::StandIn)), EXTRACT_TO_ZIPPER, &["extract"], &[], &[], None, false)]
#[case::extract_to_simplex_stand_in(Source::Input(Input::Fastq(Aligner::StandIn)), EXTRACT_TO_SIMPLEX, &["extract", "zipper", "sort", "group"], &[], &[], None, false)]
#[case::extract_correct_to_simplex_stand_in(Source::Input(Input::Fastq(Aligner::StandIn)), EXTRACT_CORRECT_TO_SIMPLEX, &["extract", "correct", "zipper", "sort", "group"], &[], &[("rejects.bam", true)], None, false)]
#[case::extract_to_filter_realign_stand_in(Source::Input(Input::Fastq(Aligner::StandIn)), EXTRACT_TO_FILTER_REALIGN, &["extract", "zipper", "sort", "group", "consensus", "filter", "realign"], &[], &[], None, false)]
#[case::extract_to_simplex_bwa_mem3_preset(Source::Input(Input::Fastq(Aligner::BwaMem3)), EXTRACT_TO_SIMPLEX, &["extract", "zipper", "sort", "group"], &[], &[], Some("bwa-mem3"), false)]
#[case::group_to_codec_filter(Source::Codec, GROUP_TO_CODEC_FILTER, &["group", "consensus"], &[], &[], None, false)]
#[case::zipper_to_sort(Source::Zipper, ZIPPER_TO_SORT, &["zipper"], &[], &[], None, false)]
#[case::paths_needing_quotes(Source::Input(Input::Unsorted), SORT_TO_SIMPLEX, &["sort", "group"], &[], &[], None, true)]
fn explained_commands_reproduce_the_run(
    #[case] source: Source,
    #[case] chain: &[&str],
    #[case] intermediates: &[&str],
    #[case] side_outputs: &[&str],
    #[case] rejects: &[(&str, bool)],
    #[case] preset: Option<&str>,
    #[case] quoted: bool,
) {
    let test = format!("explained_commands_reproduce_the_run: {chain:?} on {source:?}");
    let tmp = tempfile::tempdir().unwrap();
    let dir = if quoted { tmp.path().join("a dir 'q'") } else { tmp.path().to_path_buf() };
    std::fs::create_dir_all(&dir).unwrap();
    let Some(mut input) = source.setup(&dir, &test) else { return };
    if let Some(preset) = preset {
        // Replace the input's `--aligner::command` with the preset.
        let at = input.iter().position(|a| a == "--aligner::command").unwrap();
        input.splice(at..at + 2, ["--aligner::preset".to_string(), preset.to_string()]);
    }
    let args_for = |out: &Path| -> Vec<String> {
        let mut args: Vec<String> = chain.iter().map(|a| a.replace("{out}", p(out))).collect();
        args.extend(input.iter().cloned());
        args.extend(["-o".to_string(), p(&out.join("out.bam")).to_string()]);
        args.extend(["--threads".to_string(), "4".to_string()]);
        args
    };
    let (fused, seq) = (dir.join("fused"), dir.join("seq"));
    std::fs::create_dir_all(&fused).unwrap();
    std::fs::create_dir_all(&seq).unwrap();

    let mut argv = vec!["runall".to_string()];
    argv.extend(args_for(&fused));
    run_ok(&argv, &format!("{test}: fused run"));
    let script = explain(&args_for(&seq));
    run_script(&script, &dir, &test);

    assert_same_bam(&seq.join("out.bam"), &fused.join("out.bam"), &test);
    for side in side_outputs {
        assert_same_bam(&seq.join(side), &fused.join(side), &format!("{test}: {side}"));
    }
    for &(rejects, non_empty) in rejects {
        assert_same_records(
            &seq.join(rejects),
            &fused.join(rejects),
            non_empty,
            &format!("{test}: {rejects}"),
        );
    }
    for stage in intermediates {
        let path = seq.join(format!("out.{stage}.bam"));
        assert!(path.is_file(), "{test}: the script did not write {}", path.display());
    }
    assert_eq!(metrics_files(&seq), metrics_files(&fused), "{test}: metrics differ");
    if chain.contains(&"--all-metrics") {
        assert!(!metrics_files(&fused).is_empty(), "{test}: no metrics were written");
    }
    if !side_outputs.is_empty() {
        assert_eq!(block(&script, "group").last(), Some(&"  --compression-level 0"));
        assert_eq!(block(&script, "consensus (duplex)").last(), Some(&"  --compression-level 9"));
        assert_eq!(block(&script, "filter").last(), Some(&"  --threads 4"));
    }
}

/// The header lines every script starts with.
const SCRIPT_START: &str = "#!/usr/bin/env bash\n# fgumi runall --explain: the standalone commands equivalent to this run.\n";

/// Explain needs nothing on disk: every path names a file that does not exist,
/// and the directory is still empty afterwards. `{dir}` is the empty directory.
#[rstest]
#[case::extract(&["--start-from", "extract", "--stop-after", "consensus", "--consensus", "simplex",
    "--extract::inputs", "{dir}/r1.fq", "{dir}/r2.fq", "--extract::read-structures", "8M+T", "+T",
    "--extract::sample", "s", "--extract::library", "l", "--aligner::preset", "bwa-mem3",
    "--ref", "{dir}/ref.fa", "--group::strategy", "adjacency", "--simplex::min-reads", "1"], true)]
#[case::correct(&["--start-from", "correct", "--stop-after", "correct", "-i", "{dir}/in.bam",
    "--correct::umi-files", "{dir}/umis.txt", "--correct::min-distance", "1",
    "--correct::max-mismatches", "1"], false)]
#[case::align(&["--start-from", "align", "--stop-after", "zipper", "-i", "{dir}/in.bam",
    "--aligner::preset", "bwa-mem3", "--ref", "{dir}/ref.fa"], true)]
#[case::zipper(&["--start-from", "zipper", "--stop-after", "sort", "-i", "{dir}/in.bam",
    "--unmapped", "{dir}/u.bam", "--ref", "{dir}/ref.fa"], false)]
#[case::sort(&["--start-from", "sort", "--stop-after", "dedup", "-i", "{dir}/in.bam"], false)]
#[case::group(&["--start-from", "group", "--stop-after", "group", "-i", "{dir}/in.bam",
    "--group::strategy", "adjacency"], false)]
#[case::consensus(&["--start-from", "consensus", "--stop-after", "filter", "--consensus",
    "simplex", "-i", "{dir}/in.bam", "--simplex::min-reads", "1", "--filter::min-reads", "1"], false)]
#[case::filter(&["--start-from", "filter", "--stop-after", "filter", "-i", "{dir}/in.bam",
    "--filter::min-reads", "1"], false)]
#[case::dedup(&["--start-from", "dedup", "--stop-after", "dedup", "-i", "{dir}/in.bam"], false)]
#[case::filter_ref(&["--start-from", "filter", "--stop-after", "filter", "-i", "{dir}/in.bam",
    "--filter::min-reads", "1", "--filter::ref", "{dir}/ref.fa"], false)]
#[case::realign_ref(&["--start-from", "filter", "--stop-after", "filter", "-i", "{dir}/in.bam",
    "--filter::min-reads", "1", "--realign", "--aligner::preset", "bwa-mem3", "--ref",
    "{dir}/ref.fa"], false)]
#[case::simplex_intervals(&["--start-from", "group", "--stop-after", "consensus", "--consensus",
    "simplex", "-i", "{dir}/in.bam", "--group::strategy", "adjacency", "--simplex::min-reads",
    "1", "--simplex::intervals", "{dir}/i.bed"], false)]
#[case::duplex_intervals(&["--start-from", "group", "--stop-after", "consensus", "--consensus",
    "duplex", "-i", "{dir}/in.bam", "--group::strategy", "paired", "--duplex::min-reads", "1",
    "--duplex::intervals", "{dir}/i.bed"], false)]
#[case::codec_intervals(&["--start-from", "group", "--stop-after", "consensus", "--consensus",
    "codec", "-i", "{dir}/in.bam", "--group::strategy", "adjacency", "--codec::intervals",
    "{dir}/i.bed"], false)]
fn explain_succeeds_without_inputs(#[case] args: &[&str], #[case] needs_dict: bool) {
    let tmp = tempfile::tempdir().unwrap();
    let dir = p(tmp.path());
    let mut argv: Vec<String> = args.iter().map(|a| a.replace("{dir}", dir)).collect();
    argv.extend(["-o".to_string(), format!("{dir}/out.bam")]);
    let script = explain(&argv);
    assert_eq!(&script[..SCRIPT_START.len().min(script.len())], SCRIPT_START);
    let dict_note = format!(
        "# NOTE: no sequence-dictionary file found next to --ref {dir}/ref.fa: fgumi {} and the \
         run fail without it (samtools dict {dir}/ref.fa -o {dir}/ref.fa.dict)",
        if args.contains(&"--realign") { "realign" } else { "zipper" }
    );
    let notes: Vec<&str> =
        script.lines().filter(|l| l.starts_with("# NOTE: no sequence")).collect();
    let expected: Vec<&str> =
        if needs_dict || args.contains(&"--realign") { vec![dict_note.as_str()] } else { vec![] };
    assert_eq!(notes, expected);
    assert_eq!(std::fs::read_dir(tmp.path()).unwrap().count(), 0, "explain created a file");
}

/// An invalid invocation fails with `--explain` exactly as the run fails, and
/// prints nothing on stdout. `{dir}` holds the files of [`failure_inputs`].
#[rstest]
#[case::backwards_stages(&["--start-from", "group", "--stop-after", "sort", "-i", "{dir}/in.bam"])]
#[case::group_output_on_last_stage(&["--start-from", "group", "--stop-after", "group", "-i",
    "{dir}/in.bam", "--group::strategy", "adjacency", "--group::output", "{dir}/g.bam"])]
#[case::realign_stopping_at_group(&["--start-from", "group", "--stop-after", "group", "-i",
    "{dir}/in.bam", "--group::strategy", "adjacency", "--realign", "--aligner::preset", "bwa-mem3",
    "--ref", "{dir}/ref.fa"])]
#[case::output_is_rejects(&["--start-from", "group", "--stop-after", "consensus", "--consensus",
    "simplex", "-i", "{dir}/in.bam", "--group::strategy", "adjacency", "--simplex::min-reads",
    "1", "--rejects", "{dir}/out.bam"])]
#[case::missing_group_strategy(&["--start-from", "group", "--stop-after", "group", "-i",
    "{dir}/in.bam"])]
#[case::preset_and_command(&["--start-from", "align", "--stop-after", "zipper", "-i",
    "{dir}/in.bam", "--ref", "{dir}/ref.fa", "--aligner::preset", "bwa-mem3",
    "--aligner::command", "x {ref}"])]
#[case::tiered_filter_low_to_high(&["--start-from", "group", "--stop-after", "filter",
    "--consensus", "duplex", "-i", "{dir}/in.bam", "--group::strategy", "paired",
    "--duplex::min-reads", "1", "--filter::min-reads", "1,5"])]
#[case::simplex_min_reads_zero(&["--start-from", "group", "--stop-after", "consensus",
    "--consensus", "simplex", "-i", "{dir}/in.bam", "--group::strategy", "adjacency",
    "--simplex::min-reads", "0"])]
#[case::simplex_rescue_in_methylation_mode(&["--start-from", "group", "--stop-after", "consensus",
    "--consensus", "simplex", "-i", "{dir}/in.bam", "--group::strategy", "adjacency",
    "--simplex::min-reads", "1", "--simplex::rescue-half-mapped", "--methylation-mode", "em-seq",
    "--ref", "{dir}/ref.fa"])]
#[case::zero_threads(&["--start-from", "group", "--stop-after", "group", "-i", "{dir}/in.bam",
    "--group::strategy", "adjacency", "--threads", "0"])]
#[case::correct_umis_of_two_lengths(&["--start-from", "correct", "--stop-after", "correct", "-i",
    "{dir}/in.bam", "--correct::umis", "AAAA", "--correct::umis", "CC",
    "--correct::min-distance", "1", "--correct::max-mismatches", "1"])]
#[case::group_no_umi_paired(&["--start-from", "group", "--stop-after", "group", "-i",
    "{dir}/in.bam", "--group::strategy", "paired", "--group::no-umi"])]
#[case::duplex_min_reads_low_to_high(&["--start-from", "group", "--stop-after", "consensus",
    "--consensus", "duplex", "-i", "{dir}/in.bam", "--group::strategy", "paired",
    "--duplex::min-reads", "1,5"])]
#[case::extract_three_templates(&["--start-from", "extract", "--stop-after", "extract",
    "--extract::inputs", "{dir}/r1.fq", "{dir}/r2.fq", "{dir}/r3.fq",
    "--extract::read-structures", "4M+T", "+T", "+T", "--extract::sample", "s",
    "--extract::library", "l"])]
#[cfg_attr(not(feature = "cram"), case::cram_side_output(&["--start-from", "group",
    "--stop-after", "consensus", "--consensus", "simplex", "-i", "{dir}/in.bam",
    "--group::strategy", "adjacency", "--simplex::min-reads", "1", "--group::output",
    "{dir}/g.cram"]))]
fn explain_fails_like_the_run(#[case] args: &[&str]) {
    let tmp = failure_inputs();
    let (run, explained) = run_and_explain(tmp.path(), args);
    assert!(!run.status.success() && !explained.status.success());
    assert_eq!(last_error(&explained), last_error(&run));
    assert_eq!(String::from_utf8_lossy(&explained.stdout), "");
}

/// `--ref` without `--methylation-mode` is accepted only for a CRAM input.
/// Without `cram` both fail alike; with it, explain does not read the input to
/// tell, so it succeeds with a note while the run on this BAM fails.
#[test]
fn explain_ref_without_methylation() {
    let tmp = failure_inputs();
    let args = [
        "--start-from",
        "group",
        "--stop-after",
        "group",
        "-i",
        "{dir}/in.bam",
        "--group::strategy",
        "adjacency",
        "--ref",
        "{dir}/ref.fa",
    ];
    let (run, explained) = run_and_explain(tmp.path(), &args);
    assert!(!run.status.success());
    if cfg!(feature = "cram") {
        assert!(explained.status.success(), "{}", String::from_utf8_lossy(&explained.stderr));
        let notes: Vec<String> = String::from_utf8_lossy(&explained.stdout)
            .lines()
            .filter(|l| l.starts_with("# NOTE: --ref"))
            .map(str::to_string)
            .collect();
        assert_eq!(
            notes,
            vec![
                "# NOTE: --ref is used only if --input is CRAM; otherwise the run fails with \
                  \"--ref requires --methylation-mode to be set\""
            ]
        );
    } else {
        assert!(!explained.status.success());
        assert_eq!(last_error(&explained), last_error(&run));
    }
}

/// A directory with `in.bam`, `ref.fa` with its `.dict`, and the one-read
/// FASTQs `r1.fq`, `r2.fq` and `r3.fq`.
fn failure_inputs() -> tempfile::TempDir {
    let tmp = tempfile::tempdir().unwrap();
    for name in ["r1.fq", "r2.fq", "r3.fq"] {
        std::fs::write(tmp.path().join(name), "@q1\nACGTACGT\n+\nIIIIIIII\n").unwrap();
    }
    unsorted_bam(tmp.path());
    std::fs::rename(tmp.path().join("unsorted.bam"), tmp.path().join("in.bam")).unwrap();
    std::fs::write(tmp.path().join("ref.fa"), ">chr1\nACGT\n").unwrap();
    std::fs::write(tmp.path().join("ref.fa.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4\n").unwrap();
    tmp
}

/// `runall <args> -o {dir}/out.bam`, run and then explained, with `{dir}`
/// replaced by `dir`.
fn run_and_explain(dir: &Path, args: &[&str]) -> (std::process::Output, std::process::Output) {
    let mut words = vec!["runall".to_string()];
    words.extend(args.iter().map(|a| a.replace("{dir}", p(dir))));
    words.extend(["-o".to_string(), format!("{}/out.bam", p(dir))]);
    let run = fgumi_with_env(&words, &[]);
    words.push("--explain".to_string());
    (run, fgumi_with_env(&words, &[]))
}

/// The error `output`'s stderr ends with: the last `Error:` line and its
/// `Caused by:` chain, log lines dropped, so two errors compare in full.
fn last_error(output: &std::process::Output) -> String {
    let stderr = String::from_utf8_lossy(&output.stderr);
    let lines: Vec<&str> = stderr.lines().collect();
    let start = lines.iter().rposition(|l| l.starts_with("Error:")).unwrap_or_else(|| {
        panic!("no Error: line in {stderr:?}");
    });
    lines[start..].iter().filter(|l| !l.starts_with('[')).copied().collect::<Vec<_>>().join("\n")
}

/// `--explain` creates no file and changes none: an existing `--output` and
/// side outputs keep their bytes.
#[test]
fn explain_creates_and_changes_no_file() {
    let tmp = tempfile::tempdir().unwrap();
    let input = unsorted_bam(tmp.path());
    let files: Vec<(PathBuf, &[u8])> = vec![
        (tmp.path().join("out.bam"), b"output bytes"),
        (tmp.path().join("grouped.bam"), b"grouped bytes"),
        (tmp.path().join("consensus.bam"), b"consensus bytes"),
    ];
    for (path, bytes) in &files {
        std::fs::write(path, bytes).unwrap();
    }
    let before = listing(tmp.path());
    let input_bytes = std::fs::read(&input).unwrap();
    let args: Vec<String> = [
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
        "-i",
        p(&input),
        "-o",
        p(&files[0].0),
        "--group::output",
        p(&files[1].0),
        "--consensus::output",
        p(&files[2].0),
    ]
    .iter()
    .map(ToString::to_string)
    .collect();
    explain(&args);
    assert_eq!(listing(tmp.path()), before);
    for (path, bytes) in &files {
        assert_eq!(std::fs::read(path).unwrap(), *bytes, "{} changed", path.display());
    }
    assert_eq!(std::fs::read(&input).unwrap(), input_bytes);
}

/// The documented example's script, exactly as `fgumi runall --explain` prints it.
const SNAPSHOT: &str = "\
#!/usr/bin/env bash
# fgumi runall --explain: the standalone commands equivalent to this run.
# Stages: sort -> group -> consensus (simplex) -> filter
# Intermediate files the fused run does not write: out.sort.bam, out.group.bam
# Headers differ from the fused run only in @PG: each command adds its own record.
set -euo pipefail

# sort
fgumi sort \\
  --input in.bam \\
  --output out.sort.bam \\
  --order template-coordinate \\
  --threads 4

# group
fgumi group \\
  --input out.sort.bam \\
  --output out.group.bam \\
  --strategy adjacency \\
  --threads 4

# consensus (simplex)
fgumi simplex \\
  --input out.group.bam \\
  --output cons.bam \\
  --min-reads 1 \\
  --threads 4

# filter
fgumi filter \\
  --input cons.bam \\
  --output out.bam \\
  --min-reads 1 \\
  --threads 4
";

/// Stdout holds only the script, even with logging on, and `bash -n` accepts it.
#[test]
fn explain_stdout_is_the_script() {
    let tmp = tempfile::tempdir().unwrap();
    let argv: Vec<&str> = vec![
        "runall",
        "--start-from",
        "sort",
        "--stop-after",
        "filter",
        "--consensus",
        "simplex",
        "-i",
        "in.bam",
        "-o",
        "out.bam",
        "--group::strategy",
        "adjacency",
        "--simplex::min-reads",
        "1",
        "--filter::min-reads",
        "1",
        "--consensus::output",
        "cons.bam",
        "--threads",
        "4",
        "--explain",
    ];
    let mut command = Command::new(env!("CARGO_BIN_EXE_fgumi"));
    let output =
        command.args(&argv).current_dir(tmp.path()).env("RUST_LOG", "info").output().unwrap();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let script = String::from_utf8(output.stdout).unwrap();
    assert_eq!(script, SNAPSHOT);
    let check = Command::new("bash").arg("-n").arg("-c").arg(&script).output().unwrap();
    assert!(check.status.success(), "{}", String::from_utf8_lossy(&check.stderr));
}

/// The align pipe reads its input twice (fgumi fastq and fgumi zipper), so a
/// stdin input is saved to a file first: the script, fed the unmapped BAM on
/// its stdin, writes the fused run's output.
#[test]
fn explained_stdin_align_reproduces_the_run() {
    let test = "explained_stdin_align_reproduces_the_run";
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let fixture = Input::Fastq(Aligner::StandIn).setup(dir, test).expect("stand-in aligner");
    let value = |flag: &str| {
        let at = fixture.iter().position(|a| a == flag).unwrap();
        fixture[at + 1].clone()
    };
    let (reference, command) = (value("--ref"), value("--aligner::command"));
    let extract_args: Vec<String> = {
        let at = fixture.iter().position(|a| a == "--ref").unwrap();
        fixture[..at].to_vec()
    };
    let unmapped = dir.join("u.bam");
    let mut extract: Vec<String> =
        ["runall", "--start-from", "extract", "--stop-after", "extract", "-o", p(&unmapped)]
            .iter()
            .map(ToString::to_string)
            .collect();
    extract.extend(extract_args);
    run_ok(&extract, &format!("{test}: extract"));

    let (fused, seq) = (dir.join("fused"), dir.join("seq"));
    std::fs::create_dir_all(&fused).unwrap();
    std::fs::create_dir_all(&seq).unwrap();
    let align_args = |input: &str, out: &Path| -> Vec<String> {
        [
            "--start-from",
            "align",
            "--stop-after",
            "zipper",
            "-i",
            input,
            "--ref",
            &reference,
            "--aligner::command",
            &command,
            "-o",
            p(&out.join("out.bam")),
        ]
        .iter()
        .map(ToString::to_string)
        .collect()
    };
    let mut fused_run = vec!["runall".to_string()];
    fused_run.extend(align_args(p(&unmapped), &fused));
    run_ok(&fused_run, &format!("{test}: fused run"));

    let script = explain(&align_args("-", &seq));
    let copy = seq.join("out.input.bam");
    assert_eq!(
        block(&script, "save the streamed input (fgumi fastq and fgumi zipper both read it)")
            .last(),
        Some(&format!("mv -f -- \"$work_dir\"/input.bam {}", p(&copy)).as_str())
    );
    run_script_with_stdin(&script, dir, Some(&unmapped), test);
    assert_same_bam(&seq.join("out.bam"), &fused.join("out.bam"), test);

    // Run again with the saved copy as stdin: the copy is read before it is
    // replaced, so it survives intact and the run is reproduced again.
    let saved = std::fs::read(&copy).unwrap();
    assert!(!saved.is_empty(), "{test}: the saved copy is empty");
    std::fs::remove_file(seq.join("out.bam")).unwrap();
    run_script_with_stdin(&script, dir, Some(&copy), &format!("{test}: rerun on the copy"));
    assert_eq!(std::fs::read(&copy).unwrap(), saved, "{test}: the rerun changed the saved copy");
    assert_same_bam(&seq.join("out.bam"), &fused.join("out.bam"), &format!("{test}: rerun"));
    assert_eq!(listing(&seq), ["out.bam", "out.input.bam"], "{test}: the script left files behind");
}

/// With `--output` on stdout the intermediates go to a scratch directory the
/// script creates for itself and removes on exit: the script writes the fused
/// run's records to stdout and leaves nothing behind.
#[test]
fn explained_stdout_output_reproduces_the_run() {
    let test = "explained_stdout_output_reproduces_the_run";
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let input = Source::Input(Input::Unsorted).setup(dir, test).expect("unsorted input");
    let (fused, seq) = (dir.join("fused"), dir.join("seq"));
    std::fs::create_dir_all(&fused).unwrap();
    std::fs::create_dir_all(&seq).unwrap();
    let args_for = |output: &str| -> Vec<String> {
        let mut args: Vec<String> = SORT_TO_SIMPLEX.iter().map(ToString::to_string).collect();
        args.extend(input.iter().cloned());
        args.extend(["-o".to_string(), output.to_string()]);
        args
    };
    let mut argv = vec!["runall".to_string()];
    argv.extend(args_for(p(&fused.join("out.bam"))));
    run_ok(&argv, &format!("{test}: fused run"));

    let script = explain(&args_for("-"));
    assert!(
        script.contains("\nwork_dir=\"$(mktemp -d -- runall.work.XXXXXX)\"\n"),
        "{test}: no scratch directory in\n{script}"
    );
    let output = run_script_with_stdin(&script, &seq, None, test);
    std::fs::write(dir.join("stdout.bam"), &output.stdout).unwrap();
    assert_same_bam(&dir.join("stdout.bam"), &fused.join("out.bam"), test);
    assert_eq!(listing(&seq), Vec::<String>::new(), "{test}: the script left files behind");
}

/// Explaining a STAR chain creates no scratch directory, neither in
/// `FGUMI_TMP_DIRS` nor in the working directory: STAR's scratch is made by
/// the script, under its own per-execution scratch directory.
#[test]
fn explain_creates_no_star_scratch() {
    let tmp = tempfile::tempdir().unwrap();
    let (scratch, cwd) = (tmp.path().join("scratch"), tmp.path().join("cwd"));
    std::fs::create_dir(&scratch).unwrap();
    std::fs::create_dir(&cwd).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args([
            "runall",
            "--start-from",
            "align",
            "--stop-after",
            "zipper",
            "-i",
            "in.bam",
            "-o",
            "out.bam",
            "--ref",
            "ref.fa",
            "--aligner::preset",
            "star",
            "--aligner::index",
            "idx",
            "--explain",
        ])
        .current_dir(&cwd)
        .env("FGUMI_TMP_DIRS", &scratch)
        .output()
        .unwrap();
    assert!(output.status.success(), "{}", String::from_utf8_lossy(&output.stderr));
    let script = String::from_utf8(output.stdout).unwrap();
    assert_eq!(
        block(&script, "create the aligner's scratch directory").last(),
        Some(&"mkdir -- \"$work_dir\"/star")
    );
    assert_eq!(listing(&scratch), Vec::<String>::new(), "explain wrote to FGUMI_TMP_DIRS");
    assert_eq!(listing(&cwd), Vec::<String>::new(), "explain wrote to the working directory");
}

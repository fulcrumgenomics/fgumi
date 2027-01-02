//! End-to-end coverage for repeated sort inputs, with fixtures generated in Rust.

use crate::helpers::cram::normalize_cram_record;
use clap::Parser;
use fgumi_lib::commands::command::Command as _;
use fgumi_lib::commands::sort::Sort;
use fgumi_raw_bam::{RawRecord, SamBuilder, SamTag};
use noodles::{bam, sam};
use rstest::rstest;
use sam::alignment::io::Write as _;
use sam::header::record::value::map::{program::tag as pg_tag, read_group::tag as rg_tag};
use std::ffi::OsString;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::time::Duration;
use tempfile::TempDir;

use crate::helpers::{
    create_minimal_header, read_bam_output, to_record_buf, wait_or_kill, write_bam,
};

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:10000\n";
const FGUMI: &str = env!("CARGO_BIN_EXE_fgumi");

fn sort_args(inputs: &[&Path], output: &Path, order: &str) -> Vec<OsString> {
    let mut args = vec!["sort".into()];
    for input in inputs {
        args.extend(["-i".into(), input.as_os_str().to_owned()]);
    }
    args.extend([
        "-o".into(),
        output.as_os_str().to_owned(),
        "--order".into(),
        order.into(),
        "--threads".into(),
        "2".into(),
        "--max-memory".into(),
        "16M".into(),
    ]);
    args
}

/// The initial test-first case deliberately parses the real command, not a mock CLI.
#[rstest]
#[case::same_regular_path_twice(2)]
#[case::same_regular_path_three_times(3)]
fn repeated_regular_path_preserves_multiplicity(#[case] copies: usize) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let output = dir.path().join("output.bam");
    let record = SamBuilder::new()
        .read_name(b"read1")
        .ref_id(0)
        .pos(99)
        .mapq(60)
        .cigar_ops(&[4 << 4])
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .build();
    write_bam(&input, &create_minimal_header("chr1", 10000), std::slice::from_ref(&record));
    let inputs = vec![input.as_path(); copies];
    let command = Sort::try_parse_from(sort_args(&inputs, &output, "coordinate"))
        .expect("sort must accept repeated -i arguments");
    command.execute("fgumi sort").expect("sort repeated regular inputs");
    let (_, records) = read_bam_output(&output);
    assert_eq!(records, vec![to_record_buf(&record); copies]);
}

/// Parse generated SAM with noodles before encoding BAM; no external converter is needed.
fn write_alignment(path: &Path, header: &str, records: &[String], as_sam: bool) {
    let mut text = header.to_owned();
    for record in records {
        text.push_str(record);
        text.push('\n');
    }
    if as_sam {
        fs::write(path, text).unwrap();
        return;
    }
    let mut reader = sam::io::Reader::new(std::io::Cursor::new(text));
    let header = reader.read_header().expect("parse generated header");
    let mut writer = bam::io::Writer::new(fs::File::create(path).unwrap());
    writer.write_header(&header).unwrap();
    for record in reader.record_bufs(&header) {
        writer.write_alignment_record(&header, &record.expect("parse generated record")).unwrap();
    }
    writer.try_finish().unwrap();
}

fn mapped(name: &str, pos: usize, tags: &str) -> String {
    format!("{name}\t0\tchr1\t{pos}\t37\t4M\t*\t0\t0\tACGT\t?@AB{tags}")
}

/// Ignore aux-field order, but compare all mandatory fields, tag types and values.
fn canonical_line(line: &str) -> String {
    let fields: Vec<_> = line.split('\t').collect();
    assert!(fields.len() >= 11, "invalid SAM record: {line}");
    let mut tags = fields[11..].to_vec();
    tags.sort_unstable();
    fields[..11].iter().copied().chain(tags).collect::<Vec<_>>().join("\t")
}

fn output_lines(path: &Path) -> Vec<String> {
    let (header, records) = read_bam_output(path);
    let mut writer = sam::io::Writer::new(Vec::new());
    for record in records {
        writer.write_alignment_record(&header, &record).unwrap();
    }
    String::from_utf8(writer.into_inner()).unwrap().lines().map(canonical_line).collect()
}

fn assert_record_multiset(path: &Path, expected: &[String]) {
    let mut actual = output_lines(path);
    let mut expected: Vec<_> = expected.iter().map(|line| canonical_line(line)).collect();
    actual.sort_unstable();
    expected.sort_unstable();
    assert_eq!(actual, expected, "decoded record multiset (including multiplicities)");
}

fn names(path: &Path) -> Vec<String> {
    output_lines(path).iter().map(|line| line.split('\t').next().unwrap().to_owned()).collect()
}

struct Run {
    success: bool,
    stderr: String,
    stdout: Vec<u8>,
}

/// File-backed capture prevents a full stderr pipe from defeating the subprocess watchdog.
fn run_cli(args: &[OsString], stdin: Stdio) -> Run {
    let capture = TempDir::new().unwrap();
    let stderr = capture.path().join("stderr");
    let stdout = capture.path().join("stdout");
    let mut child = Command::new(FGUMI)
        .args(args)
        .env("RUST_LOG", "info")
        // Not the host's CRAM reference.
        .env_remove("FGUMI_REFERENCE")
        .env_remove("REF_PATH")
        .env_remove("REF_CACHE")
        .stdin(stdin)
        .stderr(fs::File::create(&stderr).unwrap())
        .stdout(fs::File::create(&stdout).unwrap())
        .spawn()
        .expect("spawn fgumi");
    let status = wait_or_kill(&mut child, Duration::from_secs(30));
    let stderr = fs::read_to_string(stderr).unwrap();
    let status = status.unwrap_or_else(|| panic!("fgumi timed out for {args:?}:\n{stderr}"));
    Run { success: status.success(), stderr, stdout: fs::read(stdout).unwrap() }
}

fn sort_success(inputs: &[&Path], output: &Path, order: &str) {
    let run = run_cli(&sort_args(inputs, output, order), Stdio::null());
    assert!(run.success, "{}", run.stderr);
}

fn verify(output: &Path, order: &str) {
    let args = [
        "sort".into(),
        "-i".into(),
        output.as_os_str().to_owned(),
        "--verify".into(),
        "--order".into(),
        order.into(),
    ];
    let run = run_cli(&args, Stdio::null());
    assert!(run.success, "verify failed: {}", run.stderr);
}

#[rstest]
#[case::coordinate("coordinate", &["read2", "read2", "read1", "read10", "read3"])]
#[case::queryname_lexicographic("queryname::lexicographic", &["read1", "read10", "read2", "read2", "read3"])]
#[case::queryname_natural("queryname::natural", &["read1", "read2", "read2", "read3", "read10"])]
#[case::template_coordinate("template-coordinate", &["read2", "read2", "read1", "read10", "read3"])]
fn globally_interleaves_all_sort_orders(
    #[case] order: &str,
    #[case] expected_names: &[&str],
    #[values(false, true)] mixed_sam_bam: bool,
) {
    let dir = TempDir::new().unwrap();
    // Deliberately misleading suffixes also exercise content-based detection.
    let first = dir.path().join("first.data");
    let second = dir.path().join("second.data");
    let output = dir.path().join("out.bam");
    let duplicate = mapped("read2", 100, "\tNM:i:1\tXY:B:i,1,-2,3\tRX:Z:AC-GT");
    let a = vec![mapped("read10", 300, "\tZZ:Z:first"), duplicate.clone(), duplicate];
    let b = vec![mapped("read3", 400, ""), mapped("read1", 200, "\tZZ:Z:second")];
    write_alignment(&first, HEADER, &a, mixed_sam_bam);
    // A different declared input order must not constrain an actual sort.
    write_alignment(&second, &HEADER.replace("SO:unsorted", "SO:queryname"), &b, false);
    sort_success(&[&first, &second], &output, order);
    assert_eq!(names(&output), expected_names);
    assert_record_multiset(&output, &[a, b].concat());
    verify(&output, order);
}

#[rstest]
#[case::bam_bam(false, false)]
#[case::sam_bam(true, false)]
#[case::bam_sam(false, true)]
#[case::sam_sam(true, true)]
fn preserves_paired_supplementary_and_unmapped_records(#[case] a_sam: bool, #[case] b_sam: bool) {
    let dir = TempDir::new().unwrap();
    let first = dir.path().join("first.data");
    let second = dir.path().join("second.data");
    let output = dir.path().join("out.bam");
    let a = vec![
        "pair\t147\tchr1\t201\t51\t4M\t=\t101\t-104\tTGCA\tABCD\tMC:Z:4M\tRX:Z:AA-TT".into(),
        "unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tNNNN\t!!!!\tZZ:Z:unmapped".into(),
    ];
    let b = vec![
        "pair\t2147\tchr1\t301\t20\t2S2M\t=\t201\t0\tACGT\t?@AB\tSA:Z:chr1,101,+,4M,60,0;".into(),
        "pair\t99\tchr1\t101\t60\t4M\t=\t201\t104\tACGT\t?@AB\tMC:Z:4M\tRX:Z:AA-TT".into(),
    ];
    write_alignment(&first, HEADER, &a, a_sam);
    write_alignment(&second, HEADER, &b, b_sam);
    sort_success(&[&first, &second], &output, "coordinate");
    assert_record_multiset(&output, &[a, b].concat());
    verify(&output, "coordinate");
}

#[rstest]
#[case::empty_first([true, false, false], &["read1", "read2"])]
#[case::empty_middle([false, true, false], &["read0", "read2"])]
#[case::empty_last([false, false, true], &["read0", "read1"])]
#[case::all_header_only([true, true, true], &[])]
fn header_only_inputs_keep_records_and_reconcile_headers(
    #[case] empty: [bool; 3],
    #[case] expected_names: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let paths: Vec<_> = (0..3).map(|i| dir.path().join(format!("input{i}.data"))).collect();
    let output = dir.path().join("out.bam");
    for (i, path) in paths.iter().enumerate() {
        let header = format!("{HEADER}@RG\tID:rg{i}\tSM:sample{i}\n");
        let records = if empty[i] { vec![] } else { vec![mapped(&format!("read{i}"), i + 1, "")] };
        write_alignment(path, &header, &records, i == 1);
    }
    sort_success(&paths.iter().map(PathBuf::as_path).collect::<Vec<_>>(), &output, "coordinate");
    assert_eq!(names(&output), expected_names);
    let (header, _) = read_bam_output(&output);
    let groups: Vec<_> = header.read_groups().keys().map(ToString::to_string).collect();
    assert_eq!(groups, ["rg0", "rg1", "rg2"]);
    assert_eq!(
        header.reference_sequences(),
        create_minimal_header("chr1", 10000).reference_sequences()
    );
    verify(&output, "coordinate");
}

#[rstest]
#[case::later_library_sorts_first(false, &["alpha", "zeta"], &["rg.1", "rg"], &["pg.1", "pg"])]
#[case::argument_order_reversed(true, &["alpha", "zeta"], &["rg", "rg.1"], &["pg", "pg.1"])]
fn real_rg_pg_collisions_rewrite_tags_before_library_sort(
    #[case] reverse: bool,
    #[case] expected_names: &[&str],
    #[case] expected_rgs: &[&str],
    #[case] expected_pgs: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let zeta = dir.path().join("zeta.bam");
    let alpha = dir.path().join("alpha.bam");
    let output = dir.path().join("out.bam");
    let zeta_header =
        format!("{HEADER}@PG\tID:pg\tPN:aligner\tVN:1\n@RG\tID:rg\tSM:zeta\tLB:zeta\tPG:pg\n");
    let alpha_header =
        format!("{HEADER}@PG\tID:pg\tPN:aligner\tVN:2\n@RG\tID:rg\tSM:alpha\tLB:alpha\tPG:pg\n");
    let zeta_record = mapped("zeta", 100, "\tRG:Z:rg\tPG:Z:pg\tMI:Z:1\tZZ:Z:keep-zeta");
    let alpha_record = mapped("alpha", 100, "\tRG:Z:rg\tPG:Z:pg\tMI:Z:1\tZZ:Z:keep-alpha");
    write_alignment(&zeta, &zeta_header, std::slice::from_ref(&zeta_record), false);
    write_alignment(&alpha, &alpha_header, std::slice::from_ref(&alpha_record), false);
    let inputs = if reverse { [&alpha, &zeta] } else { [&zeta, &alpha] };
    sort_success(&inputs.map(PathBuf::as_path), &output, "template-coordinate");
    assert_eq!(names(&output), expected_names);
    let expected = [alpha_record, zeta_record]
        .iter()
        .zip(expected_rgs.iter().zip(expected_pgs))
        .map(|(record, (rg, pg))| {
            record
                .replace("RG:Z:rg", &format!("RG:Z:{rg}"))
                .replace("PG:Z:pg", &format!("PG:Z:{pg}"))
        })
        .collect::<Vec<_>>();
    assert_record_multiset(&output, &expected);
    let (header, _) = read_bam_output(&output);
    assert_eq!(header.read_groups().len(), 2);
    // Each library keeps its own input's program, version included.
    for ((rg, pg), (library, version)) in
        expected_rgs.iter().zip(expected_pgs).zip([("alpha", "2"), ("zeta", "1")])
    {
        let group = header.read_groups().get(rg.as_bytes()).expect("translated RG declared");
        assert_eq!(group.other_fields().get(&rg_tag::LIBRARY).unwrap().to_string(), library);
        assert_eq!(group.other_fields().get(&rg_tag::PROGRAM).unwrap().to_string(), *pg);
        let program =
            header.programs().as_ref().get(pg.as_bytes()).expect("translated PG declared");
        assert_eq!(program.other_fields().get(&pg_tag::NAME).unwrap().to_string(), "aligner");
        assert_eq!(program.other_fields().get(&pg_tag::VERSION).unwrap().to_string(), version);
    }
    verify(&output, "template-coordinate");
}

#[rstest]
#[case::three_scatter_chunks(3)]
fn cl_only_scatter_program_chains_combine_without_splitting_rg(#[case] chunks: usize) {
    let dir = TempDir::new().unwrap();
    let output = dir.path().join("out.bam");
    let paths: Vec<_> = (0..chunks).map(|i| dir.path().join(format!("chunk{i}.bam"))).collect();
    let mut expected = Vec::new();
    for (i, path) in paths.iter().enumerate() {
        let header = format!(
            "{HEADER}@PG\tID:align\tPN:bwa-mem3\tVN:1\tCL:align chunk{i}\n\
             @PG\tID:zip\tPN:fgumi\tVN:1\tPP:align\tCL:fgumi zipper chunk{i}\n\
             @PG\tID:sort\tPN:fgumi\tVN:1\tPP:zip\tCL:fgumi sort chunk{i}\n\
             @RG\tID:rg\tSM:sample\tLB:library\tPG:sort\n"
        );
        let record =
            mapped(&format!("read{i}"), chunks - i, "\tRG:Z:rg\tPG:Z:sort\tZZ:Z:untouched");
        write_alignment(path, &header, std::slice::from_ref(&record), false);
        expected.push(record);
    }
    sort_success(&paths.iter().map(PathBuf::as_path).collect::<Vec<_>>(), &output, "coordinate");
    assert_record_multiset(&output, &expected);
    // Read the actual header: read_bam_output intentionally normalizes CL away.
    let mut reader = bam::io::Reader::new(fs::File::open(&output).unwrap());
    let header = reader.read_header().unwrap();
    assert_eq!(header.read_groups().keys().map(ToString::to_string).collect::<Vec<_>>(), ["rg"]);
    assert_eq!(header.programs().as_ref().len(), 4, "one three-program chain plus this sort's PG");
    for (id, parent, cl) in [
        ("align", None, "align chunk0"),
        ("zip", Some("align"), "fgumi zipper chunk0"),
        ("sort", Some("zip"), "fgumi sort chunk0"),
    ] {
        let program = header.programs().as_ref().get(id.as_bytes()).unwrap();
        assert_eq!(program.other_fields().get(&pg_tag::COMMAND_LINE).unwrap().to_string(), cl);
        assert_eq!(
            program
                .other_fields()
                .get(&pg_tag::PREVIOUS_PROGRAM_ID)
                .map(ToString::to_string)
                .as_deref(),
            parent
        );
    }
    assert_eq!(
        header
            .read_groups()
            .get("rg".as_bytes())
            .unwrap()
            .other_fields()
            .get(&rg_tag::PROGRAM)
            .unwrap()
            .to_string(),
        "sort"
    );
}

#[rstest]
#[case::length("@SQ\tSN:chr1\tLN:9999\n@SQ\tSN:chr2\tLN:20000\n")]
#[case::name("@SQ\tSN:chrX\tLN:10000\n@SQ\tSN:chr2\tLN:20000\n")]
#[case::order("@SQ\tSN:chr2\tLN:20000\n@SQ\tSN:chr1\tLN:10000\n")]
#[case::count("@SQ\tSN:chr1\tLN:10000\n")]
fn rejects_dictionary_mismatches_before_stdout(#[case] second_dictionary: &str) {
    let dir = TempDir::new().unwrap();
    let first = dir.path().join("first.bam");
    let second = dir.path().join("incompatible.bam");
    write_alignment(&first, &format!("{HEADER}@SQ\tSN:chr2\tLN:20000\n"), &[], false);
    write_alignment(&second, &format!("@HD\tVN:1.6\n{second_dictionary}"), &[], false);
    let run = run_cli(&sort_args(&[&first, &second], Path::new("-"), "coordinate"), Stdio::null());
    assert!(!run.success, "different dictionaries must fail");
    assert!(run.stdout.is_empty(), "header preparation must finish before stdout is written");
    assert!(run.stderr.contains("incompatible.bam"), "{}", run.stderr);
    assert!(
        run.stderr.to_lowercase().contains("reference")
            || run.stderr.to_lowercase().contains("sequence"),
        "{}",
        run.stderr
    );
}

#[rstest]
#[case::two_inputs(2)]
#[case::three_inputs(3)]
fn verify_rejects_multiple_inputs_before_opening_them(#[case] count: usize) {
    let dir = TempDir::new().unwrap();
    let mut args: Vec<OsString> = vec!["sort".into(), "--verify".into()];
    for i in 0..count {
        args.extend(["-i".into(), dir.path().join(format!("missing{i}.bam")).into_os_string()]);
    }
    let run = run_cli(&args, Stdio::null());
    assert!(!run.success);
    let message = run.stderr.to_lowercase();
    assert!(message.contains("verify"), "{}", run.stderr);
    assert!(
        message.contains("single")
            || message.contains("exactly one")
            || message.contains("multiple"),
        "{}",
        run.stderr
    );
    assert!(!message.contains("no such file"), "must validate before opening: {}", run.stderr);
}

#[cfg(unix)]
#[derive(Clone, Copy, Debug)]
enum Alias {
    SamePath,
    Symlink,
    Hardlink,
}

#[cfg(unix)]
#[rstest]
#[case::symlink_is_another_occurrence(Alias::Symlink)]
#[case::hardlink_is_another_occurrence(Alias::Hardlink)]
fn repeated_regular_file_aliases_are_not_deduplicated(#[case] alias: Alias) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("input.bam");
    let alias_path = dir.path().join("alias.bam");
    let output = dir.path().join("out.bam");
    let record = mapped("repeat", 100, "\tZZ:Z:preserve");
    write_alignment(&input, HEADER, std::slice::from_ref(&record), false);
    match alias {
        Alias::Symlink => std::os::unix::fs::symlink(&input, &alias_path).unwrap(),
        Alias::Hardlink => fs::hard_link(&input, &alias_path).unwrap(),
        Alias::SamePath => unreachable!("covered by the initial test-first case"),
    }
    sort_success(&[&input, &alias_path], &output, "coordinate");
    assert_record_multiset(&output, &[record.clone(), record]);
}

#[cfg(unix)]
#[rstest]
#[case::output_same_path_first(Alias::SamePath, false, 0)]
#[case::output_same_path_last(Alias::SamePath, false, 2)]
#[case::output_symlink_first(Alias::Symlink, false, 0)]
#[case::output_symlink_middle(Alias::Symlink, false, 1)]
#[case::output_symlink_last(Alias::Symlink, false, 2)]
#[case::output_hardlink_first(Alias::Hardlink, false, 0)]
#[case::output_hardlink_middle(Alias::Hardlink, false, 1)]
#[case::output_hardlink_last(Alias::Hardlink, false, 2)]
#[case::index_symlink_first(Alias::Symlink, true, 0)]
#[case::index_symlink_middle(Alias::Symlink, true, 1)]
#[case::index_symlink_last(Alias::Symlink, true, 2)]
#[case::index_hardlink_first(Alias::Hardlink, true, 0)]
#[case::index_hardlink_middle(Alias::Hardlink, true, 1)]
#[case::index_hardlink_last(Alias::Hardlink, true, 2)]
fn rejects_output_and_index_aliases_without_changing_inputs(
    #[case] alias: Alias,
    #[case] sidecar: bool,
    #[case] input_index: usize,
) {
    let dir = TempDir::new().unwrap();
    let paths: Vec<_> = (0..3).map(|i| dir.path().join(format!("input{i}.bam"))).collect();
    for (i, path) in paths.iter().enumerate() {
        write_alignment(path, HEADER, &[mapped(&format!("read{i}"), i + 1, "")], false);
    }
    let before: Vec<_> = paths.iter().map(|p| fs::read(p).unwrap()).collect();
    let output = if matches!(alias, Alias::SamePath) {
        paths[input_index].clone()
    } else {
        dir.path().join("out.bam")
    };
    let target = if sidecar { dir.path().join("out.bam.bai") } else { output.clone() };
    match alias {
        Alias::SamePath => {}
        Alias::Symlink => std::os::unix::fs::symlink(&paths[input_index], &target).unwrap(),
        Alias::Hardlink => fs::hard_link(&paths[input_index], &target).unwrap(),
    }
    if sidecar {
        fs::write(&output, b"existing destination").unwrap();
    }
    let output_before = fs::read(&output).unwrap();
    let mut args =
        sort_args(&paths.iter().map(PathBuf::as_path).collect::<Vec<_>>(), &output, "coordinate");
    if sidecar {
        args.push("--write-index".into());
    }
    let run = run_cli(&args, Stdio::null());
    assert!(!run.success, "must reject {alias:?} (sidecar={sidecar})");
    assert!(run.stderr.contains("same file") || run.stderr.contains("alias"), "{}", run.stderr);
    assert_eq!(paths.iter().map(|p| fs::read(p).unwrap()).collect::<Vec<_>>(), before);
    assert_eq!(fs::read(output).unwrap(), output_before);
    assert_eq!(fs::read(&target).unwrap(), before[input_index]);
    if matches!(alias, Alias::Symlink) {
        assert!(fs::symlink_metadata(target).unwrap().file_type().is_symlink());
    }
}

fn directory_entries(dir: &Path) -> Vec<OsString> {
    let mut entries =
        fs::read_dir(dir).unwrap().map(|e| e.unwrap().file_name()).collect::<Vec<_>>();
    entries.sort();
    entries
}

#[rstest]
#[case::incompatible_header(false)]
#[case::later_sam_decode_error(true)]
fn failure_preserves_existing_destination_index_and_cleans_staging(#[case] late_decode: bool) {
    let dir = TempDir::new().unwrap();
    let first = dir.path().join("first.bam");
    let second = dir.path().join("bad.sam");
    let output = dir.path().join("out.bam");
    let index = dir.path().join("out.bam.bai");
    let records: Vec<_> = (1..=100).rev().map(|i| mapped(&format!("read{i}"), i, "")).collect();
    write_alignment(&first, HEADER, &records, false);
    if late_decode {
        fs::write(
            &second,
            format!("{HEADER}{}\nmalformed\tSAM\trecord\n", mapped("valid-later", 101, "")),
        )
        .unwrap();
    } else {
        write_alignment(&second, &HEADER.replace("LN:10000", "LN:9999"), &[], true);
    }
    fs::write(&output, b"existing BAM destination must survive").unwrap();
    fs::write(&index, b"existing BAI destination must survive").unwrap();
    let before = directory_entries(dir.path());
    let mut args = sort_args(&[&first, &second], &output, "coordinate");
    args.extend(["--write-index".into(), "--tmp-dir".into(), dir.path().as_os_str().to_owned()]);
    let run = run_cli(&args, Stdio::null());
    assert!(!run.success, "invalid input must fail");
    // The log names every input, so look for the error's own words.
    let named = if late_decode {
        format!("input 2 ({}): Failed to parse SAM record", second.display())
    } else {
        "bad.sam".to_owned()
    };
    assert!(run.stderr.contains(&named), "{named}\n{}", run.stderr);
    assert_eq!(fs::read(output).unwrap(), b"existing BAM destination must survive");
    assert_eq!(fs::read(index).unwrap(), b"existing BAI destination must survive");
    assert_eq!(directory_entries(dir.path()), before, "no abandoned staged output or spill files");
}

/// Kill and reap producers even when a sort assertion or timeout unwinds the test.
struct Producer(Child);

impl Drop for Producer {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}

#[cfg(unix)]
#[rstest]
#[case::stdin_first(0, "-")]
#[case::stdin_middle(1, "-")]
#[case::stdin_last(2, "-")]
#[case::dev_stdin_first(0, "/dev/stdin")]
#[case::dev_stdin_middle(1, "/dev/stdin")]
#[case::dev_stdin_last(2, "/dev/stdin")]
fn stdin_at_each_input_position(
    #[case] position: usize,
    #[case] spelling: &str,
    #[values(false, true)] regular_file_stdin: bool,
) {
    let dir = TempDir::new().unwrap();
    let paths: Vec<_> = (0..3).map(|i| dir.path().join(format!("input{i}.bam"))).collect();
    let output = dir.path().join("out.bam");
    let mut expected = Vec::new();
    for (i, path) in paths.iter().enumerate() {
        let record = mapped(&format!("read{i}"), 3 - i, "\tZZ:Z:keep");
        write_alignment(path, HEADER, std::slice::from_ref(&record), false);
        expected.push(record);
    }
    let mut producer = None;
    let stdin = if regular_file_stdin {
        Stdio::from(fs::File::open(&paths[position]).unwrap())
    } else {
        let mut child =
            Command::new("cat").arg(&paths[position]).stdout(Stdio::piped()).spawn().unwrap();
        let pipe = child.stdout.take().unwrap();
        producer = Some(Producer(child));
        Stdio::from(pipe)
    };
    let mut inputs: Vec<_> = paths.iter().map(PathBuf::as_path).collect();
    inputs[position] = Path::new(spelling);
    let run = run_cli(&sort_args(&inputs, &output, "coordinate"), stdin);
    assert!(run.success, "{}", run.stderr);
    if let Some(producer) = producer.as_mut() {
        assert!(
            wait_or_kill(&mut producer.0, Duration::from_secs(5))
                .expect("stdin producer hung")
                .success()
        );
    }
    assert_eq!(names(&output), ["read2", "read1", "read0"]);
    assert_record_multiset(&output, &expected);
}

#[cfg(unix)]
#[rstest]
#[case::three_independent_producers(3)]
fn multiple_independent_fifos_complete_with_controlled_producers(#[case] count: usize) {
    let dir = TempDir::new().unwrap();
    let output = dir.path().join("out.bam");
    let mut inputs = Vec::new();
    let mut producers = Vec::new();
    let mut expected = Vec::new();
    for i in 0..count {
        let source = dir.path().join(format!("source{i}.sam"));
        let fifo = dir.path().join(format!("fifo{i}"));
        // More than a pipe's capacity forces later producers to wait while earlier inputs drain.
        let records: Vec<_> = (0..1500)
            .rev()
            .map(|j| mapped(&format!("read{i}-{j}"), j + 1, "\tZZ:Z:independent"))
            .collect();
        write_alignment(&source, HEADER, &records, true);
        assert!(fs::metadata(&source).unwrap().len() > 64 * 1024);
        assert!(Command::new("mkfifo").arg(&fifo).status().unwrap().success());
        // exec makes the tracked child the writer once its blocking FIFO open succeeds.
        let child = Command::new("sh")
            .args(["-c", "exec cat \"$1\" > \"$2\"", "fifo-producer"])
            .arg(&source)
            .arg(&fifo)
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        producers.push(Producer(child));
        inputs.push(fifo);
        expected.extend(records);
    }
    let run = run_cli(
        &sort_args(&inputs.iter().map(PathBuf::as_path).collect::<Vec<_>>(), &output, "coordinate"),
        Stdio::null(),
    );
    assert!(run.success, "{}", run.stderr);
    for producer in &mut producers {
        assert!(
            wait_or_kill(&mut producer.0, Duration::from_secs(5))
                .expect("FIFO producer hung")
                .success()
        );
    }
    assert_record_multiset(&output, &expected);
    verify(&output, "coordinate");
}

#[cfg(unix)]
#[rstest]
#[case::stdin_spellings(true, false)]
#[case::fifo_same_path(false, false)]
#[case::fifo_symlink(false, true)]
fn repeated_streams_are_rejected_before_opening(#[case] stdin: bool, #[case] symlink: bool) {
    let dir = TempDir::new().unwrap();
    let output = dir.path().join("out.bam");
    let fifo = dir.path().join("fifo");
    let link = dir.path().join("link");
    let inputs = if stdin {
        [Path::new("-"), Path::new("/dev/stdin")]
    } else {
        assert!(Command::new("mkfifo").arg(&fifo).status().unwrap().success());
        if symlink {
            std::os::unix::fs::symlink(&fifo, &link).unwrap();
        }
        [fifo.as_path(), if symlink { link.as_path() } else { fifo.as_path() }]
    };
    // No FIFO producer: opening before the repeated-stream check would hit the watchdog.
    let run = run_cli(&sort_args(&inputs, &output, "coordinate"), Stdio::null());
    assert!(!run.success);
    let message = run.stderr.to_lowercase();
    assert!(message.contains("stream") || message.contains("stdin"), "{}", run.stderr);
    assert!(!output.exists());
}

#[rstest]
#[case::coordinate("coordinate")]
#[case::queryname_lexicographic("queryname::lexicographic")]
#[case::queryname_natural("queryname::natural")]
#[case::template_coordinate("template-coordinate")]
fn multi_input_spills_and_consolidates_without_losing_records(
    #[case] order: &str,
    #[values("zstd", "bgzf")] codec: &str,
) {
    let dir = TempDir::new().unwrap();
    let first = dir.path().join("first.bam");
    let second = dir.path().join("second.bam");
    let output = dir.path().join("out.bam");
    let expected: Vec<_> = (0..4000)
        .map(|i| {
            mapped(&format!("read{:05}", (i * 37) % 4000), (i * 37) % 9000 + 1, "\tZZ:Z:retained")
        })
        .collect();
    write_alignment(&first, HEADER, &expected[..2000], false);
    write_alignment(&second, HEADER, &expected[2000..], false);
    let mut args = sort_args(&[&first, &second], &output, order);
    let budget = args.iter().position(|arg| arg == "--max-memory").unwrap() + 1;
    args[budget] = "64K".into();
    args.extend([
        "--memory-per-thread".into(),
        "false".into(),
        "--max-temp-files".into(),
        "2".into(),
        "--temp-codec".into(),
        codec.into(),
        "--tmp-dir".into(),
        dir.path().as_os_str().to_owned(),
    ]);
    let run = run_cli(&args, Stdio::null());
    assert!(run.success, "{}", run.stderr);
    let runs = crate::helpers::chain_spec::logged_count(&run.stderr, "Spill runs:")
        .expect("the fixture must actually spill");
    assert!(runs > 2, "{runs} runs did not exercise consolidation: {}", run.stderr);
    assert!(run.stderr.contains("Consolidating "), "{}", run.stderr);
    assert_record_multiset(&output, &expected);
    verify(&output, order);
}

#[rstest]
#[case::automatic(&[], "CRC verify: on")]
#[case::forced_on(&["--check-crc"], "CRC verify: on")]
#[case::forced_off(&["--no-check-crc"], "CRC verify: off")]
fn multi_input_reports_one_crc_policy_and_sequential_read_warning(
    #[case] extra: &[&str],
    #[case] crc_line: &str,
) {
    let dir = TempDir::new().unwrap();
    let first = dir.path().join("first.bam");
    let second = dir.path().join("second.bam");
    let output = dir.path().join("out.bam");
    write_alignment(&first, HEADER, &[mapped("first", 20, "")], false);
    write_alignment(&second, HEADER, &[mapped("second", 10, "")], false);
    let mut args = sort_args(&[&first, &second], &output, "coordinate");
    args.extend(["--read-streams".into(), "2".into()]);
    args.extend(extra.iter().map(OsString::from));
    let run = run_cli(&args, Stdio::null());
    assert!(run.success, "{}", run.stderr);
    assert_eq!(run.stderr.matches("CRC verify:").count(), 1, "{}", run.stderr);
    assert!(run.stderr.contains(crc_line), "{}", run.stderr);
    assert_eq!(run.stderr.matches("reading the inputs sequentially").count(), 1, "{}", run.stderr);
}

#[test]
fn multi_input_key_lanes_are_global_and_full_allows_later_tags() {
    let dir = TempDir::new().unwrap();
    let first = dir.path().join("first.bam");
    let second = dir.path().join("second.bam");
    let output = dir.path().join("out.bam");
    let records = [mapped("first", 20, ""), mapped("second", 10, "\tCB:Z:cell1\tMI:Z:123")];
    write_alignment(&first, HEADER, &records[..1], false);
    write_alignment(&second, HEADER, &records[1..], false);
    let mut args = sort_args(&[&first, &second], &output, "template-coordinate");
    let run = run_cli(&args, Stdio::null());
    assert!(!run.success);
    assert!(run.stderr.contains("--key-types full"), "{}", run.stderr);
    assert!(!output.exists());
    args.extend(["--key-types".into(), "full".into()]);
    let run = run_cli(&args, Stdio::null());
    assert!(run.success, "{}", run.stderr);
    assert_record_multiset(&output, &records);
    verify(&output, "template-coordinate");
}

/// Keep the header CRC valid: header verification is unconditional, unlike body verification.
fn write_block_separated_bam(
    path: &Path,
    header: &sam::Header,
    records: &[RawRecord],
    corrupt_body_crc: bool,
) {
    assert!(!records.is_empty(), "the body block holds the records");
    write_cut_bam(path, header, &framed(records), &[]);
    if corrupt_body_crc {
        // The body block's CRC32 sits just before its ISIZE, ahead of the EOF marker.
        let mut bytes = fs::read(path).unwrap();
        let crc = bytes.len() - fgumi_bgzf::BGZF_EOF.len() - 8;
        bytes[crc] ^= 1;
        fs::write(path, bytes).unwrap();
    }
}

#[derive(Clone, Copy, Debug)]
enum CrcRoute {
    Copy,
    StdinFirst,
    Rewrite,
}

/// `runall` sorts several inputs under the same policy: every body block is
/// verified, stdin included, and a damaged one names its input.
#[rstest]
#[case::file_first(false)]
#[case::stdin_first(true)]
fn runall_verifies_every_input(#[case] stdin_first: bool) {
    let dir = TempDir::new().unwrap();
    let first = dir.path().join("first.bam");
    let second = dir.path().join("bad-crc.bam");
    let output = dir.path().join("out.bam");
    write_alignment(&first, HEADER, &[mapped("first", 20, "")], false);
    let record = SamBuilder::new()
        .read_name(b"badcrc")
        .ref_id(0)
        .pos(9)
        .mapq(37)
        .cigar_ops(&[4 << 4])
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .build();
    write_block_separated_bam(&second, &HEADER.parse().unwrap(), &[record], true);
    let (first_input, stdin) = if stdin_first {
        (Path::new("-"), Stdio::from(fs::File::open(&first).unwrap()))
    } else {
        (first.as_path(), Stdio::null())
    };
    let run = run_cli(&runall_sort_args(&[first_input, &second], &output), stdin);
    assert!(!run.success, "{}", run.stderr);
    let named = format!("input 2 ({}): ", second.display());
    assert!(
        run.stderr.lines().any(|line| line.contains(&named) && line.to_lowercase().contains("crc")),
        "one line names the damaged input: {}",
        run.stderr
    );
}

fn runall_sort_args(inputs: &[&Path], output: &Path) -> Vec<OsString> {
    let mut args: Vec<OsString> =
        ["runall", "--start-from", "sort", "--stop-after", "sort"].map(OsString::from).into();
    for input in inputs {
        args.extend(["-i".into(), input.as_os_str().to_owned()]);
    }
    args.extend(["-o".into(), output.as_os_str().to_owned()]);
    args
}

/// `runall` names its own flag for the key lanes the first record lacks, and
/// that flag works; the note about several inputs appears only with several.
#[rstest]
#[case::one_input(1)]
#[case::two_inputs(2)]
fn runall_key_lane_advice_names_its_own_flag(#[case] count: usize) {
    let dir = TempDir::new().unwrap();
    let output = dir.path().join("out.bam");
    let records = [mapped("first", 20, ""), mapped("second", 10, "\tCB:Z:cell1\tMI:Z:123")];
    let inputs: Vec<PathBuf> = (0..count).map(|i| dir.path().join(format!("{i}.bam"))).collect();
    for (input, records) in inputs.iter().zip(records.chunks(records.len() / count)) {
        write_alignment(input, HEADER, records, false);
    }
    let inputs: Vec<&Path> = inputs.iter().map(PathBuf::as_path).collect();
    let mut args = runall_sort_args(&inputs, &output);
    let run = run_cli(&args, Stdio::null());
    assert!(!run.success);
    assert!(run.stderr.contains("--key-types is --sort::key-types"), "{}", run.stderr);
    assert_eq!(run.stderr.contains("use --sort::key-types full"), count > 1, "{}", run.stderr);
    args.extend(["--sort::key-types".into(), "full".into()]);
    let run = run_cli(&args, Stdio::null());
    assert!(run.success, "{}", run.stderr);
    assert_record_multiset(&output, &records);
}

#[rstest]
#[case::copy_default(CrcRoute::Copy, &[], false)]
#[case::copy_checked(CrcRoute::Copy, &["--check-crc"], false)]
#[case::copy_unchecked(CrcRoute::Copy, &["--no-check-crc"], true)]
#[case::stdin_first_default(CrcRoute::StdinFirst, &[], false)]
#[case::stdin_first_checked(CrcRoute::StdinFirst, &["--check-crc"], false)]
#[case::stdin_first_unchecked(CrcRoute::StdinFirst, &["--no-check-crc"], true)]
#[case::rewrite_default(CrcRoute::Rewrite, &[], false)]
#[case::rewrite_checked(CrcRoute::Rewrite, &["--check-crc"], false)]
#[case::rewrite_unchecked(CrcRoute::Rewrite, &["--no-check-crc"], true)]
fn multi_input_crc_policy_reaches_later_decoder(
    #[case] route: CrcRoute,
    #[case] extra: &[&str],
    #[case] succeeds: bool,
) {
    let dir = TempDir::new().unwrap();
    let first = dir.path().join("first.bam");
    let second = dir.path().join("bad-crc.bam");
    let output = dir.path().join("out.bam");
    let first_header = format!("{HEADER}@PG\tID:pg\tPN:aligner\tVN:1\n@RG\tID:rg\tSM:first\n");
    let second_header = if matches!(route, CrcRoute::Rewrite) {
        format!("{HEADER}@PG\tID:pg\tPN:aligner\tVN:2\n@RG\tID:rg\tSM:second\n")
    } else {
        first_header.clone()
    };
    let first_record = mapped("first", 20, "\tRG:Z:rg\tPG:Z:pg\tRX:Z:first");
    write_alignment(&first, &first_header, std::slice::from_ref(&first_record), false);
    let record = SamBuilder::new()
        .read_name(b"badcrc")
        .ref_id(0)
        .pos(9)
        .mapq(37)
        .cigar_ops(&[4 << 4])
        .sequence(b"ACGT")
        .qualities(&[30, 31, 32, 33])
        .add_string_tag(SamTag::RG, "rg".as_bytes())
        .add_string_tag(SamTag::PG, "pg".as_bytes())
        .add_string_tag(SamTag::RX, b"AC-GT")
        .build();
    write_block_separated_bam(&second, &second_header.parse().unwrap(), &[record], true);
    let mut producer = if matches!(route, CrcRoute::StdinFirst) {
        Some(Producer(Command::new("cat").arg(&first).stdout(Stdio::piped()).spawn().unwrap()))
    } else {
        None
    };
    let (first_input, stdin) = if let Some(producer) = producer.as_mut() {
        (Path::new("-"), Stdio::from(producer.0.stdout.take().unwrap()))
    } else {
        (first.as_path(), Stdio::null())
    };
    let mut args = sort_args(&[first_input, &second], &output, "coordinate");
    args.extend(extra.iter().map(OsString::from));
    let run = run_cli(&args, stdin);
    assert_eq!(run.success, succeeds, "{}", run.stderr);
    if let Some(producer) = producer.as_mut() {
        assert!(
            wait_or_kill(&mut producer.0, Duration::from_secs(5))
                .expect("stdin producer hung")
                .success()
        );
    }
    if succeeds {
        let tags = if matches!(route, CrcRoute::Rewrite) {
            "\tRG:Z:rg.1\tPG:Z:pg.1\tRX:Z:AC-GT"
        } else {
            "\tRG:Z:rg\tPG:Z:pg\tRX:Z:AC-GT"
        };
        assert_record_multiset(&output, &[first_record, mapped("badcrc", 10, tags)]);
        verify(&output, "coordinate");
    } else {
        let named = format!("input 2 ({}): ", second.display());
        assert!(
            run.stderr
                .lines()
                .any(|line| line.contains(&named) && line.to_lowercase().contains("crc")),
            "one line names the damaged input: {}",
            run.stderr
        );
        assert!(!output.exists());
    }
}

#[rstest]
#[case::unterminated_z(b"ZZZunterminated")]
#[case::truncated_b_array(b"XYBi\x02\0\0\0\x01\0\0\0")]
#[case::invalid_trailing_aux(b"XY?")]
fn malformed_aux_in_rewritten_input_preserves_destination(#[case] aux: &[u8]) {
    let dir = TempDir::new().unwrap();
    let first = dir.path().join("first.bam");
    let second = dir.path().join("malformed-aux.bam");
    let output = dir.path().join("out.bam");
    let index = dir.path().join("out.bam.bai");
    let first_header = format!("{HEADER}@PG\tID:pg\tVN:1\n@RG\tID:rg\tSM:first\n");
    let second_header = format!("{HEADER}@PG\tID:pg\tVN:2\n@RG\tID:rg\tSM:second\n");
    write_alignment(&first, &first_header, &[mapped("first", 20, "\tRG:Z:rg\tPG:Z:pg")], false);
    let valid = SamBuilder::new()
        .read_name(b"valid-core")
        .ref_id(0)
        .pos(9)
        .mapq(37)
        .cigar_ops(&[4 << 4])
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .add_string_tag(SamTag::RG, "rg".as_bytes())
        .add_string_tag(SamTag::PG, "pg".as_bytes())
        .build();
    let mut malformed = valid.clone();
    malformed.as_mut_vec().extend_from_slice(aux);
    write_block_separated_bam(&second, &second_header.parse().unwrap(), &[valid, malformed], false);
    fs::write(&output, b"existing BAM destination must survive").unwrap();
    fs::write(&index, b"existing BAI destination must survive").unwrap();
    let before = directory_entries(dir.path());
    let mut args = sort_args(&[&first, &second], &output, "coordinate");
    args.extend(["--write-index".into(), "--tmp-dir".into(), dir.path().as_os_str().to_owned()]);
    let run = run_cli(&args, Stdio::null());
    assert!(!run.success, "malformed aux in a rewritten record must fail");
    assert!(run.stderr.contains("malformed-aux.bam"), "{}", run.stderr);
    assert!(run.stderr.contains("auxiliary fields"), "{}", run.stderr);
    assert_eq!(fs::read(output).unwrap(), b"existing BAM destination must survive");
    assert_eq!(fs::read(index).unwrap(), b"existing BAI destination must survive");
    assert_eq!(directory_entries(dir.path()), before, "no abandoned staged output or spill files");
}

#[test]
#[ignore = "requires samtools"]
fn multi_input_coordinate_index_supports_region_queries() {
    let dir = TempDir::new().unwrap();
    let first = dir.path().join("first.bam");
    let second = dir.path().join("second.sam");
    let output = dir.path().join("out.bam");
    let records = [
        mapped("outside", 1000, "\tZZ:Z:outside"),
        mapped("inside1", 20, "\tNM:i:1\tZZ:Z:first"),
        mapped("inside2", 10, "\tNM:i:2\tZZ:Z:second"),
    ];
    write_alignment(&first, HEADER, &records[..2], false);
    write_alignment(&second, HEADER, &records[2..], true);
    let mut args = sort_args(&[&first, &second], &output, "coordinate");
    args.push("--write-index".into());
    let run = run_cli(&args, Stdio::null());
    assert!(run.success, "{}", run.stderr);
    assert_record_multiset(&output, &records);
    let query =
        Command::new("samtools").arg("view").arg(&output).arg("chr1:5-30").output().unwrap();
    assert!(query.status.success(), "{}", String::from_utf8_lossy(&query.stderr));
    let mut actual: Vec<_> =
        String::from_utf8(query.stdout).unwrap().lines().map(canonical_line).collect();
    let mut expected: Vec<_> = records[1..].iter().map(|line| canonical_line(line)).collect();
    actual.sort_unstable();
    expected.sort_unstable();
    assert_eq!(actual, expected, "indexed region must return the exact record multiset");
}

// ── Inputs ending mid-record ────────────────────────────────────────────────

fn raw_mapped(name: &str, pos: i32) -> RawRecord {
    SamBuilder::new()
        .read_name(name.as_bytes())
        .sequence(b"ACGT")
        .qualities(&[30; 4])
        .ref_id(0)
        .pos(pos)
        .mapq(60)
        .cigar_ops(&[4 << 4])
        .build()
}

fn framed(records: &[RawRecord]) -> Vec<u8> {
    let mut bytes = Vec::new();
    fgumi_raw_bam::write_raw_records(&mut bytes, records).unwrap();
    bytes
}

/// A BAM of `body` (framed record bytes, possibly ending mid-record) behind its
/// own header block, cut into BGZF blocks at the `cuts` offsets into `body`,
/// with a valid EOF marker: well-formed BGZF whatever the record bytes.
fn write_cut_bam(path: &Path, header: &sam::Header, body: &[u8], cuts: &[usize]) {
    let mut header_bytes = Vec::new();
    fgumi_bam_io::write_bam_header(&mut header_bytes, header).unwrap();
    let mut out = fgumi_bgzf::compress_to_vec(&header_bytes, 0).unwrap();
    let mut start = 0;
    for end in cuts.iter().copied().chain(std::iter::once(body.len())) {
        if end > start {
            out.extend(fgumi_bgzf::compress_to_vec(&body[start..end], 0).unwrap());
        }
        start = end;
    }
    out.extend(fgumi_bgzf::BGZF_EOF);
    fs::write(path, out).unwrap();
}

/// How the bad input is cut short.
#[derive(Clone, Copy, Debug)]
enum Cut {
    /// Ends after a `B:C` array's declaration; its missing payload is exactly
    /// as long as the next input's first framed record.
    ArrayPayload,
    /// Ends inside the 32 fixed bytes of a record.
    Core,
}

/// `whole` complete records then one cut short by `cut`, sized against `next`.
fn cut_body(names: &[&str], cut: Cut, next: &[u8]) -> (Vec<u8>, usize) {
    let whole: Vec<_> = names
        .iter()
        .enumerate()
        .map(|(i, n)| raw_mapped(n, 10 + i32::try_from(i).unwrap()))
        .collect();
    let mut body = framed(&whole);
    let partial_at = body.len();
    let last = raw_mapped("cut", 50);
    match cut {
        Cut::ArrayPayload => {
            let mut record = last.as_ref().to_vec();
            record.extend_from_slice(b"XBBC");
            record.extend_from_slice(&u32::try_from(next.len()).unwrap().to_le_bytes());
            body.extend_from_slice(
                &u32::try_from(record.len() + next.len()).unwrap().to_le_bytes(),
            );
            body.extend_from_slice(&record);
        }
        Cut::Core => {
            body.extend_from_slice(&framed(std::slice::from_ref(&last))[..4 + 10]);
        }
    }
    (body, partial_at)
}

/// An input that ends mid-record fails the sort, naming that input, instead
/// of being completed by the next input's bytes, in every order, with or
/// without body CRC checks, whether the cut record starts its own BGZF block
/// or not, and whichever input is cut. No output is published.
#[rstest]
#[case::array_payload_coordinate(Cut::ArrayPayload, "coordinate", 0, 2, false, false)]
#[case::array_payload_queryname(Cut::ArrayPayload, "queryname::lexicographic", 0, 2, false, false)]
#[case::array_payload_queryname_natural(
    Cut::ArrayPayload,
    "queryname::natural",
    0,
    2,
    false,
    false
)]
#[case::array_payload_template(Cut::ArrayPayload, "template-coordinate", 0, 2, false, false)]
#[case::array_payload_no_check_crc(Cut::ArrayPayload, "coordinate", 0, 2, false, true)]
#[case::array_payload_at_block_edge(Cut::ArrayPayload, "coordinate", 0, 2, true, false)]
#[case::core_mid_block(Cut::Core, "coordinate", 0, 2, false, false)]
#[case::core_at_block_edge(Cut::Core, "template-coordinate", 0, 2, true, false)]
#[case::middle_of_three(Cut::ArrayPayload, "coordinate", 1, 3, false, false)]
#[case::last_input(Cut::Core, "coordinate", 1, 2, false, false)]
fn rejects_an_input_ending_mid_record(
    #[case] cut: Cut,
    #[case] order: &str,
    #[case] bad: usize,
    #[case] inputs: usize,
    #[case] block_edge: bool,
    #[case] no_check_crc: bool,
) {
    let dir = TempDir::new().unwrap();
    let header: sam::Header = HEADER.parse().unwrap();
    let next = framed(&[raw_mapped("next", 30)]);
    let paths: Vec<PathBuf> = (0..inputs).map(|i| dir.path().join(format!("in{i}.bam"))).collect();
    for (i, path) in paths.iter().enumerate() {
        if i == bad {
            let (body, partial_at) = cut_body(&["a1", "a2"], cut, &next);
            let cuts = if block_edge { vec![partial_at] } else { vec![] };
            write_cut_bam(path, &header, &body, &cuts);
        } else {
            let first = framed(&[raw_mapped("next", 30)]);
            let rest = framed(&[raw_mapped(&format!("b{i}"), 40)]);
            write_cut_bam(path, &header, &[first, rest].concat(), &[]);
        }
    }
    let output = dir.path().join("out.bam");
    let refs: Vec<&Path> = paths.iter().map(PathBuf::as_path).collect();
    let mut args = sort_args(&refs, &output, order);
    if no_check_crc {
        args.push("--no-check-crc".into());
    }
    let run = run_cli(&args, Stdio::null());
    assert!(!run.success, "an input ending mid-record must fail the sort");
    // The boundary error names the next input; only the last input's cut is
    // found at the end of the stream. A cut record completed by the next
    // input's bytes and caught only at the end would name neither.
    let named = format!("input {} ({})", bad + 1, paths[bad].display());
    let found_at = match paths.get(bad + 1) {
        Some(next) => format!("where input {} ({}) begins", bad + 2, next.display()),
        None => "final record incomplete at end of input".to_owned(),
    };
    assert!(
        run.stderr.lines().any(|line| {
            line.contains(&format!("{named}: truncated BAM")) && line.contains(&found_at)
        }),
        "one error line names {named} as truncated, {found_at}:\n{}",
        run.stderr
    );
    assert!(!output.exists(), "no output is published");
}

/// Complete inputs pass through unchanged whether a record ends on a BGZF
/// block edge or straddles blocks of one input.
#[rstest]
#[case::record_ends_at_block_edge(true)]
#[case::record_straddles_blocks(false)]
fn complete_inputs_with_any_block_layout_sort(#[case] at_record_edge: bool) {
    let dir = TempDir::new().unwrap();
    let header: sam::Header = HEADER.parse().unwrap();
    let records: Vec<_> = (0..6).map(|i| raw_mapped(&format!("r{i}"), 100 - i * 7)).collect();
    let paths: Vec<PathBuf> = (0..2).map(|i| dir.path().join(format!("in{i}.bam"))).collect();
    for (path, chunk) in paths.iter().zip(records.chunks(3)) {
        let body = framed(chunk);
        let edge = framed(&chunk[..1]).len();
        let cut = if at_record_edge { edge } else { edge + 9 };
        write_cut_bam(path, &header, &body, &[cut]);
    }
    let output = dir.path().join("out.bam");
    let refs: Vec<&Path> = paths.iter().map(PathBuf::as_path).collect();
    sort_success(&refs, &output, "coordinate");
    let mut expected: Vec<String> = (0..6)
        .map(|i| format!("r{i}\t0\tchr1\t{}\t60\t4M\t*\t0\t0\tACGT\t????", 101 - i * 7))
        .collect();
    expected.sort_unstable();
    assert_record_multiset(&output, &expected);
    verify(&output, "coordinate");
}

/// `count - 2` block edges that give a one-block header plus `body` `count` blocks.
fn block_edges(body: &[u8], count: usize) -> Vec<usize> {
    (1..count - 1).map(|i| i * body.len() / (count - 1)).collect()
}

/// An input whose records are renamed and that ends mid-record fails with a
/// truncation error naming it, also when it holds exactly the 16 blocks read at
/// a time, so that its end is found apart from its last bytes. No output is
/// published.
#[rstest]
#[case::array_payload(Cut::ArrayPayload)]
#[case::core(Cut::Core)]
fn rejects_a_rewritten_input_ending_mid_record(
    #[case] cut: Cut,
    #[values(2, 16, 17, 32)] blocks: usize,
) {
    let dir = TempDir::new().unwrap();
    let rg = |sample: &str| -> sam::Header {
        format!("{HEADER}@RG\tID:rg\tSM:{sample}\n").parse().unwrap()
    };
    let next = framed(&[raw_mapped("next", 30)]);
    let paths: Vec<PathBuf> = (0..3).map(|i| dir.path().join(format!("in{i}.bam"))).collect();
    write_cut_bam(&paths[0], &rg("a"), &framed(&[raw_mapped("a0", 20)]), &[]);
    // The same @RG ID with another sample: this input is renamed, so rewritten.
    let (body, _) = cut_body(&["b1", "b2"], cut, &next);
    write_cut_bam(&paths[1], &rg("b"), &body, &block_edges(&body, blocks));
    write_cut_bam(&paths[2], &rg("a"), &next, &[]);
    let output = dir.path().join("out.bam");
    let refs: Vec<&Path> = paths.iter().map(PathBuf::as_path).collect();
    let run = run_cli(&sort_args(&refs, &output, "coordinate"), Stdio::null());
    assert!(!run.success, "an input ending mid-record must fail the sort");
    assert!(run.stderr.contains("@RG rg renamed to rg.1"), "input 2 is rewritten:\n{}", run.stderr);
    let named = format!("input 2 ({}): truncated BAM", paths[1].display());
    assert!(
        run.stderr.lines().any(|line| line.contains(&named)),
        "error names {named}:\n{}",
        run.stderr
    );
    assert!(!output.exists(), "no output is published");
}

/// A record too short to be one is reported against the input holding it, not
/// just as a malformed record somewhere in the combined stream.
#[rstest]
#[case::first_input(0)]
#[case::middle_input(1)]
#[case::last_input(2)]
fn a_malformed_record_names_its_input(#[case] bad: usize) {
    let dir = TempDir::new().unwrap();
    let output = dir.path().join("out.bam");
    let header: sam::Header = HEADER.parse().unwrap();
    let paths: Vec<_> = (0..3).map(|i| dir.path().join(format!("in{i}.bam"))).collect();
    for (i, path) in paths.iter().enumerate() {
        let mut body = framed(&[raw_mapped(&format!("read{i}"), 10)]);
        if i == bad {
            // A frame of 8 bytes: shorter than a record's 32 fixed bytes.
            body.extend(8u32.to_le_bytes());
            body.extend([0u8; 8]);
        }
        write_cut_bam(path, &header, &body, &[]);
    }
    let inputs: Vec<_> = paths.iter().map(PathBuf::as_path).collect();
    let run = run_cli(&sort_args(&inputs, &output, "coordinate"), Stdio::null());
    assert!(!run.success, "{}", run.stderr);
    let named = format!("input {} ({}): ", bad + 1, paths[bad].display());
    assert!(
        run.stderr
            .lines()
            .any(|line| line.contains(&named) && line.contains("shorter than a BAM record")),
        "one line names {named:?}: {}",
        run.stderr
    );
    assert!(!output.exists());
}

// ── Renaming on the worker pool ─────────────────────────────────────────────

/// Unsorted records of `read_group`, about 3 MB of them: several of the chunks
/// inputs are renamed in. One record is longer than a chunk.
fn clash_records(input: usize, read_group: &str) -> Vec<RawRecord> {
    (0..8_000_usize)
        .map(|i| {
            let length = if i == 5_000 { 1_000_000 } else { 100 + i % 150 };
            SamBuilder::new()
                .read_name(format!("read{:04}", (i * 37 + input) % 8_000).as_bytes())
                .sequence(&vec![b"ACGT"[i % 4]; length])
                .qualities(&vec![30; length])
                .ref_id(0)
                // Few positions, so many ties: their order must not vary.
                .pos(i32::try_from(i * 31 % 400).unwrap())
                .mapq(60)
                .cigar_ops(&[u32::try_from(length).unwrap() << 4])
                .add_string_tag(SamTag::RG, read_group.as_bytes())
                .add_string_tag(SamTag::RX, b"ACGT")
                .build()
        })
        .collect()
}

/// Sorting inputs whose read groups clash gives, record for record, what
/// sorting the same inputs with the final IDs already in place gives, at any
/// thread count, spilling or not. The library order of the renamed read groups
/// is the reverse of their ID order, so keys must come from the final IDs.
#[rstest]
fn renaming_on_the_pool_equals_sorting_renamed_inputs(
    #[values("coordinate", "queryname::lexicographic", "template-coordinate")] order: &str,
    #[values("1M", "64M")] memory: &str,
) {
    let dir = TempDir::new().unwrap();
    let libraries = ["zeta", "alpha", "mid"];
    let write = |name: &str, input: usize, id: &str| {
        let path = dir.path().join(name);
        let library = libraries[input];
        let header: sam::Header =
            format!("{HEADER}@RG\tID:{id}\tSM:s\tLB:{library}\n").parse().unwrap();
        write_cut_bam(&path, &header, &framed(&clash_records(input, id)), &[]);
        path
    };
    let clashing = [write("a.bam", 0, "rg"), write("b.bam", 1, "rg"), write("c.bam", 2, "other")];
    let renamed = [clashing[0].clone(), write("b1.bam", 1, "rg.1"), clashing[2].clone()];
    let sorted = |inputs: &[PathBuf; 3], threads: &str| {
        let output = dir.path().join("out.bam");
        let paths: Vec<&Path> = inputs.iter().map(PathBuf::as_path).collect();
        let mut args = sort_args(&paths, &output, order);
        for (flag, value) in [("--threads", threads), ("--max-memory", memory)] {
            let at = args.iter().position(|arg| arg == flag).unwrap() + 1;
            args[at] = value.into();
        }
        args.extend(["--memory-per-thread".into(), "false".into()]);
        let run = run_cli(&args, Stdio::null());
        assert!(run.success, "{}", run.stderr);
        let spilled = crate::helpers::chain_spec::logged_count(&run.stderr, "Spill runs:");
        assert_eq!(spilled.is_some_and(|runs| runs > 0), memory == "1M", "{}", run.stderr);
        (read_bam_output(&output).1, run.stderr)
    };
    let (expected, _) = sorted(&renamed, "4");
    assert_eq!(expected.len(), 24_000);
    for threads in ["1", "4", "8"] {
        let (records, stderr) = sorted(&clashing, threads);
        assert!(stderr.contains("@RG rg renamed to rg.1"), "{stderr}");
        assert!(records == expected, "records differ at {threads} threads");
    }
}

/// The header of input `input`. Under `clash` each gives `@RG rg` another sample,
/// so the second input is renamed; otherwise nothing is.
fn clash_header(input: usize, clash: bool) -> sam::Header {
    let sample = if clash { input } else { 0 };
    format!("{HEADER}@RG\tID:rg\tSM:s{sample}\n").parse().unwrap()
}

/// Undeclared read groups of a renamed input are kept, and reported by name, once
/// and then in total, also when the input's end comes apart from its last blocks.
#[rstest]
fn renaming_reports_undeclared_read_groups(#[values(2, 16)] blocks: usize) {
    let dir = TempDir::new().unwrap();
    let paths = [dir.path().join("a.bam"), dir.path().join("b.bam")];
    let record = |name: &str, rg: &str| {
        SamBuilder::new()
            .read_name(name.as_bytes())
            .add_string_tag(SamTag::RG, rg.as_bytes())
            .build()
    };
    let body =
        framed(&[record("b1", "rg"), record("b2", "x"), record("b3", "x"), record("b4", "rg")]);
    write_cut_bam(&paths[0], &clash_header(0, true), &framed(&[record("a1", "rg")]), &[]);
    write_cut_bam(&paths[1], &clash_header(1, true), &body, &block_edges(&body, blocks));
    let output = dir.path().join("out.bam");
    let run = run_cli(&sort_args(&[&paths[0], &paths[1]], &output, "coordinate"), Stdio::null());
    assert!(run.success, "{}", run.stderr);
    for message in [
        "undeclared RG tag x left unchanged",
        "2 read(s) had an undeclared RG tag; values were left unchanged",
    ] {
        let message = format!("input 2 ({}): {message}", paths[1].display());
        assert_eq!(run.stderr.matches(&message).count(), 1, "{message}\n{}", run.stderr);
    }
    let expected = [("a1", "rg"), ("b1", "rg.1"), ("b2", "x"), ("b3", "x"), ("b4", "rg.1")]
        .map(|(name, rg)| to_record_buf(&record(name, rg)));
    let (_, mut records) = read_bam_output(&output);
    records.sort_by_key(|record| record.name().map(ToOwned::to_owned));
    assert_eq!(records, expected);
}

/// A block whose footer claims more bytes than a BGZF block can hold is an error
/// naming its input, whichever route the input takes to the sort.
#[rstest]
#[case::nothing_renamed(false, 0)]
#[case::beside_a_renamed_input(true, 0)]
#[case::in_the_renamed_input(true, 1)]
fn an_impossible_block_size_names_its_input(#[case] clash: bool, #[case] bad: usize) {
    let dir = TempDir::new().unwrap();
    let paths = [dir.path().join("a.bam"), dir.path().join("b.bam")];
    for (i, path) in paths.iter().enumerate() {
        write_cut_bam(path, &clash_header(i, clash), &framed(&[raw_mapped("r", 10)]), &[]);
    }
    let mut bytes = fs::read(&paths[bad]).unwrap();
    // The last four bytes of the last block before the EOF marker.
    let end = bytes.len() - fgumi_bgzf::BGZF_EOF.len();
    bytes[end - 4..end].copy_from_slice(&0x7fff_ffff_u32.to_le_bytes());
    fs::write(&paths[bad], bytes).unwrap();
    let output = dir.path().join("out.bam");
    let run = run_cli(&sort_args(&[&paths[0], &paths[1]], &output, "coordinate"), Stdio::null());
    assert!(!run.success, "{}", run.stderr);
    let named = format!(
        "input {} ({}): BGZF block claims an uncompressed size of 2147483647 bytes",
        bad + 1,
        paths[bad].display()
    );
    assert!(run.stderr.contains(&named), "{named}\n{}", run.stderr);
    assert!(!output.exists());
}

/// The same impossible size is an error, not a panic, when one BAM is sorted,
/// however it is read. The step that reads the block reports it, before the sort
/// reserves memory for it.
#[rstest]
#[case::file(false, &[], "FrameBgzfBlocks")]
#[case::one_read_stream(false, &["--read-streams", "1"], "ReadBgzfBlocks")]
#[case::stdin(true, &[], "ReadBgzfBlocks")]
fn an_impossible_block_size_in_one_input_is_an_error(
    #[case] from_stdin: bool,
    #[case] extra: &[&str],
    #[case] step: &str,
    #[values(65_537, u32::MAX)] claimed: u32,
) {
    let dir = TempDir::new().unwrap();
    let input = dir.path().join("in.bam");
    write_cut_bam(&input, &clash_header(0, false), &framed(&[raw_mapped("r", 10)]), &[]);
    let mut bytes = fs::read(&input).unwrap();
    let end = bytes.len() - fgumi_bgzf::BGZF_EOF.len();
    bytes[end - 4..end].copy_from_slice(&claimed.to_le_bytes());
    fs::write(&input, bytes).unwrap();
    let output = dir.path().join("out.bam");
    let path = if from_stdin { Path::new("/dev/stdin") } else { &input };
    let stdin = if from_stdin { fs::File::open(&input).unwrap().into() } else { Stdio::null() };
    let mut args = sort_args(&[path], &output, "coordinate");
    args.extend(extra.iter().map(OsString::from));
    let run = run_cli(&args, stdin);
    assert!(!run.success, "{}", run.stderr);
    let message = format!(
        "step \"{step}\" failed: BGZF block claims an uncompressed size of {claimed} bytes"
    );
    assert!(run.stderr.contains(&message), "{message}\n{}", run.stderr);
    assert!(!run.stderr.contains("panicked"), "{}", run.stderr);
    assert!(!output.exists());
}

/// Renaming refuses no record the sort would take: one longer than a run's
/// budget and than the sort carries between runs, but not than both together.
#[rstest]
fn a_record_longer_than_a_run_sorts(#[values(false, true)] clash: bool) {
    let dir = TempDir::new().unwrap();
    let paths = [dir.path().join("a.bam"), dir.path().join("b.bam")];
    let build = |i: i32, read_group: &str| {
        let length = if i == 3_000 { 6_000_000 } else { 600 };
        SamBuilder::new()
            .read_name(format!("r{i}").as_bytes())
            .sequence(&vec![b'A'; length])
            .qualities(&vec![30; length])
            .ref_id(0)
            .pos(i % 400)
            .cigar_ops(&[u32::try_from(length).unwrap() << 4])
            .add_string_tag(SamTag::RG, read_group.as_bytes())
            .build()
    };
    let records: Vec<_> = (0..15_001).map(|i| build(i, "rg")).collect();
    write_cut_bam(&paths[0], &clash_header(0, clash), &framed(&records[..1]), &[]);
    write_cut_bam(&paths[1], &clash_header(1, clash), &framed(&records), &[]);
    let output = dir.path().join("out.bam");
    let mut args = sort_args(&[&paths[0], &paths[1]], &output, "coordinate");
    let at = args.iter().position(|arg| arg == "--max-memory").unwrap() + 1;
    args[at] = "8M".into();
    args.extend(["--memory-per-thread".into(), "false".into()]);
    let run = run_cli(&args, Stdio::null());
    assert!(run.success, "{}", run.stderr);
    assert_eq!(run.stderr.contains("renamed to rg.1"), clash, "{}", run.stderr);
    // Every record, whole; records at one position stay in input order.
    let read_group = if clash { "rg.1" } else { "rg" };
    let mut expected: Vec<_> = std::iter::once(&records[0])
        .chain(&(0..15_001).map(|i| build(i, read_group)).collect::<Vec<_>>())
        .map(to_record_buf)
        .collect();
    expected.sort_by_key(sam::alignment::RecordBuf::alignment_start);
    assert!(read_bam_output(&output).1 == expected, "the sorted records differ");
}

/// A length no sort of this budget could hold is refused from its prefix.
#[test]
fn renaming_refuses_a_record_the_sort_cannot_hold() {
    let dir = TempDir::new().unwrap();
    let paths = [dir.path().join("a.bam"), dir.path().join("b.bam")];
    write_cut_bam(&paths[0], &clash_header(0, true), &framed(&[raw_mapped("r", 10)]), &[]);
    let body = [&2_000_000_000_u32.to_le_bytes()[..], &[0; 100]].concat();
    write_cut_bam(&paths[1], &clash_header(1, true), &body, &[]);
    let output = dir.path().join("out.bam");
    let run = run_cli(&sort_args(&[&paths[0], &paths[1]], &output, "coordinate"), Stdio::null());
    assert!(!run.success, "{}", run.stderr);
    let named =
        format!("input 2 ({}): a record of 2000000000 bytes is longer than", paths[1].display());
    assert!(
        run.stderr.contains(&named)
            && run.stderr.contains("raise --max-memory (--sort::max-memory in runall)"),
        "{}",
        run.stderr
    );
}

/// A damaged CRAM fails and is named. With no reference configured, a slice that
/// cannot be decoded also says how to give one.
#[cfg(feature = "cram")]
#[rstest]
#[case::truncated(true, "ends without its EOF container")]
#[case::corrupt_slice(false, "no reference configured")]
fn rejects_a_damaged_cram_input(#[case] truncate: bool, #[case] problem: &str) {
    let dir = TempDir::new().unwrap();
    let bam = dir.path().join("a.bam");
    let body = framed(&clash_records(1, "rg"));
    write_cut_bam(&bam, &clash_header(1, false), &body, &[]);
    let cram = write_as(&bam, "cram");
    let mut bytes = fs::read(&cram).unwrap();
    let length = bytes.len();
    if truncate {
        // The EOF container of CRAM 3.
        bytes.truncate(length - 38);
    } else {
        bytes[length / 2] ^= 0xff;
    }
    fs::write(&cram, bytes).unwrap();
    let output = dir.path().join("out.bam");
    let args = sort_args(&[&bam, &cram], &output, "coordinate");
    let run = run_cli(&args, Stdio::null());
    let stderr = run.stderr;
    assert!(!run.success, "{stderr}");
    let named = format!("input 2 ({}): ", cram.display());
    assert!(stderr.contains(&named) && stderr.contains(problem), "{stderr}");
    assert!(!output.exists());
}

/// Rewrite the BAM at `bam` in `format`, beside it.
fn write_as(bam: &Path, format: &str) -> PathBuf {
    use std::io::{Read as _, Write as _};
    let path = bam.with_extension(format);
    #[cfg(feature = "cram")]
    if format == "cram" {
        let (header, records) = read_bam_output(bam);
        let text = String::from_utf8(fgumi_bam_io::sam_header_text(&header).unwrap()).unwrap();
        let records: Vec<_> = records
            .iter()
            .map(|record| fgumi_raw_bam::encode_record_buf_to_raw(record, &header).unwrap())
            .collect();
        crate::helpers::cram::write_cram(&path, &text, &records);
        return path;
    }
    let mut bytes = Vec::new();
    if format.starts_with("sam") {
        crate::helpers::transcode_bam_to_sam(bam, &path);
        bytes = fs::read(&path).unwrap();
    } else {
        // BAM bytes without BGZF framing, as `gzip -dc` leaves them.
        flate2::read::MultiGzDecoder::new(fs::File::open(bam).unwrap())
            .read_to_end(&mut bytes)
            .unwrap();
    }
    if format.ends_with("gz") {
        let mut writer = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        writer.write_all(&bytes).unwrap();
        bytes = writer.finish().unwrap();
    }
    fs::write(&path, bytes).unwrap();
    path
}

/// Inputs that are not BGZF give, record for record, the output of the same
/// records in BGZF BAMs, renamed or not, at any thread count, spilling or not,
/// and whether they are files or a stream.
#[rstest]
fn converting_on_the_pool_equals_sorting_bams(
    #[values("sam", "sam.gz", "unframed.gz")] format: &str,
    #[values(false, true)] clash: bool,
    #[values("1M", "64M")] memory: &str,
) {
    assert_converting_equals_sorting_bams(format, clash, memory);
}

/// As [`converting_on_the_pool_equals_sorting_bams`], for CRAM.
#[cfg(feature = "cram")]
#[rstest]
fn decoding_cram_on_the_pool_equals_sorting_bams(
    #[values(false, true)] clash: bool,
    #[values("1M", "64M")] memory: &str,
) {
    assert_converting_equals_sorting_bams("cram", clash, memory);
}

/// Several slices of one CRAM decoded at a time, and a second CRAM after it, give
/// what sorting the same records from BAMs gives, ties in input order included.
#[cfg(feature = "cram")]
#[test]
fn decoding_several_cram_slices_at_once_equals_sorting_bams() {
    const RECORDS: usize = 45_000;
    let dir = TempDir::new().unwrap();
    let text = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000000\n";
    let [bams, crams] = ["bam", "cram"]
        .map(|format| [0, 1].map(|input| dir.path().join(format!("in{input}.{format}"))));
    for input in 0..2 {
        let records: Vec<_> = (0..RECORDS)
            .map(|i| {
                SamBuilder::new()
                    .read_name(format!("read{input}-{i}").as_bytes())
                    .sequence(&[b"ACGT"[i % 4]; 40])
                    .qualities(&[30; 40])
                    .ref_id(0)
                    // Few positions, so many ties, which must stay in input order.
                    .pos(i32::try_from(i * 31 % 400).unwrap())
                    .mapq(60)
                    .cigar_ops(&[40 << 4])
                    .build()
            })
            .collect();
        write_cut_bam(&bams[input], &text.parse().unwrap(), &framed(&records), &[]);
        // Slices hold 10,000 records.
        crate::helpers::cram::write_cram(&crams[input], text, &records);
    }
    let sorted = |inputs: &[PathBuf; 2], threads: &str| {
        let output = dir.path().join("out.bam");
        let inputs: Vec<_> = inputs.iter().map(PathBuf::as_path).collect();
        let mut args = sort_args(&inputs, &output, "coordinate");
        // An eighth of the memory holds several slices.
        for (flag, value) in [("--threads", threads), ("--max-memory", "2G")] {
            let at = args.iter().position(|arg| arg == flag).unwrap() + 1;
            args[at] = value.into();
        }
        args.extend(["--memory-per-thread".into(), "false".into()]);
        let run = run_cli(&args, Stdio::null());
        assert!(run.success, "{}", run.stderr);
        let records = read_bam_output(&output).1.into_iter();
        records.map(|r| normalize_cram_record(r, true)).collect::<Vec<_>>()
    };
    let expected = sorted(&bams, "4");
    assert_eq!(expected.len(), 2 * RECORDS);
    for threads in ["1", "8"] {
        assert!(sorted(&crams, threads) == expected, "records differ at {threads} threads");
    }
}

fn assert_converting_equals_sorting_bams(format: &str, clash: bool, memory: &str) {
    let dir = TempDir::new().unwrap();
    let bams = [0, 1].map(|i| {
        let path = dir.path().join(format!("in{i}.bam"));
        write_cut_bam(&path, &clash_header(i, clash), &framed(&clash_records(i, "rg")), &[]);
        path
    });
    let converted = [0, 1].map(|i| write_as(&bams[i], format));
    let sorted = |inputs: [&Path; 2], threads: &str, stdin: Stdio| {
        let output = dir.path().join("out.bam");
        let mut args = sort_args(&inputs, &output, "template-coordinate");
        for (flag, value) in [("--threads", threads), ("--max-memory", memory)] {
            let at = args.iter().position(|arg| arg == flag).unwrap() + 1;
            args[at] = value.into();
        }
        args.extend(["--memory-per-thread".into(), "false".into()]);
        let run = run_cli(&args, stdin);
        assert!(run.success, "{}", run.stderr);
        assert_eq!(run.stderr.contains("renamed to rg.1"), clash, "{}", run.stderr);
        let spilled = crate::helpers::chain_spec::logged_count(&run.stderr, "Spill runs:");
        assert_eq!(spilled.is_some_and(|runs| runs > 0), memory == "1M", "{}", run.stderr);
        let records = read_bam_output(&output).1;
        if format == "cram" {
            records.into_iter().map(|r| normalize_cram_record(r, true)).collect()
        } else {
            records
        }
    };
    let expected = sorted([&bams[0], &bams[1]], "4", Stdio::null());
    assert_eq!(expected.len(), 16_000);
    for (inputs, threads) in [
        ([&converted[0], &converted[1]], "1"),
        ([&converted[0], &converted[1]], "8"),
        ([&bams[0], &converted[1]], "4"),
        ([&converted[0], &bams[1]], "4"),
    ] {
        let records = sorted(inputs.map(PathBuf::as_path), threads, Stdio::null());
        assert!(records == expected, "records of {inputs:?} differ at {threads} threads");
    }
    let cat = Command::new("cat").arg(&converted[1]).stdout(Stdio::piped()).spawn().unwrap();
    let mut cat = Producer(cat);
    let pipe = cat.0.stdout.take().unwrap().into();
    let records = sorted([&converted[0], Path::new("-")], "4", pipe);
    assert!(cat.0.wait().unwrap().success());
    assert!(records == expected, "records of a piped input differ");
}

/// An unframed BAM that ends inside a record fails, naming it.
#[test]
fn rejects_an_unframed_input_ending_mid_record() {
    let dir = TempDir::new().unwrap();
    let paths = [dir.path().join("a.bam"), dir.path().join("b.bam")];
    let next = framed(&[raw_mapped("next", 30)]);
    write_cut_bam(&paths[0], &clash_header(0, false), &next, &[]);
    let (body, _) = cut_body(&["b1", "b2"], Cut::Core, &next);
    write_cut_bam(&paths[1], &clash_header(1, false), &body, &[]);
    let bad = write_as(&paths[1], "unframed.gz");
    let output = dir.path().join("out.bam");
    let run = run_cli(&sort_args(&[&paths[0], &bad], &output, "coordinate"), Stdio::null());
    assert!(!run.success, "{}", run.stderr);
    let named = format!("input 2 ({}): truncated BAM", bad.display());
    assert!(run.stderr.contains(&named), "{named}\n{}", run.stderr);
    assert!(!output.exists());
}

/// A gzip input cut short, or whose checksum is wrong, fails and is named: it
/// must not pass for one that ended there. The input is small, so its records
/// arrive together with the error.
#[rstest]
fn rejects_a_damaged_gzip_input(
    #[values("sam.gz", "unframed.gz")] format: &str,
    #[values(false, true)] truncate: bool,
) {
    let dir = TempDir::new().unwrap();
    let paths = [dir.path().join("a.bam"), dir.path().join("b.bam")];
    for (path, name) in paths.iter().zip(["a", "b"]) {
        write_alignment(path, HEADER, &[mapped(name, 1, "")], false);
    }
    let bad = write_as(&paths[1], format);
    let mut bytes = fs::read(&bad).unwrap();
    let trailer = bytes.len() - 8;
    if truncate {
        bytes.truncate(trailer);
    } else {
        bytes[trailer] ^= 1;
    }
    fs::write(&bad, bytes).unwrap();
    let output = dir.path().join("out.bam");
    let run = run_cli(&sort_args(&[&paths[0], &bad], &output, "coordinate"), Stdio::null());
    assert!(!run.success, "{}", run.stderr);
    let named = format!("input 2 ({}): ", bad.display());
    assert!(run.stderr.contains(&named), "{named}\n{}", run.stderr);
    assert!(!output.exists());
}

/// Each input's end-of-file marker is checked and dropped before the sort
/// reads its blocks, so the blocks the sort sees never end with one. Complete
/// inputs of any format must not be reported as missing it.
#[rstest]
#[case::two_bams(false, false)]
#[case::sam_then_bam(true, false)]
#[case::bam_then_sam(false, true)]
fn complete_inputs_are_not_reported_as_missing_an_eof_marker(
    #[case] a_sam: bool,
    #[case] b_sam: bool,
) {
    let dir = TempDir::new().unwrap();
    let a = dir.path().join(if a_sam { "a.sam" } else { "a.bam" });
    let b = dir.path().join(if b_sam { "b.sam" } else { "b.bam" });
    let a_records = [mapped("a1", 30, ""), mapped("a2", 10, "")];
    let b_records = [mapped("b1", 20, "")];
    write_alignment(&a, HEADER, &a_records, a_sam);
    write_alignment(&b, HEADER, &b_records, b_sam);
    let output = dir.path().join("out.bam");

    let run = run_cli(&sort_args(&[&a, &b], &output, "coordinate"), Stdio::null());

    assert!(run.success, "{}", run.stderr);
    crate::helpers::assert_missing_eof_marker_warning(&run.stderr, None, "complete inputs");
    assert_eq!(names(&output), ["a2", "b1", "a1"]);
}

/// An input without its end-of-file marker fails the sort, named by position
/// and path. That error is the report: no warning is printed ahead of it, and
/// no output is published.
#[rstest]
#[case::first_input(0)]
#[case::second_input(1)]
fn an_input_without_an_eof_marker_fails_naming_it(#[case] cut: usize) {
    let dir = TempDir::new().unwrap();
    let paths = [dir.path().join("a.bam"), dir.path().join("b.bam")];
    write_alignment(&paths[0], HEADER, &[mapped("a1", 30, "")], false);
    write_alignment(&paths[1], HEADER, &[mapped("b1", 20, "")], false);
    let whole = dir.path().join("whole.bam");
    fs::rename(&paths[cut], &whole).unwrap();
    crate::helpers::write_without_bgzf_eof(&whole, &paths[cut]);
    let output = dir.path().join("out.bam");

    let run = run_cli(&sort_args(&[&paths[0], &paths[1]], &output, "coordinate"), Stdio::null());

    assert!(!run.success, "an input without its marker must fail the sort:\n{}", run.stderr);
    let expected = format!("input {} ({}): missing BGZF EOF marker", cut + 1, paths[cut].display());
    assert!(run.stderr.contains(&expected), "expected `{expected}` in:\n{}", run.stderr);
    crate::helpers::assert_missing_eof_marker_warning(&run.stderr, None, "the error stands alone");
    assert!(!output.exists(), "no output is published");
}

//! A BAM that does not end with the BGZF end-of-file marker is warned about
//! once, naming it; a BAM that ends with the marker is not.
//!
//! Which commands warn at all is the `missing_eof_marker` axis of
//! `test_input_source_matrix`, which runs each command one way and cuts only
//! its first input. These tests cover what that one invocation cannot reach:
//!
//! - `sort`'s positional and sequential reads, stdin from a file and from a
//!   pipe, and a named pipe;
//! - `merge`'s regular-file and stream inputs, and two cut inputs in one run;
//! - `zipper`'s unmapped input, on its serial and its pipeline route;
//! - `compare`'s second file;
//! - `runall` starting from the sort.
//!
//! Every fixture here is cut by removing the marker alone, so no record is
//! lost and the command still succeeds. A sort of several inputs fails on such
//! an input rather than warn; that is in `test_sort_multiple_inputs`.

use std::ffi::OsString;
use std::fs;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use fgumi_bgzf::BGZF_EOF;
use fgumi_sort::{QuerynameComparator, SortOrder};
use noodles::sam::alignment::RecordBuf;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::merge_fixtures::{read_raw, sort_for, sorted_inputs};
use crate::helpers::{
    assert_missing_eof_marker_warning, assert_missing_eof_marker_warnings, create_minimal_header,
    create_test_reference, create_umi_family, read_bam_output, write_bam, write_without_bgzf_eof,
};

/// Records in the BAM [`write_input`] writes: enough to fill several BGZF blocks.
const RECORDS: usize = 4_000;

/// Write an unsorted BAM of [`RECORDS`] records, which ends with the marker.
fn write_input(path: &Path) {
    let mut records = create_umi_family("ACGTACGT", RECORDS / 2, "fam_a", "ACGTACGTAC", 35);
    records.extend(create_umi_family("TTTTGGGG", RECORDS / 2, "fam_b", "ACGTACGTAC", 35));
    assert_eq!(records.len(), RECORDS);
    write_bam(path, &create_minimal_header("chr1", 10_000), &records);
}

/// `complete.bam` from [`write_input`] and `cut.bam`, the same file without
/// its marker, both in `dir`.
fn complete_and_cut(dir: &Path) -> (PathBuf, PathBuf) {
    let complete = dir.join("complete.bam");
    write_input(&complete);
    let cut = dir.join("cut.bam");
    write_without_bgzf_eof(&complete, &cut);
    (complete, cut)
}

/// The records of the BAM at `path`.
fn records(path: &Path) -> Vec<RecordBuf> {
    read_bam_output(path).1
}

/// The records of the BAM at `path` in lexicographic queryname order, worked
/// out here rather than by `fgumi sort`. The fixtures' read names are unique.
fn sorted_by_name(path: &Path) -> Vec<RecordBuf> {
    let mut records = records(path);
    records.sort_by(|a, b| a.name().cmp(&b.name()));
    records
}

/// How a command is handed an input.
#[derive(Clone, Copy, Debug)]
enum Route {
    /// As a path argument.
    Path,
    /// As stdin redirected from the file.
    StdinFromFile,
    /// As stdin fed through a pipe.
    StdinFromPipe,
    /// As the path of a named pipe that the file is written to.
    Fifo,
}

/// An input handed to a command by a [`Route`].
struct Routed {
    /// The argument that names the input.
    arg: OsString,
    /// What a warning about the input calls it.
    named: String,
    /// The file to redirect stdin from.
    stdin_file: Option<PathBuf>,
    /// The file to write to the command's stdin pipe.
    stdin_pipe: Option<PathBuf>,
    /// The named pipe to write the file to, and the file.
    fifo: Option<(PathBuf, PathBuf)>,
}

impl Routed {
    /// Hand `input` over by `route`; `stdin` is how stdin is spelled, and a
    /// named pipe is made in `dir`.
    fn new(route: Route, input: &Path, stdin: &str, dir: &Path) -> Self {
        let input = input.to_path_buf();
        let mut routed = Self {
            arg: stdin.into(),
            named: "stdin".to_string(),
            stdin_file: None,
            stdin_pipe: None,
            fifo: None,
        };
        match route {
            Route::Path => {
                routed.arg = input.clone().into();
                routed.named = input.display().to_string();
            }
            Route::StdinFromFile => routed.stdin_file = Some(input),
            Route::StdinFromPipe => routed.stdin_pipe = Some(input),
            Route::Fifo => {
                let fifo = dir.join("input.fifo");
                assert!(Command::new("mkfifo").arg(&fifo).status().unwrap().success());
                routed.arg = fifo.clone().into();
                routed.named = fifo.display().to_string();
                routed.fifo = Some((fifo, input));
            }
        }
        routed
    }
}

/// Run `fgumi` with `args`, feeding it `routed` if given, and return whether it
/// succeeded and its stderr.
fn run(args: &[OsString], routed: Option<&Routed>) -> (bool, String) {
    run_command(Command::new(env!("CARGO_BIN_EXE_fgumi")), args, routed)
}

/// [`run`] with `command`, `fgumi` set up by the caller.
fn run_command(mut command: Command, args: &[OsString], routed: Option<&Routed>) -> (bool, String) {
    command.args(args).stdout(Stdio::null()).stderr(Stdio::piped());
    command.stdin(Stdio::null());
    if let Some(file) = routed.and_then(|routed| routed.stdin_file.as_ref()) {
        command.stdin(fs::File::open(file).expect("open stdin source"));
    } else if routed.is_some_and(|routed| routed.stdin_pipe.is_some()) {
        command.stdin(Stdio::piped());
    }
    let mut child = command.spawn().expect("spawn fgumi");
    // Feed pipes from threads, so that a child that stops reading cannot block
    // the test.
    let stdin_feeder = child.stdin.take().map(|mut pipe| {
        let source = routed.and_then(|routed| routed.stdin_pipe.as_ref()).expect("a source");
        let bytes = fs::read(source).expect("read stdin source");
        std::thread::spawn(move || {
            let _ = pipe.write_all(&bytes);
        })
    });
    let fifo_feeder = routed.and_then(|routed| routed.fifo.clone()).map(|(fifo, source)| {
        std::thread::spawn(move || {
            let bytes = fs::read(source).expect("read FIFO source");
            // Blocks until the command opens the FIFO for reading.
            let mut writer = fs::OpenOptions::new().write(true).open(fifo).expect("open FIFO");
            let _ = writer.write_all(&bytes);
        })
    });
    let output = child.wait_with_output().expect("wait for fgumi");
    let success = output.status.success();
    if let Some(feeder) = stdin_feeder {
        feeder.join().expect("stdin feeder");
    }
    // A command that failed may never have opened the FIFO, and its writer
    // would then wait for ever; leave that thread to end with the test.
    if let Some(feeder) = fifo_feeder
        && success
    {
        feeder.join().expect("FIFO feeder");
    }
    (success, String::from_utf8_lossy(&output.stderr).into_owned())
}

fn os(args: &[&str]) -> Vec<OsString> {
    args.iter().map(OsString::from).collect()
}

/// `sort` reads a regular file positionally by default and sequentially with
/// `--read-streams 1`, and reads stdin and a named pipe as streams. Each must
/// warn about an input without its marker, name it, and still write every
/// record in order.
#[rstest]
#[case::positional_reads(&[], Route::Path)]
#[case::one_read_stream(&["--read-streams", "1"], Route::Path)]
#[case::stdin_from_a_file(&[], Route::StdinFromFile)]
#[case::stdin_from_a_pipe(&[], Route::StdinFromPipe)]
#[case::named_pipe(&[], Route::Fifo)]
fn sort_warns_about_an_input_without_the_eof_marker(
    #[case] extra: &[&str],
    #[case] route: Route,
    #[values(true, false)] marker: bool,
) {
    let dir = TempDir::new().unwrap();
    let (complete, cut) = complete_and_cut(dir.path());
    let input = if marker { &complete } else { &cut };
    let output = dir.path().join("sorted.bam");
    let routed = Routed::new(route, input, "-", dir.path());

    let mut args = os(&["sort", "--order", "queryname", "-o"]);
    args.push(output.clone().into());
    args.push("-i".into());
    args.push(routed.arg.clone());
    args.extend(os(extra));
    let (success, stderr) = run(&args, Some(&routed));

    assert!(success, "{stderr}");
    assert_missing_eof_marker_warning(&stderr, (!marker).then_some(routed.named.as_str()), "sort");
    assert!(records(&output) == sorted_by_name(&complete), "every record, in queryname order");
}

/// Where a BAM's blocks end and what follows them.
#[derive(Clone, Copy, Debug)]
enum Layout {
    /// A header, no records, and the marker.
    HeaderOnly,
    /// A marker after the first block as well as at the end, as a
    /// multithreaded writer leaves between segments.
    MarkerInTheMiddle,
    /// Two markers at the end.
    TwoTrailingMarkers,
    /// A marker after the first block and none at the end.
    MarkerOnlyInTheMiddle,
}

/// The bytes of the first BGZF block of `bgzf`.
fn first_block(bgzf: &[u8]) -> &[u8] {
    &bgzf[..fgumi_bgzf::block_size(bgzf).expect("a BGZF block header")]
}

/// Only the end of the input counts, on the positional and the sequential read
/// alike: markers elsewhere neither excuse a missing one nor raise a warning.
#[rstest]
#[case::header_only(Layout::HeaderOnly, false)]
#[case::marker_in_the_middle(Layout::MarkerInTheMiddle, false)]
#[case::two_trailing_markers(Layout::TwoTrailingMarkers, false)]
#[case::marker_only_in_the_middle(Layout::MarkerOnlyInTheMiddle, true)]
fn sort_looks_only_at_the_end_of_its_input(
    #[case] layout: Layout,
    #[case] warns: bool,
    #[values(&[], &["--read-streams", "1"])] extra: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let complete = dir.path().join("complete.bam");
    let input = dir.path().join("input.bam");
    if matches!(layout, Layout::HeaderOnly) {
        write_bam(&complete, &create_minimal_header("chr1", 10_000), &[]);
    } else {
        write_input(&complete);
    }
    let bytes = fs::read(&complete).unwrap();
    let body = bytes.strip_suffix(&BGZF_EOF).expect("the fixture ends with the marker");
    let head = first_block(body);
    assert!(
        matches!(layout, Layout::HeaderOnly) || head.len() < body.len(),
        "the fixture needs a block after its first to put a marker between"
    );
    let laid_out = match layout {
        Layout::HeaderOnly => bytes.clone(),
        Layout::MarkerInTheMiddle => [head, &BGZF_EOF, &bytes[head.len()..]].concat(),
        Layout::TwoTrailingMarkers => [&bytes[..], &BGZF_EOF].concat(),
        Layout::MarkerOnlyInTheMiddle => [head, &BGZF_EOF, &body[head.len()..]].concat(),
    };
    fs::write(&input, laid_out).unwrap();
    let output = dir.path().join("sorted.bam");

    let mut args = os(&["sort", "--order", "queryname", "-o"]);
    args.push(output.clone().into());
    args.push("-i".into());
    args.push(input.clone().into());
    args.extend(os(extra));
    let (success, stderr) = run(&args, None);

    assert!(success, "{stderr}");
    let named = input.display().to_string();
    assert_missing_eof_marker_warning(&stderr, warns.then_some(named.as_str()), "sort");
    assert!(records(&output) == sorted_by_name(&complete), "every record, in queryname order");
}

/// `merge` reads a regular file positionally and anything else as a stream.
/// Either way it warns about each input without its marker, naming it, and
/// about no other: two cut inputs get a warning each. The merged records are
/// those of the complete inputs.
#[rstest]
#[case::neither_cut(&[])]
#[case::first_cut(&[0])]
#[case::second_cut(&[1])]
#[case::both_cut(&[0, 1])]
fn merge_warns_about_each_input_without_the_eof_marker(
    #[case] cut: &[usize],
    #[values(Route::Path, Route::StdinFromPipe)] second_route: Route,
) {
    let dir = TempDir::new().unwrap();
    let order = SortOrder::Queryname(QuerynameComparator::Lexicographic);
    let (complete, header, concat) = sorted_inputs(dir.path(), order, 200, 2, 7);
    let inputs: Vec<PathBuf> = (0..2)
        .map(|i| {
            if cut.contains(&i) {
                let path = dir.path().join(format!("cut{i}.bam"));
                write_without_bgzf_eof(&complete[i], &path);
                path
            } else {
                complete[i].clone()
            }
        })
        .collect();
    let output = dir.path().join("merged.bam");
    let first = inputs[0].display().to_string();
    let second = Routed::new(second_route, &inputs[1], "/dev/stdin", dir.path());
    let named = [first.as_str(), second.named.as_str()];
    let expected: Vec<&str> = cut.iter().map(|&i| named[i]).collect();

    let mut args = os(&["merge", "--order", "queryname", "-o"]);
    args.push(output.clone().into());
    args.push(inputs[0].clone().into());
    args.push(second.arg.clone());
    let (success, stderr) = run(&args, Some(&second));

    assert!(success, "{stderr}");
    assert_missing_eof_marker_warnings(&stderr, &expected, "merge");
    assert!(read_raw(&output).1 == sort_for(order, &header, &concat), "the merged records");
}

/// `zipper` opens its unmapped and its mapped BAM separately, and differently
/// on its serial route and on the pipeline it uses from four threads up. Each
/// input without its marker is warned about on both, and the output is that of
/// the complete inputs.
#[rstest]
#[case::neither_cut(false, false)]
#[case::unmapped_cut(true, false)]
#[case::mapped_cut(false, true)]
#[case::both_cut(true, true)]
fn zipper_warns_about_each_input_without_the_eof_marker(
    #[case] cut_unmapped: bool,
    #[case] cut_mapped: bool,
    #[values(None, Some("4"))] threads: Option<&str>,
) {
    let dir = TempDir::new().unwrap();
    let reference = create_test_reference(dir.path());
    // `write_input`'s reads serve as both sides: each has a name, and the
    // unmapped side gives its tags to the mapped read of that name.
    let (complete, cut_file) = complete_and_cut(dir.path());
    let other_cut = dir.path().join("cut_mapped.bam");
    fs::copy(&cut_file, &other_cut).unwrap();
    let zip = |unmapped: &Path, mapped: &Path, output: &Path| {
        let mut args = os(&["zipper", "-u"]);
        args.push(unmapped.into());
        args.push("-i".into());
        args.push(mapped.into());
        args.push("-r".into());
        args.push(reference.clone().into());
        args.push("-o".into());
        args.push(output.into());
        if let Some(threads) = threads {
            args.extend(os(&["--threads", threads]));
        }
        let (success, stderr) = run(&args, None);
        assert!(success, "{stderr}");
        stderr
    };
    let reference_output = dir.path().join("from_complete.bam");
    let output = dir.path().join("zipped.bam");
    let unmapped = if cut_unmapped { &cut_file } else { &complete };
    let mapped = if cut_mapped { &other_cut } else { &complete };

    let stderr_complete = zip(&complete, &complete, &reference_output);
    let stderr = zip(unmapped, mapped, &output);

    assert_missing_eof_marker_warnings(&stderr_complete, &[], "zipper, complete inputs");
    let (unmapped_name, mapped_name) =
        (unmapped.display().to_string(), mapped.display().to_string());
    let mut expected = Vec::new();
    if cut_unmapped {
        expected.push(unmapped_name.as_str());
    }
    if cut_mapped {
        expected.push(mapped_name.as_str());
    }
    assert_missing_eof_marker_warnings(&stderr, &expected, "zipper");
    let zipped = records(&output);
    assert_eq!(zipped.len(), RECORDS);
    assert!(zipped == records(&reference_output), "the records of the complete inputs");
}

/// A file called `stdin` and stdin are two inputs of `zipper`, though warnings give them
/// one name, so each is warned about. The output is that of the complete inputs.
#[test]
fn zipper_warns_about_stdin_and_a_file_called_stdin() {
    let dir = TempDir::new().unwrap();
    let reference = create_test_reference(dir.path());
    let (complete, cut) = complete_and_cut(dir.path());
    fs::copy(&cut, dir.path().join("stdin")).unwrap();
    let zip = |unmapped: &Path, mapped: &Routed, output: &Path| {
        let mut args = os(&["zipper", "-u"]);
        args.push(unmapped.into());
        args.push("-i".into());
        args.push(mapped.arg.clone());
        args.push("-r".into());
        args.push(reference.clone().into());
        args.push("-o".into());
        args.push(output.into());
        let mut command = Command::new(env!("CARGO_BIN_EXE_fgumi"));
        command.current_dir(dir.path());
        let (success, stderr) = run_command(command, &args, Some(mapped));
        assert!(success, "{stderr}");
        stderr
    };
    let from_complete = dir.path().join("from_complete.bam");
    let output = dir.path().join("zipped.bam");

    let by_path = Routed::new(Route::Path, &complete, "-", dir.path());
    let stderr_complete = zip(&complete, &by_path, &from_complete);
    let piped = Routed::new(Route::StdinFromPipe, &cut, "-", dir.path());
    let stderr = zip(Path::new("stdin"), &piped, &output);

    assert_missing_eof_marker_warnings(&stderr_complete, &[], "zipper, complete inputs");
    assert_missing_eof_marker_warnings(&stderr, &["stdin", "stdin"], "zipper");
    let zipped = records(&output);
    assert_eq!(zipped.len(), RECORDS);
    assert!(zipped == records(&from_complete), "the records of the complete inputs, in order");
}

/// `compare bams` opens each of its two files itself, and reads each twice. A
/// file without its marker is warned about once, whichever side it is on.
#[cfg(feature = "compare")]
#[rstest]
#[case::neither_cut(false, false)]
#[case::first_cut(true, false)]
#[case::second_cut(false, true)]
#[case::both_cut(true, true)]
fn compare_warns_about_each_file_without_the_eof_marker(
    #[case] cut_first: bool,
    #[case] cut_second: bool,
) {
    let dir = TempDir::new().unwrap();
    let (complete, cut_file) = complete_and_cut(dir.path());
    let other_cut = dir.path().join("cut_second.bam");
    fs::copy(&cut_file, &other_cut).unwrap();
    let first = if cut_first { &cut_file } else { &complete };
    let second = if cut_second { &other_cut } else { &complete };

    let mut args = os(&["compare", "bams"]);
    args.push(first.into());
    args.push(second.into());
    let (success, stderr) = run(&args, None);

    // Only the marker differs, so the files compare equal.
    assert!(success, "{stderr}");
    let (first_name, second_name) = (first.display().to_string(), second.display().to_string());
    let mut expected = Vec::new();
    if cut_first {
        expected.push(first_name.as_str());
    }
    if cut_second {
        expected.push(second_name.as_str());
    }
    assert_missing_eof_marker_warnings(&stderr, &expected, "compare");
}

/// `runall` opens its input as the stage it starts from does, so it warns too,
/// and writes what it writes for the complete input.
#[test]
fn runall_warns_about_an_input_without_the_eof_marker() {
    let dir = TempDir::new().unwrap();
    let (complete, cut) = complete_and_cut(dir.path());
    let group = |input: &Path, output: &Path| {
        let mut args = os(&["runall", "--start-from", "sort", "--stop-after", "group"]);
        args.extend(os(&["--group::strategy", "adjacency", "-o"]));
        args.push(output.into());
        args.push("-i".into());
        args.push(input.into());
        let (success, stderr) = run(&args, None);
        assert!(success, "{stderr}");
        stderr
    };
    let (from_complete, from_cut) = (dir.path().join("complete.out"), dir.path().join("cut.out"));

    let stderr_complete = group(&complete, &from_complete);
    let stderr_cut = group(&cut, &from_cut);

    assert_missing_eof_marker_warning(&stderr_complete, None, "runall, complete input");
    let named = cut.display().to_string();
    assert_missing_eof_marker_warning(&stderr_cut, Some(named.as_str()), "runall");
    let grouped = records(&from_cut);
    assert!(grouped == records(&from_complete), "the records of the complete input");
    // Grouping adds a tag and reorders, so the input is matched by read name.
    let read_names = |records: &[RecordBuf]| {
        let mut sorted: Vec<_> =
            records.iter().map(|record| record.name().map(|name| name.to_vec())).collect();
        sorted.sort();
        sorted
    };
    assert_eq!(read_names(&grouped), read_names(&records(&complete)), "every read of the input");
}

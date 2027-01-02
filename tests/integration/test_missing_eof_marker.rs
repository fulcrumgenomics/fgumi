//! A BAM that does not end with the BGZF end-of-file marker fails the command
//! that reads it, with an error naming it; a BAM that ends with the marker does
//! not.
//!
//! Which commands fail at all is the `missing_eof_marker` axis of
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
//! lost: but for the check, the command would succeed. A failed run must leave
//! nothing that reads as a finished output. A sort of several inputs names the
//! input by its position as well; that is in `test_sort_multiple_inputs`.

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
    assert_missing_eof_marker_error, check_no_finished_output, create_minimal_header,
    create_test_reference, create_umi_family, read_bam_output, write_bam, write_without_bgzf_eof,
};

/// What a run that must not touch its destination finds there beforehand.
const EARLIER_OUTPUT: &[u8] = b"the output of an earlier run";

/// Assert that a failed run left nothing at `output` that reads as finished.
fn assert_no_finished_output(output: &Path, stderr: &str) {
    if let Err(finished) = check_no_finished_output(output) {
        panic!("a failed run left a finished output: {finished}:\n{stderr}");
    }
}

/// Records in the BAM [`write_input`] writes: enough to fill several BGZF blocks.
const RECORDS: usize = 4_000;

/// Records in each input of the `zipper` test: enough that the serial route is
/// writing its output long before it has read its inputs to their ends.
const ZIPPER_RECORDS: usize = 40_000;

/// Write an unsorted BAM of [`RECORDS`] records, which ends with the marker.
fn write_input(path: &Path) {
    write_input_of(path, RECORDS);
}

/// Write an unsorted BAM of `count` records, which ends with the marker.
fn write_input_of(path: &Path, count: usize) {
    let mut records = create_umi_family("ACGTACGT", count / 2, "fam_a", "ACGTACGTAC", 35);
    records.extend(create_umi_family("TTTTGGGG", count / 2, "fam_b", "ACGTACGTAC", 35));
    assert_eq!(records.len(), count);
    write_bam(path, &create_minimal_header("chr1", 10_000), &records);
}

/// `complete.bam` from [`write_input`] and `cut.bam`, the same file without
/// its marker, both in `dir`.
fn complete_and_cut(dir: &Path) -> (PathBuf, PathBuf) {
    complete_and_cut_of(dir, RECORDS)
}

/// [`complete_and_cut`] for a BAM of `count` records.
fn complete_and_cut_of(dir: &Path, count: usize) -> (PathBuf, PathBuf) {
    let complete = dir.join("complete.bam");
    write_input_of(&complete, count);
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
    /// What an error about the input calls it.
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
    let mut command = Command::new(env!("CARGO_BIN_EXE_fgumi"));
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
/// fail on an input without its marker, naming it, and leave its destination
/// as it was; the complete input sorts to every record in order.
///
/// A file read positionally is refused when it is opened, before the pipeline
/// that reads it is run; a stream cannot be, and fails where it ends.
#[rstest]
#[case::positional_reads(&[], Route::Path, true)]
#[case::one_read_stream(&["--read-streams", "1"], Route::Path, false)]
#[case::stdin_from_a_file(&[], Route::StdinFromFile, false)]
#[case::stdin_from_a_pipe(&[], Route::StdinFromPipe, false)]
#[case::named_pipe(&[], Route::Fifo, false)]
fn sort_fails_on_an_input_without_the_eof_marker(
    #[case] extra: &[&str],
    #[case] route: Route,
    #[case] refused_at_open: bool,
    #[values(true, false)] marker: bool,
) {
    let dir = TempDir::new().unwrap();
    let (complete, cut) = complete_and_cut(dir.path());
    let input = if marker { &complete } else { &cut };
    let output = dir.path().join("sorted.bam");
    fs::write(&output, EARLIER_OUTPUT).unwrap();
    let routed = Routed::new(route, input, "-", dir.path());

    let mut args = os(&["sort", "--order", "queryname", "-o"]);
    args.push(output.clone().into());
    args.push("-i".into());
    args.push(routed.arg.clone());
    args.extend(os(extra));
    let (success, stderr) = run(&args, Some(&routed));

    assert_eq!(success, marker, "{stderr}");
    if marker {
        assert_missing_eof_marker_error(&stderr, &[], "sort");
        assert!(records(&output) == sorted_by_name(&complete), "every record, in queryname order");
    } else {
        assert_missing_eof_marker_error(&stderr, &[routed.named.as_str()], "sort");
        assert_eq!(fs::read(&output).unwrap(), EARLIER_OUTPUT, "the destination is untouched");
        assert_eq!(!stderr.contains("Run aborted"), refused_at_open, "{stderr}");
    }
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
/// alike: markers elsewhere neither excuse a missing one nor fail the sort.
#[rstest]
#[case::header_only(Layout::HeaderOnly, false)]
#[case::marker_in_the_middle(Layout::MarkerInTheMiddle, false)]
#[case::two_trailing_markers(Layout::TwoTrailingMarkers, false)]
#[case::marker_only_in_the_middle(Layout::MarkerOnlyInTheMiddle, true)]
fn sort_looks_only_at_the_end_of_its_input(
    #[case] layout: Layout,
    #[case] fails: bool,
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

    assert_eq!(success, !fails, "{stderr}");
    let named = input.display().to_string();
    assert_missing_eof_marker_error(&stderr, fails.then_some(named.as_str()).as_slice(), "sort");
    if fails {
        assert!(!output.exists(), "no output is published:\n{stderr}");
    } else {
        assert!(records(&output) == sorted_by_name(&complete), "every record, in queryname order");
    }
}

/// `merge` reads a regular file positionally and anything else as a stream.
/// Either way an input without its marker fails the merge, which names it and
/// no complete input, and leaves its destination as it was; with two cut
/// inputs it names whichever it finds first. Complete inputs merge to all their records.
#[rstest]
#[case::neither_cut(&[])]
#[case::first_cut(&[0])]
#[case::second_cut(&[1])]
#[case::both_cut(&[0, 1])]
fn merge_fails_on_an_input_without_the_eof_marker(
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
    fs::write(&output, EARLIER_OUTPUT).unwrap();
    let first = inputs[0].display().to_string();
    let second = Routed::new(second_route, &inputs[1], "/dev/stdin", dir.path());
    let named = [first.as_str(), second.named.as_str()];
    let expected: Vec<&str> = cut.iter().map(|&i| named[i]).collect();

    let mut args = os(&["merge", "--order", "queryname", "-o"]);
    args.push(output.clone().into());
    args.push(inputs[0].clone().into());
    args.push(second.arg.clone());
    let (success, stderr) = run(&args, Some(&second));

    assert_eq!(success, cut.is_empty(), "{stderr}");
    assert_missing_eof_marker_error(&stderr, &expected, "merge");
    if cut.is_empty() {
        assert!(read_raw(&output).1 == sort_for(order, &header, &concat), "the merged records");
    } else {
        assert_eq!(fs::read(&output).unwrap(), EARLIER_OUTPUT, "the destination is untouched");
    }
}

/// `zipper` opens its unmapped and its mapped BAM separately, and differently
/// on its serial route and on the pipeline it uses from four threads up. An
/// input without its marker fails both, named, and neither leaves an output
/// that reads as finished: the serial route once wrote the marker on its way
/// out of a failed run.
///
/// The inputs are large enough that the serial route has created its output
/// and written records to it before it reaches the end of an input. The test
/// requires that, since an output that was never created shows nothing about
/// how a failed run leaves one.
#[rstest]
#[case::neither_cut(false, false)]
#[case::unmapped_cut(true, false)]
#[case::mapped_cut(false, true)]
#[case::both_cut(true, true)]
fn zipper_fails_on_an_input_without_the_eof_marker(
    #[case] cut_unmapped: bool,
    #[case] cut_mapped: bool,
    #[values(None, Some("4"))] threads: Option<&str>,
) {
    let dir = TempDir::new().unwrap();
    let reference = create_test_reference(dir.path());
    // The same reads serve as both sides: each has a name, and the unmapped
    // side gives its tags to the mapped read of that name.
    let (complete, cut_file) = complete_and_cut_of(dir.path(), ZIPPER_RECORDS);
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
        run(&args, None)
    };
    let reference_output = dir.path().join("from_complete.bam");
    let output = dir.path().join("zipped.bam");
    let unmapped = if cut_unmapped { &cut_file } else { &complete };
    let mapped = if cut_mapped { &other_cut } else { &complete };

    let (complete_succeeded, stderr_complete) = zip(&complete, &complete, &reference_output);
    let (success, stderr) = zip(unmapped, mapped, &output);

    assert!(complete_succeeded, "{stderr_complete}");
    assert_missing_eof_marker_error(&stderr_complete, &[], "zipper, complete inputs");
    assert_eq!(records(&reference_output).len(), ZIPPER_RECORDS);
    let (unmapped_name, mapped_name) =
        (unmapped.display().to_string(), mapped.display().to_string());
    let mut expected = Vec::new();
    if cut_unmapped {
        expected.push(unmapped_name.as_str());
    }
    if cut_mapped {
        expected.push(mapped_name.as_str());
    }
    assert_eq!(success, expected.is_empty(), "{stderr}");
    assert_missing_eof_marker_error(&stderr, &expected, "zipper");
    if expected.is_empty() {
        assert!(records(&output) == records(&reference_output), "the same records again");
    } else {
        assert_no_finished_output(&output, &stderr);
        if threads.is_none() {
            let written = fs::metadata(&output).map_or(0, |metadata| metadata.len());
            assert!(written > 0, "the serial route had not started its output:\n{stderr}");
        }
    }
}

/// What a gzip member that stops short holds.
#[derive(Clone, Copy, Debug)]
enum Gzipped {
    /// The BGZF blocks of a BAM, ending three bytes into a block's header.
    BamBlocks,
    /// The bytes of a BAM without their BGZF framing, ending between records.
    UnframedBam,
    /// SAM text, ending between lines.
    Sam,
}

/// How `zipper` or `compare` is made to read the member.
#[derive(Clone, Copy, Debug)]
enum GzipReader {
    /// `zipper` with the member as its mapped input on stdin.
    ZipperStdin,
    /// `zipper --threads 2` with the member as its mapped input file.
    ZipperTwoThreads,
    /// `compare bams --threads 4` of the member with a copy of itself.
    #[cfg(feature = "compare")]
    CompareFourThreads,
}

/// `bytes` as one gzip member with its trailer cut off. A decoder yields every
/// byte of `bytes` and then reports that the member stops short.
fn gzip_that_stops_short(bytes: &[u8]) -> Vec<u8> {
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    encoder.write_all(bytes).unwrap();
    let member = encoder.finish().unwrap();
    member[..member.len() - 8].to_vec()
}

/// The offset in the BAM bytes `bam`, which have no BGZF framing, at which
/// the record after the first `records` records starts.
fn unframed_record_offset(bam: &[u8], records: usize) -> usize {
    let u32_at = |at: usize| u32::from_le_bytes(bam[at..at + 4].try_into().unwrap()) as usize;
    assert_eq!(&bam[..4], b"BAM\x01");
    let mut at = 8 + u32_at(4);
    let references = u32_at(at);
    at += 4;
    for _ in 0..references {
        at += 4 + u32_at(at) + 4;
    }
    for _ in 0..records {
        at += 4 + u32_at(at);
    }
    at
}

/// A gzip member that stops short is reported by the decoder as an error that
/// the noodles readers take for the end of their input. With the cut between
/// two records (or, for BGZF blocks, just inside a block's header) nothing else
/// is wrong with what was decoded, so these readers once exited zero with half
/// the records: `zipper` wrote the rest as unmapped, and `compare` found two
/// such files identical. Each must fail, naming the input.
#[rstest]
fn a_gzip_input_that_stops_short_fails(
    #[values(Gzipped::BamBlocks, Gzipped::UnframedBam, Gzipped::Sam)] gzipped: Gzipped,
    #[values(GzipReader::ZipperStdin, GzipReader::ZipperTwoThreads)] reader: GzipReader,
) {
    gzip_input_that_stops_short_fails(gzipped, reader);
}

/// [`a_gzip_input_that_stops_short_fails`] for `compare`.
#[cfg(feature = "compare")]
#[rstest]
fn a_gzip_input_that_stops_short_fails_a_comparison(
    #[values(Gzipped::BamBlocks, Gzipped::UnframedBam, Gzipped::Sam)] gzipped: Gzipped,
) {
    gzip_input_that_stops_short_fails(gzipped, GzipReader::CompareFourThreads);
}

fn gzip_input_that_stops_short_fails(gzipped: Gzipped, reader: GzipReader) {
    let dir = TempDir::new().unwrap();
    let reference = create_test_reference(dir.path());
    let complete = dir.path().join("complete.bam");
    write_input(&complete);
    let blocks = fs::read(&complete).unwrap();
    let half = match gzipped {
        Gzipped::BamBlocks => {
            let mut end = 0;
            while end < blocks.len() / 2 {
                end += first_block(&blocks[end..]).len();
            }
            blocks[..end + 3].to_vec()
        }
        Gzipped::UnframedBam => {
            let mut bam = Vec::new();
            std::io::Read::read_to_end(&mut noodles::bgzf::io::Reader::new(&blocks[..]), &mut bam)
                .unwrap();
            bam[..unframed_record_offset(&bam, RECORDS / 2)].to_vec()
        }
        Gzipped::Sam => {
            let (header, records) = read_bam_output(&complete);
            let mut writer = noodles::sam::io::Writer::new(Vec::new());
            writer.write_header(&header).unwrap();
            for record in &records[..RECORDS / 2] {
                noodles::sam::alignment::io::Write::write_alignment_record(
                    &mut writer,
                    &header,
                    record,
                )
                .unwrap();
            }
            writer.into_inner()
        }
    };
    let cut = dir.path().join("cut.gz");
    fs::write(&cut, gzip_that_stops_short(&half)).unwrap();
    let output = dir.path().join("out.bam");

    let zipper = |mapped: &str| {
        let mut args = os(&["zipper", "-u"]);
        args.push(complete.clone().into());
        args.extend(os(&["-i", mapped, "-r"]));
        args.push(reference.clone().into());
        args.push("-o".into());
        args.push(output.clone().into());
        args
    };
    let (success, stderr) = match reader {
        GzipReader::ZipperStdin => {
            let stdin = Routed::new(Route::StdinFromFile, &cut, "-", dir.path());
            run(&zipper("-"), Some(&stdin))
        }
        GzipReader::ZipperTwoThreads => {
            let mut args = zipper(cut.to_str().unwrap());
            args.extend(os(&["--threads", "2"]));
            run(&args, None)
        }
        #[cfg(feature = "compare")]
        GzipReader::CompareFourThreads => {
            let copy = dir.path().join("copy.gz");
            fs::copy(&cut, &copy).unwrap();
            let mut args = os(&["compare", "bams"]);
            args.push(cut.clone().into());
            args.push(copy.into());
            args.extend(os(&["--threads", "4"]));
            run(&args, None)
        }
    };

    assert!(!success, "a gzip member that stops short was read as complete:\n{stderr}");
    assert!(stderr.contains("the input ends before it is complete"), "{stderr}");
    assert_no_finished_output(&output, &stderr);
}

/// `compare bams` opens each of its two files itself. A file without its
/// marker fails the comparison, whichever side it is on: two files that differ
/// only in where one was cut must not compare equal.
#[cfg(feature = "compare")]
#[rstest]
#[case::neither_cut(false, false)]
#[case::first_cut(true, false)]
#[case::second_cut(false, true)]
#[case::both_cut(true, true)]
fn compare_fails_on_a_file_without_the_eof_marker(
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

    let (first_name, second_name) = (first.display().to_string(), second.display().to_string());
    let mut expected = Vec::new();
    if cut_first {
        expected.push(first_name.as_str());
    }
    if cut_second {
        expected.push(second_name.as_str());
    }
    // But for the marker the files are the same, and would compare equal.
    assert_eq!(success, expected.is_empty(), "{stderr}");
    assert_missing_eof_marker_error(&stderr, &expected, "compare");
}

/// `runall` opens its input as the stage it starts from does, so it fails too,
/// and leaves no output that reads as finished.
#[test]
fn runall_fails_on_an_input_without_the_eof_marker() {
    let dir = TempDir::new().unwrap();
    let (complete, cut) = complete_and_cut(dir.path());
    let group = |input: &Path, output: &Path| {
        let mut args = os(&["runall", "--start-from", "sort", "--stop-after", "group"]);
        args.extend(os(&["--group::strategy", "adjacency", "-o"]));
        args.push(output.into());
        args.push("-i".into());
        args.push(input.into());
        run(&args, None)
    };
    let (from_complete, from_cut) = (dir.path().join("complete.out"), dir.path().join("cut.out"));

    let (complete_succeeded, stderr_complete) = group(&complete, &from_complete);
    let (cut_succeeded, stderr_cut) = group(&cut, &from_cut);

    assert!(complete_succeeded, "{stderr_complete}");
    assert_missing_eof_marker_error(&stderr_complete, &[], "runall, complete input");
    assert_eq!(records(&from_complete).len(), RECORDS, "every read of the complete input");
    assert!(!cut_succeeded, "{stderr_cut}");
    let named = cut.display().to_string();
    assert_missing_eof_marker_error(&stderr_cut, &[named.as_str()], "runall");
    assert_no_finished_output(&from_cut, &stderr_cut);
}

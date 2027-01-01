//! `extract` reading FASTQ from inputs that can be read only once: named pipes,
//! process substitution and `/dev/fd/N`.
//!
//! Each successful case compares its output with the same command run on
//! regular files. Every run has a deadline ([`LIMIT`]), since the usual failure
//! here is two processes waiting on each other. A feeder thread whose pipe is
//! never opened stays blocked, so feeders are never joined.

use std::ffi::{OsStr, OsString};
use std::fs::{File, OpenOptions};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitStatus, Stdio};
use std::sync::mpsc;
use std::thread;
use std::time::Duration;

use rstest::{fixture, rstest};
use tempfile::TempDir;

use crate::helpers::fastq::FastqFlavor;
use crate::helpers::{assert_lacks_bgzf_eof, read_bam_output, wait_or_kill};

/// Longest a run may take. Well under nextest's own limit, so a hang fails here
/// with the run's log.
const LIMIT: Duration = Duration::from_mins(1);

/// Read pairs in the fixture. At 150 bp each mate is about 1.6 MB of text: past
/// the 1 MiB the quality sampler reads of a file and many times what a pipe holds.
const PAIRS: usize = 5_000;

const FGUMI: &str = env!("CARGO_BIN_EXE_fgumi");

/// The two mates as FASTQ text, one element per record.
struct Mates {
    r1: Vec<Vec<u8>>,
    r2: Vec<Vec<u8>>,
}

/// [`PAIRS`] pairs of pseudo-random bases and Phred+33 qualities, so the
/// compressed forms are also larger than a pipe.
#[fixture]
fn mates() -> Mates {
    let mut state = 0x2545_F491_4F6C_DD1D_u64;
    let mut pick = |from: &[u8], n: usize| -> Vec<u8> {
        (0..n)
            .map(|_| {
                state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
                from[usize::try_from(state >> 33).expect("fits") % from.len()]
            })
            .collect()
    };
    let quals: Vec<u8> = (b'#'..=b'I').collect();
    let mut mate = || -> Vec<Vec<u8>> {
        (0..PAIRS)
            .map(|i| {
                let mut record = format!("@read{i}\n").into_bytes();
                record.extend(pick(b"ACGT", 150));
                record.extend(b"\n+\n");
                record.extend(pick(&quals, 150));
                record.push(b'\n');
                record
            })
            .collect()
    };
    Mates { r1: mate(), r2: mate() }
}

/// R1, R2, R1, R2... as one FASTQ.
fn interleave(mates: &Mates) -> Vec<u8> {
    let pairs = mates.r1.iter().zip(&mates.r2);
    pairs.flat_map(|(a, b)| [a.as_slice(), b.as_slice()]).collect::<Vec<_>>().concat()
}

/// How a run ended: its status (`None` if it was killed at [`LIMIT`]) and log.
struct Outcome {
    status: Option<ExitStatus>,
    stderr: String,
}

impl Outcome {
    #[track_caller]
    fn assert_success(&self) {
        let status = self.status.unwrap_or_else(|| panic!("hung:\n{}", self.stderr));
        assert!(status.success(), "{status}:\n{}", self.stderr);
    }

    /// The run exited by itself, unsuccessfully, with `message` in its log.
    #[track_caller]
    fn assert_failure(&self, message: &str) {
        let status = self.status.unwrap_or_else(|| panic!("hung:\n{}", self.stderr));
        assert!(!status.success(), "unexpected success:\n{}", self.stderr);
        assert!(self.stderr.contains(message), "no {message:?} in:\n{}", self.stderr);
    }
}

/// Run `command` to its end, or kill it at [`LIMIT`].
fn run(mut command: Command) -> Outcome {
    let mut child =
        command.stdout(Stdio::null()).stderr(Stdio::piped()).spawn().expect("spawn fgumi");
    let mut pipe = child.stderr.take().expect("stderr is piped");
    let (tx, rx) = mpsc::channel();
    thread::spawn(move || {
        let mut log = Vec::new();
        let _ = std::io::Read::read_to_end(&mut pipe, &mut log);
        let _ = tx.send(String::from_utf8_lossy(&log).into_owned());
    });
    let status = wait_or_kill(&mut child, LIMIT);
    // A shell's leftover children can hold stderr open after fgumi is gone.
    let stderr = rx.recv_timeout(Duration::from_secs(10)).unwrap_or_default();
    Outcome { status, stderr }
}

/// Which command line reads the FASTQs.
#[derive(Clone, Copy)]
enum Mode {
    Extract,
    Interleaved,
    Runall,
}

/// Every argument but the inputs, which the caller appends.
fn arguments(mode: Mode, structures: usize, threads: Option<usize>, out: &Path) -> Vec<OsString> {
    let structures = &["8M+T", "+T"][..structures];
    let mut args: Vec<&OsStr> = Vec::new();
    let (head, prefix): (&[&str], &str) = match mode {
        Mode::Extract => (&["extract"], "--"),
        Mode::Interleaved => (&["extract", "--interleaved"], "--"),
        Mode::Runall => {
            (&["runall", "--start-from", "extract", "--stop-after", "extract"], "--extract::")
        }
    };
    args.extend(head.iter().map(OsStr::new));
    args.extend([OsStr::new("--output"), out.as_os_str()]);
    let threads = threads.map(|n| n.to_string());
    if let Some(threads) = &threads {
        args.extend([OsStr::new("--threads"), OsStr::new(threads)]);
    }
    let named = |name: &str| OsString::from(format!("{prefix}{name}"));
    let mut args: Vec<OsString> = args.into_iter().map(OsStr::to_os_string).collect();
    args.extend([named("sample"), "s".into(), named("library"), "l".into()]);
    args.push(named("read-structures"));
    args.extend(structures.iter().map(OsString::from));
    args.push(named("inputs"));
    args
}

/// `fgumi` in `mode` over `inputs`.
fn fgumi(mode: Mode, inputs: &[&Path], threads: Option<usize>, out: &Path) -> Command {
    let structures = if matches!(mode, Mode::Interleaved) { 2 } else { inputs.len() };
    let mut command = Command::new(FGUMI);
    command.args(arguments(mode, structures, threads, out)).args(inputs).stdin(Stdio::null());
    command
}

/// `fgumi extract` over two inputs written as the shell words `inputs`, which
/// may use `$R1` and `$R2`.
fn fgumi_in_bash(inputs: &str, files: [&Path; 2], threads: Option<usize>, out: &Path) -> Command {
    let mut command = Command::new("bash");
    command
        .arg("-c")
        .arg(format!(r#"exec "$0" "$@" {inputs}"#))
        .arg(FGUMI)
        .args(arguments(Mode::Extract, 2, threads, out))
        .stdin(Stdio::null())
        .env("R1", files[0])
        .env("R2", files[1]);
    command
}

fn mkfifo(dir: &TempDir, name: &str) -> PathBuf {
    let path = dir.path().join(name);
    let status = Command::new("mkfifo").arg(&path).status().expect("run mkfifo");
    assert!(status.success(), "mkfifo {} failed", path.display());
    path
}

/// Open `fifo` for writing, which waits for its reader.
fn open_writer(fifo: &Path) -> File {
    OpenOptions::new().write(true).open(fifo).expect("open FIFO for writing")
}

/// Write `bytes` to `fifo` on a new thread, then close it. A write error means
/// fgumi is gone, which its exit status reports.
fn feed(fifo: &Path, bytes: Vec<u8>) {
    let fifo = fifo.to_path_buf();
    thread::spawn(move || {
        let _ = open_writer(&fifo).write_all(&bytes);
    });
}

/// Write `bytes` to `fifo` on a new thread, then keep it open and silent.
fn feed_and_hold(fifo: &Path, bytes: Vec<u8>) {
    let fifo = fifo.to_path_buf();
    thread::spawn(move || {
        let mut writer = open_writer(&fifo);
        let _ = writer.write_all(&bytes);
        loop {
            thread::park();
        }
    });
}

/// Write `start` and then `rest` over and over to `fifo`, on a new thread, until
/// fgumi closes the pipe.
fn feed_without_end(fifo: &Path, start: Vec<u8>, rest: Vec<u8>) {
    let fifo = fifo.to_path_buf();
    thread::spawn(move || {
        let mut writer = open_writer(&fifo);
        let _ = writer.write_all(&start);
        while writer.write_all(&rest).is_ok() {}
    });
}

/// Write both FIFOs from one thread, `turn` bytes to each alternately, as one
/// program splitting pairs does.
fn feed_in_turns(fifos: [&Path; 2], bytes: [Vec<u8>; 2], turn: usize, r2_opens_first: bool) {
    let [f1, f2] = fifos.map(Path::to_path_buf);
    thread::spawn(move || {
        let (mut w1, mut w2) = if r2_opens_first {
            let w2 = open_writer(&f2);
            (open_writer(&f1), w2)
        } else {
            let w1 = open_writer(&f1);
            (w1, open_writer(&f2))
        };
        let (mut c1, mut c2) = (bytes[0].chunks(turn), bytes[1].chunks(turn));
        loop {
            let (a, b) = (c1.next(), c2.next());
            if a.is_none() && b.is_none() {
                return;
            }
            if w1.write_all(a.unwrap_or_default()).is_err()
                || w2.write_all(b.unwrap_or_default()).is_err()
            {
                return;
            }
        }
    });
}

/// How the FASTQs reach fgumi.
#[derive(Clone, Copy, Debug)]
enum Arrival {
    OneFifo,
    TwoWriters,
    OneWriter { turn: usize, r2_opens_first: bool },
    ProcessSubstitution,
    DevFdRegularFiles,
    FileAndFifo,
    FifoAndFile,
    InterleavedFifo,
    RunallTwoFifos,
}

/// Every way a read-once input arrives gives the records, and the header, that
/// regular files give. The `one_writer` cases need every pipe to be read from
/// the start, even while fgumi samples the first or runs a single worker.
#[rstest]
#[case::one_fifo(Arrival::OneFifo)]
#[case::two_fifos_two_writers(Arrival::TwoWriters)]
#[case::two_fifos_one_writer_small_turns(Arrival::OneWriter { turn: 300, r2_opens_first: false })]
// Four times what a Linux pipe holds.
#[case::two_fifos_one_writer_large_turns(
    Arrival::OneWriter { turn: 256 * 1024, r2_opens_first: false }
)]
#[case::two_fifos_one_writer_opens_r2_first(
    Arrival::OneWriter { turn: 300, r2_opens_first: true }
)]
#[case::process_substitution(Arrival::ProcessSubstitution)]
#[case::dev_fd_regular_files(Arrival::DevFdRegularFiles)]
#[case::file_and_fifo(Arrival::FileAndFifo)]
#[case::fifo_and_file(Arrival::FifoAndFile)]
#[case::interleaved_fifo(Arrival::InterleavedFifo)]
#[case::runall_from_extract_two_fifos(Arrival::RunallTwoFifos)]
fn extract_reads_pipes_like_files(
    mates: Mates,
    #[case] arrival: Arrival,
    #[values(FastqFlavor::Plain, FastqFlavor::Gzip, FastqFlavor::Bgzf)] flavor: FastqFlavor,
    #[values(None, Some(1), Some(4))] threads: Option<usize>,
) {
    let dir = TempDir::new().expect("temp dir");
    let (mode, texts) = match arrival {
        Arrival::OneFifo => (Mode::Extract, vec![mates.r1.concat()]),
        Arrival::InterleavedFifo => (Mode::Interleaved, vec![interleave(&mates)]),
        Arrival::RunallTwoFifos => (Mode::Runall, vec![mates.r1.concat(), mates.r2.concat()]),
        _ => (Mode::Extract, vec![mates.r1.concat(), mates.r2.concat()]),
    };
    let names = ["r1.fq", "r2.fq"];
    let files: Vec<PathBuf> =
        texts.iter().zip(names).map(|(text, n)| flavor.write_bytes(&dir, n, text)).collect();
    let file_refs: Vec<&Path> = files.iter().map(PathBuf::as_path).collect();

    let expected = dir.path().join("files.bam");
    run(fgumi(mode, &file_refs, threads, &expected)).assert_success();

    let out = dir.path().join("pipes.bam");
    let bytes: Vec<Vec<u8>> = files.iter().map(|f| std::fs::read(f).expect("read")).collect();
    let fifos = [mkfifo(&dir, "r1.fifo"), mkfifo(&dir, "r2.fifo")];
    let [f1, f2] = [fifos[0].as_path(), fifos[1].as_path()];
    let command = match arrival {
        Arrival::OneFifo | Arrival::InterleavedFifo => {
            feed(f1, bytes[0].clone());
            fgumi(mode, &[f1], threads, &out)
        }
        Arrival::TwoWriters | Arrival::RunallTwoFifos => {
            feed(f1, bytes[0].clone());
            feed(f2, bytes[1].clone());
            fgumi(mode, &[f1, f2], threads, &out)
        }
        Arrival::OneWriter { turn, r2_opens_first } => {
            let both = [bytes[0].clone(), bytes[1].clone()];
            feed_in_turns([f1, f2], both, turn, r2_opens_first);
            fgumi(mode, &[f1, f2], threads, &out)
        }
        Arrival::FileAndFifo => {
            feed(f2, bytes[1].clone());
            fgumi(mode, &[file_refs[0], f2], threads, &out)
        }
        Arrival::FifoAndFile => {
            feed(f1, bytes[0].clone());
            fgumi(mode, &[f1, file_refs[1]], threads, &out)
        }
        Arrival::ProcessSubstitution => {
            let words = r#"<(cat "$R1") <(cat "$R2")"#;
            fgumi_in_bash(words, [file_refs[0], file_refs[1]], threads, &out)
        }
        Arrival::DevFdRegularFiles => {
            let words = r#"/dev/fd/3 /dev/fd/4 3<"$R1" 4<"$R2""#;
            fgumi_in_bash(words, [file_refs[0], file_refs[1]], threads, &out)
        }
    };
    run(command).assert_success();

    let (expected_header, expected_records) = read_bam_output(&expected);
    let (header, records) = read_bam_output(&out);
    let reads = if matches!(arrival, Arrival::OneFifo) { PAIRS } else { 2 * PAIRS };
    assert_eq!(expected_records.len(), reads, "the regular-file run is incomplete");
    assert_eq!(header, expected_header);
    assert!(records == expected_records, "records differ from the regular-file run");
}

/// One open file given as two inputs, by one descriptor or by two that share a
/// position, is read whole twice, as its path given twice is.
#[rstest]
#[case::one_descriptor(r#"/dev/fd/3 /dev/fd/3 3<"$R1""#)]
#[case::duplicated_descriptor(r#"/dev/fd/3 /dev/fd/4 3<"$R1" 4<&3"#)]
fn one_open_file_as_two_inputs(mates: Mates, #[case] inputs: &str) {
    let dir = TempDir::new().expect("temp dir");
    let file = FastqFlavor::Plain.write_bytes(&dir, "r1.fq", &mates.r1.concat());
    let (expected, out) = (dir.path().join("paths.bam"), dir.path().join("descriptors.bam"));
    run(fgumi(Mode::Extract, &[&file, &file], None, &expected)).assert_success();
    run(fgumi_in_bash(inputs, [&file, &file], None, &out)).assert_success();
    let (expected, records) = (read_bam_output(&expected).1, read_bam_output(&out).1);
    assert_eq!(expected.len(), 2 * PAIRS);
    assert!(records == expected, "records differ from the run on paths");
}

/// `count` records of `bases` bases each, as FASTQ text.
fn reads_of(count: usize, bases: usize) -> Vec<Vec<u8>> {
    let (seq, qual) = ("ACGT".repeat(bases / 4), "I".repeat(bases));
    (0..count).map(|i| format!("@r{i}\n{seq}\n+\n{qual}\n").into_bytes()).collect()
}

/// One program writes the reads of each pair together, and R2's are 1,500 times
/// as long as R1's. R2's buffer fills long before R1 has 1 MiB, so sampling R1
/// must not wait for more than it samples.
#[rstest]
fn one_writer_of_very_unequal_mates(#[values(2, 4)] threads: usize) {
    const COUNT: usize = 1_200;
    let (r1, r2) = (reads_of(COUNT, 20), reads_of(COUNT, 30_000));
    assert!(r1.concat().len() < 1 << 20 && r2.concat().len() > 64 << 20);
    let dir = TempDir::new().expect("temp dir");
    let out = dir.path().join("out.bam");
    let (f1, f2) = (mkfifo(&dir, "r1.fifo"), mkfifo(&dir, "r2.fifo"));
    let writers = [f1.clone(), f2.clone()];
    thread::spawn(move || {
        let mut writers = writers.map(|fifo| open_writer(&fifo));
        for (a, b) in r1.iter().zip(&r2) {
            if writers[0].write_all(a).is_err() || writers[1].write_all(b).is_err() {
                return;
            }
        }
    });
    run(fgumi(Mode::Extract, &[&f1, &f2], Some(threads), &out)).assert_success();
    assert_eq!(read_bam_output(&out).1.len(), 2 * COUNT);
}

/// A program may write 50 MiB to one pipe before it writes to the other: the
/// lead that the help and the troubleshooting guide give. The reads are short
/// enough that the 400 sampled from R1 hardly add to what its buffer holds.
#[test]
fn one_writer_may_get_50_mib_ahead() {
    const LEAD: usize = 50 << 20;
    const BASES: usize = 3_000;
    let mut r1 = reads_of(1, BASES);
    let count = LEAD / r1[0].len() + 1;
    r1 = reads_of(count, BASES);
    let dir = TempDir::new().expect("temp dir");
    let out = dir.path().join("out.bam");
    let (f1, f2) = (mkfifo(&dir, "r1.fifo"), mkfifo(&dir, "r2.fifo"));
    let bytes = [r1.concat(), reads_of(count, 20).concat()];
    assert!(bytes[0].len() >= LEAD);
    let turn = bytes[0].len();
    feed_in_turns([&f1, &f2], bytes, turn, false);
    run(fgumi(Mode::Extract, &[&f1, &f2], None, &out)).assert_success();
    assert_eq!(read_bam_output(&out).1.len(), 2 * count);
}

/// Where a cut BGZF FASTQ comes from.
#[derive(Clone, Copy)]
enum CutInput {
    Fifo,
    InterleavedFile,
    CheckedStdin,
}

/// A BGZF FASTQ cut inside a block header is an error, not a short input. The
/// cut is well past what sampling reads.
#[rstest]
#[case::fifo(CutInput::Fifo)]
#[case::interleaved_file(CutInput::InterleavedFile)]
#[case::stdin_with_check_crc(CutInput::CheckedStdin)]
fn a_bgzf_input_cut_inside_a_block_header_fails(
    mates: Mates,
    #[case] input: CutInput,
    #[values(None, Some(4))] threads: Option<usize>,
) {
    let dir = TempDir::new().expect("temp dir");
    let text = interleave(&mates);
    let file = FastqFlavor::Bgzf.write_bytes(&dir, "r.fq.gz", &text);
    let mut bytes = std::fs::read(&file).expect("read BGZF");
    let blocks =
        fgumi_bgzf::read_raw_blocks(&mut bytes.as_slice(), 1_000).expect("read the blocks");
    let last = blocks.last().expect("has blocks").len();
    bytes.truncate(bytes.len() - fgumi_bgzf::BGZF_EOF.len() - last + 10);
    std::fs::write(&file, &bytes).expect("cut the file");

    let out = dir.path().join("out.bam");
    let command = match input {
        CutInput::Fifo => {
            let fifo = mkfifo(&dir, "r.fifo");
            feed(&fifo, bytes);
            fgumi(Mode::Extract, &[&fifo], threads, &out)
        }
        CutInput::InterleavedFile => fgumi(Mode::Interleaved, &[&file], threads, &out),
        CutInput::CheckedStdin => {
            let mut command = fgumi(Mode::Extract, &[Path::new("-")], threads, &out);
            command.arg("--check-crc").stdin(File::open(&file).expect("open the file"));
            command
        }
    };
    // The single-threaded decoder words it differently.
    let message = if threads.is_some() { "ends inside a block header" } else { "Error" };
    run(command).assert_failure(message);
    assert_lacks_bgzf_eof(&out, "input cut inside a block header");
}

/// Both front ends refuse stdin beside another input, before reading either.
#[rstest]
#[case::file_second(&["-", "{file}"])]
#[case::file_first(&["{file}", "-"])]
#[case::stdin_by_two_names(&["-", "/dev/fd/0"])]
fn stdin_beside_another_input_is_refused(
    mates: Mates,
    #[case] inputs: &[&str],
    #[values((Mode::Extract, None), (Mode::Runall, None), (Mode::Runall, Some("--explain")))]
    command_line: (Mode, Option<&str>),
) {
    let (mode, explain) = command_line;
    let dir = TempDir::new().expect("temp dir");
    let file = FastqFlavor::Plain.write_bytes(&dir, "r.fq", &mates.r1[..10].concat());
    let inputs: Vec<PathBuf> =
        inputs.iter().map(|i| i.replace("{file}", file.to_str().expect("UTF-8")).into()).collect();
    let inputs: Vec<&Path> = inputs.iter().map(PathBuf::as_path).collect();
    let mut command = fgumi(mode, &inputs, None, &dir.path().join("out.bam"));
    command.stdin(File::open(&file).expect("open the file"));
    command.args(explain);
    run(command).assert_failure("when there is exactly one input");
}

/// A pipe closed with nothing written is an empty FASTQ: no reads if it is the
/// only input, out of sync beside a mate that has some.
#[rstest]
#[case::sole(None)]
#[case::one_of_two(Some("out of sync"))]
fn an_empty_pipe_is_an_empty_input(mates: Mates, #[case] error: Option<&str>) {
    let dir = TempDir::new().expect("temp dir");
    let out = dir.path().join("out.bam");
    let (empty, full) = (mkfifo(&dir, "empty.fifo"), mkfifo(&dir, "full.fifo"));
    feed(&empty, Vec::new());
    if let Some(error) = error {
        feed(&full, mates.r1.concat());
        run(fgumi(Mode::Extract, &[&full, &empty], None, &out)).assert_failure(error);
    } else {
        run(fgumi(Mode::Extract, &[&empty], None, &out)).assert_success();
        assert!(read_bam_output(&out).1.is_empty());
    }
}

/// A pipe closed in the middle of a record fails the run, names the read, and
/// leaves no BAM that looks complete.
#[rstest]
fn a_pipe_closed_inside_a_record_fails(
    mates: Mates,
    #[values(None, Some(4))] threads: Option<usize>,
) {
    let dir = TempDir::new().expect("temp dir");
    let out = dir.path().join("out.bam");
    let (f1, f2) = (mkfifo(&dir, "r1.fifo"), mkfifo(&dir, "r2.fifo"));
    let mut cut = mates.r2.concat();
    cut.truncate(cut.len() - 200);
    feed(&f1, mates.r1.concat());
    feed(&f2, cut);
    run(fgumi(Mode::Extract, &[&f1, &f2], threads, &out)).assert_failure("R2: ");
    assert_lacks_bgzf_eof(&out, "pipe closed inside a record");
}

/// A run that fails exits even though both pipes are still open. R1's writer
/// does not pause after the bad input: its buffer hands on the last bytes it
/// has read only when the writer writes again or closes the pipe.
#[rstest]
// Fails while sampling R1, with R2's reader blocked on a silent writer.
#[case::bad_first_record(0, "detecting its quality encoding")]
// Fails in the pipeline, whose workers are joined, so R2's writer keeps writing.
#[case::bad_record_mid_run_separate_writers(2_000, "R1: ")]
fn a_failed_run_does_not_wait_on_an_open_fifo(
    mates: Mates,
    #[case] good_records: usize,
    #[case] error: &str,
    #[values(None, Some(4))] threads: Option<usize>,
) {
    let dir = TempDir::new().expect("temp dir");
    let out = dir.path().join("out.bam");
    let (f1, f2) = (mkfifo(&dir, "r1.fifo"), mkfifo(&dir, "r2.fifo"));
    let garbage = b"this is not a FASTQ record\n".repeat(1_000);
    feed_without_end(&f1, mates.r1[..good_records].concat(), garbage);
    if good_records == 0 {
        feed_and_hold(&f2, mates.r2[0].clone());
    } else {
        feed_without_end(&f2, Vec::new(), mates.r2.concat());
    }
    run(fgumi(Mode::Extract, &[&f1, &f2], threads, &out)).assert_failure(error);
}

/// One FIFO named twice would split its bytes between two readers. Nothing
/// writes to it, so the run must refuse it before opening it.
#[test]
fn the_same_fifo_twice_is_refused() {
    let dir = TempDir::new().expect("temp dir");
    let fifo = mkfifo(&dir, "r.fifo");
    let link = dir.path().join("link.fifo");
    std::os::unix::fs::symlink(&fifo, &link).expect("symlink");
    let outcome = run(fgumi(Mode::Extract, &[&fifo, &link], None, &dir.path().join("out.bam")));
    outcome.assert_failure("same stream");
    for name in ["r.fifo", "link.fifo"] {
        assert!(outcome.stderr.contains(name), "no {name} in:\n{}", outcome.stderr);
    }
}

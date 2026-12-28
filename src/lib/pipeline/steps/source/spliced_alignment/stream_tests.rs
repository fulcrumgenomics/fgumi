use super::*;
use rstest::rstest;
use std::os::fd::AsRawFd;

#[rstest]
#[case::same_fifo(true, false, true)]
#[case::independent_fifos(false, false, false)]
#[case::same_fifo_symlink(true, true, true)]
#[case::independent_fifo_symlink(false, true, false)]
fn spliced_alignment_checks_fifo_descriptor_identity(
    #[case] duplicate: bool,
    #[case] symlink: bool,
    #[case] rejects: bool,
) {
    let dir = tempfile::tempdir().unwrap();
    let first = dir.path().join("first");
    let second = dir.path().join("second");
    for path in [&first, &second] {
        assert!(std::process::Command::new("mkfifo").arg(path).status().unwrap().success());
    }
    // A read/write handle does not wait for a producer on either supported OS.
    let file = std::fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(if duplicate { &first } else { &second })
        .unwrap();
    let alias = PathBuf::from(format!("/dev/fd/{}", file.as_raw_fd()));
    let alias = if symlink {
        let descriptors = dir.path().join("descriptors");
        std::os::unix::fs::symlink("/dev/fd", &descriptors).unwrap();
        let link = dir.path().join("link");
        std::os::unix::fs::symlink(format!("descriptors/{}", file.as_raw_fd()), &link).unwrap();
        link
    } else {
        alias
    };
    let result = validate_paths(&[first, alias]);
    assert_eq!(result.is_err(), rejects, "{result:?}");
    if let Err(error) = result {
        assert!(error.to_string().contains("listed more than once"), "{error:#}");
    }
}

#[rstest]
#[case::independent_pipes(false, false, false)]
#[case::duplicated_pipe(true, false, true)]
#[case::independent_symlink(false, true, false)]
#[case::duplicated_symlink(true, true, true)]
fn spliced_alignment_checks_pipe_identity(
    #[case] duplicate: bool,
    #[case] symlink: bool,
    #[case] rejects: bool,
) {
    let dir = tempfile::tempdir().unwrap();
    let (first, _first_writer) = io::pipe().unwrap();
    let (independent, _second_writer) = io::pipe().unwrap();
    let second = if duplicate { first.try_clone().unwrap() } else { independent };
    let first_path = PathBuf::from(format!("/dev/fd/{}", first.as_raw_fd()));
    let second_path = PathBuf::from(format!("/dev/fd/{}", second.as_raw_fd()));
    let second_path = if symlink {
        // Resolve both a directory symlink and a relative, final-component link.
        let descriptors = dir.path().join("descriptors");
        std::os::unix::fs::symlink("/dev/fd", &descriptors).unwrap();
        let link = dir.path().join("link");
        std::os::unix::fs::symlink(format!("descriptors/{}", second.as_raw_fd()), &link).unwrap();
        link
    } else {
        second_path
    };
    let result = validate_paths(&[first_path, second_path]);
    assert_eq!(result.is_err(), rejects, "{result:?}");
    if let Err(error) = result {
        assert!(error.to_string().contains("listed more than once"), "{error:#}");
    }
}

fn fifos(dir: &Path) -> [PathBuf; 2] {
    ["first", "second"].map(|name| {
        let path = dir.join(name);
        assert!(std::process::Command::new("mkfifo").arg(&path).status().unwrap().success());
        path
    })
}

/// Where the producer of the first stream stops responding.
#[derive(Clone, Copy, Debug)]
enum Stall {
    /// It has not opened the FIFO, so our open waits.
    Open,
    /// It opened the FIFO and has written nothing, so our read waits.
    Read,
}

fn fifo_held_open(path: &Path) -> File {
    // A read/write handle does not wait for the other end.
    std::fs::OpenOptions::new().read(true).write(true).open(path).unwrap()
}

/// A stream that keeps the sort waiting is reported once, by name and not before
/// the threshold, and the run goes on to finish when its data arrives.
#[rstest]
#[case::open(Stall::Open)]
#[case::read(Stall::Read)]
fn a_stalled_stream_is_reported_once(#[case] stall: Stall) {
    let dir = tempfile::tempdir().unwrap();
    let paths = fifos(dir.path());
    let threshold = Duration::from_millis(100);
    let (reports, reported) = std::sync::mpsc::channel();
    let (release, released) = std::sync::mpsc::channel::<()>();
    // Opened before the sort starts, so its own open cannot wait.
    let early = matches!(stall, Stall::Read).then(|| fifo_held_open(&paths[0]));
    let writers = paths.clone();
    let producer = std::thread::spawn(move || {
        let sam = b"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n";
        released.recv().unwrap();
        let mut first = early.unwrap_or_else(|| File::create(&writers[0]).unwrap());
        io::Write::write_all(&mut first, sam).unwrap();
        drop(first);
        io::Write::write_all(&mut File::create(&writers[1]).unwrap(), sam).unwrap();
    });
    let inputs = paths.to_vec();
    let started = std::time::Instant::now();
    let sort = std::thread::spawn(move || {
        PreparedInputs::new_reporting_stalls(&inputs, true, 0, threshold, move |message| {
            // The test stops listening once it releases the producer.
            let _ = reports.send(message);
        })
        .map(|prepared| prepared.inputs.len())
        .map_err(|error| format!("{error:#}"))
    });
    let message = reported.recv_timeout(Duration::from_secs(20)).expect("the stall is reported");
    assert!(started.elapsed() >= threshold, "reported early");
    let named = format!("{}: still waiting for data", input_label(0, &paths[0]));
    assert!(message.starts_with(&named), "{message}");
    // Several more checks pass while it still waits: no second report.
    assert!(reported.recv_timeout(threshold * 5).is_err(), "reported once");
    release.send(()).unwrap();
    assert_eq!(sort.join().unwrap(), Ok(2));
    producer.join().unwrap();
}

/// Once the earlier streams have ended, a slow last stream is only slow: no
/// program can be blocked writing another, so its body is not reported.
#[test]
fn the_last_streams_body_is_not_reported() {
    let dir = tempfile::tempdir().unwrap();
    let paths = fifos(dir.path());
    let threshold = Duration::from_millis(100);
    let header = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n".parse().unwrap();
    let mut bytes = Vec::new();
    fgumi_bam_io::write_bam_header(&mut bytes, &header).unwrap();
    let bytes = [fgumi_bgzf::compress_to_vec(&bytes, 0).unwrap(), fgumi_bgzf::BGZF_EOF.to_vec()];
    // Everything preparation reads is already in the pipes, so nothing waits then.
    let [mut first, mut second] = [&paths[0], &paths[1]].map(|path| fifo_held_open(path));
    io::Write::write_all(&mut first, &bytes.concat()).unwrap();
    io::Write::write_all(&mut second, &bytes[0]).unwrap();
    let (reports, reported) = std::sync::mpsc::channel();
    let (prepared, is_prepared) = std::sync::mpsc::channel();
    let inputs = paths.to_vec();
    let sort = std::thread::spawn(move || {
        let inputs =
            PreparedInputs::new_reporting_stalls(&inputs, true, 0, threshold, move |message| {
                let _ = reports.send(message);
            })
            .unwrap();
        prepared.send(()).unwrap();
        let InputSource::SplicedBam { blocks: SplicedInput::Blocks(mut blocks), .. } =
            inputs.into_source().unwrap()
        else {
            panic!("a spliced source must be tagged BGZF blocks")
        };
        while blocks.next_block().unwrap().is_some() {}
    });
    is_prepared.recv_timeout(Duration::from_secs(20)).unwrap();
    drop(first);
    std::thread::sleep(threshold * 6);
    let message = reported.try_recv();
    assert!(message.is_err(), "{message:?}");
    io::Write::write_all(&mut second, &bytes[1]).unwrap();
    drop(second);
    sort.join().unwrap();
}

/// A reader that returns a byte per message, so each read waits for one.
struct Released(std::sync::mpsc::Receiver<()>);

impl Read for Released {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        self.0.recv().map_err(io::Error::other)?;
        output[0] = 0;
        Ok(1)
    }
}

/// A stream that stalls again is not reported again, and one whose read has
/// returned is not waiting.
#[rstest]
#[case::stalls_twice(2, 1)]
#[case::never_stalls(0, 0)]
fn an_input_is_reported_at_most_once(#[case] stalls: usize, #[case] expected: usize) {
    let threshold = Duration::from_millis(100);
    let (reports, reported) = std::sync::mpsc::channel();
    let watch = StreamWatch::start(2, threshold, move |message| {
        let _ = reports.send(message);
    })
    .unwrap()
    .expect("two streams are watched");
    let (release, released) = std::sync::mpsc::channel();
    let mut reader = watch.reader("input 1 (a.bam)", Box::new(Released(released)));
    release.send(()).unwrap();
    reader.read_exact(&mut [0]).unwrap();
    for _ in 0..stalls {
        let release = release.clone();
        let producer = std::thread::spawn(move || {
            std::thread::sleep(threshold * 5);
            release.send(()).unwrap();
        });
        reader.read_exact(&mut [0]).unwrap();
        producer.join().unwrap();
    }
    // Idle between reads, as while the sort spills: not a wait.
    std::thread::sleep(threshold * 5);
    assert_eq!(reported.try_iter().count(), expected);
}

/// Fewer than two streams cannot block each other, so none is watched.
#[rstest]
#[case::no_stream(0, false)]
#[case::one_stream(1, false)]
#[case::two_streams(2, true)]
fn only_several_streams_are_watched(#[case] streams: usize, #[case] watched: bool) {
    let watch = StreamWatch::start(streams, STALL_THRESHOLD, |_| {}).unwrap();
    assert_eq!(watch.is_some(), watched);
}

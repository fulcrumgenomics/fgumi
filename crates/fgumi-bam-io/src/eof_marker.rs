//! Warns when a BGZF input does not end with the BGZF end-of-file marker.
//!
//! A complete BGZF stream ends with an empty block, [`fgumi_bgzf::BGZF_EOF`]. An
//! input cut at a block boundary has every remaining block intact, so if the cut
//! also falls between two records, the missing marker is the only sign that
//! records were lost. (A cut that splits a record usually fails later, as a
//! truncated record.)
//!
//! The readers in this crate that open an alignment input make the check where
//! they find it to be BGZF, not in any one decoder, so that it does not depend on
//! which decoder reads the blocks:
//!
//! - an input read in order is wrapped by [`warn_if_eof_marker_missing`], which
//!   looks at the bytes that end the stream;
//! - a regular file read positionally is checked once when it is opened
//!   (`file_ends_with_eof_marker`, from
//!   [`open_seekable_bgzf`](crate::pread::open_seekable_bgzf)).
//!
//! Both end in `warn_missing_eof_marker`, the one place that says what a missing
//! marker means, and which says it once for an input read more than once.
//!
//! Not every BGZF stream comes through here.
//! [`classify_stream`](crate::sam_input::classify_stream) leaves the check to its
//! caller, and BGZF-compressed FASTQ and an aligner's BGZF output are read by
//! code that does not check for the marker.

use std::collections::BTreeSet;
use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::sync::{Mutex, PoisonError};

use fgumi_bgzf::BGZF_EOF;

use crate::pread::PositionalSource;

/// Length of the BGZF end-of-file marker.
const MARKER_LEN: usize = BGZF_EOF.len();

/// Warn that the input at `path` has no BGZF end-of-file marker, naming it as
/// [`input_label`](crate::input_label) does.
///
/// An input is warned about once a process, however often it is read: `compare`
/// reads each of its inputs twice. Inputs are told apart by path, not by label,
/// because a file called `stdin` has the same label as stdin.
pub(crate) fn warn_missing_eof_marker(path: &Path) {
    static WARNED: Mutex<BTreeSet<PathBuf>> = Mutex::new(BTreeSet::new());
    // One key for both spellings of stdin.
    let key = if crate::is_stdin_path(path) { Path::new("-") } else { path };
    let first = WARNED.lock().unwrap_or_else(PoisonError::into_inner).insert(key.to_path_buf());
    if first {
        let label = crate::input_label(path);
        log::warn!("{label}: no BGZF end-of-file marker, so the input may be truncated");
    }
}

/// Whether the `len` bytes of `source` end with the BGZF end-of-file marker. A
/// source shorter than the marker does not.
///
/// # Errors
///
/// Reading the end of `source` failed.
pub(crate) fn file_ends_with_eof_marker<S: PositionalSource + ?Sized>(
    source: &S,
    len: u64,
) -> io::Result<bool> {
    let Some(offset) = len.checked_sub(MARKER_LEN as u64) else { return Ok(false) };
    let mut tail = [0u8; MARKER_LEN];
    crate::pread::read_at_exact(source, &mut tail, offset)?;
    Ok(tail == BGZF_EOF)
}

/// Read the BGZF stream `reader`, the input at `path`, unchanged, and warn at its
/// end, naming the input, if it did not end with the end-of-file marker.
///
/// The warning is logged at most once, by the thread that reads the end of the
/// stream. A reader dropped before then logs nothing.
pub fn warn_if_eof_marker_missing<R: Read + Send + 'static>(
    reader: R,
    path: &Path,
) -> impl Read + Send + 'static {
    let path = path.to_path_buf();
    EofMarkerCheck::new(reader, move || warn_missing_eof_marker(&path))
}

/// Passes a BGZF byte stream through and calls `on_missing` at the end of the
/// stream if its last bytes are not the end-of-file marker.
///
/// Only the end of the stream counts: a marker followed by further blocks, as a
/// multithreaded writer leaves between segments, is not an end.
struct EofMarkerCheck<R, F> {
    inner: R,
    /// Taken when the end of the stream is first seen, so it runs at most once.
    on_missing: Option<F>,
    /// The last [`MARKER_LEN`] bytes read, oldest first, zero-filled until that
    /// many have been read. The marker starts with a non-zero byte, so a partly
    /// filled tail never equals it.
    tail: [u8; MARKER_LEN],
}

impl<R, F> EofMarkerCheck<R, F> {
    fn new(inner: R, on_missing: F) -> Self {
        Self { inner, on_missing: Some(on_missing), tail: [0; MARKER_LEN] }
    }

    /// Record `bytes` as the newest bytes of the stream.
    fn remember(&mut self, bytes: &[u8]) {
        let kept = bytes.len().min(MARKER_LEN);
        self.tail.copy_within(kept.., 0);
        self.tail[MARKER_LEN - kept..].copy_from_slice(&bytes[bytes.len() - kept..]);
    }
}

impl<R: Read, F: FnOnce()> Read for EofMarkerCheck<R, F> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        // A zero-length read returns zero bytes from any stream, so it says
        // nothing about where this one ends.
        if buf.is_empty() {
            return Ok(0);
        }
        let count = self.inner.read(buf)?;
        if count > 0 {
            self.remember(&buf[..count]);
        } else if let Some(on_missing) = self.on_missing.take()
            && self.tail != BGZF_EOF
        {
            on_missing();
        }
        Ok(count)
    }
}

/// Captures this crate's warnings in tests.
#[cfg(test)]
pub(crate) mod test_support {
    use std::sync::Mutex;

    /// Every warning logged since [`capture_warnings`] was first called.
    static WARNINGS: Mutex<Vec<String>> = Mutex::new(Vec::new());

    struct CaptureLogger;

    impl log::Log for CaptureLogger {
        fn enabled(&self, metadata: &log::Metadata<'_>) -> bool {
            metadata.level() <= log::Level::Warn
        }

        fn log(&self, record: &log::Record<'_>) {
            if self.enabled(record.metadata()) {
                WARNINGS.lock().expect("warnings lock").push(record.args().to_string());
            }
        }

        fn flush(&self) {}
    }

    /// Start capturing warnings. Call it before the code under test; tests may
    /// share a process, so later calls keep the logger already installed.
    pub(crate) fn capture_warnings() {
        static INSTALL: std::sync::Once = std::sync::Once::new();
        INSTALL.call_once(|| {
            log::set_logger(&CaptureLogger).expect("no other logger is installed in these tests");
            log::set_max_level(log::LevelFilter::Warn);
        });
    }

    /// The captured missing-marker warnings that name `label`. Tests that share
    /// a process tell their warnings apart by using a label of their own.
    pub(crate) fn missing_marker_warnings(label: &str) -> Vec<String> {
        WARNINGS
            .lock()
            .expect("warnings lock")
            .iter()
            .filter(|message| {
                message.starts_with(label) && message.contains("no BGZF end-of-file marker")
            })
            .cloned()
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;
    use std::cell::Cell;
    use std::io::Cursor;

    /// Hands out at most `step` bytes a call, as a pipe may.
    struct Trickle {
        bytes: Cursor<Vec<u8>>,
        step: usize,
    }

    impl Read for Trickle {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let step = self.step.min(buf.len());
            self.bytes.read(&mut buf[..step])
        }
    }

    /// One BGZF block holding a little data.
    fn data_block() -> Vec<u8> {
        fgumi_bgzf::compress_to_vec(b"payload", 6).expect("compress a block")
    }

    /// The stream made of a data block for each `false` and a marker for each
    /// `true`.
    fn stream_of(is_marker: &[bool]) -> Vec<u8> {
        let block = data_block();
        is_marker
            .iter()
            .flat_map(|&marker| if marker { BGZF_EOF.to_vec() } else { block.clone() })
            .collect()
    }

    /// Only the block that ends the stream decides, however the bytes arrive:
    /// a marker between two data blocks does not count, and one read a few
    /// bytes at a time still does.
    #[rstest]
    #[case::ends_with_marker(&[false, true], false)]
    #[case::no_marker(&[false, false], true)]
    #[case::marker_only_in_the_middle(&[false, true, false], true)]
    #[case::two_trailing_markers(&[false, true, true], false)]
    #[case::marker_only(&[true], false)]
    #[case::empty_stream(&[], true)]
    fn reports_a_stream_that_does_not_end_with_the_marker(
        #[case] is_marker: &[bool],
        #[case] expected_missing: bool,
        #[values(1, 7, 27, 28, 29, 4096)] step: usize,
    ) {
        let stream = stream_of(is_marker);
        let reports = Cell::new(0);
        let source = Trickle { bytes: Cursor::new(stream.clone()), step };
        let mut checked = EofMarkerCheck::new(source, || reports.set(reports.get() + 1));

        let mut read_back = Vec::new();
        checked.read_to_end(&mut read_back).expect("read the stream");
        // Reading again at the end of the stream must not report a second time.
        assert_eq!(checked.read(&mut [0u8; 8]).expect("read at the end"), 0);
        drop(checked);

        assert_eq!(read_back, stream, "the bytes pass through unchanged");
        assert_eq!(reports.get(), usize::from(expected_missing));
    }

    /// A stream shorter than a marker cannot end with one.
    #[test]
    fn reports_a_stream_shorter_than_a_marker() {
        let reports = Cell::new(0);
        let source = Cursor::new(BGZF_EOF[1..].to_vec());
        let mut checked = EofMarkerCheck::new(source, || reports.set(reports.get() + 1));
        io::copy(&mut checked, &mut io::sink()).expect("read the stream");
        drop(checked);
        assert_eq!(reports.get(), 1);
    }

    /// A zero-length read is not the end of the stream, so it must not report
    /// before the marker has been read.
    #[test]
    fn a_zero_length_read_is_not_the_end_of_the_stream() {
        let reports = Cell::new(0);
        let source = Cursor::new(stream_of(&[false, true]));
        let mut checked = EofMarkerCheck::new(source, || reports.set(reports.get() + 1));
        assert_eq!(checked.read(&mut []).expect("zero-length read"), 0);
        io::copy(&mut checked, &mut io::sink()).expect("read the stream");
        drop(checked);
        assert_eq!(reports.get(), 0);
    }

    /// A reader dropped before the end of its stream has not seen where it
    /// ends, so it reports nothing.
    #[test]
    fn a_stream_not_read_to_its_end_is_not_reported() {
        let reports = Cell::new(0);
        let source = Cursor::new(stream_of(&[false, false]));
        let mut checked = EofMarkerCheck::new(source, || reports.set(reports.get() + 1));
        checked.read_exact(&mut [0u8; 4]).expect("read the first bytes");
        drop(checked);
        assert_eq!(reports.get(), 0);
    }

    #[rstest]
    #[case::ends_with_marker(&[false, true], true)]
    #[case::no_marker(&[false, false], false)]
    #[case::marker_only_in_the_middle(&[false, true, false], false)]
    #[case::marker_only(&[true], true)]
    #[case::empty(&[], false)]
    fn file_ends_with_eof_marker_looks_at_the_last_block(
        #[case] is_marker: &[bool],
        #[case] expected: bool,
    ) {
        let source = crate::pread::test_sources::MemSource::new(stream_of(is_marker));
        let len = source.byte_len().expect("length");
        assert_eq!(file_ends_with_eof_marker(&source, len).expect("read the end"), expected);
    }

    #[test]
    fn file_shorter_than_a_marker_does_not_end_with_one() {
        let source = crate::pread::test_sources::MemSource::new(BGZF_EOF[1..].to_vec());
        let len = source.byte_len().expect("length");
        assert!(!file_ends_with_eof_marker(&source, len).expect("nothing to read"));
    }

    /// The warning names the input, so a run over several inputs says which
    /// one, and an input read twice is still warned about once.
    #[rstest]
    #[case::read_once("the_warning_names_the_input/once.bam", 1)]
    #[case::read_twice("the_warning_names_the_input/twice.bam", 2)]
    fn the_warning_names_the_input_once(#[case] label: &str, #[case] reads: usize) {
        test_support::capture_warnings();
        for _ in 0..reads {
            let reader = Cursor::new(stream_of(&[false]));
            io::copy(&mut warn_if_eof_marker_missing(reader, Path::new(label)), &mut io::sink())
                .expect("read the stream");
        }
        assert_eq!(
            test_support::missing_marker_warnings(label),
            [format!("{label}: no BGZF end-of-file marker, so the input may be truncated")]
        );
    }

    /// Two inputs read by one process are each warned about: the warning is
    /// given once an input, not once a process. Catches: a single "already
    /// warned" flag, which would name only the first truncated input of a merge.
    #[test]
    fn each_input_without_the_marker_is_warned_about() {
        test_support::capture_warnings();
        let labels =
            ["each_input_is_warned_about/first.bam", "each_input_is_warned_about/second.bam"];
        for label in labels {
            let reader = Cursor::new(stream_of(&[false]));
            io::copy(&mut warn_if_eof_marker_missing(reader, Path::new(label)), &mut io::sink())
                .expect("read the stream");
        }
        for label in labels {
            assert_eq!(test_support::missing_marker_warnings(label).len(), 1, "{label}");
        }
    }

    /// A file called `stdin` and stdin share a label but are two inputs, so each
    /// is warned about; the two spellings of stdin are one input.
    #[test]
    fn a_file_called_stdin_is_not_stdin() {
        test_support::capture_warnings();
        for path in ["stdin", "-", "/dev/stdin"] {
            let reader = Cursor::new(stream_of(&[false]));
            io::copy(&mut warn_if_eof_marker_missing(reader, Path::new(path)), &mut io::sink())
                .expect("read the stream");
        }
        assert_eq!(test_support::missing_marker_warnings("stdin: ").len(), 2);
    }
}

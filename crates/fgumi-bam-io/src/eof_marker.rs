//! Fails an alignment input that ends before it is complete.
//!
//! A complete BGZF stream ends with an empty block, [`fgumi_bgzf::BGZF_EOF`]. An
//! input cut at a block boundary has every remaining block intact, so if the cut
//! also falls between two records, the missing marker is the only sign that
//! records may have been lost. (A cut that splits a record fails anyway, as a
//! truncated record.) Such an input is an error: reading it as complete could
//! lose records without a word. A missing marker does not prove that records are
//! missing, since a writer may simply have left it out, so the error also says
//! how to make a complete file acceptable.
//!
//! The readers in this crate that open an alignment input make the check where
//! they find it to be BGZF, not in any one decoder, so that it does not depend on
//! which decoder reads the blocks:
//!
//! - an input read in order is wrapped by [`require_eof_marker`], which looks at
//!   the bytes that end the stream and fails the read that reaches the end;
//! - a regular file read positionally is checked once when it is opened
//!   (`check_file_eof_marker`, from
//!   [`open_seekable_bgzf`](crate::pread::open_seekable_bgzf)), before any of it
//!   is read.
//!
//! Both end in `missing_eof_marker`, the one place that says what a missing
//! marker means.
//!
//! The error is reported only for an input whose bytes ran out. A reader that
//! stops early, because the run was cancelled or its output was closed, never
//! reaches the end of its input and so reports nothing.
//!
//! A stream can also report its own truncation, as a gzip decoder does for a
//! member that stops short, with an error of kind
//! [`io::ErrorKind::UnexpectedEof`]. The noodles BGZF and BAM readers take that
//! kind, from the stream below them, for the end of the stream, and would read
//! such an input as complete. [`fail_on_truncation`] gives the error a kind they
//! pass on; [`require_eof_marker`] does the same for the stream it wraps.
//!
//! Not every BGZF stream comes through here.
//! [`classify_stream`](crate::sam_input::classify_stream) leaves the marker to
//! its caller, and BGZF-compressed FASTQ and an aligner's BGZF output are read by
//! code that does not check for it.

use std::io::{self, Read};

use fgumi_bgzf::BGZF_EOF;

use crate::pread::PositionalSource;

/// Length of the BGZF end-of-file marker.
const MARKER_LEN: usize = BGZF_EOF.len();

/// What the error for an input with no BGZF end-of-file marker says after the
/// input's name. It does not say that records are lost, which the missing marker
/// cannot show, and it says what to do with a file that is complete.
const MISSING_EOF_MARKER: &str = "no BGZF end-of-file marker, so the input may be truncated; \
     if it is complete, rewrite it with `samtools view -b` to add the marker";

/// The error for the input named `label`, which has no BGZF end-of-file marker.
///
/// Its kind is [`io::ErrorKind::InvalidData`], not `UnexpectedEof`: the noodles
/// BGZF and BAM readers take an `UnexpectedEof` from the stream below them for
/// the end of the stream, which would turn this error back into the silent
/// success it exists to prevent.
fn missing_eof_marker(label: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, format!("{label}: {MISSING_EOF_MARKER}"))
}

/// `error`, unless it says that the stream named `label` ended early
/// ([`io::ErrorKind::UnexpectedEof`]): that becomes an `InvalidData` error naming
/// the stream, for the reason given on [`missing_eof_marker`].
fn not_a_clean_end(label: &str, error: io::Error) -> io::Error {
    if error.kind() == io::ErrorKind::UnexpectedEof {
        let message = format!("{label}: the input ends before it is complete: {error}");
        io::Error::new(io::ErrorKind::InvalidData, message)
    } else {
        error
    }
}

/// Read `reader` unchanged, except that an error saying it ended early
/// ([`io::ErrorKind::UnexpectedEof`]) is given the kind `InvalidData` and names
/// the input `label`.
///
/// Wrap a stream that reports its own truncation, such as a gzip decoder, before
/// a noodles BGZF or BAM reader reads it: those readers take `UnexpectedEof`
/// from the stream below them for a clean end, and would read a truncated input
/// as a complete one.
pub fn fail_on_truncation<R: Read + Send + 'static>(
    reader: R,
    label: String,
) -> impl Read + Send + 'static {
    TruncationCheck { inner: reader, label }
}

/// See [`fail_on_truncation`].
struct TruncationCheck<R> {
    inner: R,
    label: String,
}

impl<R: Read> Read for TruncationCheck<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.inner.read(buf).map_err(|error| not_a_clean_end(&self.label, error))
    }
}

/// Check that the `len` bytes of `source`, the input named `label`, end with the
/// BGZF end-of-file marker. A source shorter than the marker does not.
///
/// # Errors
///
/// The missing-marker error if they do not, or the error from reading the end
/// of `source`.
pub(crate) fn check_file_eof_marker<S: PositionalSource + ?Sized>(
    source: &S,
    len: u64,
    label: &str,
) -> io::Result<()> {
    let Some(offset) = len.checked_sub(MARKER_LEN as u64) else {
        return Err(missing_eof_marker(label));
    };
    let mut tail = [0u8; MARKER_LEN];
    crate::pread::read_at_exact(source, &mut tail, offset)?;
    if tail == BGZF_EOF { Ok(()) } else { Err(missing_eof_marker(label)) }
}

/// Read the BGZF stream `reader` unchanged, and fail the read that reaches its
/// end, naming it `label`, if the stream did not end with the end-of-file
/// marker. An error from `reader` saying that it ended early is reported as
/// [`fail_on_truncation`] reports it.
///
/// A reader dropped before the end of its stream reports nothing.
pub fn require_eof_marker<R: Read + Send + 'static>(
    reader: R,
    label: String,
) -> impl Read + Send + 'static {
    EofMarkerCheck::new(reader, label)
}

/// Passes a BGZF byte stream through, and fails at the end of the stream if its
/// last bytes are not the end-of-file marker.
///
/// Only the end of the stream counts: a marker followed by further blocks, as a
/// multithreaded writer leaves between segments, is not an end.
struct EofMarkerCheck<R> {
    inner: R,
    /// What the error calls the stream.
    label: String,
    /// The last [`MARKER_LEN`] bytes read, oldest first, zero-filled until that
    /// many have been read. The marker starts with a non-zero byte, so a partly
    /// filled tail never equals it.
    tail: [u8; MARKER_LEN],
}

impl<R> EofMarkerCheck<R> {
    fn new(inner: R, label: String) -> Self {
        Self { inner, label, tail: [0; MARKER_LEN] }
    }

    /// Record `bytes` as the newest bytes of the stream.
    fn remember(&mut self, bytes: &[u8]) {
        let kept = bytes.len().min(MARKER_LEN);
        self.tail.copy_within(kept.., 0);
        self.tail[MARKER_LEN - kept..].copy_from_slice(&bytes[bytes.len() - kept..]);
    }
}

impl<R: Read> Read for EofMarkerCheck<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        // A zero-length read returns zero bytes from any stream, so it says
        // nothing about where this one ends.
        if buf.is_empty() {
            return Ok(0);
        }
        let count = self.inner.read(buf).map_err(|error| not_a_clean_end(&self.label, error))?;
        if count > 0 {
            self.remember(&buf[..count]);
        } else if self.tail != BGZF_EOF {
            // Every read at the end fails, not only the first: a reader that
            // tried again must not then see a clean end.
            return Err(missing_eof_marker(&self.label));
        }
        Ok(count)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;
    use std::io::Cursor;

    /// Whether `error` is the one for an input with no end-of-file marker.
    fn is_missing_eof_marker(error: &io::Error) -> bool {
        error.kind() == io::ErrorKind::InvalidData
            && error.to_string().ends_with(MISSING_EOF_MARKER)
    }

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

    /// Read `reader` to its end, returning the bytes read and how the read ended.
    fn read_all(reader: &mut impl Read) -> (Vec<u8>, io::Result<()>) {
        let mut bytes = Vec::new();
        let ended = reader.read_to_end(&mut bytes).map(|_| ());
        (bytes, ended)
    }

    /// Only the block that ends the stream decides, however the bytes arrive:
    /// a marker between two data blocks does not count, and one read a few
    /// bytes at a time still does. Every byte is passed on before the end fails.
    #[rstest]
    #[case::ends_with_marker(&[false, true], false)]
    #[case::no_marker(&[false, false], true)]
    #[case::marker_only_in_the_middle(&[false, true, false], true)]
    #[case::two_trailing_markers(&[false, true, true], false)]
    #[case::marker_only(&[true], false)]
    #[case::empty_stream(&[], true)]
    fn fails_a_stream_that_does_not_end_with_the_marker(
        #[case] is_marker: &[bool],
        #[case] expected_missing: bool,
        #[values(1, 7, 27, 28, 29, 4096)] step: usize,
    ) {
        let stream = stream_of(is_marker);
        let source = Trickle { bytes: Cursor::new(stream.clone()), step };
        let mut checked = EofMarkerCheck::new(source, "in.bam".to_string());

        let (read_back, ended) = read_all(&mut checked);
        // A reader that tries again at the end must get the same answer.
        let again = checked.read(&mut [0u8; 8]);

        assert_eq!(read_back, stream, "the bytes pass through unchanged");
        for end in [ended, again.map(|_| ())] {
            assert_eq!(end.as_ref().is_err_and(is_missing_eof_marker), expected_missing, "{end:?}");
            assert_eq!(end.is_ok(), !expected_missing);
        }
    }

    /// A stream shorter than a marker cannot end with one.
    #[test]
    fn fails_a_stream_shorter_than_a_marker() {
        let source = Cursor::new(BGZF_EOF[1..].to_vec());
        let mut checked = EofMarkerCheck::new(source, "in.bam".to_string());
        let (_, ended) = read_all(&mut checked);
        assert!(ended.is_err_and(|error| is_missing_eof_marker(&error)));
    }

    /// A zero-length read is not the end of the stream, so it must not fail
    /// before the marker has been read.
    #[test]
    fn a_zero_length_read_is_not_the_end_of_the_stream() {
        let source = Cursor::new(stream_of(&[false, false]));
        let mut checked = EofMarkerCheck::new(source, "in.bam".to_string());
        assert_eq!(checked.read(&mut []).expect("zero-length read"), 0);
    }

    /// A reader that stops before the end of its stream has not seen where it
    /// ends, so nothing it read failed. Catches: a cancelled run, or one whose
    /// output was closed, reported as a truncated input.
    #[test]
    fn a_stream_not_read_to_its_end_does_not_fail() {
        let stream = stream_of(&[false, false]);
        let mut checked = EofMarkerCheck::new(Cursor::new(stream.clone()), "in.bam".to_string());
        let mut all_but_the_end = vec![0u8; stream.len()];
        checked.read_exact(&mut all_but_the_end).expect("every byte is read without an error");
        assert_eq!(all_but_the_end, stream);
    }

    #[rstest]
    #[case::ends_with_marker(&[false, true], true)]
    #[case::no_marker(&[false, false], false)]
    #[case::marker_only_in_the_middle(&[false, true, false], false)]
    #[case::marker_only(&[true], true)]
    #[case::empty(&[], false)]
    fn check_file_eof_marker_looks_at_the_last_block(
        #[case] is_marker: &[bool],
        #[case] expected: bool,
    ) {
        let source = crate::pread::test_sources::MemSource::new(stream_of(is_marker));
        let len = source.byte_len().expect("length");
        let checked = check_file_eof_marker(&source, len, "in.bam");
        assert_eq!(checked.is_ok(), expected);
        assert_eq!(checked.is_err_and(|error| is_missing_eof_marker(&error)), !expected);
    }

    #[test]
    fn file_shorter_than_a_marker_does_not_end_with_one() {
        let source = crate::pread::test_sources::MemSource::new(BGZF_EOF[1..].to_vec());
        let len = source.byte_len().expect("length");
        let error = check_file_eof_marker(&source, len, "in.bam").expect_err("no marker");
        assert!(is_missing_eof_marker(&error));
    }

    /// The error names the input, does not claim that records are lost, and
    /// says what to do with a complete file. Its kind is not `UnexpectedEof`,
    /// which the noodles readers take for the end of a stream.
    #[test]
    fn the_error_says_which_input_and_what_to_do() {
        let error = missing_eof_marker("reads/in.bam");
        assert_eq!(
            error.to_string(),
            "reads/in.bam: no BGZF end-of-file marker, so the input may be truncated; if it is \
             complete, rewrite it with `samtools view -b` to add the marker"
        );
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
    }

    /// Yields `bytes`, then fails every read with an error of `kind`, as a gzip
    /// decoder does when its member stops short.
    struct EndsWith {
        bytes: Cursor<Vec<u8>>,
        kind: io::ErrorKind,
    }

    impl Read for EndsWith {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            match self.bytes.read(buf)? {
                0 => Err(io::Error::new(self.kind, "incomplete deflate stream")),
                count => Ok(count),
            }
        }
    }

    /// A stream that reports its own truncation part-way into a block header is
    /// read by the noodles BGZF reader as ending cleanly before that block.
    /// Through either adapter it fails instead, naming the input and keeping the
    /// cause. Catches: a truncated gzip-wrapped BAM read as a complete one.
    #[rstest]
    #[case::at_a_block_boundary(0)]
    #[case::three_bytes_into_a_header(3)]
    #[case::seventeen_bytes_into_a_header(17)]
    fn a_stream_that_reports_its_truncation_is_not_read_as_complete(
        #[case] into_header: usize,
        #[values(true, false)] marker_checked: bool,
    ) {
        let mut bytes = stream_of(&[false, false]);
        bytes.extend_from_slice(&data_block()[..into_header]);
        let cut =
            || EndsWith { bytes: Cursor::new(bytes.clone()), kind: io::ErrorKind::UnexpectedEof };

        // What the adapters are for: without one, noodles reads the cut stream
        // to a clean end.
        let (payload, ended) = read_all(&mut noodles::bgzf::io::Reader::new(cut()));
        assert!(ended.is_ok(), "noodles no longer takes `UnexpectedEof` for a clean end");
        assert_eq!(payload, b"payloadpayload");

        let checked: Box<dyn Read> = if marker_checked {
            Box::new(require_eof_marker(cut(), "in.bam".to_string()))
        } else {
            Box::new(fail_on_truncation(cut(), "in.bam".to_string()))
        };
        let (_, ended) = read_all(&mut noodles::bgzf::io::Reader::new(checked));
        let error = ended.expect_err("a truncated stream is an error");
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert_eq!(
            error.to_string(),
            "in.bam: the input ends before it is complete: incomplete deflate stream"
        );
    }

    /// Any other error from the stream is passed on as it is.
    #[rstest]
    fn another_error_from_the_stream_is_passed_on(#[values(true, false)] marker_checked: bool) {
        let fails =
            EndsWith { bytes: Cursor::new(Vec::new()), kind: io::ErrorKind::PermissionDenied };
        let mut checked: Box<dyn Read> = if marker_checked {
            Box::new(require_eof_marker(fails, "in.bam".to_string()))
        } else {
            Box::new(fail_on_truncation(fails, "in.bam".to_string()))
        };
        let error = checked.read(&mut [0u8; 8]).expect_err("the stream fails");
        assert_eq!(error.kind(), io::ErrorKind::PermissionDenied);
        assert_eq!(error.to_string(), "incomplete deflate stream");
    }

    /// The noodles BGZF reader, reading through the check, reports the missing
    /// marker instead of ending as if the stream were complete. Catches: an
    /// error kind that reader swallows (`UnexpectedEof`).
    #[rstest]
    #[case::ends_with_marker(&[false, true], false)]
    #[case::no_marker(&[false, false], true)]
    fn the_noodles_bgzf_reader_reports_the_missing_marker(
        #[case] is_marker: &[bool],
        #[case] expected_missing: bool,
    ) {
        let checked = require_eof_marker(Cursor::new(stream_of(is_marker)), "in.bam".to_string());
        let mut bgzf = noodles::bgzf::io::Reader::new(checked);
        let (payload, ended) = read_all(&mut bgzf);
        assert_eq!(ended.is_err_and(|error| is_missing_eof_marker(&error)), expected_missing);
        if !expected_missing {
            assert_eq!(payload, b"payload");
        }
    }
}

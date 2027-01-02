//! Transparent support for uncompressed SAM and plain-gzip input.
//!
//! Every fgumi reader factory is a BGZF reader: the single-threaded fast
//! paths hand out raw BAM record bytes, and the multi-threaded pipelines hand
//! out a compressed byte stream that downstream stages BGZF-decode
//! themselves. Teaching each of those consumers to accept a second, text
//! record source would mean a second orchestration per command — the exact
//! kind of split that lets one input format work under one flag and not
//! another.
//!
//! Instead this module normalizes at the boundary: SAM text is parsed and
//! re-encoded on the fly into the BGZF byte stream the consumers already
//! expect, so `-i in.sam` and `-i in.bam` are the same stream by the time any
//! consumer sees them. The transcode uses [`CompressionLevel::NONE`] — the
//! bytes are decoded again a few microseconds later in the same process, so
//! there is nothing to gain from deflating them.
//!
//! Detection is by content, never by file extension (see [`crate::format`]), so
//! a misnamed `reads.bam` holding SAM text and a `reads.sam` holding BGZF both
//! read correctly.
//!
//! Plain gzip lands here for the same reason: it is decompressed once at the
//! boundary and re-classified, so a `gzip`-compressed SAM or BAM reads like any
//! other input while the rest of the pipeline still sees only BGZF. That also
//! covers a gzip member whose BGZF framing fgumi's own decoders cannot read (see
//! [`fgumi_bgzf::header`]) — a spec-complete gzip reader handles the framing they
//! reject, and whatever comes out is re-framed. What it costs is block-parallel
//! decode: gzip is one deflate stream, so `--threads` stops helping on the read
//! side, which is warned about per input rather than left as a silent cliff.
//!
//! A multi-input sort converts its inputs on its own worker pool instead, so it
//! stops at [`classify_stream`] and [`read_sam_header`].

use anyhow::{Context, Result, bail};
use noodles::sam;
use noodles::sam::alignment::io::Write as _;
use noodles_bgzf::io::writer::CompressionLevel;
use std::io::{self, BufReader, Read, Write};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

use crate::format::{FORMAT_PREFIX_LEN, InputFormat, classify_input};
use crate::reader::ChainedReader;
use flate2::read::MultiGzDecoder;

/// Read buffer wrapped around SAM text input. SAM is line-oriented and much
/// larger than the equivalent BAM, so it is read in big gulps.
const SAM_READ_BUFFER_SIZE: usize = 2 * 1024 * 1024;

/// Upper bound on how many SAM records are transcoded per refill of the output
/// buffer.
///
/// The BGZF encoder emits nothing until a block fills, so a refill stops at the
/// first emitted bytes and only falls back on this bound while the encoder is
/// still filling its first block. That keeps the number of round trips through
/// [`Read::read`] small for short reads without letting long reads — where a
/// single record can be hundreds of kilobytes — stage a whole batch before any
/// byte is handed back.
const RECORDS_PER_BATCH: usize = 1024;

/// A byte sink shared between the BGZF encoder and the reader draining it.
///
/// [`Arc`]/[`Mutex`] rather than [`std::rc::Rc`]/[`std::cell::RefCell`]
/// because the resulting stream is handed out as `Box<dyn Read + Send>`. The
/// lock is uncontended: the encoder and the drain both run inside
/// [`Read::read`], so whichever thread is driving the stream holds both sides.
/// Which thread that is varies — the caller's under a single-threaded reader,
/// a `MultithreadedReader` worker under `--threads > 1`, the `fgumi-prefetch`
/// thread under `--async-reader` — but there is only ever one of them.
#[derive(Clone, Default)]
struct SharedBuffer {
    bytes: Arc<Mutex<Vec<u8>>>,
    /// Mirrors `bytes.len()`, so [`SharedBuffer::is_empty`] — which
    /// `transcode_batch` calls once per record — is an atomic load rather than a
    /// mutex acquisition. An uncontended lock is only ~10-20ns, but at a billion
    /// records that is ~10-20 seconds spent asking a question the encoder
    /// already knows the answer to.
    ///
    /// Every mutation of `bytes` must update this in the same critical section;
    /// the `debug_assert!`s below fail loudly if the two ever drift.
    len: Arc<AtomicUsize>,
}

impl SharedBuffer {
    /// Whether the encoder has yet to emit any bytes.
    ///
    /// Read with `Acquire` against the `Release` stores in [`Self::write`] and
    /// [`Self::swap_into`], so a reader that observes a non-zero length also
    /// observes the bytes behind it. The answer is only a hint either way — a
    /// stale `true` transcodes one more record, a stale `false` produces an
    /// empty batch the caller's refill loop retries — but the ordering keeps it
    /// from being a data race in the handoff between reader threads.
    fn is_empty(&self) -> bool {
        self.len.load(Ordering::Acquire) == 0
    }

    /// Exchange the encoder's buffer with `other`, leaving the encoder holding
    /// `other`'s (drained) allocation.
    ///
    /// A swap rather than a take so neither buffer is reallocated: `take` would
    /// leave the sink at zero capacity, forcing it to regrow across the ~14
    /// writes the BGZF encoder issues per block.
    fn swap_into(&self, other: &mut Vec<u8>) {
        let mut guard = self.bytes.lock().expect("SAM transcode buffer mutex poisoned");
        debug_assert_eq!(guard.len(), self.len.load(Ordering::Relaxed), "sink length drifted");
        std::mem::swap(&mut *guard, other);
        self.len.store(guard.len(), Ordering::Release);
    }
}

impl Write for SharedBuffer {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut guard = self.bytes.lock().expect("SAM transcode buffer mutex poisoned");
        debug_assert_eq!(guard.len(), self.len.load(Ordering::Relaxed), "sink length drifted");
        guard.extend_from_slice(buf);
        self.len.store(guard.len(), Ordering::Release);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// Where the transcode has got to.
enum Stage {
    /// The BAM header has not been emitted yet.
    Header,
    /// Records are being transcoded.
    Records,
    /// The input is exhausted and the BGZF EOF block has been written.
    Done,
}

/// Presents an uncompressed SAM stream as the BGZF-compressed BAM byte stream
/// that fgumi's readers consume.
///
/// Records are pulled from the SAM parser only as the consumer reads, so a
/// SAM file is streamed rather than materialized.
pub struct SamToBamStream<R> {
    reader: sam::io::Reader<BufReader<R>>,
    header: sam::Header,
    writer: noodles::bam::io::Writer<noodles_bgzf::io::Writer<SharedBuffer>>,
    sink: SharedBuffer,
    /// Encoded bytes not yet handed to the consumer.
    staged: Vec<u8>,
    /// Read cursor into `staged`.
    offset: usize,
    /// Reused across records. `read_record` clears and refills it, so keeping it
    /// here preserves its capacity; a fresh `Record` per call would regrow the
    /// buffer every time. On long reads `produce` runs once per record, so that
    /// regrowth would be per record rather than per block.
    scratch: sam::Record,
    stage: Stage,
}

impl<R: Read> SamToBamStream<R> {
    /// Parse the SAM header from `inner` and prepare the transcode.
    ///
    /// # Errors
    ///
    /// Returns an error if the SAM header cannot be parsed.
    pub fn new(inner: R) -> Result<Self> {
        let mut reader =
            sam::io::Reader::new(BufReader::with_capacity(SAM_READ_BUFFER_SIZE, inner));
        let header = reader.read_header().context("Failed to parse SAM header")?;

        let sink = SharedBuffer::default();
        let bgzf = noodles_bgzf::io::writer::Builder::default()
            .set_compression_level(CompressionLevel::NONE)
            .build_from_writer(sink.clone());

        Ok(Self {
            reader,
            header,
            writer: noodles::bam::io::Writer::from(bgzf),
            sink,
            staged: Vec::new(),
            offset: 0,
            scratch: sam::Record::default(),
            stage: Stage::Header,
        })
    }

    /// Read one SAM record, labelling a parse failure as a record failure.
    ///
    /// The consumer sees this stream as a BAM byte stream and wraps whatever it
    /// gets in its own context, so without this the raw noodles message
    /// (`unexpected EOL`) would be the only clue that the fault was in a
    /// record rather than in the framing around it.
    fn read_sam_record(&mut self, record: &mut sam::Record) -> io::Result<usize> {
        self.reader
            .read_record(record)
            .map_err(|e| io::Error::new(e.kind(), format!("Failed to parse SAM record: {e}")))
    }

    /// Advance the transcode by one unit of work and stage whatever the BGZF
    /// encoder emitted.
    fn produce(&mut self) -> io::Result<()> {
        match self.stage {
            Stage::Header => {
                self.writer.write_header(&self.header)?;
                // Seal the header into its own BGZF block. Without this the
                // encoder emits nothing until a block fills, so the consumer's
                // `read_header()` keeps pulling and ends up transcoding
                // records — and a malformed record then surfaces as a *header*
                // failure, pointing whoever reads the error at the wrong end
                // of the file. Costs one short block per stream.
                self.writer.get_mut().flush()?;
                self.stage = Stage::Records;
            }
            Stage::Records => {
                // Moved out so `self` stays borrowable inside the loop; put back
                // below so the allocation survives to the next call.
                let mut record = std::mem::take(&mut self.scratch);
                let result = self.transcode_batch(&mut record);
                self.scratch = record;
                result?;
            }
            Stage::Done => {}
        }

        self.stage_encoded();

        Ok(())
    }

    /// Transcode up to [`RECORDS_PER_BATCH`] records into the BGZF encoder,
    /// stopping early once the encoder has emitted a block.
    fn transcode_batch(&mut self, record: &mut sam::Record) -> io::Result<()> {
        for _ in 0..RECORDS_PER_BATCH {
            if self.read_sam_record(record)? == 0 {
                // try_finish flushes the trailing partial block and writes the
                // BGZF EOF block, so the transcoded stream is a complete BAM
                // rather than one that trips truncated-file checks.
                self.writer.try_finish()?;
                self.stage = Stage::Done;
                break;
            }
            self.writer.write_alignment_record(&self.header, record)?;
            // Once a block has been emitted there are bytes to hand back, and
            // transcoding further records would only stage output the consumer
            // has not asked for.
            if !self.sink.is_empty() {
                break;
            }
        }
        Ok(())
    }

    /// Move whatever the encoder emitted into the staging buffer.
    ///
    /// `produce` is only ever called from `read` with the staging buffer already
    /// drained, so this swaps rather than appends: the sink hands its allocation
    /// to `staged` and inherits the drained one, which keeps both buffers warm
    /// and copies nothing.
    fn stage_encoded(&mut self) {
        debug_assert!(
            self.offset >= self.staged.len(),
            "produce() ran with {} unread staged bytes; clearing here would drop them",
            self.staged.len() - self.offset
        );
        self.staged.clear();
        self.offset = 0;
        self.sink.swap_into(&mut self.staged);
    }
}

impl<R: Read> Read for SamToBamStream<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        // A zero-length request leaves the staging buffer drained, which the
        // refill loop below would read as "transcode more" — encoding a whole
        // BGZF block to satisfy a request for nothing. Nothing is lost without
        // the guard (`offset` does not advance), but the work is wasted, and
        // `ChainedReader::read` guards the same way at the same point in the
        // same chain.
        if buf.is_empty() {
            return Ok(0);
        }

        while self.offset >= self.staged.len() {
            if matches!(self.stage, Stage::Done) {
                return Ok(0);
            }
            self.produce()?;
        }

        let n = (&self.staged[self.offset..]).read(buf)?;
        self.offset += n;
        Ok(n)
    }
}

/// BAM's magic bytes, which begin the unframed byte stream inside a BAM file.
const BAM_MAGIC: &[u8; 4] = b"BAM\x01";

/// How much of an unframed BAM stream to pull per `produce` call.
///
/// This is a read granularity, not a block size: BGZF blocking is the writer's
/// job, and it stages up to its own `MAX_BUF_SIZE` (~64 KiB — one block's ISIZE
/// less the gzip and deflate overheads) before emitting anything. So chunks and
/// blocks deliberately do not line up — at 32 KiB the first chunk emits no block
/// at all and the second one is split across the boundary. Sizing this to match a
/// block would buy nothing, since the writer would still choose its own cut
/// points; what it does buy is amortizing the read over a useful span while
/// keeping one reusable scratch buffer small.
const REFRAME_CHUNK_SIZE: usize = 32 * 1024;

/// Wraps a raw, unframed BAM byte stream in BGZF framing.
///
/// BAM is BGZF-framed by definition, but a BAM that has been through a
/// spec-complete gzip decompressor comes out as the naked byte stream — that is
/// what `gzip -dc reads.bam` produces, and what a BGZF member whose framing fgumi
/// cannot read decompresses to. The bytes are a perfectly good BAM; only the
/// framing is missing, and every consumer downstream reads BGZF.
///
/// So this re-frames rather than parses: the bytes are copied into a BGZF writer
/// and served back out, with no record decoding anywhere. [`CompressionLevel::NONE`]
/// for the same reason [`SamToBamStream`] uses it — the blocks are decoded again
/// microseconds later in the same process.
struct BgzfFramer<R> {
    /// The unframed BAM byte stream.
    inner: R,
    /// Encoder writing BGZF blocks into `sink`.
    writer: noodles_bgzf::io::Writer<SharedBuffer>,
    /// Where the encoder's bytes land.
    sink: SharedBuffer,
    /// Framed bytes not yet handed to the caller.
    staged: Vec<u8>,
    /// How much of `staged` has been handed over.
    offset: usize,
    /// Whether `inner` has been read to the end and the writer finished.
    done: bool,
    /// Scratch for one chunk of `inner`, reused across `produce` calls.
    ///
    /// Held as a field rather than a local so a stream of `n` chunks does not
    /// allocate and zero-fill `n` separate `REFRAME_CHUNK_SIZE` buffers — the
    /// same reason [`SamToBamStream`] keeps its scratch buffers as fields.
    chunk: Vec<u8>,
}

impl<R: Read> BgzfFramer<R> {
    /// Wrap `inner`, which must be a raw BAM byte stream.
    fn new(inner: R) -> Self {
        let sink = SharedBuffer::default();
        let writer = noodles_bgzf::io::writer::Builder::default()
            .set_compression_level(CompressionLevel::NONE)
            .build_from_writer(sink.clone());
        Self {
            inner,
            writer,
            sink,
            staged: Vec::new(),
            offset: 0,
            done: false,
            chunk: vec![0u8; REFRAME_CHUNK_SIZE],
        }
    }

    /// Frame the next chunk, or finish the stream at end of input.
    fn produce(&mut self) -> io::Result<()> {
        let filled = crate::reader::read_prefix(&mut self.inner, &mut self.chunk)?;
        if filled == 0 {
            // `try_finish` writes the BGZF EOF block, which consumers require.
            self.writer.try_finish()?;
            self.done = true;
        } else {
            self.writer.write_all(&self.chunk[..filled])?;
        }

        // Same drop-guard as `SamToBamStream::stage_encoded`, for the same reason:
        // `read` only calls `produce` with the staging buffer drained, and the
        // `clear` below would silently discard anything still unread if that ever
        // stopped holding.
        debug_assert!(
            self.offset >= self.staged.len(),
            "produce() ran with {} unread staged bytes; clearing here would drop them",
            self.staged.len() - self.offset
        );
        self.staged.clear();
        self.offset = 0;
        self.sink.swap_into(&mut self.staged);
        Ok(())
    }
}

impl<R: Read> Read for BgzfFramer<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        // Same guard, same reason, same point in the chain as
        // `SamToBamStream::read`: without it a zero-length request satisfies the
        // refill condition below and drives a whole chunk through the BGZF encoder
        // to produce nothing. Nothing is lost either way (`offset` does not
        // advance), but the work is wasted.
        if buf.is_empty() {
            return Ok(0);
        }

        while self.offset >= self.staged.len() {
            if self.done {
                return Ok(0);
            }
            self.produce()?;
        }

        let n = (&self.staged[self.offset..]).read(buf)?;
        self.offset += n;
        Ok(n)
    }
}

/// Consume up to [`FORMAT_PREFIX_LEN`] bytes from `reader`.
///
/// Returns fewer bytes only at end of input. The bytes are returned rather
/// than pushed back so the caller can replay them via [`ChainedReader`] —
/// `reader` may be a pipe, which cannot be rewound or reopened.
fn read_format_prefix<R: Read>(reader: &mut R) -> io::Result<Vec<u8>> {
    let mut prefix = [0u8; FORMAT_PREFIX_LEN];
    let filled = crate::reader::read_prefix(reader, &mut prefix)?;
    Ok(prefix[..filled].to_vec())
}

/// Whether `path` names a pipe-like input rather than a seekable regular file.
///
/// Covers the forms a producer is fed to fgumi through: stdin (`-`,
/// `/dev/stdin`), process substitution (`<(cmd)`, which the shell expands to
/// `/dev/fd/N` — Linux also exposes `/proc/self/fd/N`), and named FIFOs
/// (`mkfifo`). For all of these an empty stream means the producer wrote
/// nothing, which is worth distinguishing from a genuinely empty file. `stat`
/// on a FIFO does not open it, so this never blocks on a writer.
fn input_is_pipe_like(path: &Path) -> bool {
    if crate::paths::is_stdin_path(path) {
        return true;
    }
    // Prefer the resolved file type over the pathname. A descriptor path like
    // `/dev/fd/N` or `/proc/self/fd/N` can name *any* open file, including a
    // plain regular file (`exec 3< empty.bam; fgumi ... /dev/fd/3`), so keying
    // off the prefix alone would misreport an empty regular file as an upstream
    // pipe failure. A FIFO is always pipe-like; a regular file never is. Only
    // when the type is inconclusive — an unusual object such as a socket, or a
    // metadata failure (e.g. a `/dev/fd/N` whose N is not open in this process)
    // — do we fall back to the descriptor-path heuristic.
    #[cfg(unix)]
    {
        use std::os::unix::fs::FileTypeExt;
        if let Ok(md) = std::fs::metadata(path) {
            let file_type = md.file_type();
            if file_type.is_fifo() {
                return true;
            }
            if file_type.is_file() {
                return false;
            }
        }
    }
    let s = path.to_string_lossy();
    s.starts_with("/dev/fd/") || s.starts_with("/proc/self/fd/")
}

/// Build the error for input that yielded no records, tailored to the source.
///
/// For a regular file, an empty input is a plain user error and `empty_desc`
/// names it (`"Input is empty"`, `"Input is an empty gzip member"`). For a
/// pipe-like source ([`input_is_pipe_like`]: stdin, `/dev/fd/*` process
/// substitution, a FIFO), an empty stream almost always means an *upstream*
/// stage in the pipeline exited before writing — a crash, an OOM kill, a
/// `set -o pipefail` abort — not a genuinely empty file. There the reader that
/// hit EOF is the messenger, not the cause, so point diagnosis back upstream
/// rather than reporting a misleading "empty input".
fn empty_input_error(path: &Path, empty_desc: &str) -> anyhow::Error {
    if input_is_pipe_like(path) {
        anyhow::anyhow!(
            "No records read from {} (expected BAM or SAM records): the input stream \
             closed before any records arrived. In a pipe this usually means an upstream \
             stage exited or was killed (for example, out-of-memory) before writing — \
             check the exit status and logs of the command feeding this one.",
            path.display()
        )
    } else {
        anyhow::anyhow!("{}: {} (expected BAM or SAM records)", empty_desc, path.display())
    }
}

/// Whether `prefix` begins an unframed BAM byte stream (`BAM\x01`): what a BAM
/// becomes after a spec-complete gzip decompressor strips its BGZF framing.
#[must_use]
pub fn is_unframed_bam(prefix: &[u8]) -> bool {
    prefix.starts_with(BAM_MAGIC)
}

/// Re-frame an unframed BAM byte stream (see [`is_unframed_bam`]) as BGZF,
/// copying the bytes without decoding any record.
pub fn frame_unframed_bam<R: Read + Send + 'static>(reader: R) -> Box<dyn Read + Send> {
    Box::new(BgzfFramer::new(reader))
}

/// An alignment input by what it holds, any plain gzip layer around it removed.
/// Every reader starts at the input's first byte.
pub enum AlignmentStream {
    /// BGZF blocks, taken to be a BAM's.
    Bgzf(Box<dyn Read + Send>),
    /// BAM bytes without BGZF framing (see [`is_unframed_bam`]).
    UnframedBam(Box<dyn Read + Send>),
    /// Text, taken to be SAM until [`read_sam_header`] says otherwise.
    Text(Box<dyn Read + Send>),
    /// CRAM.
    Cram(Box<dyn Read + Send>),
}

/// Read and check the header of SAM text. Returns the header and the text after it.
///
/// `path` is used only to describe the input in errors.
///
/// # Errors
///
/// Returns an error if the header cannot be parsed or is absent: a SAM header
/// parse consumes only lines beginning with `@`, so arbitrary text would
/// otherwise pass for a SAM without reference sequences.
pub fn read_sam_header(
    text: Box<dyn Read + Send>,
    path: &Path,
) -> Result<(sam::Header, Box<dyn Read + Send>)> {
    let mut reader = sam::io::Reader::new(BufReader::with_capacity(SAM_READ_BUFFER_SIZE, text));
    let header = reader
        .read_header()
        .context("Failed to parse SAM header")
        .with_context(|| format!("Failed to read SAM input: {}", path.display()))?;
    require_sam_header(&header, path)?;
    Ok((header, Box::new(reader.into_inner())))
}

fn require_sam_header(header: &sam::Header, path: &Path) -> Result<()> {
    if header.is_empty() {
        bail!(
            "Input is neither BAM nor SAM: {} (no SAM header found; SAM input must begin \
             with an `@` header line)",
            path.display()
        );
    }
    Ok(())
}

/// Normalize `reader` to a BGZF byte stream, whatever it arrived as.
///
/// BGZF passes through; SAM text is transcoded; plain gzip is decompressed once
/// and then handled as whichever of those it turns out to wrap, including an
/// unframed BAM byte stream, which is re-framed rather than parsed.
///
/// `path` is used only to describe the input in errors and warnings.
///
/// The magic bytes are consumed from `reader` and replayed, so this is safe
/// for non-seekable inputs (stdin, FIFOs) and never reopens `path`.
///
/// A BGZF input that turns out not to end with the BGZF end-of-file marker
/// fails the read that reaches its end (see [`crate::eof_marker`]), whether it
/// arrives bare or inside a gzip member. SAM, CRAM and BAM bytes without BGZF
/// framing have no such marker and are not checked. A gzip member that stops
/// short fails the read that reaches the cut, whatever it holds.
///
/// # Errors
///
/// Returns an error if the input is empty, decompresses to an empty gzip member,
/// is gzip-compressed more than once, or is text whose SAM header cannot be
/// parsed (or is absent). For an empty input the message depends on the source
/// (see `empty_input_error`): a regular file reports "empty input", while a
/// pipe-like source points at a likely upstream failure instead.
pub fn normalize_to_bgzf(
    reader: Box<dyn Read + Send>,
    path: &Path,
) -> Result<Box<dyn Read + Send>> {
    // The stream this returns is read by noodles BGZF readers, which take an
    // `UnexpectedEof` error from it for a clean end. Neither transcoder below
    // may pass one on from a record that stops short.
    let checked = |stream: Box<dyn Read + Send>| -> Box<dyn Read + Send> {
        Box::new(crate::eof_marker::fail_on_truncation(stream, crate::input_label(path)))
    };
    let text = match classify_stream(reader, path)? {
        AlignmentStream::Bgzf(reader) => {
            return Ok(Box::new(crate::eof_marker::require_eof_marker(
                reader,
                crate::input_label(path),
            )));
        }
        AlignmentStream::UnframedBam(reader) => return Ok(checked(frame_unframed_bam(reader))),
        AlignmentStream::Cram(reader) => return open_cram(reader, path),
        AlignmentStream::Text(reader) => reader,
    };
    let sam = SamToBamStream::new(text)
        .with_context(|| format!("Failed to read SAM input: {}", path.display()))?;
    // Left alone, a truncated or wrong-format file would transcode into a
    // valid-looking BAM with no reference sequences at all.
    require_sam_header(&sam.header, path)?;
    Ok(checked(Box::new(sam)))
}

/// Find out what `reader` holds, decompressing it if it is plain gzip.
///
/// `path` and the replay of consumed bytes are as for [`normalize_to_bgzf`].
///
/// Unlike [`normalize_to_bgzf`], this does not check a BGZF input for the BGZF
/// end-of-file marker. A caller that reads [`AlignmentStream::Bgzf`] to its end
/// wraps the reader in
/// [`require_eof_marker`](crate::eof_marker::require_eof_marker), as the
/// multi-input sort does with a label that gives the input's position.
///
/// # Errors
///
/// Returns an error if the input is empty, decompresses to an empty gzip
/// member, is gzip-compressed more than once, or is a gzip-compressed CRAM.
pub fn classify_stream(mut reader: Box<dyn Read + Send>, path: &Path) -> Result<AlignmentStream> {
    let magic = read_format_prefix(&mut reader)
        .with_context(|| format!("Failed to read from: {}", path.display()))?;

    match classify_input(&magic) {
        InputFormat::Empty => Err(empty_input_error(path, "Input is empty")),
        InputFormat::Bgzf => Ok(AlignmentStream::Bgzf(Box::new(ChainedReader::new(magic, reader)))),
        InputFormat::Cram => Ok(AlignmentStream::Cram(Box::new(ChainedReader::new(magic, reader)))),
        // Plain gzip: decompress at the boundary and classify what comes out, so
        // no caller has to handle gzip. `MultiGzDecoder` handles
        // concatenated members and, unlike fgumi's own block reader, the whole of
        // RFC 1952 -- extra subfields, FNAME and all -- which is what makes this
        // arm the right home for a gzip member fgumi's BGZF decoder cannot frame.
        InputFormat::Gzip => {
            // gzip is a single deflate stream, so `--threads` stops helping on the
            // read side. Warned per input rather than left as a silent cliff.
            log::warn!(
                "Input is gzip-compressed rather than BGZF: {} — decompressing it \
                 single-threaded, so --threads will not speed up reading. Recompress \
                 with `bgzip` for block-parallel decode.",
                path.display()
            );

            // A gzip member that stops short is reported by the decoder as an
            // `UnexpectedEof` error, which a noodles reader further up would
            // take for the end of the input.
            let mut decoded: Box<dyn Read + Send> =
                Box::new(crate::eof_marker::fail_on_truncation(
                    MultiGzDecoder::new(ChainedReader::new(magic, reader)),
                    crate::input_label(path),
                ));
            let inner = read_format_prefix(&mut decoded).with_context(|| {
                format!("Failed to read gzip-decompressed input: {}", path.display())
            })?;

            match classify_input(&inner) {
                // A BGZF stream inside a gzip wrapper — `gzip -c reads.bam`, where
                // the outer member decompresses to the BAM's own BGZF blocks. Those
                // are already framed, so they go straight down the normal path.
                InputFormat::Bgzf => {
                    Ok(AlignmentStream::Bgzf(Box::new(ChainedReader::new(inner, decoded))))
                }
                // A BAM that lost its framing on the way through a gzip
                // decompressor: the bytes are BAM, so say so rather than try to
                // parse them as SAM text, which would fail with a message about a
                // missing `@` header line for a file that is not text at all.
                //
                // This is also where a BGZF member fgumi's own decoder cannot frame
                // ends up — `MultiGzDecoder` reads the whole of RFC 1952, so what
                // comes out of it is the naked BAM byte stream, not BGZF.
                InputFormat::Text if is_unframed_bam(&inner) => {
                    Ok(AlignmentStream::UnframedBam(Box::new(ChainedReader::new(inner, decoded))))
                }
                InputFormat::Text => {
                    Ok(AlignmentStream::Text(Box::new(ChainedReader::new(inner, decoded))))
                }
                InputFormat::Empty => Err(empty_input_error(path, "Input is an empty gzip member")),
                // Two gzip layers. Unwrapping repeatedly would let a crafted input
                // cost unbounded work for one open, so say what it is instead.
                InputFormat::Gzip => bail!(
                    "Input is gzip-compressed twice over: {} — decompress it once \
                     (`gzip -dc`) before handing it to fgumi",
                    path.display()
                ),
                // CRAM is already compressed; a gzip wrapper is unusual enough
                // to name rather than silently unwrap.
                InputFormat::Cram => bail!(
                    "Input is a gzip-compressed CRAM: {} — decompress it (`gzip -dc`) first",
                    path.display()
                ),
            }
        }
        InputFormat::Text => Ok(AlignmentStream::Text(Box::new(ChainedReader::new(magic, reader)))),
    }
}

/// CRAM input: decoded through htslib (feature `cram`), BGZF-framed like an
/// unframed BAM stream.
#[cfg(feature = "cram")]
fn open_cram(reader: Box<dyn Read + Send>, path: &Path) -> Result<Box<dyn Read + Send>> {
    let bam = crate::cram_input::CramToBamBytes::open(reader, path)?;
    Ok(Box::new(BgzfFramer::new(bam)))
}

#[cfg(not(feature = "cram"))]
fn open_cram(_reader: Box<dyn Read + Send>, path: &Path) -> Result<Box<dyn Read + Send>> {
    Err(cram_input_unsupported(path))
}

/// The error for CRAM input `path` in a build without the `cram` feature: how
/// to rebuild with it, or convert the input first.
#[must_use]
pub fn cram_input_unsupported(path: &Path) -> anyhow::Error {
    anyhow::anyhow!(
        "Input is CRAM: {} — this fgumi was built without CRAM support. Rebuild with \
         `--features cram`, or convert first (`samtools view -u -T ref.fa in.cram | fgumi ... -i -`)",
        path.display()
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Text without a header must not pass for a SAM without references.
    #[test]
    fn read_sam_header_rejects_text_without_a_header() {
        let text = Box::new(&b"plain text\nand more\n"[..]);
        let error = read_sam_header(text, Path::new("notes.txt")).err().expect("no header");
        let message = error.to_string();
        assert!(message.contains("neither BAM nor SAM: notes.txt"), "{message}");
    }
    use rstest::rstest;
    use std::fmt::Write as _;

    const SAM_TEXT: &str = "@HD\tVN:1.6\tSO:unsorted\n\
                            @SQ\tSN:chr1\tLN:100\n\
                            r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n";

    /// The transcoded bytes must be a complete BAM stream — magic, header and
    /// records — so that consumers that only know how to read BAM are
    /// unaffected by the input having been SAM.
    #[test]
    fn transcodes_sam_text_into_a_readable_bam_stream() -> Result<()> {
        let stream = SamToBamStream::new(io::Cursor::new(SAM_TEXT))?;

        let mut reader = noodles::bam::io::Reader::new(BufReader::new(stream));
        let header = reader.read_header()?;
        let records = reader.records().collect::<io::Result<Vec<_>>>()?;

        let refs = header.reference_sequences();
        assert_eq!(refs.len(), 1, "header @SQ lost");
        let (name, seq) = refs.get_index(0).expect("one @SQ");
        assert_eq!(AsRef::<[u8]>::as_ref(name), b"chr1", "@SQ SN");
        assert_eq!(usize::from(seq.length()), 100, "@SQ LN");

        // Field-for-field identity, not just count: prove the SAM record survived
        // the transcode intact rather than that *some* record was emitted.
        assert_eq!(records.len(), 1, "record count");
        let r = &records[0];
        assert_eq!(r.name().map(std::convert::AsRef::as_ref), Some(b"r1" as &[u8]), "QNAME");
        assert_eq!(r.flags().bits(), 0, "FLAG");
        assert_eq!(r.alignment_start().expect("mapped").expect("pos").get(), 1, "POS");
        let cigar: Vec<_> = r
            .cigar()
            .iter()
            .map(|op| op.map(|o| (o.kind(), o.len())))
            .collect::<io::Result<_>>()
            .expect("cigar");
        assert_eq!(cigar, [(noodles::sam::alignment::record::cigar::op::Kind::Match, 4)], "CIGAR");
        assert_eq!(r.sequence().iter().collect::<Vec<u8>>(), b"ACGT", "SEQ");
        assert_eq!(r.quality_scores().as_ref(), &[40, 40, 40, 40], "QUAL");
        Ok(())
    }

    /// An empty *file* is a plain user error and should say so.
    #[test]
    fn empty_regular_file_reports_empty_input() {
        let Err(err) = normalize_to_bgzf(Box::new(io::empty()), Path::new("reads.bam")) else {
            panic!("expected an error for empty input");
        };
        let msg = format!("{err}");
        assert!(msg.contains("Input is empty"), "got: {msg}");
        assert!(msg.contains("reads.bam"), "path not named: {msg}");
    }

    /// An empty *pipe-like* stream almost always means an upstream stage exited
    /// before writing, so the message must point upstream rather than report a
    /// misleading "empty input" for a file that was never the problem. Covers the
    /// pipe forms users actually feed producers through: stdin (`-`,
    /// `/dev/stdin`), process substitution (`/dev/fd/N`), and — when the resolved
    /// file type is inconclusive so classification falls back to the
    /// descriptor-path prefix — the Linux `/proc/self/fd/N` form. The
    /// `/proc/self/fd/N` case names a descriptor that is never open in this
    /// process, so `metadata` fails and the prefix fallback decides; that is the
    /// branch under test, and it stays deterministic on platforms without
    /// `/proc`. (The named-FIFO `is_fifo()` branch is covered separately by
    /// `empty_fifo_points_upstream`.)
    #[rstest]
    #[case::dash("-")]
    #[case::dev_stdin("/dev/stdin")]
    #[case::dev_fd("/dev/fd/63")]
    #[case::proc_self_fd_fallback("/proc/self/fd/2147483647")]
    fn empty_pipe_points_upstream_not_at_an_empty_file(#[case] p: &str) {
        let Err(err) = normalize_to_bgzf(Box::new(io::empty()), Path::new(p)) else {
            panic!("expected an error for empty {p}");
        };
        let msg = format!("{err}");
        assert!(msg.contains("upstream"), "expected upstream hint for {p}, got: {msg}");
        assert!(
            !msg.contains("Input is empty"),
            "should not report 'Input is empty' for pipe {p}: {msg}"
        );
        // Anchor to the "from <path>" fragment: a bare `contains(p)` is
        // trivially true for `p == "-"` (the message text contains "-" in
        // "out-of-memory"), so it would not catch a dropped path.
        assert!(msg.contains(&format!("from {p} ")), "path not named for {p}: {msg}");
    }

    /// A named FIFO (`mkfifo`) is classified pipe-like by its *resolved file
    /// type*, not by any descriptor-path prefix — this exercises the `is_fifo()`
    /// metadata branch of `input_is_pipe_like`. `stat` on a FIFO does not open
    /// it, so classification never blocks on a writer; an empty FIFO stream at
    /// EOF means the writer closed without producing records, so the diagnostic
    /// must point upstream rather than report a misleading empty file.
    #[cfg(unix)]
    #[test]
    fn empty_fifo_points_upstream() {
        let dir = tempfile::tempdir().expect("create tempdir");
        let fifo = dir.path().join("in.fifo");
        // Create the FIFO via `mkfifo(1)`: the crate forbids the unsafe `libc`
        // binding and `nix` is a Linux-only dependency here, so shelling out is
        // the portable way to make a FIFO across the Unixes this test targets.
        let status = std::process::Command::new("mkfifo").arg(&fifo).status().expect("run mkfifo");
        assert!(status.success(), "mkfifo failed for {}", fifo.display());

        // The reader is an already-empty stream, standing in for a writer that
        // opened and closed the FIFO without producing any records.
        let Err(err) = normalize_to_bgzf(Box::new(io::empty()), fifo.as_path()) else {
            panic!("expected an error for an empty FIFO at {}", fifo.display());
        };
        let msg = format!("{err}");
        assert!(msg.starts_with("No records read from "), "wrong error category: {msg}");
        assert!(msg.contains("upstream"), "expected upstream hint for FIFO, got: {msg}");
        assert!(
            !msg.contains("Input is empty"),
            "should not report 'Input is empty' for a FIFO: {msg}"
        );
        // Like the sibling pipe cases, confirm the source-aware message still
        // names the input path so a regression that drops it is caught here too.
        let named = format!("from {} ", fifo.display());
        assert!(msg.contains(&named), "path not named for FIFO: {msg}");
    }

    /// A descriptor path such as `/dev/fd/N` can name a plain regular file, not
    /// only a pipe (`exec 3< empty.bam; fgumi ... /dev/fd/3`). Classification
    /// must follow the resolved file type: an empty *regular* file reached this
    /// way is a plain empty-input user error, so it keeps the "Input is empty"
    /// wording rather than being blamed on a nonexistent upstream producer.
    #[cfg(unix)]
    #[test]
    fn empty_regular_file_via_dev_fd_reports_empty_input() {
        use std::os::unix::io::AsRawFd;

        // Anonymous regular file: the fd is open, so `/dev/fd/N` resolves to it.
        let file = tempfile::tempfile().expect("create temp file");
        let path = format!("/dev/fd/{}", file.as_raw_fd());

        let Err(err) = normalize_to_bgzf(Box::new(io::empty()), Path::new(&path)) else {
            panic!("expected an error for empty input at {path}");
        };
        let msg = format!("{err}");
        assert!(msg.contains("Input is empty"), "regular file via {path} misclassified: {msg}");
        assert!(!msg.contains("upstream"), "must not point upstream for a regular file: {msg}");
    }

    /// A gzip member that decompresses to nothing hits the *second* empty path
    /// (after the gzip boundary), which is routed through the same helper: it
    /// keeps the "empty gzip member" wording for a file but still points a pipe
    /// upstream.
    #[test]
    fn empty_gzip_member_is_routed_by_source() {
        // A gzip stream whose single member decompresses to zero bytes.
        let empty_gz = {
            let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
            enc.write_all(b"").expect("write");
            enc.finish().expect("finish")
        };

        let Err(file_err) =
            normalize_to_bgzf(Box::new(io::Cursor::new(empty_gz.clone())), Path::new("reads.bam"))
        else {
            panic!("expected an error for an empty gzip member");
        };
        let file_msg = format!("{file_err}");
        assert!(file_msg.contains("empty gzip member"), "file wording lost: {file_msg}");

        let Err(pipe_err) =
            normalize_to_bgzf(Box::new(io::Cursor::new(empty_gz)), Path::new("/dev/stdin"))
        else {
            panic!("expected an error for an empty gzip member on stdin");
        };
        let pipe_msg = format!("{pipe_err}");
        assert!(pipe_msg.starts_with("No records read from "), "wrong error category: {pipe_msg}");
        assert!(pipe_msg.contains("upstream"), "pipe hint lost for gzip member: {pipe_msg}");
        assert!(
            !pipe_msg.contains("empty gzip member"),
            "pipe message should not carry the file-only wording: {pipe_msg}"
        );
    }

    /// A one-byte-at-a-time consumer must see the same bytes as a bulk one;
    /// the staging buffer is refilled across `read` calls.
    #[test]
    fn byte_at_a_time_reads_match_bulk_reads() -> Result<()> {
        let mut bulk = Vec::new();
        SamToBamStream::new(io::Cursor::new(SAM_TEXT))?.read_to_end(&mut bulk)?;

        let mut stream = SamToBamStream::new(io::Cursor::new(SAM_TEXT))?;
        let mut byte_at_a_time = Vec::new();
        let mut byte = [0u8; 1];
        while stream.read(&mut byte)? == 1 {
            byte_at_a_time.push(byte[0]);
        }

        assert_eq!(byte_at_a_time, bulk);
        Ok(())
    }

    /// A zero-length read must not drive a transcode. `read` refills whenever
    /// the staging buffer is drained, and a zero-length request leaves it
    /// drained, so without a guard a consumer asking for nothing pays for a
    /// whole BGZF block. [`crate::reader::ChainedReader::read`] guards the same
    /// way at the same point in the same chain.
    #[test]
    fn a_zero_length_read_transcodes_nothing() -> Result<()> {
        let mut stream = SamToBamStream::new(io::Cursor::new(SAM_TEXT))?;

        assert_eq!(stream.read(&mut [])?, 0, "zero-length read");
        assert!(
            stream.staged.is_empty(),
            "a zero-length read staged {} bytes",
            stream.staged.len()
        );
        assert!(matches!(stream.stage, Stage::Header), "a zero-length read advanced the transcode");

        // Returning early must not cost the stream anything: the same reader
        // still delivers the whole BAM afterwards.
        let mut after_guard = Vec::new();
        stream.read_to_end(&mut after_guard)?;
        let mut whole = Vec::new();
        SamToBamStream::new(io::Cursor::new(SAM_TEXT))?.read_to_end(&mut whole)?;
        assert_eq!(after_guard, whole, "bytes read after a zero-length read");
        Ok(())
    }

    /// Long-read SAM, where one record can be hundreds of kilobytes: a batch
    /// of them is far larger than a BGZF block.
    fn long_read_sam_text(records: usize, read_length: usize) -> String {
        let bases = "ACGT".repeat(read_length / 4);
        let quals = "I".repeat(bases.len());
        let mut text = format!("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:{}\n", read_length * 2);
        for i in 0..records {
            writeln!(text, "r{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{quals}")
                .expect("writing to a String cannot fail");
        }
        text
    }

    /// A consumer that asks for one byte must not pay for a whole batch: the
    /// transcode stops at the first bytes the encoder emits, so what is staged
    /// is bounded by the BGZF block size rather than by the record size times
    /// [`RECORDS_PER_BATCH`].
    #[test]
    fn a_small_read_stages_only_the_first_block() -> Result<()> {
        const READ_LENGTH: usize = 20_000;
        let text = long_read_sam_text(RECORDS_PER_BATCH, READ_LENGTH);

        let mut stream = SamToBamStream::new(io::Cursor::new(text))?;
        let mut byte = [0u8; 1];
        assert_eq!(stream.read(&mut byte)?, 1);

        // A single record already exceeds the 64 KiB block, so one block's
        // worth is the floor; a whole batch would be ~20 MB.
        assert!(
            stream.staged.len() < 4 * READ_LENGTH,
            "one read staged {} bytes, expected roughly one BGZF block",
            stream.staged.len()
        );
        Ok(())
    }

    /// A SAM file with a header but no records is legal and must transcode to
    /// an empty-but-valid BAM rather than erroring.
    #[test]
    fn header_only_sam_transcodes_to_an_empty_bam() -> Result<()> {
        let text = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:100\n";
        let stream = SamToBamStream::new(io::Cursor::new(text))?;

        let mut reader = noodles::bam::io::Reader::new(BufReader::new(stream));
        let header = reader.read_header()?;
        let records = reader.records().collect::<io::Result<Vec<_>>>()?;

        assert_eq!(header.reference_sequences().len(), 1);
        assert!(records.is_empty());
        Ok(())
    }

    /// Detection is by content, so BGZF passes through untouched.
    #[test]
    fn bgzf_input_is_passed_through_unchanged() -> Result<()> {
        let mut bgzf = Vec::new();
        {
            let mut writer = noodles::bam::io::Writer::new(&mut bgzf);
            writer.write_header(&sam::Header::default())?;
            writer.try_finish()?;
        }

        let mut normalized =
            normalize_to_bgzf(Box::new(io::Cursor::new(bgzf.clone())), Path::new("in.bam"))?;
        let mut round_tripped = Vec::new();
        normalized.read_to_end(&mut round_tripped)?;

        assert_eq!(round_tripped, bgzf);
        Ok(())
    }

    /// The BGZF blocks of a BAM with a header and no records, marker included.
    fn header_only_bam() -> Vec<u8> {
        let mut bgzf = Vec::new();
        let mut writer = noodles::bam::io::Writer::new(&mut bgzf);
        writer.write_header(&sam::Header::default()).expect("write header");
        writer.try_finish().expect("finish");
        drop(writer);
        bgzf
    }

    /// [`header_only_bam`] cut just before its end-of-file marker.
    fn bam_without_eof_marker() -> Vec<u8> {
        let bgzf = header_only_bam();
        bgzf.strip_suffix(&fgumi_bgzf::BGZF_EOF).expect("a BAM ends with the marker").to_vec()
    }

    /// The bytes of a BAM with its BGZF framing removed.
    fn unframed(bgzf: &[u8]) -> Vec<u8> {
        let mut bytes = Vec::new();
        flate2::read::MultiGzDecoder::new(bgzf).read_to_end(&mut bytes).expect("inflate");
        bytes
    }

    /// Only a BGZF input can lack the end-of-file marker, whether it arrives
    /// bare or inside a gzip member; the warning names the input. SAM text, and
    /// BAM bytes that gzip holds without BGZF framing, have no marker to miss.
    #[rstest]
    #[case::bam("complete.bam", header_only_bam(), false)]
    #[case::bam_without_marker("no_marker.bam", bam_without_eof_marker(), true)]
    #[case::gzipped_bam_blocks("gzip_of_blocks.bam", gzip(&header_only_bam()), false)]
    #[case::gzipped_bam_blocks_without_marker(
        "gzip_of_blocks_no_marker.bam",
        gzip(&bam_without_eof_marker()),
        true
    )]
    #[case::gzipped_unframed_bam("gzip.bam", gzip(&unframed(&header_only_bam())), false)]
    #[case::sam("text.sam", SAM_TEXT.as_bytes().to_vec(), false)]
    fn fails_when_a_bgzf_input_ends_without_the_eof_marker(
        #[case] name: &str,
        #[case] input: Vec<u8>,
        #[case] fails: bool,
    ) -> Result<()> {
        // Opening succeeds either way: nothing is known before the end.
        let mut normalized = normalize_to_bgzf(Box::new(io::Cursor::new(input)), Path::new(name))?;
        let read = io::copy(&mut normalized, &mut io::sink());

        let expected = format!("{name}: no BGZF end-of-file marker, so the input may be truncated");
        let error = read.err().map(|error| error.to_string());
        assert_eq!(error.is_some(), fails, "{error:?}");
        assert!(error.is_none_or(|error| error.starts_with(&expected)));
        Ok(())
    }

    /// A gzip member that stops short is reported by the decoder with an error
    /// of kind `UnexpectedEof`, which the noodles readers of the normalized
    /// stream take for a clean end. Whatever the member holds, the stream must
    /// fail with another kind, naming the input. The member here has only its
    /// trailer cut off, so every byte it holds is decoded before the error.
    /// Catches: a truncated `.sam.gz` or gzipped BAM read as a complete input.
    #[rstest]
    #[case::gzipped_bam_blocks(gzip(&header_only_bam()))]
    #[case::gzipped_unframed_bam(gzip(&unframed(&header_only_bam())))]
    #[case::gzipped_sam(gzip(SAM_TEXT.as_bytes()))]
    fn a_gzip_member_that_stops_short_is_not_a_clean_end(#[case] member: Vec<u8>) -> Result<()> {
        let cut = member[..member.len() - 8].to_vec();

        let error = normalize_to_bgzf(Box::new(io::Cursor::new(cut)), Path::new("in.gz"))
            .map_err(|error| io::Error::other(format!("{error:#}")))
            .and_then(|mut normalized| io::copy(&mut normalized, &mut io::sink()))
            .expect_err("a truncated gzip member is an error");

        assert_ne!(error.kind(), io::ErrorKind::UnexpectedEof, "{error}");
        assert!(error.to_string().contains("in.gz"), "{error}");
        // The complete member is read without complaint.
        let mut whole = normalize_to_bgzf(Box::new(io::Cursor::new(member)), Path::new("in.gz"))?;
        io::copy(&mut whole, &mut io::sink())?;
        Ok(())
    }

    /// `classify_stream` leaves the marker to its caller: the multi-input sort
    /// wraps the blocks itself, to name the input by its position among the
    /// inputs.
    #[test]
    fn classify_stream_does_not_check_the_eof_marker() -> Result<()> {
        let label = "classify_stream_does_not_check_the_eof_marker.bam";
        let input = bam_without_eof_marker();

        let stream = classify_stream(Box::new(io::Cursor::new(input.clone())), Path::new(label))?;
        let AlignmentStream::Bgzf(mut reader) = stream else {
            panic!("a BAM is classified as BGZF");
        };
        let mut read_back = Vec::new();
        reader.read_to_end(&mut read_back)?;

        assert_eq!(read_back, input);
        Ok(())
    }

    /// A synthetic CRAM file-definition prefix: `CRAM`, version 3.0, and a
    /// 20-byte file ID. Enough for `classify_input`, not a readable CRAM.
    fn cram_prefix() -> Vec<u8> {
        let mut prefix = b"CRAM\x03\x00".to_vec();
        prefix.extend_from_slice(&[b'x'; 20]);
        prefix
    }

    fn gzip(bytes: &[u8]) -> Vec<u8> {
        let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(bytes).expect("write");
        enc.finish().expect("finish")
    }

    /// Without the `cram` feature, CRAM input is refused up front with a
    /// message naming the input and the two ways forward.
    #[cfg(not(feature = "cram"))]
    #[test]
    fn cram_input_is_refused_without_the_cram_feature() {
        let Err(err) =
            normalize_to_bgzf(Box::new(io::Cursor::new(cram_prefix())), Path::new("in.cram"))
        else {
            panic!("CRAM input should be refused without the cram feature");
        };
        let msg = format!("{err:#}");
        assert!(msg.contains("Input is CRAM: in.cram"), "input not named: {msg}");
        assert!(msg.contains("--features cram"), "rebuild hint lost: {msg}");
        assert!(msg.contains("samtools view"), "conversion hint lost: {msg}");
    }

    /// A gzip-wrapped CRAM is named rather than unwrapped, with or without the
    /// `cram` feature.
    #[test]
    fn gzip_wrapped_cram_is_refused() {
        let Err(err) = normalize_to_bgzf(
            Box::new(io::Cursor::new(gzip(&cram_prefix()))),
            Path::new("in.cram.gz"),
        ) else {
            panic!("a gzip-wrapped CRAM should be refused");
        };
        let msg = format!("{err:#}");
        assert!(
            msg.contains("gzip-compressed CRAM: in.cram.gz"),
            "expected the gzip-wrapped CRAM error naming the input, got: {msg}"
        );
    }

    /// An empty input is neither BAM nor SAM; it must be reported rather than
    /// silently read as a headerless, record-less SAM file.
    #[test]
    fn empty_input_is_rejected() {
        let Err(err) =
            normalize_to_bgzf(Box::new(io::Cursor::new(Vec::new())), Path::new("in.bam"))
        else {
            panic!("empty input should be rejected");
        };

        assert!(
            format!("{err:#}").contains("empty"),
            "error should say the input is empty, got: {err:#}"
        );
    }

    /// The header must be readable without pulling a single record through the
    /// transcoder. Otherwise a malformed *record* surfaces inside the
    /// consumer's `read_header()` and gets reported as a header failure —
    /// sending whoever reads the error to the wrong end of the file.
    #[test]
    fn a_malformed_record_does_not_fail_the_header_read() -> Result<()> {
        let text = "@HD\tVN:1.6\tSO:unsorted\n\
                    @SQ\tSN:chr1\tLN:100\n\
                    r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
                    NOT_A_RECORD\n";

        let stream = SamToBamStream::new(io::Cursor::new(text))?;
        let mut reader = noodles::bam::io::Reader::new(BufReader::new(stream));

        let header = reader.read_header().expect("header must parse despite the bad record");
        assert_eq!(header.reference_sequences().len(), 1);

        let err = reader
            .records()
            .collect::<io::Result<Vec<_>>>()
            .expect_err("the malformed record must still be an error");
        assert!(
            format!("{err:#}").contains("SAM record"),
            "error should name the record, got: {err:#}"
        );
        Ok(())
    }

    /// Text that is neither BGZF nor SAM parses to an *empty* SAM header, which
    /// would otherwise transcode into a BAM with no reference sequences at all.
    /// Before SAM input was accepted this was a hard "not BGZF" rejection, and
    /// it must stay a rejection.
    #[test]
    fn non_sam_text_is_rejected() {
        let Err(err) = normalize_to_bgzf(
            Box::new(io::Cursor::new(b"this is not a SAM file\n".to_vec())),
            Path::new("in.txt"),
        ) else {
            panic!("non-SAM text should be rejected");
        };

        let msg = format!("{err:#}");
        assert!(
            msg.contains("neither BAM nor SAM"),
            "error should say the input is not BAM or SAM, got: {msg}"
        );
    }

    /// The rejection above keys on the *header*, not on the record parse, so a
    /// SAM file whose header is present still transcodes even if it declares no
    /// reference sequences (a legal unmapped-only SAM).
    #[test]
    fn sam_with_a_header_but_no_reference_sequences_is_accepted() -> Result<()> {
        let text = "@HD\tVN:1.6\tSO:unsorted\n\
                    r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n";

        let normalized = normalize_to_bgzf(
            Box::new(io::Cursor::new(text.as_bytes().to_vec())),
            Path::new("in.sam"),
        )?;
        let mut reader = noodles::bam::io::Reader::new(BufReader::new(normalized));
        let header = reader.read_header()?;
        let records = reader.records().collect::<io::Result<Vec<_>>>()?;

        assert!(header.reference_sequences().is_empty(), "no @SQ expected");
        assert_eq!(records.len(), 1, "the unmapped record must survive");
        Ok(())
    }

    /// `BgzfFramer` must reproduce its input byte-for-byte across many chunks.
    ///
    /// The integration coverage only ever feeds it a handful of short records —
    /// well under one `REFRAME_CHUNK_SIZE`, let alone the writer's ~64 KiB staging
    /// buffer — so the framer emits a single block plus EOF and the repeated
    /// `produce`/`offset` bookkeeping is never exercised. This drives several
    /// hundred KiB through it, which is many chunks and many blocks, and reads the
    /// result back in deliberately awkward slice sizes so a partially-consumed
    /// `staged` buffer is crossed on almost every call.
    #[test]
    fn frames_a_multi_block_stream_without_altering_the_bytes() -> Result<()> {
        // Not compressible to nothing and not uniform, so a dropped or duplicated
        // chunk changes the bytes rather than hiding in a run of identical ones.
        let payload: Vec<u8> = (0..300_usize * 1024)
            .map(|i| u8::try_from((i * 31 + i / 251) % 251).unwrap())
            .collect();
        assert!(
            payload.len() > 4 * REFRAME_CHUNK_SIZE,
            "the payload must span several chunks for this test to mean anything"
        );

        let mut framer = BgzfFramer::new(io::Cursor::new(payload.clone()));

        // Awkward, varying read sizes: 7 bytes, then 60_000, then 1, repeating.
        let mut framed_bytes = Vec::new();
        let mut sizes = [7_usize, 60_000, 1].into_iter().cycle();
        loop {
            let mut buf = vec![0u8; sizes.next().unwrap()];
            let n = framer.read(&mut buf)?;
            if n == 0 {
                break;
            }
            framed_bytes.extend_from_slice(&buf[..n]);
        }

        // A zero-length request must not consume anything or end the stream early.
        assert_eq!(framer.read(&mut [])?, 0, "empty read must be a no-op");

        // Pin the premise rather than assuming it: if the framer ever emitted one
        // giant block, the multi-block bookkeeping would still be untested and this
        // test's name would be a lie.
        let mut blocks = 0;
        let mut offset = 0;
        while let Some(len) = fgumi_bgzf::block_size(&framed_bytes[offset..]) {
            blocks += 1;
            offset += len;
            if offset >= framed_bytes.len() {
                break;
            }
        }
        assert!(blocks > 4, "expected several BGZF blocks, got {blocks}");

        let mut decoded = Vec::new();
        noodles_bgzf::io::Reader::new(io::Cursor::new(framed_bytes.clone()))
            .read_to_end(&mut decoded)?;
        assert_eq!(decoded.len(), payload.len(), "framing changed the byte count");
        assert!(decoded == payload, "framing altered the bytes");
        Ok(())
    }
}

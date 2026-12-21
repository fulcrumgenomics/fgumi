//! One logical BGZF BAM stream over independently headed alignment inputs.
//!
//! Regular inputs are reopened with identity checks and independent positional
//! cursors. Streams retain their original decoder/replay state. Unchanged BGZF
//! bodies stay compressed; only the header boundary and renamed records are framed
//! afresh. The ordinary sort front still owns parallel inflate and all key state.

use std::collections::{HashSet, VecDeque};
use std::fs::{File, Metadata};
use std::io::{self, BufRead, BufReader, Cursor, Read};
use std::os::fd::AsFd;
use std::os::unix::fs::{FileExt, MetadataExt};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Duration;

use anyhow::{Context, Result, ensure};
use fgumi_bam_io::header::reconcile::{
    DictionaryValidation, ProgramCollisions, reconcile_headers, validate_dictionary,
};
use fgumi_bam_io::header::translate::{TagTranslation, TagTranslationCounts};
use fgumi_bam_io::{ChainedReader, FgumiBgzfReader, InputFormat, TeeReader};
use fgumi_bgzf::{Decompressor, InlineBgzfCompressor, RawBgzfBlock};
use fgumi_pipeline_io::{BgzfBlockSource, SourcedBlock};
use fgumi_raw_bam::RawRecord;
use log::{debug, info, warn};
use noodles::sam::Header;

use super::InputSource;
use stream_watch::{STALL_THRESHOLD, StreamWatch};

mod stream_watch;

const INPUT_BUFFER: usize = 256 * 1024;

/// Identity is a replacement/change guard, not an immutable snapshot: callers
/// must not modify input files concurrently with sorting.
#[derive(Clone, Debug, Eq, PartialEq)]
struct FileIdentity {
    device: u64,
    inode: u64,
    length: u64,
    modified: (i64, i64),
    changed: (i64, i64),
}

impl FileIdentity {
    fn from_metadata(metadata: &Metadata) -> Self {
        Self {
            device: metadata.dev(),
            inode: metadata.ino(),
            length: metadata.len(),
            modified: (metadata.mtime(), metadata.mtime_nsec()),
            changed: (metadata.ctime(), metadata.ctime_nsec()),
        }
    }
}

/// Never seek a descriptor shared with stdin or another `/dev/fd/N` input.
struct PositionalReader {
    file: File,
    offset: u64,
}

impl Read for PositionalReader {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        let count = self.file.read_at(output, self.offset)?;
        self.offset += count as u64;
        Ok(count)
    }
}

/// One prepared input, retaining a stream only when it cannot be reopened.
struct PreparedInput {
    path: PathBuf,
    identity: Option<FileIdentity>,
    replay: Option<Box<dyn Read + Send>>,
    header_length: u64,
    rewrite: bool,
    pass_through: bool,
}

/// Parsed input metadata and retained stream state, before body consumption.
pub(crate) struct PreparedInputs {
    header: Header,
    inputs: Vec<PreparedInput>,
    translation: Arc<TagTranslation>,
    verify_crc: bool,
    read_buffer: usize,
    async_reader: bool,
    watch: Option<StreamWatch>,
    has_cram: bool,
}

/// Reject stdin listed twice, however it is spelled. Opens and inspects nothing,
/// so `runall --explain` can check it too.
pub(crate) fn validate_single_stdin(paths: &[PathBuf]) -> Result<()> {
    ensure!(
        paths.iter().filter(|path| fgumi_bam_io::is_stdin_path(path)).count() <= 1,
        "stdin is listed more than once (use only one of - and /dev/stdin)"
    );
    Ok(())
}

/// Reject repetitions by descriptor identity, not only path spelling. Two
/// different `/dev/fd/N` aliases of a FIFO must not split one producer's bytes.
pub(crate) fn validate_paths(paths: &[PathBuf]) -> Result<()> {
    ensure!(paths.len() >= 2, "multi-input sort requires at least two inputs");
    validate_single_stdin(paths)?;
    let mut seen = HashSet::new();
    for path in paths {
        let metadata =
            input_metadata(path).with_context(|| format!("inspect input {}", path.display()))?;
        ensure!(!metadata.is_dir(), "input {} is a directory", path.display());
        if !metadata.is_file() {
            ensure!(
                seen.insert((metadata.dev(), metadata.ino())),
                "stream input {} is listed more than once; streams cannot be read twice",
                path.display()
            );
        }
    }
    Ok(())
}

/// Regular inputs are closed after preparation; only streams reserve handles
/// while earlier inputs are spilling. Single-input sorts retain their policy.
pub(crate) fn stream_handle_reservation(paths: &[PathBuf]) -> u64 {
    if paths.len() < 2 {
        return 0;
    }
    paths.iter().filter(|path| fgumi_bam_io::is_stream_input(path)).count() as u64
}

/// Use handle identity for descriptor aliases, without opening ordinary FIFOs.
fn input_metadata(path: &Path) -> io::Result<Metadata> {
    if fgumi_bam_io::is_stdin_path(path) {
        let file = File::from(io::stdin().as_fd().try_clone_to_owned()?);
        return file.metadata();
    }
    let metadata = std::fs::metadata(path)?;
    // Linux stat already follows descriptor links to the underlying handle.
    #[cfg(target_os = "macos")]
    if !metadata.is_file() && !metadata.is_dir() {
        return macos_stream_metadata(path, metadata);
    }
    Ok(metadata)
}

/// Resolve descriptor aliases without canonicalizing the descriptor itself:
/// on macOS, `std::fs::canonicalize` can replace a named FIFO's fd number with its basename.
#[cfg(target_os = "macos")]
fn macos_stream_metadata(path: &Path, metadata: Metadata) -> io::Result<Metadata> {
    let mut resolved = path.to_path_buf();
    for _ in 0..40 {
        let parent =
            resolved.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
        if resolved
            .file_name()
            .and_then(|name| name.to_str())
            .is_some_and(|name| !name.is_empty() && name.bytes().all(|byte| byte.is_ascii_digit()))
            && std::fs::canonicalize(parent)? == Path::new("/dev/fd")
        {
            return File::open(&resolved)?.metadata();
        }
        match std::fs::read_link(&resolved) {
            Ok(target) => resolved = parent.join(target),
            Err(error) if error.kind() == io::ErrorKind::InvalidInput => return Ok(metadata),
            Err(error) => return Err(error),
        }
    }
    Err(io::Error::other("too many symbolic links in stream input path"))
}

/// Open a regular input at an independent offset, or retain the actual stream.
/// A stream is watched by `watch`, from its open on.
fn open_input(
    index: usize,
    path: &Path,
    watch: Option<&StreamWatch>,
) -> Result<(Box<dyn Read + Send>, Option<FileIdentity>)> {
    let label = input_label(index, path);
    let file = if fgumi_bam_io::is_stdin_path(path) {
        File::from(io::stdin().as_fd().try_clone_to_owned()?)
    } else {
        match watch.filter(|_| fgumi_bam_io::is_stream_input(path)) {
            Some(watch) => watch.open(&label, path),
            None => File::open(path),
        }
        .with_context(|| format!("open input {}", path.display()))?
    };
    let metadata = file.metadata()?;
    if metadata.is_file() {
        fgumi_bam_io::os_hints::advise_sequential(&file);
        let identity = FileIdentity::from_metadata(&metadata);
        Ok((Box::new(PositionalReader { file, offset: 0 }), Some(identity)))
    } else {
        let reader: Box<dyn Read + Send> = Box::new(file);
        let reader = match watch {
            Some(watch) => watch.reader(&label, reader),
            None => reader,
        };
        Ok((reader, None))
    }
}

/// Normalize on the already-open handle. CRAM uses the serial decoder here,
/// rather than starting one producer thread and a decode queue per prepared file.
/// Returns the format the input arrived in.
fn normalize(
    reader: Box<dyn Read + Send>,
    path: &Path,
) -> Result<(Box<dyn Read + Send>, InputFormat)> {
    let mut reader = BufReader::with_capacity(INPUT_BUFFER, reader);
    let (prefix, format) = super::take_format_prefix(&mut reader)?;
    let reader: Box<dyn Read + Send> = Box::new(ChainedReader::new(prefix, reader));
    #[cfg(feature = "cram")]
    if format == InputFormat::Cram {
        let (reader, header) = fgumi_bam_io::cram_input::open_cram_reader(reader, path)?;
        let mut header_bytes = Vec::new();
        fgumi_bam_io::write_bam_header(&mut header_bytes, &header)?;
        let raw = SerialCram { reader, bytes: Cursor::new(header_bytes) };
        return Ok((fgumi_bam_io::frame_unframed_bam(raw), format));
    }
    let normalized = fgumi_bam_io::sam_input::normalize_to_bgzf(reader, path)?;
    Ok((normalized, format))
}

fn is_cram(format: InputFormat) -> bool {
    #[cfg(feature = "cram")]
    return format == InputFormat::Cram;
    #[cfg(not(feature = "cram"))]
    {
        let _ = format;
        false
    }
}

#[cfg(feature = "cram")]
struct SerialCram {
    reader: fgumi_htslib::CramReader,
    bytes: Cursor<Vec<u8>>,
}

#[cfg(feature = "cram")]
impl Read for SerialCram {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        if output.is_empty() {
            return Ok(0);
        }
        loop {
            let count = self.bytes.read(output)?;
            if count != 0 {
                return Ok(count);
            }
            let Some(job) = self.reader.next_slice()? else { return Ok(0) };
            self.bytes = Cursor::new(job.decode()?.bytes);
        }
    }
}

/// Count the *consumed uncompressed* bytes, not the compressed reader's read-ahead.
struct Counted<R> {
    inner: R,
    consumed: u64,
}

impl<R: Read> Read for Counted<R> {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        let count = self.inner.read(output)?;
        self.consumed += count as u64;
        Ok(count)
    }
}

fn read_header(reader: Box<dyn Read + Send>) -> Result<(Header, u64, Box<dyn Read + Send>)> {
    let tee = TeeReader::new(reader);
    // Noodles reads one block at a time here, unlike the batched body decoder,
    // so each retained stream needs only its header-region replay.
    let bgzf = noodles::bgzf::io::Reader::new(tee);
    let mut bam = noodles::bam::io::Reader::from(Counted { inner: bgzf, consumed: 0 });
    let header = bam.read_header()?;
    let Counted { inner, consumed } = bam.into_inner();
    let (prefix, remaining) = inner.into_inner().into_parts();
    Ok((header, consumed, Box::new(ChainedReader::new(prefix, remaining))))
}

impl PreparedInputs {
    /// Read each header once, validate dictionaries, then reconcile declarations.
    /// No output is opened and no regular-file body reader survives preparation.
    pub(crate) fn new(paths: &[PathBuf], verify_crc: bool, read_buffer: usize) -> Result<Self> {
        Self::new_reporting_stalls(paths, verify_crc, read_buffer, STALL_THRESHOLD, |message| {
            warn!("{message}");
        })
    }

    /// [`Self::new`], passing `report` a message when a stream keeps the sort
    /// waiting for `stall_threshold`.
    fn new_reporting_stalls(
        paths: &[PathBuf],
        verify_crc: bool,
        read_buffer: usize,
        stall_threshold: Duration,
        report: impl Fn(String) + Send + 'static,
    ) -> Result<Self> {
        validate_paths(paths)?;
        let streams = paths.iter().filter(|path| fgumi_bam_io::is_stream_input(path)).count();
        let watch = StreamWatch::start(streams, stall_threshold, report)?;
        let mut inputs = Vec::with_capacity(paths.len());
        let mut headers: Vec<Header> = Vec::with_capacity(paths.len());
        let mut has_cram = false;
        for (index, path) in paths.iter().enumerate() {
            crate::termination::check()?;
            let ((mut header, header_length, replay), identity, format) =
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| -> Result<_> {
                    let (reader, identity) = open_input(index, path, watch.as_ref())?;
                    let (reader, format) = normalize(reader, path)?;
                    Ok((read_header(reader)?, identity, format))
                }))
                .map_err(|payload| {
                    anyhow::anyhow!(
                        "header reader for {} panicked: {}",
                        input_label(index, path),
                        fgumi_bam_io::panic_message(payload.as_ref(), "unknown cause")
                    )
                })?
                .with_context(|| format!("prepare {}", input_label(index, path)))?;
            if let Some(first) = headers.first() {
                validate_dictionary(first, &header, index, DictionaryValidation::NamesAndLengths)
                    .with_context(|| input_label(index, path))?;
                header.reference_sequences_mut().clear();
                *header.header_mut() = None;
                header.comments_mut().clear();
            }
            let stream = identity.is_none();
            has_cram |= is_cram(format);
            inputs.push(PreparedInput {
                path: path.clone(),
                identity,
                replay: if stream { Some(replay) } else { None },
                header_length,
                rewrite: false,
                pass_through: format == InputFormat::Bgzf,
            });
            headers.push(header);
        }
        let reconciled =
            reconcile_headers(&headers, ProgramCollisions::CombineIgnoringCommandLine)?;
        for id in &reconciled.combined_program_ids {
            info!(
                "@PG {id}: combining input definitions that differ only in CL; keeping the first command line"
            );
        }
        for (index, (input, renames)) in
            inputs.iter_mut().zip(&reconciled.input_renames).enumerate()
        {
            input.rewrite = !renames.is_empty();
            let mode =
                if input.pass_through && !input.rewrite { "pass-through" } else { "transcode" };
            info!("Input {}: {} ({mode})", index + 1, input.path.display());
            for (kind, names) in [("RG", &renames.read_groups), ("PG", &renames.programs)] {
                let mut names: Vec<_> = names.iter().collect();
                names.sort();
                for (old, new) in names {
                    info!("{}: @{kind} {old} renamed to {new}", input.path.display());
                }
            }
        }
        Ok(Self {
            header: reconciled.header,
            inputs,
            translation: Arc::new(TagTranslation::new(reconciled.input_renames)),
            verify_crc,
            read_buffer,
            async_reader: false,
            watch,
            has_cram,
        })
    }

    /// Prefetch the input being read on its own thread (`--async-reader`). A
    /// stream read through a read buffer keeps the buffer instead.
    pub(crate) fn with_async_reader(mut self, async_reader: bool) -> Self {
        self.async_reader = async_reader;
        self
    }

    /// Feed the sort's existing parallel-inflate BAM front.
    pub(crate) fn into_source(self) -> Result<InputSource> {
        let mut header_bytes = Vec::new();
        fgumi_bam_io::write_bam_header(&mut header_bytes, &self.header)?;
        let initial = fgumi_bgzf::compress_to_vec(&header_bytes, 0)?;
        let blocks = SplicedBlocks {
            inputs: self.inputs.into_iter().enumerate().collect(),
            active: None,
            staged: Cursor::new(initial),
            staged_source: 0,
            translation: self.translation,
            verify_crc: self.verify_crc,
            read_buffer: self.read_buffer,
            async_reader: self.async_reader,
            watch: self.watch,
            failed: false,
            emitted: 0,
        };
        Ok(InputSource::SplicedBam {
            blocks: Box::new(blocks),
            header: self.header,
            has_cram: self.has_cram,
        })
    }
}

/// Validates each input's block framing and final EOF independently, before its
/// bytes can be followed by another source. Empty markers inside an input are legal.
struct FramedInput {
    reader: Box<dyn Read + Send>,
    last_eof: bool,
    compressed_bytes: u64,
}

impl FramedInput {
    fn next(&mut self) -> io::Result<Option<RawBgzfBlock>> {
        loop {
            let block = fgumi_bgzf::reader::read_raw_block(&mut self.reader)?;
            let Some(block) = block else {
                if !self.last_eof {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "missing BGZF EOF marker",
                    ));
                }
                return Ok(None);
            };
            self.compressed_bytes += block.len() as u64;
            self.last_eof = block.is_eof();
            if !self.last_eof {
                return Ok(Some(block));
            }
        }
    }
}

/// Make the validated frames available to the existing serial BAM decoder.
struct FramedBytes {
    frames: FramedInput,
    bytes: Cursor<Vec<u8>>,
}

impl Read for FramedBytes {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        if output.is_empty() {
            return Ok(0);
        }
        loop {
            let count = self.bytes.read(output)?;
            if count != 0 {
                return Ok(count);
            }
            let Some(block) = self.frames.next()? else { return Ok(0) };
            self.bytes = Cursor::new(block.data);
        }
    }
}

/// Only one segment decoder and one optional stream buffer are active at once.
enum Segment {
    Copy {
        frames: FramedInput,
        header_remaining: u64,
        decompressor: Decompressor,
    },
    Rewrite {
        decoder: Box<FgumiBgzfReader>,
        record: RawRecord,
        compressor: InlineBgzfCompressor,
        counts: TagTranslationCounts,
    },
}

struct ActiveInput {
    index: usize,
    path: PathBuf,
    segment: Segment,
}

impl ActiveInput {
    fn next(
        &mut self,
        translation: &TagTranslation,
        verify_crc: bool,
    ) -> io::Result<Option<Vec<u8>>> {
        match &mut self.segment {
            Segment::Copy { frames, header_remaining, decompressor } => loop {
                let Some(block) = frames.next()? else {
                    if *header_remaining != 0 {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "input ended inside its BAM header",
                        ));
                    }
                    info!(
                        "{}: {} normalized BGZF bytes read",
                        self.path.display(),
                        frames.compressed_bytes
                    );
                    return Ok(None);
                };
                if *header_remaining == 0 {
                    return Ok(Some(block.data));
                }
                let mut decoded = Vec::new();
                fgumi_bgzf::decompress_block_into_opts(
                    &block,
                    decompressor,
                    &mut decoded,
                    verify_crc,
                )?;
                let skip = usize::try_from((*header_remaining).min(decoded.len() as u64))
                    .map_err(io::Error::other)?;
                *header_remaining -= skip as u64;
                if skip < decoded.len() {
                    return fgumi_bgzf::compress_to_vec(&decoded[skip..], 0).map(Some);
                }
            },
            Segment::Rewrite { decoder, record, compressor, counts } => {
                if decoder.fill_buf()?.is_empty() {
                    for ((_, tag), count) in &counts.undeclared {
                        warn!(
                            "{}: {count} read(s) had an undeclared {tag:?} tag; values were left unchanged",
                            self.path.display()
                        );
                    }
                    return Ok(None);
                }
                // A raw record is one indivisible unit; retain at most one plus
                // the compressor's single-block workspace, even for long reads.
                let count = fgumi_raw_bam::read_raw_record(decoder, record)?;
                if count < fgumi_raw_bam::MIN_BAM_RECORD_LEN {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid BAM record block_size",
                    ));
                }
                validate_record(record)?;
                let index = self.index;
                let path = &self.path;
                translation.rewrite(index, record.as_mut_vec(), |report| {
                    let (first, collision) = counts.observe(&report);
                    if first {
                        warn!(
                            "{}: undeclared {:?} tag {} left unchanged",
                            path.display(),
                            report.tag,
                            report.value
                        );
                    }
                    if collision {
                        warn!(
                            "{}: undeclared {:?} tag names a freshly minted header ID {}",
                            path.display(),
                            report.tag,
                            report.value
                        );
                    }
                });
                let length = u32::try_from(record.len()).map_err(io::Error::other)?;
                compressor.write_all(&length.to_le_bytes())?;
                compressor.write_all(record)?;
                // Returning a partial compressed block on every record would
                // destroy throughput; read until the compressor emits a block.
                let mut bytes = Vec::new();
                compressor.write_blocks_to(&mut bytes)?;
                Ok(Some(bytes))
            }
        }
    }
}

fn validate_record(body: &[u8]) -> io::Result<()> {
    let invalid = || {
        io::Error::new(io::ErrorKind::InvalidData, "invalid BAM record layout or auxiliary fields")
    };
    let view = fgumi_raw_bam::RawRecordView::try_new(body).ok_or_else(invalid)?;
    let aux_offset = fgumi_raw_bam::aux_data_offset_from_record(body).ok_or_else(invalid)?;
    if aux_offset > body.len()
        || view.l_read_name() == 0
        || body[32 + usize::from(view.l_read_name()) - 1] != 0
    {
        return Err(invalid());
    }
    let aux = &body[aux_offset..];
    let parsed: usize =
        fgumi_raw_bam::RawTagsView::new(aux).iter().map(|entry| 3 + entry.value_bytes.len()).sum();
    if parsed != aux.len() {
        return Err(invalid());
    }
    Ok(())
}

/// How the input at zero-based `index` is named in errors: `input N (path)`.
/// The sort's boundary scan names inputs the same way.
pub(crate) fn input_label(index: usize, path: &Path) -> String {
    format!("input {} ({})", index + 1, path.display())
}

/// The reader an input's body is consumed through: a stream's read buffer when
/// one is set (a regular file has no writer to wait on, so it gets none), else
/// the prefetch thread `async_reader` asks for.
fn body_reader(
    reader: Box<dyn Read + Send>,
    stream: bool,
    read_buffer: usize,
    async_reader: bool,
) -> io::Result<Box<dyn Read + Send>> {
    super::stream_reader(reader, if stream { read_buffer } else { 0 }, async_reader)
}

/// The inputs as one stream of whole BGZF blocks, each tagged with its input's
/// index: the merged header (tagged as the first input), then each input's body.
/// A block never holds bytes of two inputs, so the sort's boundary scan can
/// require each input to end on a record boundary.
struct SplicedBlocks {
    inputs: VecDeque<(usize, PreparedInput)>,
    active: Option<ActiveInput>,
    /// Whole BGZF blocks of one input (or the merged header) not yet returned.
    staged: Cursor<Vec<u8>>,
    /// The input `staged` belongs to.
    staged_source: u32,
    translation: Arc<TagTranslation>,
    verify_crc: bool,
    read_buffer: usize,
    async_reader: bool,
    watch: Option<StreamWatch>,
    failed: bool,
    emitted: u64,
}

impl SplicedBlocks {
    fn activate(&mut self, index: usize, mut input: PreparedInput) -> Result<()> {
        let stream = input.identity.is_none();
        let reader = if let Some(replay) = input.replay.take() {
            replay
        } else {
            let (reader, identity) = open_input(index, &input.path, self.watch.as_ref())?;
            ensure!(identity == input.identity, "input changed since header preparation");
            normalize(reader, &input.path)?.0
        };
        // Earlier streams have ended, so the last one can no longer wait on a
        // program blocked writing another.
        if !self.inputs.iter().any(|(_, later)| later.identity.is_none())
            && let Some(watch) = self.watch.take()
        {
            watch.end();
        }
        if self.async_reader && !(stream && self.read_buffer > 0) {
            info!("{}: async reader enabled", input_label(index, &input.path));
        }
        let reader = body_reader(reader, stream, self.read_buffer, self.async_reader)?;
        debug!(
            "Input {} ({}) begins at spliced compressed offset {}",
            index + 1,
            input.path.display(),
            self.emitted
        );
        let frames = FramedInput {
            reader: Box::new(BufReader::with_capacity(INPUT_BUFFER, reader)),
            last_eof: false,
            compressed_bytes: 0,
        };
        let segment = if input.rewrite {
            let bytes = FramedBytes { frames, bytes: Cursor::new(Vec::new()) };
            let mut decoder = FgumiBgzfReader::new(Box::new(bytes), self.verify_crc);
            let skipped =
                io::copy(&mut decoder.by_ref().take(input.header_length), &mut io::sink())?;
            ensure!(skipped == input.header_length, "input ended inside its BAM header");
            Segment::Rewrite {
                decoder: Box::new(decoder),
                record: RawRecord::new(),
                compressor: InlineBgzfCompressor::new(0),
                counts: TagTranslationCounts::default(),
            }
        } else {
            Segment::Copy {
                frames,
                header_remaining: input.header_length,
                decompressor: Decompressor::new(),
            }
        };
        self.active = Some(ActiveInput { index, path: input.path, segment });
        Ok(())
    }

    fn refill(&mut self) -> io::Result<bool> {
        loop {
            crate::termination::check().map_err(io::Error::other)?;
            if let Some(active) = &mut self.active {
                let result = active.next(&self.translation, self.verify_crc);
                let context = |error: io::Error| {
                    io::Error::new(
                        error.kind(),
                        format!("{}: {error}", input_label(active.index, &active.path)),
                    )
                };
                let source = u32::try_from(active.index).map_err(io::Error::other)?;
                match result.map_err(context)? {
                    Some(bytes) if !bytes.is_empty() => {
                        self.staged = Cursor::new(bytes);
                        self.staged_source = source;
                        return Ok(true);
                    }
                    Some(_) => {}
                    None => {
                        if let Segment::Rewrite { compressor, .. } = &mut active.segment {
                            compressor.flush()?;
                            let mut bytes = Vec::new();
                            compressor.write_blocks_to(&mut bytes)?;
                            self.active = None;
                            if !bytes.is_empty() {
                                self.staged = Cursor::new(bytes);
                                self.staged_source = source;
                                return Ok(true);
                            }
                        } else {
                            self.active = None;
                        }
                    }
                }
            } else if let Some((index, input)) = self.inputs.pop_front() {
                let path = input.path.clone();
                self.activate(index, input)
                    .with_context(|| format!("open body of {}", input_label(index, &path)))
                    .map_err(|error| io::Error::other(format!("{error:#}")))?;
            } else {
                return Ok(false);
            }
        }
    }
}

impl BgzfBlockSource for SplicedBlocks {
    fn next_block(&mut self) -> io::Result<Option<SourcedBlock>> {
        if self.failed {
            return Err(io::Error::other("multi-input source failed on an earlier read"));
        }
        let result = loop {
            match fgumi_bgzf::reader::read_raw_block(&mut self.staged) {
                // Inputs' own EOF markers were validated and dropped; an empty
                // block carries no bytes for the scan.
                Ok(Some(block)) if block.is_eof() => {}
                Ok(Some(block)) => {
                    self.emitted += block.len() as u64;
                    break Ok(Some(SourcedBlock { block, source: self.staged_source }));
                }
                Ok(None) => match self.refill() {
                    Ok(true) => {}
                    Ok(false) => break Ok(None),
                    Err(error) => break Err(error),
                },
                Err(error) => break Err(error),
            }
        };
        if result.is_err() {
            self.failed = true;
        }
        result
    }
}

#[cfg(test)]
#[path = "spliced_alignment/stream_tests.rs"]
mod stream_tests;
#[cfg(test)]
mod tests;

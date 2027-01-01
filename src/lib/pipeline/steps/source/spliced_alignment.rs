//! One logical BGZF BAM stream over independently headed alignment inputs.
//!
//! Regular inputs are reopened with identity checks and independent positional
//! cursors. Streams retain their original decoder/replay state. The reader hands
//! on an input's compressed blocks or, if it is not BGZF, its SAM lines, BAM bytes
//! or CRAM slices; it inflates only the block holding a BAM's header boundary, and
//! plain gzip, which cannot be split. Inputs that are not BGZF, or whose
//! RG or PG IDs are renamed, are converted by the steps of [`input_lane`]; the
//! ordinary sort front still owns parallel inflate and all key state.

use std::collections::{HashSet, VecDeque};
use std::fs::{File, Metadata};
use std::io::{self, BufReader, Read};
use std::os::fd::AsFd;
use std::os::unix::fs::{FileExt, MetadataExt};
use std::path::{Path, PathBuf};
#[cfg(feature = "cram")]
use std::sync::{Arc, Mutex};
use std::time::Duration;

use anyhow::{Context, Result, ensure};
use fgumi_bam_io::header::reconcile::{
    DictionaryValidation, ProgramCollisions, reconcile_headers, validate_dictionary,
};
use fgumi_bam_io::header::translate::TagTranslation;
use fgumi_bam_io::sam_input::{AlignmentStream, classify_stream, read_sam_header};
use fgumi_bam_io::{ChainedReader, TeeReader, read_prefix};
use fgumi_bgzf::{Decompressor, RawBgzfBlock};
#[cfg(feature = "cram")]
use fgumi_htslib::CramReader;
use fgumi_pipeline_io::{BgzfBlockSource, SourcedBlock};
use log::{info, warn};
use noodles::sam::Header;

use super::InputSource;
use super::read_sam_chunks::ReadSamState;
use crate::pipeline::steps::types::SamChunk;
use input_lane::{Encoded, InputLane, LaneContext};
use stream_watch::{STALL_THRESHOLD, StreamWatch};

pub(crate) mod input_lane;
mod stream_watch;

const INPUT_BUFFER: usize = 256 * 1024;

/// Bytes of BAM, or at least of SAM text, the reader hands on at a time from an
/// input that is not BGZF.
const CONVERT_CHUNK: usize = 1024 * 1024;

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
    replay: Option<InputBody>,
    /// Length of the BAM header its body starts with; `0` for SAM and CRAM.
    header_length: u64,
    /// Some of its RG or PG IDs are renamed.
    rewrite: bool,
    /// Its body is BGZF, so its blocks can go to the sort front as they are. True
    /// of a BGZF BAM compressed again with gzip, which the reader removes.
    pass_through: bool,
    is_cram: bool,
}

/// Parsed input metadata and retained stream state, before body consumption.
pub(crate) struct PreparedInputs {
    header: Header,
    inputs: Vec<PreparedInput>,
    translation: TagTranslation,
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

/// An open input, by what its bytes are.
enum InputBody {
    /// BGZF blocks of a BAM, header first.
    Bgzf(Box<dyn Read + Send>),
    /// BAM bytes without BGZF framing, header first.
    Bam(Box<dyn Read + Send>),
    /// SAM text: header first as opened, records only once [`read_header`] has run.
    Sam(Box<dyn Read + Send>),
    #[cfg(feature = "cram")]
    Cram(Box<CramBody>),
}

impl InputBody {
    /// What an already-open input holds. A CRAM's slices are left undecoded, so
    /// preparing one starts no thread and holds no decoded data.
    fn open(reader: Box<dyn Read + Send>, path: &Path) -> Result<Self> {
        let reader = Box::new(BufReader::with_capacity(INPUT_BUFFER, reader));
        Ok(match classify_stream(reader, path)? {
            AlignmentStream::Bgzf(reader) => Self::Bgzf(reader),
            AlignmentStream::UnframedBam(reader) => Self::Bam(reader),
            AlignmentStream::Text(reader) => Self::Sam(reader),
            #[cfg(feature = "cram")]
            AlignmentStream::Cram(reader) => Self::Cram(Box::new(CramBody::open(reader, path)?)),
            #[cfg(not(feature = "cram"))]
            AlignmentStream::Cram(_) => return Err(fgumi_bam_io::cram_input_unsupported(path)),
        })
    }

    fn is_cram(&self) -> bool {
        match self {
            Self::Bgzf(_) | Self::Bam(_) | Self::Sam(_) => false,
            #[cfg(feature = "cram")]
            Self::Cram(_) => true,
        }
    }
}

/// An open CRAM, whose header is read.
#[cfg(feature = "cram")]
struct CramBody {
    slices: CramReader,
    header: Header,
    /// What `slices` reads from.
    source: SharedReader,
}

#[cfg(feature = "cram")]
impl CramBody {
    fn open(reader: Box<dyn Read + Send>, path: &Path) -> Result<Self> {
        let source = SharedReader(Arc::new(Mutex::new(reader)));
        let (slices, header) =
            fgumi_bam_io::cram_input::open_cram_reader(Box::new(source.clone()), path)?;
        Ok(Self { slices, header, source })
    }

    /// The slices, with the rest of the file read through `wrap` of its reader.
    fn into_slices(
        self,
        wrap: impl FnOnce(Box<dyn Read + Send>) -> io::Result<Box<dyn Read + Send>>,
    ) -> io::Result<CramReader> {
        let mut source = self.source.lock();
        let reader = std::mem::replace(&mut *source, Box::new(io::empty()));
        *source = wrap(reader)?;
        drop(source);
        Ok(self.slices)
    }
}

/// A reader that can be wrapped after another reader has taken it over, as a
/// [`CramReader`] does to read the header, long before the input's turn comes.
/// Never contended: only the thread reading the CRAM locks it.
#[cfg(feature = "cram")]
#[derive(Clone)]
struct SharedReader(Arc<Mutex<Box<dyn Read + Send>>>);

#[cfg(feature = "cram")]
impl SharedReader {
    fn lock(&self) -> std::sync::MutexGuard<'_, Box<dyn Read + Send>> {
        self.0.lock().unwrap_or_else(std::sync::PoisonError::into_inner)
    }
}

/// Held by a CRAM being read and by each of its slices not yet decoded: either
/// keeps the file open, with the reference sequences loaded for it.
#[cfg(feature = "cram")]
type OpenCram = std::sync::Arc<()>;

#[cfg(feature = "cram")]
impl Read for SharedReader {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        self.lock().read(output)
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

/// Read the header `body` starts with. Returns it, the length in BAM bytes it
/// still takes at the start of the returned body, and that body: a BAM's from its
/// first byte again, a SAM's or CRAM's from its first record.
fn read_header(body: InputBody, path: &Path) -> Result<(Header, u64, InputBody)> {
    Ok(match body {
        InputBody::Bgzf(reader) => {
            // Noodles reads one block at a time here, unlike the batched body decoder,
            // so each retained stream needs only its header-region replay.
            let bgzf = noodles::bgzf::io::Reader::new(TeeReader::new(reader));
            let (header, length, bgzf) = read_bam_header(bgzf)?;
            let (prefix, rest) = bgzf.into_inner().into_parts();
            (header, length, InputBody::Bgzf(Box::new(ChainedReader::new(prefix, rest))))
        }
        InputBody::Bam(reader) => {
            let (header, length, tee) = read_bam_header(TeeReader::new(reader))?;
            let (prefix, rest) = tee.into_parts();
            (header, length, InputBody::Bam(Box::new(ChainedReader::new(prefix, rest))))
        }
        InputBody::Sam(text) => {
            let (header, records) = read_sam_header(text, path)?;
            (header, 0, InputBody::Sam(records))
        }
        #[cfg(feature = "cram")]
        InputBody::Cram(mut cram) => (std::mem::take(&mut cram.header), 0, InputBody::Cram(cram)),
    })
}

/// The BAM header at the start of `reader`, and how many bytes it took.
fn read_bam_header<R: Read>(reader: R) -> io::Result<(Header, u64, R)> {
    let mut bam = noodles::bam::io::Reader::from(Counted { inner: reader, consumed: 0 });
    let header = bam.read_header()?;
    let Counted { inner, consumed } = bam.into_inner();
    Ok((header, consumed, inner))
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
            let ((mut header, header_length, replay), identity) =
                std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| -> Result<_> {
                    let (reader, identity) = open_input(index, path, watch.as_ref())?;
                    Ok((read_header(InputBody::open(reader, path)?, path)?, identity))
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
            let is_cram = replay.is_cram();
            has_cram |= is_cram;
            let pass_through = matches!(replay, InputBody::Bgzf(_));
            inputs.push(PreparedInput {
                path: path.clone(),
                identity,
                replay: if stream { Some(replay) } else { None },
                header_length,
                rewrite: false,
                pass_through,
                is_cram,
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
            translation: TagTranslation::new(reconciled.input_renames),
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

    /// Feed the sort's existing parallel-inflate BAM front, directly or, when any
    /// input is not BGZF or has IDs to rename, through the [`InputLane`].
    pub(crate) fn into_source(self) -> Result<InputSource> {
        let mut header_bytes = Vec::new();
        fgumi_bam_io::write_bam_header(&mut header_bytes, &self.header)?;
        let convert = self.inputs.iter().any(|input| input.rewrite || !input.pass_through);
        let context = convert.then(|| LaneContext {
            labels: self
                .inputs
                .iter()
                .enumerate()
                .map(|(index, input)| input_label(index, &input.path))
                .collect(),
            header_lengths: self.inputs.iter().map(|input| input.header_length).collect(),
            renamed: self.inputs.iter().map(|input| input.rewrite).collect(),
            header: self.header.clone(),
            translation: self.translation,
            verify_crc: self.verify_crc,
        });
        let blocks = SplicedBlocks {
            inputs: self.inputs.into_iter().enumerate().collect(),
            active: None,
            staged: stored_blocks(&header_bytes)?.into_iter().map(SplicedEvent::Ready).collect(),
            staged_source: 0,
            verify_crc: self.verify_crc,
            read_buffer: self.read_buffer,
            async_reader: self.async_reader,
            watch: self.watch,
            last_cram: std::sync::Weak::new(),
            failed: false,
        };
        let blocks = match context {
            Some(context) => SplicedInput::Lane(Box::new(InputLane::new(blocks, context))),
            None => SplicedInput::Blocks(Box::new(WholeBlocks(blocks))),
        };
        Ok(InputSource::SplicedBam { blocks, header: self.header, has_cram: self.has_cram })
    }
}

/// How a chain reads several spliced alignment inputs.
pub enum SplicedInput {
    /// Every input is BGZF and none has IDs to rename: blocks go to the sort front
    /// as they are.
    Blocks(Box<dyn BgzfBlockSource>),
    /// Some inputs are converted, or their records renamed, on the worker pool first.
    Lane(Box<InputLane>),
}

/// `bytes` as stored (level 0) BGZF blocks.
fn stored_blocks(bytes: &[u8]) -> io::Result<Vec<RawBgzfBlock>> {
    let mut compressor = fgumi_bgzf::InlineBgzfCompressor::new(0);
    compressor.write_all(bytes)?;
    compressor.flush()?;
    Ok(take_stored_blocks(&mut compressor))
}

/// The blocks `compressor` has completed.
fn take_stored_blocks(compressor: &mut fgumi_bgzf::InlineBgzfCompressor) -> Vec<RawBgzfBlock> {
    compressor.take_blocks().into_iter().map(|block| RawBgzfBlock { data: block.data }).collect()
}

/// Validates each input's block framing, block sizes and final EOF independently,
/// before its bytes can be followed by another source. Empty markers inside an
/// input are legal.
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
                // Later steps size memory from this claim without checking it.
                fgumi_bgzf::uncompressed_size(&block.data)?;
                return Ok(Some(block));
            }
        }
    }
}

/// The one input whose body is being read.
struct ActiveInput {
    index: usize,
    path: PathBuf,
    body: ActiveBody,
    /// Bytes read from a body that is not BGZF.
    converted_bytes: u64,
}

enum ActiveBody {
    Blocks(BlockInput),
    Bam(Box<dyn Read + Send>),
    Sam(ReadSamState),
    #[cfg(feature = "cram")]
    Cram(CramReader, OpenCram),
}

impl ActiveInput {
    /// The input's next pieces (rarely none, or more than one), or `None` at its
    /// end.
    fn next(&mut self, verify_crc: bool) -> io::Result<Option<Vec<SplicedEvent>>> {
        let (piece, size, kind) = match &mut self.body {
            ActiveBody::Blocks(input) => {
                let event = if input.rename { SplicedEvent::Rename } else { SplicedEvent::Ready };
                let Some(blocks) = input.next(verify_crc)? else {
                    let size = input.frames.compressed_bytes;
                    info!("{}: {size} bytes of BGZF read", self.path.display());
                    return Ok(None);
                };
                return Ok(Some(blocks.into_iter().map(event).collect()));
            }
            ActiveBody::Bam(reader) => {
                let mut bytes = vec![0; CONVERT_CHUNK];
                let size = read_prefix(reader, &mut bytes)?;
                bytes.truncate(size);
                ((size > 0).then_some(Encoded::Bam(bytes)), size, "BAM")
            }
            ActiveBody::Sam(lines) => match lines.read_next_chunk(CONVERT_CHUNK)? {
                Some((bytes, line_offsets)) => {
                    let size = bytes.len();
                    let lines = SamChunk { batch_serial: 0, bytes, line_offsets };
                    (Some(Encoded::Sam(lines)), size, "SAM records")
                }
                None => (None, 0, "SAM records"),
            },
            #[cfg(feature = "cram")]
            ActiveBody::Cram(slices, open) => match slices.next_slice()? {
                Some(job) => {
                    let size = usize::try_from(job.compressed_bytes()).map_err(io::Error::other)?;
                    let decode_memory = job.decoded_size_estimate()?;
                    let open = OpenCram::clone(open);
                    (Some(Encoded::Cram { job, decode_memory, open }), size, "CRAM slices")
                }
                None => (None, 0, "CRAM slices"),
            },
        };
        self.converted_bytes += size as u64;
        if piece.is_none() {
            // Not the file's size: headers may not count, and gzip is already inflated.
            info!("{}: {} bytes of {kind} read", self.path.display(), self.converted_bytes);
        }
        Ok(piece.map(|piece| vec![SplicedEvent::Piece(piece)]))
    }
}

/// Fills each read's buffer unless the input ends, so that where [`ReadSamState`]
/// cuts chunks depends on the text alone, not on how much a pipe returns per read.
struct FullReads<R>(R);

impl<R: Read> Read for FullReads<R> {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        read_prefix(&mut self.0, output)
    }
}

/// The lines of SAM text that `reader` holds.
fn sam_lines(reader: impl Read + Send + 'static) -> ReadSamState {
    ReadSamState::new(Box::new(BufReader::with_capacity(INPUT_BUFFER, FullReads(reader))))
}

/// A BGZF input's body.
struct BlockInput {
    frames: FramedInput,
    /// Its records are renamed later, so its blocks go on whole, header included.
    rename: bool,
    /// Header bytes still to drop; `0` from the start for a renamed input.
    header_remaining: u64,
    decompressor: Decompressor,
}

impl BlockInput {
    /// The input's next blocks (rarely none, or more than one), or `None` at its
    /// end.
    fn next(&mut self, verify_crc: bool) -> io::Result<Option<Vec<RawBgzfBlock>>> {
        let Some(block) = self.frames.next()? else {
            if self.header_remaining != 0 {
                return Err(ends_inside_header());
            }
            return Ok(None);
        };
        if self.header_remaining == 0 {
            return Ok(Some(vec![block]));
        }
        let mut decoded = Vec::new();
        fgumi_bgzf::decompress_block_into_opts(
            &block,
            &mut self.decompressor,
            &mut decoded,
            verify_crc,
        )?;
        let skip = usize::try_from(self.header_remaining.min(decoded.len() as u64))
            .map_err(io::Error::other)?;
        self.header_remaining -= skip as u64;
        stored_blocks(&decoded[skip..]).map(Some)
    }
}

fn ends_inside_header() -> io::Error {
    io::Error::new(io::ErrorKind::UnexpectedEof, "input ended inside its BAM header")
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

/// What the splice reads next.
enum SplicedEvent {
    /// A block of the merged header or of an input that is not renamed, holding
    /// final bytes.
    Ready(RawBgzfBlock),
    /// A block of an input whose records are to be renamed, its own header
    /// included.
    Rename(RawBgzfBlock),
    /// Part of an input that is not BGZF.
    Piece(Encoded),
    /// The current input has ended.
    End,
}

/// The inputs as one stream of BGZF blocks and pieces to be made into blocks, each
/// tagged with its input's index: the merged header (tagged as the first input),
/// then each input's body. None holds bytes of two inputs, so the sort's boundary
/// scan can require each input to end on a record boundary.
struct SplicedBlocks {
    inputs: VecDeque<(usize, PreparedInput)>,
    active: Option<ActiveInput>,
    /// Pieces of one input (or the merged header) not yet returned.
    staged: VecDeque<SplicedEvent>,
    /// The input `staged` belongs to.
    staged_source: u32,
    verify_crc: bool,
    read_buffer: usize,
    async_reader: bool,
    watch: Option<StreamWatch>,
    /// The CRAM read last, while it is open.
    last_cram: std::sync::Weak<()>,
    failed: bool,
}

impl SplicedBlocks {
    fn activate(&mut self, index: usize, mut input: PreparedInput) -> Result<()> {
        let stream = input.identity.is_none();
        let body = if let Some(replay) = input.replay.take() {
            replay
        } else {
            let (reader, identity) = open_input(index, &input.path, self.watch.as_ref())?;
            ensure!(identity == input.identity, "input changed since header preparation");
            match InputBody::open(reader, &input.path)? {
                // Its header is not part of its body.
                text @ InputBody::Sam(_) => read_header(text, &input.path)?.2,
                body => body,
            }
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
        let read = |reader| body_reader(reader, stream, self.read_buffer, self.async_reader);
        let body = match body {
            InputBody::Bgzf(reader) => ActiveBody::Blocks(BlockInput {
                frames: FramedInput {
                    reader: Box::new(BufReader::with_capacity(INPUT_BUFFER, read(reader)?)),
                    last_eof: false,
                    compressed_bytes: 0,
                },
                rename: input.rewrite,
                header_remaining: if input.rewrite { 0 } else { input.header_length },
                decompressor: Decompressor::new(),
            }),
            InputBody::Bam(reader) => ActiveBody::Bam(read(reader)?),
            InputBody::Sam(reader) => ActiveBody::Sam(sam_lines(read(reader)?)),
            #[cfg(feature = "cram")]
            InputBody::Cram(cram) => {
                let open = OpenCram::default();
                self.last_cram = OpenCram::downgrade(&open);
                ActiveBody::Cram(cram.into_slices(read)?, open)
            }
        };
        self.active = Some(ActiveInput { index, path: input.path, body, converted_bytes: 0 });
        Ok(())
    }

    /// Whether the next input is a CRAM that must wait for slices of the one before
    /// it to be decoded. Only one is open at a time, or many small ones could use
    /// up the process's file handles, and each would load its own copy of the
    /// reference.
    fn awaits_cram(&self) -> bool {
        self.active.is_none()
            && self.staged.is_empty()
            && self.inputs.front().is_some_and(|(_, input)| input.is_cram)
            && self.last_cram.strong_count() > 0
    }

    /// The next event and the input it belongs to, or `None` after the last
    /// input's end. Fails for good once it has failed.
    fn next_event(&mut self) -> io::Result<Option<(u32, SplicedEvent)>> {
        if self.failed {
            return Err(io::Error::other("multi-input source failed on an earlier read"));
        }
        let result = self.read_event();
        self.failed = result.is_err();
        result
    }

    fn read_event(&mut self) -> io::Result<Option<(u32, SplicedEvent)>> {
        loop {
            if let Some(event) = self.staged.pop_front() {
                return Ok(Some((self.staged_source, event)));
            }
            crate::termination::check().map_err(io::Error::other)?;
            if let Some(active) = &mut self.active {
                self.staged_source = u32::try_from(active.index).map_err(io::Error::other)?;
                let events = active.next(self.verify_crc).map_err(|error| {
                    name_input(&input_label(active.index, &active.path), &error)
                })?;
                if let Some(events) = events {
                    self.staged.extend(events);
                } else {
                    self.active = None;
                    return Ok(Some((self.staged_source, SplicedEvent::End)));
                }
            } else if let Some((index, input)) = self.inputs.pop_front() {
                let path = input.path.clone();
                self.activate(index, input)
                    .with_context(|| format!("open body of {}", input_label(index, &path)))
                    .map_err(|error| io::Error::other(format!("{error:#}")))?;
            } else {
                return Ok(None);
            }
        }
    }
}

/// `error`, led by the input it is about.
fn name_input(label: &str, error: &io::Error) -> io::Error {
    io::Error::new(error.kind(), format!("{label}: {error}"))
}

/// A splice of BGZF inputs, none renamed, as the sort front's block source.
struct WholeBlocks(SplicedBlocks);

impl BgzfBlockSource for WholeBlocks {
    fn next_block(&mut self) -> io::Result<Option<SourcedBlock>> {
        loop {
            match self.0.next_event()? {
                Some((source, SplicedEvent::Ready(block))) => {
                    return Ok(Some(SourcedBlock { block, source }));
                }
                Some((_, SplicedEvent::End)) => {}
                Some((_, SplicedEvent::Rename(_) | SplicedEvent::Piece(_))) => {
                    unreachable!("a splice with an input to convert is read by the input lane")
                }
                None => return Ok(None),
            }
        }
    }
}

#[cfg(test)]
#[path = "spliced_alignment/stream_tests.rs"]
mod stream_tests;
#[cfg(test)]
mod tests;

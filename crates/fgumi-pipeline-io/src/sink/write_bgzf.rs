//! `WriteBgzfFile` sink step. `Serial + Affinity::Writer` by default, or
//! `StepKind::Detached` (its own dedicated thread, off the pool) when built
//! via [`WriteBgzfFile::with_detached`] — used only on the standalone-sort
//! terminal (lever 2, legacy "N + 2"). Receives pre-compressed `BgzfBlock`s
//! from `BgzfCompress` and writes them directly to disk. With an inline BAI
//! indexer attached ([`WriteBgzfFile::with_bai_index`] or
//! [`WriteBgzfFile::with_bai_index_from_header`]) it joins each block's index
//! manifest against its own compressed offset and writes the `.bai` sidecar
//! once the stream has finished cleanly.

use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Weak};

use fgumi_bam_io::{
    BAI_MAX_REFERENCE_LENGTH, BaiBuilder, BaiReferenceTooLong, OutputSink, close_buffered,
    is_stdout_path, open_output_writer, write_bai_index, write_bai_index_with_mode,
};
use fgumi_bgzf::{BGZF_EOF, BGZF_MAX_BLOCK_SIZE, InlineBgzfCompressor};
use noodles::sam::Header;
use parking_lot::Mutex;

use crate::types::BgzfBlock;
use fgumi_pipeline_core::{
    external_wait,
    header::HeaderHandle,
    step::{
        Affinity, CounterSpec, DetachedGroup, Step, StepCtx, StepKind, StepOutcome, StepProfile,
    },
};

/// Counter slot index: compressed bytes written to the fd this call.
const BYTES_WRITTEN: usize = 0;

/// `Serial + sticky` BAM sink (or `Detached` — see [`Self::with_detached`])
/// that consumes pre-compressed `BgzfBlock`s.
pub struct WriteBgzfFile {
    /// Shared with the [`DeferredOpen`] of a sink built by [`Self::deferred`],
    /// which moves it from `Unopened` to `Open`.
    state: Arc<Mutex<SinkState>>,
    /// The output path, checked and named by
    /// [`Self::with_bai_index_from_header`].
    path: PathBuf,
    name: &'static str,
    /// When `Some`, advertise `StepKind::Detached` so the framework drives this
    /// sink on its own dedicated driver thread (off the work-stealing pool) in the
    /// given [`DetachedGroup`], instead of `Serial + Affinity::Writer`. The caller
    /// (e.g. the sort chain) supplies the group via [`Self::with_detached`], so
    /// this generic sink carries no chain-specific grouping. `None` (the default)
    /// keeps the pool-scheduled writer that every other chain uses.
    detached_group: Option<DetachedGroup>,
    /// Whether the step claims a sticky worker slot (see [`Self::with_sticky`]).
    sticky: bool,
}

/// Lifecycle of the sink's output.
// One per sink, the same footprint as the `Option<WriterState>` it replaced;
// boxing `Open` would only add an indirection to every block write.
#[allow(clippy::large_enum_variant)]
enum SinkState {
    /// Built by [`WriteBgzfFile::deferred`]; the file does not exist until
    /// [`DeferredOpen::open`] runs.
    Unopened {
        /// The index requested (by either method) before the open, or from
        /// its `on_created`, which [`DeferredOpen::open_then`] attaches when it
        /// installs the open writer.
        bai: Option<BaiRequest>,
        /// The length of the longest reference in the eager header the open
        /// will write, or `None` for a header resolved at run time.
        longest_ref: Option<usize>,
        /// Whether [`DeferredOpen::open_then`] has created (truncated) the
        /// file: the sink is still unopened only while `on_created` runs.
        created: bool,
    },
    /// The file is open and its header written (or pending on a handle).
    Open(WriterState),
    /// The stream was finished (EOF written) or abandoned.
    Closed,
}

impl SinkState {
    /// The open writer, if any.
    #[cfg(test)]
    fn as_mut(&mut self) -> Option<&mut WriterState> {
        match self {
            Self::Open(state) => Some(state),
            Self::Unopened { .. } | Self::Closed => None,
        }
    }

    /// Take the open writer, leaving the sink `Closed`.
    fn take(&mut self) -> Option<WriterState> {
        match std::mem::replace(self, Self::Closed) {
            Self::Open(state) => Some(state),
            other => {
                *self = other;
                None
            }
        }
    }
}

struct WriterState {
    /// Boxed rather than a concrete `File` so a `-`/stdout path (opened via
    /// [`open_output_writer`]) and a regular file share one type: stdout is
    /// non-seekable, so this can no longer be `BufWriter<File>`.
    out: BufWriter<Box<dyn OutputSink>>,
    pending_header: Option<PendingHeader>,
    /// Cumulative compressed bytes written so far, header included. Used to
    /// attribute each joined block's constituent BGZF blocks to their
    /// physical (compressed) file offsets for inline BAI indexing.
    coffset: u64,
    /// Present only when [`WriteBgzfFile::with_bai_index`] or
    /// [`WriteBgzfFile::with_bai_index_from_header`] was called. `None` for
    /// every writer that doesn't build an inline index.
    bai: Option<BaiSink>,
    /// The number of reference sequences in the header this writer wrote, or
    /// `None` while that header is pending on a handle.
    header_refs: Option<usize>,
    /// The length of the longest reference in the header this writer wrote
    /// (`0` with no reference, or while that header is pending).
    longest_ref: usize,
}

/// Per-writer inline BAI indexing state: the [`BaiBuilder`] accumulating
/// resolved chunks, the running physical block-number watermark (continuing
/// across batches so block numbers stay globally unique and monotonic), the
/// reference count to build the final index with (the caller's, from
/// [`WriteBgzfFile::with_bai_index`]; or the written header's, from
/// [`WriteBgzfFile::with_bai_index_from_header`], filled in when a pending
/// header is written), and the sidecar path to write it to.
struct BaiSink {
    bai: BaiBuilder,
    next_block_no: u64,
    num_refs: usize,
    sidecar_path: PathBuf,
    /// The permission bits of the earlier index removed from `sidecar_path`
    /// for this one, which the new index is written with; `None` (no earlier
    /// index, or not Unix) writes it with a new file's.
    mode: Option<u32>,
}

#[cfg(test)]
thread_local! {
    /// Run (once) by the next [`WriteBgzfFile::with_bai_index_from_header`]
    /// on this thread just before it takes the sink's lock: a test's stand-in
    /// for an open racing the request.
    static BEFORE_INDEX_LOCK: std::cell::RefCell<Option<Box<dyn FnOnce()>>> =
        const { std::cell::RefCell::new(None) };
}

/// An inline BAI index requested of a deferred sink that is not open yet.
#[derive(Clone)]
struct BaiRequest {
    sidecar_path: PathBuf,
    /// The caller's reference count ([`WriteBgzfFile::with_bai_index`]), or
    /// `None` to count the references of the header the sink writes
    /// ([`WriteBgzfFile::with_bai_index_from_header`]).
    num_refs: Option<usize>,
    /// Whether an earlier index at `sidecar_path` was already removed for
    /// this request.
    old_removed: bool,
    /// The permission bits of that earlier index, if there was one.
    old_mode: Option<u32>,
}

impl BaiRequest {
    /// A request for `sidecar_path` whose earlier index is not removed yet.
    fn new(sidecar_path: PathBuf, num_refs: Option<usize>) -> Self {
        Self { sidecar_path, num_refs, old_removed: false, old_mode: None }
    }

    /// Remove the earlier index at the sidecar path, unless already done,
    /// keeping its permission bits for the new one.
    fn remove_old_sidecar(&mut self) -> io::Result<()> {
        if !self.old_removed {
            self.old_mode = remove_old_sidecar(&self.sidecar_path)?;
            self.old_removed = true;
        }
        Ok(())
    }
}

impl WriterState {
    /// Attach a fresh inline BAI indexer writing to `sidecar_path`, counting
    /// `num_refs` references, or with `None` the references of the header
    /// this writer wrote, and written with the permission bits `mode` (see
    /// [`BaiSink::mode`]).
    fn attach_bai(&mut self, sidecar_path: PathBuf, num_refs: Option<usize>, mode: Option<u32>) {
        let num_refs = num_refs.unwrap_or(self.header_refs.unwrap_or(0));
        self.bai = Some(BaiSink {
            bai: BaiBuilder::new(),
            next_block_no: 0,
            num_refs,
            sidecar_path,
            mode,
        });
    }
}

/// Transform applied to the aligner's runtime-resolved header before it is
/// written. Lets a post-`Align` stage (sort-order rewrite, consensus header,
/// clip) re-apply its header change on top of the resolved header — which
/// carries the aligner's runtime `@PG`/`@RG`/`@CO` — instead of discarding that
/// provenance by writing a build-time header.
///
/// An `Arc` so a stage tee can snapshot the transform as of its boundary while
/// the builder keeps (and keeps composing) its own copy for the main sink.
pub type ResolvedHeaderTransform = Arc<dyn Fn(Header) -> io::Result<Header> + Send + Sync>;

/// A deferred header once `handle` resolves, with `transform` (if any)
/// re-applied on top of it: `Ok(None)` while it is still pending, `Err` if the
/// handle was poisoned or the transform failed. Shared by the BAM and CRAM
/// sinks so both write the same header.
pub(crate) fn resolve_deferred_header(
    handle: &HeaderHandle,
    transform: Option<&ResolvedHeaderTransform>,
) -> io::Result<Option<Header>> {
    let header = match handle.try_get() {
        None => return Ok(None),
        Some(Err(e)) => return Err(e),
        Some(Ok(h)) => h.clone(),
    };
    match transform {
        Some(transform) => transform(header).map(Some),
        None => Ok(Some(header)),
    }
}

struct PendingHeader {
    handle: HeaderHandle,
    compression_level: u32,
    transform: Option<ResolvedHeaderTransform>,
}

/// Remove an earlier run's index at `sidecar`, if any, before the BAM it
/// would sit beside is created (truncated), so an interrupted run never leaves
/// it beside a new BAM. [`check_indexable`] has already refused a sidecar that
/// is not a regular file or that is the output. Returns the removed index's
/// permission bits (`None` when there was none, or off Unix), so the new
/// index can keep them, as overwriting it in place would have.
fn remove_old_sidecar(sidecar: &Path) -> io::Result<Option<u32>> {
    let mode = permission_bits(sidecar);
    match std::fs::remove_file(sidecar) {
        Ok(()) => Ok(mode),
        Err(e) if e.kind() == io::ErrorKind::NotFound => Ok(None),
        Err(e) => Err(io::Error::other(format!(
            "failed to remove the old index {}: {e}",
            sidecar.display()
        ))),
    }
}

/// The `0o777` permission bits of the file at `path`, if it exists.
#[cfg(unix)]
fn permission_bits(path: &Path) -> Option<u32> {
    use std::os::unix::fs::PermissionsExt as _;
    std::fs::metadata(path).ok().map(|m| m.permissions().mode() & 0o777)
}

/// Off Unix there are no permission bits to keep.
#[cfg(not(unix))]
fn permission_bits(_path: &Path) -> Option<u32> {
    None
}

/// The directory `path` would be created in (`.` for a bare file name).
fn parent_dir(path: &Path) -> &Path {
    match path.parent() {
        Some(dir) if !dir.as_os_str().is_empty() => dir,
        _ => Path::new("."),
    }
}

/// The most symlinks followed resolving an output's final name, the usual
/// kernel limit.
const MAX_SYMLINK_HOPS: usize = 40;

/// Fail, with the error creating it would give, when `output`, which does not
/// exist, cannot be created because the directory it would go in is missing:
/// its own (`missing/../out.bam`) or, for a dangling symlink, that of the
/// name its links end at. Final-name links are followed here; the kernel
/// resolves the directories. Reads metadata only.
fn check_creatable(output: &Path) -> io::Result<()> {
    let mut name = output.to_path_buf();
    for _ in 0..=MAX_SYMLINK_HOPS {
        match std::fs::read_link(&name) {
            // `join` keeps an absolute target as is.
            Ok(target) => name = parent_dir(&name).join(target),
            Err(_) => return std::fs::metadata(parent_dir(&name)).map(|_| ()),
        }
    }
    Err(io::Error::other("too many levels of symbolic links"))
}

/// `path` with every symlink and `.`/`..` resolved, or, when it does not
/// exist, its resolved directory joined with its file name; `None` when
/// neither resolves.
fn resolved(path: &Path) -> Option<PathBuf> {
    std::fs::canonicalize(path).ok().or_else(|| {
        let name = path.file_name()?;
        std::fs::canonicalize(parent_dir(path)).ok().map(|dir| dir.join(name))
    })
}

/// Whether `a` and `b` name the same file. On Unix: the same device and
/// inode when both exist (which also catches a hard link), else the same
/// resolved path (which catches a lexical or symlinked-directory alias of a
/// path that does not exist yet). Elsewhere, where there is no inode to
/// compare: the same resolved path, which misses a hard link.
#[cfg(unix)]
fn same_file(a: &Path, b: &Path) -> bool {
    use std::os::unix::fs::MetadataExt as _;
    if a == b {
        return true;
    }
    match (std::fs::metadata(a), std::fs::metadata(b)) {
        (Ok(x), Ok(y)) => x.dev() == y.dev() && x.ino() == y.ino(),
        // Two names of one file either both resolve to it or neither does.
        (Ok(_), Err(_)) | (Err(_), Ok(_)) => false,
        (Err(_), Err(_)) => same_resolved_path(a, b),
    }
}

/// Off Unix: the same path, or the same resolved path (see the Unix
/// version's doc).
#[cfg(not(unix))]
fn same_file(a: &Path, b: &Path) -> bool {
    a == b || same_resolved_path(a, b)
}

/// Whether `a` and `b` both resolve ([`resolved`]) to the same path.
fn same_resolved_path(a: &Path, b: &Path) -> bool {
    matches!((resolved(a), resolved(b)), (Some(x), Some(y)) if x == y)
}

/// The identity of a file: its device and inode on Unix; elsewhere, where
/// there is no inode to compare, its resolved path.
#[cfg(unix)]
type FileId = (u64, u64);
#[cfg(not(unix))]
type FileId = PathBuf;

/// A created output, buffered, and the identity of the file created (`None`
/// for stdout, which creates none).
type CreatedOutput = (BufWriter<Box<dyn OutputSink>>, Option<FileId>);

/// The identity of the file `file` holds open (created at `path`).
#[cfg(unix)]
fn open_file_id(file: &std::fs::File, _path: &Path) -> Option<FileId> {
    use std::os::unix::fs::MetadataExt as _;
    file.metadata().ok().map(|m| (m.dev(), m.ino()))
}

/// Off Unix: the resolved path the file was created at.
#[cfg(not(unix))]
fn open_file_id(_file: &std::fs::File, path: &Path) -> Option<FileId> {
    resolved(path)
}

/// The identity of the file at `path` (following symlinks), if it exists.
#[cfg(unix)]
fn path_file_id(path: &Path) -> Option<FileId> {
    use std::os::unix::fs::MetadataExt as _;
    std::fs::metadata(path).ok().map(|m| (m.dev(), m.ino()))
}

/// Off Unix: the resolved path of an existing `path`.
#[cfg(not(unix))]
fn path_file_id(path: &Path) -> Option<FileId> {
    std::fs::canonicalize(path).ok()
}

/// The error for a sidecar that is the output.
fn same_file_error(sidecar: &Path, output: &Path) -> io::Error {
    io::Error::other(format!(
        "the index {} and the output {} are the same file",
        sidecar.display(),
        output.display()
    ))
}

/// Refuse to index `output` when its header's longest reference, `longest`
/// bp, is longer than a `.bai` can index (a wrapped [`BaiReferenceTooLong`]).
fn check_bai_reference_length(longest: usize, output: &Path) -> io::Result<()> {
    if longest > BAI_MAX_REFERENCE_LENGTH {
        return Err(io::Error::other(BaiReferenceTooLong::new(output)));
    }
    Ok(())
}

/// The length of the longest reference in `header` (`0` with none).
fn longest_ref(header: &Header) -> usize {
    header.reference_sequences().values().map(|r| r.length().get()).max().unwrap_or(0)
}

/// Refuse a `sidecar` that exists and is not a regular file (a FIFO, a
/// device, a directory, a socket, or a symlink to one). Reads metadata only.
fn check_sidecar_is_not_special(sidecar: &Path) -> io::Result<()> {
    if std::fs::metadata(sidecar).is_ok_and(|m| !m.is_file()) {
        return Err(io::Error::other(format!(
            "the index path {} exists and is not a regular file",
            sidecar.display()
        )));
    }
    Ok(())
}

/// Whether `output` can carry an inline BAI index written to `sidecar`
/// (metadata is read; nothing is opened, so a FIFO never blocks). Refuses stdout (`-`, `/dev/stdout`) as the output or the
/// sidecar, an existing `output` that is not a regular file (a FIFO, a device
/// such as `/dev/null`, a directory, a socket, a symlink to any of them), a
/// `sidecar` that is the output (by device and inode, or by resolved path for
/// one that does not exist yet), an existing `sidecar` that is not a regular
/// file, and a `sidecar` whose directory does not exist. An output that does
/// not exist yet is accepted.
fn check_indexable(output: &Path, sidecar: &Path) -> io::Result<()> {
    // First: a `/dev/stdout` redirected to a file is a regular file by metadata.
    if is_stdout_path(output) {
        return Err(io::Error::other(
            "an inline BAI index needs a regular file, but the output is stdout",
        ));
    }
    if is_stdout_path(sidecar) {
        return Err(io::Error::other(format!(
            "the index path {} is stdout, not a regular file",
            sidecar.display()
        )));
    }
    if std::fs::metadata(output).is_ok_and(|m| !m.is_file()) {
        return Err(io::Error::other(format!(
            "an inline BAI index needs a regular file, but {} is not one",
            output.display()
        )));
    }
    if same_file(sidecar, output) {
        return Err(same_file_error(sidecar, output));
    }
    check_sidecar_is_not_special(sidecar)?;
    if !std::fs::metadata(parent_dir(sidecar)).is_ok_and(|m| m.is_dir()) {
        return Err(io::Error::other(format!(
            "the directory of the index {} does not exist or is not a directory",
            sidecar.display()
        )));
    }
    Ok(())
}

impl WriteBgzfFile {
    /// Open `path`, BGZF-compress and write the BAM header bytes, return
    /// the sink ready to receive `BgzfBlock`s.
    ///
    /// Opens the sink through [`open_output_writer`], so `-`/`/dev/stdout`
    /// stream to the pipe rather than creating a regular file with that name
    /// (mirrors `WriteRawFile::new`, which
    /// opens the FASTQ sink through the same `open_output_sink`). `SinkSpec::BamWithIndex` still rejects
    /// stdout upstream in the chain builder's output writer (`with_bai_index` requires a seekable
    /// sidecar path), so this only ever streams for the plain `SinkSpec::Bam`
    /// sink.
    ///
    /// # Errors
    ///
    /// Returns I/O errors from path open or header write.
    pub fn new<P: AsRef<Path>>(
        path: P,
        header: &Header,
        compression_level: u32,
    ) -> io::Result<Self> {
        let state = Self::open_eager(path.as_ref(), header, compression_level)?;
        Ok(Self::with_state(path.as_ref().to_path_buf(), SinkState::Open(state)))
    }

    /// Build the sink without touching `path`: the file is created, and the
    /// header written, only when the returned [`DeferredOpen`] is opened.
    ///
    /// Lets a caller that assembles several steps before any of them can fail
    /// (e.g. a chain builder adding a rejects sink mid-build) create no file
    /// until the whole assembly has succeeded. Running the sink before its
    /// `DeferredOpen` is opened is an error, never a silent no-op; dropping an
    /// unopened `DeferredOpen` leaves nothing on disk. Inline BAI indexing
    /// on a deferred sink is requested with
    /// [`Self::with_bai_index_from_header`], or with [`Self::with_bai_index`]
    /// (the caller's reference count; an eager header only), and attached
    /// when the file is opened.
    #[must_use]
    pub fn deferred(path: PathBuf, header: Header, compression_level: u32) -> (Self, DeferredOpen) {
        Self::deferred_from(path, SinkHeader::Eager(Box::new(header)), compression_level)
    }

    /// Like [`Self::deferred`], with the header from either source: an
    /// [`SinkHeader::Eager`] header is written when the file is opened, as
    /// [`Self::deferred`] does; a [`SinkHeader::Deferred`] one comes from its
    /// handle at run time (with its transform applied), as
    /// [`Self::new_with_handle`] does, so opening the returned
    /// [`DeferredOpen`] creates the file and leaves the header pending until
    /// the handle resolves.
    #[must_use]
    pub fn deferred_from(
        path: PathBuf,
        header: SinkHeader,
        compression_level: u32,
    ) -> (Self, DeferredOpen) {
        let longest_ref = match &header {
            SinkHeader::Eager(header) => Some(longest_ref(header)),
            SinkHeader::Deferred { .. } => None,
        };
        let sink = Self::with_state(
            path.clone(),
            SinkState::Unopened { bai: None, longest_ref, created: false },
        );
        let open =
            DeferredOpen { state: Arc::downgrade(&sink.state), path, header, compression_level };
        (sink, open)
    }

    /// Whether the step claims a sticky worker slot. Default `true`: the
    /// writer is pinned to the last worker and, as the first sticky step in
    /// chain order, owns its sticky slot. A side-output writer passes `false`
    /// so it does not take that slot from the main output's writer.
    #[must_use]
    pub fn with_sticky(mut self, sticky: bool) -> Self {
        self.sticky = sticky;
        self
    }

    fn with_state(path: PathBuf, state: SinkState) -> Self {
        Self {
            state: Arc::new(Mutex::new(state)),
            path,
            name: "WriteBgzfFile",
            detached_group: None,
            sticky: true,
        }
    }

    /// Open `path` and write the BGZF-compressed BAM header.
    fn open_eager(path: &Path, header: &Header, compression_level: u32) -> io::Result<WriterState> {
        Self::write_eager_header(Self::create_output(path)?, header, compression_level)
    }

    /// Open (create or truncate) `path` through [`open_output_writer`], buffered.
    fn create_output(path: &Path) -> io::Result<BufWriter<Box<dyn OutputSink>>> {
        let sink = open_output_writer(path)
            // `{e:#}` (alternate) so the anyhow source chain — the underlying OS
            // error, e.g. permission denied / ENOENT — survives, not just the
            // generic path-context line.
            .map_err(|e| io::Error::other(format!("open_output_writer: {e:#}")))?;
        Ok(BufWriter::with_capacity(256 * 1024, sink))
    }

    /// [`Self::create_output`], with the identity of the file it created
    /// (`None` for stdout, which creates no file).
    fn create_output_identified(path: &Path) -> io::Result<CreatedOutput> {
        if is_stdout_path(path) {
            return Ok((Self::create_output(path)?, None));
        }
        fgumi_bam_io::reject_cram_output(path)
            .map_err(|e| io::Error::other(format!("open_output_writer: {e:#}")))?;
        let file = std::fs::File::create(path).map_err(|e| {
            io::Error::other(format!(
                "open_output_writer: Failed to create output BAM: {}: {e}",
                path.display()
            ))
        })?;
        let id = open_file_id(&file, path);
        let sink: Box<dyn OutputSink> = Box::new(fgumi_bam_io::output::OutputFile::from(file));
        Ok((BufWriter::with_capacity(256 * 1024, sink), id))
    }

    /// [`Self::create_output`] for an indexed output, removing `request`'s
    /// old sidecar after the BAM is opened and before it is truncated: an
    /// index of an earlier run's BAM never sits beside the new one, even if
    /// the process dies between the two, and a BAM that cannot be opened
    /// keeps its index. An output that does not exist yet has no BAM for its
    /// sidecar to index, so the sidecar is removed before the BAM is created,
    /// unless the directory it would be created in is missing
    /// ([`check_creatable`]): that open fails with the sidecar kept, as
    /// `missing/../out.bam` may sit beside an earlier BAM and its index.
    /// Returns the identity of the opened file, as
    /// [`Self::create_output_identified`] does.
    fn create_output_removing(path: &Path, request: &mut BaiRequest) -> io::Result<CreatedOutput> {
        let open_error = |e: io::Error| {
            io::Error::other(format!(
                "open_output_writer: Failed to create output BAM: {}: {e}",
                path.display()
            ))
        };
        fgumi_bam_io::reject_cram_output(path)
            .map_err(|e| io::Error::other(format!("open_output_writer: {e:#}")))?;
        // Not truncated: the BAM keeps its bytes until its old sidecar is gone.
        match std::fs::OpenOptions::new().write(true).open(path) {
            Ok(file) => {
                request.remove_old_sidecar()?;
                file.set_len(0).map_err(open_error)?;
                let id = open_file_id(&file, path);
                let sink: Box<dyn OutputSink> =
                    Box::new(fgumi_bam_io::output::OutputFile::from(file));
                Ok((BufWriter::with_capacity(256 * 1024, sink), id))
            }
            Err(e) if e.kind() == io::ErrorKind::NotFound => {
                check_creatable(path).map_err(open_error)?;
                request.remove_old_sidecar()?;
                Self::create_output_identified(path)
            }
            Err(e) => Err(open_error(e)),
        }
    }

    /// Write the BGZF-compressed BAM `header` to the freshly created `out`.
    fn write_eager_header(
        mut out: BufWriter<Box<dyn OutputSink>>,
        header: &Header,
        compression_level: u32,
    ) -> io::Result<WriterState> {
        let mut header_bytes = Vec::new();
        fgumi_bam_io::write_bam_header(&mut header_bytes, header)
            .map_err(|e| io::Error::other(format!("write_bam_header: {e}")))?;

        // Compress to a `Vec` first (rather than straight into `out`) so the
        // header's compressed length is known up front — the starting point for
        // `coffset`, the cumulative compressed-byte counter the inline BAI join
        // uses to attribute blocks to physical offsets.
        let header_blocks = fgumi_bgzf::compress_to_vec(&header_bytes, compression_level)?;
        let coffset = header_blocks.len() as u64;
        out.write_all(&header_blocks)?;

        Ok(WriterState {
            out,
            pending_header: None,
            coffset,
            bai: None,
            header_refs: Some(header.reference_sequences().len()),
            longest_ref: longest_ref(header),
        })
    }

    /// Run this sink on a dedicated `StepKind::Detached` driver thread (in the
    /// given [`DetachedGroup`]) instead of as a pool-scheduled `Serial +
    /// Affinity::Writer` step. Used ONLY on the standalone-sort terminal (lever 2):
    /// it frees a pool worker for the compression-bound work, matching the legacy
    /// sort's dedicated writer thread. The caller chooses the group so this generic
    /// sink stays chain-agnostic. The `try_run` body and the bytes it writes are
    /// unchanged — the driver pops blocks in the same (reorder-stage-ordered)
    /// sequence — so the output BAM is byte-identical to the pool-scheduled writer.
    /// Affinity is ignored for `Detached`.
    #[must_use]
    pub fn with_detached(mut self, group: DetachedGroup) -> Self {
        self.detached_group = Some(group);
        self
    }

    /// Attach an inline BAI indexer: as each [`BgzfBlock`] carrying a manifest
    /// (see [`crate::types::BamIndexManifest`]) is written, its records are
    /// joined into a fresh [`BaiBuilder`] using this writer's own cumulative
    /// compressed offset, and the resulting `.bai` is written to
    /// `sidecar_path` once the BGZF stream is drained and finished.
    ///
    /// Requires an eager header: [`Self::new`], or [`Self::deferred`] /
    /// [`Self::deferred_from`] with a [`SinkHeader::Eager`] header, whose
    /// request is attached (as one made with
    /// [`Self::with_bai_index_from_header`] is, its old sidecar removed) when
    /// its [`DeferredOpen`] opens the file. `num_refs` is the caller's count,
    /// which a header resolved at run time need not match, so a
    /// deferred-header writer ([`Self::new_with_handle`]) panics, and a
    /// [`SinkHeader::Deferred`] deferred sink fails to open.
    /// [`Self::with_bai_index_from_header`] indexes those sinks instead,
    /// counting the references of the header the sink writes.
    ///
    /// On a deferred sink, an eager header with a reference longer than a
    /// `.bai` can index (2^29 bp) fails the open: before anything is removed
    /// or created for a request made before it, or, for one made during its
    /// `on_created` (whose BAM is already truncated), after an old sidecar is
    /// removed. An already-open sink does not check: such a reference fails
    /// only when the first record past 2^29 bp is indexed.
    ///
    /// # Precondition: the record stream MUST already be coordinate-sorted
    ///
    /// The inline indexer position-bins each record's [`AlignmentContext`]
    /// (from its manifest entry) into the [`BaiBuilder`] purely by the order
    /// records arrive at this sink — it does **not** read or verify `@HD SO`,
    /// and it does not re-derive sort order from the coordinates themselves
    /// (unlike the retired `IndexBamFinalizeHook`, which built the `.bai` via
    /// `noodles::bam::fs::index` reading back a `SO:coordinate` BAM). Feeding
    /// a non-coordinate-sorted stream through this sink produces a `.bai` that
    /// parses and looks valid but is semantically wrong (queries against it
    /// will silently miss or misattribute records).
    ///
    /// Coordinate-only is enforced upstream of this sink today, not here: the
    /// command layer rejects non-coordinate `--write-index` requests, and the
    /// chain builder (`fgumi_lib::pipeline::chains::builder`) only constructs
    /// a `BamWithIndex` sink spec for coordinate sorts. Any future caller of
    /// `with_bai_index` must preserve (or re-verify) that guarantee before
    /// wiring a new record stream into this sink.
    ///
    /// [`AlignmentContext`]: fgumi_bam_io::AlignmentContext
    ///
    /// # Panics
    ///
    /// Panics if an index was already requested or attached (by either
    /// method), if `state.pending_header` is `Some` (i.e. this was built via
    /// [`Self::new_with_handle`]), or if the sink's stream was already
    /// finished.
    #[must_use]
    pub fn with_bai_index(self, sidecar_path: PathBuf, num_refs: usize) -> Self {
        {
            let mut guard = self.state.lock();
            let indexed = match &*guard {
                SinkState::Unopened { bai, .. } => bai.is_some(),
                SinkState::Open(state) => state.bai.is_some(),
                SinkState::Closed => false,
            };
            assert!(
                !indexed,
                "with_bai_index: an inline BAI index was already requested for {}",
                self.path.display()
            );
            match &mut *guard {
                // Attached when the file is opened (`DeferredOpen::open_then`).
                SinkState::Unopened { bai, .. } => {
                    *bai = Some(BaiRequest::new(sidecar_path, Some(num_refs)));
                }
                SinkState::Open(state) => {
                    assert!(
                        state.pending_header.is_none(),
                        "with_bai_index requires the eager-header constructor (deferred-header inline indexing is unsupported)"
                    );
                    state.attach_bai(sidecar_path, Some(num_refs), None);
                }
                SinkState::Closed => panic!("with_bai_index on a finished sink"),
            }
        }
        self
    }

    /// Attach an inline BAI indexer, as [`Self::with_bai_index`] does, whose
    /// reference count is that of the header this sink writes. Valid on every
    /// constructor: before or after a deferred sink's [`DeferredOpen`] is
    /// opened, and while the header is still pending on a handle.
    ///
    /// On an unopened deferred sink the request waits until
    /// [`DeferredOpen::open_then`] creates the file and attaches it; on an open
    /// sink it is attached at once. Either way the `.bai` is joined against
    /// this sink's own compressed offset, which starts after the header's
    /// real compressed length once the header is written; no block is joined
    /// before then.
    ///
    /// The record stream must be coordinate-sorted, as for
    /// [`Self::with_bai_index`] (see its precondition).
    ///
    /// The target is checked here, reading metadata only, and again by
    /// [`DeferredOpen::open_then`] just before it creates the file. An
    /// existing regular file at `sidecar_path` is removed before the BAM is
    /// created or truncated at the open (for an open sink, whose BAM was
    /// truncated when it was built, or one whose open is running its
    /// `on_created`, at once), so an earlier run's index never sits beside a
    /// new BAM; the new index is written only once the stream finishes
    /// cleanly, with the permission bits of the earlier index it replaced (a
    /// new file's when there was none). A header with a reference longer than a `.bai` can
    /// index (2^29 bp) is refused as soon as it is known: here for a header
    /// known at build time, or when a pending header resolves, before it is
    /// written. Every block reaching an indexing sink with records must carry
    /// its index manifest (the compressor must be built to index), or the run
    /// fails.
    ///
    /// Not checked: a `/dev/fd/N` (or other alias) output that resolves to a
    /// regular file is accepted (refusing such aliases is the command layer's
    /// job).
    ///
    /// # Errors
    ///
    /// - the output is stdout (`-` or `/dev/stdout`), or `sidecar_path` is;
    /// - the output exists and is not a regular file (a FIFO, a device such as
    ///   `/dev/null`, a directory, a socket, or a symlink to one);
    /// - `sidecar_path` is the output (the same device and inode, or for a
    ///   path that does not exist yet the same resolved path);
    /// - `sidecar_path` exists and is not a regular file;
    /// - the directory of `sidecar_path` does not exist;
    /// - the header is known and has a reference longer than 2^29 bp (on an
    ///   open sink, or during its open's `on_created`, whose BAM is already
    ///   truncated, after an old sidecar is removed);
    /// - an index was already requested or attached (by either method);
    /// - on an open sink, or during its open's `on_created`, an old sidecar
    ///   could not be removed;
    /// - the stream is already finished.
    pub fn with_bai_index_from_header(self, sidecar_path: PathBuf) -> io::Result<Self> {
        #[cfg(test)]
        if let Some(hook) = BEFORE_INDEX_LOCK.with_borrow_mut(Option::take) {
            hook();
        }
        {
            let mut guard = self.state.lock();
            // Under the lock `DeferredOpen::open_then` holds while it creates
            // the file, so an open cannot land between this check and the
            // removal of an old sidecar below (through an output that was a
            // dangling symlink to the sidecar, say, which would put the new
            // BAM at the sidecar's path).
            check_indexable(&self.path, &sidecar_path)?;
            match &mut *guard {
                SinkState::Unopened { bai, longest_ref, created } => {
                    if bai.is_some() {
                        return Err(self.already_requested());
                    }
                    let mut request = BaiRequest::new(sidecar_path, None);
                    if *created {
                        // Requested from the open's `on_created`: the BAM was
                        // just created (truncated), so, as on an open sink,
                        // the old sidecar goes even if the request is refused.
                        request.remove_old_sidecar()?;
                    }
                    if let Some(longest) = *longest_ref {
                        check_bai_reference_length(longest, &self.path)?;
                    }
                    *bai = Some(request);
                }
                SinkState::Open(state) => {
                    if state.bai.is_some() {
                        return Err(self.already_requested());
                    }
                    // The BAM was created (truncated) when the sink was built,
                    // so the old sidecar goes even if the request is refused.
                    let mode = remove_old_sidecar(&sidecar_path)?;
                    // A pending header is checked when it is written.
                    check_bai_reference_length(state.longest_ref, &self.path)?;
                    state.attach_bai(sidecar_path, None, mode);
                }
                SinkState::Closed => {
                    return Err(io::Error::other(format!(
                        "cannot index {}: its stream is already finished",
                        self.path.display()
                    )));
                }
            }
        }
        Ok(self)
    }

    /// The error for a second index request on this sink.
    fn already_requested(&self) -> io::Error {
        io::Error::other(format!(
            "an inline BAI index was already requested for {}",
            self.path.display()
        ))
    }

    /// Open `path` and return the sink with the BAM header write
    /// deferred until an upstream step resolves `handle`.
    ///
    /// `transform`, when `Some`, is applied to the resolved header before it is
    /// written — see [`ResolvedHeaderTransform`] for why this exists; pass `None`
    /// when the resolved header should be written unchanged.
    ///
    /// Opens the sink through [`open_output_writer`] — see [`Self::new`]'s doc
    /// for why.
    ///
    /// # Errors
    ///
    /// Returns I/O errors from path open. Header-write errors are
    /// surfaced from `try_run` once the handle resolves.
    pub fn new_with_handle<P: AsRef<Path>>(
        path: P,
        handle: HeaderHandle,
        compression_level: u32,
        transform: Option<ResolvedHeaderTransform>,
    ) -> io::Result<Self> {
        let state = Self::open_pending(path.as_ref(), handle, compression_level, transform)?;
        Ok(Self::with_state(path.as_ref().to_path_buf(), SinkState::Open(state)))
    }

    /// Open `path` and leave the BAM header pending on `handle`.
    fn open_pending(
        path: &Path,
        handle: HeaderHandle,
        compression_level: u32,
        transform: Option<ResolvedHeaderTransform>,
    ) -> io::Result<WriterState> {
        Ok(Self::pending_state(Self::create_output(path)?, handle, compression_level, transform))
    }

    /// The writer state for `out` with its header pending on `handle`.
    fn pending_state(
        out: BufWriter<Box<dyn OutputSink>>,
        handle: HeaderHandle,
        compression_level: u32,
        transform: Option<ResolvedHeaderTransform>,
    ) -> WriterState {
        WriterState {
            out,
            pending_header: Some(PendingHeader { handle, compression_level, transform }),
            coffset: 0,
            bai: None,
            header_refs: None,
            longest_ref: 0,
        }
    }

    /// Write `state`'s pending header, if its handle has resolved; `output`
    /// names the BAM in an error.
    fn try_write_pending_header(state: &mut WriterState, output: &Path) -> io::Result<bool> {
        let Some(pending) = state.pending_header.as_ref() else {
            return Ok(true);
        };
        // Re-apply the post-align header change (sort order / consensus / clip)
        // on top of the aligner's runtime-resolved header so its @PG/@RG/@CO
        // survive into the written header.
        let Some(header_clone) =
            resolve_deferred_header(&pending.handle, pending.transform.as_ref())?
        else {
            return Ok(false);
        };
        let level = pending.compression_level;
        let longest = longest_ref(&header_clone);
        // An index attached while the header was pending refuses a reference
        // it cannot index now, before any byte is written.
        if state.bai.is_some() {
            check_bai_reference_length(longest, output)?;
        }

        let mut header_bytes = Vec::new();
        fgumi_bam_io::write_bam_header(&mut header_bytes, &header_clone)
            .map_err(|e| io::Error::other(format!("write_bam_header: {e}")))?;
        let mut hc = InlineBgzfCompressor::new(level);
        hc.write_all(&header_bytes)?;
        hc.flush()?;
        // As in `new`: measure the header's compressed length via a `Vec`
        // first, so `state.coffset` starts after the header's real compressed
        // length before any block is joined into an inline index
        // (`with_bai_index_from_header` may be attached while the header is
        // pending; `try_run` joins no block until this returns `true`).
        let mut header_blocks = Vec::new();
        hc.write_blocks_to(&mut header_blocks)?;
        state.coffset += header_blocks.len() as u64;
        external_wait(|| state.out.write_all(&header_blocks))?;

        let refs = header_clone.reference_sequences().len();
        state.header_refs = Some(refs);
        state.longest_ref = longest;
        // The index attached while the header was pending counts the header
        // just written. Only `with_bai_index_from_header` can have attached it:
        // `with_bai_index` asserts the header is not pending, and a deferred
        // open refuses its request on a runtime header, so a caller's
        // explicit count is never overwritten here.
        if let Some(sink) = state.bai.as_mut() {
            sink.num_refs = refs;
        }
        state.pending_header = None;
        Ok(true)
    }
}

/// Where a sink's BAM (or CRAM) header comes from. Shared by
/// [`WriteBgzfFile::deferred_from`] and the CRAM sink (as
/// `write_cram::CramHeader`).
pub enum SinkHeader {
    /// Known when the chain is built; written when the file is opened.
    Eager(Box<Header>),
    /// Resolved at run time from `handle` (an aligner contributes
    /// `@PG`/`@RG`/`@CO`), then `transform`ed if set, as
    /// [`WriteBgzfFile::new_with_handle`] does.
    Deferred { handle: HeaderHandle, transform: Option<ResolvedHeaderTransform> },
}

/// The pending file creation of a sink built by [`WriteBgzfFile::deferred`]
/// or [`WriteBgzfFile::deferred_from`], and of the inline index requested on
/// it before the open ([`WriteBgzfFile::with_bai_index_from_header`]), which
/// waits in the sink's shared state until [`Self::open_then`] attaches it.
pub struct DeferredOpen {
    /// Weak so that opening after the sink was dropped creates no file.
    state: Weak<Mutex<SinkState>>,
    path: PathBuf,
    header: SinkHeader,
    compression_level: u32,
}

impl DeferredOpen {
    /// The path [`Self::open`] will create.
    #[must_use]
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// The sidecar the sink will write, when an index was requested (by
    /// either method) and the sink is still unopened and alive.
    #[must_use]
    pub fn index_path(&self) -> Option<PathBuf> {
        let state = self.state.upgrade()?;
        let guard = state.lock();
        match &*guard {
            SinkState::Unopened { bai, .. } => bai.as_ref().map(|r| r.sidecar_path.clone()),
            SinkState::Open(_) | SinkState::Closed => None,
        }
    }

    /// Create the file and write its BAM header (or, for a runtime header,
    /// leave it pending on the handle), readying the sink to run. An index
    /// requested before the open is attached to the opened writer: the target
    /// is re-checked before it is created (it may have become a FIFO, say,
    /// since the request), an old regular-file sidecar is removed before the
    /// file is created, and once it is created the sidecar is checked again
    /// against it by device and inode.
    ///
    /// # Errors
    ///
    /// Returns I/O errors from path open or header write, or an error without
    /// touching the path if the sink has already been dropped (nothing could
    /// ever write to or finish the file) or, with an index requested, if the
    /// target can no longer carry one, an old sidecar cannot be removed, or
    /// the index counts the caller's references
    /// ([`WriteBgzfFile::with_bai_index`]) but the header is resolved at run
    /// time, or the header has a reference longer than a `.bai` can index
    /// (2^29 bp).
    /// With an index requested, an old sidecar is kept when an existing BAM
    /// cannot be opened or the directory a new one would go in is missing; when
    /// creating a new file fails for another reason, it has already been
    /// removed. Fails after creating the file if the created file
    /// turns out to be the sidecar, if the sidecar path is by then something
    /// other than a regular file (a FIFO made since the request, say), checked
    /// in that order before any old sidecar is removed, if the sink was
    /// dropped during
    /// [`Self::open_then`]'s `on_created`, or if the old sidecar of an index
    /// requested during `on_created` cannot be removed (or that index counts
    /// the caller's references on a header resolved at run time or with a
    /// reference longer than 2^29 bp).
    pub fn open(self) -> io::Result<()> {
        self.open_then(|_| {})
    }

    /// [`Self::open`], calling `on_created` with the path as soon as the file
    /// is created, before its header is written. A caller that removes the
    /// files it created when a build fails records the path there, so a
    /// header write (or the check that the file is not the sidecar) that fails
    /// leaves no partial file behind. When the created file is the sidecar,
    /// the open also removes it at the sidecar's path, so a file reached
    /// through an alias of the output (a dangling symlink, say) is not left
    /// behind once the caller removes the path; if that removal fails, the
    /// error names the sidecar left behind. `on_created` is not called when the file
    /// cannot be created, the sink was dropped, the target was refused for an
    /// inline index, or an old sidecar could not be removed.
    ///
    /// `on_created` runs with neither the sink's state lock nor a strong
    /// reference to its state held, so it may call back into the sink or drop
    /// it. An index requested during `on_created` (by either method) is
    /// attached to the opened writer; as for a request on an open sink, its
    /// old sidecar is removed then, after the BAM was created (by
    /// [`WriteBgzfFile::with_bai_index_from_header`] itself, so even one it
    /// refuses leaves no earlier index beside the truncated BAM). If the sink was dropped
    /// during `on_created`, no writer is installed and the open fails, leaving
    /// the created file (which the caller was told of) empty.
    ///
    /// # Errors
    ///
    /// As [`Self::open`].
    pub fn open_then(self, on_created: impl FnOnce(&Path)) -> io::Result<()> {
        let dropped = || {
            io::Error::other(format!(
                "cannot open {}: its WriteBgzfFile sink was dropped",
                self.path.display()
            ))
        };
        let Some(state) = self.state.upgrade() else {
            return Err(dropped());
        };
        let runtime_header = matches!(self.header, SinkHeader::Deferred { .. });
        // `with_bai_index` has no error to return, so its header is checked
        // here (a runtime header is checked when it resolves).
        let check_header = || match &self.header {
            SinkHeader::Eager(header) => {
                check_bai_reference_length(longest_ref(header), &self.path)
            }
            SinkHeader::Deferred { .. } => Ok(()),
        };
        // A caller's reference count cannot index a header resolved at run
        // time (`with_bai_index`).
        let refuse_counted = || {
            io::Error::other(format!(
                "cannot open {}: inline BAI indexing requires an eager header",
                self.path.display()
            ))
        };
        // Held until the file is created, so an index request cannot land
        // between reading it here and creating the file; one made later (in
        // `on_created`) is picked up below.
        let (out, created_id) = {
            let mut guard = state.lock();
            let out = if let SinkState::Unopened { bai: Some(request), .. } = &mut *guard {
                if runtime_header && request.num_refs.is_some() {
                    return Err(refuse_counted());
                }
                check_header()?;
                // Re-check the target just before creating it: it may have
                // changed since the request (opening a FIFO for writing would
                // block here). This also refuses a sidecar that is the output,
                // before anything is removed.
                check_indexable(&self.path, &request.sidecar_path)?;
                WriteBgzfFile::create_output_removing(&self.path, request)?
            } else {
                WriteBgzfFile::create_output_identified(&self.path)?
            };
            if let SinkState::Unopened { created, .. } = &mut *guard {
                *created = true;
            }
            out
        };
        // Neither the lock nor a strong reference is held across `on_created`:
        // the sink's `Drop` takes the same (non-reentrant) lock, and a callback
        // that drops the sink must leave it dropped.
        drop(state);
        on_created(&self.path);
        let Some(state) = self.state.upgrade() else {
            // Dropped in `on_created`: nothing could ever write to or finish
            // the file, so install no writer.
            return Err(dropped());
        };
        let mut guard = state.lock();
        let mut request = match &mut *guard {
            SinkState::Unopened { bai, .. } => bai.take(),
            SinkState::Open(_) | SinkState::Closed => None,
        };
        if let Some(request) = &mut request {
            // Checked before anything is removed. The pre-open check cannot
            // see every alias of a path that did not exist (a dangling
            // symlink, say, or a link made since), and a request made in
            // `on_created` had none: now that the file exists, compare device
            // and inode, of the paths and of the file this open created.
            let sidecar_is_created =
                created_id.is_some() && path_file_id(&request.sidecar_path) == created_id;
            if sidecar_is_created || same_file(&self.path, &request.sidecar_path) {
                // The caller removes the output path; the created file may
                // live at the sidecar's path (the output a symlink to it), so
                // remove that name too, but only while it still names the file
                // this open created (it holds nothing yet: it was just created,
                // empty). A file the paths were redirected to in `on_created`
                // is not this open's to remove.
                drop(out);
                let refusal = same_file_error(&request.sidecar_path, &self.path);
                if sidecar_is_created
                    && let Err(e) = std::fs::remove_file(&request.sidecar_path)
                    && e.kind() != io::ErrorKind::NotFound
                {
                    // A file is left at the index path: say so.
                    return Err(io::Error::other(format!(
                        "{refusal}, and failed to remove {}: {e}",
                        request.sidecar_path.display()
                    )));
                }
                return Err(refusal);
            }
            // The whole target is checked again before anything is removed: a
            // request made in `on_created` had no check of its own, so a stdout
            // sidecar (`-`, which names a file in the working directory once
            // opened as a path) or a FIFO (or other non-file) made at the
            // sidecar path since the pre-open check is neither removed nor
            // published over.
            check_indexable(&self.path, &request.sidecar_path)?;
            // Requested in `on_created`, after the BAM was created
            // (truncated): as for a request on an open sink, remove the old
            // sidecar now (a no-op for one removed before the BAM was).
            request.remove_old_sidecar()?;
            if runtime_header && request.num_refs.is_some() {
                return Err(refuse_counted());
            }
            check_header()?;
        }
        let mut writer = match self.header {
            SinkHeader::Eager(header) => {
                WriteBgzfFile::write_eager_header(out, &header, self.compression_level)?
            }
            SinkHeader::Deferred { handle, transform } => {
                WriteBgzfFile::pending_state(out, handle, self.compression_level, transform)
            }
        };
        if let Some(request) = request {
            writer.attach_bai(request.sidecar_path, request.num_refs, request.old_mode);
        }
        *guard = SinkState::Open(writer);
        Ok(())
    }
}

impl Step for WriteBgzfFile {
    type Input = BgzfBlock;
    type Outputs = ();

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: self.name,
            // Detached (own driver thread) when a group was set via
            // `with_detached`; otherwise the default pool-scheduled Serial + sticky
            // writer. `sticky` is irrelevant for Detached (it never enters a
            // worker's worklist).
            kind: if self.detached_group.is_some() { StepKind::Detached } else { StepKind::Serial },
            sticky: self.sticky,
            output_queues: vec![],
            branch_ordering: vec![],
        }
    }

    fn detached_group(&self) -> DetachedGroup {
        // The caller-supplied group (the sort chain passes `SORT_IO_GROUP`);
        // `PerStep` fallback is unreachable for a Serial (non-detached) writer
        // since `detached_group()` is only consulted for `Detached` steps.
        self.detached_group.unwrap_or(DetachedGroup::PerStep)
    }

    fn affinity(&self) -> Affinity {
        // Ignored for `Detached` (no pool worker drives it); kept for the
        // default Serial path where it pins the writer to the last worker.
        Affinity::Writer
    }

    fn counters(&self) -> &'static [CounterSpec] {
        const SPECS: &[CounterSpec] = &[CounterSpec::new("bytes_written", "bytes")];
        SPECS
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let mut guard = self.state.lock();
        let state = match &mut *guard {
            SinkState::Open(state) => state,
            SinkState::Closed => return Ok(StepOutcome::Finished),
            SinkState::Unopened { .. } => {
                return Err(io::Error::other(
                    "WriteBgzfFile: run before its DeferredOpen was opened",
                ));
            }
        };

        let header_ready = Self::try_write_pending_header(state, &self.path)?;
        if header_ready && let Some(block) = ctx.input.pop() {
            if state.bai.is_some() && block.index.is_none() && block.uncompressed_size > 0 {
                return Err(io::Error::other(format!(
                    "WriteBgzfFile: a block with records reached the indexing sink for {} without its index manifest",
                    self.path.display()
                )));
            }
            // Join this block's manifest into the inline BAI builder, using
            // this writer's own cumulative compressed offset, BEFORE writing
            // the block's bytes — `state.coffset` at this point is exactly the
            // physical file offset the block's first physical BGZF block will
            // land at.
            if let Some(sink) = state.bai.as_mut()
                && let Some(manifest) = &block.index
            {
                debug_assert!(
                    state.pending_header.is_none(),
                    "the join reads `coffset` only after the header is written"
                );
                let base = sink.next_block_no;
                let mut off = state.coffset; // read by value; no borrow overlap with `sink`
                for (j, &clen) in manifest.phys_comp_len.iter().enumerate() {
                    sink.bai.note_block(base + j as u64, off);
                    off += u64::from(clen);
                }
                debug_assert_eq!(off, state.coffset + block.bytes.len() as u64);
                for e in &manifest.records {
                    let block_no = base + (e.uoffset as usize / BGZF_MAX_BLOCK_SIZE) as u64;
                    let within = e.uoffset as usize % BGZF_MAX_BLOCK_SIZE;
                    sink.bai.record_with_context(block_no, within, e.len as usize, e.ctx);
                }
                sink.next_block_no += manifest.phys_comp_len.len() as u64;
                sink.bai.resolve().map_err(io::Error::other)?;
                debug_assert_eq!(
                    sink.bai.pending(),
                    0,
                    "resolve drains fully per batch on the arena layout"
                );
                // With the cache fully drained, `resolve`'s own front-gated
                // prune did not run (nothing left in `entry_cache` to gate on)
                // — prune explicitly so `block_positions` stays bounded.
                sink.bai.prune_below(sink.next_block_no);
            }
            // A write to a full pipe or a slow filesystem blocks on the outside
            // world: an external wait, not a wedge (#1068).
            external_wait(|| state.out.write_all(&block.bytes))?;
            // One item (one BgzfBlock) per `try_run`, so this is already the
            // batch total for this call — no per-record loop involved.
            ctx.counters.add(BYTES_WRITTEN, block.bytes.len() as u64);
            state.coffset += block.bytes.len() as u64;
            return Ok(StepOutcome::Progress);
        }

        if ctx.input.is_drained() {
            // The header can be published after the probe above and before
            // this drain observation, so probe again before calling it missing.
            if !header_ready && !Self::try_write_pending_header(state, &self.path)? {
                return Err(io::Error::other(
                    "WriteBgzfFile: input drained before HeaderHandle was resolved",
                ));
            }
            let state = guard.take().expect("state is open: matched above");
            Self::finish_stream(state)?;
            return Ok(StepOutcome::Finished);
        }
        Ok(StepOutcome::NoProgress)
    }
}

impl WriteBgzfFile {
    /// Terminate a drained stream: write the BGZF EOF marker, flush and
    /// close the output (see [`OutputSink::close`]), then write the inline BAI
    /// sidecar, if any, so an index is only written for a BAM that closed
    /// cleanly.
    fn finish_stream(mut state: WriterState) -> io::Result<()> {
        // Only the writes are external waits; building the index is CPU work.
        external_wait(|| {
            state.out.write_all(&BGZF_EOF)?;
            close_buffered(state.out)
        })?;
        if let Some(sink) = state.bai {
            let index = sink.bai.build(sink.num_refs).map_err(io::Error::other)?;
            external_wait(|| match sink.mode {
                Some(mode) => write_bai_index_with_mode(&sink.sidecar_path, &index, mode),
                None => write_bai_index(&sink.sidecar_path, &index),
            })
            .map_err(io::Error::other)?;
            log::info!("Wrote BAM index: {}", sink.sidecar_path.display());
        }
        Ok(())
    }
}

impl Drop for WriteBgzfFile {
    /// Cleanup-only drop. The BGZF EOF marker is written **exclusively** by the
    /// drained-finish path in `try_run` (which then takes the state so this drop
    /// is a no-op for a normally-finished sink). If state is still present here
    /// the sink was dropped before that path ran — i.e. an aborted/partial
    /// stream — so we deliberately do **not** append `BGZF_EOF`: stamping the
    /// EOF marker onto a truncated BAM would make it look like a complete stream
    /// and hide the truncation from downstream readers. We only flush whatever
    /// bytes were already buffered so the on-disk file reflects what was written
    /// (and stays detectably truncated). A still-pending header means nothing
    /// valid was written, so leave the file empty.
    fn drop(&mut self) {
        let mut guard = self.state.lock();
        if let Some(mut state) = guard.take() {
            if state.pending_header.is_some() {
                return;
            }
            let _ = state.out.flush();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sink::test_support::{CLOSE_ERROR, CloseProbe};

    fn empty_header() -> Header {
        Header::default()
    }

    fn probe_state(probe: &CloseProbe, bai: Option<BaiSink>) -> WriterState {
        WriterState {
            out: BufWriter::new(Box::new(probe.clone())),
            pending_header: None,
            coffset: 0,
            bai,
            header_refs: None,
            longest_ref: 0,
        }
    }

    #[test]
    fn finish_stream_writes_one_eof_and_closes_once() {
        let probe = CloseProbe::default();
        let mut state = probe_state(&probe, None);
        state.out.write_all(b"payload").unwrap();
        WriteBgzfFile::finish_stream(state).unwrap();

        assert_eq!(probe.bytes(), [b"payload".as_slice(), &BGZF_EOF].concat());
        assert_eq!(probe.closes(), 1);
    }

    /// A failed close fails the step, and the BAI sidecar is not written for a
    /// BAM whose close failed.
    #[test]
    fn finish_stream_propagates_close_error_and_skips_index() {
        let dir = tempfile::tempdir().unwrap();
        let sidecar_path = dir.path().join("out.bam.bai");
        let probe = CloseProbe::failing_close();
        let bai = BaiSink {
            bai: BaiBuilder::new(),
            next_block_no: 0,
            num_refs: 0,
            sidecar_path,
            mode: None,
        };
        let state = probe_state(&probe, Some(bai));

        let err = WriteBgzfFile::finish_stream(state).expect_err("close error must surface");
        assert!(err.to_string().contains(CLOSE_ERROR), "{err}");
        assert!(!dir.path().join("out.bam.bai").exists(), "no index for a failed BAM");
    }

    #[test]
    fn profile_advertises_serial_writer_sink() {
        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let header = empty_header();
        let step = WriteBgzfFile::new(&path, &header, 1).unwrap();
        let profile = step.profile();
        assert_eq!(profile.name, "WriteBgzfFile");
        assert_eq!(profile.kind, StepKind::Serial);
        assert!(profile.sticky);
        assert_eq!(step.affinity(), Affinity::Writer);
        assert_eq!(profile.output_queues.len(), 0);
        assert_eq!(profile.branch_ordering.len(), 0);
    }

    /// L2.6: `with_detached()` flips the profile kind to `Detached` (its own
    /// thread, off the pool) while leaving everything else — name, the
    /// (now-irrelevant) sticky flag, the empty output edges — unchanged. The
    /// default constructors stay `Serial`, so only the standalone-sort terminal
    /// that opts in is affected.
    #[test]
    fn with_detached_advertises_detached_kind() {
        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let header = empty_header();
        let step = WriteBgzfFile::new(&path, &header, 1)
            .unwrap()
            .with_detached(DetachedGroup::Shared("test-io"));
        let profile = step.profile();
        assert_eq!(profile.name, "WriteBgzfFile");
        assert_eq!(profile.kind, StepKind::Detached);
        assert_eq!(step.detached_group(), DetachedGroup::Shared("test-io"));
        assert_eq!(profile.output_queues.len(), 0);
    }

    #[test]
    fn header_only_round_trip() {
        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let header = empty_header();
        let step = WriteBgzfFile::new(&path, &header, 1).unwrap();
        let mut guard = step.state.lock();
        let mut state = guard.take().expect("state present");
        state.out.write_all(&BGZF_EOF).unwrap();
        state.out.flush().unwrap();
        drop(guard);

        let bytes = std::fs::read(&path).unwrap();
        assert!(bytes.len() >= 28, "BGZF EOF + header should be at least 28 bytes");
        assert_eq!(&bytes[0..2], &[0x1f, 0x8b], "BGZF/gzip magic at start");
        let tail = &bytes[bytes.len() - 28..];
        assert_eq!(tail, &BGZF_EOF, "file ends with BGZF EOF marker");
    }

    /// A deferred sink touches the filesystem only when its `DeferredOpen` is
    /// opened: building it — and dropping both halves unopened, as a failed
    /// chain build does — must leave no file behind.
    #[test]
    fn deferred_creates_no_file_until_opened() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("rejects.bam");
        let (sink, open) = WriteBgzfFile::deferred(path.clone(), empty_header(), 1);
        assert_eq!(open.path(), path.as_path());
        assert!(!path.exists(), "deferred() must not create the file");
        drop(open);
        drop(sink);
        assert!(!path.exists(), "dropping an unopened deferred sink must not create the file");
    }

    /// Opening a deferred sink creates the file with its BAM header, exactly as
    /// the eager constructor would.
    #[test]
    fn deferred_open_writes_the_same_header_as_new() {
        let dir = tempfile::tempdir().unwrap();
        let eager_path = dir.path().join("eager.bam");
        let deferred_path = dir.path().join("deferred.bam");
        drop(WriteBgzfFile::new(&eager_path, &empty_header(), 1).unwrap());
        let (sink, open) = WriteBgzfFile::deferred(deferred_path.clone(), empty_header(), 1);
        open.open().unwrap();
        assert!(sink.state.lock().as_mut().is_some(), "an opened sink holds an open writer");
        drop(sink);
        assert_eq!(std::fs::read(&deferred_path).unwrap(), std::fs::read(&eager_path).unwrap());
    }

    /// `open_then` reports the file as soon as it is created, before its
    /// header is written, so a caller can schedule its removal before the
    /// fallible header write; it reports nothing when the file cannot be
    /// created, so a caller never removes a file it did not create.
    #[rstest::rstest]
    #[case::created("rejects.bam", true)]
    #[case::missing_parent("missing/rejects.bam", false)]
    fn deferred_open_then_reports_the_file_before_its_header(
        #[case] name: &str,
        #[case] creatable: bool,
    ) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join(name);
        let (sink, open) = WriteBgzfFile::deferred(path.clone(), empty_header(), 1);
        let mut seen: Option<(PathBuf, u64)> = None;
        let result = open.open_then(|p| {
            let len = std::fs::metadata(p).expect("the file exists").len();
            seen = Some((p.to_path_buf(), len));
        });
        assert_eq!(result.is_ok(), creatable, "{result:?}");
        if creatable {
            assert_eq!(seen, Some((path.clone(), 0)), "reported empty, before the header");
            drop(sink);
            assert!(std::fs::metadata(&path).unwrap().len() > 0, "the header was written");
        } else {
            assert_eq!(seen, None, "an uncreated file is not reported");
        }
    }

    /// Opening a `DeferredOpen` whose sink was already dropped must fail
    /// without creating the file: nothing would ever finish it.
    #[test]
    fn deferred_open_after_sink_dropped_creates_no_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("rejects.bam");
        let (sink, open) = WriteBgzfFile::deferred(path.clone(), empty_header(), 1);
        drop(sink);
        let err = open.open().expect_err("the sink is gone");
        assert!(err.to_string().contains("sink was dropped"), "{err}");
        assert!(!path.exists());
    }

    /// Running a deferred sink whose `DeferredOpen` was never opened is an
    /// error — not a silent `Finished` that would drop every input block.
    #[test]
    fn deferred_sink_run_before_open_is_an_error() {
        use fgumi_pipeline_core::builder::{Pipeline, PipelineConfig};
        use fgumi_pipeline_core::outputs::OrderedBytesSingle;
        use fgumi_pipeline_core::queues::QueueSpec;
        use fgumi_pipeline_core::reorder::BranchOrdering;

        /// Exclusive source that emits nothing.
        struct EmptySource;
        impl Step for EmptySource {
            type Input = ();
            type Outputs = OrderedBytesSingle<BgzfBlock>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "EmptySource",
                    kind: StepKind::Exclusive,
                    sticky: true,
                    output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 20 }],
                    branch_ordering: vec![BranchOrdering::ByItemOrdinal],
                }
            }
            fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                Ok(StepOutcome::Finished)
            }
        }

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("rejects.bam");
        let (sink, _open) = WriteBgzfFile::deferred(path.clone(), empty_header(), 1);
        let builder = Pipeline::builder();
        builder.chain(EmptySource).chain(sink).into_sink_marker();
        let err = builder
            .build()
            .expect("pipeline builds")
            .run(PipelineConfig { threads: 1, ..Default::default() })
            .expect_err("an unopened deferred sink must fail the run");
        assert!(format!("{err:#}").contains("before its DeferredOpen was opened"), "{err:#}");
        assert!(!path.exists());
    }

    /// A deferred sink with a runtime header touches the filesystem only when
    /// its `DeferredOpen` is opened, like [`WriteBgzfFile::deferred`].
    #[test]
    fn deferred_from_runtime_header_creates_nothing_until_opened() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("side.bam");
        let header = SinkHeader::Deferred { handle: HeaderHandle::new(), transform: None };
        let (sink, open) = WriteBgzfFile::deferred_from(path.clone(), header, 1);
        assert_eq!(open.path(), path.as_path());
        assert!(!path.exists(), "deferred_from() must not create the file");
        drop(open);
        assert!(!path.exists(), "dropping an unopened DeferredOpen must not create the file");
        drop(sink);
        assert!(!path.exists());
    }

    /// Opened, the sink waits for the handle and then writes the resolved
    /// header with the transform applied, followed by the blocks and one EOF.
    #[test]
    fn deferred_from_runtime_header_writes_the_resolved_header() {
        use fgumi_pipeline_core::{
            Unpushed,
            builder::{Pipeline, PipelineConfig},
            held::HeldSlot,
            outputs::OrderedBytesSingle,
            queues::QueueSpec,
            reorder::BranchOrdering,
        };

        /// Exclusive source emitting one block.
        struct OneBlock {
            block: Option<BgzfBlock>,
            held: HeldSlot<Unpushed<BgzfBlock>>,
        }
        impl Step for OneBlock {
            type Input = ();
            type Outputs = OrderedBytesSingle<BgzfBlock>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "OneBlock",
                    kind: StepKind::Exclusive,
                    sticky: true,
                    output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 20 }],
                    branch_ordering: vec![BranchOrdering::ByItemOrdinal],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                if let Some(unpushed) = self.held.take()
                    && let Err(again) = ctx.outputs.retry(unpushed)
                {
                    self.held.put(again);
                    return Ok(StepOutcome::Progress);
                }
                let Some(block) = self.block.take() else {
                    return Ok(StepOutcome::Finished);
                };
                if let Err(unpushed) = ctx.outputs.push(block) {
                    self.held.put(unpushed);
                }
                Ok(StepOutcome::Progress)
            }
        }

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("side.bam");
        let handle = HeaderHandle::new();
        let transform: ResolvedHeaderTransform = Arc::new(|header: Header| {
            let mut header = header;
            header.comments_mut().push("SIDE-TRANSFORM".into());
            Ok(header)
        });
        let header = SinkHeader::Deferred { handle: handle.clone(), transform: Some(transform) };
        let (sink, open) = WriteBgzfFile::deferred_from(path.clone(), header, 1);
        open.open().unwrap();
        assert!(path.exists(), "open() creates the file");
        assert_eq!(std::fs::read(&path).unwrap().len(), 0, "the header waits for the handle");

        let resolved = Header::builder().add_comment("ALIGNER-PROVENANCE").build();
        handle.set(resolved.clone()).expect("set");

        // An empty BAM record stream compressed to one BGZF block.
        let payload = fgumi_bgzf::compress_to_vec(&[], 1).unwrap();
        let source = OneBlock {
            block: Some(BgzfBlock {
                source: 0,
                batch_serial: 0,
                bytes: payload.into(),
                uncompressed_size: 0,
                index: None,
            }),
            held: HeldSlot::new(),
        };
        let builder = Pipeline::builder();
        builder.chain(source).chain(sink).into_sink_marker();
        builder
            .build()
            .expect("pipeline builds")
            .run(PipelineConfig { threads: 1, ..Default::default() })
            .expect("pipeline runs");

        let bytes = std::fs::read(&path).unwrap();
        assert_eq!(&bytes[bytes.len() - 28..], &BGZF_EOF, "the stream ends with one EOF");
        let mut reader = noodles::bam::io::Reader::new(std::fs::File::open(&path).unwrap());
        let header = reader.read_header().unwrap();
        let mut expected = resolved;
        expected.comments_mut().push("SIDE-TRANSFORM".into());
        assert_eq!(header.comments(), expected.comments());
        assert_eq!(header, expected);
    }

    /// Running a runtime-header deferred sink before its `DeferredOpen` is
    /// opened is an error, as for [`WriteBgzfFile::deferred`].
    #[test]
    fn deferred_from_runtime_header_running_before_open_is_an_error() {
        use fgumi_pipeline_core::builder::{Pipeline, PipelineConfig};
        use fgumi_pipeline_core::outputs::OrderedBytesSingle;
        use fgumi_pipeline_core::queues::QueueSpec;
        use fgumi_pipeline_core::reorder::BranchOrdering;

        /// Exclusive source that emits nothing.
        struct EmptySource;
        impl Step for EmptySource {
            type Input = ();
            type Outputs = OrderedBytesSingle<BgzfBlock>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "EmptySource",
                    kind: StepKind::Exclusive,
                    sticky: true,
                    output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 20 }],
                    branch_ordering: vec![BranchOrdering::ByItemOrdinal],
                }
            }
            fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                Ok(StepOutcome::Finished)
            }
        }

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("side.bam");
        let handle = HeaderHandle::new();
        handle.set(empty_header()).expect("set");
        let header = SinkHeader::Deferred { handle, transform: None };
        let (sink, _open) = WriteBgzfFile::deferred_from(path.clone(), header, 1);
        let builder = Pipeline::builder();
        builder.chain(EmptySource).chain(sink).into_sink_marker();
        let err = builder
            .build()
            .expect("pipeline builds")
            .run(PipelineConfig { threads: 1, ..Default::default() })
            .expect_err("an unopened deferred sink must fail the run");
        assert!(format!("{err:#}").contains("before its DeferredOpen was opened"), "{err:#}");
        assert!(!path.exists());
    }

    /// `with_sticky(false)` makes the sink give up its sticky slot; the
    /// default keeps today's sticky writer.
    #[rstest::rstest]
    #[case::default(None, true)]
    #[case::sticky_true(Some(true), true)]
    #[case::sticky_false(Some(false), false)]
    fn with_sticky_false_reports_non_sticky(#[case] sticky: Option<bool>, #[case] expected: bool) {
        let dir = tempfile::tempdir().unwrap();
        let (sink, _open) = WriteBgzfFile::deferred(dir.path().join("side.bam"), empty_header(), 1);
        let sink = match sticky {
            Some(sticky) => sink.with_sticky(sticky),
            None => sink,
        };
        assert_eq!(sink.profile().sticky, expected);
    }

    /// Positive coverage for the drained-finish branch of `try_run`, driven
    /// through a real 2-step pipeline (block source → sink): the sink must write
    /// exactly one trailing `BGZF_EOF` and retire its state. The negative branch
    /// (`drop_before_finish_does_not_append_eof_marker`) and the by-hand EOF
    /// (`header_only_round_trip`) left this positive path — the one that decides
    /// whether an output BAM is a valid, EOF-terminated stream — otherwise unpinned.
    #[test]
    fn try_run_drained_finish_writes_exactly_one_eof() {
        use fgumi_pipeline_core::{
            Unpushed,
            builder::{Pipeline, PipelineConfig},
            held::HeldSlot,
            outputs::OrderedBytesSingle,
            queues::QueueSpec,
            reorder::BranchOrdering,
        };

        /// Exclusive source draining a `Vec<BgzfBlock>`, one block per `try_run`.
        struct BlockSource {
            blocks: Vec<BgzfBlock>,
            held: HeldSlot<Unpushed<BgzfBlock>>,
        }
        impl Step for BlockSource {
            type Input = ();
            type Outputs = OrderedBytesSingle<BgzfBlock>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "BlockSource",
                    kind: StepKind::Exclusive,
                    sticky: true,
                    output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 20 }],
                    branch_ordering: vec![BranchOrdering::ByItemOrdinal],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                if let Some(unpushed) = self.held.take()
                    && let Err(again) = ctx.outputs.retry(unpushed)
                {
                    self.held.put(again);
                    return Ok(StepOutcome::Progress);
                }
                let Some(block) = self.blocks.pop() else {
                    return Ok(StepOutcome::Finished);
                };
                if let Err(unpushed) = ctx.outputs.push(block) {
                    self.held.put(unpushed);
                }
                Ok(StepOutcome::Progress)
            }
        }

        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let sink = WriteBgzfFile::new(&path, &empty_header(), 1).unwrap();

        // Two payload blocks with dense ordinals (0, 1). `pop()` drains the tail
        // first, so ordinal 0 is emitted before ordinal 1 for the `ByItemOrdinal`
        // reorder stage. The bytes are arbitrary non-EOF markers.
        let blocks = vec![
            BgzfBlock {
                source: 0,
                batch_serial: 1,
                bytes: vec![0xAB; 16].into(),
                uncompressed_size: 0,
                index: None,
            },
            BgzfBlock {
                source: 0,
                batch_serial: 0,
                bytes: vec![0xCD; 16].into(),
                uncompressed_size: 0,
                index: None,
            },
        ];
        let source = BlockSource { blocks, held: HeldSlot::new() };

        let builder = Pipeline::builder();
        builder.chain(source).chain(sink).into_sink_marker();
        let pipeline = builder.build().expect("pipeline builds");
        pipeline
            .run(PipelineConfig { threads: 2, ..Default::default() })
            .expect("pipeline runs to completion");

        let bytes = std::fs::read(&path).unwrap();
        assert!(bytes.len() >= 28, "header + payload + EOF present");
        assert_eq!(
            &bytes[bytes.len() - 28..],
            &BGZF_EOF,
            "the drained-finish path terminates the stream with a BGZF EOF marker"
        );
        // Exactly one trailing EOF: stripping it must not reveal a second, which
        // is what a stray `Drop`-side append would produce.
        let without_eof = &bytes[..bytes.len() - 28];
        assert!(
            without_eof.len() < 28 || without_eof[without_eof.len() - 28..] != BGZF_EOF,
            "only the drained-finish path may append EOF; Drop must not add a second"
        );
        // Both payload blocks reached disk.
        assert!(bytes.windows(16).any(|w| w == [0xAB; 16]), "first block written");
        assert!(bytes.windows(16).any(|w| w == [0xCD; 16]), "second block written");
    }

    /// Domain counter (T-BW2): drives `WriteBgzfFile` with telemetry enabled
    /// and asserts its `bytes_written` counter lands in the telemetry files
    /// with a sane, bounded value.
    ///
    /// A throttled relay sits directly upstream of `WriteBgzfFile` (rather
    /// than throttling the source) and sleeps briefly before forwarding each
    /// block — mirroring `fgumi_pipeline_core::tests::CountingSink`'s
    /// per-item `thread::sleep`. This matters here specifically: an earlier
    /// version of this test throttled only the *source*, and — because the
    /// byte-bounded queue between source and sink is large enough to never
    /// backpressure — the single worker thread ran the (unthrottled) source
    /// to completion first and only then burned through every `WriteBgzfFile`
    /// dispatch in a sub-millisecond tail burst, so the 1ms sampler observed
    /// `bytes_written == 0` at every tick even though the file itself was
    /// written correctly. Throttling the step feeding `WriteBgzfFile` directly
    /// paces its OWN dispatches across the run, regardless of how the
    /// upstream source is scheduled.
    #[test]
    #[allow(clippy::too_many_lines)] // inline test Steps (source/relay) + telemetry assertions
    fn try_run_bumps_bytes_written_counter() {
        use fgumi_pipeline_core::{
            Unpushed,
            builder::{InstrumentationLevel, Pipeline, PipelineConfig},
            held::HeldSlot,
            outputs::OrderedBytesSingle,
            queues::QueueSpec,
            reorder::BranchOrdering,
            runtime::telemetry::TelemetryConfig,
        };
        use std::time::Duration;

        /// Exclusive source draining a `Vec<BgzfBlock>`, one block per `try_run`.
        struct BlockSource {
            blocks: Vec<BgzfBlock>,
            held: HeldSlot<Unpushed<BgzfBlock>>,
        }
        impl Step for BlockSource {
            type Input = ();
            type Outputs = OrderedBytesSingle<BgzfBlock>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "BlockSource",
                    kind: StepKind::Exclusive,
                    sticky: true,
                    output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 20 }],
                    branch_ordering: vec![BranchOrdering::ByItemOrdinal],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                if let Some(unpushed) = self.held.take()
                    && let Err(again) = ctx.outputs.retry(unpushed)
                {
                    self.held.put(again);
                    return Ok(StepOutcome::Progress);
                }
                let Some(block) = self.blocks.pop() else {
                    return Ok(StepOutcome::Finished);
                };
                if let Err(unpushed) = ctx.outputs.push(block) {
                    self.held.put(unpushed);
                }
                Ok(StepOutcome::Progress)
            }
        }

        /// Serial pass-through directly upstream of `WriteBgzfFile`: sleeps
        /// briefly before forwarding each block, throttling `WriteBgzfFile`'s
        /// own dispatch rate regardless of how the source is scheduled.
        struct ThrottledRelay {
            held: HeldSlot<Unpushed<BgzfBlock>>,
        }
        impl Step for ThrottledRelay {
            type Input = BgzfBlock;
            type Outputs = OrderedBytesSingle<BgzfBlock>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "ThrottledRelay",
                    kind: StepKind::Serial,
                    sticky: false,
                    // Deliberately tiny (room for ~1 block): the scheduler's
                    // drain-first round-robin keeps re-dispatching an upstream
                    // step (restarting the walk from the top) as long as it
                    // keeps returning `Progress`, so a generously-sized queue
                    // here would let this relay (and the source before it) run
                    // to completion in one uninterrupted burst, and
                    // `WriteBgzfFile` would only get dispatched afterward — in
                    // its own sub-millisecond burst, too fast for the sampler
                    // to catch mid-climb (this is exactly what an earlier,
                    // large-queue version of this test hit: `bytes_written`
                    // read 0 at every tick despite the file being written
                    // correctly). A near-single-item budget forces real
                    // backpressure: this relay pushes one block, blocks until
                    // `WriteBgzfFile` drains it, then sleeps again for the
                    // next — interleaving the two steps' dispatches evenly
                    // across the whole run.
                    output_queues: vec![QueueSpec::ByteBounded { limit_bytes: BLOCK_LEN as u64 }],
                    branch_ordering: vec![BranchOrdering::ByItemOrdinal],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                if let Some(unpushed) = self.held.take()
                    && let Err(again) = ctx.outputs.retry(unpushed)
                {
                    self.held.put(again);
                    return Ok(StepOutcome::Contention);
                }
                match ctx.input.pop() {
                    Some(block) => {
                        std::thread::sleep(Duration::from_micros(300));
                        if let Err(unpushed) = ctx.outputs.push(block) {
                            self.held.put(unpushed);
                        }
                        Ok(StepOutcome::Progress)
                    }
                    None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                    None => Ok(StepOutcome::NoProgress),
                }
            }
        }

        const N_BLOCKS: usize = 50;
        const BLOCK_LEN: usize = 64;

        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let sink = WriteBgzfFile::new(&path, &empty_header(), 1).unwrap();

        let mut blocks: Vec<BgzfBlock> = (0..N_BLOCKS as u64)
            .map(|i| BgzfBlock {
                source: 0,
                batch_serial: i,
                bytes: vec![0xABu8; BLOCK_LEN].into(),
                uncompressed_size: 0,
                index: None,
            })
            .collect();
        blocks.reverse(); // `pop()` drains the tail first, so ordinals come out dense.
        let expected_bytes = (N_BLOCKS * BLOCK_LEN) as u64;
        let source = BlockSource { blocks, held: HeldSlot::new() };
        let relay = ThrottledRelay { held: HeldSlot::new() };

        let dir =
            std::env::temp_dir().join(format!("fgumi-tbw2-write-bgzf-file-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let stem = dir.join("run");

        let builder = Pipeline::builder();
        builder.chain(source).chain(relay).chain(sink).into_sink_marker();
        let pipeline = builder.build().expect("pipeline builds");
        pipeline
            .run(PipelineConfig {
                threads: 1,
                instrumentation: InstrumentationLevel::Summary,
                telemetry: Some(TelemetryConfig {
                    stem: stem.clone(),
                    interval: Duration::from_millis(1),
                }),
                ..Default::default()
            })
            .expect("pipeline runs to completion");

        // `WriteBgzfFile` is step index 2 (source=0, relay=1, sink=2).
        let names = std::fs::read_to_string(dir.join("run.ticks.counter_names.tsv")).unwrap();
        let name_rows: Vec<&str> = names.lines().skip(1).filter(|l| l.starts_with("2\t")).collect();
        assert_eq!(
            name_rows,
            vec!["2\t0\tbytes_written\tbytes"],
            "WriteBgzfFile declares exactly one bytes_written counter"
        );

        let counters = std::fs::read_to_string(dir.join("run.ticks.counters.tsv")).unwrap();
        let last_value = counters
            .lines()
            .skip(1)
            .filter(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                f[2] == "2" && f[3] == "0"
            })
            .last()
            .map(|l| l.split('\t').nth(5).unwrap().parse::<u64>().unwrap())
            .expect("bytes_written counter recorded at least once");
        assert!(last_value > 0 && last_value <= expected_bytes, "last_value={last_value}");

        // Ground truth, independent of the sampled telemetry file.
        let on_disk = std::fs::read(&path).unwrap();
        assert!(on_disk.len() as u64 >= expected_bytes, "all blocks reached disk");

        std::fs::remove_dir_all(&dir).ok();
    }

    /// L5 positive coverage for the inline-BAI join: drives a real 2-step
    /// `BlockSource → WriteBgzfFile` pipeline (mirroring
    /// `try_run_drained_finish_writes_exactly_one_eof`) with `with_bai_index`
    /// attached and two payload blocks carrying manifests. Block B's record
    /// straddles a physical block boundary (`uoffset % B + len > B`) to
    /// exercise `compute_end_vpos`'s forward walk across noted blocks. The
    /// synthetic compressed bytes are not valid BGZF — validity of the BGZF
    /// stream is not under test here, only that the manifest offsets join
    /// correctly into a parseable `.bai`. A deferred sink (`deferred`) asks
    /// for the index ([`WriteBgzfFile::with_bai_index_from_header`], counting
    /// its header's one reference) before its file exists and must join from
    /// the same starting offset, the header its `DeferredOpen` writes.
    #[rstest::rstest]
    #[allow(clippy::too_many_lines)] // inline test Step + exhaustive offset assertions
    fn inline_index_writes_valid_bai_with_straddling_record(#[values(false, true)] deferred: bool) {
        use fgumi_bam_io::AlignmentContext;
        use fgumi_pipeline_core::{
            Unpushed,
            builder::{Pipeline, PipelineConfig},
            held::HeldSlot,
            outputs::OrderedBytesSingle,
            queues::QueueSpec,
            reorder::BranchOrdering,
        };
        use noodles::core::Position;

        use crate::types::{BamIndexManifest, RecordIndexEntry};

        /// Exclusive source draining a `Vec<BgzfBlock>`, one block per `try_run`.
        struct BlockSource {
            blocks: Vec<BgzfBlock>,
            held: HeldSlot<Unpushed<BgzfBlock>>,
        }
        impl Step for BlockSource {
            type Input = ();
            type Outputs = OrderedBytesSingle<BgzfBlock>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "BlockSource",
                    kind: StepKind::Exclusive,
                    sticky: true,
                    output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 20 }],
                    branch_ordering: vec![BranchOrdering::ByItemOrdinal],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                if let Some(unpushed) = self.held.take()
                    && let Err(again) = ctx.outputs.retry(unpushed)
                {
                    self.held.put(again);
                    return Ok(StepOutcome::Progress);
                }
                let Some(block) = self.blocks.pop() else {
                    return Ok(StepOutcome::Finished);
                };
                if let Err(unpushed) = ctx.outputs.push(block) {
                    self.held.put(unpushed);
                }
                Ok(StepOutcome::Progress)
            }
        }

        const B: usize = BGZF_MAX_BLOCK_SIZE;

        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let bai_path = fgumi_bam_io::bai_sidecar_path(&path);
        let sink = if deferred {
            let header = super::index_tests::header_with_refs(1);
            let (sink, open) = WriteBgzfFile::deferred(path.to_path_buf(), header, 1);
            let sink = sink.with_bai_index_from_header(bai_path.clone()).unwrap();
            open.open().unwrap();
            sink
        } else {
            WriteBgzfFile::new(&path, &empty_header(), 1)
                .unwrap()
                .with_bai_index(bai_path.clone(), 1)
        };

        let ctx0 = Some(AlignmentContext {
            ref_id: 0,
            start: Position::try_from(1).unwrap(),
            end: Position::try_from(11).unwrap(),
            is_mapped: true,
        });
        let ctx1 = Some(AlignmentContext {
            ref_id: 0,
            start: Position::try_from(200).unwrap(),
            end: Position::try_from(210).unwrap(),
            is_mapped: true,
        });

        // Block A (ordinal 0): one physical block, one record fully inside it.
        let block_a = BgzfBlock {
            source: 0,
            batch_serial: 0,
            bytes: vec![0xAA; 50].into(),
            uncompressed_size: 30,
            index: Some(Box::new(BamIndexManifest {
                phys_comp_len: vec![50],
                records: vec![RecordIndexEntry { uoffset: 0, len: 20, ctx: ctx0 }],
            })),
        };
        // Block B (ordinal 1): two physical blocks (block numbers 1 and 2,
        // continuing from block A's single block 0); one record straddles the
        // boundary between them.
        let straddle_uoffset = u32::try_from(B - 10).unwrap();
        let block_b = BgzfBlock {
            source: 0,
            batch_serial: 1,
            bytes: vec![0xBB; 90].into(),
            uncompressed_size: u32::try_from(B).unwrap() + 20,
            index: Some(Box::new(BamIndexManifest {
                phys_comp_len: vec![45, 45],
                records: vec![RecordIndexEntry { uoffset: straddle_uoffset, len: 20, ctx: ctx1 }],
            })),
        };

        // `pop()` drains the tail first, so ordinal 0 (block_a) is emitted
        // before ordinal 1 (block_b) — see the comment in
        // `try_run_drained_finish_writes_exactly_one_eof`.
        let blocks = vec![block_b, block_a];
        let source = BlockSource { blocks, held: HeldSlot::new() };

        let builder = Pipeline::builder();
        builder.chain(source).chain(sink).into_sink_marker();
        let pipeline = builder.build().expect("pipeline builds");
        pipeline
            .run(PipelineConfig { threads: 2, ..Default::default() })
            .expect("pipeline runs to completion");

        let index_bytes = std::fs::read(&bai_path).expect("bai sidecar written");
        let index = noodles::bam::bai::io::Reader::new(&index_bytes[..])
            .read_index()
            .expect("bai sidecar parses");
        let refseqs = index.reference_sequences();
        assert_eq!(refseqs.len(), 1, "num_refs propagated");

        // The join's virtual offsets are hand-computable from the fixed manifests.
        // The only runtime unknown is the compressed header length; recover it
        // independently from the file layout — header (H bytes) + block_a (50) +
        // block_b (90) + BGZF EOF — so nothing below is read from the code under test.
        let bam_bytes = std::fs::read(&path).expect("bam written");
        let header_len = bam_bytes.len() as u64 - 50 - 90 - BGZF_EOF.len() as u64;

        let vpos = |coffset: u64, uoffset: u16| {
            noodles::bgzf::VirtualPosition::try_from((coffset, uoffset)).expect("valid vpos")
        };
        // Both records fall in the same bin (positions 1 and 200 are both inside
        // the first 16 kbp bin), so their per-record chunks coalesce into one
        // chunk spanning the earliest start to the latest end. Its endpoints pin
        // the two offsets the join must get right:
        //   start = record 0's start — block A's single physical block at
        //           coffset `header_len`, uncompressed offset 0;
        //   end   = record 1's end — the straddling record ends 10 bytes into
        //           block B's *second* physical block (coffset header_len + 95),
        //           which is the forward walk `compute_end_vpos` performs. A
        //           dropped straddling record would end at record 0's end
        //           (vpos(header_len, 20)) instead.
        let expected_start = vpos(header_len, 0);
        let expected_end = vpos(header_len + 95, 10);

        let chunks: Vec<_> = refseqs[0]
            .bins()
            .iter()
            .flat_map(|(_, bin)| bin.chunks().iter().map(|c| (c.start(), c.end())))
            .collect();
        assert_eq!(
            chunks,
            vec![(expected_start, expected_end)],
            "the joined bin must hold exactly one chunk spanning record 0's start to the \
             straddling record 1's end"
        );
    }

    /// No payload blocks reach the sink (only the header). Drained-finish must
    /// still build and write a `.bai` whose references are all present but
    /// empty — matching a coordinate-sorted BAM with no records.
    #[test]
    fn inline_index_empty_input_writes_valid_empty_bai() {
        use fgumi_pipeline_core::{
            Unpushed,
            builder::{Pipeline, PipelineConfig},
            held::HeldSlot,
            outputs::OrderedBytesSingle,
            queues::QueueSpec,
            reorder::BranchOrdering,
        };
        /// Exclusive source that immediately finishes with no blocks.
        struct BlockSource {
            blocks: Vec<BgzfBlock>,
            held: HeldSlot<Unpushed<BgzfBlock>>,
        }
        impl Step for BlockSource {
            type Input = ();
            type Outputs = OrderedBytesSingle<BgzfBlock>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "BlockSource",
                    kind: StepKind::Exclusive,
                    sticky: true,
                    output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 20 }],
                    branch_ordering: vec![BranchOrdering::ByItemOrdinal],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                if let Some(unpushed) = self.held.take()
                    && let Err(again) = ctx.outputs.retry(unpushed)
                {
                    self.held.put(again);
                    return Ok(StepOutcome::Progress);
                }
                let Some(block) = self.blocks.pop() else {
                    return Ok(StepOutcome::Finished);
                };
                if let Err(unpushed) = ctx.outputs.push(block) {
                    self.held.put(unpushed);
                }
                Ok(StepOutcome::Progress)
            }
        }

        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let bai_path = fgumi_bam_io::bai_sidecar_path(&path);
        let sink = WriteBgzfFile::new(&path, &empty_header(), 1)
            .unwrap()
            .with_bai_index(bai_path.clone(), 3);

        let source = BlockSource { blocks: vec![], held: HeldSlot::new() };

        let builder = Pipeline::builder();
        builder.chain(source).chain(sink).into_sink_marker();
        let pipeline = builder.build().expect("pipeline builds");
        pipeline
            .run(PipelineConfig { threads: 2, ..Default::default() })
            .expect("pipeline runs to completion");

        let index_bytes = std::fs::read(&bai_path).expect("bai sidecar written for empty input");
        let index = noodles::bam::bai::io::Reader::new(&index_bytes[..])
            .read_index()
            .expect("bai sidecar parses");
        assert_eq!(
            index.reference_sequences().len(),
            3,
            "empty index still carries an entry per reference"
        );
        for rs in index.reference_sequences() {
            assert!(rs.bins().is_empty(), "no records means no bins");
        }
    }

    #[test]
    fn new_with_handle_defers_header_until_resolved() {
        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let handle = HeaderHandle::new();
        let step = WriteBgzfFile::new_with_handle(&path, handle.clone(), 1, None).unwrap();

        let bytes_before = std::fs::read(&path).unwrap();
        assert_eq!(bytes_before.len(), 0, "no bytes written until header resolves");

        {
            let mut guard = step.state.lock();
            let state = guard.as_mut().expect("state present");
            assert!(state.pending_header.is_some(), "handle still pending");
            let wrote = WriteBgzfFile::try_write_pending_header(state, &path).unwrap();
            assert!(!wrote, "unresolved handle should yield without writing");
            assert!(state.pending_header.is_some(), "still pending after no-op probe");
        }
        let bytes_mid = std::fs::read(&path).unwrap();
        assert_eq!(bytes_mid.len(), 0, "still nothing on disk after no-op probe");

        handle.set(empty_header()).expect("first set");
        {
            let mut guard = step.state.lock();
            let state = guard.as_mut().expect("state present");
            let wrote = WriteBgzfFile::try_write_pending_header(state, &path).unwrap();
            assert!(wrote, "resolved handle should write");
            assert!(state.pending_header.is_none(), "pending slot cleared");
            state.out.flush().unwrap();
        }
        let bytes_after = std::fs::read(&path).unwrap();
        assert!(bytes_after.len() >= 2, "header BGZF block emitted");
        assert_eq!(&bytes_after[0..2], &[0x1f, 0x8b], "BGZF/gzip magic at start");
    }

    #[test]
    fn resolved_header_transform_runs_on_the_resolved_header() {
        use std::sync::{Arc, Mutex as StdMutex};

        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let handle = HeaderHandle::new();

        // Capture the header the transform is handed, to prove it is the
        // runtime-resolved (aligner) header — not a build-time header.
        let seen: Arc<StdMutex<Option<Header>>> = Arc::new(StdMutex::new(None));
        let seen_for_closure = Arc::clone(&seen);
        let transform: ResolvedHeaderTransform = Arc::new(move |resolved: Header| {
            *seen_for_closure.lock().unwrap() = Some(resolved.clone());
            Ok(resolved)
        });

        let step =
            WriteBgzfFile::new_with_handle(&path, handle.clone(), 1, Some(transform)).unwrap();

        // Nothing is written (and the transform must not run) until the handle
        // resolves.
        {
            let mut guard = step.state.lock();
            let state = guard.as_mut().expect("state present");
            assert!(!WriteBgzfFile::try_write_pending_header(state, &path).unwrap());
        }
        assert!(seen.lock().unwrap().is_none(), "transform must not run before resolution");

        // Resolve with a distinctive header standing in for the aligner's
        // runtime-resolved header.
        let resolved = Header::builder().add_comment("ALIGNER-PROVENANCE").build();
        handle.set(resolved.clone()).expect("set");
        {
            let mut guard = step.state.lock();
            let state = guard.as_mut().expect("state present");
            assert!(
                WriteBgzfFile::try_write_pending_header(state, &path).unwrap(),
                "resolved -> written"
            );
            state.out.flush().unwrap();
        }

        // The transform ran, and it received the resolved header — so a
        // post-align stage's transform is applied on top of the aligner header.
        assert_eq!(
            seen.lock().unwrap().as_ref(),
            Some(&resolved),
            "transform must receive the resolved header, preserving aligner provenance",
        );
        assert!(std::fs::read(&path).unwrap().len() >= 2, "header block was written");
    }

    #[test]
    fn new_with_handle_propagates_poison() {
        let path = tempfile::NamedTempFile::new().unwrap().into_temp_path();
        let handle = HeaderHandle::new();
        let step = WriteBgzfFile::new_with_handle(&path, handle.clone(), 1, None).unwrap();

        handle.poison(io::Error::new(io::ErrorKind::BrokenPipe, "aligner died")).unwrap();
        let mut guard = step.state.lock();
        let state = guard.as_mut().expect("state present");
        let err = WriteBgzfFile::try_write_pending_header(state, &path).expect_err("poison");
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
        assert_eq!(err.to_string(), "aligner died");
    }

    #[test]
    fn drop_before_finish_does_not_append_eof_marker() {
        // A sink dropped before the drained-finish path in `try_run` (e.g. a
        // pipeline abort) must NOT append the BGZF EOF marker. Appending it
        // would stamp a "complete stream" signature onto a truncated BAM,
        // hiding the truncation from downstream readers. See the `Drop` doc.
        let path = tempfile::NamedTempFile::new().unwrap();
        let path_buf = path.path().to_path_buf();
        let header = empty_header();
        // `new` eagerly writes the header (pending_header is None), so the
        // only thing standing between this state and a valid EOF marker is
        // the `try_run` drained-finish path, which we never reach.
        let step = WriteBgzfFile::new(&path_buf, &header, 1).unwrap();
        drop(step);

        let bytes = std::fs::read(&path_buf).unwrap();
        assert!(bytes.len() >= 28, "header bytes should be on disk");
        let tail = &bytes[bytes.len() - 28..];
        assert_ne!(tail, &BGZF_EOF, "aborted output must not end with a valid BGZF EOF marker");
    }

    #[test]
    fn drop_with_unresolved_handle_leaves_empty_file() {
        let path = tempfile::NamedTempFile::new().unwrap();
        let path_buf = path.path().to_path_buf();
        let handle = HeaderHandle::new();
        let step = WriteBgzfFile::new_with_handle(&path_buf, handle, 1, None).unwrap();
        drop(step);

        let bytes = std::fs::read(&path_buf).unwrap();
        assert_eq!(bytes.len(), 0, "Drop with unresolved handle must skip EOF — see Drop doc");
    }
}

#[cfg(test)]
mod index_tests;

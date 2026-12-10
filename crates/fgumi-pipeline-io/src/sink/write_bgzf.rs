//! `WriteBgzfFile` sink step. `Serial + Affinity::Writer` by default, or
//! `StepKind::Detached` (its own dedicated thread, off the pool) when built
//! via [`WriteBgzfFile::with_detached`] — used only on the standalone-sort
//! terminal (lever 2, legacy "N + 2"). Receives pre-compressed `BgzfBlock`s
//! from `BgzfCompress` and writes them directly to disk.

use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Weak};

use fgumi_bam_io::{BaiBuilder, OutputSink, close_buffered, open_output_writer, write_bai_index};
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
    name: &'static str,
    /// When `Some`, advertise `StepKind::Detached` so the framework drives this
    /// sink on its own dedicated driver thread (off the work-stealing pool) in the
    /// given [`DetachedGroup`], instead of `Serial + Affinity::Writer`. The caller
    /// (e.g. the sort chain) supplies the group via [`Self::with_detached`], so
    /// this generic sink carries no chain-specific grouping. `None` (the default)
    /// keeps the pool-scheduled writer that every other chain uses.
    detached_group: Option<DetachedGroup>,
}

/// Lifecycle of the sink's output.
// One per sink, the same footprint as the `Option<WriterState>` it replaced;
// boxing `Open` would only add an indirection to every block write.
#[allow(clippy::large_enum_variant)]
enum SinkState {
    /// Built by [`WriteBgzfFile::deferred`]; the file does not exist until
    /// [`DeferredOpen::open`] runs.
    Unopened,
    /// The file is open and its header written (or pending on a handle).
    Open(WriterState),
    /// The stream was finished (EOF written) or abandoned.
    Closed,
}

impl SinkState {
    /// The open writer, if any.
    fn as_mut(&mut self) -> Option<&mut WriterState> {
        match self {
            Self::Open(state) => Some(state),
            Self::Unopened | Self::Closed => None,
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
    /// Present only on a sink built by [`WriteBgzfFile::new_with_bai_index`]. `None`
    /// for every writer that doesn't build an inline index.
    bai: Option<BaiSink>,
}

/// Per-writer inline BAI indexing state: the [`BaiBuilder`] accumulating
/// resolved chunks, the running physical block-number watermark (continuing
/// across batches so block numbers stay globally unique and monotonic), the
/// reference count to build the final index with, and the sidecar path to
/// write it to.
struct BaiSink {
    bai: BaiBuilder,
    next_block_no: u64,
    num_refs: usize,
    sidecar_path: PathBuf,
}

/// Transform applied to the aligner's runtime-resolved header before it is
/// written. Lets a post-`Align` stage (sort-order rewrite, consensus header,
/// clip) re-apply its header change on top of the resolved header — which
/// carries the aligner's runtime `@PG`/`@RG`/`@CO` — instead of discarding that
/// provenance by writing a build-time header.
pub type ResolvedHeaderTransform = Box<dyn Fn(Header) -> io::Result<Header> + Send + Sync>;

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

impl WriteBgzfFile {
    /// Open `path`, BGZF-compress and write the BAM header bytes, return
    /// the sink ready to receive `BgzfBlock`s.
    ///
    /// Opens the sink through [`open_output_writer`], so `-`/`/dev/stdout`
    /// stream to the pipe rather than creating a regular file with that name
    /// (mirrors `WriteRawFile::new`, which
    /// opens the FASTQ sink through the same `open_output_sink`). `SinkSpec::BamWithIndex` still rejects
    /// stdout upstream in `add_sink` (`new_with_bai_index` requires a seekable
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
        Ok(Self::with_state(SinkState::Open(state)))
    }

    /// Build the sink without touching `path`: the file is created, and the
    /// header written, only when the returned [`DeferredOpen`] is opened.
    ///
    /// Lets a caller that assembles several steps before any of them can fail
    /// (e.g. a chain builder adding a rejects sink mid-build) create no file
    /// until the whole assembly has succeeded. Running the sink before its
    /// `DeferredOpen` is opened is an error, never a silent no-op; dropping an
    /// unopened `DeferredOpen` leaves nothing on disk. Inline BAI indexing
    /// ([`Self::new_with_bai_index`]) is not supported on a deferred sink.
    #[must_use]
    pub fn deferred(path: PathBuf, header: Header, compression_level: u32) -> (Self, DeferredOpen) {
        let sink = Self::with_state(SinkState::Unopened);
        let open =
            DeferredOpen { state: Arc::downgrade(&sink.state), path, header, compression_level };
        (sink, open)
    }

    fn with_state(state: SinkState) -> Self {
        Self { state: Arc::new(Mutex::new(state)), name: "WriteBgzfFile", detached_group: None }
    }

    /// Open `path` and write the BGZF-compressed BAM header.
    fn open_eager(path: &Path, header: &Header, compression_level: u32) -> io::Result<WriterState> {
        let sink = open_output_writer(path)
            // `{e:#}` (alternate) so the anyhow source chain — the underlying OS
            // error, e.g. permission denied / ENOENT — survives, not just the
            // generic path-context line.
            .map_err(|e| io::Error::other(format!("open_output_writer: {e:#}")))?;
        Self::start_eager(sink, header, compression_level)
    }

    /// Write the BGZF-compressed BAM header to the freshly opened `sink`.
    fn start_eager(
        sink: Box<dyn OutputSink>,
        header: &Header,
        compression_level: u32,
    ) -> io::Result<WriterState> {
        let mut out = BufWriter::with_capacity(256 * 1024, sink);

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

        Ok(WriterState { out, pending_header: None, coffset, bai: None })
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

    /// [`Self::new`] with an inline BAI indexer: as each [`BgzfBlock`]
    /// carrying a manifest (see [`crate::types::BamIndexManifest`]) is
    /// written, its records are joined into a fresh [`BaiBuilder`] using this
    /// writer's own cumulative compressed offset, and the resulting `.bai` is
    /// written to `sidecar_path` once the BGZF stream is drained and finished.
    ///
    /// Any file already at `sidecar_path` (an earlier run's index) is removed
    /// before `path` is created or truncated, so a run that fails or is
    /// interrupted leaves no index beside a BAM it does not describe. Only the
    /// sidecar's name is unlinked: a sidecar that is a symlink or hard link to
    /// another file leaves that file alone.
    ///
    /// A `path` that would write into `sidecar_path` (whose BAM the index would
    /// then be renamed over) is refused. Before anything is removed, any hop of
    /// `path`'s symlink chain that is `sidecar_path` (even a dangling link, or
    /// one in the middle of the chain) is refused, as is a chain too long or
    /// looping to resolve. That check compares paths, so it misses aliases the
    /// filesystem makes (a case-insensitive volume) and a link changed after
    /// it; the authoritative check follows creating `path`: a file at
    /// `sidecar_path` that is the one just created (the same `(dev, ino)` on
    /// Unix) is removed and the open refused.
    ///
    /// If creating `path` then fails (for example, it is not writable), the
    /// earlier run's BAM is left without its index: never beside an index
    /// that may not describe it.
    ///
    /// A `header` a BAI cannot address (a reference longer than 2^29 bp) is
    /// refused before anything is removed or created, rather than when the
    /// first record past 2^29 reaches the indexer mid-run.
    ///
    /// Only the eager-header constructor takes an index: a deferred-header
    /// writer ([`Self::new_with_handle`]) has no fixed `coffset` starting point
    /// until its header resolves, and joining a manifest against a `coffset`
    /// that later shifts underneath it would produce a `.bai` with wrong
    /// virtual offsets. Deferred-header inline indexing is unsupported for now.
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
    /// `new_with_bai_index` must preserve (or re-verify) that guarantee before
    /// wiring a new record stream into this sink.
    ///
    /// [`AlignmentContext`]: fgumi_bam_io::AlignmentContext
    ///
    /// # Errors
    ///
    /// A reference in `header` is longer than a BAI can address (wrapping
    /// [`fgumi_bam_io::BaiReferenceTooLong`]; checked first), `path` is stdout
    /// (an index needs a file) or a CRAM name, `path` would write into
    /// `sidecar_path` or its symlink chain cannot be resolved, `sidecar_path`
    /// cannot be removed (the error names it), or as [`Self::new`].
    pub fn new_with_bai_index<P: AsRef<Path>>(
        path: P,
        header: &Header,
        compression_level: u32,
        sidecar_path: PathBuf,
        num_refs: usize,
    ) -> io::Result<Self> {
        let path = path.as_ref();
        fgumi_bam_io::ensure_bai_addressable(header, path).map_err(io::Error::other)?;
        if fgumi_bam_io::is_stdout_path(path) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("an inline BAI index needs a file output, not stdout ({})", path.display()),
            ));
        }
        fgumi_bam_io::reject_cram_output(path).map_err(|e| io::Error::other(format!("{e:#}")))?;
        remove_stale_sidecar(path, &sidecar_path)?;
        let file = std::fs::File::create(path).map_err(|e| {
            io::Error::new(
                e.kind(),
                format!("Failed to create output BAM: {}: {e}", path.display()),
            )
        })?;
        refuse_if_created_at_sidecar(&file, path, &sidecar_path)?;
        let sink: Box<dyn OutputSink> = Box::new(fgumi_bam_io::OutputFile::from(file));
        let mut state = Self::start_eager(sink, header, compression_level)?;
        state.bai =
            Some(BaiSink { bai: BaiBuilder::new(), next_block_no: 0, num_refs, sidecar_path });
        Ok(Self::with_state(SinkState::Open(state)))
    }

    /// Attach an inline BAI indexer to a sink built by [`Self::new`]: the
    /// indexing of [`Self::new_with_bai_index`], whose docs (including the
    /// coordinate-sorted precondition) apply here too.
    ///
    /// Unlike [`Self::new_with_bai_index`], this cannot remove a stale sidecar
    /// before the BAM is truncated: it is attached after [`Self::new`] has
    /// already created or truncated `path`, so an earlier run's index stays
    /// beside it until this run's drained finish replaces it, and a run that
    /// fails or is interrupted first leaves that index beside a BAM it does not
    /// describe.
    ///
    /// It also does not check the header: a reference longer than a BAI can
    /// address (2^29 bp) fails only when the first record past 2^29 is indexed,
    /// mid-run, leaving a truncated BAM. [`Self::new_with_bai_index`] refuses
    /// such a header before anything is written.
    ///
    /// # Panics
    ///
    /// Panics if `state.pending_header` is `Some` (i.e. this was built via
    /// [`Self::new_with_handle`]), or if the sink was built by
    /// [`Self::deferred`]: inline indexing is unsupported on a deferred sink.
    #[deprecated(
        note = "use new_with_bai_index, which also removes a stale sidecar before the BAM is created"
    )]
    #[must_use]
    pub fn with_bai_index(self, sidecar_path: PathBuf, num_refs: usize) -> Self {
        {
            let mut guard = self.state.lock();
            let state = guard
                .as_mut()
                .expect("with_bai_index requires an open sink: not supported on a deferred sink");
            assert!(
                state.pending_header.is_none(),
                "with_bai_index requires the eager-header constructor (deferred-header inline indexing is unsupported)"
            );
            state.bai =
                Some(BaiSink { bai: BaiBuilder::new(), next_block_no: 0, num_refs, sidecar_path });
        }
        self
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
        let sink = open_output_writer(path.as_ref())
            // `{e:#}` (alternate) so the anyhow source chain — the underlying OS
            // error, e.g. permission denied / ENOENT — survives, not just the
            // generic path-context line.
            .map_err(|e| io::Error::other(format!("open_output_writer: {e:#}")))?;
        let out = BufWriter::with_capacity(256 * 1024, sink);
        Ok(Self::with_state(SinkState::Open(WriterState {
            out,
            pending_header: Some(PendingHeader { handle, compression_level, transform }),
            coffset: 0,
            bai: None,
        })))
    }

    fn try_write_pending_header(state: &mut WriterState) -> io::Result<bool> {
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

        let mut header_bytes = Vec::new();
        fgumi_bam_io::write_bam_header(&mut header_bytes, &header_clone)
            .map_err(|e| io::Error::other(format!("write_bam_header: {e}")))?;
        let mut hc = InlineBgzfCompressor::new(level);
        hc.write_all(&header_bytes)?;
        hc.flush()?;
        // As in `new`: measure the header's compressed length via a `Vec`
        // first so `state.coffset` stays correct for a future fused
        // deferred-header + inline-index path (today only the eager
        // `new_with_bai_index` indexes, so this is currently dead weight — but
        // cheap and correct to keep in sync).
        let mut header_blocks = Vec::new();
        hc.write_blocks_to(&mut header_blocks)?;
        state.coffset += header_blocks.len() as u64;
        external_wait(|| state.out.write_all(&header_blocks))?;

        state.pending_header = None;
        Ok(true)
    }
}

/// The pending file creation of a sink built by [`WriteBgzfFile::deferred`].
pub struct DeferredOpen {
    /// Weak so that opening after the sink was dropped creates no file.
    state: Weak<Mutex<SinkState>>,
    path: PathBuf,
    header: Header,
    compression_level: u32,
}

impl DeferredOpen {
    /// The path [`Self::open`] will create.
    #[must_use]
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// Create the file and write its BAM header, readying the sink to run.
    ///
    /// # Errors
    ///
    /// Returns I/O errors from path open or header write, or an error without
    /// touching the path if the sink has already been dropped (nothing could
    /// ever write to or finish the file).
    pub fn open(self) -> io::Result<()> {
        let Some(state) = self.state.upgrade() else {
            return Err(io::Error::other(format!(
                "cannot open {}: its WriteBgzfFile sink was dropped",
                self.path.display()
            )));
        };
        let writer = WriteBgzfFile::open_eager(&self.path, &self.header, self.compression_level)?;
        *state.lock() = SinkState::Open(writer);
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
            sticky: true,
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
            SinkState::Unopened => {
                return Err(io::Error::other(
                    "WriteBgzfFile: run before its DeferredOpen was opened",
                ));
            }
        };

        let header_ready = Self::try_write_pending_header(state)?;
        if header_ready && let Some(block) = ctx.input.pop() {
            // Join this block's manifest into the inline BAI builder, using
            // this writer's own cumulative compressed offset, BEFORE writing
            // the block's bytes — `state.coffset` at this point is exactly the
            // physical file offset the block's first physical BGZF block will
            // land at.
            if let Some(sink) = state.bai.as_mut()
                && let Some(manifest) = &block.index
            {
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
            if !header_ready {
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
            external_wait(|| write_bai_index(&sink.sidecar_path, &index))
                .map_err(io::Error::other)?;
            log::info!("Wrote BAM index: {}", sink.sidecar_path.display());
        }
        Ok(())
    }
}

/// The most symlinks followed resolving an output, the usual kernel limit.
const MAX_SYMLINK_HOPS: usize = 40;

/// Remove an earlier run's index at `sidecar` before `output` is written. A
/// missing sidecar is fine. Only the name is unlinked, so a sidecar that is a
/// link to another file (even to `output`) leaves that file alone. Refused
/// before anything is removed, as its BAM would be written into the sidecar
/// and the index then renamed over it: an `output` with any hop of its
/// symlink chain at `sidecar` (dangling or not), one that resolves to an
/// existing `sidecar` (see [`output_resolves_to_sidecar`]), and a chain that
/// cannot be resolved (see [`symlink_chain_reaches`]).
fn remove_stale_sidecar(output: &Path, sidecar: &Path) -> io::Result<()> {
    if symlink_chain_reaches(output, sidecar)? || output_resolves_to_sidecar(output, sidecar) {
        return Err(same_file_error(output, sidecar));
    }
    match std::fs::remove_file(sidecar) {
        Err(e) if e.kind() != io::ErrorKind::NotFound => Err(io::Error::new(
            e.kind(),
            format!("failed to remove the stale index {}: {e}", sidecar.display()),
        )),
        _ => Ok(()),
    }
}

/// Whether `output`, or any link its symlink chain passes through, is
/// `target` (compared by [`resolve_parent`], so a link is not followed past
/// the hop being compared; a relative link target is joined to its link's
/// directory).
///
/// # Errors
///
/// The chain is longer than [`MAX_SYMLINK_HOPS`] links, or loops.
fn symlink_chain_reaches(output: &Path, target: &Path) -> io::Result<bool> {
    let target = resolve_parent(target);
    let mut hop = output.to_path_buf();
    for _ in 0..=MAX_SYMLINK_HOPS {
        if resolve_parent(&hop) == target {
            return Ok(true);
        }
        let Ok(link) = std::fs::read_link(&hop) else { return Ok(false) };
        // `join` keeps an absolute target as is.
        hop = hop.parent().map_or_else(|| link.clone(), |dir| dir.join(&link));
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidInput,
        format!(
            "too many levels of symbolic links resolving the output {} (more than {MAX_SYMLINK_HOPS})",
            output.display()
        ),
    ))
}

/// Whether `output`, with its symlinks followed, is the existing regular file
/// at `sidecar`, compared by canonical path. Catches the aliases the
/// path-by-path [`symlink_chain_reaches`] cannot, such as `out.bam ->
/// OUT.BAM.BAI` on a case-insensitive volume (`realpath` returns the stored
/// case). Removing `sidecar` there would delete the earlier BAM itself.
///
/// A hard link is deliberately not matched: it shares the output's
/// `(dev, ino)` but not its canonical path, and unlinking the sidecar's name
/// leaves the output intact.
fn output_resolves_to_sidecar(output: &Path, sidecar: &Path) -> bool {
    let Ok(at_sidecar) = std::fs::symlink_metadata(sidecar) else { return false };
    if at_sidecar.file_type().is_symlink() {
        // Removing a symlink only unlinks its name.
        return false;
    }
    matches!(
        (std::fs::canonicalize(output), std::fs::canonicalize(sidecar)),
        (Ok(a), Ok(b)) if a == b
    )
}

/// The authoritative check after `file` was created at `output`: a file at
/// `sidecar` that is `file` itself (an alias the path check could not see,
/// such as a case-insensitive name, or a link changed after it) is removed and
/// the open refused, as the index would later be renamed over the BAM.
fn refuse_if_created_at_sidecar(
    file: &std::fs::File,
    output: &Path,
    sidecar: &Path,
) -> io::Result<()> {
    let Ok(at_sidecar) = std::fs::symlink_metadata(sidecar) else { return Ok(()) };
    #[cfg(unix)]
    let same = {
        use std::os::unix::fs::MetadataExt;
        let created = file.metadata().map_err(|e| {
            io::Error::new(
                e.kind(),
                format!("Failed to read the metadata of output BAM: {}: {e}", output.display()),
            )
        })?;
        created.dev() == at_sidecar.dev() && created.ino() == at_sidecar.ino()
    };
    #[cfg(not(unix))]
    let same = {
        let _ = (file, at_sidecar);
        matches!(
            (std::fs::canonicalize(output), std::fs::canonicalize(sidecar)),
            (Ok(a), Ok(b)) if a == b
        )
    };
    if same {
        let _ = std::fs::remove_file(sidecar);
        return Err(same_file_error(output, sidecar));
    }
    Ok(())
}

/// The refusal for an output that would be written into its own index.
fn same_file_error(output: &Path, sidecar: &Path) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        format!(
            "the index {} and output {} are the same file; choose a different path",
            sidecar.display(),
            output.display()
        ),
    )
}

/// `p` with its directory canonicalized and its final component kept as is,
/// so a final symlink is not followed (and `p` itself need not exist).
fn resolve_parent(p: &Path) -> PathBuf {
    match (p.parent(), p.file_name()) {
        (Some(dir), Some(name)) => {
            let dir = if dir.as_os_str().is_empty() { Path::new(".") } else { dir };
            dir.canonicalize().map_or_else(|_| p.to_path_buf(), |dir| dir.join(name))
        }
        _ => p.to_path_buf(),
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

    /// A header with one `@SQ` (`chr1`, `chr2`, ...) per length in `lengths`.
    fn header_with_reference_lengths(lengths: &[usize]) -> Header {
        use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
        use std::num::NonZeroUsize;

        let mut header = Header::default();
        for (i, &length) in lengths.iter().enumerate() {
            header.reference_sequences_mut().insert(
                format!("chr{}", i + 1).into(),
                Map::<ReferenceSequence>::new(NonZeroUsize::new(length).unwrap()),
            );
        }
        header
    }

    /// An indexed sink refuses a header with a reference a BAI cannot address
    /// (longer than 2^29 bp), with the shared message, before it removes an
    /// earlier run's sidecar or creates the BAM; 2^29 bp itself is accepted.
    #[rstest::rstest]
    #[case::bai_limit(&[1000, 1 << 29], false)]
    #[case::requires_csi(&[1000, (1 << 29) + 1], true)]
    fn new_with_bai_index_refuses_references_past_bai_limit(
        #[case] lengths: &[usize],
        #[case] expect_error: bool,
    ) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("out.bam");
        let sidecar = fgumi_bam_io::bai_sidecar_path(&path);
        std::fs::write(&path, b"previous bam").unwrap();
        std::fs::write(&sidecar, b"previous index").unwrap();
        let header = header_with_reference_lengths(lengths);

        match WriteBgzfFile::new_with_bai_index(&path, &header, 1, sidecar.clone(), lengths.len()) {
            Ok(_) => {
                assert!(!expect_error, "{lengths:?} must be refused");
                assert!(!sidecar.exists(), "an accepted sink removes the stale index");
            }
            Err(e) => {
                assert!(expect_error, "{lengths:?} must be accepted: {e}");
                assert_eq!(
                    e.to_string(),
                    format!(
                        "Cannot write a BAI for {}: a reference sequence is longer than 2^29 bp; \
                         it needs a CSI index, which fgumi does not write \
                         (write the output without an index, then run `samtools index -c`)",
                        path.display()
                    )
                );
                let inner =
                    e.get_ref().and_then(|e| e.downcast_ref::<fgumi_bam_io::BaiReferenceTooLong>());
                assert!(inner.is_some(), "the typed refusal must be recoverable: {e:?}");
                assert_eq!(std::fs::read(&path).unwrap(), b"previous bam", "BAM untouched");
                assert_eq!(std::fs::read(&sidecar).unwrap(), b"previous index", "index untouched");
            }
        }
    }

    fn probe_state(probe: &CloseProbe, bai: Option<BaiSink>) -> WriterState {
        WriterState {
            out: BufWriter::new(Box::new(probe.clone())),
            pending_header: None,
            coffset: 0,
            bai,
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
        let bai = BaiSink { bai: BaiBuilder::new(), next_block_no: 0, num_refs: 0, sidecar_path };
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
                batch_serial: 1,
                bytes: vec![0xAB; 16].into(),
                uncompressed_size: 0,
                index: None,
            },
            BgzfBlock {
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
    /// `try_run_drained_finish_writes_exactly_one_eof`) built by `new_with_bai_index`
    /// and two payload blocks carrying manifests. Block B's record
    /// straddles a physical block boundary (`uoffset % B + len > B`) to
    /// exercise `compute_end_vpos`'s forward walk across noted blocks. The
    /// synthetic compressed bytes are not valid BGZF — validity of the BGZF
    /// stream is not under test here, only that the manifest offsets join
    /// correctly into a parseable `.bai`.
    #[test]
    #[allow(clippy::too_many_lines)] // inline test Step + exhaustive offset assertions
    fn inline_index_writes_valid_bai_with_straddling_record() {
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
        let sink =
            WriteBgzfFile::new_with_bai_index(&path, &empty_header(), 1, bai_path.clone(), 1)
                .unwrap();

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
        let sink =
            WriteBgzfFile::new_with_bai_index(&path, &empty_header(), 1, bai_path.clone(), 3)
                .unwrap();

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
            let wrote = WriteBgzfFile::try_write_pending_header(state).unwrap();
            assert!(!wrote, "unresolved handle should yield without writing");
            assert!(state.pending_header.is_some(), "still pending after no-op probe");
        }
        let bytes_mid = std::fs::read(&path).unwrap();
        assert_eq!(bytes_mid.len(), 0, "still nothing on disk after no-op probe");

        handle.set(empty_header()).expect("first set");
        {
            let mut guard = step.state.lock();
            let state = guard.as_mut().expect("state present");
            let wrote = WriteBgzfFile::try_write_pending_header(state).unwrap();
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
        let transform: ResolvedHeaderTransform = Box::new(move |resolved: Header| {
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
            assert!(!WriteBgzfFile::try_write_pending_header(state).unwrap());
        }
        assert!(seen.lock().unwrap().is_none(), "transform must not run before resolution");

        // Resolve with a distinctive header standing in for the aligner's
        // runtime-resolved header.
        let resolved = Header::builder().add_comment("ALIGNER-PROVENANCE").build();
        handle.set(resolved.clone()).expect("set");
        {
            let mut guard = step.state.lock();
            let state = guard.as_mut().expect("state present");
            assert!(WriteBgzfFile::try_write_pending_header(state).unwrap(), "resolved -> written");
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
        let err = WriteBgzfFile::try_write_pending_header(state).expect_err("poison");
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

    /// Open an indexed sink on `out` (one reference) writing `bai`.
    fn open_indexed(out: &Path, bai: &Path) -> io::Result<WriteBgzfFile> {
        WriteBgzfFile::new_with_bai_index(out, &empty_header(), 1, bai.to_path_buf(), 1)
    }

    /// What sits at the sidecar path before an indexed sink is opened.
    #[derive(Debug, Clone, Copy)]
    enum Sidecar {
        Absent,
        File,
        DanglingSymlink,
        SymlinkToOtherFile,
    }

    /// Opening an indexed sink removes any sidecar left by an earlier run
    /// (a symlink is removed, not followed), so a run that then fails or is
    /// interrupted leaves no `.bai` beside its truncated BAM. Catches: the old
    /// `.bai` surviving until the drained finish renamed the new one over it.
    #[cfg(unix)]
    #[rstest::rstest]
    #[case::absent(Sidecar::Absent)]
    #[case::stale_file(Sidecar::File)]
    #[case::dangling_symlink(Sidecar::DanglingSymlink)]
    #[case::symlink_to_other_file(Sidecar::SymlinkToOtherFile)]
    fn opening_an_indexed_sink_removes_a_stale_sidecar(#[case] sidecar: Sidecar) {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("out.bam");
        let bai = fgumi_bam_io::bai_sidecar_path(&out);
        let other = dir.path().join("other");
        std::fs::write(&out, b"previous bam").unwrap();
        match sidecar {
            Sidecar::Absent => {}
            Sidecar::File => std::fs::write(&bai, b"previous bai").unwrap(),
            Sidecar::DanglingSymlink => std::os::unix::fs::symlink("missing", &bai).unwrap(),
            Sidecar::SymlinkToOtherFile => {
                std::fs::write(&other, b"other").unwrap();
                std::os::unix::fs::symlink("other", &bai).unwrap();
            }
        }

        let sink = open_indexed(&out, &bai).expect("indexed sink opens");
        assert!(bai.symlink_metadata().is_err(), "the stale sidecar survived opening");
        drop(sink); // the run is interrupted before its drained finish
        assert!(bai.symlink_metadata().is_err(), "an interrupted run left a .bai");
        if matches!(sidecar, Sidecar::SymlinkToOtherFile) {
            assert_eq!(std::fs::read(&other).unwrap(), b"other", "the link's target was touched");
        }
    }

    /// A sidecar that cannot be removed fails the open, naming the sidecar,
    /// before the BAM is truncated.
    #[rstest::rstest]
    #[case::empty_directory(false)]
    #[case::non_empty_directory(true)]
    fn an_unremovable_sidecar_fails_the_open_naming_it(#[case] non_empty: bool) {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("out.bam");
        let bai = fgumi_bam_io::bai_sidecar_path(&out);
        std::fs::write(&out, b"previous bam").unwrap();
        std::fs::create_dir(&bai).unwrap();
        if non_empty {
            std::fs::write(bai.join("file"), b"x").unwrap();
        }

        let err = open_indexed(&out, &bai).err().expect("an unremovable sidecar must fail");
        assert!(err.to_string().contains(&bai.display().to_string()), "{err}");
        assert!(bai.is_dir(), "the sidecar directory was removed");
        assert_eq!(std::fs::read(&out).unwrap(), b"previous bam", "the BAM was truncated");
    }

    /// How the output aliases its sidecar (or cannot be resolved).
    #[derive(Debug, Clone, Copy)]
    enum Alias {
        /// `out.bam -> out.bam.bai`, an existing file.
        Direct,
        /// `out.bam -> out.bam.bai`, which does not exist.
        DirectDangling,
        /// `out.bam -> out.bam.bai -> real.bam`.
        MiddleOfChain,
        /// `out.bam <-> out.bam.bai`.
        Loop,
        /// `out.bam -> a -> out.bam`, never reaching the sidecar.
        LoopWithoutSidecar,
        /// A dangling `out.bam -> OUT.BAM.BAI` on a case-insensitive volume.
        CaseInsensitiveDangling,
        /// `out.bam -> OUT.BAM.BAI`, an existing file, on a case-insensitive
        /// volume.
        CaseInsensitiveExisting,
    }

    /// Whether `dir`'s filesystem matches names case-insensitively.
    fn is_case_insensitive(dir: &Path) -> bool {
        std::fs::write(dir.join("probe"), b"").unwrap();
        let insensitive = dir.join("PROBE").exists();
        std::fs::remove_file(dir.join("probe")).unwrap();
        insensitive
    }

    /// Every entry of `dir`: its name, link target and regular-file bytes.
    fn dir_state(dir: &Path) -> Vec<(std::ffi::OsString, Option<PathBuf>, Option<Vec<u8>>)> {
        let mut entries: Vec<_> = std::fs::read_dir(dir)
            .unwrap()
            .map(|e| {
                let path = e.unwrap().path();
                let link = std::fs::read_link(&path).ok();
                let bytes = link.is_none().then(|| std::fs::read(&path).ok()).flatten();
                (path.file_name().unwrap().to_os_string(), link, bytes)
            })
            .collect();
        entries.sort();
        entries
    }

    /// An output that would be written into its sidecar, at any hop of its
    /// symlink chain or through an alias only the filesystem knows (dangling
    /// or naming an existing file), is refused, and so is a chain that loops;
    /// nothing is created, removed or changed in any case. The two
    /// case-insensitive cases skip on a case-sensitive filesystem. Catches: a
    /// dangling, mid-chain or looping link (or a case-insensitive name)
    /// writing the BAM into the sidecar, the index then renamed over it, or an
    /// existing aliased BAM deleted as a stale sidecar.
    #[cfg(unix)]
    #[rstest::rstest]
    #[case::output_symlinks_to_sidecar(Alias::Direct, io::ErrorKind::InvalidInput, "same file")]
    #[case::output_dangling_symlink_to_sidecar(
        Alias::DirectDangling,
        io::ErrorKind::InvalidInput,
        "same file"
    )]
    #[case::sidecar_in_the_middle_of_the_chain(
        Alias::MiddleOfChain,
        io::ErrorKind::InvalidInput,
        "same file"
    )]
    #[case::output_and_sidecar_loop(Alias::Loop, io::ErrorKind::InvalidInput, "same file")]
    #[case::loop_without_the_sidecar(
        Alias::LoopWithoutSidecar,
        io::ErrorKind::InvalidInput,
        "symbolic links"
    )]
    #[case::case_insensitive_dangling_alias(
        Alias::CaseInsensitiveDangling,
        io::ErrorKind::InvalidInput,
        "same file"
    )]
    #[case::case_insensitive_existing_alias(
        Alias::CaseInsensitiveExisting,
        io::ErrorKind::InvalidInput,
        "same file"
    )]
    fn a_sidecar_that_is_the_output_is_refused(
        #[case] alias: Alias,
        #[case] kind: io::ErrorKind,
        #[case] message: &str,
    ) {
        use std::os::unix::fs::symlink;
        let dir = tempfile::tempdir().unwrap();
        let d = dir.path();
        let out = d.join("out.bam");
        let bai = fgumi_bam_io::bai_sidecar_path(&out);
        match alias {
            Alias::Direct => {
                std::fs::write(&bai, b"previous").unwrap();
                symlink("out.bam.bai", &out).unwrap();
            }
            Alias::DirectDangling => symlink("out.bam.bai", &out).unwrap(),
            Alias::MiddleOfChain => {
                std::fs::write(d.join("real.bam"), b"previous").unwrap();
                symlink("out.bam.bai", &out).unwrap();
                symlink("real.bam", &bai).unwrap();
            }
            Alias::Loop => {
                symlink("out.bam.bai", &out).unwrap();
                symlink("out.bam", &bai).unwrap();
            }
            Alias::LoopWithoutSidecar => {
                symlink("a", &out).unwrap();
                symlink("out.bam", d.join("a")).unwrap();
            }
            Alias::CaseInsensitiveDangling | Alias::CaseInsensitiveExisting => {
                if !is_case_insensitive(d) {
                    eprintln!("skipping: {} is case-sensitive", d.display());
                    return;
                }
                if matches!(alias, Alias::CaseInsensitiveExisting) {
                    std::fs::write(d.join("OUT.BAM.BAI"), b"previous").unwrap();
                }
                symlink("OUT.BAM.BAI", &out).unwrap();
            }
        }
        let before = dir_state(d);

        let err = open_indexed(&out, &bai).err().expect("an output aliasing its sidecar");
        assert_eq!(err.kind(), kind, "{err}");
        assert!(err.to_string().contains(message), "{err}");
        assert_eq!(dir_state(d), before, "the refused open changed the directory");
    }

    /// A sidecar that only links to the output (a hard link, or a symlink to
    /// it) is a distinct name: unlinking it leaves the output alone, so it is
    /// removed and the sink opens.
    #[cfg(unix)]
    #[rstest::rstest]
    #[case::hard_link(true)]
    #[case::sidecar_symlinks_to_output(false)]
    fn a_sidecar_linking_to_the_output_is_removed(#[case] hard_link: bool) {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("out.bam");
        let bai = fgumi_bam_io::bai_sidecar_path(&out);
        std::fs::write(&out, b"previous bam").unwrap();
        if hard_link {
            std::fs::hard_link(&out, &bai).unwrap();
        } else {
            std::os::unix::fs::symlink(out.file_name().unwrap(), &bai).unwrap();
        }

        let sink = open_indexed(&out, &bai).expect("a distinct sidecar name is removed");
        assert!(bai.symlink_metadata().is_err(), "the sidecar name survived");
        drop(sink);
        assert!(out.is_file(), "the output is gone");
    }

    /// An output that cannot be created after the stale sidecar is removed
    /// fails the open, leaving the earlier BAM as it was and without its
    /// index (never beside an index that may not describe it).
    #[cfg(unix)]
    #[test]
    fn an_unwritable_output_fails_after_removing_the_sidecar() {
        use std::os::unix::fs::PermissionsExt;
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("out.bam");
        let bai = fgumi_bam_io::bai_sidecar_path(&out);
        std::fs::write(&out, b"previous bam").unwrap();
        std::fs::write(&bai, b"previous bai").unwrap();
        std::fs::set_permissions(&out, std::fs::Permissions::from_mode(0o444)).unwrap();
        if std::fs::OpenOptions::new().write(true).open(&out).is_ok() {
            eprintln!("skipping: a read-only file is writable here (running as root)");
            return;
        }

        assert!(open_indexed(&out, &bai).is_err(), "a read-only output must fail the open");
        assert_eq!(std::fs::read(&out).unwrap(), b"previous bam", "the BAM changed");
        assert!(bai.symlink_metadata().is_err(), "the stale sidecar survived");
    }

    /// An index for stdout is refused before any sidecar is removed.
    #[rstest::rstest]
    #[case::dash("-")]
    #[case::dev_stdout("/dev/stdout")]
    fn an_index_for_stdout_is_refused(#[case] stdout: &str) {
        let dir = tempfile::tempdir().unwrap();
        let bai = dir.path().join("out.bam.bai");
        std::fs::write(&bai, b"previous bai").unwrap();
        let err = open_indexed(Path::new(stdout), &bai).err().expect("an index for stdout");
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert!(err.to_string().contains("stdout"), "{err}");
        assert_eq!(std::fs::read(&bai).unwrap(), b"previous bai", "the sidecar was removed");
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

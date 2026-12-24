//! Moving the state the half-mapped join holds to disk once it passes a byte budget, so that the
//! memory the join is given changes where that state lives and never what the join decides.
//!
//! Every spill file is an anonymous temporary file ([`tempfile::tempfile_in`]): it is unlinked
//! when it is created, so it is gone once its handle drops, however the process ends. A part
//! rolls over to a new file as it writes ([`ROLL_BYTES`]), and a file is deleted, or emptied if
//! it is the newest, once nothing in it is still needed, so the files hold about what is still
//! on disk. The files are spread across the sort's temporary directories (`runall`'s
//! `--sort::tmp-dir` when it has a sort stage, else `FGUMI_TMP_DIRS`) as the sort spreads its
//! own, in a directory of the join's under each, else under the system's temporary directory.
//!
//! The files are written by a thread of the join's own ([`FileWriter`]), so that the step that
//! spills neither waits on the disk nor, for a parked value, encodes it: it hands the bytes, or
//! a batch of values with their encoded lengths, over and goes on; a read of bytes not yet
//! written waits for them. The memory handed over and not yet written is bounded
//! ([`WRITES_IN_FLIGHT`]), and should the thread stop, every write it had not made fails.
//! Dropped files are closed on a second thread, since closing a large file frees its blocks.
//!
//! Three shapes share the files' framing:
//!
//! - [`RecordSpill`] parks one value at a time: in memory while its budget allows, else appended
//!   to a file and read back by offset ([`Parked`]).
//! - [`SpillQueue`] is a first-in first-out queue whose middle goes to a file once its budget is
//!   passed, and is read back in order.
//! - [`SortedSpill`] is an ordered map whose entries are written out as sorted runs once its
//!   budget is passed (and its run floor, [`MIN_RUN_BYTES`]). It is read back in key order from
//!   the front, merging the runs, or looked up by key range through each run's sparse index.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, VecDeque};
use std::fs::File;
use std::io;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, OnceLock};

use fgumi_bam_io::GroupKey;
use fgumi_raw_bam::RawRecord;
use fgumi_umi::MoleculeId;

use super::HalfMapped;
use crate::template::Template;
use crate::termination;

// ---------------------------------------------------------------------------------------------
// Where spill files go, and what was spilled
// ---------------------------------------------------------------------------------------------

/// The directories one join's spill files are created in, shared by all its spilling parts, with
/// counts of what they spilled.
#[derive(Clone)]
pub(crate) struct SpillDir {
    inner: Arc<DirInner>,
}

struct DirInner {
    /// The temporary directories, as the sort resolves them; none for the system's own.
    bases: Vec<PathBuf>,
    /// The thread that writes the files' bytes, started with the first spill file; declared
    /// before the directories, so it has ended before they are removed.
    writer: OnceLock<io::Result<FileWriter>>,
    /// Made with the first spill file, as the sort makes its own: a directory of the join's
    /// under each base, removed when the last handle drops, and the allocator that spreads the
    /// files across them.
    dirs: parking_lot::Mutex<Option<(Vec<tempfile::TempDir>, fgumi_sort::TmpDirAllocator)>>,
    stats: SpillStats,
    /// Opened before the first spill file is created; it drops with the last handle, after
    /// every file (each part holding a file also holds a handle declared after it).
    scope: OnceLock<termination::Scope>,
}

/// What a join spilled, summed over its parts.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SpillCounts {
    /// Values written by [`RecordSpill`] (templates, or the templates of a group).
    pub(crate) records: u64,
    /// Entries moved to the disk part of a [`SpillQueue`] (position groups); those in its last
    /// block may be read back before the block is full and written.
    pub(crate) queued: u64,
    /// Bytes a [`SpillQueue`] wrote to its files (the rest of its disk part was read back before
    /// it was written).
    pub(crate) queue_file_bytes: u64,
    /// Entries a [`SpillQueue`] kept in memory behind its disk part.
    pub(crate) queued_behind: u64,
    /// Entries a [`SpillQueue`] read back from its files while others waited in memory behind
    /// its disk part.
    pub(crate) read_behind: u64,
    /// Sorted runs written by [`SortedSpill`] (held templates' keys and leftovers waiting for the
    /// tail; merges included).
    pub(crate) runs: u64,
    /// Bytes written, over every file.
    pub(crate) bytes: u64,
    /// The most bytes the files held at once.
    pub(crate) peak_bytes: u64,
    /// Groups of pairs across contigs set aside whose records were written to disk (each counted
    /// once, also in `records`).
    pub(crate) set_aside: u64,
    /// Far ends of pairs across contigs whose records were written to disk, which `fgumi dedup`
    /// keeps until the stream reaches them.
    pub(crate) far_ends: u64,
}

impl SpillCounts {
    /// Whether anything was spilled.
    pub(crate) fn any(&self) -> bool {
        *self != Self::default()
    }

    /// Logs what was spilled by `fgumi group`'s join, if anything.
    pub(crate) fn log(&self) {
        self.log_with(&format!(
            "{} groups of pairs across contigs set aside on disk",
            self.set_aside
        ));
    }

    /// Logs what was spilled by `fgumi dedup`'s join, if anything.
    pub(crate) fn log_far_ends(&self) {
        self.log_with(&format!("{} far ends of pairs across contigs kept on disk", self.far_ends));
    }

    fn log_with(&self, last: &str) {
        if self.any() {
            log::info!(
                "Half-mapped join spilled to disk: {} parked templates or groups of them, {} \
                 position groups ({} bytes of them written to a file, {} queued in memory \
                 behind them, {} read back from a file while others waited behind them), {} \
                 sorted runs, {} bytes, at most {} bytes on disk at once, {}",
                self.records,
                self.queued,
                self.queue_file_bytes,
                self.queued_behind,
                self.read_behind,
                self.runs,
                self.bytes,
                self.peak_bytes,
                last,
            );
        }
    }
}

#[derive(Default)]
struct SpillStats {
    records: AtomicU64,
    queued: AtomicU64,
    queue_file_bytes: AtomicU64,
    queued_behind: AtomicU64,
    read_behind: AtomicU64,
    runs: AtomicU64,
    bytes: AtomicU64,
    /// The bytes the files hold now, and the most they held.
    live_bytes: AtomicU64,
    peak_bytes: AtomicU64,
    set_aside: AtomicU64,
    far_ends: AtomicU64,
}

impl SpillStats {
    fn grow(&self, bytes: u64) {
        self.bytes.fetch_add(bytes, Ordering::Relaxed);
        let live = self.live_bytes.fetch_add(bytes, Ordering::Relaxed) + bytes;
        self.peak_bytes.fetch_max(live, Ordering::Relaxed);
    }

    fn shrink(&self, bytes: u64) {
        self.live_bytes.fetch_sub(bytes, Ordering::Relaxed);
    }
}

impl SpillDir {
    /// Spill files spread across `bases` as the sort spreads its own (round robin, skipping a
    /// directory short of space), or under the system's temporary directory with none. `bases`
    /// are the sort's temporary directories as [`resolve_tmp_dirs`] gives them.
    ///
    /// [`resolve_tmp_dirs`]: crate::commands::sort::resolve_tmp_dirs
    pub(crate) fn new(bases: Vec<PathBuf>) -> Self {
        Self {
            inner: Arc::new(DirInner {
                bases,
                writer: OnceLock::new(),
                dirs: parking_lot::Mutex::new(None),
                stats: SpillStats::default(),
                scope: OnceLock::new(),
            }),
        }
    }

    /// What has been spilled so far.
    pub(crate) fn counts(&self) -> SpillCounts {
        let stats = &self.inner.stats;
        SpillCounts {
            records: stats.records.load(Ordering::Relaxed),
            queued: stats.queued.load(Ordering::Relaxed),
            queue_file_bytes: stats.queue_file_bytes.load(Ordering::Relaxed),
            queued_behind: stats.queued_behind.load(Ordering::Relaxed),
            read_behind: stats.read_behind.load(Ordering::Relaxed),
            runs: stats.runs.load(Ordering::Relaxed),
            bytes: stats.bytes.load(Ordering::Relaxed),
            peak_bytes: stats.peak_bytes.load(Ordering::Relaxed),
            set_aside: stats.set_aside.load(Ordering::Relaxed),
            far_ends: stats.far_ends.load(Ordering::Relaxed),
        }
    }

    /// Counts a group of pairs across contigs set aside whose records were written to disk.
    pub(crate) fn count_set_aside(&self) {
        self.stats().set_aside.fetch_add(1, Ordering::Relaxed);
    }

    /// Counts a far end of a pair across contigs whose records were written to disk.
    pub(crate) fn count_far_end(&self) {
        self.stats().far_ends.fetch_add(1, Ordering::Relaxed);
    }

    /// Creates a new spill file, opening the cancellation scope first.
    fn create(&self) -> io::Result<SpillFile> {
        self.create_in(&self.file_dir()?)
    }

    /// Keeps a run and its index on the same disk, consuming one round-robin allocation. Two
    /// allocations per run would put all data runs on one disk when there are two directories.
    fn create_pair(&self) -> io::Result<(SpillFile, SpillFile)> {
        let dir = self.file_dir()?;
        Ok((self.create_in(&dir)?, self.create_in(&dir)?))
    }

    /// Opens the cancellation scope before choosing or creating a directory for new files.
    fn file_dir(&self) -> io::Result<PathBuf> {
        self.inner.scope.get_or_init(termination::scope);
        termination::check().map_err(cancelled)?;
        self.next_dir()
    }

    /// Opens one file under a directory selected with the cancellation scope already open.
    fn create_in(&self, dir: &Path) -> io::Result<SpillFile> {
        log::debug!("Half-mapped join spill file in {}", dir.display());
        let writer = match self.inner.writer.get_or_init(FileWriter::start) {
            Ok(writer) => writer.clone(),
            Err(error) => return Err(io::Error::new(error.kind(), error.to_string())),
        };
        Ok(SpillFile::new(tempfile::tempfile_in(dir)?, writer, self.clone()))
    }

    /// The directory the next spill file goes to, making the join's directories first.
    fn next_dir(&self) -> io::Result<PathBuf> {
        let mut dirs = self.inner.dirs.lock();
        if dirs.is_none() {
            let made = fgumi_sort::create_sort_temp_dirs(&self.inner.bases).map_err(|e| {
                io::Error::other(format!("half-mapped join temporary directories: {e:#}"))
            })?;
            *dirs = Some(made);
        }
        let (_, allocator) = dirs.as_mut().expect("made above");
        allocator.next().map_err(|e| io::Error::other(format!("{e:#}")))
    }

    fn stats(&self) -> &SpillStats {
        &self.inner.stats
    }
}

/// A cancellation as an I/O error, kept as its source so [`is_cancellation`] finds it.
fn cancelled(cancelled: termination::Cancelled) -> io::Error {
    io::Error::new(io::ErrorKind::Interrupted, cancelled)
}

/// Whether `error` is a cancellation (a termination request seen before creating a spill file).
pub(crate) fn is_cancellation(error: &io::Error) -> bool {
    error.get_ref().is_some_and(<dyn std::error::Error + Send + Sync>::is::<termination::Cancelled>)
}

// ---------------------------------------------------------------------------------------------
// One file: appended to, read back by offset
// ---------------------------------------------------------------------------------------------

/// Where a value was written by a [`RecordSpill`]: the file (by its number) and the bytes in it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Extent {
    file: u64,
    offset: u64,
    len: u64,
}

impl Extent {
    /// No place: held only while a value moves to disk.
    const NONE: Extent = Extent { file: u64::MAX, offset: 0, len: 0 };
}

/// The bytes a [`SpillFile`] gathers before it hands them to the writer thread, and the most the
/// writer thread gathers before it writes them (a few in tests, so that reads cross what is
/// written and what is not).
const SPILL_FILE_BUFFER: usize = if cfg!(test) { 16 } else { 1 << 20 };

/// The values a [`SpillFile`] gathers to encode before it hands them to the writer thread in one
/// job: until their encoded bytes, or the memory they hold, reach this (a few in tests).
const ENCODE_BATCH: usize = if cfg!(test) { 48 } else { 256 << 10 };

/// The memory a value to encode is counted as on top of its own weight: its closure and its
/// entry in a job.
const ENCODE_OVERHEAD: usize = 64;

/// The most memory handed to the writer thread and not yet written: the buffers of bytes handed
/// over, by their capacity, and the values to encode, by their weight and [`ENCODE_OVERHEAD`].
/// Past it, handing more over waits until some are written.
const WRITES_IN_FLIGHT: usize = 4 * SPILL_FILE_BUFFER;

/// The buffers written that the writer thread keeps for reuse, each at most twice
/// [`SPILL_FILE_BUFFER`].
const SPARE_BUFFERS: usize = 2;

/// Retired file handles queued for the closer, shared by all stores of a join. One more may be
/// closing and a producer may be handing over its current file. Write jobs can also retain a
/// file reference; their positive memory charges are bounded by `WRITES_IN_FLIGHT`.
const CLOSE_FILES_IN_FLIGHT: usize = 32;

/// The state of one file's writes, shared with the writer thread.
struct FileShared {
    file: File,
    state: parking_lot::Mutex<WriteState>,
    written: parking_lot::Condvar,
}

#[derive(Default)]
struct WriteState {
    /// The bytes the writer thread has written, from the start of the file, in this generation.
    done: u64,
    /// The first error the writer thread met, kept as its kind and message.
    error: Option<(io::ErrorKind, String)>,
    /// Whether the file is no longer needed: the writer thread skips its blocks.
    dropped: bool,
    /// How many times the file was emptied ([`SpillFile::clear`]): the writer thread skips the
    /// blocks handed over before, and does not count them written.
    generation: u64,
}

impl FileShared {
    fn fail(&self, error: (io::ErrorKind, String)) {
        self.state.lock().error.get_or_insert(error);
        self.written.notify_all();
    }
}

/// One readback failure. The writer's immutable first diagnostic stays in its existing
/// shared I/O owner; cloning its variable-length message waits until prefix staging is gone.
/// Other errors retain their original OS code, static payload and typed/source behavior.
pub(crate) struct RecordReadError(ReadFailure);

enum ReadFailure {
    Immediate(io::Error),
    Writer(Arc<FileShared>),
}

impl From<io::Error> for RecordReadError {
    fn from(error: io::Error) -> Self {
        Self(ReadFailure::Immediate(error))
    }
}

impl RecordReadError {
    pub(crate) fn into_io_error(self) -> io::Error {
        match self.0 {
            ReadFailure::Immediate(error) => error,
            ReadFailure::Writer(shared) => {
                let state = shared.state.lock();
                let (kind, message) =
                    state.error.as_ref().expect("the first writer error persists");
                io::Error::new(*kind, message.clone())
            }
        }
    }
}

/// Two simultaneous failures during error-only diagnosis, including enum/reference storage,
/// std's custom-error and String boxes, and the bounded static diagnostics (<=128 bytes).
/// Native file errors carry OS codes. Variable writer diagnostics are shared, not cloned here.
pub(crate) const RECORD_READ_ERROR_BYTES: usize =
    2 * (size_of::<RecordReadError>() + size_of::<[usize; 8]>() + 128);

/// The error of a write that the writer thread will never make, as it stopped.
fn writer_stopped() -> (io::ErrorKind, String) {
    (io::ErrorKind::Other, "the half-mapped join's spill writer stopped".to_owned())
}

/// Encodes a value, with its checksum, into the buffer given.
type Encode = Box<dyn FnOnce(&mut Vec<u8>) + Send>;

/// What the writer thread writes at an offset of a file: bytes, or values it encodes there one
/// after another, each of a length known in advance.
enum WriteBody {
    Bytes(Vec<u8>),
    Encode(Vec<(usize, Encode)>),
}

struct WriteJob {
    file: Arc<FileShared>,
    /// The file's generation when the job was handed over.
    generation: u64,
    offset: u64,
    /// The memory it holds, as [`WRITES_IN_FLIGHT`] counts it.
    held: usize,
    body: WriteBody,
}

/// The memory handed to the writer thread and not yet written, and whether the thread stopped.
#[derive(Default)]
struct InFlight {
    held: usize,
    stopped: bool,
}

type Flight = (parking_lot::Mutex<InFlight>, parking_lot::Condvar);

/// The thread that writes the spill files, so that the step that spills does not encode, copy or
/// write what it spills, nor wait on the disk: it is handed blocks of bytes and batches of values
/// to encode, in order, gathers those that follow each other in a file into one write, and gives
/// the buffers written back for reuse. It ends once every handle is dropped.
#[derive(Clone)]
struct FileWriter {
    inner: Arc<FileWriterInner>,
}

struct FileWriterInner {
    jobs: Option<crossbeam_channel::Sender<WriteJob>>,
    /// Files no longer needed, closed on a thread of their own once their last reference drops:
    /// closing a large file frees its blocks, which takes a while.
    closing: Option<crossbeam_channel::Sender<Arc<FileShared>>>,
    closer: Option<std::thread::JoinHandle<()>>,
    spare: crossbeam_channel::Receiver<Vec<u8>>,
    flight: Arc<Flight>,
    thread: Option<std::thread::JoinHandle<()>>,
}

/// The writer thread's gathered bytes: those of `file` (in `generation`) from `at`.
struct Gathered {
    file: Option<Arc<FileShared>>,
    generation: u64,
    at: u64,
    bytes: Vec<u8>,
    /// The memory handed over that they account for.
    counted: usize,
}

impl Gathered {
    /// Writes the bytes gathered, marks them written (and no longer in flight), and shrinks the
    /// buffer back if a large value grew it.
    fn write(&mut self, flight: &Flight) {
        if let Some(file) = self.file.take()
            && !self.bytes.is_empty()
        {
            let end = self.at + self.bytes.len() as u64;
            let result = file.file.write_all_at(&self.bytes, self.at);
            let mut state = file.state.lock();
            // Bytes of an earlier generation were emptied away while they were written.
            if state.generation == self.generation {
                match result {
                    Ok(()) => state.done = state.done.max(end),
                    Err(error) => {
                        state.error.get_or_insert((error.kind(), error.to_string()));
                    }
                }
            }
            drop(state);
            file.written.notify_all();
        }
        self.bytes.clear();
        self.bytes.shrink_to(2 * SPILL_FILE_BUFFER);
        let (count, freed) = flight;
        count.lock().held -= std::mem::take(&mut self.counted);
        freed.notify_all();
    }

    /// Makes room for `job`, writing what was gathered first unless it follows it in the file;
    /// returns whether to gather it (not for a file dropped or emptied since).
    fn begin(&mut self, job: &WriteJob, flight: &Flight) -> bool {
        let follows = self.file.as_ref().is_some_and(|gathered| Arc::ptr_eq(gathered, &job.file))
            && self.generation == job.generation
            && self.at + self.bytes.len() as u64 == job.offset;
        if !follows || self.bytes.len() >= SPILL_FILE_BUFFER {
            self.write(flight);
        }
        self.counted += job.held;
        {
            let state = job.file.state.lock();
            if state.dropped || state.generation != job.generation {
                return false;
            }
        }
        if self.file.is_none() {
            self.file = Some(Arc::clone(&job.file));
            self.generation = job.generation;
            self.at = job.offset;
        }
        true
    }

    /// Takes in `job`.
    fn take(
        &mut self,
        job: WriteJob,
        flight: &Flight,
        recycle: &crossbeam_channel::Sender<Vec<u8>>,
    ) {
        let gather = self.begin(&job, flight);
        match job.body {
            WriteBody::Bytes(mut bytes) => {
                if gather {
                    self.bytes.extend_from_slice(&bytes);
                }
                bytes.clear();
                if bytes.capacity() <= 2 * SPILL_FILE_BUFFER {
                    let _ = recycle.try_send(bytes);
                }
            }
            // Values not gathered are dropped here, unencoded.
            WriteBody::Encode(values) if gather => {
                let start = self.bytes.len();
                for (len, encode) in values {
                    let at = self.bytes.len();
                    encode(&mut self.bytes);
                    if self.bytes.len() - at != len {
                        self.bytes.truncate(start);
                        job.file.fail((
                            io::ErrorKind::InvalidData,
                            "a half-mapped join value was not encoded at its length".to_owned(),
                        ));
                        break;
                    }
                }
            }
            WriteBody::Encode(_) => {}
        }
    }
}

/// The writer thread's loop and state. Should the thread panic, dropping it fails every file it
/// had gathered or been handed, and marks the writer stopped, so that nothing waits on it.
struct WriterThread {
    queue: crossbeam_channel::Receiver<WriteJob>,
    gathered: Gathered,
    flight: Arc<Flight>,
    recycle: crossbeam_channel::Sender<Vec<u8>>,
}

impl WriterThread {
    fn run(&mut self) {
        loop {
            // Gather while jobs are waiting; write once none is.
            let job = match self.queue.try_recv() {
                Ok(job) => job,
                Err(crossbeam_channel::TryRecvError::Empty) => {
                    self.gathered.write(&self.flight);
                    match self.queue.recv() {
                        Ok(job) => job,
                        Err(_) => break,
                    }
                }
                Err(crossbeam_channel::TryRecvError::Disconnected) => break,
            };
            self.gathered.take(job, &self.flight, &self.recycle);
        }
        self.gathered.write(&self.flight);
    }
}

impl Drop for WriterThread {
    fn drop(&mut self) {
        if !std::thread::panicking() {
            return;
        }
        // Under the lock that handing over takes, so that no job is handed over unseen.
        let (count, freed) = &*self.flight;
        let mut flight = count.lock();
        flight.stopped = true;
        if let Some(file) = self.gathered.file.take() {
            file.fail(writer_stopped());
        }
        while let Ok(job) = self.queue.try_recv() {
            job.file.fail(writer_stopped());
        }
        drop(flight);
        freed.notify_all();
    }
}

impl FileWriter {
    fn start() -> io::Result<Self> {
        let (jobs, queue) = crossbeam_channel::unbounded::<WriteJob>();
        let (recycle, spare) = crossbeam_channel::bounded::<Vec<u8>>(SPARE_BUFFERS);
        let flight: Arc<Flight> = Arc::default();
        let mut writer = WriterThread {
            queue,
            gathered: Gathered {
                file: None,
                generation: 0,
                at: 0,
                bytes: Vec::with_capacity(2 * SPILL_FILE_BUFFER),
                counted: 0,
            },
            flight: Arc::clone(&flight),
            recycle,
        };
        let thread = std::thread::Builder::new()
            .name("fgumi-hm-spill".to_owned())
            .spawn(move || writer.run())?;
        let (closing, to_close) =
            crossbeam_channel::bounded::<Arc<FileShared>>(CLOSE_FILES_IN_FLIGHT);
        let closer = std::thread::Builder::new()
            .name("fgumi-hm-close".to_owned())
            .spawn(move || to_close.into_iter().for_each(drop))?;
        Ok(Self {
            inner: Arc::new(FileWriterInner {
                jobs: Some(jobs),
                closing: Some(closing),
                closer: Some(closer),
                spare,
                flight,
                thread: Some(thread),
            }),
        })
    }

    /// Hands a file to the closer, waiting when its fixed queue is full. No file-state or
    /// in-flight lock is held here. A disconnected closer drops the reference on this thread.
    /// `FileShared` owns neither a writer nor a directory, so dropping it on either I/O thread
    /// cannot re-enter this queue or join that thread.
    fn release(&self, file: Arc<FileShared>) {
        if let Some(closing) = &self.inner.closing {
            let _ = closing.send(file);
        }
    }

    /// An empty buffer, one written before if there is one.
    fn buffer(&self) -> Vec<u8> {
        self.inner.spare.try_recv().unwrap_or_default()
    }

    /// Hands `job` to the thread, once the memory in flight leaves room for it.
    fn write(&self, job: WriteJob) -> io::Result<()> {
        let (count, freed) = &*self.inner.flight;
        let mut flight = count.lock();
        while !flight.stopped && flight.held > 0 && flight.held + job.held > WRITES_IN_FLIGHT {
            freed.wait(&mut flight);
        }
        if flight.stopped {
            let (kind, message) = writer_stopped();
            return Err(io::Error::new(kind, message));
        }
        flight.held += job.held;
        let jobs = self.inner.jobs.as_ref().expect("the writer's queue is open while it lives");
        jobs.send(job).map_err(|_| io::Error::other("the half-mapped join's spill writer stopped"))
    }
}

impl Drop for FileWriterInner {
    fn drop(&mut self) {
        // Closing the queues ends the threads once they have gone through what is left.
        self.jobs = None;
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
        self.closing = None;
        if let Some(closer) = self.closer.take() {
            let _ = closer.join();
        }
    }
}

/// An append-only file read back by offset. Its bytes, or the values to encode in it, are
/// gathered here and handed to the writer thread a batch at a time ([`SPILL_FILE_BUFFER`] bytes,
/// [`ENCODE_BATCH`] of values); a read waits for the bytes it needs to be written, handing over
/// the values it needs first, or takes the bytes not yet handed over from memory.
struct SpillFile {
    shared: Arc<FileShared>,
    writer: FileWriter,
    /// The bytes appended and not yet handed to the writer, which start at `handed`.
    staged: Vec<u8>,
    /// The values appended and not yet handed to the writer, which start at `handed`, with their
    /// encoded bytes, and their bytes and memory in all. At most one of these and `staged` is
    /// not empty.
    pending: Vec<(usize, Encode)>,
    pending_len: usize,
    pending_held: usize,
    /// How many times the file was emptied.
    generation: u64,
    handed: u64,
    /// The bytes appended so far.
    len: u64,
    #[cfg(test)]
    read_calls: u64,
    #[cfg(test)]
    peak_staged: usize,
    #[cfg(test)]
    read_once_error: Option<i32>,
    #[cfg(test)]
    clear_once_error: Option<i32>,
    /// Declared last: the scope ends after the file is closed.
    dir: SpillDir,
}

impl SpillFile {
    fn new(file: File, writer: FileWriter, dir: SpillDir) -> Self {
        let shared = Arc::new(FileShared {
            file,
            state: parking_lot::Mutex::new(WriteState::default()),
            written: parking_lot::Condvar::new(),
        });
        Self {
            shared,
            writer,
            staged: Vec::new(),
            pending: Vec::new(),
            pending_len: 0,
            pending_held: 0,
            generation: 0,
            handed: 0,
            len: 0,
            #[cfg(test)]
            read_calls: 0,
            #[cfg(test)]
            peak_staged: 0,
            #[cfg(test)]
            read_once_error: None,
            #[cfg(test)]
            clear_once_error: None,
            dir,
        }
    }

    fn append(&mut self, bytes: &[u8]) -> io::Result<()> {
        if !self.pending.is_empty()
            || (self.staged.len() + bytes.len() > SPILL_FILE_BUFFER && !self.staged.is_empty())
        {
            self.hand_over()?;
        }
        if self.staged.capacity() == 0 {
            self.staged = self.writer.buffer();
        }
        self.staged.extend_from_slice(bytes);
        #[cfg(test)]
        {
            self.peak_staged = self.peak_staged.max(self.staged.capacity());
        }
        if self.staged.len() >= SPILL_FILE_BUFFER {
            self.hand_over()?;
        }
        self.len += bytes.len() as u64;
        self.dir.stats().grow(bytes.len() as u64);
        Ok(())
    }

    /// Hands what was gathered (bytes, or values to encode) to the writer thread.
    fn hand_over(&mut self) -> io::Result<()> {
        self.hand_over_deferred().map_err(RecordReadError::into_io_error)
    }

    fn hand_over_deferred(&mut self) -> Result<(), RecordReadError> {
        self.check_deferred()?;
        let (len, held, body) = if !self.staged.is_empty() {
            let bytes = std::mem::take(&mut self.staged);
            (bytes.len(), bytes.capacity(), WriteBody::Bytes(bytes))
        } else if !self.pending.is_empty() {
            let values = std::mem::take(&mut self.pending);
            let len = std::mem::take(&mut self.pending_len);
            (len, std::mem::take(&mut self.pending_held), WriteBody::Encode(values))
        } else {
            return Ok(());
        };
        let offset = self.handed;
        self.handed += len as u64;
        let file = Arc::clone(&self.shared);
        self.writer
            .write(WriteJob { file, generation: self.generation, offset, held, body })
            .map_err(RecordReadError::from)
    }

    /// Appends a value of `len` bytes, holding `weight` bytes of memory until it is written,
    /// which the writer thread encodes with `encode` (so the caller neither encodes it nor waits
    /// for it to be written).
    fn append_encoded(&mut self, len: usize, weight: usize, encode: Encode) -> io::Result<()> {
        if !self.staged.is_empty() {
            self.hand_over()?;
        }
        self.pending.push((len, encode));
        self.pending_len += len;
        self.pending_held += weight + ENCODE_OVERHEAD;
        self.len += len as u64;
        self.dir.stats().grow(len as u64);
        if self.pending_len >= ENCODE_BATCH || self.pending_held >= ENCODE_BATCH {
            self.hand_over()?;
        }
        Ok(())
    }

    /// Hands over what was gathered and frees the buffer: nothing more is appended for now.
    fn seal(&mut self) -> io::Result<()> {
        self.hand_over()?;
        self.staged = Vec::new();
        self.pending = Vec::new();
        Ok(())
    }

    /// Fails if the writer thread failed to write this file.
    fn check_deferred(&self) -> Result<(), RecordReadError> {
        if self.shared.state.lock().error.is_some() {
            Err(RecordReadError(ReadFailure::Writer(Arc::clone(&self.shared))))
        } else {
            Ok(())
        }
    }

    /// Waits until the writer thread has written the first `end` bytes, all of which have been
    /// handed to it.
    fn wait_written_deferred(&self, end: u64) -> Result<(), RecordReadError> {
        let mut state = self.shared.state.lock();
        while state.done < end && state.error.is_none() {
            self.shared.written.wait(&mut state);
        }
        if state.error.is_some() {
            Err(RecordReadError(ReadFailure::Writer(Arc::clone(&self.shared))))
        } else {
            Ok(())
        }
    }

    /// Appends the `len` bytes at `offset` to `buf`; they must all have been appended.
    fn read(&mut self, offset: u64, len: usize, buf: &mut Vec<u8>) -> io::Result<()> {
        self.read_deferred(offset, len, buf).map_err(RecordReadError::into_io_error)
    }

    fn read_deferred(
        &mut self,
        offset: u64,
        len: usize,
        buf: &mut Vec<u8>,
    ) -> Result<(), RecordReadError> {
        #[cfg(test)]
        if let Some(errno) = self.read_once_error.take() {
            return Err(io::Error::from_raw_os_error(errno).into());
        }
        let end = offset.checked_add(len as u64).filter(|&end| end <= self.len);
        let end = end.ok_or_else(past_end)?;
        // Values not yet encoded are handed over, to be read once written.
        if end > self.handed && !self.pending.is_empty() {
            self.hand_over_deferred()?;
        }
        let start = buf.len();
        buf.resize(start + len, 0);
        // The part already handed to the writer is read from the file once it is written; the
        // rest is still gathered here.
        let from_file = end.min(self.handed).saturating_sub(offset);
        if from_file > 0 {
            self.wait_written_deferred(offset + from_file)?;
            let into = &mut buf[start..start + usize::try_from(from_file).expect("within len")];
            #[cfg(test)]
            {
                self.read_calls += 1;
            }
            self.shared.file.read_exact_at(into, offset).map_err(|error| {
                if error.kind() == io::ErrorKind::UnexpectedEof { cut_short() } else { error }
            })?;
        }
        if end > self.handed {
            let from = usize::try_from(offset.max(self.handed) - self.handed).expect("staged");
            let to = usize::try_from(end - self.handed).expect("staged");
            let at = start + usize::try_from(from_file).expect("within len");
            buf[at..].copy_from_slice(&self.staged[from..to]);
        }
        Ok(())
    }

    /// Empties the file. What was gathered or handed over and not yet written is dropped: the
    /// writer thread skips the blocks of an earlier generation, so this does not wait for them.
    fn clear(&mut self) -> io::Result<()> {
        self.clear_deferred().map_err(RecordReadError::into_io_error)
    }

    fn clear_deferred(&mut self) -> Result<(), RecordReadError> {
        self.check_deferred()?;
        #[cfg(test)]
        if let Some(errno) = self.clear_once_error.take() {
            return Err(io::Error::from_raw_os_error(errno).into());
        }
        self.staged.clear();
        self.pending.clear();
        self.pending_len = 0;
        self.pending_held = 0;
        self.generation += 1;
        {
            let mut state = self.shared.state.lock();
            state.generation = self.generation;
            state.done = 0;
        }
        self.shared.file.set_len(0)?;
        self.dir.stats().shrink(self.len);
        self.len = 0;
        self.handed = 0;
        Ok(())
    }

    /// Waits until every byte appended has been written (tests change the file's bytes).
    #[cfg(test)]
    fn sync(&mut self) -> io::Result<()> {
        self.hand_over()?;
        self.wait_written_deferred(self.handed).map_err(RecordReadError::into_io_error)
    }
}

impl Drop for SpillFile {
    fn drop(&mut self) {
        // The bytes not yet written are dropped: nothing reads the file again. The file is
        // closed on the closing thread.
        self.shared.state.lock().dropped = true;
        self.writer.release(Arc::clone(&self.shared));
        self.dir.stats().shrink(self.len);
    }
}

/// The smallest file a spilling part rolls over from: past it, and past the bytes of its other
/// files together, the next bytes go to a new file, so that a file whose bytes are no longer
/// needed is deleted without waiting for the newer ones. A file is never smaller than the files
/// before it together, so a part has few files open however much it spills.
const PRODUCTION_ROLL_BYTES: u64 = 64 << 20;
const ROLL_BYTES: u64 = if cfg!(test) { 256 } else { PRODUCTION_ROLL_BYTES };

/// Replaces `buf` with an empty one if it holds more than `keep` bytes of capacity, so a buffer
/// that once held a large value does not keep its size.
fn release(buf: &mut Vec<u8>, keep: usize) {
    if buf.capacity() > keep {
        *buf = Vec::new();
    }
}

// ---------------------------------------------------------------------------------------------
// Encoding
// ---------------------------------------------------------------------------------------------

/// A value written to a spill file and read back exactly.
pub(crate) trait Codec: Sized {
    /// Appends the value's bytes to `out`.
    fn encode(&self, out: &mut Vec<u8>);
    /// The number of bytes [`Codec::encode`] appends, counted without encoding.
    fn encoded_len(&self) -> usize;
    /// Reads a value from the front of `input`, advancing it.
    fn decode(input: &mut &[u8]) -> io::Result<Self>;
}

/// An inline ordered key with a fixed encoded width, so a disk index row is addressable.
/// Implementations must encode exactly `WIDTH` bytes and own no heap allocations.
pub(crate) trait FixedKey: Codec + Ord + Copy {
    const WIDTH: usize;
}

/// The bytes a value takes in memory, as a budget counts them.
pub(crate) trait Weighed {
    fn weight(&self) -> usize;
}

/// A parked value whose decoded owned bytes can be bounded without reading its payload.
/// The bound includes `Self` and every retained allocation, but not read buffers or caller-owned
/// output slots. Implementations must follow their codecs' allocation behavior, including Vec
/// growth. Saturation returns `usize::MAX`; admission must treat that sentinel as exceeding its
/// allowance and must not sum bounds with unchecked arithmetic.
///
/// Implementers must also make [`Weighed::weight`] a conservative bound on the full retained
/// ownership of a value parked in memory: include `size_of::<Self>()` and every allocation's
/// capacity, including spare slots and bytes. A budget-share weight that excludes allocations
/// counted elsewhere is not sufficient for this trait.
pub(crate) trait DecodedSize: Codec + Weighed {
    /// An upper bound for any successfully decoded value occupying at most `encoded` bytes.
    fn decoded_bound(encoded: usize) -> usize;
}

/// Minimum nonzero capacity std's `Vec` growth uses for a nonzero-sized element.
fn min_vec_capacity<T>() -> usize {
    match size_of::<T>() {
        1 => 8,
        2..=1024 => 4,
        _ => 1,
    }
}

/// Bounds the returned capacity of this module's Vec decoder: its initial reservation is at
/// most `len`, and each subsequent growth doubles capacity (or reaches the minimum capacity).
/// No allocation is needed to compute it. All bound arithmetic saturates rather than wrapping.
pub(crate) fn decoded_vec_bytes<T>(len: usize) -> usize {
    if len == 0 {
        return 0;
    }
    len.saturating_mul(2).max(min_vec_capacity::<T>()).saturating_mul(size_of::<T>())
}

/// Bounds the record allocations of up to `templates` templates sharing `encoded` encoded bytes.
/// Every record consumes an eight-byte length, so their total count is at most `encoded / 8`.
/// Across the record vectors, doubling costs at most twice that many slots plus one minimum
/// reservation per template. `RawRecord` decodes a byte slice with `to_vec`, retaining exactly its
/// length; their combined byte-buffer capacities are at most `encoded`. Template's other fields
/// are inline. This is deliberately conservative: bytes cannot all be both records and slots.
pub(crate) fn decoded_template_heap_bound(encoded: usize, templates: usize) -> usize {
    let slots = (encoded / size_of::<u64>())
        .saturating_mul(2)
        .saturating_add(templates.saturating_mul(min_vec_capacity::<RawRecord>()));
    encoded.saturating_add(slots.saturating_mul(size_of::<RawRecord>()))
}

/// Bytes that end inside a value, or that name something that does not exist.
fn truncated() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "a half-mapped join spill file is truncated")
}

/// A length or offset past the bytes that were written.
fn past_end() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "a half-mapped join spill file names bytes past its end",
    )
}

/// Bytes whose checksum does not match the one written with them.
fn damaged() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "a half-mapped join spill file is damaged")
}

/// The error for a value read back from a spill file that owns more than the bound computed from
/// its encoded size (`DecodedSize`), kept apart from [`damaged`] because a std whose container
/// growth outgrows that model would cause it too. Its message is static and under 128 bytes, as
/// `RECORD_READ_ERROR_BYTES` assumes.
fn over_bound() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "a value read back from a half-mapped join spill file owns more than its size allows",
    )
}

/// The bytes of the checksum written with each frame of a spill file (a parked value, a queue
/// piece or a run entry).
const CHECKSUM: usize = size_of::<u32>();

/// The checksum written with `bytes`.
fn checksum(bytes: &[u8]) -> u32 {
    crc32fast::hash(bytes)
}

/// Fails unless `bytes` have the checksum `expected`.
fn verify(bytes: &[u8], expected: u32) -> io::Result<()> {
    if checksum(bytes) == expected { Ok(()) } else { Err(damaged()) }
}

/// Decodes a `T` that must take all of `input`: bytes left after it are an error.
fn decode_whole<T: Codec>(mut input: &[u8]) -> io::Result<T> {
    let value = T::decode(&mut input)?;
    if input.is_empty() { Ok(value) } else { Err(truncated()) }
}

/// A file that holds fewer bytes than were written to it.
fn cut_short() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "a half-mapped join spill file is shorter than what was written to it",
    )
}

/// The most bytes a list read back reserves before its values are read: its length comes from
/// the file, so it is not trusted further than this.
const PREALLOCATE: usize = 1 << 16;

/// Takes `n` bytes off the front of `input`.
pub(crate) fn take_bytes<'a>(input: &mut &'a [u8], n: usize) -> io::Result<&'a [u8]> {
    if input.len() < n {
        return Err(truncated());
    }
    let (head, rest) = input.split_at(n);
    *input = rest;
    Ok(head)
}

macro_rules! int_codec {
    ($($t:ty),*) => {$(
        impl FixedKey for $t {
            const WIDTH: usize = size_of::<$t>();
        }
        impl Codec for $t {
            fn encode(&self, out: &mut Vec<u8>) {
                out.extend_from_slice(&self.to_le_bytes());
            }
            fn encoded_len(&self) -> usize {
                size_of::<$t>()
            }
            fn decode(input: &mut &[u8]) -> io::Result<Self> {
                let bytes = take_bytes(input, size_of::<$t>())?;
                Ok(<$t>::from_le_bytes(bytes.try_into().expect("the length taken")))
            }
        }
    )*};
}

int_codec!(u8, u16, u32, u64, i32);

/// The tag of a held template that has none: written as no bytes. It is a type of its own, with
/// no codec for `()`, so that no `Vec` or `Option` of a value that takes no bytes can be decoded
/// from untrusted bytes, where a corrupt length could not be bounded by the input that remains.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct NoTag;

impl Codec for NoTag {
    fn encode(&self, _out: &mut Vec<u8>) {}
    fn encoded_len(&self) -> usize {
        0
    }
    fn decode(_input: &mut &[u8]) -> io::Result<Self> {
        Ok(Self)
    }
}

impl Codec for bool {
    fn encode(&self, out: &mut Vec<u8>) {
        u8::from(*self).encode(out);
    }
    fn encoded_len(&self) -> usize {
        1
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        match u8::decode(input)? {
            0 => Ok(false),
            1 => Ok(true),
            _ => Err(truncated()),
        }
    }
}

impl Codec for usize {
    fn encode(&self, out: &mut Vec<u8>) {
        (*self as u64).encode(out);
    }
    fn encoded_len(&self) -> usize {
        size_of::<u64>()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        usize::try_from(u64::decode(input)?).map_err(|_| truncated())
    }
}

impl<T: Codec> Codec for Option<T> {
    fn encode(&self, out: &mut Vec<u8>) {
        match self {
            None => out.push(0),
            Some(value) => {
                out.push(1);
                value.encode(out);
            }
        }
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        Ok(if bool::decode(input)? { Some(T::decode(input)?) } else { None })
    }
    fn encoded_len(&self) -> usize {
        1 + self.as_ref().map_or(0, Codec::encoded_len)
    }
}

impl<T: Codec> Codec for Vec<T> {
    fn encode(&self, out: &mut Vec<u8>) {
        self.len().encode(out);
        for value in self {
            value.encode(out);
        }
    }
    fn encoded_len(&self) -> usize {
        self.len().encoded_len() + self.iter().map(Codec::encoded_len).sum::<usize>()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        let len = usize::decode(input)?;
        // Each value takes at least one byte, and a bad length reserves little in any case.
        let cap = len.min(input.len()).min(PREALLOCATE / size_of::<T>().max(1));
        let mut values = Vec::with_capacity(cap);
        for _ in 0..len {
            values.push(T::decode(input)?);
        }
        Ok(values)
    }
}

macro_rules! tuple_codec {
    ($($name:ident),+) => {
        impl<$($name: FixedKey),+> FixedKey for ($($name,)+) {
            const WIDTH: usize = 0 $(+ $name::WIDTH)+;
        }
        impl<$($name: Codec),+> Codec for ($($name,)+) {
            #[allow(non_snake_case)]
            fn encode(&self, out: &mut Vec<u8>) {
                let ($($name,)+) = self;
                $($name.encode(out);)+
            }
            fn decode(input: &mut &[u8]) -> io::Result<Self> {
                Ok(($($name::decode(input)?,)+))
            }
            #[allow(non_snake_case)]
            fn encoded_len(&self) -> usize {
                let ($($name,)+) = self;
                0 $(+ $name.encoded_len())+
            }
        }
    };
}

tuple_codec!(A, B);
tuple_codec!(A, B, C);
tuple_codec!(A, B, C, D);
tuple_codec!(A, B, C, D, E);
tuple_codec!(A, B, C, D, E, F);

impl Codec for Box<[u8]> {
    fn encode(&self, out: &mut Vec<u8>) {
        self.len().encode(out);
        out.extend_from_slice(self);
    }
    fn encoded_len(&self) -> usize {
        size_of::<u64>() + self.len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        let len = usize::decode(input)?;
        Ok(take_bytes(input, len)?.into())
    }
}

impl Codec for RawRecord {
    fn encode(&self, out: &mut Vec<u8>) {
        self.len().encode(out);
        out.extend_from_slice(self.as_ref());
    }
    fn encoded_len(&self) -> usize {
        size_of::<u64>() + self.len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        let len = usize::decode(input)?;
        Ok(RawRecord::from(take_bytes(input, len)?.to_vec()))
    }
}

impl Codec for MoleculeId {
    fn encode(&self, out: &mut Vec<u8>) {
        let (tag, id) = match *self {
            MoleculeId::None => (0u8, 0),
            MoleculeId::Single(id) => (1, id),
            MoleculeId::PairedA(id) => (2, id),
            MoleculeId::PairedB(id) => (3, id),
        };
        (tag, id).encode(out);
    }
    fn encoded_len(&self) -> usize {
        size_of::<u8>() + size_of::<u64>()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        let (tag, id) = <(u8, u64)>::decode(input)?;
        Ok(match tag {
            0 => MoleculeId::None,
            1 => MoleculeId::Single(id),
            2 => MoleculeId::PairedA(id),
            3 => MoleculeId::PairedB(id),
            _ => return Err(truncated()),
        })
    }
}

impl Codec for Template {
    fn encode(&self, out: &mut Vec<u8>) {
        let Template {
            records,
            r1,
            r2,
            r1_supplementals,
            r2_supplementals,
            r1_secondaries,
            r2_secondaries,
            mi,
            cached_umi_position,
        } = self;
        records.encode(out);
        for slot in [r1, r2, r1_supplementals, r2_supplementals, r1_secondaries, r2_secondaries] {
            slot.encode(out);
        }
        mi.encode(out);
        cached_umi_position.encode(out);
    }
    fn encoded_len(&self) -> usize {
        let slots =
            [self.r1, self.r2, self.r1_supplementals, self.r2_supplementals, self.r1_secondaries];
        self.records.encoded_len()
            + slots.iter().chain([&self.r2_secondaries]).map(Codec::encoded_len).sum::<usize>()
            + self.mi.encoded_len()
            + self.cached_umi_position.encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        let records: Vec<RawRecord> = Vec::decode(input)?;
        // Each slot is a range of `records`: one that is not names records that do not exist.
        let slot = |input: &mut &[u8]| -> io::Result<Option<(usize, usize)>> {
            let range: Option<(usize, usize)> = Option::decode(input)?;
            match range {
                Some((start, end)) if start > end || end > records.len() => Err(truncated()),
                range => Ok(range),
            }
        };
        let (r1, r2) = (slot(input)?, slot(input)?);
        let (r1_supplementals, r2_supplementals) = (slot(input)?, slot(input)?);
        let (r1_secondaries, r2_secondaries) = (slot(input)?, slot(input)?);
        Ok(Template {
            records,
            r1,
            r2,
            r1_supplementals,
            r2_supplementals,
            r1_secondaries,
            r2_secondaries,
            mi: MoleculeId::decode(input)?,
            cached_umi_position: Option::decode(input)?,
        })
    }
}

impl Weighed for Template {
    fn weight(&self) -> usize {
        self.heap_size().saturating_add(size_of::<Template>())
    }
}

impl DecodedSize for Template {
    fn decoded_bound(encoded: usize) -> usize {
        size_of::<Template>().saturating_add(decoded_template_heap_bound(encoded, 1))
    }
}

impl Codec for GroupKey {
    fn encode(&self, out: &mut Vec<u8>) {
        let GroupKey {
            ref_id1,
            pos1,
            strand1,
            ref_id2,
            pos2,
            strand2,
            library_idx,
            cell_hash,
            name_hash,
        } = *self;
        (ref_id1, pos1, strand1, ref_id2, pos2, strand2).encode(out);
        (library_idx, cell_hash, name_hash).encode(out);
    }
    fn encoded_len(&self) -> usize {
        let GroupKey {
            ref_id1,
            pos1,
            strand1,
            ref_id2,
            pos2,
            strand2,
            library_idx,
            cell_hash,
            name_hash,
        } = *self;
        (ref_id1, pos1, strand1, ref_id2, pos2, strand2).encoded_len()
            + (library_idx, cell_hash, name_hash).encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        let (ref_id1, pos1, strand1, ref_id2, pos2, strand2) = Codec::decode(input)?;
        let (library_idx, cell_hash, name_hash) = Codec::decode(input)?;
        Ok(GroupKey {
            ref_id1,
            pos1,
            strand1,
            ref_id2,
            pos2,
            strand2,
            library_idx,
            cell_hash,
            name_hash,
        })
    }
}

impl Codec for HalfMapped {
    fn encode(&self, out: &mut Vec<u8>) {
        let HalfMapped { lane, contig, pos, reverse, is_r2, umi } = self;
        (*lane, *contig, *pos, *reverse, *is_r2).encode(out);
        umi.encode(out);
    }
    fn encoded_len(&self) -> usize {
        let HalfMapped { lane, contig, pos, reverse, is_r2, umi } = self;
        (*lane, *contig, *pos, *reverse, *is_r2).encoded_len() + umi.encoded_len()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        let (lane, contig, pos, reverse, is_r2) =
            <((u16, u64), i32, i32, bool, bool)>::decode(input)?;
        Ok(HalfMapped { lane, contig, pos, reverse, is_r2, umi: Box::decode(input)? })
    }
}

// ---------------------------------------------------------------------------------------------
// Parking one value at a time
// ---------------------------------------------------------------------------------------------

/// A value held by a [`RecordSpill`]: boxed in memory with the bytes it was counted as, or on
/// disk. Either way it takes a few words where it is kept.
pub(crate) enum Parked<T> {
    Mem(Box<T>, usize),
    Disk(Extent),
}

impl<T> Parked<T> {
    /// Whether the value is on disk.
    pub(crate) fn is_on_disk(&self) -> bool {
        matches!(self, Parked::Disk(_))
    }
}

impl<T: DecodedSize> Parked<T> {
    /// Owned bytes after taking this value, available without I/O or decoding. Memory retains
    /// its original capacities and uses the implementer's full-owned weight saved when parked
    /// (see [`DecodedSize`]); disk uses a codec-specific expansion bound, never its encoded
    /// length or the source's weight alone. The disk handle contains no additional size hint.
    pub(crate) fn owned_bound(&self) -> usize {
        match self {
            Parked::Mem(_, weight) => *weight,
            Parked::Disk(extent) => {
                T::decoded_bound(usize::try_from(extent.len).unwrap_or(usize::MAX))
            }
        }
    }
}

/// A [`Parked`] value is written as where it is on disk: callers move it there with
/// [`RecordSpill::harden`] before writing it.
impl<T> Codec for Parked<T> {
    fn encode(&self, out: &mut Vec<u8>) {
        match self {
            Parked::Disk(Extent { file, offset, len }) => (*file, *offset, *len).encode(out),
            Parked::Mem(..) => unreachable!("a parked value is moved to disk before it is written"),
        }
    }
    fn encoded_len(&self) -> usize {
        3 * size_of::<u64>()
    }
    fn decode(input: &mut &[u8]) -> io::Result<Self> {
        let (file, offset, len) = Codec::decode(input)?;
        Ok(Parked::Disk(Extent { file, offset, len }))
    }
}

/// Values taken back together are read with one read while each starts at most this many bytes
/// after the one before it ends ([`RecordSpill::take_all`]): reading the gap costs about what
/// another read would.
const TAKE_GAP: u64 = 16 << 10;

/// The most bytes one read of [`RecordSpill::take_all`] spans, unless one value is larger.
const TAKE_SPAN: u64 = QUEUE_BLOCK as u64;

/// One file of a [`RecordSpill`], with the number of its values not yet taken back.
struct Parking {
    file: SpillFile,
    live: usize,
}

#[cfg(test)]
struct TakeObservation {
    parked_bytes: usize,
    parked_owned: usize,
    decoded_heap: usize,
    peak: usize,
}

#[cfg(test)]
impl TakeObservation {
    fn new<T: Weighed>(capacity: usize, parked: &[Parked<T>], value_capacity: usize) -> Self {
        let mut observation = Self {
            parked_bytes: capacity * size_of::<Parked<T>>(),
            parked_owned: parked
                .iter()
                .map(|p| match p {
                    Parked::Mem(value, _) => value.weight(),
                    Parked::Disk(_) => 0,
                })
                .sum(),
            decoded_heap: 0,
            peak: 0,
        };
        observation.observe(value_capacity * size_of::<Option<T>>(), 0);
        observation
    }

    fn moved<T: Weighed>(&mut self, value: &T, from_memory: bool) {
        let owned = value.weight();
        if from_memory {
            self.parked_owned -= owned;
        }
        self.decoded_heap += owned - size_of::<T>();
    }

    fn observe(&mut self, value_slots: usize, disk_capacity: usize) {
        let bytes = self.parked_bytes
            + self.parked_owned
            + self.decoded_heap
            + value_slots
            + disk_capacity * size_of::<(Extent, usize)>();
        self.peak = self.peak.max(bytes);
    }
}

/// Successful logical requests followed by at most one terminal failure. Consumers must
/// service the prefix before surfacing the failure; no later request is returned as success.
#[must_use = "the successful prefix and terminal failure must both be consumed"]
pub(crate) struct RecordPrefix<T> {
    values: Vec<T>,
    error: Option<RecordReadError>,
}

impl<T> RecordPrefix<T> {
    pub(crate) fn into_parts(self) -> (Vec<T>, Option<RecordReadError>) {
        (self.values, self.error)
    }

    fn into_result(self) -> io::Result<Vec<T>> {
        match self.error {
            Some(error) => {
                drop(self.values);
                Err(error.into_io_error())
            }
            None => Ok(self.values),
        }
    }
}

/// Values parked in memory while their bytes fit `budget`, and written to files past it.
///
/// Values are appended to the newest file. Once it holds [`ROLL_BYTES`] and as much as the older
/// files together, the next value starts a new file; a file other than the newest is deleted as
/// soon as its last value is taken back, and the newest is emptied then. One value not yet taken
/// back keeps its whole file, so values taken back roughly in the order they were parked leave
/// the files holding about what is still on disk; a value kept long while those around it are
/// taken keeps everything written to its file.
pub(crate) struct RecordSpill {
    budget: usize,
    /// The bytes of the values parked in memory.
    mem_bytes: usize,
    /// The bytes the caller keeps in memory beside the parked values, charged to the budget
    /// ([`RecordSpill::charge`]).
    charged: usize,
    /// The files by number; the last is the one written to.
    files: BTreeMap<u64, Parking>,
    next_file: u64,
    buf: Vec<u8>,
    dir: SpillDir,
    #[cfg(test)]
    pub(crate) take_peak_owned: usize,
    #[cfg(test)]
    pub(crate) take_read_calls: u64,
    #[cfg(test)]
    take_span: u64,
    #[cfg(test)]
    roll_bytes: u64,
}

impl RecordSpill {
    pub(crate) fn new(dir: SpillDir, budget: usize) -> Self {
        Self {
            budget,
            mem_bytes: 0,
            charged: 0,
            files: BTreeMap::new(),
            next_file: 0,
            buf: Vec::new(),
            dir,
            #[cfg(test)]
            take_peak_owned: 0,
            #[cfg(test)]
            take_read_calls: 0,
            #[cfg(test)]
            take_span: TAKE_SPAN,
            #[cfg(test)]
            roll_bytes: ROLL_BYTES,
        }
    }

    /// Parks `value`: in memory if its weight fits what is left of the budget, else on disk.
    pub(crate) fn park<T: Codec + Weighed + Send + 'static>(
        &mut self,
        value: T,
    ) -> io::Result<Parked<T>> {
        let weight = value.weight();
        if self.mem_bytes.saturating_add(self.charged).saturating_add(weight) <= self.budget {
            self.mem_bytes += weight;
            return Ok(Parked::Mem(Box::new(value), weight));
        }
        self.write(Box::new(value), weight).map(Parked::Disk)
    }

    /// Charges `bytes` the caller keeps in memory beside the parked values (its record of them)
    /// to the budget, so values parked while they are charged spill sooner. Memory decides only
    /// where values are parked, never what they are. [`RecordSpill::release`] gives them back.
    pub(crate) fn charge(&mut self, bytes: usize) {
        self.charged = self.charged.saturating_add(bytes);
    }

    /// Gives back `bytes` charged with [`RecordSpill::charge`].
    pub(crate) fn release(&mut self, bytes: usize) {
        debug_assert!(bytes <= self.charged, "release {bytes} of {} charged", self.charged);
        self.charged = self.charged.saturating_sub(bytes);
    }

    /// Moves a parked value to disk, if it is in memory.
    pub(crate) fn harden<T: Codec + Send + 'static>(
        &mut self,
        parked: &mut Parked<T>,
    ) -> io::Result<()> {
        if let Parked::Mem(..) = parked {
            let Parked::Mem(value, weight) = std::mem::replace(parked, Parked::Disk(Extent::NONE))
            else {
                unreachable!("matched above")
            };
            self.mem_bytes -= weight;
            *parked = Parked::Disk(self.write(value, weight)?);
        }
        Ok(())
    }

    /// Takes a parked value back.
    pub(crate) fn take<T: DecodedSize>(&mut self, parked: Parked<T>) -> io::Result<T> {
        let mut values = self.take_all(vec![parked])?;
        Ok(values.pop().expect("one value taken"))
    }

    /// Takes parked values back, in the order given. Values on disk are read in file order, and
    /// those close together in a file (at most [`TAKE_GAP`] bytes apart, within [`TAKE_SPAN`])
    /// with one read, so taking many values written near each other costs few reads.
    pub(crate) fn take_all<T: DecodedSize>(
        &mut self,
        parked: Vec<Parked<T>>,
    ) -> io::Result<Vec<T>> {
        self.take_prefix(parked).into_result()
    }

    /// Coalesces successful reads as usual. Only on failure, diagnoses missing earlier requests
    /// individually with the same decoder. Retirement follows logical order and may shorten the
    /// prefix further. A failed combined read is never converted to success, even if retried I/O
    /// happens to succeed. Its original failure then belongs to the first request in that span.
    pub(crate) fn take_prefix<T: DecodedSize>(
        &mut self,
        parked: Vec<Parked<T>>,
    ) -> RecordPrefix<T> {
        let mut values: Vec<Option<T>> = Vec::with_capacity(parked.len());
        let mut on_disk: Vec<(Extent, usize)> = Vec::new();
        #[cfg(test)]
        let mut observation = TakeObservation::new(parked.capacity(), &parked, values.capacity());
        for (i, parked) in parked.into_iter().enumerate() {
            match parked {
                Parked::Mem(value, weight) => {
                    self.mem_bytes = self.mem_bytes.saturating_sub(weight);
                    #[cfg(test)]
                    observation.moved(&*value, true);
                    values.push(Some(*value));
                }
                Parked::Disk(extent) => {
                    on_disk.push((extent, i));
                    values.push(None);
                }
            }
            #[cfg(test)]
            observation.observe(values.capacity() * size_of::<Option<T>>(), on_disk.capacity());
        }
        #[cfg(test)]
        {
            observation.parked_bytes = 0;
        }
        #[cfg(test)]
        let take_span = self.take_span;
        #[cfg(not(test))]
        let take_span = TAKE_SPAN;
        on_disk.sort_unstable_by_key(|(extent, _)| (extent.file, extent.offset));
        let mut start = 0;
        let mut failure = None;
        #[cfg(test)]
        let capacities = (values.capacity() * size_of::<Option<T>>(), on_disk.capacity());
        'reads: while start < on_disk.len() {
            let first = on_disk[start].0;
            let mut span_end = first.offset.saturating_add(first.len);
            let mut end = start + 1;
            while let Some((next, _)) = on_disk.get(end) {
                let next_end = next.offset.saturating_add(next.len);
                let close = next.file == first.file
                    && next.offset <= span_end.saturating_add(TAKE_GAP)
                    && next_end - first.offset <= take_span;
                if !close {
                    break;
                }
                span_end = span_end.max(next_end);
                end += 1;
            }
            if let Err(error) = self.read_span(first.file, first.offset, span_end - first.offset) {
                failure = Some(self.diagnose_span(
                    &mut values,
                    &mut on_disk[start..end],
                    error,
                    #[cfg(test)]
                    &mut observation,
                    #[cfg(test)]
                    capacities,
                ));
                break;
            }
            for &(extent, i) in &on_disk[start..end] {
                let value = match self.decode_extent::<T>(extent, first.offset) {
                    Ok(value) => value,
                    Err(error) => {
                        failure = Some((i, RecordReadError::from(error)));
                        break 'reads;
                    }
                };
                #[cfg(test)]
                observation.moved(&value, false);
                values[i] = Some(value);
                #[cfg(test)]
                observation.observe(values.capacity() * size_of::<Option<T>>(), on_disk.capacity());
            }
            start = end;
        }
        // This is the existing extent backing, reordered in place: no error vector or locator.
        // Files have not been retired, so every missing earlier request can still be diagnosed.
        failure = self.diagnose_prefix(
            &mut values,
            &mut on_disk,
            failure,
            #[cfg(test)]
            &mut observation,
            #[cfg(test)]
            capacities,
        );
        let mut prefix = failure.as_ref().map_or(values.len(), |(index, _)| *index);
        if let Some((i, error)) = self.retire_prefix(&on_disk, prefix) {
            prefix = i;
            failure = Some((i, error));
        }
        values.truncate(prefix);
        release(&mut self.buf, 2 * QUEUE_BLOCK);
        let values: Vec<T> =
            values.into_iter().map(|value| value.expect("the valid prefix")).collect();
        #[cfg(test)]
        {
            observation.observe(values.capacity() * size_of::<T>(), on_disk.capacity());
            self.take_peak_owned = observation.peak + RECORD_READ_ERROR_BYTES;
        }
        RecordPrefix { values, error: failure.map(|(_, error)| error) }
    }

    /// Restores logical extent order, then diagnoses only requests preceding an attributed error.
    fn diagnose_prefix<T: DecodedSize>(
        &mut self,
        values: &mut [Option<T>],
        on_disk: &mut [(Extent, usize)],
        failure: Option<(usize, RecordReadError)>,
        #[cfg(test)] observation: &mut TakeObservation,
        #[cfg(test)] capacities: (usize, usize),
    ) -> Option<(usize, RecordReadError)> {
        on_disk.sort_unstable_by_key(|(_, index)| *index);
        failure.map(|error| {
            self.diagnose_missing(
                values,
                on_disk,
                error,
                false,
                #[cfg(test)]
                observation,
                #[cfg(test)]
                capacities,
            )
        })
    }

    /// Attributes a failed physical span before considering failures outside its membership.
    /// A singleton is already exact. Only a combined span needs individual reads to distinguish
    /// its failing member; if all succeed, the original error stays at its first logical member.
    fn diagnose_span<T: DecodedSize>(
        &mut self,
        values: &mut [Option<T>],
        span: &mut [(Extent, usize)],
        error: RecordReadError,
        #[cfg(test)] observation: &mut TakeObservation,
        #[cfg(test)] capacities: (usize, usize),
    ) -> (usize, RecordReadError) {
        span.sort_unstable_by_key(|(_, index)| *index);
        let original = (span[0].1, error);
        if span.len() == 1 {
            return original;
        }
        self.diagnose_missing(
            values,
            span,
            original,
            true,
            #[cfg(test)]
            observation,
            #[cfg(test)]
            capacities,
        )
    }

    /// Diagnoses either the supplied failed span's members or requests before an attributed
    /// failure. The original error persists when all the individual reads succeed.
    fn diagnose_missing<T: DecodedSize>(
        &mut self,
        values: &mut [Option<T>],
        on_disk: &[(Extent, usize)],
        original: (usize, RecordReadError),
        failed_span: bool,
        #[cfg(test)] observation: &mut TakeObservation,
        #[cfg(test)] capacities: (usize, usize),
    ) -> (usize, RecordReadError) {
        let limit = if failed_span { values.len() } else { original.0 };
        for &(extent, i) in on_disk {
            if i >= limit {
                break;
            }
            if values[i].is_some() {
                continue;
            }
            let result = self.read_span(extent.file, extent.offset, extent.len).and_then(|()| {
                self.decode_extent::<T>(extent, extent.offset).map_err(RecordReadError::from)
            });
            match result {
                Ok(value) => {
                    #[cfg(test)]
                    observation.moved(&value, false);
                    values[i] = Some(value);
                    #[cfg(test)]
                    observation.observe(capacities.0, capacities.1);
                }
                Err(error) => return (i, error),
            }
        }
        original
    }

    /// Reads a physical span, retaining a writer-failure reference rather than cloning its text.
    fn read_span(&mut self, file: u64, offset: u64, len: u64) -> Result<(), RecordReadError> {
        let parking = self.files.get_mut(&file).ok_or_else(truncated)?;
        let len = usize::try_from(len).map_err(|_| past_end())?;
        self.buf.clear();
        #[cfg(test)]
        let reads_before = parking.file.read_calls;
        let result = parking.file.read_deferred(offset, len, &mut self.buf);
        #[cfg(test)]
        {
            self.take_read_calls += parking.file.read_calls - reads_before;
        }
        result
    }

    /// Uses the existing frame decoder and owned-bound check for both batched and diagnostic reads.
    fn decode_extent<T: DecodedSize>(&self, extent: Extent, base: u64) -> io::Result<T> {
        let at = usize::try_from(extent.offset - base).map_err(|_| past_end())?;
        let len = usize::try_from(extent.len).map_err(|_| past_end())?;
        let end = at.checked_add(len).ok_or_else(past_end)?;
        let frame = self.buf.get(at..end).ok_or_else(truncated)?;
        let value: T = Self::decode_parked(frame)?;
        if value.weight() > Parked::<T>::Disk(extent).owned_bound() {
            return Err(over_bound());
        }
        Ok(value)
    }

    /// Stops at the first logical cleanup failure, using only the admitted extent backing.
    fn retire_prefix(
        &mut self,
        on_disk: &[(Extent, usize)],
        end: usize,
    ) -> Option<(usize, RecordReadError)> {
        on_disk
            .iter()
            .take_while(|(_, i)| *i < end)
            .find_map(|(extent, i)| self.retire_extent(*extent).err().map(|error| (*i, error)))
    }

    /// Retirement is an action of its logical request, including a newest file's fallible clear.
    fn retire_extent(&mut self, extent: Extent) -> Result<(), RecordReadError> {
        let parking = self.files.get_mut(&extent.file).ok_or_else(truncated)?;
        parking.live -= 1;
        if parking.live == 0 {
            if extent.file + 1 == self.next_file {
                parking.file.clear_deferred()?;
            } else {
                self.files.remove(&extent.file);
            }
        }
        Ok(())
    }

    /// Decodes a parked value's bytes: the value's own, then their checksum.
    fn decode_parked<T: Codec>(frame: &[u8]) -> io::Result<T> {
        if frame.len() < CHECKSUM {
            return Err(truncated());
        }
        let (bytes, sum) = frame.split_at(frame.len() - CHECKSUM);
        verify(bytes, u32::from_le_bytes(sum.try_into().expect("the checksum's bytes")))?;
        decode_whole(bytes)
    }

    /// Writes `value`, of `weight` bytes in memory, to the newest file: the writer thread encodes
    /// it there, with its checksum, and drops it.
    fn write<T: Codec + Send + 'static>(
        &mut self,
        value: Box<T>,
        weight: usize,
    ) -> io::Result<Extent> {
        #[cfg(test)]
        let roll_bytes = self.roll_bytes;
        #[cfg(not(test))]
        let roll_bytes = ROLL_BYTES;
        let newest = self.files.last_key_value().map(|(_, parking)| parking.file.len);
        let older: u64 = self.files.values().rev().skip(1).map(|parking| parking.file.len).sum();
        if newest.is_none_or(|len| len >= roll_bytes && len >= older) {
            if let Some(mut newest) = self.files.last_entry() {
                newest.get_mut().file.seal()?;
            }
            let file = self.dir.create()?;
            self.files.insert(self.next_file, Parking { file, live: 0 });
            self.next_file += 1;
        }
        let number = self.next_file - 1;
        let parking = self.files.get_mut(&number).expect("created above");
        let len = value.encoded_len() + CHECKSUM;
        let offset = parking.file.len;
        parking.file.append_encoded(
            len,
            weight,
            Box::new(move |out: &mut Vec<u8>| {
                let start = out.len();
                value.encode(out);
                let sum = checksum(&out[start..]);
                out.extend_from_slice(&sum.to_le_bytes());
            }),
        )?;
        parking.live += 1;
        self.dir.stats().records.fetch_add(1, Ordering::Relaxed);
        Ok(Extent { file: number, offset, len: len as u64 })
    }
}

// ---------------------------------------------------------------------------------------------
// A queue whose middle spills
// ---------------------------------------------------------------------------------------------

/// The bytes a [`SpillQueue`] gathers before it writes them to its file, and the size of the
/// pieces it writes a large value in (a few values in tests, so that they cross pieces).
const PRODUCTION_QUEUE_BLOCK: usize = 1 << 18;
const QUEUE_BLOCK: usize = if cfg!(test) { 64 } else { PRODUCTION_QUEUE_BLOCK };

/// The bytes before a piece: its length and the checksum of its bytes.
const PIECE_HEADER: usize = size_of::<u64>() + CHECKSUM;

/// A value that a [`SpillQueue`] writes and reads back in pieces of about [`QUEUE_BLOCK`] bytes,
/// so that a value far larger than that never has all its bytes in memory at once.
pub(crate) trait Pieces: Sized {
    /// Writes the value: its encoding goes to [`PieceWriter::out`], and a piece may be ended
    /// ([`PieceWriter::end_piece_if_full`]) between any two values encoded there.
    fn write_pieces(&self, out: &mut PieceWriter<'_>) -> io::Result<()>;
    /// Reads the value back, decoding in the order it was encoded.
    fn read_pieces(input: &mut PieceReader<'_>) -> io::Result<Self>;
}

/// The disk part of a [`SpillQueue`]: a stream of pieces `[u64 length][u32 checksum][bytes]`, in
/// files of
/// which the oldest is read and the newest written, then the bytes gathered for the next write.
struct QueueStream {
    /// The files, oldest first; the reader is in the first, the writer appends to the last.
    files: VecDeque<SpillFile>,
    /// Where the reader is in the first file.
    read_at: u64,
    /// The bytes after the last file, and how many of them the reader has passed.
    staged: Vec<u8>,
    staged_read: usize,
    /// Bytes read ahead, and where the reader is in them.
    block: Vec<u8>,
    block_at: usize,
    /// The bytes of the piece being written.
    piece: Vec<u8>,
    /// How many times bytes were read from a file.
    file_reads: u64,
    dir: SpillDir,
}

impl QueueStream {
    fn new(dir: SpillDir) -> Self {
        Self {
            files: VecDeque::new(),
            read_at: 0,
            staged: Vec::new(),
            staged_read: 0,
            block: Vec::new(),
            block_at: 0,
            piece: Vec::new(),
            file_reads: 0,
            dir,
        }
    }

    /// Appends the piece being written to the stream.
    fn end_piece(&mut self) -> io::Result<()> {
        if self.piece.is_empty() {
            return Ok(());
        }
        let mut header = [0u8; PIECE_HEADER];
        header[..8].copy_from_slice(&(self.piece.len() as u64).to_le_bytes());
        header[8..].copy_from_slice(&checksum(&self.piece).to_le_bytes());
        if self.staged.len() + header.len() + self.piece.len() > QUEUE_BLOCK {
            self.write_staged()?;
        }
        if header.len() + self.piece.len() >= QUEUE_BLOCK {
            // A large piece goes straight to the file.
            let piece = std::mem::take(&mut self.piece);
            let result = self.append(&[&header, &piece]);
            self.piece = piece;
            result?;
        } else {
            self.staged.extend_from_slice(&header);
            self.staged.extend_from_slice(&self.piece);
        }
        self.piece.clear();
        release(&mut self.piece, 2 * QUEUE_BLOCK);
        Ok(())
    }

    /// Writes the staged bytes the reader has not passed to the newest file.
    fn write_staged(&mut self) -> io::Result<()> {
        let staged = std::mem::take(&mut self.staged);
        let result = self.append(&[&staged[self.staged_read..]]);
        self.staged = staged;
        self.staged.clear();
        self.staged_read = 0;
        result
    }

    /// Appends `parts` to the newest file: emptied first if the reader has passed all of it, or
    /// a new one if it is large enough to roll over from.
    fn append(&mut self, parts: &[&[u8]]) -> io::Result<()> {
        let bytes: usize = parts.iter().map(|part| part.len()).sum();
        if bytes == 0 {
            return Ok(());
        }
        if self.files.len() == 1 && self.read_at == self.files[0].len {
            self.files[0].clear()?;
            self.read_at = 0;
        }
        let newest = self.files.back().map(|file| file.len);
        let older: u64 = self.files.iter().rev().skip(1).map(|file| file.len).sum();
        if newest.is_none_or(|len| len >= ROLL_BYTES && len >= older) {
            if let Some(file) = self.files.back_mut() {
                file.seal()?;
            }
            self.files.push_back(self.dir.create()?);
        }
        let file = self.files.back_mut().expect("a file");
        for part in parts {
            file.append(part)?;
        }
        self.dir.stats().queue_file_bytes.fetch_add(bytes as u64, Ordering::Relaxed);
        Ok(())
    }

    /// The bytes of the stream not yet read into `block`.
    fn unread(&self) -> u64 {
        let in_files: u64 = self.files.iter().map(|file| file.len).sum::<u64>() - self.read_at;
        in_files + (self.staged.len() - self.staged_read) as u64
    }

    /// Makes `block` hold at least `n` bytes past `block_at`, reading ahead.
    fn fill(&mut self, n: usize) -> io::Result<()> {
        if self.block.len() - self.block_at >= n {
            return Ok(());
        }
        if n as u64 > (self.block.len() - self.block_at) as u64 + self.unread() {
            return Err(past_end());
        }
        self.block.drain(..self.block_at);
        self.block_at = 0;
        while self.block.len() < n {
            let want = (n - self.block.len()).max(QUEUE_BLOCK);
            let first_left = self.files.front().map_or(0, |file| file.len - self.read_at);
            if first_left > 0 {
                let take = usize::try_from(first_left).unwrap_or(usize::MAX).min(want);
                let file = self.files.front_mut().expect("a file");
                file.read(self.read_at, take, &mut self.block)?;
                self.read_at += take as u64;
                self.file_reads += 1;
            } else if self.files.len() > 1 {
                // Every byte of the oldest file has been read: it is deleted.
                self.files.pop_front();
                self.read_at = 0;
            } else {
                let take = (self.staged.len() - self.staged_read).min(want);
                let start = self.staged_read;
                self.block.extend_from_slice(&self.staged[start..start + take]);
                self.staged_read += take;
            }
        }
        Ok(())
    }

    /// Reads the next piece into `block`; returns where it starts and ends there.
    fn next_piece(&mut self) -> io::Result<(usize, usize)> {
        self.fill(PIECE_HEADER)?;
        let mut header = &self.block[self.block_at..self.block_at + PIECE_HEADER];
        let len = usize::decode(&mut header)?;
        let sum = u32::decode(&mut header)?;
        self.block_at += PIECE_HEADER;
        self.fill(len)?;
        let start = self.block_at;
        verify(&self.block[start..start + len], sum)?;
        self.block_at += len;
        Ok((start, start + len))
    }

    /// Empties the stream once every value on it has been read: the newest file is emptied and
    /// kept for the next writes, the others are deleted.
    fn reset(&mut self) -> io::Result<()> {
        debug_assert_eq!(self.unread(), 0, "every value on disk was read");
        while self.files.len() > 1 {
            self.files.pop_front();
        }
        if let Some(file) = self.files.front_mut() {
            file.clear()?;
        }
        self.read_at = 0;
        self.staged.clear();
        self.staged_read = 0;
        self.block.clear();
        self.block_at = 0;
        release(&mut self.block, 2 * QUEUE_BLOCK);
        release(&mut self.staged, 2 * QUEUE_BLOCK);
        Ok(())
    }
}

/// Where a [`Pieces`] value is written: the bytes of its current piece.
pub(crate) struct PieceWriter<'a> {
    stream: &'a mut QueueStream,
}

impl PieceWriter<'_> {
    /// The bytes of the current piece, to encode into.
    pub(crate) fn out(&mut self) -> &mut Vec<u8> {
        &mut self.stream.piece
    }

    /// Ends the current piece if it holds [`QUEUE_BLOCK`] bytes or more.
    pub(crate) fn end_piece_if_full(&mut self) -> io::Result<()> {
        if self.stream.piece.len() >= QUEUE_BLOCK { self.stream.end_piece() } else { Ok(()) }
    }
}

/// Where a [`Pieces`] value is read from, one encoded value at a time.
pub(crate) struct PieceReader<'a> {
    stream: &'a mut QueueStream,
    /// The rest of the current piece in the stream's `block`.
    at: usize,
    end: usize,
}

impl PieceReader<'_> {
    /// Decodes the next value written to [`PieceWriter::out`], from the next piece once the
    /// current one is used up.
    pub(crate) fn decode<V: Codec>(&mut self) -> io::Result<V> {
        if self.at == self.end {
            (self.at, self.end) = self.stream.next_piece()?;
        }
        let mut input = &self.stream.block[self.at..self.end];
        let value = V::decode(&mut input)?;
        self.at = self.end - input.len();
        Ok(value)
    }
}

/// A first-in first-out queue in three parts, oldest first: values in memory, values on disk and
/// values in memory again. Values come out in the order they went in.
///
/// A value goes to the back in memory while the values in memory fit `budget`. Past it, the
/// oldest values of the back move to the end of the disk part until the new value fits, or it
/// goes to disk itself. Taking from the front reads the disk part back one value at a time, in
/// order; once the disk part is empty the back becomes the front. So only the part of a backlog
/// that does not fit the budget is written, and a backlog that fits again stops spilling.
///
/// The disk part is a stream of pieces ([`Pieces`]) gathered and written about [`QUEUE_BLOCK`]
/// bytes at a time (a larger piece is written at once), across files that roll over as
/// [`RecordSpill`]'s do: a file is deleted once the reading has passed it, so the files hold
/// little more than the disk part. The bytes not yet written are read from memory if the reading
/// gets to them first.
pub(crate) struct SpillQueue<T> {
    budget: usize,
    /// The oldest values.
    front: VecDeque<(T, usize)>,
    /// The newest values; empty while nothing is on disk.
    back: VecDeque<(T, usize)>,
    /// The bytes of the values in `front` and `back`.
    mem_bytes: usize,
    /// The values on disk, between `front` and `back`.
    on_disk: usize,
    stream: QueueStream,
    /// Whether a value heavier than the whole budget has been logged.
    logged_oversize: bool,
    dir: SpillDir,
}

impl<T: Pieces + Weighed> SpillQueue<T> {
    pub(crate) fn new(dir: SpillDir, budget: usize) -> Self {
        Self {
            budget,
            front: VecDeque::new(),
            back: VecDeque::new(),
            mem_bytes: 0,
            on_disk: 0,
            stream: QueueStream::new(dir.clone()),
            logged_oversize: false,
            dir,
        }
    }

    pub(crate) fn push_back(&mut self, value: T) -> io::Result<()> {
        let (weight, budget) = (value.weight(), self.budget);
        if weight > budget && budget > 0 && !self.logged_oversize {
            self.logged_oversize = true;
            log::debug!(
                "A half-mapped join value of {weight} bytes is larger than its queue's whole \
                 budget of {budget} bytes (logged once per queue)"
            );
        }
        let fits = |mem_bytes: usize| mem_bytes.saturating_add(weight) <= budget;
        if self.on_disk == 0 {
            debug_assert!(self.back.is_empty(), "the back is empty while nothing is on disk");
            if fits(self.mem_bytes) {
                self.mem_bytes += weight;
                self.front.push_back((value, weight));
                return Ok(());
            }
            return self.write(&value);
        }
        // The back's oldest values go to disk, after those already there, until the value fits.
        while !fits(self.mem_bytes) {
            let Some((oldest, oldest_weight)) = self.back.pop_front() else { break };
            self.mem_bytes -= oldest_weight;
            self.write(&oldest)?;
        }
        if fits(self.mem_bytes) {
            self.mem_bytes += weight;
            self.back.push_back((value, weight));
            self.dir.stats().queued_behind.fetch_add(1, Ordering::Relaxed);
            Ok(())
        } else {
            self.write(&value)
        }
    }

    /// The value at the front, read back from disk if none is in memory.
    pub(crate) fn front(&mut self) -> io::Result<Option<&T>> {
        self.fill_front()?;
        Ok(self.front.front().map(|(value, _)| value))
    }

    pub(crate) fn pop_front(&mut self) -> io::Result<Option<T>> {
        self.fill_front()?;
        Ok(self.front.pop_front().map(|(value, weight)| {
            self.mem_bytes -= weight;
            value
        }))
    }

    /// The weight of the value at the front ([`Weighed`]), read back from disk if none is in memory.
    pub(crate) fn front_weight(&mut self) -> io::Result<Option<usize>> {
        self.fill_front()?;
        Ok(self.front.front().map(|&(_, weight)| weight))
    }

    /// Makes the front hold the oldest value, if there is one.
    fn fill_front(&mut self) -> io::Result<()> {
        if self.front.is_empty() && self.on_disk > 0 {
            self.load_one()?;
        }
        Ok(())
    }

    /// Appends `value` to the disk part.
    fn write(&mut self, value: &T) -> io::Result<()> {
        value.write_pieces(&mut PieceWriter { stream: &mut self.stream })?;
        self.stream.end_piece()?;
        self.on_disk += 1;
        self.dir.stats().queued.fetch_add(1, Ordering::Relaxed);
        Ok(())
    }

    /// Reads the oldest value on disk to the front; once the disk part is empty, its files are
    /// emptied and the back joins the front.
    fn load_one(&mut self) -> io::Result<()> {
        let file_reads = self.stream.file_reads;
        let mut reader = PieceReader { stream: &mut self.stream, at: 0, end: 0 };
        let value = T::read_pieces(&mut reader)?;
        if reader.at != reader.end {
            // A value ends with its last piece.
            return Err(truncated());
        }
        if self.stream.file_reads > file_reads && !self.back.is_empty() {
            self.dir.stats().read_behind.fetch_add(1, Ordering::Relaxed);
        }
        if self.stream.block.capacity() > 2 * QUEUE_BLOCK {
            // Keep only what was read ahead.
            self.stream.block = self.stream.block[self.stream.block_at..].to_vec();
            self.stream.block_at = 0;
        }
        self.on_disk -= 1;
        let weight = value.weight();
        self.mem_bytes += weight;
        self.front.push_back((value, weight));
        if self.on_disk == 0 {
            self.stream.reset()?;
            self.front.append(&mut self.back);
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------------
// An ordered map whose entries spill as sorted runs
// ---------------------------------------------------------------------------------------------

/// Every this many entries of a run, its index keeps the key and offset.
const INDEX_EVERY: u64 = 64;

/// Skipped entries a forward cursor may inspect before falling back to the disk index. Thus a
/// distant query skips at most this many speculative entries plus one indexed interval (64),
/// independent of the distance jumped; matching entries and a terminating entry are additional.
const FORWARD_SCAN_ENTRIES: u64 = 8;

/// Runs of one level are merged into one of the next level once there are this many.
const MERGE_FAN_IN: usize = 8;

/// A level-L run represents at least 8^L nonempty original runs, even after partial drains.
/// The checked lifetime entry count limits levels to 0..=21 (8^22 exceeds `u64::MAX`).
const RUN_LEVELS: usize = 22;
/// At most seven runs per level, plus the newly flushed run before consolidation.
const MAX_RUNS: usize = (MERGE_FAN_IN - 1) * RUN_LEVELS + 1;
/// Geometric Vec growth for at most `MAX_RUNS` descriptors or `MAX_RUNS + 1` merge heads.
const RUN_CAPACITY: usize = (MAX_RUNS + 1).next_power_of_two();

/// The bytes a run reads ahead of what it needs.
const READ_AHEAD: usize = 1 << 16;

/// A structural limit of the 64-bit spill format, not a memory-dependent admission limit.
fn spill_overflow() -> io::Error {
    io::Error::other("half-mapped sorted spill exceeds its 64-bit entry or byte limit")
}

/// The most a [`SortedSpill`] keeps in memory past its budget before it writes a run: a run
/// holds at least a [`RUN_GROWTH`]th of the bytes the map has written in runs before it, up to
/// this, whatever its budget. So a map given a budget of a few bytes writes a few hundred small
/// runs and then runs of this size, not a run for every entry (each a file of its own); the
/// memory it holds past its budget is at most this.
pub(crate) const MIN_RUN_BYTES: usize = 1 << 20;

/// See [`MIN_RUN_BYTES`].
const RUN_GROWTH: usize = 16;

/// An upper bound on the bytes a `BTreeMap<K, V>` allocates per entry, beside its root (at most
/// one leaf and one internal node, a fixed allowance). In std's B-tree a leaf has room for eleven
/// entries plus its parent link and lengths, and an internal node adds twelve edge pointers; every
/// node but the root holds at least five entries, and every internal node but the root at least
/// six children. So the leaves cost at most a fifth of a leaf per entry and the internal nodes,
/// over all levels, less than a twenty-fifth of an internal node. (Measured with a counting
/// allocator for an entry of 120 bytes: at most 244 bytes per entry from 64 entries on, against a
/// bound of 329; `tests/btree_entry_bound.rs` checks the bound against the allocator.)
#[must_use]
pub const fn btree_entry_bound<K, V>() -> usize {
    let (leaf, internal) = btree_node_bytes::<K, V>();
    leaf.div_ceil(5) + internal.div_ceil(25)
}

/// The sizes of a std `BTreeMap<K, V>` leaf and internal node, with room for alignment padding.
const fn btree_node_bytes<K, V>() -> (usize, usize) {
    let leaf =
        2 * size_of::<usize>() + 11 * (size_of::<K>() + size_of::<V>()) + 2 * align_of::<V>();
    (leaf, leaf + 12 * size_of::<usize>())
}

/// Conservative capacity of one internal `BTreeMap` node in std (at most eleven entries and
/// twelve edges), plus header/alignment slack. An event store charges this per entry; one
/// retained empty root is a fixed additional allowance. This is owned capacity, not RSS.
///
/// It is the looser of the two bounds here: [`btree_entry_bound`] charges an entry its share of
/// the nodes (about a fifth of one), measured against the allocator, and is what `dedup`'s join
/// charges for the maps it keeps outside a [`SortedSpill`]. This one charges a whole node per
/// entry, so a store charged with it spills sooner than it must; it is kept for the event stores
/// (the held block's offers, `group`'s joins and the groups it sets aside), whose spill points (and
/// so the spill coverage their tests rely on) would move with a tighter bound. Both are upper
/// bounds, so either keeps a store within its budget.
pub(crate) const fn sorted_node_bound<K, V>() -> usize {
    12 * size_of::<(K, V, usize)>() + 16 * size_of::<usize>()
}

/// One sorted run on disk: entries `[u32 length][u32 checksum][key][value]` in key order.
struct Run<K> {
    file: SpillFile,
    /// Fixed-width checksummed rows, one per `INDEX_EVERY` entries. No resident sample vector.
    index: SpillFile,
    samples: u64,
    /// The smallest key, for rejecting ranges without index I/O.
    first: K,
    /// The largest key.
    last: K,
    /// Where the first entry not yet taken starts.
    front: u64,
    /// The key of the entry at an offset `front` was, read by [`Run::front_key`].
    front_cache: Option<(u64, K)>,
    /// The level, for merging: a run written from memory is at 0.
    level: u32,
    /// The bytes read last, and the offset they start at.
    buf: Vec<u8>,
    buf_at: u64,
    /// Where the last range lookup stopped ([`RunSeek`]).
    seek: Option<RunSeek<K>>,
    #[cfg(test)]
    entries_read: u64,
}

/// Where a range lookup on a run stopped: every entry before `offset` has a key at most `below`,
/// and the entry at `offset` has the key `next` (`None` past the last). A subsequent forward
/// query starts there, skipping at most `FORWARD_SCAN_ENTRIES` entries before using the index.
/// A range ending before `next` reads nothing. Small advances avoid index I/O, while distant
/// jumps cannot scan an input-sized interval.
struct RunSeek<K> {
    below: K,
    offset: u64,
    next: Option<K>,
}

impl<K: FixedKey> Run<K> {
    /// Finds the last sample at or below `key` with logarithmic disk reads, using the store's
    /// single row workspace. The following data scan skips at most 64 entries before `key`.
    fn indexed_offset(&mut self, key: &K, scratch: &mut Vec<u8>) -> io::Result<u64> {
        let width = K::WIDTH + size_of::<u64>() + CHECKSUM;
        let (mut lo, mut hi, mut offset) = (0, self.samples, 0);
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let at = mid.checked_mul(width as u64).ok_or_else(spill_overflow)?;
            scratch.clear();
            self.index.read(at, width, scratch)?;
            let (body, sum) = scratch.split_at(width - CHECKSUM);
            verify(body, u32::from_le_bytes(sum.try_into().expect("checksum width")))?;
            let (sample, data_offset): (K, u64) = decode_whole(body)?;
            if data_offset >= self.file.len {
                return Err(past_end());
            }
            if sample <= *key {
                offset = data_offset;
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        Ok(offset)
    }

    /// Whether every entry has been taken.
    fn is_empty(&self) -> bool {
        self.front >= self.file.len
    }

    /// The entry at `offset` (its key and value bytes) and the offset of the next one.
    fn entry(&mut self, offset: u64) -> io::Result<(&[u8], u64)> {
        #[cfg(test)]
        {
            self.entries_read += 1;
        }
        let header = size_of::<u32>() + CHECKSUM;
        let at = self.ensure(offset, header)?;
        let mut head = &self.buf[at..at + header];
        let body = u32::decode(&mut head)? as usize;
        let sum = u32::decode(&mut head)?;
        let start = self.ensure(offset, header + body)? + header;
        let bytes = &self.buf[start..start + body];
        verify(bytes, sum)?;
        Ok((bytes, offset + (header + body) as u64))
    }

    /// Makes `buf` hold `n` bytes at `offset`; returns where they start in it.
    fn ensure(&mut self, offset: u64, n: usize) -> io::Result<usize> {
        let held =
            offset >= self.buf_at && offset + n as u64 <= self.buf_at + self.buf.len() as u64;
        if !held {
            let left = usize::try_from(self.file.len.saturating_sub(offset)).unwrap_or(usize::MAX);
            if n > left {
                return Err(past_end());
            }
            // A buffer grown for one large entry is not kept for the next.
            self.trim();
            self.buf.clear();
            self.file.read(offset, n.max(READ_AHEAD).min(left), &mut self.buf)?;
            self.buf_at = offset;
        }
        Ok(usize::try_from(offset - self.buf_at).expect("within the buffer"))
    }

    /// Releases a buffer grown for a large entry. Every lookup ends with it, so a run keeps at
    /// most its read-ahead between lookups however large its entries are.
    fn trim(&mut self) {
        release(&mut self.buf, 2 * READ_AHEAD);
    }

    /// The key at the front, if any is left. It is read (and its checksum checked) once per
    /// front: a store asked again before it takes the entry, as when nothing is taken, gets it
    /// from `front_cache`.
    fn front_key(&mut self) -> io::Result<Option<K>> {
        if self.is_empty() {
            return Ok(None);
        }
        if let Some((at, key)) = self.front_cache
            && at == self.front
        {
            return Ok(Some(key));
        }
        let (mut body, _) = self.entry(self.front)?;
        let key = K::decode(&mut body);
        self.trim();
        let key = key?;
        self.front_cache = Some((self.front, key));
        Ok(Some(key))
    }

    /// Takes the entry at the front: its key, and its value if `decode`.
    fn take_front<V: Codec>(&mut self, decode: bool) -> io::Result<(K, Option<V>)> {
        let (mut body, next) = self.entry(self.front)?;
        let key = K::decode(&mut body)?;
        let value = if decode { Some(decode_whole(body)?) } else { None };
        self.front = next;
        self.trim();
        Ok((key, value))
    }

    /// Calls `visit` on every entry with a key in `lo..=hi`, in key order, and keeps where it
    /// stopped. `index_buf` is the store's row workspace.
    fn visit_range<V: Codec>(
        &mut self,
        lo: &K,
        hi: &K,
        index_buf: &mut Vec<u8>,
        visit: &mut impl FnMut(&K, &V) -> io::Result<()>,
    ) -> io::Result<()> {
        // Where the last lookup stopped, if it stopped below `lo` and at or after the front;
        // else the last indexed entry at or before `lo` (earlier entries are all smaller).
        let (mut offset, mut forward_left) = match &mut self.seek {
            Some(seek) if seek.below < *lo && seek.offset >= self.front => {
                if seek.next.as_ref().is_none_or(|next| next > hi) {
                    // Nothing in range: the entries before it are below `lo`.
                    seek.below = *hi;
                    return Ok(());
                }
                (seek.offset, FORWARD_SCAN_ENTRIES)
            }
            _ => (self.indexed_offset(lo, index_buf)?, 0),
        };
        offset = offset.max(self.front);
        let mut next_key = None;
        while offset < self.file.len {
            let (mut body, next) = self.entry(offset)?;
            let key = K::decode(&mut body)?;
            if key > *hi {
                next_key = Some(key);
                break;
            }
            if key >= *lo {
                visit(&key, &decode_whole(body)?)?;
            } else if forward_left > 0 {
                forward_left -= 1;
                if forward_left == 0 {
                    // Never rescan the prefix just skipped, even if its sample is earlier.
                    offset = self.indexed_offset(lo, index_buf)?.max(next);
                    continue;
                }
            }
            offset = next;
        }
        self.seek = Some(RunSeek { below: *hi, offset, next: next_key });
        Ok(())
    }

    /// The smallest remaining key strictly greater than `after`, if any, keeping where it is.
    fn key_after(&mut self, after: &K, index_buf: &mut Vec<u8>) -> io::Result<Option<K>> {
        let (mut offset, mut forward_left) = match &self.seek {
            Some(seek) if seek.below <= *after && seek.offset >= self.front => {
                (seek.offset, FORWARD_SCAN_ENTRIES)
            }
            _ => (self.indexed_offset(after, index_buf)?, 0),
        };
        offset = offset.max(self.front);
        let mut next_key = None;
        while offset < self.file.len {
            let (mut body, next) = self.entry(offset)?;
            let key = K::decode(&mut body)?;
            if key > *after {
                next_key = Some(key);
                break;
            }
            if forward_left > 0 {
                forward_left -= 1;
                if forward_left == 0 {
                    offset = self.indexed_offset(after, index_buf)?.max(next);
                    continue;
                }
            }
            offset = next;
        }
        self.seek = Some(RunSeek { below: *after, offset, next: next_key });
        Ok(next_key)
    }
}

/// Where the next smallest entry comes from.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Source {
    Mem,
    Run(usize),
}

/// An ordered map of unique keys that writes its entries out as sorted runs once their weight
/// passes `budget`. Entries come back out in key order ([`SortedSpill::pop_while`]), and can be
/// looked up by key range ([`SortedSpill::visit_range`]); an entry once written is not changed.
///
/// Index samples live only on disk. With row width `W = K::WIDTH + 12`, index memory is at most
/// `2W + 2 * max(SPILL_FILE_BUFFER, W)`: one shared lookup row, the active writer's row, and its
/// staged bytes, including during a merge. Sealed runs retain no index buffers. The asynchronous
/// writer's existing shared in-flight/gather/recycle allowance also serves index writes. Each
/// index write job is charged at least W bytes, so at most `WRITES_IN_FLIGHT / W` such jobs can
/// retain index files after their runs retire (a fixed-row index job never exceeds that cap).
/// The shared closer holds at most 32 queued file references, one being closed, and one being
/// handed over by the serial producer. Neither I/O thread owns a writer or directory handle.
///
/// Tiering and the checked lifetime entry count bound live runs by `MAX_RUNS` (155), including
/// merge inputs, plus one output being written. Descriptor vector capacities total at most
/// `RUN_CAPACITY + MERGE_FAN_IN` (264); output construction adds one stack descriptor. Ordered
/// drainage uses at most `RUN_CAPACITY` (256) heap slots; a merge uses eight. The level census is
/// a 22-element stack array. These fixed allowances also apply at a zero byte budget; the
/// existing data buffers and the run floor are separate from the index allowance.
pub(crate) struct SortedSpill<K, V> {
    budget: usize,
    mem: BTreeMap<K, (V, usize)>,
    mem_bytes: usize,
    /// The bytes written in runs from memory so far (merges not counted): see [`MIN_RUN_BYTES`].
    written: u64,
    /// Never reset on drain: bounds the number of original runs and hence their levels.
    inserted: u64,
    /// One fixed-width row shared by all run lookups, including backward queries.
    index_buf: Vec<u8>,
    #[cfg(test)]
    peak_index_bytes: usize,
    #[cfg(test)]
    peak_merge_inputs: usize,
    #[cfg(test)]
    peak_tree_bytes: usize,
    #[cfg(test)]
    drained_entries_read: u64,
    #[cfg(test)]
    pub(crate) head_builds: u64,
    /// The cap on the run floor, [`MIN_RUN_BYTES`] but in tests.
    min_run: usize,
    runs: Vec<Run<K>>,
    buf: Vec<u8>,
    dir: SpillDir,
}

impl<K: FixedKey, V: Codec + Weighed> SortedSpill<K, V> {
    pub(crate) fn new(dir: SpillDir, budget: usize) -> Self {
        Self {
            budget,
            mem: BTreeMap::new(),
            mem_bytes: 0,
            written: 0,
            inserted: 0,
            index_buf: Vec::with_capacity(K::WIDTH + size_of::<u64>() + CHECKSUM),
            #[cfg(test)]
            peak_index_bytes: 0,
            #[cfg(test)]
            peak_merge_inputs: 0,
            #[cfg(test)]
            peak_tree_bytes: 0,
            #[cfg(test)]
            drained_entries_read: 0,
            #[cfg(test)]
            head_builds: 0,
            min_run: MIN_RUN_BYTES,
            runs: Vec::new(),
            buf: Vec::new(),
            dir,
        }
    }

    /// The bytes the entries in memory may weigh before they are written out as a run: the
    /// budget, or the run floor if that is larger ([`MIN_RUN_BYTES`]).
    fn run_threshold(&self) -> usize {
        let floor = usize::try_from(self.written / RUN_GROWTH as u64).unwrap_or(usize::MAX);
        self.budget.max(floor.min(self.min_run))
    }

    /// Whether no entry is left.
    pub(crate) fn is_empty(&self) -> bool {
        self.mem.is_empty() && self.runs.iter().all(Run::is_empty)
    }

    /// The bytes written to runs so far, for tests that pin that a store spills.
    #[cfg(test)]
    pub(crate) fn bytes_written(&self) -> u64 {
        self.written
    }

    /// Adds an entry, whose key must not be present. Once the entries in memory weigh more than
    /// the budget (or the run floor, [`MIN_RUN_BYTES`]) they are written out as a run, each value
    /// passed to `harden` first.
    pub(crate) fn insert(
        &mut self,
        key: K,
        value: V,
        harden: impl FnMut(&mut V) -> io::Result<()>,
    ) -> io::Result<()> {
        self.inserted = self.inserted.checked_add(1).ok_or_else(spill_overflow)?;
        let weight =
            value.weight().checked_add(size_of::<(K, V, usize)>()).ok_or_else(spill_overflow)?;
        self.mem_bytes = self.mem_bytes.checked_add(weight).ok_or_else(spill_overflow)?;
        let previous = self.mem.insert(key, (value, weight));
        debug_assert!(previous.is_none(), "keys are unique");
        #[cfg(test)]
        self.observe_tree_memory(0);
        if self.mem_bytes > self.run_threshold() {
            self.spill_mem(harden)?;
        }
        Ok(())
    }

    /// Calls `visit` on every entry with a key in `lo..=hi`, in no particular order. A forward
    /// lookup skips at most eight entries from its cached cursor before an indexed scan, which
    /// skips at most another 64. Matching entries and one terminating entry are additional.
    pub(crate) fn visit_range(
        &mut self,
        lo: &K,
        hi: &K,
        mut visit: impl FnMut(&K, &V),
    ) -> io::Result<()> {
        self.try_visit_range(lo, hi, |key, value| {
            visit(key, value);
            Ok(())
        })
    }

    /// As [`Self::visit_range`], stopping and returning the first visitor or read error.
    pub(crate) fn try_visit_range(
        &mut self,
        lo: &K,
        hi: &K,
        mut visit: impl FnMut(&K, &V) -> io::Result<()>,
    ) -> io::Result<()> {
        for (key, (value, _)) in self.mem.range(*lo..=*hi) {
            visit(key, value)?;
        }
        for run in &mut self.runs {
            if run.is_empty() || run.last < *lo || run.first > *hi {
                continue;
            }
            let visited = run.visit_range(lo, hi, &mut self.index_buf, &mut visit);
            run.trim();
            visited?;
        }
        Ok(())
    }

    /// Takes up to `max` entries from the front, in key order, while `keep` holds
    /// for their key (it must hold for a prefix of the keys).
    pub(crate) fn pop_while(
        &mut self,
        keep: impl FnMut(&K) -> bool,
        max: usize,
    ) -> io::Result<Vec<(K, V)>> {
        let mut out = Vec::new();
        self.consume_prefix(keep, max, true, |key, value| {
            out.push((key, value.expect("decoded values requested")));
        })?;
        Ok(out)
    }

    /// Discards a bounded prefix without decoding disk values or collecting their allocations.
    /// Frames and keys still receive the same checksum and read validation as a payload drain.
    pub(crate) fn discard_while(
        &mut self,
        keep: impl FnMut(&K) -> bool,
        max: usize,
    ) -> io::Result<usize> {
        self.consume_prefix(keep, max, false, |_, _| {})
    }

    /// Shared ordered-front consumption; only payload drains request value decoding.
    fn consume_prefix(
        &mut self,
        mut keep: impl FnMut(&K) -> bool,
        max: usize,
        decode: bool,
        mut visit: impl FnMut(K, Option<V>),
    ) -> io::Result<usize> {
        if max == 0 {
            return Ok(0);
        }
        #[cfg(test)]
        {
            self.head_builds += 1;
        }
        // The front key of each source, smallest first.
        let mut heads: BinaryHeap<Reverse<(K, Source)>> = BinaryHeap::new();
        if let Some((key, _)) = self.mem.first_key_value() {
            heads.push(Reverse((*key, Source::Mem)));
        }
        for (i, run) in self.runs.iter_mut().enumerate() {
            if let Some(key) = run.front_key()? {
                heads.push(Reverse((key, Source::Run(i))));
            }
        }
        let mut count = 0;
        while count < max {
            let Some(Reverse((key, source))) = heads.pop() else { break };
            if !keep(&key) {
                break;
            }
            count += 1;
            match source {
                Source::Mem => {
                    let (key, (value, weight)) = self.mem.pop_first().expect("a front entry");
                    self.mem_bytes -= weight;
                    visit(key, decode.then_some(value));
                    if let Some((key, _)) = self.mem.first_key_value() {
                        heads.push(Reverse((*key, Source::Mem)));
                    }
                }
                Source::Run(i) => {
                    let run = &mut self.runs[i];
                    let (key, value) = run.take_front(decode)?;
                    visit(key, value);
                    // The last entry asked for is not followed by a read of the next one, whose
                    // damage would lose the entries taken; the next call reports it.
                    if count < max
                        && let Some(key) = run.front_key()?
                    {
                        heads.push(Reverse((key, Source::Run(i))));
                    }
                }
            }
        }
        // A run whose entries have all been taken is deleted at once; the `Source::Run` indices
        // above are not used past this call.
        #[cfg(test)]
        {
            self.observe_tree_memory(0);
            self.drained_entries_read +=
                self.runs.iter().filter(|r| r.is_empty()).map(|r| r.entries_read).sum::<u64>();
        }
        self.runs.retain(|run| !run.is_empty());
        Ok(count)
    }

    /// Visits at most `max` ordered metadata values without consuming physical entries. A false
    /// visitor result stops immediately. Indexed successor and exact-range readers share their
    /// existing bounded buffers/cursors; no additional heads or value collection are retained.
    pub(crate) fn try_visit_prefix(
        &mut self,
        max: usize,
        mut visit: impl FnMut(&K, &V) -> io::Result<bool>,
    ) -> io::Result<()> {
        if max == 0 {
            return Ok(());
        }
        let mut next = self.first_key()?;
        for i in 0..max {
            let Some(key) = next else { break };
            let mut again = false;
            self.try_visit_range(&key, &key, |key, value| {
                again = visit(key, value)?;
                Ok(())
            })?;
            if !again || i + 1 == max {
                break;
            }
            next = self.first_key_after(&key)?;
        }
        Ok(())
    }

    /// The smallest key, if any.
    pub(crate) fn first_key(&mut self) -> io::Result<Option<K>> {
        let mut first = self.mem.first_key_value().map(|(key, _)| *key);
        for run in &mut self.runs {
            if let Some(key) = run.front_key()? {
                first = Some(first.map_or(key, |first| first.min(key)));
            }
        }
        Ok(first)
    }

    /// The smallest remaining key strictly greater than `after`, without consuming entries or
    /// decoding their values. Forward lookups reuse each run's cursor for at most eight skipped
    /// entries before using its index; the combined scan skips at most 72 entries, then reads
    /// the first qualifying entry. Backward lookups use the index directly.
    pub(crate) fn first_key_after(&mut self, after: &K) -> io::Result<Option<K>> {
        use std::ops::Bound::{Excluded, Unbounded};

        let mut first = self.mem.range((Excluded(after), Unbounded)).next().map(|(key, _)| *key);
        for run in &mut self.runs {
            if run.is_empty() || run.last <= *after {
                continue;
            }
            let next_key = run.key_after(after, &mut self.index_buf);
            run.trim();
            if let Some(key) = next_key? {
                first = Some(first.map_or(key, |first| first.min(key)));
            }
        }
        Ok(first)
    }

    /// Writes every entry in memory out as a run of level 0, then merges runs.
    fn spill_mem(&mut self, mut harden: impl FnMut(&mut V) -> io::Result<()>) -> io::Result<()> {
        #[cfg(test)]
        let tree_bytes = Self::tree_capacity_bound(self.mem.len());
        let mem = std::mem::take(&mut self.mem);
        self.mem_bytes = 0;
        let mut writer = RunWriter::new(&self.dir)?;
        for (key, (mut value, _)) in mem {
            harden(&mut value)?;
            self.buf.clear();
            key.encode(&mut self.buf);
            value.encode(&mut self.buf);
            writer.push(&key, &self.buf)?;
            #[cfg(test)]
            {
                self.observe_index_memory(&writer, &[]);
                self.observe_tree_memory(tree_bytes);
            }
        }
        release(&mut self.buf, 2 * QUEUE_BLOCK);
        self.written = self.written.checked_add(writer.file.len).ok_or_else(spill_overflow)?;
        if let Some(run) = writer.finish(0, &self.dir)? {
            self.push_run(run)?;
        }
        self.merge_runs()
    }

    /// Adds a run within the format's level and descriptor limits. These checks cannot reject
    /// valid input before its checked lifetime counter overflows.
    fn push_run(&mut self, run: Run<K>) -> io::Result<()> {
        if run.level as usize >= RUN_LEVELS || self.runs.len() >= MAX_RUNS {
            return Err(spill_overflow());
        }
        self.runs.push(run);
        assert!(self.runs.capacity() <= RUN_CAPACITY, "bounded run descriptors");
        Ok(())
    }

    /// Merges the runs of a level into one of the next level, while some level has
    /// [`MERGE_FAN_IN`] runs; so a key is in few runs, and is rewritten a few times at most.
    fn merge_runs(&mut self) -> io::Result<()> {
        loop {
            let mut levels = [0usize; RUN_LEVELS];
            for run in &self.runs {
                let count = levels.get_mut(run.level as usize).ok_or_else(spill_overflow)?;
                *count += 1;
            }
            let Some(level) = levels.iter().position(|&n| n >= MERGE_FAN_IN) else {
                return Ok(());
            };
            if level + 1 >= RUN_LEVELS {
                return Err(spill_overflow());
            }
            let mut merging = Vec::with_capacity(MERGE_FAN_IN);
            let mut i = 0;
            while i < self.runs.len() && merging.len() < MERGE_FAN_IN {
                if self.runs[i].level as usize == level {
                    merging.push(self.runs.remove(i));
                } else {
                    i += 1;
                }
            }
            let mut writer = RunWriter::new(&self.dir)?;
            let mut heads: BinaryHeap<Reverse<(K, usize)>> =
                BinaryHeap::with_capacity(MERGE_FAN_IN);
            for (i, run) in merging.iter_mut().enumerate() {
                if let Some(key) = run.front_key()? {
                    heads.push(Reverse((key, i)));
                }
            }
            while let Some(Reverse((key, i))) = heads.pop() {
                let run = &mut merging[i];
                let front = run.front;
                let (body, next) = run.entry(front)?;
                writer.push(&key, body)?;
                run.front = next;
                if let Some(key) = run.front_key()? {
                    heads.push(Reverse((key, i)));
                }
                #[cfg(test)]
                {
                    self.observe_index_memory(&writer, &merging);
                    self.observe_tree_memory(0);
                }
            }
            // Retire input data and indexes before admitting the output descriptor.
            #[cfg(test)]
            {
                self.drained_entries_read += merging.iter().map(|r| r.entries_read).sum::<u64>();
            }
            drop(merging);
            if let Some(run) =
                writer.finish(u32::try_from(level + 1).expect("bounded level"), &self.dir)?
            {
                self.push_run(run)?;
            }
        }
    }
}

/// Writes one run.
struct RunWriter<K> {
    file: SpillFile,
    index: SpillFile,
    row: Vec<u8>,
    first: Option<K>,
    last: Option<K>,
    entries: u64,
}

impl<K: FixedKey> RunWriter<K> {
    fn new(dir: &SpillDir) -> io::Result<Self> {
        let (file, index) = dir.create_pair()?;
        Ok(Self {
            file,
            index,
            row: Vec::with_capacity(K::WIDTH + size_of::<u64>() + CHECKSUM),
            first: None,
            last: None,
            entries: 0,
        })
    }

    /// Appends one entry, whose key and value bytes are `body`; keys come in order.
    fn push(&mut self, key: &K, body: &[u8]) -> io::Result<()> {
        debug_assert!(self.last.as_ref().is_none_or(|last| last < key), "keys come in order");
        let entries = self.entries.checked_add(1).ok_or_else(spill_overflow)?;
        let len = u32::try_from(body.len()).map_err(io::Error::other)?;
        self.file.len.checked_add(u64::from(len) + 8).ok_or_else(spill_overflow)?;
        if self.entries.is_multiple_of(INDEX_EVERY) {
            self.row.clear();
            key.encode(&mut self.row);
            assert_eq!(self.row.len(), K::WIDTH, "fixed-width key encoding");
            self.file.len.encode(&mut self.row);
            checksum(&self.row).encode(&mut self.row);
            self.index.len.checked_add(self.row.len() as u64).ok_or_else(spill_overflow)?;
            self.index.append(&self.row)?;
        }
        self.file.append(&len.to_le_bytes())?;
        self.file.append(&checksum(body).to_le_bytes())?;
        self.file.append(body)?;
        self.entries = entries;
        self.first.get_or_insert(*key);
        self.last = Some(*key);
        Ok(())
    }

    /// The run, or `None` if it has no entry. Its bytes are handed to the writer thread.
    fn finish(mut self, level: u32, dir: &SpillDir) -> io::Result<Option<Run<K>>> {
        self.file.seal()?;
        self.index.seal()?;
        let Some(last) = self.last else { return Ok(None) };
        dir.stats().runs.fetch_add(1, Ordering::Relaxed);
        Ok(Some(Run {
            file: self.file,
            index: self.index,
            samples: self.entries.div_ceil(INDEX_EVERY),
            first: self.first.expect("a nonempty run"),
            last,
            front: 0,
            front_cache: None,
            level,
            buf: Vec::new(),
            buf_at: 0,
            seek: None,
            #[cfg(test)]
            entries_read: 0,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::half_mapped::tests::{half_template, pair_template_at};
    use rstest::rstest;

    /// A plain value for the containers' tests: a number and some bytes.
    #[derive(Debug, Clone, PartialEq, Eq)]
    struct Item(u64, Vec<u8>);

    impl Codec for Item {
        fn encode(&self, out: &mut Vec<u8>) {
            (self.0, self.1.clone().into_boxed_slice()).encode(out);
        }
        fn encoded_len(&self) -> usize {
            2 * size_of::<u64>() + self.1.len()
        }
        fn decode(input: &mut &[u8]) -> io::Result<Self> {
            let (n, bytes): (u64, Box<[u8]>) = Codec::decode(input)?;
            Ok(Item(n, bytes.into_vec()))
        }
    }

    impl Weighed for Item {
        fn weight(&self) -> usize {
            size_of::<Self>().saturating_add(self.1.capacity())
        }
    }

    impl DecodedSize for Item {
        fn decoded_bound(encoded: usize) -> usize {
            size_of::<Item>().saturating_add(encoded)
        }
    }

    impl Pieces for Item {
        fn write_pieces(&self, out: &mut PieceWriter<'_>) -> io::Result<()> {
            self.encode(out.out());
            Ok(())
        }
        fn read_pieces(input: &mut PieceReader<'_>) -> io::Result<Self> {
            input.decode()
        }
    }

    /// A value written in many pieces: its items, a piece ended whenever one is full.
    #[derive(Debug, Clone, PartialEq, Eq)]
    struct Many(Vec<Item>);

    impl Weighed for Many {
        fn weight(&self) -> usize {
            self.0.iter().map(Weighed::weight).sum()
        }
    }

    impl Pieces for Many {
        fn write_pieces(&self, out: &mut PieceWriter<'_>) -> io::Result<()> {
            self.0.len().encode(out.out());
            for item in &self.0 {
                item.encode(out.out());
                out.end_piece_if_full()?;
            }
            Ok(())
        }
        fn read_pieces(input: &mut PieceReader<'_>) -> io::Result<Self> {
            let len: usize = input.decode()?;
            (0..len).map(|_| input.decode()).collect::<io::Result<_>>().map(Many)
        }
    }

    fn item(n: u64) -> Item {
        Item(n, vec![u8::try_from(n % 251).unwrap(); usize::try_from(n % 37).unwrap()])
    }

    fn dir() -> SpillDir {
        SpillDir::new(Vec::new())
    }

    #[rstest]
    #[case::span(false, false, false)]
    #[case::files(false, true, false)]
    #[case::reverse_files(true, true, false)]
    #[case::short_first(false, true, true)]
    fn batch_error_is_the_first_logical_failure(
        #[case] reverse_files: bool,
        #[case] separate_files: bool,
        #[case] short_first: bool,
    ) {
        let mut spill = RecordSpill::new(dir(), 0);
        spill.use_production_read_layout();
        if separate_files {
            spill.roll_each_record();
        }
        let mut parked = Vec::new();
        for damaged in if reverse_files { [false, true] } else { [true, false] } {
            parked.push((damaged, spill.park(Item(u64::from(damaged), vec![7; 128])).unwrap()));
        }
        for (damaged, value) in &parked {
            if *damaged {
                spill.corrupt_parked(value);
            } else {
                spill.truncate_parked(value);
            }
        }
        parked.sort_by_key(|(damaged, _)| *damaged == short_first);
        let error =
            spill.take_all(parked.into_iter().map(|(_, value)| value).collect()).unwrap_err();
        let expected = if short_first { cut_short() } else { damaged() };
        assert_eq!((error.kind(), error.to_string()), (expected.kind(), expected.to_string()));
    }

    #[rstest]
    #[case::cleanup_first(false)]
    #[case::decode_first(true)]
    fn cleanup_failure_has_its_logical_position(#[case] bad_first: bool) {
        let mut spill = RecordSpill::new(dir(), 0);
        spill.roll_each_record();
        let bad = spill.park(item(1)).unwrap();
        let good = spill.park(item(2)).unwrap();
        spill.corrupt_parked(&bad);
        let Parked::Disk(extent) = &good else { panic!("disk") };
        spill.files.get_mut(&extent.file).unwrap().file.clear_once_error = Some(13);
        let requests = if bad_first { vec![bad, good] } else { vec![good, bad] };
        let error = spill.take_all(requests).unwrap_err();
        let expected = if bad_first { damaged() } else { io::Error::from_raw_os_error(13) };
        assert_eq!(
            (error.kind(), error.to_string(), error.raw_os_error()),
            (expected.kind(), expected.to_string(), expected.raw_os_error())
        );
    }

    #[test]
    fn a_transient_span_failure_cannot_turn_into_success() {
        let mut spill = RecordSpill::new(dir(), 0);
        spill.use_production_read_layout();
        let a = spill.park(item(1)).unwrap();
        let b = spill.park(item(2)).unwrap();
        let Parked::Disk(extent) = &a else { panic!("disk") };
        spill.files.get_mut(&extent.file).unwrap().file.read_once_error = Some(13);
        let error = spill.take_all(vec![a, b]).unwrap_err();
        assert_eq!(error.raw_os_error(), Some(13));
    }

    #[rstest]
    #[case::first_span(&[1, 2], &[1, 2], 0, true)]
    #[case::reversed_files(&[2, 1], &[1, 2], 0, true)]
    #[case::earlier_good_request(&[1, 0, 2], &[0, 1, 2], 1, true)]
    #[case::earlier_good_file(&[0, 1, 2], &[0, 1, 2], 1, true)]
    #[case::earlier_damage(&[1, 2], &[2, 1], 0, false)]
    #[case::good_then_earlier_damage(&[1, 0, 2], &[0, 2, 1], 1, false)]
    fn transient_span_error_keeps_its_logical_position(
        #[case] physical: &[u64],
        #[case] logical: &[u64],
        #[case] prefix_len: usize,
        #[case] permission: bool,
    ) {
        let mut spill = RecordSpill::new(dir(), 0);
        spill.use_production_read_layout();
        spill.roll_each_record();
        let mut parked = BTreeMap::new();
        for &id in physical {
            parked.insert(id, spill.park(item(id)).unwrap());
        }
        spill.corrupt_parked(&parked[&2]);
        spill.fail_next_parked_read(&parked[&1], 13);
        let requests = logical.iter().map(|id| parked.remove(id).unwrap()).collect();
        let (prefix, terminal) = spill.take_prefix(requests).into_parts();
        assert_eq!(prefix.iter().map(|value| value.0).collect::<Vec<_>>(), logical[..prefix_len]);
        let error = terminal.unwrap().into_io_error();
        let expected = if permission { io::Error::from_raw_os_error(13) } else { damaged() };
        assert_eq!(
            (error.kind(), error.to_string(), error.raw_os_error()),
            (expected.kind(), expected.to_string(), expected.raw_os_error())
        );
    }

    #[rstest]
    #[case::transient_with_interleaved_damage(false, true, true, 0, 0)]
    #[case::transient_reversed_members(true, true, true, 0, 0)]
    #[case::transient_with_valid_outside(false, true, false, 0, 0)]
    #[case::transient_reversed_valid_outside(true, true, false, 0, 0)]
    #[case::persistent_with_earlier_outside_damage(false, false, true, 1, 1)]
    #[case::persistent_with_valid_outside(false, false, false, 2, 2)]
    #[case::persistent_first_logical_member(true, false, true, 0, 2)]
    #[case::persistent_reversed_valid_outside(true, false, false, 0, 2)]
    fn combined_span_diagnosis_stays_with_its_members(
        #[case] reverse: bool,
        #[case] transient: bool,
        #[case] outside_bad: bool,
        #[case] prefix_len: usize,
        #[case] error_id: u8,
    ) {
        let mut spill = RecordSpill::new(dir(), 0);
        spill.use_production_read_layout();
        let mut parked = BTreeMap::new();
        let members = if reverse { [2, 0] } else { [0, 2] };
        for id in members {
            parked.insert(id, spill.park(item(id)).unwrap());
        }
        spill.roll_each_record();
        parked.insert(1, spill.park(item(1)).unwrap());
        if outside_bad {
            spill.corrupt_parked(&parked[&1]);
        }
        if transient {
            spill.fail_next_parked_read(&parked[&0], 13);
        } else {
            spill.truncate_parked(&parked[&members[1]]);
        }
        let requests = (0..3).map(|id| parked.remove(&id).unwrap()).collect();
        let (prefix, terminal) = spill.take_prefix(requests).into_parts();
        assert_eq!(
            prefix.iter().map(|value| value.0).collect::<Vec<_>>(),
            (0..u64::try_from(prefix_len).unwrap()).collect::<Vec<_>>()
        );
        let error = terminal.unwrap().into_io_error();
        let expected = match error_id {
            0 => io::Error::from_raw_os_error(13),
            1 => damaged(),
            _ => cut_short(),
        };
        assert_eq!(
            (error.kind(), error.to_string(), error.raw_os_error()),
            (expected.kind(), expected.to_string(), expected.raw_os_error())
        );
    }

    #[test]
    fn writer_terminal_shares_the_first_diagnostic_until_consumed() {
        let mut spill = RecordSpill::new(dir(), 0);
        spill.roll_each_record();
        let bad = spill.park(item(1)).unwrap();
        let good = spill.park(item(2)).unwrap();
        let b = bad.owned_bound() + good.owned_bound();
        let message = "first writer diagnostic ".repeat(4096);
        spill.fail_parked_reads(&bad, &message);
        let Parked::Disk(extent) = &bad else { panic!("disk") };
        let file = extent.file;
        let shared = Arc::clone(&spill.files[&file].file.shared);
        let (prefix, terminal) = spill.take_prefix(vec![good, bad]).into_parts();
        assert_eq!(prefix, vec![item(2)]);
        let terminal = terminal.expect("a terminal failure");
        let ReadFailure::Writer(owner) = &terminal.0 else { panic!("a shared diagnostic") };
        assert!(Arc::ptr_eq(owner, &shared));
        assert!(shared.state.try_lock().is_some(), "no lock across consumer actions");
        let bound = b
            + decoded_vec_bytes::<Parked<Item>>(2)
            + decoded_vec_bytes::<Option<Item>>(2)
            + decoded_vec_bytes::<(Extent, usize)>(2)
            + 2 * decoded_vec_bytes::<Item>(2)
            + 2 * (size_of::<RecordReadError>() + size_of::<[usize; 8]>() + 128);
        assert!(spill.take_peak_owned <= bound);
        assert!(message.len() > bound, "the diagnostic is not a new cloned batch allocation");
        let clear_error = spill.files.get_mut(&file).unwrap().file.clear_deferred().unwrap_err();
        assert!(matches!(clear_error.0, ReadFailure::Writer(_)));
        shared.fail((io::ErrorKind::Other, "replacement diagnostic".to_owned()));
        shared.state.lock().generation += 1;
        spill.files.clear();
        drop(prefix);
        let error = terminal.into_io_error();
        assert_eq!(error.kind(), io::ErrorKind::PermissionDenied);
        assert_eq!(error.to_string(), message);
    }

    #[rstest]
    #[case::truncated(truncated)]
    #[case::past_end(past_end)]
    #[case::damaged(damaged)]
    #[case::cut_short(cut_short)]
    #[case::stopped(|| { let (kind, text) = writer_stopped(); io::Error::new(kind, text) })]
    #[case::length(|| io::Error::new(io::ErrorKind::InvalidData,
        "a half-mapped join value was not encoded at its length"))]
    fn immediate_readback_diagnostics_fit_the_static_reserve(#[case] make: fn() -> io::Error) {
        let error = make();
        assert!(error.to_string().len() <= 128);
        let expected = (error.kind(), error.to_string(), error.raw_os_error());
        let returned = RecordReadError::from(error).into_io_error();
        assert_eq!((returned.kind(), returned.to_string(), returned.raw_os_error()), expected);
    }

    /// Every field of a template, records byte for byte, compared.
    fn fields(t: &Template) -> impl PartialEq + std::fmt::Debug + use<> {
        let records: Vec<Vec<u8>> = t.records().iter().map(|r| r.as_ref().to_vec()).collect();
        (
            records,
            (t.r1, t.r2, t.r1_supplementals, t.r2_supplementals),
            (t.r1_secondaries, t.r2_secondaries, t.mi, t.cached_umi_position),
        )
    }

    #[rstest]
    #[case::grown_record_vector(2731, 0, 0)]
    #[case::empty(0, 0, 0)]
    #[case::single(1, 0, 0)]
    #[case::many(32, 0, 0)]
    #[case::record_bytes(4, 100_000, 0)]
    #[case::source_spare(4, 1024, 1_000_000)]
    fn parked_template_bound_covers_decoded_capacity(
        #[case] count: usize,
        #[case] bytes: usize,
        #[case] spare: usize,
        #[values(0, usize::MAX)] budget: usize,
        #[values(false, true)] harden: bool,
    ) {
        let mut template = Template::new();
        template.records = (0..count)
            .map(|i| {
                let mut record = vec![u8::try_from(i % 251).unwrap(); bytes];
                record.reserve(spare);
                RawRecord::from(record)
            })
            .collect();
        template.records.reserve(spare / size_of::<RawRecord>());
        let expected = fields(&template);
        let source = template.weight();
        let mut spill = RecordSpill::new(dir(), budget);
        let mut parked = spill.park(template).unwrap();
        let memory_bound = parked.owned_bound();
        if !parked.is_on_disk() {
            assert_eq!(memory_bound, source);
        }
        if harden {
            spill.harden(&mut parked).unwrap();
        }
        let bound = parked.owned_bound();
        if parked.is_on_disk() {
            let mut bytes = Vec::new();
            parked.encode(&mut bytes);
            parked = decode_whole(&bytes).unwrap();
            assert_eq!(parked.owned_bound(), bound);
        }
        let decoded = spill.take(parked).unwrap();
        let actual = size_of::<Template>()
            + decoded.records.capacity() * size_of::<RawRecord>()
            + decoded.records.iter().map(RawRecord::capacity).sum::<usize>();
        assert_eq!(fields(&decoded), expected);
        assert!(bound >= actual, "bound={bound} actual={actual}");
    }

    #[rstest]
    #[case::largest_extent(u64::MAX)]
    #[case::large_extent(u64::MAX / 2)]
    fn parked_template_bound_saturates(#[case] len: u64) {
        let parked = Parked::<Template>::Disk(Extent { file: 0, offset: 0, len });
        assert_eq!(parked.owned_bound(), usize::MAX);
    }

    #[rstest]
    #[case::empty(&[], 0)]
    #[case::populated(&[1, 7, 2, 0], 4)]
    #[case::reserved_capacity(&[1, 7, 2, 0], 4096)]
    fn a_memory_parked_item_bound_covers_retained_capacity(
        #[case] payload: &[u8],
        #[case] capacity: usize,
    ) {
        let mut bytes = Vec::with_capacity(capacity);
        bytes.extend_from_slice(payload);
        let value = Item(7, bytes);
        let actual = size_of::<Item>() + value.1.capacity();
        let expected = value.clone();
        let mut spill = RecordSpill::new(dir(), usize::MAX);
        let parked = spill.park(value).unwrap();
        assert!(!parked.is_on_disk());
        let bound = parked.owned_bound();
        let taken = spill.take(parked).unwrap();
        assert_eq!(taken, expected);
        assert_eq!(size_of::<Item>() + taken.1.capacity(), actual);
        assert_eq!(spill.mem_bytes, 0);
        assert!(bound >= actual, "bound={bound} actual={actual}");
    }

    /// A template written to disk and read back is the same, field for field and byte for byte.
    #[rstest]
    #[case::half_mapped(half_template("h", Some("ACGT-TTGA"), 500, true, true))]
    #[case::pair(pair_template_at("p", "AAA-CCC", MoleculeId::PairedB(9), 101, 400))]
    #[case::no_umi(half_template("n", None, 7, false, false))]
    fn a_template_round_trips(#[case] mut template: Template) {
        template.cached_umi_position = Some((17, 3));
        let mut spill = RecordSpill::new(dir(), 0);
        let parked = spill.park(template.clone()).unwrap();
        assert!(parked.is_on_disk());
        assert_eq!(fields(&spill.take(parked).unwrap()), fields(&template));
    }

    /// The absent tag of a held template is written as no bytes and read back without consuming
    /// any, so a held template's persisted bytes are those of its other fields alone.
    #[rstest]
    #[case::empty_input(&[])]
    #[case::bytes_follow(&[7, 8, 9])]
    fn an_absent_tag_takes_no_bytes(#[case] following: &[u8]) {
        let mut out = Vec::new();
        NoTag.encode(&mut out);
        assert!(out.is_empty());
        assert_eq!(NoTag.encoded_len(), 0);
        let mut input = following;
        assert_eq!(NoTag::decode(&mut input).unwrap(), NoTag);
        assert_eq!(input, following);
    }

    #[rstest]
    #[case::none(0, vec![])]
    #[case::one(1, vec![0])]
    #[case::small(3, vec![0, 1, 2])]
    #[case::all(usize::MAX, (0..16).collect())]
    fn ordered_prefix_inspection_preserves_physical_entries(
        #[case] max: usize,
        #[case] expected: Vec<u64>,
        #[values(0, usize::MAX)] budget: usize,
    ) {
        let mut sorted = SortedSpill::new(dir(), budget);
        for key in (0..16).rev() {
            sorted
                .insert(key, Item(key, vec![u8::try_from(key).unwrap(); 10]), |_| Ok(()))
                .unwrap();
        }
        let mut got = Vec::new();
        sorted
            .try_visit_prefix(max, |key, item| {
                assert_eq!(item.0, *key);
                assert_eq!(item.1, vec![u8::try_from(*key).unwrap(); 10]);
                got.push(*key);
                Ok(true)
            })
            .unwrap();
        assert_eq!(got, expected);
        assert!(!sorted.is_empty());
        assert_eq!(sorted.first_key().unwrap(), Some(0));
        let mut stopped = Vec::new();
        let error = sorted
            .try_visit_prefix(16, |key, _| {
                stopped.push(*key);
                if *key == 1 { Err(io::Error::other("visitor stopped")) } else { Ok(true) }
            })
            .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::Other);
        assert_eq!(stopped, [0, 1]);
        assert_eq!(sorted.first_key().unwrap(), Some(0));
        let actual = sorted.pop_while(|_| true, 3).unwrap();
        assert_eq!(actual.iter().map(|(key, _)| *key).collect::<Vec<_>>(), [0, 1, 2]);
    }

    struct UnusedValue(Vec<u8>);
    impl Codec for UnusedValue {
        fn encode(&self, out: &mut Vec<u8>) {
            self.0.encode(out);
        }
        fn encoded_len(&self) -> usize {
            self.0.encoded_len()
        }
        fn decode(_: &mut &[u8]) -> io::Result<Self> {
            Err(io::Error::other("unused value decoded"))
        }
    }
    impl Weighed for UnusedValue {
        fn weight(&self) -> usize {
            size_of::<Self>() + self.0.capacity()
        }
    }

    #[test]
    fn key_only_retirement_discards_without_decoding_values() {
        let mut sorted = SortedSpill::new(dir(), 0);
        for key in 0..5u64 {
            sorted.insert(key, UnusedValue(vec![7; 4096]), |_| Ok(())).unwrap();
        }
        assert_eq!(sorted.discard_while(|key| *key < 4, 2).unwrap(), 2);
        assert_eq!(sorted.first_key().unwrap(), Some(2));
        assert_eq!(sorted.discard_while(|key| *key < 4, 64).unwrap(), 2);
        assert_eq!(sorted.first_key().unwrap(), Some(4));
        assert!(
            sorted.pop_while(|_| true, 1).is_err(),
            "the payload decoder really rejects these values"
        );
    }

    #[test]
    fn key_only_retirement_still_checks_frame_integrity() {
        let mut sorted = SortedSpill::new(dir(), 0);
        sorted.insert(0u64, Item(1, vec![3; 1024]), |_| Ok(())).unwrap();
        sorted.corrupt_run_data();
        assert_eq!(
            sorted.discard_while(|_| true, 64).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
    }

    impl<T> Parked<T> {
        pub(crate) fn saturate_owned_bound(&mut self) {
            let Parked::Disk(extent) = self else { panic!("a disk payload") };
            extent.len = u64::MAX;
        }
    }

    impl RecordSpill {
        pub(crate) fn charged(&self) -> usize {
            self.charged
        }

        pub(crate) fn use_production_read_layout(&mut self) {
            self.take_span = PRODUCTION_QUEUE_BLOCK as u64;
            self.roll_bytes = PRODUCTION_ROLL_BYTES;
        }

        pub(crate) fn corrupt_parked<T>(&mut self, parked: &Parked<T>) {
            let Parked::Disk(extent) = parked else { panic!("a disk payload") };
            Damage::Flip.apply(&mut self.files.get_mut(&extent.file).unwrap().file, extent.offset);
        }

        pub(crate) fn truncate_parked<T>(&mut self, parked: &Parked<T>) {
            let Parked::Disk(extent) = parked else { panic!("a disk payload") };
            Damage::ShortFile
                .apply(&mut self.files.get_mut(&extent.file).unwrap().file, extent.offset);
        }

        pub(crate) fn roll_each_record(&mut self) {
            self.roll_bytes = 0;
        }

        pub(crate) fn fail_next_parked_read<T>(&mut self, parked: &Parked<T>, errno: i32) {
            let Parked::Disk(extent) = parked else { panic!("a disk payload") };
            self.files.get_mut(&extent.file).unwrap().file.read_once_error = Some(errno);
        }

        pub(crate) fn fail_parked_reads<T>(&self, parked: &Parked<T>, message: &str) {
            let Parked::Disk(extent) = parked else { panic!("a disk payload") };
            self.files[&extent.file]
                .file
                .shared
                .fail((io::ErrorKind::PermissionDenied, message.to_owned()));
        }

        pub(crate) fn memory_budget(&self) -> usize {
            self.budget
        }
    }

    impl<K: FixedKey, V: Codec + Weighed> SortedSpill<K, V> {
        pub(crate) fn set_run_floor(&mut self, bytes: usize) {
            self.min_run = bytes;
        }

        /// A capacity bound, not allocator RSS: one complete internal node per entry, plus
        /// a possibly retained empty root. Rust's `BTreeMap` does not expose node allocations.
        pub(super) fn tree_capacity_bound(entries: usize) -> usize {
            (entries + 1) * (sorted_node_bound::<K, V>())
        }

        pub(crate) fn resident_tree_bytes(&self) -> usize {
            Self::tree_capacity_bound(self.mem.len())
        }

        pub(crate) fn peak_tree_bytes(&self) -> usize {
            self.peak_tree_bytes
        }

        pub(crate) fn merge_width(&self) -> usize {
            self.peak_merge_inputs
        }

        pub(crate) fn memory_budget(&self) -> usize {
            self.budget
        }

        pub(crate) fn observe_lookup_memory(&mut self) {
            self.observe_tree_memory(0);
        }

        pub(crate) fn corrupt_run_data(&mut self) {
            let run = self.runs.first_mut().expect("a spilled run");
            Damage::Flip.apply(&mut run.file, 8);
            run.buf.clear();
        }

        pub(crate) fn exhaust_entry_count(&mut self) {
            self.inserted = u64::MAX;
        }

        pub(crate) fn fail_run_reads(&mut self, message: &str) {
            assert!(!self.runs.is_empty());
            for run in &self.runs {
                run.file.shared.fail((io::ErrorKind::Other, message.into()));
            }
        }

        pub(crate) fn entries_read(&self) -> u64 {
            self.drained_entries_read + self.runs.iter().map(|r| r.entries_read).sum::<u64>()
        }

        pub(crate) fn candidate_capacity_bound(
            budget: usize,
            floor: usize,
            file_buffer: usize,
        ) -> usize {
            let entry = sorted_node_bound::<K, V>();
            // Admission includes a complete node charge per event and flushes after insertion.
            budget.max(floor)
                + 3 * entry
                + (RUN_CAPACITY + MERGE_FAN_IN + 1) * size_of::<Run<K>>()
                + RUN_CAPACITY * size_of::<(K, Source)>()
                + (MAX_RUNS + 1) * 2 * READ_AHEAD
                + 4 * file_buffer.max(K::WIDTH + 12)
                + 2 * (K::WIDTH + 12)
                + 2 * (1 << 18)
        }

        pub(super) fn observe_tree_memory(&mut self, external_tree: usize) {
            let tree = self.resident_tree_bytes() + external_tree;
            self.peak_tree_bytes = self.peak_tree_bytes.max(tree);
        }

        pub(super) fn observe_index_memory(&mut self, writer: &RunWriter<K>, merging: &[Run<K>]) {
            let retained: usize = self
                .runs
                .iter()
                .chain(merging)
                .map(|run| {
                    assert!(run.index.staged.is_empty());
                    assert!(run.index.pending.is_empty());
                    run.index.staged.capacity()
                })
                .sum();
            let bytes = self.index_buf.capacity()
                + writer.row.capacity()
                + writer.index.peak_staged
                + retained;
            self.peak_index_bytes = self.peak_index_bytes.max(bytes);
            self.peak_merge_inputs = self.peak_merge_inputs.max(merging.len());
            let width = K::WIDTH + size_of::<u64>() + CHECKSUM;
            assert!(bytes <= 2 * width + 2 * SPILL_FILE_BUFFER.max(width));
            assert!(self.runs.len() + merging.len() <= MAX_RUNS);
            assert!(merging.len() <= MERGE_FAN_IN);
            assert!(self.runs.capacity() <= RUN_CAPACITY);
        }
    }

    #[rstest]
    #[case::memory(usize::MAX)]
    #[case::disk(0)]
    fn fallible_range_visitors_stop_and_can_be_retried(#[case] budget: usize) {
        let mut map = SortedSpill::new(dir(), budget);
        map.set_run_floor(0);
        for i in 0..80 {
            map.insert(i, item(i), |_| Ok(())).unwrap();
        }
        let mut visited = 0;
        let error = map
            .try_visit_range(&10, &70, |_, _| {
                visited += 1;
                Err(io::Error::other("visitor failed"))
            })
            .unwrap_err();
        assert_eq!(error.to_string(), "visitor failed");
        assert_eq!(visited, 1);
        let mut actual = Vec::new();
        map.visit_range(&10, &70, |key, value| actual.push((*key, value.clone()))).unwrap();
        actual.sort_by_key(|(key, _)| *key);
        let expected: Vec<_> = (10..=70).map(|key| (key, item(key))).collect();
        assert_eq!(actual, expected);
    }

    /// A value whose weight is exactly the budget is parked in memory, unless bytes are charged
    /// beside it: then it is parked on disk, and once the charge is released the next one is in
    /// memory again.
    #[rstest]
    #[case::no_charge(0, false)]
    #[case::one_byte(1, true)]
    #[case::the_whole_budget(64, true)]
    fn a_charge_makes_the_next_park_spill(#[case] charge: usize, #[case] on_disk: bool) {
        let weight = item(9).weight();
        let mut spill = RecordSpill::new(dir(), weight);
        spill.charge(charge);
        let parked = spill.park(item(9)).unwrap();
        assert_eq!(parked.is_on_disk(), on_disk);
        assert_eq!(spill.take(parked).unwrap(), item(9));
        spill.release(charge);
        assert!(!spill.park(item(9)).unwrap().is_on_disk(), "in memory once released");
    }

    /// Values within the budget stay in memory, the rest go to disk; each comes back as it was,
    /// in any order, and the file is emptied once nothing on it is still needed.
    #[test]
    fn parked_values_come_back_and_the_file_is_emptied() {
        // The first three payloads use 0, 1 and 2 bytes, leaving one byte of the budget.
        let budget = 3 * size_of::<Item>() + 4;
        let mut spill = RecordSpill::new(dir(), budget);
        let mut parked: Vec<(u64, Parked<Item>)> =
            (0..50).map(|n| (n, spill.park(item(n)).unwrap())).collect();
        let in_memory: Vec<_> =
            parked.iter().filter(|(_, p)| !p.is_on_disk()).map(|(n, _)| *n).collect();
        assert_eq!(in_memory, [0, 1, 2]);
        assert_eq!(spill.mem_bytes, budget - 1);
        // Move one in memory to disk too.
        let index = parked.iter().position(|(_, p)| !p.is_on_disk()).unwrap();
        spill.harden(&mut parked[index].1).unwrap();
        assert!(parked[index].1.is_on_disk());
        parked.reverse();
        for (n, p) in parked {
            assert_eq!(spill.take(p).unwrap(), item(n));
        }
        assert_eq!(spill.mem_bytes, 0);
        assert_eq!(spill.files.len(), 1, "only the newest file is kept");
        assert!(spill.files.values().all(|p| p.live == 0 && p.file.len == 0), "it is emptied");
        assert!(dir().counts() == SpillCounts::default(), "each directory counts its own");
    }

    /// Values parked past [`ROLL_BYTES`] go to new files, and a file is deleted once its last
    /// value is taken back, while values in newer files are still parked; so the files hold
    /// about what is still parked, not everything ever parked.
    #[test]
    fn parked_values_roll_over_to_new_files() {
        let dir = dir();
        let mut spill = RecordSpill::new(dir.clone(), 0);
        let mut parked: VecDeque<(u64, Parked<Item>)> = VecDeque::new();
        // A window of 20 parked values slides over 2000.
        for n in 0..2000u64 {
            parked.push_back((n, spill.park(item(n)).unwrap()));
            if parked.len() > 20 {
                let (n, p) = parked.pop_front().unwrap();
                assert_eq!(spill.take(p).unwrap(), item(n));
            }
        }
        let counts = dir.counts();
        assert!(spill.next_file > 10, "files rolled over: {}", spill.next_file);
        assert!(spill.files.len() <= 4, "old files are deleted: {}", spill.files.len());
        assert!(
            counts.peak_bytes * 20 < counts.bytes,
            "the files held at most {} of {} bytes at once",
            counts.peak_bytes,
            counts.bytes
        );
        for (n, p) in parked {
            assert_eq!(spill.take(p).unwrap(), item(n));
        }
        assert_eq!(spill.files.len(), 1);
        assert_eq!(dir.counts().peak_bytes, counts.peak_bytes);
    }

    fn length_matches<T: Codec>(value: &T) -> (usize, usize) {
        (value.encoded_len(), encoded(value, |n| n).len())
    }

    /// A value's encoded length, which the writer thread is told before it encodes the value,
    /// is the number of bytes it encodes to.
    #[rstest]
    #[case::number(length_matches(&7u32))]
    #[case::flag(length_matches(&true))]
    #[case::list(length_matches(&vec![1u64, 2, 3]))]
    #[case::nothing(length_matches(&Option::<u64>::None))]
    #[case::something(length_matches(&Some((1u8, 2i32))))]
    #[case::bytes(length_matches(&Box::<[u8]>::from(&[7u8; 10][..])))]
    #[case::molecule(length_matches(&MoleculeId::PairedA(4)))]
    #[case::key(length_matches(&GroupKey::paired(0, 5, 0, 1, 9, 1, 2, 3, 4)))]
    #[case::half_mapped_template(length_matches(&{
        let mut t = half_template("h", Some("ACGT-TTGA"), 500, true, true);
        t.cached_umi_position = Some((17, 3));
        t
    }))]
    #[case::pair(length_matches(
        &pair_template_at("p", "AAA-CCC", MoleculeId::PairedB(9), 101, 400),
    ))]
    #[case::item(length_matches(&item(30)))]
    #[case::half_mapped_end(length_matches(&HalfMapped {
        lane: (3, 7),
        contig: 2,
        pos: 1500,
        reverse: true,
        is_r2: false,
        umi: Box::from(&b"ACGTTTGA"[..]),
    }))]
    #[case::end_entries(length_matches(&crate::half_mapped::EndEntries {
        entries: vec![
            (false, true, Box::from(&b"AAC"[..]), 4, 1),
            (true, false, Box::from(&b""[..]), 9, 0),
        ],
    }))]
    #[case::parked_on_disk(length_matches(
        &Parked::<Item>::Disk(Extent { file: 2, offset: 40, len: 9 }),
    ))]
    fn an_encoded_length_is_the_bytes_encoded(#[case] lengths: (usize, usize)) {
        assert_eq!(lengths.0, lengths.1);
    }

    /// A value the writer thread fails to write, or panics on, fails the next read of its file
    /// and the next hand-over, rather than leaving them waiting.
    #[rstest]
    #[case::encoded_short(false)]
    #[case::encoder_panics(true)]
    fn a_failed_write_surfaces_at_the_next_read(#[case] panics: bool) {
        let dir = dir();
        let mut file = dir.create().unwrap();
        let encode: Encode = if panics {
            Box::new(|_: &mut Vec<u8>| panic!("an encoder that fails"))
        } else {
            Box::new(|out: &mut Vec<u8>| out.push(1))
        };
        file.append_encoded(4, 0, encode).unwrap();
        let (sender, receiver) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let mut buf = Vec::new();
            let read = file.read(0, 4, &mut buf).is_err();
            let next = file.append_encoded(1, 0, Box::new(|out: &mut Vec<u8>| out.push(2)));
            let handed = next.and_then(|()| file.sync()).is_err();
            let _ = sender.send((read, handed));
        });
        let failed = receiver.recv_timeout(std::time::Duration::from_secs(30));
        assert_eq!(failed, Ok((true, true)), "the read and the next hand-over fail");
    }

    /// A file emptied before what was handed over is written reads back only what is appended
    /// after, whether bytes or values to encode.
    #[rstest]
    #[case::bytes(false)]
    #[case::values(true)]
    fn a_file_emptied_before_it_is_written_holds_what_follows(#[case] values: bool) {
        let dir = dir();
        let mut file = dir.create().unwrap();
        let append = |file: &mut SpillFile, byte: u8| {
            if values {
                file.append_encoded(7, 0, Box::new(move |out: &mut Vec<u8>| out.extend([byte; 7])))
            } else {
                file.append(&[byte; 7])
            }
        };
        for byte in 0..50 {
            append(&mut file, byte).unwrap();
        }
        file.clear().unwrap();
        for byte in 100..105 {
            append(&mut file, byte).unwrap();
        }
        file.sync().unwrap();
        let mut buf = Vec::new();
        file.read(0, 35, &mut buf).unwrap();
        assert_eq!(buf, (100..105).flat_map(|byte| [byte; 7]).collect::<Vec<u8>>());
        assert!(file.read(35, 1, &mut Vec::new()).is_err(), "nothing past what follows");
    }

    /// Lookups by key range find what an ordered map would, whether they move forward, follow or
    /// pass entries taken from the front, or go back, at any run size.
    #[rstest]
    #[case::runs_of_one_entry(1)]
    #[case::small_runs(200)]
    #[case::large_runs(4_096)]
    fn range_lookups_find_what_a_map_would(#[case] min_run: usize) {
        let dir = dir();
        let mut map: SortedSpill<(u32, u64), Item> = SortedSpill::new(dir, 0);
        map.min_run = min_run;
        let mut oracle = BTreeMap::new();
        for i in 0..600u64 {
            let key = (u32::try_from(i * 7919 % 211).unwrap(), i);
            map.insert(key, item(i), |_| Ok(())).unwrap();
            oracle.insert(key, i);
        }
        let check = |map: &mut SortedSpill<(u32, u64), Item>,
                     oracle: &BTreeMap<(u32, u64), u64>,
                     lo: u32,
                     hi: u32| {
            let (lo, hi) = ((lo, 0), (hi, u64::MAX));
            let mut got = Vec::new();
            map.visit_range(&lo, &hi, |key, value| got.push((*key, value.clone()))).unwrap();
            got.sort_unstable_by_key(|(key, _)| *key);
            let want: Vec<_> = oracle.range(lo..=hi).map(|(key, &i)| (*key, item(i))).collect();
            assert_eq!(got, want, "{lo:?}..={hi:?}");
        };
        // Forward, taking entries from the front between lookups: some behind where the lookups
        // stopped, some past it.
        for step in 0..20u32 {
            check(&mut map, &oracle, step * 10, step * 10 + 15);
            let front = if step % 2 == 0 { 6 * step } else { 13 * step };
            for (key, _) in map.pop_while(|key| key.0 < front, usize::MAX).unwrap() {
                oracle.remove(&key);
            }
        }
        // Back again.
        for step in (0..22u32).rev() {
            check(&mut map, &oracle, step * 10, step * 10 + 4);
        }
    }

    #[rstest]
    #[case::forward(0, vec![0, 100, 200, 600], vec![Some(2), Some(102), Some(202), None])]
    #[case::backward(0, vec![600, 201, 100, 0], vec![None, Some(202), Some(102), Some(2)])]
    #[case::consumed_front(
        150, vec![0, 100, 301, 600], vec![Some(302), Some(302), Some(302), None]
    )]
    fn first_key_after_skips_reserved_and_consumed_entries(
        #[case] consumed: usize,
        #[case] queries: Vec<u64>,
        #[case] expected: Vec<Option<u64>>,
        #[values(0, usize::MAX)] budget: usize,
    ) {
        let mut map: SortedSpill<u64, Item> = SortedSpill::new(dir(), budget);
        map.min_run = 200;
        for i in (1..=300).rev() {
            map.insert(i * 2, item(i), |_| Ok(())).unwrap();
        }
        // Leave a range-seek cache beyond the front, then consume entries past it.
        map.visit_range(&100, &200, |_, _| ()).unwrap();
        map.pop_while(|_| true, consumed).unwrap();
        let actual: Vec<_> = queries.iter().map(|q| map.first_key_after(q).unwrap()).collect();
        assert_eq!(actual, expected);
        assert_eq!(map.pop_while(|_| true, usize::MAX).unwrap().len(), 300 - consumed);
    }

    /// Values taken back together come back in the order asked for, whatever order they were
    /// parked in and whether in memory or on disk; those written near each other are read with
    /// fewer reads than values, and a file is deleted (or the newest emptied) once its last value
    /// is taken.
    #[rstest]
    #[case::in_the_order_parked(0, |n: u64| n, 0)]
    #[case::reversed(0, |n: u64| 39 - n, 0)]
    #[case::interleaved(0, |n: u64| (n % 2) * 20 + n / 2, 0)]
    #[case::some_in_memory(4 * size_of::<Item>() + 22, |n: u64| (n * 7) % 40, 4)]
    fn values_taken_together_come_back_in_the_order_asked(
        #[case] budget: usize,
        #[case] order: fn(u64) -> u64,
        #[case] in_memory: usize,
    ) {
        let dir = dir();
        let mut spill = RecordSpill::new(dir.clone(), budget);
        let mut parked: Vec<Option<Parked<Item>>> =
            (0..40u64).map(|n| Some(spill.park(item(n)).unwrap())).collect();
        assert_eq!(parked.iter().filter(|p| !p.as_ref().unwrap().is_on_disk()).count(), in_memory);
        let wanted: Vec<u64> = (0..40).map(order).collect();
        let asked =
            wanted.iter().map(|&n| parked[usize::try_from(n).unwrap()].take().unwrap()).collect();
        let got = spill.take_all(asked).unwrap();
        assert_eq!(got, wanted.iter().map(|&n| item(n)).collect::<Vec<_>>());
        assert!(spill.files.values().all(|p| p.live == 0 && p.file.len == 0), "it is emptied");
        assert_eq!(spill.mem_bytes, 0);
    }

    #[rstest]
    #[case::entries_512(512)]
    #[case::entries_4096(4_096)]
    fn sparse_index_capacity_is_independent_of_entry_count(#[case] entries: u64) {
        let mut map: SortedSpill<u64, Item> = SortedSpill::new(dir(), 0);
        map.min_run = 128;
        let mut peak = 0;
        for i in 0..entries {
            map.insert(i, item(i), |_| Ok(())).unwrap();
            peak = peak.max(map.peak_index_bytes);
            assert!(map.runs.capacity() <= RUN_CAPACITY);
            assert!(map.runs.len() <= MAX_RUNS);
        }
        map.spill_mem(|_| Ok(())).unwrap();
        let samples: u64 = map.runs.iter().map(|r| r.samples).sum();
        assert!(peak <= 128, "index capacity grows with input: {peak}");
        assert!(samples >= entries.div_ceil(INDEX_EVERY));
        assert_eq!(map.peak_merge_inputs, MERGE_FAN_IN);
        let got = map.pop_while(|_| true, usize::MAX).unwrap();
        let expected: Vec<_> = (0..entries).map(|i| (i, item(i))).collect();
        assert_eq!(got, expected);
        assert!(map.runs.is_empty());
    }

    /// Uses each production key layout with an independent ordered value inventory.
    fn disk_index_oracle<K: FixedKey + std::fmt::Debug>(key: fn(u64) -> K, count: u64) {
        let mut map = SortedSpill::new(dir(), 0);
        map.min_run = 1;
        let oracle: BTreeMap<_, _> = (0..count).map(|i| (key(i), item(i))).collect();
        for (&k, v) in oracle.iter().rev() {
            map.insert(k, v.clone(), |_| Ok(())).unwrap();
        }
        for (lo, hi) in [(0, 63), (64, 65), (31, 130), (0, 0), (180, 400), (63, 64)] {
            let (lo, hi) = (key(lo), key(hi));
            let mut got = BTreeMap::new();
            map.visit_range(&lo, &hi, |k, v| {
                assert!(got.insert(*k, v.clone()).is_none());
            })
            .unwrap();
            let expected = oracle.range(lo..=hi).map(|(&k, v)| (k, v.clone())).collect();
            assert_eq!(got, expected);
            let next = oracle
                .range((std::ops::Bound::Excluded(lo), std::ops::Bound::Unbounded))
                .next()
                .map(|(&k, _)| k);
            assert_eq!(map.first_key_after(&lo).unwrap(), next);
        }
        let mut got = map.pop_while(|_| true, 65).unwrap();
        assert_eq!(map.first_key_after(&key(0)).unwrap(), oracle.keys().nth(65).copied());
        got.extend(map.pop_while(|_| true, usize::MAX).unwrap());
        assert_eq!(got, oracle.into_iter().collect::<Vec<_>>());
        assert!(map.runs.is_empty());
        assert_eq!(map.first_key().unwrap(), None);
        assert_eq!(map.first_key_after(&key(0)).unwrap(), None);
        assert_eq!(map.dir.stats().live_bytes.load(Ordering::Relaxed), 0);
    }

    #[rstest]
    #[case::held(0)]
    #[case::aside(1)]
    #[case::far(2)]
    #[case::leftover(3)]
    fn disk_indexes_support_every_join_key(#[case] shape: u8) {
        match shape {
            0 => disk_index_oracle(|i| (0i32, 0i32, 0u8, 0u16, 0u64, i), 600),
            1 => disk_index_oracle(|i| (0i32, (0u64, 0u64, i), 0u64), 600),
            2 => disk_index_oracle(|i| (0i32, 0i32, i), 600),
            3 => disk_index_oracle(|i| ((0u64, 0u64, i), 0u64), 600),
            _ => unreachable!(),
        }
    }

    #[rstest]
    #[case::single_entry_runs(1)]
    #[case::small_runs(512)]
    fn disk_index_merges_preserve_partly_consumed_runs(#[case] min_run: usize) {
        let mut map: SortedSpill<u64, Item> = SortedSpill::new(dir(), 0);
        map.min_run = min_run;
        let mut oracle = BTreeMap::new();
        for i in 0..512 {
            map.insert(2 * i, item(2 * i), |_| Ok(())).unwrap();
            oracle.insert(2 * i, item(2 * i));
        }
        let prefix = map.pop_while(|_| true, 137).unwrap();
        let expected: Vec<_> = (0..137).map(|_| oracle.pop_first().unwrap()).collect();
        assert_eq!(prefix, expected);
        for i in 0..512 {
            let k = 2 * i + 1;
            map.insert(k, item(k), |_| Ok(())).unwrap();
            oracle.insert(k, item(k));
        }
        for lo in [500, 1, 700, 200, 63, 64, 65] {
            let mut got = BTreeMap::new();
            map.visit_range(&lo, &(lo + 20), |k, v| {
                got.insert(*k, v.clone());
            })
            .unwrap();
            assert_eq!(got, oracle.range(lo..=lo + 20).map(|(&k, v)| (k, v.clone())).collect());
        }
        assert_eq!(
            map.pop_while(|_| true, usize::MAX).unwrap(),
            oracle.into_iter().collect::<Vec<_>>()
        );
        assert_eq!(map.dir.stats().live_bytes.load(Ordering::Relaxed), 0);
    }

    /// One sealed run with independently generated keys and values for lookup work counts.
    fn indexed_even_keys(count: u64) -> SortedSpill<u64, Item> {
        let dir = dir();
        let mut writer = RunWriter::<u64>::new(&dir).unwrap();
        let mut body = Vec::new();
        for i in 0..count {
            body.clear();
            (i * 2).encode(&mut body);
            Item(i, Vec::new()).encode(&mut body);
            writer.push(&(i * 2), &body).unwrap();
        }
        let mut map = SortedSpill::new(dir, 0);
        map.push_run(writer.finish(0, &map.dir).unwrap().unwrap()).unwrap();
        map
    }

    /// A map of items keyed by number.
    type Numbered = SortedSpill<u64, Item>;

    /// A map of one run holding `values`, keyed by their index.
    fn one_run(values: &[Item]) -> Numbered {
        let dir = dir();
        let mut writer = RunWriter::<u64>::new(&dir).unwrap();
        for (key, value) in (0u64..).zip(values) {
            let mut body = Vec::new();
            key.encode(&mut body);
            value.encode(&mut body);
            writer.push(&key, &body).unwrap();
        }
        let mut map = SortedSpill::new(dir, 0);
        map.push_run(writer.finish(0, &map.dir).unwrap().unwrap()).unwrap();
        map
    }

    /// No lookup leaves a run holding a buffer grown for a large entry, whether it reads the entry
    /// for its value or only for its key, stops at it, or fails in the visitor.
    #[rstest]
    #[case::range(|map: &mut Numbered| map.visit_range(&0, &1, |_, _| ()))]
    #[case::range_stopping_at_it(|map: &mut Numbered| map.visit_range(&0, &0, |_, _| ()))]
    #[case::failed_visitor(|map: &mut Numbered| {
        map.try_visit_range(&1, &1, |_, _| Err(io::Error::other("visitor"))).unwrap_err();
        Ok(())
    })]
    #[case::prefix(|map: &mut Numbered| map.try_visit_prefix(2, |_, _| Ok(true)))]
    #[case::first_key(|map: &mut Numbered| map.pop_while(|_| true, 1).and_then(|_| map.first_key()).map(|_| ()))]
    #[case::first_key_after(|map: &mut Numbered| map.first_key_after(&0).map(|_| ()))]
    #[case::drain(|map: &mut Numbered| map.pop_while(|_| true, 2).map(|_| ()))]
    #[case::discard(|map: &mut Numbered| map.discard_while(|_| true, 2).map(|_| ()))]
    fn no_lookup_keeps_a_buffer_grown_for_a_large_entry(
        #[case] lookup: fn(&mut Numbered) -> io::Result<()>,
    ) {
        let large = || Item(1, vec![7; 8 * READ_AHEAD]);
        let mut map = one_run(&[item(0), large(), large()]);
        lookup(&mut map).unwrap();
        assert_eq!(map.runs.len(), 1);
        let kept = map.runs[0].buf.capacity();
        assert!(kept <= 2 * READ_AHEAD, "{kept} bytes kept");
        // What is left is still read in order.
        let left: Vec<u64> =
            map.pop_while(|_| true, usize::MAX).unwrap().iter().map(|&(key, _)| key).collect();
        assert!(left.iter().copied().eq((0..3).skip(3 - left.len())), "{left:?}");
        assert!(!left.is_empty());
    }

    /// A drain reads no entry past the last one asked for: a damaged entry after it does not lose
    /// what was taken, and is an error at the next call.
    #[rstest]
    #[case::pop(|map: &mut Numbered| Ok(map.pop_while(|_| true, 1)?.len()))]
    #[case::discard(|map: &mut Numbered| map.discard_while(|_| true, 1))]
    fn a_drain_stops_reading_at_its_count(
        #[case] take_one: fn(&mut Numbered) -> io::Result<usize>,
    ) {
        let mut map = one_run(&[item(5), item(6)]);
        // The second entry's key, past the first entry and its own length and checksum.
        let second = 8 + (0u64.encoded_len() + item(5).encoded_len()) as u64;
        Damage::Flip.apply(&mut map.runs[0].file, second + 8);
        assert_eq!(take_one(&mut map).unwrap(), 1);
        assert_error(take_one(&mut map), damaged);
    }

    #[rstest]
    #[case::dense(1, 4_095, 7, 8_190)]
    #[case::small_gaps(3, 1_365, 7, 5_458)]
    #[case::wider_gaps(7, 585, 7, 4_674)]
    fn advancing_disk_queries_reuse_the_cursor(
        #[case] step: usize,
        #[case] queries: u64,
        #[case] index_reads: u64,
        #[case] entry_checks: u64,
        #[values(false, true)] after: bool,
        #[values(0, 1)] parity: u64,
    ) {
        let mut map = indexed_even_keys(4_096);
        let mut seen = 0;
        for i in (0..4_095).step_by(step) {
            let query = 2 * i + parity;
            if after {
                assert_eq!(map.first_key_after(&query).unwrap(), Some(2 * i + 2));
            } else {
                let mut got = Vec::new();
                map.visit_range(&query, &query, |k, v| got.push((*k, v.clone()))).unwrap();
                let expected =
                    if parity == 0 { vec![(2 * i, Item(i, Vec::new()))] } else { Vec::new() };
                assert_eq!(got, expected);
            }
            seen += 1;
        }
        let run = &map.runs[0];
        assert_eq!(seen, queries);
        assert_eq!(run.index.read_calls, index_reads);
        assert_eq!(run.entries_read, entry_checks);
        assert!(run.file.read_calls <= 2);
        assert_eq!(
            map.pop_while(|_| true, usize::MAX).unwrap(),
            (0..4_096).map(|i| (2 * i, Item(i, Vec::new()))).collect::<Vec<_>>()
        );
    }

    #[rstest]
    #[case::distant_forward(0, 1, 8_191, 8_192, 73)]
    #[case::cursor_limit(0, 1, 17, 18, 9)]
    #[case::backward(0, 8_191, 1, 2, 65)]
    #[case::consumed_front(5_000, 1, 2, 10_000, 65)]
    #[case::backward_after_drain(5_000, 11_001, 2, 10_000, 65)]
    fn disk_cursor_jumps_and_drains_remain_bounded(
        #[case] consumed: usize,
        #[case] warm: u64,
        #[case] query: u64,
        #[case] next_key: u64,
        #[case] max_entries: u64,
        #[values(false, true)] after: bool,
    ) {
        let mut map = indexed_even_keys(8_192);
        if after {
            assert_eq!(map.first_key_after(&warm).unwrap(), Some(warm + 1));
        } else {
            map.visit_range(&warm, &warm, |_, _| panic!("odd keys are absent")).unwrap();
        }
        let popped = map.pop_while(|_| true, consumed).unwrap();
        assert_eq!(
            popped,
            (0..u64::try_from(consumed).unwrap())
                .map(|i| (2 * i, Item(i, Vec::new())))
                .collect::<Vec<_>>()
        );
        let run = &mut map.runs[0];
        run.index.read_calls = 0;
        run.file.read_calls = 0;
        run.entries_read = 0;
        if after {
            assert_eq!(map.first_key_after(&query).unwrap(), Some(next_key));
        } else {
            map.visit_range(&query, &query, |_, _| panic!("queried key is absent")).unwrap();
        }
        let run = &map.runs[0];
        assert!(run.entries_read <= max_entries, "{} > {max_entries}", run.entries_read);
        assert!(run.index.read_calls > 0 && run.index.read_calls <= 8);
        assert!(run.file.read_calls <= 2);
        assert_eq!(
            map.pop_while(|_| true, usize::MAX).unwrap(),
            (u64::try_from(consumed).unwrap()..8_192)
                .map(|i| (2 * i, Item(i, Vec::new())))
                .collect::<Vec<_>>()
        );
    }

    #[rstest]
    #[case::before_stride(63)]
    #[case::at_stride(64)]
    #[case::after_stride(65)]
    #[case::entries_1024(1_024)]
    #[case::entries_8192(8_192)]
    fn disk_index_seeks_have_logarithmic_reads(#[case] count: u64) {
        let mut map = indexed_even_keys(count);
        assert_eq!(map.runs[0].samples, count.div_ceil(INDEX_EVERY));
        let (mut max_index_reads, mut max_data_entries, mut max_data_reads) = (0, 0, 0);
        for query in [count * 2 - 2, 0, 127, 128, 126, 129, count, 1] {
            let run = &mut map.runs[0];
            run.index.read_calls = 0;
            run.file.read_calls = 0;
            run.entries_read = 0;
            // Force a cold data buffer, but leave the forward/backward seek state intact.
            run.buf.clear();
            let mut got = Vec::new();
            map.visit_range(&query, &query, |k, v| got.push((*k, v.clone()))).unwrap();
            let expected = if query.is_multiple_of(2) && query / 2 < count {
                vec![(query, Item(query / 2, Vec::new()))]
            } else {
                Vec::new()
            };
            assert_eq!(got, expected);
            let run = &map.runs[0];
            assert!(run.index.read_calls <= u64::from(run.samples.ilog2()) + 1);
            assert!(run.entries_read <= FORWARD_SCAN_ENTRIES + INDEX_EVERY + 1);
            assert!(run.file.read_calls <= 2);
            max_index_reads = max_index_reads.max(run.index.read_calls);
            max_data_entries = max_data_entries.max(run.entries_read);
            max_data_reads = max_data_reads.max(run.file.read_calls);
        }
        let got = map.pop_while(|_| true, usize::MAX).unwrap();
        assert_eq!(got, (0..count).map(|i| (2 * i, Item(i, Vec::new()))).collect::<Vec<_>>());
    }

    /// A sorted spill with a budget of a few bytes writes a run for its first entries, then runs
    /// that grow with what it has written, up to its floor: a bounded number of runs, not one for
    /// every entry. Its entries come back in key order.
    #[rstest]
    #[case::no_budget(0, 4_096, 2_000, 182)]
    #[case::a_few_bytes(64, 4_096, 2_000, 182)]
    #[case::a_floor_of_one_entry(0, 1, 300, 341)]
    fn a_sorted_spill_writes_few_runs_at_a_tiny_budget(
        #[case] budget: usize,
        #[case] min_run: usize,
        #[case] entries: u64,
        #[case] runs: u64,
    ) {
        let dir = dir();
        let mut map: SortedSpill<(u32, u64), Item> = SortedSpill::new(dir.clone(), budget);
        map.min_run = min_run;
        for i in 0..entries {
            map.insert((u32::try_from(i * 7919 % 97).unwrap(), i), item(i), |_| Ok(())).unwrap();
        }
        assert_eq!(dir.counts().runs, runs, "runs written, merges included");
        let keys: Vec<_> =
            map.pop_while(|_| true, usize::MAX).unwrap().into_iter().map(|e| e.0).collect();
        let mut sorted = keys.clone();
        sorted.sort_unstable();
        assert_eq!((keys.len(), keys), (usize::try_from(entries).unwrap(), sorted));
    }

    /// A queue gives its values back in the order they went in, however many were on disk, and
    /// keeps working after its file empties.
    #[rstest]
    fn a_queue_keeps_its_order(#[values(0, 200, usize::MAX)] budget: usize) {
        let dir = dir();
        let mut queue = SpillQueue::new(dir.clone(), budget);
        let mut expected = std::collections::VecDeque::new();
        let mut next = 0;
        // Push and pop in uneven rounds, so values cross from disk to memory in between.
        for round in 0..6u64 {
            for _ in 0..(10 + round * 7) {
                queue.push_back(item(next)).unwrap();
                expected.push_back(item(next));
                next += 1;
            }
            for _ in 0..(5 + round * 9) {
                assert_eq!(queue.front().unwrap().cloned(), expected.front().cloned());
                assert_eq!(queue.pop_front().unwrap(), expected.pop_front());
            }
        }
        while let Some(value) = queue.pop_front().unwrap() {
            assert_eq!(Some(value), expected.pop_front());
        }
        assert!(expected.is_empty());
        assert_eq!(queue.on_disk, 0);
        assert_eq!(dir.counts().queued > 0, budget != usize::MAX);
        assert!(queue.stream.files.len() <= 1);
        assert!(queue.stream.files.iter().all(|file| file.len == 0), "the file is emptied");
    }

    /// An item with a two-byte payload and no spare capacity.
    fn two_bytes(n: u64) -> Item {
        Item(n, vec![0; 2])
    }

    /// The sizes of a queue's three parts: front, disk, back.
    fn parts<T>(queue: &SpillQueue<T>) -> (usize, usize, usize) {
        (queue.front.len(), queue.on_disk, queue.back.len())
    }

    /// Values cross from the front to disk to the back and back again in order: an overflow goes
    /// to disk, later values go to the back while it has room, the back's oldest go to disk when
    /// it is full, and reading refills the front from disk while the back holds newer values.
    #[test]
    fn a_queue_keeps_its_order_across_its_parts() {
        let dir = dir();
        // Room for five full-owned items, each with a two-byte payload.
        let mut queue = SpillQueue::new(dir.clone(), 5 * (size_of::<Item>() + 2));
        for n in 0..8 {
            queue.push_back(two_bytes(n)).unwrap();
        }
        assert_eq!(parts(&queue), (5, 3, 0), "the overflow goes to disk");
        for n in 0..2 {
            assert_eq!(queue.pop_front().unwrap(), Some(two_bytes(n)));
        }
        queue.push_back(two_bytes(8)).unwrap();
        queue.push_back(two_bytes(9)).unwrap();
        assert_eq!(parts(&queue), (3, 3, 2), "later values go to the back while it has room");
        queue.push_back(two_bytes(10)).unwrap();
        assert_eq!(parts(&queue), (3, 4, 2), "the back's oldest goes to disk when it is full");
        for n in 2..5 {
            assert_eq!(queue.pop_front().unwrap(), Some(two_bytes(n)));
        }
        assert_eq!(queue.front().unwrap(), Some(&two_bytes(5)), "the front is refilled from disk");
        assert_eq!(parts(&queue), (1, 3, 2));
        // Interleaved: each value pushed goes to the back while older ones come from disk.
        let mut next = 11;
        for n in 5..8 {
            queue.push_back(two_bytes(next)).unwrap();
            next += 1;
            assert_eq!(queue.pop_front().unwrap(), Some(two_bytes(n)));
        }
        assert_eq!(parts(&queue), (0, 1, 5));
        let mut got = Vec::new();
        while let Some(value) = queue.pop_front().unwrap() {
            got.push(value.0);
        }
        assert_eq!(got, (8..next).collect::<Vec<_>>());
        assert_eq!(parts(&queue), (0, 0, 0));
        assert_eq!(queue.mem_bytes, 0);
        let counts = dir.counts();
        assert_eq!(counts.queued, 4, "only the values that did not fit were written");
        assert_eq!(counts.queued_behind, 6, "values went to the back while some were on disk");
        assert!(counts.queue_file_bytes > 0, "a block was written to the file");
        assert!(counts.read_behind > 0, "the file was read while values waited behind it");
        assert_eq!(queue.stream.files[0].len, 0, "the file is emptied");
    }

    /// A value far larger than a block is written and read back a piece at a time: it comes back
    /// whole, in its place, and no buffer keeps more than about two blocks once it is through.
    #[rstest]
    #[case::alone(0)]
    #[case::between_small_ones(3)]
    fn a_large_value_goes_through_in_pieces(#[case] around: u64) {
        let dir = dir();
        let mut queue: SpillQueue<Many> = SpillQueue::new(dir.clone(), 0);
        let large = Many((0..500).map(item).collect());
        let small = |n: u64| Many(vec![item(n)]);
        let mut expected = Vec::new();
        for n in 0..around {
            expected.push(small(n));
        }
        expected.push(large.clone());
        for n in 0..around {
            expected.push(small(100 + n));
        }
        for value in &expected {
            queue.push_back(value.clone()).unwrap();
        }
        let stream = &queue.stream;
        assert!(stream.piece.capacity() <= 2 * QUEUE_BLOCK, "{}", stream.piece.capacity());
        assert!(stream.staged.capacity() <= 2 * QUEUE_BLOCK, "{}", stream.staged.capacity());
        for value in &expected {
            assert_eq!(queue.pop_front().unwrap().as_ref(), Some(value));
            let block = queue.stream.block.capacity();
            assert!(block <= 2 * QUEUE_BLOCK, "the read buffer keeps {block} bytes");
        }
        assert_eq!(queue.pop_front().unwrap(), None);
        let encoded = encoded(&large.0, |n| n).len() as u64;
        assert!(dir.counts().queue_file_bytes >= encoded, "the large value went to the file");
    }

    /// A backlog that never drains still does not keep everything it ever spilled on disk: the
    /// queue's files roll over, and each is deleted once the reading has passed it.
    #[test]
    fn a_queue_that_never_drains_deletes_what_it_has_read() {
        let dir = dir();
        let mut queue = SpillQueue::new(dir.clone(), 0);
        let mut next_out = 0;
        for n in 0..3000u64 {
            queue.push_back(two_bytes(n)).unwrap();
            if n >= 30 {
                assert_eq!(queue.pop_front().unwrap(), Some(two_bytes(next_out)));
                next_out += 1;
            }
        }
        let counts = dir.counts();
        assert!(queue.on_disk > 0, "the backlog never drained");
        assert!(
            counts.peak_bytes * 20 < counts.queue_file_bytes,
            "the files held at most {} of {} bytes at once",
            counts.peak_bytes,
            counts.queue_file_bytes
        );
        assert!(queue.stream.files.len() <= 4, "{} files", queue.stream.files.len());
        while let Some(value) = queue.pop_front().unwrap() {
            assert_eq!(value, two_bytes(next_out));
            next_out += 1;
        }
        assert_eq!(next_out, 3000);
    }

    /// After a passing overflow drains, a backlog smaller than the budget never spills again,
    /// however long the stream.
    #[rstest]
    #[case::one(1)]
    #[case::half(5)]
    #[case::just_under(9)]
    fn a_backlog_within_the_budget_stops_spilling(#[case] backlog: u64) {
        let dir = dir();
        // Room for ten full-owned items; twenty go in, ten of them to disk.
        let mut queue = SpillQueue::new(dir.clone(), 10 * (size_of::<Item>() + 2));
        let mut expected = VecDeque::new();
        let mut next = 0;
        let mut push = |queue: &mut SpillQueue<Item>, expected: &mut VecDeque<Item>| {
            queue.push_back(two_bytes(next)).unwrap();
            expected.push_back(two_bytes(next));
            next += 1;
        };
        for _ in 0..20 {
            push(&mut queue, &mut expected);
        }
        assert_eq!(dir.counts().queued, 10);
        while expected.len() as u64 > backlog {
            assert_eq!(queue.pop_front().unwrap(), expected.pop_front());
        }
        for _ in 0..1000 {
            push(&mut queue, &mut expected);
            assert_eq!(queue.pop_front().unwrap(), expected.pop_front());
        }
        assert_eq!(dir.counts().queued, 10, "nothing more is written");
        assert_eq!(queue.on_disk, 0);
        assert!(queue.back.is_empty());
    }

    /// A sorted spill gives its entries back in key order and finds them by range, whatever
    /// order they went in and however many runs (and merges of runs) they were written to.
    #[rstest]
    fn a_sorted_spill_is_ordered(#[values(0, 300, usize::MAX)] budget: usize) {
        let dir = dir();
        let mut map: SortedSpill<(u32, u64), Item> = SortedSpill::new(dir.clone(), budget);
        let mut expected = BTreeMap::new();
        // Keys in a scrambled order, several sharing the first lane.
        for i in 0..500u64 {
            let key = (u32::try_from(i * 7919 % 97).unwrap(), i);
            map.insert(key, item(i), |_| Ok(())).unwrap();
            expected.insert(key, item(i));
        }
        assert_eq!(dir.counts().runs > 0, budget != usize::MAX);
        // A range lookup finds exactly the entries in it.
        for lane in [0, 5, 50, 96, 200] {
            let mut found = Vec::new();
            map.visit_range(&(lane, 0), &(lane, u64::MAX), |k, v| found.push((*k, v.clone())))
                .unwrap();
            found.sort_by_key(|(k, _)| *k);
            let want: Vec<_> = expected
                .range((lane, 0)..=(lane, u64::MAX))
                .map(|(k, v)| (*k, v.clone()))
                .collect();
            assert_eq!(found, want, "lane {lane}");
        }
        // Taken from the front in chunks, up to a bound, then the rest.
        let mut got = Vec::new();
        loop {
            let chunk = map.pop_while(|k| k.0 < 40, 33).unwrap();
            if chunk.is_empty() {
                break;
            }
            got.extend(chunk);
        }
        assert!(got.iter().all(|(k, _)| k.0 < 40));
        assert_eq!(map.first_key().unwrap().map(|k| k.0), Some(40));
        // A range below the front finds nothing that was taken.
        let mut stale = 0;
        map.visit_range(&(0, 0), &(39, u64::MAX), |_, _| stale += 1).unwrap();
        assert_eq!(stale, 0);
        got.extend(map.pop_while(|_| true, usize::MAX).unwrap());
        let want: Vec<_> = expected.into_iter().collect();
        assert_eq!(got, want);
        assert!(map.is_empty());
        assert!(map.runs.is_empty(), "runs are dropped once read");
    }

    /// Entries inserted after a run was written still come out in key order with it.
    #[test]
    fn entries_after_a_run_merge_with_it() {
        let mut map: SortedSpill<(u32, u64), Item> = SortedSpill::new(dir(), 0);
        for i in [5u64, 1, 9] {
            map.insert((0, i), item(i), |_| Ok(())).unwrap();
        }
        map.budget = usize::MAX;
        for i in [3u64, 7, 0] {
            map.insert((0, i), item(i), |_| Ok(())).unwrap();
        }
        let keys: Vec<u64> =
            map.pop_while(|_| true, usize::MAX).unwrap().into_iter().map(|(k, _)| k.1).collect();
        assert_eq!(keys, [0, 1, 3, 5, 7, 9]);
    }

    fn decodes<T: Codec>(bytes: &[u8]) -> io::Result<()> {
        T::decode(&mut &bytes[..]).map(drop)
    }

    /// The bytes of a half-mapped template (two records) whose R1 slot is `r1`.
    fn template_with_r1(r1: Option<(usize, usize)>) -> Vec<u8> {
        let mut template = half_template("h", Some("ACGT"), 500, true, true);
        template.r1 = r1;
        encoded(&template, |n| n)
    }

    fn encoded<T: Codec>(value: &T, keep: impl FnOnce(usize) -> usize) -> Vec<u8> {
        let mut out = Vec::new();
        value.encode(&mut out);
        out.truncate(keep(out.len()));
        out
    }

    /// Bytes cut short, or naming a variant that does not exist, are an error, not a value.
    #[rstest]
    #[case::number(decodes::<u64>, vec![1, 2, 3])]
    #[case::list(decodes::<Vec<u64>>, encoded(&vec![1u64, 2, 3], |n| n - 4))]
    #[case::bytes(decodes::<Box<[u8]>>, encoded(&Box::<[u8]>::from(&[7u8; 10][..]), |n| n - 5))]
    #[case::template(
        decodes::<Template>,
        encoded(&half_template("h", Some("ACGT"), 500, true, true), |n| n / 2)
    )]
    #[case::molecule(decodes::<MoleculeId>, encoded(&(9u8, 1u64), |n| n))]
    #[case::parked(decodes::<Parked<Item>>, vec![7])]
    #[case::option_tag(decodes::<Option<u8>>, vec![2, 0])]
    #[case::template_slot_past_its_records(decodes::<Template>, template_with_r1(Some((0, 3))))]
    #[case::template_slot_backwards(decodes::<Template>, template_with_r1(Some((2, 1))))]
    #[case::bytes_left_over(|b: &[u8]| decode_whole::<u32>(b).map(drop), vec![1, 0, 0, 0, 9])]
    fn short_or_bad_bytes_are_an_error(
        #[case] decode: fn(&[u8]) -> io::Result<()>,
        #[case] bytes: Vec<u8>,
    ) {
        assert_eq!(decode(&bytes).unwrap_err().kind(), io::ErrorKind::InvalidData);
    }

    /// Ways a spill file can come back wrong: a length past the end of what was written, bytes
    /// that do not decode, a file shorter than what was written.
    #[derive(Debug, Clone, Copy)]
    enum Damage {
        LongLength,
        Garbage,
        ShortFile,
        /// One byte changed, inside the frame's length.
        Flip,
    }

    impl Damage {
        /// Damages `file` (written) at `at`, where a length starts.
        fn apply(self, file: &mut SpillFile, at: u64) {
            file.sync().unwrap();
            let raw = &file.shared.file;
            match self {
                Damage::LongLength => raw.write_all_at(&(u64::MAX / 4).to_le_bytes(), at),
                Damage::Garbage => raw.write_all_at(&[0xFF; 16], at),
                Damage::ShortFile => raw.set_len(at + 4),
                Damage::Flip => {
                    let mut byte = [0u8];
                    raw.read_exact_at(&mut byte, at).unwrap();
                    raw.write_all_at(&[byte[0] ^ 0x01], at)
                }
            }
            .unwrap();
        }
    }

    /// Asserts that `result` is the error `expected` makes.
    fn assert_error<T: std::fmt::Debug>(result: io::Result<T>, expected: fn() -> io::Error) {
        let (error, expected) = (result.unwrap_err(), expected());
        assert_eq!((error.kind(), error.to_string()), (expected.kind(), expected.to_string()));
    }

    /// A queue whose file comes back wrong gives the error of the check that finds it, not
    /// values: a piece's length past the end of the stream, bytes inside a piece that do not match
    /// its checksum, or a file shorter than what was written to it.
    #[rstest]
    #[case::piece_length_past_the_end(Damage::LongLength, 0, past_end)]
    #[case::garbage_in_a_piece(Damage::Garbage, PIECE_HEADER as u64, damaged)]
    #[case::one_byte_in_a_piece(Damage::Flip, PIECE_HEADER as u64 + 3, damaged)]
    #[case::file_cut_short(Damage::ShortFile, 0, cut_short)]
    fn a_damaged_queue_is_an_error(
        #[case] damage: Damage,
        #[case] at: u64,
        #[case] expected: fn() -> io::Error,
    ) {
        let mut queue = SpillQueue::new(dir(), 0);
        for n in 0..10 {
            queue.push_back(two_bytes(n)).unwrap();
        }
        damage.apply(queue.stream.files.front_mut().expect("a block was written"), at);
        assert_error(queue.pop_front(), expected);
    }

    /// A parked value whose bytes come back wrong gives the error of the check that finds it: its
    /// place past the end of its file, bytes inside it that do not match its checksum (a length
    /// inside it, garbage, one byte), or a file shorter than what was written to it.
    #[rstest]
    #[case::place_past_the_end(None, past_end)]
    #[case::length_past_its_end(Some(Damage::LongLength), damaged)]
    #[case::garbage(Some(Damage::Garbage), damaged)]
    #[case::one_byte(Some(Damage::Flip), damaged)]
    #[case::file_cut_short(Some(Damage::ShortFile), cut_short)]
    fn a_damaged_parked_value_is_an_error(
        #[case] damage: Option<Damage>,
        #[case] expected: fn() -> io::Error,
    ) {
        let mut spill = RecordSpill::new(dir(), 0);
        let mut parked = spill.park(item(30)).unwrap();
        let Parked::Disk(extent) = &mut parked else { panic!("on disk") };
        match damage {
            // The length of the value's bytes, after its number.
            Some(damage) => {
                damage
                    .apply(&mut spill.files.get_mut(&extent.file).unwrap().file, extent.offset + 8);
            }
            None => extent.len += 1,
        }
        assert_error(spill.take(parked), expected);
    }

    #[rstest]
    #[case::index_byte_changed(Damage::Flip, damaged)]
    #[case::index_garbage(Damage::Garbage, damaged)]
    #[case::index_truncated(Damage::ShortFile, cut_short)]
    fn damaged_disk_indexes_fail_and_release_files(
        #[case] damage: Damage,
        #[case] expected: fn() -> io::Error,
    ) {
        let dir = dir();
        let mut map: SortedSpill<u64, Item> = SortedSpill::new(dir.clone(), usize::MAX);
        for i in 0..130 {
            map.insert(i, item(i), |_| Ok(())).unwrap();
        }
        map.spill_mem(|_| Ok(())).unwrap();
        let row = (u64::WIDTH + size_of::<u64>() + CHECKSUM) as u64;
        damage.apply(&mut map.runs[0].index, row);
        assert_error(map.visit_range(&64, &65, |_, _| ()), expected);
        assert!(dir.stats().live_bytes.load(Ordering::Relaxed) > 0);
        let paths: Vec<_> = dir
            .inner
            .dirs
            .lock()
            .as_ref()
            .unwrap()
            .0
            .iter()
            .map(|d| d.path().to_path_buf())
            .collect();
        drop(map);
        assert_eq!(dir.stats().live_bytes.load(Ordering::Relaxed), 0);
        drop(dir);
        assert!(paths.iter().all(|p| !p.exists()));
    }

    #[rstest]
    fn a_valid_index_checksum_does_not_allow_an_offset_past_the_data() {
        let dir = dir();
        let mut map: SortedSpill<u64, Item> = SortedSpill::new(dir, 0);
        map.insert(0, item(0), |_| Ok(())).unwrap();
        let run = &mut map.runs[0];
        let mut row = Vec::new();
        0u64.encode(&mut row);
        run.file.len.encode(&mut row);
        checksum(&row).encode(&mut row);
        run.index.sync().unwrap();
        run.index.shared.file.write_all_at(&row, 0).unwrap();
        assert_error(map.visit_range(&0, &0, |_, _| ()), past_end);
    }

    #[rstest]
    #[case::entries(false)]
    #[case::bytes(true)]
    fn sorted_spill_lifetime_counters_cannot_wrap(#[case] bytes: bool) {
        let mut map: SortedSpill<u64, Item> = SortedSpill::new(dir(), 0);
        if bytes {
            map.written = u64::MAX;
            map.min_run = 0;
        } else {
            map.inserted = u64::MAX;
        }
        assert_error(map.insert(0, item(0), |_| Ok(())), spill_overflow);
    }

    #[rstest]
    #[case::entry_count(0)]
    #[case::data_offset(1)]
    #[case::index_offset(2)]
    fn run_writer_counters_cannot_wrap(#[case] counter: u8) {
        let mut writer = RunWriter::<u64>::new(&dir()).unwrap();
        match counter {
            0 => writer.entries = u64::MAX,
            1 => writer.file.len = u64::MAX,
            2 => writer.index.len = u64::MAX,
            _ => unreachable!(),
        }
        let result = writer.push(&0, &[0]);
        // Restore the synthetic lengths before Drop subtracts real file bytes from the ledger.
        writer.file.len = 0;
        writer.index.len = 0;
        assert_error(result, spill_overflow);
    }

    #[rstest]
    fn disk_index_row_addresses_cannot_wrap() {
        let mut map: SortedSpill<u64, Item> = SortedSpill::new(dir(), 0);
        map.insert(0, item(0), |_| Ok(())).unwrap();
        map.runs[0].samples = u64::MAX;
        assert_error(map.visit_range(&0, &0, |_, _| ()), spill_overflow);
    }

    #[rstest]
    fn disk_index_writer_errors_surface_at_lookup() {
        let dir = dir();
        let mut map: SortedSpill<u64, Item> = SortedSpill::new(dir.clone(), 0);
        map.insert(0, item(0), |_| Ok(())).unwrap();
        map.runs[0].index.shared.fail((io::ErrorKind::Other, "index write failed".into()));
        let error = map.visit_range(&0, &0, |_, _| ()).unwrap_err();
        assert_eq!(error.to_string(), "index write failed");
        drop(map);
        assert_eq!(dir.stats().live_bytes.load(Ordering::Relaxed), 0);
    }

    #[rstest]
    fn run_levels_cannot_exceed_the_lifetime_entry_bound() {
        let dir = dir();
        let mut writer = RunWriter::<u64>::new(&dir).unwrap();
        writer.push(&0, &[0]).unwrap();
        let run = writer.finish(u32::try_from(RUN_LEVELS).unwrap(), &dir).unwrap().unwrap();
        let mut map: SortedSpill<u64, Item> = SortedSpill::new(dir, 0);
        assert_error(map.push_run(run), spill_overflow);
        assert!(map.runs.is_empty());
    }

    #[rstest]
    fn retired_spill_files_have_a_fixed_queue_allowance() {
        let writer = FileWriter::start().unwrap();
        assert_eq!(writer.inner.closing.as_ref().unwrap().capacity(), Some(32));
    }

    #[rstest]
    #[case::drain(0)]
    #[case::disconnect(1)]
    #[case::panic(2)]
    fn a_full_retirement_queue_releases_its_producer(
        #[case] exit: u8,
        #[values(false, true)] cancelled: bool,
        #[values(false, true)] failed: bool,
    ) {
        use std::sync::atomic::AtomicBool;
        let dir = dir();
        let mut writer = FileWriter::start().unwrap();
        // Gate the closer, not the file operations: the files still use the real Drop path.
        let (gate, open) = crossbeam_channel::bounded::<()>(0);
        let opened = Arc::new(AtomicBool::new(false));
        let inner = Arc::get_mut(&mut writer.inner).unwrap();
        inner.closing = None;
        inner.closer.take().unwrap().join().unwrap();
        let (closing, to_close) = crossbeam_channel::bounded(CLOSE_FILES_IN_FLIGHT);
        inner.closing = Some(closing);
        inner.closer = Some(std::thread::spawn(move || {
            if open.recv().is_err() {
                return;
            }
            match exit {
                0 => to_close.into_iter().for_each(drop),
                1 => drop(to_close),
                2 => panic!("closer stopped"),
                _ => unreachable!(),
            }
        }));
        assert!(dir.inner.writer.set(Ok(writer.clone())).is_ok());
        for _ in 0..CLOSE_FILES_IN_FLIGHT {
            drop(dir.create().unwrap());
        }
        assert!(writer.inner.closing.as_ref().unwrap().is_full());
        let mut file = dir.create().unwrap();
        let weak = Arc::downgrade(&file.shared);
        if failed {
            file.shared.fail((io::ErrorKind::Other, "write failed".into()));
        } else {
            file.append(&[1, 2, 3]).unwrap();
            file.seal().unwrap();
        }
        let (started, attempt) = crossbeam_channel::bounded(0);
        let (finished, done) = crossbeam_channel::bounded(1);
        let producer_opened = Arc::clone(&opened);
        let producer = std::thread::spawn(move || {
            started.send(()).unwrap();
            termination::set_test_request_on_this_thread(cancelled);
            drop(file);
            termination::set_test_request_on_this_thread(false);
            assert!(producer_opened.load(Ordering::SeqCst), "drop waits for queue space");
            finished.send(()).unwrap();
        });
        attempt.recv().unwrap();
        assert!(done.try_recv().is_err());
        assert_eq!(writer.inner.closing.as_ref().unwrap().len(), CLOSE_FILES_IN_FLIGHT);
        opened.store(true, Ordering::SeqCst);
        gate.send(()).unwrap();
        done.recv().unwrap();
        producer.join().unwrap();
        drop(writer);
        // Joins the writer before closing the closer's sender, then joins the closer, even if
        // the closer panicked. Final FileShared references may drop on either I/O thread.
        drop(dir);
        assert!(weak.upgrade().is_none());
    }

    #[rstest]
    fn an_empty_disk_index_has_no_run_or_retained_files() {
        let dir = dir();
        let writer = RunWriter::<u64>::new(&dir).unwrap();
        assert!(writer.finish(0, &dir).unwrap().is_none());
        assert_eq!(dir.stats().live_bytes.load(Ordering::Relaxed), 0);
    }

    /// A sorted run whose entry lengths come back wrong gives an error when it is read; a range
    /// lookup below the run's first key does not read it.
    #[test]
    fn a_damaged_run_is_an_error_where_it_is_read() {
        let mut map: SortedSpill<(u32, u64), Item> = SortedSpill::new(dir(), usize::MAX);
        for i in 10..110u64 {
            map.insert((0, i), item(i), |_| Ok(())).unwrap();
        }
        map.budget = 0;
        map.insert((0, 110), item(110), |_| Ok(())).unwrap();
        assert_eq!(map.runs.len(), 1, "one run");
        let file = &mut map.runs[0].file;
        file.sync().unwrap();
        file.shared.file.write_all_at(&u32::MAX.to_le_bytes(), 0).unwrap();
        let mut seen = 0;
        map.visit_range(&(0, 0), &(0, 9), |_, _| seen += 1).unwrap();
        assert_eq!(seen, 0);
        assert_error(map.visit_range(&(0, 0), &(0, 50), |_, _| ()), past_end);
        assert_error(map.pop_while(|_| true, usize::MAX), past_end);
    }

    /// A sorted run with one byte of an entry changed inside its length is an error where that
    /// entry is read, not a value.
    #[test]
    fn a_run_entry_whose_bytes_changed_is_an_error() {
        let mut map: SortedSpill<(u32, u64), Item> = SortedSpill::new(dir(), 0);
        map.insert((0, 10), item(10), |_| Ok(())).unwrap();
        map.insert((0, 11), item(11), |_| Ok(())).unwrap();
        assert!(!map.runs.is_empty(), "spilled");
        let file = &mut map.runs[0].file;
        // The first entry's key, past its length and checksum.
        Damage::Flip.apply(file, 8 + 2);
        assert_error(map.pop_while(|_| true, usize::MAX), damaged);
    }

    /// A run whose entries have all been taken is deleted when they are, while another run still
    /// holds entries.
    #[test]
    fn a_drained_run_is_deleted_at_once() {
        let mut map: SortedSpill<(u32, u64), Item> = SortedSpill::new(dir(), usize::MAX);
        for i in 0..4 {
            map.insert((0, i), item(i), |_| Ok(())).unwrap();
        }
        map.budget = 0;
        map.insert((0, 4), item(4), |_| Ok(())).unwrap();
        map.budget = usize::MAX;
        for i in 10..14 {
            map.insert((0, i), item(i), |_| Ok(())).unwrap();
        }
        map.budget = 0;
        map.insert((0, 14), item(14), |_| Ok(())).unwrap();
        assert_eq!(map.runs.len(), 2, "two runs of disjoint keys");
        let live = map.dir.stats().live_bytes.load(Ordering::Relaxed);
        let taken = map.pop_while(|key| key.1 < 10, usize::MAX).unwrap();
        assert_eq!(taken.len(), 5);
        assert_eq!(map.runs.len(), 1, "the drained run is gone");
        assert!(map.dir.stats().live_bytes.load(Ordering::Relaxed) < live);
    }

    /// A list whose length is far beyond its bytes is an error (and reserves for at most
    /// [`PREALLOCATE`] bytes of values before it fails).
    #[test]
    fn a_bad_list_length_is_an_error() {
        let mut bytes = encoded(&(u64::MAX / 2), |n| n);
        bytes.extend([0u8; 64]);
        assert_error(decodes::<Vec<Template>>(&bytes), truncated);
    }

    /// A spill file that cannot be created is an error.
    #[test]
    fn a_spill_file_that_cannot_be_created_is_an_error() {
        let not_a_dir = tempfile::NamedTempFile::new().unwrap();
        let dir = SpillDir::new(vec![not_a_dir.path().join("sub")]);
        let mut spill = RecordSpill::new(dir.clone(), 0);
        assert!(spill.park(item(1)).is_err());
        let mut queue = SpillQueue::new(dir, 0);
        // The queue writes once a block is full.
        let result = (0..10).try_for_each(|n| queue.push_back(two_bytes(n)));
        assert!(result.is_err());
    }

    /// A termination request seen before a spill file is created is a cancellation: the step's
    /// result cancels the pipeline instead of failing it. Any other error passes through.
    #[test]
    fn a_termination_request_before_a_spill_file_cancels() {
        termination::set_test_request_on_this_thread(true);
        let mut spill = RecordSpill::new(dir(), 0);
        let error = spill.park(item(1)).map(drop).unwrap_err();
        termination::set_test_request_on_this_thread(false);
        assert!(is_cancellation(&error), "{error}");
        assert!(!is_cancellation(&io::Error::other("boom")));
    }

    #[rstest]
    fn a_run_and_its_index_share_one_directory_allocation() {
        let bases = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
        let dir = SpillDir::new(bases.iter().map(|b| b.path().to_path_buf()).collect());
        let first = dir.next_dir().unwrap();
        let writer = RunWriter::<u64>::new(&dir).unwrap();
        assert_eq!(dir.next_dir().unwrap(), first, "one allocation per run, not per file");
        drop(writer);
    }

    /// Spill files are spread across every directory, round robin, in directories of the join's
    /// own that go with the last handle.
    #[test]
    fn spill_files_are_spread_across_the_directories() {
        let bases = [tempfile::tempdir().unwrap(), tempfile::tempdir().unwrap()];
        let dir = SpillDir::new(bases.iter().map(|b| b.path().to_path_buf()).collect());
        let picks: Vec<PathBuf> = (0..4).map(|_| dir.next_dir().unwrap()).collect();
        for (i, pick) in picks.iter().enumerate() {
            assert!(pick.starts_with(bases[i % 2].path()), "{i}: {}", pick.display());
            assert_ne!(pick, bases[i % 2].path(), "a directory of the join's own");
        }
        let mut spill = RecordSpill::new(dir.clone(), 0);
        let parked = spill.park(item(3)).unwrap();
        assert_eq!(spill.take(parked).unwrap(), item(3));
        drop((spill, dir));
        assert!(picks.iter().all(|pick| !pick.exists()), "removed with the last handle");
    }
}

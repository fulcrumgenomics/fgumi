//! Reports a multi-input sort that is stuck waiting on one of several streams.
//!
//! Inputs are read one after another, so one program writing several of them
//! (`tee` into two FIFOs) can block on a FIFO that is not being read yet while
//! the sort waits on another. Neither side can tell; this says so in the log
//! instead of hanging silently. It never stops the run: a slow producer looks
//! the same.

use std::collections::HashSet;
use std::fs::File;
use std::io::{self, Read};
use std::path::Path;
use std::sync::{Arc, Weak};
use std::time::{Duration, Instant};

use parking_lot::Mutex;

/// How long one open or read of a stream may wait before it is reported.
pub(super) const STALL_THRESHOLD: Duration = Duration::from_secs(30);

/// The open or read in progress, if any. One is enough: an input is opened or
/// read only after the one before it has been prepared, or has ended.
#[derive(Default)]
struct State {
    wait: Option<(Arc<str>, Instant)>,
    /// The inputs already reported.
    reported: HashSet<Arc<str>>,
    ended: bool,
}

/// Watches the stream inputs of a multi-input sort. Clones share one watcher
/// thread, which ends after the last clone drops or [`Self::end`] is called.
#[derive(Clone)]
pub(super) struct StreamWatch(Arc<Mutex<State>>);

impl StreamWatch {
    /// Watch `streams` stream inputs, passing `report` one message for each input
    /// that keeps an open or read waiting for `threshold`. `None` with fewer than
    /// two, which cannot block each other.
    pub(super) fn start(
        streams: usize,
        threshold: Duration,
        report: impl Fn(String) + Send + 'static,
    ) -> io::Result<Option<Self>> {
        if streams < 2 {
            return Ok(None);
        }
        let watch = Self(Arc::default());
        let state: Weak<Mutex<State>> = Arc::downgrade(&watch.0);
        std::thread::Builder::new().name("fgumi-stream-watch".into()).spawn(move || {
            loop {
                std::thread::sleep(threshold / 4);
                let Some(state) = state.upgrade() else { return };
                let mut state = state.lock();
                if state.ended {
                    return;
                }
                if let Some(message) = state.overdue(threshold) {
                    drop(state);
                    report(message);
                }
            }
        })?;
        Ok(Some(watch))
    }

    /// Stop watching: the only stream left cannot block another.
    pub(super) fn end(&self) {
        self.0.lock().ended = true;
    }

    /// Open the stream input named `label`, which waits for a FIFO's writer.
    pub(super) fn open(&self, label: &str, path: &Path) -> io::Result<File> {
        self.waiting(&label.into(), || File::open(path))
    }

    /// Watch the reads of the stream input named `label`.
    pub(super) fn reader(&self, label: &str, inner: Box<dyn Read + Send>) -> Box<dyn Read + Send> {
        Box::new(WatchedReader { inner, label: label.into(), watch: self.clone() })
    }

    fn waiting<T>(&self, label: &Arc<str>, operation: impl FnOnce() -> T) -> T {
        self.0.lock().wait = Some((Arc::clone(label), Instant::now()));
        let result = operation();
        self.0.lock().wait = None;
        result
    }
}

impl State {
    /// The message for a wait of at least `threshold`, once per input.
    fn overdue(&mut self, threshold: Duration) -> Option<String> {
        let (label, since) = self.wait.as_ref()?;
        if since.elapsed() < threshold || !self.reported.insert(Arc::clone(label)) {
            return None;
        }
        Some(format!(
            "{label}: still waiting for data after {} seconds. Inputs are read one at a time, so \
             one program writing several of them (such as tee) can block on an input that is not \
             being read yet and never finish; if so, use a separate program or a regular file for \
             each input",
            threshold.as_secs()
        ))
    }
}

struct WatchedReader {
    inner: Box<dyn Read + Send>,
    label: Arc<str>,
    watch: StreamWatch,
}

impl Read for WatchedReader {
    fn read(&mut self, output: &mut [u8]) -> io::Result<usize> {
        self.watch.waiting(&self.label, || self.inner.read(output))
    }
}

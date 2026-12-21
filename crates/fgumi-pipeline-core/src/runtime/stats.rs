//! Per-step pipeline statistics: dispatch counts, outcome breakdown, and
//! cumulative `try_run` time. Indexed by `StepIdx` so it works for any
//! chain shape.
//!
//! Stats are opt-in. When `PipelineConfig::stats` is `Some(arc)`, the
//! worker loop times each `dispatch_one_step` call and records the
//! outcome. When `None`, the loop pays no extra cost.
//!
//! ## What's recorded
//!
//! Per step:
//!   - `try_run_total` — total `try_run_erased` dispatches that returned
//!     a result (excluding `Skip` entries).
//!   - `progress_count` — `StepOutcome::Progress`.
//!   - `no_progress_count` — `StepOutcome::NoProgress`.
//!   - `contention_count` — `StepOutcome::Contention` (Serial step mutex
//!     held by another worker; or skipped via `try_lock`). Always 0 under the
//!     fused single-thread driver, which holds no mutex and never contends.
//!   - `capped_count` — `StepOutcome::Capped` (a `Parallel` step refused
//!     admission by its shared `PhaseCap`). Kept apart from `contention_count`
//!     so a deliberately binding `--sort-threads`/`--merge-threads` cap is
//!     reported as a cap, not as mutex thrash. Not a column of the step table
//!     (its layout is stable for log parsers); listed below it when nonzero.
//!   - `finished_count` — `StepOutcome::Finished` (any step on end-of-stream:
//!     source, mid, or sink all record `Finished` once their inputs drain).
//!   - `error_count` — `try_run_erased` returned `Err`.
//!   - `total_run_ns` — cumulative wall time across all dispatches.
//!
//! Per edge, when instrumentation is on:
//!   - Queue-depth samples. [`crate::runtime::sampler::sample_once`] reads each
//!     registered edge's occupancy and feeds
//!     [`EdgeMetrics::record_depth`](crate::runtime::metrics::EdgeMetrics::record_depth);
//!     [`PipelineStats::snapshot_with_edges`] turns the histogram into the
//!     per-edge occupancy on [`EdgeStatsSnapshot`]. Plain
//!     [`snapshot`](PipelineStats::snapshot) leaves `edges` empty.
//!
//! ## What's *not* recorded yet
//!
//! - Per-thread step counts. Legacy carries per-`(thread, step)` counters
//!   for bottleneck attribution. Useful for the rebalancer (#17) port,
//!   not for first-cut observability. Deferred until the rebalancer
//!   work lands.

use std::fmt;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

use crate::runtime::coarse_clock::coarse_now_ns;
use crate::runtime::event_count::WaitOutcome;
use crate::step::StepOutcome;
use crate::topology::StepIdx;

/// Atomic counters for a single step.
#[derive(Debug)]
pub struct StepStats {
    /// Total `try_run` dispatches (every outcome, including errors).
    pub try_run_total: AtomicU64,
    /// Dispatches that returned `StepOutcome::Progress`.
    pub progress_count: AtomicU64,
    /// Dispatches that returned `StepOutcome::NoProgress`.
    pub no_progress_count: AtomicU64,
    /// Dispatches that returned `StepOutcome::Contention`.
    pub contention_count: AtomicU64,
    /// Dispatches that returned `StepOutcome::Capped`.
    pub capped_count: AtomicU64,
    /// Dispatches that returned `StepOutcome::Finished`.
    pub finished_count: AtomicU64,
    /// Dispatches that returned an error from `try_run_erased`.
    pub error_count: AtomicU64,
    /// Cumulative wall-ns spent inside `try_run` across all dispatches.
    pub total_run_ns: AtomicU64,
    /// Wall ns from pipeline start to the start of this step's FIRST
    /// Progress dispatch. `u64::MAX` until set. Lets us see when each
    /// step actually first did useful work.
    pub first_progress_ns: AtomicU64,
    /// Wall ns from pipeline start to the END of this step's LAST
    /// Progress dispatch. Updated on every Progress (monotonic max).
    /// `0` if the step never made progress, but `0` is also a real value on
    /// the coarse clock (progress inside its first tick): test
    /// `first_progress_ns == u64::MAX` for "never progressed".
    pub last_progress_ns: AtomicU64,
    /// `notify_one` calls issued on this step's `Progress` or flushed retry
    /// (any outcome).
    pub notifies_issued: AtomicU64,
    /// Of those, calls that found no armed or parked event-count waiter.
    pub notifies_no_waiters: AtomicU64,
    /// Of those, calls that found a waiter but left it parked: the concurrency
    /// ceiling was reached (`NotifyOutcome::Suppressed`).
    pub notifies_suppressed: AtomicU64,
    /// `Thread::unpark` calls issued on this step's `Progress` or flushed retry
    /// (driver / pinned-worker targets, or the step's own thread, for a
    /// same-thread consumer of a flushed retry). A forward wake to a driver or
    /// pinned worker is issued only when the target is armed for its timer
    /// park (`WakePlan`'s parking bit, unconditional in a one-thread plan): a
    /// wake to a running target is skipped, and not counted, since that
    /// target's re-poll sees the push. So this is not one per `Progress`.
    pub unparks_issued: AtomicU64,
    /// Holder records this step's pops claimed: threads whose push into this
    /// step's input was rejected, taken when the pop made room. A claimed
    /// holder is `unpark`ed only if it is armed for its timer park (the
    /// parking bit); a running one re-polls on its own. So this counts claims,
    /// not unparks.
    pub reverse_wakes: AtomicU64,
    /// `Pool` wakes that found no event-count waiter and unparked a worker that
    /// was idling on its own timer instead: one armed for a timer park
    /// (pinned, or holding an item), else one parked only because a phase cap
    /// refused it (when the consumer's cap has a free permit).
    pub direct_fallbacks: AtomicU64,
    /// Gated output branches that pushed nothing on a `Progress` (or
    /// flushed-retry) dispatch, so their wake was skipped: one
    /// per such branch, not per dispatch.
    pub gated_off: AtomicU64,
    /// `PoolHandle::request_worker` calls from this step that woke a parked pool worker.
    pub pool_requests_woken: AtomicU64,
    /// `PoolHandle::request_worker` calls from this step that found no other
    /// worker to wake.
    pub pool_requests_all_awake: AtomicU64,
    /// `PoolHandle::request_worker` calls from this step suppressed because an
    /// earlier event-count request was still unacknowledged.
    pub pool_requests_pending: AtomicU64,
    /// `StepWaker::wake` calls for this step that unparked a parked host or
    /// notified the pool.
    pub side_wakes_delivered: AtomicU64,
    /// `StepWaker::wake` calls for this step that found the host running (it
    /// re-polls on its own) or no pool waiter to wake.
    pub side_wakes_running: AtomicU64,
    /// Items this step held and later pushed: a push into one of its
    /// byte-bounded output edges was refused back to the step, and a later
    /// successful push into that edge (or a reorder stash insert that accepted
    /// the item) released it. Only a direct branch refuses (budget reached): an
    /// ordered branch accepts every push, a transport refusal it turns into a
    /// stash insert is not a hold, and its bound shows as admission holds
    /// instead (`StatsSnapshot::admission`). Measured at the `ByteBoundedQueue` transport
    /// while stats are on, so it counts every holding step — whatever slot type
    /// it uses and whether its retry reports `NoProgress` or `Contention` — and
    /// nothing that is not a refusal (an admission-cap refusal, a Serial lock)
    /// is counted. A `Parallel` step's holds are timed per clone (its thread);
    /// any other step's per step, so a `Serial` step's held item flushed by a
    /// different worker ends its hold. Count-bounded and unbounded edges carry
    /// no hold clock.
    pub holds: AtomicU64,
    /// Retries of a held item that were rejected again.
    pub held_retries: AtomicU64,
    /// Sum over holds of (first rejection → successful push) wall time.
    pub held_wait_ns: AtomicU64,
    /// The longest single hold.
    pub held_wait_max_ns: AtomicU64,
    /// Log2 histogram of hold waits in microseconds (bucket `i` = `[2^i, 2^(i+1))` µs,
    /// bucket 0 also takes waits under 1 µs, the last bucket everything above).
    /// The decision rules are stated as p99, which a sum and a max cannot give.
    pub held_wait_hist: [AtomicU64; HELD_HIST_BUCKETS],
}

/// Buckets of the per-step hold-wait histogram.
pub const HELD_HIST_BUCKETS: usize = 32;

/// What one dispatch's wakes did, handed to [`PipelineStats::record_wake`].
/// Small integers (a step has at most a handful of output branches per
/// dispatch). Returned by value from the wake path; recorded only when stats
/// are on.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(crate) struct WakeCounts {
    /// Event-count notifies that woke a waiter.
    pub notified: u8,
    /// Event-count notifies that found no waiter.
    pub no_waiters: u8,
    /// Event-count notifies the concurrency ceiling suppressed.
    pub suppressed: u8,
    /// Direct `Thread::unpark` forward wakes (driver or pinned worker).
    pub unparked: u8,
    /// Holder records this dispatch's pop claimed (each `unpark`ed only if
    /// armed for its timer park; see [`StepStats::reverse_wakes`]).
    pub reverse: u8,
    /// `Pool` wakes delivered by unparking a timer-parked worker.
    pub fallback: u8,
    /// Gated branches that pushed nothing, so their wake was skipped.
    pub gated_off: u8,
}

impl Default for StepStats {
    fn default() -> Self {
        Self {
            try_run_total: AtomicU64::new(0),
            progress_count: AtomicU64::new(0),
            no_progress_count: AtomicU64::new(0),
            contention_count: AtomicU64::new(0),
            capped_count: AtomicU64::new(0),
            finished_count: AtomicU64::new(0),
            error_count: AtomicU64::new(0),
            total_run_ns: AtomicU64::new(0),
            first_progress_ns: AtomicU64::new(u64::MAX),
            last_progress_ns: AtomicU64::new(0),
            notifies_issued: AtomicU64::new(0),
            notifies_no_waiters: AtomicU64::new(0),
            notifies_suppressed: AtomicU64::new(0),
            unparks_issued: AtomicU64::new(0),
            reverse_wakes: AtomicU64::new(0),
            direct_fallbacks: AtomicU64::new(0),
            gated_off: AtomicU64::new(0),
            pool_requests_woken: AtomicU64::new(0),
            pool_requests_all_awake: AtomicU64::new(0),
            pool_requests_pending: AtomicU64::new(0),
            side_wakes_delivered: AtomicU64::new(0),
            side_wakes_running: AtomicU64::new(0),
            holds: AtomicU64::new(0),
            held_retries: AtomicU64::new(0),
            held_wait_ns: AtomicU64::new(0),
            held_wait_max_ns: AtomicU64::new(0),
            held_wait_hist: std::array::from_fn(|_| AtomicU64::new(0)),
        }
    }
}

impl StepStats {
    fn snapshot(&self) -> StepStatsSnapshot {
        StepStatsSnapshot {
            try_run_total: self.try_run_total.load(Ordering::Relaxed),
            progress_count: self.progress_count.load(Ordering::Relaxed),
            no_progress_count: self.no_progress_count.load(Ordering::Relaxed),
            contention_count: self.contention_count.load(Ordering::Relaxed),
            capped_count: self.capped_count.load(Ordering::Relaxed),
            finished_count: self.finished_count.load(Ordering::Relaxed),
            error_count: self.error_count.load(Ordering::Relaxed),
            total_run_ns: self.total_run_ns.load(Ordering::Relaxed),
            first_progress_ns: self.first_progress_ns.load(Ordering::Relaxed),
            last_progress_ns: self.last_progress_ns.load(Ordering::Relaxed),
            notifies_issued: self.notifies_issued.load(Ordering::Relaxed),
            notifies_no_waiters: self.notifies_no_waiters.load(Ordering::Relaxed),
            notifies_suppressed: self.notifies_suppressed.load(Ordering::Relaxed),
            unparks_issued: self.unparks_issued.load(Ordering::Relaxed),
            reverse_wakes: self.reverse_wakes.load(Ordering::Relaxed),
            direct_fallbacks: self.direct_fallbacks.load(Ordering::Relaxed),
            gated_off: self.gated_off.load(Ordering::Relaxed),
            pool_requests_woken: self.pool_requests_woken.load(Ordering::Relaxed),
            pool_requests_all_awake: self.pool_requests_all_awake.load(Ordering::Relaxed),
            pool_requests_pending: self.pool_requests_pending.load(Ordering::Relaxed),
            side_wakes_delivered: self.side_wakes_delivered.load(Ordering::Relaxed),
            side_wakes_running: self.side_wakes_running.load(Ordering::Relaxed),
            holds: self.holds.load(Ordering::Relaxed),
            held_retries: self.held_retries.load(Ordering::Relaxed),
            held_wait_ns: self.held_wait_ns.load(Ordering::Relaxed),
            held_wait_max_ns: self.held_wait_max_ns.load(Ordering::Relaxed),
            held_wait_hist: std::array::from_fn(|i| self.held_wait_hist[i].load(Ordering::Relaxed)),
        }
    }
}

/// Upper bound on per-worker utilization slots. Worker `thread_id`s index the
/// `worker_busy_ns` / `worker_idle_ns` arrays; ids at or above this are not
/// tracked (a no-op, never a panic). Sized well above any realistic
/// `--threads`, so a fixed array avoids threading `num_workers` through every
/// `PipelineStats::new` call site.
const MAX_TRACKED_WORKERS: usize = 512;

/// Nanoseconds since `start`, saturating into a `u64` (a `u64` of ns is ~584
/// years, so the cap only avoids a `u128`-to-`u64` panic path on an absurd
/// clock). For steps and stages that time their own work.
#[must_use]
pub fn elapsed_ns(start: std::time::Instant) -> u64 {
    u64::try_from(start.elapsed().as_nanos()).unwrap_or(u64::MAX)
}

/// The clock [`PipelineStats`] times step dispatches and worker busy sections
/// with: one or two reads per dispatch, so its cost scales with the dispatch
/// rate (hundreds of thousands per second on a busy pool). Idle and park
/// timing always uses [`Instant`]: a park already reads the clock for its
/// timeout, and its timed-out/unparked split compares against a sub-ms
/// deadline.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TimingResolution {
    /// [`Instant`]: exact per dispatch. Each read costs a system call where the
    /// kernel clock source cannot be read from user space (e.g. `hpet`).
    #[default]
    Precise,
    /// `CLOCK_MONOTONIC_COARSE` on Linux (`Instant` elsewhere): never a system
    /// call, but on Linux it ticks in steps of
    /// 1 to 10 ms, so per-step and per-worker totals are estimates (accurate in
    /// aggregate over many dispatches; sub-ms totals are noise).
    Coarse,
}

/// Per-step counter container. Sized to match the pipeline's chain length;
/// callers obtain one via `Pipeline::stats()`.
#[derive(Debug)]
pub struct PipelineStats {
    steps: Box<[StepStats]>,
    step_names: Box<[&'static str]>,
    /// Per-worker wall-ns spent dispatching (the sticky + round-robin work
    /// section of `run_worker_loop`), indexed by `WorkerCore::thread_id`.
    worker_busy_ns: Box<[AtomicU64]>,
    /// Per-worker wall-ns spent in the no-progress backoff sleep (idle/blocked
    /// waiting for upstream work), indexed by `thread_id`. Together with
    /// `worker_busy_ns` this answers "are workers utilised, or blocked".
    worker_idle_ns: Box<[AtomicU64]>,
    /// Per-step wall-ns a `StepKind::Detached` step's dedicated thread spent
    /// inside `try_run` (busy) and parked on its backoff (idle), indexed by
    /// `step_idx`. Detached threads have no `WorkerCore::thread_id`, so they are
    /// tracked here separately and are intentionally EXCLUDED from the pool
    /// utilisation line (which only sums `worker_busy_ns` / `worker_idle_ns`).
    /// Reported on their own line so the legacy "N + 2" split is visible without
    /// diluting the N-worker pool%.
    detached_busy_ns: Box<[AtomicU64]>,
    detached_idle_ns: Box<[AtomicU64]>,
    /// Per-step count of backoff-park events on a `StepKind::Detached` step's
    /// dedicated thread (one per [`backoff_park`](crate::runtime::detached) call),
    /// indexed by `step_idx`. With `detached_idle_ns` this gives the average park
    /// duration and the park-to-progress ratio — the signal for whether the
    /// backoff (vs a precise per-slot condvar) adds latency on the merge's path.
    detached_park_events: Box<[AtomicU64]>,
    /// Per-worker event-count wait outcomes (`WaitOutcome::{Woken, Notified,
    /// TimedOut}`), indexed by `thread_id`. A pool whose waits mostly time out
    /// is being fed by its timer, not by wakes.
    ec_waits_woken_fast: Box<[AtomicU64]>,
    ec_waits_notified: Box<[AtomicU64]>,
    ec_waits_timed_out: Box<[AtomicU64]>,
    /// Per-worker timer parks (pinned workers, the lone worker of a one-worker
    /// run, holders): returned early (unparked or spurious) vs ran to the deadline.
    timer_parks_unparked: Box<[AtomicU64]>,
    timer_parks_timed_out: Box<[AtomicU64]>,
    /// Per-step driver park outcomes (attributed like `detached_park_events`).
    detached_park_unparked: Box<[AtomicU64]>,
    detached_park_timed_out: Box<[AtomicU64]>,
    /// Anchor for first/last-progress timestamps on the precise clock. Set at
    /// `PipelineStats` construction; all `first_progress_ns` /
    /// `last_progress_ns` values are wall-ns elapsed from this anchor or from
    /// `pipeline_start_coarse_ns`, whichever `timing` selects.
    pipeline_start: Instant,
    /// The same anchor on the coarse clock (`coarse_now_ns` at construction).
    pipeline_start_coarse_ns: u64,
    /// Which of the two anchors [`Self::elapsed_ns`] reads.
    timing: TimingResolution,
    /// Ordered-edge admission totals over the run's gates (see
    /// [`crate::ordered_admission`]), folded in by `Pipeline::run` at the end.
    admission: parking_lot::Mutex<crate::ordered_admission::AdmissionCounts>,
}

impl PipelineStats {
    /// Construct a stats container sized to `step_names.len()`. Each step's
    /// counters start at zero. Wrap in `Arc` to share across worker threads.
    #[must_use]
    pub fn new(step_names: Vec<&'static str>) -> Self {
        let steps = (0..step_names.len()).map(|_| StepStats::default()).collect::<Vec<_>>();
        let worker_busy_ns =
            (0..MAX_TRACKED_WORKERS).map(|_| AtomicU64::new(0)).collect::<Vec<_>>();
        let worker_idle_ns =
            (0..MAX_TRACKED_WORKERS).map(|_| AtomicU64::new(0)).collect::<Vec<_>>();
        let n_steps = steps.len();
        let detached_busy_ns = (0..n_steps).map(|_| AtomicU64::new(0)).collect::<Vec<_>>();
        let detached_idle_ns = (0..n_steps).map(|_| AtomicU64::new(0)).collect::<Vec<_>>();
        let detached_park_events = (0..n_steps).map(|_| AtomicU64::new(0)).collect::<Vec<_>>();
        let per_worker = || (0..MAX_TRACKED_WORKERS).map(|_| AtomicU64::new(0)).collect();
        let per_step = || (0..n_steps).map(|_| AtomicU64::new(0)).collect();
        Self {
            ec_waits_woken_fast: per_worker(),
            ec_waits_notified: per_worker(),
            ec_waits_timed_out: per_worker(),
            timer_parks_unparked: per_worker(),
            timer_parks_timed_out: per_worker(),
            detached_park_unparked: per_step(),
            detached_park_timed_out: per_step(),
            steps: steps.into_boxed_slice(),
            step_names: step_names.into_boxed_slice(),
            worker_busy_ns: worker_busy_ns.into_boxed_slice(),
            worker_idle_ns: worker_idle_ns.into_boxed_slice(),
            detached_busy_ns: detached_busy_ns.into_boxed_slice(),
            detached_idle_ns: detached_idle_ns.into_boxed_slice(),
            detached_park_events: detached_park_events.into_boxed_slice(),
            pipeline_start: Instant::now(),
            pipeline_start_coarse_ns: coarse_now_ns(),
            timing: TimingResolution::Precise,
            admission: parking_lot::Mutex::default(),
        }
    }

    /// Add one ordered edge's admission counters to the run's totals.
    pub fn record_admission(&self, c: crate::ordered_admission::AdmissionCounts) {
        let mut a = self.admission.lock();
        a.holds += c.holds;
        a.wakes += c.wakes;
        a.missed_wakes += c.missed_wakes;
    }

    /// Time dispatches and busy sections on the `timing` clock (the default
    /// is [`TimingResolution::Precise`]).
    #[must_use]
    pub fn with_timing(mut self, timing: TimingResolution) -> Self {
        self.timing = timing;
        self
    }

    /// The clock dispatches and busy sections are timed on.
    #[must_use]
    pub fn timing(&self) -> TimingResolution {
        self.timing
    }

    /// Accumulate `ns` of `try_run` (busy) time for a `StepKind::Detached`
    /// step's dedicated thread, keyed by `step_idx`. Excluded from pool
    /// utilisation; reported on the Detached line. Out-of-range steps are a
    /// silent no-op.
    #[inline]
    pub fn record_detached_busy(&self, step: StepIdx, ns: u64) {
        if let Some(c) = self.detached_busy_ns.get(step.0) {
            c.fetch_add(ns, Ordering::Relaxed);
        }
    }

    /// Accumulate `ns` of backoff-park (idle) time for a `StepKind::Detached`
    /// step's dedicated thread, keyed by `step_idx`. Excluded from pool
    /// utilisation; reported on the Detached line.
    #[inline]
    pub fn record_detached_idle(&self, step: StepIdx, ns: u64) {
        if let Some(c) = self.detached_idle_ns.get(step.0) {
            c.fetch_add(ns, Ordering::Relaxed);
        }
    }

    /// Increment the backoff-park event count for a `StepKind::Detached` step's
    /// dedicated thread (called once per park). Out-of-range steps are a silent
    /// no-op.
    #[inline]
    pub fn record_detached_park(&self, step: StepIdx) {
        if let Some(c) = self.detached_park_events.get(step.0) {
            c.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// Accumulate one dispatch's wake report for `step`. Stats-on only — the
    /// driver calls this with the report the wake path returned by value.
    #[inline]
    pub(crate) fn record_wake(&self, step: StepIdx, r: WakeCounts) {
        let Some(s) = self.steps.get(step.0) else { return };
        s.notifies_issued.fetch_add(
            u64::from(r.notified) + u64::from(r.no_waiters) + u64::from(r.suppressed),
            Ordering::Relaxed,
        );
        s.notifies_no_waiters.fetch_add(u64::from(r.no_waiters), Ordering::Relaxed);
        s.notifies_suppressed.fetch_add(u64::from(r.suppressed), Ordering::Relaxed);
        s.unparks_issued.fetch_add(u64::from(r.unparked), Ordering::Relaxed);
        s.reverse_wakes.fetch_add(u64::from(r.reverse), Ordering::Relaxed);
        s.direct_fallbacks.fetch_add(u64::from(r.fallback), Ordering::Relaxed);
        s.gated_off.fetch_add(u64::from(r.gated_off), Ordering::Relaxed);
    }

    /// Count one `PoolHandle::request_worker` outcome for `step`
    /// (`Unavailable` — no pool to ask — is not counted).
    #[inline]
    pub(crate) fn record_pool_request(
        &self,
        step: StepIdx,
        outcome: crate::runtime::wake::PoolRequest,
    ) {
        use crate::runtime::wake::PoolRequest;
        let Some(s) = self.steps.get(step.0) else { return };
        let c = match outcome {
            PoolRequest::Woken => &s.pool_requests_woken,
            PoolRequest::AllAwake => &s.pool_requests_all_awake,
            PoolRequest::Pending => &s.pool_requests_pending,
            PoolRequest::Unavailable => return,
        };
        c.fetch_add(1, Ordering::Relaxed);
    }

    /// Count one `StepWaker::wake` outcome for `step` (`Unavailable` is not
    /// counted).
    #[inline]
    pub(crate) fn record_side_wake(&self, step: StepIdx, outcome: crate::runtime::wake::SideWake) {
        use crate::runtime::wake::SideWake;
        let Some(s) = self.steps.get(step.0) else { return };
        let c = match outcome {
            SideWake::Delivered => &s.side_wakes_delivered,
            SideWake::Running => &s.side_wakes_running,
            SideWake::Unavailable => return,
        };
        c.fetch_add(1, Ordering::Relaxed);
    }

    /// One held item of `step` was released after `wait_ns`.
    #[inline]
    pub fn record_hold(&self, step: StepIdx, wait_ns: u64) {
        let Some(s) = self.steps.get(step.0) else { return };
        s.holds.fetch_add(1, Ordering::Relaxed);
        s.held_wait_ns.fetch_add(wait_ns, Ordering::Relaxed);
        s.held_wait_max_ns.fetch_max(wait_ns, Ordering::Relaxed);
        let us = wait_ns / 1_000;
        let bucket = if us == 0 { 0 } else { us.ilog2() as usize }.min(HELD_HIST_BUCKETS - 1);
        s.held_wait_hist[bucket].fetch_add(1, Ordering::Relaxed);
    }

    /// A retry of a held item of `step` was rejected again.
    #[inline]
    pub fn record_held_retry(&self, step: StepIdx) {
        if let Some(s) = self.steps.get(step.0) {
            s.held_retries.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// One event-count wait on pool `worker` ended with `outcome`.
    #[inline]
    pub fn record_ec_wait(&self, worker: usize, outcome: WaitOutcome) {
        let arr = match outcome {
            WaitOutcome::Woken => &self.ec_waits_woken_fast,
            WaitOutcome::Notified => &self.ec_waits_notified,
            WaitOutcome::TimedOut => &self.ec_waits_timed_out,
        };
        if let Some(c) = arr.get(worker) {
            c.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// One timed park on pool `worker` (its timer, not the event-count):
    /// `timed_out` when it ran to its deadline.
    #[inline]
    pub fn record_timer_park(&self, worker: usize, timed_out: bool) {
        let arr = if timed_out { &self.timer_parks_timed_out } else { &self.timer_parks_unparked };
        if let Some(c) = arr.get(worker) {
            c.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// One driver park attributed to `step`: `timed_out` when it ran to its deadline
    /// (timer slack can misclassify a late unpark as a timeout — the conservative
    /// direction, since a timeout is the signal that a wake is missing).
    #[inline]
    pub fn record_detached_park_outcome(&self, step: StepIdx, timed_out: bool) {
        let arr =
            if timed_out { &self.detached_park_timed_out } else { &self.detached_park_unparked };
        if let Some(c) = arr.get(step.0) {
            c.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// Accumulate `ns` of dispatch (busy) time for `worker` (its `thread_id`).
    /// Ids `>= MAX_TRACKED_WORKERS` are silently dropped.
    #[inline]
    pub fn record_worker_busy(&self, worker: usize, ns: u64) {
        if let Some(c) = self.worker_busy_ns.get(worker) {
            c.fetch_add(ns, Ordering::Relaxed);
        }
    }

    /// Accumulate `ns` of backoff-sleep (idle) time for `worker`.
    #[inline]
    pub fn record_worker_idle(&self, worker: usize, ns: u64) {
        if let Some(c) = self.worker_idle_ns.get(worker) {
            c.fetch_add(ns, Ordering::Relaxed);
        }
    }

    /// Wall ns elapsed since pipeline start, on the [`Self::timing`] clock.
    /// Used by the driver to stamp per-step first/last progress timestamps and
    /// to time dispatches and busy sections (see [`Self::ns_since`]).
    #[inline]
    #[must_use]
    pub fn elapsed_ns(&self) -> u64 {
        match self.timing {
            TimingResolution::Precise => elapsed_ns(self.pipeline_start),
            TimingResolution::Coarse => {
                coarse_now_ns().saturating_sub(self.pipeline_start_coarse_ns)
            }
        }
    }

    /// Wall ns from `start_ns` (an earlier [`Self::elapsed_ns`]) to now.
    #[inline]
    #[must_use]
    pub fn ns_since(&self, start_ns: u64) -> u64 {
        self.elapsed_ns().saturating_sub(start_ns)
    }

    /// Wall ns elapsed since pipeline start on the precise clock, whatever
    /// [`Self::timing`] is. For whole-run rates (the per-edge table), which a
    /// tick-quantized wall time would skew on a short run.
    #[must_use]
    pub fn precise_elapsed_ns(&self) -> u64 {
        elapsed_ns(self.pipeline_start)
    }

    #[must_use]
    pub fn n_steps(&self) -> usize {
        self.steps.len()
    }

    #[must_use]
    pub fn step_name(&self, step: StepIdx) -> &'static str {
        self.step_names[step.0]
    }

    /// Record a successful `try_run_erased` outcome for the given step.
    /// Hot path: relaxed atomics, no allocation, no locking. `start_ns`
    /// is wall-ns at dispatch start, relative to pipeline start on the
    /// [`Self::elapsed_ns`] clock;
    /// `elapsed_ns` is the dispatch duration. On `Progress` we stamp
    /// the step's first/last active timestamps.
    ///
    /// # Panics
    ///
    /// Panics if `step` is outside `self.steps` — it indexes directly rather than
    /// using `.get()`. That is deliberate and asymmetric with the detached
    /// recorders (`record_detached_busy` and friends), which silently no-op on an
    /// out-of-range index: an out-of-range `StepIdx` reaching *this* path is a
    /// driver bug that would otherwise silently lose every sample for the step, so
    /// it should be loud. Do not assume the detached recorders' no-op contract
    /// here.
    #[inline]
    pub fn record(&self, step: StepIdx, outcome: StepOutcome, start_ns: u64, elapsed_ns: u64) {
        let s = &self.steps[step.0];
        s.try_run_total.fetch_add(1, Ordering::Relaxed);
        s.total_run_ns.fetch_add(elapsed_ns, Ordering::Relaxed);
        match outcome {
            StepOutcome::Progress => {
                s.progress_count.fetch_add(1, Ordering::Relaxed);
                // CAS-min first_progress_ns (initially u64::MAX).
                let mut cur = s.first_progress_ns.load(Ordering::Relaxed);
                while start_ns < cur {
                    match s.first_progress_ns.compare_exchange_weak(
                        cur,
                        start_ns,
                        Ordering::Relaxed,
                        Ordering::Relaxed,
                    ) {
                        Ok(_) => break,
                        Err(seen) => cur = seen,
                    }
                }
                // last_progress_ns = max(last, start + elapsed).
                let end_ns = start_ns.saturating_add(elapsed_ns);
                let mut cur = s.last_progress_ns.load(Ordering::Relaxed);
                while end_ns > cur {
                    match s.last_progress_ns.compare_exchange_weak(
                        cur,
                        end_ns,
                        Ordering::Relaxed,
                        Ordering::Relaxed,
                    ) {
                        Ok(_) => break,
                        Err(seen) => cur = seen,
                    }
                }
            }
            StepOutcome::NoProgress => {
                s.no_progress_count.fetch_add(1, Ordering::Relaxed);
            }
            StepOutcome::Contention => {
                s.contention_count.fetch_add(1, Ordering::Relaxed);
            }
            StepOutcome::Capped => {
                s.capped_count.fetch_add(1, Ordering::Relaxed);
            }
            StepOutcome::Finished => {
                s.finished_count.fetch_add(1, Ordering::Relaxed);
            }
        }
    }

    /// Record an error returned by `try_run_erased`. Counted toward
    /// `try_run_total` and `total_run_ns`; outcome buckets are not bumped.
    ///
    /// # Panics
    ///
    /// Panics if `step` is outside `self.steps` — it indexes directly rather than
    /// using `.get()`. That is deliberate and asymmetric with the detached
    /// recorders (`record_detached_busy` and friends), which silently no-op on an
    /// out-of-range index: an out-of-range `StepIdx` reaching *this* path is a
    /// driver bug that would otherwise silently lose every sample for the step, so
    /// it should be loud. Do not assume the detached recorders' no-op contract
    /// here.
    #[inline]
    pub fn record_error(&self, step: StepIdx, _start_ns: u64, elapsed_ns: u64) {
        let s = &self.steps[step.0];
        s.try_run_total.fetch_add(1, Ordering::Relaxed);
        s.error_count.fetch_add(1, Ordering::Relaxed);
        s.total_run_ns.fetch_add(elapsed_ns, Ordering::Relaxed);
    }

    /// Snapshot all per-step counters into an owned, lock-free struct
    /// suitable for printing or further analysis.
    #[must_use]
    pub fn snapshot(&self) -> StatsSnapshot {
        let steps = self
            .steps
            .iter()
            .zip(self.step_names.iter())
            .map(|(stats, &name)| (name, stats.snapshot()))
            .collect();
        // Only workers that recorded any activity (busy or idle) — the array is
        // sized to MAX_TRACKED_WORKERS but typically few slots are live.
        let workers = (0..self.worker_busy_ns.len())
            .map(|w| {
                (
                    w,
                    self.worker_busy_ns[w].load(Ordering::Relaxed),
                    self.worker_idle_ns[w].load(Ordering::Relaxed),
                )
            })
            .filter(|(_, busy, idle)| *busy != 0 || *idle != 0)
            .collect();
        let load = |a: &[AtomicU64], i: usize| a[i].load(Ordering::Relaxed);
        let worker_waits = (0..MAX_TRACKED_WORKERS)
            .map(|w| {
                (
                    w,
                    load(&self.ec_waits_woken_fast, w),
                    load(&self.ec_waits_notified, w),
                    load(&self.ec_waits_timed_out, w),
                    load(&self.timer_parks_unparked, w),
                    load(&self.timer_parks_timed_out, w),
                )
            })
            .filter(|&(_, a, b, c, d, e)| a | b | c | d | e != 0)
            .collect();
        let detached_park_outcomes = (0..self.steps.len())
            .map(|s| {
                (s, load(&self.detached_park_unparked, s), load(&self.detached_park_timed_out, s))
            })
            .filter(|&(_, u, t)| u | t != 0)
            .collect();
        StatsSnapshot {
            steps,
            workers,
            detached: self.detached_snapshot(),
            edges: Vec::new(),
            worker_waits,
            detached_park_outcomes,
            timing: self.timing,
            admission: *self.admission.lock(),
        }
    }

    /// Collect `(step, step_name, busy_ns, idle_ns, park_events)` for every step
    /// whose Detached thread recorded any activity. Shared by both snapshot
    /// builders so the Detached line renders identically with or without
    /// `--pipeline-trace`. The leading `StepIdx` lets consumers match entries by
    /// identity instead of by (possibly duplicated) name.
    fn detached_snapshot(&self) -> Vec<(usize, &'static str, u64, u64, u64)> {
        (0..self.detached_busy_ns.len())
            .map(|s| {
                (
                    s,
                    self.step_names[s],
                    self.detached_busy_ns[s].load(Ordering::Relaxed),
                    self.detached_idle_ns[s].load(Ordering::Relaxed),
                    self.detached_park_events[s].load(Ordering::Relaxed),
                )
            })
            .filter(|(_, _, busy, idle, _)| *busy != 0 || *idle != 0)
            .collect()
    }

    /// Like [`snapshot`](Self::snapshot) but also derives per-edge throughput /
    /// occupancy / latency from the chain's instrumented `edges` over a
    /// `wall_ns` run. Used by the `--pipeline-trace` end-of-run report.
    #[must_use]
    pub fn snapshot_with_edges(
        &self,
        edges: &[crate::runtime::contexts::RegisteredEdge],
        wall_ns: u64,
    ) -> StatsSnapshot {
        let mut snap = self.snapshot();
        snap.edges = edges
            .iter()
            .map(|e| {
                let ms = e.metrics.snapshot();
                let limit_bytes = e.depth_source.as_ref().map(|s| s.limit_bytes());
                compute_edge_stats(
                    e.producer_name,
                    e.consumer_name,
                    e.producer_step.0,
                    e.consumer_step.map(|s| s.0),
                    &ms,
                    limit_bytes,
                    wall_ns,
                )
            })
            .collect();
        snap
    }
}

/// Plain (non-atomic) snapshot of `PipelineStats` at a moment in time.
#[derive(Debug, Default, Clone)]
pub struct StatsSnapshot {
    pub steps: Vec<(&'static str, StepStatsSnapshot)>,
    /// `(thread_id, busy_ns, idle_ns)` for each worker that did anything.
    pub workers: Vec<(usize, u64, u64)>,
    /// `(step, step_name, busy_ns, idle_ns, park_events)` for each
    /// `StepKind::Detached` step's dedicated thread that did anything. Tracked
    /// separately from `workers` and EXCLUDED from the pool utilisation line
    /// (legacy "N + 2" — the merge / writer threads are not pool workers);
    /// rendered on their own line. `park_events` is the backoff-park count
    /// (latency signal).
    ///
    /// `step` is the entry's `StepIdx`, carried so consumers can match a
    /// Detached step by identity rather than by name — two steps may share a
    /// name, and `bottleneck_verdict`'s SPIN exemption must not leak from one to
    /// the other. Entries are filtered, so the indices are not contiguous.
    pub detached: Vec<(usize, &'static str, u64, u64, u64)>,
    /// Per-edge throughput / occupancy / latency. Empty unless the snapshot was
    /// built via [`PipelineStats::snapshot_with_edges`] (i.e. instrumentation on).
    pub edges: Vec<EdgeStatsSnapshot>,
    /// `(worker, woken_fast, notified, timed_out, timer_unparked, timer_timed_out)`
    /// for each pool worker that waited on the event-count or idled on its timer:
    /// event-count wait outcomes, then timer-park outcomes. Filtered to non-zero.
    pub worker_waits: Vec<(usize, u64, u64, u64, u64, u64)>,
    /// `(step, unparked, timed_out)` driver-park outcomes per step (attributed
    /// like `detached`'s park count). Filtered to non-zero.
    pub detached_park_outcomes: Vec<(usize, u64, u64)>,
    /// The clock the busy and progress times were taken on. The report says so
    /// when it is [`TimingResolution::Coarse`].
    pub timing: TimingResolution,
    /// Ordered-edge admission totals: pops the gates turned away, the wakes
    /// their releases delivered, and wakes missed (expected 0).
    pub admission: crate::ordered_admission::AdmissionCounts,
}

/// Occupancy classification refined from the histogram's [`RawOccupancy`](crate::runtime::metrics::RawOccupancy) plus
/// the reject/empty rates: `MostlyEmpty` + high empty-rate → `Starved`,
/// `MostlyFull` + high reject-rate → `Backpressured`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OccupancyClass {
    /// No occupancy samples (count/unbounded edge, or run too short).
    Unknown,
    /// Mostly empty, low empty-rate — idle, not starved.
    Empty,
    /// Mostly empty AND consumer frequently found it empty — producer-starved.
    Starved,
    /// Spread across the middle — neither side bound.
    Healthy,
    /// Mostly full AND producer frequently rejected — consumer-backpressured.
    Backpressured,
    /// Mostly full, low reject-rate — full but not actively rejecting.
    Full,
    /// Oscillates empty↔full (bursty / batch coupling).
    Bimodal,
}

/// Rate above which a `MostlyEmpty`/`MostlyFull` edge is reclassified as
/// `Starved`/`Backpressured`. 10% of attempts hitting the wall is a clear signal.
const RATE_REFINE_THRESHOLD: f64 = 0.10;

/// Per-edge derived statistics for the end-of-run report.
#[derive(Debug, Clone)]
pub struct EdgeStatsSnapshot {
    pub producer: &'static str,
    pub consumer: Option<&'static str>,
    /// Producer step index. The bottleneck verdict attributes edges to steps by
    /// this identity (not by `producer`/`consumer` name), so fan-out, fan-in, or
    /// duplicate step names are not misattributed to whichever edge matches a
    /// name first.
    pub producer_step: usize,
    /// Consumer step index, `None` for a terminal edge with no consumer.
    pub consumer_step: Option<usize>,
    pub items_per_s: f64,
    /// Consumer throughput in MiB/s (popped bytes / wall time / 2^20).
    pub mibytes_per_s: f64,
    pub class: OccupancyClass,
    pub mean_occupancy: f32,
    /// Fraction of push attempts rejected (backpressure signal).
    pub reject_rate: f64,
    /// Fraction of pop attempts that found the edge empty (starvation signal).
    pub empty_rate: f64,
    /// Derived residence time (Little's Law `L/X`), byte-bounded edges only;
    /// `None` for count/unbounded edges (no occupancy) or zero throughput.
    pub derived_latency_ms: Option<f64>,
}

/// Refine the histogram's raw occupancy class using the reject/empty rates.
#[must_use]
fn refine_occupancy(
    raw: crate::runtime::metrics::RawOccupancy,
    reject_rate: f64,
    empty_rate: f64,
) -> OccupancyClass {
    use crate::runtime::metrics::RawOccupancy;
    match raw {
        RawOccupancy::Unknown => OccupancyClass::Unknown,
        RawOccupancy::Healthy => OccupancyClass::Healthy,
        RawOccupancy::Bimodal => OccupancyClass::Bimodal,
        RawOccupancy::MostlyEmpty if empty_rate >= RATE_REFINE_THRESHOLD => OccupancyClass::Starved,
        RawOccupancy::MostlyEmpty => OccupancyClass::Empty,
        RawOccupancy::MostlyFull if reject_rate >= RATE_REFINE_THRESHOLD => {
            OccupancyClass::Backpressured
        }
        RawOccupancy::MostlyFull => OccupancyClass::Full,
    }
}

/// Little's-Law residence time (`L/X`), byte-bounded edges only. Mean occupancy
/// in ITEMS = `mean_occupancy_bytes / mean_item_bytes`.
///
/// `mean_occupancy_bytes` is sampled directly (absolute bytes at each tick), NOT
/// reconstructed as `fraction × limit`. That matters because `queue_memory_total`
/// can rebalance an edge's byte limit at runtime: the limit at teardown may
/// differ from the limits in force during sampling, so `fraction × final_limit`
/// would yield a materially wrong byte figure — and hence a wrong latency.
/// `limit_bytes` is retained only as the byte-bounded gate (`None` for
/// count/unbounded edges, which have no occupancy and thus no derived latency).
#[must_use]
#[allow(clippy::cast_precision_loss)]
fn derived_latency_ms(
    ms: &crate::runtime::metrics::EdgeMetricsSnapshot,
    limit_bytes: Option<u64>,
    items_per_s: f64,
) -> Option<f64> {
    if limit_bytes.is_none() || ms.pushed_items == 0 || items_per_s <= 0.0 {
        return None;
    }
    let mean_item_bytes = ms.pushed_bytes as f64 / ms.pushed_items as f64;
    if mean_item_bytes <= 0.0 {
        return None;
    }
    let mean_items = ms.mean_occupancy_bytes / mean_item_bytes;
    Some(1000.0 * mean_items / items_per_s)
}

/// Compute one edge's derived stats from its metrics snapshot + (for a
/// byte-bounded edge) its byte budget, over a `wall_ns` run. Pure — unit-tested
/// directly. `limit_bytes` is `None` for count/unbounded edges (no occupancy →
/// no derived latency).
#[must_use]
#[allow(clippy::cast_precision_loss)]
pub(crate) fn compute_edge_stats(
    producer: &'static str,
    consumer: Option<&'static str>,
    producer_step: usize,
    consumer_step: Option<usize>,
    ms: &crate::runtime::metrics::EdgeMetricsSnapshot,
    limit_bytes: Option<u64>,
    wall_ns: u64,
) -> EdgeStatsSnapshot {
    let wall_secs = (wall_ns as f64) / 1e9;
    let items_per_s = if wall_secs > 0.0 { ms.popped_items as f64 / wall_secs } else { 0.0 };
    // Divisor is 1 MiB (2^20), so the field/column is MiB/s, not MB/s.
    let mibytes_per_s =
        if wall_secs > 0.0 { (ms.popped_bytes as f64 / wall_secs) / 1_048_576.0 } else { 0.0 };
    let push_attempts = ms.pushed_items + ms.push_rejections;
    let reject_rate =
        if push_attempts > 0 { ms.push_rejections as f64 / push_attempts as f64 } else { 0.0 };
    let pop_attempts = ms.popped_items + ms.pop_empties;
    let empty_rate =
        if pop_attempts > 0 { ms.pop_empties as f64 / pop_attempts as f64 } else { 0.0 };

    EdgeStatsSnapshot {
        producer,
        consumer,
        producer_step,
        consumer_step,
        items_per_s,
        mibytes_per_s,
        class: refine_occupancy(ms.raw_occupancy, reject_rate, empty_rate),
        mean_occupancy: ms.mean_occupancy,
        reject_rate,
        empty_rate,
        derived_latency_ms: derived_latency_ms(ms, limit_bytes, items_per_s),
    }
}

#[derive(Debug, Default, Clone, Copy)]
pub struct StepStatsSnapshot {
    /// Total `try_run` dispatches (every outcome, including errors).
    pub try_run_total: u64,
    /// Dispatches that returned `StepOutcome::Progress`.
    pub progress_count: u64,
    /// Dispatches that returned `StepOutcome::NoProgress`.
    pub no_progress_count: u64,
    /// Dispatches that returned `StepOutcome::Contention`.
    pub contention_count: u64,
    /// Dispatches that returned `StepOutcome::Capped`.
    pub capped_count: u64,
    /// Dispatches that returned `StepOutcome::Finished`.
    pub finished_count: u64,
    /// Dispatches that returned an error from `try_run_erased`.
    pub error_count: u64,
    /// Cumulative wall-ns spent inside `try_run` across all dispatches.
    pub total_run_ns: u64,
    /// Wall ns (from pipeline start) of this step's first Progress
    /// dispatch start. `u64::MAX` if no Progress was ever recorded.
    pub first_progress_ns: u64,
    /// Wall ns (from pipeline start) of this step's last Progress
    /// dispatch end. `0` if no Progress was ever recorded, but also a real value
    /// on the coarse clock: test `first_progress_ns == u64::MAX` for that.
    pub last_progress_ns: u64,
    /// See [`StepStats::notifies_issued`].
    pub notifies_issued: u64,
    /// See [`StepStats::notifies_no_waiters`].
    pub notifies_no_waiters: u64,
    /// See [`StepStats::notifies_suppressed`].
    pub notifies_suppressed: u64,
    /// See [`StepStats::unparks_issued`].
    pub unparks_issued: u64,
    /// See [`StepStats::reverse_wakes`].
    pub reverse_wakes: u64,
    /// See [`StepStats::direct_fallbacks`].
    pub direct_fallbacks: u64,
    /// See [`StepStats::gated_off`].
    pub gated_off: u64,
    /// See [`StepStats::pool_requests_woken`].
    pub pool_requests_woken: u64,
    /// See [`StepStats::pool_requests_all_awake`].
    pub pool_requests_all_awake: u64,
    /// See [`StepStats::pool_requests_pending`].
    pub pool_requests_pending: u64,
    /// See [`StepStats::side_wakes_delivered`].
    pub side_wakes_delivered: u64,
    /// See [`StepStats::side_wakes_running`].
    pub side_wakes_running: u64,
    /// See [`StepStats::holds`].
    pub holds: u64,
    /// See [`StepStats::held_retries`].
    pub held_retries: u64,
    /// See [`StepStats::held_wait_ns`].
    pub held_wait_ns: u64,
    /// See [`StepStats::held_wait_max_ns`].
    pub held_wait_max_ns: u64,
    /// See [`StepStats::held_wait_hist`].
    pub held_wait_hist: [u64; HELD_HIST_BUCKETS],
}

impl StepStatsSnapshot {
    /// Upper edge (ns) of the histogram bucket holding quantile `q` (0..=1) of
    /// this step's hold waits — an upper bound within 2× of the true value.
    /// `0` when the histogram is empty.
    ///
    /// The rank is taken from the histogram's own total, not from
    /// [`holds`](Self::holds): the two are separate relaxed counters
    /// ([`PipelineStats::record_hold`] bumps `holds` first), so a mid-run
    /// snapshot can see more holds than bucketed waits. Ranking against `holds`
    /// would then walk past the last bucket.
    #[must_use]
    pub fn held_wait_quantile_ns(&self, q: f64) -> u64 {
        let total: u64 = self.held_wait_hist.iter().sum();
        if total == 0 {
            return 0;
        }
        #[allow(
            clippy::cast_precision_loss,
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss
        )]
        let rank = ((total as f64) * q.clamp(0.0, 1.0)).ceil().max(1.0) as u64;
        let mut seen = 0u64;
        for (i, &n) in self.held_wait_hist.iter().enumerate() {
            seen += n;
            if seen >= rank {
                return (1u64 << (i + 1)) * 1_000;
            }
        }
        // Unreachable: `rank <= total`, so the running sum reaches it above.
        (1u64 << HELD_HIST_BUCKETS) * 1_000
    }

    #[must_use]
    pub fn avg_run_ns(&self) -> Option<u64> {
        self.total_run_ns.checked_div(self.try_run_total)
    }
}

/// Severity of a [`Finding`] from the bottleneck verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Severity {
    /// The single rate-limiting step (full input edge + empty output edge).
    Primary,
    /// A contributing issue (spin, starvation) that is not the prime mover.
    Secondary,
    /// Whole-chain observation (e.g. latency-bound, not throughput-bound).
    Info,
}

/// One mechanically-derived diagnosis from [`bottleneck_verdict`].
#[derive(Debug, Clone)]
pub(crate) struct Finding {
    /// Triage classification. Set by [`bottleneck_verdict`] and asserted on by
    /// the crate's tests; the human-readable report renders only `message`, so
    /// the lib build never reads this field.
    #[allow(dead_code)]
    pub severity: Severity,
    pub message: String,
}

/// Rate above which a Serial step's `contention/tries` ratio is flagged as spin.
const SPIN_THRESHOLD: f64 = 0.20;

/// Mechanically locate the chain's bottleneck and contributing issues from a
/// snapshot's step + edge stats. Rules (all from already-collected numbers):
/// - **Primary**: a step whose input edge is `Full`/`Backpressured` AND output
///   edge is `Empty`/`Starved` — work piles into it, it can't fill downstream.
///   Tagged CPU-bound if it dominates `total_run_ns`, else coordination.
/// - **Secondary (spin)**: a step with a high `contention/tries` ratio.
/// - **Secondary (starvation)**: an edge whose consumer frequently finds it
///   empty — the producer (upstream) can't keep up.
/// - **Info**: if no primary and no full/empty edge, the chain is
///   latency/coordination-bound, not throughput-bound.
#[must_use]
#[allow(clippy::cast_precision_loss)]
pub(crate) fn bottleneck_verdict(snap: &StatsSnapshot) -> Vec<Finding> {
    use OccupancyClass::{Backpressured, Empty, Full, Starved};
    let mut findings = Vec::new();
    let total_cpu_ns: u64 = snap.steps.iter().map(|(_, s)| s.total_run_ns).sum();
    // Attribute edges to steps by step IDENTITY (index), not by name. `snap.steps`
    // is in `StepIdx` order, so a step's index is its id. A step's input is "full"
    // if ANY input edge (whose consumer is this step) is Full/Backpressured, and
    // its output is "empty" if ANY output edge (whose producer is this step) is
    // Empty/Starved — aggregating over all matching edges rather than the first
    // name match, so fan-out / fan-in / duplicate step names aren't misattributed.
    let input_full = |step: usize| {
        snap.edges
            .iter()
            .filter(|e| e.consumer_step == Some(step))
            .any(|e| matches!(e.class, Full | Backpressured))
    };
    let output_empty = |step: usize| {
        snap.edges
            .iter()
            .filter(|e| e.producer_step == step)
            .any(|e| matches!(e.class, Empty | Starved))
    };

    // Primary bottleneck: full input edge + empty output edge.
    for (step, (name, s)) in snap.steps.iter().enumerate() {
        if input_full(step) && output_empty(step) {
            let cpu_share =
                if total_cpu_ns > 0 { s.total_run_ns as f64 / total_cpu_ns as f64 } else { 0.0 };
            let cause = if cpu_share >= 0.30 {
                format!("CPU-bound ({:.0}% of pipeline try_run time)", cpu_share * 100.0)
            } else {
                "coordination-bound (low CPU share — likely a serialization stall)".to_string()
            };
            findings.push(Finding {
                severity: Severity::Primary,
                message: format!(
                    "BOTTLENECK: step `{name}` (input edge full, output edge empty) — {cause}"
                ),
            });
        }
    }

    // Secondary: Serial-step spin (contention thrash). Skip Detached steps —
    // their dedicated-thread backoff loop records a NoProgress/Contention on
    // every idle poll, which inflates the contention ratio, and "Detach
    // candidate" is meaningless for a step that is already Detached.
    // Match by `StepIdx`, not by name — as the edge attribution above does. Two
    // steps may share a name, and a name match would let one Detached step's
    // exemption silence a genuinely thrashing pool step that happens to share it.
    let detached_steps: std::collections::HashSet<usize> =
        snap.detached.iter().map(|&(step, ..)| step).collect();
    for (step, (name, s)) in snap.steps.iter().enumerate() {
        if detached_steps.contains(&step) {
            continue;
        }
        if s.try_run_total > 0 {
            let spin = s.contention_count as f64 / s.try_run_total as f64;
            if spin >= SPIN_THRESHOLD {
                findings.push(Finding {
                    severity: Severity::Secondary,
                    message: format!(
                        "SPIN: step `{name}` contended on {:.0}% of dispatches — affinity / fuse / Detach candidate",
                        spin * 100.0
                    ),
                });
            }
        }
    }

    // Info: a binding phase cap. A `Capped` dispatch is a worker the step's
    // shared `PhaseCap` deferred — the configured `--sort-threads` /
    // `--merge-threads` limit doing its job, not mutex thrash, so it is
    // reported as a cap and never as SPIN (which reads `contention_count`).
    for (name, s) in &snap.steps {
        if s.try_run_total > 0 {
            let capped = s.capped_count as f64 / s.try_run_total as f64;
            if capped >= SPIN_THRESHOLD {
                findings.push(Finding {
                    severity: Severity::Info,
                    message: format!(
                        "CAPPED: step `{name}` was deferred by its phase cap on {:.0}% of \
                         dispatches — the --sort-threads / --merge-threads limit is binding \
                         (expected when set below the pool)",
                        capped * 100.0
                    ),
                });
            }
        }
    }

    // Secondary: starvation (consumer of an edge frequently finds it empty).
    for e in &snap.edges {
        if matches!(e.class, Starved) {
            findings.push(Finding {
                severity: Severity::Secondary,
                message: format!(
                    "STARVATION: `{}` is starved by upstream `{}` (empty {:.0}% of pops) — look upstream",
                    e.consumer.unwrap_or("(sink)"),
                    e.producer,
                    e.empty_rate * 100.0
                ),
            });
        }
    }

    // Info: no clear bottleneck and no full/empty edge → latency-bound.
    let any_extreme =
        snap.edges.iter().any(|e| matches!(e.class, Full | Backpressured | Empty | Starved));
    if findings.is_empty() && !snap.edges.is_empty() && !any_extreme {
        findings.push(Finding {
            severity: Severity::Info,
            message: "No throughput bottleneck — edges have headroom; the chain is \
                      latency/coordination-bound (look at residence time, not service time)."
                .to_string(),
        });
    }
    findings
}

impl fmt::Display for StatsSnapshot {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "Pipeline stats ({} step{}):", self.steps.len(), pluralize(self.steps.len()))?;
        if self.timing == TimingResolution::Coarse {
            writeln!(
                f,
                "  (busy and progress times are on the coarse clock: estimates, in kernel \
                 ticks of 1-10 ms; --pipeline-stats or FGUMI_PIPELINE_STATS=1 gives exact timings)"
            )?;
        }
        // Total dispatch time across steps — the denominator for each step's
        // `cpu%` share (the Amdahl ranking: which step to optimize first) and
        // for the headroom line.
        let total_cpu_ns: u64 = self.steps.iter().map(|(_, s)| s.total_run_ns).sum();
        self.write_steps(f, total_cpu_ns)?;
        self.write_wakes(f)?;
        let a = self.admission;
        writeln!(
            f,
            "  ordered-edge admission: holds={} wakes={} missed_wakes={}",
            a.holds, a.wakes, a.missed_wakes
        )?;
        self.write_utilization(f, total_cpu_ns)?;
        // Per-edge throughput / occupancy / latency + the bottleneck verdict
        // (both only when instrumented).
        self.write_edges(f)?;
        self.write_verdict(f)
    }
}

impl StatsSnapshot {
    /// Render the per-step counter table, including each step's `cpu%` share of
    /// total dispatch time (the per-step cost ranking). `total_cpu_ns` is the
    /// sum of all steps' `total_run_ns`, passed in to avoid recomputing.
    fn write_steps(&self, f: &mut fmt::Formatter<'_>, total_cpu_ns: u64) -> fmt::Result {
        writeln!(
            f,
            "  {:<28} {:>10} {:>10} {:>10} {:>10} {:>10} {:>10} {:>14} {:>7} {:>12} {:>12}",
            "step",
            "tries",
            "progress",
            "noprog",
            "content",
            "fin",
            "err",
            "total_ms",
            "cpu%",
            "first_ms",
            "last_ms",
        )?;
        for (name, s) in &self.steps {
            // ns -> ms with three decimal places. The `as f64` cast can lose
            // precision above 2^52 ns (~52 days of cumulative run time per
            // step), well beyond any real pipeline run.
            #[allow(clippy::cast_precision_loss)]
            let total_ms = (s.total_run_ns as f64) / 1_000_000.0;
            let first_str = if s.first_progress_ns == u64::MAX {
                "-".to_string()
            } else {
                #[allow(clippy::cast_precision_loss)]
                let ms = (s.first_progress_ns as f64) / 1_000_000.0;
                format!("{ms:.1}")
            };
            // Not `last_progress_ns == 0`: on the coarse clock a step whose
            // progress all fell in the first tick ends at 0.
            let last_str = if s.first_progress_ns == u64::MAX {
                "-".to_string()
            } else {
                #[allow(clippy::cast_precision_loss)]
                let ms = (s.last_progress_ns as f64) / 1_000_000.0;
                format!("{ms:.1}")
            };
            // Share of total dispatch time — the per-step cost ranking. The
            // chain-order rows stay readable; this column gives the magnitude.
            #[allow(clippy::cast_precision_loss)]
            let cpu_pct = if total_cpu_ns == 0 {
                0.0
            } else {
                s.total_run_ns as f64 / total_cpu_ns as f64 * 100.0
            };
            writeln!(
                f,
                "  {:<28} {:>10} {:>10} {:>10} {:>10} {:>10} {:>10} {:>14.3} {:>6.1}% {:>12} {:>12}",
                name,
                s.try_run_total,
                s.progress_count,
                s.no_progress_count,
                s.contention_count,
                s.finished_count,
                s.error_count,
                total_ms,
                cpu_pct,
                first_str,
                last_str,
            )?;
        }
        for (name, s) in self.steps.iter().filter(|(_, s)| s.capped_count > 0) {
            writeln!(
                f,
                "  cap refusals: {name} {} (polls deferred by its phase cap)",
                s.capped_count
            )?;
        }
        Ok(())
    }

    /// Render the per-step wake/hold table. No-op when every counter is zero
    /// (every single-thread fused run, and any run that never notified or held).
    fn write_wakes(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let any = self.steps.iter().any(|(_, s)| {
            s.notifies_issued
                | s.unparks_issued
                | s.reverse_wakes
                | s.direct_fallbacks
                | s.gated_off
                | s.pool_requests_woken
                | s.pool_requests_all_awake
                | s.pool_requests_pending
                | s.side_wakes_delivered
                | s.side_wakes_running
                | s.holds
                | s.held_retries
                != 0
        });
        if !any {
            return Ok(());
        }
        writeln!(
            f,
            "  {:<28} {:>10} {:>10} {:>10} {:>10} {:>10} {:>9} {:>10} {:>10} {:>10} {:>12} {:>10} {:>10} {:>8} {:>8} {:>12} {:>12} {:>12}",
            "wake",
            "notify",
            "nowait",
            "suppressed",
            "unpark",
            "reverse",
            "fallback",
            "gated_off",
            "req_woken",
            "req_awake",
            "req_pending",
            "side_deliv",
            "side_run",
            "holds",
            "retries",
            "held_p50_ms",
            "held_p99_ms",
            "held_max_ms",
        )?;
        #[allow(clippy::cast_precision_loss)]
        let ms = |ns: u64| (ns as f64) / 1_000_000.0;
        for (name, s) in &self.steps {
            writeln!(
                f,
                "  {:<28} {:>10} {:>10} {:>10} {:>10} {:>10} {:>9} {:>10} {:>10} {:>10} {:>12} {:>10} {:>10} {:>8} {:>8} {:>12.3} {:>12.3} {:>12.3}",
                name,
                s.notifies_issued,
                s.notifies_no_waiters,
                s.notifies_suppressed,
                s.unparks_issued,
                s.reverse_wakes,
                s.direct_fallbacks,
                s.gated_off,
                s.pool_requests_woken,
                s.pool_requests_all_awake,
                s.pool_requests_pending,
                s.side_wakes_delivered,
                s.side_wakes_running,
                s.holds,
                s.held_retries,
                ms(s.held_wait_quantile_ns(0.50)),
                ms(s.held_wait_quantile_ns(0.99)),
                ms(s.held_wait_max_ns),
            )?;
        }
        Ok(())
    }

    /// Render per-worker utilisation, the pool-level utilisation, and the
    /// squeeze-headroom synthesis. No-op when no worker recorded activity.
    ///
    /// Per-worker: busy = dispatch time, idle = backoff-sleep time. A high
    /// idle% (cores parked while one worker drives a Serial step) is the
    /// signature of pool under-utilisation. The headroom line reads straight off
    /// these numbers: the pool idle% is recoverable via better step overlap;
    /// once the pool saturates (no idle left) the only remaining wins are fewer
    /// cycles/item or more cores, and the hottest step is the Amdahl target.
    ///
    /// On the coarse clock ([`TimingResolution::Coarse`]) busy is tick-quantized
    /// while idle is still measured with `Instant`, so busy% and the headroom
    /// line are estimates (unbiased in aggregate, noisy on short runs).
    fn write_utilization(&self, f: &mut fmt::Formatter<'_>, total_cpu_ns: u64) -> fmt::Result {
        if self.workers.is_empty() {
            // No pool workers recorded activity, but a Detached thread may still
            // have run (e.g. a degenerate chain). Render its line if so.
            self.write_detached(f)?;
            return Ok(());
        }
        #[allow(clippy::cast_precision_loss)]
        let ms = |ns: u64| (ns as f64) / 1_000_000.0;
        let (mut sum_busy, mut sum_idle) = (0u64, 0u64);
        writeln!(
            f,
            "  {:<8} {:>14} {:>14} {:>8} {:>10} {:>10} {:>11}",
            "worker", "busy_ms", "idle_ms", "busy%", "waits", "notified%", "timed_out%"
        )?;
        for &(id, busy, idle) in &self.workers {
            sum_busy += busy;
            sum_idle += idle;
            let pct = if busy + idle == 0 {
                0.0
            } else {
                #[allow(clippy::cast_precision_loss)]
                let p = busy as f64 / (busy + idle) as f64 * 100.0;
                p
            };
            let (fast, notified, timed_out, timer_unparked, timer_timed_out) = self
                .worker_waits
                .iter()
                .find(|w| w.0 == id)
                .map_or((0, 0, 0, 0, 0), |w| (w.1, w.2, w.3, w.4, w.5));
            let waits = fast + notified + timed_out;
            #[allow(clippy::cast_precision_loss)]
            let share = |n: u64| if waits == 0 { 0.0 } else { n as f64 / waits as f64 * 100.0 };
            write!(
                f,
                "  {id:<8} {:>14.3} {:>14.3} {pct:>7.1}% {waits:>10} {:>9.1}% {:>10.1}%",
                ms(busy),
                ms(idle),
                share(notified),
                share(timed_out),
            )?;
            if timer_unparked + timer_timed_out > 0 {
                write!(
                    f,
                    " timer_parks={} (unparked {timer_unparked}, timed_out {timer_timed_out})",
                    timer_unparked + timer_timed_out
                )?;
            }
            writeln!(f)?;
        }
        let pool_pct = if sum_busy + sum_idle == 0 {
            0.0
        } else {
            #[allow(clippy::cast_precision_loss)]
            let p = sum_busy as f64 / (sum_busy + sum_idle) as f64 * 100.0;
            p
        };
        writeln!(
            f,
            "  pool utilisation: {pool_pct:.1}% busy across {} worker{} ({:.3} ms busy / {:.3} ms idle)",
            self.workers.len(),
            pluralize(self.workers.len()),
            ms(sum_busy),
            ms(sum_idle),
        )?;
        if let Some((hot_name, hot)) = self.steps.iter().max_by_key(|(_, s)| s.total_run_ns) {
            #[allow(clippy::cast_precision_loss)]
            let hot_pct = if total_cpu_ns == 0 {
                0.0
            } else {
                hot.total_run_ns as f64 / total_cpu_ns as f64 * 100.0
            };
            writeln!(
                f,
                "  headroom: {:.1}% pool idle (recoverable via overlap); hottest step `{hot_name}` = {hot_pct:.1}% of dispatch time (Amdahl target once pool saturates)",
                100.0 - pool_pct,
            )?;
        }
        self.write_detached(f)
    }

    /// Render the `StepKind::Detached` threads' busy/idle on their own line(s).
    /// These threads are NOT pool workers (legacy "N + 2"), so they are reported
    /// separately and never folded into the pool utilisation %. No-op when no
    /// Detached thread recorded activity (every non-sort chain).
    fn write_detached(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.detached.is_empty() {
            return Ok(());
        }
        #[allow(clippy::cast_precision_loss)]
        let ms = |ns: u64| (ns as f64) / 1_000_000.0;
        for &(step, name, busy, idle, parks) in &self.detached {
            let pct = if busy + idle == 0 {
                0.0
            } else {
                #[allow(clippy::cast_precision_loss)]
                let p = busy as f64 / (busy + idle) as f64 * 100.0;
                p
            };
            // avg park = idle / parks: a few long parks (idle at end) is benign;
            // many short parks during productive phases is the backoff-latency
            // signal (the deferred per-slot condvar would eliminate them).
            #[allow(clippy::cast_precision_loss)]
            let avg_park_us = if parks == 0 { 0.0 } else { (idle as f64 / parks as f64) / 1000.0 };
            let (unparked, timed_out) = self
                .detached_park_outcomes
                .iter()
                .find(|o| o.0 == step)
                .map_or((0, 0), |o| (o.1, o.2));
            writeln!(
                f,
                "  detached `{name}`: {:.3} ms busy / {:.3} ms idle ({pct:.1}% busy, off pool); {parks} parks (unparked {unparked}, timed out {timed_out}, avg {avg_park_us:.1}µs)",
                ms(busy),
                ms(idle),
            )?;
        }
        Ok(())
    }

    /// Render the mechanically-derived bottleneck verdict. No-op when there are
    /// no instrumented edges (nothing to diagnose).
    fn write_verdict(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.edges.is_empty() {
            return Ok(());
        }
        let findings = bottleneck_verdict(self);
        if findings.is_empty() {
            return Ok(());
        }
        writeln!(f, "Bottleneck verdict:")?;
        for finding in findings {
            writeln!(f, "  {}", finding.message)?;
        }
        Ok(())
    }

    /// Render the per-edge table (throughput / occupancy class / rates /
    /// latency). No-op when there are no instrumented edges.
    fn write_edges(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.edges.is_empty() {
            return Ok(());
        }
        writeln!(f, "Pipeline edges ({}):", self.edges.len())?;
        writeln!(
            f,
            "  {:<40} {:>12} {:>10} {:>14} {:>6} {:>6} {:>10}",
            "producer→consumer", "items/s", "MiB/s", "class", "rej%", "empt%", "lat_ms",
        )?;
        for e in &self.edges {
            let edge = format!("{}→{}", e.producer, e.consumer.unwrap_or("(none)"));
            let lat = e.derived_latency_ms.map_or_else(|| "-".to_string(), |l| format!("{l:.2}"));
            writeln!(
                f,
                "  {:<40} {:>12.0} {:>10.1} {:>14} {:>5.1}% {:>5.1}% {:>10}",
                edge,
                e.items_per_s,
                e.mibytes_per_s,
                format!("{:?}", e.class),
                e.reject_rate * 100.0,
                e.empty_rate * 100.0,
                lat,
            )?;
        }
        writeln!(
            f,
            "  (note: throughput is depressed under tracing — confirm wall/RSS with --pipeline-trace off)"
        )
    }
}

fn pluralize(n: usize) -> &'static str {
    if n == 1 { "" } else { "s" }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;

    use super::*;

    #[rstest]
    #[case::default_is_precise(None, TimingResolution::Precise)]
    #[case::precise(Some(TimingResolution::Precise), TimingResolution::Precise)]
    #[case::coarse(Some(TimingResolution::Coarse), TimingResolution::Coarse)]
    fn timing_is_the_configured_clock(
        #[case] configured: Option<TimingResolution>,
        #[case] expected: TimingResolution,
    ) {
        let stats = PipelineStats::new(vec!["A"]);
        let stats = match configured {
            Some(timing) => stats.with_timing(timing),
            None => stats,
        };
        assert_eq!(stats.timing(), expected);
    }

    #[rstest]
    fn elapsed_ns_tracks_a_sleep_on_either_clock(
        #[values(TimingResolution::Precise, TimingResolution::Coarse)] timing: TimingResolution,
    ) {
        // A coarse tick is at most 10 ms, so a 50 ms sleep reads as >= 40 ms.
        let stats = PipelineStats::new(vec!["A"]).with_timing(timing);
        let start_ns = stats.elapsed_ns();
        std::thread::sleep(std::time::Duration::from_millis(50));
        let slept_ns = stats.ns_since(start_ns);
        assert!(slept_ns >= 40_000_000, "{timing:?}: {slept_ns} ns after a 50 ms sleep");
        // A start in the future reads as zero, not a wrapped huge value.
        assert_eq!(stats.ns_since(u64::MAX), 0);
    }

    /// On Linux the coarse clock only moves at kernel ticks (1-10 ms), so a
    /// tight loop of reads must repeat a value, while the precise clock (1 ns
    /// resolution, at least ~15 ns per read) practically never does. This
    /// pins `Coarse` to the coarse clock, which macOS cannot tell apart.
    #[cfg(target_os = "linux")]
    #[test]
    fn coarse_timing_reads_the_tick_clock() {
        let stats = PipelineStats::new(vec!["A"]).with_timing(TimingResolution::Coarse);
        let mut prev = stats.elapsed_ns();
        let mut repeated = false;
        for _ in 0..1000 {
            let next = stats.elapsed_ns();
            repeated |= next == prev;
            prev = next;
        }
        assert!(repeated, "1000 coarse reads never repeated: not the tick clock");
    }

    /// A step whose only progress ends at 0 ns (inside the coarse clock's first
    /// tick) still progressed: the table shows its last-progress time, not `-`.
    #[test]
    fn progress_ending_at_zero_is_not_shown_as_never_progressed() {
        let stats = PipelineStats::new(vec!["Only"]);
        stats.record(StepIdx(0), StepOutcome::Progress, 0, 0);
        let out = format!("{}", stats.snapshot());
        let row = out
            .lines()
            .find(|l| l.trim_start().starts_with("Only "))
            .unwrap_or_else(|| panic!("no row for the step in:\n{out}"));
        assert!(row.trim_end().ends_with("0.0"), "last_ms should be 0.0: {row:?}");
    }

    /// The report says when its busy and progress times are coarse estimates,
    /// and says nothing when they are exact.
    #[rstest]
    #[case::coarse_is_labelled(TimingResolution::Coarse, true)]
    #[case::precise_is_not(TimingResolution::Precise, false)]
    fn report_labels_the_coarse_clock(#[case] timing: TimingResolution, #[case] labelled: bool) {
        let snap = PipelineStats::new(vec!["A"]).with_timing(timing).snapshot();
        assert_eq!(snap.timing, timing);
        let out = format!("{snap}");
        assert_eq!(out.contains("on the coarse clock"), labelled, "{out}");
    }

    #[test]
    fn precise_elapsed_ns_ignores_the_timing() {
        let stats = PipelineStats::new(vec!["A"]).with_timing(TimingResolution::Coarse);
        let start = stats.precise_elapsed_ns();
        std::thread::sleep(std::time::Duration::from_millis(5));
        assert!(stats.precise_elapsed_ns() >= start + 5_000_000);
    }

    #[test]
    fn record_increments_progress_bucket() {
        let stats = PipelineStats::new(vec!["A", "B"]);
        stats.record(StepIdx(0), StepOutcome::Progress, 0, 100);
        stats.record(StepIdx(0), StepOutcome::Progress, 200, 50);
        stats.record(StepIdx(1), StepOutcome::NoProgress, 0, 25);

        let snap = stats.snapshot();
        assert_eq!(snap.steps.len(), 2);

        let (name_a, a) = &snap.steps[0];
        assert_eq!(*name_a, "A");
        assert_eq!(a.try_run_total, 2);
        assert_eq!(a.progress_count, 2);
        assert_eq!(a.no_progress_count, 0);
        assert_eq!(a.total_run_ns, 150);
        assert_eq!(a.first_progress_ns, 0);
        assert_eq!(a.last_progress_ns, 250);

        let (name_b, b) = &snap.steps[1];
        assert_eq!(*name_b, "B");
        assert_eq!(b.try_run_total, 1);
        assert_eq!(b.no_progress_count, 1);
        assert_eq!(b.total_run_ns, 25);
        assert_eq!(b.first_progress_ns, u64::MAX);
        assert_eq!(b.last_progress_ns, 0);
    }

    #[test]
    fn record_buckets_each_outcome() {
        let stats = PipelineStats::new(vec!["S"]);
        stats.record(StepIdx(0), StepOutcome::Progress, 0, 1);
        stats.record(StepIdx(0), StepOutcome::NoProgress, 10, 2);
        stats.record(StepIdx(0), StepOutcome::Contention, 20, 3);
        stats.record(StepIdx(0), StepOutcome::Finished, 30, 4);
        stats.record_error(StepIdx(0), 40, 5);

        let snap = stats.snapshot();
        let (_name, s) = &snap.steps[0];
        assert_eq!(s.try_run_total, 5);
        assert_eq!(s.progress_count, 1);
        assert_eq!(s.no_progress_count, 1);
        assert_eq!(s.contention_count, 1);
        assert_eq!(s.finished_count, 1);
        assert_eq!(s.error_count, 1);
        assert_eq!(s.total_run_ns, 1 + 2 + 3 + 4 + 5);
    }

    #[test]
    fn avg_run_ns_handles_empty_step() {
        let snap = StepStatsSnapshot {
            try_run_total: 0,
            progress_count: 0,
            no_progress_count: 0,
            contention_count: 0,
            capped_count: 0,
            finished_count: 0,
            error_count: 0,
            total_run_ns: 0,
            first_progress_ns: u64::MAX,
            last_progress_ns: 0,
            ..Default::default()
        };
        assert_eq!(snap.avg_run_ns(), None);

        let snap2 = StepStatsSnapshot { try_run_total: 4, total_run_ns: 1000, ..snap };
        assert_eq!(snap2.avg_run_ns(), Some(250));
    }

    #[allow(clippy::too_many_arguments)] // test builder: one arg per snapshot field
    fn edge_ms(
        pushed_items: u64,
        pushed_bytes: u64,
        popped_items: u64,
        pop_empties: u64,
        push_rejections: u64,
        raw: crate::runtime::metrics::RawOccupancy,
        mean_occupancy: f32,
        mean_occupancy_bytes: f64,
    ) -> crate::runtime::metrics::EdgeMetricsSnapshot {
        crate::runtime::metrics::EdgeMetricsSnapshot {
            pushed_items,
            pushed_bytes,
            popped_items,
            popped_bytes: pushed_bytes,
            push_rejections,
            pop_empties,
            depth_samples: 100,
            raw_occupancy: raw,
            mean_occupancy,
            mean_occupancy_bytes,
        }
    }

    #[test]
    fn edge_stats_byte_bounded_latency_is_dimensionally_correct() {
        use crate::runtime::metrics::RawOccupancy;
        // 1000 items/s; mean_item_bytes = 100_000/1000 = 100; sampled mean
        // occupancy 1000 bytes → mean_items 10 → latency = 1000*10/1000 = 10ms.
        // (The byte figure is sampled directly, so the limit only gates that the
        // edge is byte-bounded — its value no longer feeds the latency.)
        let ms = edge_ms(1000, 100_000, 1000, 0, 0, RawOccupancy::Healthy, 0.5, 1000.0);
        let e = compute_edge_stats("p", Some("c"), 0, Some(1), &ms, Some(2000), 1_000_000_000);
        assert!((e.items_per_s - 1000.0).abs() < 1.0, "items/s ≈ 1000, got {}", e.items_per_s);
        let lat = e.derived_latency_ms.expect("byte edge has derived latency");
        assert!((lat - 10.0).abs() < 0.5, "latency ≈ 10ms, got {lat}");
    }

    #[test]
    fn edge_stats_count_edge_has_no_latency() {
        use crate::runtime::metrics::RawOccupancy;
        let ms = edge_ms(500, 0, 500, 0, 0, RawOccupancy::Unknown, 0.0, 0.0);
        let e = compute_edge_stats("p", Some("c"), 0, Some(1), &ms, None, 1_000_000_000);
        assert!(e.derived_latency_ms.is_none(), "count/unbounded edge → no derived latency");
        assert!((e.items_per_s - 500.0).abs() < 1.0);
    }

    // The raw occupancy class is refined by the empty-rate and reject-rate the
    // edge actually observed; each case pins one (raw class, rates, byte bound)
    // combination to its refined `OccupancyClass`.
    #[rstest]
    // MostlyEmpty + high empty-rate (90/100 pops empty) → Starved.
    #[case::starved(
        edge_ms(10, 0, 10, 90, 0, crate::runtime::metrics::RawOccupancy::MostlyEmpty, 0.0, 0.0),
        None,
        OccupancyClass::Starved
    )]
    // MostlyEmpty + low empty-rate → Empty (idle, not starved).
    #[case::empty(
        edge_ms(100, 0, 100, 0, 0, crate::runtime::metrics::RawOccupancy::MostlyEmpty, 0.0, 0.0),
        None,
        OccupancyClass::Empty
    )]
    // MostlyFull + high reject-rate → Backpressured.
    #[case::backpressured(
        edge_ms(10, 0, 10, 0, 90, crate::runtime::metrics::RawOccupancy::MostlyFull, 1.0, 1000.0),
        Some(1000),
        OccupancyClass::Backpressured
    )]
    fn occupancy_class_refined_by_rates(
        #[case] ms: crate::runtime::metrics::EdgeMetricsSnapshot,
        #[case] limit_bytes: Option<u64>,
        #[case] expected: OccupancyClass,
    ) {
        assert_eq!(
            compute_edge_stats("p", None, 0, None, &ms, limit_bytes, 1_000_000_000).class,
            expected
        );
    }

    fn step_stat(
        name: &'static str,
        total_run_ns: u64,
        contention: u64,
        tries: u64,
    ) -> (&'static str, StepStatsSnapshot) {
        (
            name,
            StepStatsSnapshot {
                try_run_total: tries,
                progress_count: tries,
                no_progress_count: 0,
                contention_count: contention,
                capped_count: 0,
                finished_count: 1,
                error_count: 0,
                total_run_ns,
                first_progress_ns: 0,
                last_progress_ns: total_run_ns,
                ..Default::default()
            },
        )
    }

    fn edge_stat(
        producer: &'static str,
        consumer: Option<&'static str>,
        producer_step: usize,
        consumer_step: Option<usize>,
        class: OccupancyClass,
        empty_rate: f64,
    ) -> EdgeStatsSnapshot {
        EdgeStatsSnapshot {
            producer,
            consumer,
            producer_step,
            consumer_step,
            items_per_s: 1000.0,
            mibytes_per_s: 1.0,
            class,
            mean_occupancy: 0.5,
            reject_rate: 0.0,
            empty_rate,
            derived_latency_ms: Some(1.0),
        }
    }

    #[test]
    fn verdict_locates_cpu_bound_bottleneck() {
        // `Slow`'s input edge is Full and output edge is Empty, and it dominates
        // CPU → Primary, CPU-bound.
        let snap = StatsSnapshot {
            steps: vec![step_stat("Slow", 1000, 0, 10)],
            workers: vec![],
            detached: vec![],
            // `Slow` is step 0. Its input edge (consumer_step 0) is Full; its
            // output edge (producer_step 0) is Empty. `Up`/`Down` are non-step
            // ids (1/1) so only `Slow` matches by identity.
            edges: vec![
                edge_stat("Up", Some("Slow"), 1, Some(0), OccupancyClass::Full, 0.0),
                edge_stat("Slow", Some("Down"), 0, Some(1), OccupancyClass::Empty, 0.0),
            ],
            ..Default::default()
        };
        let v = bottleneck_verdict(&snap);
        let primary: Vec<_> = v.iter().filter(|f| f.severity == Severity::Primary).collect();
        assert_eq!(primary.len(), 1, "exactly one primary bottleneck");
        assert!(primary[0].message.contains("Slow"));
        assert!(primary[0].message.contains("CPU-bound"));
    }

    #[test]
    fn verdict_matches_edges_by_step_identity_across_fan_in() {
        // Regression for name-based misattribution: `Merge` (step 2) has TWO
        // input edges (fan-in from steps 0 and 1). The first by iteration order
        // is Healthy; the second is Full. Matching the FIRST edge by consumer
        // name would see only the Healthy input and report no bottleneck;
        // matching by step identity aggregates both inputs and correctly flags
        // `Merge` (input full + output empty).
        let snap = StatsSnapshot {
            steps: vec![
                step_stat("A", 100, 0, 10),
                step_stat("B", 100, 0, 10),
                step_stat("Merge", 1000, 0, 10),
            ],
            workers: vec![],
            detached: vec![],
            edges: vec![
                edge_stat("A", Some("Merge"), 0, Some(2), OccupancyClass::Healthy, 0.0),
                edge_stat("B", Some("Merge"), 1, Some(2), OccupancyClass::Full, 0.0),
                edge_stat("Merge", Some("Sink"), 2, Some(3), OccupancyClass::Empty, 0.0),
            ],
            ..Default::default()
        };
        let v = bottleneck_verdict(&snap);
        let primary: Vec<_> = v.iter().filter(|f| f.severity == Severity::Primary).collect();
        assert_eq!(primary.len(), 1, "fan-in bottleneck detected via identity: {v:?}");
        assert!(primary[0].message.contains("Merge"));
    }

    #[test]
    fn verdict_flags_spin_and_starvation() {
        let snap = StatsSnapshot {
            // 5/10 dispatches contended → spin.
            steps: vec![step_stat("Serializer", 100, 5, 10)],
            workers: vec![],
            detached: vec![],
            // A starved edge (steps 1→2, not the `Serializer` step 0): consumer
            // frequently finds it empty.
            edges: vec![edge_stat(
                "Producer",
                Some("Consumer"),
                1,
                Some(2),
                OccupancyClass::Starved,
                0.7,
            )],
            ..Default::default()
        };
        let v = bottleneck_verdict(&snap);
        assert!(
            v.iter().any(|f| f.severity == Severity::Secondary && f.message.contains("SPIN")),
            "spin finding present"
        );
        assert!(
            v.iter().any(|f| f.message.contains("STARVATION") && f.message.contains("Consumer")),
            "starvation finding present"
        );
    }

    /// A binding phase cap shows up as `Capped` dispatches, which the verdict
    /// reports as a cap — never as SPIN mutex thrash (that rule reads only
    /// `contention_count`) — and the step table lists the refusals below it.
    #[test]
    fn verdict_reports_a_binding_cap_as_capped_not_spin() {
        let (name, mut snap_step) = step_stat("InflateToArena", 100, 0, 10);
        snap_step.capped_count = 8;
        let snap = StatsSnapshot {
            steps: vec![(name, snap_step)],
            workers: vec![],
            detached: vec![],
            edges: vec![],
            ..Default::default()
        };
        let v = bottleneck_verdict(&snap);
        assert!(
            v.iter().any(|f| f.message.contains("CAPPED") && f.message.contains("InflateToArena")),
            "binding cap reported as CAPPED: {v:?}"
        );
        assert!(!v.iter().any(|f| f.message.contains("SPIN")), "never SPIN: {v:?}");
    }

    /// `record` buckets `Capped` apart from `Contention`.
    #[test]
    fn capped_outcome_is_counted_apart_from_contention() {
        let stats = PipelineStats::new(vec!["s"]);
        stats.record(StepIdx(0), StepOutcome::Capped, 20, 3);
        let s = &stats.snapshot().steps[0].1;
        assert_eq!((s.capped_count, s.contention_count), (1, 0));
    }

    /// The step table lists a `cap refusals:` line for each step whose phase
    /// cap deferred a poll, and none for a step that was never refused.
    #[test]
    fn step_table_lists_cap_refusals_only_for_refused_steps() {
        let stats = PipelineStats::new(vec!["InflateToArena", "SpillWrite"]);
        for _ in 0..8 {
            stats.record(StepIdx(0), StepOutcome::Capped, 0, 1);
        }
        stats.record(StepIdx(1), StepOutcome::Progress, 0, 1);
        let text = format!("{}", stats.snapshot());
        let lines: Vec<&str> = text.lines().filter(|l| l.contains("cap refusals:")).collect();
        assert_eq!(
            lines,
            ["  cap refusals: InflateToArena 8 (polls deferred by its phase cap)"],
            "{text}"
        );
        let none = PipelineStats::new(vec!["SpillWrite"]);
        none.record(StepIdx(0), StepOutcome::Progress, 0, 1);
        assert!(!format!("{}", none.snapshot()).contains("cap refusals:"));
    }

    #[test]
    fn verdict_skips_spin_for_detached_steps() {
        // A Detached step's backoff loop records Contention on every idle poll,
        // so its contention/tries ratio is high — but "SPIN: … Detach candidate"
        // is nonsensical for an already-Detached step, so it must be skipped.
        let snap = StatsSnapshot {
            // 8/10 "contended" — would trip SPIN if it were a pool step.
            steps: vec![step_stat("SortMerge", 100, 8, 10)],
            workers: vec![],
            detached: vec![(0, "SortMerge", 900_000_000, 100_000_000, 4_200)],
            edges: vec![],
            ..Default::default()
        };
        let v = bottleneck_verdict(&snap);
        assert!(
            !v.iter().any(|f| f.message.contains("SPIN")),
            "no SPIN finding for a Detached step: {v:?}"
        );
    }

    /// The exemption is per step IDENTITY, not per name. Two steps sharing a
    /// name — one Detached, one a thrashing pool step — must be judged
    /// independently: exempting by name silenced the pool step's SPIN finding.
    #[test]
    fn verdict_reports_spin_for_a_pool_step_sharing_a_detached_step_name() {
        let snap = StatsSnapshot {
            // Step 0 is the Detached merge; step 1 is a pool step that happens to
            // carry the same name and is genuinely thrashing (8/10 contended).
            steps: vec![step_stat("SortMerge", 100, 8, 10), step_stat("SortMerge", 100, 8, 10)],
            workers: vec![],
            detached: vec![(0, "SortMerge", 900_000_000, 100_000_000, 4_200)],
            edges: vec![],
            ..Default::default()
        };
        let v = bottleneck_verdict(&snap);
        assert_eq!(
            v.iter().filter(|f| f.message.contains("SPIN")).count(),
            1,
            "exactly the pool step (index 1) reports SPIN; the Detached step (index 0) is \
             exempt: {v:?}"
        );
    }

    #[test]
    fn verdict_reports_latency_bound_when_no_extremes() {
        let snap = StatsSnapshot {
            steps: vec![step_stat("A", 100, 0, 10)],
            workers: vec![],
            detached: vec![],
            edges: vec![edge_stat("A", Some("B"), 0, Some(1), OccupancyClass::Healthy, 0.0)],
            ..Default::default()
        };
        let v = bottleneck_verdict(&snap);
        assert_eq!(v.len(), 1);
        assert_eq!(v[0].severity, Severity::Info);
        assert!(v[0].message.contains("latency"));
    }

    #[test]
    fn snapshot_display_renders_without_edges() {
        // Back-compat: the edge-less snapshot() still renders (empty edges).
        let stats = PipelineStats::new(vec!["A"]);
        let out = format!("{}", stats.snapshot());
        assert!(out.contains("Pipeline stats"));
        assert!(!out.contains("Pipeline edges"), "no edge section when edges empty");
    }

    #[test]
    fn display_renders_cpu_share_and_headroom() {
        // Hot owns 750/1000 = 75% of dispatch time; Cool owns the rest. The pool
        // is 80% busy (800 ms / 1000 ms) → 20% idle headroom.
        let snap = StatsSnapshot {
            steps: vec![step_stat("Hot", 750, 0, 10), step_stat("Cool", 250, 0, 10)],
            workers: vec![(0, 800, 200)],
            detached: vec![],
            edges: vec![],
            ..Default::default()
        };
        let out = format!("{snap}");
        assert!(out.contains("cpu%"), "per-step table has a cpu% column: {out}");
        assert!(out.contains("75.0%"), "Hot step shows its 75% CPU share: {out}");
        assert!(out.contains("pool utilisation: 80.0%"), "pool utilisation line present: {out}");
        assert!(
            out.contains("headroom:") && out.contains("20.0% pool idle") && out.contains("`Hot`"),
            "headroom line names the hottest step and the idle %: {out}"
        );
    }

    #[test]
    fn utilization_section_absent_without_workers() {
        // No worker activity → no pool/headroom lines (fused or stats-off runs).
        let snap = StatsSnapshot {
            steps: vec![step_stat("Solo", 100, 0, 10)],
            workers: vec![],
            detached: vec![],
            edges: vec![],
            ..Default::default()
        };
        let out = format!("{snap}");
        assert!(!out.contains("pool utilisation"), "no pool line without workers: {out}");
        assert!(!out.contains("headroom:"), "no headroom line without workers: {out}");
    }

    #[test]
    fn display_renders_header_and_rows() {
        let stats = PipelineStats::new(vec!["StepA", "StepB"]);
        stats.record(StepIdx(0), StepOutcome::Progress, 0, 10);
        let s = format!("{}", stats.snapshot());
        assert!(s.contains("Pipeline stats (2 steps):"));
        assert!(s.contains("StepA"));
        assert!(s.contains("StepB"));
        assert!(s.contains("step"));
    }

    /// L2.4: a Detached thread's busy/idle is recorded separately, renders on
    /// its own line, and is EXCLUDED from the pool utilisation % (legacy
    /// "N + 2"). The snapshot must render without panicking.
    #[test]
    fn detached_busy_excluded_from_pool_and_on_own_line() {
        let stats = PipelineStats::new(vec!["Source", "SortMerge"]);
        // One pool worker: 800 ms busy / 200 ms idle → pool% = 80%.
        stats.record_worker_busy(0, 800_000_000);
        stats.record_worker_idle(0, 200_000_000);
        // The Detached merge: 900 ms busy / 100 ms idle (off pool).
        stats.record_detached_busy(StepIdx(1), 900_000_000);
        stats.record_detached_idle(StepIdx(1), 100_000_000);

        let snap = stats.snapshot();
        assert_eq!(snap.detached.len(), 1, "one Detached thread recorded");
        assert_eq!(
            (snap.detached[0].0, snap.detached[0].1),
            (1, "SortMerge"),
            "the entry carries its StepIdx alongside the name"
        );

        let out = format!("{snap}");
        // Pool% reflects ONLY the worker (80%), NOT the Detached thread (90%).
        assert!(
            out.contains("pool utilisation: 80.0%"),
            "pool% must exclude the Detached thread: {out}"
        );
        // The Detached thread is reported on its own line.
        assert!(
            out.contains("detached `SortMerge`") && out.contains("90.0% busy, off pool"),
            "Detached line present with its own busy%: {out}"
        );
    }

    /// L2.4: the Detached line renders even when no pool worker recorded
    /// activity (the `write_utilization` early-return path), without panicking.
    #[test]
    fn detached_line_renders_with_no_pool_workers() {
        let stats = PipelineStats::new(vec!["OnlyDetached"]);
        stats.record_detached_busy(StepIdx(0), 5_000_000);
        let out = format!("{}", stats.snapshot());
        assert!(out.contains("detached `OnlyDetached`"), "Detached line present: {out}");
        assert!(!out.contains("pool utilisation"), "no pool line without workers: {out}");
    }

    #[test]
    fn wake_counters_accumulate_per_step_and_render_only_when_nonzero() {
        let stats = PipelineStats::new(vec!["A", "B"]);
        // Nothing recorded → no wake table.
        let text = format!("{}", stats.snapshot());
        assert!(!text.contains("  wake "), "no wake table when every counter is zero:\n{text}");

        stats.record_wake(
            StepIdx(1),
            WakeCounts {
                notified: 2,
                no_waiters: 1,
                suppressed: 2,
                unparked: 3,
                reverse: 1,
                fallback: 1,
                gated_off: 4,
            },
        );
        stats.record_wake(StepIdx(1), WakeCounts { notified: 1, ..WakeCounts::default() });
        {
            use crate::runtime::wake::PoolRequest;
            for r in [
                PoolRequest::Woken,
                PoolRequest::AllAwake,
                PoolRequest::Pending,
                PoolRequest::Unavailable,
            ] {
                stats.record_pool_request(StepIdx(1), r);
            }
        }
        stats.record_hold(StepIdx(1), 1_500_000);
        stats.record_hold(StepIdx(1), 500_000);
        stats.record_held_retry(StepIdx(1));

        stats.record_side_wake(StepIdx(1), crate::runtime::wake::SideWake::Delivered);
        stats.record_side_wake(StepIdx(1), crate::runtime::wake::SideWake::Delivered);
        stats.record_side_wake(StepIdx(1), crate::runtime::wake::SideWake::Running);
        stats.record_side_wake(StepIdx(1), crate::runtime::wake::SideWake::Unavailable);

        let snap = stats.snapshot();
        let b = snap.steps[1].1;
        assert_eq!((b.side_wakes_delivered, b.side_wakes_running), (2, 1), "Unavailable skipped");
        assert_eq!(b.notifies_issued, 6, "notified 2 + no_waiters 1 + suppressed 2 + notified 1");
        assert_eq!(b.notifies_no_waiters, 1);
        assert_eq!(b.notifies_suppressed, 2);
        assert_eq!(b.unparks_issued, 3);
        assert_eq!(b.reverse_wakes, 1);
        assert_eq!(b.direct_fallbacks, 1);
        assert_eq!(b.gated_off, 4);
        assert_eq!(
            (b.pool_requests_woken, b.pool_requests_all_awake, b.pool_requests_pending),
            (1, 1, 1),
            "one of each, and `Unavailable` is not counted"
        );
        assert_eq!((b.holds, b.held_retries), (2, 1));
        assert_eq!(b.held_wait_ns, 2_000_000);
        assert_eq!(b.held_wait_max_ns, 1_500_000);
        let a = snap.steps[0].1;
        assert_eq!(a.notifies_issued + a.unparks_issued + a.holds, 0, "A untouched");

        let text = format!("{snap}");
        let row = text
            .lines()
            .find(|l| l.trim_start().starts_with("B ") && l.contains("1.500"))
            .unwrap_or_else(|| panic!("wake row for B missing:\n{text}"));
        let cols: Vec<&str> = row.split_whitespace().collect();
        // B notify nowait suppressed unpark reverse fallback gated_off req_woken req_awake
        // req_pending side_deliv side_run holds retries p50 p99 max
        assert_eq!(
            &cols[..15],
            &["B", "6", "1", "2", "3", "1", "1", "4", "1", "1", "1", "2", "1", "2", "1"],
            "{row}"
        );
        assert_eq!(cols[17], "1.500", "max column: {row}");
    }

    /// The histogram's quantiles come from the bucket boundaries (an upper bound
    /// within 2×), so they are checked against hand-placed waits.
    #[test]
    fn held_wait_quantiles_come_from_the_log2_histogram() {
        let stats = PipelineStats::new(vec!["S"]);
        for _ in 0..98 {
            stats.record_hold(StepIdx(0), 3_000); // 3 µs → bucket 1 = [2, 4) µs
        }
        stats.record_hold(StepIdx(0), 5_000_000); // 5 ms → bucket 12 = [4096, 8192) µs
        stats.record_hold(StepIdx(0), 5_000_000);
        let s = stats.snapshot().steps[0].1;
        assert_eq!(s.holds, 100);
        assert_eq!(
            s.held_wait_quantile_ns(0.50),
            4_000,
            "p50 lands in [2, 4) µs; reported as its upper edge"
        );
        assert_eq!(s.held_wait_quantile_ns(0.99), 8_192_000, "p99 lands in the 5 ms bucket");
        assert_eq!(
            PipelineStats::new(vec!["E"]).snapshot().steps[0].1.held_wait_quantile_ns(0.99),
            0
        );
    }

    /// A mid-run snapshot can see `holds` ahead of the histogram (`record_hold`
    /// bumps `holds` first, and the counters are independent relaxed atomics).
    /// The quantile must still be a bucket upper edge, not `held_wait_max_ns`.
    #[test]
    fn held_wait_quantile_ranks_against_the_histogram_not_holds() {
        let stats = PipelineStats::new(vec!["S"]);
        stats.record_hold(StepIdx(0), 3_000); // bucket 1 = [2, 4) µs
        stats.record_hold(StepIdx(0), 5_000_000); // bucket 12 = [4096, 8192) µs
        let mut s = stats.snapshot().steps[0].1;
        s.holds += 3; // three holds counted, not yet bucketed
        s.held_wait_max_ns = 7_777_777; // not a bucket edge
        assert_eq!(s.held_wait_quantile_ns(0.99), 8_192_000, "p99 is the top bucket's edge");
        assert_eq!(s.held_wait_quantile_ns(0.50), 4_000, "p50 is the bottom bucket's edge");
        s.held_wait_hist = [0; HELD_HIST_BUCKETS];
        assert_eq!(s.held_wait_quantile_ns(0.99), 0, "holds counted but none bucketed yet");
    }

    #[test]
    fn worker_wait_outcomes_render_as_percentages() {
        use crate::runtime::event_count::WaitOutcome;
        let stats = PipelineStats::new(vec!["A"]);
        stats.record_worker_busy(3, 1_000_000);
        stats.record_ec_wait(3, WaitOutcome::TimedOut);
        stats.record_ec_wait(3, WaitOutcome::TimedOut);
        stats.record_ec_wait(3, WaitOutcome::Notified);
        stats.record_ec_wait(3, WaitOutcome::Woken);
        stats.record_timer_park(5, false);
        stats.record_timer_park(5, true);
        stats.record_worker_idle(5, 10);

        let snap = stats.snapshot();
        assert_eq!(snap.worker_waits, vec![(3, 1, 1, 2, 0, 0), (5, 0, 0, 0, 1, 1)]);
        let text = format!("{snap}");
        let header = text
            .lines()
            .find(|l| l.contains("worker") && l.contains("busy_ms"))
            .expect("worker header");
        assert!(
            header.contains("waits")
                && header.contains("notified%")
                && header.contains("timed_out%"),
            "{header}"
        );
        let w3 = text.lines().find(|l| l.trim_start().starts_with("3 ")).expect("worker 3 row");
        assert!(w3.contains("25.0%") && w3.contains("50.0%"), "notified 1/4, timed out 2/4: {w3}");
        let w5 = text.lines().find(|l| l.trim_start().starts_with("5 ")).expect("worker 5 row");
        assert!(w5.contains("timer_parks=2 (unparked 1, timed_out 1)"), "{w5}");
    }

    #[test]
    fn detached_line_appends_park_outcomes_after_the_park_count() {
        let stats = PipelineStats::new(vec!["Det"]);
        stats.record_detached_busy(StepIdx(0), 1_000_000);
        stats.record_detached_idle(StepIdx(0), 3_000_000);
        stats.record_detached_park(StepIdx(0));
        stats.record_detached_park(StepIdx(0));
        stats.record_detached_park(StepIdx(0));
        stats.record_detached_park_outcome(StepIdx(0), false);
        stats.record_detached_park_outcome(StepIdx(0), true);
        stats.record_detached_park_outcome(StepIdx(0), true);
        let text = format!("{}", stats.snapshot());
        let line = text.lines().find(|l| l.contains("detached `Det`")).expect("detached line");
        assert!(line.contains("; 3 parks (unparked 1, timed out 2, avg 1000.0µs)"), "{line}");
    }
}

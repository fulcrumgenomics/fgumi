//! Step trait, profile types, and context.
//!
//! Completion contract (full detail on [`StepOutcome::Finished`]):
//!
//! - Every step — source, mid, or sink — returns `StepOutcome::Finished` from
//!   `try_run` once its input edges are drained (empty + upstream closed) and
//!   it holds no buffered output. The framework then closes the step's output
//!   edges (`mark_outputs_drained`) and drops it from the worklist.
//! - `try_run` returns `Progress` when it took, pushed or newly held an item, `NoProgress`
//!   when there's nothing useful to do this call (input empty but not drained,
//!   no held items), `Contention` when a Serial-step mutex is held by another
//!   worker, and `Capped` when a `Parallel` step's shared [`PhaseCap`](crate::admission::PhaseCap) refused
//!   this worker; the scheduler reroutes either way.
//!
//! **Last-worker barrier for `Parallel` steps.** A `Parallel` step has one
//! `Clone` per host worker ([`PoolPlacement`]), or a single clone hosted on a
//! driver, all sharing one output queue and a single drained input edge. When
//! the input drains, every clone returns `Finished`, but only the LAST clone to
//! finish (the one that takes the per-step `StepDrainCounter` to 0) closes the
//! shared output queue. Otherwise a clone could `mark_drained`
//! while a sibling is still pushing — a `try_push`-after-`mark_drained`
//! violation, which `ItemQueue::try_push` rejects with a panic in every build.
//! The gate lives in the driver's `dispatch_one_step`.

/// Concurrency profile.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepKind {
    /// Any number of workers may be inside `try_run` concurrently. Each host
    /// worker ([`PoolPlacement`]) holds its own `Clone` of the step; at one
    /// worker, an `ExcludeReader` step may instead run as a single clone on its
    /// Detached producer's driver.
    Parallel,
    /// At most one worker at a time. Framework holds a per-step mutex; any
    /// worker can acquire it; one instance shared.
    Serial,
    /// Exactly one worker (the owner) ever runs this step. Framework
    /// assigns owners at run start in chain declaration order. Other
    /// workers skip the step entirely.
    Exclusive,
    /// Runs on a **dedicated OS thread**, spawned at run start alongside the
    /// deadlock-monitor / queue-rebalancer — never dispatched by the
    /// work-stealing pool. The dedicated thread drives the step with the
    /// *same* `run_worker_loop` the pool uses (via
    /// `runtime::detached::run_detached_driver`): a `WorkerCore::driver` (Park
    /// backoff) over an `Owned`-for-its-group row. The step body still uses
    /// non-blocking `try_pop`/`try_push` and never blocks inside `try_run`, so
    /// it consumes no pool worker slot. A driver is literally a 1-thread pool.
    ///
    /// This mirrors the legacy sort's "N + 2" threading: N pool workers do
    /// the parallel (compression-bound) work while off-pool driver threads do
    /// the serial coordination + I/O, keeping the pool saturated. Several
    /// detached steps sharing a [`DetachedGroup::Shared`] label are driven by
    /// ONE thread; [`DetachedGroup::PerStep`] (the default) keeps one thread
    /// per step.
    ///
    /// **Opt-in.** No existing step declares `Detached` unless the sort chain
    /// wires it. A single shared instance (like `Serial`/`Exclusive`, never
    /// `new_worker_copy`'d) runs on the driver thread; every pool worker gets a
    /// `Skip` entry for it.
    Detached,
}

/// Optional scheduling hint for `Serial` steps. Restricts which worker(s)
/// are eligible to attempt the step's mutex on each round-robin pass —
/// non-eligible workers `Skip` the step entirely, eliminating the
/// `try_lock` thrash that pure `Serial` exhibits at high thread counts.
///
/// The framework's per-step mutex is still in place (so a step author
/// can rely on single-thread-at-a-time semantics), but with a non-`None`
/// affinity only the hinted worker(s) ever acquire it.
///
/// Mirrors the legacy framework's per-thread `exclusive_step_owned`
/// mapping, where T0 is the reader, T(N-1) is the writer, and interior
/// exclusive steps fan out from both ends.
///
/// Default `None` keeps the existing pure-mutex-shared `Serial` behavior.
/// Ignored for `Parallel`, `Exclusive`, and `Detached` kinds:
/// `build_worker_storage` reads affinity only in its `StepKind::Serial` arm, so
/// a `Detached` step declaring `Affinity::Worker(99)` is silently ignored and —
/// unlike the `Serial` case — never range-checked at run start. A `Detached`
/// step runs on its own driver thread, so no pool worker gates on it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Affinity {
    /// Any worker may attempt this Serial step. (Default; current behavior.)
    None,
    /// Restrict attempts to worker 0. Other workers `Skip` this step in
    /// dispatch — no `try_lock` thrash. Use for I/O sources where keeping
    /// reads on a single thread improves the kernel readahead pattern.
    Reader,
    /// Restrict attempts to worker `N - 1` (the last worker). Other
    /// workers `Skip`. Use for I/O sinks where the writer's `BufWriter`
    /// benefits from thread locality.
    Writer,
    /// Restrict attempts to a specific worker index. Out-of-range values
    /// (`>= n_threads`) trigger an assertion failure (panic) at run start
    /// via an always-on `assert!` in `build_worker_storage`.
    Worker(usize),
}

impl Affinity {
    /// The single worker this affinity pins a step to, or `None` when the step
    /// is not pinned ([`Affinity::None`] — every worker is eligible).
    ///
    /// The sole source of truth for the affinity → worker mapping, shared by
    /// [`Self::eligible`] (which gates dispatch) and
    /// `pool::assign_sticky_owners` (which picks each worker's sticky-driven
    /// step). Keeping one mapping means a future variant cannot make those two
    /// disagree and assign a sticky owner to a worker that would `Skip` the step.
    ///
    /// The returned index may be `>= n_workers` for an out-of-range
    /// [`Affinity::Worker`]; callers must range-check before indexing.
    #[must_use]
    pub fn target_worker(self, n_workers: usize) -> Option<usize> {
        match self {
            Self::None => None,
            Self::Reader => Some(0),
            Self::Writer => Some(n_workers.saturating_sub(1)),
            Self::Worker(idx) => Some(idx),
        }
    }

    /// Returns `true` if `worker_id` is eligible to attempt this Serial
    /// step under this affinity hint.
    #[must_use]
    pub fn eligible(self, worker_id: usize, n_workers: usize) -> bool {
        match self.target_worker(n_workers) {
            // Unpinned: every worker may attempt the step.
            None => true,
            // `Writer` maps to `n_workers - 1`, so a saturating target of 0 with
            // `n_workers == 0` has no eligible worker — and there are none to ask.
            Some(target) => worker_id == target,
        }
    }
}

/// Which dedicated driver thread a [`StepKind::Detached`] step runs on.
///
/// Detached steps run off the work-stealing pool on dedicated OS threads. By
/// default each detached step gets its own thread ([`PerStep`](Self::PerStep))
/// — the legacy "one dedicated thread per detached step" behavior. Steps that
/// declare the same [`Shared`](Self::Shared) label instead share ONE dedicated
/// driver thread that round-robins them through the same `run_worker_loop` the
/// pool uses (the unified "1-thread pool"). This realizes the true N+2 model:
/// the sort chain groups its serial coordination steps onto one driver and its
/// writers onto another, keeping the N pool workers on pure (de)compression.
///
/// Ignored for non-`Detached` kinds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DetachedGroup {
    /// One dedicated thread for this step alone (default; legacy behavior).
    PerStep,
    /// Share one dedicated driver thread with every other detached step that
    /// declares the same label.
    Shared(&'static str),
}

/// Which pool workers a [`StepKind::Parallel`] step is cloned onto. Read once at
/// run start. Ignored for every other kind.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PoolPlacement {
    /// Every pool worker holds a clone (the default).
    #[default]
    AllWorkers,
    /// Every worker except the one hosting an `Affinity::Reader` `Serial` step;
    /// a no-op when the chain has no such step. If excluding it leaves no pool
    /// worker (`n_workers == 1`), the single clone is hosted on the driver thread
    /// of this step's upstream producer when that producer is `Detached`, else on
    /// worker 0: the lone pool worker is the pipeline's whole compute capacity,
    /// and a Detached producer's driver is the coordination thread of the N+2
    /// model. For a multi-input step the upstream producer is its
    /// lowest-indexed one (`ChainGraph::first_producer_into`); another Detached
    /// producer does not host the clone.
    ExcludeReader,
}

/// Static description of how a step is scheduled, plus per-output queue
/// configuration.
///
/// `output_queues[i]` selects the transport-layer queue type for branch `i`
/// (count-bounded, byte-bounded, or unbounded). `branch_ordering[i]` selects
/// whether the framework inserts a `ReorderStage` in front of the consumer's
/// input handle (so consumers see items in producer-emitted ordinal order).
///
/// Both vectors must have length equal to `S::Outputs::arity()`.
#[derive(Debug, Clone)]
pub struct StepProfile {
    pub name: &'static str,
    pub kind: StepKind,
    pub sticky: bool,
    pub output_queues: Vec<super::queues::QueueSpec>,
    pub branch_ordering: Vec<super::reorder::BranchOrdering>,
}

/// Outcome of a single `try_run` call.
///
/// **`Finished` contract.** Any step — source, mid, or sink — returns
/// `Finished` once it will never push to its output again: all its input edges
/// are drained (empty + upstream closed) and it holds no buffered output. The
/// framework then closes the step's output edges (`mark_outputs_drained`) and
/// drops it from the worklist. The step must already have flushed every item
/// (via `try_run`'s flush-first path) before returning `Finished` — returning
/// it with work still buffered loses data. For a `Parallel` step the per-step
/// `StepDrainCounter` gates the output close so only the last clone to finish
/// closes the shared queue (a sibling could still be pushing). Sources are the
/// degenerate case: their (unit) input edge is drained from birth, so they
/// return `Finished` on EOF.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepOutcome {
    /// Step did useful work: it took an item from its input, pushed one, or
    /// newly held one.
    ///
    /// The runtime wakes whoever can now run: the thread that consumes what
    /// was pushed — on a byte-bounded edge only if this call actually pushed
    /// to it (a new hold wakes nobody downstream) — plus any thread holding an
    /// item this step's pops made room for (see `runtime::wake`).
    ///
    /// A dispatch that took an input item must report `Progress` even if it
    /// pushed nothing. The plan's reverse wake, which releases a producer
    /// holding an item for the room that pop made, runs on that `Progress`.
    ///
    /// Only a *new* hold counts: a retry of an already-held item that is still
    /// rejected moved nothing, so report it as `NoProgress` (or `Contention`).
    /// The round-robin walk restarts after a non-sticky step's `Progress`, so a
    /// step that keeps reporting it while stuck is revisited forever and the
    /// consumer that would drain its output is never reached.
    ///
    /// A successful `retry` does not by itself require `Progress`: the
    /// framework delivers the flushed push's wake whatever the dispatch
    /// reports. Returning `Progress` after a flush remains correct.
    Progress,
    /// Step had nothing to do this call (input empty, no held work).
    ///
    /// May follow a flushed held retry (the flush-first preamble finding an
    /// empty input). The framework still delivers that push's forward wake
    /// (`BranchOutputHandle::retry` marks the dispatch). Returning `Progress`
    /// after a flush remains correct.
    NoProgress,
    /// Step's Serial-step mutex was contended; scheduler reroutes. A step may
    /// also report it for a held retry that was rejected again (see
    /// `Progress`).
    ///
    /// May follow a flushed held retry (a multi-branch step that flushed one
    /// branch while another is still refused). The framework still delivers
    /// that push's forward wake. Returning `Progress` after a flush remains
    /// correct.
    Contention,
    /// Work may exist, but the step's shared [`PhaseCap`](crate::admission::PhaseCap) refused this worker
    /// admission (see [`crate::admission`]). Scheduled exactly like
    /// `Contention`; counted separately so a deliberately binding cap is not
    /// reported as mutex thrash.
    ///
    /// May follow a flushed held retry (the Process-family preamble retries,
    /// flushes, then is refused a permit). The framework still delivers that
    /// push's forward wake. Returning `Progress` after a flush remains
    /// correct.
    Capped,
    /// The step has drained all its input and holds no buffered output — it
    /// will never push again. The framework marks its output queues drained
    /// (counter-gated for `Parallel`) and drops it. See the `Finished`
    /// contract in the enum docs above.
    Finished,
}

/// Type-erased holder for the per-step outputs view, downcast to a typed
/// view (`SingleOutputsView`, `Tuple{2,3,4}OutputsView`, `UnitOutputsView`)
/// inside the `TypedStep<S>` adapter. Defined here so the `Step` trait
/// declaration can reference it; concrete views live in `handles.rs`.
///
/// Drain marking is per-branch via `BranchOutputHandle::mark_drained`,
/// exposed by typed `mark_all_drained()` methods on each `*OutputsView`.
/// `TypedStep<S>` (Phase 1 Task 15) downcasts `inner` to the right typed
/// view and calls `mark_all_drained` from the worker loop's drain path.
pub struct OutputsViewAny {
    pub(crate) inner: Box<dyn std::any::Any + Send + Sync>,
}

use std::io;
use std::sync::Arc;

use super::item::HeapSize;
use super::outputs::StepOutputs;
use crate::admission::StepCapRef;
// `StepCounters` is a leaf counter-handle (an `Option<Arc<[AtomicU64]>>` with no
// runtime logic) that lives with its primary owner `ChainContexts` in
// `runtime::contexts`; the ctx types below hold a `&StepCounters`. This one
// reference back into `runtime` is deliberate — relocating the type here to avoid
// it would be pure churn for a type whose construction and storage both live in
// `runtime`.
use crate::runtime::contexts::StepCounters;
use crate::runtime::wake::PoolHandle;
use crate::signal::PipelineSignal;

/// Static description of one domain counter a step declares.
///
/// A `CounterSpec` names a per-step quantity the step bumps at runtime (blocks,
/// records, molecules, bytes read/written, …) and the unit that quantity is
/// counted in. The specs a step returns from [`Step::counters`] /
/// [`Step2::counters`] fix the layout of that step's runtime counter slots (one
/// atomic per spec, in declaration order) and label the columns of the
/// `<stem>.ticks.counter_names.tsv` telemetry file. Static (`&'static`) because
/// the layout is fixed at chain-build time and shared by every per-worker clone.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CounterSpec {
    /// Column name for this counter (e.g. `"records"`, `"bytes_read"`).
    pub name: &'static str,
    /// Unit the counter is measured in (e.g. `"records"`, `"bytes"`).
    pub unit: &'static str,
}

impl CounterSpec {
    /// Construct a `CounterSpec` from its column name and unit.
    #[must_use]
    pub const fn new(name: &'static str, unit: &'static str) -> Self {
        Self { name, unit }
    }
}

/// A queue-like holder of work that lives outside every queue edge (for
/// example an inbox that a serial step fills with results returned from pool
/// tasks). The deadlock monitor sums [`SideChannel::in_flight_bytes`] with the
/// edge bytes, so work parked here is not mistaken for an idle pipeline.
pub trait SideChannel: Send + Sync {
    /// Bytes currently held by this channel.
    fn in_flight_bytes(&self) -> u64;

    /// Whether this channel holds any work. The deadlock monitor asks this when
    /// nothing reports bytes, so work whose `heap_size()` is 0 is not mistaken
    /// for idle. The default falls back to the byte count; a channel that can
    /// hold zero-heap work should override it.
    fn holds_items(&self) -> bool {
        self.in_flight_bytes() > 0
    }

    /// A short human-readable description, printed in the stall snapshot.
    fn describe(&self) -> String;
}

/// Handle to this step's input queue.
///
/// Implemented by `OrderedQueueInputHandle<T>` in `handles.rs`. Steps see
/// only the trait surface; the concrete handle is constructed by the
/// framework at chain build time.
pub trait InputHandle<T: Send + HeapSize + 'static>: Send + Sync {
    /// Pop the next item, or `None` if the queue is empty right now.
    /// Non-blocking.
    fn pop(&self) -> Option<T>;

    /// Returns `true` if upstream has marked the queue drained AND the
    /// queue is currently empty. Once `is_drained()` returns true, no
    /// further items will arrive. Used by mid-steps and sinks to detect
    /// when to stop pulling.
    fn is_drained(&self) -> bool;

    /// Returns `true` if no item is ready to pop right now. Non-blocking and
    /// non-consuming: a capped step checks it before taking an admission
    /// permit, so an idle poll never holds (or is refused) a permit. A `false`
    /// is a hint, not a promise — another clone may pop the item first, so a
    /// following `pop` can still return `None`.
    fn is_empty(&self) -> bool;

    /// Record that a step polled this input, found it empty and did not pop
    /// (the capped-step admission preamble, which checks [`Self::is_empty`]
    /// instead of popping). Counts toward the edge's empty-pop metric exactly
    /// as an empty `pop` would, including skipping a reorder-blocked edge.
    /// Default: no-op (an uninstrumented handle).
    fn note_empty_poll(&self) {}
}

/// Handle to this step's output queues, shaped by `S::Outputs`.
///
/// Concrete shape is the per-arity view: `SingleOutputsView<T>` for
/// `Single<T>` outputs, `Tuple2OutputsView<A, B>` for `(A, B)`, etc.
/// Per-arity extension impls in `handles.rs` provide typed `push` methods
/// (e.g., `OutputHandles<Single<T>>::push(&self, item: T) -> Result<(), T>`).
pub struct OutputHandles<O: StepOutputs> {
    pub(crate) inner: OutputsViewAny,
    /// `PhantomData<fn() -> O>` (not `PhantomData<O>`) so `OutputHandles<O>`
    /// is always `Send + Sync` regardless of `O` — required so the runtime
    /// can box it as `Box<dyn Any + Send + Sync>` without forcing a `Sync`
    /// bound on item types.
    pub(crate) _phantom: std::marker::PhantomData<fn() -> O>,
}

impl<O: StepOutputs> OutputHandles<O> {
    /// Wrap a type-erased outputs view into a typed `OutputHandles<O>`.
    ///
    /// Called from the `ErasedStep::wrap_outputs_view` impls in `erased.rs` —
    /// `TypedStep<S>` for one-input steps and `TypedStep2<S>` for the two-input
    /// (zipper) shape — while `build_chain_contexts` assembles one context per
    /// step. That happens on the thread calling `Pipeline::run`, *before* any
    /// worker is spawned; workers never construct one, they borrow the box built
    /// here (which is what `TypedStep::resolve_outputs`' cache relies on).
    pub(crate) fn new(inner: OutputsViewAny) -> Self {
        Self { inner, _phantom: std::marker::PhantomData }
    }
}

/// Step trait — every chain link implements this.
///
/// `Send + 'static`:
///   - `Send`: instances move across threads (workers run on dedicated threads).
///   - `'static`: no borrowed references in step state.
///
/// `Clone` is **not** a super-trait. Per-worker copies for `Parallel` steps
/// go through [`Step::new_worker_copy`] instead, which only `Parallel`
/// authors need to implement; `Serial`/`Exclusive` step authors inherit the
/// default panic and pay nothing.
///
/// # Per-worker copy patterns by step kind
///
/// **`Parallel` steps** must override [`Step::new_worker_copy`].
/// `build_worker_storage` calls it once per extra host worker (see
/// [`PoolPlacement`]) to materialize each host's private instance; a clone
/// hosted on a driver is the original instance, so no copy is made. The typical
/// impl forwards to a regular `Clone` impl (most parallel steps either
/// `#[derive(Clone)]` or hand-roll a `Clone` that resets per-worker scratch
/// state). For example:
///
/// ```ignore
/// #[derive(Clone)]
/// pub struct ParseBamRecords;
///
/// impl Step for ParseBamRecords {
///     // ...
///     fn new_worker_copy(&self) -> Self { self.clone() }
/// }
/// ```
///
/// Closure-driven `Parallel` steps (`process(fn)`, `serialize(fn)`) wrap
/// their closure in `Arc<dyn Fn>` so the per-worker copy is one atomic
/// increment.
///
/// **`Serial` and `Exclusive` steps** do not override
/// [`Step::new_worker_copy`]. The framework holds a single instance (behind
/// a `Mutex` for `Serial`, pinned to one worker for `Exclusive`) and never
/// asks for additional copies. The default impl panics with a descriptive
/// message — if it ever fires, that's a framework bug.
pub trait Step: Send + Sized + 'static {
    type Input: Send + HeapSize + 'static;
    type Outputs: StepOutputs;

    /// Static description of how this step is scheduled.
    fn profile(&self) -> StepProfile;

    /// Optional scheduling hint for `Serial` kinds. Defaults to
    /// `Affinity::None` (any worker may attempt the step). Override for
    /// I/O sources/sinks that benefit from thread locality — see the
    /// [`Affinity`] enum docs.
    ///
    /// Ignored for `Parallel` and `Exclusive` kinds (those have their
    /// own per-worker dispatch model).
    fn affinity(&self) -> Affinity {
        Affinity::None
    }

    /// Which dedicated driver thread this step runs on, for [`StepKind::Detached`]
    /// steps. Defaults to [`DetachedGroup::PerStep`] (its own thread — legacy
    /// behavior). Override to [`DetachedGroup::Shared`] to co-locate several
    /// detached steps on one driver thread (the true N+2 model). Ignored for
    /// non-`Detached` kinds.
    fn detached_group(&self) -> DetachedGroup {
        DetachedGroup::PerStep
    }

    /// Which pool workers hold a clone of this step. Only meaningful for
    /// [`StepKind::Parallel`]. Defaults to [`PoolPlacement::AllWorkers`]. A
    /// method rather than a `StepProfile` field, like [`Self::affinity`], so a
    /// step that keeps the default does not mention it.
    fn pool_placement(&self) -> PoolPlacement {
        PoolPlacement::AllWorkers
    }

    /// Domain counters this step declares, in slot order. Defaults to `&[]` (the
    /// step declares none). Override — like [`Self::affinity`] /
    /// [`Self::detached_group`] — to opt into per-step bandwidth telemetry: each
    /// returned [`CounterSpec`] gets one runtime atomic slot the step bumps via
    /// `ctx.counters.add(slot, n)` (once per `try_run` with batch totals, never
    /// per record). Read once at chain-build time; the returned slice fixes the
    /// slot layout, so keep it a stable `&'static` in a fixed order.
    fn counters(&self) -> &'static [CounterSpec] {
        &[]
    }

    /// The admission cap this step *instance* shares with the other steps of
    /// its phase, if the chain builder gave it one; `None` means uncapped (the
    /// default). A [`StepCapRef::Fixed`] is one [`PhaseCap`](crate::admission::PhaseCap); a
    /// [`StepCapRef::Phased`] switches between two (`PhasedCap`). This one hook is
    /// the only cap a step reports: the admitting cap
    /// ([`ErasedStep::phase_cap`](crate::ErasedStep::phase_cap)), the
    /// `cap=` label [`crate::Pipeline::dag`] renders, and the caps
    /// `Pipeline::run` binds to its cancel signal and waker (both arms of a
    /// phased cap) are all derived from it, so they cannot disagree. The
    /// builder, not the step type, decides the phase: a `BgzfCompress` is
    /// capped on the standalone-sort terminal and uncapped everywhere else.
    ///
    /// Two kinds of step report a cap, and each must take its permits from that
    /// same cap, or the DAG would advertise a limit the step never applies:
    ///
    /// - **Pool steps** (the sort's ingest, inflate, spill compress and spill
    ///   decompress steps, `MergeWork` for the in-memory fast-path gather, and
    ///   the output compressor) take one permit per item
    ///   through [`crate::admission::admit_input`] (or
    ///   [`PhaseCap::try_acquire`](crate::admission::PhaseCap::try_acquire)
    ///   around a narrower section), passing [`StepCapRef::active`].
    /// - **Serial / Detached steps with off-pool parallel work** (`SortBuffer`
    ///   and the split front's `Sort*Run` for the per-run sort) take the whole cap for that work through
    ///   [`PhaseCap::acquire_whole`](crate::admission::PhaseCap::acquire_whole),
    ///   which may park the step until the cap's pool holders finish their
    ///   current items. Their serial part (one worker or driver thread) is not
    ///   counted against the cap.
    fn step_cap(&self) -> Option<StepCapRef<'_>> {
        None
    }

    /// Off-edge holders of in-flight work this step reports to the deadlock
    /// monitor. Clones of a step, and different steps, may return the same
    /// `Arc`; the runtime counts each distinct channel once. Defaults to none.
    fn side_channels(&self) -> Vec<Arc<dyn SideChannel>> {
        Vec::new()
    }

    /// Step body. Pop from `ctx.input`, push to `ctx.outputs`. Returns
    /// `Progress` / `NoProgress` / `Contention` / `Finished`. Errors propagate via `Err`.
    ///
    /// # Errors
    ///
    /// Returns the underlying I/O error from any failed read, write, or
    /// codec operation inside the step body. The framework records the
    /// first error via `PipelineSignal::record_error` and broadcasts to
    /// other workers.
    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome>;

    /// Construct a fresh per-worker copy of this step. Only `Parallel`
    /// steps need to override this — the framework calls it during
    /// `build_worker_storage` to materialize one instance per host worker
    /// ([`PoolPlacement`]); none when the step is hosted on a driver.
    /// `Serial`/`Exclusive` steps inherit the default panic; the framework
    /// guarantees it is never invoked on them (one shared instance behind
    /// a `Mutex` for `Serial`, pinned to a single owner worker for
    /// `Exclusive`).
    ///
    /// # Panics
    ///
    /// Default impl panics with the step name + kind. Hitting it indicates
    /// a framework bug (the runtime tried to clone a non-`Parallel` step).
    #[must_use]
    fn new_worker_copy(&self) -> Self {
        let p = self.profile();
        panic!(
            "Step::new_worker_copy invoked on '{}' (kind = {:?}); \
             only Parallel steps need to override this. The framework \
             never clones Serial/Exclusive steps — file a bug.",
            p.name, p.kind
        );
    }
}

/// Context passed to `try_run`.
pub struct StepCtx<'a, S: Step> {
    pub input: &'a dyn InputHandle<S::Input>,
    pub outputs: &'a OutputHandles<S::Outputs>,
    /// Pool-worker request handle — see [`PoolHandle::request_worker`] for when
    /// (and when not) to call it.
    pub pool: PoolHandle<'a>,
    /// Per-step domain counters (one atomic per [`Step::counters`] spec). Bump
    /// via `ctx.counters.add(slot, n)`; a no-op (one load + branch) when
    /// telemetry is off, so bumping unconditionally stays zero-cost off-path.
    pub counters: &'a StepCounters,
    /// The pipeline's error/cancel signal, for a step that runs long work
    /// inside one dispatch to poll [`PipelineSignal::is_done`] between pieces
    /// of it (the runtime checks it between dispatches). The single-step
    /// test harness passes its own (`StepProbe::cancel_handle` cancels it).
    pub signal: &'a PipelineSignal,
}

/// Two-input variant of [`Step`]. Used by merge steps (zipper,
/// AAM-aligner-output + original-record-stream) that need to pop
/// from two upstream queues independently.
///
/// Sits **alongside** [`Step`]; single-input steps are unaffected.
/// The framework's [`TypedStep2`](crate::erased::TypedStep2) adapter
/// (`crate::erased::TypedStep2`) is the
/// dual of [`TypedStep`](crate::erased::TypedStep), implementing the same [`ErasedStep`](crate::erased::ErasedStep)
/// contract so the runtime sees no difference between single- and
/// two-input steps at dispatch time.
///
/// The two input branches can be the same type (`InputA == InputB`
/// — what zipper uses, both `RawRecord`) or different types
/// (heterogeneous — also supported, no special case in the
/// framework).
pub trait Step2: Send + Sized + 'static {
    type InputA: Send + HeapSize + 'static;
    type InputB: Send + HeapSize + 'static;
    type Outputs: StepOutputs;

    fn profile(&self) -> StepProfile;

    /// Same semantics as [`Step::affinity`]. Defaults to
    /// `Affinity::None`.
    fn affinity(&self) -> Affinity {
        Affinity::None
    }

    /// Same semantics as [`Step::detached_group`]. Defaults to
    /// [`DetachedGroup::PerStep`].
    fn detached_group(&self) -> DetachedGroup {
        DetachedGroup::PerStep
    }

    /// Which pool workers hold a clone of this step. Only meaningful for
    /// [`StepKind::Parallel`]. Defaults to [`PoolPlacement::AllWorkers`].
    fn pool_placement(&self) -> PoolPlacement {
        PoolPlacement::AllWorkers
    }

    /// Off-edge holders of in-flight work this step reports to the deadlock
    /// monitor. Clones of a step, and different steps, may return the same
    /// `Arc`; the runtime counts each distinct channel once. Defaults to none.
    fn side_channels(&self) -> Vec<Arc<dyn SideChannel>> {
        Vec::new()
    }

    /// Same semantics as [`Step::counters`]. Defaults to `&[]`.
    fn counters(&self) -> &'static [CounterSpec] {
        &[]
    }

    /// Step body. Pop from `ctx.a` (input branch 0) and `ctx.b`
    /// (input branch 1), push to `ctx.outputs`.
    ///
    /// # Errors
    ///
    /// Same handling as [`Step::try_run`].
    fn try_run(&mut self, ctx: &mut StepCtx2<'_, Self>) -> io::Result<StepOutcome>;

    /// Same semantics as [`Step::new_worker_copy`]. Default panics;
    /// only `Parallel` Step2 impls need to override.
    ///
    /// # Panics
    ///
    /// Default impl panics with the step name + kind. Hitting it
    /// indicates a framework bug (the runtime tried to clone a
    /// non-`Parallel` step).
    #[must_use]
    fn new_worker_copy(&self) -> Self {
        let p = self.profile();
        panic!(
            "Step2::new_worker_copy invoked on '{}' (kind = {:?}); \
             only Parallel steps need to override this. The framework \
             never clones Serial/Exclusive steps — file a bug.",
            p.name, p.kind
        );
    }
}

/// Context passed to [`Step2::try_run`]. Holds independent input handles
/// for each branch.
pub struct StepCtx2<'a, S: Step2> {
    pub a: &'a dyn InputHandle<S::InputA>,
    pub b: &'a dyn InputHandle<S::InputB>,
    pub outputs: &'a OutputHandles<S::Outputs>,
    /// Pool-worker request handle — see [`StepCtx::pool`].
    pub pool: PoolHandle<'a>,
    /// Per-step domain counters — see [`StepCtx::counters`].
    pub counters: &'a StepCounters,
}

/// K-input variant of [`Step`], for a step that consumes **K homogeneous**
/// input streams — every input branch carries the same item type `Input`.
///
/// Sits alongside [`Step`] (1 input) and [`Step2`] (2 heterogeneous inputs).
/// The homogeneity is the whole point: because all K branches share one type,
/// the framework can present them as a single **slice** of input handles
/// ([`StepCtxK::inputs`]) indexed by branch, and the per-branch handle storage
/// ([`crate::handles::KInputHandles`]) is a plain array/`Vec` of one handle
/// type — no per-branch associated types, no heterogeneous-tuple wrapper. A
/// step that needs K *different* input types must use nested [`Step2`]s
/// instead; this trait is exclusively for the K-of-one-type lockstep join
/// (e.g. zipping K FASTQ streams whose chunks all decode to `FastqRawChunk`).
///
/// Arity is a runtime value ([`Self::input_count`]), not a type parameter, so a
/// single `impl StepK` serves every K. The builder wires K producer branches
/// via [`crate::builder::PipelineBuilder::append_step_k`]; the runtime pulls K
/// input handles into a [`crate::handles::KInputHandles`] and lends them as a
/// slice per dispatch.
///
/// **Scheduling.** Like [`Step2`], a `StepK` consumer has `input_arity > 1`, so
/// it is never fused (the single-thread fused driver rejects multi-input steps)
/// and its per-branch drain is the step's own responsibility: the step reports
/// [`StepOutcome::Finished`] only once **every** input reports drained.
pub trait StepK: Send + Sized + 'static {
    /// The single item type carried by every one of the K input branches.
    type Input: Send + HeapSize + 'static;
    type Outputs: StepOutputs;

    /// Static scheduling description. `output_queues` / `branch_ordering` size
    /// to `Outputs::arity()` as usual; the *input* arity is reported separately
    /// via [`Self::input_count`] (the profile has no input-arity field).
    fn profile(&self) -> StepProfile;

    /// The number of input branches K this step consumes. Fixed at construction
    /// and reported to the builder so it wires exactly K producer edges, and to
    /// the runtime so it pulls exactly K input handles. Must equal the number of
    /// producer branches wired via `append_step_k`, and the length of
    /// [`StepCtxK::inputs`] the step sees.
    fn input_count(&self) -> usize;

    /// Same semantics as [`Step::affinity`]. Defaults to `Affinity::None`.
    fn affinity(&self) -> Affinity {
        Affinity::None
    }

    /// Same semantics as [`Step::detached_group`]. Defaults to
    /// [`DetachedGroup::PerStep`] (ignored unless the step is `Detached`).
    fn detached_group(&self) -> DetachedGroup {
        DetachedGroup::PerStep
    }

    /// Which pool workers hold a clone of this step. Only meaningful for
    /// [`StepKind::Parallel`]. Defaults to [`PoolPlacement::AllWorkers`].
    fn pool_placement(&self) -> PoolPlacement {
        PoolPlacement::AllWorkers
    }

    /// Off-edge holders of in-flight work this step reports to the deadlock
    /// monitor. Clones of a step, and different steps, may return the same
    /// `Arc`; the runtime counts each distinct channel once. Defaults to none.
    fn side_channels(&self) -> Vec<Arc<dyn SideChannel>> {
        Vec::new()
    }

    /// Same semantics as [`Step::counters`]. Defaults to `&[]`.
    fn counters(&self) -> &'static [CounterSpec] {
        &[]
    }

    /// Step body. Pop from `ctx.inputs[i]` (branch `i`), push to `ctx.outputs`.
    ///
    /// # Errors
    ///
    /// Same handling as [`Step::try_run`].
    fn try_run(&mut self, ctx: &mut StepCtxK<'_, Self>) -> io::Result<StepOutcome>;

    /// Same semantics as [`Step::new_worker_copy`]. Default panics; a `StepK`
    /// is `Serial`/`Exclusive` in every current use (a K-way lockstep join is
    /// inherently serial on its ordering state), so the framework never clones
    /// it. Override only if a `Parallel` `StepK` is ever introduced.
    ///
    /// # Panics
    ///
    /// Default impl panics with the step name + kind.
    #[must_use]
    fn new_worker_copy(&self) -> Self {
        let p = self.profile();
        panic!(
            "StepK::new_worker_copy invoked on '{}' (kind = {:?}); \
             only Parallel steps need to override this. A K-way join is \
             Serial — the framework never clones it — so hitting this is a \
             framework bug.",
            p.name, p.kind
        );
    }
}

/// Context passed to [`StepK::try_run`]. Holds the K per-branch input handles
/// as a single homogeneous slice, indexed by branch (`inputs[i]` is branch
/// `i`, matching the wiring order in `append_step_k`).
pub struct StepCtxK<'a, S: StepK> {
    /// The K input handles, one per wired producer branch, in slot order.
    /// `inputs.len() == S::input_count()`. Each is a non-blocking
    /// [`InputHandle`] over the shared `S::Input` type.
    pub inputs: &'a [&'a dyn InputHandle<S::Input>],
    pub outputs: &'a OutputHandles<S::Outputs>,
    /// Pool-worker request handle — see [`StepCtx::pool`].
    pub pool: PoolHandle<'a>,
    /// Per-step domain counters — see [`StepCtx::counters`].
    pub counters: &'a StepCounters,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::queues::QueueSpec;
    use crate::reorder::BranchOrdering;

    #[test]
    fn step_profile_constructs() {
        let p = StepProfile {
            name: "Test",
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![QueueSpec::CountBounded { capacity: 64 }],
            branch_ordering: vec![BranchOrdering::None],
        };
        assert_eq!(p.name, "Test");
        assert_eq!(p.kind, StepKind::Parallel);
        assert!(!p.sticky);
        assert_eq!(p.output_queues.len(), 1);
        assert!(matches!(p.output_queues[0], QueueSpec::CountBounded { capacity: 64 }));
        assert_eq!(p.branch_ordering, vec![BranchOrdering::None]);
    }

    #[test]
    fn step_kind_is_comparable() {
        assert_eq!(StepKind::Parallel, StepKind::Parallel);
        assert_ne!(StepKind::Parallel, StepKind::Serial);
        assert_ne!(StepKind::Serial, StepKind::Exclusive);
    }

    #[test]
    fn step_outcome_includes_finished() {
        let o = StepOutcome::Finished;
        assert_eq!(o, StepOutcome::Finished);
        assert_ne!(StepOutcome::Finished, StepOutcome::Progress);
        assert_ne!(StepOutcome::Finished, StepOutcome::NoProgress);
        assert_ne!(StepOutcome::Finished, StepOutcome::Contention);
    }
}

#[cfg(test)]
mod step_trait_compile_tests {
    use super::*;
    use crate::outputs::Single;
    use crate::queues::QueueSpec;
    use crate::reorder::BranchOrdering;

    /// Stub step that does nothing — exercises the trait declaration.
    #[derive(Clone)]
    struct NopStep;

    impl Step for NopStep {
        type Input = u32;
        type Outputs = Single<u32>;

        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "Nop",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::CountBounded { capacity: 1 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }

        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
    }

    #[test]
    fn nop_step_advertises_profile() {
        let s = NopStep;
        let p = s.profile();
        assert_eq!(p.name, "Nop");
        assert_eq!(p.kind, StepKind::Parallel);
    }

    /// Stub multi-output step — exercises tuple Outputs.
    #[derive(Clone)]
    struct FanOutStep;

    impl Step for FanOutStep {
        type Input = u32;
        type Outputs = (u32, String);

        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "FanOut",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![
                    QueueSpec::CountBounded { capacity: 1 },
                    QueueSpec::CountBounded { capacity: 1 },
                ],
                branch_ordering: vec![BranchOrdering::None, BranchOrdering::None],
            }
        }

        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
    }

    #[test]
    fn fan_out_step_advertises_profile() {
        let s = FanOutStep;
        assert_eq!(s.profile().name, "FanOut");
    }

    /// Default `new_worker_copy` panics on Serial steps. The framework
    /// guarantees it never invokes this on Serial/Exclusive in practice;
    /// this test pins the safety-net behavior in case a future refactor
    /// accidentally calls it. The panic message must include the step
    /// name so a real-world hit is debuggable.
    #[test]
    #[should_panic(expected = "SerialStub")]
    fn new_worker_copy_default_panics_for_serial() {
        struct SerialStub;
        impl Step for SerialStub {
            type Input = u32;
            type Outputs = Single<u32>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "SerialStub",
                    kind: StepKind::Serial,
                    sticky: false,
                    output_queues: vec![QueueSpec::CountBounded { capacity: 1 }],
                    branch_ordering: vec![BranchOrdering::None],
                }
            }
            fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                Ok(StepOutcome::NoProgress)
            }
        }
        let _ = SerialStub.new_worker_copy();
    }

    /// A two-input step that overrides nothing beyond the required items, so
    /// the trait defaults are what the framework will read.
    struct Step2Stub;
    impl Step2 for Step2Stub {
        type InputA = u32;
        type InputB = u64;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "Step2Stub",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::CountBounded { capacity: 1 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx2<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
    }

    /// `Step2` mirrors `Step`'s defaults: any worker may attempt a Serial step,
    /// and a step that opts into `Detached` gets its own driver thread unless it
    /// asks to share one. Pinning these keeps the two traits from drifting.
    #[test]
    fn step2_defaults_match_step_defaults() {
        let s = Step2Stub;
        assert!(matches!(s.affinity(), Affinity::None));
        assert!(matches!(s.detached_group(), DetachedGroup::PerStep));
    }

    /// Same safety net as `new_worker_copy_default_panics_for_serial`, for the
    /// two-input trait: the framework never clones a non-`Parallel` step, so
    /// reaching this default is a framework bug and must name the step.
    #[test]
    #[should_panic(expected = "Step2Stub")]
    fn step2_new_worker_copy_default_panics_for_serial() {
        let _ = Step2Stub.new_worker_copy();
    }
}

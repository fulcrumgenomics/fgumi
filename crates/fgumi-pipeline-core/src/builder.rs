//! `Pipeline`, `PipelineBuilder`, `Chain<O>`, `MultiChain2/3/4`, `BuildError`.
//!
//! The builder uses `RefCell` for the steps + graph so multiple `Chain`
//! handles (one per branch of a multi-output step) can coexist as `&self`.
//! Move semantics on `Chain` enforce single-consumer per branch at the
//! type-system level; the `ChainGraph` performs the runtime all-wired check.

use crate::liveness::LivenessCounter;
use std::cell::RefCell;
use std::marker::PhantomData;
use std::sync::Arc;

use super::erased::{ErasedStep, TypedStep, TypedStep2, TypedStepK};
use super::item::HeapSize;
use super::outputs::{Single, StepOutputs};
use super::runtime::stats::{PipelineStats, TimingResolution};
use super::signal::{CancelHandle, PipelineSignal};
use super::step::{Step, Step2, StepK};
use super::topology::{BranchIdx, ChainGraph, StepIdx};

/// Errors from `PipelineBuilder::build()`.
#[derive(Debug)]
pub enum BuildError {
    UnwiredOutput {
        step: &'static str,
        branch: &'static str,
    },
    Empty,
    /// A step whose `Input = ()` (a source) has an edge wired INTO it. Its
    /// input is implicit, so chain-context construction hands it a dummy unit
    /// input handle and nothing ever pops the wired edge — the producer's
    /// output would be silently discarded.
    WiredIntoSource {
        step: &'static str,
        producer: &'static str,
    },
    /// The steps report more distinct phase caps than one run can track
    /// ([`MAX_PHASE_CAPS`](crate::MAX_PHASE_CAPS)). Refused for every
    /// pipeline, since every run's wake plan indexes its caps; real chains use
    /// a handful.
    TooManyPhaseCaps {
        caps: usize,
    },
}

impl std::fmt::Display for BuildError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::UnwiredOutput { step, branch } => {
                write!(f, "step {step:?} has unwired output branch {branch:?}")
            }
            Self::Empty => write!(f, "pipeline has no steps"),
            Self::WiredIntoSource { step, producer } => write!(
                f,
                "step {step:?} is a source (Input = ()) but {producer:?} is wired into it; \
                 a source's input is implicit, so those items would never be consumed"
            ),
            Self::TooManyPhaseCaps { caps } => write!(
                f,
                "the pipeline's steps report {caps} distinct phase caps; a run may use at most {}",
                crate::MAX_PHASE_CAPS
            ),
        }
    }
}

impl std::error::Error for BuildError {}

/// How much pipeline instrumentation to collect. Off by default (zero overhead:
/// queues stay non-instrumented and no sampler thread spawns). Each higher level
/// is a superset of the one below.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum InstrumentationLevel {
    /// No edge instrumentation. The pool hot path takes its existing zero-cost
    /// route; this is the production default.
    #[default]
    Off,
    /// Per-edge throughput/occupancy/latency counters + the occupancy sampler +
    /// the end-of-run edge table and bottleneck verdict.
    Summary,
    /// `Summary` plus a per-tick occupancy/throughput timeline TSV.
    Timeline,
    /// `Timeline` plus direct dwell/park-time latency (Detached edges).
    Deep,
}

impl InstrumentationLevel {
    /// `true` for any level above `Off` (edge metrics are collected).
    #[must_use]
    pub fn is_on(self) -> bool {
        !matches!(self, Self::Off)
    }

    /// `true` if the background occupancy sampler should run.
    #[must_use]
    pub fn samples(self) -> bool {
        self.is_on()
    }

    /// `true` if the per-tick timeline TSV should be written.
    #[must_use]
    pub fn timeline(self) -> bool {
        matches!(self, Self::Timeline | Self::Deep)
    }

    /// `true` if direct dwell/park-time latency should be recorded.
    #[must_use]
    pub fn deep(self) -> bool {
        matches!(self, Self::Deep)
    }

    /// The lowercase token for this level, as accepted by [`FromStr`](std::str::FromStr) and
    /// printed by [`Display`](std::fmt::Display).
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Off => "off",
            Self::Summary => "summary",
            Self::Timeline => "timeline",
            Self::Deep => "deep",
        }
    }
}

impl std::str::FromStr for InstrumentationLevel {
    type Err = String;

    /// Parse a `--pipeline-trace` / `FGUMI_PIPELINE_TRACE` token
    /// (case-insensitive). Used directly as the clap value parser (the field is
    /// typed `InstrumentationLevel`, with no `value_parser` attribute), so an
    /// unrecognized `--pipeline-trace` value is rejected at parse time.
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s.to_ascii_lowercase().as_str() {
            "off" => Ok(Self::Off),
            "summary" => Ok(Self::Summary),
            "timeline" => Ok(Self::Timeline),
            "deep" => Ok(Self::Deep),
            other => Err(format!(
                "invalid instrumentation level '{other}' (expected: off | summary | timeline | deep)"
            )),
        }
    }
}

impl std::fmt::Display for InstrumentationLevel {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

#[derive(Clone)]
pub struct PipelineConfig {
    pub threads: usize,
    /// Optional shared stats collector. Construct via `Pipeline::stats()`,
    /// then pass into the config; the framework writes per-step counters
    /// during the run, and the caller reads them after `run` returns.
    /// `None` (the default) keeps the worker loop on its zero-cost path.
    pub stats: Option<Arc<PipelineStats>>,
    /// Deadlock-detection timeout in seconds. When > 0, `Pipeline::run`
    /// spawns a background monitor that polls liveness every `timeout / 4`
    /// seconds (clamped to ≥1s). If no step has progressed (or finished) for
    /// `timeout` seconds, the monitor logs at warn level so the user has a
    /// starting point for debugging the stall. `0` (default) disables the
    /// monitor.
    ///
    /// `stats` is **optional** and independent of arming: liveness comes from
    /// [`crate::liveness::LivenessCounter`], and a stats handle only adds the
    /// per-step snapshot to the stall report. The helpers in
    /// `commands/common.rs` auto-attach a stats handle when this is non-zero so
    /// those reports are populated without callers pairing the two flags.
    ///
    /// Mirrors the legacy framework's `--deadlock-timeout` semantics
    /// (default 10s, 0 = disabled).
    pub deadlock_timeout_secs: u64,
    /// Total byte budget for byte-bounded queues across the chain.
    /// `None` keeps each queue at the per-step limit set by its
    /// `QueueSpec::ByteBounded { limit_bytes }`. `Some(total)` is a
    /// ceiling on those queues' bytes, not a target: an initial pass
    /// shrinks any queue whose declared limit exceeds its even share
    /// `total / n` down to that share (never growing one), and a
    /// background rebalancer periodically reads queue fullness and
    /// shifts limit from consistently-empty queues to consistently-full
    /// ones, conserving the sum of the limits.
    ///
    /// Floor of 1 MiB per queue (or the declared limit, if smaller) is
    /// enforced regardless of the rebalancer's decisions to prevent
    /// pathological starvation.
    ///
    /// A `QueueSpec::FixedByteBounded` queue is outside the budget: it keeps
    /// its declared limit, is not counted in the split, and is never
    /// rebalanced.
    pub queue_memory_total: Option<u64>,
    /// How much per-edge instrumentation to collect (default `Off` = zero
    /// overhead). Threaded into queue construction (instrumented transports) and
    /// the occupancy sampler. See [`InstrumentationLevel`].
    pub instrumentation: InstrumentationLevel,
    /// Where to write the per-tick timeline TSV when
    /// `instrumentation.timeline()`. `None` → a default `pipeline-trace.tsv`.
    pub trace_path: Option<std::path::PathBuf>,
    /// Per-worker dispatch-order policy. The default
    /// [`ChainOrderScheduler`](crate::runtime::ChainOrderScheduler) walks live
    /// steps upstream-first (historical behaviour). A chain may opt into
    /// [`DrainFirstScheduler`](crate::runtime::DrainFirstScheduler) to walk
    /// downstream-first (drain buffered work before producing more) — e.g. the
    /// sort chain, to overlap its serial boundary/key scan with the parallel
    /// inflate instead of starving it behind inflate on the shared pool.
    pub scheduler: Arc<dyn super::runtime::Scheduler>,
    /// Where + how often to emit the per-tick telemetry TSVs — six files,
    /// `<stem>.ticks.{summary,edges,workers,steps,counters,counter_names}.tsv`
    /// (`summary`/`edges`/`workers`/`counters` per tick; `steps`/`counter_names`
    /// written once). `None` (the default)
    /// keeps the zero-cost path: no [`WorkerStateBoard`](crate::runtime::worker_state::WorkerStateBoard)
    /// is built and every worker/sampler is handed `None`. `Some(..)` sizes the
    /// board, stamps each worker/detached-driver thread, and drives the tick
    /// telemetry from the occupancy sampler.
    pub telemetry: Option<crate::runtime::telemetry::TelemetryConfig>,
    /// Optional resident-set-size probe. When set, the sampler calls it once per
    /// tick for the summary row's `rss_bytes` column. `None` (the default) leaves
    /// that column empty. Boxed behind an `Arc` so the config stays `Clone`; the
    /// probe must be `Send + Sync` because the sampler invokes it from its own
    /// thread.
    pub rss_probe: Option<Arc<dyn Fn() -> Option<u64> + Send + Sync>>,
    /// Test support (`test-utils`, hidden): per-thread idle-timer overrides.
    /// See [`crate::runtime::worker_core::TestBackoff`].
    #[cfg(any(test, feature = "test-utils"))]
    #[doc(hidden)]
    pub test_backoff: Vec<crate::runtime::worker_core::TestBackoff>,
    /// Test support (`test-utils`, hidden): the admission byte ceiling applied
    /// to every ordered edge after the queue budget is set. Lets a test drive a
    /// chain into its admission gates, which no step can set.
    #[cfg(any(test, feature = "test-utils"))]
    #[doc(hidden)]
    pub test_reorder_overflow_bytes: Option<u64>,
    /// Test support (this crate's tests only): called once on the thread that
    /// runs `Pipeline::run`, right after it spawns the pool workers and before
    /// it joins them, with the run's wake plan and `n_threads` (multi-thread
    /// runs only). Lets a test observe what the run itself did — e.g. that
    /// every worker registered — without calling the plan's API on the run's
    /// behalf. Per run, so concurrent tests in one process never see each
    /// other's hook.
    #[cfg(test)]
    pub(crate) test_after_spawn: Option<AfterSpawnHook>,
    /// Test support (this crate's tests only): this run's worker-loop hooks
    /// and recorders (`runtime::driver::test_hooks`), handed to this run's
    /// pool workers and drivers only. Per run, like `test_after_spawn`.
    #[cfg(test)]
    pub(crate) test_hooks: Option<Arc<crate::runtime::driver::test_hooks::TestHooks>>,
}

/// [`PipelineConfig::test_after_spawn`]'s callback.
#[cfg(test)]
pub(crate) type AfterSpawnHook = Arc<dyn Fn(&crate::runtime::wake::WakePlan, usize) + Send + Sync>;

impl std::fmt::Debug for PipelineConfig {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        // `rss_probe` holds an `Arc<dyn Fn>`, which is not `Debug`; render it as a
        // presence marker and delegate every other field to its own `Debug`.
        f.debug_struct("PipelineConfig")
            .field("threads", &self.threads)
            .field("stats", &self.stats)
            .field("deadlock_timeout_secs", &self.deadlock_timeout_secs)
            .field("queue_memory_total", &self.queue_memory_total)
            .field("instrumentation", &self.instrumentation)
            .field("trace_path", &self.trace_path)
            .field("scheduler", &self.scheduler)
            .field("telemetry", &self.telemetry)
            .field("rss_probe", &self.rss_probe.as_ref().map(|_| &"<fn>"))
            .finish_non_exhaustive()
    }
}

impl Default for PipelineConfig {
    fn default() -> Self {
        Self {
            threads: std::thread::available_parallelism().map_or(1, std::num::NonZero::get),
            stats: None,
            // Still disarmed by default — but for a different reason than
            // before, and the remaining blocker is now the only one.
            //
            // It used to be unaffordable: liveness came from `PipelineStats`,
            // so arming the monitor meant paying `Instant::now()` on every
            // dispatch. That is fixed — liveness is now a sharded counter
            // (`crate::liveness`), and the monitor's teardown no longer polls a
            // flag in 25ms slices, which cost up to a full slice of dead time on
            // every run (measured at +80% wall on a 27ms pipeline). Both costs
            // are gone; benchmarking shows arming it is now free within noise.
            //
            // What still blocks flipping this to `DEFAULT_DEADLOCK_TIMEOUT_SECS`
            // is `PipelineError::MonitorBlindTransport`: an armed monitor
            // *rejects* any chain with a non-`ByteBounded` edge, because its
            // stall verdict distinguishes "idle" from "wedged" by what the
            // byte-bounded edges hold and cannot see an `Unbounded` or
            // `CountBounded` queue.
            // `Process2` uses `CountBounded`, so defaulting this on would fail
            // those chains outright rather than merely watching them. Teaching
            // the verdict to handle byte-blind edges is its own change.
            //
            // Both the arming and the transport requirement are properties of
            // the *scheduled* path only: a run that fuses to a single thread
            // returns before either, so it would neither gain the monitor nor
            // be rejected for a byte-blind edge. It is bounded by the fused
            // path's own stall budget instead.
            deadlock_timeout_secs: 0,
            queue_memory_total: None,
            instrumentation: InstrumentationLevel::Off,
            trace_path: None,
            scheduler: Arc::new(super::runtime::ChainOrderScheduler),
            telemetry: None,
            rss_probe: None,
            #[cfg(any(test, feature = "test-utils"))]
            test_backoff: Vec::new(),
            #[cfg(any(test, feature = "test-utils"))]
            test_reorder_overflow_bytes: None,
            #[cfg(test)]
            test_after_spawn: None,
            #[cfg(test)]
            test_hooks: None,
        }
    }
}

/// One run's test idle-timer overrides (`PipelineConfig::test_backoff`): the
/// single lookup `Pipeline::run` uses. Always empty without `test-utils`,
/// which is every real run.
struct IdleOverrides {
    #[cfg(any(test, feature = "test-utils"))]
    entries: Vec<crate::runtime::worker_core::TestBackoff>,
}

impl IdleOverrides {
    fn of(config: &PipelineConfig) -> Self {
        #[cfg(not(any(test, feature = "test-utils")))]
        let _ = config;
        Self {
            #[cfg(any(test, feature = "test-utils"))]
            entries: config.test_backoff.clone(),
        }
    }

    /// The override for pool worker `w`, if any.
    fn worker(&self, w: usize) -> Option<u64> {
        self.lookup(w, false)
    }

    /// The override for driver `d`, if any.
    fn driver(&self, d: usize) -> Option<u64> {
        self.lookup(d, true)
    }

    #[allow(clippy::unused_self)] // reads `entries` only in a test-utils build
    fn lookup(&self, i: usize, driver: bool) -> Option<u64> {
        #[cfg(any(test, feature = "test-utils"))]
        {
            use crate::runtime::worker_core::{TestBackoffTarget, backoff_override_for};
            let t =
                if driver { TestBackoffTarget::Driver(i) } else { TestBackoffTarget::Worker(i) };
            backoff_override_for(&self.entries, t)
        }
        #[cfg(not(any(test, feature = "test-utils")))]
        {
            let _ = (i, driver);
            None
        }
    }
}

impl PipelineConfig {
    /// Builder-style helper to attach a stats collector.
    #[must_use]
    pub fn with_stats(mut self, stats: Arc<PipelineStats>) -> Self {
        self.stats = Some(stats);
        self
    }

    /// Builder-style helper to set the deadlock-detection timeout.
    /// [`DEFAULT_DEADLOCK_TIMEOUT_SECS`] is the recommended value.
    /// `0` disables it.
    ///
    /// **Scheduled path only.** A non-zero value arms the monitor, and arming
    /// additionally requires every output transport to be `ByteBounded` — see
    /// [`crate::signal::PipelineError::MonitorBlindTransport`]. A run that
    /// fuses to a single thread returns before either the transport check or
    /// the monitor spawn, so it accepts a non-zero timeout with `CountBounded`
    /// or `Unbounded` edges and simply ignores it; the fused path is bounded by
    /// its own stall budget instead.
    ///
    /// `stats` is **optional** and independent of arming: liveness comes from
    /// [`crate::liveness::LivenessCounter`], and a stats handle only adds the
    /// per-step snapshot to the stall report.
    #[must_use]
    pub fn with_deadlock_timeout(mut self, timeout_secs: u64) -> Self {
        self.deadlock_timeout_secs = timeout_secs;
        self
    }

    /// Builder-style helper to set the per-worker dispatch-order policy.
    /// Defaults to [`ChainOrderScheduler`](crate::runtime::ChainOrderScheduler)
    /// (upstream-first); pass
    /// [`DrainFirstScheduler`](crate::runtime::DrainFirstScheduler) to walk
    /// downstream-first.
    #[must_use]
    pub fn with_scheduler(mut self, scheduler: Arc<dyn super::runtime::Scheduler>) -> Self {
        self.scheduler = scheduler;
        self
    }

    /// Builder-style helper to set the total queue-memory budget.
    /// `None` keeps per-step `ByteBounded` limits at their static
    /// values; `Some(total)` enables the rebalancer.
    #[must_use]
    pub fn with_queue_memory_total(mut self, total: Option<u64>) -> Self {
        self.queue_memory_total = total;
        self
    }

    /// Builder-style helper to set the instrumentation level (default `Off`).
    #[must_use]
    pub fn with_instrumentation(mut self, level: InstrumentationLevel) -> Self {
        self.instrumentation = level;
        self
    }

    /// Builder-style helper to enable the six-file per-tick telemetry. `Some(..)`
    /// sizes the [`WorkerStateBoard`](crate::runtime::worker_state::WorkerStateBoard) and drives
    /// the tick telemetry from the occupancy sampler; the default (`None`) keeps
    /// the zero-cost path.
    #[must_use]
    pub fn with_telemetry(mut self, telemetry: crate::runtime::telemetry::TelemetryConfig) -> Self {
        self.telemetry = Some(telemetry);
        self
    }

    /// Builder-style helper to attach an RSS probe for the telemetry summary
    /// row's `rss_bytes` column.
    #[must_use]
    pub fn with_rss_probe(mut self, probe: Arc<dyn Fn() -> Option<u64> + Send + Sync>) -> Self {
        self.rss_probe = Some(probe);
        self
    }
}

pub struct PipelineBuilder {
    inner: RefCell<BuilderInner>,
}

struct BuilderInner {
    steps: Vec<Box<dyn ErasedStep>>,
    graph: ChainGraph,
}

impl Default for PipelineBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl PipelineBuilder {
    #[must_use]
    pub fn new() -> Self {
        Self { inner: RefCell::new(BuilderInner { steps: Vec::new(), graph: ChainGraph::new() }) }
    }

    /// Add the first chain link. Requires `step: Step<Input = ()>` (i.e., a source).
    #[must_use = "pipeline branches must be wired to a sink"]
    pub fn chain<S>(&self, step: S) -> Chain<'_, S::Outputs>
    where
        S: Step<Input = ()>,
    {
        let mut inner = self.inner.borrow_mut();
        // Input arity 0, not `register_step`'s default of 1: a source's input is
        // implicit, so the graph must reject any attempt to wire an edge INTO
        // it. See `append_source` for the failure the default lets through.
        let counters = step.counters();
        let producer =
            inner.graph.register_step_with_input_arity(step.profile().name, S::Outputs::arity(), 0);
        inner.graph.set_step_counters(producer, counters);
        inner.steps.push(Box::new(TypedStep::new(step)));

        Chain { builder: self, producer, branch: BranchIdx(0), _phantom: PhantomData }
    }

    /// Add a source step (first link) without requiring the typed `Chain`
    /// return value. Used by the `ChainBuilder` in the parent `fgumi` crate's
    /// `pipeline::chains` to accumulate steps across `add_source` /
    /// `add_<stage>` / `add_sink` method calls.
    ///
    /// Returns `(StepIdx, BranchIdx(0))` for the newly registered step.
    /// The caller tracks this tail and passes it to
    /// [`Self::append_step`] for all subsequent steps.
    ///
    /// This deliberately bypasses the typed `Chain<'_, S::Outputs>` API.
    /// Type correctness is NOT validated at [`Self::build`] time — `build()`
    /// only checks that the chain is non-empty (rejecting a zero-step chain with
    /// `BuildError::Empty`) and that every output branch is wired. A mis-typed step
    /// sequence (e.g. a step whose `Input=A` consumes an output of type `B`)
    /// builds successfully and panics at the first dispatch in
    /// `TypedStep::resolve_input` with "input handle downcast failed —
    /// chain topology invariant". That panic is loud and immediate but it
    /// is a runtime check, not a compile-time or build-time one. Callers
    /// are responsible for maintaining type correctness. `pub` so the
    /// `chains` layer in the parent `fgumi` crate can drive incremental
    /// assembly across the crate boundary.
    pub fn append_source<S>(&self, step: S) -> (StepIdx, BranchIdx)
    where
        S: Step<Input = ()>,
    {
        let mut inner = self.inner.borrow_mut();
        // Input arity 0 — see `chain`. Leaving this at `register_step`'s default
        // of 1 makes a source look like it has a free input slot: because
        // `HeapSize for ()` exists, a producer whose output shape is
        // `Single<()>` type-checks against a `Step<Input = ()>`, `wire_to_slot`
        // accepts slot 0 against the bogus arity, `build()` reports the chain
        // fully wired, and `build_chain_contexts_inner` still takes the
        // `is_source()` branch and hands the step a dummy unit input handle —
        // so the wired edge's items are never popped. Registering arity 0 makes
        // the graph reject that edge at wire time instead.
        let counters = step.counters();
        let producer =
            inner.graph.register_step_with_input_arity(step.profile().name, S::Outputs::arity(), 0);
        inner.graph.set_step_counters(producer, counters);
        inner.steps.push(Box::new(TypedStep::new(step)));
        (producer, BranchIdx(0))
    }

    /// Append a step to the chain by wiring it to the current tail
    /// `(prev_producer, prev_branch)`. Used by the parent crate's
    /// `ChainBuilder` for the same reason as [`Self::append_source`] —
    /// type-erased incremental chain assembly across method-boundary calls.
    ///
    /// Returns `(StepIdx, BranchIdx(0))` for the newly registered step.
    pub fn append_step<S: Step>(
        &self,
        step: S,
        prev: (StepIdx, BranchIdx),
    ) -> (StepIdx, BranchIdx) {
        let mut inner = self.inner.borrow_mut();
        let counters = step.counters();
        let consumer = inner.graph.register_step(step.profile().name, S::Outputs::arity());
        inner.graph.wire(prev.0, prev.1, consumer);
        inner.graph.set_step_counters(consumer, counters);
        inner.steps.push(Box::new(TypedStep::new(step)));
        (consumer, BranchIdx(0))
    }

    /// Append a two-input [`Step2`] step, wiring `prev_a` into input slot 0
    /// and `prev_b` into input slot 1. The type-erased counterpart of
    /// [`MultiChain2Ordered::join`] — used by the parent crate's
    /// `ChainBuilder::add_zipper` to wire the unmapped and mapped source
    /// chains into the zipper-merge step across method-boundary calls.
    ///
    /// Returns `(StepIdx, BranchIdx(0))` for the newly registered step.
    pub fn append_step2<S: Step2>(
        &self,
        step: S,
        prev_a: (StepIdx, BranchIdx),
        prev_b: (StepIdx, BranchIdx),
    ) -> (StepIdx, BranchIdx) {
        let mut inner = self.inner.borrow_mut();
        let counters = step.counters();
        let consumer =
            inner.graph.register_step_with_input_arity(step.profile().name, S::Outputs::arity(), 2);
        inner.graph.wire_to_slot(prev_a.0, prev_a.1, consumer, 0);
        inner.graph.wire_to_slot(prev_b.0, prev_b.1, consumer, 1);
        inner.graph.set_step_counters(consumer, counters);
        inner.steps.push(Box::new(TypedStep2::new(step)));
        (consumer, BranchIdx(0))
    }

    /// Append a homogeneous K-input [`StepK`] step, wiring `prevs[i]` into the
    /// consumer's input slot `i` (in order). The K-input generalization of
    /// [`Self::append_step2`] — used by the parent crate's `ChainBuilder` to
    /// wire K per-stream FASTQ decode tails into a single lockstep zip.
    ///
    /// `prevs.len()` must equal `step.input_count()` (the arity the runtime
    /// pulls); a mismatch is a wiring bug that surfaces as an unwired-slot
    /// error at [`Self::build`] or an edge-count assert at chain-context build.
    /// K must be >= 2 (K < 2 should be a [`Step`]).
    ///
    /// Returns `(StepIdx, BranchIdx(0))` for the newly registered step.
    ///
    /// # Panics
    ///
    /// Panics if `prevs.len() != step.input_count()` or `prevs.len() < 2`.
    pub fn append_step_k<S: StepK>(
        &self,
        step: S,
        prevs: &[(StepIdx, BranchIdx)],
    ) -> (StepIdx, BranchIdx) {
        let arity = step.input_count();
        assert!(arity >= 2, "append_step_k requires input_count >= 2, got {arity}");
        assert_eq!(
            prevs.len(),
            arity,
            "append_step_k: {} producer edges wired but step '{}' declares input_count {arity}",
            prevs.len(),
            step.profile().name,
        );
        let mut inner = self.inner.borrow_mut();
        let counters = step.counters();
        let consumer = inner.graph.register_step_with_input_arity(
            step.profile().name,
            S::Outputs::arity(),
            arity,
        );
        for (slot, &(prev_producer, prev_branch)) in prevs.iter().enumerate() {
            inner.graph.wire_to_slot(prev_producer, prev_branch, consumer, slot);
        }
        inner.graph.set_step_counters(consumer, counters);
        inner.steps.push(Box::new(TypedStepK::new(step)));
        (consumer, BranchIdx(0))
    }

    /// Finalize the chain. Returns `Err(UnwiredOutput)` if any output branch
    /// is dangling, `Err(Empty)` if the chain has zero steps,
    /// `Err(TooManyPhaseCaps)` if its steps report more than
    /// [`MAX_PHASE_CAPS`](crate::MAX_PHASE_CAPS) distinct phase caps.
    ///
    /// # Errors
    ///
    /// See `BuildError`.
    pub fn build(self) -> Result<Pipeline, BuildError> {
        let inner = self.inner.into_inner();
        if inner.steps.is_empty() {
            return Err(BuildError::Empty);
        }
        if let Some((producer, _branch, branch_name)) = inner.graph.first_unwired() {
            return Err(BuildError::UnwiredOutput {
                step: inner.graph.step_name(producer),
                branch: branch_name,
            });
        }
        // Registering sources with `input_arity = 0` makes `wire_to_slot` reject
        // an edge into a source built through `PipelineBuilder::{chain,
        // append_source}`. It does NOT cover a source reached as a *consumer*:
        // `Chain::chain` / `append_step` register any consumer with arity 1, so
        // a `Step<Input = ()>` appended there wires cleanly. `is_source()` is
        // `Input == ()` regardless of how the step was registered, so check it
        // here — this is the one place every wiring path converges.
        for (idx, step) in inner.steps.iter().enumerate() {
            if !step.is_source() {
                continue;
            }
            let consumer = super::topology::StepIdx(idx);
            if let Some(producer) = inner.graph.first_producer_into(consumer) {
                return Err(BuildError::WiredIntoSource {
                    step: inner.graph.step_name(consumer),
                    producer: inner.graph.step_name(producer),
                });
            }
        }
        // A worker notes the caps it is recorded on in one 64-bit mask.
        let caps = crate::admission::distinct_caps(inner.steps.iter().flat_map(|s| s.bound_caps()));
        if caps.len() > crate::MAX_PHASE_CAPS {
            return Err(BuildError::TooManyPhaseCaps { caps: caps.len() });
        }
        Ok(Pipeline { steps: inner.steps, graph: inner.graph, signal: PipelineSignal::new() })
    }
}

/// In-progress chain handle. Each `.chain()` call consumes self and returns
/// a fresh `Chain` rooted at the new tail (Rust move semantics enforce
/// single-consumer at the type-system level).
#[must_use = "pipeline branches must be wired to a sink"]
pub struct Chain<'b, O> {
    builder: &'b PipelineBuilder,
    producer: StepIdx,
    branch: BranchIdx,
    _phantom: PhantomData<fn() -> O>,
}

impl<'b, T: Send + HeapSize + 'static> Chain<'b, Single<T>> {
    /// Extend the chain with a step accepting `T`.
    #[must_use = "pipeline branches must be wired to a sink"]
    pub fn chain<S>(self, step: S) -> Chain<'b, S::Outputs>
    where
        S: Step<Input = T>,
    {
        let mut inner = self.builder.inner.borrow_mut();
        let counters = step.counters();
        let consumer = inner.graph.register_step(step.profile().name, S::Outputs::arity());
        inner.graph.wire(self.producer, self.branch, consumer);
        inner.graph.set_step_counters(consumer, counters);
        inner.steps.push(Box::new(TypedStep::new(step)));

        Chain {
            builder: self.builder,
            producer: consumer,
            branch: BranchIdx(0),
            _phantom: PhantomData,
        }
    }
}

impl<'b, T: Send + super::item::HeapSize + super::item::Ordered + 'static>
    Chain<'b, super::outputs::OrderedBytesSingle<T>>
{
    /// Extend the chain with a step accepting `T`. Mirror of
    /// `Chain<Single<T>>::chain` for the heap-aware ordered output shape
    /// used by Phase 3 BAM steps.
    #[must_use = "pipeline branches must be wired to a sink"]
    pub fn chain<S>(self, step: S) -> Chain<'b, S::Outputs>
    where
        S: Step<Input = T>,
    {
        let mut inner = self.builder.inner.borrow_mut();
        let counters = step.counters();
        let consumer = inner.graph.register_step(step.profile().name, S::Outputs::arity());
        inner.graph.wire(self.producer, self.branch, consumer);
        inner.graph.set_step_counters(consumer, counters);
        inner.steps.push(Box::new(TypedStep::new(step)));

        Chain {
            builder: self.builder,
            producer: consumer,
            branch: BranchIdx(0),
            _phantom: PhantomData,
        }
    }
}

impl Chain<'_, ()> {
    /// Convenience to drop a sink-tail chain handle without `let _ = ...`.
    /// Sinks have `Outputs = ()` (zero branches) so the all-wired check
    /// never flags them; this method exists only to suppress the
    /// `#[must_use]` warning at the call site when a chain naturally ends
    /// at a sink.
    pub fn into_sink_marker(self) {
        let _ = (self.builder, self.producer, self.branch);
    }
}

impl<'b, A: Send + HeapSize + 'static, B: Send + HeapSize + 'static> Chain<'b, (A, B)> {
    /// Convert a 2-output chain into per-branch sub-chains.
    #[must_use = "all chain branches must be wired to a sink"]
    pub fn into_multi(self) -> MultiChain2<'b, A, B> {
        MultiChain2 {
            b0: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(0),
                _phantom: PhantomData,
            },
            b1: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(1),
                _phantom: PhantomData,
            },
            _phantom: PhantomData,
        }
    }
}

impl<'b, A, B> Chain<'b, super::outputs::OrderedBytesTuple2<A, B>>
where
    A: Send + super::item::HeapSize + super::item::Ordered + 'static,
    B: Send + super::item::HeapSize + super::item::Ordered + 'static,
{
    /// Convert a 2-output ordered + byte-bounded chain into per-branch
    /// sub-chains. Each branch is exposed as
    /// `Chain<OrderedBytesSingle<X>>` so downstream chained steps see
    /// the byte-aware ordered shape (matching what
    /// `Chain<OrderedBytesSingle<T>>::chain` accepts).
    #[must_use = "all chain branches must be wired to a sink"]
    pub fn into_multi(self) -> MultiChain2Ordered<'b, A, B> {
        MultiChain2Ordered {
            b0: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(0),
                _phantom: PhantomData,
            },
            b1: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(1),
                _phantom: PhantomData,
            },
            _phantom: PhantomData,
        }
    }
}

impl<'b, A, B, C> Chain<'b, super::outputs::OrderedBytesTuple3<A, B, C>>
where
    A: Send + super::item::HeapSize + super::item::Ordered + 'static,
    B: Send + super::item::HeapSize + super::item::Ordered + 'static,
    C: Send + super::item::HeapSize + super::item::Ordered + 'static,
{
    /// Convert a 3-output ordered + byte-bounded chain into per-branch
    /// sub-chains, the 3-way counterpart of the
    /// [`OrderedBytesTuple2`](super::outputs::OrderedBytesTuple2) impl above.
    ///
    /// Without this, a step whose `Outputs` is `OrderedBytesTuple3` cannot be
    /// wired through the typed builder at all: `append_step` exposes only
    /// branch 0, and branch wiring is not otherwise public — so the step type
    /// checks, builds, and is simply unreachable.
    #[must_use = "all chain branches must be wired to a sink"]
    pub fn into_multi(self) -> MultiChain3Ordered<'b, A, B, C> {
        MultiChain3Ordered {
            b0: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(0),
                _phantom: PhantomData,
            },
            b1: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(1),
                _phantom: PhantomData,
            },
            b2: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(2),
                _phantom: PhantomData,
            },
            _phantom: PhantomData,
        }
    }
}

impl<'b, A, B, C> Chain<'b, (A, B, C)>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
{
    #[must_use = "all chain branches must be wired to a sink"]
    pub fn into_multi(self) -> MultiChain3<'b, A, B, C> {
        MultiChain3 {
            b0: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(0),
                _phantom: PhantomData,
            },
            b1: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(1),
                _phantom: PhantomData,
            },
            b2: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(2),
                _phantom: PhantomData,
            },
            _phantom: PhantomData,
        }
    }
}

impl<'b, A, B, C, D> Chain<'b, (A, B, C, D)>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
    D: Send + HeapSize + 'static,
{
    #[must_use = "all chain branches must be wired to a sink"]
    pub fn into_multi(self) -> MultiChain4<'b, A, B, C, D> {
        MultiChain4 {
            b0: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(0),
                _phantom: PhantomData,
            },
            b1: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(1),
                _phantom: PhantomData,
            },
            b2: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(2),
                _phantom: PhantomData,
            },
            b3: Chain {
                builder: self.builder,
                producer: self.producer,
                branch: BranchIdx(3),
                _phantom: PhantomData,
            },
            _phantom: PhantomData,
        }
    }
}

#[must_use = "all chain branches must be wired to a sink"]
pub struct MultiChain2<'b, A: Send + HeapSize + 'static, B: Send + HeapSize + 'static> {
    pub b0: Chain<'b, Single<A>>,
    pub b1: Chain<'b, Single<B>>,
    pub(crate) _phantom: PhantomData<&'b PipelineBuilder>,
}

impl<'b, A: Send + HeapSize + 'static, B: Send + HeapSize + 'static> MultiChain2<'b, A, B> {
    /// Construct a `MultiChain2` from two independent source-side
    /// chains that each produce `Single<A>` / `Single<B>`. Used when
    /// two parallel source subchains converge at a `Step2` consumer
    /// (e.g. zipper's mapped + unmapped BAM source subchains, AAM's
    /// aligner-output + original-record-buffer subchains).
    ///
    /// Mirrors [`Chain::into_multi`]'s output-side counterpart: that
    /// method takes one producer with two output branches and splits
    /// it into a `MultiChain2`; this method takes two distinct
    /// producers (each with one output branch) and packages them.
    ///
    /// # Panics
    ///
    /// Panics if `a` and `b` are anchored at different
    /// `PipelineBuilder` instances (i.e. the framework would have to
    /// wire across pipelines, which is meaningless).
    #[must_use = "pipeline branches must be wired to a sink"]
    pub fn from_chains(a: Chain<'b, Single<A>>, b: Chain<'b, Single<B>>) -> Self {
        assert!(
            std::ptr::eq(a.builder, b.builder),
            "MultiChain2::from_chains: both chains must be anchored at the same builder",
        );
        Self { b0: a, b1: b, _phantom: PhantomData }
    }

    /// Join two parallel sub-chains into a single [`Step2`] consumer.
    ///
    /// Wires `b0` into the consumer's input slot 0
    /// ([`StepCtx2`](crate::step::StepCtx2)'s `a`) and `b1` into input slot 1
    /// ([`StepCtx2`](crate::step::StepCtx2)'s `b`), registering the consumer with input arity
    /// 2 in the chain graph. Each branch's typed producer-side
    /// [`OutputQueueSet`](crate::handles::OutputQueueSet) is later (at chain-run time) drained into
    /// the consumer's
    /// [`crate::handles::TwoInputHandles<A, B>`]
    /// via [`TypedStep2::build_two_input_handles`].
    ///
    /// Returns a single-branch downstream [`Chain`] typed by the
    /// joined step's `S::Outputs`, ready to chain further single-input
    /// steps onto.
    ///
    /// # Type bounds
    ///
    /// `S: Step2<InputA = A, InputB = B>` — the joined step's input
    /// types must match the two upstream branch types exactly.
    ///
    /// # Panics
    ///
    /// `wire_to_slot`'s defensive panic fires if either upstream
    /// branch was already wired (the `Chain` move semantics prevent
    /// this in well-formed code).
    pub fn join<S>(self, step: S) -> Chain<'b, S::Outputs>
    where
        S: Step2<InputA = A, InputB = B>,
    {
        let builder = self.b0.builder;
        let p0 = self.b0.producer;
        let br0 = self.b0.branch;
        let p1 = self.b1.producer;
        let br1 = self.b1.branch;

        let mut inner = builder.inner.borrow_mut();
        let counters = step.counters();
        let consumer =
            inner.graph.register_step_with_input_arity(step.profile().name, S::Outputs::arity(), 2);
        inner.graph.wire_to_slot(p0, br0, consumer, 0);
        inner.graph.wire_to_slot(p1, br1, consumer, 1);
        inner.graph.set_step_counters(consumer, counters);
        inner.steps.push(Box::new(TypedStep2::new(step)));

        Chain { builder, producer: consumer, branch: BranchIdx(0), _phantom: PhantomData }
    }
}

/// Ordered-bytes variant of `MultiChain2`. Each branch is typed as
/// `Chain<OrderedBytesSingle<_>>` so downstream chained steps see the
/// byte-aware ordered representation (matching the queue topology
/// `OrderedBytesTuple2` actually constructed).
#[must_use = "all chain branches must be wired to a sink"]
pub struct MultiChain2Ordered<'b, A, B>
where
    A: Send + super::item::HeapSize + super::item::Ordered + 'static,
    B: Send + super::item::HeapSize + super::item::Ordered + 'static,
{
    pub b0: Chain<'b, super::outputs::OrderedBytesSingle<A>>,
    pub b1: Chain<'b, super::outputs::OrderedBytesSingle<B>>,
    pub(crate) _phantom: PhantomData<&'b PipelineBuilder>,
}

impl<'b, A, B> MultiChain2Ordered<'b, A, B>
where
    A: Send + super::item::HeapSize + super::item::Ordered + 'static,
    B: Send + super::item::HeapSize + super::item::Ordered + 'static,
{
    /// Construct a `MultiChain2Ordered` from two independent
    /// source-side chains that each produce `OrderedBytesSingle<A>` /
    /// `OrderedBytesSingle<B>`. The ordered/byte-bounded counterpart
    /// of [`MultiChain2::from_chains`] — used when two parallel
    /// source subchains coming out of ordered, byte-bounded BAM/FASTQ
    /// step libraries (decompress → boundaries → decode → group) need
    /// to converge at a [`Step2`] consumer.
    ///
    /// Anchored at the same `PipelineBuilder` as both input chains;
    /// panics otherwise.
    ///
    /// # Panics
    ///
    /// Panics if `a` and `b` are anchored at different
    /// `PipelineBuilder` instances.
    #[must_use = "pipeline branches must be wired to a sink"]
    pub fn from_chains(
        a: Chain<'b, super::outputs::OrderedBytesSingle<A>>,
        b: Chain<'b, super::outputs::OrderedBytesSingle<B>>,
    ) -> Self {
        assert!(
            std::ptr::eq(a.builder, b.builder),
            "MultiChain2Ordered::from_chains: both chains must be anchored at the same builder",
        );
        Self { b0: a, b1: b, _phantom: PhantomData }
    }

    /// Join two parallel ordered/byte-bounded sub-chains into a single
    /// [`Step2`] consumer. Ordered counterpart of
    /// [`MultiChain2::join`]: wires `b0` into the consumer's input
    /// slot 0 ([`StepCtx2`](crate::step::StepCtx2)'s `a`) and `b1` into input slot 1
    /// ([`StepCtx2`](crate::step::StepCtx2)'s `b`), registering the consumer with input arity 2.
    ///
    /// Returns a single-branch downstream [`Chain`] typed by the
    /// joined step's `S::Outputs`.
    ///
    /// # Type bounds
    ///
    /// `S: Step2<InputA = A, InputB = B>` — the joined step's input
    /// types must match the two upstream branch element types exactly.
    /// The framework only requires `HeapSize` on `Step2::InputA` /
    /// `Step2::InputB`; the `Ordered` bound carried by
    /// `OrderedBytesSingle` is upstream-side typing and does not flow
    /// into the consumer's input handle (steps see plain
    /// `InputHandle<T>` regardless of upstream queue topology).
    ///
    /// # Panics
    ///
    /// `wire_to_slot`'s defensive panic fires if either upstream
    /// branch was already wired (the `Chain` move semantics prevent
    /// this in well-formed code).
    pub fn join<S>(self, step: S) -> Chain<'b, S::Outputs>
    where
        S: Step2<InputA = A, InputB = B>,
    {
        let builder = self.b0.builder;
        let p0 = self.b0.producer;
        let br0 = self.b0.branch;
        let p1 = self.b1.producer;
        let br1 = self.b1.branch;

        let mut inner = builder.inner.borrow_mut();
        let counters = step.counters();
        let consumer =
            inner.graph.register_step_with_input_arity(step.profile().name, S::Outputs::arity(), 2);
        inner.graph.wire_to_slot(p0, br0, consumer, 0);
        inner.graph.wire_to_slot(p1, br1, consumer, 1);
        inner.graph.set_step_counters(consumer, counters);
        inner.steps.push(Box::new(TypedStep2::new(step)));

        Chain { builder, producer: consumer, branch: BranchIdx(0), _phantom: PhantomData }
    }
}

#[must_use = "all chain branches must be wired to a sink"]
pub struct MultiChain3<'b, A, B, C>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
{
    pub b0: Chain<'b, Single<A>>,
    pub b1: Chain<'b, Single<B>>,
    pub b2: Chain<'b, Single<C>>,
    pub(crate) _phantom: PhantomData<&'b PipelineBuilder>,
}

/// Per-branch sub-chains of an ordered + byte-bounded 3-way fan-out. The
/// 3-way counterpart of [`MultiChain2Ordered`]; each branch is exposed as
/// `Chain<OrderedBytesSingle<X>>` so downstream chained steps see the
/// byte-aware ordered shape.
#[must_use = "all chain branches must be wired to a sink"]
pub struct MultiChain3Ordered<'b, A, B, C>
where
    A: Send + super::item::HeapSize + super::item::Ordered + 'static,
    B: Send + super::item::HeapSize + super::item::Ordered + 'static,
    C: Send + super::item::HeapSize + super::item::Ordered + 'static,
{
    pub b0: Chain<'b, super::outputs::OrderedBytesSingle<A>>,
    pub b1: Chain<'b, super::outputs::OrderedBytesSingle<B>>,
    pub b2: Chain<'b, super::outputs::OrderedBytesSingle<C>>,
    pub(crate) _phantom: PhantomData<&'b PipelineBuilder>,
}

#[must_use = "all chain branches must be wired to a sink"]
pub struct MultiChain4<'b, A, B, C, D>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
    D: Send + HeapSize + 'static,
{
    pub b0: Chain<'b, Single<A>>,
    pub b1: Chain<'b, Single<B>>,
    pub b2: Chain<'b, Single<C>>,
    pub b3: Chain<'b, Single<D>>,
    pub(crate) _phantom: PhantomData<&'b PipelineBuilder>,
}

/// A built pipeline ready to run.
///
/// `steps` is consumed by `Pipeline::run`; `graph` is read by `run` and
/// `dag()`; `signal` backs both `cancel_handle` and `run`'s outcome
/// plumbing.
pub struct Pipeline {
    pub(crate) steps: Vec<Box<dyn ErasedStep>>,
    pub(crate) graph: ChainGraph,
    pub(crate) signal: Arc<PipelineSignal>,
}

impl Pipeline {
    #[must_use]
    pub fn builder() -> PipelineBuilder {
        PipelineBuilder::new()
    }

    #[must_use]
    pub fn cancel_handle(&self) -> CancelHandle {
        CancelHandle::from_signal(Arc::clone(&self.signal))
    }

    /// Construct a fresh `PipelineStats` collector sized to this pipeline's
    /// chain. Wrap the returned `Arc` and pass it into `PipelineConfig::stats`
    /// (or via `PipelineConfig::with_stats`) before calling `run`. Counters
    /// can be read at any time after the run completes. Times dispatches on
    /// the precise clock; see [`Self::stats_with_timing`] for the coarse one.
    #[must_use]
    pub fn stats(&self) -> Arc<PipelineStats> {
        self.stats_with_timing(TimingResolution::Precise)
    }

    /// [`Self::stats`], timing dispatches and busy sections on the `timing`
    /// clock. The per-edge rates of an instrumented run use the precise wall
    /// time whatever `timing` is.
    #[must_use]
    pub fn stats_with_timing(&self, timing: TimingResolution) -> Arc<PipelineStats> {
        let names: Vec<&'static str> = self.steps.iter().map(|s| s.profile().name).collect();
        Arc::new(PipelineStats::new(names).with_timing(timing))
    }

    /// Every capped step in chain order, as `(step name, its cap)`. Steps
    /// without a [`crate::Step::step_cap`] are skipped. The caps are the live
    /// shared counters, so tests can check which steps share one (compare the
    /// references with [`std::ptr::eq`]) or probe them with
    /// [`crate::PhaseCap::try_acquire`]. Test support only.
    #[cfg(any(test, feature = "test-utils"))]
    #[must_use]
    pub fn phase_caps(&self) -> Vec<(&'static str, &crate::PhaseCap)> {
        self.steps
            .iter()
            .flat_map(|step| {
                let name = step.profile().name;
                step.bound_caps().into_iter().map(move |cap| (name, cap))
            })
            .collect()
    }

    /// Each `Detached` step's name and the driver label it runs under (its shared
    /// group's label, or its own name for a per-step driver), in chain order.
    /// The label is the one `dag_at` renders as `host=driver(<label>)` and the
    /// driver thread is named from. Test support only.
    #[cfg(any(test, feature = "test-utils"))]
    #[must_use]
    pub fn detached_drivers(&self) -> Vec<(&'static str, &'static str)> {
        self.steps
            .iter()
            .filter(|s| s.kind() == super::step::StepKind::Detached)
            .map(|s| {
                (s.name(), super::runtime::detached::driver_label(s.detached_group(), s.name()))
            })
            .collect()
    }

    /// Each `Parallel` step's name and clone count at `n_threads`, from the
    /// placement plan the runtime itself builds (the same
    /// `plan_parallel_hosts`
    /// result every consumer reads), in chain order. For callers that size
    /// work by a step's clone count before the pipeline runs, to check their
    /// prediction against the real plan.
    #[must_use]
    pub fn planned_clone_counts(&self, n_threads: usize) -> Vec<(&'static str, usize)> {
        let detached = super::runtime::detached::driver_index_of(&self.steps);
        let hosts = super::runtime::placement::plan_parallel_hosts(
            &self.steps,
            &self.graph,
            &detached,
            n_threads,
        );
        self.steps
            .iter()
            .zip(&hosts)
            .filter(|(s, _)| s.kind() == super::step::StepKind::Parallel)
            .map(|(s, h)| (s.profile().name, h.clone_count()))
            .collect()
    }

    /// Render the chain shape as a multi-line debug string. Lists each step
    /// in chain order with its profile (kind, sticky, branch count) and
    /// the consumer for each output branch. Used for diagnostics and for
    /// runall-style `--explain` output.
    ///
    /// The output isn't a stable serialization format — it's a developer-
    /// readable summary, intended to be `println!`'d during debugging or
    /// embedded in error messages.
    ///
    /// A step with a `step_cap()` renders `cap=<name>(<max>)` after its
    /// branch count. A `Parallel` step with a non-default `pool_placement()`
    /// renders `placement=<placement>` after that, and `host=driver(<label>)`
    /// when, at this thread count, its single clone runs on its Detached
    /// producer's driver. Each step ends with a `wake:` line naming who its
    /// `Progress` wakes. Wake targets are rendered for the default thread
    /// count; use [`Self::dag_at`] with the run's post-override
    /// `PipelineConfig::threads` for the routing a run will use.
    #[must_use]
    pub fn dag(&self) -> String {
        self.dag_at(PipelineConfig::default().threads)
    }

    /// The wake plan `Pipeline::run` builds for this chain at `n_threads`, over
    /// the edge registries `edges` (`WakeEdges::NONE`: forward targets only),
    /// the Parallel-clone placement it was built with, and each step's
    /// Detached driver.
    fn wake_plan_at(
        &self,
        n_threads: usize,
        edges: super::runtime::wake::WakeEdges<'_>,
    ) -> (
        Arc<super::runtime::wake::WakePlan>,
        Vec<super::runtime::ParallelHosts>,
        Vec<Option<super::runtime::wake::DriverIdx>>,
    ) {
        let owners = super::runtime::assign_exclusive_owners(&self.steps, n_threads)
            .unwrap_or_else(|_| vec![None; self.steps.len()]);
        let (kinds, pinned) = wake_inputs(&self.steps, &owners, n_threads);
        let detached = super::runtime::detached::driver_index_of(&self.steps);
        let hosts = super::runtime::placement::plan_parallel_hosts(
            &self.steps,
            &self.graph,
            &detached,
            n_threads,
        );
        super::runtime::placement::assert_excluded_workers_are_pinned(&hosts, &pinned, n_threads);
        let plan = super::runtime::wake::WakePlan::build_with_hosts(
            &self.graph,
            &kinds,
            &pinned,
            &super::runtime::placement::wake_driver_of(&detached, &hosts),
            &[],
            edges,
            None,
            n_threads,
            &hosts,
        );
        (plan, hosts, detached)
    }

    /// The wake table `Pipeline::run` builds at `n_threads`, one `(step name,
    /// wake line)` per step in `StepIdx` order. Unlike [`Self::dag_at`] it builds
    /// the chain's edges, so `[gated]` and `reverse:` are rendered. Test support:
    /// lets a chain-level test check the gating of a real chain.
    #[cfg(any(test, feature = "test-utils"))]
    #[doc(hidden)]
    #[must_use]
    pub fn wake_lines_at(&self, n_threads: usize) -> Vec<(&'static str, String)> {
        let contexts = super::runtime::build_chain_contexts(
            &self.steps,
            &self.graph,
            InstrumentationLevel::Off,
            false,
        );
        let (plan, _, _) = self.wake_plan_at(n_threads, contexts.wake_edges());
        plan.dag_lines(&self.graph)
            .into_iter()
            .enumerate()
            .map(|(i, line)| (self.graph.step_name(super::topology::StepIdx(i)), line))
            .collect()
    }

    /// Each step's declared profile, in `StepIdx` (chain) order. Test support:
    /// lets a chain-level test check the queues and stickiness a chain
    /// declares, which [`Self::dag`] does not render in full.
    #[cfg(any(test, feature = "test-utils"))]
    #[doc(hidden)]
    #[must_use]
    pub fn step_profiles(&self) -> Vec<super::step::StepProfile> {
        self.steps.iter().map(|s| s.profile()).collect()
    }

    /// Like [`Self::dag`] for an explicit thread count — wake targets depend on
    /// it (`Affinity::Writer` is worker `n−1`; `Pool` resolves to `Worker(0)`
    /// at one thread). `[gated]` is rendered only for byte-bounded edges, and
    /// `reverse:` for tracked edges; both need the edge registries, which exist
    /// once contexts are built, so `dag_at` shows forward targets only
    /// (`wake_lines_at`, test support, renders them).
    #[must_use]
    pub fn dag_at(&self, n_threads: usize) -> String {
        use std::fmt::Write as _;

        let (plan, hosts, detached) =
            self.wake_plan_at(n_threads, super::runtime::wake::WakeEdges::NONE);
        let wake_lines = plan.dag_lines(&self.graph);

        let mut s = String::new();
        let _ = writeln!(
            s,
            "Pipeline DAG ({} step{}):",
            self.steps.len(),
            if self.steps.len() == 1 { "" } else { "s" }
        );
        for (idx, step) in self.steps.iter().enumerate() {
            let profile = step.profile();
            let n_branches = self.graph.branch_count(super::topology::StepIdx(idx));
            // Render the *effective* (post-collapse) ordering so the diagnostic
            // matches the transport actually built. Single-input Serial /
            // Exclusive producers collapse declared `ByOrdinal` / `ByItemOrdinal`
            // to `None` (no reorder stage); `Step2` producers (input_arity == 2)
            // and `Parallel` producers keep their declared ordering verbatim.
            // Using the shared `effective_branch_orderings` helper keeps `dag()`
            // and `build_output_set` from drifting.
            let effective_orderings = if step.input_arity() == 2 {
                profile.branch_ordering.clone()
            } else {
                super::erased::effective_branch_orderings(profile.kind, &profile.branch_ordering)
            };
            let _ = write!(
                s,
                "  [{idx}] {name:<24} {kind:?} sticky={sticky} branches={n_branches}",
                idx = idx,
                name = profile.name,
                kind = profile.kind,
                sticky = profile.sticky,
                n_branches = n_branches,
            );
            if let Some(label) = step.cap_label() {
                let _ = write!(s, " cap={label}");
            }
            if step.kind() == super::step::StepKind::Parallel
                && step.pool_placement() != super::step::PoolPlacement::AllWorkers
            {
                let _ = write!(s, " placement={:?}", step.pool_placement());
                // Name the hosting driver by its label, as its thread is named:
                // the driver's first step (chain order) is its primary.
                if let Some(d) = hosts[idx].driver
                    && let Some(primary) = detached.iter().position(|&x| x == Some(d))
                {
                    let primary = &self.steps[primary];
                    let label = super::runtime::detached::driver_label(
                        primary.detached_group(),
                        primary.name(),
                    );
                    let _ = write!(s, " host=driver({label})");
                }
            }
            if n_branches == 0 {
                let _ = writeln!(s, " (sink)");
            } else {
                let _ = writeln!(s);
                for branch_usize in 0..n_branches {
                    let branch = super::topology::BranchIdx(branch_usize);
                    let consumer = self.graph.consumer(super::topology::StepIdx(idx), branch);
                    let consumer_name = match consumer {
                        Some(c) => self.graph.step_name(c),
                        None => "<unwired>",
                    };
                    let queue_spec = profile
                        .output_queues
                        .get(branch_usize)
                        .copied()
                        .unwrap_or(super::queues::QueueSpec::Unbounded);
                    let ordering = effective_orderings
                        .get(branch_usize)
                        .copied()
                        .unwrap_or(super::reorder::BranchOrdering::None);
                    let _ = writeln!(
                        s,
                        "      .{branch_usize}: {queue_spec:?} {ordering:?} → {consumer_name}",
                    );
                }
            }
            let _ = writeln!(s, "{}", wake_lines[idx]);
        }
        s
    }

    /// Run the pipeline to completion.
    ///
    /// Spawns `config.threads` worker threads, runs each step's `try_run`
    /// until every step has reported `Finished`, joins on completion, and
    /// returns `Ok(())` on clean exit or an `Err(PipelineError)` if any step
    /// returned `Err` or the caller cancelled via the `CancelHandle`.
    ///
    /// # Errors
    ///
    /// Returns `PipelineError::NotEnoughThreads` if the chain has more
    /// `Exclusive` steps than `config.threads`. Returns `PipelineError::Io`
    /// if any step's `try_run` returned `Err`.
    /// Returns `PipelineError::Cancelled` if `cancel_handle().cancel()` was
    /// called during the run.
    ///
    /// # Panics
    ///
    /// Panics if a worker thread panics — the panic is propagated via
    /// `JoinHandle::join`. Worker panics indicate a framework or step bug
    /// (e.g., a contract violation that triggered a `debug_assert!`).
    #[allow(clippy::too_many_lines)]
    pub fn run(self, config: PipelineConfig) -> Result<(), super::signal::PipelineError> {
        use std::thread;

        use super::runtime::{
            StepDrainCounter, WorkerCore, assign_exclusive_owners, assign_sticky_owners,
            build_chain_contexts, build_worker_storage, extract_detached_steps,
            run_detached_driver, run_fused_single_thread, run_worker_loop,
            should_fuse_single_thread,
        };
        use super::topology::StepIdx;

        let Self { mut steps, graph, signal } = self;
        // A whole-cap reservation (`PhaseCap::acquire_whole`) parks off the pool;
        // bind this run's signal to every cap so a cancelled or failed run does
        // not leave it parked.
        for step in &steps {
            for cap in step.bound_caps() {
                cap.bind_signal(&signal);
            }
        }
        let idle_overrides = IdleOverrides::of(&config);
        let n_threads = config.threads;
        #[cfg(test)]
        let after_spawn = config.test_after_spawn.clone();
        #[cfg(test)]
        let run_hooks: crate::runtime::driver::RunTestHooks = config.test_hooks.clone();
        #[cfg(not(test))]
        let run_hooks: crate::runtime::driver::RunTestHooks = ();
        let stats_arc = config.stats;
        let deadlock_timeout_secs = config.deadlock_timeout_secs;
        let scheduler = Arc::clone(&config.scheduler);
        assert!(n_threads > 0, "PipelineConfig::threads must be > 0");
        if let Some(stats) = stats_arc.as_ref() {
            assert_eq!(
                stats.n_steps(),
                steps.len(),
                "PipelineConfig::stats was sized for {} steps but pipeline has {}; \
                 obtain the stats handle from `Pipeline::stats()` after `build()`",
                stats.n_steps(),
                steps.len()
            );
        }
        // Always-on liveness signal for the deadlock monitor. Sized for the
        // worker pool plus a slot per possible driver thread, so every bumper
        // gets its own cache line (see `crate::liveness`). Deliberately NOT
        // gated on `stats`: the monitor must be armable without paying for
        // per-dispatch timing, which is exactly what kept it disarmed before.
        let liveness = Arc::new(LivenessCounter::new(n_threads + steps.len()));

        // 0. Fused single-thread fast path (issue #330). A single-source
        // source→sink chain at one worker is driven inline over direct buffers,
        // skipping the scheduler's round-robin poll / contention / reorder
        // overhead (~2/3 of `try_run` calls at t=1 are otherwise wasted).
        // Fan-out is allowed (e.g. the `--rejects` kept/rejects split); only
        // two-input `Step2` merges (zipper, align) and `--threads ≥ 2` fall
        // through to the scheduled worker pool below. The deadlock monitor and
        // queue rebalancer are not spawned: a single-worker inline drive cannot
        // deadlock, and its edges are driven producer-then-consumer in one pass,
        // so there is no cross-worker imbalance to rebalance. Those edges DO
        // carry each step's profiled byte bound, so `queue_memory_total` is
        // handed to `run_fused_single_thread` and applied to them there — the
        // fused contexts are built inside that call, not here.
        // Instrumentation OR per-tick telemetry forces the scheduled path (see
        // `should_fuse_single_thread`): the fused path has no per-edge metrics /
        // occupancy sampler / worker-state board / verdict, so a fused run would
        // silently emit zero telemetry files. Passing `config.telemetry.is_some()`
        // enforces the telemetry⇒scheduled-path pairing in the engine, not just in
        // the CLI helper that raises instrumentation alongside telemetry.
        if should_fuse_single_thread(
            n_threads,
            config.instrumentation,
            config.telemetry.is_some(),
            &steps,
            &graph,
        ) {
            log::debug!(
                "Using fused single-thread pipeline ({} steps, direct buffers)",
                steps.len()
            );
            let result = run_fused_single_thread(
                steps,
                &graph,
                &signal,
                stats_arc.as_ref(),
                config.queue_memory_total,
                deadlock_timeout_secs,
            );
            // Same end-of-run stats snapshot the scheduled path emits, so
            // `--pipeline-stats` shows the fused chain's per-step counters.
            if let Some(stats) = stats_arc.as_ref() {
                let snapshot = stats.snapshot();
                log::info!("Pipeline end-of-run stats:");
                for line in format!("{snapshot}").lines() {
                    log::info!("{line}");
                }
            }
            return result;
        }

        // 1. Assign Exclusive owners; bail if too many.
        let owners = assign_exclusive_owners(&steps, n_threads)?;

        // 1a. Compute per-worker sticky-driven step (Exclusive sticky union
        // with Serial+sticky+Affinity targeting). Indexed by worker id.
        let sticky_owners = assign_sticky_owners(&steps, &owners, n_threads);

        // 1b. Compute which workers are "pinned" — the sole eligible dispatcher
        // of some step: an Exclusive owner, a sticky owner, or the affinity
        // target of a `Serial` step (including a non-sticky affinity like the
        // `correct` chain's pinned `GroupByQueryname`). A pinned worker must NOT
        // deep-park on the shared event-count: `notify_one` cannot target a
        // specific worker, so a push meant to wake a pinned step's owner could
        // wake a peer that `Skip`s it, leaving the owner asleep. Pinned workers
        // idle with `park_timeout` (`BackoffPolicy::ParkedSleep`) and are woken
        // directly by the wake plan (a `Pool` wake that finds no event-count
        // waiter reaches an armed one through the direct-park fallback).
        // Computed while `steps` is still alive, before `build_worker_storage`
        // consumes it, from the same per-step pins the wake plan routes by
        // (`wake_inputs`), so every worker the plan unparks directly idles where
        // that unpark reaches it.
        let (kinds, pinned_worker) = wake_inputs(&steps, &owners, n_threads);
        let pinned_workers = timer_idle_workers(&pinned_worker, &sticky_owners, n_threads);

        // 2. Build per-step contexts (input + output handles). Domain counters
        // are allocated only when telemetry is on (`counters_enabled`), so the
        // telemetry-off path keeps its byte-identical zero-allocation route —
        // every `StepCounters` is `disabled()` and `ctx.counters.add(..)` is a
        // no-op load+branch.
        let contexts = Arc::new(build_chain_contexts(
            &steps,
            &graph,
            config.instrumentation,
            config.telemetry.is_some(),
        ));
        scheduler.bind(&contexts.bounded_queues);

        // 2-pre-monitor invariant: if the deadlock monitor will be armed, every
        // output transport must be ByteBounded so `in_flight` can see a
        // wedge on it. A CountBounded/Unbounded edge is invisible to the probe
        // and would silently disable fail-fast on that edge. Checked here in
        // every build (not debug-only — it returns a real `PipelineError`) while
        // `steps` is still alive, before it is consumed by
        // `build_worker_storage` below. Test chains use CountBounded/Unbounded
        // but do not arm the monitor, so this only fires for a fail-fast run.
        //
        // Keyed on the timeout ALONE, deliberately: liveness now comes from
        // `LivenessCounter`, so the monitor arms on a non-zero timeout whether
        // or not a stats handle is attached. Gating this on `stats.is_some()`
        // too — as it was when liveness was read out of `PipelineStats` — would
        // let an armed, stats-less run start on a blind edge, where
        // `in_flight` reports nothing held, `classify_stall` reads that as
        // `Starving`, and the stall clock resets on every poll, so the wedge
        // never reaches the fatal timeout. The arming condition here must track
        // the one at the monitor spawn below.
        if deadlock_timeout_secs > 0 {
            ensure_monitor_visible_transports(&steps, &graph)?;
        }

        // 2a. If a total queue-memory budget was supplied, cap the budgeted
        // byte-bounded queues (not the `FixedByteBounded` ones, which keep
        // their size) to it now, before workers start: a queue keeps its
        // step's declared limit unless its even share of the total is
        // smaller (floored at 1 MiB). See `apply_initial_queue_budget`.
        if let Some(total) = config.queue_memory_total {
            apply_initial_queue_budget(&contexts.bounded_queues, total);
        }
        #[cfg(any(test, feature = "test-utils"))]
        if let Some(bytes) = config.test_reorder_overflow_bytes {
            for g in &contexts.ordered_gates {
                g.gate.set_byte_ceiling(bytes);
            }
        }

        // 3. Extract `Detached` steps' real instances for their dedicated
        // threads, leaving same-position placeholders so `build_worker_storage`
        // (which Skips Detached on every worker) and the `step_idx`-aligned
        // `ChainContexts` stay correct. The contexts were already built from
        // `&steps` above, so each extracted step's input/output handles live in
        // `contexts[step_idx]`. Empty for every non-sort chain (nothing declares
        // Detached). Each step's phase cap is read first, while every step is
        // still in place (an extracted step's placeholder reports none): the
        // wake plan routes cap-parked wakes by the consumer's cap, and every
        // cap is bound below — including a hosted Parallel step's, whose real
        // instance moves into its driver's group. Then plan where every
        // Parallel step's clones run, and move hosted Parallel clones into their
        // driver's group. Placement reads the driver map from `driver_index_of`
        // — the numbering `extract_detached_steps` groups by, and the one
        // `dag_at` uses — and the drain counters read placement, so they follow
        // it. All of this precedes `build_worker_storage`, which consumes
        // `steps`.
        let step_caps: Vec<Option<crate::StepCap>> =
            steps.iter().map(|s| s.step_cap().and_then(crate::StepCapRef::to_step_cap)).collect();
        // Every cap any step may admit through, a phased step's inactive arm
        // included: each is bound to this run's waker below. The wake plan
        // keeps a phased step's selector, so its cap-parked skip and pool
        // fallback read the arm active when they ask — the arm a poll would
        // admit through — and indexes both arms, so a refusal on either is
        // tracked for wake forwarding.
        let bound_caps: Vec<Arc<crate::PhaseCap>> =
            steps.iter().flat_map(|s| s.bound_caps()).filter_map(crate::PhaseCap::arc).collect();
        let detached_driver_of = super::runtime::detached::driver_index_of(&steps);
        let mut detached_steps = extract_detached_steps(&mut steps);
        let hosts = crate::runtime::placement::plan_parallel_hosts(
            &steps,
            &graph,
            &detached_driver_of,
            n_threads,
        );
        crate::runtime::detached::extract_hosted_parallel_steps(
            &mut steps,
            &hosts,
            &mut detached_steps,
        );
        crate::runtime::placement::assert_excluded_workers_are_pinned(
            &hosts,
            &pinned_worker,
            n_threads,
        );
        let n_detached = detached_steps.len();

        // 3a. Per-step drain counter — `hosts[i].clone_count()` for Parallel, 1
        // otherwise. Reads the cached `kind()` (a placeholder's `profile()`
        // panics by design). INVARIANT (driver.rs): init == clone count.
        let drain_counters: Vec<Arc<StepDrainCounter>> =
            crate::runtime::placement::drain_counter_inits(&steps, &hosts)
                .into_iter()
                .map(StepDrainCounter::new)
                .collect();

        let signal_arc = Arc::clone(&signal);

        // Pool event-count parker. Only for the multi-worker path: with one
        // worker there is no peer to notify and nothing to park behind. Bound to
        // the signal *before* any worker spawns so a terminal transition
        // (cancel/error) can wake every parked worker. The signal holds only a
        // `Weak`, so this `Arc` (kept alive here for the whole run scope) is
        // what keeps the parker live while workers could be parked.
        let parker: Option<Arc<crate::runtime::event_count::PoolEventCount>> = if n_threads > 1 {
            let ec = Arc::new(crate::runtime::event_count::PoolEventCount::new(n_threads));
            signal_arc.bind_event_count(&ec);
            Some(ec)
        } else {
            None
        };

        // Wake plan: per-branch wake targets, built while `steps` is alive
        // (kinds and affinities come from the live steps; a Detached placeholder
        // still reports `Detached`). Every scheduled chain gets one, with or
        // without a Detached step. Bound to the signal so cancel unparks every
        // registered thread.
        // A hosted Parallel clone routes as its driver (`wake_driver_of`), and a
        // `Pool` wake's direct-park and cap-parked fallbacks are limited to the
        // consumer's host workers (`build_with_hosts`).
        let wake = {
            use crate::runtime::wake::WakePlan;
            WakePlan::build_with_hosts(
                &graph,
                &kinds,
                &pinned_worker,
                &crate::runtime::placement::wake_driver_of(&detached_driver_of, &hosts),
                &step_caps,
                contexts.wake_edges(),
                parker.clone(),
                n_threads,
                &hosts,
            )
        };
        signal_arc.bind_wake_plan(&wake);
        // Cap-release wakes: a pool worker a phase cap refuses records its wake
        // slot, and the release that frees a permit unparks it through the
        // plan (`PhaseCap::release`).
        let cap_waker: crate::admission::CapWaker = {
            let plan = Arc::downgrade(&wake);
            Arc::new(move |slot: Option<usize>| {
                if let Some(plan) = plan.upgrade() {
                    match slot {
                        Some(slot) => {
                            let _ = plan.deliver_slot(slot);
                        }
                        None => plan.deliver_anonymous(),
                    }
                }
            })
        };
        // Every cap any step reports, from the list taken before the Detached
        // steps were extracted (their placeholders report no cap), so a cap
        // only a Detached step reports is bound too. A cap several steps share
        // is bound once per step; binding is idempotent.
        for cap in &bound_caps {
            cap.bind_waker(Arc::clone(&cap_waker));
        }
        install_edge_tracking(&wake, &contexts, &kinds, stats_arc.as_ref(), n_threads + n_detached);
        bind_admission_gates(&wake, &contexts, n_threads, n_threads + n_detached);
        // A forward wake to `Worker(w)` is a `Thread::unpark`, which ends a
        // timer park but not an event-count wait: every such worker must idle on
        // its timer (the lone worker of a one-worker run has no event-count).
        debug_assert!(
            wake.direct_worker_targets().all(|w| n_threads == 1 || pinned_workers[w]),
            "a worker the wake plan unparks directly idles on the event-count"
        );
        // A reverse edge on an untracked queue would take nothing forever and
        // strand its holder on its timer. Checked right after the install, so a
        // registry or install bug fails every run at once.
        debug_assert!(wake.reverse_edges_are_tracked(), "a reverse edge's queue is untracked");
        // A gated branch on a queue with no holder set never advances its push
        // counter, so the gate would hold every forward wake off and strand the
        // consumer on its timer. Same check, for the gates.
        debug_assert!(wake.gated_edges_are_tracked(), "a gated branch's queue is untracked");
        if n_threads == 1 {
            // The one-worker path runs worker 0 on this thread; register it now
            // so a driver that pushes before the loop starts can already unpark it.
            wake.register_worker(0, crate::runtime::wake_slot::current_thread());
        }

        // 3b. Per-OS-thread state board for tick telemetry. Sized to cover every
        // pipeline thread: pool workers take slots `0..n_threads`, detached
        // drivers take `n_threads..`. Built ONLY when telemetry is on, so the
        // telemetry-off path keeps its byte-identical zero-cost route (no board,
        // `None` threaded into every worker/driver/sampler).
        let worker_board: Option<Arc<crate::runtime::worker_state::WorkerStateBoard>> =
            config.telemetry.as_ref().map(|_| {
                Arc::new(crate::runtime::worker_state::WorkerStateBoard::new(
                    n_threads + n_detached,
                ))
            });

        // 4. Build per-worker step storage (consumes `steps`).
        let mut worker_entries = build_worker_storage(steps, &owners, n_threads, &hosts);

        // 4a. Optional deadlock-detection monitor. Spawns a watcher
        // thread that periodically samples the stats snapshot; if no
        // step's `progress + finished` counter has advanced for
        // `deadlock_timeout_secs` seconds, it logs the snapshot at
        // `warn` level so the user has a starting point. Polls every
        // `max(1, deadlock_timeout_secs / 4)` seconds.
        let (monitor_stop, monitor_handle) = match deadlock_timeout_secs {
            n if n > 0 => {
                let stop = Arc::new(StopSignal::default());
                let stop_clone = Arc::clone(&stop);
                let liveness_monitor = Arc::clone(&liveness);
                let stats_for_monitor = stats_arc.as_ref().map(Arc::clone);
                let contexts_clone = Arc::clone(&contexts);
                let signal_clone = Arc::clone(&signal);
                let warn_timeout = std::time::Duration::from_secs(deadlock_timeout_secs);
                let fatal_timeout = std::time::Duration::from_secs(
                    deadlock_timeout_secs.saturating_mul(DEADLOCK_FATAL_MULTIPLE),
                );
                let poll_interval =
                    std::time::Duration::from_secs(deadlock_timeout_secs.max(4) / 4);
                let handle = thread::Builder::new()
                    .name("fgumi-deadlock-monitor".to_string())
                    .spawn(move || {
                        run_deadlock_monitor(
                            &stop_clone,
                            &liveness_monitor,
                            stats_for_monitor.as_ref(),
                            &contexts_clone,
                            &signal_clone,
                            warn_timeout,
                            fatal_timeout,
                            poll_interval,
                        );
                    })
                    .expect("failed to spawn deadlock monitor thread");
                (Some(stop), Some(handle))
            }
            _ => (None, None),
        };

        // 4b. Optional queue-memory rebalancer. Spawns a watcher
        // thread that periodically samples each registered queue's
        // `current_bytes / limit_bytes` ratio and shifts budget
        // toward consistently-full queues at the expense of
        // consistently-empty ones. The sum of the limits is preserved.
        let (rebalancer_stop, rebalancer_handle) =
            if config.queue_memory_total.is_some() && !contexts.bounded_queues.is_empty() {
                let stop = Arc::new(StopSignal::default());
                let stop_clone = Arc::clone(&stop);
                // Capture handles into a contiguous Vec — the monitor
                // doesn't need step indices/names beyond debug logging.
                let queues = rebalanced_queues(&contexts.bounded_queues);
                let wake_weak = Arc::downgrade(&wake);
                let handle = thread::Builder::new()
                    .name("fgumi-queue-rebalancer".to_string())
                    .spawn(move || {
                        run_queue_rebalancer(
                            &stop_clone,
                            &queues.handles,
                            &queues.names,
                            &queues.gates,
                            &wake_weak,
                        );
                    })
                    .expect("failed to spawn queue rebalancer thread");
                (Some(stop), Some(handle))
            } else {
                (None, None)
            };

        // 4c. Optional occupancy sampler (`--pipeline-trace`). Polls each
        // byte-bounded edge's depth into its `EdgeMetrics` histogram on a fixed
        // cadence. Runs whenever instrumentation samples AND there are edges to
        // sample (`contexts.edges` is empty at level `Off` and on the fused
        // single-thread fast path, so this stays inert there). Read-only over
        // the live queues — never perturbs the worker hot path.
        // Spawn the sampler when instrumentation samples (and there are edges to
        // sample) OR when tick telemetry is requested. Telemetry guarantees the
        // sampler even at a level that would otherwise skip it (Task 9 bumps
        // `Off`→`Summary` when telemetry is on, so edges are non-empty then).
        let (sampler_stop, sampler_handle) = if (config.instrumentation.samples()
            && !contexts.edges.is_empty())
            || config.telemetry.is_some()
        {
            let stop = Arc::new(std::sync::atomic::AtomicBool::new(false));
            let stop_clone = Arc::clone(&stop);
            let contexts_clone = Arc::clone(&contexts);
            // Timeline TSV path only when the level requests it.
            let trace_path = if config.instrumentation.timeline() {
                Some(
                    config
                        .trace_path
                        .clone()
                        .unwrap_or_else(|| std::path::PathBuf::from("pipeline-trace.tsv")),
                )
            } else {
                None
            };
            // Telemetry drives the sampler's cadence when enabled; otherwise the
            // occupancy histogram uses its default interval.
            let interval = config
                .telemetry
                .as_ref()
                .map_or(crate::runtime::sampler::DEFAULT_SAMPLE_INTERVAL, |t| t.interval);

            // Build the OWNED telemetry inputs the closure moves in. `TelemetryArgs`
            // holds borrows (board, step names, probe) and the detached `spawn`
            // below requires a `'static` closure, so the args cannot be built here —
            // only these owned values are captured, and the args are constructed
            // INSIDE the closure from borrows of them (see the closure body).
            let telemetry_inputs: Option<SamplerTelemetryInputs> =
                match (config.telemetry.as_ref(), worker_board.as_ref()) {
                    (Some(tele), Some(board)) => {
                        let step_names: Vec<&'static str> =
                            (0..graph.n_steps()).map(|i| graph.step_name(StepIdx(i))).collect();
                        // Sample EVERY stamped board slot: pool workers occupy
                        // `0..n_threads` and detached drivers `n_threads..`, so the
                        // sampled range and row count must cover `n_threads +
                        // n_detached` — the exact size the board was allocated with
                        // above — or detached-driver rows (e.g. sort's serial
                        // boundary/key-scan driver) would be stamped and never read.
                        let n_slots = n_threads + n_detached;
                        // Per-step declared counters, for the static counter-name
                        // file. `graph` outlives this call (borrowed here, before
                        // the sampler spawn).
                        let step_counter_specs: Vec<&'static [crate::step::CounterSpec]> =
                            (0..graph.n_steps()).map(|i| graph.step_counters(StepIdx(i))).collect();
                        crate::runtime::telemetry::TelemetryWriters::open(
                            &tele.stem,
                            &step_names,
                            &step_counter_specs,
                        )
                        .map(|writers| {
                            let (source_edge_idxs, sink_edge_idxs) =
                                source_and_sink_edge_idxs(&contexts.edges);
                            SamplerTelemetryInputs {
                                board: Arc::clone(board),
                                n_workers: n_slots,
                                n_pool: n_threads,
                                step_names,
                                rss_probe: config.rss_probe.clone(),
                                queue_bytes_budget: config.queue_memory_total,
                                writers,
                                source_edge_idxs,
                                sink_edge_idxs,
                                worker_slots: (0..n_slots).collect(),
                            }
                        })
                    }
                    _ => None,
                };

            let handle = thread::Builder::new()
                .name("fgumi-occupancy-sampler".to_string())
                .spawn(move || {
                    // Construct `TelemetryArgs` HERE, from borrows of the owned
                    // values held as closure-body locals (board/step_names/probe),
                    // so nothing is borrowed across the `spawn` boundary — the
                    // closure itself stays `'static`. `writers` and the index/slot
                    // vectors move into the args by value.
                    match telemetry_inputs {
                        Some(inputs) => {
                            let SamplerTelemetryInputs {
                                board,
                                n_workers,
                                n_pool,
                                step_names,
                                rss_probe,
                                queue_bytes_budget,
                                writers,
                                source_edge_idxs,
                                sink_edge_idxs,
                                worker_slots,
                            } = inputs;
                            let args = crate::runtime::sampler::TelemetryArgs {
                                board: &board,
                                n_workers,
                                n_pool,
                                step_names: &step_names,
                                rss_probe: rss_probe.as_deref(),
                                queue_bytes_budget,
                                writers,
                                source_edge_idxs,
                                sink_edge_idxs,
                                worker_slots,
                                // The per-step counters live in the `ChainContexts`
                                // Arc moved into this closure; borrow them for the
                                // sampler's lifetime (local to the closure body).
                                step_counters: &contexts_clone.step_counters,
                            };
                            crate::runtime::sampler::run_occupancy_sampler(
                                &stop_clone,
                                &contexts_clone.edges,
                                interval,
                                trace_path,
                                Some(args),
                            );
                        }
                        None => {
                            crate::runtime::sampler::run_occupancy_sampler(
                                &stop_clone,
                                &contexts_clone.edges,
                                interval,
                                trace_path,
                                None,
                            );
                        }
                    }
                })
                .expect("failed to spawn occupancy sampler thread");
            (Some(stop), Some(handle))
        } else {
            (None, None)
        };

        // 4d. Spawn one dedicated OS thread per `Detached` driver GROUP, in chain
        // order, BEFORE the workers — same lifecycle slot as the monitor /
        // rebalancer / sampler. Each thread drives its group with the SAME
        // `run_worker_loop` the pool uses (via `run_detached_driver`), off the
        // work-stealing pool, so a Detached step never consumes a pool worker
        // slot (the "N + 2" threading). A group with one step is the legacy
        // one-thread-per-detached-step case (`DetachedGroup::PerStep`); a
        // `Shared` group co-locates several steps on one driver thread. Joined
        // after the workers (step 6d). Empty for every non-sort chain, so this
        // is a no-op there.
        let detached_handles: Vec<thread::JoinHandle<()>> = detached_steps
            .into_iter()
            .enumerate()
            .map(|(driver_idx, group)| {
                let contexts_clone = Arc::clone(&contexts);
                let signal_clone = Arc::clone(&signal_arc);
                let drain_counters_clone: Vec<Arc<StepDrainCounter>> =
                    drain_counters.iter().map(Arc::clone).collect();
                let stats_clone = stats_arc.as_ref().map(Arc::clone);
                let liveness_clone = Arc::clone(&liveness);
                // Detached drivers take board slots after the pool workers.
                let board_clone = worker_board.clone();
                let wake_clone = Arc::clone(&wake);
                let driver_override = idle_overrides.driver(driver_idx);
                #[allow(clippy::let_unit_value, clippy::clone_on_copy)]
                // `()` outside this crate's tests
                let driver_hooks = run_hooks.clone();
                let state_slot = n_threads + driver_idx;
                let thread_name = crate::runtime::detached::driver_thread_name(
                    group.label(),
                    group.primary_name(),
                );
                thread::Builder::new()
                    .name(thread_name)
                    .spawn(move || {
                        // Register before the first pass: the registration's
                        // fence pairs with a producer's, so a push either sees
                        // this handle or is seen by the first pass. Registering
                        // from the spawner after `spawn` would leave a window in
                        // which this thread parks unregistered.
                        wake_clone.register_driver(
                            crate::runtime::wake::DriverIdx(driver_idx),
                            crate::runtime::wake_slot::current_thread(),
                        );
                        let _slot = crate::runtime::wake_slot::SlotGuard::enter(state_slot);
                        // Catch a driver-thread panic so we can signal
                        // cancellation before unwinding — a wedged pool worker
                        // parked on this group's (now-dead) edge only exits on
                        // `is_done()`. Re-raise after signalling so the join in
                        // step 6d still collects the payload.
                        if let Err(panic) =
                            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                                run_detached_driver(
                                    group,
                                    &contexts_clone,
                                    &drain_counters_clone,
                                    &signal_clone,
                                    stats_clone.as_ref(),
                                    &liveness_clone,
                                    board_clone.as_deref(),
                                    state_slot,
                                    &wake_clone,
                                    driver_override,
                                    driver_hooks,
                                    crate::runtime::wake::DriverIdx(driver_idx),
                                );
                            }))
                        {
                            signal_clone.cancel();
                            std::panic::resume_unwind(panic);
                        }
                    })
                    .expect("failed to spawn detached driver thread")
            })
            .collect();

        // Holds the first worker panic payload; re-raised after helper threads
        // are cleaned up so monitor/rebalancer shutdown always executes.
        let mut worker_panic: Option<Box<dyn std::any::Any + Send>> = None;

        if n_threads == 1 {
            // Single-threaded fast path: run the worker loop directly on
            // the caller's thread instead of spawning + joining a fresh
            // OS thread. The framework machinery (`build_worker_storage`,
            // drain counters, stats) is identical to the multi-threaded
            // path — only the spawn/join is skipped.
            //
            // Savings: thread-spawn-and-join (a few ms one-time on Apple
            // Silicon / Linux), and the caller's thread name / TLS is
            // preserved (matters for log correlation in some tools).
            //
            // Per-call cost gap vs the legacy single-threaded path is
            // dominated by the framework's per-record book-keeping
            // (queue byte tracking, ordinal allocation, drain checks),
            // not the spawn — see commit message benchmarks.
            let entries = worker_entries
                .pop()
                .expect("build_worker_storage with n_threads=1 returns one entry vec");
            debug_assert!(worker_entries.is_empty());
            let sticky_owner = sticky_owners[0];
            // The lone worker owns every pinned step; with no event-count it
            // idles on its timer, where a driver's directed wake unparks it.
            let worker = WorkerCore::new(
                0,
                sticky_owner,
                crate::runtime::worker_core::BackoffPolicy::ParkedSleep,
            )
            .with_backoff_override(idle_overrides.worker(0));
            #[cfg(test)]
            let worker = worker.with_test_hooks(run_hooks.clone());
            let mut worker = worker;
            let mut entries_local = entries;
            // Defer a panic on the single-threaded fast path the same way the
            // multi-worker join loop does: capture the payload, signal
            // cancellation, and let the common monitor/rebalancer shutdown run
            // before re-raising at step 7. Without this, a worker-loop panic
            // unwinds straight through the caller and leaks the helper threads.
            // `AssertUnwindSafe` is sound: after a panic we never touch `worker`
            // or `entries_local` again — the run is shutting down.
            if let Err(panic) = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                // Scoped to the loop: the caller's thread leaves slot 0 when it returns.
                let _slot = crate::runtime::wake_slot::SlotGuard::enter(0);
                run_worker_loop(
                    &mut worker,
                    &mut entries_local,
                    &contexts,
                    &drain_counters,
                    &signal_arc,
                    stats_arc.as_ref(),
                    &liveness,
                    scheduler.as_ref(),
                    // Pool worker 0 takes board slot 0 (telemetry on); `None` on
                    // the zero-cost path.
                    worker_board.as_deref(),
                    0,
                    &wake,
                );
            })) {
                signal_arc.cancel();
                worker_panic = Some(panic);
            }
        } else {
            // 5. Spawn worker threads.
            let mut handles = Vec::with_capacity(n_threads);
            for (worker_id, entries) in worker_entries.into_iter().enumerate() {
                let sticky_owner = sticky_owners[worker_id];

                let contexts_clone = Arc::clone(&contexts);
                let signal_clone = Arc::clone(&signal_arc);
                let drain_counters_clone: Vec<Arc<StepDrainCounter>> =
                    drain_counters.iter().map(Arc::clone).collect();
                let stats_clone = stats_arc.as_ref().map(Arc::clone);
                let liveness_clone = Arc::clone(&liveness);
                let scheduler_clone = Arc::clone(&scheduler);
                // Pool worker `worker_id` takes board slot `worker_id` (telemetry
                // on); `None` on the zero-cost path.
                let board_clone = worker_board.clone();
                let wake_clone = Arc::clone(&wake);
                let pinned = pinned_workers[worker_id];
                let override_us = idle_overrides.worker(worker_id);
                #[allow(clippy::let_unit_value, clippy::clone_on_copy)]
                // `()` outside this crate's tests
                let worker_hooks = run_hooks.clone();

                let handle = thread::Builder::new()
                    .name(format!("fgumi-worker-{worker_id}"))
                    .spawn(move || {
                        // Every worker, pinned or not, registers itself before
                        // its first pass: a worker that holds an item, or a
                        // pinned consumer, is woken by `unpark`.
                        // Self-registration closes the window a spawner-side
                        // registration would leave (see the driver spawn above).
                        wake_clone.register_worker(
                            worker_id,
                            crate::runtime::wake_slot::current_thread(),
                        );
                        let _slot = crate::runtime::wake_slot::SlotGuard::enter(worker_id);
                        // Pinned workers idle on their timer and are
                        // unparked directly; the rest wait on the event-count.
                        let policy = if pinned {
                            crate::runtime::worker_core::BackoffPolicy::ParkedSleep
                        } else {
                            crate::runtime::worker_core::BackoffPolicy::EventCount
                        };
                        let worker = WorkerCore::new(worker_id, sticky_owner, policy)
                            .with_backoff_override(override_us);
                        #[cfg(test)]
                        let worker = worker.with_test_hooks(worker_hooks);
                        #[cfg(not(test))]
                        let () = worker_hooks;
                        let mut worker = worker;
                        let mut entries_local = entries;
                        // Catch a worker-loop panic so we can signal cancellation
                        // *before* unwinding. A peer parked in its retry loop on a
                        // full/empty queue only exits when it observes
                        // `signal.is_done()`; without an early `cancel()` here, the
                        // join loop below could block forever on an earlier,
                        // now-wedged worker and never reach this thread's panic.
                        // We re-raise after signalling so the join still collects
                        // the payload (preserving the deferred re-raise at step 7).
                        // `AssertUnwindSafe` is sound: on panic the run is tearing
                        // down and neither local is used again.
                        if let Err(panic) =
                            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                                run_worker_loop(
                                    &mut worker,
                                    &mut entries_local,
                                    &contexts_clone,
                                    &drain_counters_clone,
                                    &signal_clone,
                                    stats_clone.as_ref(),
                                    &liveness_clone,
                                    scheduler_clone.as_ref(),
                                    board_clone.as_deref(),
                                    worker_id,
                                    &wake_clone,
                                );
                            }))
                        {
                            signal_clone.cancel();
                            std::panic::resume_unwind(panic);
                        }
                    })
                    .expect("failed to spawn worker thread");
                handles.push(handle);
            }
            #[cfg(test)]
            if let Some(hook) = &after_spawn {
                hook(&wake, n_threads);
            }

            // 6. Join workers. Capture the first worker panic payload so cleanup
            // can proceed; re-raise after monitor/rebalancer threads are stopped.
            for h in handles {
                if let Err(panic) = h.join()
                    && worker_panic.is_none()
                {
                    worker_panic = Some(panic);
                }
            }
        }

        // 6d. Join the Detached step threads (after the workers). The sort
        // writer (Detached, consuming the pool's Compress output) and merge
        // (Detached, producing to the pool's Serialize input) finish their final
        // flush only after their pool peers have drained, so joining them here —
        // after the worker join, before the monitor stop — captures the full
        // chain completion (and any Detached-thread panic) in the same deferred
        // re-raise path the workers use. A no-op when no step is Detached.
        for h in detached_handles {
            if let Err(panic) = h.join()
                && worker_panic.is_none()
            {
                worker_panic = Some(panic);
            }
        }

        // 6a. Stop and join the deadlock monitor (if spawned). We
        // signal stop *after* workers join so the monitor sees the
        // final stats state and doesn't fire spurious warnings during
        // normal pipeline shutdown (where steps stop progressing
        // because they're done, not stuck).
        if let Some(stop) = monitor_stop {
            stop.stop();
        }
        if let Some(handle) = monitor_handle {
            let _ = handle.join();
        }

        // 6b. Stop and join the queue rebalancer (if spawned).
        if let Some(stop) = rebalancer_stop {
            stop.stop();
        }
        if let Some(handle) = rebalancer_handle {
            let _ = handle.join();
        }

        if let Some(stop) = sampler_stop {
            stop.store(true, std::sync::atomic::Ordering::Relaxed);
        }
        if let Some(handle) = sampler_handle {
            let _ = handle.join();
        }

        // 6c. End-of-run stats snapshot — emitted at info-level so
        // bench profiling can see which step accumulated the most
        // wall-clock time inside `try_run`. Only logged when stats
        // were enabled (`with_stats(...)` on the config); cheap
        // either way.
        if let Some(stats) = stats_arc.as_ref() {
            record_admission_counts(&contexts, stats);
            // When instrumentation is on, fold the per-edge table + bottleneck
            // verdict into the snapshot (the edges live in `contexts`, only
            // reachable here inside `run`); otherwise the edge-less snapshot.
            let snapshot = if config.instrumentation.is_on() {
                stats.snapshot_with_edges(&contexts.edges, stats.precise_elapsed_ns())
            } else {
                stats.snapshot()
            };
            log::info!("Pipeline end-of-run stats:");
            for line in format!("{snapshot}").lines() {
                log::info!("{line}");
            }
        }

        // 7. Re-raise worker panics after helper threads are cleaned up so
        // monitor/rebalancer shutdown code always executes.
        if let Some(panic) = worker_panic {
            std::panic::resume_unwind(panic);
        }

        // 8. Surface error or cancellation. PipelineError isn't Clone
        // (io::Error isn't Clone); `to_result` reconstructs the recorded
        // outcome and, for an external cancel whose payload isn't yet visible
        // to this thread, synthesizes `Cancelled` from the terminal state.
        let _ = graph;
        signal.to_result()
    }
}

/// Owned inputs the occupancy-sampler closure moves in to construct its
/// [`TelemetryArgs`](crate::runtime::sampler::TelemetryArgs) on the sampler
/// thread. `TelemetryArgs` holds BORROWS (`board`, `step_names`, `rss_probe`),
/// and the sampler is launched with a detached `thread::Builder::spawn` that
/// requires a `'static` closure — so the args cannot be built at the call site
/// and moved in. Instead these owned values are moved into the closure and the
/// borrows are taken from closure-body locals (see `Pipeline::run`'s sampler
/// spawn), keeping the borrow local to the closure rather than held across the
/// `spawn` boundary.
struct SamplerTelemetryInputs {
    board: Arc<crate::runtime::worker_state::WorkerStateBoard>,
    n_workers: usize,
    n_pool: usize,
    step_names: Vec<&'static str>,
    rss_probe: Option<Arc<dyn Fn() -> Option<u64> + Send + Sync>>,
    queue_bytes_budget: Option<u64>,
    writers: crate::runtime::telemetry::TelemetryWriters,
    source_edge_idxs: Vec<usize>,
    sink_edge_idxs: Vec<usize>,
    worker_slots: Vec<usize>,
}

/// Compute `(source_edge_idxs, sink_edge_idxs)` over `edges` for the tick
/// telemetry's `reads_in` / `reads_out` summary columns.
///
/// A **source edge**'s producer step never appears as any edge's consumer — it
/// is a chain head, so its `pushed_items` count the reads entering the pipeline.
/// A **sink edge**'s consumer step never appears as any edge's producer — it is
/// a chain tail, so its `popped_items` count the reads leaving the pipeline. A
/// terminal branch with no consumer step (`consumer_step == None`, e.g. a
/// `--rejects` tail) is not a sink here: it feeds no consuming step.
fn source_and_sink_edge_idxs(
    edges: &[crate::runtime::contexts::RegisteredEdge],
) -> (Vec<usize>, Vec<usize>) {
    use std::collections::HashSet;
    let producers: HashSet<StepIdx> = edges.iter().map(|e| e.producer_step).collect();
    let consumers: HashSet<StepIdx> = edges.iter().filter_map(|e| e.consumer_step).collect();
    let source_edge_idxs = edges
        .iter()
        .enumerate()
        .filter(|(_, e)| !consumers.contains(&e.producer_step))
        .map(|(i, _)| i)
        .collect();
    let sink_edge_idxs = edges
        .iter()
        .enumerate()
        .filter(|(_, e)| e.consumer_step.is_some_and(|c| !producers.contains(&c)))
        .map(|(i, _)| i)
        .collect();
    (source_edge_idxs, sink_edge_idxs)
}

/// Default multiple of the warn window (`--deadlock-timeout`) after which a
/// persistent stall *with work still in flight* is treated as a fatal wedge.
/// Diverges from the legacy single-window kill: a single huge dispatch
/// (busy-locus group, large sort merge) can legitimately flatten progress for
/// many seconds, so we only fail after the stall persists well past the warn
/// window. A real deadlock hangs forever, so waiting longer to be sure is free.
/// Recommended stall patience for the deadlock monitor, in seconds, for callers
/// arming it via [`PipelineConfig::with_deadlock_timeout`].
///
/// Matches the fused path's `DEFAULT_STALL_BUDGET` so both runtimes bound a
/// wedge alike, and for the same reason: this catches a PERMANENT wedge, not a
/// slow source, and the costs are asymmetric — err long.
///
/// Not yet the `PipelineConfig::default()` value; see the note there.
pub const DEFAULT_DEADLOCK_TIMEOUT_SECS: u64 = 60;

const DEADLOCK_FATAL_MULTIPLE: u64 = 6;

/// Total bytes currently held across the **byte-bounded** transport queues,
/// their reorder overflow stashes and the side channels. Non-zero means work is
/// stuck on a byte-bounded edge. Zero alone does not mean idle: items whose
/// `heap_size()` is 0 hold no bytes, so the monitor's wedge-versus-starvation
/// signal is [`in_flight`], which also asks whether any item is held.
///
/// LIMITATION: only `ByteBounded` branches register a queue handle (see
/// `build_chain_contexts_inner`), so a `CountBounded`/`Unbounded` transport — and
/// any reorder stash on such a branch — would not contribute here, making the
/// monitor blind to a wedge living entirely on such an edge.
///
/// This is safe because **no production pipeline edge uses
/// `CountBounded`/`Unbounded`**: every production step profile declares
/// `QueueSpec::ByteBounded`, so the probe covers every production transport.
/// (The sort spill→merge path is fully byte-bounded too — its deadlock-free
/// backpressure is the internal `SortMergeSlot` slot table, not a pipeline
/// `CountBounded` edge.) [`ensure_monitor_visible_transports`] enforces this
/// invariant in **every** build (it returns
/// [`crate::signal::PipelineError::MonitorBlindTransport`], not a debug assertion) whenever the
/// monitor is armed, so a future step that declares a monitor-blind transport on
/// a fail-fast pipeline fails at startup rather than silently losing the wedge
/// verdict. Extending the probe to count-based queues for full defense-in-depth
/// is tracked separately.
///
/// Byte accounting is `T::heap_size()`-only (`ByteBoundedQueue` never counts
/// `size_of::<T>()`), so an edge holding items whose `heap_size()` is 0 reports
/// zero here however many are queued: `InflatedBlock`, the sort's arena-ingest
/// token, is one. The monitor therefore does not read zero bytes as idle on its
/// own; [`in_flight`] also asks whether any byte-bounded queue, reorder stash or
/// side channel holds an item (issue #707).
fn in_flight_bytes(contexts: &crate::runtime::contexts::ChainContexts) -> u64 {
    contexts
        .bounded_queues
        .iter()
        .map(|rq| {
            rq.handle.current_bytes()
                + rq.reorder_cap.as_ref().map_or(0, |r| r.current_buffer_bytes())
        })
        .sum::<u64>()
        + contexts.side_channels.iter().map(|c| c.in_flight_bytes()).sum::<u64>()
}

/// What the deadlock monitor found held in the pipeline at one poll.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum InFlight {
    /// Nothing held: no bytes and no items.
    Idle,
    /// This many bytes held (never zero; see [`in_flight_bytes`]).
    Bytes(u64),
    /// No bytes, but a byte-bounded queue, reorder stash or side channel holds
    /// items whose `heap_size()` is 0.
    ZeroHeapItems,
}

impl InFlight {
    /// `bytes` held: [`InFlight::Bytes`], or [`InFlight::Idle`] for zero.
    #[cfg(test)]
    const fn bytes(bytes: u64) -> Self {
        if bytes == 0 { Self::Idle } else { Self::Bytes(bytes) }
    }

    /// Nothing held: no bytes and no items.
    const fn is_empty(self) -> bool {
        matches!(self, Self::Idle)
    }
}

impl std::fmt::Display for InFlight {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Idle => f.write_str("0 bytes"),
            Self::Bytes(bytes) => write!(f, "{bytes} bytes"),
            Self::ZeroHeapItems => f.write_str("items holding no heap bytes"),
        }
    }
}

/// What is held across the byte-bounded queues, their reorder stashes and the
/// side channels: the deadlock monitor's wedge-versus-starvation signal. Asks
/// whether any of them holds an item only when no bytes are held, so while
/// bytes are in flight the poll costs only the byte sum, with no second pass
/// over the queues, stashes and side channels.
fn in_flight(contexts: &crate::runtime::contexts::ChainContexts) -> InFlight {
    let bytes = in_flight_bytes(contexts);
    if bytes > 0 {
        return InFlight::Bytes(bytes);
    }
    let holds_items = contexts.bounded_queues.iter().any(|rq| {
        rq.handle.holds_items() || rq.reorder_cap.as_ref().is_some_and(|r| r.holds_buffered_items())
    }) || contexts.side_channels.iter().any(|c| c.holds_items());
    if holds_items { InFlight::ZeroHeapItems } else { InFlight::Idle }
}

/// Return the first `(step_name, QueueSpec)` whose output transport is invisible
/// to the deadlock monitor's [`in_flight`] probe — i.e. a `CountBounded`
/// or `Unbounded` branch, which registers no byte-probe handle. `None` means
/// every output transport is monitor-visible (`ByteBounded`).
///
/// Used by [`ensure_monitor_visible_transports`] to pin the "no production edge
/// is monitor-blind" invariant the [`in_flight`] probe relies on. Iterates
/// every branch the graph declares for each step (`0..branch_count`) rather than
/// just the explicit `output_queues` entries: a step may declare fewer specs than
/// it has branches, and `dag()`/context-building resolve those missing branches
/// to `QueueSpec::Unbounded`. Using the same `unwrap_or(Unbounded)` fallback here
/// keeps the guard from overlooking an implicit (and therefore monitor-blind)
/// Unbounded branch.
fn first_monitor_blind_transport(
    steps: &[Box<dyn super::erased::ErasedStep>],
    graph: &super::topology::ChainGraph,
) -> Option<(&'static str, super::queues::QueueSpec)> {
    use super::queues::QueueSpec;
    for (step_idx, step) in steps.iter().enumerate() {
        let profile = step.profile();
        for branch in 0..graph.branch_count(super::topology::StepIdx(step_idx)) {
            let spec = profile.output_queues.get(branch).copied().unwrap_or(QueueSpec::Unbounded);
            match spec {
                QueueSpec::ByteBounded { .. } | QueueSpec::FixedByteBounded { .. } => {}
                QueueSpec::CountBounded { .. } | QueueSpec::Unbounded => {
                    return Some((profile.name, spec));
                }
            }
        }
    }
    None
}

/// Invariant check (run only when the deadlock monitor is armed): every
/// production output transport must be `ByteBounded` so the [`in_flight`]
/// probe can see a wedge on it. A `CountBounded`/`Unbounded` edge would be
/// invisible to the monitor, silently disabling fail-fast on that edge — exactly
/// the blind spot this guard exists to catch. The framework still permits
/// `CountBounded`/`Unbounded` for `#[cfg(test)]` chains (which do not arm the
/// monitor), so this only fires for a real fail-fast pipeline.
///
/// Returns a [`crate::signal::PipelineError::MonitorBlindTransport`] (rather than panicking or
/// being a debug-only check) so the guard runs in release builds — where the
/// blind spot actually matters — yet a misconfigured chain fails gracefully at
/// startup, consistent with the other build/run-time validations (e.g.
/// [`crate::signal::PipelineError::NotEnoughThreads`]) rather than crashing the process.
fn ensure_monitor_visible_transports(
    steps: &[Box<dyn super::erased::ErasedStep>],
    graph: &super::topology::ChainGraph,
) -> Result<(), super::signal::PipelineError> {
    if let Some((name, spec)) = first_monitor_blind_transport(steps, graph) {
        return Err(super::signal::PipelineError::MonitorBlindTransport {
            step: name,
            spec: format!("{spec:?}"),
        });
    }
    Ok(())
}

/// Background deadlock monitor body. Polls `stats` every `poll_interval`,
/// tracking the cumulative `progress + finished` counter across all steps.
///
/// On a stall (no advance), it consults [`in_flight`] to tell a real
/// wedge from upstream starvation (mirrors legacy `check_deadlock_and_restore`):
///   - idle with nothing in flight → starvation, reset the clock, keep watching;
///   - a step blocked on I/O outside the pipeline ([`crate::liveness::external_wait`])
///     → an external wait, reset the clock, keep watching;
///   - stuck work past `warn_timeout` → `warn` snapshot, once per warn window;
///   - stuck work past `fatal_timeout` → record [`crate::signal::PipelineError::TimedOut`] and
///     `cancel()`, so workers observe `is_done()` and the run fails fast instead
///     of hanging forever.
///
/// Exits when `stop` is set (workers joined) or the pipeline is already done.
#[allow(clippy::too_many_arguments)] // one monitor's worth of shared state; a struct would only rename it
fn run_deadlock_monitor(
    stop: &Arc<StopSignal>,
    liveness: &Arc<LivenessCounter>,
    stats: Option<&Arc<PipelineStats>>,
    contexts: &Arc<crate::runtime::contexts::ChainContexts>,
    signal: &Arc<PipelineSignal>,
    warn_timeout: std::time::Duration,
    fatal_timeout: std::time::Duration,
    poll_interval: std::time::Duration,
) {
    let mut mon_state = StallMonitorState {
        last_total: liveness.total(),
        stall_start: std::time::Instant::now(),
        last_warn: None,
        external_since: None,
    };
    while !stop.is_stopped() {
        sleep_until_stop(stop, poll_interval);
        if stop.is_stopped() || signal.is_done() {
            break;
        }
        let now = std::time::Instant::now();
        let now_total = liveness.total();
        let progressed = now_total != mon_state.last_total;
        let stall_secs = now.duration_since(mon_state.stall_start).as_secs();
        let stuck = in_flight(contexts);
        let verdict = classify_stall(
            progressed,
            stall_secs,
            warn_timeout.as_secs(),
            fatal_timeout.as_secs(),
            stuck,
            liveness.external_waits() > 0,
        );
        if apply_stall_verdict(
            verdict,
            now,
            now_total,
            stall_secs,
            stuck,
            warn_timeout,
            stats.map(std::convert::AsRef::as_ref),
            &contexts.side_channels,
            signal,
            &mut mon_state,
        ) {
            break;
        }
    }
}

/// The lines of a stall report: the per-step stats snapshot (or a note that
/// none is available), then one line per off-edge side channel naming what it
/// holds, so a stall on work parked outside every queue edge is attributable.
fn stall_snapshot_lines(
    stats: Option<&PipelineStats>,
    side_channels: &[Arc<dyn crate::SideChannel>],
) -> Vec<String> {
    let mut lines: Vec<String> = if let Some(stats) = stats {
        format!("{}", stats.snapshot()).lines().map(str::to_owned).collect()
    } else {
        vec![
            "(no per-step snapshot: PipelineConfig::stats is not set; \
             attach a stats handle to see which step is stuck)"
                .to_owned(),
        ]
    };
    for ch in side_channels {
        lines.push(format!(
            "side channel: {} ({} bytes in flight)",
            ch.describe(),
            ch.in_flight_bytes()
        ));
    }
    lines
}

/// Rolling state the deadlock monitor carries across poll iterations.
struct StallMonitorState {
    last_total: u64,
    stall_start: std::time::Instant,
    last_warn: Option<std::time::Instant>,
    /// When the current run of [`StallVerdict::ExternalWait`] polls began, so a
    /// long wait on the outside world is reported (never failed); `None` when the
    /// last poll was not an external wait.
    external_since: Option<std::time::Instant>,
}

/// React to one classified [`StallVerdict`], mutating the rolling monitor
/// `mon_state` and performing the verdict's side effect (a warn snapshot, or
/// recording a fatal [`crate::signal::PipelineError::TimedOut`] + `cancel`). Extracted from
/// [`run_deadlock_monitor`]'s poll loop so each per-verdict action is
/// unit-testable without spawning a thread or waiting on wall-clock time —
/// mirroring the pure `classify_stall` / `in_flight_bytes` split. Returns
/// `true` when a fatal wedge was recorded and the monitor should stop.
#[allow(clippy::too_many_arguments)]
fn apply_stall_verdict(
    verdict: StallVerdict,
    now: std::time::Instant,
    now_total: u64,
    stall_secs: u64,
    stuck: InFlight,
    warn_timeout: std::time::Duration,
    // Optional: the monitor no longer requires instrumentation to run, so an
    // uninstrumented run still reports the stall — just without the per-step
    // snapshot. Losing the snapshot is far better than losing the detection,
    // which is what requiring `stats` used to cost.
    stats: Option<&PipelineStats>,
    side_channels: &[Arc<dyn crate::SideChannel>],
    signal: &PipelineSignal,
    mon_state: &mut StallMonitorState,
) -> bool {
    use super::signal::PipelineError;
    if verdict != StallVerdict::ExternalWait {
        mon_state.external_since = None;
    }
    match verdict {
        StallVerdict::Progressing => {
            mon_state.last_total = now_total;
            mon_state.stall_start = now;
            mon_state.last_warn = None;
        }
        StallVerdict::Starving => {
            // Idle, waiting on a slow upstream — not a deadlock. Reset the
            // stall clock so an idle gap never accumulates toward a fatal.
            mon_state.stall_start = now;
            mon_state.last_warn = None;
        }
        StallVerdict::ExternalWait => {
            // Blocked on I/O outside the pipeline (a full output pipe, a slow
            // filesystem) — not a deadlock, so never fatal. Restart the wedge
            // clock at every such poll, so a wedge after the wait ends gets a
            // full window. Time the wait itself separately and report it once
            // per warn window: a reader or filesystem that hangs for good
            // would otherwise leave the run idle with nothing in the log.
            mon_state.stall_start = now;
            let since = *mon_state.external_since.get_or_insert(now);
            let waited = now.duration_since(since);
            if waited >= warn_timeout
                && mon_state.last_warn.is_none_or(|w| now.duration_since(w) >= warn_timeout)
            {
                log::warn!(
                    "Pipeline waiting on external I/O for {}s with {stuck} in flight: \
                     a step is blocked reading or writing a pipe or file (a slow reader \
                     downstream, a slow writer upstream, or a slow filesystem). Not a \
                     deadlock; the run continues when the I/O completes.",
                    waited.as_secs()
                );
                mon_state.last_warn = Some(now);
            }
        }
        StallVerdict::Watching => {}
        StallVerdict::Stalled => {
            // Warn at most once per warn window: a long stall emits periodic
            // diagnostics without spamming every poll.
            if mon_state.last_warn.is_none_or(|w| now.duration_since(w) >= warn_timeout) {
                log::warn!(
                    "Pipeline stall: no progress for {stall_secs}s with {stuck} still in \
                     flight. Snapshot follows."
                );
                for line in stall_snapshot_lines(stats, side_channels) {
                    log::warn!("{line}");
                }
                mon_state.last_warn = Some(now);
            }
        }
        StallVerdict::Wedged => {
            log::error!(
                "Pipeline deadlock: no progress for {stall_secs}s with {stuck} stuck in \
                 flight; failing the pipeline. Snapshot follows."
            );
            for line in stall_snapshot_lines(stats, side_channels) {
                log::error!("{line}");
            }
            signal.record_error(PipelineError::TimedOut { stalled_secs: stall_secs });
            signal.cancel();
            return true;
        }
    }
    false
}

/// Sum of `progress_count + finished_count` across all steps. The
/// monitor uses this as a single scalar progress watermark; a change
/// means *some* step is making forward progress.
/// Sleep up to `dur`, returning early as soon as `stop` is set. Polls the
/// flag in short slices so a background helper thread (deadlock monitor,
/// queue rebalancer) exits within tens of milliseconds at teardown instead
/// of blocking the main thread's `join()` for a full poll interval after
/// the pipeline has already finished. A plain `thread::sleep(poll_interval)`
/// here adds a fixed dead-time tail (up to `poll_interval`) to every run —
/// negligible on long jobs but a large *relative* regression on short ones
/// (e.g. FASTQ extract), since the worker pool is already idle and waiting.
fn sleep_until_stop(stop: &StopSignal, dur: std::time::Duration) {
    // A condvar, not a polled sleep. The previous shape slept in 25ms slices and
    // re-checked a flag, so teardown waited up to a full slice for the monitor to
    // notice — dead time on the critical path of *every* run, since `Pipeline::run`
    // joins this thread before returning.
    //
    // That is not a rounding error at the short end. With the monitor armed by
    // default, a 27ms pipeline measured +80% wall on the dispatch benchmark, and
    // the excess was almost exactly one slice. Waking the sleeper directly takes
    // that to zero, which is what makes arming the monitor by default affordable.
    let (lock, cvar) = (&stop.stopped, &stop.waker);
    let mut stopped = lock.lock().expect("stop mutex not poisoned");
    if *stopped {
        return;
    }
    // `Instant::now() + dur` panics when the deadline is not representable (a
    // caller could pass an enormous `deadlock_timeout_secs`). `Pipeline::run`
    // discards this thread's join error, so a panic here would silently disarm
    // the monitor while the run reports success. Guard with `checked_add`: an
    // unrepresentable deadline means "effectively never", so wait untimed until
    // `stop()` wakes us — the only teardown path that matters.
    let Some(deadline) = std::time::Instant::now().checked_add(dur) else {
        while !*stopped {
            stopped = cvar.wait(stopped).expect("stop condvar not poisoned");
        }
        return;
    };
    // `wait_timeout` can wake spuriously; the loop re-checks both the flag and
    // the deadline, so a spurious wake just resumes waiting for the remainder.
    while !*stopped {
        let Some(remaining) = deadline.checked_duration_since(std::time::Instant::now()) else {
            return;
        };
        let (guard, _) = cvar.wait_timeout(stopped, remaining).expect("stop condvar not poisoned");
        stopped = guard;
    }
}

/// Stop flag for a background helper thread, with a condvar so a waiting thread
/// wakes the instant it is set rather than on its next poll tick.
#[derive(Debug, Default)]
pub(crate) struct StopSignal {
    stopped: std::sync::Mutex<bool>,
    waker: std::sync::Condvar,
}

impl StopSignal {
    /// Whether `stop` has been called.
    pub(crate) fn is_stopped(&self) -> bool {
        *self.stopped.lock().expect("stop mutex not poisoned")
    }

    /// Set the flag and wake the sleeper immediately.
    pub(crate) fn stop(&self) {
        *self.stopped.lock().expect("stop mutex not poisoned") = true;
        self.waker.notify_all();
    }
}

/// What the deadlock monitor should do after one poll.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StallVerdict {
    /// Global progress advanced since the last poll — reset and keep watching.
    Progressing,
    /// No progress, but nothing is in flight: the pipeline is idle waiting on
    /// a slow upstream (e.g. a stdin pipe), not deadlocked. Reset the stall
    /// clock and keep watching. Mirrors legacy `check_deadlock_and_restore`'s
    /// starvation guard (an empty pipeline is never a deadlock).
    Starving,
    /// No progress with work stuck, but a step is blocked on I/O outside the
    /// pipeline (see [`crate::liveness::external_wait`]): a full output pipe
    /// whose reader is slow, or a slow filesystem. The pipeline is waiting on
    /// the outside world, not wedged, so — like [`Self::Starving`] — reset the
    /// stall clock and keep watching; a wait that outlasts the warn window is
    /// reported, never failed.
    ///
    /// The gauge is pipeline-wide, not per step: while any step waits
    /// externally, a wedge elsewhere is not judged. That only defers the
    /// verdict — the clock restarts when the wait ends — and in practice a
    /// wedge stops the waits too: a source stops reading once its output is
    /// full, and a sink only waits while its consumer is not reading.
    ExternalWait,
    /// No progress with work stuck, but below the warn threshold — no-op.
    Watching,
    /// No progress with work stuck past the warn (but below the fatal)
    /// threshold — log a diagnostic snapshot and keep watching.
    Stalled,
    /// No progress with work stuck past the fatal threshold — a genuine wedge.
    /// Fail the pipeline fast instead of hanging forever.
    Wedged,
}

/// Classify one deadlock-monitor poll.
///
/// - `progressed`: did the global progress counter advance since the last poll?
/// - `stall_secs`: how long progress has been flat (0 if it just advanced).
/// - `warn_secs` / `fatal_secs`: the warn and fatal stall thresholds.
/// - `in_flight`: what is held across transport queues **and** reorder buffers
///   (see [`in_flight`]); bytes, or items that hold no heap bytes.
/// - `waiting_externally`: is any step blocked on I/O outside the pipeline
///   (see [`crate::liveness::external_wait`])?
///
/// The starvation guard (no progress + nothing in flight ⇒ not a deadlock) and
/// fatal-on-stuck-work behavior mirror the legacy pipeline's
/// `check_deadlock_and_restore`. The split warn/fatal thresholds diverge from
/// legacy's single 10s kill: a single huge dispatch (busy-locus group, large
/// sort merge) can legitimately flatten progress for many seconds with work
/// stuck in queues, so we only fail after the stall persists well past the warn
/// window.
fn classify_stall(
    progressed: bool,
    stall_secs: u64,
    warn_secs: u64,
    fatal_secs: u64,
    in_flight: InFlight,
    waiting_externally: bool,
) -> StallVerdict {
    if progressed {
        return StallVerdict::Progressing;
    }
    if in_flight.is_empty() {
        return StallVerdict::Starving;
    }
    if waiting_externally {
        return StallVerdict::ExternalWait;
    }
    if stall_secs >= fatal_secs {
        return StallVerdict::Wedged;
    }
    if stall_secs >= warn_secs {
        return StallVerdict::Stalled;
    }
    StallVerdict::Watching
}

/// Per-queue floor: never let the rebalancer take a queue below this
/// (`ByteBoundedQueue` panics if `limit_bytes == 0`, and very small
/// limits effectively wedge the producer).
const MIN_PER_QUEUE_BYTES: u64 = 1024 * 1024;

/// Initial-allocation pass for `queue_memory_total`: treat the total as a
/// **ceiling** on queued bytes, never as a target to spread.
///
/// Each budgeted queue keeps the limit its step declared (its
/// `QueueSpec::ByteBounded { limit_bytes }`, e.g. the 4 MiB per-step default,
/// or a larger bound a step sizes for its own item size and parallelism) unless
/// the even share `total / n` is smaller, in which case it shrinks to that
/// share, floored at `MIN_PER_QUEUE_BYTES`. The pass never raises a queue above
/// its declared limit, and the floor never raises a queue declared below
/// `MIN_PER_QUEUE_BYTES`. So the budgeted queues' configured limits sum to at
/// most `max(total, n × MIN_PER_QUEUE_BYTES)`; when the floor binds, that sum
/// exceeds the user's budget, because starvation is the worse failure mode.
/// The bound is on the limits, not on the bytes held: a transport admits a push
/// against its current bytes, so one item can take it past its limit (an empty
/// queue accepts an item larger than the limit), and an ordered edge accepts
/// every output of work already admitted (see [`crate::ordered_admission`]).
/// Either can carry occupancy past the sum of the limits, independently of the
/// floor.
///
/// Why not hand every queue `total / n`: at the default `--max-memory` that is
/// hundreds of MiB to a GiB per queue, far above what any edge needs. Every
/// edge was then bounded only by its 1024-slot transport, and a chain whose
/// front edges latched full held up to ~1 GiB more (1024 slots of 256 KiB
/// decompressed blocks plus a 256 MiB reorder stash per ordered edge) and ran
/// slower. The rebalancer can still move bytes to a queue that is actually
/// full, within the sum of the limits this pass sets.
///
/// The declared limit is read from each queue's handle. This pass runs once per
/// run, before any worker starts, so the handle still holds the limit the step
/// declared.
///
/// Each ordered byte-bounded branch's admission gate gets its byte ceiling
/// here: min(share, 256 MiB) for a budgeted edge, independently of its item
/// floor. The share is even, floored at `MIN_PER_QUEUE_BYTES`; the budgeted
/// edges' ceilings sum to at most the budget, or `n × MIN_PER_QUEUE_BYTES`
/// when that floor binds. A fixed-limit edge keeps its declared limit as its
/// ceiling, outside the shared budget. See [`crate::ordered_admission`].
///
/// Only budgeted queues ([`crate::runtime::contexts::RegisteredQueue::budgeted`])
/// share `total`; a fixed-limit queue keeps its declared limit and does not
/// count toward the split.
pub(crate) fn apply_initial_queue_budget(
    queues: &[crate::runtime::contexts::RegisteredQueue],
    total: u64,
) {
    let budgeted = queues.iter().filter(|rq| rq.budgeted).count() as u64;
    let share = total.checked_div(budgeted).unwrap_or(0).max(MIN_PER_QUEUE_BYTES);
    for rq in queues {
        if rq.budgeted {
            rq.handle.set_limit_bytes(budgeted_queue_limit(rq.handle.limit_bytes(), share));
        }
        if let Some(reorder) = &rq.reorder_cap {
            let ceiling = if rq.budgeted {
                share.min(crate::reorder::DEFAULT_REORDER_OVERFLOW_BYTES)
            } else {
                rq.handle.limit_bytes()
            };
            reorder.set_max_overflow_bytes(ceiling);
        }
    }
}

/// One budgeted queue's limit after the budget pass: its declared limit, or the
/// (already floored) even `share` of the total if that is smaller. Never above
/// `declared`.
fn budgeted_queue_limit(declared: u64, share: u64) -> u64 {
    declared.min(share)
}

/// The queues the rebalancer may resize, with their producers' names: the
/// budgeted ones. A fixed-limit queue (`QueueSpec::FixedByteBounded`) is not
/// part of the budget, so the rebalancer never moves bytes to or from it.
fn rebalanced_queues(queues: &[crate::runtime::contexts::RegisteredQueue]) -> RebalancedQueues {
    let budgeted = || queues.iter().filter(|rq| rq.budgeted);
    RebalancedQueues {
        handles: budgeted().map(|rq| Arc::clone(&rq.handle)).collect(),
        names: budgeted().map(|rq| rq.producer_step_name).collect(),
        gates: budgeted().map(|rq| rq.reorder_cap.clone()).collect(),
    }
}

/// The rebalancer's view of the budgeted queues, index-aligned: each queue's
/// handle, its producer's name, and (for an ordered edge) the reorder stage
/// whose admission gate a limit raise must release.
struct RebalancedQueues {
    handles: Vec<Arc<dyn super::queues::BoundedQueueHandle>>,
    names: Vec<&'static str>,
    gates: Vec<Option<Arc<dyn crate::reorder::ReorderCapHandle>>>,
}

/// Per-step inputs of [`crate::runtime::wake::WakePlan::build_with_hosts`]
/// that come from the steps themselves: each step's kind, and the one pool
/// worker that runs it (a `Serial` step's in-range affinity target, or an
/// `Exclusive` step's owner).
/// Shared by `Pipeline::run` and `Pipeline::dag_at` so the two cannot disagree.
fn wake_inputs(
    steps: &[Box<dyn ErasedStep>],
    owners: &[Option<usize>],
    n_threads: usize,
) -> (Vec<super::step::StepKind>, Vec<Option<usize>>) {
    use super::step::StepKind;
    let kinds: Vec<StepKind> = steps.iter().map(|s| s.kind()).collect();
    let pinned_worker = steps
        .iter()
        .enumerate()
        .map(|(i, s)| match s.kind() {
            StepKind::Serial => s.affinity().target_worker(n_threads).filter(|&w| w < n_threads),
            StepKind::Exclusive => owners[i],
            StepKind::Parallel | StepKind::Detached => None,
        })
        .collect();
    (kinds, pinned_worker)
}

/// The pool workers that idle on their timer (`park_timeout`) rather than on
/// the event-count: every worker some step is pinned to (`pinned_worker`, from
/// [`wake_inputs`] — the very pins `WakePlan::build` routes `Worker(w)` wakes
/// by, which include every Exclusive owner) and every sticky owner. A pinned worker must not
/// deep-park on the event-count: `notify_one` cannot target it, and the plan's
/// direct `unpark` does not end an event-count wait. In a multi-worker run,
/// `Pipeline::run` builds these workers with `BackoffPolicy::ParkedSleep` and
/// the rest with `BackoffPolicy::EventCount`; the lone worker of a one-worker
/// run is always `ParkedSleep` (there is no event-count), pinned or not.
fn timer_idle_workers(
    pinned_worker: &[Option<usize>],
    sticky_owners: &[Option<super::topology::StepIdx>],
    n_threads: usize,
) -> Vec<bool> {
    let mut pinned: Vec<bool> = (0..n_threads).map(|w| sticky_owners[w].is_some()).collect();
    for &w in pinned_worker.iter().flatten() {
        if let Some(p) = pinned.get_mut(w) {
            *p = true;
        }
    }
    pinned
}

/// Bind every ordered edge's admission gate to this run (see
/// [`crate::ordered_admission`]): a holder set for `n_slots` wake slots, a
/// waker that delivers a claimed record as a holder wake
/// (`WakePlan::deliver_holder`, whose second fence a claim needs), and the item
/// floor, `ADMISSION_ITEMS_PER_THREAD` × the pool's worker threads.
fn bind_admission_gates(
    wake: &Arc<crate::runtime::wake::WakePlan>,
    contexts: &crate::runtime::contexts::ChainContexts,
    n_threads: usize,
    n_slots: usize,
) {
    let plan = Arc::downgrade(wake);
    let waker: crate::admission::CapWaker = Arc::new(move |slot: Option<usize>| {
        if let Some(plan) = plan.upgrade() {
            match slot {
                Some(slot) => {
                    let _ = plan.deliver_holder(slot);
                }
                None => plan.deliver_anonymous(),
            }
        }
    });
    let floor = crate::ordered_admission::ADMISSION_ITEMS_PER_THREAD
        .saturating_mul(u64::try_from(n_threads.max(1)).unwrap_or(u64::MAX));
    for g in &contexts.ordered_gates {
        g.gate.bind(n_slots, Arc::clone(&waker));
        g.gate.set_item_floor(floor);
    }
}

/// Fold each ordered edge's admission counters into the run's stats (the
/// snapshot's `ordered-edge admission` line, `--pipeline-stats`), and log the
/// edges whose gate turned a producer away: how often, how many of those
/// threads a release woke, and how many wakes were missed (expected 0; see
/// [`crate::ordered_admission`]).
fn record_admission_counts(
    contexts: &crate::runtime::contexts::ChainContexts,
    stats: &PipelineStats,
) {
    for g in &contexts.ordered_gates {
        let c = g.gate.counts();
        stats.record_admission(c);
        if c.holds > 0 || c.missed_wakes > 0 {
            log::debug!(
                "ordered-edge admission {}: holds={} wakes={} missed_wakes={} (floor={} items)",
                g.name,
                c.holds,
                c.wakes,
                c.missed_wakes,
                g.gate.item_floor()
            );
        }
    }
}

/// Install per-edge tracking as the wake plan decided it. Byte-bounded edges
/// get a holder set (and push counting) when the plan gates or reverse-wakes
/// them, and a hold clock whenever stats are on (`--pipeline-stats`): per
/// thread for a `Parallel` producer, whose clones each hold their own item on
/// their own thread, and per step for any other, whose held item any of its
/// threads may flush (`kinds` is by step). Holder-only edges get a holder set
/// exactly when the plan reverse-wakes them. An edge with neither keeps an
/// empty `OnceLock` (one branch per push), so the standalone plan, which
/// tracks nothing, installs no holder set anywhere.
fn install_edge_tracking(
    wake: &crate::runtime::wake::WakePlan,
    contexts: &crate::runtime::contexts::ChainContexts,
    kinds: &[super::step::StepKind],
    stats: Option<&Arc<PipelineStats>>,
    n_slots: usize,
) {
    use crate::runtime::wake_slot::HoldClock;
    for rq in &contexts.bounded_queues {
        let holders = wake.tracks(rq).then(|| crate::runtime::wake_slot::HolderSet::new(n_slots));
        let clock = stats.map(|s| {
            let (step, stats) = (rq.producer_step, Arc::clone(s));
            if kinds[step.0] == super::step::StepKind::Parallel {
                HoldClock::per_thread(step, stats, n_slots)
            } else {
                HoldClock::per_step(step, stats)
            }
        });
        if holders.is_some() || clock.is_some() {
            rq.handle.enable_tracking(
                crate::queues::EdgeTracking { clock, holders },
                crate::queues::SEALED,
            );
        }
    }
    for rq in &contexts.holder_only_queues {
        if wake.tracks_holder_only(rq) {
            rq.handle.enable_holder_tracking(n_slots);
        }
    }
}

/// Background queue-memory rebalancer body. Polls each queue's
/// `current_bytes / limit_bytes` fullness ratio every 1 second.
/// Identifies the most-full producer (likely bottleneck) and the
/// least-full consumer (over-budget). Shifts a fraction of budget
/// from least to most full, preserving the sum of the queues' limits
/// (which the budget pass caps at the run's queue budget), so a full
/// queue can grow only by what the others give up.
///
/// The algorithm is deliberately simple — incremental shifts (10%
/// of the source's limit per tick) converge gradually so transient
/// spikes don't overshoot. Floors each queue at `MIN_PER_QUEUE_BYTES`.
///
/// Exits when `stop` is set (typically after workers join). After a tick that
/// raised a queue's limit, the holders recorded on that queue are woken, and an
/// ordered edge's admission gate is released.
fn run_queue_rebalancer(
    stop: &Arc<StopSignal>,
    handles: &[Arc<dyn super::queues::BoundedQueueHandle>],
    names: &[&'static str],
    gates: &[Option<Arc<dyn crate::reorder::ReorderCapHandle>>],
    wake: &std::sync::Weak<crate::runtime::wake::WakePlan>,
) {
    if handles.len() < 2 {
        // Nothing to rebalance with one or zero queues.
        return;
    }
    let poll_interval = std::time::Duration::from_secs(1);

    while !stop.is_stopped() {
        sleep_until_stop(stop, poll_interval);
        if stop.is_stopped() {
            break;
        }
        if let Some(raised) = rebalance_once(handles, names)
            && let Some(plan) = wake.upgrade()
        {
            // Room appeared without a pop: wake whoever is holding an item for
            // this queue. `wake_holders` fences first.
            let _ = plan.wake_holders(&*handles[raised]);
            // An ordered edge's gate may have opened too: release it (it fences
            // and wakes the producers it turned away if it is now open).
            if let Some(gate) = gates.get(raised).and_then(Option::as_ref) {
                gate.release_admission();
            }
        }
    }
}

/// One rebalancer tick: if the fullest queue is ≥ 80 % full and the emptiest
/// queue that can donate is ≤ 20 %, shift 10 % of that donor's limit (floored
/// at `MIN_PER_QUEUE_BYTES`) to the fullest. Returns the index whose limit rose.
#[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn rebalance_once(
    handles: &[Arc<dyn super::queues::BoundedQueueHandle>],
    names: &[&'static str],
) -> Option<usize> {
    let shift_fraction: f64 = 0.10;

    // Snapshot fullness ratios.
    let snapshot: Vec<(usize, u64, u64, f64)> = handles
        .iter()
        .enumerate()
        .map(|(idx, h)| {
            let cur = h.current_bytes();
            let lim = h.limit_bytes();
            let ratio = if lim == 0 { 0.0 } else { (cur as f64) / (lim as f64) };
            (idx, cur, lim, ratio)
        })
        .collect();

    // The most-full queue receives; the donor is the least-full queue that can
    // give bytes. A queue that cannot donate (already at or under the floor,
    // e.g. a step that declared a limit below it and kept it through the
    // budget pass; or one whose 10 % rounds to zero) is skipped, not allowed
    // to block the tick, and it can still receive.
    let max = snapshot
        .iter()
        .max_by(|a, b| a.3.partial_cmp(&b.3).unwrap_or(std::cmp::Ordering::Equal))
        .copied();
    let (max_idx, _, max_lim, max_ratio) = max?;
    let donated = |lim: u64| -> Option<u64> {
        let to_shift = ((lim as f64) * shift_fraction) as u64;
        // `new_lim < lim`: the floor must neither grow a sub-floor queue nor
        // underflow the shift below.
        let new_lim = lim.saturating_sub(to_shift).max(MIN_PER_QUEUE_BYTES);
        (to_shift > 0 && new_lim < lim).then_some(new_lim)
    };
    let min = snapshot
        .iter()
        .filter(|(idx, _, lim, _)| *idx != max_idx && donated(*lim).is_some())
        .min_by(|a, b| a.3.partial_cmp(&b.3).unwrap_or(std::cmp::Ordering::Equal))
        .copied();
    let (min_idx, _, min_lim, min_ratio) = min?;
    // Only rebalance when the imbalance is meaningful: the
    // fullest queue is ≥80% full AND the emptiest eligible donor is ≤20% full.
    // Otherwise the system is in steady state and we shouldn't
    // perturb the limits.
    if max_ratio < 0.80 || min_ratio > 0.20 {
        return None;
    }

    // Shift from min to max.
    let new_min = donated(min_lim)?;
    let actual_shift = min_lim - new_min;
    let new_max = max_lim.saturating_add(actual_shift);
    handles[min_idx].set_limit_bytes(new_min);
    handles[max_idx].set_limit_bytes(new_max);
    log::debug!(
        "queue rebalance: shift {} bytes {} ({} -> {}) -> {} ({} -> {})",
        actual_shift,
        names[min_idx],
        min_lim,
        new_min,
        names[max_idx],
        max_lim,
        new_max
    );
    Some(max_idx)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io;

    use rstest::rstest;

    use crate::outputs::Single;
    use crate::queues::QueueSpec;
    use crate::reorder::BranchOrdering;
    use crate::step::{Step, StepCtx, StepKind, StepOutcome, StepProfile};

    // Each case pins one level's (is_on/samples, timeline, deep) predicates, so a
    // failure identifies the specific level that regressed. `samples()` tracks
    // `is_on()`, so the two share the `is_on` column.
    #[rstest]
    #[case(InstrumentationLevel::Off, false, false, false)]
    #[case(InstrumentationLevel::Summary, true, false, false)]
    #[case(InstrumentationLevel::Timeline, true, true, false)]
    #[case(InstrumentationLevel::Deep, true, true, true)]
    fn instrumentation_level_predicates(
        #[case] level: InstrumentationLevel,
        #[case] is_on: bool,
        #[case] timeline: bool,
        #[case] deep: bool,
    ) {
        assert_eq!(level.is_on(), is_on);
        assert_eq!(level.samples(), is_on);
        assert_eq!(level.timeline(), timeline);
        assert_eq!(level.deep(), deep);
    }

    // Each case pins a level's canonical lowercase token: `as_str`, `Display`,
    // and the `FromStr` round-trip from that exact token all agree, so a failure
    // names the level whose string mapping regressed.
    #[rstest]
    #[case::off(InstrumentationLevel::Off, "off")]
    #[case::summary(InstrumentationLevel::Summary, "summary")]
    #[case::timeline(InstrumentationLevel::Timeline, "timeline")]
    #[case::deep(InstrumentationLevel::Deep, "deep")]
    fn instrumentation_level_string_roundtrip(
        #[case] level: InstrumentationLevel,
        #[case] token: &str,
    ) {
        assert_eq!(level.as_str(), token);
        assert_eq!(level.to_string(), token);
        assert_eq!(token.parse::<InstrumentationLevel>().expect("parse token"), level);
    }

    // `FromStr` is case-insensitive (it lowercases before matching), so tokens in
    // any case resolve to the same level — this is the clap value parser, so a CLI
    // `--pipeline-trace Deep` must be accepted the same as `deep`.
    /// `Pipeline::stats` is the precise clock (explicitly requested stats rely
    /// on it); `stats_with_timing` carries the clock it is given.
    #[rstest]
    #[case::default_stats_are_precise(None, TimingResolution::Precise)]
    #[case::coarse_when_asked(Some(TimingResolution::Coarse), TimingResolution::Coarse)]
    fn pipeline_stats_use_the_requested_clock(
        #[case] timing: Option<TimingResolution>,
        #[case] expected: TimingResolution,
    ) {
        let builder = Pipeline::builder();
        builder.chain(StubSource).chain(StubSinkU32).into_sink_marker();
        let pipeline = builder.build().expect("chain builds");
        let stats = match timing {
            Some(t) => pipeline.stats_with_timing(t),
            None => pipeline.stats(),
        };
        assert_eq!(stats.timing(), expected);
    }

    #[rstest]
    #[case::upper("OFF", InstrumentationLevel::Off)]
    #[case::mixed("Summary", InstrumentationLevel::Summary)]
    #[case::title("Timeline", InstrumentationLevel::Timeline)]
    #[case::caps("DEEP", InstrumentationLevel::Deep)]
    fn instrumentation_level_from_str_is_case_insensitive(
        #[case] input: &str,
        #[case] expected: InstrumentationLevel,
    ) {
        assert_eq!(input.parse::<InstrumentationLevel>().expect("parse"), expected);
    }

    #[test]
    fn instrumentation_level_from_str_rejects_unknown() {
        let err = "verbose".parse::<InstrumentationLevel>().expect_err("should reject");
        assert!(err.contains("verbose"), "error should name the bad token: {err}");
        assert!(
            err.contains("off | summary | timeline | deep"),
            "error should list the valid set: {err}"
        );
    }

    #[test]
    fn instrumentation_defaults_are_off() {
        assert_eq!(InstrumentationLevel::default(), InstrumentationLevel::Off);
        assert_eq!(PipelineConfig::default().instrumentation, InstrumentationLevel::Off);
        assert!(PipelineConfig::default().trace_path.is_none());
    }

    const MIB: u64 = 1024 * 1024;

    /// `n` budgeted queues, each declared at `declared` bytes and each carrying
    /// a reorder stage at the 256 MiB construction fallback, so the test can
    /// read both caps back after the budget pass.
    #[allow(clippy::type_complexity)]
    fn budgeted_queues(
        n: usize,
        declared: u64,
    ) -> (
        Vec<crate::runtime::contexts::RegisteredQueue>,
        Vec<Arc<crate::queues::ByteBoundedQueue<u32>>>,
        Vec<Arc<crate::reorder::ReorderStage<u32>>>,
    ) {
        use crate::queues::{BoundedQueueHandle, ByteBoundedQueue, ItemQueue};
        use crate::reorder::{
            DEFAULT_REORDER_OVERFLOW_BYTES, ReorderCapHandle, ReorderStage, Sequenced,
        };
        use crate::runtime::contexts::RegisteredQueue;
        use crate::topology::{BranchIdx, StepIdx};

        let transports: Vec<Arc<ByteBoundedQueue<u32>>> =
            (0..n).map(|_| Arc::new(ByteBoundedQueue::new(declared))).collect();
        let stages: Vec<Arc<ReorderStage<u32>>> = (0..n)
            .map(|_| {
                let inner: Arc<dyn ItemQueue<Sequenced<u32>>> =
                    Arc::new(ByteBoundedQueue::<Sequenced<u32>>::new(declared));
                Arc::new(ReorderStage::with_admission(
                    inner,
                    crate::ordered_admission::EdgeBound::Unbounded,
                    DEFAULT_REORDER_OVERFLOW_BYTES,
                ))
            })
            .collect();
        let registered = transports
            .iter()
            .zip(&stages)
            .enumerate()
            .map(|(i, (t, r))| RegisteredQueue {
                producer_step_name: "TestStep",
                producer_step: StepIdx(i),
                branch: BranchIdx(0),
                handle: Arc::clone(t) as Arc<dyn BoundedQueueHandle>,
                reorder_cap: Some(Arc::clone(r) as Arc<dyn ReorderCapHandle>),
                budgeted: true,
            })
            .collect();
        (registered, transports, stages)
    }

    /// The budget pass treats the total as a ceiling: a queue keeps its declared
    /// limit unless its even share is smaller (floored at 1 MiB) and is never
    /// grown above it. An ordered edge's admission ceiling is the smaller of
    /// that share and 256 MiB, independently of the transport limit.
    #[rstest]
    #[case::default_budget_never_grows_a_queue(9, 4 * MIB, 9 * 768 * MIB, 4 * MIB, 256 * MIB)]
    #[case::huge_budget_never_grows_a_queue(1, 4 * MIB, 100 * 1024 * MIB, 4 * MIB, 256 * MIB)]
    #[case::large_declared_limit_is_kept(2, 64 * MIB, 1024 * MIB, 64 * MIB, 256 * MIB)]
    #[case::share_below_ceiling(2, 512 * MIB, 510 * MIB, 255 * MIB, 255 * MIB)]
    #[case::share_equals_ceiling(2, 512 * MIB, 512 * MIB, 256 * MIB, 256 * MIB)]
    #[case::share_above_ceiling(2, 512 * MIB, 514 * MIB, 257 * MIB, 256 * MIB)]
    #[case::declared_above_ceiling_is_kept(2, 512 * MIB, 2048 * MIB, 512 * MIB, 256 * MIB)]
    #[case::small_total_shrinks_to_the_share(4, 4 * MIB, 8 * MIB, 2 * MIB, 2 * MIB)]
    #[case::share_below_floor_is_floored(4, 4 * MIB, 1, MIB, MIB)]
    #[case::declared_below_floor_is_not_grown(4, 512 * 1024, 1, 512 * 1024, MIB)]
    #[case::large_declared_shrinks_to_share(2, 1024 * MIB, 600 * MIB, 300 * MIB, 256 * MIB)]
    fn apply_initial_queue_budget_caps_each_queue(
        #[case] n: usize,
        #[case] declared: u64,
        #[case] total: u64,
        #[case] expected_limit: u64,
        #[case] expected_ceiling: u64,
    ) {
        let (registered, transports, stages) = budgeted_queues(n, declared);
        apply_initial_queue_budget(&registered, total);
        for (t, r) in transports.iter().zip(&stages) {
            assert_eq!(t.limit_bytes(), expected_limit, "transport limit");
            assert_eq!(r.current_max_overflow_bytes(), expected_ceiling, "admission ceiling");
        }
    }

    /// Fixed ordered edges use their declared limit as the admission ceiling,
    /// even above 256 MiB, and do not take a share from the budgeted edge.
    #[rstest]
    #[case::fixed_only_below_default_ceiling(64 * MIB, 1)]
    #[case::fixed_only_above_default_ceiling(512 * MIB, 1)]
    #[case::mixed_below_default_ceiling(64 * MIB, 2)]
    #[case::mixed_above_default_ceiling(512 * MIB, 2)]
    fn apply_initial_queue_budget_keeps_fixed_ordered_ceiling(
        #[case] declared: u64,
        #[case] n_queues: usize,
    ) {
        let (mut registered, transports, stages) = budgeted_queues(n_queues, declared);
        registered[0].budgeted = false;
        apply_initial_queue_budget(&registered, 32 * MIB);
        assert_eq!(transports[0].limit_bytes(), declared);
        assert_eq!(stages[0].current_max_overflow_bytes(), declared);
        for (transport, stage) in transports.iter().zip(&stages).skip(1) {
            assert_eq!(transport.limit_bytes(), 32 * MIB);
            assert_eq!(stage.current_max_overflow_bytes(), 32 * MIB);
        }
    }

    #[rstest]
    #[case::total_exceeds_declared_sum([4 * MIB, 64 * MIB], 100 * MIB, [4 * MIB, 50 * MIB])]
    #[case::declared_below_floor([512 * 1024, 64 * MIB], 1, [512 * 1024, MIB])]
    fn apply_initial_queue_budget_caps_heterogeneous_limits(
        #[case] declared: [u64; 2],
        #[case] total: u64,
        #[case] expected: [u64; 2],
    ) {
        let (registered, transports, _) = budgeted_queues(2, declared[0]);
        transports[1].set_limit_bytes(declared[1]);
        apply_initial_queue_budget(&registered, total);
        let actual = std::array::from_fn::<_, 2, _>(|i| transports[i].limit_bytes());
        assert_eq!(actual, expected);
    }

    /// Binding gates stops new producer pops at four queued items per worker,
    /// despite the byte limit already binding, and draining one item reopens it.
    #[rstest]
    #[case::one_worker_below_floor(1, 3, true)]
    #[case::one_worker_at_floor(1, 4, false)]
    #[case::two_workers_below_floor(2, 7, true)]
    #[case::two_workers_at_floor(2, 8, false)]
    #[case::four_workers_below_floor(4, 15, true)]
    #[case::four_workers_at_floor(4, 16, false)]
    fn bind_admission_gates_enforces_four_items_per_worker(
        #[case] n_threads: usize,
        #[case] queued: u32,
        #[case] admits: bool,
    ) {
        use crate::handles::BranchInputHandle;
        use crate::runtime::{build_chain_contexts, wake::WakePlan};
        use crate::step::{InputHandle, OutputHandles};

        let steps: Vec<Box<dyn ErasedStep>> = vec![
            Box::new(TypedStep::new(cfg::<(), Single<u32>>(
                "Src",
                StepKind::Serial,
                Some((QueueSpec::Unbounded, BranchOrdering::None)),
            ))),
            Box::new(TypedStep::new(cfg::<u32, Single<Vec<u8>>>(
                "Par",
                StepKind::Parallel,
                Some((QueueSpec::ByteBounded { limit_bytes: 1 }, BranchOrdering::ByOrdinal)),
            ))),
            Box::new(TypedStep::new(cfg::<Vec<u8>, ()>("Sink", StepKind::Serial, None))),
        ];
        let mut graph = ChainGraph::new();
        let src = graph.register_step("Src", 1);
        let par = graph.register_step("Par", 1);
        let sink = graph.register_step("Sink", 0);
        graph.wire(src, BranchIdx(0), par);
        graph.wire(par, BranchIdx(0), sink);
        let contexts = build_chain_contexts(&steps, &graph, InstrumentationLevel::Off, false);
        let wake = Arc::new(WakePlan::standalone());
        bind_admission_gates(&wake, &contexts, n_threads, n_threads);
        let source = contexts.outputs[src.0].downcast_ref::<OutputHandles<Single<u32>>>().unwrap();
        let producer =
            contexts.outputs[par.0].downcast_ref::<OutputHandles<Single<Vec<u8>>>>().unwrap();
        let input = contexts.inputs[par.0].downcast_ref::<BranchInputHandle<u32>>().unwrap();
        let consumer =
            contexts.inputs[sink.0].downcast_ref::<BranchInputHandle<Vec<u8>>>().unwrap();
        source.push(99).unwrap();
        for _ in 0..queued {
            producer.push(vec![0; 8]).unwrap();
        }
        assert_eq!(input.pop().is_some(), admits, "new work is gated at the item floor");
        if !admits {
            assert!(consumer.pop().is_some());
            assert!(input.pop().is_some(), "draining below the floor admits new work");
        }
    }

    /// A fixed-limit queue neither takes a share nor counts toward the split.
    #[test]
    fn apply_initial_queue_budget_leaves_fixed_queues_alone() {
        use crate::queues::{BoundedQueueHandle, ByteBoundedQueue};
        let (mut registered, transports, _stages) = budgeted_queues(2, 64 * MIB);
        let fixed = Arc::new(ByteBoundedQueue::<u32>::new(10_752));
        registered.push(crate::runtime::contexts::RegisteredQueue {
            producer_step_name: "Fixed",
            producer_step: crate::topology::StepIdx(2),
            branch: crate::topology::BranchIdx(0),
            handle: Arc::clone(&fixed) as Arc<dyn BoundedQueueHandle>,
            reorder_cap: None,
            budgeted: false,
        });
        // 2 budgeted queues share 64 MiB: 32 MiB each (a 3-way split would give 21 MiB).
        apply_initial_queue_budget(&registered, 64 * MIB);
        assert!(transports.iter().all(|t| t.limit_bytes() == 32 * MIB));
        assert_eq!(fixed.limit_bytes(), 10_752);
    }

    /// A `u32` pass-through capped by its own phase cap.
    #[derive(Clone)]
    struct OwnCapPass(Arc<crate::PhaseCap>);
    impl Step for OwnCapPass {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "OwnCapPass",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::CountBounded { capacity: 4 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn step_cap(&self) -> Option<crate::StepCapRef<'_>> {
            Some(crate::StepCapRef::Fixed(&self.0))
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::Finished)
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    /// A run tracks at most `MAX_PHASE_CAPS` distinct phase caps (one bit
    /// each in a worker's record mask): a pipeline whose steps report one
    /// more is refused at build, in every build profile; one at the limit,
    /// or one whose steps share a cap, builds.
    #[rstest::rstest]
    #[case::at_the_limit(crate::MAX_PHASE_CAPS, 1, None)]
    #[case::shared(crate::MAX_PHASE_CAPS + 1, 2, None)]
    #[case::one_over(crate::MAX_PHASE_CAPS + 1, 1, Some(crate::MAX_PHASE_CAPS + 1))]
    fn too_many_phase_caps_is_a_build_error(
        #[case] steps: usize,
        #[case] steps_per_cap: usize,
        #[case] refused: Option<usize>,
    ) {
        let builder = Pipeline::builder();
        let mut chain = builder.chain(StubSource);
        let mut cap = crate::PhaseCap::new("c", 1);
        for i in 0..steps {
            if i % steps_per_cap == 0 {
                cap = crate::PhaseCap::new("c", 1);
            }
            chain = chain.chain(OwnCapPass(Arc::clone(&cap)));
        }
        chain.chain(StubSinkU32).into_sink_marker();
        match (builder.build(), refused) {
            (Ok(_), None) => {}
            (Err(BuildError::TooManyPhaseCaps { caps }), Some(n)) => assert_eq!(caps, n),
            (r, _) => panic!("unexpected: {:?}", r.err()),
        }
    }

    /// A Detached `u32` pass-through that finishes once its input drains.
    struct DrainingDetachedPass;
    impl Step for DrainingDetachedPass {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "DrainingDetachedPass",
                kind: StepKind::Detached,
                sticky: false,
                output_queues: vec![QueueSpec::CountBounded { capacity: 4 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(if ctx.input.is_drained() { StepOutcome::Finished } else { StepOutcome::NoProgress })
        }
    }

    /// A `u32` sink that finishes once its input drains.
    struct DrainingSink;
    impl Step for DrainingSink {
        type Input = u32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "DrainingSink",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(if ctx.input.is_drained() { StepOutcome::Finished } else { StepOutcome::NoProgress })
        }
    }

    /// The build check and the wake plan agree at the limit: a pipeline with exactly `MAX_PHASE_CAPS` distinct caps builds, and runs
    /// (its wake plan indexes every cap) to completion.
    #[test]
    fn a_pipeline_at_the_phase_cap_limit_builds_and_runs() {
        let builder = Pipeline::builder();
        let mut chain = builder.chain(StubSource).chain(DrainingDetachedPass);
        for _ in 0..crate::MAX_PHASE_CAPS {
            chain = chain.chain(OwnCapPass(crate::PhaseCap::new("c", 1)));
        }
        chain.chain(DrainingSink).into_sink_marker();
        let pipeline = builder.build().expect("at the limit");
        pipeline.run(PipelineConfig { threads: 2, ..Default::default() }).expect("runs");
    }

    // ───── Test stubs ─────

    #[derive(Clone)]
    struct StubSource;
    impl Step for StubSource {
        type Input = ();
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "Source",
                kind: StepKind::Exclusive,
                sticky: true,
                output_queues: vec![QueueSpec::CountBounded { capacity: 64 }],
                branch_ordering: vec![BranchOrdering::ByOrdinal],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::Finished)
        }
    }

    #[derive(Clone)]
    struct StubTransform;
    impl Step for StubTransform {
        type Input = u32;
        type Outputs = Single<u64>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "Transform",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::CountBounded { capacity: 64 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    #[derive(Clone)]
    struct StubFanOut2;
    impl Step for StubFanOut2 {
        type Input = u64;
        type Outputs = (u32, String);
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "FanOut2",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![
                    QueueSpec::CountBounded { capacity: 32 },
                    QueueSpec::CountBounded { capacity: 32 },
                ],
                branch_ordering: vec![BranchOrdering::None, BranchOrdering::None],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    #[derive(Clone)]
    struct StubDetachedPass;
    impl Step for StubDetachedPass {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "DetachedPass",
                kind: StepKind::Detached,
                sticky: false,
                output_queues: vec![QueueSpec::CountBounded { capacity: 64 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
    }

    #[test]
    fn dag_renders_wake_targets() {
        // Source(Exclusive) → DetachedPass → SinkU32(Exclusive).
        let builder = PipelineBuilder::new();
        builder.chain(StubSource).chain(StubDetachedPass).chain(StubSinkU32).into_sink_marker();
        let pipeline = builder.build().unwrap();
        let dag = pipeline.dag_at(2);
        assert!(dag.contains("wake: .0 → DetachedPass Driver(0)"), "{dag}");
        assert!(dag.contains("wake: .0 → SinkU32 Worker(1)"), "{dag}");
        // A chain without a Detached step routes too: no mode marker, real targets.
        let builder = PipelineBuilder::new();
        builder.chain(StubSource).chain(StubSinkU32).into_sink_marker();
        let dag = builder.build().unwrap().dag_at(2);
        assert!(!dag.contains("Legacy"), "{dag}");
        assert!(dag.contains("wake: .0 → SinkU32 Worker(1)"), "{dag}");
        assert!(dag.contains("wake: (sink)"), "{dag}");
    }

    /// `Serial` source pinned to the reader worker: emits `0..n`.
    struct PinnedReaderSource {
        next: u32,
        n: u32,
    }
    impl Step for PinnedReaderSource {
        type Input = ();
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "PinnedReaderSource",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 16 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn affinity(&self) -> crate::step::Affinity {
            crate::step::Affinity::Reader
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            if self.next == self.n {
                return Ok(StepOutcome::Finished);
            }
            match ctx.outputs.push(self.next) {
                Ok(()) => {
                    self.next += 1;
                    Ok(StepOutcome::Progress)
                }
                Err(_) => Ok(StepOutcome::NoProgress),
            }
        }
    }

    /// `Parallel` pass-through that holds a refused item.
    #[derive(Clone)]
    struct ParPass {
        held: Option<u32>,
    }
    impl Step for ParPass {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "ParPass",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 16 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            let item = match self.held.take() {
                Some(v) => v,
                None => match ctx.input.pop() {
                    Some(v) => v,
                    None if ctx.input.is_drained() => return Ok(StepOutcome::Finished),
                    None => return Ok(StepOutcome::NoProgress),
                },
            };
            match ctx.outputs.push(item) {
                Ok(()) => Ok(StepOutcome::Progress),
                Err(u) => {
                    self.held = Some(u.into_item());
                    Ok(StepOutcome::NoProgress)
                }
            }
        }
        fn new_worker_copy(&self) -> Self {
            Self { held: None }
        }
    }

    /// `Serial` sink pinned to the writer worker; counts what it pops.
    struct WriterSink {
        seen: Arc<std::sync::atomic::AtomicU64>,
    }
    impl Step for WriterSink {
        type Input = u32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "WriterSink",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn affinity(&self) -> crate::step::Affinity {
            crate::step::Affinity::Writer
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            match ctx.input.pop() {
                Some(_) => {
                    self.seen.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    Ok(StepOutcome::Progress)
                }
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
    }

    /// `PinnedReaderSource → ParPass → WriterSink` (no Detached step) under
    /// `config`; returns how many items reached the sink.
    fn run_plain_reader_par_writer(config: PipelineConfig, n: u32) -> u64 {
        let seen = Arc::new(std::sync::atomic::AtomicU64::new(0));
        let builder = PipelineBuilder::new();
        builder
            .chain(PinnedReaderSource { next: 0, n })
            .chain(ParPass { held: None })
            .chain(WriterSink { seen: Arc::clone(&seen) })
            .into_sink_marker();
        builder.build().expect("build").run(config).expect("run");
        seen.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// Every worker of a real plain-chain run is registered — pinned and
    /// unpinned — by the run itself, not by a helper calling `register_worker`.
    /// At t2 both workers are pinned (reader w0, writer w1); at t4 w1 and w2
    /// are unpinned. The run's own hook (`PipelineConfig::test_after_spawn`)
    /// runs on the spawning thread after the spawn loop and waits (bounded)
    /// for every slot to fill; it is this run's alone, so the test holds under
    /// plain `cargo test` too, with other runs in the same process.
    #[rstest]
    #[case::two_workers_both_pinned(2)]
    #[case::four_workers_mixed(4)]
    fn every_worker_of_a_plain_run_is_registered(#[case] n: usize) {
        let seen = Arc::new(parking_lot::Mutex::new(None));
        let s2 = Arc::clone(&seen);
        let hook: AfterSpawnHook =
            Arc::new(move |plan: &crate::runtime::wake::WakePlan, n_threads: usize| {
                let deadline = std::time::Instant::now() + std::time::Duration::from_secs(5);
                while (0..n_threads).any(|w| !plan.is_worker_registered(w)) {
                    if std::time::Instant::now() >= deadline {
                        *s2.lock() = Some(Err("a worker never registered"));
                        return;
                    }
                    std::thread::yield_now();
                }
                *s2.lock() = Some(Ok(n_threads));
            });
        let config =
            PipelineConfig { threads: n, test_after_spawn: Some(hook), ..Default::default() };
        let delivered = run_plain_reader_par_writer(config, 100);
        assert_eq!(delivered, 100);
        assert_eq!(*seen.lock(), Some(Ok(n)), "the run's hook saw every worker registered");
    }

    /// 64-byte items so a 64-byte-limit queue is full after one push.
    struct Blob64;
    impl HeapSize for Blob64 {
        fn heap_size(&self) -> usize {
            64
        }
    }

    /// The queue-memory rebalancer raising a full queue's limit is a capacity
    /// release with no pop: the holder must be unparked by it, not by its timer.
    /// Driven through the rebalancer thread's own body (`run_queue_rebalancer`),
    /// so the test fails if the loop stops waking the raised queue's holders.
    ///
    /// `lone_worker`: the plan of a one-thread run with no driver, whose lone
    /// worker never arms a parking bit (`arm_direct` is `false`). The
    /// rebalancer is a thread outside the plan, and it runs at one thread too
    /// (`queue_memory_total` set, scheduled path), so its wake must still reach
    /// that worker.
    #[rstest]
    #[case::two_workers(false)]
    #[case::lone_worker(true)]
    fn rebalancer_raise_wakes_the_holder(#[case] lone_worker: bool) {
        use crate::queues::{BoundedQueueHandle, ByteBoundedQueue, EdgeTracking, ItemQueue};
        use crate::runtime::wake_slot::{HolderSet, SlotGuard};
        // The rebalancer only needs `wake_holders` and worker 0 registered.
        let plan = if lone_worker {
            crate::runtime::wake::tests_support::plain_plan(1)
        } else {
            crate::runtime::wake::tests_support::directed_plan_with_workers(2).0
        };
        let full = Arc::new(ByteBoundedQueue::<Blob64>::new(64));
        // Above the rebalancer's 1 MiB per-queue floor, so it has room to give.
        let empty = Arc::new(ByteBoundedQueue::<Blob64>::new(16 << 20));
        for q in [&full, &empty] {
            q.enable_tracking(
                EdgeTracking { clock: None, holders: Some(HolderSet::new(plan.n_slots())) },
                crate::queues::SEALED,
            );
        }
        assert!(full.try_push(Blob64).is_ok());
        let (ready_tx, ready_rx) = std::sync::mpsc::channel::<()>();
        let full_h = Arc::clone(&full);
        let plan_h = Arc::clone(&plan);
        let holder = std::thread::spawn(move || {
            let _slot = SlotGuard::enter(0);
            assert!(full_h.try_push(Blob64).is_err());
            // The timer park's arm, as the worker loop runs it.
            assert_eq!(plan_h.arm_direct(0), !lone_worker, "a lone worker arms nothing");
            ready_tx.send(()).unwrap();
            let t = std::time::Instant::now();
            std::thread::park_timeout(std::time::Duration::from_secs(10));
            t.elapsed()
        });
        plan.register_worker(0, holder.thread().clone());
        ready_rx.recv().unwrap();
        let handles: Vec<Arc<dyn BoundedQueueHandle>> =
            vec![Arc::clone(&full) as _, Arc::clone(&empty) as _];
        let stop = Arc::new(StopSignal::default());
        let rebalancer = {
            let (stop, weak) = (Arc::clone(&stop), Arc::downgrade(&plan));
            std::thread::spawn(move || {
                run_queue_rebalancer(&stop, &handles, &["full", "empty"], &[None, None], &weak);
            })
        };
        let waited = holder.join().unwrap();
        stop.stop();
        rebalancer.join().unwrap();
        assert!(full.limit_bytes() > 64, "the full queue's limit rose");
        assert!(
            waited < std::time::Duration::from_secs(5),
            "the holder must be unparked by the raise, not its timer: {waited:?}"
        );
    }

    /// A step with a configurable profile, for the edge-tracking install tests:
    /// `out` is its single output branch (`None` for a sink).
    struct CfgStep<I, O> {
        name: &'static str,
        kind: StepKind,
        out: Option<(QueueSpec, BranchOrdering)>,
        _types: std::marker::PhantomData<fn(I) -> O>,
    }
    fn cfg<I, O>(
        name: &'static str,
        kind: StepKind,
        out: Option<(QueueSpec, BranchOrdering)>,
    ) -> CfgStep<I, O> {
        CfgStep { name, kind, out, _types: std::marker::PhantomData }
    }
    impl<I, O> Step for CfgStep<I, O>
    where
        I: Send + Sync + HeapSize + 'static,
        O: crate::outputs::StepOutputs + 'static,
    {
        type Input = I;
        type Outputs = O;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: self.name,
                kind: self.kind,
                sticky: false,
                output_queues: self.out.iter().map(|o| o.0).collect(),
                branch_ordering: self.out.iter().map(|o| o.1).collect(),
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
    }

    /// `Src(Detached d0) -CB-> Mid(Detached d0) -CB-> Par(Parallel)
    /// -CB ByOrdinal-> Det(Detached d1) -Unbounded-> Par2(Parallel)
    /// -Unbounded ByOrdinal-> Sink(Serial)`, as contexts and a wake plan at
    /// t2. `Src → Mid` is a same-thread holder-only edge, so "exactly the
    /// cross-thread ones are tracked" can tell a correct install from one that
    /// tracks every holder-only edge.
    fn holder_only_install_fixture()
    -> (crate::runtime::contexts::ChainContexts, Arc<crate::runtime::wake::WakePlan>, ChainGraph)
    {
        use crate::runtime::wake::{DriverIdx, WakePlan};
        use StepKind::{Detached as D, Parallel as P, Serial as S};
        const CB: QueueSpec = QueueSpec::CountBounded { capacity: 1 };
        let none = BranchOrdering::None;
        let by_ord = BranchOrdering::ByOrdinal;
        let steps: Vec<Box<dyn ErasedStep>> = vec![
            Box::new(TypedStep::new(cfg::<(), Single<u32>>("Src", D, Some((CB, none))))),
            Box::new(TypedStep::new(cfg::<u32, Single<u32>>("Mid", D, Some((CB, none))))),
            Box::new(TypedStep::new(cfg::<u32, Single<u32>>("Par", P, Some((CB, by_ord))))),
            Box::new(TypedStep::new(cfg::<u32, Single<u32>>(
                "Det",
                D,
                Some((QueueSpec::Unbounded, none)),
            ))),
            Box::new(TypedStep::new(cfg::<u32, Single<u32>>(
                "Par2",
                P,
                Some((QueueSpec::Unbounded, by_ord)),
            ))),
            Box::new(TypedStep::new(cfg::<u32, ()>("Sink", S, None))),
        ];
        let mut graph = ChainGraph::new();
        let ids: Vec<StepIdx> = ["Src", "Mid", "Par", "Det", "Par2", "Sink"]
            .iter()
            .enumerate()
            .map(|(i, n)| graph.register_step(n, usize::from(i != 5)))
            .collect();
        for w in ids.windows(2) {
            graph.wire(w[0], BranchIdx(0), w[1]);
        }
        let contexts =
            crate::runtime::build_chain_contexts(&steps, &graph, InstrumentationLevel::Off, false);
        let kinds: Vec<StepKind> = steps.iter().map(|s| s.kind()).collect();
        let (d0, d1) = (Some(DriverIdx(0)), Some(DriverIdx(1)));
        let plan = WakePlan::build(
            &graph,
            &kinds,
            &[None; 6],
            &[d0, d0, None, d1, None, None],
            &[],
            contexts.wake_edges(),
            Some(Arc::new(crate::runtime::event_count::PoolEventCount::new(2))),
            2,
        );
        (contexts, plan, graph)
    }

    /// Every worker the wake plan unparks directly (`WakeTarget::Worker`) idles
    /// on its timer, where that unpark reaches it: the timer-idle set is built
    /// from the same per-step pins the plan routes by. `Src` (driver 0) feeds
    /// `A` (Serial, pinned to worker 1), which feeds `B` (Exclusive, owned by
    /// worker 2), which feeds a Parallel sink.
    #[test]
    fn every_worker_the_plan_unparks_idles_on_its_timer() {
        use crate::runtime::wake::{DriverIdx, WakeEdges, WakePlan};
        let mut g = ChainGraph::new();
        let ids: Vec<StepIdx> = ["Src", "A", "B", "Sink"]
            .iter()
            .enumerate()
            .map(|(i, n)| g.register_step(n, usize::from(i != 3)))
            .collect();
        for w in ids.windows(2) {
            g.wire(w[0], BranchIdx(0), w[1]);
        }
        let pinned_worker = [None, Some(1), Some(2), None];
        let plan = WakePlan::build(
            &g,
            &[StepKind::Detached, StepKind::Serial, StepKind::Exclusive, StepKind::Parallel],
            &pinned_worker,
            &[Some(DriverIdx(0)), None, None, None],
            &[],
            WakeEdges::NONE,
            Some(Arc::new(crate::runtime::event_count::PoolEventCount::new(3))),
            3,
        );
        let idle = timer_idle_workers(&pinned_worker, &[None; 3], 3);
        let mut targets: Vec<usize> = plan.direct_worker_targets().collect();
        targets.sort_unstable();
        assert_eq!(targets, vec![1, 2], "Src → A and A → B are direct worker wakes");
        assert!(targets.iter().all(|&w| idle[w]), "{idle:?}");
        assert_eq!(idle, vec![false, true, true], "worker 0 is pinned to nothing");
    }

    /// With stats on, every byte-bounded edge gets a hold clock scoped to how
    /// its producer holds: per thread for a `Parallel` producer (one stamp per
    /// slot plus the shared one), per step for any other (one stamp).
    #[test]
    fn hold_clocks_are_per_thread_only_for_parallel_producers() {
        use StepKind::{Exclusive as E, Parallel as P};
        const BB: QueueSpec = QueueSpec::ByteBounded { limit_bytes: 1 << 20 };
        let none = BranchOrdering::None;
        let steps: Vec<Box<dyn ErasedStep>> = vec![
            Box::new(TypedStep::new(cfg::<(), Single<u32>>("Src", E, Some((BB, none))))),
            Box::new(TypedStep::new(cfg::<u32, Single<u32>>("Par", P, Some((BB, none))))),
            Box::new(TypedStep::new(cfg::<u32, ()>("Sink", E, None))),
        ];
        let mut graph = ChainGraph::new();
        let ids: Vec<StepIdx> = ["Src", "Par", "Sink"]
            .iter()
            .enumerate()
            .map(|(i, n)| graph.register_step(n, usize::from(i != 2)))
            .collect();
        for w in ids.windows(2) {
            graph.wire(w[0], BranchIdx(0), w[1]);
        }
        let contexts =
            crate::runtime::build_chain_contexts(&steps, &graph, InstrumentationLevel::Off, false);
        let kinds: Vec<StepKind> = steps.iter().map(|s| s.kind()).collect();
        let stats = Arc::new(PipelineStats::new(vec!["Src", "Par", "Sink"]));
        // The standalone plan tracks no edge, so only the hold clocks go in.
        let standalone = crate::runtime::wake::WakePlan::standalone();
        install_edge_tracking(&standalone, &contexts, &kinds, Some(&stats), 4);
        let stamps: Vec<(usize, Option<usize>)> = contexts
            .bounded_queues
            .iter()
            .map(|q| (q.producer_step.0, q.handle.hold_clock_stamps()))
            .collect();
        assert_eq!(stamps, vec![(0, Some(1)), (1, Some(5))], "Src per step, Par per thread");
    }

    /// The install follows the plan: holder-only edges the plan reverse-wakes
    /// get a holder set, the same-thread one does not, a direct unbounded edge
    /// and the two ordered edges (count-bounded `Par → Det`, unbounded
    /// `Par2 → Sink`, which never refuse) are in neither registry, and the
    /// standalone plan over the same contexts tracks nothing.
    #[test]
    fn install_edge_tracking_follows_the_plan() {
        let (contexts, plan, _graph) = holder_only_install_fixture();
        let keys: Vec<(usize, usize)> =
            contexts.holder_only_queues.iter().map(|q| (q.producer_step.0, q.branch.0)).collect();
        assert_eq!(keys, vec![(0, 0), (1, 0)], "only the direct count-bounded edges can refuse");
        assert_eq!(contexts.ordered_gates.len(), 2, "the ordered edges have admission gates");
        assert!(contexts.bounded_queues.is_empty());
        install_edge_tracking(&plan, &contexts, &[], None, plan.n_slots());
        let tracked: Vec<bool> =
            contexts.holder_only_queues.iter().map(|q| q.handle.is_tracked()).collect();
        assert_eq!(tracked, vec![false, true], "Src → Mid is same-driver");
        assert!(plan.reverse_edges_are_tracked());

        let (standalone_contexts, _, _) = holder_only_install_fixture();
        let standalone = crate::runtime::wake::WakePlan::standalone();
        install_edge_tracking(&standalone, &standalone_contexts, &[], None, 4);
        assert!(
            standalone_contexts.holder_only_queues.iter().all(|q| !q.handle.is_tracked()),
            "the standalone plan installs no holder set"
        );
    }

    /// `reverse_edges_are_tracked` is what `Pipeline::run`'s post-install
    /// assertion reads: false while a reverse edge's queue has no holder set.
    #[test]
    fn reverse_edge_on_an_untracked_queue_is_detected() {
        let (contexts, plan, _graph) = holder_only_install_fixture();
        assert!(!plan.reverse_edges_are_tracked(), "nothing installed yet");
        install_edge_tracking(&plan, &contexts, &[], None, plan.n_slots());
        assert!(plan.reverse_edges_are_tracked());
    }

    /// `gated_edges_are_tracked` is what `Pipeline::run`'s post-install gate
    /// assertion reads: false while a gated branch's queue has no holder set,
    /// including when the queue's tracking was already installed elsewhere
    /// with no holder set (the `OnceLock` keeps that first install), which
    /// would freeze its push counter and gate every forward wake off.
    #[test]
    fn gated_edge_on_an_untracked_queue_is_detected() {
        use crate::runtime::wake::{DriverIdx, WakePlan};
        use StepKind::{Detached as D, Exclusive as E, Parallel as P};
        const BB: QueueSpec = QueueSpec::ByteBounded { limit_bytes: 1 << 20 };
        let none = BranchOrdering::None;
        let fixture = || {
            let steps: Vec<Box<dyn ErasedStep>> = vec![
                Box::new(TypedStep::new(cfg::<(), Single<u32>>("Src", D, Some((BB, none))))),
                Box::new(TypedStep::new(cfg::<u32, Single<u32>>("Par", P, Some((BB, none))))),
                Box::new(TypedStep::new(cfg::<u32, ()>("Sink", E, None))),
            ];
            let mut graph = ChainGraph::new();
            let ids: Vec<StepIdx> = ["Src", "Par", "Sink"]
                .iter()
                .enumerate()
                .map(|(i, n)| graph.register_step(n, usize::from(i != 2)))
                .collect();
            for w in ids.windows(2) {
                graph.wire(w[0], BranchIdx(0), w[1]);
            }
            let contexts = crate::runtime::build_chain_contexts(
                &steps,
                &graph,
                InstrumentationLevel::Off,
                false,
            );
            let kinds: Vec<StepKind> = steps.iter().map(|s| s.kind()).collect();
            let plan = WakePlan::build(
                &graph,
                &kinds,
                &[None; 3],
                &[Some(DriverIdx(0)), None, None],
                &[],
                contexts.wake_edges(),
                Some(Arc::new(crate::runtime::event_count::PoolEventCount::new(2))),
                2,
            );
            (contexts, plan, kinds)
        };
        let (contexts, plan, kinds) = fixture();
        assert!(plan.is_gated(StepIdx(0)), "fixture: Src's byte-bounded branch is gated");
        assert!(!plan.gated_edges_are_tracked(), "nothing installed yet");
        install_edge_tracking(&plan, &contexts, &kinds, None, plan.n_slots());
        assert!(plan.gated_edges_are_tracked());

        // A first install with a hold clock but no holder set wins the OnceLock.
        let (contexts, plan, kinds) = fixture();
        let stats = Arc::new(PipelineStats::new(vec!["Src", "Par", "Sink"]));
        install_edge_tracking(&WakePlan::standalone(), &contexts, &kinds, Some(&stats), 4);
        install_edge_tracking(&plan, &contexts, &kinds, None, plan.n_slots());
        assert!(!plan.gated_edges_are_tracked(), "a holder-less first install is caught");
    }

    #[derive(Clone)]
    struct StubSinkU32;
    impl Step for StubSinkU32 {
        type Input = u32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "SinkU32",
                kind: StepKind::Exclusive,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
    }

    #[derive(Clone)]
    struct StubSinkString;
    impl Step for StubSinkString {
        type Input = String;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "SinkString",
                kind: StepKind::Exclusive,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
    }

    // ───── Tests ─────

    #[test]
    fn empty_builder_returns_empty_error() {
        let builder = PipelineBuilder::new();
        assert!(matches!(builder.build(), Err(BuildError::Empty)));
    }

    #[test]
    fn unwired_source_returns_unwired_output() {
        let builder = PipelineBuilder::new();
        let _chain = builder.chain(StubSource);
        let result = builder.build();
        assert!(matches!(result, Err(BuildError::UnwiredOutput { step: "Source", branch: "0" })));
    }

    /// Sources register with `input_arity = 0`, matching the contract
    /// `ChainGraph::register_step_with_input_arity` documents. A source's input
    /// is implicit, so the graph must have no slot to wire an edge into.
    #[rstest]
    #[case::chain(false)]
    #[case::append_source(true)]
    fn sources_register_with_zero_input_arity(#[case] via_append_source: bool) {
        let builder = PipelineBuilder::new();
        let source = if via_append_source {
            builder.append_source(StubSource).0
        } else {
            let chain = builder.chain(StubSource);
            // `Chain` does not expose its `StepIdx`; the source is step 0.
            drop(chain);
            StepIdx(0)
        };
        assert_eq!(
            builder.inner.borrow().graph.input_arity(source),
            0,
            "a source's input is implicit — it must have no input slot"
        );
    }

    /// Wiring a producer into a source is rejected at build time.
    ///
    /// Arity 0 makes `wire_to_slot` panic for a source registered through
    /// `PipelineBuilder::{chain, append_source}`, but a source appended as a
    /// *consumer* goes through `Chain::chain`, which registers every consumer
    /// with arity 1 — so the wire succeeds and only `build()` can catch it.
    /// Without the check the chain builds clean, `build_chain_contexts_inner`
    /// hands the second source a dummy unit input handle because `is_source()`
    /// is true, and `StubSource`'s output is silently discarded.
    #[test]
    fn build_rejects_a_producer_wired_into_a_source() {
        /// Emits `()`, so its `Chain<Single<()>>` type-checks against any
        /// `Step<Input = ()>` — i.e. against another source.
        #[derive(Clone)]
        struct UnitSource;
        impl Step for UnitSource {
            type Input = ();
            type Outputs = Single<()>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "UnitSource",
                    kind: StepKind::Serial,
                    sticky: false,
                    output_queues: vec![QueueSpec::CountBounded { capacity: 4 }],
                    branch_ordering: vec![BranchOrdering::None],
                }
            }
            fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                Ok(StepOutcome::NoProgress)
            }
        }

        let builder = PipelineBuilder::new();
        // `StubSource: Step<Input = ()>` — accepted here purely because
        // `HeapSize for ()` exists, not because the wiring is meaningful.
        builder.chain(UnitSource).chain(StubSource).chain(StubSinkU32).into_sink_marker();

        assert!(
            matches!(
                builder.build(),
                Err(BuildError::WiredIntoSource { step: "Source", producer: "UnitSource" })
            ),
            "a producer wired into a source must be a build error, not silent data loss"
        );
    }

    #[test]
    fn source_to_transform_unwired_at_transform_returns_unwired() {
        let builder = PipelineBuilder::new();
        let _chain = builder.chain(StubSource).chain(StubTransform);
        let result = builder.build();
        assert!(matches!(
            result,
            Err(BuildError::UnwiredOutput { step: "Transform", branch: "0" })
        ));
    }

    #[test]
    fn fully_wired_source_to_sink_succeeds() {
        let builder = PipelineBuilder::new();
        builder.chain(StubSource).chain(StubSinkU32).into_sink_marker();
        let result = builder.build();
        assert!(result.is_ok());
        let pipeline = result.unwrap();
        assert_eq!(pipeline.graph.n_steps(), 2);
    }

    #[test]
    fn unwired_fanout_branch_is_detected() {
        let builder = PipelineBuilder::new();
        let after_fanout = builder.chain(StubSource).chain(StubTransform).chain(StubFanOut2);
        let multi = after_fanout.into_multi();
        // Wire branch 0 to a sink, drop branch 1 (unwired).
        multi.b0.chain(StubSinkU32).into_sink_marker();
        drop(multi.b1);

        let result = builder.build();
        assert!(matches!(result, Err(BuildError::UnwiredOutput { step: "FanOut2", branch: "1" })));
    }

    #[test]
    fn fanout_with_both_branches_wired_succeeds() {
        let builder = PipelineBuilder::new();
        let after_fanout = builder.chain(StubSource).chain(StubTransform).chain(StubFanOut2);
        let multi = after_fanout.into_multi();
        multi.b0.chain(StubSinkU32).into_sink_marker();
        multi.b1.chain(StubSinkString).into_sink_marker();

        let result = builder.build();
        assert!(result.is_ok());
        let pipeline = result.unwrap();
        assert_eq!(pipeline.graph.n_steps(), 5);
    }

    #[test]
    fn pipeline_config_default_uses_available_parallelism() {
        let cfg = PipelineConfig::default();
        assert!(cfg.threads >= 1);
    }

    #[derive(Clone)]
    struct StubFanOut3;
    impl Step for StubFanOut3 {
        type Input = u64;
        type Outputs = (u32, String, u64);
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "FanOut3",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::CountBounded { capacity: 8 }; 3],
                branch_ordering: vec![BranchOrdering::None; 3],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    #[derive(Clone)]
    struct StubFanOut4;
    impl Step for StubFanOut4 {
        type Input = u64;
        type Outputs = (u32, String, u64, u32);
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "FanOut4",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::CountBounded { capacity: 8 }; 4],
                branch_ordering: vec![BranchOrdering::None; 4],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    #[derive(Clone)]
    struct StubSinkU64;
    impl Step for StubSinkU64 {
        type Input = u64;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "SinkU64",
                kind: StepKind::Exclusive,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
    }

    /// `into_multi` must hand back one `Chain` per declared branch, each
    /// pinned to its own `BranchIdx`. If two sub-chains shared a branch index
    /// the builder would report a phantom unwired branch even though the
    /// caller wired every one — so wiring all of them must build cleanly.
    #[test]
    fn into_multi_3_exposes_one_chain_per_branch() {
        let builder = PipelineBuilder::new();
        let multi = builder.chain(StubSource).chain(StubTransform).chain(StubFanOut3).into_multi();
        multi.b0.chain(StubSinkU32).into_sink_marker();
        multi.b1.chain(StubSinkString).into_sink_marker();
        multi.b2.chain(StubSinkU64).into_sink_marker();

        let pipeline = builder.build().expect("all three branches wired");
        assert_eq!(pipeline.graph.n_steps(), 6, "source + transform + fanout + 3 sinks");
    }

    /// The 3-branch counterpart of `unwired_fanout_branch_is_detected`: the
    /// dropped branch must be named by index, proving `into_multi` gave branch
    /// 2 its own identity rather than aliasing an earlier one.
    #[test]
    fn into_multi_3_reports_the_branch_left_unwired() {
        let builder = PipelineBuilder::new();
        let multi = builder.chain(StubSource).chain(StubTransform).chain(StubFanOut3).into_multi();
        multi.b0.chain(StubSinkU32).into_sink_marker();
        multi.b1.chain(StubSinkString).into_sink_marker();
        drop(multi.b2);

        assert!(matches!(
            builder.build(),
            Err(BuildError::UnwiredOutput { step: "FanOut3", branch: "2" })
        ));
    }

    #[test]
    fn into_multi_4_exposes_one_chain_per_branch() {
        let builder = PipelineBuilder::new();
        let multi = builder.chain(StubSource).chain(StubTransform).chain(StubFanOut4).into_multi();
        multi.b0.chain(StubSinkU32).into_sink_marker();
        multi.b1.chain(StubSinkString).into_sink_marker();
        multi.b2.chain(StubSinkU64).into_sink_marker();
        multi.b3.chain(StubSinkU32).into_sink_marker();

        let pipeline = builder.build().expect("all four branches wired");
        assert_eq!(pipeline.graph.n_steps(), 7, "source + transform + fanout + 4 sinks");
    }

    #[test]
    fn into_multi_4_reports_the_branch_left_unwired() {
        let builder = PipelineBuilder::new();
        let multi = builder.chain(StubSource).chain(StubTransform).chain(StubFanOut4).into_multi();
        multi.b0.chain(StubSinkU32).into_sink_marker();
        multi.b1.chain(StubSinkString).into_sink_marker();
        multi.b2.chain(StubSinkU64).into_sink_marker();
        drop(multi.b3);

        assert!(matches!(
            builder.build(),
            Err(BuildError::UnwiredOutput { step: "FanOut4", branch: "3" })
        ));
    }

    #[derive(Clone, Copy)]
    struct Ord32 {
        ordinal: u64,
    }
    impl crate::item::HeapSize for Ord32 {}
    impl crate::item::Ordered for Ord32 {
        fn ordinal(&self) -> u64 {
            self.ordinal
        }
    }

    #[derive(Clone)]
    struct OrderedSource;
    impl Step for OrderedSource {
        type Input = ();
        type Outputs = crate::outputs::OrderedBytesTuple2<Ord32, Ord32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "OrderedSource",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1024 }; 2],
                branch_ordering: vec![BranchOrdering::ByItemOrdinal; 2],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::Finished)
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    #[derive(Clone)]
    struct OrderedSink;
    impl Step for OrderedSink {
        type Input = Ord32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "OrderedSink",
                kind: StepKind::Exclusive,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
    }

    /// The ordered + byte-bounded 2-way fan-out — the shape real BAM source
    /// chains produce — is the one `into_multi` variant with no coverage. Its
    /// sub-chains are `Chain<OrderedBytesSingle<_>>`, not `Chain<Single<_>>`,
    /// so a branch mix-up would surface as a type error at the call site; what
    /// this pins is that both branches are exposed and separately wireable.
    #[test]
    fn into_multi_ordered_bytes_2_exposes_one_chain_per_branch() {
        let builder = PipelineBuilder::new();
        let multi = builder.chain(OrderedSource).into_multi();
        let _: &Chain<'_, crate::outputs::OrderedBytesSingle<Ord32>> = &multi.b0;
        multi.b0.chain(OrderedSink).into_sink_marker();
        multi.b1.chain(OrderedSink).into_sink_marker();

        let pipeline = builder.build().expect("both ordered branches wired");
        assert_eq!(pipeline.graph.n_steps(), 3, "source + 2 sinks");
    }

    /// The unwired branch is reported BY INDEX, so the two sub-chains are
    /// distinct edges rather than two views of branch 0.
    #[test]
    fn into_multi_ordered_bytes_2_reports_the_branch_left_unwired() {
        let builder = PipelineBuilder::new();
        let multi = builder.chain(OrderedSource).into_multi();
        multi.b0.chain(OrderedSink).into_sink_marker();
        drop(multi.b1);

        assert!(matches!(
            builder.build(),
            Err(BuildError::UnwiredOutput { step: "OrderedSource", branch: "1" })
        ));
    }

    #[derive(Clone)]
    struct OrderedSource3;
    impl Step for OrderedSource3 {
        type Input = ();
        type Outputs = crate::outputs::OrderedBytesTuple3<Ord32, Ord32, Ord32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "OrderedSource3",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1024 }; 3],
                branch_ordering: vec![BranchOrdering::ByItemOrdinal; 3],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::Finished)
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    /// The 3-way counterpart of `into_multi_ordered_bytes_2_exposes_one_chain_per_branch`:
    /// all three ordered + byte-bounded branches are exposed as
    /// `Chain<OrderedBytesSingle<_>>` and separately wireable.
    #[test]
    fn into_multi_ordered_bytes_3_exposes_one_chain_per_branch() {
        let builder = PipelineBuilder::new();
        let multi = builder.chain(OrderedSource3).into_multi();
        let _: &Chain<'_, crate::outputs::OrderedBytesSingle<Ord32>> = &multi.b0;
        multi.b0.chain(OrderedSink).into_sink_marker();
        multi.b1.chain(OrderedSink).into_sink_marker();
        multi.b2.chain(OrderedSink).into_sink_marker();

        let pipeline = builder.build().expect("all three ordered branches wired");
        assert_eq!(pipeline.graph.n_steps(), 4, "source + 3 sinks");
    }

    /// The 3-way counterpart of `into_multi_ordered_bytes_2_reports_the_branch_left_unwired`:
    /// the dropped branch is reported BY INDEX, proving `b2` is a distinct edge
    /// rather than an alias of `b0`/`b1`.
    #[test]
    fn into_multi_ordered_bytes_3_reports_the_branch_left_unwired() {
        let builder = PipelineBuilder::new();
        let multi = builder.chain(OrderedSource3).into_multi();
        multi.b0.chain(OrderedSink).into_sink_marker();
        multi.b1.chain(OrderedSink).into_sink_marker();
        drop(multi.b2);

        assert!(matches!(
            builder.build(),
            Err(BuildError::UnwiredOutput { step: "OrderedSource3", branch: "2" })
        ));
    }

    // Each case pins one `BuildError` variant's rendering, so a failure names
    // the variant whose message drifted rather than a combined assert.
    #[rstest]
    #[case::empty(BuildError::Empty, "pipeline has no steps")]
    #[case::unwired(
        BuildError::UnwiredOutput { step: "FanOut2", branch: "1" },
        "step \"FanOut2\" has unwired output branch \"1\""
    )]
    fn build_error_displays_actionably(#[case] err: BuildError, #[case] expected: &str) {
        assert_eq!(err.to_string(), expected);
    }

    /// A read of one `PipelineConfig` field, so each setter case can name the
    /// field it targets and assert on a comparable value.
    #[derive(Debug, PartialEq, Eq)]
    enum ConfigProbe {
        DeadlockTimeout(u64),
        StatsPresent(bool),
        QueueMemoryTotal(Option<u64>),
        Instrumentation(InstrumentationLevel),
        SchedulerName(&'static str),
    }

    impl ConfigProbe {
        /// Read the same field this probe names out of `cfg`.
        fn read_from(&self, cfg: &PipelineConfig) -> Self {
            match self {
                Self::DeadlockTimeout(_) => Self::DeadlockTimeout(cfg.deadlock_timeout_secs),
                Self::StatsPresent(_) => Self::StatsPresent(cfg.stats.is_some()),
                Self::QueueMemoryTotal(_) => Self::QueueMemoryTotal(cfg.queue_memory_total),
                Self::Instrumentation(_) => Self::Instrumentation(cfg.instrumentation),
                Self::SchedulerName(_) => Self::SchedulerName(cfg.scheduler.name()),
            }
        }
    }

    /// The builder-style setters are the only way a caller configures a
    /// `PipelineConfig`. Each case applies one setter and asserts two things:
    /// the field it targets took the new value, and a field it does NOT target
    /// is still at its default — a copy-paste slip that assigned the wrong field
    /// would silently disable instrumentation or the deadlock monitor.
    ///
    /// `scheduler` is a trait object, so its case asserts the observable
    /// `name()` rather than allocation identity: pointer inequality would pass
    /// even if the setter stored the wrong scheduler.
    #[rstest]
    #[case::with_deadlock_timeout(
        &|c: PipelineConfig| c.with_deadlock_timeout(30),
        ConfigProbe::DeadlockTimeout(30),
        ConfigProbe::StatsPresent(false)
    )]
    #[case::with_stats(
        &|c: PipelineConfig| c.with_stats(Arc::new(PipelineStats::new(vec!["Source"]))),
        ConfigProbe::StatsPresent(true),
        ConfigProbe::DeadlockTimeout(0)
    )]
    #[case::with_queue_memory_total_some(
        &|c: PipelineConfig| c.with_queue_memory_total(Some(64 * 1024 * 1024)),
        ConfigProbe::QueueMemoryTotal(Some(64 * 1024 * 1024)),
        ConfigProbe::StatsPresent(false)
    )]
    // `None` is the documented "keep per-step static limits, rebalancer off"
    // value, so it must round-trip as None rather than be treated as unset.
    #[case::with_queue_memory_total_none(
        &|c: PipelineConfig| c.with_queue_memory_total(None),
        ConfigProbe::QueueMemoryTotal(None),
        ConfigProbe::StatsPresent(false)
    )]
    #[case::with_instrumentation(
        &|c: PipelineConfig| c.with_instrumentation(InstrumentationLevel::Deep),
        ConfigProbe::Instrumentation(InstrumentationLevel::Deep),
        ConfigProbe::DeadlockTimeout(0)
    )]
    #[case::with_scheduler(
        &|c: PipelineConfig| c.with_scheduler(Arc::new(crate::runtime::DrainFirstScheduler)),
        ConfigProbe::SchedulerName("drain-first"),
        ConfigProbe::Instrumentation(InstrumentationLevel::Off)
    )]
    fn pipeline_config_setter_sets_only_its_own_field(
        #[case] apply: &dyn Fn(PipelineConfig) -> PipelineConfig,
        #[case] expected: ConfigProbe,
        #[case] untouched: ConfigProbe,
    ) {
        let defaults = PipelineConfig::default();
        assert_eq!(
            untouched.read_from(&defaults),
            untouched,
            "the case's `untouched` probe must state the actual default"
        );

        let cfg = apply(PipelineConfig::default());
        assert_eq!(expected.read_from(&cfg), expected, "setter set its own field");
        assert_eq!(untouched.read_from(&cfg), untouched, "setter left the other field alone");
    }

    /// The default scheduler must stay upstream-first; `with_scheduler`'s case
    /// above is only meaningful against a known baseline.
    #[test]
    fn default_scheduler_walks_chain_order() {
        let cfg = PipelineConfig::default();
        assert_eq!(cfg.scheduler.name(), "chain-order");
        assert_eq!(cfg.scheduler.walk(), crate::runtime::WalkDirection::Forward);
    }

    /// `append_source` / `append_step` are the type-erased assembly API the
    /// parent crate's `ChainBuilder` drives across method-boundary calls, where
    /// the fluent `chain` API cannot be used because the chain type changes at
    /// every step. Wiring by returned `(StepIdx, BranchIdx)` must produce the
    /// same graph the fluent API does.
    #[test]
    fn append_source_and_append_step_build_the_same_graph_as_chaining() {
        let builder = PipelineBuilder::new();
        let src = builder.append_source(StubSource);
        let mid = builder.append_step(StubTransform, src);
        let _sink = builder.append_step(StubSinkU64, mid);

        let pipeline = builder.build().expect("every branch wired by index");
        assert_eq!(pipeline.graph.n_steps(), 3);
    }

    #[test]
    fn append_step_leaves_an_unwired_branch_detectable() {
        // Appending a fan-out and wiring only one of its branches must still be
        // caught by `build`, exactly as with the fluent API.
        let builder = PipelineBuilder::new();
        let src = builder.append_source(StubSource);
        let mid = builder.append_step(StubTransform, src);
        let fanout = builder.append_step(StubFanOut2, mid);
        let _sink = builder.append_step(StubSinkU32, fanout);

        assert!(matches!(
            builder.build(),
            Err(BuildError::UnwiredOutput { step: "FanOut2", branch: "1" })
        ));
    }

    #[derive(Clone)]
    struct StubJoin;
    impl crate::step::Step2 for StubJoin {
        type InputA = u32;
        type InputB = String;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "Join",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(
            &mut self,
            _ctx: &mut crate::step::StepCtx2<'_, Self>,
        ) -> io::Result<StepOutcome> {
            Ok(StepOutcome::NoProgress)
        }
    }

    /// `append_step2` must consume BOTH upstream branches — one into input slot
    /// 0 and one into slot 1. If it wired only one, `build` would report the
    /// other as unwired.
    #[test]
    fn append_step2_consumes_both_upstream_branches() {
        let builder = PipelineBuilder::new();
        let src = builder.append_source(StubSource);
        let mid = builder.append_step(StubTransform, src);
        let fanout = builder.append_step(StubFanOut2, mid);
        let branch_b = (fanout.0, BranchIdx(1));
        let _join = builder.append_step2(StubJoin, fanout, branch_b);

        let pipeline = builder.build().expect("both fan-out branches consumed by the join");
        assert_eq!(pipeline.graph.n_steps(), 4, "source + transform + fanout + join");
    }

    #[test]
    fn dag_renders_chain_shape() {
        let builder = PipelineBuilder::new();
        builder.chain(StubSource).chain(StubSinkU32).into_sink_marker();
        let pipeline = builder.build().unwrap();
        let dag = pipeline.dag();
        // Verify shape rendering — names and (sink) marker.
        assert!(dag.contains("Source"), "DAG missing source name: {dag}");
        assert!(dag.contains("SinkU32"), "DAG missing sink name: {dag}");
        assert!(dag.contains("(sink)"), "DAG missing sink marker: {dag}");
        assert!(dag.contains("→ SinkU32"), "DAG missing source→sink wiring: {dag}");
    }

    /// A step that reports a `step_cap()` renders it on its DAG line; one that
    /// does not shows no `cap=` token.
    #[test]
    fn dag_renders_phase_cap_on_capped_steps() {
        use crate::admission::PhaseCap;

        // Mirrors `StubTransform` (u32 → u32 so it sits between `StubSource`
        // and `StubSinkU32`); the pipeline is only built, never run.
        struct CappedTransform(std::sync::Arc<PhaseCap>);
        impl Step for CappedTransform {
            type Input = u32;
            type Outputs = Single<u32>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "CappedTransform",
                    kind: StepKind::Parallel,
                    sticky: false,
                    output_queues: vec![QueueSpec::Unbounded],
                    branch_ordering: vec![BranchOrdering::None],
                }
            }
            fn step_cap(&self) -> Option<crate::StepCapRef<'_>> {
                Some(crate::StepCapRef::Fixed(&self.0))
            }
            fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                Ok(StepOutcome::NoProgress)
            }
            fn new_worker_copy(&self) -> Self {
                Self(std::sync::Arc::clone(&self.0))
            }
        }

        let cap = PhaseCap::new("sort-phase1", 4);
        let builder = PipelineBuilder::new();
        builder.chain(StubSource).chain(CappedTransform(cap)).chain(StubSinkU32).into_sink_marker();
        let pipeline = builder.build().unwrap();
        let dag = pipeline.dag();
        // Step header lines carry `branches=`; branch lines (`.0: ... → Consumer`)
        // also name the consumer, so match on the header only.
        let capped = dag
            .lines()
            .find(|l| l.contains("CappedTransform") && l.contains("branches="))
            .expect("step line");
        assert!(capped.contains("cap=sort-phase1(4)"), "missing cap token: {capped}");
        let source = dag
            .lines()
            .find(|l| l.contains("Source") && l.contains("branches="))
            .expect("source line");
        assert!(!source.contains("cap="), "uncapped step must not render a cap token: {source}");
    }

    /// A phased step renders its label once, with both arms, and run start binds
    /// both arms. Catches: `dag_at` reading `phase_cap()` (active arm only), and
    /// the bind loop skipping the inactive arm. Mirrors
    /// `dag_renders_phase_cap_on_capped_steps` (`StubSource` finishes at once).
    #[test]
    fn dag_renders_and_run_binds_both_arms_of_a_phased_cap() {
        use crate::admission::{CapPhase, PhaseCap, PhasedCap, StepCap};
        struct PhasedTransform(StepCap);
        impl Step for PhasedTransform {
            type Input = u32;
            type Outputs = Single<u32>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "PhasedTransform",
                    kind: StepKind::Serial,
                    sticky: false,
                    output_queues: vec![QueueSpec::Unbounded],
                    branch_ordering: vec![BranchOrdering::None],
                }
            }
            fn step_cap(&self) -> Option<crate::StepCapRef<'_>> {
                Some(self.0.view())
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                Ok(if ctx.input.is_drained() {
                    StepOutcome::Finished
                } else {
                    StepOutcome::NoProgress
                })
            }
        }
        // `StubSinkU32` never finishes, so the run needs a sink that does.
        struct DrainingSink;
        impl Step for DrainingSink {
            type Input = u32;
            type Outputs = ();
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "DrainingSink",
                    kind: StepKind::Exclusive,
                    sticky: false,
                    output_queues: vec![],
                    branch_ordering: vec![],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                Ok(if ctx.input.is_drained() {
                    StepOutcome::Finished
                } else {
                    StepOutcome::NoProgress
                })
            }
        }
        let c1 = PhaseCap::new("sort-phase1", 2);
        let c2 = PhaseCap::new("sort-phase2", 8);
        let phased =
            PhasedCap::new(Some(std::sync::Arc::clone(&c1)), Some(std::sync::Arc::clone(&c2)))
                .unwrap();
        assert_eq!(phased.phase(), CapPhase::One);
        let builder = PipelineBuilder::new();
        builder
            .chain(StubSource)
            .chain(PhasedTransform(StepCap::Phased(phased)))
            .chain(DrainingSink)
            .into_sink_marker();
        let pipeline = builder.build().unwrap();
        let dag = pipeline.dag();
        let line = dag
            .lines()
            .find(|l| l.contains("PhasedTransform") && l.contains("branches="))
            .expect("step line");
        assert!(line.contains("cap=phased(sort-phase1(2)→sort-phase2(8))"), "{line}");
        let listed: Vec<*const PhaseCap> =
            pipeline.phase_caps().iter().map(|(_, c)| std::ptr::from_ref(*c)).collect();
        assert_eq!(
            listed,
            [std::sync::Arc::as_ptr(&c1), std::sync::Arc::as_ptr(&c2)],
            "both arms, phase order"
        );
        pipeline.run(PipelineConfig { threads: 1, ..Default::default() }).unwrap();
        assert_eq!(
            (c1.binds_for_test(), c2.binds_for_test()),
            (1, 1),
            "both arms bound at run start, once"
        );
    }

    #[test]
    fn dag_renders_effective_collapsed_ordering_for_serial_exclusive() {
        // `StubSource` is `Exclusive` and declares `BranchOrdering::ByOrdinal`,
        // but `build_output_set` collapses that to `None` (no reorder stage) for
        // single-input Serial/Exclusive producers. `dag()` must render the
        // *effective* ordering so the diagnostic matches the transport actually
        // built — it must not print the un-collapsed declared `ByOrdinal`.
        let builder = PipelineBuilder::new();
        builder.chain(StubSource).chain(StubSinkU32).into_sink_marker();
        let pipeline = builder.build().unwrap();
        let dag = pipeline.dag();
        // The source's output branch line is `.0: <queue> <ordering> → SinkU32`.
        let source_branch_line = dag
            .lines()
            .find(|l| l.contains("→ SinkU32"))
            .expect("DAG must have the source→sink branch line");
        assert!(
            source_branch_line.contains("None"),
            "DAG must render the collapsed (effective) ordering `None`: {source_branch_line}"
        );
        assert!(
            !source_branch_line.contains("ByOrdinal"),
            "DAG must NOT render the un-collapsed declared `ByOrdinal`: {source_branch_line}"
        );
    }

    // ─────────────────────────────────────────────────────────────────────
    // Pipeline::run smoke tests
    // ─────────────────────────────────────────────────────────────────────

    use std::sync::atomic::{AtomicU32, Ordering as AtomicOrd};

    use crate::signal::PipelineError;

    /// Source emitting `remaining` items via a shared atomic counter; safe
    /// for both single-worker and multi-worker `Parallel` execution.
    ///
    /// Uses an `Unbounded` output queue so the test never hits backpressure
    /// (which would require the source to use the `HeldSlot<Unpushed<T>>`
    /// retry pattern — exercised in the bigger end-to-end smoke test below).
    #[derive(Clone)]
    struct SharedCountingSource {
        remaining: Arc<AtomicU32>,
    }
    impl Step for SharedCountingSource {
        type Input = ();
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "SharedSource",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::Unbounded],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            let n = self.remaining.load(AtomicOrd::Acquire);
            if n == 0 {
                return Ok(StepOutcome::Finished);
            }
            // CAS down to claim this item; only push on successful claim.
            if self
                .remaining
                .compare_exchange(n, n - 1, AtomicOrd::AcqRel, AtomicOrd::Acquire)
                .is_ok()
            {
                ctx.outputs.push(n).map_err(|_| {
                    std::io::Error::other("Unbounded queue rejected push (impossible)")
                })?;
                Ok(StepOutcome::Progress)
            } else {
                Ok(StepOutcome::NoProgress)
            }
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    /// Byte-bounded variant of [`SharedCountingSource`]. Identical claim/push
    /// logic but declares a `ByteBounded` output transport so it is
    /// monitor-visible — required by any test that arms the deadlock monitor
    /// (`deadlock_timeout_secs > 0` + stats), which requires every output edge
    /// to be `ByteBounded` (see `ensure_monitor_visible_transports`) before
    /// workers spawn. Using the `Unbounded` source there would fail the run with
    /// `PipelineError::MonitorBlindTransport` before the worker-panic path is
    /// ever reached.
    #[derive(Clone)]
    struct SharedCountingSourceByteBounded {
        remaining: Arc<AtomicU32>,
        /// A value claimed from `remaining` but not yet accepted by the output
        /// (the byte-bounded push hit backpressure). Held per-worker and retried
        /// on a later tick so the exact ordinal survives — rolling `remaining`
        /// back instead would let a peer re-claim the count and drop/duplicate an
        /// ordinal under contention.
        pending: Option<u32>,
    }
    impl Step for SharedCountingSourceByteBounded {
        type Input = ();
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "SharedSourceByteBounded",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 20 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            // First flush any value claimed on a prior tick whose push was
            // rejected by backpressure. Retrying the exact held ordinal (rather
            // than rolling `remaining` back) keeps the emitted set a clean
            // permutation of `1..=N` even under contention.
            if let Some(n) = self.pending {
                return if ctx.outputs.push(n).is_ok() {
                    self.pending = None;
                    Ok(StepOutcome::Progress)
                } else {
                    Ok(StepOutcome::NoProgress)
                };
            }
            let n = self.remaining.load(AtomicOrd::Acquire);
            if n == 0 {
                return Ok(StepOutcome::Finished);
            }
            if self
                .remaining
                .compare_exchange(n, n - 1, AtomicOrd::AcqRel, AtomicOrd::Acquire)
                .is_ok()
            {
                // Byte-bounded push can hit backpressure; hold the claimed
                // ordinal and retry it on a later tick. Holding a claimed item
                // counts as progress per the `StepOutcome` contract ("pushed or
                // held an item" — see `step.rs`) and matches the production
                // held-slot source (`sort::merge`), so the scheduler's deadlock
                // accounting sees the claim as forward motion rather than a stall.
                if ctx.outputs.push(n).is_ok() {
                    Ok(StepOutcome::Progress)
                } else {
                    self.pending = Some(n);
                    Ok(StepOutcome::Progress)
                }
            } else {
                Ok(StepOutcome::NoProgress)
            }
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    /// Sink that pops and counts.
    #[derive(Clone)]
    struct ParallelCountingSink {
        received: Arc<AtomicU32>,
        /// Every value popped, so a test can assert record *identity* and not
        /// just the count — a framework bug that duplicates one item and drops
        /// another keeps the count at N. Shared across worker copies.
        seen: Arc<parking_lot::Mutex<Vec<u32>>>,
    }
    impl ParallelCountingSink {
        fn new(received: &Arc<AtomicU32>) -> Self {
            Self {
                received: Arc::clone(received),
                seen: Arc::new(parking_lot::Mutex::new(Vec::new())),
            }
        }
    }
    impl Step for ParallelCountingSink {
        type Input = u32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "ParallelSink",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            match ctx.input.pop() {
                Some(v) => {
                    self.seen.lock().push(v);
                    self.received.fetch_add(1, AtomicOrd::Relaxed);
                    Ok(StepOutcome::Progress)
                }
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    /// `SharedCountingSource` emits the distinct ordinals `n..=1`, so a drain
    /// test can assert the exact multiset the sink received rather than only its
    /// size. Sorted because worker interleaving makes arrival order a valid
    /// scheduling detail; identity is the contract, order is not.
    fn assert_received_every_ordinal_once(sink: &ParallelCountingSink, n: u32) {
        let mut got = sink.seen.lock().clone();
        got.sort_unstable();
        let expected: Vec<u32> = (1..=n).collect();
        assert_eq!(got, expected, "every emitted ordinal 1..={n} must arrive exactly once");
    }

    // ─────────────────────────────────────────────────────────────────────
    // StepK (homogeneous K-input) end-to-end run tests
    // ─────────────────────────────────────────────────────────────────────

    /// An ordered `u32` payload for the `StepK` tests: a reorder `ordinal` plus
    /// a `value` the K-way zip sums across branches.
    #[derive(Clone, Copy, Debug)]
    struct OrdU32 {
        ordinal: u64,
        value: u32,
    }
    impl crate::item::HeapSize for OrdU32 {}
    impl crate::item::Ordered for OrdU32 {
        fn ordinal(&self) -> u64 {
            self.ordinal
        }
    }

    /// Source emitting the ordinals `1..=count` in order on one branch, tagged
    /// with a `stream_idx` carried in the value's high bits so the K-way zip can
    /// assert per-branch identity. Here the value IS the ordinal (no tag) — the
    /// zip sums across branches, and every branch emits the same `1..=count`, so
    /// row `i` sums to `k * i`.
    #[derive(Clone)]
    struct CountUpSource {
        remaining: Arc<AtomicU32>,
        count: u32,
    }
    impl Step for CountUpSource {
        type Input = ();
        type Outputs = crate::outputs::OrderedBytesSingle<OrdU32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "CountUpSource",
                // Serial (not Exclusive): Serial sources share the worker pool,
                // so K sources do not each demand a dedicated worker. Mirrors the
                // real per-stream FASTQ readers (Serial + Affinity), and lets the
                // K=5 case run at threads=1.
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 16 }],
                branch_ordering: vec![BranchOrdering::ByItemOrdinal],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            let n = self.remaining.load(AtomicOrd::Acquire);
            if n == 0 {
                return Ok(StepOutcome::Finished);
            }
            // Emit ascending ordinals 0..count so `ByItemOrdinal` is contiguous.
            let ordinal = u64::from(self.count - n);
            self.remaining.store(n - 1, AtomicOrd::Release);
            ctx.outputs
                .push(OrdU32 { ordinal, value: self.count - n + 1 })
                .map_err(|_| io::Error::other("push rejected"))?;
            Ok(StepOutcome::Progress)
        }
    }

    /// Homogeneous K-input lockstep sum: pull one item from EACH of the K input
    /// branches for the current row, sum their values, emit. Reports `Finished`
    /// only when every branch is drained. This is the framework-level analogue
    /// of the FASTQ K-way zip.
    struct SumK {
        k: usize,
        /// Per-branch buffer: the pulled-but-not-yet-completed item for the row.
        pending: Vec<Option<u32>>,
        next_ordinal: u64,
    }
    impl SumK {
        fn new(k: usize) -> Self {
            Self { k, pending: vec![None; k], next_ordinal: 0 }
        }
    }
    impl crate::step::StepK for SumK {
        type Input = OrdU32;
        type Outputs = crate::outputs::OrderedBytesSingle<OrdU32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "SumK",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 16 }],
                // FIFO: SumK mints its own dense ordinal; the downstream sink is
                // Exclusive so arrival order is emission order.
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn input_count(&self) -> usize {
            self.k
        }
        fn try_run(
            &mut self,
            ctx: &mut crate::step::StepCtxK<'_, Self>,
        ) -> io::Result<StepOutcome> {
            // Lockstep: fill every empty pending slot from its branch. Only pull
            // a branch whose slot is empty (the one still missing from the row) —
            // never re-pull a branch already present, so a fast branch cannot run
            // ahead and desync the row.
            let mut progressed = false;
            for (i, slot) in self.pending.iter_mut().enumerate() {
                if slot.is_none()
                    && let Some(item) = ctx.inputs[i].pop()
                {
                    *slot = Some(item.value);
                    progressed = true;
                }
            }
            // Row complete when every slot is filled → sum + emit.
            if self.pending.iter().all(Option::is_some) {
                let sum: u32 = self.pending.iter_mut().map(|s| s.take().unwrap()).sum();
                let ordinal = self.next_ordinal;
                self.next_ordinal += 1;
                ctx.outputs
                    .push(OrdU32 { ordinal, value: sum })
                    .map_err(|_| io::Error::other("push rejected"))?;
                return Ok(StepOutcome::Progress);
            }
            if progressed {
                return Ok(StepOutcome::Progress);
            }
            // No full row this call. If every branch is drained AND no partial
            // row is buffered, we are done.
            if ctx.inputs.iter().all(|h| h.is_drained()) {
                if self.pending.iter().all(Option::is_none) {
                    return Ok(StepOutcome::Finished);
                }
                // A partial row with some branches drained = unequal-length
                // inputs. For this test the sources are equal-length, so this is
                // unreachable; surface it rather than spin.
                return Err(io::Error::other("SumK: inputs out of sync (unequal lengths)"));
            }
            Ok(StepOutcome::NoProgress)
        }
    }

    /// Collecting sink over `OrdU32`, summing the values it receives.
    #[derive(Clone)]
    struct SumSink {
        total: Arc<AtomicU32>,
        count: Arc<AtomicU32>,
    }
    impl Step for SumSink {
        type Input = OrdU32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "SumSink",
                kind: StepKind::Exclusive,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            match ctx.input.pop() {
                Some(item) => {
                    self.total.fetch_add(item.value, AtomicOrd::Relaxed);
                    self.count.fetch_add(1, AtomicOrd::Relaxed);
                    Ok(StepOutcome::Progress)
                }
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
    }

    /// A homogeneous `StepK` must drain K independent sources in lockstep and
    /// produce the per-row sum, for K = 2, 3, 4 (inline `Fixed{N}` handle
    /// storage) and K = 5 (the `Dyn(Vec)` fallback). Each of the K sources
    /// emits `1..=M`, so the K-way sum of row `i` is `k * i` and the grand total
    /// is `k * M * (M+1) / 2`. Runs at threads 1 and 4 so the K-input dispatch
    /// is exercised on both the inline single-worker path and the multi-worker
    /// scheduled path.
    #[rstest]
    fn step_k_lockstep_sum_drains_all_branches(
        #[values(2, 3, 4, 5)] k: usize,
        #[values(1, 4)] threads: usize,
    ) {
        const M: u32 = 20;
        let total = Arc::new(AtomicU32::new(0));
        let count = Arc::new(AtomicU32::new(0));

        let builder = PipelineBuilder::new();
        let source_tails: Vec<(StepIdx, BranchIdx)> = (0..k)
            .map(|_| {
                builder.append_source(CountUpSource {
                    remaining: Arc::new(AtomicU32::new(M)),
                    count: M,
                })
            })
            .collect();
        let zip = builder.append_step_k(SumK::new(k), &source_tails);
        builder.append_step(SumSink { total: Arc::clone(&total), count: Arc::clone(&count) }, zip);

        let pipeline = builder.build().expect("K sources + SumK + sink wire cleanly");
        let result = pipeline.run(PipelineConfig { threads, ..Default::default() });
        assert!(result.is_ok(), "K={k} t={threads} run failed: {:?}", result.err());

        let k_u32 = u32::try_from(k).unwrap();
        assert_eq!(count.load(AtomicOrd::Relaxed), M, "must emit exactly M rows");
        assert_eq!(
            total.load(AtomicOrd::Relaxed),
            k_u32 * M * (M + 1) / 2,
            "grand total = k * sum(1..=M) for K={k} t={threads}",
        );
    }

    /// A `StepK` (`input_arity` >= 2) must NOT be fusible — the single-thread
    /// fused driver follows one input stream per step, so a K-input merge blocks
    /// fusion exactly like a `Step2`.
    #[test]
    fn step_k_blocks_fusion() {
        use crate::runtime::fused::is_fusible_chain;
        let builder = PipelineBuilder::new();
        let a = builder
            .append_source(CountUpSource { remaining: Arc::new(AtomicU32::new(1)), count: 1 });
        let b = builder
            .append_source(CountUpSource { remaining: Arc::new(AtomicU32::new(1)), count: 1 });
        let c = builder
            .append_source(CountUpSource { remaining: Arc::new(AtomicU32::new(1)), count: 1 });
        let zip = builder.append_step_k(SumK::new(3), &[a, b, c]);
        builder.append_step(
            SumSink { total: Arc::new(AtomicU32::new(0)), count: Arc::new(AtomicU32::new(0)) },
            zip,
        );
        let pipeline = builder.build().expect("wires");
        assert!(
            !is_fusible_chain(&pipeline.steps, &pipeline.graph),
            "a 3-input StepK merge must block fusion",
        );
    }

    #[test]
    fn pipeline_run_with_threads_1_drains_chain() {
        let remaining = Arc::new(AtomicU32::new(10));
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);

        let builder = PipelineBuilder::new();
        builder
            .chain(SharedCountingSource { remaining: Arc::clone(&remaining) })
            .chain(sink.clone())
            .into_sink_marker();
        let pipeline = builder.build().unwrap();

        let result = pipeline.run(PipelineConfig { threads: 1, ..Default::default() });
        assert!(result.is_ok(), "run failed: {:?}", result.err());
        assert_eq!(received.load(AtomicOrd::Relaxed), 10);
        assert_received_every_ordinal_once(&sink, 10);
    }

    #[test]
    fn pipeline_run_with_threads_4_drains_chain() {
        let remaining = Arc::new(AtomicU32::new(50));
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);

        let builder = PipelineBuilder::new();
        builder
            .chain(SharedCountingSource { remaining: Arc::clone(&remaining) })
            .chain(sink.clone())
            .into_sink_marker();
        let pipeline = builder.build().unwrap();

        let result = pipeline.run(PipelineConfig { threads: 4, ..Default::default() });
        assert!(result.is_ok(), "run failed: {:?}", result.err());
        assert_eq!(received.load(AtomicOrd::Relaxed), 50);
        assert_received_every_ordinal_once(&sink, 50);
    }

    /// A `u32 -> u32` pass-through step that runs on a dedicated Detached
    /// thread. Pops one item per `try_run`, pushes it on (holding on
    /// output-full backpressure), finishes once its input drains.
    #[derive(Clone)]
    struct DetachedPassThrough {
        held: Option<u32>,
    }
    impl Step for DetachedPassThrough {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "DetachedPassThrough",
                kind: StepKind::Detached,
                sticky: false,
                output_queues: vec![QueueSpec::CountBounded { capacity: 8 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            // A rejected push reports `NoProgress`, not `Contention`: the driver
            // treats them identically, but `Contention` means "a Serial step's
            // mutex was held by another worker" and feeds `contention_count`,
            // which the bottleneck verdict turns into its SPIN ratio. Using it
            // for ordinary output backpressure invents contention that never
            // happened.
            if let Some(v) = self.held.take() {
                if ctx.outputs.push(v).is_err() {
                    self.held = Some(v);
                    return Ok(StepOutcome::NoProgress);
                }
                return Ok(StepOutcome::Progress);
            }
            match ctx.input.pop() {
                Some(v) => match ctx.outputs.push(v) {
                    Ok(()) => Ok(StepOutcome::Progress),
                    Err(unpushed) => {
                        self.held = Some(unpushed.into_item());
                        Ok(StepOutcome::NoProgress)
                    }
                },
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
    }

    /// L2.3: a `source(Parallel) -> passthrough(Detached) -> sink(Parallel)`
    /// chain runs to completion at `--threads 4` with the Detached step on its
    /// own dedicated thread (off the pool). All N items flow through.
    #[test]
    fn detached_step_runs_and_drains_multithreaded() {
        let remaining = Arc::new(AtomicU32::new(200));
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);

        let builder = PipelineBuilder::new();
        builder
            .chain(SharedCountingSource { remaining: Arc::clone(&remaining) })
            .chain(DetachedPassThrough { held: None })
            .chain(sink.clone())
            .into_sink_marker();
        let pipeline = builder.build().unwrap();

        let result = pipeline.run(PipelineConfig { threads: 4, ..Default::default() });
        assert!(result.is_ok(), "run failed: {:?}", result.err());
        assert_eq!(
            received.load(AtomicOrd::Relaxed),
            200,
            "all items flowed through Detached step"
        );
        assert_received_every_ordinal_once(&sink, 200);
    }

    /// L2.3: a chain with a Detached step and ZERO items (source finishes
    /// immediately) cleanly drains the Detached thread and the run completes.
    #[test]
    fn detached_step_zero_items_run_completes() {
        let remaining = Arc::new(AtomicU32::new(0));
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);

        let builder = PipelineBuilder::new();
        builder
            .chain(SharedCountingSource { remaining: Arc::clone(&remaining) })
            .chain(DetachedPassThrough { held: None })
            .chain(sink.clone())
            .into_sink_marker();
        let pipeline = builder.build().unwrap();

        let result = pipeline.run(PipelineConfig { threads: 4, ..Default::default() });
        assert!(result.is_ok(), "run failed: {:?}", result.err());
        assert_eq!(received.load(AtomicOrd::Relaxed), 0);
        // Empty expectation: nothing was emitted, so nothing may arrive — this
        // also catches a spurious item the bare count check would miss if the
        // counter and the sink ever disagreed.
        assert_received_every_ordinal_once(&sink, 0);
    }

    /// L2.3 step 7: a chain declaring a Detached step drives to completion at
    /// `--threads 1` with every ordinal delivered exactly once. End-to-end this
    /// asserts *correctness*, not which path ran: the fused and scheduled paths
    /// produce identical output, so a run cannot distinguish them (that is the
    /// whole reason detachment is safe to decline-fuse). The *policy* — that such
    /// a chain does NOT fuse and takes the scheduled path — is pinned directly by
    /// `runtime::fused::tests::should_not_fuse_a_chain_containing_a_detached_step`,
    /// and the fused driver's *ability* to drive a Detached step inline by
    /// `runtime::fused::tests::run_fused_drives_a_detached_step_inline`.
    #[test]
    fn detached_chain_at_t1_completes_with_every_ordinal_once() {
        let remaining = Arc::new(AtomicU32::new(30));
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);

        let builder = PipelineBuilder::new();
        builder
            .chain(SharedCountingSource { remaining: Arc::clone(&remaining) })
            .chain(DetachedPassThrough { held: None })
            .chain(sink.clone())
            .into_sink_marker();
        let pipeline = builder.build().unwrap();

        let result = pipeline.run(PipelineConfig { threads: 1, ..Default::default() });
        assert!(result.is_ok(), "run failed: {:?}", result.err());
        assert_eq!(received.load(AtomicOrd::Relaxed), 30);
        assert_received_every_ordinal_once(&sink, 30);
    }

    /// Executable form of the documented caveat on
    /// `runtime::fused::should_fuse_single_thread`: a chain that declares a
    /// Detached step AND two or more Exclusive steps no longer fuses at
    /// `--threads 1`, so it reaches the scheduled path's `assign_exclusive_owners`
    /// and fails with `NotEnoughThreads` (2 Exclusive > 1 thread) where the fused
    /// path previously ran it inline. `StubSource` and `StubSinkU32` are both
    /// `StepKind::Exclusive`; `DetachedPassThrough` is `StepKind::Detached`. No
    /// production chain has this shape (sort chains have zero Exclusive steps);
    /// this pins the caveat so it stays true.
    #[test]
    fn detached_chain_with_two_exclusive_steps_fails_not_enough_threads_at_t1() {
        let builder = PipelineBuilder::new();
        builder
            .chain(StubSource)
            .chain(DetachedPassThrough { held: None })
            .chain(StubSinkU32)
            .into_sink_marker();
        let pipeline = builder.build().unwrap();

        let result = pipeline.run(PipelineConfig { threads: 1, ..Default::default() });
        assert!(
            matches!(
                result,
                Err(crate::signal::PipelineError::NotEnoughThreads { required: 2, available: 1 })
            ),
            "expected NotEnoughThreads {{ required: 2, available: 1 }}, got {result:?}"
        );
    }

    /// Sink whose worker loop panics the moment it pops an item — used to drive
    /// the worker-panic deferral paths in `Pipeline::run`.
    #[derive(Clone)]
    struct PanickingSink;
    impl Step for PanickingSink {
        type Input = u32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "PanickingSink",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            match ctx.input.pop() {
                Some(_) => panic!("intentional worker panic for test"),
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    /// Run `f` with the panic hook silenced so an *expected* worker panic does
    /// not spew a backtrace into the test log. Safe under `nextest`, which runs
    /// each test in its own process.
    fn with_silenced_panic_hook<R>(f: impl FnOnce() -> R) -> R {
        let prev = std::panic::take_hook();
        std::panic::set_hook(Box::new(|_| {}));
        let result = f();
        std::panic::set_hook(prev);
        result
    }

    /// Assert a caught panic carries `PanickingSink`'s payload.
    ///
    /// `with_silenced_panic_hook` suppresses the payload, so a bare
    /// `is_err()` is satisfied by *any* panic — a `thread::Builder::spawn`
    /// `expect`, a framework `debug_assert!`, or the monitor-visibility guard
    /// tripping would all pass while the worker-panic deferral path never ran.
    fn assert_is_the_intentional_worker_panic(payload: &(dyn std::any::Any + Send), ctx: &str) {
        let msg = payload
            .downcast_ref::<&str>()
            .map(|s| (*s).to_string())
            .or_else(|| payload.downcast_ref::<String>().cloned())
            .expect("panic payload is a string");
        assert!(
            msg.contains("intentional worker panic for test"),
            "{ctx}: run() must re-raise the SINK's panic, got: {msg}"
        );
    }

    #[test]
    fn pipeline_run_reraises_worker_panic_single_threaded() {
        // A worker-loop panic on the single-threaded fast path must propagate
        // out of `run` (after the common monitor/rebalancer shutdown), not be
        // swallowed. The test completing at all proves the run did not hang.
        let remaining = Arc::new(AtomicU32::new(10));
        let builder = PipelineBuilder::new();
        builder
            .chain(SharedCountingSource { remaining: Arc::clone(&remaining) })
            .chain(PanickingSink)
            .into_sink_marker();
        let pipeline = builder.build().unwrap();

        let result = with_silenced_panic_hook(|| {
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                pipeline.run(PipelineConfig { threads: 1, ..Default::default() })
            }))
        });
        let payload = result.expect_err("single-threaded worker panic must propagate out of run()");
        assert_is_the_intentional_worker_panic(payload.as_ref(), "single-threaded");
    }

    #[test]
    fn pipeline_run_reraises_worker_panic_with_monitor_enabled() {
        // With the deadlock monitor enabled (stats + non-zero timeout), a
        // multi-worker panic must still re-raise — after the monitor is stopped
        // and joined — rather than deadlocking the join loop or leaking the
        // helper thread. The panicking worker signals cancellation so any wedged
        // peer observes `is_done()` and exits, letting every join complete.
        //
        // The source MUST be byte-bounded: arming the monitor (stats +
        // non-zero timeout) runs `ensure_monitor_visible_transports`, which
        // requires every output edge to be `ByteBounded` in every build. An
        // `Unbounded` source would fail the run with `MonitorBlindTransport`
        // before any worker is spawned, so the test would "pass" on the wrong
        // error and never exercise the worker-panic deferral path it covers.
        let remaining = Arc::new(AtomicU32::new(1_000));
        let builder = PipelineBuilder::new();
        builder
            .chain(SharedCountingSourceByteBounded {
                remaining: Arc::clone(&remaining),
                pending: None,
            })
            .chain(PanickingSink)
            .into_sink_marker();
        let pipeline = builder.build().unwrap();
        let stats = pipeline.stats();

        let result = with_silenced_panic_hook(|| {
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                pipeline.run(PipelineConfig {
                    threads: 4,
                    stats: Some(Arc::clone(&stats)),
                    deadlock_timeout_secs: 5,
                    ..Default::default()
                })
            }))
        });
        let payload = result.expect_err("multi-worker panic must propagate out of run()");
        assert_is_the_intentional_worker_panic(payload.as_ref(), "multi-worker with monitor");
    }

    #[test]
    fn pipeline_stats_handle_matches_chain_size() {
        let builder = PipelineBuilder::new();
        builder.chain(StubSource).chain(StubSinkU32).into_sink_marker();
        let pipeline = builder.build().unwrap();
        let stats = pipeline.stats();
        assert_eq!(stats.n_steps(), 2);
        assert_eq!(stats.step_name(StepIdx(0)), "Source");
        assert_eq!(stats.step_name(StepIdx(1)), "SinkU32");
    }

    #[test]
    fn pipeline_run_populates_stats_when_enabled() {
        let remaining = Arc::new(AtomicU32::new(20));
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);

        let builder = PipelineBuilder::new();
        builder
            .chain(SharedCountingSource { remaining: Arc::clone(&remaining) })
            .chain(sink.clone())
            .into_sink_marker();
        let pipeline = builder.build().unwrap();
        let stats = pipeline.stats();

        let cfg =
            PipelineConfig { threads: 2, stats: Some(Arc::clone(&stats)), ..Default::default() };
        let result = pipeline.run(cfg);
        assert!(result.is_ok(), "run failed: {:?}", result.err());
        assert_eq!(received.load(AtomicOrd::Relaxed), 20);

        let snap = stats.snapshot();
        assert_eq!(snap.steps.len(), 2);
        assert_eq!(snap.steps[0].0, "SharedSource");
        assert_eq!(snap.steps[1].0, "ParallelSink");

        // Sink saw exactly 20 items (one Progress per pop with item).
        assert_eq!(snap.steps[1].1.progress_count, 20);
        // Source must have made progress at least 20 times to push the items.
        assert!(snap.steps[0].1.progress_count >= 20);
        // Both steps accumulated wall time.
        assert!(snap.steps[0].1.total_run_ns > 0);
        assert!(snap.steps[1].1.total_run_ns > 0);
        // No errors recorded.
        assert_eq!(snap.steps[0].1.error_count, 0);
        assert_eq!(snap.steps[1].1.error_count, 0);
        // The source returned Finished at least once across the workers.
        assert!(snap.steps[0].1.finished_count >= 1);
    }

    #[test]
    fn pipeline_run_without_stats_succeeds_unchanged() {
        let remaining = Arc::new(AtomicU32::new(5));
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);

        let builder = PipelineBuilder::new();
        builder
            .chain(SharedCountingSource { remaining: Arc::clone(&remaining) })
            .chain(sink.clone())
            .into_sink_marker();
        let pipeline = builder.build().unwrap();

        let result = pipeline.run(PipelineConfig { threads: 2, stats: None, ..Default::default() });
        assert!(result.is_ok(), "run failed: {:?}", result.err());
        assert_eq!(received.load(AtomicOrd::Relaxed), 5);
    }

    /// A run cancelled mid-flight, or before `run` is even called (a
    /// termination signal that lands while the chain is still being built),
    /// returns `Cancelled` promptly on both the fused (`threads = 1`) and the
    /// pooled driver.
    #[rstest]
    fn pipeline_run_responds_to_cancellation(
        #[values(1, 4)] threads: usize,
        #[values(false, true)] cancel_before_run: bool,
    ) {
        /// Source that emits forever (never returns `Finished`) until cancelled.
        #[derive(Clone)]
        struct InfiniteSource;
        impl Step for InfiniteSource {
            type Input = ();
            type Outputs = Single<u32>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "InfiniteSource",
                    kind: StepKind::Parallel,
                    sticky: false,
                    output_queues: vec![QueueSpec::CountBounded { capacity: 8 }],
                    branch_ordering: vec![BranchOrdering::None],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
                let _ = ctx.outputs.push(0);
                Ok(StepOutcome::Progress)
            }
            fn new_worker_copy(&self) -> Self {
                self.clone()
            }
        }

        #[derive(Clone)]
        struct DiscardSink;
        impl Step for DiscardSink {
            type Input = u32;
            type Outputs = ();
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "DiscardSink",
                    kind: StepKind::Parallel,
                    sticky: false,
                    output_queues: vec![],
                    branch_ordering: vec![],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
                match ctx.input.pop() {
                    Some(_) => Ok(StepOutcome::Progress),
                    None => Ok(StepOutcome::NoProgress),
                }
            }
            fn new_worker_copy(&self) -> Self {
                self.clone()
            }
        }

        let builder = PipelineBuilder::new();
        builder.chain(InfiniteSource).chain(DiscardSink).into_sink_marker();
        let pipeline = builder.build().unwrap();
        let cancel = pipeline.cancel_handle();

        if cancel_before_run {
            cancel.cancel();
        } else {
            std::thread::spawn(move || {
                std::thread::sleep(std::time::Duration::from_millis(100));
                cancel.cancel();
            });
        }

        let start = std::time::Instant::now();
        let result = pipeline.run(PipelineConfig { threads, ..Default::default() });
        assert!(matches!(result, Err(PipelineError::Cancelled)), "got {result:?}");
        assert!(start.elapsed() < std::time::Duration::from_secs(5), "cancel was not prompt");
    }

    /// A step parked in `PhaseCap::acquire_whole` (an off-pool sort waiting for
    /// pool holders) is woken by the run's cancel: `Pipeline::run` binds the
    /// run's signal to every step's cap, so the run returns `Cancelled`
    /// promptly and leaves no reservation behind. Without that binding the wait
    /// is untimed and never ends; the watchdog turns that into a failure.
    #[test]
    fn cancel_wakes_a_step_parked_for_the_whole_cap() {
        use crate::admission::PhaseCap;

        #[derive(Clone)]
        struct WholeCapSource {
            cap: Arc<PhaseCap>,
        }
        impl Step for WholeCapSource {
            type Input = ();
            type Outputs = Single<u32>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "WholeCapSource",
                    kind: StepKind::Serial,
                    sticky: false,
                    output_queues: vec![QueueSpec::CountBounded { capacity: 8 }],
                    branch_ordering: vec![BranchOrdering::None],
                }
            }
            fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
                match self.cap.acquire_whole() {
                    Some(_whole) => Ok(StepOutcome::Progress),
                    None => Ok(StepOutcome::NoProgress),
                }
            }
            fn step_cap(&self) -> Option<crate::StepCapRef<'_>> {
                Some(crate::StepCapRef::Fixed(&self.cap))
            }
            fn new_worker_copy(&self) -> Self {
                self.clone()
            }
        }

        #[derive(Clone)]
        struct DiscardSink;
        impl Step for DiscardSink {
            type Input = u32;
            type Outputs = ();
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "DiscardSink",
                    kind: StepKind::Parallel,
                    sticky: false,
                    output_queues: vec![],
                    branch_ordering: vec![],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
                match ctx.input.pop() {
                    Some(_) => Ok(StepOutcome::Progress),
                    None => Ok(StepOutcome::NoProgress),
                }
            }
            fn new_worker_copy(&self) -> Self {
                self.clone()
            }
        }

        let cap = PhaseCap::new("whole-cap-cancel", 2);
        // A pool holder that never releases: the step can only park.
        let held = cap.try_acquire().expect("holder");
        let builder = PipelineBuilder::new();
        builder
            .chain(WholeCapSource { cap: Arc::clone(&cap) })
            .chain(DiscardSink)
            .into_sink_marker();
        let pipeline = builder.build().unwrap();
        let cancel = pipeline.cancel_handle();

        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let result = pipeline.run(PipelineConfig { threads: 2, ..Default::default() });
            let _ = tx.send(matches!(result, Err(PipelineError::Cancelled)));
        });
        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(10);
        while cap.pending_reservations() == 0 {
            assert!(std::time::Instant::now() < deadline, "the step never parked");
            std::thread::yield_now();
        }
        cancel.cancel();
        let cancelled = rx
            .recv_timeout(std::time::Duration::from_secs(10))
            .expect("run must return promptly: the cancel wakes the parked step");
        assert!(cancelled, "the run reports the cancel");
        assert_eq!(cap.pending_reservations(), 0, "no reservation left behind");
        drop(held);
    }

    #[test]
    fn pipeline_run_propagates_step_error() {
        /// Source that emits `n` items, then returns `Err`.
        #[derive(Clone)]
        struct FailingSource {
            remaining: Arc<AtomicU32>,
        }
        impl Step for FailingSource {
            type Input = ();
            type Outputs = Single<u32>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: "FailingSource",
                    kind: StepKind::Parallel,
                    sticky: false,
                    output_queues: vec![QueueSpec::CountBounded { capacity: 8 }],
                    branch_ordering: vec![BranchOrdering::None],
                }
            }
            fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
                let n = self.remaining.load(AtomicOrd::Acquire);
                if n == 0 {
                    return Err(std::io::Error::other("source failed"));
                }
                if self
                    .remaining
                    .compare_exchange(n, n - 1, AtomicOrd::AcqRel, AtomicOrd::Acquire)
                    .is_ok()
                {
                    let _ = ctx.outputs.push(n);
                    Ok(StepOutcome::Progress)
                } else {
                    Ok(StepOutcome::NoProgress)
                }
            }
            fn new_worker_copy(&self) -> Self {
                self.clone()
            }
        }

        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);
        let remaining = Arc::new(AtomicU32::new(5));
        let builder = PipelineBuilder::new();
        builder
            .chain(FailingSource { remaining: Arc::clone(&remaining) })
            .chain(sink.clone())
            .into_sink_marker();
        let pipeline = builder.build().unwrap();

        let result = pipeline.run(PipelineConfig { threads: 4, ..Default::default() });
        match result {
            Err(PipelineError::Io { step, source }) => {
                assert_eq!(step, "FailingSource");
                assert_eq!(source.kind(), std::io::ErrorKind::Other);
            }
            other => panic!("expected Io error, got {other:?}"),
        }
    }

    // ───── sleep_until_stop ─────

    /// When `stop` is already set, the helper must return effectively
    /// immediately, never sleeping the full duration. This is the teardown
    /// fast-path: the main thread sets `stop` then `join()`s, and the helper
    /// must not block for a poll interval afterward.
    #[test]
    fn sleep_until_stop_returns_immediately_when_already_stopped() {
        let stop = StopSignal::default();
        stop.stop();
        let start = std::time::Instant::now();
        sleep_until_stop(&stop, std::time::Duration::from_secs(10));
        assert!(
            start.elapsed() < std::time::Duration::from_millis(100),
            "expected near-immediate return, took {:?}",
            start.elapsed()
        );
    }

    /// When `stop` is set partway through the sleep, the helper must wake and
    /// return well before the full duration elapses (within a couple of poll
    /// slices), proving it interrupts a long sleep rather than waiting it out.
    #[test]
    fn sleep_until_stop_wakes_when_stopped_midway() {
        let stop = Arc::new(StopSignal::default());
        let stop_clone = Arc::clone(&stop);
        let setter = std::thread::spawn(move || {
            std::thread::sleep(std::time::Duration::from_millis(50));
            stop_clone.stop();
        });
        let start = std::time::Instant::now();
        sleep_until_stop(&stop, std::time::Duration::from_secs(10));
        let elapsed = start.elapsed();
        setter.join().unwrap();
        // Woke shortly after the 50ms flag flip — far below the 10s budget.
        assert!(elapsed >= std::time::Duration::from_millis(40), "woke too early: {elapsed:?}");
        assert!(elapsed < std::time::Duration::from_millis(500), "woke too late: {elapsed:?}");
    }

    /// A duration so large that `Instant::now() + dur` is unrepresentable must
    /// not panic: the helper falls back to an untimed wait and still wakes the
    /// instant `stop()` fires. Regression test for the `checked_add` guard —
    /// before it, `Duration::MAX` panicked here and silently disarmed the
    /// monitor (whose join error `Pipeline::run` discards).
    #[test]
    fn sleep_until_stop_survives_an_unrepresentable_deadline() {
        let stop = Arc::new(StopSignal::default());
        let stop_clone = Arc::clone(&stop);
        let setter = std::thread::spawn(move || {
            std::thread::sleep(std::time::Duration::from_millis(50));
            stop_clone.stop();
        });
        let start = std::time::Instant::now();
        sleep_until_stop(&stop, std::time::Duration::MAX);
        let elapsed = start.elapsed();
        setter.join().unwrap();
        // Woke shortly after the 50ms flag flip, not after an (impossible) MAX wait.
        assert!(elapsed >= std::time::Duration::from_millis(40), "woke too early: {elapsed:?}");
        assert!(elapsed < std::time::Duration::from_millis(500), "woke too late: {elapsed:?}");
    }

    /// When `stop` is never set, the helper sleeps for approximately the full
    /// duration (it does not return early). Generous upper bound keeps it
    /// non-flaky on a loaded CI host.
    #[test]
    fn sleep_until_stop_sleeps_full_duration_when_never_stopped() {
        let stop = StopSignal::default();
        let start = std::time::Instant::now();
        sleep_until_stop(&stop, std::time::Duration::from_millis(100));
        let elapsed = start.elapsed();
        assert!(elapsed >= std::time::Duration::from_millis(95), "returned too early: {elapsed:?}");
        assert!(elapsed < std::time::Duration::from_secs(2), "ran far too long: {elapsed:?}");
    }

    #[test]
    fn classify_stall_progress_is_healthy() {
        // Any advance in the global progress counter clears the stall,
        // regardless of how long the prior stall was or what is in flight.
        assert_eq!(
            classify_stall(true, 999, 10, 60, InFlight::bytes(1_000_000), false),
            StallVerdict::Progressing
        );
    }

    #[test]
    fn classify_stall_empty_pipeline_is_starvation_not_deadlock() {
        // No progress, but nothing is stuck anywhere: the pipeline is idle
        // waiting on a slow upstream (e.g. a stdin pipe). Never fatal — mirrors
        // legacy `check_deadlock_and_restore`'s starvation guard.
        assert_eq!(
            classify_stall(false, 120, 10, 60, InFlight::bytes(0), false),
            StallVerdict::Starving
        );
    }

    /// One byte-bounded branch for [`contexts_with_queues`]: its transport, and its
    /// reorder stash if the branch is ordered.
    type TestBranch = (
        Arc<dyn crate::queues::BoundedQueueHandle>,
        Option<Arc<dyn crate::reorder::ReorderCapHandle>>,
    );

    /// A context registering each `(queue, reorder stash)` pair as a byte-bounded
    /// branch, plus `side_channels`.
    fn contexts_with_queues(
        queues: Vec<TestBranch>,
        side_channels: Vec<Arc<dyn crate::SideChannel>>,
    ) -> crate::runtime::contexts::ChainContexts {
        use crate::runtime::contexts::{ChainContexts, RegisteredQueue};
        use crate::topology::{BranchIdx, StepIdx};
        let bounded_queues = queues
            .into_iter()
            .enumerate()
            .map(|(i, (handle, reorder_cap))| RegisteredQueue {
                producer_step_name: "test",
                producer_step: StepIdx(i),
                branch: BranchIdx(0),
                handle,
                reorder_cap,
                budgeted: true,
            })
            .collect();
        ChainContexts {
            inputs: vec![],
            outputs: vec![],
            bounded_queues,
            holder_only_queues: vec![],
            edges: vec![],
            step_counters: vec![],
            side_channels,
            ordered_gates: Vec::new(),
        }
    }

    /// Issue #707: `ByteBoundedQueue` accounts `T::heap_size()` only, so a queue of
    /// items whose `heap_size()` is 0 reports no bytes. The monitor must still see
    /// the items, or a wedge stranding only such items reads as `Starving`, whose
    /// clock resets every poll, and `deadlock_timeout_secs` can never fail it. The
    /// queue holding them is registered second, behind an empty one, so every
    /// queue is checked, not just the first.
    #[rstest]
    #[case::queued(100, InFlight::ZeroHeapItems, StallVerdict::Wedged)]
    #[case::drained(0, InFlight::Idle, StallVerdict::Starving)]
    fn zero_heap_items_on_a_byte_bounded_queue_are_in_flight(
        #[case] queued: u32,
        #[case] expected: InFlight,
        #[case] verdict: StallVerdict,
    ) {
        use crate::queues::{ByteBoundedQueue, ItemQueue};

        let empty = Arc::new(ByteBoundedQueue::<u32>::new(64 * 1024));
        // `u32: HeapSize` reports 0 heap bytes (see `item.rs`).
        let q = Arc::new(ByteBoundedQueue::<u32>::new(64 * 1024));
        for i in 0..queued {
            q.try_push(i).expect("64 KiB budget accepts zero-heap items");
        }
        let contexts = contexts_with_queues(vec![(empty, None), (q, None)], vec![]);

        let held = in_flight(&contexts);
        assert_eq!(held, expected);
        assert_eq!(classify_stall(false, 60, 10, 60, held, false), verdict);
    }

    /// Issue #707, reorder side, wired as production wires it (one queue as both
    /// the branch's transport and the reorder stage's): a zero-heap item stashed
    /// behind a missing ordinal is in flight though the transport is empty and the
    /// stash reports no bytes; once the missing ordinals arrive and every item is
    /// popped, nothing is.
    #[test]
    fn zero_heap_items_in_a_reorder_stash_are_in_flight() {
        use crate::queues::{BoundedQueueHandle, ByteBoundedQueue, ItemQueue};
        use crate::reorder::{ReorderCapHandle, ReorderStage, Sequenced};

        let transport = Arc::new(ByteBoundedQueue::<Sequenced<u32>>::new(64 * 1024));
        let reorder = Arc::new(ReorderStage::with_admission(
            transport.clone(),
            crate::ordered_admission::EdgeBound::Unbounded,
            100_000,
        ));
        let handle: Arc<dyn BoundedQueueHandle> = transport.clone();
        let cap: Arc<dyn ReorderCapHandle> = reorder.clone();
        let contexts = contexts_with_queues(vec![(handle, Some(cap))], vec![]);

        // Ordinal 0 is missing: popping moves 2 from the transport into the stash.
        reorder.try_push(2, 2u32).unwrap();
        assert_eq!(reorder.try_pop_in_order(), None);
        assert!(transport.is_empty() && reorder.current_buffer_bytes() == 0);
        assert_eq!(in_flight(&contexts), InFlight::ZeroHeapItems);

        reorder.try_push(0, 0u32).unwrap();
        reorder.try_push(1, 1u32).unwrap();
        let popped: Vec<u32> = std::iter::from_fn(|| reorder.try_pop_in_order()).collect();
        assert_eq!(popped, [0, 1, 2]);
        assert_eq!(in_flight(&contexts), InFlight::Idle);
    }

    /// A side channel holding a zero-heap item is in flight too, through
    /// `SideChannel::holds_items`.
    #[test]
    fn zero_heap_items_in_a_side_channel_are_in_flight() {
        struct HoldsZeroHeapItems;
        impl crate::SideChannel for HoldsZeroHeapItems {
            fn in_flight_bytes(&self) -> u64 {
                0
            }
            fn holds_items(&self) -> bool {
                true
            }
            fn describe(&self) -> String {
                "zero-heap inbox".to_owned()
            }
        }
        let contexts = contexts_with_queues(vec![], vec![Arc::new(HoldsZeroHeapItems)]);
        assert_eq!(in_flight(&contexts), InFlight::ZeroHeapItems);
    }

    /// While bytes are held the monitor reports the bytes; it reports items only
    /// when no bytes are held. Checked through `in_flight` on a queue of items with
    /// a heap payload, and through `is_empty`/`Display` for each state.
    #[test]
    fn in_flight_reports_bytes_when_any_are_held() {
        use crate::queues::{ByteBoundedQueue, ItemQueue};

        let q = Arc::new(ByteBoundedQueue::<Vec<u8>>::new(64 * 1024));
        q.try_push(vec![0u8; 100]).unwrap();
        let bytes = q.current_bytes();
        assert!(bytes > 0);
        let contexts = contexts_with_queues(vec![(q, None)], vec![]);
        assert_eq!(in_flight(&contexts), InFlight::Bytes(bytes));
    }

    #[rstest]
    #[case::bytes(InFlight::Bytes(4096), false, "4096 bytes")]
    #[case::idle(InFlight::Idle, true, "0 bytes")]
    #[case::zero_heap_items(InFlight::ZeroHeapItems, false, "items holding no heap bytes")]
    fn in_flight_is_empty_and_display(
        #[case] held: InFlight,
        #[case] empty: bool,
        #[case] shown: &str,
    ) {
        assert_eq!((held.is_empty(), held.to_string()), (empty, shown.to_string()));
    }

    /// Issue #1068: a step blocked on I/O outside the pipeline (a full output
    /// pipe, a slow filesystem) is never a stall, however long it lasts and
    /// however much work is queued behind it. Progress and starvation keep
    /// their own verdicts.
    #[rstest]
    #[case::stuck_past_fatal(false, 600, 4096, StallVerdict::ExternalWait)]
    #[case::stuck_past_warn(false, 15, 4096, StallVerdict::ExternalWait)]
    #[case::stuck_below_warn(false, 5, 4096, StallVerdict::ExternalWait)]
    #[case::nothing_in_flight(false, 600, 0, StallVerdict::Starving)]
    #[case::progressed(true, 600, 4096, StallVerdict::Progressing)]
    fn classify_stall_external_wait_is_never_a_stall(
        #[case] progressed: bool,
        #[case] stall_secs: u64,
        #[case] in_flight_bytes: u64,
        #[case] expected: StallVerdict,
    ) {
        assert_eq!(
            classify_stall(progressed, stall_secs, 10, 60, InFlight::bytes(in_flight_bytes), true),
            expected
        );
    }

    /// A fake [`crate::SideChannel`] holding a fixed byte count.
    struct FakeChannel(u64, &'static str);
    impl crate::SideChannel for FakeChannel {
        fn in_flight_bytes(&self) -> u64 {
            self.0
        }
        fn describe(&self) -> String {
            self.1.to_owned()
        }
    }

    /// A `Step` whose clones all report the one shared channel.
    #[derive(Clone)]
    struct ChannelStep(Option<Arc<dyn crate::SideChannel>>);
    impl Step for ChannelStep {
        type Input = ();
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "ChannelStep",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: DATA_EDGE_LIMIT }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn side_channels(&self) -> Vec<Arc<dyn crate::SideChannel>> {
            self.0.iter().cloned().collect()
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::Finished)
        }
    }

    /// Distinct channels from `n` steps, `shared` of them reporting the same
    /// `Arc`, deduplicated by pointer; byte sum counts each once.
    #[rstest]
    #[case::two_clones_share_one(vec![0, 0], 4096, 1)]
    #[case::two_distinct_channels(vec![0, 1], 4096 + 100, 2)]
    #[case::three_steps_two_shared(vec![0, 1, 0], 4096 + 100, 2)]
    #[case::no_channels(vec![], 0, 0)]
    fn side_channels_deduped_by_pointer(
        #[case] picks: Vec<usize>,
        #[case] expected_bytes: u64,
        #[case] expected_count: usize,
    ) {
        use crate::runtime::contexts::distinct_side_channels;
        let pool: [Arc<dyn crate::SideChannel>; 2] =
            [Arc::new(FakeChannel(4096, "a")), Arc::new(FakeChannel(100, "b"))];
        let steps: Vec<ChannelStep> =
            picks.iter().map(|&i| ChannelStep(Some(Arc::clone(&pool[i])))).collect();
        let distinct = distinct_side_channels(steps.iter().flat_map(Step::side_channels));
        assert_eq!(distinct.len(), expected_count);
        assert_eq!(distinct.iter().map(|c| c.in_flight_bytes()).sum::<u64>(), expected_bytes);
    }

    /// The monitor's in-flight total adds the bytes side channels hold (outside
    /// every queue edge) to the bytes queued on registered edges.
    #[rstest]
    #[case::side_channel_only(0, 4096, 4096)]
    #[case::empty(0, 0, 0)]
    #[case::queue_and_side_channel_sum(500, 4096, 4596)]
    fn in_flight_bytes_includes_side_channels(
        #[case] queued: usize,
        #[case] held: u64,
        #[case] expected: u64,
    ) {
        use crate::item::HeapSize;
        use crate::queues::{BoundedQueueHandle, ByteBoundedQueue, ItemQueue};
        use crate::runtime::contexts::{ChainContexts, RegisteredQueue};
        use crate::topology::{BranchIdx, StepIdx};

        #[derive(Debug)]
        struct Bytes(usize);
        impl HeapSize for Bytes {
            fn heap_size(&self) -> usize {
                self.0
            }
        }

        let transport = Arc::new(ByteBoundedQueue::<Bytes>::new(10_000));
        if queued > 0 {
            transport.try_push(Bytes(queued)).unwrap();
        }
        let handle: Arc<dyn BoundedQueueHandle> = transport;
        let rq = RegisteredQueue {
            producer_step_name: "test",
            producer_step: StepIdx(0),
            branch: BranchIdx(0),
            handle,
            reorder_cap: None,
            budgeted: true,
        };
        let contexts = ChainContexts {
            inputs: vec![],
            outputs: vec![],
            bounded_queues: vec![rq],
            holder_only_queues: vec![],
            edges: vec![],
            step_counters: vec![],
            side_channels: vec![Arc::new(FakeChannel(held, "inbox"))],
            ordered_gates: Vec::new(),
        };
        assert_eq!(in_flight_bytes(&contexts), expected);
    }

    /// A `u32` sink for the side-channel context tests.
    #[derive(Clone)]
    struct U32Sink;
    impl Step for U32Sink {
        type Input = u32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "U32Sink",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::Finished)
        }
    }

    /// The job edge of a fan-out owner in the budget tests.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    enum JobEdge {
        /// No job edge: the owner has only its data branch.
        Absent,
        /// A `FixedByteBounded` job edge (the opt-out).
        Fixed,
        /// A plain `ByteBounded` job edge (takes an even share).
        Budgeted,
    }

    /// A source with a data branch and, per [`JobEdge`], a second branch.
    #[derive(Clone)]
    struct OwnerWithJobEdge(JobEdge);
    impl Step for OwnerWithJobEdge {
        type Input = ();
        type Outputs = (u32, u32);
        fn profile(&self) -> StepProfile {
            let job = match self.0 {
                JobEdge::Fixed => QueueSpec::FixedByteBounded { limit_bytes: JOB_EDGE_LIMIT },
                JobEdge::Absent | JobEdge::Budgeted => {
                    QueueSpec::ByteBounded { limit_bytes: JOB_EDGE_LIMIT }
                }
            };
            StepProfile {
                name: "Owner",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: DATA_EDGE_LIMIT }, job],
                branch_ordering: vec![BranchOrdering::None, BranchOrdering::None],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::Finished)
        }
    }

    /// The declared limit of the job edge in the budget tests.
    const JOB_EDGE_LIMIT: u64 = 4096;

    /// The declared limit of the data edges in the budget tests: above the
    /// even share of the tests' total, so the budget pass visibly shrinks them.
    const DATA_EDGE_LIMIT: u64 = 64 << 20;

    /// `Source → U32Sink` (data edge) and, per `job`, an `Owner` whose data
    /// branch feeds a sink and whose job branch feeds another. Returns the
    /// registered byte-bounded queues' `(producer, branch, budgeted, limit)`
    /// after the `total` budget pass.
    fn budgeted_limits(job: JobEdge, total: u64) -> Vec<(&'static str, usize, bool, u64)> {
        use crate::runtime::contexts::build_chain_contexts;
        use crate::topology::{BranchIdx, ChainGraph};

        let mut graph = ChainGraph::new();
        let mut steps: Vec<Box<dyn ErasedStep>> = Vec::new();
        let src = graph.register_step("ChannelStep", 1);
        steps.push(Box::new(TypedStep::new(ChannelStep(None))));
        let sink = graph.register_step("U32Sink", 0);
        steps.push(Box::new(TypedStep::new(U32Sink)));
        graph.wire(src, BranchIdx(0), sink);
        if job == JobEdge::Absent {
            let owner = graph.register_step("ChannelStep", 1);
            steps.push(Box::new(TypedStep::new(ChannelStep(None))));
            let data = graph.register_step("U32Sink", 0);
            steps.push(Box::new(TypedStep::new(U32Sink)));
            graph.wire(owner, BranchIdx(0), data);
        } else {
            let owner = graph.register_step("Owner", 2);
            steps.push(Box::new(TypedStep::new(OwnerWithJobEdge(job))));
            let data = graph.register_step("U32Sink", 0);
            steps.push(Box::new(TypedStep::new(U32Sink)));
            let worker = graph.register_step("U32Sink", 0);
            steps.push(Box::new(TypedStep::new(U32Sink)));
            graph.wire(owner, BranchIdx(0), data);
            graph.wire(owner, BranchIdx(1), worker);
        }
        let contexts = build_chain_contexts(&steps, &graph, InstrumentationLevel::Off, false);
        apply_initial_queue_budget(&contexts.bounded_queues, total);
        contexts
            .bounded_queues
            .iter()
            .map(|rq| (rq.producer_step_name, rq.branch.0, rq.budgeted, rq.handle.limit_bytes()))
            .collect()
    }

    /// A `FixedByteBounded` job edge keeps its declared limit through the
    /// budget pass and is left out of the split: the data edges get exactly
    /// the share they get when the chain has no job edge. A plain
    /// `ByteBounded` job edge is counted in the split, so the data edges get a
    /// third of the total rather than a half; it keeps its own smaller declared
    /// limit, because the pass never grows a queue. The fixed edge is still
    /// registered, so the deadlock monitor and the wake plan see it.
    #[rstest]
    #[case::fixed_job_edge(JobEdge::Fixed, 48 << 20, JOB_EDGE_LIMIT, false)]
    #[case::budgeted_job_edge(JobEdge::Budgeted, (96 << 20) / 3, JOB_EDGE_LIMIT, true)]
    fn fixed_queue_is_left_out_of_the_budget(
        #[case] job: JobEdge,
        #[case] data_share: u64,
        #[case] job_limit: u64,
        #[case] job_budgeted: bool,
    ) {
        const TOTAL: u64 = 96 << 20;
        let without = budgeted_limits(JobEdge::Absent, TOTAL);
        assert_eq!(
            without,
            vec![("ChannelStep", 0, true, TOTAL / 2), ("ChannelStep", 0, true, TOTAL / 2)],
            "baseline: two data edges split the total"
        );
        let with = budgeted_limits(job, TOTAL);
        assert_eq!(
            with,
            vec![
                ("ChannelStep", 0, true, data_share),
                ("Owner", 0, true, data_share),
                ("Owner", 1, job_budgeted, job_limit),
            ]
        );
        if job == JobEdge::Fixed {
            assert_eq!(data_share, without[0].3, "the data edges keep their no-job-edge share");
        }
    }

    /// The rebalancer only ever sees budgeted queues: a fixed queue, however
    /// full, never gains or gives bytes.
    #[test]
    fn rebalancer_skips_fixed_queues() {
        use crate::queues::{BoundedQueueHandle, ByteBoundedQueue, ItemQueue};
        let handles: Vec<Arc<ByteBoundedQueue<Vec<u8>>>> =
            (0..2).map(|_| Arc::new(ByteBoundedQueue::new(10 << 20))).collect();
        handles[0].try_push(vec![0u8; 9 << 20]).unwrap();
        let fixed = Arc::new(ByteBoundedQueue::<Vec<u8>>::new(JOB_EDGE_LIMIT));
        let registered: Vec<crate::runtime::contexts::RegisteredQueue> = handles
            .iter()
            .map(|h| Arc::clone(h) as Arc<dyn BoundedQueueHandle>)
            .chain(std::iter::once(Arc::clone(&fixed) as Arc<dyn BoundedQueueHandle>))
            .enumerate()
            .map(|(i, handle)| crate::runtime::contexts::RegisteredQueue {
                producer_step_name: "S",
                producer_step: crate::topology::StepIdx(i),
                branch: crate::topology::BranchIdx(0),
                handle,
                reorder_cap: None,
                budgeted: i < 2,
            })
            .collect();
        let queues = rebalanced_queues(&registered);
        assert_eq!(queues.handles.len(), 2, "the fixed queue is not offered to the rebalancer");
        assert_eq!(queues.gates.len(), 2, "one gate slot per offered queue");
        let raised = rebalance_once(&queues.handles, &queues.names);
        assert_eq!(raised, Some(0), "the full budgeted queue gains");
        assert_eq!(fixed.limit_bytes(), JOB_EDGE_LIMIT, "the fixed queue is untouched");
    }

    /// A queue whose step declared a limit below the rebalancer's floor keeps it
    /// through the budget pass; as the emptiest queue it must neither donate
    /// (it is already under the floor) nor be grown to the floor.
    #[test]
    fn rebalancer_leaves_a_sub_floor_queue_alone() {
        use crate::queues::{BoundedQueueHandle, ByteBoundedQueue, ItemQueue};
        let full = Arc::new(ByteBoundedQueue::<Vec<u8>>::new(10 << 20));
        full.try_push(vec![0u8; 9 << 20]).unwrap();
        let small = Arc::new(ByteBoundedQueue::<Vec<u8>>::new(512));
        let handles: Vec<Arc<dyn BoundedQueueHandle>> = vec![
            Arc::clone(&full) as Arc<dyn BoundedQueueHandle>,
            Arc::clone(&small) as Arc<dyn BoundedQueueHandle>,
        ];
        assert_eq!(rebalance_once(&handles, &["full", "small"]), None);
        assert_eq!(full.limit_bytes(), 10 << 20);
        assert_eq!(small.limit_bytes(), 512);
    }

    /// A sub-floor queue that ranks emptiest must not block the tick: the
    /// donor is the emptiest queue that can actually give bytes.
    #[test]
    fn rebalancer_skips_an_ineligible_emptiest_queue() {
        use crate::queues::{BoundedQueueHandle, ByteBoundedQueue, ItemQueue};
        let full = Arc::new(ByteBoundedQueue::<Vec<u8>>::new(10 << 20));
        full.try_push(vec![0u8; 9 << 20]).unwrap();
        let small = Arc::new(ByteBoundedQueue::<Vec<u8>>::new(512));
        let donor = Arc::new(ByteBoundedQueue::<Vec<u8>>::new(16 << 20));
        donor.try_push(vec![0u8; 1 << 20]).unwrap();
        let handles: Vec<Arc<dyn BoundedQueueHandle>> = vec![
            Arc::clone(&full) as Arc<dyn BoundedQueueHandle>,
            Arc::clone(&small) as Arc<dyn BoundedQueueHandle>,
            Arc::clone(&donor) as Arc<dyn BoundedQueueHandle>,
        ];
        let shift = (16u64 << 20) / 10;
        assert_eq!(rebalance_once(&handles, &["full", "small", "donor"]), Some(0));
        assert_eq!(full.limit_bytes(), (10 << 20) + shift, "the full queue gains");
        assert_eq!(donor.limit_bytes(), (16 << 20) - shift, "the eligible queue donates");
        assert_eq!(small.limit_bytes(), 512, "the sub-floor queue is untouched");
    }

    /// A channel a step reports reaches the contexts the runtime builds, through
    /// the erased adapter, and the monitor's in-flight probe counts its bytes:
    /// the probe the stall verdict reads, not a byte count handed to it.
    #[rstest]
    #[case::pool_contexts_bytes_held(false, Some(4096), 4096)]
    #[case::pool_contexts_empty_channel(false, Some(0), 0)]
    #[case::pool_contexts_no_channel(false, None, 0)]
    #[case::fused_contexts_bytes_held(true, Some(4096), 4096)]
    fn side_channels_flow_through_erased_step_into_contexts(
        #[case] fused: bool,
        #[case] held: Option<u64>,
        #[case] expected_bytes: u64,
    ) {
        use crate::runtime::contexts::{build_chain_contexts, build_chain_contexts_fused};
        use crate::topology::{BranchIdx, ChainGraph};

        let ch = held.map(|b| Arc::new(FakeChannel(b, "inbox")) as Arc<dyn crate::SideChannel>);
        let mut graph = ChainGraph::new();
        let src = graph.register_step("ChannelStep", 1);
        let sink = graph.register_step("U32Sink", 0);
        graph.wire(src, BranchIdx(0), sink);
        let steps: Vec<Box<dyn ErasedStep>> = vec![
            Box::new(TypedStep::new(ChannelStep(ch.clone()))),
            Box::new(TypedStep::new(U32Sink)),
        ];
        let contexts = if fused {
            build_chain_contexts_fused(&steps, &graph)
        } else {
            build_chain_contexts(&steps, &graph, InstrumentationLevel::Off, false)
        };
        assert_eq!(contexts.side_channels.len(), usize::from(ch.is_some()));
        assert_eq!(in_flight_bytes(&contexts), expected_bytes);
    }

    #[rstest]
    #[case::with_stats(true)]
    #[case::without_stats(false)]
    fn stall_snapshot_names_side_channel(#[case] with_stats: bool) {
        let stats = PipelineStats::new(vec![]);
        let channels: Vec<Arc<dyn crate::SideChannel>> =
            vec![Arc::new(FakeChannel(4096, "fanout inbox of Sort"))];
        let lines = stall_snapshot_lines(with_stats.then_some(&stats), &channels);
        let expected = "side channel: fanout inbox of Sort (4096 bytes in flight)";
        assert!(lines.iter().any(|l| l == expected), "snapshot: {}", lines.join("\n"));
    }

    #[test]
    fn classify_stall_stuck_work_below_fatal_only_warns() {
        // No progress with work stuck, but the stall has not persisted long
        // enough to be sure it is a wedge rather than one slow dispatch.
        assert_eq!(
            classify_stall(false, 15, 10, 60, InFlight::bytes(4096), false),
            StallVerdict::Stalled
        );
    }

    #[test]
    fn classify_stall_below_warn_threshold_keeps_watching() {
        // Stalled with stuck work but not yet past the warn threshold: no-op.
        assert_eq!(
            classify_stall(false, 5, 10, 60, InFlight::bytes(4096), false),
            StallVerdict::Watching
        );
    }

    #[test]
    fn classify_stall_stuck_work_past_fatal_is_wedged() {
        // No progress with work stuck for >= the fatal threshold: a genuine
        // wedge — fail fast instead of hanging forever.
        assert_eq!(
            classify_stall(false, 60, 10, 60, InFlight::bytes(4096), false),
            StallVerdict::Wedged
        );
    }

    /// L2.4: a Detached step legitimately blocked on EMPTY input (slow upstream)
    /// must NOT trip the monitor. The Detached merge's data flows through the
    /// internal `SortMergeSlot` table — invisible to `in_flight_bytes` — and its
    /// framework input edge (setup events) is drained early, so while it waits
    /// for decompress the byte-bounded edges feeding it are EMPTY:
    /// nothing in flight → `Starving` (progress-shaped), never `Wedged`,
    /// no matter how long the wait. The starvation guard already encodes this;
    /// this test pins the Detached interpretation against a regression.
    #[test]
    fn monitor_no_false_positive_on_idle_detached() {
        // Long stall, well past the fatal threshold, but nothing is stuck on a
        // visible byte-bounded edge (the Detached step is parked on its empty
        // input). Must be Starving, not Wedged.
        assert_eq!(
            classify_stall(false, 600, 10, 60, InFlight::bytes(0), false),
            StallVerdict::Starving
        );
        // And the instant the slow producer feeds it, global progress advances.
        assert_eq!(
            classify_stall(true, 600, 10, 60, InFlight::bytes(0), false),
            StallVerdict::Progressing
        );
    }

    /// L2.4 (revision item 10): a *genuine* wedge of the Detached merge still
    /// trips fatal. If the merge is truly stuck, its pool upstream (decompress)
    /// can't push to the full slots either, so the byte-bounded spill→decompress
    /// edge stays FULL with no progress — `in_flight_bytes > 0` past the fatal
    /// window → `Wedged`. The slot-table blindness does not hide a real wedge,
    /// because the upstream byte edge always reflects it.
    #[test]
    fn monitor_still_trips_on_genuine_detached_wedge() {
        assert_eq!(
            classify_stall(false, 60, 10, 60, InFlight::bytes(1_048_576), false),
            StallVerdict::Wedged
        );
    }

    /// A step with a single output branch of the given `QueueSpec`, used to
    /// exercise the monitor-visibility transport check.
    fn step_with_output_spec(
        name: &'static str,
        spec: QueueSpec,
    ) -> Box<dyn crate::erased::ErasedStep> {
        #[derive(Clone)]
        struct SpecStep {
            name: &'static str,
            spec: QueueSpec,
        }
        impl Step for SpecStep {
            type Input = u32;
            type Outputs = Single<u32>;
            fn profile(&self) -> StepProfile {
                StepProfile {
                    name: self.name,
                    kind: StepKind::Serial,
                    sticky: false,
                    output_queues: vec![self.spec],
                    branch_ordering: vec![BranchOrdering::None],
                }
            }
            fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
                Ok(StepOutcome::NoProgress)
            }
        }
        Box::new(crate::erased::TypedStep::new(SpecStep { name, spec }))
    }

    /// A `ChainGraph` whose per-step branch count matches each step's declared
    /// `output_queues` length — the common shape where every branch has a spec.
    fn graph_matching_specs(
        steps: &[Box<dyn crate::erased::ErasedStep>],
    ) -> crate::topology::ChainGraph {
        let mut g = crate::topology::ChainGraph::new();
        for step in steps {
            g.register_step(step.profile().name, step.profile().output_queues.len());
        }
        g
    }

    #[test]
    fn first_monitor_blind_transport_finds_count_and_unbounded() {
        // All-ByteBounded: every transport is monitor-visible.
        let visible = vec![
            step_with_output_spec("A", QueueSpec::ByteBounded { limit_bytes: 1 << 20 }),
            step_with_output_spec("B", QueueSpec::ByteBounded { limit_bytes: 1 << 20 }),
        ];
        assert!(first_monitor_blind_transport(&visible, &graph_matching_specs(&visible)).is_none());

        // A CountBounded branch is flagged (it registers no byte probe).
        let with_count = vec![
            step_with_output_spec("A", QueueSpec::ByteBounded { limit_bytes: 1 << 20 }),
            step_with_output_spec("Blind", QueueSpec::CountBounded { capacity: 8 }),
        ];
        let (name, spec) =
            first_monitor_blind_transport(&with_count, &graph_matching_specs(&with_count)).unwrap();
        assert_eq!(name, "Blind");
        assert!(matches!(spec, QueueSpec::CountBounded { .. }));

        // Unbounded is flagged too.
        let with_unbounded = vec![step_with_output_spec("U", QueueSpec::Unbounded)];
        assert!(
            first_monitor_blind_transport(&with_unbounded, &graph_matching_specs(&with_unbounded))
                .is_some()
        );
    }

    #[test]
    fn first_monitor_blind_transport_flags_implicit_unbounded_branch() {
        // A step whose graph branch count exceeds its declared `output_queues`:
        // the extra branch resolves to `QueueSpec::Unbounded` (matching `dag()`
        // and context-building), which is monitor-blind and must be flagged even
        // though the step declared only one explicit, ByteBounded spec.
        let steps = vec![step_with_output_spec(
            "HasImplicitBranch",
            QueueSpec::ByteBounded { limit_bytes: 1 << 20 },
        )];
        let mut graph = crate::topology::ChainGraph::new();
        graph.register_step("HasImplicitBranch", 2); // 2 branches, 1 explicit spec
        let (name, spec) = first_monitor_blind_transport(&steps, &graph).unwrap();
        assert_eq!(name, "HasImplicitBranch");
        assert!(matches!(spec, QueueSpec::Unbounded), "implicit 2nd branch is Unbounded");
    }

    #[test]
    fn ensure_monitor_visible_transports_ok_for_all_byte_bounded() {
        // The armed-monitor invariant holds (returns Ok) when every output
        // transport is ByteBounded.
        let steps = vec![
            step_with_output_spec("A", QueueSpec::ByteBounded { limit_bytes: 1 << 20 }),
            step_with_output_spec("B", QueueSpec::ByteBounded { limit_bytes: 1 << 20 }),
        ];
        assert!(ensure_monitor_visible_transports(&steps, &graph_matching_specs(&steps)).is_ok());
    }

    #[test]
    fn ensure_monitor_visible_transports_errs_on_count_bounded() {
        // A monitor-blind transport on an armed pipeline is rejected with a
        // graceful error (in every build, release included) instead of silently
        // losing the wedge verdict or crashing the process.
        let steps = vec![step_with_output_spec("Blind", QueueSpec::CountBounded { capacity: 8 })];
        let err = ensure_monitor_visible_transports(&steps, &graph_matching_specs(&steps))
            .expect_err("a CountBounded transport on an armed pipeline must be rejected");
        assert!(
            matches!(err, PipelineError::MonitorBlindTransport { step: "Blind", .. }),
            "expected MonitorBlindTransport for the blind step, got {err:?}"
        );
    }

    /// Arming the monitor must enforce the monitor-visible-transport invariant
    /// even with no stats handle attached.
    ///
    /// This goes through `Pipeline::run` rather than calling
    /// `ensure_monitor_visible_transports` directly on purpose: the helper's own
    /// unit tests above pass whatever condition guards the *call site*, so they
    /// cannot catch a guard that skips the check. Only a run-level test can.
    ///
    /// The failure it pins is silent, which is what makes it worth a test: on a
    /// blind edge `in_flight_bytes` reports 0, `classify_stall` reads that as
    /// `Starving`, and `Starving` resets the stall clock on every poll — so an
    /// armed monitor would watch a wedged pipeline forever and never fail it.
    ///
    /// The converse — that a blind transport is still legal on a *disarmed* run
    /// — needs no test of its own: most chains in this suite pair a
    /// `CountBounded` edge with the default `deadlock_timeout_secs: 0`, so an
    /// over-broad guard would fail them by the hundred.
    #[test]
    fn pipeline_run_rejects_a_monitor_blind_transport_without_stats() {
        // `StubSource` declares `CountBounded`, which the byte-accounting probe
        // cannot see. The chain never terminates (`StubSinkU32` always reports
        // `NoProgress`), which is fine here and load-bearing for the assertion:
        // the transport check runs before any worker is spawned, so a passing
        // run proves the rejection happened at startup rather than after any
        // work.
        let builder = PipelineBuilder::new();
        builder.chain(StubSource).chain(StubSinkU32).into_sink_marker();
        let pipeline = builder.build().unwrap();

        let err = pipeline
            .run(PipelineConfig {
                threads: 2,
                stats: None,
                deadlock_timeout_secs: 5,
                ..Default::default()
            })
            .expect_err("an armed monitor on a blind transport must fail the run");
        assert!(
            matches!(err, PipelineError::MonitorBlindTransport { step: "Source", .. }),
            "expected MonitorBlindTransport for the blind source, got {err:?}",
        );
    }

    /// A heap-carrying item, so items queued behind a blocked sink register as
    /// in-flight bytes (a bare `u32` has `heap_size` 0 and would read as
    /// `Starving`, which never fails the run).
    struct HeapItem(#[allow(dead_code)] Vec<u8>);
    impl HeapSize for HeapItem {
        fn heap_size(&self) -> usize {
            self.0.len()
        }
    }

    /// Serial byte-bounded source emitting `remaining` [`HeapItem`]s.
    struct HeapItemSource {
        remaining: u32,
    }
    impl Step for HeapItemSource {
        type Input = ();
        type Outputs = Single<HeapItem>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "HeapItemSource",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 20 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            if self.remaining == 0 {
                return Ok(StepOutcome::Finished);
            }
            if ctx.outputs.push(HeapItem(vec![0; 1024])).is_ok() {
                self.remaining -= 1;
                Ok(StepOutcome::Progress)
            } else {
                Ok(StepOutcome::NoProgress)
            }
        }
    }

    /// Serial sink whose first write blocks for `block_for` inside
    /// [`crate::liveness::external_wait`] — a stand-in for a `write(2)` on a
    /// full pipe whose reader is slow, or a slow parallel filesystem.
    struct ExternallyBlockedSink {
        block_for: std::time::Duration,
        blocked: bool,
        received: Arc<AtomicU32>,
    }
    impl Step for ExternallyBlockedSink {
        type Input = HeapItem;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "ExternallyBlockedSink",
                kind: StepKind::Serial,
                sticky: true,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            if let Some(_item) = ctx.input.pop() {
                if !self.blocked {
                    self.blocked = true;
                    crate::liveness::external_wait(|| std::thread::sleep(self.block_for));
                }
                self.received.fetch_add(1, AtomicOrd::Relaxed);
                return Ok(StepOutcome::Progress);
            }
            if ctx.input.is_drained() {
                return Ok(StepOutcome::Finished);
            }
            Ok(StepOutcome::NoProgress)
        }
    }

    /// Issue #1068: a step blocked on I/O outside the pipeline (a full output
    /// pipe whose reader is still loading an index, a spill write stuck on a
    /// slow parallel filesystem) is waiting on the outside world, not wedged.
    /// The monitor must not fail the run however long the wait lasts, even
    /// with work queued behind it.
    ///
    /// The wait (8 s) outlasts the fatal window (6 × 1 s); before the fix the
    /// run failed with `TimedOut`.
    #[test]
    fn monitor_does_not_fail_a_step_blocked_on_external_io() {
        const ITEMS: u32 = 64;
        let received = Arc::new(AtomicU32::new(0));
        let builder = PipelineBuilder::new();
        builder
            .chain(HeapItemSource { remaining: ITEMS })
            .chain(ExternallyBlockedSink {
                block_for: std::time::Duration::from_secs(8),
                blocked: false,
                received: Arc::clone(&received),
            })
            .into_sink_marker();
        let pipeline = builder.build().unwrap();

        let result = pipeline.run(PipelineConfig {
            threads: 2,
            deadlock_timeout_secs: 1,
            ..Default::default()
        });

        assert!(result.is_ok(), "an external wait must not fail the run: {:?}", result.err());
        assert_eq!(received.load(AtomicOrd::Relaxed), ITEMS);
    }

    #[test]
    fn apply_stall_verdict_wedged_records_timeout_and_cancels() {
        use crate::signal::PipelineError;
        let stats = PipelineStats::new(vec![]);
        let signal = PipelineSignal::new();
        let now = std::time::Instant::now();
        let mut mon_state = StallMonitorState {
            last_total: 0,
            stall_start: now,
            last_warn: None,
            external_since: None,
        };

        let stop = apply_stall_verdict(
            StallVerdict::Wedged,
            now,
            0,
            60,
            InFlight::bytes(4096),
            std::time::Duration::from_secs(10),
            Some(&stats),
            &[],
            &signal,
            &mut mon_state,
        );

        assert!(stop, "a wedge must stop the monitor");
        assert!(signal.is_done(), "a wedge must make workers observe is_done()");
        match signal.outcome() {
            Some(PipelineError::TimedOut { stalled_secs }) => assert_eq!(*stalled_secs, 60),
            other => panic!("expected TimedOut, got {other:?}"),
        }
        // Exercises the `TimedOut` Display arm.
        assert!(signal.outcome().unwrap().to_string().contains("no progress"));
    }

    #[test]
    fn apply_stall_verdict_stalled_warns_once_per_window() {
        let stats = PipelineStats::new(vec![]);
        let signal = PipelineSignal::new();
        let now = std::time::Instant::now();
        let mut mon_state = StallMonitorState {
            last_total: 0,
            stall_start: now,
            last_warn: None,
            external_since: None,
        };
        let warn = std::time::Duration::from_secs(10);

        // First stall in the window arms the throttle without failing the run.
        let stop = apply_stall_verdict(
            StallVerdict::Stalled,
            now,
            0,
            15,
            InFlight::bytes(4096),
            warn,
            Some(&stats),
            &[],
            &signal,
            &mut mon_state,
        );
        assert!(!stop);
        assert!(mon_state.last_warn.is_some(), "a stall must arm the warn throttle");
        assert!(!signal.is_done(), "a stall must not fail the run");

        // A second stall inside the same window must not re-arm (no re-warn).
        let armed = mon_state.last_warn;
        let stop2 = apply_stall_verdict(
            StallVerdict::Stalled,
            now,
            0,
            16,
            InFlight::bytes(4096),
            warn,
            Some(&stats),
            &[],
            &signal,
            &mut mon_state,
        );
        assert!(!stop2);
        assert_eq!(mon_state.last_warn, armed, "must not re-warn within the same window");
    }

    /// Issue #1068: an external wait never fails the run, but one that outlasts
    /// the warn window is reported (once per window), so a reader or filesystem
    /// that hangs for good is visible at the default log level rather than
    /// leaving the run silently idle.
    #[test]
    fn apply_stall_verdict_external_wait_warns_after_the_window_but_never_fails() {
        let signal = PipelineSignal::new();
        let t0 = std::time::Instant::now();
        let warn = std::time::Duration::from_secs(10);
        let mut mon_state = StallMonitorState {
            last_total: 0,
            stall_start: t0,
            last_warn: None,
            external_since: None,
        };
        let poll = |at_secs: u64, mon_state: &mut StallMonitorState| {
            let at = t0 + std::time::Duration::from_secs(at_secs);
            let stop = apply_stall_verdict(
                StallVerdict::ExternalWait,
                at,
                0,
                0,
                InFlight::bytes(4096),
                warn,
                None,
                &[],
                &signal,
                mon_state,
            );
            assert!(!stop, "an external wait must never stop the monitor");
        };

        poll(2, &mut mon_state);
        assert_eq!(mon_state.external_since, Some(t0 + std::time::Duration::from_secs(2)));
        assert!(mon_state.last_warn.is_none(), "no report inside the warn window");

        poll(12, &mut mon_state);
        let first = mon_state.last_warn.expect("a wait past the warn window is reported");

        poll(15, &mut mon_state);
        assert_eq!(mon_state.last_warn, Some(first), "at most one report per window");

        poll(600, &mut mon_state);
        assert!(mon_state.last_warn > Some(first), "a long wait keeps being reported");
        assert!(!signal.is_done(), "however long it lasts, the run is not failed");
        assert_eq!(
            mon_state.stall_start,
            t0 + std::time::Duration::from_mins(10),
            "the wedge clock restarts at every external-wait poll"
        );
    }

    /// When the external wait ends without progress, the next verdict clears
    /// the wait so a later one is timed afresh.
    #[test]
    fn apply_stall_verdict_clears_the_external_wait_on_any_other_verdict() {
        let signal = PipelineSignal::new();
        let t0 = std::time::Instant::now();
        let warn = std::time::Duration::from_secs(10);
        let mut mon_state = StallMonitorState {
            last_total: 0,
            stall_start: t0,
            last_warn: None,
            external_since: Some(t0),
        };
        apply_stall_verdict(
            StallVerdict::Watching,
            t0 + std::time::Duration::from_secs(1),
            0,
            1,
            InFlight::bytes(4096),
            warn,
            None,
            &[],
            &signal,
            &mut mon_state,
        );
        assert_eq!(mon_state.external_since, None);
    }

    #[test]
    fn apply_stall_verdict_progressing_and_starving_reset_the_clock() {
        let stats = PipelineStats::new(vec![]);
        let signal = PipelineSignal::new();
        let t0 = std::time::Instant::now();
        let warn = std::time::Duration::from_secs(10);
        let mut mon_state = StallMonitorState {
            last_total: 0,
            stall_start: t0,
            last_warn: Some(t0),
            external_since: None,
        };

        // Progress advances the watermark and clears the warn throttle.
        let later = t0 + std::time::Duration::from_secs(5);
        let stop = apply_stall_verdict(
            StallVerdict::Progressing,
            later,
            42,
            0,
            InFlight::bytes(0),
            warn,
            Some(&stats),
            &[],
            &signal,
            &mut mon_state,
        );
        assert!(!stop);
        assert_eq!(mon_state.last_total, 42);
        assert_eq!(mon_state.stall_start, later);
        assert!(mon_state.last_warn.is_none());
        assert!(!signal.is_done());

        // Starvation (nothing in flight) resets the clock without failing.
        mon_state.last_warn = Some(t0);
        let even_later = later + std::time::Duration::from_secs(5);
        let stop2 = apply_stall_verdict(
            StallVerdict::Starving,
            even_later,
            99,
            0,
            InFlight::bytes(0),
            warn,
            Some(&stats),
            &[],
            &signal,
            &mut mon_state,
        );
        assert!(!stop2);
        assert_eq!(mon_state.stall_start, even_later);
        assert!(mon_state.last_warn.is_none());
        assert!(!signal.is_done());
    }

    #[test]
    fn in_flight_bytes_counts_transport_and_reorder_stash() {
        // The wedge-vs-starvation signal must include the reorder overflow
        // stash, not just transport queues — items can sit in a reorder buffer
        // (waiting for a missing serial) while every transport reads empty.
        use crate::item::HeapSize;
        use crate::queues::{BoundedQueueHandle, ByteBoundedQueue, CountBoundedQueue, ItemQueue};
        use crate::reorder::{ReorderCapHandle, ReorderStage, Sequenced};
        use crate::runtime::contexts::{ChainContexts, RegisteredQueue};
        use crate::topology::{BranchIdx, StepIdx};

        #[derive(Debug)]
        struct Heavy(Vec<u8>);
        impl HeapSize for Heavy {
            fn heap_size(&self) -> usize {
                self.0.len()
            }
        }

        // Transport queue holding 200 bytes.
        let transport = Arc::new(ByteBoundedQueue::<Heavy>::new(10_000));
        transport.try_push(Heavy(vec![0u8; 200])).unwrap();
        assert_eq!(transport.current_bytes(), 200);

        // Reorder stage with 300 bytes stuck in its overflow stash: with
        // next_serial (0) absent and the inner transport (cap 1) full, the
        // second push overflows into the buffer.
        let inner: Arc<dyn ItemQueue<Sequenced<Heavy>>> =
            Arc::new(CountBoundedQueue::<Sequenced<Heavy>>::new(1));
        let reorder = Arc::new(ReorderStage::with_admission(
            inner,
            crate::ordered_admission::EdgeBound::Unbounded,
            100_000,
        ));
        reorder.try_push(5, Heavy(vec![0u8; 100])).unwrap(); // -> inner transport
        reorder.try_push(6, Heavy(vec![0u8; 300])).unwrap(); // -> overflow stash
        assert_eq!(reorder.current_buffer_bytes(), 300);

        let handle: Arc<dyn BoundedQueueHandle> = transport.clone();
        let cap: Arc<dyn ReorderCapHandle> = reorder.clone();
        let rq = RegisteredQueue {
            producer_step_name: "test",
            producer_step: StepIdx(0),
            branch: BranchIdx(0),
            handle,
            reorder_cap: Some(cap),
            budgeted: true,
        };
        let contexts = ChainContexts {
            inputs: vec![],
            outputs: vec![],
            bounded_queues: vec![rq],
            holder_only_queues: vec![],
            edges: vec![],
            step_counters: vec![],
            side_channels: vec![],
            ordered_gates: Vec::new(),
        };
        // 200 (transport) + 300 (reorder stash).
        assert_eq!(in_flight_bytes(&contexts), 500);

        // An empty registry reads zero — the starvation (idle) signal.
        let empty = ChainContexts {
            inputs: vec![],
            outputs: vec![],
            bounded_queues: vec![],
            holder_only_queues: vec![],
            edges: vec![],
            step_counters: vec![],
            side_channels: vec![],
            ordered_gates: Vec::new(),
        };
        assert_eq!(in_flight_bytes(&empty), 0);
    }

    // ─────────────────────────────────────────────────────────────────────────
    // Tick-telemetry end-to-end wiring (Task 8).
    // ─────────────────────────────────────────────────────────────────────────

    /// Serial source emitting `remaining..0` (one item per `try_run`) through a
    /// byte-bounded edge, then `Finished`.
    #[derive(Clone)]
    struct TeleSource {
        remaining: u32,
    }
    impl Step for TeleSource {
        type Input = ();
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "TeleSource",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 64 * 1024 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            if self.remaining == 0 {
                return Ok(StepOutcome::Finished);
            }
            match ctx.outputs.push(self.remaining) {
                Ok(()) => {
                    self.remaining -= 1;
                    Ok(StepOutcome::Progress)
                }
                Err(_full) => Ok(StepOutcome::NoProgress),
            }
        }
    }

    /// Serial pass-through: pop one item and push it on, holding it across a
    /// full-output backpressure tick so no item is lost; `Finished` once input
    /// drains and nothing is held.
    #[derive(Clone)]
    struct TeleMiddle {
        held: Option<u32>,
    }
    impl Step for TeleMiddle {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "TeleMiddle",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 64 * 1024 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            if let Some(v) = self.held.take() {
                if ctx.outputs.push(v).is_err() {
                    self.held = Some(v);
                    return Ok(StepOutcome::NoProgress);
                }
                return Ok(StepOutcome::Progress);
            }
            match ctx.input.pop() {
                Some(n) => {
                    if ctx.outputs.push(n).is_err() {
                        self.held = Some(n);
                    }
                    Ok(StepOutcome::Progress)
                }
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
    }

    /// Serial sink counting every item it receives.
    #[derive(Clone)]
    struct TeleSink {
        received: Arc<std::sync::Mutex<u32>>,
    }
    impl Step for TeleSink {
        type Input = u32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "TeleSink",
                kind: StepKind::Serial,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            match ctx.input.pop() {
                Some(_n) => {
                    *self.received.lock().expect("sink mutex not poisoned") += 1;
                    Ok(StepOutcome::Progress)
                }
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
    }

    #[test]
    fn run_emits_telemetry_for_two_workers() {
        use std::time::Duration;

        use crate::runtime::telemetry::TelemetryConfig;

        const N: u32 = 50_000;

        let dir = std::env::temp_dir().join(format!(
            "fgumi-run-tele-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        std::fs::create_dir_all(&dir).expect("temp dir");
        let stem = dir.join("run");

        let received = Arc::new(std::sync::Mutex::new(0u32));
        let builder = PipelineBuilder::new();
        builder
            .chain(TeleSource { remaining: N })
            .chain(TeleMiddle { held: None })
            .chain(TeleSink { received: Arc::clone(&received) })
            .into_sink_marker();
        let pipeline = builder.build().expect("pipeline build");

        let mut cfg = PipelineConfig { threads: 2, ..Default::default() };
        cfg.instrumentation = InstrumentationLevel::Summary;
        cfg.telemetry =
            Some(TelemetryConfig { stem: stem.clone(), interval: Duration::from_millis(5) });

        pipeline.run(cfg).expect("pipeline run");

        // Every emitted item reached the sink (correctness, not just timing).
        assert_eq!(*received.lock().unwrap(), N, "sink received every item");

        // All six tick-telemetry TSVs exist (the four per-tick files plus the two
        // write-once files `steps` and `counter_names`).
        for suffix in ["summary", "edges", "workers", "steps", "counters", "counter_names"] {
            let path = dir.join(format!("run.ticks.{suffix}.tsv"));
            assert!(std::fs::metadata(&path).is_ok(), "missing {}", path.display());
        }

        // The workers TSV emits a row per worker per tick: with `threads = 2`
        // both worker 0 and worker 1 must appear.
        let workers = std::fs::read_to_string(dir.join("run.ticks.workers.tsv")).unwrap();
        let mut lines = workers.lines();
        let header = lines.next().expect("workers header");
        // The `role` column sits right after `worker` (col 2 → col 3).
        let cols: Vec<&str> = header.split('\t').collect();
        assert_eq!(cols.get(2).copied(), Some("worker"), "col 2 is worker, header: {header}");
        assert_eq!(cols.get(3).copied(), Some("role"), "col 3 is role, header: {header}");
        let data_rows: Vec<&str> = lines.collect();
        let worker_ids: std::collections::BTreeSet<&str> =
            data_rows.iter().filter_map(|l| l.split('\t').nth(2)).collect();
        assert!(worker_ids.contains("0"), "worker 0 row present, got {worker_ids:?}");
        assert!(worker_ids.contains("1"), "worker 1 row present, got {worker_ids:?}");
        // This pipeline has no Detached steps, so every worker is a pool thread:
        // each row's `role` (col 3) must read `pool`.
        for row in &data_rows {
            let role = row.split('\t').nth(3).expect("role column");
            assert_eq!(role, "pool", "pool-worker row must be labeled pool, row: {row}");
        }

        // Funnel: the summary TSV accounts for items flowing through, bounded by
        // the known total N. `reads_in` is the source edge's cumulative pushed
        // items, `reads_out` the sink edge's cumulative popped items; both climb
        // over the run and the last emitted tick can precede the final drain, so
        // the sound assertion is a bound (in (0, N]) plus the funnel invariant
        // `reads_out <= reads_in` (the sink cannot pop more than the source
        // pushed). Columns: tick,t_ms,dt_ms,reads_in,reads_out,...
        let summary = std::fs::read_to_string(dir.join("run.ticks.summary.tsv")).unwrap();
        let last = summary.lines().last().expect("summary has at least one data row");
        let scols: Vec<&str> = last.split('\t').collect();
        let reads_in: u64 = scols[3].parse().expect("reads_in column parses");
        let reads_out: u64 = scols[4].parse().expect("reads_out column parses");
        assert!(reads_in > 0 && reads_in <= u64::from(N), "reads_in in (0, N], row: {last}");
        assert!(reads_out > 0 && reads_out <= reads_in, "reads_out in (0, reads_in], row: {last}");

        std::fs::remove_dir_all(&dir).ok();
    }

    // A chain with a Detached step, run with telemetry on, must sample the
    // detached driver's own board slot with role == "detached". This is the
    // role == "detached" counterpart to `run_emits_telemetry_for_two_workers`'s
    // role == "pool" assertion, and it pins the detached-driver sampling fix
    // (the off-pool sort spine is invisible in the telemetry without it — a
    // regression here silently reverts detached threads to unsampled). It also
    // exercises telemetry with `instrumentation` left at its `Off` default,
    // covering the telemetry-without-instrumentation path on the scheduled route.
    #[test]
    fn telemetry_samples_detached_driver_role() {
        use std::time::Duration;

        use crate::runtime::telemetry::TelemetryConfig;

        const N: u32 = 50_000;

        let dir = std::env::temp_dir().join(format!(
            "fgumi-run-tele-detached-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        std::fs::create_dir_all(&dir).expect("temp dir");
        let stem = dir.join("run");

        let remaining = Arc::new(AtomicU32::new(N));
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);
        let builder = PipelineBuilder::new();
        builder
            .chain(SharedCountingSource { remaining: Arc::clone(&remaining) })
            .chain(DetachedPassThrough { held: None })
            .chain(sink.clone())
            .into_sink_marker();
        let pipeline = builder.build().expect("pipeline build");

        let mut cfg = PipelineConfig { threads: 2, ..Default::default() };
        cfg.telemetry =
            Some(TelemetryConfig { stem: stem.clone(), interval: Duration::from_millis(2) });
        pipeline.run(cfg).expect("pipeline run");
        assert_eq!(received.load(AtomicOrd::Relaxed), N, "sink received every item");

        // Some sampled row must carry the detached-driver role (col 3).
        let workers = std::fs::read_to_string(dir.join("run.ticks.workers.tsv")).unwrap();
        let mut lines = workers.lines();
        let header = lines.next().expect("workers header");
        let cols: Vec<&str> = header.split('\t').collect();
        assert_eq!(cols.get(3).copied(), Some("role"), "col 3 is role, header: {header}");
        let roles: std::collections::BTreeSet<&str> =
            lines.filter_map(|l| l.split('\t').nth(3)).collect();
        assert!(
            roles.contains("detached"),
            "a detached-driver row must be sampled, roles={roles:?}"
        );

        std::fs::remove_dir_all(&dir).ok();
    }

    // The `with_telemetry` / `with_rss_probe` builder helpers must actually
    // populate the `PipelineConfig` fields the run path reads.
    #[test]
    fn with_telemetry_and_rss_probe_set_config_fields() {
        use std::time::Duration;

        use crate::runtime::telemetry::TelemetryConfig;

        let cfg = PipelineConfig::default()
            .with_telemetry(TelemetryConfig {
                stem: std::path::PathBuf::from("s"),
                interval: Duration::from_millis(2),
            })
            .with_rss_probe(Arc::new(|| Some(123)));
        assert!(cfg.telemetry.is_some(), "with_telemetry sets the telemetry field");
        assert_eq!(cfg.telemetry.as_ref().unwrap().stem, std::path::PathBuf::from("s"));
        let probe = cfg.rss_probe.expect("with_rss_probe sets the probe");
        assert_eq!(probe(), Some(123));
    }

    // ─────────────────────────────────────────────────────────────────────
    // PoolPlacement: placement-aware storage, drain counters, hosting
    // ─────────────────────────────────────────────────────────────────────

    /// Serial source pinned to the reader worker (worker 0), emitting `1..=n`.
    /// With `finish_after` set it reports `Finished` only once that counter
    /// reaches `n`, so its `Finished` broadcast cannot stand in for a wake
    /// under test.
    struct ReaderSource {
        next: u32,
        n: u32,
        finish_after: Option<Arc<AtomicU32>>,
    }
    impl ReaderSource {
        fn new(n: u32) -> Self {
            Self { next: 0, n, finish_after: None }
        }
    }
    impl Step for ReaderSource {
        type Input = ();
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "ReaderSource",
                kind: StepKind::Serial,
                sticky: true,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 16 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn affinity(&self) -> crate::step::Affinity {
            crate::step::Affinity::Reader
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            if self.next >= self.n {
                if let Some(done) = &self.finish_after
                    && done.load(AtomicOrd::Acquire) < self.n
                {
                    std::thread::sleep(std::time::Duration::from_millis(1));
                    return Ok(StepOutcome::NoProgress);
                }
                return Ok(StepOutcome::Finished);
            }
            match ctx.outputs.push(self.next + 1) {
                Ok(()) => {
                    self.next += 1;
                    Ok(StepOutcome::Progress)
                }
                Err(_) => Ok(StepOutcome::NoProgress),
            }
        }
    }

    /// What the excluding step does at a given item.
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum Inject {
        Nothing,
        PanicAt(u32),
        ErrAt(u32),
    }

    type Names = Arc<parking_lot::Mutex<std::collections::BTreeSet<String>>>;
    type ThreadIds = Arc<parking_lot::Mutex<std::collections::HashSet<std::thread::ThreadId>>>;

    /// Parallel pass-through that opts into `ExcludeReader` and records the name
    /// (`None` names recorded as "<unnamed>") and the `ThreadId` of every thread
    /// that ran it. The id tells unnamed threads apart; the name does not.
    #[derive(Clone)]
    struct ExcludingPassThrough {
        threads: Names,
        ids: ThreadIds,
        held: Option<u32>,
        inject: Inject,
    }
    impl ExcludingPassThrough {
        fn new(threads: &Names, inject: Inject) -> Self {
            Self { threads: Arc::clone(threads), ids: Arc::default(), held: None, inject }
        }
        fn with_ids(self, ids: &ThreadIds) -> Self {
            Self { ids: Arc::clone(ids), ..self }
        }
    }
    impl Step for ExcludingPassThrough {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "ExcludingPassThrough",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 16 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn pool_placement(&self) -> crate::step::PoolPlacement {
            crate::step::PoolPlacement::ExcludeReader
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            self.threads
                .lock()
                .insert(std::thread::current().name().unwrap_or("<unnamed>").to_owned());
            self.ids.lock().insert(std::thread::current().id());
            if let Some(v) = self.held.take() {
                return match ctx.outputs.push(v) {
                    Ok(()) => Ok(StepOutcome::Progress),
                    Err(u) => {
                        self.held = Some(u.into_item());
                        Ok(StepOutcome::NoProgress)
                    }
                };
            }
            match ctx.input.pop() {
                Some(v) => {
                    match self.inject {
                        Inject::PanicAt(at) if at == v => panic!("injected panic at item {v}"),
                        Inject::ErrAt(at) if at == v => {
                            return Err(std::io::Error::new(
                                std::io::ErrorKind::InvalidData,
                                format!("injected error at item {v}"),
                            ));
                        }
                        _ => {}
                    }
                    match ctx.outputs.push(v) {
                        Ok(()) => Ok(StepOutcome::Progress),
                        Err(u) => {
                            self.held = Some(u.into_item());
                            Ok(StepOutcome::Progress)
                        }
                    }
                }
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
        fn new_worker_copy(&self) -> Self {
            Self { held: None, ..self.clone() }
        }
    }

    /// Move one item from `input` to `outputs`, re-offering a held one first.
    fn pass_one(
        held: &mut Option<u32>,
        input: &dyn crate::step::InputHandle<u32>,
        outputs: &crate::step::OutputHandles<Single<u32>>,
    ) -> StepOutcome {
        if let Some(v) = held.take() {
            return match outputs.push(v) {
                Ok(()) => StepOutcome::Progress,
                Err(u) => {
                    *held = Some(u.into_item());
                    StepOutcome::NoProgress
                }
            };
        }
        match input.pop() {
            Some(v) => {
                if let Err(u) = outputs.push(v) {
                    *held = Some(u.into_item());
                }
                StepOutcome::Progress
            }
            None if input.is_drained() => StepOutcome::Finished,
            None => StepOutcome::NoProgress,
        }
    }

    /// Detached pass-through on a shared driver labelled "coordtest".
    struct CoordPassThrough {
        held: Option<u32>,
    }
    impl Step for CoordPassThrough {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "CoordPassThrough",
                kind: StepKind::Detached,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 16 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn detached_group(&self) -> crate::step::DetachedGroup {
            crate::step::DetachedGroup::Shared("coordtest")
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            Ok(pass_one(&mut self.held, ctx.input, ctx.outputs))
        }
    }

    /// Detached pass-through on its own (`PerStep`) driver.
    struct PerStepPassThrough {
        held: Option<u32>,
    }
    impl Step for PerStepPassThrough {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "PerStepPass",
                kind: StepKind::Detached,
                sticky: false,
                output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 16 }],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            Ok(pass_one(&mut self.held, ctx.input, ctx.outputs))
        }
    }

    /// Detached sink on its own driver ("detsink") — keeps a chain off the fused
    /// path without being anyone's producer.
    struct DetachedCountingSink {
        seen: Arc<parking_lot::Mutex<Vec<u32>>>,
    }
    impl Step for DetachedCountingSink {
        type Input = u32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "DetachedSink",
                kind: StepKind::Detached,
                sticky: false,
                output_queues: vec![],
                branch_ordering: vec![],
            }
        }
        fn detached_group(&self) -> crate::step::DetachedGroup {
            crate::step::DetachedGroup::Shared("detsink")
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            match ctx.input.pop() {
                Some(v) => {
                    self.seen.lock().push(v);
                    Ok(StepOutcome::Progress)
                }
                None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
                None => Ok(StepOutcome::NoProgress),
            }
        }
    }

    impl SharedCountingSourceByteBounded {
        fn new(n: u32) -> Self {
            Self { remaining: Arc::new(AtomicU32::new(n)), pending: None }
        }
    }

    fn names(set: &Names) -> Vec<String> {
        set.lock().iter().cloned().collect()
    }

    fn assert_every_ordinal_once(seen: &[u32], n: u32) {
        let mut got = seen.to_vec();
        got.sort_unstable();
        assert_eq!(got, (1..=n).collect::<Vec<_>>(), "every ordinal 1..={n} exactly once");
    }

    /// The header line of step `name` in a `dag_at` rendering (not a branch
    /// line that merely mentions it as a consumer).
    fn dag_header<'a>(dag: &'a str, name: &str) -> &'a str {
        let needle = format!("] {name} ");
        dag.lines()
            .find(|l| l.contains(&needle) && l.contains("branches="))
            .unwrap_or_else(|| panic!("no header for {name}:\n{dag}"))
    }

    /// The `wake:` line that follows step `name`'s header.
    fn dag_wake_line<'a>(dag: &'a str, name: &str) -> &'a str {
        let header = dag_header(dag, name);
        dag.lines()
            .skip_while(|l| *l != header)
            .find(|l| l.trim_start().starts_with("wake:"))
            .expect("wake line")
    }

    /// At n = 3 the opted-in step never runs on worker 0 and
    /// every item arrives exactly once. The deterministic half — which workers
    /// hold a clone — is asserted from the plan the run uses.
    #[test]
    fn exclude_reader_skips_worker_zero_and_closes_output() {
        let seen: Names = Arc::default();
        let s2 = Arc::clone(&seen);
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);
        let sink2 = sink.clone();
        crate::tests::run_with_deadlock_timeout("exclude_reader n=3", move || {
            let b = PipelineBuilder::new();
            b.chain(ReaderSource::new(500))
                .chain(ExcludingPassThrough::new(&s2, Inject::Nothing))
                .chain(sink2)
                .into_sink_marker();
            let p = b.build().unwrap();
            let hosts = crate::runtime::placement::plan_parallel_hosts(
                &p.steps,
                &p.graph,
                &vec![None; p.steps.len()],
                3,
            );
            assert_eq!(hosts[1].workers, vec![1, 2]);
            p.run(PipelineConfig { threads: 3, ..Default::default() }).unwrap();
        });
        assert_received_every_ordinal_once(&sink, 500);
        let ran_on = names(&seen);
        assert!(
            !ran_on.is_empty()
                && ran_on.iter().all(|n| n == "fgumi-worker-1" || n == "fgumi-worker-2"),
            "ran on {ran_on:?}, not only on workers 1 and 2"
        );
    }

    /// Without a Reader step the hint is a no-op.
    #[test]
    fn exclude_reader_is_a_no_op_without_a_reader_step() {
        let seen: Names = Arc::default();
        let s2 = Arc::clone(&seen);
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);
        let sink2 = sink.clone();
        crate::tests::run_with_deadlock_timeout("exclude_reader without reader", move || {
            let b = PipelineBuilder::new();
            b.chain(SharedCountingSource { remaining: Arc::new(AtomicU32::new(500)) })
                .chain(ExcludingPassThrough::new(&s2, Inject::Nothing))
                .chain(sink2)
                .into_sink_marker();
            let p = b.build().unwrap();
            let hosts = crate::runtime::placement::plan_parallel_hosts(
                &p.steps,
                &p.graph,
                &vec![None; p.steps.len()],
                4,
            );
            assert_eq!(hosts[1].workers, vec![0, 1, 2, 3]);
            p.run(PipelineConfig { threads: 4, ..Default::default() }).unwrap();
        });
        assert_received_every_ordinal_once(&sink, 500);
    }

    /// At n = 2 excluding the reader leaves one clone (worker 1): the drain
    /// counter must be 1, not 2, or the output never closes.
    #[test]
    fn exclude_reader_at_two_workers_runs_one_clone_and_closes() {
        let seen: Names = Arc::default();
        let s2 = Arc::clone(&seen);
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);
        let sink2 = sink.clone();
        crate::tests::run_with_deadlock_timeout("exclude_reader n=2", move || {
            let b = PipelineBuilder::new();
            b.chain(ReaderSource::new(300))
                .chain(ExcludingPassThrough::new(&s2, Inject::Nothing))
                .chain(sink2)
                .into_sink_marker();
            b.build().unwrap().run(PipelineConfig { threads: 2, ..Default::default() }).unwrap();
        });
        assert_received_every_ordinal_once(&sink, 300);
        assert_eq!(names(&seen), vec!["fgumi-worker-1".to_owned()]);
    }

    /// At n = 1 with a Detached producer → the clone
    /// runs on that producer's driver, never on the caller (worker 0's) thread.
    #[test]
    fn exclude_reader_at_one_worker_hosts_on_the_producer_driver() {
        let seen: Names = Arc::default();
        let s2 = Arc::clone(&seen);
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);
        let sink2 = sink.clone();
        crate::tests::run_with_deadlock_timeout("exclude_reader n=1 hosted", move || {
            let b = PipelineBuilder::new();
            b.chain(ReaderSource::new(400))
                .chain(CoordPassThrough { held: None })
                .chain(ExcludingPassThrough::new(&s2, Inject::Nothing))
                .chain(sink2)
                .into_sink_marker();
            b.build().unwrap().run(PipelineConfig { threads: 1, ..Default::default() }).unwrap();
        });
        assert_received_every_ordinal_once(&sink, 400);
        assert_eq!(names(&seen), vec!["fgumi-driver-coordtest".to_owned()]);
    }

    /// At n = 1 with a pool Serial producer the clone runs on worker 0 (the
    /// caller thread on the one-worker path). The Detached sink keeps the chain
    /// off the fused path. Compared by `ThreadId`: the caller is unnamed, so a
    /// name cannot tell it from any other unnamed thread.
    #[test]
    fn exclude_reader_at_one_worker_without_a_detached_producer_runs_on_worker_zero() {
        let seen: Names = Arc::default();
        let ids: ThreadIds = Arc::default();
        let (s2, ids2) = (Arc::clone(&seen), Arc::clone(&ids));
        let got = Arc::new(parking_lot::Mutex::new(Vec::new()));
        let got2 = Arc::clone(&got);
        let caller = Arc::new(parking_lot::Mutex::new(None));
        let caller2 = Arc::clone(&caller);
        crate::tests::run_with_deadlock_timeout("exclude_reader n=1 pool producer", move || {
            *caller2.lock() = Some(std::thread::current().id());
            let b = PipelineBuilder::new();
            b.chain(ReaderSource::new(200))
                .chain(ExcludingPassThrough::new(&s2, Inject::Nothing).with_ids(&ids2))
                .chain(DetachedCountingSink { seen: got2 })
                .into_sink_marker();
            b.build().unwrap().run(PipelineConfig { threads: 1, ..Default::default() }).unwrap();
        });
        assert_every_ordinal_once(&got.lock(), 200);
        let caller = caller.lock().expect("the caller recorded its id");
        assert_eq!(
            ids.lock().iter().copied().collect::<Vec<_>>(),
            vec![caller],
            "the clone ran on the caller thread, and only there"
        );
    }

    /// The drain-counter init equals the closed-form clone count for
    /// every n × reader × producer kind, and the run closes. Rows without a
    /// Detached producer carry a Detached sink so t1 is scheduled, not fused.
    #[rstest]
    fn drain_counter_init_matches_hosts(
        #[values(1usize, 2, 4)] n: usize,
        #[values(true, false)] with_reader: bool,
        #[values(true, false)] detached_producer: bool,
    ) {
        let seen: Names = Arc::default();
        let got = Arc::new(parking_lot::Mutex::new(Vec::new()));
        let got2 = Arc::clone(&got);
        crate::tests::run_with_deadlock_timeout("drain_counter_init_matches_hosts", move || {
            let b = PipelineBuilder::new();
            let mid = ExcludingPassThrough::new(&seen, Inject::Nothing);
            let sink = DetachedCountingSink { seen: got2 };
            match (with_reader, detached_producer) {
                (true, true) => b
                    .chain(ReaderSource::new(200))
                    .chain(CoordPassThrough { held: None })
                    .chain(mid)
                    .chain(sink)
                    .into_sink_marker(),
                (true, false) => {
                    b.chain(ReaderSource::new(200)).chain(mid).chain(sink).into_sink_marker();
                }
                (false, true) => b
                    .chain(SharedCountingSourceByteBounded::new(200))
                    .chain(CoordPassThrough { held: None })
                    .chain(mid)
                    .chain(sink)
                    .into_sink_marker(),
                (false, false) => b
                    .chain(SharedCountingSourceByteBounded::new(200))
                    .chain(mid)
                    .chain(sink)
                    .into_sink_marker(),
            }
            let mid_idx = if detached_producer { 2 } else { 1 };
            let p = b.build().unwrap();
            let driver_of = crate::runtime::detached::driver_index_of(&p.steps);
            let hosts =
                crate::runtime::placement::plan_parallel_hosts(&p.steps, &p.graph, &driver_of, n);
            let inits = crate::runtime::placement::drain_counter_inits(&p.steps, &hosts);
            let expected = match (with_reader, n) {
                (true, 1) => 1,
                (true, n) => n - 1,
                (false, n) => n,
            };
            assert_eq!(
                inits[mid_idx], expected,
                "n={n} reader={with_reader} detached_producer={detached_producer}"
            );
            assert_eq!(
                hosts[mid_idx].driver.is_some(),
                with_reader && n == 1 && detached_producer,
                "hosted exactly when excluding the reader leaves no worker and the producer \
                 is Detached"
            );
            // A chain whose Parallel step is hosted must never fuse at t1.
            if hosts[mid_idx].driver.is_some() {
                assert!(!crate::runtime::fused::should_fuse_single_thread(
                    1,
                    InstrumentationLevel::Off,
                    false,
                    &p.steps,
                    &p.graph,
                ));
            }
            p.run(PipelineConfig { threads: n, ..Default::default() }).unwrap();
        });
        assert_every_ordinal_once(&got.lock(), 200);
    }

    /// A panic in the hosted clone cancels and re-raises.
    #[test]
    fn hosted_clone_panic_propagates_and_cancels() {
        let seen: Names = Arc::default();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            crate::tests::run_with_deadlock_timeout("hosted panic", {
                let seen = Arc::clone(&seen);
                move || {
                    let b = PipelineBuilder::new();
                    b.chain(ReaderSource::new(100))
                        .chain(CoordPassThrough { held: None })
                        .chain(ExcludingPassThrough::new(&seen, Inject::PanicAt(50)))
                        .chain(ParallelCountingSink::new(&Arc::new(AtomicU32::new(0))))
                        .into_sink_marker();
                    let _ =
                        b.build().unwrap().run(PipelineConfig { threads: 1, ..Default::default() });
                }
            });
        }));
        let payload = result.expect_err("the injected panic must propagate out of run()");
        let msg = payload.downcast_ref::<String>().cloned().unwrap_or_default();
        assert!(msg.contains("injected panic at item 50"), "{msg}");
        assert_eq!(names(&seen), vec!["fgumi-driver-coordtest".to_owned()], "it ran hosted");
    }

    /// An `io::Error` from the hosted clone is returned by `run()` (the
    /// error/cancel path).
    #[test]
    fn hosted_clone_error_is_returned_by_run() {
        let seen: Names = Arc::default();
        let s2 = Arc::clone(&seen);
        let out = Arc::new(parking_lot::Mutex::new(None));
        let out2 = Arc::clone(&out);
        crate::tests::run_with_deadlock_timeout("hosted error", move || {
            let b = PipelineBuilder::new();
            b.chain(ReaderSource::new(100))
                .chain(CoordPassThrough { held: None })
                .chain(ExcludingPassThrough::new(&s2, Inject::ErrAt(50)))
                .chain(ParallelCountingSink::new(&Arc::new(AtomicU32::new(0))))
                .into_sink_marker();
            *out2.lock() =
                Some(b.build().unwrap().run(PipelineConfig { threads: 1, ..Default::default() }));
        });
        let r = out.lock().take().unwrap();
        match r.expect_err("the injected error must fail the run") {
            PipelineError::Io { step, source } => {
                assert_eq!(step, "ExcludingPassThrough", "attributed to the hosted step");
                assert_eq!(source.kind(), std::io::ErrorKind::InvalidData);
                assert_eq!(source.to_string(), "injected error at item 50");
            }
            other => panic!("expected the hosted step's Io error, got {other:?}"),
        }
        assert_eq!(names(&seen), vec!["fgumi-driver-coordtest".to_owned()], "it ran hosted");
    }

    /// `dag_at` renders `placement=` for an opted-in step and `host=driver(..)`
    /// only at the thread count that hosts it, on the exact header lines.
    #[test]
    fn dag_renders_placement_and_driver_host() {
        let b = PipelineBuilder::new();
        b.chain(ReaderSource::new(1))
            .chain(CoordPassThrough { held: None })
            .chain(ExcludingPassThrough::new(&Arc::default(), Inject::Nothing))
            .chain(ParallelCountingSink::new(&Arc::new(AtomicU32::new(0))))
            .into_sink_marker();
        let p = b.build().unwrap();
        let s1 = p.dag_at(1);
        let h1 = dag_header(&s1, "ExcludingPassThrough");
        assert!(h1.ends_with(" placement=ExcludeReader host=driver(coordtest)"), "{h1}");
        let s4 = p.dag_at(4);
        let h4 = dag_header(&s4, "ExcludingPassThrough");
        assert!(h4.ends_with(" placement=ExcludeReader") && !h4.contains("host="), "{h4}");
        let sink = dag_header(&s4, "ParallelSink");
        assert!(!sink.contains("placement=") && !sink.contains("host="), "{sink}");
    }

    /// `detached_drivers` lists each `Detached` step with the label of the
    /// driver it runs under: the shared group's label, or the step's own name
    /// for a per-step driver; a chain with no `Detached` step lists nothing.
    #[rstest::rstest]
    #[case::shared("shared", &[("CoordPassThrough", "coordtest"), ("CoordPassThrough", "coordtest")])]
    #[case::per_step("per_step", &[("PerStepPass", "PerStepPass")])]
    #[case::none("none", &[])]
    fn detached_drivers_lists_each_detached_step_with_its_label(
        #[case] shape: &str,
        #[case] expected: &[(&str, &str)],
    ) {
        let b = PipelineBuilder::new();
        let sink = ParallelCountingSink::new(&Arc::new(AtomicU32::new(0)));
        let source = b.chain(ReaderSource::new(1));
        match shape {
            "shared" => source
                .chain(CoordPassThrough { held: None })
                .chain(CoordPassThrough { held: None })
                .chain(sink)
                .into_sink_marker(),
            "per_step" => {
                source.chain(PerStepPassThrough { held: None }).chain(sink).into_sink_marker();
            }
            _ => source.chain(sink).into_sink_marker(),
        }
        let p = b.build().unwrap();
        assert_eq!(p.detached_drivers(), expected.to_vec());
    }

    /// A `PerStep` Detached producer's driver is labelled by the producer's
    /// name: `dag_at` renders `host=driver(PerStepPass)`, and the clone runs on
    /// the thread that label names, `fgumi-detached-PerStepPass`.
    #[test]
    fn a_per_step_producer_hosts_the_clone_under_its_own_name() {
        let seen: Names = Arc::default();
        let s2 = Arc::clone(&seen);
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);
        let sink2 = sink.clone();
        crate::tests::run_with_deadlock_timeout("exclude_reader n=1 per-step", move || {
            let b = PipelineBuilder::new();
            b.chain(ReaderSource::new(300))
                .chain(PerStepPassThrough { held: None })
                .chain(ExcludingPassThrough::new(&s2, Inject::Nothing))
                .chain(sink2)
                .into_sink_marker();
            let p = b.build().unwrap();
            let h = dag_header(&p.dag_at(1), "ExcludingPassThrough").to_owned();
            assert!(h.ends_with(" placement=ExcludeReader host=driver(PerStepPass)"), "{h}");
            p.run(PipelineConfig { threads: 1, ..Default::default() }).unwrap();
        });
        assert_received_every_ordinal_once(&sink, 300);
        assert_eq!(names(&seen), vec!["fgumi-detached-PerStepPass".to_owned()]);
    }

    /// At t1 the hosted clone shares the driver with its producer,
    /// so the producer's edge into it needs no wake (`None`), and the hosted
    /// step's own forward edge to the Parallel sink targets `Worker(0)`. Checked
    /// on `dag_at` and on the overlay `run` builds (the same helper feeds both).
    #[test]
    fn wake_plan_sees_the_hosted_clone_on_its_driver() {
        let b = PipelineBuilder::new();
        b.chain(ReaderSource::new(1))
            .chain(CoordPassThrough { held: None })
            .chain(ExcludingPassThrough::new(&Arc::default(), Inject::Nothing))
            .chain(ParallelCountingSink::new(&Arc::new(AtomicU32::new(0))))
            .into_sink_marker();
        let p = b.build().unwrap();
        let s = p.dag_at(1);
        assert_eq!(
            dag_wake_line(&s, "CoordPassThrough").trim(),
            "wake: .0 → ExcludingPassThrough None",
            "{s}"
        );
        assert!(dag_wake_line(&s, "ExcludingPassThrough").contains(".0 → ParallelSink Worker(0)"));
        // The run's own overlay: `wake_driver_of` is the one helper both sites use.
        let detached = crate::runtime::detached::driver_index_of(&p.steps);
        let hosts =
            crate::runtime::placement::plan_parallel_hosts(&p.steps, &p.graph, &detached, 1);
        let overlay = crate::runtime::placement::wake_driver_of(&detached, &hosts);
        assert_eq!(overlay[2], detached[1], "the hosted step maps to its producer's driver");
        assert_eq!(overlay[3], None, "the pool sink stays on the pool");
    }

    /// A Parallel step that takes one permit of `cap` per item (via
    /// `admit_input`) and opts into `ExcludeReader`, counting what it passes.
    #[derive(Clone)]
    struct CappedExcluding {
        cap: Arc<crate::PhaseCap>,
        passed: Arc<AtomicU32>,
    }
    impl Step for CappedExcluding {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "CappedExcluding",
                kind: StepKind::Parallel,
                sticky: false,
                output_queues: vec![QueueSpec::Unbounded],
                branch_ordering: vec![BranchOrdering::None],
            }
        }
        fn pool_placement(&self) -> crate::step::PoolPlacement {
            crate::step::PoolPlacement::ExcludeReader
        }
        fn step_cap(&self) -> Option<crate::StepCapRef<'_>> {
            Some(crate::StepCapRef::Fixed(&self.cap))
        }
        fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> std::io::Result<StepOutcome> {
            let _permit = match crate::admit_input(ctx.input, Some(&self.cap)) {
                Ok(p) => p,
                Err(outcome) => return Ok(outcome),
            };
            let Some(v) = ctx.input.pop() else {
                return Ok(StepOutcome::NoProgress);
            };
            assert!(ctx.outputs.push(v).is_ok(), "unbounded output");
            self.passed.fetch_add(1, AtomicOrd::Release);
            Ok(StepOutcome::Progress)
        }
        fn new_worker_copy(&self) -> Self {
            self.clone()
        }
    }

    /// Cap-release wakes reach a hosted clone: a hosted clone that its phase cap
    /// refuses on the driver thread is woken by the release, not by its timer.
    /// One worker, so the clone runs on the "coordtest" driver; only that
    /// driver has a 10 s timer, and the run must finish under a 5 s watchdog.
    /// A helper thread holds the cap's only permit until the driver's wake slot
    /// (`threads + 0`) is recorded on the cap — the refusal the release must
    /// answer — then releases it, so the run cannot finish by the driver simply
    /// re-polling a free permit. The source finishes only after the clone has
    /// passed the item, so no `Finished` broadcast can stand in for the release
    /// wake, and the stats confirm a driver park ended by an unpark. The cap is
    /// reported only by the hosted step, so its waker is bound only if `run`
    /// binds it although the step's real instance moved to a driver group.
    #[test]
    fn hosted_clone_refused_by_cap_is_woken_by_release() {
        use std::time::{Duration, Instant};

        use crate::runtime::worker_core::{TestBackoff, TestBackoffTarget};

        let cap = crate::PhaseCap::new("hosted-cap", 1);
        let passed = Arc::new(AtomicU32::new(0));
        let received = Arc::new(AtomicU32::new(0));
        let sink = ParallelCountingSink::new(&received);
        let build = {
            let (cap, passed, sink) = (Arc::clone(&cap), Arc::clone(&passed), sink.clone());
            move || {
                let b = PipelineBuilder::new();
                b.chain(ReaderSource { next: 0, n: 1, finish_after: Some(Arc::clone(&passed)) })
                    .chain(CoordPassThrough { held: None })
                    .chain(CappedExcluding { cap: Arc::clone(&cap), passed: Arc::clone(&passed) })
                    .chain(sink.clone())
                    .into_sink_marker();
                b.build().unwrap()
            }
        };
        let probe = build();
        assert!(
            dag_header(&probe.dag_at(1), "CappedExcluding").contains("host=driver(coordtest)"),
            "precondition: the capped clone is hosted at one worker"
        );
        drop(probe);

        let (held_tx, held_rx) = std::sync::mpsc::channel::<()>();
        let holder = {
            let cap = Arc::clone(&cap);
            std::thread::spawn(move || {
                let permit = cap.try_acquire().expect("the cap starts empty");
                held_tx.send(()).unwrap();
                // The driver's wake slot: drivers follow the one pool worker.
                let driver_slot = 1;
                let deadline = Instant::now() + Duration::from_secs(5);
                while !cap.is_recorded(driver_slot) && Instant::now() < deadline {
                    std::thread::sleep(Duration::from_millis(1));
                }
                assert!(cap.is_recorded(driver_slot), "the hosted clone's refusal was recorded");
                drop(permit);
            })
        };
        held_rx.recv().unwrap();

        let (done_tx, done_rx) = std::sync::mpsc::channel::<()>();
        let pipeline = build();
        let stats = pipeline.stats();
        let stats2 = Arc::clone(&stats);
        let run = std::thread::spawn(move || {
            pipeline
                .run(PipelineConfig {
                    threads: 1,
                    test_backoff: vec![TestBackoff {
                        target: TestBackoffTarget::Driver(0),
                        us: 10_000_000,
                    }],
                    stats: Some(stats2),
                    ..Default::default()
                })
                .unwrap();
            let _ = done_tx.send(());
        });
        match done_rx.recv_timeout(Duration::from_secs(5)) {
            Ok(()) => run.join().unwrap(),
            Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => {
                std::panic::resume_unwind(run.join().expect_err("run thread panicked"));
            }
            Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
                panic!("WEDGED: the refused hosted clone waited out its driver's 10 s timer")
            }
        }
        holder.join().unwrap();
        assert!(cap.refused() >= 1, "the scenario needs a refusal");
        assert_received_every_ordinal_once(&sink, 1);
        let outcomes = stats.snapshot().detached_park_outcomes;
        let (unparked, timed_out) =
            outcomes.iter().fold((0, 0), |(u, t), &(_, du, dt)| (u + du, t + dt));
        assert!(unparked >= 1 && timed_out == 0, "driver parks {outcomes:?}");
    }
}

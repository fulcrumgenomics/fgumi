//! `ChainContexts`: per-step typed input + outputs handles, constructed
//! at `Pipeline::run` start by walking `ChainGraph` and calling each
//! step's `build_input_handle` / `build_output_set`.
//!
//! Layout:
//!   - `inputs[step_idx]` — `Box<dyn Any>` carrying `BranchInputHandle<S::Input>`
//!     (or a dummy unit handle for sources). The worker loop hands this to
//!     `ErasedStepCtx.input`.
//!   - `outputs[step_idx]` — `Box<dyn Any>` carrying `OutputHandles<S::Outputs>`.
//!     The worker loop hands this to `ErasedStepCtx.outputs` AND uses it
//!     for the typed `mark_outputs_drained` dispatch via the step's
//!     `ErasedStep::mark_outputs_drained` method.
//!
//! Since `OutputsViewAny` no longer carries per-branch drained-flag Arcs
//! (option (c) pivot — drain marking is per-branch via
//! `BranchOutputHandle::mark_drained`, dispatched through the typed view),
//! the framework's drain-propagation path goes through
//! `ErasedStep::mark_outputs_drained(outputs_any.as_ref())`.

use std::any::Any;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::erased::ErasedStep;
use crate::handles::{BranchInputHandle, OutputQueueSet};
use crate::topology::{BranchIdx, ChainGraph, StepIdx};

/// Per-step domain counters: one shared atomic per counter the step declared
/// via [`crate::step::Step::counters`].
///
/// There is exactly ONE `StepCounters` per `step_idx` (stored in
/// `ChainContexts::step_counters`); the driver hands every dispatch of that
/// step — including every clone of a `Parallel` step — the SAME
/// `&StepCounters`, so their bumps aggregate into one shared atomic with no
/// per-clone slots and no summing pass. The backing `Arc<[AtomicU64]>` lets a
/// step's internal helper thread clone the handle and bump it too.
///
/// **Telemetry-off parity.** When telemetry is off, [`Self::disabled`] holds no
/// slots (no allocation), and [`Self::add`] is a single load + branch — so a
/// step may bump unconditionally without paying for atomics off-path.
pub struct StepCounters {
    /// `Some` when telemetry is on (one atomic per declared counter); `None`
    /// when disabled (no allocation, every `add` a no-op).
    slots: Option<Arc<[AtomicU64]>>,
}

impl StepCounters {
    /// A disabled counter set: no slots, no allocation, every [`Self::add`] a
    /// no-op. Used on the telemetry-off path and at every ctx construction site
    /// that has no live counters.
    #[must_use]
    pub fn disabled() -> Self {
        Self { slots: None }
    }

    /// Allocate `n` zeroed counter slots (one per declared [`crate::step::CounterSpec`]).
    #[must_use]
    pub fn new(n: usize) -> Self {
        let slots: Arc<[AtomicU64]> = (0..n).map(|_| AtomicU64::new(0)).collect();
        Self { slots: Some(slots) }
    }

    /// Add `n` to counter slot `idx`. No-op when disabled or `idx` is out of
    /// range. `Relaxed` because counters are a pure monotonic tally read by the
    /// sampler thread — no ordering relative to other memory is required.
    #[inline]
    pub fn add(&self, idx: usize, n: u64) {
        if let Some(slots) = self.slots.as_ref()
            && let Some(slot) = slots.get(idx)
        {
            slot.fetch_add(n, Ordering::Relaxed);
        }
    }

    /// Number of counter slots (0 when disabled).
    #[must_use]
    pub fn len(&self) -> usize {
        self.slots.as_ref().map_or(0, |s| s.len())
    }

    /// Whether this counter set has no slots (disabled, or declared zero counters).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Current cumulative value of counter slot `idx` (0 when disabled or out of
    /// range). Read by the telemetry sampler once per tick.
    #[must_use]
    pub fn load(&self, idx: usize) -> u64 {
        self.slots.as_ref().and_then(|s| s.get(idx)).map_or(0, |a| a.load(Ordering::Relaxed))
    }
}

/// Per-step input + outputs handles. The worker loop hands these to
/// `ErasedStepCtx` for each `try_run_erased` dispatch and to
/// `ErasedStep::mark_outputs_drained` for the drain-propagation path.
pub struct ChainContexts {
    /// `inputs[step_idx]` = boxed `BranchInputHandle<S::Input>` (or a dummy
    /// drained unit handle for sources).
    pub inputs: Vec<Box<dyn Any + Send + Sync>>,
    /// `outputs[step_idx]` = boxed `OutputHandles<S::Outputs>` (the typed
    /// surface step authors push into; also dispatchable via
    /// `ErasedStep::mark_outputs_drained`).
    pub outputs: Vec<Box<dyn Any + Send + Sync>>,
    /// Registry of every byte-bounded queue in the chain. Populated
    /// during `build_chain_contexts` from each `Branch`'s
    /// `bounded_queue_handle`. Empty when no byte-bounded queues
    /// exist (e.g. a chain composed entirely of `CountBounded` /
    /// `Unbounded` steps). Read by the budget pass, the rebalancer, the
    /// scheduler, the deadlock monitor and the wake plan (push gates and
    /// reverse wakes).
    pub bounded_queues: Vec<RegisteredQueue>,
    /// Registry of every edge that can refuse a push but has no byte budget:
    /// direct count-bounded transports. Ordered compatibility-publication holders
    /// live in `OrderedAdmission` instead. Populated from each `Branch`'s
    /// `holder_only_handle`, beside `bounded_queues`. Its only reader is the
    /// wake plan, which reverse-wakes these edges' holders and never gates them
    /// (there is no push counter). Crate-internal, like the wake plan.
    pub(crate) holder_only_queues: Vec<RegisteredHolderOnlyQueue>,
    /// Registry of every instrumented edge (`--pipeline-trace`), with its
    /// `EdgeMetrics` + producer/consumer + (for byte-bounded edges) a depth
    /// source. Empty when instrumentation is `Off`. Read by the occupancy
    /// sampler and the end-of-run edge report.
    pub edges: Vec<RegisteredEdge>,
    /// `step_counters[step_idx]` — the ONE shared [`StepCounters`] for that step
    /// (length always `n_steps`). Every dispatch of the step — all `Parallel`
    /// clones included — is handed `&step_counters[step_idx.0]`, so their bumps
    /// aggregate into one atomic. Each entry is [`StepCounters::disabled`] when
    /// telemetry is off (no allocation), else `StepCounters::new(step.counters().len())`.
    pub step_counters: Vec<StepCounters>,
    /// Every distinct off-edge [`SideChannel`](crate::SideChannel) the chain's
    /// steps report, deduplicated by pointer (parallel clones and a worker
    /// step sharing its owner's inbox report the same `Arc`). Summed by the
    /// deadlock monitor beside the edge bytes. Empty for most chains.
    pub side_channels: Vec<std::sync::Arc<dyn crate::SideChannel>>,
    /// Every ordered edge's admission gate, with its producer and a name for
    /// the end-of-run report. `Pipeline::run` binds each to the run's wake
    /// plan and sets its item floor; the budget pass sets the byte-bounded
    /// ones' ceilings through `bounded_queues`. Empty on the fused path (no
    /// reorder stages).
    pub(crate) ordered_gates: Vec<RegisteredGate>,
}

/// One ordered edge's admission gate (see [`crate::ordered_admission`]).
pub(crate) struct RegisteredGate {
    /// `producer -> consumer`, for the end-of-run report.
    pub(crate) name: String,
    pub(crate) gate: std::sync::Arc<crate::ordered_admission::OrderedAdmission>,
}

/// One instrumented edge: its shared [`EdgeMetrics`](crate::runtime::metrics::EdgeMetrics)
/// (push counts from the transport, pop counts from the input handle), its
/// producer + consumer steps, and a depth source for occupancy sampling.
pub struct RegisteredEdge {
    pub producer_step: StepIdx,
    pub producer_name: &'static str,
    /// `None` for a terminal branch with no consumer (e.g. a `--rejects` tail).
    pub consumer_step: Option<StepIdx>,
    pub consumer_name: Option<&'static str>,
    pub branch: BranchIdx,
    /// On an **ordered** edge, the push-side counters (`pushed_items` /
    /// `pushed_bytes` / `push_rejections`) are recorded at the `ReorderStage`
    /// boundary, not on the transport queue: the reorder stage's must-accept path
    /// turns a full-transport reject into an accepted (stashed) push, so recording
    /// on the transport would miscount stashed items as backpressure. Recorded at
    /// the boundary, `pushed_bytes` counts the bare `T` (`heap_size`) and so
    /// matches `popped_bytes` (the ordinal tag adds no heap).
    pub metrics: std::sync::Arc<crate::runtime::metrics::EdgeMetrics>,
    /// `Some` for byte-bounded edges — the transport queue's `current_bytes`
    /// (plus, for an ordered edge, the `reorder_depth` stash bytes) over
    /// `limit_bytes` gives the occupancy fraction the sampler records. `None`
    /// for count/unbounded edges (counters still apply; occupancy histogram is
    /// skipped).
    pub depth_source: Option<std::sync::Arc<dyn crate::queues::BoundedQueueHandle>>,
    /// `Some` for an **ordered** byte-bounded edge — the `ReorderStage`'s
    /// overflow-stash handle. Its buffered bytes are added to the transport's
    /// `current_bytes` when sampling depth, so an ordered edge reflects total
    /// buffered bytes (transport + reorder stash) rather than the transport
    /// queue alone (which under-reports occupancy when items pile in the reorder
    /// buffer under producer skew). `None` for direct/count/unbounded edges.
    pub reorder_depth: Option<std::sync::Arc<dyn crate::reorder::ReorderCapHandle>>,
}

/// One byte-bounded queue's location in the chain plus the handles for
/// updating its budget: the transport-limit setter (`handle`) and, for an
/// ordered branch, the reorder stage's overflow-cap setter (`reorder_cap`).
/// Used by the budget pass (which sets both from one per-edge budget) and
/// the queue-memory rebalancer (which shifts transport budget at runtime).
pub struct RegisteredQueue {
    pub producer_step_name: &'static str,
    pub producer_step: StepIdx,
    pub branch: BranchIdx,
    pub handle: std::sync::Arc<dyn crate::queues::BoundedQueueHandle>,
    /// `Some` for an ordered byte-bounded branch — its reorder overflow stash
    /// is sized from the same per-edge budget as `handle`. `None` for a direct
    /// (unordered) byte-bounded branch (no reorder stage).
    pub reorder_cap: Option<std::sync::Arc<dyn crate::reorder::ReorderCapHandle>>,
    /// Whether the run's `queue_memory_total` budget sizes this queue: `false`
    /// for a [`crate::queues::QueueSpec::FixedByteBounded`] branch, which
    /// keeps its declared limit and is left out of the budget split and the
    /// rebalancer (it stays visible to the deadlock monitor and the wake plan).
    pub budgeted: bool,
}

/// One holder-only edge's location in the chain and its tracking handle (see
/// [`ChainContexts::holder_only_queues`]).
pub(crate) struct RegisteredHolderOnlyQueue {
    pub(crate) producer_step: StepIdx,
    pub(crate) branch: BranchIdx,
    pub(crate) handle: std::sync::Arc<dyn crate::queues::HolderOnlyHandle>,
}

impl ChainContexts {
    /// Both registries the wake plan reads, by kind.
    #[must_use]
    pub(crate) fn wake_edges(&self) -> crate::runtime::wake::WakeEdges<'_> {
        crate::runtime::wake::WakeEdges {
            byte_bounded: &self.bounded_queues,
            holder_only: &self.holder_only_queues,
        }
    }
}

/// Deduplicate side channels by pointer identity, keeping first-seen order.
/// Compares the data address only, so two `Arc`s of one channel match even if
/// their vtable pointers differ across codegen units.
pub(crate) fn distinct_side_channels(
    channels: impl IntoIterator<Item = std::sync::Arc<dyn crate::SideChannel>>,
) -> Vec<std::sync::Arc<dyn crate::SideChannel>> {
    let mut distinct: Vec<std::sync::Arc<dyn crate::SideChannel>> = Vec::new();
    for ch in channels {
        let addr = std::sync::Arc::as_ptr(&ch).cast::<()>();
        if !distinct.iter().any(|d| std::ptr::eq(std::sync::Arc::as_ptr(d).cast::<()>(), addr)) {
            distinct.push(ch);
        }
    }
    distinct
}

/// Build the chain's per-step contexts.
///
/// Walks `graph` to discover each step's producer and pulls the typed input
/// handle out of the producer's `OutputQueueSet`. Sources get a dummy
/// pre-drained `BranchInputHandle<()>` (their input is implicitly drained
/// from the start; framework never pops from it).
///
/// # Panics
///
/// Panics if `graph.n_steps() != steps.len()` or if any non-source step
/// has no producer (the builder's all-wired check should prevent this).
/// `counters_enabled` allocates the per-step [`StepCounters`] atomics
/// (`false` → every step gets [`StepCounters::disabled`], no allocation). Wired
/// to `config.telemetry.is_some()` by `Pipeline::run` so the telemetry-off path
/// allocates no counters.
#[must_use]
pub fn build_chain_contexts(
    steps: &[Box<dyn ErasedStep>],
    graph: &ChainGraph,
    level: crate::builder::InstrumentationLevel,
    counters_enabled: bool,
) -> ChainContexts {
    build_chain_contexts_inner(steps, graph, false, level, counters_enabled)
}

/// Build the chain's per-step contexts with **direct** inter-step transports
/// (no reorder stages, profile queue bounds retained) — the wiring the
/// single-thread *fused* driver runs over.
///
/// Identical to [`build_chain_contexts`] except every producer's output set is
/// built via [`ErasedStep::build_fused_output_set`] instead of
/// [`ErasedStep::build_output_set`]. At one worker FIFO push order is already
/// the correct order, so dropping the reorder stage is sound; the count/byte
/// bound stays, so a producer that outruns its consumer within a pass gets
/// backpressure rather than growing the edge without limit. Only call this for a
/// linear (single source → single sink, single-input) chain at `--threads 1`;
/// see [`super::run_fused_single_thread`].
#[must_use]
pub fn build_chain_contexts_fused(
    steps: &[Box<dyn ErasedStep>],
    graph: &ChainGraph,
) -> ChainContexts {
    // Fusion is only chosen when instrumentation is off (see
    // `should_fuse_single_thread`), and the fused path registers no edges, so
    // force `Off` regardless of the run's level. Fusion is also only chosen when
    // telemetry is off, so counters are disabled here (no allocation).
    build_chain_contexts_inner(steps, graph, true, crate::builder::InstrumentationLevel::Off, false)
}

/// Build the producer→consumer edge map (keyed by `(producer_step, branch)`)
/// used to label registered edges and byte-bounded queues with their consumer.
/// Built once per run, whatever the instrumentation level, because the queues
/// use it to name themselves in diagnostics.
fn build_consumer_map(
    steps: &[Box<dyn ErasedStep>],
    graph: &ChainGraph,
) -> std::collections::HashMap<(usize, usize), usize> {
    let mut m = std::collections::HashMap::new();
    for (consumer_idx, step) in steps.iter().enumerate() {
        if step.is_source() {
            continue;
        }
        match step.input_arity() {
            1 => {
                let (p, b) = find_producer(graph, StepIdx(consumer_idx));
                m.insert((p.0, b.0), consumer_idx);
            }
            // Every multi-input consumer (Step2 with arity 2, StepK with arity
            // >= 3) registers all its incoming edges the same way — one loop
            // over the arity-K producer vec. Folding these into one arm is what
            // keeps arity-3+ edges visible to instrumentation instead of being
            // silently dropped by a `_ => {}` catch-all.
            k if k >= 2 => {
                for (p, b) in find_all_producers(graph, StepIdx(consumer_idx)) {
                    m.insert((p.0, b.0), consumer_idx);
                }
            }
            _ => {}
        }
    }
    m
}

/// Build the type-erased input handle for one consumer step, dispatching on its
/// input shape: a source gets a drained unit handle; a homogeneous `StepK`
/// (any K, including K == 2) gets a `KInputHandles<T>`; a heterogeneous `Step2`
/// gets a `TwoInputHandles<A, B>`; a single-input step gets one handle.
///
/// Extracted from `build_chain_contexts_inner`'s Pass-2 loop so that pass stays
/// within the per-function line budget; the dispatch logic is unchanged.
fn build_one_input_handle(
    step: &dyn ErasedStep,
    graph: &ChainGraph,
    consumer_idx: usize,
    output_sets: &mut [OutputQueueSet],
) -> Box<dyn Any + Send + Sync> {
    if step.is_source() {
        // Source step (Input = ()). A permanently-drained dummy unit handle —
        // the worker loop never pops from it. Chains with multiple sources
        // (e.g. K per-stream FASTQ readers, or zipper's mapped + unmapped
        // subchains) all take this path; the runtime walks every source to
        // Finished independently.
        return dummy_unit_input_handle();
    }
    // A homogeneous `StepK` builds its inputs as a `KInputHandles<T>` regardless
    // of arity — including K == 2, which shares `input_arity` with a
    // heterogeneous `Step2` but needs the K builder, not `TwoInputHandles<A, B>`.
    // Dispatch on `builds_k_inputs()` first so the arity-2 collision resolves.
    if step.builds_k_inputs() {
        let edges = find_all_producers(graph, StepIdx(consumer_idx));
        let arity = step.input_arity();
        assert_eq!(
            edges.len(),
            arity,
            "StepK consumer {:?} expects {arity} input edges, found {}",
            StepIdx(consumer_idx),
            edges.len()
        );
        let slots: Vec<(usize, usize)> = edges.iter().map(|(p, b)| (p.0, b.0)).collect();
        return step.build_k_input_handles(output_sets, &slots);
    }
    match step.input_arity() {
        1 => {
            let (producer_idx, branch_idx) = find_producer(graph, StepIdx(consumer_idx));
            step.build_input_handle(&mut output_sets[producer_idx.0], branch_idx.0)
        }
        2 => {
            let edges = find_all_producers(graph, StepIdx(consumer_idx));
            assert_eq!(
                edges.len(),
                2,
                "Step2 consumer {:?} expects 2 input edges, found {}",
                StepIdx(consumer_idx),
                edges.len()
            );
            let (p0, p0_branch) = edges[0];
            let (p1, p1_branch) = edges[1];
            step.build_two_input_handles(output_sets, p0.0, p0_branch.0, p1.0, p1_branch.0)
        }
        n => {
            panic!("unsupported input_arity {n} for non-StepK step {:?}", StepIdx(consumer_idx))
        }
    }
}

/// For each step, whether two of its output branches reach a common
/// downstream step (a fan-out that rejoins, e.g. at a `Step2` merge). Gating
/// such a producer's input pops when one branch is over would also stop the
/// input that feeds the other branch, which the merge may need before it
/// drains the first.
fn branches_rejoin(
    output_sets: &[OutputQueueSet],
    consumer_of: &std::collections::HashMap<(usize, usize), usize>,
) -> Vec<bool> {
    let n = output_sets.len();
    // Every step reachable from `start` (inclusive) along output edges.
    let reach = |start: usize| -> Vec<bool> {
        let mut seen = vec![false; n];
        let mut stack = vec![start];
        while let Some(s) = stack.pop() {
            if std::mem::replace(&mut seen[s], true) {
                continue;
            }
            for b in 0..output_sets[s].branches.len() {
                if let Some(&c) = consumer_of.get(&(s, b)) {
                    stack.push(c);
                }
            }
        }
        seen
    };
    (0..n)
        .map(|s| {
            let downstream: Vec<Vec<bool>> = (0..output_sets[s].branches.len())
                .filter_map(|b| consumer_of.get(&(s, b)).map(|&c| reach(c)))
                .collect();
            downstream.iter().enumerate().any(|(i, a)| {
                downstream[i + 1..].iter().any(|b| a.iter().zip(b).any(|(x, y)| *x && *y))
            })
        })
        .collect()
}

/// Give unary producers their ordered-output gates on input handles. Sources,
/// multi-input producers and fan-outs whose branches rejoin use publication
/// retries instead; register every gate for wake binding, sizing, and
/// reporting. Runs before Pass 2, like the other registries, because
/// `take_typed_input` replaces each `BranchEntry`.
fn install_admission_gates(
    steps: &[Box<dyn ErasedStep>],
    output_sets: &[OutputQueueSet],
    consumer_of: &std::collections::HashMap<(usize, usize), usize>,
) -> Vec<RegisteredGate> {
    let rejoins = branches_rejoin(output_sets, consumer_of);
    let gates_of: Vec<Box<[std::sync::Arc<crate::ordered_admission::OrderedAdmission>]>> =
        output_sets
            .iter()
            .zip(steps)
            .zip(&rejoins)
            .map(|((set, step), &rejoins)| {
                let gates: Vec<_> =
                    set.branches.iter().filter_map(|e| e.admission.clone()).collect();
                if step.is_source() || step.input_arity() != 1 || rejoins {
                    // Generic sources have no declared new-work boundary; independent
                    // merge inputs cannot establish which one produces the next head;
                    // and a fan-out whose branches rejoin must keep taking input for
                    // one branch while another is full.
                    for gate in &gates {
                        gate.use_publication_backpressure();
                    }
                    Box::default()
                } else {
                    gates.into_boxed_slice()
                }
            })
            .collect();
    let mut ordered_gates: Vec<RegisteredGate> = Vec::new();
    for (step_idx_usize, set) in output_sets.iter().enumerate() {
        for (branch_idx_usize, entry) in set.branches.iter().enumerate() {
            let consumer = consumer_of.get(&(step_idx_usize, branch_idx_usize)).copied();
            if let Some(c) = consumer {
                let _ = entry.consumer_gates.set(gates_of[c].clone());
            }
            if let Some(gate) = entry.admission.as_ref() {
                let consumer_name = consumer.map_or("(none)", |c| steps[c].name());
                ordered_gates.push(RegisteredGate {
                    name: format!("{} -> {consumer_name}", steps[step_idx_usize].name()),
                    gate: std::sync::Arc::clone(gate),
                });
            }
        }
    }
    ordered_gates
}

fn build_chain_contexts_inner(
    steps: &[Box<dyn ErasedStep>],
    graph: &ChainGraph,
    direct: bool,
    level: crate::builder::InstrumentationLevel,
    counters_enabled: bool,
) -> ChainContexts {
    assert_eq!(steps.len(), graph.n_steps(), "chain length mismatch");

    let n_steps = steps.len();
    let mut output_sets: Vec<OutputQueueSet> = Vec::with_capacity(n_steps);
    let mut outputs: Vec<Box<dyn Any + Send + Sync>> = Vec::with_capacity(n_steps);
    let mut inputs: Vec<Box<dyn Any + Send + Sync>> = Vec::with_capacity(n_steps);

    // Pass 1: build each step's output set + boxed `OutputHandles<O>`. The
    // fused driver uses direct transports with the profile's queue bounds
    // (`build_fused_output_set`, which only drops the ordering); the scheduled
    // path honours each step's profiled queue spec + ordering.
    for step in steps {
        let (set, view) =
            if direct { step.build_fused_output_set(level) } else { step.build_output_set(level) };
        let outputs_box = step.wrap_outputs_view(view);
        output_sets.push(set);
        outputs.push(outputs_box);
    }

    // Producer→consumer map for edge registration (inverse of `find_producer`,
    // which Pass 2 uses consumer→producer).
    let consumer_of = build_consumer_map(steps, graph);

    // Pass 1.5: collect byte-bounded and holder-only queue handles into their
    // registries. Must run before Pass 2 because `take_typed_input` (called
    // via `build_input_handle`) replaces the `BranchEntry` with a fresh one
    // whose handles are `None` — by then the handles have been moved out of
    // the chain.
    let mut bounded_queues: Vec<RegisteredQueue> = Vec::new();
    let mut holder_only_queues: Vec<RegisteredHolderOnlyQueue> = Vec::new();
    let mut edges: Vec<RegisteredEdge> = Vec::new();

    let ordered_gates = install_admission_gates(steps, &output_sets, &consumer_of);

    for (step_idx_usize, set) in output_sets.iter().enumerate() {
        for (branch_idx_usize, entry) in set.branches.iter().enumerate() {
            if let Some(handles) = entry.bounded_queue_handle.as_ref() {
                let profile = steps[step_idx_usize].profile();
                let consumer_name = consumer_of
                    .get(&(step_idx_usize, branch_idx_usize))
                    .map_or("(none)", |c| steps[*c].profile().name);
                handles.transport.set_edge_name(format!("{} -> {consumer_name}", profile.name));
                bounded_queues.push(RegisteredQueue {
                    producer_step_name: profile.name,
                    producer_step: StepIdx(step_idx_usize),
                    branch: BranchIdx(branch_idx_usize),
                    handle: std::sync::Arc::clone(&handles.transport),
                    reorder_cap: handles.reorder_cap.clone(),
                    budgeted: profile
                        .output_queues
                        .get(branch_idx_usize)
                        .is_none_or(|spec| spec.is_budgeted()),
                });
            }
            if let Some(handle) = entry.holder_only_handle.as_ref() {
                holder_only_queues.push(RegisteredHolderOnlyQueue {
                    producer_step: StepIdx(step_idx_usize),
                    branch: BranchIdx(branch_idx_usize),
                    handle: std::sync::Arc::clone(handle),
                });
            }
            // Instrumented edge: register its shared metrics + producer/consumer
            // + (for byte-bounded edges) a depth source for occupancy sampling.
            if let Some(metrics) = entry.metrics.as_ref() {
                let consumer_step =
                    consumer_of.get(&(step_idx_usize, branch_idx_usize)).map(|c| StepIdx(*c));
                edges.push(RegisteredEdge {
                    producer_step: StepIdx(step_idx_usize),
                    producer_name: steps[step_idx_usize].profile().name,
                    consumer_step,
                    consumer_name: consumer_step.map(|c| steps[c.0].profile().name),
                    branch: BranchIdx(branch_idx_usize),
                    metrics: std::sync::Arc::clone(metrics),
                    depth_source: entry
                        .bounded_queue_handle
                        .as_ref()
                        .map(|h| std::sync::Arc::clone(&h.transport)),
                    reorder_depth: entry
                        .bounded_queue_handle
                        .as_ref()
                        .and_then(|h| h.reorder_cap.clone()),
                });
            }
        }
    }

    // Pass 2: input handles. Sources get a dummy drained unit handle;
    // single-input mid-steps and sinks pull one handle from their
    // producer's `OutputQueueSet`; two-input merge steps (`Step2`
    // adapters, identified by `input_arity() == 2`) pull TWO handles
    // — one per consumer-input-slot — and wrap them in a
    // `TwoInputHandles<A, B>`.
    for (consumer_idx, step) in steps.iter().enumerate() {
        let input_box =
            build_one_input_handle(step.as_ref(), graph, consumer_idx, &mut output_sets);
        inputs.push(input_box);
    }

    // `output_sets` is consumed implicitly here — every branch was taken
    // exactly once via `build_input_handle`, leaving placeholder slots.
    drop(output_sets);

    // One shared `StepCounters` per step (length == n_steps). Disabled (no
    // allocation) when telemetry is off; otherwise sized to the step's declared
    // counter count so every dispatch of the step shares one atomic per counter.
    let step_counters: Vec<StepCounters> = if counters_enabled {
        steps.iter().map(|s| StepCounters::new(s.counters().len())).collect()
    } else {
        steps.iter().map(|_| StepCounters::disabled()).collect()
    };

    let side_channels = distinct_side_channels(steps.iter().flat_map(|s| s.side_channels()));

    ChainContexts {
        inputs,
        outputs,
        bounded_queues,
        holder_only_queues,
        edges,
        step_counters,
        side_channels,
        ordered_gates,
    }
}

/// Construct a `BranchInputHandle<()>` that's already drained — for source
/// steps whose input is implicitly empty + drained from t=0. Uses the zero-state
/// `always_drained` handle (no backing queue), so building a source costs no
/// `SegQueue` allocation for a handle whose only job is to report
/// `is_drained() == true` (the worker loop never pops from a source's input).
fn dummy_unit_input_handle() -> Box<dyn Any + Send + Sync> {
    Box::new(BranchInputHandle::<()>::always_drained())
}

/// Find the single (producer, branch) that produces the given single-input
/// consumer step.
///
/// # Panics
///
/// Panics if no producer exists, or if more than one producer branch targets
/// the consumer (the builder's all-wired check should have prevented either on
/// a built pipeline).
fn find_producer(graph: &ChainGraph, consumer: StepIdx) -> (StepIdx, BranchIdx) {
    let mut found: Option<(StepIdx, BranchIdx)> = None;
    for producer_usize in 0..graph.n_steps() {
        let producer = StepIdx(producer_usize);
        let n_branches = graph.branch_count(producer);
        for branch_usize in 0..n_branches {
            let branch = BranchIdx(branch_usize);
            if graph.consumer(producer, branch) == Some(consumer) {
                // A single-input consumer has exactly one incoming edge. Two
                // producer branches wired to it would leave the second one
                // unpopped: the caller takes an input handle for the first edge
                // only, so the extra branch's queue is never drained and its
                // producer wedges on backpressure. Reject the graph instead of
                // silently keeping whichever edge was scanned first. Mirrors the
                // per-slot uniqueness check in `find_all_producers`.
                if let Some((prev_producer, prev_branch)) = found {
                    panic!(
                        "single-input consumer {consumer:?} is wired by more than one \
                         producer branch ({prev_producer:?} branch {prev_branch:?} and \
                         {producer:?} branch {branch:?}); the extra edge would never be \
                         popped"
                    );
                }
                found = Some((producer, branch));
            }
        }
    }
    found.unwrap_or_else(|| {
        panic!(
            "step {consumer:?} has no producer in chain graph; \
             the builder's all-wired check should have caught this"
        )
    })
}

/// Find all `(producer, producer_branch)` edges feeding the given
/// multi-input consumer, sorted by the consumer's input-slot index
/// (`returned[i]` feeds the consumer's input slot `i`). Used by
/// [`build_chain_contexts`] to assemble per-branch input handles
/// for `Step2` and future `StepN` consumers.
///
/// # Panics
///
/// Panics if any of the consumer's input slots is unwired (the
/// builder's all-wired check should have caught this on a built
/// pipeline).
fn find_all_producers(graph: &ChainGraph, consumer: StepIdx) -> Vec<(StepIdx, BranchIdx)> {
    let arity = graph.input_arity(consumer);
    let mut edges: Vec<Option<(StepIdx, BranchIdx)>> = vec![None; arity];
    for producer_usize in 0..graph.n_steps() {
        let producer = StepIdx(producer_usize);
        let n_branches = graph.branch_count(producer);
        for branch_usize in 0..n_branches {
            let branch = BranchIdx(branch_usize);
            if graph.consumer(producer, branch) == Some(consumer) {
                let slot = graph
                    .consumer_input_slot(producer, branch)
                    .expect("consumer_input_slot must be set when consumer is wired");
                assert!(
                    slot < arity,
                    "consumer {consumer:?} edge has input slot {slot} but arity is {arity}"
                );
                assert!(
                    edges[slot].is_none(),
                    "consumer {consumer:?} input slot {slot} wired more than once",
                );
                edges[slot] = Some((producer, branch));
            }
        }
    }
    edges
        .into_iter()
        .enumerate()
        .map(|(slot, e)| {
            e.unwrap_or_else(|| panic!("consumer {consumer:?} input slot {slot} has no producer"))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io;

    use proptest::prelude::*;
    use rstest::rstest;

    use crate::erased::TypedStep;
    use crate::outputs::Single;
    use crate::queues::QueueSpec;
    use crate::reorder::BranchOrdering;
    use crate::step::{
        InputHandle, OutputHandles, Step, StepCtx, StepKind, StepOutcome, StepProfile,
    };

    #[derive(Clone)]
    struct StubSource;
    impl Step for StubSource {
        type Input = ();
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "Source",
                kind: StepKind::Exclusive,
                sticky: false,
                output_queues: vec![QueueSpec::CountBounded { capacity: 4 }],
                branch_ordering: vec![BranchOrdering::ByOrdinal],
            }
        }
        fn try_run(&mut self, _ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
            Ok(StepOutcome::Finished)
        }
    }

    #[derive(Clone)]
    struct StubSink;
    impl Step for StubSink {
        type Input = u32;
        type Outputs = ();
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "Sink",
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

    /// A `u32 → u32` pass-through step used to grow a linear chain to an
    /// arbitrary length between the source and sink.
    #[derive(Clone)]
    struct MiddleStep;
    impl Step for MiddleStep {
        type Input = u32;
        type Outputs = Single<u32>;
        fn profile(&self) -> StepProfile {
            StepProfile {
                name: "Middle",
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

    /// Build an `n`-step linear chain `Source → Middle×(n - 2) → Sink`,
    /// returning the erased step boxes alongside the fully wired graph.
    ///
    /// # Panics
    ///
    /// Panics if `n < 2` (a linear chain needs at least a source and a sink).
    fn linear_chain(n: usize) -> (Vec<Box<dyn ErasedStep>>, ChainGraph) {
        assert!(n >= 2, "linear chain needs at least a source and a sink");

        let mut graph = ChainGraph::new();
        let mut steps: Vec<Box<dyn ErasedStep>> = Vec::with_capacity(n);
        let mut indices: Vec<StepIdx> = Vec::with_capacity(n);

        indices.push(graph.register_step("Source", 1));
        steps.push(Box::new(TypedStep::new(StubSource)));
        for _ in 1..n - 1 {
            indices.push(graph.register_step("Middle", 1));
            steps.push(Box::new(TypedStep::new(MiddleStep)));
        }
        indices.push(graph.register_step("Sink", 0));
        steps.push(Box::new(TypedStep::new(StubSink)));

        for pair in indices.windows(2) {
            graph.wire(pair[0], BranchIdx(0), pair[1]);
        }

        (steps, graph)
    }

    /// Assert the invariants `build_chain_contexts` must uphold for an
    /// `n`-step linear chain: one input/output slot per step, no byte-bounded
    /// queues (the stubs only use `CountBounded` transport), the source's
    /// input is a dummy pre-drained `BranchInputHandle<()>`, and every
    /// downstream step receives a real `BranchInputHandle<u32>` wired from its
    /// producer.
    fn assert_linear_chain_invariants(ctx: &ChainContexts, n: usize) {
        assert_eq!(ctx.inputs.len(), n);
        assert_eq!(ctx.outputs.len(), n);
        assert!(ctx.bounded_queues.is_empty());

        let source = ctx.inputs[0]
            .downcast_ref::<BranchInputHandle<()>>()
            .expect("source must have a dummy unit input handle");
        // Pin the `always_drained()` invariant: a source's input is implicitly
        // drained from t=0, so a regression that swapped it back to a real
        // (never-draining) queue would be caught here, not just the downcast.
        assert!(
            source.is_drained(),
            "source's dummy unit input handle must report drained (always_drained invariant)"
        );
        // Identity, not just type: every `MiddleStep` and the sink share the
        // type `BranchInputHandle<u32>`, so a `find_producer` regression that
        // handed several consumers the SAME producer's branch handle would still
        // downcast and still pass. Push a per-producer distinct value and assert
        // it arrives on that producer's consumer.
        for i in 1..n {
            let input = ctx.inputs[i]
                .downcast_ref::<BranchInputHandle<u32>>()
                .unwrap_or_else(|| panic!("step {i} must have a BranchInputHandle<u32>"));
            let tag = 1000 + u32::try_from(i).expect("chain length fits in u32");
            let producer = ctx.outputs[i - 1]
                .downcast_ref::<OutputHandles<Single<u32>>>()
                .unwrap_or_else(|| panic!("step {} must have OutputHandles<Single<u32>>", i - 1));
            producer.push(tag).expect("producer transport accepts one item");
            assert_eq!(
                input.pop(),
                Some(tag),
                "step {i}'s input must be wired to step {}'s output branch 0",
                i - 1
            );
        }
    }

    /// `build_chain_contexts` wires linear chains of varying length: the
    /// three-step case also exercises `find_all_producers` for a middle step.
    #[rstest]
    #[case(2)]
    #[case(3)]
    #[case(4)]
    fn build_chain_contexts_linear(#[case] n: usize) {
        let (steps, graph) = linear_chain(n);
        let ctx =
            build_chain_contexts(&steps, &graph, crate::builder::InstrumentationLevel::Off, false);
        assert_linear_chain_invariants(&ctx, n);
    }

    /// `ChainGraph::wire` only rejects re-wiring the same *producer* branch, so
    /// nothing stops two producers from targeting one single-input consumer.
    /// `find_producer` must reject that graph rather than return the
    /// first-scanned edge: the caller takes an input handle for that edge only,
    /// so the second producer's branch is never popped and it wedges on
    /// backpressure once its transport fills.
    #[test]
    #[should_panic(expected = "is wired by more than one producer branch")]
    fn find_producer_rejects_duplicate_incoming_edges() {
        let mut graph = ChainGraph::new();
        let source_a = graph.register_step("SourceA", 1);
        let source_b = graph.register_step("SourceB", 1);
        let sink = graph.register_step("Sink", 0);
        graph.wire(source_a, BranchIdx(0), sink);
        graph.wire(source_b, BranchIdx(0), sink);
        let _ = find_producer(&graph, sink);
    }

    /// The single-producer case still resolves to that one edge — the
    /// uniqueness check must not have turned the happy path into a panic.
    #[test]
    fn find_producer_resolves_the_single_incoming_edge() {
        let (_steps, graph) = linear_chain(3);
        assert_eq!(find_producer(&graph, StepIdx(2)), (StepIdx(1), BranchIdx(0)));
    }

    #[test]
    fn registry_covers_edges_with_producer_and_consumer() {
        use crate::builder::InstrumentationLevel as L;
        // Source → Middle → Sink: two producing edges, each with a consumer.
        let (steps, graph) = linear_chain(3);
        let ctx = build_chain_contexts(&steps, &graph, L::Summary, false);
        assert_eq!(ctx.edges.len(), 2, "every bounded producing edge is registered");
        // Identity, not just presence. Labelling each edge with its own consumer is
        // the whole job of `build_consumer_map`, and a count-plus-`is_some()` check
        // passes just as well if the two consumers were swapped or if both edges
        // were labelled with the same one. Pin the pairs.
        let mut pairs: Vec<(&str, Option<&str>)> =
            ctx.edges.iter().map(|e| (e.producer_name, e.consumer_name)).collect();
        pairs.sort_unstable();
        assert_eq!(
            pairs,
            vec![("Middle", Some("Sink")), ("Source", Some("Middle"))],
            "each edge is labelled with its own consumer"
        );
        for e in &ctx.edges {
            assert!(
                e.consumer_step.is_some(),
                "edge from {} has a resolved consumer",
                e.producer_name
            );
            assert!(e.consumer_name.is_some());
            // CountBounded edges expose no byte depth source (occupancy via len only).
            assert!(e.depth_source.is_none(), "count-bounded edge has no byte depth source");
        }
        // Off → no edges registered (zero-overhead path).
        let (steps, graph) = linear_chain(3);
        let off = build_chain_contexts(&steps, &graph, L::Off, false);
        assert!(off.edges.is_empty(), "level Off registers no edges");
    }

    proptest! {
        /// The typed-handle and bounded-queue invariants hold for linear
        /// chains of any length, not just the hand-picked rstest cases.
        #[test]
        fn build_chain_contexts_linear_invariants(n in 2usize..=8) {
            let (steps, graph) = linear_chain(n);
            let ctx = build_chain_contexts(&steps, &graph, crate::builder::InstrumentationLevel::Off, false);
            assert_linear_chain_invariants(&ctx, n);
        }
    }
}

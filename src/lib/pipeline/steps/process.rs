//! Closure-driven mid-steps: `Process`, `ProcessOrdered`,
//! `ProcessWithWorkerState`, `MiAssign`.
//!
//! The four are colocated per Phase 0 design line 371:
//! `process.rs # process(fn), process_with_worker_state(init, fn), mi_assign(fn)`.
//!
//! In addition to the single-output `Process*` family, this module also
//! provides the 2-output fan-out variants `Process2`, `Process2Ordered`, and
//! `Process2WithWorkerState` for the kept/rejects shape (e.g. `correct`'s
//! `CorrectOutputs`).

use std::io;
use std::marker::PhantomData;
use std::sync::Arc;

use crate::pipeline::core::Unpushed;
use crate::pipeline::core::held::HeldSlot;
use crate::pipeline::core::item::{HeapSize, Ordered};
use crate::pipeline::core::outputs::{OrderedBytesSingle, Single};
use crate::pipeline::core::queues::QueueSpec;
use crate::pipeline::core::reorder::BranchOrdering;
use crate::pipeline::core::step::{Step, StepCtx, StepKind, StepOutcome, StepProfile};

// ─────────────────────────────────────────────────────────────────────────────
// Process<I, T, F> — Parallel, FIFO output (Single<T>).
// ─────────────────────────────────────────────────────────────────────────────

/// Closure-driven `Parallel` mid-step with `Single<T>` output (FIFO by
/// arrival). Use [`ProcessOrdered`] when consumers need order preserved.
pub struct Process<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + 'static,
    F: Fn(I) -> io::Result<T> + Send + Sync + 'static,
{
    f: Arc<F>,
    held: HeldSlot<Unpushed<T>>,
    name: &'static str,
    capacity: usize,
    _phantom: PhantomData<fn() -> I>,
}

impl<I, T, F> Process<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + 'static,
    F: Fn(I) -> io::Result<T> + Send + Sync + 'static,
{
    pub fn new(name: &'static str, capacity: usize, f: F) -> Self {
        Self { f: Arc::new(f), held: HeldSlot::new(), name, capacity, _phantom: PhantomData }
    }
}

impl<I, T, F> Clone for Process<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + 'static,
    F: Fn(I) -> io::Result<T> + Send + Sync + 'static,
{
    fn clone(&self) -> Self {
        Self {
            f: Arc::clone(&self.f),
            held: HeldSlot::new(),
            name: self.name,
            capacity: self.capacity,
            _phantom: PhantomData,
        }
    }
}

impl<I, T, F> Step for Process<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + 'static,
    F: Fn(I) -> io::Result<T> + Send + Sync + 'static,
{
    type Input = I;
    type Outputs = Single<T>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: self.name,
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![QueueSpec::CountBounded { capacity: self.capacity }],
            branch_ordering: vec![BranchOrdering::None],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(unpushed) = self.held.take() {
            match ctx.outputs.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }
        let Some(item) = ctx.input.pop() else {
            // No input this call. If upstream is drained, every item has been
            // processed (held output was flushed by the Contention preamble
            // above) and this step will never push again — report Finished.
            // For a Parallel step only the last clone to finish closes the
            // shared output (gated by the StepDrainCounter in the driver).
            if ctx.input.is_drained() {
                return Ok(StepOutcome::Finished);
            }
            return Ok(StepOutcome::NoProgress);
        };
        let out = (self.f)(item)?;
        match ctx.outputs.push(out) {
            Ok(()) => Ok(StepOutcome::Progress),
            Err(unpushed) => {
                self.held.put(unpushed);
                Ok(StepOutcome::Progress)
            }
        }
    }

    fn new_worker_copy(&self) -> Self {
        self.clone()
    }
}

/// Convenience constructor for [`Process`].
pub fn process<I, T, F>(name: &'static str, capacity: usize, f: F) -> Process<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + 'static,
    F: Fn(I) -> io::Result<T> + Send + Sync + 'static,
{
    Process::new(name, capacity, f)
}

// ─────────────────────────────────────────────────────────────────────────────
// ProcessOrdered<I, T, F> — Parallel, ByItemOrdinal output
// (OrderedBytesSingle<T>). The canonical BAM-step shape.
// ─────────────────────────────────────────────────────────────────────────────

/// Closure-driven `Parallel` mid-step with `OrderedBytesSingle<T>` output.
/// Closure must produce `T: HeapSize + Ordered`; the framework's reorder
/// stage uses `T::ordinal()` to preserve global ordering.
///
/// Phase 3's BAM steps that don't fit into a more specific type
/// (`GroupBam`, `MiAssign`) compose via `ProcessOrdered` with a closure
/// that copies the input batch's serial onto the output.
pub struct ProcessOrdered<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(I) -> io::Result<T> + Send + Sync + 'static,
{
    f: Arc<F>,
    held: HeldSlot<Unpushed<T>>,
    name: &'static str,
    limit_bytes: u64,
    _phantom: PhantomData<fn() -> I>,
}

impl<I, T, F> ProcessOrdered<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(I) -> io::Result<T> + Send + Sync + 'static,
{
    pub fn new(name: &'static str, limit_bytes: u64, f: F) -> Self {
        Self { f: Arc::new(f), held: HeldSlot::new(), name, limit_bytes, _phantom: PhantomData }
    }
}

impl<I, T, F> Clone for ProcessOrdered<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(I) -> io::Result<T> + Send + Sync + 'static,
{
    fn clone(&self) -> Self {
        Self {
            f: Arc::clone(&self.f),
            held: HeldSlot::new(),
            name: self.name,
            limit_bytes: self.limit_bytes,
            _phantom: PhantomData,
        }
    }
}

impl<I, T, F> Step for ProcessOrdered<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(I) -> io::Result<T> + Send + Sync + 'static,
{
    type Input = I;
    type Outputs = OrderedBytesSingle<T>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: self.name,
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: self.limit_bytes }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(unpushed) = self.held.take() {
            match ctx.outputs.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }
        let Some(item) = ctx.input.pop() else {
            // No input this call. If upstream is drained, every item has been
            // processed (held output was flushed by the Contention preamble
            // above) and this step will never push again — report Finished.
            // For a Parallel step only the last clone to finish closes the
            // shared output (gated by the StepDrainCounter in the driver).
            if ctx.input.is_drained() {
                return Ok(StepOutcome::Finished);
            }
            return Ok(StepOutcome::NoProgress);
        };
        let out = (self.f)(item)?;
        match ctx.outputs.push(out) {
            Ok(()) => Ok(StepOutcome::Progress),
            Err(unpushed) => {
                self.held.put(unpushed);
                Ok(StepOutcome::Progress)
            }
        }
    }

    fn new_worker_copy(&self) -> Self {
        self.clone()
    }
}

/// Convenience constructor for [`ProcessOrdered`].
pub fn process_ordered<I, T, F>(
    name: &'static str,
    limit_bytes: u64,
    f: F,
) -> ProcessOrdered<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(I) -> io::Result<T> + Send + Sync + 'static,
{
    ProcessOrdered::new(name, limit_bytes, f)
}

// ─────────────────────────────────────────────────────────────────────────────
// ProcessWithWorkerState<I, T, F, S, FInit> — Parallel + lazy per-worker
// state. Used by consensus callers (simplex/duplex/codec) where each
// worker reuses one caller across all batches.
// ─────────────────────────────────────────────────────────────────────────────

/// `Parallel` + lazy per-worker state. The framework's `Clone` resets
/// `state` to `None`; first `try_run` initializes via `init()`, subsequent
/// calls reuse the stored `S` via `&mut`. Each worker owns its clone
/// exclusively (`Parallel` kind), so no synchronization is needed.
///
/// **Implementation note** (deviates from Phase 0 design line 136 which
/// proposed `OnceLock<S>`): `OnceLock` doesn't expose `&mut S`, but
/// consensus callers need mutable access to internal scratch buffers.
/// `Option<S>` + `get_or_insert_with` provides equivalent lazy-init
/// semantics with the required `&mut` access. Race-free because `Parallel`
/// workers each own their clone.
pub struct ProcessWithWorkerState<I, T, F, S, FInit>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(&mut S, I) -> io::Result<T> + Send + Sync + 'static,
    S: Send + HeapSize + 'static,
    FInit: Fn() -> S + Send + Sync + 'static,
{
    f: Arc<F>,
    init: Arc<FInit>,
    /// Lazy per-worker state. `Clone` resets to `None`.
    state: Option<S>,
    held: HeldSlot<Unpushed<T>>,
    name: &'static str,
    limit_bytes: u64,
    _phantom: PhantomData<fn() -> I>,
}

impl<I, T, F, S, FInit> ProcessWithWorkerState<I, T, F, S, FInit>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(&mut S, I) -> io::Result<T> + Send + Sync + 'static,
    S: Send + HeapSize + 'static,
    FInit: Fn() -> S + Send + Sync + 'static,
{
    pub fn new(name: &'static str, limit_bytes: u64, init: FInit, f: F) -> Self {
        Self {
            f: Arc::new(f),
            init: Arc::new(init),
            state: None,
            held: HeldSlot::new(),
            name,
            limit_bytes,
            _phantom: PhantomData,
        }
    }
}

impl<I, T, F, S, FInit> Clone for ProcessWithWorkerState<I, T, F, S, FInit>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(&mut S, I) -> io::Result<T> + Send + Sync + 'static,
    S: Send + HeapSize + 'static,
    FInit: Fn() -> S + Send + Sync + 'static,
{
    fn clone(&self) -> Self {
        Self {
            f: Arc::clone(&self.f),
            init: Arc::clone(&self.init),
            state: None, // <-- per-worker fresh; lazy on first try_run
            held: HeldSlot::new(),
            name: self.name,
            limit_bytes: self.limit_bytes,
            _phantom: PhantomData,
        }
    }
}

impl<I, T, F, S, FInit> Step for ProcessWithWorkerState<I, T, F, S, FInit>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(&mut S, I) -> io::Result<T> + Send + Sync + 'static,
    S: Send + HeapSize + 'static,
    FInit: Fn() -> S + Send + Sync + 'static,
{
    type Input = I;
    type Outputs = OrderedBytesSingle<T>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: self.name,
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: self.limit_bytes }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(unpushed) = self.held.take() {
            match ctx.outputs.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }
        let Some(item) = ctx.input.pop() else {
            // No input this call. If upstream is drained, every item has been
            // processed (held output was flushed by the Contention preamble
            // above) and this step will never push again — report Finished.
            // For a Parallel step only the last clone to finish closes the
            // shared output (gated by the StepDrainCounter in the driver).
            if ctx.input.is_drained() {
                return Ok(StepOutcome::Finished);
            }
            return Ok(StepOutcome::NoProgress);
        };
        let state = self.state.get_or_insert_with(|| (self.init)());
        let out = (self.f)(state, item)?;
        match ctx.outputs.push(out) {
            Ok(()) => Ok(StepOutcome::Progress),
            Err(unpushed) => {
                self.held.put(unpushed);
                Ok(StepOutcome::Progress)
            }
        }
    }

    fn new_worker_copy(&self) -> Self {
        self.clone()
    }
}

#[cfg(test)]
impl<I, T, F, S, FInit> ProcessWithWorkerState<I, T, F, S, FInit>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(&mut S, I) -> io::Result<T> + Send + Sync + 'static,
    S: Send + HeapSize + 'static,
    FInit: Fn() -> S + Send + Sync + 'static,
{
    /// Run the step's closure on one item, as `try_run` does, without a
    /// pipeline: lets a unit test compare the step's output directly.
    pub(crate) fn apply_one(&mut self, item: I) -> io::Result<T> {
        let state = self.state.get_or_insert_with(|| (self.init)());
        (self.f)(state, item)
    }
}

/// Convenience constructor for [`ProcessWithWorkerState`].
pub fn process_with_worker_state<I, T, F, S, FInit>(
    name: &'static str,
    limit_bytes: u64,
    init: FInit,
    f: F,
) -> ProcessWithWorkerState<I, T, F, S, FInit>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(&mut S, I) -> io::Result<T> + Send + Sync + 'static,
    S: Send + HeapSize + 'static,
    FInit: Fn() -> S + Send + Sync + 'static,
{
    ProcessWithWorkerState::new(name, limit_bytes, init, f)
}

// ─────────────────────────────────────────────────────────────────────────────
// Process2WithWorkerState<I, A, B, S, Init, F> — Parallel + lazy per-worker
// state + 2-output fan-out. Mirror of `ProcessWithWorkerState` widened to two
// ordered + byte-bounded output branches. Used by `CorrectStep` (kept +
// rejects) where each worker reuses one `LruCache` across all batches without
// `thread_local!` debt at every 2-output worker-state call site.
// ─────────────────────────────────────────────────────────────────────────────

/// `Parallel` + lazy per-worker state + 2-output fan-out. `Clone` resets
/// `state` to `None`; first `try_run` initializes via `init()`; subsequent
/// calls reuse the stored `S` via `&mut`. Each worker owns its clone
/// exclusively (`Parallel` kind), so no synchronization is needed.
///
/// **Implementation note** (deviates from Phase 0 design line 136 which
/// proposed `OnceLock<S>`): `OnceLock` doesn't expose `&mut S`, but
/// consensus callers need mutable access to internal scratch buffers.
/// `Option<S>` + `get_or_insert_with` provides equivalent lazy-init
/// semantics with the required `&mut` access. Race-free because `Parallel`
/// workers each own their clone. This applies to this variant for the same
/// reasons as the 1-output sibling [`ProcessWithWorkerState`].
pub struct Process2WithWorkerState<I, A, B, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    f: Arc<F>,
    init: Arc<Init>,
    state: Option<S>,
    held_a: HeldSlot<Unpushed<A>>,
    held_b: HeldSlot<Unpushed<B>>,
    name: &'static str,
    limit_bytes_a: u64,
    limit_bytes_b: u64,
    /// Declare branch B's queue outside the queue budget
    /// ([`Self::with_fixed_limit_b`]). Default `false`.
    fixed_limit_b: bool,
    _phantom: PhantomData<fn() -> I>,
}

impl<I, A, B, S, Init, F> Process2WithWorkerState<I, A, B, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    pub fn new(
        name: &'static str,
        limit_bytes_a: u64,
        limit_bytes_b: u64,
        init: Init,
        f: F,
    ) -> Self {
        Self {
            f: Arc::new(f),
            init: Arc::new(init),
            state: None,
            held_a: HeldSlot::new(),
            held_b: HeldSlot::new(),
            name,
            limit_bytes_a,
            limit_bytes_b,
            fixed_limit_b: false,
            _phantom: PhantomData,
        }
    }

    /// Whether branch B's queue is [`QueueSpec::FixedByteBounded`]: outside
    /// the run's queue budget and never rebalanced. Default `false`
    /// (budgeted, as branch A always is). A stage tee sets it so its side
    /// branch takes no share of the budget.
    #[must_use]
    pub fn with_fixed_limit_b(mut self, fixed: bool) -> Self {
        self.fixed_limit_b = fixed;
        self
    }
}

impl<I, A, B, S, Init, F> Clone for Process2WithWorkerState<I, A, B, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    fn clone(&self) -> Self {
        Self {
            f: Arc::clone(&self.f),
            init: Arc::clone(&self.init),
            state: None, // per-worker fresh; lazy on first try_run
            held_a: HeldSlot::new(),
            held_b: HeldSlot::new(),
            name: self.name,
            limit_bytes_a: self.limit_bytes_a,
            limit_bytes_b: self.limit_bytes_b,
            fixed_limit_b: self.fixed_limit_b,
            _phantom: PhantomData,
        }
    }
}

impl<I, A, B, S, Init, F> Step for Process2WithWorkerState<I, A, B, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    type Input = I;
    type Outputs = crate::pipeline::core::outputs::OrderedBytesTuple2<A, B>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: self.name,
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![
                QueueSpec::ByteBounded { limit_bytes: self.limit_bytes_a },
                QueueSpec::byte_bounded(self.limit_bytes_b, self.fixed_limit_b),
            ],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal, BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let view = ctx.outputs.view();

        if let Some(unpushed) = self.held_a.take() {
            match view.a.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held_a.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }
        if let Some(unpushed) = self.held_b.take() {
            match view.b.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held_b.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }

        let Some(item) = ctx.input.pop() else {
            // No input this call. If upstream is drained, every item has been
            // processed (held output was flushed by the Contention preamble
            // above) and this step will never push again — report Finished.
            // For a Parallel step only the last clone to finish closes the
            // shared output (gated by the StepDrainCounter in the driver).
            if ctx.input.is_drained() {
                return Ok(StepOutcome::Finished);
            }
            return Ok(StepOutcome::NoProgress);
        };
        let state = self.state.get_or_insert_with(|| (self.init)());
        let Process2Output { a, b } = (self.f)(state, item)?;

        if let Some(av) = a
            && let Err(unpushed) = view.a.push(av)
        {
            self.held_a.put(unpushed);
        }
        if let Some(bv) = b
            && let Err(unpushed) = view.b.push(bv)
        {
            self.held_b.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }

    fn new_worker_copy(&self) -> Self {
        self.clone()
    }
}

#[cfg(test)]
impl<I, A, B, S, Init, F> Process2WithWorkerState<I, A, B, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    /// Run the step's closure on one item, as `try_run` does, without a
    /// pipeline: lets a unit test compare the step's outputs directly.
    pub(crate) fn apply_one(&mut self, item: I) -> io::Result<Process2Output<A, B>> {
        let state = self.state.get_or_insert_with(|| (self.init)());
        (self.f)(state, item)
    }
}

/// Convenience constructor for [`Process2WithWorkerState`].
pub fn process2_with_worker_state<I, A, B, S, Init, F>(
    name: &'static str,
    limit_bytes_a: u64,
    limit_bytes_b: u64,
    init: Init,
    f: F,
) -> Process2WithWorkerState<I, A, B, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    Process2WithWorkerState::new(name, limit_bytes_a, limit_bytes_b, init, f)
}

// ─────────────────────────────────────────────────────────────────────────────
// Process3WithWorkerState<I, A, B, C, S, Init, F> — Parallel + lazy per-worker
// state + 3-output fan-out. Mirror of `Process2WithWorkerState` widened to
// three ordered + byte-bounded output branches. Used by the paired FASTQ
// encode (R1 / R2 / other), where each worker reuses one scratch buffer set
// across all batches. Each branch carries its own `HeldSlot` for independent
// backpressure, exactly as the 2-output sibling.
// ─────────────────────────────────────────────────────────────────────────────

/// Output of a [`Process3WithWorkerState`] closure: one optional value per
/// output branch.
///
/// The rule for returning `None` on an ordered branch is the same one stated at
/// length on [`Process2Output`], because both types feed the same `ReorderStage`
/// contract: `None` is safe when the branch mints its own **dense, branch-local**
/// ordinals, and unsafe when the branch propagates the *input's* ordinal, where
/// the skip leaves a permanent hole that stalls the run. See [`Process2Output`]
/// for why that stalls rather than merely dropping an item.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Process3Output<A, B, C> {
    pub a: Option<A>,
    pub b: Option<B>,
    pub c: Option<C>,
}

impl<A, B, C> Process3Output<A, B, C> {
    #[must_use]
    pub fn both3(a: A, b: B, c: C) -> Self {
        Self { a: Some(a), b: Some(b), c: Some(c) }
    }
}

/// `Parallel` + lazy per-worker state + 3-output fan-out. `Clone` resets
/// `state` to `None`; first `try_run` initializes via `init()`; subsequent
/// calls reuse the stored `S` via `&mut`. Each worker owns its clone
/// exclusively (`Parallel` kind), so no synchronization is needed. Mirror of
/// [`Process2WithWorkerState`] with a third branch.
pub struct Process3WithWorkerState<I, A, B, C, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    C: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process3Output<A, B, C>> + Send + Sync + 'static,
{
    f: Arc<F>,
    init: Arc<Init>,
    state: Option<S>,
    held_a: HeldSlot<Unpushed<A>>,
    held_b: HeldSlot<Unpushed<B>>,
    held_c: HeldSlot<Unpushed<C>>,
    name: &'static str,
    limit_bytes_a: u64,
    limit_bytes_b: u64,
    limit_bytes_c: u64,
    _phantom: PhantomData<fn() -> I>,
}

impl<I, A, B, C, S, Init, F> Process3WithWorkerState<I, A, B, C, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    C: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process3Output<A, B, C>> + Send + Sync + 'static,
{
    pub fn new(
        name: &'static str,
        limit_bytes_a: u64,
        limit_bytes_b: u64,
        limit_bytes_c: u64,
        init: Init,
        f: F,
    ) -> Self {
        Self {
            f: Arc::new(f),
            init: Arc::new(init),
            state: None,
            held_a: HeldSlot::new(),
            held_b: HeldSlot::new(),
            held_c: HeldSlot::new(),
            name,
            limit_bytes_a,
            limit_bytes_b,
            limit_bytes_c,
            _phantom: PhantomData,
        }
    }
}

impl<I, A, B, C, S, Init, F> Clone for Process3WithWorkerState<I, A, B, C, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    C: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process3Output<A, B, C>> + Send + Sync + 'static,
{
    fn clone(&self) -> Self {
        Self {
            f: Arc::clone(&self.f),
            init: Arc::clone(&self.init),
            state: None, // per-worker fresh; lazy on first try_run
            held_a: HeldSlot::new(),
            held_b: HeldSlot::new(),
            held_c: HeldSlot::new(),
            name: self.name,
            limit_bytes_a: self.limit_bytes_a,
            limit_bytes_b: self.limit_bytes_b,
            limit_bytes_c: self.limit_bytes_c,
            _phantom: PhantomData,
        }
    }
}

impl<I, A, B, C, S, Init, F> Step for Process3WithWorkerState<I, A, B, C, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    C: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process3Output<A, B, C>> + Send + Sync + 'static,
{
    type Input = I;
    type Outputs = crate::pipeline::core::outputs::OrderedBytesTuple3<A, B, C>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: self.name,
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![
                QueueSpec::ByteBounded { limit_bytes: self.limit_bytes_a },
                QueueSpec::ByteBounded { limit_bytes: self.limit_bytes_b },
                QueueSpec::ByteBounded { limit_bytes: self.limit_bytes_c },
            ],
            branch_ordering: vec![
                BranchOrdering::ByItemOrdinal,
                BranchOrdering::ByItemOrdinal,
                BranchOrdering::ByItemOrdinal,
            ],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let view = ctx.outputs.view();

        if let Some(unpushed) = self.held_a.take() {
            match view.a.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held_a.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }
        if let Some(unpushed) = self.held_b.take() {
            match view.b.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held_b.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }
        if let Some(unpushed) = self.held_c.take() {
            match view.c.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held_c.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }

        let Some(item) = ctx.input.pop() else {
            if ctx.input.is_drained() {
                return Ok(StepOutcome::Finished);
            }
            return Ok(StepOutcome::NoProgress);
        };
        let state = self.state.get_or_insert_with(|| (self.init)());
        let Process3Output { a, b, c } = (self.f)(state, item)?;

        if let Some(av) = a
            && let Err(unpushed) = view.a.push(av)
        {
            self.held_a.put(unpushed);
        }
        if let Some(bv) = b
            && let Err(unpushed) = view.b.push(bv)
        {
            self.held_b.put(unpushed);
        }
        if let Some(cv) = c
            && let Err(unpushed) = view.c.push(cv)
        {
            self.held_c.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }

    fn new_worker_copy(&self) -> Self {
        self.clone()
    }
}

/// Convenience constructor for [`Process3WithWorkerState`].
#[allow(clippy::too_many_arguments)]
pub fn process3_with_worker_state<I, A, B, C, S, Init, F>(
    name: &'static str,
    limit_bytes_a: u64,
    limit_bytes_b: u64,
    limit_bytes_c: u64,
    init: Init,
    f: F,
) -> Process3WithWorkerState<I, A, B, C, S, Init, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    C: Send + HeapSize + Ordered + 'static,
    S: Send + HeapSize + 'static,
    Init: Fn() -> S + Send + Sync + 'static,
    F: Fn(&mut S, I) -> io::Result<Process3Output<A, B, C>> + Send + Sync + 'static,
{
    Process3WithWorkerState::new(name, limit_bytes_a, limit_bytes_b, limit_bytes_c, init, f)
}

// ─────────────────────────────────────────────────────────────────────────────
// MiAssign<I, F> — Serial + monotonic MI counter. Used for deterministic
// MoleculeId numbering across input batches.
// ─────────────────────────────────────────────────────────────────────────────

/// `Serial` closure-driven step that maintains a monotonic MI counter.
/// Used by `group` / `dedup` for deterministic `MoleculeId` numbering.
/// The closure receives `(&mut next_mi, input)` and returns the transformed
/// output (with MI tags applied to records).
pub struct MiAssign<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(&mut u64, I) -> io::Result<T> + Send + Sync + 'static,
{
    f: Arc<F>,
    next_mi: u64,
    held: HeldSlot<Unpushed<T>>,
    name: &'static str,
    limit_bytes: u64,
    _phantom: PhantomData<fn() -> I>,
}

impl<I, T, F> MiAssign<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(&mut u64, I) -> io::Result<T> + Send + Sync + 'static,
{
    pub fn new(name: &'static str, limit_bytes: u64, f: F) -> Self {
        Self {
            f: Arc::new(f),
            next_mi: 0,
            held: HeldSlot::new(),
            name,
            limit_bytes,
            _phantom: PhantomData,
        }
    }
}

impl<I, T, F> Step for MiAssign<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(&mut u64, I) -> io::Result<T> + Send + Sync + 'static,
{
    type Input = I;
    type Outputs = OrderedBytesSingle<T>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: self.name,
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: self.limit_bytes }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(unpushed) = self.held.take() {
            match ctx.outputs.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }
        let Some(item) = ctx.input.pop() else {
            // No input this call. If upstream is drained, every item has been
            // processed (held output was flushed by the Contention preamble
            // above) and this step will never push again — report Finished.
            //
            // Unlike the `Parallel` steps above, this one is `Serial`: the
            // driver keeps a single mutex-protected instance shared by every
            // eligible worker and never calls `new_worker_copy`, so there are
            // no sibling clones to wait for and no `StepDrainCounter` to
            // coordinate. Whichever worker holds the lock when the input
            // drains reports `Finished` once, and the shared `DrainGate`
            // latches that so the others never re-run the step.
            if ctx.input.is_drained() {
                return Ok(StepOutcome::Finished);
            }
            return Ok(StepOutcome::NoProgress);
        };
        let out = (self.f)(&mut self.next_mi, item)?;
        match ctx.outputs.push(out) {
            Ok(()) => Ok(StepOutcome::Progress),
            Err(unpushed) => {
                self.held.put(unpushed);
                Ok(StepOutcome::Progress)
            }
        }
    }
}

/// Convenience constructor for [`MiAssign`].
pub fn mi_assign<I, T, F>(name: &'static str, limit_bytes: u64, f: F) -> MiAssign<I, T, F>
where
    I: Send + HeapSize + 'static,
    T: Send + HeapSize + Ordered + 'static,
    F: Fn(&mut u64, I) -> io::Result<T> + Send + Sync + 'static,
{
    MiAssign::new(name, limit_bytes, f)
}

// ─────────────────────────────────────────────────────────────────────────────
// Process2<I, A, B, F> — Parallel, fan-out to two unordered output branches.
// Used by `correct`/`filter`-style commands that emit a primary output plus
// a rejects/secondary output. Both branches are `BranchOrdering::None` (FIFO
// by arrival) so workers can race to push without ordinal coordination.
//
// Backpressure: each branch carries its own `HeldSlot`. If branch A pushes
// fail, the rejected item is parked in `held_a` and the next `try_run`
// drains it before popping new input. Branch B is independent. This means
// a stuck consumer on one side won't drop items — but it also means a
// permanently slow consumer will eventually block the step. The dispatch that
// first parks an item still returns `Progress` (with the produced item(s)
// buffered — up to one per branch, since a single dispatch can fill both
// `held_a` and `held_b`); `Contention` is reported only on a *subsequent*
// dispatch, by the held-drain preamble, when a still-held item cannot be
// pushed. Each branch holds at most one item (one input is popped per call).
// ─────────────────────────────────────────────────────────────────────────────

/// Output of a [`Process2`] closure: one optional value per output branch.
/// Either branch may be `None` to indicate "no item produced for this
/// branch this call" (filter / sparse fan-out).
///
/// # Returning `None` on an ordered branch
///
/// `None` is safe only when that branch mints its own **dense, branch-local**
/// ordinals — i.e. the closure numbers what it emits, so skipping an input
/// simply means the next emitted item takes the next ordinal.
///
/// It is **not** safe when the branch propagates the *input's* ordinal. Omitting
/// an item then leaves a permanent hole in the sequence, and a branch wired with
/// [`BranchOrdering::ByItemOrdinal`] has a `ReorderStage` that releases items
/// only in contiguous order — so it waits forever for an ordinal no one will
/// ever emit. That is a stall, not a dropped item: the run hangs rather than
/// producing short output, which is why it is worth stating here rather than
/// leaving to be discovered.
///
/// The same caveat applies to [`Process2Ordered`] and
/// [`Process2WithWorkerState`], which share this output type.
///
/// [`BranchOrdering::ByItemOrdinal`]: crate::pipeline::core::reorder::BranchOrdering
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Process2Output<A, B> {
    pub a: Option<A>,
    pub b: Option<B>,
}

impl<A, B> Process2Output<A, B> {
    #[must_use]
    pub fn both(a: A, b: B) -> Self {
        Self { a: Some(a), b: Some(b) }
    }

    #[must_use]
    pub fn only_a(a: A) -> Self {
        Self { a: Some(a), b: None }
    }

    #[must_use]
    pub fn only_b(b: B) -> Self {
        Self { a: None, b: Some(b) }
    }

    #[must_use]
    pub fn none() -> Self {
        Self { a: None, b: None }
    }
}

/// Closure-driven `Parallel` mid-step that fans out to two unordered output
/// branches `(A, B)`. The closure returns a [`Process2Output`] describing
/// what to push to each branch.
///
/// Both output branches use `BranchOrdering::None`. If the consumer of either
/// branch needs ordering, prefer composing single-output ordered steps
/// instead — `Process2` is for the sparse-output / rejects-path shape.
pub struct Process2<I, A, B, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    F: Fn(I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    f: Arc<F>,
    held_a: HeldSlot<Unpushed<A>>,
    held_b: HeldSlot<Unpushed<B>>,
    name: &'static str,
    capacity_a: usize,
    capacity_b: usize,
    _phantom: PhantomData<fn() -> I>,
}

impl<I, A, B, F> Process2<I, A, B, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    F: Fn(I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    pub fn new(name: &'static str, capacity_a: usize, capacity_b: usize, f: F) -> Self {
        Self {
            f: Arc::new(f),
            held_a: HeldSlot::new(),
            held_b: HeldSlot::new(),
            name,
            capacity_a,
            capacity_b,
            _phantom: PhantomData,
        }
    }
}

impl<I, A, B, F> Clone for Process2<I, A, B, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    F: Fn(I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    fn clone(&self) -> Self {
        Self {
            f: Arc::clone(&self.f),
            held_a: HeldSlot::new(),
            held_b: HeldSlot::new(),
            name: self.name,
            capacity_a: self.capacity_a,
            capacity_b: self.capacity_b,
            _phantom: PhantomData,
        }
    }
}

impl<I, A, B, F> Step for Process2<I, A, B, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    F: Fn(I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    type Input = I;
    type Outputs = (A, B);

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: self.name,
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![
                QueueSpec::CountBounded { capacity: self.capacity_a },
                QueueSpec::CountBounded { capacity: self.capacity_b },
            ],
            branch_ordering: vec![BranchOrdering::None, BranchOrdering::None],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let view = ctx.outputs.view();

        // Drain held items first. A branch that's still rejecting blocks
        // forward progress on this worker until the consumer drains.
        if let Some(unpushed) = self.held_a.take() {
            match view.a.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held_a.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }
        if let Some(unpushed) = self.held_b.take() {
            match view.b.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held_b.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }

        let Some(item) = ctx.input.pop() else {
            // No input this call. If upstream is drained, every item has been
            // processed (held output was flushed by the Contention preamble
            // above) and this step will never push again — report Finished.
            // For a Parallel step only the last clone to finish closes the
            // shared output (gated by the StepDrainCounter in the driver).
            if ctx.input.is_drained() {
                return Ok(StepOutcome::Finished);
            }
            return Ok(StepOutcome::NoProgress);
        };
        let Process2Output { a, b } = (self.f)(item)?;

        // Push each side. If either is rejected, hold and continue —
        // we still made progress (consumed input + produced what we could).
        if let Some(av) = a
            && let Err(unpushed) = view.a.push(av)
        {
            self.held_a.put(unpushed);
        }
        if let Some(bv) = b
            && let Err(unpushed) = view.b.push(bv)
        {
            self.held_b.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }

    fn new_worker_copy(&self) -> Self {
        self.clone()
    }
}

/// Convenience constructor for [`Process2`].
pub fn process2<I, A, B, F>(
    name: &'static str,
    capacity_a: usize,
    capacity_b: usize,
    f: F,
) -> Process2<I, A, B, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    F: Fn(I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    Process2::new(name, capacity_a, capacity_b, f)
}

// ─────────────────────────────────────────────────────────────────────────────
// Process2Ordered<I, A, B, F> — Parallel, fan-out to two ordered + byte-bounded
// branches. Both branches use `BranchOrdering::ByItemOrdinal` so each output
// stream is reorderable into input order downstream. Use this when both
// outputs need to be BAM-sortable (e.g., `filter` emitting kept and rejected
// records that each feed an ordered `BgzfCompress` + `WriteBgzfFile` chain).
//
// Backpressure semantics mirror `Process2`: per-branch `HeldSlot` parks the
// rejected item and the next `try_run` retries before popping new input.
// ─────────────────────────────────────────────────────────────────────────────

/// Closure-driven `Parallel` mid-step that fans out to two ordered output
/// branches `(A, B)`, both `BranchOrdering::ByItemOrdinal`. The closure
/// returns a [`Process2Output`] describing what to push to each branch.
///
/// Both `A` and `B` must implement [`Ordered`] + [`HeapSize`]: each
/// branch's reorder stage uses `item.ordinal()` to release in input
/// order and the byte-bounded queue uses `heap_size()` for admission
/// control.
pub struct Process2Ordered<I, A, B, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    F: Fn(I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    f: Arc<F>,
    held_a: HeldSlot<Unpushed<A>>,
    held_b: HeldSlot<Unpushed<B>>,
    name: &'static str,
    limit_bytes_a: u64,
    limit_bytes_b: u64,
    _phantom: PhantomData<fn() -> I>,
}

impl<I, A, B, F> Process2Ordered<I, A, B, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    F: Fn(I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    pub fn new(name: &'static str, limit_bytes_a: u64, limit_bytes_b: u64, f: F) -> Self {
        Self {
            f: Arc::new(f),
            held_a: HeldSlot::new(),
            held_b: HeldSlot::new(),
            name,
            limit_bytes_a,
            limit_bytes_b,
            _phantom: PhantomData,
        }
    }
}

impl<I, A, B, F> Clone for Process2Ordered<I, A, B, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    F: Fn(I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    fn clone(&self) -> Self {
        Self {
            f: Arc::clone(&self.f),
            held_a: HeldSlot::new(),
            held_b: HeldSlot::new(),
            name: self.name,
            limit_bytes_a: self.limit_bytes_a,
            limit_bytes_b: self.limit_bytes_b,
            _phantom: PhantomData,
        }
    }
}

impl<I, A, B, F> Step for Process2Ordered<I, A, B, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    F: Fn(I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    type Input = I;
    type Outputs = crate::pipeline::core::outputs::OrderedBytesTuple2<A, B>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: self.name,
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![
                QueueSpec::ByteBounded { limit_bytes: self.limit_bytes_a },
                QueueSpec::ByteBounded { limit_bytes: self.limit_bytes_b },
            ],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal, BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let view = ctx.outputs.view();

        if let Some(unpushed) = self.held_a.take() {
            match view.a.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held_a.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }
        if let Some(unpushed) = self.held_b.take() {
            match view.b.retry(unpushed) {
                Ok(()) => {}
                Err(again) => {
                    self.held_b.put(again);
                    return Ok(StepOutcome::Contention);
                }
            }
        }

        let Some(item) = ctx.input.pop() else {
            // No input this call. If upstream is drained, every item has been
            // processed (held output was flushed by the Contention preamble
            // above) and this step will never push again — report Finished.
            // For a Parallel step only the last clone to finish closes the
            // shared output (gated by the StepDrainCounter in the driver).
            if ctx.input.is_drained() {
                return Ok(StepOutcome::Finished);
            }
            return Ok(StepOutcome::NoProgress);
        };
        let Process2Output { a, b } = (self.f)(item)?;

        if let Some(av) = a
            && let Err(unpushed) = view.a.push(av)
        {
            self.held_a.put(unpushed);
        }
        if let Some(bv) = b
            && let Err(unpushed) = view.b.push(bv)
        {
            self.held_b.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }

    fn new_worker_copy(&self) -> Self {
        self.clone()
    }
}

/// Convenience constructor for [`Process2Ordered`].
pub fn process2_ordered<I, A, B, F>(
    name: &'static str,
    limit_bytes_a: u64,
    limit_bytes_b: u64,
    f: F,
) -> Process2Ordered<I, A, B, F>
where
    I: Send + HeapSize + 'static,
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    F: Fn(I) -> io::Result<Process2Output<A, B>> + Send + Sync + 'static,
{
    Process2Ordered::new(name, limit_bytes_a, limit_bytes_b, f)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pipeline::core::{PipelineBuilder, PipelineConfig};
    use std::sync::Mutex;
    use std::sync::atomic::{AtomicU32, Ordering as AtomicOrd};

    /// Source emitting `remaining` items via a shared atomic counter; safe for
    /// single- and multi-worker `Parallel` execution. (Relocated here with the
    /// `process2` pipeline-run tests below: the `fgumi-pipeline-core` crate that
    /// owns the builder can't depend on this `pipeline::steps` layer, so these
    /// end-to-end `process2` tests live next to `process2` itself.)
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

    /// Sink that pops and collects the values it receives. Collecting the
    /// actual values (rather than only a count) lets the fan-out tests assert
    /// the exact multiset routed to each branch: a bug that drops, duplicates,
    /// swaps, or misroutes values while preserving the per-branch count would
    /// slip past a count-only assertion.
    #[derive(Clone)]
    struct ParallelCollectingSink {
        received: Arc<Mutex<Vec<u32>>>,
    }
    impl Step for ParallelCollectingSink {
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
                    self.received.lock().expect("sink mutex poisoned").push(v);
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

    /// Sorted copy of a collecting sink's values, for multiset assertions
    /// (workers pop concurrently, so arrival order is non-deterministic).
    fn sorted_received(received: &Arc<Mutex<Vec<u32>>>) -> Vec<u32> {
        let mut values = received.lock().expect("sink mutex poisoned").clone();
        values.sort_unstable();
        values
    }

    #[test]
    fn pipeline_run_process2_fans_out_to_two_sinks() {
        let remaining = Arc::new(AtomicU32::new(20));
        let evens_received = Arc::new(Mutex::new(Vec::new()));
        let odds_received = Arc::new(Mutex::new(Vec::new()));

        // Process2 routes even items to branch A, odd items to branch B.
        let split = process2::<u32, u32, u32, _>("EvenOddSplit", 32, 32, |x: u32| {
            if x.is_multiple_of(2) {
                Ok(Process2Output::only_a(x))
            } else {
                Ok(Process2Output::only_b(x))
            }
        });

        let builder = PipelineBuilder::new();
        let after_split =
            builder.chain(SharedCountingSource { remaining: Arc::clone(&remaining) }).chain(split);
        let multi = after_split.into_multi();
        multi
            .b0
            .chain(ParallelCollectingSink { received: Arc::clone(&evens_received) })
            .into_sink_marker();
        multi
            .b1
            .chain(ParallelCollectingSink { received: Arc::clone(&odds_received) })
            .into_sink_marker();

        let pipeline = builder.build().unwrap();
        let result = pipeline.run(PipelineConfig { threads: 4, ..Default::default() });
        assert!(result.is_ok(), "run failed: {:?}", result.err());

        // Source emits values [20, 19, ..., 1]. Assert the exact multiset each
        // branch received, not just the count: evens = {2, 4, ..., 20}, odds =
        // {1, 3, ..., 19}.
        let expected_evens: Vec<u32> = (1..=10).map(|k| k * 2).collect();
        let expected_odds: Vec<u32> = (0..10).map(|k| k * 2 + 1).collect();
        assert_eq!(sorted_received(&evens_received), expected_evens, "evens values");
        assert_eq!(sorted_received(&odds_received), expected_odds, "odds values");
    }

    #[test]
    fn pipeline_run_process2_drops_branches_emit_none() {
        let remaining = Arc::new(AtomicU32::new(15));
        let kept = Arc::new(Mutex::new(Vec::new()));
        let dropped = Arc::new(Mutex::new(Vec::new()));

        // Keep multiples of 3 on branch A, route the rest to branch B, drop 1.
        let filter = process2::<u32, u32, u32, _>("FilterStep", 16, 16, |x: u32| {
            if x == 1 {
                Ok(Process2Output::none())
            } else if x.is_multiple_of(3) {
                Ok(Process2Output::only_a(x))
            } else {
                Ok(Process2Output::only_b(x))
            }
        });

        let builder = PipelineBuilder::new();
        let after =
            builder.chain(SharedCountingSource { remaining: Arc::clone(&remaining) }).chain(filter);
        let multi = after.into_multi();
        multi.b0.chain(ParallelCollectingSink { received: Arc::clone(&kept) }).into_sink_marker();
        multi
            .b1
            .chain(ParallelCollectingSink { received: Arc::clone(&dropped) })
            .into_sink_marker();

        let pipeline = builder.build().unwrap();
        let result = pipeline.run(PipelineConfig { threads: 4, ..Default::default() });
        assert!(result.is_ok(), "run failed: {:?}", result.err());

        // [15..1]: multiples of 3 kept = {3, 6, 9, 12, 15}; value 1 dropped; the
        // other 9 on branch B. Assert the exact multiset per branch, not just
        // the count, so a misroute that preserves counts can't slip through.
        assert_eq!(sorted_received(&kept), vec![3, 6, 9, 12, 15], "kept values");
        assert_eq!(
            sorted_received(&dropped),
            vec![2, 4, 5, 7, 8, 10, 11, 13, 14],
            "other-branch values"
        );
    }

    #[derive(Debug, PartialEq, Eq)]
    struct Item {
        ord: u64,
        v: u32,
    }
    impl HeapSize for Item {
        fn heap_size(&self) -> usize {
            std::mem::size_of::<Self>()
        }
    }
    impl Ordered for Item {
        fn ordinal(&self) -> u64 {
            self.ord
        }
    }

    #[test]
    fn process_profile_is_parallel_fifo() {
        let s: Process<u32, u32, _> = process("test", 4, |x: u32| Ok(x + 1));
        let p = s.profile();
        assert_eq!(p.kind, StepKind::Parallel);
        assert!(!p.sticky);
        assert_eq!(p.branch_ordering, vec![BranchOrdering::None]);
    }

    #[test]
    fn process_ordered_profile_is_parallel_byitem() {
        let s: ProcessOrdered<Item, Item, _> =
            process_ordered("test", 1024, |x: Item| Ok(Item { ord: x.ord, v: x.v + 1 }));
        let p = s.profile();
        assert_eq!(p.kind, StepKind::Parallel);
        assert_eq!(p.branch_ordering, vec![BranchOrdering::ByItemOrdinal]);
    }

    #[test]
    fn process_with_worker_state_clone_resets_state() {
        let s = process_with_worker_state::<Item, Item, _, u64, _>(
            "stateful",
            1024,
            || 0u64, // init
            |state, item| {
                *state += 1;
                Ok(Item { ord: item.ord, v: u32::try_from(*state).unwrap_or(0) })
            },
        );
        let cloned = s.clone();
        assert!(s.state.is_none());
        assert!(cloned.state.is_none());
    }

    #[test]
    fn process2_profile_is_parallel_two_unordered_branches() {
        let s: Process2<u32, u32, String, _> =
            process2("test2", 4, 4, |x: u32| Ok(Process2Output::both(x + 1, x.to_string())));
        let p = s.profile();
        assert_eq!(p.name, "test2");
        assert_eq!(p.kind, StepKind::Parallel);
        assert!(!p.sticky);
        assert_eq!(p.output_queues.len(), 2);
        assert_eq!(p.branch_ordering, vec![BranchOrdering::None, BranchOrdering::None]);
    }

    #[test]
    fn process2_output_constructors() {
        let both: Process2Output<u32, &str> = Process2Output::both(1, "a");
        assert_eq!(both.a, Some(1));
        assert_eq!(both.b, Some("a"));

        let only_a: Process2Output<u32, &str> = Process2Output::only_a(2);
        assert_eq!(only_a.a, Some(2));
        assert_eq!(only_a.b, None);

        let only_b: Process2Output<u32, &str> = Process2Output::only_b("b");
        assert_eq!(only_b.a, None);
        assert_eq!(only_b.b, Some("b"));

        let none: Process2Output<u32, &str> = Process2Output::none();
        assert_eq!(none.a, None);
        assert_eq!(none.b, None);
    }

    #[test]
    fn process2_with_worker_state_clone_resets_state() {
        #[derive(Default)]
        struct WS {
            counter: u32,
        }
        impl HeapSize for WS {
            fn heap_size(&self) -> usize {
                0
            }
        }

        let step = process2_with_worker_state::<Item, Item, Item, WS, _, _>(
            "stateful2",
            1024,
            1024,
            WS::default,
            |state, item| {
                state.counter += 1;
                Ok(Process2Output::both(
                    Item { ord: item.ord, v: state.counter },
                    Item { ord: item.ord, v: state.counter },
                ))
            },
        );
        let cloned = step.clone();
        assert!(step.state.is_none());
        assert!(cloned.state.is_none());
    }

    #[test]
    fn process2_with_worker_state_profile_is_parallel_byitem_two_branches() {
        #[derive(Default)]
        struct WS;
        impl HeapSize for WS {
            fn heap_size(&self) -> usize {
                0
            }
        }

        let step = process2_with_worker_state::<Item, Item, Item, WS, _, _>(
            "stateful2-profile",
            512,
            1024,
            WS::default,
            |_state, item| Ok(Process2Output::both(item, Item { ord: 0, v: 0 })),
        );
        let profile = step.profile();
        assert_eq!(profile.kind, StepKind::Parallel);
        assert_eq!(profile.output_queues.len(), 2);
        assert_eq!(
            profile.output_queues,
            vec![
                QueueSpec::ByteBounded { limit_bytes: 512 },
                QueueSpec::ByteBounded { limit_bytes: 1024 },
            ]
        );
        assert_eq!(
            profile.branch_ordering,
            vec![BranchOrdering::ByItemOrdinal, BranchOrdering::ByItemOrdinal]
        );
    }

    /// `with_fixed_limit_b` moves branch B's queue out of the queue budget and
    /// leaves branch A as it is; the default keeps both budgeted. The flag
    /// survives the copy each worker gets.
    #[rstest::rstest]
    #[case::default(
        false,
        vec![QueueSpec::ByteBounded { limit_bytes: 512 }, QueueSpec::ByteBounded { limit_bytes: 1024 }],
    )]
    #[case::fixed_b(
        true,
        vec![
            QueueSpec::ByteBounded { limit_bytes: 512 },
            QueueSpec::FixedByteBounded { limit_bytes: 1024 },
        ],
    )]
    fn process2_with_worker_state_fixed_limit_b(
        #[case] fixed_b: bool,
        #[case] expected: Vec<QueueSpec>,
    ) {
        #[derive(Default)]
        struct WS;
        impl HeapSize for WS {
            fn heap_size(&self) -> usize {
                0
            }
        }

        let step = process2_with_worker_state::<Item, Item, Item, WS, _, _>(
            "fixed-b",
            512,
            1024,
            WS::default,
            |_state, item| Ok(Process2Output::both(item, Item { ord: 0, v: 0 })),
        );
        let step = step.with_fixed_limit_b(fixed_b);
        assert_eq!(step.profile().output_queues, expected);
        assert_eq!(step.new_worker_copy().profile().output_queues, expected);
    }

    #[test]
    fn process3_with_worker_state_clone_resets_state() {
        #[derive(Default)]
        struct WS {
            counter: u32,
        }
        impl HeapSize for WS {
            fn heap_size(&self) -> usize {
                0
            }
        }

        let step = process3_with_worker_state::<Item, Item, Item, Item, WS, _, _>(
            "stateful3",
            1024,
            1024,
            1024,
            WS::default,
            |state, item| {
                state.counter += 1;
                Ok(Process3Output::both3(
                    Item { ord: item.ord, v: state.counter },
                    Item { ord: item.ord, v: state.counter },
                    Item { ord: item.ord, v: state.counter },
                ))
            },
        );
        let cloned = step.clone();
        assert!(step.state.is_none());
        assert!(cloned.state.is_none());
    }

    #[test]
    fn process3_with_worker_state_profile_is_parallel_byitem_three_branches() {
        #[derive(Default)]
        struct WS;
        impl HeapSize for WS {
            fn heap_size(&self) -> usize {
                0
            }
        }

        let step = process3_with_worker_state::<Item, Item, Item, Item, WS, _, _>(
            "stateful3-profile",
            256,
            512,
            1024,
            WS::default,
            |_state, item| {
                Ok(Process3Output::both3(item, Item { ord: 0, v: 0 }, Item { ord: 0, v: 0 }))
            },
        );
        let profile = step.profile();
        assert_eq!(profile.kind, StepKind::Parallel);
        assert_eq!(profile.output_queues.len(), 3);
        assert_eq!(
            profile.output_queues,
            vec![
                QueueSpec::ByteBounded { limit_bytes: 256 },
                QueueSpec::ByteBounded { limit_bytes: 512 },
                QueueSpec::ByteBounded { limit_bytes: 1024 },
            ]
        );
        assert_eq!(
            profile.branch_ordering,
            vec![
                BranchOrdering::ByItemOrdinal,
                BranchOrdering::ByItemOrdinal,
                BranchOrdering::ByItemOrdinal,
            ]
        );
    }

    #[test]
    fn mi_assign_profile_is_serial() {
        let s: MiAssign<Item, Item, _> = mi_assign("mi", 1024, |next_mi, item: Item| {
            let mi = *next_mi;
            *next_mi += 1;
            Ok(Item { ord: item.ord, v: u32::try_from(mi).unwrap_or(0) })
        });
        let p = s.profile();
        assert_eq!(p.kind, StepKind::Serial);
        assert_eq!(p.branch_ordering, vec![BranchOrdering::ByItemOrdinal]);
    }
}

//! Framework-side input/output handles wired to the layered queue stack.
//!
//! Per-branch architecture:
//!
//! ```text
//!     producer step
//!         │ outputs.push(item)
//!         ▼
//!     BranchOutputHandle<T>
//!         │  - allocates ordinal (if BranchOrdering::ByOrdinal)
//!         │  - heap-size accounting happens inside ByteBoundedQueue
//!         │  - forwards to either ReorderStage or transport directly
//!         ▼
//!  ┌────────────────────────────────┐
//!  │  ReorderStage<T> (optional)    │  ← only if BranchOrdering::ByOrdinal
//!  └────────────────────────────────┘
//!         ▼
//!  ┌──────────────────────────────────────┐
//!  │  Arc<dyn ItemQueue<Wrapped>>         │  ← Wrapped = Sequenced<T> if ordered, else T
//!  └──────────────────────────────────────┘
//!         ▼
//!     BranchInputHandle<T>
//!         │ pop() -> Option<T>
//!         ▼
//!     consumer step
//! ```
//!
//! No code in this module surfaces serials or heap sizes to step authors —
//! those are framework-managed. Step authors see `outputs.push(item)` and
//! `input.pop() -> Option<T>`.
//!
//! `QueueSpec::ByteBounded` and `QueueSpec::FixedByteBounded` require
//! `T: HeapSize`. Every build path — `Single<T>`,
//! the tuple fan-outs, and the ordered-bytes shapes — bounds `T: HeapSize` and
//! routes through `build_branch_byte_aware` (or `build_branch_ordered_bytes`), so
//! both byte specs are honored on every branch of every shape. Those byte-aware
//! entry points delegate every non-byte spec straight back to `build_branch`, so
//! count/unbounded branches are unaffected.
//!
//! `build_branch` itself keeps a byte-spec panic as the guard on that
//! delegation: reaching it with a byte spec means a caller bypassed a byte-aware
//! entry point. The other two panics are for an item-carried ordinal without the
//! trait to read it — `ByItemOrdinal` declared without `Ordered`, and
//! `ByteBounded` + `ByItemOrdinal` on a path lacking the `Ordered` bound (which
//! must use `build_branch_ordered_bytes`).

use std::any::Any;
use std::marker::PhantomData;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};

use super::item::{HeapSize, Ordered};
use super::ordered_admission::{EdgeBound, OrderedAdmission};
use super::outputs::Single;
use super::queues::{
    ByteBoundedQueue, CountBoundedQueue, HolderOnlyHandle, ItemQueue, QueueSpec, UnboundedQueue,
};
use super::reorder::{
    BranchOrdering, DEFAULT_REORDER_OVERFLOW_BYTES, ReorderCapHandle, ReorderStage, Sequenced,
};
use super::step::{InputHandle, OutputHandles, OutputsViewAny};

// ─────────────────────────────────────────────────────────────────────────────
// BranchOutputHandle<T> — one per output branch on the producer side.
// ─────────────────────────────────────────────────────────────────────────────

/// Producer-side handle for one output branch. Step authors call `push(item)`.
/// The framework manages ordinal assignment and routes to the right destination
/// (transport or reorder stage).
pub struct BranchOutputHandle<T: Send + HeapSize + 'static> {
    inner: BranchOutputInner<T>,
}

enum BranchOutputInner<T: Send + HeapSize + 'static> {
    /// `BranchOrdering::None`: push directly to transport.
    Direct(Arc<dyn ItemQueue<T>>),
    /// `BranchOrdering::ByOrdinal` or `ByItemOrdinal`: push through
    /// `ReorderStage`. The stage internally wraps in `Sequenced<T>` and
    /// forwards to its transport. `OrdinalSource` decides where the
    /// ordinal comes from on each push.
    Ordered { stage: Arc<ReorderStage<T>>, ordinal_source: OrdinalSource<T> },
}

/// Where each push's ordinal comes from on an `Ordered` branch.
enum OrdinalSource<T: Send + HeapSize + 'static> {
    /// `BranchOrdering::ByOrdinal`: producer allocates a fresh ordinal via
    /// this counter on every push.
    Allocated(Arc<AtomicU64>),
    /// `BranchOrdering::ByItemOrdinal`: items carry their own ordinal. The
    /// function pointer is `|item: &T| item.ordinal()`, monomorphized at
    /// branch construction time (requires `T: Ordered`).
    ItemSerial(fn(&T) -> u64),
}

impl<T: Send + HeapSize + 'static> OrdinalSource<T> {
    #[inline]
    fn next(&self, item: &T) -> u64 {
        match self {
            Self::Allocated(c) => c.fetch_add(1, AtomicOrdering::AcqRel),
            Self::ItemSerial(f) => f(item),
        }
    }
}

/// An item the underlying queue rejected due to backpressure.
///
/// `Unpushed<T>` carries the rejected item back to the producer for retry,
/// **plus an opaque token** that — for ordered (`ByOrdinal`) branches —
/// preserves the ordinal allocated on the original push. Retrying via
/// [`BranchOutputHandle::retry`] reuses that ordinal so the consumer's
/// `ReorderStage` doesn't stall waiting for a sequence number that was
/// burned on a rejected attempt.
///
/// Step authors store `HeldSlot<Unpushed<T>>` (not `HeldSlot<T>`) when their
/// step pushes to an ordered branch. Direct branches don't carry an ordinal,
/// so `Unpushed<T>` is just a typed wrapper around the item there.
pub struct Unpushed<T: Send + HeapSize + 'static> {
    item: T,
    /// Pre-allocated ordinal from a rejected `Ordered` push. `None` for
    /// `Direct` (FIFO) branches.
    ordinal: Option<u64>,
}

/// Outcome of [`OutputHandles::retry_held`] — a step's drain-time held-slot
/// retry. Lets the caller distinguish "nothing was held" from "flushed
/// successfully" (the two differ for a single-final-batch flusher: the former
/// must still build its batch, the latter is done).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HeldRetry {
    /// The held slot was empty — nothing to retry.
    WasEmpty,
    /// A held item was retried and accepted; the slot is now empty. The
    /// dispatch is marked flushed (see [`BranchOutputHandle::retry`]), so in a
    /// chain with a `Detached` step the push's forward wake runs whatever the
    /// step then reports.
    Flushed,
    /// A held item was retried, still rejected by backpressure, and put back
    /// in the slot. The caller must yield (return `NoProgress`/`Contention`
    /// and retry on the next dispatch).
    StillHeld,
}

impl<T: Send + HeapSize + 'static> std::fmt::Debug for Unpushed<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Unpushed").field("ordinal", &self.ordinal).field("item", &"<...>").finish()
    }
}

impl<T: Send + HeapSize + 'static> Unpushed<T> {
    /// Borrow the rejected item (read-only).
    pub fn item(&self) -> &T {
        &self.item
    }

    /// Borrow the rejected item mutably, to change it in place before
    /// [`BranchOutputHandle::retry`] (e.g. compress it). The pre-allocated
    /// ordinal is kept, so the item keeps its place in an ordered branch;
    /// the queue charges the item's size at the retry.
    pub fn item_mut(&mut self) -> &mut T {
        &mut self.item
    }

    /// Discard the framework token and recover the item, abandoning the
    /// pre-allocated ordinal (if any). After calling this, **do not** push
    /// the item back into an ordered branch — the missing ordinal will
    /// stall the consumer's `ReorderStage`. Use only when abandoning the
    /// item entirely (e.g., during cancellation). Re-pushing the item with
    /// `push` is not a flush (only [`BranchOutputHandle::retry`] marks the
    /// dispatch flushed); a step that does so must report `Progress` for it.
    pub fn into_item(self) -> T {
        self.item
    }
}

impl<T: Send + HeapSize + 'static> BranchOutputHandle<T> {
    /// Try to push a fresh item.
    ///
    /// # Errors
    ///
    /// Returns `Err(Unpushed<T>)` when the underlying queue (or reorder
    /// stage, for `ByOrdinal` branches) applied backpressure. The producer
    /// must hand the `Unpushed<T>` to a subsequent [`Self::retry`] call —
    /// **not** call `push` with the recovered item — so any pre-allocated
    /// ordinal is preserved.
    pub fn push(&self, item: T) -> Result<(), Unpushed<T>> {
        match &self.inner {
            BranchOutputInner::Direct(q) => {
                q.try_push(item).map_err(|item| Unpushed { item, ordinal: None })
            }
            BranchOutputInner::Ordered { stage, ordinal_source } => {
                let ord = ordinal_source.next(&item);
                stage
                    .try_push(ord, item)
                    .map_err(|(ord, item)| Unpushed { item, ordinal: Some(ord) })
            }
        }
    }

    /// Retry a previously-rejected push. Reuses the original ordinal for
    /// ordered branches so the consumer's `ReorderStage` sees a contiguous
    /// sequence.
    ///
    /// A successful retry marks the current dispatch as flushed: a held item
    /// left this producer, so its consumer must be woken even if the step goes
    /// on to report `NoProgress`, `Contention` or `Capped` (the flush-first
    /// preamble finding an empty input). The dispatcher delivers that wake.
    /// Every output shape and
    /// arity retries through here, so this is the one place the mark is set. A
    /// fresh `push` does not set it: it is covered by the `Progress` contract.
    ///
    /// # Errors
    ///
    /// Returns `Err(Unpushed<T>)` if the queue still applied backpressure;
    /// the caller should re-hold and retry on the next worker iteration.
    ///
    /// # Panics
    ///
    /// Panics if the `Unpushed<T>` came from a different branch kind than this
    /// handle (a framework invariant violation). The `Ordered` + `ordinal =
    /// None` case panics in **every** build: there is no recovery that
    /// preserves the sequence (see the arm's comment). The `Direct` +
    /// `ordinal = Some` case is recoverable — a `Direct` branch has no reorder
    /// stage to desynchronize — so it panics only in debug builds and drops
    /// the stray ordinal in release.
    pub fn retry(&self, unpushed: Unpushed<T>) -> Result<(), Unpushed<T>> {
        let r = self.retry_inner(unpushed);
        if r.is_ok() {
            // A held item left this producer: its consumer must be woken even if
            // the dispatch goes on to report no progress.
            crate::runtime::wake_slot::note_flushed();
        }
        r
    }

    /// The re-push behind [`Self::retry`], without the flushed mark.
    #[inline]
    fn retry_inner(&self, unpushed: Unpushed<T>) -> Result<(), Unpushed<T>> {
        let Unpushed { item, ordinal } = unpushed;
        match (&self.inner, ordinal) {
            (BranchOutputInner::Direct(q), None) => {
                q.try_push(item).map_err(|item| Unpushed { item, ordinal: None })
            }
            (BranchOutputInner::Ordered { stage, .. }, Some(ord)) => stage
                .try_push(ord, item)
                .map_err(|(ord, item)| Unpushed { item, ordinal: Some(ord) }),
            (BranchOutputInner::Direct(q), Some(_)) => {
                debug_assert!(false, "Unpushed::ordinal=Some on a Direct branch");
                q.try_push(item).map_err(|item| Unpushed { item, ordinal: None })
            }
            (BranchOutputInner::Ordered { .. }, None) => {
                // Unrecoverable, so fail loudly in every build. `self.push`
                // would allocate a FRESH ordinal and abandon the one this
                // `Unpushed` was created with, leaving a permanent hole in the
                // sequence — the consumer's `ReorderStage` then waits on the
                // missing ordinal forever and only the deadlock monitor notices.
                // A panic here names the framework bug instead. This is the
                // hazard `Unpushed::into_item` documents.
                panic!(
                    "Unpushed::ordinal=None on an Ordered branch — re-pushing would \
                     abandon the allocated ordinal and stall the consumer's reorder stage"
                );
            }
        }
    }

    /// Mark this branch drained (producer-side). Idempotent.
    pub fn mark_drained(&self) {
        match &self.inner {
            BranchOutputInner::Direct(q) => q.mark_drained(),
            BranchOutputInner::Ordered { stage, .. } => stage.mark_drained(),
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// BranchInputHandle<T> — implements InputHandle<T>.
// ─────────────────────────────────────────────────────────────────────────────

/// Consumer-side input handle for one branch. Implements `InputHandle<T>`.
pub struct BranchInputHandle<T: Send + HeapSize + 'static> {
    inner: BranchInputInner<T>,
    /// `Some` only on an instrumented edge. The **consumer-pop** side of the
    /// edge's `EdgeMetrics` is recorded here (not at the transport queue),
    /// because an ordered edge pops through a `ReorderStage` that drains the
    /// transport in bulk — `pop` here is the real consumer pop. Shares the same
    /// `Arc<EdgeMetrics>` as the producer transport (push side).
    metrics: Option<Arc<crate::runtime::metrics::EdgeMetrics>>,
    /// Whether to report each popped item's `heap_size()` to `record_pop`.
    ///
    /// True only on a byte-bounded edge, mirroring the push side: a
    /// `CountBoundedQueue` / `UnboundedQueue` records `record_push(0)` because it
    /// keeps no byte accounting, and `ordered_branch` gates its push-side byte
    /// reporting on the same signal (`transport_handle.is_some()`). Recording
    /// real bytes on the pop side of such an edge made `popped_bytes` nonzero
    /// while `pushed_bytes` stayed 0, so `compute_edge_stats` reported a
    /// `mibytes_per_s` throughput for an edge that measures no bytes at all.
    record_item_bytes: bool,
    /// The admission gates of the step that owns this handle (its ordered
    /// outputs), consulted before every pop. Empty for a step with no ordered
    /// output; unset until the chain build fills it (`contexts.rs` Pass 1.5).
    gates: Arc<ConsumerGates>,
}

/// The admission gates of a consumer step's ordered outputs, filled once at
/// chain build and shared by every input handle of that step.
pub(crate) type ConsumerGates = std::sync::OnceLock<Box<[Arc<OrderedAdmission>]>>;

enum BranchInputInner<T: Send + HeapSize + 'static> {
    Direct(Arc<dyn ItemQueue<T>>),
    Ordered(Arc<ReorderStage<T>>),
    /// A permanently-empty, permanently-drained handle that owns no transport.
    /// Used for source steps' dummy input (their input is implicitly drained
    /// from t=0; the worker loop never pops from it), avoiding a per-source
    /// `SegQueue` allocation just to report `is_drained() == true`.
    AlwaysDrained(PhantomData<fn() -> T>),
}

impl<T: Send + HeapSize + 'static> BranchInputHandle<T> {
    /// An uninstrumented input handle reading `queue` directly (no reorder
    /// stage). Used by [`crate::testing::StepProbe`] to feed one step by hand.
    #[cfg(any(test, loom, feature = "test-utils"))]
    pub(crate) fn direct(queue: Arc<dyn ItemQueue<T>>) -> Self {
        Self {
            inner: BranchInputInner::Direct(queue),
            metrics: None,
            record_item_bytes: false,
            gates: Arc::default(),
        }
    }

    /// Construct a zero-state input handle that is always empty and always
    /// drained, owning no backing queue. Used for source steps, whose input is
    /// implicitly drained from the start and never popped.
    #[must_use]
    pub fn always_drained() -> Self {
        Self {
            inner: BranchInputInner::AlwaysDrained(PhantomData),
            metrics: None,
            record_item_bytes: false,
            gates: Arc::default(),
        }
    }

    /// Whether an admission gate of the owning step turns this pop away: one
    /// of its ordered outputs is over its bound. A refusal records the calling
    /// thread for the wake of the consumer's in-order pop (see
    /// [`crate::ordered_admission`]).
    #[inline]
    fn gated(&self) -> bool {
        self.gates.get().is_some_and(|gates| gates.iter().any(|g| !g.admits()))
    }
}

impl<T: Send + HeapSize + 'static> InputHandle<T> for BranchInputHandle<T> {
    fn pop(&self) -> Option<T> {
        // Admission: while one of this step's ordered outputs is over its bound
        // the step takes no new work. Checked before the pop, so an admitted pop
        // that finds nothing costs one gate check, and a gated one is not an
        // empty poll.
        if self.gated() {
            return None;
        }
        // A `None` from an `Ordered` edge is *reorder-blocked* (not starved) while
        // the reorder stage still holds out-of-order items waiting for an earlier
        // ordinal — counting that as an empty pop inflates `pop_empties` and can
        // misclassify a backlogged edge as starved. The `reorder_blocked` flag is
        // reported by the SAME locked pop, so shared (`Parallel`) consumers can't
        // observe a torn `(item, blocked)` pair. Direct / always-drained branches
        // have no reorder buffer, so a `None` there is always a true empty pop.
        let (item, reorder_blocked) = match &self.inner {
            BranchInputInner::Direct(q) => (q.try_pop(), false),
            BranchInputInner::Ordered(stage) => stage.try_pop_in_order_reporting_blocked(),
            BranchInputInner::AlwaysDrained(_) => (None, false),
        };
        if item.is_some() {
            crate::runtime::wake_slot::note_popped();
        }
        if let Some(m) = &self.metrics {
            if let Some(it) = &item {
                // Bytes only on a byte-bounded edge — see `record_item_bytes`.
                // usize→u64 is lossless on every target we build for.
                #[allow(clippy::cast_possible_truncation)]
                let bytes = if self.record_item_bytes { it.heap_size() as u64 } else { 0 };
                m.record_pop(bytes);
            } else if !reorder_blocked {
                m.record_empty();
            }
        }
        item
    }

    fn is_drained(&self) -> bool {
        match &self.inner {
            BranchInputInner::Direct(q) => q.is_drained() && q.is_empty(),
            BranchInputInner::Ordered(stage) => stage.is_drained(),
            BranchInputInner::AlwaysDrained(_) => true,
        }
    }
    fn is_empty(&self) -> bool {
        let empty = match &self.inner {
            BranchInputInner::Direct(q) => q.is_empty(),
            BranchInputInner::Ordered(stage) => stage.is_empty(),
            BranchInputInner::AlwaysDrained(_) => true,
        };
        // Gated input reads as empty, so a step that checks before it pops (and
        // `admit_input`, before it takes a permit) idles instead.
        empty || self.gated()
    }

    fn note_empty_poll(&self) {
        // Free on an uninstrumented edge. On an instrumented ordered edge the
        // reorder check below takes the stage's state lock once per idle
        // capped poll — the same lock `pop`'s own empty path already takes, and
        // only while `--pipeline-trace` metrics are on.
        let Some(m) = &self.metrics else { return };
        // Same exclusion as `pop`: an ordered edge whose next ordinal is
        // missing while later ones are buffered is backlog, not starvation.
        let reorder_blocked = match &self.inner {
            BranchInputInner::Ordered(stage) => stage.has_buffered_items(),
            BranchInputInner::Direct(_) | BranchInputInner::AlwaysDrained(_) => false,
        };
        if !reorder_blocked {
            m.record_empty();
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Branch construction (one branch at a time, dispatching on QueueSpec + Ordering).
// ─────────────────────────────────────────────────────────────────────────────

/// The budget-resize handles for one byte-bounded branch: the transport
/// queue's limit setter, plus (for an ordered branch) the reorder stage's
/// overflow-cap setter. The framework's budget pass
/// (`apply_initial_queue_budget`) sets both — the transport limit and the
/// reorder cap — from the same per-edge budget, so they stay in lockstep
/// (single source of truth for `per_queue`).
pub(crate) struct BranchBudgetHandles {
    pub(crate) transport: Arc<dyn crate::queues::BoundedQueueHandle>,
    /// `Some` for an ordered (`ByOrdinal` / `ByItemOrdinal`) byte-bounded
    /// branch — its reorder overflow stash is sized from the same budget.
    /// `None` for a direct (unordered) byte-bounded branch (no reorder stage).
    pub(crate) reorder_cap: Option<Arc<dyn ReorderCapHandle>>,
}

/// One end-to-end branch: an output handle and an input handle wired
/// to the same underlying transport (and optional reorder stage).
///
/// `bounded_queue_handle` is `Some` iff the branch's transport is a
/// `ByteBoundedQueue`; it bundles the transport-limit and reorder-cap
/// setters (see [`BranchBudgetHandles`]). The pipeline-builder collects
/// these (across every branch in the chain) into a registry that the
/// budget pass + optional queue-memory rebalancer use to set/redistribute
/// budget. `None` for `CountBounded` / `Unbounded` branches.
///
/// `holder_only_handle` is `Some` iff the branch can refuse a push but has no
/// byte budget: a direct `CountBoundedQueue`. Its only consumer is wake
/// tracking. The two handles are never both `Some`; a direct `Unbounded`
/// branch has neither, since nothing can refuse it. Ordered branches instead
/// track input-admission or compatibility-publication holders through
/// [`OrderedAdmission`], not through a holder-only transport handle.
pub(crate) struct Branch<T: Send + HeapSize + 'static> {
    pub(crate) output: BranchOutputHandle<T>,
    pub(crate) input: BranchInputHandle<T>,
    pub(crate) bounded_queue_handle: Option<BranchBudgetHandles>,
    pub(crate) holder_only_handle: Option<Arc<dyn crate::queues::HolderOnlyHandle>>,
    /// `Some` on an instrumented edge — the shared `EdgeMetrics` (also held by
    /// the transport queue for push counts and the input handle for pop counts).
    /// Collected into the edge registry by `contexts.rs` Pass 1.5.
    pub(crate) metrics: Option<Arc<crate::runtime::metrics::EdgeMetrics>>,
    /// `Some` for an ordered branch: its reorder stage's admission gate, which
    /// the branch's *producer* step consults on its own input pops.
    pub(crate) admission: Option<Arc<OrderedAdmission>>,
}

/// Mint a per-edge [`crate::runtime::metrics::EdgeMetrics`] when instrumentation is on, else `None`.
/// Called once per branch in the `build_branch*` constructors; the same handle
/// is shared by the transport (push counts) and the input handle (pop counts).
fn edge_metrics(
    level: crate::builder::InstrumentationLevel,
) -> Option<Arc<crate::runtime::metrics::EdgeMetrics>> {
    level.is_on().then(crate::runtime::metrics::EdgeMetrics::new)
}

/// Build one branch from a queue spec + ordering directive, where `T` does
/// not need to impl `HeapSize` or `Ordered`.
///
/// # Panics
///
/// Panics on `QueueSpec::ByteBounded` or `QueueSpec::FixedByteBounded`
/// (both require `T: HeapSize`; use the byte-aware build path) or on
/// `BranchOrdering::ByItemOrdinal` (requires `T: Ordered`; use
/// `build_branch_ordered`).
pub(crate) fn build_branch<T: Send + HeapSize + 'static>(
    spec: QueueSpec,
    ordering: BranchOrdering,
    level: crate::builder::InstrumentationLevel,
) -> Branch<T> {
    match (spec, ordering) {
        (QueueSpec::CountBounded { capacity }, BranchOrdering::None) => {
            let m = edge_metrics(level);
            let q = Arc::new(CountBoundedQueue::<T>::maybe_instrumented(capacity, m.clone()));
            let holder_only: Arc<dyn HolderOnlyHandle> = Arc::clone(&q) as _;
            let q: Arc<dyn ItemQueue<T>> = q;
            direct_branch(q, None, Some(holder_only), m)
        }
        (QueueSpec::CountBounded { capacity }, BranchOrdering::ByOrdinal) => {
            let m = edge_metrics(level);
            let transport = Arc::new(CountBoundedQueue::<Sequenced<T>>::maybe_instrumented(
                // Ordered transport is NOT instrumented: push/reject are recorded
                // at the ReorderStage boundary (a stash turns a full-transport
                // `Err` into an accepted `Ok`). Pop side is on the input handle.
                capacity, None,
            ));
            ordered_branch(
                transport,
                OrdinalSource::Allocated(Arc::new(AtomicU64::new(0))),
                EdgeBound::Count(capacity as u64),
                None,
                m,
            )
        }
        (QueueSpec::Unbounded, BranchOrdering::None) => {
            let m = edge_metrics(level);
            let q: Arc<dyn ItemQueue<T>> =
                Arc::new(UnboundedQueue::<T>::maybe_instrumented(m.clone()));
            // Nothing can refuse a direct unbounded push: no holder-only handle.
            direct_branch(q, None, None, m)
        }
        (QueueSpec::Unbounded, BranchOrdering::ByOrdinal) => {
            let m = edge_metrics(level);
            // Ordered transport is NOT instrumented — push/reject recorded at
            // the ReorderStage boundary (see the count-bounded note above).
            let transport = Arc::new(UnboundedQueue::<Sequenced<T>>::maybe_instrumented(None));

            ordered_branch(
                transport,
                OrdinalSource::Allocated(Arc::new(AtomicU64::new(0))),
                EdgeBound::Unbounded,
                None,
                m,
            )
        }
        (_, BranchOrdering::ByItemOrdinal) => {
            panic!(
                "BranchOrdering::ByItemOrdinal requires `T: Ordered` — \
                 use `build_branch_ordered::<T: Ordered>` instead. The plain \
                 `build_branch::<T>` path doesn't have the trait bound to \
                 read `item.ordinal()` at push time."
            );
        }
        (QueueSpec::ByteBounded { .. } | QueueSpec::FixedByteBounded { .. }, _) => {
            panic!(
                "QueueSpec::ByteBounded requires `T: HeapSize`, as does \
                 QueueSpec::FixedByteBounded (got {spec:?}) — use the byte-aware \
                 build path (`build_branch_byte_aware` or `build_branch_ordered_bytes`)."
            );
        }
    }
}

/// Build one branch where `T: Ordered` (no `HeapSize` requirement).
/// Supports `BranchOrdering::ByItemOrdinal` (uses `item.ordinal()` for the
/// reorder stage's serial). Falls through to `build_branch::<T>` for non-
/// `ByItemOrdinal` orderings.
///
/// # Panics
///
/// Panics on `QueueSpec::ByteBounded` or `QueueSpec::FixedByteBounded`
/// (both require `T: HeapSize`; use the `_ordered_bytes` build path).
pub(crate) fn build_branch_ordered<T: Send + HeapSize + Ordered + 'static>(
    spec: QueueSpec,
    ordering: BranchOrdering,
    level: crate::builder::InstrumentationLevel,
) -> Branch<T> {
    match (spec, ordering) {
        (QueueSpec::CountBounded { capacity }, BranchOrdering::ByItemOrdinal) => {
            let m = edge_metrics(level);
            let transport = Arc::new(CountBoundedQueue::<Sequenced<T>>::maybe_instrumented(
                // Ordered transport is NOT instrumented: push/reject are recorded
                // at the ReorderStage boundary (a stash turns a full-transport
                // `Err` into an accepted `Ok`). Pop side is on the input handle.
                capacity, None,
            ));
            ordered_branch(
                transport,
                OrdinalSource::ItemSerial(|item: &T| item.ordinal()),
                EdgeBound::Count(capacity as u64),
                None,
                m,
            )
        }
        (QueueSpec::Unbounded, BranchOrdering::ByItemOrdinal) => {
            let m = edge_metrics(level);
            // Ordered transport is NOT instrumented — push/reject recorded at
            // the ReorderStage boundary (see the count-bounded note above).
            let transport = Arc::new(UnboundedQueue::<Sequenced<T>>::maybe_instrumented(None));

            ordered_branch(
                transport,
                OrdinalSource::ItemSerial(|item: &T| item.ordinal()),
                EdgeBound::Unbounded,
                None,
                m,
            )
        }
        (QueueSpec::ByteBounded { .. } | QueueSpec::FixedByteBounded { .. }, _) => {
            panic!(
                "QueueSpec::ByteBounded requires `T: HeapSize`, as does \
                 QueueSpec::FixedByteBounded (got {spec:?}) — `build_branch_ordered` \
                 only bounds `T: Ordered`. Use \
                 `build_branch_ordered_bytes::<T: HeapSize + Ordered>` for the \
                 combined case."
            );
        }
        (other, ord) => build_branch::<T>(other, ord, level),
    }
}

/// Build one branch where `T: HeapSize + Ordered` (the canonical BAM step
/// case). Supports all `QueueSpec` × `BranchOrdering` combinations.
pub(crate) fn build_branch_ordered_bytes<T: Send + HeapSize + Ordered + 'static>(
    spec: QueueSpec,
    ordering: BranchOrdering,
    level: crate::builder::InstrumentationLevel,
) -> Branch<T> {
    use crate::queues::BoundedQueueHandle;

    // A fixed byte bound builds the same queue; only the budget treats it apart.
    let spec = spec.transport();
    match (spec, ordering) {
        (QueueSpec::ByteBounded { limit_bytes }, BranchOrdering::None) => {
            let m = edge_metrics(level);
            let q = Arc::new(ByteBoundedQueue::<T>::maybe_instrumented(limit_bytes, m.clone()));
            let handle: Arc<dyn BoundedQueueHandle> = Arc::clone(&q) as Arc<dyn BoundedQueueHandle>;
            let q_dyn: Arc<dyn ItemQueue<T>> = q;
            direct_branch(q_dyn, Some(handle), None, m)
        }
        (QueueSpec::ByteBounded { limit_bytes }, BranchOrdering::ByOrdinal) => {
            let m = edge_metrics(level);
            let transport_concrete = Arc::new(
                // Ordered transport is NOT instrumented — see the note on the
                // count-bounded ordered transport above; push/reject are recorded
                // at the ReorderStage boundary. The byte `handle` (occupancy /
                // budget resize) is derived from this same queue and is unaffected.
                ByteBoundedQueue::<Sequenced<T>>::maybe_instrumented(limit_bytes, None),
            );
            let handle: Arc<dyn BoundedQueueHandle> =
                Arc::clone(&transport_concrete) as Arc<dyn BoundedQueueHandle>;
            let transport: Arc<dyn ItemQueue<Sequenced<T>>> = transport_concrete;
            // The gate reads this transport's occupancy and limit. Its byte
            // ceiling starts at `DEFAULT_REORDER_OVERFLOW_BYTES` (the no-budget
            // fallback); with a queue budget (`queue_memory_total`, production
            // chains) `apply_initial_queue_budget` sets it to min(share, 256 MiB)
            // for a budgeted edge, or the declared limit for a fixed-limit edge,
            // through the registered `ReorderCapHandle`.
            ordered_branch(
                transport,
                OrdinalSource::Allocated(Arc::new(AtomicU64::new(0))),
                EdgeBound::Bytes(Arc::clone(&handle)),
                Some(handle),
                m,
            )
        }
        (QueueSpec::ByteBounded { limit_bytes }, BranchOrdering::ByItemOrdinal) => {
            let m = edge_metrics(level);
            let transport_concrete = Arc::new(
                // Ordered transport is NOT instrumented — see the note on the
                // count-bounded ordered transport above; push/reject are recorded
                // at the ReorderStage boundary. The byte `handle` (occupancy /
                // budget resize) is derived from this same queue and is unaffected.
                ByteBoundedQueue::<Sequenced<T>>::maybe_instrumented(limit_bytes, None),
            );
            let handle: Arc<dyn BoundedQueueHandle> =
                Arc::clone(&transport_concrete) as Arc<dyn BoundedQueueHandle>;
            let transport: Arc<dyn ItemQueue<Sequenced<T>>> = transport_concrete;
            ordered_branch(
                transport,
                OrdinalSource::ItemSerial(|item: &T| item.ordinal()),
                EdgeBound::Bytes(Arc::clone(&handle)),
                Some(handle),
                m,
            )
        }
        (other, ord) => build_branch_ordered::<T>(other, ord, level),
    }
}

/// Build one branch where `T: HeapSize`. Supports all three queue specs
/// for non-`ByItemOrdinal` orderings. `ByItemOrdinal` requires `T: Ordered`
/// — use `build_branch_ordered_bytes` for the combined case.
///
/// The build path `build_single_queues` uses for every `Single<T>` output
/// (`T: HeapSize`, no `Ordered` bound): it honors `ByteBounded` for
/// `BranchOrdering::None` and `ByOrdinal`, and delegates every other spec
/// straight back to `build_branch::<T>`. Steps needing both `HeapSize` and
/// `Ordered` go through `build_branch_ordered_bytes` instead.
///
/// # Panics
///
/// Panics on `ByteBounded` + `ByItemOrdinal`: reading an item-carried serial
/// needs `T: Ordered`, which this signature does not bound — so the ordinal is
/// unreachable here even when the item type happens to implement `Ordered`. A
/// step needing both declares `OrderedBytesSingle<T>`, which routes to
/// `build_branch_ordered_bytes`; reaching this arm means a step asked for
/// `ByItemOrdinal` through `Single<T>`, whose build path cannot read one. The
/// panic is that guard rather than a supported configuration.
pub(crate) fn build_branch_byte_aware<T: Send + HeapSize + 'static>(
    spec: QueueSpec,
    ordering: BranchOrdering,
    level: crate::builder::InstrumentationLevel,
) -> Branch<T> {
    use crate::queues::BoundedQueueHandle;

    // A fixed byte bound builds the same queue; only the budget treats it apart.
    let spec = spec.transport();
    match (spec, ordering) {
        (QueueSpec::ByteBounded { limit_bytes }, BranchOrdering::None) => {
            let m = edge_metrics(level);
            let q = Arc::new(ByteBoundedQueue::<T>::maybe_instrumented(limit_bytes, m.clone()));
            let handle: Arc<dyn BoundedQueueHandle> = Arc::clone(&q) as Arc<dyn BoundedQueueHandle>;
            let q_dyn: Arc<dyn ItemQueue<T>> = q;
            direct_branch(q_dyn, Some(handle), None, m)
        }
        (QueueSpec::ByteBounded { limit_bytes }, BranchOrdering::ByOrdinal) => {
            let m = edge_metrics(level);
            let transport_concrete = Arc::new(
                // Ordered transport is NOT instrumented — see the note on the
                // count-bounded ordered transport above; push/reject are recorded
                // at the ReorderStage boundary. The byte `handle` (occupancy /
                // budget resize) is derived from this same queue and is unaffected.
                ByteBoundedQueue::<Sequenced<T>>::maybe_instrumented(limit_bytes, None),
            );
            let handle: Arc<dyn BoundedQueueHandle> =
                Arc::clone(&transport_concrete) as Arc<dyn BoundedQueueHandle>;
            let transport: Arc<dyn ItemQueue<Sequenced<T>>> = transport_concrete;
            ordered_branch(
                transport,
                OrdinalSource::Allocated(Arc::new(AtomicU64::new(0))),
                EdgeBound::Bytes(Arc::clone(&handle)),
                Some(handle),
                m,
            )
        }
        (QueueSpec::ByteBounded { .. }, BranchOrdering::ByItemOrdinal) => {
            panic!(
                "ByteBounded + ByItemOrdinal requires `T: HeapSize + Ordered` — \
                 use `build_branch_ordered_bytes` instead."
            );
        }
        (other, ord) => build_branch::<T>(other, ord, level),
    }
}

fn direct_branch<T: Send + HeapSize + 'static>(
    q: Arc<dyn ItemQueue<T>>,
    transport_handle: Option<Arc<dyn crate::queues::BoundedQueueHandle>>,
    holder_only_handle: Option<Arc<dyn HolderOnlyHandle>>,
    metrics: Option<Arc<crate::runtime::metrics::EdgeMetrics>>,
) -> Branch<T> {
    // A byte-bounded direct edge carries a `transport_handle`; count/unbounded
    // ones don't. Same signal `ordered_branch` uses to gate its push-side byte
    // reporting — the pop side must agree, or the edge reports popped bytes it
    // never counted as pushed.
    let record_item_bytes = transport_handle.is_some();
    // A direct (unordered) branch has no reorder stage, so no reorder cap.
    let bounded_queue_handle =
        transport_handle.map(|transport| BranchBudgetHandles { transport, reorder_cap: None });
    Branch {
        output: BranchOutputHandle { inner: BranchOutputInner::Direct(Arc::clone(&q)) },
        input: BranchInputHandle {
            inner: BranchInputInner::Direct(q),
            metrics: metrics.clone(),
            record_item_bytes,
            gates: Arc::default(),
        },
        bounded_queue_handle,
        holder_only_handle,
        metrics,
        admission: None,
    }
}

/// Build one ordered branch: a `ReorderStage` over `transport`, plus the input /
/// output handles that share it.
///
/// `bound` is the edge's admission bound (the transport's kind; a byte-bounded
/// transport is read through its handle, so the budget pass and the rebalancer
/// move it). The gate's byte ceiling starts at
/// `DEFAULT_REORDER_OVERFLOW_BYTES`. For a byte-bounded edge the budget pass
/// sets it to min(share, 256 MiB) if budgeted, or its declared limit if fixed.
/// Input-gated branches never refuse completion. Compatibility branches can
/// refuse publication; their holders live in `OrderedAdmission`, so neither
/// mode needs a holder-only transport handle.
fn ordered_branch<T: Send + HeapSize + 'static>(
    transport: Arc<dyn ItemQueue<Sequenced<T>>>,
    ordinal_source: OrdinalSource<T>,
    bound: EdgeBound,
    transport_handle: Option<Arc<dyn crate::queues::BoundedQueueHandle>>,
    metrics: Option<Arc<crate::runtime::metrics::EdgeMetrics>>,
) -> Branch<T> {
    // A byte-bounded ordered edge carries a `transport_handle`; count/unbounded
    // ones don't. Record the push side's byte size only on the byte-bounded ones
    // (matching the queue's own byte accounting). Pushes are recorded at the
    // ReorderStage boundary — NOT on the transport — because a push the
    // transport refuses lands in the stash, still accepted (see `push_metrics`).
    let record_item_bytes = transport_handle.is_some();
    let stage = Arc::new(
        ReorderStage::<T>::with_admission(transport, bound, DEFAULT_REORDER_OVERFLOW_BYTES)
            .with_push_metrics(metrics.clone(), record_item_bytes),
    );
    let admission = Arc::clone(stage.admission());
    // Pair the transport-limit setter with this stage's admission setters so
    // the budget pass sizes both from one per-edge budget. Cloned (and coerced
    // to the trait object) before the stage is moved into the input handle.
    let reorder_cap: Arc<dyn ReorderCapHandle> = stage.clone();
    let bounded_queue_handle = transport_handle
        .map(|transport| BranchBudgetHandles { transport, reorder_cap: Some(reorder_cap) });
    Branch {
        output: BranchOutputHandle {
            inner: BranchOutputInner::Ordered { stage: Arc::clone(&stage), ordinal_source },
        },
        input: BranchInputHandle {
            inner: BranchInputInner::Ordered(stage),
            metrics: metrics.clone(),
            record_item_bytes,
            gates: Arc::default(),
        },
        bounded_queue_handle,
        holder_only_handle: None,
        metrics,
        admission: Some(admission),
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// OutputQueueSet — per-step collection of typed input handles
// ─────────────────────────────────────────────────────────────────────────────

/// Type-erased per-branch input handles, owned by the producer step's chain
/// entry until the consumer claims them. The framework moves one entry from
/// here into each consumer's `TypedStep<S>` at chain-build time via
/// `take_typed_input`.
pub struct OutputQueueSet {
    pub(crate) branches: Vec<BranchEntry>,
}

pub(crate) struct BranchEntry {
    /// The gates the branch's *consumer* step consults on its pops (its own
    /// ordered outputs' admission gates), shared with the input handle inside
    /// `input_handle`. Filled once by `contexts.rs` Pass 1.5.
    pub(crate) consumer_gates: Arc<ConsumerGates>,
    /// `Some` for an ordered branch: its admission gate, collected by
    /// `contexts.rs` into its producer step's gate list.
    pub(crate) admission: Option<Arc<OrderedAdmission>>,
    /// `Box<dyn Any>` carrying a `BranchInputHandle<T>` for the branch's `T`.
    /// Set to `Box::new(())` after `take_typed_input`.
    pub(crate) input_handle: Box<dyn Any + Send + Sync>,
    /// `Some` iff this branch's transport is a `ByteBoundedQueue`; bundles
    /// the transport-limit setter and (for an ordered branch) the reorder
    /// overflow-cap setter (see [`BranchBudgetHandles`]). The pipeline
    /// builder collects these into a registry so the budget pass +
    /// optional queue-memory rebalancer can set/reallocate budget.
    pub(crate) bounded_queue_handle: Option<BranchBudgetHandles>,
    /// `Some` iff this branch can refuse a push but has no byte budget (see
    /// [`Branch`]); collected into `ChainContexts::holder_only_queues` by
    /// `contexts.rs` Pass 1.5 for wake tracking. Every builder must forward it:
    /// a dropped handle leaves the edge out of the wake plan with no runtime
    /// signal, and its holder waits on its timer. Cleared (`None`) by
    /// `take_typed_input`'s placeholder.
    pub(crate) holder_only_handle: Option<Arc<dyn HolderOnlyHandle>>,
    /// `Some` iff this edge is instrumented (`--pipeline-trace`); the shared
    /// `EdgeMetrics` (also held by the transport for push counts and the input
    /// handle for pop counts). Collected into the edge registry by `contexts.rs`
    /// Pass 1.5. Cleared (`None`) by `take_typed_input`'s placeholder.
    pub(crate) metrics: Option<Arc<crate::runtime::metrics::EdgeMetrics>>,
}

impl OutputQueueSet {
    pub(crate) fn new(branches: Vec<BranchEntry>) -> Self {
        Self { branches }
    }

    #[must_use]
    pub fn n_branches(&self) -> usize {
        self.branches.len()
    }

    /// Take ownership of branch `i`'s typed input handle. Called by the
    /// consumer step's chain-build code once.
    ///
    /// # Panics
    ///
    /// Panics if `branch_idx >= n_branches()`, if the branch was already
    /// taken, or if the requested type `T` doesn't match the producer's
    /// declared branch type (build-time invariant enforced by `Chain::chain`).
    pub fn take_typed_input<T: Send + HeapSize + 'static>(
        &mut self,
        branch_idx: usize,
    ) -> BranchInputHandle<T> {
        let entry = std::mem::replace(
            &mut self.branches[branch_idx],
            BranchEntry {
                consumer_gates: Arc::default(),
                input_handle: Box::new(()),
                bounded_queue_handle: None,
                holder_only_handle: None,
                metrics: None,
                admission: None,
            },
        );
        let handle: Box<BranchInputHandle<T>> =
            entry.input_handle.downcast::<BranchInputHandle<T>>().unwrap_or_else(|_| {
                panic!("OutputQueueSet branch type mismatch at index {branch_idx}")
            });
        *handle
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Two-input handle wrapper — held inside ChainContexts.inputs[step_idx] for
// every `Step2` consumer. The `TypedStep2<S>` adapter downcasts the
// type-erased box back to `&TwoInputHandles<S::InputA, S::InputB>` per
// dispatch and exposes the per-branch refs as `ctx.a` / `ctx.b`.
//
// The wrapper itself is plain owned data; `ChainContexts` builds it once
// at chain-build time by pulling each branch's `BranchInputHandle<T>` out
// of the matching upstream's `OutputQueueSet`.
// ─────────────────────────────────────────────────────────────────────────────

/// Two per-branch input handles for a [`crate::step::Step2`]
/// consumer, paired by branch slot (`a` = consumer's input slot 0,
/// `b` = slot 1). Boxed type-erased into `ChainContexts.inputs[step_idx]`
/// at chain-build time; the
/// [`crate::erased::TypedStep2`] adapter
/// downcasts and lends per-branch references into [`crate::step::StepCtx2`].
pub struct TwoInputHandles<A, B>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
{
    pub(crate) a: BranchInputHandle<A>,
    pub(crate) b: BranchInputHandle<B>,
}

impl<A, B> TwoInputHandles<A, B>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
{
    /// Construct from two per-branch handles. Called by the
    /// chain-context builder.
    pub(crate) fn new(a: BranchInputHandle<A>, b: BranchInputHandle<B>) -> Self {
        Self { a, b }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// K-input handle wrapper — held inside ChainContexts.inputs[step_idx] for a
// homogeneous `StepK` consumer. Unlike `TwoInputHandles<A, B>` (two DISTINCT
// types), every branch here carries the SAME type `T`, so the storage is a
// plain array/`Vec` of one handle type. The `TypedStepK<S>` adapter downcasts
// the type-erased box back to `&KInputHandles<T>` per dispatch and lends the K
// handles as a slice into `StepCtxK::inputs`.
//
// The handles are held in a plain `Vec`. An earlier revision stored small-K
// arities (2/3/4) in inline `Fixed2/3/4` arrays, but the per-dispatch adapter
// re-materializes a fresh `Vec<&dyn InputHandle<T>>` from `as_slice` on every
// call (`TypedStepK::try_run_erased`), so the inline storage saved only a
// single allocation per *chain build* — negligible — for real added
// complexity. A single `Vec` is equivalent and simpler.
// ─────────────────────────────────────────────────────────────────────────────

/// K per-branch input handles for a homogeneous [`crate::step::StepK`]
/// consumer. Built once at chain-build time (one [`BranchInputHandle<T>`] per
/// wired producer branch, in slot order) and boxed type-erased into
/// `ChainContexts.inputs[step_idx]`.
///
/// Opaque like its sibling [`TwoInputHandles`]: the inner `Vec` is `pub(crate)`
/// and construction funnels through `Self::from_vec`, so external code cannot
/// build a `KInputHandles` that bypasses the `>= 2` branch invariant a `StepK`
/// requires.
pub struct KInputHandles<T: Send + HeapSize + 'static>(pub(crate) Vec<BranchInputHandle<T>>);

impl<T: Send + HeapSize + 'static> KInputHandles<T> {
    /// Build from exactly K per-branch handles (K == the consumer's
    /// `input_count`). K < 2 is a wiring bug (a `StepK` consumer with 0/1 inputs
    /// should be a `Step`), rejected here.
    ///
    /// # Panics
    ///
    /// Panics if `handles.len() < 2` — a `StepK` needs at least two branches
    /// (one input is [`crate::step::Step`], not `StepK`).
    pub(crate) fn from_vec(handles: Vec<BranchInputHandle<T>>) -> Self {
        assert!(
            handles.len() >= 2,
            "KInputHandles requires >= 2 branches (use Step/Step2 for fewer); got {}",
            handles.len()
        );
        Self(handles)
    }

    /// Borrow the K handles as a slice. The adapter maps this to
    /// `&[&dyn InputHandle<T>]` for `StepCtxK`.
    pub(crate) fn as_slice(&self) -> &[BranchInputHandle<T>] {
        &self.0
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Per-arity typed views — held inside OutputsViewAny.inner
// ─────────────────────────────────────────────────────────────────────────────

/// View for `Single<T>` outputs. Internal: stored inside `OutputsViewAny`
/// and accessed via `OutputHandles<Single<T>>::push` / `retry`.
pub(crate) struct SingleOutputsView<T: Send + HeapSize + 'static> {
    pub(crate) primary: BranchOutputHandle<T>,
}

impl<T: Send + HeapSize + 'static> SingleOutputsView<T> {
    pub fn mark_all_drained(&self) {
        self.primary.mark_drained();
    }
}

/// View for `OrderedBytesSingle<T>` outputs. Same shape as `SingleOutputsView`
/// but the contained `BranchOutputHandle<T>` is constructed via the
/// `_ordered_bytes` build path (which supports `T: HeapSize + Ordered` and
/// dispatches `BranchOrdering::ByItemOrdinal` correctly).
pub(crate) struct OrderedBytesSingleOutputsView<T: Send + HeapSize + Ordered + 'static> {
    pub(crate) primary: BranchOutputHandle<T>,
}

impl<T: Send + HeapSize + Ordered + 'static> OrderedBytesSingleOutputsView<T> {
    pub fn mark_all_drained(&self) {
        self.primary.mark_drained();
    }
}

/// View for `(A, B)` tuple outputs. Internal: see `SingleOutputsView`.
pub(crate) struct Tuple2OutputsView<A: Send + HeapSize + 'static, B: Send + HeapSize + 'static> {
    pub(crate) a: BranchOutputHandle<A>,
    pub(crate) b: BranchOutputHandle<B>,
}

impl<A: Send + HeapSize + 'static, B: Send + HeapSize + 'static> Tuple2OutputsView<A, B> {
    pub fn mark_all_drained(&self) {
        self.a.mark_drained();
        self.b.mark_drained();
    }
}

/// View for `(A, B, C)` tuple outputs. Internal: see `SingleOutputsView`.
pub(crate) struct Tuple3OutputsView<A, B, C>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
{
    pub(crate) a: BranchOutputHandle<A>,
    pub(crate) b: BranchOutputHandle<B>,
    pub(crate) c: BranchOutputHandle<C>,
}

impl<A, B, C> Tuple3OutputsView<A, B, C>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
{
    pub fn mark_all_drained(&self) {
        self.a.mark_drained();
        self.b.mark_drained();
        self.c.mark_drained();
    }
}

/// View for `(A, B, C, D)` tuple outputs. Internal: see `SingleOutputsView`.
pub(crate) struct Tuple4OutputsView<A, B, C, D>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
    D: Send + HeapSize + 'static,
{
    pub(crate) a: BranchOutputHandle<A>,
    pub(crate) b: BranchOutputHandle<B>,
    pub(crate) c: BranchOutputHandle<C>,
    pub(crate) d: BranchOutputHandle<D>,
}

impl<A, B, C, D> Tuple4OutputsView<A, B, C, D>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
    D: Send + HeapSize + 'static,
{
    pub fn mark_all_drained(&self) {
        self.a.mark_drained();
        self.b.mark_drained();
        self.c.mark_drained();
        self.d.mark_drained();
    }
}

/// View for `()` (sink) outputs. Internal: see `SingleOutputsView`.
/// No fields and no methods — sinks have no outputs to track or drain.
pub(crate) struct UnitOutputsView;

// ─────────────────────────────────────────────────────────────────────────────
// Typed accessors on OutputHandles<O>
// ─────────────────────────────────────────────────────────────────────────────

/// The single canonical definition of the held-slot re-hold invariant, shared by
/// every single-output shape's `retry_held` (the `Single<T>` and
/// `OrderedBytesSingle<T>` variants differ only in which `retry` they hand in).
///
/// If the slot holds an item, `retry` it; on rejection put it **back** in the slot
/// (so it is never dropped) and report [`HeldRetry::StillHeld`]. Used by step
/// flush-first preambles so each step doesn't re-implement the take/retry/put-back
/// dance (a copy that forgot the put-back would silently drop a final batch).
/// **Never spins** — the caller maps `StillHeld` to a yield (`NoProgress`/`Contention`)
/// and retries on the next dispatch. A `Flushed` result went through
/// [`BranchOutputHandle::retry`], so the dispatch is marked flushed.
#[inline]
fn retry_held_impl<T: Send + HeapSize + 'static>(
    held: &mut crate::held::HeldSlot<Unpushed<T>>,
    retry: impl FnOnce(Unpushed<T>) -> Result<(), Unpushed<T>>,
) -> HeldRetry {
    match held.take() {
        None => HeldRetry::WasEmpty,
        Some(unpushed) => match retry(unpushed) {
            Ok(()) => HeldRetry::Flushed,
            Err(again) => {
                held.put(again);
                HeldRetry::StillHeld
            }
        },
    }
}

impl<T: Send + HeapSize + 'static> OutputHandles<Single<T>> {
    /// Push a fresh item to the (single) output.
    ///
    /// # Errors
    ///
    /// Returns `Err(Unpushed<T>)` when backpressure rejected the push. Hand
    /// the rejected item to [`Self::retry`] on the next iteration so any
    /// pre-allocated ordinal is preserved.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `SingleOutputsView<T>` (a framework invariant violation).
    #[inline]
    pub fn push(&self, item: T) -> Result<(), Unpushed<T>> {
        let view = self
            .inner
            .inner
            .downcast_ref::<SingleOutputsView<T>>()
            .expect("Single<T> outputs view downcast failed");
        view.primary.push(item)
    }

    /// Retry a previously-rejected push. A success marks the dispatch flushed
    /// ([`BranchOutputHandle::retry`]).
    ///
    /// # Errors
    ///
    /// Returns `Err(Unpushed<T>)` if backpressure still rejected the push.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `SingleOutputsView<T>`.
    #[inline]
    pub fn retry(&self, unpushed: Unpushed<T>) -> Result<(), Unpushed<T>> {
        let view = self
            .inner
            .inner
            .downcast_ref::<SingleOutputsView<T>>()
            .expect("Single<T> outputs view downcast failed");
        view.primary.retry(unpushed)
    }

    /// Retry a step's held output slot, re-holding on backpressure.
    ///
    /// Retry the held output slot for the `Single<T>` shape, re-holding on
    /// backpressure. Delegates to `retry_held_impl`, the shared canonical
    /// re-hold invariant.
    #[inline]
    pub fn retry_held(&self, held: &mut crate::held::HeldSlot<Unpushed<T>>) -> HeldRetry {
        retry_held_impl(held, |unpushed| self.retry(unpushed))
    }
}

impl<T: Send + HeapSize + Ordered + 'static> OutputHandles<crate::outputs::OrderedBytesSingle<T>> {
    /// Push a fresh item to the heap-aware ordered output.
    ///
    /// # Errors
    ///
    /// Returns `Err(Unpushed<T>)` when backpressure (count or byte) rejected
    /// the push. Hand the rejected item to [`Self::retry`] on the next
    /// iteration so the pre-allocated ordinal (if any) is preserved.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `OrderedBytesSingleOutputsView<T>` (a framework invariant violation).
    #[inline]
    pub fn push(&self, item: T) -> Result<(), Unpushed<T>> {
        let view = self
            .inner
            .inner
            .downcast_ref::<OrderedBytesSingleOutputsView<T>>()
            .expect("OrderedBytesSingle<T> outputs view downcast failed");
        view.primary.push(item)
    }

    /// Retry a previously-rejected push on the heap-aware ordered output. A
    /// success marks the dispatch flushed ([`BranchOutputHandle::retry`]).
    ///
    /// # Errors
    ///
    /// Returns `Err(Unpushed<T>)` if backpressure still rejected the push.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `OrderedBytesSingleOutputsView<T>`.
    #[inline]
    pub fn retry(&self, unpushed: Unpushed<T>) -> Result<(), Unpushed<T>> {
        let view = self
            .inner
            .inner
            .downcast_ref::<OrderedBytesSingleOutputsView<T>>()
            .expect("OrderedBytesSingle<T> outputs view downcast failed");
        view.primary.retry(unpushed)
    }

    /// Retry the held output slot for the `OrderedBytesSingle<T>` shape,
    /// re-holding on backpressure. Delegates to `retry_held_impl`, the shared
    /// canonical re-hold invariant.
    #[inline]
    pub fn retry_held(&self, held: &mut crate::held::HeldSlot<Unpushed<T>>) -> HeldRetry {
        retry_held_impl(held, |unpushed| self.retry(unpushed))
    }
}

impl<A: Send + HeapSize + 'static, B: Send + HeapSize + 'static> OutputHandles<(A, B)> {
    /// Borrow the typed per-branch view for a 2-tuple output.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `Tuple2OutputsView<A, B>` (a framework invariant violation).
    #[must_use]
    #[inline]
    pub fn view(&self) -> Tuple2View<'_, A, B> {
        let v = self
            .inner
            .inner
            .downcast_ref::<Tuple2OutputsView<A, B>>()
            .expect("Tuple-2 outputs view downcast failed");
        Tuple2View { a: &v.a, b: &v.b }
    }
}

impl<A, B> OutputHandles<crate::outputs::OrderedBytesTuple2<A, B>>
where
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
{
    /// Borrow the typed per-branch view for an ordered + byte-bounded
    /// 2-tuple output. Same view type as plain `(A, B)` (the view
    /// only carries `BranchOutputHandle`s; the ordering is encoded in
    /// the queue's transport, not the handle).
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `Tuple2OutputsView<A, B>` (a framework invariant violation).
    #[must_use]
    #[inline]
    pub fn view(&self) -> Tuple2View<'_, A, B> {
        let v = self
            .inner
            .inner
            .downcast_ref::<Tuple2OutputsView<A, B>>()
            .expect("OrderedBytesTuple2 outputs view downcast failed");
        Tuple2View { a: &v.a, b: &v.b }
    }
}

impl<A, B, C> OutputHandles<crate::outputs::OrderedBytesTuple3<A, B, C>>
where
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    C: Send + HeapSize + Ordered + 'static,
{
    /// Borrow the typed per-branch view for an ordered + byte-bounded 3-tuple
    /// output. Same view type as plain `(A, B, C)` — the view carries only
    /// `BranchOutputHandle`s; the ordering is encoded in the queue transport.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `Tuple3OutputsView<A, B, C>` (a framework invariant violation).
    #[must_use]
    #[inline]
    pub fn view(&self) -> Tuple3View<'_, A, B, C> {
        let v = self
            .inner
            .inner
            .downcast_ref::<Tuple3OutputsView<A, B, C>>()
            .expect("OrderedBytesTuple3 outputs view downcast failed");
        Tuple3View { a: &v.a, b: &v.b, c: &v.c }
    }
}

pub struct Tuple2View<'a, A: Send + HeapSize + 'static, B: Send + HeapSize + 'static> {
    pub a: &'a BranchOutputHandle<A>,
    pub b: &'a BranchOutputHandle<B>,
}

impl<A, B, C> OutputHandles<(A, B, C)>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
{
    /// Borrow the typed per-branch view for a 3-tuple output.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `Tuple3OutputsView<A, B, C>` (a framework invariant violation).
    #[must_use]
    #[inline]
    pub fn view(&self) -> Tuple3View<'_, A, B, C> {
        let v = self
            .inner
            .inner
            .downcast_ref::<Tuple3OutputsView<A, B, C>>()
            .expect("Tuple-3 outputs view downcast failed");
        Tuple3View { a: &v.a, b: &v.b, c: &v.c }
    }
}

pub struct Tuple3View<'a, A, B, C>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
{
    pub a: &'a BranchOutputHandle<A>,
    pub b: &'a BranchOutputHandle<B>,
    pub c: &'a BranchOutputHandle<C>,
}

impl<A, B, C, D> OutputHandles<(A, B, C, D)>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
    D: Send + HeapSize + 'static,
{
    /// Borrow the typed per-branch view for a 4-tuple output.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `Tuple4OutputsView<A, B, C, D>` (a framework invariant violation).
    #[must_use]
    #[inline]
    pub fn view(&self) -> Tuple4View<'_, A, B, C, D> {
        let v = self
            .inner
            .inner
            .downcast_ref::<Tuple4OutputsView<A, B, C, D>>()
            .expect("Tuple-4 outputs view downcast failed");
        Tuple4View { a: &v.a, b: &v.b, c: &v.c, d: &v.d }
    }
}

pub struct Tuple4View<'a, A, B, C, D>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
    D: Send + HeapSize + 'static,
{
    pub a: &'a BranchOutputHandle<A>,
    pub b: &'a BranchOutputHandle<B>,
    pub c: &'a BranchOutputHandle<C>,
    pub d: &'a BranchOutputHandle<D>,
}

impl OutputHandles<()> {
    /// Sinks have no output. Method exists for API symmetry.
    pub fn noop(&self) {}
}

// ─────────────────────────────────────────────────────────────────────────────
// Typed mark_all_drained on OutputHandles<O>
//
// The framework's driver calls this through `TypedStep<S>` when a step returns
// `StepOutcome::Finished` (counter-gated for `Parallel` so only the last clone
// closes the shared output). Each impl downcasts to the right per-arity view
// and forwards.
// ─────────────────────────────────────────────────────────────────────────────

impl<T: Send + HeapSize + 'static> OutputHandles<Single<T>> {
    /// Mark all output branches drained.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `SingleOutputsView<T>` (a framework invariant violation).
    pub fn mark_all_drained(&self) {
        let view = self
            .inner
            .inner
            .downcast_ref::<SingleOutputsView<T>>()
            .expect("Single<T> outputs view downcast failed");
        view.mark_all_drained();
    }
}

impl<T: Send + HeapSize + Ordered + 'static> OutputHandles<crate::outputs::OrderedBytesSingle<T>> {
    /// Mark all output branches drained.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `OrderedBytesSingleOutputsView<T>` (a framework invariant violation).
    pub fn mark_all_drained(&self) {
        let view = self
            .inner
            .inner
            .downcast_ref::<OrderedBytesSingleOutputsView<T>>()
            .expect("OrderedBytesSingle<T> outputs view downcast failed");
        view.mark_all_drained();
    }
}

impl<A: Send + HeapSize + 'static, B: Send + HeapSize + 'static> OutputHandles<(A, B)> {
    /// Mark all output branches drained.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `Tuple2OutputsView<A, B>` (a framework invariant violation).
    pub fn mark_all_drained(&self) {
        let view = self
            .inner
            .inner
            .downcast_ref::<Tuple2OutputsView<A, B>>()
            .expect("Tuple-2 outputs view downcast failed");
        view.mark_all_drained();
    }
}

impl<A, B> OutputHandles<crate::outputs::OrderedBytesTuple2<A, B>>
where
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
{
    /// Mark all output branches drained.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `Tuple2OutputsView<A, B>` (the view shape is shared with plain
    /// `(A, B)`).
    pub fn mark_all_drained(&self) {
        let view = self
            .inner
            .inner
            .downcast_ref::<Tuple2OutputsView<A, B>>()
            .expect("OrderedBytesTuple2 outputs view downcast failed");
        view.mark_all_drained();
    }
}

impl<A, B, C> OutputHandles<crate::outputs::OrderedBytesTuple3<A, B, C>>
where
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    C: Send + HeapSize + Ordered + 'static,
{
    /// Mark all output branches drained.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `Tuple3OutputsView<A, B, C>` (the view shape is shared with plain
    /// `(A, B, C)`).
    pub fn mark_all_drained(&self) {
        let view = self
            .inner
            .inner
            .downcast_ref::<Tuple3OutputsView<A, B, C>>()
            .expect("OrderedBytesTuple3 outputs view downcast failed");
        view.mark_all_drained();
    }
}

impl<A, B, C> OutputHandles<(A, B, C)>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
{
    /// Mark all output branches drained.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `Tuple3OutputsView<A, B, C>` (a framework invariant violation).
    pub fn mark_all_drained(&self) {
        let view = self
            .inner
            .inner
            .downcast_ref::<Tuple3OutputsView<A, B, C>>()
            .expect("Tuple-3 outputs view downcast failed");
        view.mark_all_drained();
    }
}

impl<A, B, C, D> OutputHandles<(A, B, C, D)>
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
    D: Send + HeapSize + 'static,
{
    /// Mark all output branches drained.
    ///
    /// # Panics
    ///
    /// Panics if the type-erased outputs view doesn't downcast to
    /// `Tuple4OutputsView<A, B, C, D>` (a framework invariant violation).
    pub fn mark_all_drained(&self) {
        let view = self
            .inner
            .inner
            .downcast_ref::<Tuple4OutputsView<A, B, C, D>>()
            .expect("Tuple-4 outputs view downcast failed");
        view.mark_all_drained();
    }
}

impl OutputHandles<()> {
    /// Mark all output branches drained. Sinks have no outputs; no-op.
    pub fn mark_all_drained(&self) {
        // No-op for unit outputs.
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// build_*_queues per arity — entry points called from outputs.rs
// ─────────────────────────────────────────────────────────────────────────────

pub(crate) fn build_single_queues<T: Send + HeapSize + 'static>(
    specs: &[QueueSpec],
    ordering: &[BranchOrdering],
    level: crate::builder::InstrumentationLevel,
) -> (OutputQueueSet, OutputsViewAny) {
    assert_eq!(specs.len(), 1, "Single<T>::build_queues requires 1 spec");
    assert_eq!(ordering.len(), 1, "Single<T>::build_queues requires 1 ordering");

    // `Single<T>` bounds `T: HeapSize`, so use the byte-aware build path: it
    // honors `QueueSpec::ByteBounded` for `BranchOrdering::None` and
    // `ByOrdinal` — the two orderings a `Single<T>` output can declare, since it
    // carries no item serial — and delegates every non-byte spec straight back
    // to `build_branch::<T>`, so count/unbounded paths are unchanged. A step
    // needing `ByItemOrdinal` declares `OrderedBytesSingle<T>` instead; asking
    // for it here panics (see `build_branch_byte_aware`).
    let branch = build_branch_byte_aware::<T>(specs[0], ordering[0], level);
    let view = SingleOutputsView { primary: branch.output };
    let outputs_view = OutputsViewAny { inner: Box::new(view) };
    let queue_set = OutputQueueSet::new(vec![BranchEntry {
        consumer_gates: Arc::clone(&branch.input.gates),
        input_handle: Box::new(branch.input),
        bounded_queue_handle: branch.bounded_queue_handle,
        holder_only_handle: branch.holder_only_handle,
        metrics: branch.metrics,
        admission: branch.admission,
    }]);
    (queue_set, outputs_view)
}

/// Build queues for `OrderedBytesSingle<T>` outputs (`T: HeapSize + Ordered`).
/// Supports every `QueueSpec` × `BranchOrdering` combination.
pub(crate) fn build_single_queues_ordered_bytes<T: Send + HeapSize + Ordered + 'static>(
    specs: &[QueueSpec],
    ordering: &[BranchOrdering],
    level: crate::builder::InstrumentationLevel,
) -> (OutputQueueSet, OutputsViewAny) {
    assert_eq!(specs.len(), 1, "OrderedBytesSingle<T>::build_queues requires 1 spec");
    assert_eq!(ordering.len(), 1, "OrderedBytesSingle<T>::build_queues requires 1 ordering");

    let branch = build_branch_ordered_bytes::<T>(specs[0], ordering[0], level);
    let view = OrderedBytesSingleOutputsView { primary: branch.output };
    let outputs_view = OutputsViewAny { inner: Box::new(view) };
    let queue_set = OutputQueueSet::new(vec![BranchEntry {
        consumer_gates: Arc::clone(&branch.input.gates),
        input_handle: Box::new(branch.input),
        bounded_queue_handle: branch.bounded_queue_handle,
        holder_only_handle: branch.holder_only_handle,
        metrics: branch.metrics,
        admission: branch.admission,
    }]);
    (queue_set, outputs_view)
}

/// Fan-out build path for an `(A, B)` tuple output.
///
/// Every branch goes through `build_branch_byte_aware`, matching
/// `build_single_queues`: each type parameter is bounded `HeapSize`, so a branch
/// may declare `QueueSpec::ByteBounded`, and the plain `build_branch` panics on
/// that spec. Non-byte specs are delegated straight back to `build_branch`, so
/// count/unbounded branches are unchanged. This matters beyond fan-out ergonomics:
/// an armed deadlock monitor REQUIRES `ByteBounded` on every output transport
/// (`ensure_monitor_visible_transports`), so a fan-out chain could not be built
/// at all while these branches rejected the spec.
pub(crate) fn build_tuple2_queues<A, B>(
    specs: &[QueueSpec],
    ordering: &[BranchOrdering],
    level: crate::builder::InstrumentationLevel,
) -> (OutputQueueSet, OutputsViewAny)
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
{
    assert_eq!(specs.len(), 2, "(A, B)::build_queues requires 2 specs");
    assert_eq!(ordering.len(), 2, "(A, B)::build_queues requires 2 orderings");

    let ba = build_branch_byte_aware::<A>(specs[0], ordering[0], level);
    let bb = build_branch_byte_aware::<B>(specs[1], ordering[1], level);
    let view = Tuple2OutputsView { a: ba.output, b: bb.output };
    let outputs_view = OutputsViewAny { inner: Box::new(view) };
    let queue_set = OutputQueueSet::new(vec![
        BranchEntry {
            consumer_gates: Arc::clone(&ba.input.gates),
            input_handle: Box::new(ba.input),
            bounded_queue_handle: ba.bounded_queue_handle,
            holder_only_handle: ba.holder_only_handle,
            metrics: ba.metrics,
            admission: ba.admission,
        },
        BranchEntry {
            consumer_gates: Arc::clone(&bb.input.gates),
            input_handle: Box::new(bb.input),
            bounded_queue_handle: bb.bounded_queue_handle,
            holder_only_handle: bb.holder_only_handle,
            metrics: bb.metrics,
            admission: bb.admission,
        },
    ]);
    (queue_set, outputs_view)
}

/// Build queues for `OrderedBytesTuple2<A, B>` outputs. Both branches
/// support the full `QueueSpec × BranchOrdering` cross-product because
/// `A: Ordered + HeapSize` and `B: Ordered + HeapSize`. The
/// `Tuple2OutputsView` carries only `BranchOutputHandle`s (no ordering
/// metadata), so the view type is the same as for plain `(A, B)`.
pub(crate) fn build_tuple2_queues_ordered_bytes<A, B>(
    specs: &[QueueSpec],
    ordering: &[BranchOrdering],
    level: crate::builder::InstrumentationLevel,
) -> (OutputQueueSet, OutputsViewAny)
where
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
{
    assert_eq!(specs.len(), 2, "OrderedBytesTuple2<A, B>::build_queues requires 2 specs");
    assert_eq!(ordering.len(), 2, "OrderedBytesTuple2<A, B>::build_queues requires 2 orderings");

    let ba = build_branch_ordered_bytes::<A>(specs[0], ordering[0], level);
    let bb = build_branch_ordered_bytes::<B>(specs[1], ordering[1], level);
    let view = Tuple2OutputsView { a: ba.output, b: bb.output };
    let outputs_view = OutputsViewAny { inner: Box::new(view) };
    let queue_set = OutputQueueSet::new(vec![
        BranchEntry {
            consumer_gates: Arc::clone(&ba.input.gates),
            input_handle: Box::new(ba.input),
            bounded_queue_handle: ba.bounded_queue_handle,
            holder_only_handle: ba.holder_only_handle,
            metrics: ba.metrics,
            admission: ba.admission,
        },
        BranchEntry {
            consumer_gates: Arc::clone(&bb.input.gates),
            input_handle: Box::new(bb.input),
            bounded_queue_handle: bb.bounded_queue_handle,
            holder_only_handle: bb.holder_only_handle,
            metrics: bb.metrics,
            admission: bb.admission,
        },
    ]);
    (queue_set, outputs_view)
}

/// Fan-out build path for an `(A, B, C)` tuple output.
///
/// Every branch goes through `build_branch_byte_aware`, matching
/// `build_single_queues`: each type parameter is bounded `HeapSize`, so a branch
/// may declare `QueueSpec::ByteBounded`, and the plain `build_branch` panics on
/// that spec. Non-byte specs are delegated straight back to `build_branch`, so
/// count/unbounded branches are unchanged. This matters beyond fan-out ergonomics:
/// an armed deadlock monitor REQUIRES `ByteBounded` on every output transport
/// (`ensure_monitor_visible_transports`), so a fan-out chain could not be built
/// at all while these branches rejected the spec.
pub(crate) fn build_tuple3_queues<A, B, C>(
    specs: &[QueueSpec],
    ordering: &[BranchOrdering],
    level: crate::builder::InstrumentationLevel,
) -> (OutputQueueSet, OutputsViewAny)
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
{
    assert_eq!(specs.len(), 3, "(A, B, C)::build_queues requires 3 specs");
    assert_eq!(ordering.len(), 3, "(A, B, C)::build_queues requires 3 orderings");

    let ba = build_branch_byte_aware::<A>(specs[0], ordering[0], level);
    let bb = build_branch_byte_aware::<B>(specs[1], ordering[1], level);
    let bc = build_branch_byte_aware::<C>(specs[2], ordering[2], level);
    let view = Tuple3OutputsView { a: ba.output, b: bb.output, c: bc.output };
    let outputs_view = OutputsViewAny { inner: Box::new(view) };
    let queue_set = OutputQueueSet::new(vec![
        BranchEntry {
            consumer_gates: Arc::clone(&ba.input.gates),
            input_handle: Box::new(ba.input),
            bounded_queue_handle: ba.bounded_queue_handle,
            holder_only_handle: ba.holder_only_handle,
            metrics: ba.metrics,
            admission: ba.admission,
        },
        BranchEntry {
            consumer_gates: Arc::clone(&bb.input.gates),
            input_handle: Box::new(bb.input),
            bounded_queue_handle: bb.bounded_queue_handle,
            holder_only_handle: bb.holder_only_handle,
            metrics: bb.metrics,
            admission: bb.admission,
        },
        BranchEntry {
            consumer_gates: Arc::clone(&bc.input.gates),
            input_handle: Box::new(bc.input),
            bounded_queue_handle: bc.bounded_queue_handle,
            holder_only_handle: bc.holder_only_handle,
            metrics: bc.metrics,
            admission: bc.admission,
        },
    ]);
    (queue_set, outputs_view)
}

/// Build queues for `OrderedBytesTuple3<A, B, C>` outputs. All three branches
/// support the full `QueueSpec × BranchOrdering` cross-product because each is
/// `Ordered + HeapSize`. The `Tuple3OutputsView` carries only
/// `BranchOutputHandle`s (no ordering metadata), so the view type is the same
/// as for plain `(A, B, C)`.
pub(crate) fn build_tuple3_queues_ordered_bytes<A, B, C>(
    specs: &[QueueSpec],
    ordering: &[BranchOrdering],
    level: crate::builder::InstrumentationLevel,
) -> (OutputQueueSet, OutputsViewAny)
where
    A: Send + HeapSize + Ordered + 'static,
    B: Send + HeapSize + Ordered + 'static,
    C: Send + HeapSize + Ordered + 'static,
{
    assert_eq!(specs.len(), 3, "OrderedBytesTuple3<A, B, C>::build_queues requires 3 specs");
    assert_eq!(ordering.len(), 3, "OrderedBytesTuple3<A, B, C>::build_queues requires 3 orderings");

    let ba = build_branch_ordered_bytes::<A>(specs[0], ordering[0], level);
    let bb = build_branch_ordered_bytes::<B>(specs[1], ordering[1], level);
    let bc = build_branch_ordered_bytes::<C>(specs[2], ordering[2], level);
    let view = Tuple3OutputsView { a: ba.output, b: bb.output, c: bc.output };
    let outputs_view = OutputsViewAny { inner: Box::new(view) };
    let queue_set = OutputQueueSet::new(vec![
        BranchEntry {
            consumer_gates: Arc::clone(&ba.input.gates),
            input_handle: Box::new(ba.input),
            bounded_queue_handle: ba.bounded_queue_handle,
            holder_only_handle: ba.holder_only_handle,
            metrics: ba.metrics,
            admission: ba.admission,
        },
        BranchEntry {
            consumer_gates: Arc::clone(&bb.input.gates),
            input_handle: Box::new(bb.input),
            bounded_queue_handle: bb.bounded_queue_handle,
            holder_only_handle: bb.holder_only_handle,
            metrics: bb.metrics,
            admission: bb.admission,
        },
        BranchEntry {
            consumer_gates: Arc::clone(&bc.input.gates),
            input_handle: Box::new(bc.input),
            bounded_queue_handle: bc.bounded_queue_handle,
            holder_only_handle: bc.holder_only_handle,
            metrics: bc.metrics,
            admission: bc.admission,
        },
    ]);
    (queue_set, outputs_view)
}

/// Fan-out build path for an `(A, B, C, D)` tuple output.
///
/// Every branch goes through `build_branch_byte_aware`, matching
/// `build_single_queues`: each type parameter is bounded `HeapSize`, so a branch
/// may declare `QueueSpec::ByteBounded`, and the plain `build_branch` panics on
/// that spec. Non-byte specs are delegated straight back to `build_branch`, so
/// count/unbounded branches are unchanged. This matters beyond fan-out ergonomics:
/// an armed deadlock monitor REQUIRES `ByteBounded` on every output transport
/// (`ensure_monitor_visible_transports`), so a fan-out chain could not be built
/// at all while these branches rejected the spec.
pub(crate) fn build_tuple4_queues<A, B, C, D>(
    specs: &[QueueSpec],
    ordering: &[BranchOrdering],
    level: crate::builder::InstrumentationLevel,
) -> (OutputQueueSet, OutputsViewAny)
where
    A: Send + HeapSize + 'static,
    B: Send + HeapSize + 'static,
    C: Send + HeapSize + 'static,
    D: Send + HeapSize + 'static,
{
    assert_eq!(specs.len(), 4, "(A, B, C, D)::build_queues requires 4 specs");
    assert_eq!(ordering.len(), 4, "(A, B, C, D)::build_queues requires 4 orderings");

    let ba = build_branch_byte_aware::<A>(specs[0], ordering[0], level);
    let bb = build_branch_byte_aware::<B>(specs[1], ordering[1], level);
    let bc = build_branch_byte_aware::<C>(specs[2], ordering[2], level);
    let bd = build_branch_byte_aware::<D>(specs[3], ordering[3], level);
    let view = Tuple4OutputsView { a: ba.output, b: bb.output, c: bc.output, d: bd.output };
    let outputs_view = OutputsViewAny { inner: Box::new(view) };
    let queue_set = OutputQueueSet::new(vec![
        BranchEntry {
            consumer_gates: Arc::clone(&ba.input.gates),
            input_handle: Box::new(ba.input),
            bounded_queue_handle: ba.bounded_queue_handle,
            holder_only_handle: ba.holder_only_handle,
            metrics: ba.metrics,
            admission: ba.admission,
        },
        BranchEntry {
            consumer_gates: Arc::clone(&bb.input.gates),
            input_handle: Box::new(bb.input),
            bounded_queue_handle: bb.bounded_queue_handle,
            holder_only_handle: bb.holder_only_handle,
            metrics: bb.metrics,
            admission: bb.admission,
        },
        BranchEntry {
            consumer_gates: Arc::clone(&bc.input.gates),
            input_handle: Box::new(bc.input),
            bounded_queue_handle: bc.bounded_queue_handle,
            holder_only_handle: bc.holder_only_handle,
            metrics: bc.metrics,
            admission: bc.admission,
        },
        BranchEntry {
            consumer_gates: Arc::clone(&bd.input.gates),
            input_handle: Box::new(bd.input),
            bounded_queue_handle: bd.bounded_queue_handle,
            holder_only_handle: bd.holder_only_handle,
            metrics: bd.metrics,
            admission: bd.admission,
        },
    ]);
    (queue_set, outputs_view)
}

pub(crate) fn build_unit_queues(
    specs: &[QueueSpec],
    ordering: &[BranchOrdering],
    _level: crate::builder::InstrumentationLevel,
) -> (OutputQueueSet, OutputsViewAny) {
    assert_eq!(specs.len(), 0, "()::build_queues requires 0 specs");
    assert_eq!(ordering.len(), 0, "()::build_queues requires 0 orderings");
    let outputs_view = OutputsViewAny { inner: Box::new(UnitOutputsView) };
    let queue_set = OutputQueueSet::new(Vec::new());
    (queue_set, outputs_view)
}

// ─────────────────────────────────────────────────────────────────────────────
// Tests
// ─────────────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod handle_tests {
    use super::*;
    use rstest::rstest;

    #[test]
    fn always_drained_handle_is_empty_and_drained() {
        // The zero-state source input handle owns no transport: it pops nothing
        // and reports drained from the start, so a source step sees its
        // (implicit) input as immediately end-of-stream.
        let h = BranchInputHandle::<()>::always_drained();
        assert_eq!(h.pop(), None, "always-drained handle yields no items");
        assert!(h.is_drained(), "always-drained handle reports drained");
        // Idempotent: still drained, still empty after repeated reads.
        assert_eq!(h.pop(), None);
        assert!(h.is_drained());
    }

    #[test]
    fn build_branch_mints_metrics_iff_on() {
        use crate::builder::InstrumentationLevel as L;
        let on = build_branch::<u32>(
            QueueSpec::CountBounded { capacity: 4 },
            BranchOrdering::None,
            L::Summary,
        );
        assert!(on.metrics.is_some(), "level on → edge metrics minted");
        let off = build_branch::<u32>(
            QueueSpec::CountBounded { capacity: 4 },
            BranchOrdering::None,
            L::Off,
        );
        assert!(off.metrics.is_none(), "level off → no metrics (hot path metric-free)");
    }

    #[test]
    fn metrics_shared_between_transport_push_and_input_handle_pop() {
        // Producer-push (transport) and consumer-pop (input handle) share one
        // EdgeMetrics: push lands via the queue, pop/empty via the input handle.
        use crate::builder::InstrumentationLevel as L;
        let b = build_branch::<u32>(
            QueueSpec::CountBounded { capacity: 4 },
            BranchOrdering::None,
            L::Summary,
        );
        let m = b.metrics.clone().expect("metrics present");
        b.output.push(7).unwrap();
        assert_eq!(b.input.pop(), Some(7));
        assert_eq!(b.input.pop(), None); // empty
        let s = m.snapshot();
        assert_eq!(s.pushed_items, 1, "producer push counted at the transport");
        assert_eq!(s.popped_items, 1, "consumer pop counted at the input handle");
        assert_eq!(s.pop_empties, 1, "empty pop counted at the input handle");
    }

    #[test]
    fn ordered_reorder_blocked_pop_is_not_counted_empty() {
        // Regression: an ordered edge's `try_pop_in_order` returns `None` both
        // when the edge is genuinely starved AND when it is only reorder-blocked
        // (later ordinals are buffered while it waits for the next in-order
        // ordinal). Counting the reorder-blocked case as an empty pop inflates
        // `pop_empties` and can misclassify a backlogged edge as starved, so
        // the pop path must skip `record_empty()` while the reorder buffer holds
        // out-of-order items.
        use crate::runtime::metrics::EdgeMetrics;

        let transport: Arc<dyn ItemQueue<Sequenced<u32>>> =
            Arc::new(CountBoundedQueue::<Sequenced<u32>>::new(8));
        let stage = Arc::new(ReorderStage::new(transport));
        // Buffer ordinal 1 while ordinal 0 is still absent: the next in-order
        // pop is blocked, not starved.
        stage.try_push(1, 100).unwrap();

        let m = EdgeMetrics::new();
        let handle = BranchInputHandle {
            inner: BranchInputInner::Ordered(stage.clone()),
            metrics: Some(m.clone()),
            // Count-bounded transport, so no byte accounting on either side.
            record_item_bytes: false,
            gates: Arc::default(),
        };

        // Reorder-blocked: yields nothing yet, but there is buffered work.
        assert_eq!(handle.pop(), None, "next ordinal (0) absent → no in-order item");
        assert_eq!(
            m.snapshot().pop_empties,
            0,
            "a reorder-blocked pop is backlog, not starvation — must not count as empty"
        );

        // Now the missing ordinal arrives and both items drain in order; still
        // no empty pops recorded.
        stage.try_push(0, 50).unwrap();
        assert_eq!(handle.pop(), Some(50));
        assert_eq!(handle.pop(), Some(100));
        assert_eq!(m.snapshot().pop_empties, 0, "in-order drains record no empties");

        // Genuinely drained now: this pop IS a starved/empty pop.
        assert_eq!(handle.pop(), None);
        assert_eq!(
            m.snapshot().pop_empties,
            1,
            "an empty pop with no buffered work is a true empty pop"
        );
    }

    /// A capped step's idle poll (`is_empty` instead of `pop`) still counts as
    /// an empty pop on the edge, with the same reorder-blocked exclusion `pop`
    /// applies — so starvation stats see capped steps' input edges.
    #[test]
    fn note_empty_poll_counts_like_an_empty_pop_except_when_reorder_blocked() {
        use crate::runtime::metrics::EdgeMetrics;

        let m = EdgeMetrics::new();
        let direct = BranchInputHandle::<u32> {
            inner: BranchInputInner::Direct(Arc::new(CountBoundedQueue::<u32>::new(4))),
            metrics: Some(m.clone()),
            record_item_bytes: false,
            gates: Arc::default(),
        };
        assert!(direct.is_empty());
        direct.note_empty_poll();
        assert_eq!(m.snapshot().pop_empties, 1, "an idle capped poll is an empty pop");

        let transport: Arc<dyn ItemQueue<Sequenced<u32>>> =
            Arc::new(CountBoundedQueue::<Sequenced<u32>>::new(8));
        let stage = Arc::new(ReorderStage::new(transport));
        let m = EdgeMetrics::new();
        let ordered = BranchInputHandle {
            inner: BranchInputInner::Ordered(stage.clone()),
            metrics: Some(m.clone()),
            record_item_bytes: false,
            gates: Arc::default(),
        };
        stage.try_push(1, 100).unwrap();
        assert_eq!(ordered.pop(), None, "ordinal 0 missing; ordinal 1 now buffered");
        assert!(ordered.is_empty(), "nothing poppable");
        ordered.note_empty_poll();
        assert_eq!(m.snapshot().pop_empties, 0, "reorder-blocked is backlog, not starvation");
        stage.try_push(0, 50).unwrap();
        assert_eq!(ordered.pop(), Some(50));
        assert_eq!(ordered.pop(), Some(100));
        ordered.note_empty_poll();
        assert_eq!(m.snapshot().pop_empties, 1, "a genuinely empty ordered edge counts");
    }

    #[test]
    fn count_bounded_fifo_round_trip() {
        let b = build_branch::<u32>(
            QueueSpec::CountBounded { capacity: 4 },
            BranchOrdering::None,
            crate::builder::InstrumentationLevel::Off,
        );
        b.output.push(1).unwrap();
        b.output.push(2).unwrap();
        assert_eq!(b.input.pop(), Some(1));
        assert_eq!(b.input.pop(), Some(2));
        assert_eq!(b.input.pop(), None);
    }

    #[test]
    fn count_bounded_ordered_emits_in_order() {
        let b = build_branch::<u32>(
            QueueSpec::CountBounded { capacity: 8 },
            BranchOrdering::ByOrdinal,
            crate::builder::InstrumentationLevel::Off,
        );
        // Single producer pushes ordinals 0,1,2 in arrival order.
        b.output.push(100).unwrap();
        b.output.push(200).unwrap();
        b.output.push(300).unwrap();
        assert_eq!(b.input.pop(), Some(100));
        assert_eq!(b.input.pop(), Some(200));
        assert_eq!(b.input.pop(), Some(300));
    }

    #[test]
    fn drained_signal_propagates() {
        let b = build_branch::<u32>(
            QueueSpec::CountBounded { capacity: 4 },
            BranchOrdering::None,
            crate::builder::InstrumentationLevel::Off,
        );
        b.output.push(1).unwrap();
        b.output.mark_drained();
        // Marker set but item still buffered: not drained.
        assert!(!b.input.is_drained());
        assert_eq!(b.input.pop(), Some(1));
        assert!(b.input.is_drained());
    }

    #[test]
    fn unbounded_branch_works() {
        let b = build_branch::<u32>(
            QueueSpec::Unbounded,
            BranchOrdering::None,
            crate::builder::InstrumentationLevel::Off,
        );
        for i in 0..1024 {
            b.output.push(i).unwrap();
        }
        for i in 0..1024 {
            assert_eq!(b.input.pop(), Some(i));
        }
    }

    #[derive(Clone, Debug, PartialEq)]
    struct Bytes(Vec<u8>);
    impl HeapSize for Bytes {
        fn heap_size(&self) -> usize {
            self.0.len()
        }
    }

    #[test]
    fn byte_bounded_branch_works() {
        let b = build_branch_byte_aware::<Bytes>(
            QueueSpec::ByteBounded { limit_bytes: 1000 },
            BranchOrdering::None,
            crate::builder::InstrumentationLevel::Off,
        );
        b.output.push(Bytes(vec![0; 500])).unwrap();
        let popped = b.input.pop().unwrap();
        assert_eq!(popped.0.len(), 500);
    }

    /// Every fan-out shape must accept `QueueSpec::ByteBounded` on every branch.
    /// The tuple builders used the non-byte-aware `build_branch`, which panics on
    /// that spec, so a fan-out step declaring it could not be built — and an armed
    /// deadlock monitor *requires* `ByteBounded` on every output transport
    /// (`ensure_monitor_visible_transports`), which made a monitored fan-out chain
    /// unbuildable. Asserting the registered byte handle (not just "it didn't
    /// panic") also pins that the branch is genuinely byte-bounded and therefore
    /// visible to the monitor and the queue-memory budget.
    #[rstest]
    #[case::tuple2(2)]
    #[case::tuple3(3)]
    #[case::tuple4(4)]
    fn byte_bounded_accepted_on_every_fan_out_branch(#[case] n_branches: usize) {
        let specs = vec![QueueSpec::ByteBounded { limit_bytes: 1000 }; n_branches];
        let orderings = vec![BranchOrdering::None; n_branches];
        let level = crate::builder::InstrumentationLevel::Off;
        let (queue_set, _view) = match n_branches {
            2 => build_tuple2_queues::<Bytes, Bytes>(&specs, &orderings, level),
            3 => build_tuple3_queues::<Bytes, Bytes, Bytes>(&specs, &orderings, level),
            4 => build_tuple4_queues::<Bytes, Bytes, Bytes, Bytes>(&specs, &orderings, level),
            other => panic!("unhandled branch count {other}"),
        };
        assert_eq!(queue_set.n_branches(), n_branches);
        for branch in 0..n_branches {
            let handles = queue_set.branches[branch]
                .bounded_queue_handle
                .as_ref()
                .unwrap_or_else(|| panic!("branch {branch} must register a byte-bounded handle"));
            assert_eq!(
                handles.transport.limit_bytes(),
                1000,
                "branch {branch} must carry the declared byte bound"
            );
        }
    }

    /// `popped_bytes` must agree with `pushed_bytes` about whether an edge counts
    /// bytes at all. A count/unbounded transport records `record_push(0)` by
    /// design (no byte accounting on its hot path), so the pop side must report 0
    /// too — otherwise `compute_edge_stats` divides real popped bytes by wall time
    /// and reports a `mibytes_per_s` throughput for an edge whose pushed bytes are
    /// always 0. A byte-bounded edge reports real sizes on both sides.
    #[rstest]
    #[case::count_bounded(QueueSpec::CountBounded { capacity: 4 }, 0)]
    #[case::unbounded(QueueSpec::Unbounded, 0)]
    #[case::byte_bounded(QueueSpec::ByteBounded { limit_bytes: 4096 }, 700)]
    fn popped_bytes_recorded_only_on_byte_bounded_edges(
        #[case] spec: QueueSpec,
        #[case] expected_popped_bytes: u64,
    ) {
        // `Summary` mints the edge metrics; `Off` would leave `metrics: None`.
        let b = build_branch_byte_aware::<Bytes>(
            spec,
            BranchOrdering::None,
            crate::builder::InstrumentationLevel::Summary,
        );
        b.output.push(Bytes(vec![0; 700])).expect("first push fits every spec here");
        assert!(b.input.pop().is_some(), "the pushed item comes back");

        let ms = b.metrics.as_ref().expect("Summary mints edge metrics").snapshot();
        assert_eq!(
            ms.popped_bytes, expected_popped_bytes,
            "popped_bytes must mirror the push side's byte accounting"
        );
        assert_eq!(
            ms.pushed_bytes, expected_popped_bytes,
            "pushed and popped byte accounting must agree for the same edge"
        );
        assert_eq!(ms.popped_items, 1, "the item itself is always counted");
    }

    #[rstest]
    #[case::byte_bounded(QueueSpec::ByteBounded { limit_bytes: 1000 })]
    #[case::fixed_byte_bounded(QueueSpec::FixedByteBounded { limit_bytes: 1000 })]
    #[should_panic(expected = "ByteBounded requires `T: HeapSize`")]
    fn byte_bounded_panics_in_non_heap_aware_builder(#[case] spec: QueueSpec) {
        let _ = build_branch::<u32>(
            spec,
            BranchOrdering::None,
            crate::builder::InstrumentationLevel::Off,
        );
    }

    #[test]
    fn byte_bounded_single_builds_via_user_facing_build_queues() {
        // Regression: a user step declaring `QueueSpec::ByteBounded` in its
        // `StepProfile::output_queues` with a `Single<T>` output reaches
        // `StepOutputs::build_queues` → `build_single_queues`. `Single<T>`
        // bounds `T: HeapSize`, so this builds a byte-bounded queue (the
        // documented "byte-bounded without item-carried serials" shape)
        // rather than panicking.
        use crate::outputs::{Single, StepOutputs};
        use crate::step::OutputHandles;
        let (mut queue_set, outputs_view) = <Single<u32> as StepOutputs>::build_queues(
            &[QueueSpec::ByteBounded { limit_bytes: 1000 }],
            &[BranchOrdering::None],
            crate::builder::InstrumentationLevel::Off,
        );
        let outputs: OutputHandles<Single<u32>> = OutputHandles::new(outputs_view);
        outputs.push(7).unwrap();
        let input = queue_set.take_typed_input::<u32>(0);
        assert_eq!(input.pop(), Some(7));
    }

    #[test]
    fn single_retry_held_drains_then_reholds() {
        // Exercises `OutputHandles<Single<T>>::retry_held`: empty → WasEmpty,
        // a rejected push re-held → StillHeld while the queue is full → Flushed
        // once a slot frees, with the held item never dropped.
        use crate::held::HeldSlot;
        use crate::outputs::{Single, StepOutputs};
        use crate::step::OutputHandles;
        let (mut queue_set, outputs_view) = <Single<u32> as StepOutputs>::build_queues(
            &[QueueSpec::CountBounded { capacity: 1 }],
            &[BranchOrdering::None],
            crate::builder::InstrumentationLevel::Off,
        );
        let outputs: OutputHandles<Single<u32>> = OutputHandles::new(outputs_view);
        let mut held: HeldSlot<Unpushed<u32>> = HeldSlot::new();

        // Empty slot → WasEmpty (queue untouched).
        assert!(matches!(outputs.retry_held(&mut held), HeldRetry::WasEmpty));

        // Fill the capacity-1 queue; the next push is rejected and re-held.
        outputs.push(1).unwrap();
        let rejected = outputs.push(2).expect_err("capacity-1 queue must reject the 2nd push");
        held.put(rejected);

        // Queue still full → StillHeld; the item is put back, not dropped.
        assert!(matches!(outputs.retry_held(&mut held), HeldRetry::StillHeld));
        assert!(held.is_held());

        // Drain one item; the held push now flushes.
        let input = queue_set.take_typed_input::<u32>(0);
        assert_eq!(input.pop(), Some(1));
        assert!(matches!(outputs.retry_held(&mut held), HeldRetry::Flushed));
        assert!(!held.is_held());
        assert_eq!(input.pop(), Some(2));
    }

    #[test]
    fn byte_bounded_plus_byordinal_works_after_phase3_amendment() {
        // Phase 3 amendment 2 lifted the deferred ByteBounded + ByOrdinal
        // path: `Sequenced<T>: HeapSize` is now impl'd, so a byte-bounded
        // transport can wrap `Sequenced<T>` and the `Allocated` ordinal
        // source provides per-branch ordinals.
        let b = build_branch_byte_aware::<Bytes>(
            QueueSpec::ByteBounded { limit_bytes: 1000 },
            BranchOrdering::ByOrdinal,
            crate::builder::InstrumentationLevel::Off,
        );
        b.output.push(Bytes(vec![0; 100])).unwrap();
        let popped = b.input.pop().unwrap();
        assert_eq!(popped.0.len(), 100);
    }

    #[test]
    #[should_panic(expected = "BranchOrdering::ByItemOrdinal requires `T: Ordered`")]
    fn by_item_ordinal_panics_in_non_ordered_builder() {
        let _ = build_branch::<u32>(
            QueueSpec::CountBounded { capacity: 4 },
            BranchOrdering::ByItemOrdinal,
            crate::builder::InstrumentationLevel::Off,
        );
    }

    /// Trivial `Ordered`-impl test fixture for the by-item-ordinal builders.
    #[derive(Clone, Debug, PartialEq, Eq)]
    struct OrdItem {
        ord: u64,
        v: u32,
    }
    impl crate::item::Ordered for OrdItem {
        fn ordinal(&self) -> u64 {
            self.ord
        }
    }

    /// A rejected item changed in place through `item_mut` keeps its
    /// pre-allocated ordinal: its retry lands in its own slot.
    #[test]
    fn item_mut_keeps_the_ordinal_token() {
        let mut held = Unpushed { item: OrdItem { ord: 4, v: 1 }, ordinal: Some(9) };
        held.item_mut().v = 2;
        assert_eq!(held.ordinal, Some(9));
        assert_eq!(*held.item(), OrdItem { ord: 4, v: 2 });
        let mut direct = Unpushed { item: 5u32, ordinal: None };
        *direct.item_mut() += 1;
        assert_eq!(direct.ordinal, None);
        assert_eq!(direct.into_item(), 6);
    }

    #[test]
    fn by_item_ordinal_uses_item_serial() {
        let b = build_branch_ordered::<OrdItem>(
            QueueSpec::CountBounded { capacity: 8 },
            BranchOrdering::ByItemOrdinal,
            crate::builder::InstrumentationLevel::Off,
        );
        // Push out of order: ordinals 2, 0, 1.
        b.output.push(OrdItem { ord: 2, v: 200 }).unwrap();
        b.output.push(OrdItem { ord: 0, v: 0 }).unwrap();
        b.output.push(OrdItem { ord: 1, v: 100 }).unwrap();
        // Consumer sees them in item-ordinal order.
        assert_eq!(b.input.pop().unwrap().v, 0);
        assert_eq!(b.input.pop().unwrap().v, 100);
        assert_eq!(b.input.pop().unwrap().v, 200);
    }

    impl HeapSize for OrdItem {
        fn heap_size(&self) -> usize {
            std::mem::size_of::<Self>()
        }
    }

    #[test]
    fn ordered_bytes_supports_byte_bounded_with_item_serial() {
        let b = build_branch_ordered_bytes::<OrdItem>(
            QueueSpec::ByteBounded { limit_bytes: 4096 },
            BranchOrdering::ByItemOrdinal,
            crate::builder::InstrumentationLevel::Off,
        );
        b.output.push(OrdItem { ord: 1, v: 1 }).unwrap();
        b.output.push(OrdItem { ord: 0, v: 0 }).unwrap();
        assert_eq!(b.input.pop().unwrap().v, 0);
        assert_eq!(b.input.pop().unwrap().v, 1);
    }

    #[test]
    fn ordered_branch_preserves_ordinal_across_retry() {
        // Regression for C1 (ordinal-burn): with capacity 2, push three items
        // through an ordered branch, draining one at a time. Without the
        // Unpushed<T> retry, the third push would burn an ordinal on
        // backpressure and stall the reorder stage.
        let b = build_branch::<u32>(
            QueueSpec::CountBounded { capacity: 2 },
            BranchOrdering::ByOrdinal,
            crate::builder::InstrumentationLevel::Off,
        );

        // Pump 5 items through the branch, draining sequentially. Capacity 2
        // means every push after the second hits backpressure once.
        let mut received = Vec::new();
        for n in 0..5_u32 {
            // Try to push. Retry on backpressure until accepted, draining the
            // input handle in between to make progress.
            let mut held: Option<Unpushed<u32>> = None;
            let mut fresh: Option<u32> = Some(n);

            loop {
                if let Some(unpushed) = held.take() {
                    match b.output.retry(unpushed) {
                        Ok(()) => {}
                        Err(again) => {
                            held = Some(again);
                        }
                    }
                }
                if held.is_none()
                    && let Some(item) = fresh.take()
                {
                    match b.output.push(item) {
                        Ok(()) => {}
                        Err(unpushed) => {
                            held = Some(unpushed);
                        }
                    }
                }
                if held.is_none() && fresh.is_none() {
                    break;
                }
                // Drain any items the consumer has ready, freeing transport space.
                while let Some(v) = b.input.pop() {
                    received.push(v);
                }
            }
        }
        // Final drain — drain everything still buffered.
        while let Some(v) = b.input.pop() {
            received.push(v);
        }
        assert_eq!(received, vec![0, 1, 2, 3, 4], "ordinals preserved across retries");
    }

    /// An `Unpushed` carrying no ordinal handed to an `Ordered` branch's
    /// `retry` must panic in every build, not silently re-push. Re-pushing
    /// allocates a fresh ordinal and abandons the original, so the consumer's
    /// `ReorderStage` waits on the missing ordinal forever — a stall the
    /// deadlock monitor reports with no hint at the cause.
    #[test]
    #[should_panic(expected = "Unpushed::ordinal=None on an Ordered branch")]
    fn ordered_retry_without_ordinal_panics() {
        let b = build_branch::<u32>(
            QueueSpec::CountBounded { capacity: 2 },
            BranchOrdering::ByOrdinal,
            crate::builder::InstrumentationLevel::Off,
        );
        let _ = b.output.retry(Unpushed { item: 7, ordinal: None });
    }

    #[test]
    fn output_queue_set_take_typed_input() {
        let (mut set, _view) = build_single_queues::<u32>(
            &[QueueSpec::CountBounded { capacity: 4 }],
            &[BranchOrdering::None],
            crate::builder::InstrumentationLevel::Off,
        );
        let _input: BranchInputHandle<u32> = set.take_typed_input::<u32>(0);
    }

    /// Every `QueueSpec` × `BranchOrdering` arm, through the one entry point
    /// that reaches them all (`build_branch_ordered_bytes` handles the
    /// byte-bounded ordered arms and falls through `build_branch_ordered` to
    /// `build_branch`): the holder-only handle is set exactly on the one arm
    /// that can refuse but has no byte budget (a direct count-bounded edge;
    /// ordered edges never refuse), the admission gate exactly on the ordered
    /// arms, the byte handle exactly on the byte arms, and each holder-only
    /// handle installs its set.
    #[rstest]
    #[case::cb_direct(QueueSpec::CountBounded { capacity: 2 }, BranchOrdering::None, true, false)]
    #[case::cb_by_ordinal(
        QueueSpec::CountBounded { capacity: 2 },
        BranchOrdering::ByOrdinal,
        false,
        true
    )]
    #[case::cb_by_item(
        QueueSpec::CountBounded { capacity: 2 },
        BranchOrdering::ByItemOrdinal,
        false,
        true
    )]
    #[case::unbounded_direct(QueueSpec::Unbounded, BranchOrdering::None, false, false)]
    #[case::unbounded_by_ordinal(QueueSpec::Unbounded, BranchOrdering::ByOrdinal, false, true)]
    #[case::unbounded_by_item(QueueSpec::Unbounded, BranchOrdering::ByItemOrdinal, false, true)]
    #[case::bytes_direct(
        QueueSpec::ByteBounded { limit_bytes: 64 },
        BranchOrdering::None,
        false,
        false
    )]
    #[case::bytes_by_ordinal(
        QueueSpec::ByteBounded { limit_bytes: 64 },
        BranchOrdering::ByOrdinal,
        false,
        true
    )]
    #[case::bytes_by_item(
        QueueSpec::ByteBounded { limit_bytes: 64 },
        BranchOrdering::ByItemOrdinal,
        false,
        true
    )]
    fn holder_only_handle_is_set_exactly_on_the_holder_only_arms(
        #[case] spec: QueueSpec,
        #[case] ordering: BranchOrdering,
        #[case] holder_only: bool,
        #[case] gated: bool,
    ) {
        let b = build_branch_ordered_bytes::<OrdItem>(
            spec,
            ordering,
            crate::builder::InstrumentationLevel::Off,
        );
        assert_eq!(b.holder_only_handle.is_some(), holder_only);
        assert_eq!(b.admission.is_some(), gated);
        // Exactly one registry per bounded edge: never both handles.
        assert_eq!(b.bounded_queue_handle.is_some(), matches!(spec, QueueSpec::ByteBounded { .. }));
        if let Some(h) = &b.holder_only_handle {
            assert!(!h.is_tracked(), "built untracked");
            h.enable_holder_tracking(2);
            assert!(h.is_tracked(), "the handle installs a holder set");
        }
    }

    /// The count-bounded sibling of `byte_bounded_accepted_on_every_fan_out_branch`,
    /// over the seven builders that construct every `BranchEntry` literal: each
    /// forwards the holder-only handle on every direct branch, and the
    /// admission gate (in place of a holder-only handle) on every ordered one
    /// (a dropped handle has no runtime signal; the holder just waits on its
    /// timer).
    #[rstest]
    #[case::single(1, false)]
    #[case::single_ordered_bytes(1, true)]
    #[case::tuple2(2, false)]
    #[case::tuple2_ordered_bytes(2, true)]
    #[case::tuple3(3, false)]
    #[case::tuple3_ordered_bytes(3, true)]
    #[case::tuple4(4, false)]
    fn holder_only_handle_is_forwarded_on_every_fan_out_branch(
        #[case] n_branches: usize,
        #[case] ordered_bytes: bool,
    ) {
        let specs = vec![QueueSpec::CountBounded { capacity: 2 }; n_branches];
        // The `_ordered_bytes` builders also take the `build_branch_ordered` arm.
        let ordering =
            if ordered_bytes { BranchOrdering::ByItemOrdinal } else { BranchOrdering::None };
        let orderings = vec![ordering; n_branches];
        let level = crate::builder::InstrumentationLevel::Off;
        let (queue_set, _view) = match (n_branches, ordered_bytes) {
            (1, false) => build_single_queues::<Bytes>(&specs, &orderings, level),
            (1, true) => build_single_queues_ordered_bytes::<OrdItem>(&specs, &orderings, level),
            (2, false) => build_tuple2_queues::<Bytes, Bytes>(&specs, &orderings, level),
            (2, true) => {
                build_tuple2_queues_ordered_bytes::<OrdItem, OrdItem>(&specs, &orderings, level)
            }
            (3, false) => build_tuple3_queues::<Bytes, Bytes, Bytes>(&specs, &orderings, level),
            (3, true) => build_tuple3_queues_ordered_bytes::<OrdItem, OrdItem, OrdItem>(
                &specs, &orderings, level,
            ),
            (4, false) => {
                build_tuple4_queues::<Bytes, Bytes, Bytes, Bytes>(&specs, &orderings, level)
            }
            other => panic!("unhandled case {other:?}"),
        };
        assert_eq!(queue_set.n_branches(), n_branches);
        for (i, e) in queue_set.branches.iter().enumerate() {
            assert_eq!(
                e.holder_only_handle.is_some(),
                !ordered_bytes,
                "branch {i}: a direct branch forwards its holder-only handle"
            );
            assert_eq!(
                e.admission.is_some(),
                ordered_bytes,
                "branch {i}: an ordered branch forwards its admission gate"
            );
            assert!(e.bounded_queue_handle.is_none(), "branch {i} is not byte-bounded");
        }
    }

    /// The output shape and branch under test in
    /// `a_successful_retry_marks_the_dispatch_flushed`.
    #[derive(Clone, Copy, Debug)]
    enum RetryShape {
        SingleDirect,
        SingleRetryHeld,
        Tuple2B,
        Tuple3C,
        Tuple4D,
        SingleByOrdinal,
        OrderedBytesSingle,
        OrderedBytesSingleByItemOrdinal,
        OrderedBytesTuple2B,
        OrderedBytesTuple3C,
    }

    const CB1: QueueSpec = QueueSpec::CountBounded { capacity: 1 };
    const NONE: BranchOrdering = BranchOrdering::None;

    /// The ordered cases' admission ceiling set to 0 on `branch`, so the gate is
    /// over whenever an item is queued. Set after `build_queues`, before
    /// `take_typed_input` (the take replaces the entry).
    fn zero_ceiling(queue_set: &OutputQueueSet, branch: usize) -> Arc<OrderedAdmission> {
        let gate = Arc::clone(
            queue_set.branches[branch].admission.as_ref().expect("an ordered branch has a gate"),
        );
        gate.set_byte_ceiling(0);
        gate
    }

    /// The flushed-mark protocol on one direct branch: a fresh push, a refused
    /// push and a refused retry do not mark the dispatch; a retry that lands does.
    fn assert_retry_marks_flushed<T: Send + HeapSize + 'static>(
        push: &dyn Fn(T) -> Result<(), Unpushed<T>>,
        retry: &dyn Fn(Unpushed<T>) -> Result<(), Unpushed<T>>,
        input: &BranchInputHandle<T>,
        items: (T, T),
    ) {
        use crate::runtime::wake_slot::{flushed_pending, take_flushed};
        let _ = take_flushed(); // start clear
        assert!(push(items.0).is_ok(), "fills the one-item branch");
        assert!(!flushed_pending(), "a fresh push is not a flush");
        let u = push(items.1).expect_err("full");
        assert!(!flushed_pending(), "a refused push is not a flush");
        let u = retry(u).expect_err("still full");
        assert!(!flushed_pending(), "a refused retry is not a flush");
        assert!(input.pop().is_some());
        assert!(retry(u).is_ok(), "room: the retry lands");
        assert!(take_flushed(), "a successful retry marks the dispatch");
        assert!(input.pop().is_some(), "the retried item landed");
    }

    /// The ordered contract on one branch: a second push past the one-item
    /// transport is accepted into the stash (no refusal, so nothing to retry
    /// and no flush mark), the gate counts both items and is over its bound,
    /// and the in-order pops return both and bring it back under.
    fn assert_ordered_push_accepted<
        T: Send + HeapSize + Clone + PartialEq + std::fmt::Debug + 'static,
    >(
        push: &dyn Fn(T) -> Result<(), Unpushed<T>>,
        input: &BranchInputHandle<T>,
        items: (T, T),
        gate: &OrderedAdmission,
    ) {
        use crate::runtime::wake_slot::{flushed_pending, take_flushed};
        let _ = take_flushed();
        assert_ne!(items.0, items.1, "delivery identities must be distinct");
        let expected = (items.0.clone(), items.1.clone());
        assert!(push(items.0).is_ok(), "fills the one-item transport");
        assert!(push(items.1).is_ok(), "past the transport: stashed, not refused");
        assert!(!flushed_pending(), "an accepted push is not a flush");
        assert_eq!(gate.queued_items(), 2);
        assert!(gate.is_over(), "zero ceiling: over while anything is queued");
        assert_eq!(input.pop(), Some(expected.0));
        assert_eq!(input.pop(), Some(expected.1), "the stashed item is reachable");
        assert_eq!(gate.queued_items(), 0);
        assert!(!gate.is_over(), "empty: under the bound");
    }

    /// `BranchOutputHandle::retry` marks the dispatch flushed on success, and
    /// only then, for every direct output shape and on the last branch of each
    /// tuple (so a setter on branch `a`'s path alone is caught).
    #[rstest]
    #[case::single_direct(RetryShape::SingleDirect)]
    #[case::single_retry_held(RetryShape::SingleRetryHeld)]
    #[case::tuple2_b(RetryShape::Tuple2B)]
    #[case::tuple3_c(RetryShape::Tuple3C)]
    #[case::tuple4_d(RetryShape::Tuple4D)]
    fn a_successful_retry_marks_the_dispatch_flushed(#[case] shape: RetryShape) {
        run_output_shape(shape);
    }

    /// An ordered branch never refuses, for every ordered output shape and on
    /// the last branch of each tuple: a push past its one-item transport lands
    /// in the stash, and its admission gate (ceiling 0 here) counts it.
    #[rstest]
    #[case::single_by_ordinal(RetryShape::SingleByOrdinal)]
    #[case::ordered_bytes_single(RetryShape::OrderedBytesSingle)]
    #[case::ordered_bytes_single_by_item_ordinal(RetryShape::OrderedBytesSingleByItemOrdinal)]
    #[case::ordered_bytes_tuple2_b(RetryShape::OrderedBytesTuple2B)]
    #[case::ordered_bytes_tuple3_c(RetryShape::OrderedBytesTuple3C)]
    fn an_ordered_push_is_never_refused(#[case] shape: RetryShape) {
        run_output_shape(shape);
    }

    /// One output shape's push contract: the retry protocol on a direct
    /// branch, the never-refuse contract on an ordered one.
    #[allow(clippy::too_many_lines)] // one arm per output shape, each the same few lines
    fn run_output_shape(shape: RetryShape) {
        use crate::held::HeldSlot;
        use crate::outputs::{
            OrderedBytesSingle, OrderedBytesTuple2, OrderedBytesTuple3, StepOutputs,
        };
        use crate::step::OutputHandles;
        let level = crate::builder::InstrumentationLevel::Off;
        let ord = |o: u64| OrdItem { ord: o, v: 0 };
        let ord_bytes = QueueSpec::ByteBounded { limit_bytes: ord(0).heap_size() as u64 };
        match shape {
            RetryShape::SingleDirect | RetryShape::SingleRetryHeld => {
                let (mut qs, view) =
                    <Single<u32> as StepOutputs>::build_queues(&[CB1], &[NONE], level);
                let out: OutputHandles<Single<u32>> = OutputHandles::new(view);
                let input = qs.take_typed_input::<u32>(0);
                if matches!(shape, RetryShape::SingleDirect) {
                    let retry = |u| out.retry(u);
                    assert_retry_marks_flushed(&|v| out.push(v), &retry, &input, (1, 2));
                } else {
                    let retry_held = |u: Unpushed<u32>| {
                        let mut held = HeldSlot::new();
                        held.put(u);
                        match out.retry_held(&mut held) {
                            HeldRetry::Flushed => Ok(()),
                            HeldRetry::StillHeld => Err(held.take().expect("re-held")),
                            HeldRetry::WasEmpty => unreachable!("the slot was filled"),
                        }
                    };
                    assert_retry_marks_flushed(&|v| out.push(v), &retry_held, &input, (1, 2));
                }
            }
            RetryShape::Tuple2B => {
                let (mut qs, view) =
                    <(u32, u32) as StepOutputs>::build_queues(&[CB1, CB1], &[NONE, NONE], level);
                let out: OutputHandles<(u32, u32)> = OutputHandles::new(view);
                let input = qs.take_typed_input::<u32>(1);
                let v = out.view();
                assert_retry_marks_flushed(&|x| v.b.push(x), &|u| v.b.retry(u), &input, (1, 2));
            }
            RetryShape::Tuple3C => {
                let (mut qs, view) = <(u32, u32, u32) as StepOutputs>::build_queues(
                    &[CB1, CB1, CB1],
                    &[NONE, NONE, NONE],
                    level,
                );
                let out: OutputHandles<(u32, u32, u32)> = OutputHandles::new(view);
                let input = qs.take_typed_input::<u32>(2);
                let v = out.view();
                assert_retry_marks_flushed(&|x| v.c.push(x), &|u| v.c.retry(u), &input, (1, 2));
            }
            RetryShape::Tuple4D => {
                let (mut qs, view) = <(u32, u32, u32, u32) as StepOutputs>::build_queues(
                    &[CB1, CB1, CB1, CB1],
                    &[NONE, NONE, NONE, NONE],
                    level,
                );
                let out: OutputHandles<(u32, u32, u32, u32)> = OutputHandles::new(view);
                let input = qs.take_typed_input::<u32>(3);
                let v = out.view();
                assert_retry_marks_flushed(&|x| v.d.push(x), &|u| v.d.retry(u), &input, (1, 2));
            }
            RetryShape::SingleByOrdinal => {
                let (mut qs, view) = <Single<Bytes> as StepOutputs>::build_queues(
                    &[QueueSpec::ByteBounded { limit_bytes: 8 }],
                    &[BranchOrdering::ByOrdinal],
                    level,
                );
                let gate = zero_ceiling(&qs, 0);
                let out: OutputHandles<Single<Bytes>> = OutputHandles::new(view);
                let input = qs.take_typed_input::<Bytes>(0);
                let items = (Bytes(vec![0; 8]), Bytes(vec![1; 8]));
                assert_ordered_push_accepted(&|x| out.push(x), &input, items, &gate);
            }
            RetryShape::OrderedBytesSingle | RetryShape::OrderedBytesSingleByItemOrdinal => {
                let ordering = if matches!(shape, RetryShape::OrderedBytesSingle) {
                    BranchOrdering::ByOrdinal
                } else {
                    BranchOrdering::ByItemOrdinal
                };
                let (mut qs, view) = <OrderedBytesSingle<OrdItem> as StepOutputs>::build_queues(
                    &[ord_bytes],
                    &[ordering],
                    level,
                );
                let gate = zero_ceiling(&qs, 0);
                let out: OutputHandles<OrderedBytesSingle<OrdItem>> = OutputHandles::new(view);
                let input = qs.take_typed_input::<OrdItem>(0);
                assert_ordered_push_accepted(&|x| out.push(x), &input, (ord(0), ord(1)), &gate);
            }
            RetryShape::OrderedBytesTuple2B => {
                let (mut qs, view) =
                    <OrderedBytesTuple2<OrdItem, OrdItem> as StepOutputs>::build_queues(
                        &[CB1, ord_bytes],
                        &[NONE, BranchOrdering::ByItemOrdinal],
                        level,
                    );
                let gate = zero_ceiling(&qs, 1);
                let out: OutputHandles<OrderedBytesTuple2<OrdItem, OrdItem>> =
                    OutputHandles::new(view);
                let input = qs.take_typed_input::<OrdItem>(1);
                let v = out.view();
                assert_ordered_push_accepted(&|x| v.b.push(x), &input, (ord(0), ord(1)), &gate);
            }
            RetryShape::OrderedBytesTuple3C => {
                let (mut qs, view) =
                    <OrderedBytesTuple3<OrdItem, OrdItem, OrdItem> as StepOutputs>::build_queues(
                        &[CB1, CB1, ord_bytes],
                        &[NONE, NONE, BranchOrdering::ByOrdinal],
                        level,
                    );
                let gate = zero_ceiling(&qs, 2);
                let out: OutputHandles<OrderedBytesTuple3<OrdItem, OrdItem, OrdItem>> =
                    OutputHandles::new(view);
                let input = qs.take_typed_input::<OrdItem>(2);
                let v = out.view();
                assert_ordered_push_accepted(&|x| v.c.push(x), &input, (ord(0), ord(1)), &gate);
            }
        }
    }

    /// No new work while gated: a step's input pop returns nothing, and its
    /// input reads as empty, while one of its ordered outputs is over its
    /// bound; the consumer's in-order pop that clears the bound reopens it.
    /// An input whose step has no gates (or an open one) is untouched.
    #[rstest]
    #[case::gated_output_over(true, true)]
    #[case::gated_output_under(true, false)]
    #[case::no_gates(false, true)]
    fn an_input_pop_takes_no_work_while_an_output_is_over(
        #[case] install_gate: bool,
        #[case] fill_output: bool,
    ) {
        use crate::reorder::{ReorderStage, Sequenced};
        // The step's output: an ordered count-bounded edge at capacity 1.
        let out_q: Arc<dyn ItemQueue<Sequenced<u32>>> = Arc::new(CountBoundedQueue::new(1));
        let output = ReorderStage::with_admission(
            out_q,
            crate::ordered_admission::EdgeBound::Count(1),
            crate::ordered_admission::CEILING_UNBOUNDED,
        );
        // The step's input: a direct queue holding one item.
        let in_q: Arc<dyn ItemQueue<u32>> = Arc::new(CountBoundedQueue::new(4));
        in_q.try_push(7).unwrap();
        let mut input = BranchInputHandle::direct(in_q);
        if install_gate {
            let gates: Arc<ConsumerGates> = Arc::default();
            gates.set(vec![Arc::clone(output.admission())].into_boxed_slice()).unwrap();
            input.gates = gates;
        }
        if fill_output {
            output.try_push(0, 1).unwrap();
        }
        let gated = install_gate && fill_output;
        assert_eq!(input.is_empty(), gated, "a gated input reads as empty");
        assert_eq!(input.pop().is_none(), gated, "a gated input yields no work");
        if gated {
            assert_eq!(output.try_pop_in_order(), Some(1), "the consumer drains the output");
            assert!(!input.is_empty(), "the gate reopened");
            assert_eq!(input.pop(), Some(7));
        }
        let _ = crate::runtime::wake_slot::take_gate_held();
        let _ = crate::runtime::wake_slot::take_rejected();
    }

    /// The control for the ordered fixture above: at its default ceiling the
    /// same one-item ordered branch also stashes the second push, and its gate
    /// is over on the transport limit (item floor 0 outside a run), not on
    /// the ceiling.
    #[test]
    fn an_ordered_branch_stashes_what_its_transport_refuses() {
        use crate::outputs::StepOutputs;
        use crate::step::OutputHandles;
        let (qs, view) = <Single<Bytes> as StepOutputs>::build_queues(
            &[QueueSpec::ByteBounded { limit_bytes: 8 }],
            &[BranchOrdering::ByOrdinal],
            crate::builder::InstrumentationLevel::Off,
        );
        let cap = Arc::clone(
            qs.branches[0]
                .bounded_queue_handle
                .as_ref()
                .and_then(|h| h.reorder_cap.as_ref())
                .expect("ordered byte-bounded branch"),
        );
        let gate = Arc::clone(qs.branches[0].admission.as_ref().expect("gate"));
        let out: OutputHandles<Single<Bytes>> = OutputHandles::new(view);
        assert!(out.push(Bytes(vec![0; 8])).is_ok());
        assert!(out.push(Bytes(vec![0; 8])).is_ok(), "the stash accepts it");
        assert_eq!(cap.current_buffer_bytes(), 8, "stashed: one item's heap size");
        assert_eq!(gate.byte_ceiling(), DEFAULT_REORDER_OVERFLOW_BYTES);
        assert!(gate.is_over(), "16 bytes queued against an 8-byte limit");
    }
}

#[cfg(test)]
mod build_queues_tests {
    use super::*;
    use crate::outputs::{Single, StepOutputs};
    use crate::step::OutputHandles;

    fn count_specs(arity: usize, capacity: usize) -> (Vec<QueueSpec>, Vec<BranchOrdering>) {
        (vec![QueueSpec::CountBounded { capacity }; arity], vec![BranchOrdering::None; arity])
    }

    #[test]
    fn single_round_trip() {
        let (specs, ordering) = count_specs(1, 4);
        let (mut queue_set, outputs_view) = <Single<u32> as StepOutputs>::build_queues(
            &specs,
            &ordering,
            crate::builder::InstrumentationLevel::Off,
        );
        let outputs: OutputHandles<Single<u32>> = OutputHandles::new(outputs_view);
        outputs.push(7).unwrap();

        let input = queue_set.take_typed_input::<u32>(0);
        assert_eq!(input.pop(), Some(7));
    }

    #[test]
    fn tuple_2_round_trip() {
        let (specs, ordering) = count_specs(2, 2);
        let (mut queue_set, outputs_view) = <(u32, String) as StepOutputs>::build_queues(
            &specs,
            &ordering,
            crate::builder::InstrumentationLevel::Off,
        );
        let outputs: OutputHandles<(u32, String)> = OutputHandles::new(outputs_view);

        let v = outputs.view();
        v.a.push(10).unwrap();
        v.b.push("hello".to_string()).unwrap();

        let in_a = queue_set.take_typed_input::<u32>(0);
        let in_b = queue_set.take_typed_input::<String>(1);
        assert_eq!(in_a.pop(), Some(10));
        assert_eq!(in_b.pop(), Some("hello".to_string()));
    }

    #[test]
    fn tuple_3_round_trip() {
        let (specs, ordering) = count_specs(3, 2);
        let (mut queue_set, outputs_view) = <(u32, u64, String) as StepOutputs>::build_queues(
            &specs,
            &ordering,
            crate::builder::InstrumentationLevel::Off,
        );
        let outputs: OutputHandles<(u32, u64, String)> = OutputHandles::new(outputs_view);

        let v = outputs.view();
        v.a.push(1).unwrap();
        v.b.push(2).unwrap();
        v.c.push("three".to_string()).unwrap();

        assert_eq!(queue_set.take_typed_input::<u32>(0).pop(), Some(1));
        assert_eq!(queue_set.take_typed_input::<u64>(1).pop(), Some(2));
        assert_eq!(queue_set.take_typed_input::<String>(2).pop(), Some("three".to_string()));
    }

    #[test]
    fn tuple_4_round_trip() {
        let (specs, ordering) = count_specs(4, 2);
        let (mut queue_set, outputs_view) =
            <(u32, u64, String, Vec<u8>) as StepOutputs>::build_queues(
                &specs,
                &ordering,
                crate::builder::InstrumentationLevel::Off,
            );
        let outputs: OutputHandles<(u32, u64, String, Vec<u8>)> = OutputHandles::new(outputs_view);

        let v = outputs.view();
        v.a.push(1).unwrap();
        v.b.push(2).unwrap();
        v.c.push("three".to_string()).unwrap();
        v.d.push(vec![4u8, 5, 6]).unwrap();

        assert_eq!(queue_set.take_typed_input::<u32>(0).pop(), Some(1));
        assert_eq!(queue_set.take_typed_input::<u64>(1).pop(), Some(2));
        assert_eq!(queue_set.take_typed_input::<String>(2).pop(), Some("three".to_string()));
        assert_eq!(queue_set.take_typed_input::<Vec<u8>>(3).pop(), Some(vec![4u8, 5, 6]));
    }

    #[test]
    fn unit_build_queues_yields_empty_set() {
        let (queue_set, outputs_view) =
            <() as StepOutputs>::build_queues(&[], &[], crate::builder::InstrumentationLevel::Off);
        let outputs: OutputHandles<()> = OutputHandles::new(outputs_view);
        outputs.noop();
        assert_eq!(queue_set.n_branches(), 0);
    }

    #[test]
    fn mark_all_drained_propagates_to_input_handle() {
        let (specs, ordering) = count_specs(1, 4);
        let (mut queue_set, outputs_view) = <Single<u32> as StepOutputs>::build_queues(
            &specs,
            &ordering,
            crate::builder::InstrumentationLevel::Off,
        );
        let outputs: OutputHandles<Single<u32>> = OutputHandles::new(outputs_view);

        let input = queue_set.take_typed_input::<u32>(0);
        assert!(!input.is_drained());
        outputs.mark_all_drained();
        assert!(input.is_drained());
    }

    #[test]
    fn ordered_branch_preserves_emission_order_through_typed_path() {
        let specs = vec![QueueSpec::CountBounded { capacity: 8 }];
        let ordering = vec![BranchOrdering::ByOrdinal];
        let (mut queue_set, outputs_view) = <Single<u32> as StepOutputs>::build_queues(
            &specs,
            &ordering,
            crate::builder::InstrumentationLevel::Off,
        );
        let outputs: OutputHandles<Single<u32>> = OutputHandles::new(outputs_view);

        outputs.push(10).unwrap();
        outputs.push(20).unwrap();
        outputs.push(30).unwrap();

        let input = queue_set.take_typed_input::<u32>(0);
        assert_eq!(input.pop(), Some(10));
        assert_eq!(input.pop(), Some(20));
        assert_eq!(input.pop(), Some(30));
    }
}

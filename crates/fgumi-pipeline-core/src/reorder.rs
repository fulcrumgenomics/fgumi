//! Reorder operator on top of an `ItemQueue<Sequenced<T>>`.
//!
//! `ReorderStage<T>` is layered between a producer's transport queue and
//! the consumer's `InputHandle<T>`. The producer pushes items wrapped in
//! a framework-managed `Sequenced<T> { ordinal, item }`. The reorder
//! stage buffers items until their ordinal equals `next_serial`, then
//! releases them in order.
//!
//! Input-gated backpressure: a unary producer's ordered edge never refuses a
//! push. A transport refusal lands in the stash, so a finished item is reachable
//! by the consumer and the next ordinal can never wait in a producer's private
//! held slot. The edge's bound is enforced before work is taken instead: the
//! stage owns an [`OrderedAdmission`] gate, which the producer step's input
//! pops consult, and the consumer's in-order pop releases it. See
//! [`crate::ordered_admission`] for the bound, the wake protocol and the
//! liveness argument. Sources, multi-input merges, fan-outs whose branches
//! rejoin and standalone stages built with `with_max_overflow_bytes` retain
//! bounded, head-aware publication retries: generic input gating cannot
//! identify a source's next work unit or the merge input that produces a
//! missing output head, a rejoining fan-out must keep feeding its other branch,
//! and a standalone stage has no input gate in front of it.
//!
//! Storage layering:
//!   - "In flight" items live in the underlying `ItemQueue<Sequenced<T>>`
//!     transport.
//!   - "Stashed" items (pushes the transport refused, and items pulled from
//!     the transport but not yet at their turn) live in `state.buffer:
//!     AHashMap<u64, T>` (ahash — the ordinals are trivial monotonic `u64`
//!     keys, so the default `SipHash` buys nothing on this per-item path).
//!   - The admission gate counts both: queued items, and (on a byte-bounded
//!     edge) the transport's bytes plus the stash's.
//!
//! `Sequenced<T>` impls `HeapSize` (see below), so `BranchOrdering::ByOrdinal`
//! / `ByItemOrdinal` compose with `QueueSpec::ByteBounded` — the canonical BAM
//! step output shape (`build_branch_ordered_bytes`).

use ahash::AHashMap;
use parking_lot::Mutex;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};

use super::item::{HeapSize, Ordered};
use super::queues::{ItemQueue, SEALED};
use crate::ordered_admission::{CEILING_UNBOUNDED, EdgeBound, OrderedAdmission};

/// Default byte ceiling of an ordered edge's admission gate when no queue
/// budget sizes it. The budget pass caps a budgeted edge at min(share, this
/// default), or uses a fixed-limit edge's declared limit. The name predates the
/// admission gate: it was the cap on the stage's overflow stash, and it still
/// bounds input admission, or the stash on compatibility publication edges.
/// 256 MiB mirrors the legacy
/// pipeline's reorder gate (half its 512 MB backpressure threshold).
pub const DEFAULT_REORDER_OVERFLOW_BYTES: u64 = 256 * 1024 * 1024;

/// Per-branch ordering directive in `StepProfile::branch_ordering`.
///
/// Three modes; pick based on what the consumer needs:
///
/// - **`None`** — FIFO by arrival. Cheapest. Consumer sees items in the
///   order workers happened to push them, which under multi-producer
///   concurrency is non-deterministic.
///
/// - **`ByOrdinal`** — producer-allocated ordinals via a per-branch
///   `AtomicU64` counter. The framework wraps each pushed item in a
///   `Sequenced<T>` and inserts a `ReorderStage` in front of the consumer.
///   Imposes a total order at the producer's emission point but **does
///   not preserve any pre-existing global ordering** — under multi-
///   producer Parallel concurrency, the ordinal a worker gets bears no
///   relation to the order of the input it processed. Useful for
///   single-producer steps (sources) and for cases where any deterministic
///   total order suffices.
///
/// - **`ByItemOrdinal`** — items carry their own serial via the [`Ordered`]
///   trait. The framework reads `item.ordinal()` instead of allocating
///   one. Preserves global ordering across multi-step Parallel transforms
///   when each step propagates the input's serial onto its outputs (the
///   canonical pattern for BAM pipelines: every batch carries
///   `batch_serial: u64` from its read order, and every transform
///   preserves that serial on its output items).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BranchOrdering {
    /// FIFO by arrival.
    None,
    /// Producer-allocated ordinal via a per-branch `AtomicU64` counter.
    ByOrdinal,
    /// Items carry their own ordinal via the `Ordered` trait. Requires
    /// `T: Ordered` at branch construction time.
    ByItemOrdinal,
}

/// Framework-internal wrapper carrying a producer-assigned ordinal.
///
/// Step authors never see this type; it is `pub` only because it appears in the
/// public `ItemQueue<Sequenced<T>>` trait bounds that ordered queues (and their
/// tests) instantiate, so callers may construct it directly when wiring queues.
pub struct Sequenced<T> {
    /// Producer-assigned monotonic ordinal used to restore emission order.
    pub ordinal: u64,
    /// The wrapped payload carried alongside its `ordinal`.
    pub item: T,
}

impl<T> Ordered for Sequenced<T> {
    fn ordinal(&self) -> u64 {
        self.ordinal
    }
}

/// `Sequenced<T>` forwards `HeapSize` to the inner item, allowing byte-
/// bounded queues to wrap ordered items. The `ordinal` field is stack-
/// only and contributes nothing to the heap budget.
impl<T: HeapSize> HeapSize for Sequenced<T> {
    fn heap_size(&self) -> usize {
        self.item.heap_size()
    }
}

/// Reorder operator. Wraps an `Arc<dyn ItemQueue<Sequenced<T>>>` and
/// presents a `try_pop_in_order() -> Option<T>` surface plus an
/// ordinal-tagged `try_push(ordinal, item)`. Input-gated edges always accept;
/// publication-compatible edges may refuse later ordinals, but never the head.
pub struct ReorderStage<T: Send + HeapSize + 'static> {
    transport: Arc<dyn ItemQueue<Sequenced<T>>>,
    state: Mutex<ReorderState<T>>,
    /// Cached "is `next_serial` currently in the stash?" snapshot, written
    /// under the state lock (by a stash insert that lands `next_serial`, and by
    /// the in-order pop) and read without it by [`Self::is_empty`]. A stale
    /// `false` with the item still in the transport is resolved by the next pop,
    /// which drains the transport.
    next_serial_buffered: AtomicBool,
    /// Sticky drained-observed flag for `is_drained()` callers that want
    /// to short-circuit on subsequent calls. Set lazily by `is_drained`
    /// when it observes the drained-and-empty condition.
    drained_observed: AtomicBool,
    /// This edge's admission gate: counts the queued items and stash bytes,
    /// and is consulted by the producer step's input pops.
    admission: Arc<OrderedAdmission>,
    /// Producer-side push metrics for an **ordered** edge, recorded at THIS
    /// boundary rather than on the transport queue: a push the transport
    /// refuses lands in the stash and is still an accepted push, which the
    /// transport cannot tell from a rejection. `None` when the edge is not
    /// instrumented; the pop side is recorded separately by the input handle.
    push_metrics: Option<Arc<crate::runtime::metrics::EdgeMetrics>>,
    /// Whether `push_metrics` records each push's `heap_size` (byte-bounded edge)
    /// or `0` (count/unbounded edge) — mirroring the underlying queue's own byte
    /// accounting. Set from the branch's queue kind at construction.
    record_item_bytes: bool,
}

/// Type-erased handle to a [`ReorderStage`]'s stash and admission gate, so the
/// runtime can size the gate, and the deadlock monitor read what the stash
/// holds, without naming the branch's item type `T`. The framework collects
/// one per ordered byte-bounded branch. Kept separate from `BoundedQueueHandle`
/// (the transport-resize handle) so existing transport-handle impls are
/// untouched.
pub trait ReorderCapHandle: Send + Sync {
    /// Set the edge's admission byte ceiling (`u64::MAX` = none): at or above
    /// it the producer takes no new work, whatever the item floor admits. The
    /// name predates the admission gate (it set the stash's own cap).
    fn set_max_overflow_bytes(&self, bytes: u64);

    /// Bytes currently held in the stash. The deadlock monitor sums this across
    /// branches (with the transport queues) to tell a real wedge (work stuck)
    /// from upstream starvation (everything empty).
    fn current_buffer_bytes(&self) -> u64;

    /// Whether the stash holds any item. Differs from
    /// `current_buffer_bytes() > 0` for items whose `heap_size()` is 0; the
    /// deadlock monitor asks this when the queues report no bytes. The default
    /// falls back to the byte count, so an implementation that can hold
    /// zero-heap items should override it.
    fn holds_buffered_items(&self) -> bool {
        self.current_buffer_bytes() > 0
    }

    /// The edge's limit rose without a pop (the rebalancer): wake the threads
    /// the gate turned away if it is now open. No-op by default.
    fn release_admission(&self) {}
}

impl<T: Send + HeapSize + 'static> ReorderCapHandle for ReorderStage<T> {
    fn set_max_overflow_bytes(&self, bytes: u64) {
        self.admission.set_byte_ceiling(bytes);
    }

    fn current_buffer_bytes(&self) -> u64 {
        self.state.lock().buffer_bytes
    }

    fn holds_buffered_items(&self) -> bool {
        self.has_buffered_items()
    }

    fn release_admission(&self) {
        self.admission.release();
    }
}

#[cfg(test)]
impl<T: Send + HeapSize + 'static> ReorderStage<T> {
    /// Read the admission byte ceiling (`u64::MAX` = none). Test-only — lets
    /// the budget-wiring test assert `apply_initial_queue_budget` set it.
    pub(crate) fn current_max_overflow_bytes(&self) -> u64 {
        self.admission.byte_ceiling()
    }
}

struct ReorderState<T> {
    /// Items pulled from transport (or refused by it) but not yet at their
    /// turn, indexed by ordinal. Each entry caches the item's `heap_size()`
    /// measured at insert time so we don't pay an O(item) walk on every pop.
    /// Mirrors legacy `ReorderBuffer<T>` (`fgumi-bam-io/src/reorder.rs:50`)
    /// which stores `(T, usize)`.
    buffer: AHashMap<u64, (T, u64)>,
    /// Tracked heap bytes of items currently in `buffer`, mirrored into the
    /// admission gate on every change.
    buffer_bytes: u64,
    /// Next ordinal we'll release.
    next_serial: u64,
}

impl<T: Send + HeapSize + 'static> ReorderStage<T> {
    /// A stage with no byte bound of its own: its gate closes only at the item
    /// ceiling (at least 1024 queued items; see [`crate::ordered_admission`]).
    /// For tests and for callers that bound the edge elsewhere.
    #[must_use]
    pub fn new(transport: Arc<dyn ItemQueue<Sequenced<T>>>) -> Self {
        Self::with_admission(transport, EdgeBound::Unbounded, CEILING_UNBOUNDED)
    }

    /// A standalone stage whose stash is capped at `max_bytes`. Nothing gates
    /// such a stage's producer before it starts work, so it keeps bounded
    /// publication retries: once the stash reaches the cap (or the item
    /// allowance) a later ordinal is refused with `Err` and must be retried,
    /// while the current head always lands. Branch builders, whose producers'
    /// input pops consult the gate, use `with_admission` instead.
    #[must_use]
    pub fn with_max_overflow_bytes(
        transport: Arc<dyn ItemQueue<Sequenced<T>>>,
        max_bytes: u64,
    ) -> Self {
        let stage = Self::with_admission(transport, EdgeBound::Unbounded, max_bytes);
        stage.admission.use_publication_backpressure();
        stage
    }

    /// A stage whose admission gate applies `bound` and the byte `ceiling`.
    #[must_use]
    pub(crate) fn with_admission(
        transport: Arc<dyn ItemQueue<Sequenced<T>>>,
        bound: EdgeBound,
        ceiling: u64,
    ) -> Self {
        Self {
            transport,
            state: Mutex::new(ReorderState {
                buffer: AHashMap::new(),
                buffer_bytes: 0,
                next_serial: 0,
            }),
            next_serial_buffered: AtomicBool::new(false),
            drained_observed: AtomicBool::new(false),
            admission: Arc::new(OrderedAdmission::new(bound, ceiling)),
            push_metrics: None,
            record_item_bytes: false,
        }
    }

    /// Attach producer-side push metrics recorded at the `ReorderStage` boundary
    /// (see `push_metrics`). `record_item_bytes` is `true`
    /// for a byte-bounded edge (record each push's `heap_size`) and `false` for a
    /// count/unbounded edge (record `0`), matching the underlying queue's byte
    /// accounting. Called once by the ordered-branch builder.
    #[must_use]
    pub fn with_push_metrics(
        mut self,
        push_metrics: Option<Arc<crate::runtime::metrics::EdgeMetrics>>,
        record_item_bytes: bool,
    ) -> Self {
        self.push_metrics = push_metrics;
        self.record_item_bytes = record_item_bytes;
        self
    }

    /// This edge's admission gate.
    #[must_use]
    pub fn admission(&self) -> &Arc<OrderedAdmission> {
        &self.admission
    }

    /// Producer-side push. Input-gated edges always accept completion into the
    /// transport or stash. Compatibility edges accept the head but may refuse
    /// later outputs when their bounded publication allowance is exhausted.
    ///
    /// # Errors
    ///
    /// Returns the original ordinal and item on a compatibility publication
    /// refusal; callers must retry that same ordinal. Input-gated pushes never refuse.
    ///
    /// # Panics
    ///
    /// Panics if the ordinal is already queued (a `ByItemOrdinal` upstream
    /// emitted two items with one serial).
    pub fn try_push(&self, ordinal: u64, item: T) -> Result<(), (u64, T)> {
        // `heap_size()` only when it is recorded: on the default
        // instrumentation-off path it would be pure hot-path overhead.
        let bytes = if self.push_metrics.is_some() && self.record_item_bytes {
            item.heap_size() as u64
        } else {
            0
        };
        let result = if self.admission.uses_publication_backpressure() {
            self.try_push_publication(Sequenced { ordinal, item })
        } else {
            self.push(Sequenced { ordinal, item });
            Ok(())
        };
        if let Some(m) = &self.push_metrics {
            if result.is_ok() {
                m.record_push(bytes);
            } else {
                m.record_reject();
            }
        }
        result
    }

    /// Legacy-compatible publication pressure for sources and opaque merges.
    /// The head always lands; other overflow remains bounded. Refusals are
    /// recorded under the same lock the consumer takes before advancing its cursor.
    fn try_push_publication(&self, seq: Sequenced<T>) -> Result<(), (u64, T)> {
        let mut state = self.state.lock();
        let head = seq.ordinal == state.next_serial;
        let head_buffered = state.buffer.contains_key(&state.next_serial);
        if !head
            && !head_buffered
            && self.admission.publication_stash_full(state.buffer.len(), state.buffer_bytes)
        {
            self.admission.note_publication_refusal();
            self.transport.on_final_reject(SEALED);
            return Err((seq.ordinal, seq.item));
        }
        match self.transport.try_push_unlatched(seq, SEALED) {
            Ok(()) => {
                // The consumer cannot pop until this state lock is released.
                self.admission.note_push();
                Ok(())
            }
            Err(seq) if !head && head_buffered => {
                self.admission.note_publication_refusal();
                self.transport.on_final_reject(SEALED);
                Err((seq.ordinal, seq.item))
            }
            Err(seq) => {
                self.admission.note_push();
                self.stash(&mut state, seq);
                Ok(())
            }
        }
    }

    /// Insert an accepted transport overflow while holding the reorder lock.
    fn stash(&self, state: &mut ReorderState<T>, seq: Sequenced<T>) {
        self.transport.note_stash_accepted(SEALED);
        let item_bytes = seq.item.heap_size() as u64;
        assert!(
            !state.buffer.contains_key(&seq.ordinal),
            "duplicate reorder ordinal {} — ByItemOrdinal upstream serials must be unique",
            seq.ordinal
        );
        let landed_next = seq.ordinal == state.next_serial;
        state.buffer.insert(seq.ordinal, (seq.item, item_bytes));
        state.buffer_bytes = state.buffer_bytes.saturating_add(item_bytes);
        self.admission.set_stash_bytes(state.buffer_bytes);
        if landed_next {
            self.next_serial_buffered.store(true, Ordering::Release);
        }
    }

    /// Queue `seq`: the transport if it has room (lock-free), else the stash.
    fn push(&self, seq: Sequenced<T>) {
        // Count the item before it can be popped, so the in-order pop's
        // decrement never runs ahead of this increment.
        self.admission.note_push();
        let Err(seq) = self.transport.try_push_unlatched(seq, SEALED) else {
            return;
        };
        let mut state = self.state.lock();
        self.stash(&mut state, seq);
    }

    /// Consumer-side pop. Returns `Some(T)` if `next_serial` is available,
    /// `None` if still waiting for it.
    ///
    /// # Panics
    ///
    /// Panics if the in-order ordinal counter would overflow `u64` (i.e.
    /// `next_serial == u64::MAX`). Branch ordinals start at 0 and increment, so
    /// this is unreachable on any real workload (~1.8e19 items on one edge); the
    /// guard exists only to fail loudly rather than silently wrap and wait
    /// forever for ordinal 0.
    pub fn try_pop_in_order(&self) -> Option<T> {
        self.try_pop_in_order_reporting_blocked().0
    }

    /// Like [`try_pop_in_order`](Self::try_pop_in_order), but also reports whether
    /// a `None` result was *reorder-blocked* — later ordinals are buffered while
    /// the stage waits for an earlier one — rather than genuinely drained. The
    /// pop and the reorder-blocked check are computed under the SAME state lock,
    /// so a shared (`Parallel`) consumer cannot observe a torn `(item, blocked)`
    /// pair that would skew the `pop_empties` starvation metric. The flag is
    /// always `false` when an item is returned.
    ///
    /// A pop that returns an item then releases the admission gate: if the edge
    /// is no longer over its bound, the producers it turned away are woken.
    ///
    /// # Panics
    ///
    /// Panics if the in-order ordinal counter would overflow `u64` (see
    /// [`try_pop_in_order`](Self::try_pop_in_order)), or if a duplicate ordinal
    /// reaches the stash.
    pub fn try_pop_in_order_reporting_blocked(&self) -> (Option<T>, bool) {
        let popped = {
            let mut state = self.state.lock();
            let next = state.next_serial;

            // Drain transport into buffer until we see next_serial or transport
            // is empty. This is the only place transport → buffer movement
            // happens; it's the visibility synchronizer between producer pushes
            // and consumer reads. Each move costs one `heap_size()` call,
            // cached alongside the item so subsequent pops don't pay it again.
            if !state.buffer.contains_key(&next) {
                while let Some(seq) = self.transport.try_pop() {
                    // `usize → u64` is a lossless widen on every supported
                    // (≤64-bit) target, so this cast never truncates.
                    let bytes = seq.item.heap_size() as u64;
                    // See `push`: a duplicate ordinal would silently drop the
                    // buffered item and corrupt `buffer_bytes`.
                    assert!(
                        !state.buffer.contains_key(&seq.ordinal),
                        "duplicate reorder ordinal {} — ByItemOrdinal upstream serials must be unique",
                        seq.ordinal
                    );
                    state.buffer.insert(seq.ordinal, (seq.item, bytes));
                    state.buffer_bytes = state.buffer_bytes.saturating_add(bytes);
                    self.admission.set_stash_bytes(state.buffer_bytes);
                    if state.buffer.contains_key(&next) {
                        break;
                    }
                }
            }

            if let Some((item, item_bytes)) = state.buffer.remove(&next) {
                state.buffer_bytes = state.buffer_bytes.saturating_sub(item_bytes);
                self.admission.set_stash_bytes(state.buffer_bytes);
                self.admission.note_pop();
                // Advance the in-order cursor. `checked_add` makes the
                // never-wraps invariant explicit: a wrap here would silently
                // wait forever for ordinal 0, so we fail loudly instead.
                let new_next = next.checked_add(1).expect("reorder ordinal overflow (next_serial)");
                state.next_serial = new_next;
                let new_buffered = state.buffer.contains_key(&new_next);
                self.next_serial_buffered.store(new_buffered, Ordering::Release);
                Some(item)
            } else {
                self.admission.set_stash_bytes(state.buffer_bytes);
                // No in-order item. Reorder-blocked (backlog, not starvation)
                // iff the buffer still holds out-of-order items awaiting an
                // earlier ordinal — `next` was just confirmed absent, so any
                // remaining entry is a later ordinal.
                return (None, !state.buffer.is_empty());
            }
        };
        // Outside the lock: fence, and wake the turned-away producers if the
        // edge is now under its bound.
        self.admission.release();
        (popped, false)
    }

    /// True iff no in-order item is ready to pop: the transport is empty and
    /// the next ordinal is not buffered. Lock-free (one queue check and one
    /// atomic load); out-of-order items still buffered behind a missing
    /// ordinal count as empty, since `try_pop_in_order` could not return them.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.transport.is_empty() && !self.next_serial_buffered.load(Ordering::Acquire)
    }

    /// Whether the reorder buffer holds any item (in order or not). With
    /// [`Self::is_empty`] true this means "reorder-blocked": later ordinals
    /// wait for a missing earlier one. Takes the state lock. Two callers:
    /// `BranchInputHandle::note_empty_poll`, only on an instrumented edge, and
    /// the deadlock monitor (through `ReorderCapHandle::holds_buffered_items`),
    /// once per poll and only when no bytes are in flight.
    #[must_use]
    pub(crate) fn has_buffered_items(&self) -> bool {
        !self.state.lock().buffer.is_empty()
    }

    /// True iff transport is drained, transport is empty, and the reorder
    /// buffer is empty. Sticky: once observed true, stays true.
    pub fn is_drained(&self) -> bool {
        if self.drained_observed.load(Ordering::Acquire) {
            return true;
        }
        if !self.transport.is_drained() {
            return false;
        }
        if !self.transport.is_empty() {
            return false;
        }
        let buf_empty = self.state.lock().buffer.is_empty();
        if buf_empty {
            self.drained_observed.store(true, Ordering::Release);
        }
        buf_empty
    }

    /// Producer-side: mark transport drained. Once drained-and-empty is
    /// observed by a consumer, `is_drained()` returns true.
    pub fn mark_drained(&self) {
        self.transport.mark_drained();
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;

    use super::*;
    use crate::queues::{
        BoundedQueueHandle, ByteBoundedQueue, CountBoundedQueue, EdgeTracking, HolderOnlyHandle,
        HolderQueue, UnboundedQueue,
    };
    use crate::runtime::wake_slot::{HolderSet, SlotGuard};

    /// Eight heap bytes with an inline identity. The older tests below declare their own local
    /// `Sized8`, which shadows this one.
    #[derive(Debug, PartialEq)]
    struct Sized8(u64);
    impl HeapSize for Sized8 {
        fn heap_size(&self) -> usize {
            8
        }
    }

    type Transport8 = Arc<dyn ItemQueue<Sequenced<Sized8>>>;

    /// A transport that admits one `Sized8`, with a holder set installed
    /// (`HolderSet::new(2)`), seen as a queue and as a holder edge, and the
    /// admission bound an ordered branch over it gets.
    struct TrackedTransport {
        queue: Transport8,
        edge: HolderQueue,
        bound: EdgeBound,
    }

    impl TrackedTransport {
        /// Take the holder set; the slots it held, in bit order.
        fn take(&self) -> Vec<usize> {
            let mut slots = Vec::new();
            self.edge.take_holders(&mut |s| slots.push(s));
            slots
        }

        /// The ordered stage over this transport, as `ordered_branch` builds it.
        fn stage(self) -> (ReorderStage<Sized8>, Self) {
            let Self { queue, edge, bound } = self;
            let stage = ReorderStage::with_admission(Arc::clone(&queue), bound, CEILING_UNBOUNDED);
            (stage, Self { queue, edge, bound: EdgeBound::Unbounded })
        }
    }

    fn byte_one_sized8_tracked() -> TrackedTransport {
        // One `Sized8`, then `cur >= limit`.
        let q = Arc::new(ByteBoundedQueue::<Sequenced<Sized8>>::new(1));
        q.enable_tracking(EdgeTracking { clock: None, holders: Some(HolderSet::new(2)) }, SEALED);
        TrackedTransport {
            queue: Arc::clone(&q) as _,
            bound: EdgeBound::Bytes(Arc::clone(&q) as _),
            edge: HolderQueue::Bytes(q),
        }
    }

    fn count_one_sized8_tracked() -> TrackedTransport {
        let q = Arc::new(CountBoundedQueue::<Sequenced<Sized8>>::new(1));
        q.enable_holder_tracking(2);
        TrackedTransport {
            queue: Arc::clone(&q) as _,
            edge: HolderQueue::HolderOnly(q),
            bound: EdgeBound::Count(1),
        }
    }

    /// Replaces the fast-path and stale-cache refusal tests: a push past the
    /// edge's bound, out of order or the head, is accepted (transport or
    /// stash), records no holder on the transport and marks no hold. The bound
    /// shows only in the gate, which is then over.
    #[rstest]
    #[case::byte_bounded(byte_one_sized8_tracked())]
    #[case::count_bounded(count_one_sized8_tracked())]
    fn a_push_past_the_bound_is_accepted_and_records_nothing(#[case] t: TrackedTransport) {
        let _ = crate::runtime::wake_slot::take_rejected();
        let (stage, t) = t.stage();
        let _slot = SlotGuard::enter(1);
        stage.try_push(1, Sized8(1)).unwrap(); // fills the transport
        stage.try_push(0, Sized8(0)).unwrap(); // the head: stashed
        assert!(stage.try_push(2, Sized8(2)).is_ok(), "past the bound: stashed, not refused");
        stage.next_serial_buffered.store(false, Ordering::Release); // a stale cache
        assert!(stage.try_push(3, Sized8(3)).is_ok(), "a stale cache changes nothing");
        assert!(t.take().is_empty(), "no holder recorded on the transport");
        assert!(!crate::runtime::wake_slot::take_rejected(), "...and no hold marked");
        assert!(stage.admission().is_over(), "the gate carries the bound");
        let drained: Vec<_> = std::iter::from_fn(|| stage.try_pop_in_order()).collect();
        assert_eq!(drained, [Sized8(0), Sized8(1), Sized8(2), Sized8(3)]);
        assert!(!stage.admission().is_over());
    }

    /// Replaces `a_fast_path_refusal_retries_once_its_in_order_pop_ran`: the
    /// producer turned away by the gate is woken by the in-order pop that
    /// brings the edge back under its bound, not by an earlier pop that leaves
    /// it over. The race between the producer's record and that pop is
    /// model-checked in `tests/loom_gate.rs`.
    #[rstest]
    #[case::byte_bounded(byte_one_sized8_tracked())]
    #[case::count_bounded(count_one_sized8_tracked())]
    fn the_pop_that_clears_the_bound_wakes_the_turned_away_producer(#[case] t: TrackedTransport) {
        let (stage, _t) = t.stage();
        let gate = Arc::clone(stage.admission());
        let woken = Arc::new(std::sync::Mutex::new(Vec::new()));
        let w = Arc::clone(&woken);
        gate.bind(2, Arc::new(move |slot| w.lock().unwrap().push(slot)));
        stage.try_push(1, Sized8(1)).unwrap();
        stage.try_push(0, Sized8(0)).unwrap();
        assert!(!gate.admits_as(1), "over: turned away");
        assert_eq!(stage.try_pop_in_order(), Some(Sized8(0)), "0");
        assert!(woken.lock().unwrap().is_empty(), "one item left: still over, no wake");
        assert_eq!(stage.try_pop_in_order(), Some(Sized8(1)), "1");
        assert_eq!(woken.lock().unwrap().as_slice(), &[Some(1)], "the clearing pop wakes it");
        let _ = crate::runtime::wake_slot::take_gate_held();
        let _ = crate::runtime::wake_slot::take_rejected();
    }

    /// A must-accept transport refusal becomes a stash insert, which is an
    /// accepted push: nothing is recorded and the thread is not marked.
    #[rstest]
    #[case::byte_bounded(byte_one_sized8_tracked())]
    #[case::count_bounded(count_one_sized8_tracked())]
    fn a_must_accept_stash_insert_records_nothing(#[case] t: TrackedTransport) {
        let _ = crate::runtime::wake_slot::take_rejected();
        let stage = ReorderStage::new(Arc::clone(&t.queue));
        let _slot = SlotGuard::enter(1);
        stage.try_push(1, Sized8(1)).unwrap(); // fills the transport
        stage.try_push(2, Sized8(2)).unwrap(); // 0 missing: must-accept stash
        assert_eq!(stage.current_buffer_bytes(), 8, "ordinal 2 was stashed");
        assert!(t.take().is_empty(), "a stashed push records no holder");
        assert!(!crate::runtime::wake_slot::take_rejected(), "...and marks nothing");
    }

    /// Replaces `untracked_stash_cap_refusal_leaves_the_thread_unmarked`: on an
    /// untracked transport (same-thread or fused: no holder set) a push past
    /// the stash ceiling is accepted and marks nothing; the gate is over.
    #[rstest]
    // Capacity 1: ordinal 1 → transport, 2 and 3 → stash (16 bytes, past the 8-byte ceiling).
    #[case::count_bounded(
        Arc::new(CountBoundedQueue::<Sequenced<Sized8>>::new(1)) as Transport8,
        false,
        3
    )]
    // Ordinals 1–3 → transport; the drain (0 missing) moves them into the stash; 4 → transport.
    #[case::unbounded(Arc::new(UnboundedQueue::<Sequenced<Sized8>>::new()) as Transport8, true, 4)]
    fn an_untracked_push_past_the_ceiling_marks_nothing(
        #[case] transport: Transport8,
        #[case] drain_into_stash: bool,
        #[case] k: u64,
    ) {
        let _ = crate::runtime::wake_slot::take_rejected();
        let stage = ReorderStage::with_admission(transport, EdgeBound::Unbounded, 8);
        for ordinal in 1..k {
            stage.try_push(ordinal, Sized8(ordinal)).unwrap();
        }
        if drain_into_stash {
            assert_eq!(stage.try_pop_in_order(), None, "0 is missing: the drain only stashes");
        }
        assert!(stage.admission().is_over(), "the stash is at its ceiling");
        assert!(stage.try_push(k, Sized8(k)).is_ok(), "past the ceiling: accepted");
        assert!(
            !crate::runtime::wake_slot::rejected_pending(),
            "an accepted push leaves the thread unmarked"
        );
    }

    fn make_stage(transport_capacity: usize) -> ReorderStage<u32> {
        let q: Arc<dyn ItemQueue<Sequenced<u32>>> =
            Arc::new(CountBoundedQueue::<Sequenced<u32>>::new(transport_capacity));
        ReorderStage::new(q)
    }

    #[test]
    fn pops_in_serial_order_regardless_of_push_order() {
        let s = make_stage(8);
        s.try_push(2, 200).unwrap();
        s.try_push(0, 100).unwrap();
        s.try_push(1, 150).unwrap();
        assert_eq!(s.try_pop_in_order(), Some(100));
        assert_eq!(s.try_pop_in_order(), Some(150));
        assert_eq!(s.try_pop_in_order(), Some(200));
        assert_eq!(s.try_pop_in_order(), None);
    }

    /// Q1 (audit D4): a `ByItemOrdinal` upstream supplies each item's serial, so
    /// a buggy step could emit two items with the same ordinal. Inserting the
    /// second would silently drop the first and leak its bytes into
    /// `buffer_bytes`; the always-on `assert!` must turn that into a loud failure
    /// (in release builds too).
    #[test]
    #[should_panic(expected = "duplicate reorder ordinal")]
    fn duplicate_ordinal_trips_assert() {
        let s = make_stage(8);
        s.try_push(1, 100).unwrap();
        s.try_push(1, 200).unwrap(); // duplicate ordinal (simulated upstream bug)
        s.try_push(0, 0).unwrap();
        // Draining moves both ordinal-1 items from the transport into the
        // in-order buffer; the second insert hits the duplicate guard.
        let _ = s.try_pop_in_order();
    }

    /// Sibling of `duplicate_ordinal_trips_assert`, covering the OTHER always-on
    /// duplicate-ordinal guard: the must-accept *stash-insert* path in
    /// `try_push_inner` (transport full → overflow into `state.buffer`), not the
    /// transport-drain path in `try_pop_in_order_reporting_blocked`.
    ///
    /// With transport capacity 1 and `next_serial` (0) still absent, every push
    /// is must-accept: the first fills the transport, and each later push finds
    /// the transport full and overflows into the stash. The second and third
    /// pushes both carry ordinal 1, so the second stashes it and the third trips
    /// the stash-insert `assert!` — no `try_pop_in_order` runs, so the drain-path
    /// guard is never reached. This test fails if that stash-insert guard is
    /// removed.
    #[test]
    #[should_panic(expected = "duplicate reorder ordinal")]
    fn duplicate_ordinal_trips_stash_assert() {
        let s = make_stage(1); // capacity 1 so the transport fills and later items stash
        s.try_push(1, 100).unwrap(); // ordinal 1 -> transport (fills capacity-1 transport)
        s.try_push(1, 200).unwrap(); // transport full -> ordinal 1 stashed into buffer
        // Transport still full and ordinal 1 already in the stash: the overflow
        // insert hits the duplicate guard on the push path.
        let _ = s.try_push(1, 300);
    }

    #[test]
    fn waits_for_next_serial() {
        let s = make_stage(8);
        s.try_push(1, 100).unwrap();
        s.try_push(2, 200).unwrap();
        assert_eq!(s.try_pop_in_order(), None);
        s.try_push(0, 0).unwrap();
        assert_eq!(s.try_pop_in_order(), Some(0));
        assert_eq!(s.try_pop_in_order(), Some(100));
        assert_eq!(s.try_pop_in_order(), Some(200));
    }

    #[test]
    fn must_accept_overflows_when_transport_full() {
        // Transport capacity 1. Push 4 items in arrival order; all must be
        // accepted because we're waiting for serial 0.
        let s = make_stage(1);
        s.try_push(3, 30).unwrap();
        s.try_push(2, 20).unwrap();
        s.try_push(1, 10).unwrap();
        s.try_push(0, 0).unwrap();
        // Now drain in order.
        assert_eq!(s.try_pop_in_order(), Some(0));
        assert_eq!(s.try_pop_in_order(), Some(10));
        assert_eq!(s.try_pop_in_order(), Some(20));
        assert_eq!(s.try_pop_in_order(), Some(30));
    }

    #[test]
    fn reporting_pop_flags_reorder_blocked_vs_drained() {
        // The reporting pop returns the reorder-blocked flag from the same locked
        // path as the pop itself, so a shared consumer sees a consistent pair.
        let s = make_stage(8);
        // Buffer a later ordinal while ordinal 0 is absent → reorder-blocked.
        s.try_push(1, 100).unwrap();
        assert_eq!(s.try_pop_in_order_reporting_blocked(), (None, true), "blocked, not drained");
        // Ordinal 0 arrives; the pop yields it and is not blocked.
        s.try_push(0, 0).unwrap();
        assert_eq!(s.try_pop_in_order_reporting_blocked(), (Some(0), false));
        assert_eq!(s.try_pop_in_order_reporting_blocked(), (Some(100), false));
        // Genuinely drained now → None and NOT reorder-blocked (a true empty pop).
        assert_eq!(s.try_pop_in_order_reporting_blocked(), (None, false), "drained, not blocked");
    }

    #[test]
    fn push_metrics_count_stashed_item_as_push_not_reject() {
        use crate::runtime::metrics::EdgeMetrics;
        // Transport capacity 1, next_serial (0) absent → must-accept. The first
        // push fills the transport; the second must-accept-overflows into the
        // stash, returning Ok. Recording at the ReorderStage boundary must count
        // BOTH as pushes and NEITHER as a rejection — the transport's internal
        // `Err` on the stashed push is not a real backpressure event. (Recording
        // on the transport, as before, miscounted the stashed item as a reject.)
        let m = EdgeMetrics::new();
        let q: Arc<dyn ItemQueue<Sequenced<u32>>> = Arc::new(CountBoundedQueue::new(1));
        let stage = ReorderStage::new(q).with_push_metrics(Some(Arc::clone(&m)), false);
        assert!(stage.try_push(1, 10).is_ok(), "ordinal 1 into transport");
        assert!(stage.try_push(2, 20).is_ok(), "ordinal 2 stashed (transport full)");
        let s = m.snapshot();
        assert_eq!(s.pushed_items, 2, "both accepted pushes counted");
        assert_eq!(s.push_rejections, 0, "a stashed push is not a rejection");
        assert_eq!(s.pushed_bytes, 0, "count-bounded edge records 0 push bytes");
    }

    #[test]
    fn push_metrics_record_item_bytes_when_byte_bounded() {
        use crate::runtime::metrics::EdgeMetrics;
        #[derive(Debug)]
        struct Heavy;
        impl HeapSize for Heavy {
            fn heap_size(&self) -> usize {
                100
            }
        }
        // With `record_item_bytes = true` (byte-bounded edge), each accepted push
        // records its `heap_size` — so `pushed_bytes` tracks the bare `T`, the
        // same size the pop side records.
        let m = EdgeMetrics::new();
        let q: Arc<dyn ItemQueue<Sequenced<Heavy>>> = Arc::new(CountBoundedQueue::new(8));
        let stage = ReorderStage::new(q).with_push_metrics(Some(Arc::clone(&m)), true);
        assert!(stage.try_push(0, Heavy).is_ok());
        assert!(stage.try_push(1, Heavy).is_ok());
        let s = m.snapshot();
        assert_eq!(s.pushed_items, 2);
        assert_eq!(s.pushed_bytes, 200, "byte-bounded edge records heap_size per push");
    }

    #[test]
    fn push_without_metrics_skips_heap_size() {
        use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};
        // On the default instrumentation-off path (`push_metrics == None`) the
        // push wrapper must NOT compute `heap_size` — that byte figure is only
        // needed to record a push, so computing it would be pure hot-path cost.
        #[derive(Debug)]
        struct Counted(Arc<AtomicUsize>);
        impl HeapSize for Counted {
            fn heap_size(&self) -> usize {
                self.0.fetch_add(1, AtomicOrdering::Relaxed);
                0
            }
        }
        let calls = Arc::new(AtomicUsize::new(0));
        let q: Arc<dyn ItemQueue<Sequenced<Counted>>> = Arc::new(CountBoundedQueue::new(8));
        // Byte-bounded edge (`record_item_bytes = true`) but no push metrics.
        let stage = ReorderStage::new(q).with_push_metrics(None, true);
        // ordinal 0 == next_serial → transport accepts (no stash), so the only
        // `heap_size` call would be the wrapper's — which the gate must skip.
        stage.try_push(0, Counted(Arc::clone(&calls))).unwrap();
        assert_eq!(
            calls.load(AtomicOrdering::Relaxed),
            0,
            "heap_size must not be computed when push metrics are disabled"
        );
    }

    /// Replaces `max_overflow_bytes_caps_must_accept_buffer`: the stash
    /// ceiling closes the gate once the stash reaches it, refuses no push, and
    /// the head and everything behind it drain in order.
    #[test]
    fn the_ceiling_closes_the_gate_and_refuses_nothing() {
        #[derive(Debug, PartialEq)]
        struct Heavy(u32);
        impl HeapSize for Heavy {
            fn heap_size(&self) -> usize {
                100
            }
        }
        let q: Arc<dyn ItemQueue<Sequenced<Heavy>>> =
            Arc::new(CountBoundedQueue::<Sequenced<Heavy>>::new(1));
        let s = ReorderStage::with_admission(q, EdgeBound::Unbounded, 200);
        let over = || s.admission().is_over();
        s.try_push(3, Heavy(30)).unwrap(); // transport
        s.try_push(4, Heavy(40)).unwrap(); // stash: 100
        assert!(!over(), "100 < 200");
        s.try_push(5, Heavy(50)).unwrap(); // stash: 200
        assert!(over(), "the stash reached its ceiling");
        assert!(s.try_push(6, Heavy(60)).is_ok(), "past the ceiling: accepted");
        s.try_push(0, Heavy(0)).unwrap(); // the head
        s.try_push(1, Heavy(10)).unwrap();
        s.try_push(2, Heavy(20)).unwrap();
        let drained: Vec<u32> =
            std::iter::from_fn(|| s.try_pop_in_order()).map(|Heavy(v)| v).collect();
        assert_eq!(drained, vec![0, 10, 20, 30, 40, 50, 60]);
        assert!(!over());
    }

    /// A standalone stage built with the public capped constructor has no
    /// upstream input gate, so it keeps bounded publication retries: once the
    /// stash reaches its cap a later ordinal is refused (and handed back), while
    /// the head always lands.
    #[test]
    fn the_public_capped_constructor_refuses_past_the_cap() {
        #[derive(Debug, PartialEq)]
        struct Heavy(u32);
        impl HeapSize for Heavy {
            fn heap_size(&self) -> usize {
                100
            }
        }
        let q: Arc<dyn ItemQueue<Sequenced<Heavy>>> =
            Arc::new(CountBoundedQueue::<Sequenced<Heavy>>::new(1));
        let s = ReorderStage::with_max_overflow_bytes(q, 200);
        s.try_push(3, Heavy(30)).unwrap(); // transport
        s.try_push(4, Heavy(40)).unwrap(); // stash: 100
        s.try_push(5, Heavy(50)).unwrap(); // stash: 200
        let (ordinal, item) = s.try_push(6, Heavy(60)).expect_err("past the cap: refused");
        assert_eq!((ordinal, &item), (6, &Heavy(60)), "the refusal returns the same ordinal");
        let mut drained: Vec<u32> = Vec::new();
        for head in 0..3u32 {
            s.try_push(u64::from(head), Heavy(head * 10)).unwrap(); // the head bypasses the cap
            while let Some(Heavy(v)) = s.try_pop_in_order() {
                drained.push(v);
            }
        }
        assert_eq!(drained, vec![0, 10, 20, 30, 40, 50]);
        s.try_push(ordinal, item).unwrap(); // the retry lands once the stash drained
        assert_eq!(s.try_pop_in_order(), Some(Heavy(60)));
    }

    /// Replaces `drain_into_stash_respects_cap_on_success_path` (the zipper
    /// reorder-stash OOM, issue #330): when the head is withheld, the
    /// consumer's drain relocates the transport into the stash, and that
    /// relocation counts toward the ceiling. A producer that takes work only
    /// while the gate admits (its gated input pop) stops, and the stash stays
    /// within the ceiling plus one transport's worth.
    #[test]
    fn drain_into_stash_counts_toward_the_ceiling() {
        #[derive(Debug, PartialEq)]
        struct Heavy(u32);
        impl HeapSize for Heavy {
            fn heap_size(&self) -> usize {
                100
            }
        }
        let q: Arc<dyn ItemQueue<Sequenced<Heavy>>> =
            Arc::new(CountBoundedQueue::<Sequenced<Heavy>>::new(1));
        let s = ReorderStage::with_admission(q, EdgeBound::Unbounded, 200);
        // Serial 0 is never pushed (the lagging worker).
        let mut next = 1u32;
        let mut peak_stash = 0u64;
        for _ in 0..50 {
            if !s.admission().is_over() {
                s.try_push(u64::from(next), Heavy(next)).unwrap();
                next += 1;
            }
            assert_eq!(s.try_pop_in_order(), None, "serial 0 absent → no item releases");
            peak_stash = peak_stash.max(s.current_buffer_bytes());
        }
        assert!(next < 50, "the gate never closed: the drain bypassed the ceiling");
        assert!(peak_stash <= 300, "stash grew past ceiling + one transport-worth: {peak_stash} B");
    }

    /// Replaces `setter_tightens_cap_and_tiny_cap_preserves_liveness`. (a) The
    /// `ReorderCapHandle` setter sets the gate's ceiling (how
    /// `apply_initial_queue_budget` sizes it). (b) Liveness for any ceiling: a
    /// producer that takes items from an in-order upstream only while the gate
    /// admits, keeps up to `workers` of them in flight and finishes the latest
    /// first (the worst order), drains every item in order with a 1-byte
    /// ceiling far below any item. In-flight items are pushed unrefused, so
    /// the head always arrives.
    #[rstest]
    #[case::one_worker(1)]
    #[case::four_workers(4)]
    #[case::sixteen_workers(16)]
    fn setter_sets_the_ceiling_and_a_tiny_ceiling_stays_live(#[case] workers: usize) {
        #[derive(Debug, PartialEq)]
        struct Heavy(u32);
        impl HeapSize for Heavy {
            fn heap_size(&self) -> usize {
                100
            }
        }

        // (a)
        let q: Arc<dyn ItemQueue<Sequenced<Heavy>>> =
            Arc::new(CountBoundedQueue::<Sequenced<Heavy>>::new(1));
        let s = ReorderStage::new(q);
        s.set_max_overflow_bytes(150);
        assert_eq!(s.admission().byte_ceiling(), 150);
        s.try_push(3, Heavy(30)).unwrap(); // transport
        s.try_push(4, Heavy(40)).unwrap(); // stash: 100
        assert!(!s.admission().is_over());
        s.try_push(5, Heavy(50)).unwrap(); // stash: 200 ≥ 150
        assert!(s.admission().is_over(), "the setter's ceiling took effect");

        // (b)
        let q2: Arc<dyn ItemQueue<Sequenced<Heavy>>> =
            Arc::new(CountBoundedQueue::<Sequenced<Heavy>>::new(1));
        let s2 = ReorderStage::new(q2);
        s2.set_max_overflow_bytes(1);
        let n = 64u32;
        let mut upstream = 0u32;
        let mut in_flight: Vec<u32> = Vec::new();
        let mut out: Vec<u32> = Vec::new();
        let mut rounds = 0u32;
        while out.len() < n as usize {
            rounds += 1;
            assert!(rounds <= 4 * n, "a tiny ceiling must converge (no livelock)");
            while in_flight.len() < workers && upstream < n && !s2.admission().is_over() {
                in_flight.push(upstream); // the gated, in-order input pop
                upstream += 1;
            }
            if let Some(v) = in_flight.pop() {
                s2.try_push(u64::from(v), Heavy(v)).unwrap(); // latest first
            }
            while let Some(Heavy(v)) = s2.try_pop_in_order() {
                out.push(v);
            }
        }
        assert_eq!(out, (0..n).collect::<Vec<_>>(), "all drain in serial order, none lost");
    }

    /// The load-bearing liveness test at t>1, on the new contract: N producer
    /// threads take ordinals from one in-order upstream (a shared counter)
    /// only while the gate admits, as a gated input pop does, and push each
    /// (never refused) after a variable delay, so they finish out of order. A
    /// consumer drains. With a 1-byte ceiling far below any item, every item
    /// must emerge in order, none lost, within the deadline.
    #[test]
    fn concurrent_tiny_ceiling_drains_all_in_order() {
        use std::sync::atomic::AtomicU64;
        use std::thread;

        #[derive(Debug, PartialEq)]
        struct Heavy(usize);
        impl HeapSize for Heavy {
            fn heap_size(&self) -> usize {
                100
            }
        }

        let n_threads = 4usize;
        let total = 256u64;
        let q: Arc<dyn ItemQueue<Sequenced<Heavy>>> =
            Arc::new(CountBoundedQueue::<Sequenced<Heavy>>::new(4));
        let stage = Arc::new(ReorderStage::<Heavy>::new(q));
        stage.set_max_overflow_bytes(1); // 1 byte ≪ any item
        let upstream = Arc::new(AtomicU64::new(0));

        let deadline = std::time::Instant::now() + std::time::Duration::from_secs(30);
        let producers: Vec<_> = (0..n_threads)
            .map(|t| {
                let (s, up) = (Arc::clone(&stage), Arc::clone(&upstream));
                thread::spawn(move || {
                    loop {
                        assert!(std::time::Instant::now() < deadline, "producer {t} wedged");
                        if s.admission().is_over() {
                            thread::yield_now(); // gated: no new work
                            continue;
                        }
                        let ord = up.fetch_add(1, Ordering::SeqCst);
                        if ord >= total {
                            return;
                        }
                        for _ in 0..(ord % 7) * (t as u64 + 1) {
                            thread::yield_now(); // out-of-order finish
                        }
                        s.try_push(ord, Heavy(usize::try_from(ord).unwrap())).unwrap();
                    }
                })
            })
            .collect();

        let total_items = usize::try_from(total).unwrap();
        let mut out: Vec<usize> = Vec::with_capacity(total_items);
        while out.len() < total_items {
            assert!(
                std::time::Instant::now() < deadline,
                "concurrent reorder drain did not complete within 30s ({} of {total} drained) — \
                 likely a deadlock/livelock regression",
                out.len(),
            );
            match stage.try_pop_in_order() {
                Some(Heavy(v)) => out.push(v),
                None => thread::yield_now(),
            }
        }
        for p in producers {
            while !p.is_finished() {
                assert!(std::time::Instant::now() < deadline, "a producer did not finish in 30s");
                thread::yield_now();
            }
            p.join().unwrap();
        }
        assert_eq!(out, (0..total_items).collect::<Vec<_>>(), "all in serial order, none lost");
    }

    #[test]
    fn drained_propagates() {
        let s = make_stage(4);
        s.try_push(0, 0).unwrap();
        s.try_push(1, 1).unwrap();
        s.mark_drained();
        // Not drained while items remain (need at least one pop to hydrate
        // the buffer/transport visibility test).
        assert!(!s.is_drained());
        let _ = s.try_pop_in_order().unwrap();
        let _ = s.try_pop_in_order().unwrap();
        assert!(s.is_drained());
    }

    /// `is_empty` means "nothing poppable now": an out-of-order item buffered
    /// behind a missing ordinal is empty, a ready next ordinal (in transport or
    /// in the buffer) is not.
    #[test]
    fn is_empty_tracks_whether_an_in_order_item_is_ready() {
        let s = make_stage(4);
        assert!(s.is_empty(), "fresh stage is empty");
        s.try_push(1, 100).unwrap();
        assert!(!s.is_empty(), "an item in transport is not provably blocked yet");
        assert_eq!(s.try_pop_in_order(), None, "ordinal 0 is missing");
        assert!(s.is_empty(), "ordinal 1 buffered behind 0 is not poppable");
        s.try_push(0, 0).unwrap();
        assert!(!s.is_empty());
        assert_eq!(s.try_pop_in_order(), Some(0));
        assert!(!s.is_empty(), "ordinal 1 is now the next serial and buffered");
        assert_eq!(s.try_pop_in_order(), Some(100));
        assert!(s.is_empty());
    }

    /// Replaces `backpressure_applies_after_next_serial_buffered`: with the
    /// head buffered and the count-bounded transport full, a further push is
    /// accepted (into the stash) and the gate is over instead.
    #[test]
    fn a_count_edge_past_capacity_accepts_and_closes_the_gate() {
        let q: Arc<dyn ItemQueue<Sequenced<u32>>> = Arc::new(CountBoundedQueue::new(2));
        let s = ReorderStage::with_admission(q, EdgeBound::Count(2), CEILING_UNBOUNDED);
        s.try_push(1, 100).unwrap();
        assert_eq!(s.try_pop_in_order(), None); // drains transport into the stash
        s.try_push(0, 0).unwrap();
        assert_eq!(s.try_pop_in_order(), Some(0));
        // The stash holds next_serial = 1; one item queued.
        assert!(!s.admission().is_over(), "1 < 2");
        s.try_push(2, 200).unwrap();
        assert!(s.admission().is_over(), "2 items at capacity 2");
        s.try_push(3, 300).unwrap();
        assert!(s.try_push(4, 400).is_ok(), "past the bound: accepted");
        assert_eq!(s.admission().queued_items(), 4);
        let drained: Vec<_> = std::iter::from_fn(|| s.try_pop_in_order()).collect();
        assert_eq!(drained, vec![100, 200, 300, 400]);
    }

    /// Replaces `stash_cap_rejection_is_a_timed_hold`: on a transport with a
    /// hold clock and no holder set (an untracked edge under
    /// `--pipeline-stats`), pushes past the stash ceiling are accepted, so
    /// they book no hold and mark nothing. (Admission holds are counted by the
    /// gate; see `ordered_admission`.)
    #[test]
    fn a_push_past_the_ceiling_books_no_transport_hold() {
        use crate::runtime::stats::PipelineStats;
        use crate::runtime::wake_slot::HoldClock;
        use crate::topology::StepIdx;

        let stats = Arc::new(PipelineStats::new(vec!["P", "C"]));
        let transport = Arc::new(ByteBoundedQueue::<Sequenced<Sized8>>::new(1));
        transport.enable_tracking(
            EdgeTracking {
                clock: Some(HoldClock::per_thread(StepIdx(0), Arc::clone(&stats), 4)),
                holders: None,
            },
            SEALED,
        );
        let stage =
            ReorderStage::with_admission(Arc::clone(&transport) as _, EdgeBound::Unbounded, 8);
        let _slot = SlotGuard::enter(2);
        let _ = crate::runtime::wake_slot::take_rejected();
        for ordinal in [1, 2, 3, 0] {
            stage.try_push(ordinal, Sized8(ordinal)).unwrap();
        }
        assert!(!crate::runtime::wake_slot::rejected_pending(), "no hold marked");
        let drained: Vec<_> = std::iter::from_fn(|| stage.try_pop_in_order()).collect();
        assert_eq!(drained, [Sized8(0), Sized8(1), Sized8(2), Sized8(3)]);
        stage.try_push(4, Sized8(4)).unwrap();
        let s = stats.snapshot().steps[0].1;
        assert_eq!((s.holds, s.held_retries), (0, 0), "no hold booked");
    }

    /// Replaces `stash_cap_rejection_records_the_holder`: the turned-away
    /// producer is recorded by the gate (whose release is the consumer's
    /// in-order pop), never on the transport, which sees only accepted pushes.
    #[test]
    fn the_gate_records_the_turned_away_producer_not_the_transport() {
        let transport = Arc::new(ByteBoundedQueue::<Sequenced<Sized8>>::new(1));
        transport.enable_tracking(
            EdgeTracking { clock: None, holders: Some(HolderSet::new(4)) },
            SEALED,
        );
        let stage =
            ReorderStage::with_admission(Arc::clone(&transport) as _, EdgeBound::Unbounded, 8);
        stage.admission().bind(4, Arc::new(|_| {}));
        let _slot = SlotGuard::enter(3);
        let _ = crate::runtime::wake_slot::take_rejected();
        for ordinal in 1..=3 {
            stage.try_push(ordinal, Sized8(ordinal)).unwrap();
        }
        assert_eq!(transport.take_holders(&mut |_| {}, SEALED), 0, "the transport records nothing");
        assert!(!crate::runtime::wake_slot::rejected_pending(), "the pushes mark nothing");
        assert!(!stage.admission().admits(), "the stash is at its ceiling");
        assert!(stage.admission().is_recorded(Some(3)), "the gate recorded slot 3");
        assert!(crate::runtime::wake_slot::take_rejected(), "the refusal marks the thread");
        let _ = crate::runtime::wake_slot::take_gate_held();
        crate::ordered_admission::clear_gate_holds();
    }

    /// A one-item tracked transport (holder set and hold clock) behind an
    /// unbounded-stash reorder stage, and the stats the clock books into.
    fn stash_fixture() -> (
        Arc<crate::queues::ByteBoundedQueue<Sequenced<Sized8>>>,
        ReorderStage<Sized8>,
        Arc<crate::runtime::stats::PipelineStats>,
    ) {
        use crate::queues::{BoundedQueueHandle, ByteBoundedQueue, EdgeTracking};
        use crate::runtime::stats::PipelineStats;
        use crate::runtime::wake_slot::{HoldClock, HolderSet};
        use crate::topology::StepIdx;

        let stats = Arc::new(PipelineStats::new(vec!["Par"]));
        let transport = Arc::new(ByteBoundedQueue::<Sequenced<Sized8>>::new(8));
        transport.enable_tracking(
            EdgeTracking {
                clock: Some(HoldClock::per_thread(StepIdx(0), Arc::clone(&stats), 2)),
                holders: Some(HolderSet::new(2)),
            },
            SEALED,
        );
        let stage = ReorderStage::new(Arc::clone(&transport) as _);
        (transport, stage, stats)
    }

    /// A must-accept push stashed because the transport is full counts as a
    /// push on the transport and leaves no hold behind on the producer: no
    /// rejected flag, no holder bit, and no hold booked by a later push.
    #[test]
    fn stashed_must_accept_push_counts_as_a_push_and_records_no_hold() {
        use crate::queues::BoundedQueueHandle;
        use crate::runtime::wake_slot::{SlotGuard, take_rejected};

        let _slot = SlotGuard::enter(1);
        let (transport, stage, stats) = stash_fixture();
        stage.try_push(1, Sized8(1)).unwrap(); // out of order: fills the transport
        let _ = take_rejected(); // clear any prior flag
        let before = transport.pushed_total(SEALED);
        stage.try_push(0, Sized8(0)).unwrap(); // next_serial; transport full → stashed
        assert_eq!(transport.pushed_total(SEALED), before + 1, "the stash insert is a push");
        assert!(!take_rejected(), "the producer does not hold anything");
        assert_eq!(transport.take_holders_for_test(), 0, "no holder bit recorded");
        // A later real push by this thread closes no hold.
        let _ = transport.try_pop();
        stage.try_push(2, Sized8(2)).unwrap();
        assert_eq!(stats.snapshot().steps[0].1.holds, 0, "no phantom hold booked");
    }
}

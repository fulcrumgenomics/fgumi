//! Admission control for ordered edges, with a publication compatibility path
//! for producers whose new-work boundary cannot be inferred from an input pop.
//!
//! ## The contract
//!
//! A unary producer's ordered edge (a [`ReorderStage`](crate::reorder::ReorderStage)
//! over its transport) accepts every push. A push the transport refuses lands in the
//! stage's stash instead; nothing a producer has finished is ever handed back
//! to it. The edge's bound is applied one step earlier: while the edge is over
//! its bound, its producer's input pops return nothing
//! (`BranchInputHandle::pop` and `is_empty` consult the gates of the step that
//! owns the handle), so the producer starts no new work for it. The consumer's
//! in-order pop that brings the edge back under its bound wakes the producers
//! it turned away. Sources, multi-input merges and fan-outs whose branches
//! rejoin instead retain bounded, head-aware publication retries; their input
//! pops are not gated. Generic sources expose no new-work boundary, a merge's
//! independent inputs do not establish which one will produce the next output
//! ordinal, and a rejoining fan-out must keep taking input for one branch while
//! another is full (see *Multi-output steps* below).
//!
//! Before this contract an ordered edge refused non-head pushes once its stash
//! reached a cap, and the refused item waited in the producer's private held
//! slot. A `Parallel` clone holding such an item went on to other work; when
//! the item became the next ordinal the consumer starved until that clone
//! came back to flush it (head-of-line blocking). Gating the pop instead
//! leaves every finished item reachable by the consumer.
//!
//! ## The bound
//!
//! With `bytes` the edge's queued bytes (transport plus stash), `items` its
//! queued items (pushed and not yet popped in order), `limit` the transport's
//! byte limit (the step's declared bound after the budget pass, moved by the
//! rebalancer), `floor` the item floor and `ceiling` the byte ceiling, a
//! byte-bounded edge is *over* when (`slots` is the 1024-slot transport capacity)
//!
//! ```text
//! items > 0 && (items >= max(slots, floor) || bytes >= ceiling
//!               || (bytes >= limit && items >= floor))
//! ```
//!
//! - the declared `limit` is the normal operating bound;
//! - an independent item ceiling, at least the transport's slot capacity,
//!   bounds retained entries even when their payload reports zero heap bytes;
//! - the item floor (4 × worker threads, set by `Pipeline::run`) lets the
//!   producer take new input past the byte limit while the total queued item
//!   count is below that floor, subject to the ceiling. This lets a chain of
//!   heavy items (one position group can be 100 MiB) keep workers busy instead
//!   of serialising on one item at a time;
//! - the `ceiling` caps that growth: with a queue budget (`--max-memory`) a
//!   budgeted edge gets min(share, 256 MiB), where `share` is `total / budgeted
//!   edges`, floored at 1 MiB. A fixed-limit edge gets its declared limit.
//!   Without a budget the ceiling is
//!   [`DEFAULT_REORDER_OVERFLOW_BYTES`](crate::reorder::DEFAULT_REORDER_OVERFLOW_BYTES)
//!   (unbounded for a stage built with `ReorderStage::new`).
//!
//! A count-bounded edge is over at `items >= capacity`. An unbounded transport
//! adds no byte or count bound of its own, but the edge is still over at
//! `items >= max(slots, floor)` (so zero-heap items cannot grow the reorder map
//! with the stream while a slow clone holds the head) or at the stash ceiling. The bound
//! is checked at admission. Work already admitted is not
//! bounded by it: each in-flight item may still add its outputs, and a single
//! item larger than the bound is admitted whole.
//!
//! ## Wake protocol
//!
//! A refused pop records the calling thread's wake slot in the gate's
//! `HolderSet`, fences (`SeqCst`) and re-checks the bound; it admits if the
//! bound cleared, else marks the thread as holding (`wake_slot::note_held`),
//! which sends its idle to a timer park that a direct `unpark` reaches. The
//! consumer's in-order pop lowers the counters, fences (`SeqCst`) and, if the
//! edge is no longer over, claims every recorded slot and delivers each
//! through the run's waker (`WakePlan::deliver_holder`). Of the two fences one
//! runs second and sees the other side's write, so either the producer's
//! re-check sees the pop or the pop's claim sees the record. A pop that leaves
//! the edge over claims nothing: the bound can only clear through a later pop
//! (or a limit raise, which runs the same release), and that one claims. The
//! rebalancer's limit raise calls [`OrderedAdmission::release`] the same way.
//! `tests/loom_gate.rs` model-checks the record → fence → re-check against
//! pop → fence → claim, and the claim against the waker.
//!
//! A wake lost to a broken protocol would degrade into the holder's timer
//! park (up to 50 ms per hold) with no other symptom. Each holder therefore
//! audits its holds when its park returns: a gate that is open while the
//! holder's record is still unclaimed is a suspect (the pop that cleared the
//! bound would have claimed it, unless that pop is still between its counter
//! update and its claim). The holder does not wait to find out: it re-checks
//! the suspect at its next audit and counts a missed wake only if the gate is
//! still open with the record unclaimed. The count is per edge and is logged
//! with `--pipeline-stats`.
//!
//! Compatibility publication refusals are recorded under the reorder mutex.
//! Cursor advancement takes that same mutex and then releases those holders
//! even if occupancy is still over: a refused item may have become the head.
//! These records do not use the input-gate occupancy audit. The compatibility
//! stash has a finite entry allowance (at least 1024 entries, adjusted for the
//! count capacity or item floor), as well as its byte ceiling; the current head
//! always bypasses both. Transport room remains usable while a head is buffered.
//!
//! ## Liveness
//!
//! On input-gated edges no completed push is refused; liveness therefore
//! depends on starting the head-producing work. Publication edges instead
//! always accept the current head, subject to the compatibility precondition
//! below. Each case:
//!
//! - **Who has gated input.** Unary non-source producers with ordered outputs.
//!   Ordinary single-producer kinds collapse their declared ordering to a
//!   direct edge (`effective_branch_orderings`). Parallel sources, opaque
//!   multi-input merges and fan-outs whose branches reach a common downstream
//!   step use publication compatibility instead of input gating.
//!   As before, such a merge must be able to produce its missing head
//!   independently of a refused later output; arbitrary lookahead cannot be
//!   both bounded and guaranteed to find an unknown head by a generic runtime.
//! - **Where the head is.** A chain that declares `ByItemOrdinal` keeps every
//!   edge upstream of the producer ordered, so a producer pops its input in
//!   ordinal order (the chain-construction rule documented on
//!   `effective_branch_orderings`; `pestat` releases cohorts in order for
//!   exactly this reason). The producer that will emit the head therefore
//!   popped its input before any producer of a later ordinal. If the edge is
//!   over, it is non-empty, so a later ordinal was emitted, so the head's input
//!   was already popped: the head is queued (the consumer can pop it) or in
//!   flight in a clone, which finishes and pushes it unrefused. A
//!   `ByOrdinal` edge allocates its ordinal at the push, so the head is either
//!   being pushed or no item is queued and the edge is not over.
//! - **Steps holding popped items across dispatches.** The gate stops only
//!   *new* pops. A dispatch that continues an item it already holds (a held
//!   output flush, a fan-out job's next slice) runs as before, and its ordered
//!   pushes are accepted. The rule this needs from a step: a `Parallel` step
//!   must not need a further pop to complete an item it has already started
//!   (an N:1 accumulation across dispatches would also break the in-order
//!   argument above).
//! - **Multi-output steps.** Gating a step's pops gates every output branch:
//!   one over branch stops production for all of them. This can only block
//!   another branch's consumer if that consumer needs the gated branch to
//!   drain first, i.e. if the branches rejoin at one multi-input step (a
//!   diamond). Context building detects that (two branches reaching a common
//!   downstream step) and gives such a producer publication retries instead,
//!   so it keeps taking input while one branch is full, up to that branch's
//!   bounded publication allowance. No production chain has a diamond: the
//!   multi-output steps' side branches (`Process2`/`Process3` rejects, the sort
//!   merge's job edge) end at their own sinks, and zipper's two inputs come
//!   from separate sources.
//! - **Shared / Exclusive / Detached entries.** The gate lives in the input
//!   handle, so it applies wherever the step runs: a `Serial` step under its
//!   try-lock, an `Exclusive` owner, a step hosted on a detached driver (which
//!   runs the same `run_worker_loop`). A refused thread is recorded by its own
//!   wake slot (a driver's is `n_threads + d`); a thread with no slot is the
//!   anonymous bit, whose wake is a broadcast. A producer and consumer on one
//!   thread need no wake: the thread's own pass runs the consumer.
//! - **Fused runtime.** The one-thread fused path builds direct transports
//!   with no reorder stages (`build_chain_contexts_fused`), so it has no gates.
//! - **Drain and shutdown.** The gate never affects `is_drained`. A gated
//!   producer is not finished while its input holds items; it resumes when the
//!   consumer drains its output. Cancel and error set the signal, which
//!   unparks every registered thread (`WakePlan::unpark_all`); the loops then
//!   exit on `is_done` without consulting any gate.
//! - **A consumer that stops.** If a consumer stops popping without
//!   finishing, its producer waits, as it waited on refusals before; the
//!   deadlock monitor reports it.

use std::sync::{Arc, OnceLock};

#[cfg(loom)]
use loom::sync::atomic::{AtomicBool, AtomicU64, Ordering, fence};
#[cfg(not(loom))]
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering, fence};

use crate::admission::CapWaker;
use crate::queues::BoundedQueueHandle;
use crate::runtime::wake_slot::HolderSet;

/// Per-worker item floor for an ordered byte-bounded edge. `Pipeline::run`
/// multiplies this by the worker thread count. Below that total queued item
/// count, the producer may take new input past the byte limit, subject to the
/// byte ceiling.
pub const ADMISSION_ITEMS_PER_THREAD: u64 = 4;

/// Unbounded sentinel for the byte ceiling.
pub(crate) const CEILING_UNBOUNDED: u64 = u64::MAX;

/// What an ordered edge's bound counts.
pub(crate) enum EdgeBound {
    /// A byte-bounded transport: its live occupancy and limit are read from the
    /// queue's own handle (so the rebalancer's moves apply at once).
    Bytes(Arc<dyn BoundedQueueHandle>),
    /// A count-bounded transport: at most `capacity` queued items.
    Count(u64),
    /// An unbounded transport: over only at the item ceiling or the stash's
    /// byte ceiling.
    Unbounded,
}

/// The admission gate of one ordered edge. Owned by its `ReorderStage`, which
/// keeps the counters; consulted by the input handles of the edge's producer
/// step. See the [module docs](self).
pub struct OrderedAdmission {
    bound: EdgeBound,
    /// Sources and opaque multi-input merges retain bounded publication retries.
    publication: AtomicBool,
    /// Items pushed and not yet popped in order (transport plus stash).
    items: AtomicU64,
    /// Bytes in the stage's stash (the transport counts its own).
    stash_bytes: AtomicU64,
    /// The item floor: below it a byte-bounded edge admits up to its ceiling.
    floor: AtomicU64,
    /// The byte ceiling: at or above it a byte-bounded edge is over whatever
    /// the floor says.
    ceiling: AtomicU64,
    /// Threads turned away while the edge was over, installed by
    /// [`Self::bind`]. Unbound (tests that build contexts by hand) the gate
    /// still applies, and a turned-away thread relies on its timer park.
    holders: OnceLock<HolderSet>,
    /// Delivers a claimed record (`WakePlan::deliver_holder`).
    waker: OnceLock<CapWaker>,
    /// Pops turned away whose record set a fresh bit.
    holds: AtomicU64,
    /// Records claimed and delivered by a release.
    wakes: AtomicU64,
    /// Holds found open with their record unclaimed when the holder's park
    /// returned (see [`audit_after_park`]).
    missed: AtomicU64,
}

impl std::fmt::Debug for OrderedAdmission {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OrderedAdmission")
            .field("items", &self.items.load(Ordering::Relaxed))
            .field("stash_bytes", &self.stash_bytes.load(Ordering::Relaxed))
            .field("floor", &self.floor.load(Ordering::Relaxed))
            .field("ceiling", &self.ceiling.load(Ordering::Relaxed))
            .finish_non_exhaustive()
    }
}

/// Per-edge admission counters, for `--pipeline-stats`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AdmissionCounts {
    /// Pops turned away that recorded a fresh wake.
    pub holds: u64,
    /// Turned-away threads a release woke.
    pub wakes: u64,
    /// Holds whose wake was missed (expected 0).
    pub missed_wakes: u64,
}

impl OrderedAdmission {
    pub(crate) fn new(bound: EdgeBound, ceiling: u64) -> Self {
        Self {
            bound,
            publication: AtomicBool::new(false),
            items: AtomicU64::new(0),
            stash_bytes: AtomicU64::new(0),
            floor: AtomicU64::new(0),
            ceiling: AtomicU64::new(ceiling),
            holders: OnceLock::new(),
            waker: OnceLock::new(),
            holds: AtomicU64::new(0),
            wakes: AtomicU64::new(0),
            missed: AtomicU64::new(0),
        }
    }

    /// Select publication retries before workers start: no input boundary is
    /// available for sources or standalone stages, independent merge inputs have
    /// no global order, and a fan-out whose branches rejoin must keep taking input.
    pub(crate) fn use_publication_backpressure(&self) {
        self.publication.store(true, Ordering::Relaxed);
    }

    /// Whether this edge uses bounded publication retries instead of input gating.
    pub(crate) fn uses_publication_backpressure(&self) -> bool {
        self.publication.load(Ordering::Relaxed)
    }

    /// The compatibility stash retains a finite entry allowance even for items
    /// whose heap size is zero. Transport capacity remains a separate allowance.
    pub(crate) fn publication_stash_full(&self, items: usize, bytes: u64) -> bool {
        let slots = crate::queues::BYTE_BOUNDED_QUEUE_SLOT_CAPACITY as u64;
        let item_limit = match self.bound {
            EdgeBound::Count(capacity) => capacity.max(slots),
            _ => self.floor.load(Ordering::Relaxed).max(slots),
        };
        bytes >= self.ceiling.load(Ordering::Relaxed) || items as u64 >= item_limit
    }

    /// Record a publication refusal while the reorder lock is held. Cursor
    /// advancement takes that same lock and releases these records afterwards.
    pub(crate) fn note_publication_refusal(&self) {
        if let Some(holders) = self.holders.get() {
            let (fresh, _) =
                holders.latch_slot_reporting(crate::runtime::wake_slot::current_slot(), || false);
            if fresh {
                self.holds.fetch_add(1, Ordering::Relaxed);
            }
        }
        // Publication holds do not use the input-gate audit: a cursor change
        // can release them even while the admission occupancy is still over.
        crate::runtime::wake_slot::note_held();
    }

    /// A count-bounded gate, for the loom model (`tests/loom_gate.rs`), which
    /// drives the record → fence → re-check against pop → fence → claim with
    /// loom's atomics.
    #[cfg(loom)]
    #[doc(hidden)]
    #[must_use]
    pub fn count_bounded_for_test(capacity: u64) -> Self {
        Self::new(EdgeBound::Count(capacity), CEILING_UNBOUNDED)
    }

    /// Install the run's holder set (`n_slots` wake slots) and the waker that
    /// delivers a claimed record. Called once by `Pipeline::run` before any
    /// worker starts; a second call is ignored.
    pub fn bind(&self, n_slots: usize, waker: CapWaker) {
        let _ = self.holders.set(HolderSet::new(n_slots));
        let _ = self.waker.set(waker);
    }

    /// Set the item floor (`ADMISSION_ITEMS_PER_THREAD` × worker threads).
    pub(crate) fn set_item_floor(&self, items: u64) {
        self.floor.store(items, Ordering::Relaxed);
    }

    /// Set the byte ceiling (`u64::MAX`: none).
    pub fn set_byte_ceiling(&self, bytes: u64) {
        self.ceiling.store(bytes, Ordering::Relaxed);
    }

    /// The byte ceiling (`u64::MAX`: none).
    #[must_use]
    pub fn byte_ceiling(&self) -> u64 {
        self.ceiling.load(Ordering::Relaxed)
    }

    /// The item floor.
    #[must_use]
    pub fn item_floor(&self) -> u64 {
        self.floor.load(Ordering::Relaxed)
    }

    /// Items queued on the edge.
    #[must_use]
    pub fn queued_items(&self) -> u64 {
        self.items.load(Ordering::Relaxed)
    }

    /// This edge's admission counters.
    #[must_use]
    pub fn counts(&self) -> AdmissionCounts {
        AdmissionCounts {
            holds: self.holds.load(Ordering::Relaxed),
            wakes: self.wakes.load(Ordering::Relaxed),
            missed_wakes: self.missed.load(Ordering::Relaxed),
        }
    }

    /// An item was accepted onto the edge. Called *before* the item becomes
    /// poppable, so the in-order pop's decrement can never run first.
    #[inline]
    pub(crate) fn note_push(&self) {
        self.items.fetch_add(1, Ordering::Relaxed);
    }

    /// An item left the edge in order. The caller then runs [`Self::release`].
    #[inline]
    pub(crate) fn note_pop(&self) {
        self.items.fetch_sub(1, Ordering::Relaxed);
    }

    /// The stash now holds `bytes` (stored under the stage's lock).
    #[inline]
    pub(crate) fn set_stash_bytes(&self, bytes: u64) {
        // Writers hold the stage lock; empty polls need not rewrite the same
        // cache line that producer admission checks read.
        if self.stash_bytes.load(Ordering::Relaxed) != bytes {
            self.stash_bytes.store(bytes, Ordering::Relaxed);
        }
    }

    /// Simulated pop for the loom model: [`Self::note_pop`] then
    /// [`Self::release`].
    #[cfg(loom)]
    #[doc(hidden)]
    pub fn pop_for_test(&self) {
        self.note_pop();
        self.release();
    }

    /// Simulated push for the loom model.
    #[cfg(loom)]
    #[doc(hidden)]
    pub fn push_for_test(&self) {
        self.note_push();
    }

    /// Whether the edge is over its bound (lock-free; `Relaxed` loads).
    #[must_use]
    pub fn is_over(&self) -> bool {
        let items = self.items.load(Ordering::Relaxed);
        if items == 0 {
            return false;
        }
        let stash = self.stash_bytes.load(Ordering::Relaxed);
        let ceiling = self.ceiling.load(Ordering::Relaxed);
        let floor = self.floor.load(Ordering::Relaxed);
        // Bounds retained entries even when their payload reports zero heap bytes.
        let item_ceiling = (crate::queues::BYTE_BOUNDED_QUEUE_SLOT_CAPACITY as u64).max(floor);
        match &self.bound {
            EdgeBound::Bytes(transport) => {
                let bytes = transport.current_bytes().saturating_add(stash);
                items >= item_ceiling
                    || bytes >= ceiling
                    || (bytes >= transport.limit_bytes() && items >= floor)
            }
            EdgeBound::Count(capacity) => items >= *capacity || stash >= ceiling,
            EdgeBound::Unbounded => items >= item_ceiling || stash >= ceiling,
        }
    }

    /// Whether the calling thread may take new work for this edge's producer.
    /// Over the bound: record the thread (its wake slot), fence, re-check;
    /// still over, mark the thread as holding and refuse.
    #[inline]
    pub(crate) fn admits(self: &Arc<Self>) -> bool {
        if !self.is_over() {
            return true;
        }
        self.admits_slot(crate::runtime::wake_slot::current_slot())
    }

    /// [`Self::admits`] for an explicit slot, for the loom model and tests,
    /// whose threads never enter a pipeline slot.
    #[cfg(any(test, loom))]
    #[doc(hidden)]
    pub fn admits_as(self: &Arc<Self>, slot: usize) -> bool {
        !self.is_over() || self.admits_slot(Some(slot))
    }

    #[cold]
    fn admits_slot(self: &Arc<Self>, slot: Option<usize>) -> bool {
        let Some(holders) = self.holders.get() else {
            // No run bound this gate: nothing can wake a record, so record none.
            crate::runtime::wake_slot::note_held();
            return false;
        };
        let (fresh, open) = holders.latch_slot_reporting(slot, || !self.is_over());
        if open {
            return true;
        }
        if fresh {
            self.holds.fetch_add(1, Ordering::Relaxed);
        }
        crate::runtime::wake_slot::note_held();
        #[cfg(test)]
        crate::runtime::wake_slot::note_gate_held();
        #[cfg(not(loom))]
        note_gate_hold(self);
        false
    }

    /// After an in-order pop or limit raise, fence and release input holders
    /// only when occupancy permits new work. Publication holders always wake:
    /// cursor advancement can make a refused item the head while still over.
    #[inline]
    pub fn release(&self) {
        let Some(holders) = self.holders.get() else { return };
        fence(Ordering::SeqCst);
        if holders.is_empty() || (!self.uses_publication_backpressure() && self.is_over()) {
            return;
        }
        let waker = self.waker.get();
        let n = holders.take(&mut |slot| {
            if let Some(w) = waker {
                w((!holders.is_anonymous(slot)).then_some(slot));
            }
        });
        self.wakes.fetch_add(n as u64, Ordering::Relaxed);
    }

    /// Whether `slot`'s record is still unclaimed (tests and the audit).
    pub(crate) fn is_recorded(&self, slot: Option<usize>) -> bool {
        self.holders.get().is_some_and(|h| h.is_set(slot))
    }
}

#[cfg(not(loom))]
thread_local! {
    /// The gates this thread was turned away by since its last park.
    static HELD_GATES: std::cell::RefCell<Vec<Arc<OrderedAdmission>>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

/// Remember a gate this thread was turned away by, for [`audit_after_park`].
#[cfg(not(loom))]
fn note_gate_hold(gate: &Arc<OrderedAdmission>) {
    HELD_GATES.with(|g| {
        let mut g = g.borrow_mut();
        if !g.iter().any(|x| Arc::ptr_eq(x, gate)) {
            g.push(Arc::clone(gate));
        }
    });
}

/// Forget the gates this thread was turned away by (a new loop iteration).
#[cfg(not(loom))]
pub(crate) fn clear_gate_holds() {
    HELD_GATES.with(|g| g.borrow_mut().clear());
}

#[cfg(not(loom))]
thread_local! {
    /// Gates the previous audit found open with this thread's record unclaimed,
    /// re-checked by the next audit.
    static SUSPECT_GATES: std::cell::RefCell<Vec<Arc<OrderedAdmission>>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

/// After a timer park: for each gate this thread was turned away by, an open
/// gate whose record of this thread is still unclaimed is a suspected missed
/// wake (the pop that cleared the bound claims every record). A consumer
/// between its counter update and its claim looks the same for an instant, so
/// a suspect is not counted at once and the worker does not wait on it: it is
/// kept and re-checked at this thread's next audit, by which time a release
/// in progress has claimed the record. A suspect still open and unclaimed then
/// counts as a missed wake, unless the gate turned this thread away again in
/// between (a fresh record, which is a new suspect instead). Returns the misses
/// confirmed by this audit.
#[cfg(not(loom))]
pub(crate) fn audit_after_park() -> u64 {
    let gates: Vec<Arc<OrderedAdmission>> =
        HELD_GATES.with(|g| std::mem::take(&mut *g.borrow_mut()));
    let pending: Vec<Arc<OrderedAdmission>> =
        SUSPECT_GATES.with(|g| std::mem::take(&mut *g.borrow_mut()));
    if gates.is_empty() && pending.is_empty() {
        return 0;
    }
    let slot = crate::runtime::wake_slot::current_slot();
    let suspect = |g: &OrderedAdmission| !g.is_over() && g.is_recorded(slot);
    let mut missed = 0;
    // A pending gate that turned this thread away again since the last audit has
    // a fresh record, which a release may be claiming right now: it is a new
    // suspect, not a confirmation.
    let held_again = |g: &Arc<OrderedAdmission>| gates.iter().any(|h| Arc::ptr_eq(h, g));
    for g in pending.iter().filter(|g| !held_again(g) && suspect(g)) {
        g.missed.fetch_add(1, Ordering::Relaxed);
        log::debug!("ordered-edge admission: a holder's wake was missed ({g:?})");
        missed += 1;
    }
    let fresh: Vec<Arc<OrderedAdmission>> = gates.into_iter().filter(|g| suspect(g)).collect();
    if !fresh.is_empty() {
        SUSPECT_GATES.with(|g| *g.borrow_mut() = fresh);
    }
    missed
}

/// Under loom no gate is remembered (`admits_slot` skips the list), so the
/// worker loop's clear is a no-op.
#[cfg(loom)]
pub(crate) fn clear_gate_holds() {}

/// Under loom no gate is remembered, so the audit finds nothing.
#[cfg(loom)]
pub(crate) fn audit_after_park() -> u64 {
    0
}

/// Take this thread's pending suspects (tests start and end clean).
#[cfg(test)]
fn take_pending_suspects_for_test() -> usize {
    SUSPECT_GATES.with(|g| std::mem::take(&mut *g.borrow_mut()).len())
}

#[cfg(test)]
fn held_gates_for_test() -> usize {
    HELD_GATES.with(|g| g.borrow().len())
}

#[cfg(test)]
mod tests {
    use std::sync::Mutex;

    use rstest::rstest;

    use super::*;
    use crate::item::HeapSize;
    use crate::queues::{ByteBoundedQueue, CountBoundedQueue, ItemQueue, UnboundedQueue};
    use crate::reorder::{ReorderStage, Sequenced};
    use crate::runtime::wake_slot::{SlotGuard, take_gate_held, take_rejected};

    /// When the missed-wake audit test lets the consumer claim the record.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    enum Release {
        BeforeFirstAudit,
        BetweenAudits,
        Never,
    }

    /// An item of `.0` heap bytes with an inline identity in `.1`.
    #[derive(Debug, PartialEq)]
    struct Sized(usize, u64);
    impl HeapSize for Sized {
        fn heap_size(&self) -> usize {
            self.0
        }
    }

    /// Which transport an ordered edge sits on.
    #[derive(Clone, Copy, Debug)]
    enum Shape {
        /// Byte-bounded at this limit.
        Bytes(u64),
        /// Count-bounded at this capacity.
        Count(usize),
        Unbounded,
    }

    /// An ordered edge of `shape` with the given floor and ceiling, built the
    /// way `handles::ordered_branch` builds it (the gate reads the transport).
    fn edge(shape: Shape, floor: u64, ceiling: u64) -> ReorderStage<Sized> {
        let stage = match shape {
            Shape::Bytes(limit) => {
                let q = Arc::new(ByteBoundedQueue::<Sequenced<Sized>>::new(limit));
                let bound = EdgeBound::Bytes(Arc::clone(&q) as Arc<dyn BoundedQueueHandle>);
                ReorderStage::with_admission(q as Arc<dyn ItemQueue<_>>, bound, ceiling)
            }
            Shape::Count(capacity) => {
                let q = Arc::new(CountBoundedQueue::<Sequenced<Sized>>::new(capacity));
                ReorderStage::with_admission(q, EdgeBound::Count(capacity as u64), ceiling)
            }
            Shape::Unbounded => {
                let q = Arc::new(UnboundedQueue::<Sequenced<Sized>>::new());
                ReorderStage::with_admission(q, EdgeBound::Unbounded, ceiling)
            }
        };
        stage.admission().set_item_floor(floor);
        stage
    }

    /// Bind `gate` to a two-slot holder set whose waker records each delivery.
    fn bind_recording(gate: &OrderedAdmission) -> Arc<Mutex<Vec<Option<usize>>>> {
        let woken = Arc::new(Mutex::new(Vec::new()));
        let w = Arc::clone(&woken);
        gate.bind(2, Arc::new(move |slot| w.lock().unwrap().push(slot)));
        woken
    }

    const NO_CEILING: u64 = CEILING_UNBOUNDED;

    /// The bound as a table: push items of `sizes` (ordinals 0.. in order, no
    /// pop) onto an edge of `shape` with item floor `floor` and byte ceiling
    /// `ceiling`, then read whether the edge is over.
    #[rstest]
    #[case::empty_is_never_over(Shape::Bytes(100), 0, 0, &[], false)]
    #[case::below_the_byte_limit(Shape::Bytes(100), 0, NO_CEILING, &[40, 40], false)]
    #[case::at_the_byte_limit_above_the_floor(Shape::Bytes(100), 0, NO_CEILING, &[60, 60], true)]
    #[case::at_the_byte_limit_below_the_floor(Shape::Bytes(100), 3, NO_CEILING, &[60, 60], false)]
    #[case::floor_admits_heavy_items(Shape::Bytes(100), 4, NO_CEILING, &[1000, 1000, 1000], false)]
    #[case::floor_reached_with_heavy_items(
        Shape::Bytes(100),
        3,
        NO_CEILING,
        &[1000, 1000, 1000],
        true
    )]
    #[case::ceiling_binds_below_the_floor(Shape::Bytes(100), 8, 2000, &[1000, 1000], true)]
    #[case::under_the_ceiling_below_the_floor(Shape::Bytes(100), 8, 2001, &[1000, 1000], false)]
    #[case::one_oversized_item_is_admitted_whole(Shape::Bytes(100), 8, 500, &[5000], true)]
    #[case::count_below_capacity(Shape::Count(3), 0, NO_CEILING, &[1, 1], false)]
    #[case::count_at_capacity(Shape::Count(3), 0, NO_CEILING, &[1, 1, 1], true)]
    #[case::count_stash_at_the_ceiling(Shape::Count(1), 0, 16, &[8, 8, 8], true)]
    #[case::unbounded_without_ceiling(Shape::Unbounded, 0, NO_CEILING, &[1000; 8], false)]
    fn the_bound(
        #[case] shape: Shape,
        #[case] floor: u64,
        #[case] ceiling: u64,
        #[case] sizes: &[usize],
        #[case] over: bool,
    ) {
        let stage = edge(shape, floor, ceiling);
        for (ordinal, &size) in sizes.iter().enumerate() {
            stage
                .try_push(ordinal as u64, Sized(size, ordinal as u64))
                .expect("an ordered push is never refused");
        }
        assert_eq!(stage.admission().queued_items(), sizes.len() as u64);
        assert_eq!(stage.admission().is_over(), over);
    }

    /// The unbounded transport's stash counts against the ceiling once the
    /// consumer's drain moves it there (ordinal 0 missing).
    #[test]
    fn an_unbounded_edge_is_over_at_its_ceiling() {
        let stage = edge(Shape::Unbounded, 0, 16);
        for ordinal in 1..=3 {
            stage.try_push(ordinal, Sized(8, ordinal)).unwrap();
        }
        assert!(!stage.admission().is_over(), "in the transport: not counted yet");
        assert_eq!(stage.try_pop_in_order(), None, "0 missing: the drain stashes 1..=3");
        assert!(stage.admission().is_over(), "24 stashed bytes against a 16-byte ceiling");
    }

    /// Every push is accepted however far over its bound the edge is, the head
    /// ordinal included, and the consumer then drains them all in order: the
    /// head can always be admitted.
    #[rstest]
    #[case::bytes(Shape::Bytes(1))]
    #[case::count(Shape::Count(1))]
    #[case::unbounded(Shape::Unbounded)]
    fn admits_the_head_always(#[values(0, 1)] ceiling: u64, #[case] shape: Shape) {
        let _ = take_rejected();
        let stage = edge(shape, 0, ceiling);
        for ordinal in (1..=5).rev() {
            assert!(stage.try_push(ordinal, Sized(8, ordinal)).is_ok(), "ordinal {ordinal}");
        }
        assert!(stage.try_push(0, Sized(8, 0)).is_ok(), "the head, while over");
        assert!(!take_rejected(), "an accepted push marks no hold");
        let drained: Vec<_> = std::iter::from_fn(|| stage.try_pop_in_order()).collect();
        assert_eq!(drained.into_iter().map(|item| item.1).collect::<Vec<_>>(), [0, 1, 2, 3, 4, 5]);
        assert!(!stage.admission().is_over());
    }

    /// A turned-away producer is recorded and woken by the in-order pop that
    /// brings the edge back under its bound, and only by that pop: a pop that
    /// leaves it over claims nothing. Count-bounded at 2, `queued` items in.
    #[rstest]
    #[case::one_pop_clears(2, 1)]
    #[case::two_pops_clear(3, 2)]
    #[case::three_pops_clear(4, 3)]
    fn wakes_on_the_in_order_pop_that_clears_the_bound(
        #[case] queued: u64,
        #[case] pops_to_clear: usize,
    ) {
        let stage = edge(Shape::Count(2), 0, NO_CEILING);
        let gate = Arc::clone(stage.admission());
        let woken = bind_recording(&gate);
        for ordinal in 0..queued {
            stage.try_push(ordinal, Sized(1, ordinal)).unwrap();
        }
        assert!(!gate.admits_as(1), "over: turned away");
        assert!(take_gate_held(), "...and marked as holding");
        assert!(gate.is_recorded(Some(1)));
        for pop in 1..=pops_to_clear {
            assert_eq!(stage.try_pop_in_order(), Some(Sized(1, (pop - 1) as u64)));
            let expected: &[Option<usize>] = if pop == pops_to_clear { &[Some(1)] } else { &[] };
            assert_eq!(woken.lock().unwrap().as_slice(), expected, "after pop {pop}");
        }
        assert!(!gate.is_recorded(Some(1)), "the record was claimed");
        assert_eq!(gate.counts(), AdmissionCounts { holds: 1, wakes: 1, missed_wakes: 0 });
        assert!(gate.admits_as(1), "under: admitted");
    }

    /// A second refusal of an already-recorded thread sets no fresh bit, so it
    /// counts no second hold; one release wakes it once.
    #[test]
    fn a_repeated_refusal_is_one_hold() {
        let stage = edge(Shape::Count(1), 0, NO_CEILING);
        let gate = Arc::clone(stage.admission());
        let woken = bind_recording(&gate);
        stage.try_push(0, Sized(1, 0)).unwrap();
        assert!(!gate.admits_as(0));
        assert!(!gate.admits_as(0));
        assert_eq!(gate.counts().holds, 1);
        let _ = stage.try_pop_in_order();
        assert_eq!(woken.lock().unwrap().as_slice(), &[Some(0)]);
        let _ = take_gate_held();
    }

    /// The record → fence → re-check closes the race with a pop that lands
    /// between the producer's first check and its record: the re-check sees
    /// the edge under and admits, leaving no hold. (Interleavings are covered
    /// by `tests/loom_gate.rs`; this is the sequential corner where the first
    /// check is stale.)
    #[test]
    fn a_recheck_that_finds_the_edge_under_admits() {
        let stage = edge(Shape::Count(1), 0, NO_CEILING);
        let gate = Arc::clone(stage.admission());
        let _woken = bind_recording(&gate);
        stage.try_push(0, Sized(1, 0)).unwrap();
        let _ = stage.try_pop_in_order(); // the pop the stale check missed
        assert!(gate.admits_slot(Some(1)), "the re-check sees the pop");
        assert_eq!(gate.counts().holds, 0, "an admitted re-check is no hold");
        assert!(!take_gate_held());
    }

    /// An unbound gate (a chain built without `Pipeline::run`) still gates; the
    /// turned-away thread is marked as holding (its timer park ends the wait)
    /// and nothing is recorded.
    #[test]
    fn an_unbound_gate_gates_and_records_nothing() {
        let _ = take_rejected();
        let stage = edge(Shape::Count(1), 0, NO_CEILING);
        let gate = Arc::clone(stage.admission());
        stage.try_push(0, Sized(1, 0)).unwrap();
        assert!(!gate.admits_as(1));
        assert!(!gate.is_recorded(Some(1)));
        assert_eq!(gate.counts(), AdmissionCounts::default());
        let _ = take_rejected();
    }

    /// The missed-wake audit: after a park, a gate that is open while this
    /// thread's record is still unclaimed is a suspect, confirmed as a missed
    /// wake only if it is still one at the next park's audit (a consumer between
    /// its counter update and its claim looks the same for an instant). A record
    /// the release claimed, before the first audit or between the two, counts
    /// none. The "missed" case opens the gate by raising its ceiling without the
    /// release a real limit raise runs.
    #[rstest]
    #[case::released_by_the_pop(Release::BeforeFirstAudit, 0)]
    #[case::released_between_audits(Release::BetweenAudits, 0)]
    #[case::opened_without_a_release(Release::Never, 1)]
    fn the_audit_counts_a_missed_wake(#[case] release: Release, #[case] missed: u64) {
        clear_gate_holds();
        let _ = take_pending_suspects_for_test();
        let _slot = SlotGuard::enter(1);
        let stage = edge(Shape::Unbounded, 0, 8);
        let gate = Arc::clone(stage.admission());
        let _woken = bind_recording(&gate);
        stage.try_push(1, Sized(8, 1)).unwrap();
        assert_eq!(stage.try_pop_in_order(), None, "0 missing: 8 bytes stashed");
        assert!(!gate.admits(), "at the ceiling: turned away");
        assert_eq!(held_gates_for_test(), 1, "the hold is remembered for the audit");
        let release_by_pop = || {
            stage.try_push(0, Sized(0, 0)).unwrap();
            let _ = stage.try_pop_in_order();
            let _ = stage.try_pop_in_order();
        };
        match release {
            Release::BeforeFirstAudit => release_by_pop(),
            // Open the gate without claiming: a consumer between its pop's
            // counter update and its claim.
            Release::BetweenAudits | Release::Never => gate.set_byte_ceiling(NO_CEILING),
        }
        assert_eq!(audit_after_park(), 0, "the first audit only records a suspect");
        assert_eq!(gate.counts().missed_wakes, 0);
        assert_eq!(held_gates_for_test(), 0, "the audit consumes the list");
        if release == Release::BetweenAudits {
            gate.release();
        }
        assert_eq!(audit_after_park(), missed, "the next park's audit confirms");
        assert_eq!(gate.counts().missed_wakes, missed);
        assert_eq!(take_pending_suspects_for_test(), 0, "a suspect is re-checked once");
        let _ = take_gate_held();
        let _ = take_rejected();
    }
}

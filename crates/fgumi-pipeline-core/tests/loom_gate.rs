//! Loom model of the ordered-edge admission gate's wake, driving the REAL
//! `OrderedAdmission` (`admits_as`: record → `SeqCst` fence → re-check, and
//! `release`: fence → claim → deliver) against a consumer's in-order pop
//! (`pop_for_test`: the counter decrement `ReorderStage` runs under its lock,
//! then `release`, as the stage runs it after unlocking).
//!
//! Under `--cfg loom` the gate's counters and fence and the `HolderSet` words
//! are loom's, so loom explores the Dekker pair exactly as production runs it.
//! A turned-away producer parks untimed (`loom::thread::park` stands in for
//! the worker's timer park with no timeout), so a lost wake is a loom
//! deadlock. The waker unparks unconditionally: these models check the gate's
//! own record, claim and delivery; `Pipeline::run` binds
//! `WakePlan::deliver_holder`, whose arm/re-poll composition with a timer park
//! is model-checked in `tests/loom_wake.rs`.
//!
//! Negative controls are revert-checks, since the wake is production code with
//! no switch. Each of these makes loom report a deadlock here:
//! - deleting the re-check in `OrderedAdmission::admits_slot` (returning
//!   "refused" after the record without re-reading the bound);
//! - deleting the fence in `OrderedAdmission::release`, or its claim;
//! - deleting the `release` call after the in-order pop.
//!
//! Exploration is preemption-bounded (3), as in `loom_admission`.
//!
//! Run: `RUSTFLAGS="--cfg loom" cargo test -p fgumi-pipeline-core --test loom_gate --release`
#![cfg(loom)]

use fgumi_pipeline_core::ordered_admission::OrderedAdmission;
use loom::sync::Arc;
use loom::thread;

type Gate = std::sync::Arc<OrderedAdmission>;

/// The loom threads registered for each wake slot.
type Handles = Arc<loom::sync::Mutex<[Option<thread::Thread>; 2]>>;

/// A count-bounded gate bound to a two-slot holder set whose waker unparks the
/// loom thread registered for the claimed slot.
fn bound_gate(capacity: u64) -> (Gate, Handles) {
    let gate = std::sync::Arc::new(OrderedAdmission::count_bounded_for_test(capacity));
    let handles: Handles = Arc::new(loom::sync::Mutex::new([None, None]));
    let h = Arc::clone(&handles);
    gate.bind(
        2,
        std::sync::Arc::new(move |slot: Option<usize>| {
            if let Some(t) = slot.and_then(|s| h.lock().unwrap().get(s).cloned().flatten()) {
                t.unpark();
            }
        }),
    );
    (gate, handles)
}

/// A producer in wake slot `slot`: registers its handle, then asks the gate
/// for new work, parking (untimed) after each refusal until a release wakes
/// it.
fn turned_away_producer(gate: &Gate, handles: &Handles, slot: usize) -> thread::JoinHandle<()> {
    let gate = std::sync::Arc::clone(gate);
    let handles = Arc::clone(handles);
    thread::spawn(move || {
        handles.lock().unwrap()[slot] = Some(thread::current());
        while !gate.admits_as(slot) {
            thread::park();
        }
    })
}

fn check(f: impl Fn() + Sync + Send + 'static) {
    let mut builder = loom::model::Builder::new();
    builder.preemption_bound = Some(3);
    builder.check(f);
}

/// The consumer's in-order pop that brings the edge under its bound wakes the
/// producer it turned away: the producer's re-check sees the pop, or the pop's
/// claim sees the producer's record.
#[test]
fn the_in_order_pop_wakes_the_turned_away_producer() {
    check(|| {
        let (gate, handles) = bound_gate(1);
        gate.push_for_test(); // at capacity: over
        let producer = turned_away_producer(&gate, &handles, 0);
        gate.pop_for_test();
        producer.join().unwrap();
        assert_eq!(gate.queued_items(), 0);
    });
}

/// A pop that leaves the edge over claims nothing, and the pop that clears it
/// wakes the producer: the producer is never stranded between the two.
#[test]
fn a_pop_that_leaves_the_edge_over_defers_the_wake_to_the_clearing_pop() {
    check(|| {
        let (gate, handles) = bound_gate(1);
        gate.push_for_test();
        gate.push_for_test(); // two items, capacity 1
        let producer = turned_away_producer(&gate, &handles, 0);
        gate.pop_for_test(); // still over
        gate.pop_for_test(); // clears
        producer.join().unwrap();
    });
}

/// Two producers turned away by one edge are both woken by the one pop that
/// clears it: a release claims every record.
#[test]
fn one_clearing_pop_wakes_every_turned_away_producer() {
    check(|| {
        let (gate, handles) = bound_gate(1);
        gate.push_for_test();
        let a = turned_away_producer(&gate, &handles, 0);
        let b = turned_away_producer(&gate, &handles, 1);
        gate.pop_for_test();
        a.join().unwrap();
        b.join().unwrap();
    });
}

/// A producer racing a push and a pop on another thread: the edge goes over
/// and back under concurrently with the producer's check, and the producer
/// still gets in.
#[test]
fn a_concurrent_push_and_pop_strand_no_producer() {
    check(|| {
        let (gate, handles) = bound_gate(1);
        let consumer = {
            let gate = std::sync::Arc::clone(&gate);
            thread::spawn(move || {
                gate.push_for_test();
                gate.pop_for_test();
            })
        };
        let producer = turned_away_producer(&gate, &handles, 0);
        consumer.join().unwrap();
        producer.join().unwrap();
    });
}

/// An unbound gate (a chain built without `Pipeline::run`) still gates and
/// records nothing: a turned-away producer is never woken by a release, so it
/// polls (its timer park in production) and gets in once the pop lands.
#[test]
fn an_unbound_gate_gates_without_a_record() {
    check(|| {
        let gate: Gate = std::sync::Arc::new(OrderedAdmission::count_bounded_for_test(1));
        gate.push_for_test();
        assert!(!gate.admits_as(0), "over: turned away");
        let consumer = {
            let gate = std::sync::Arc::clone(&gate);
            thread::spawn(move || gate.pop_for_test())
        };
        while !gate.admits_as(0) {
            thread::yield_now();
        }
        consumer.join().unwrap();
        assert_eq!(gate.counts().wakes, 0, "an unbound gate delivers nothing");
    });
}

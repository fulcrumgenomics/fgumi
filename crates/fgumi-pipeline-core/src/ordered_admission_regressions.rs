//! Regression coverage for bounded ordered admission and transport relocation.

use std::cell::Cell;
use std::sync::{Arc, Mutex, mpsc};
use std::time::Duration;

use rstest::rstest;

use crate::handles::build_branch_ordered_bytes;
use crate::ordered_admission::EdgeBound;
use crate::step::InputHandle;
use crate::{
    BranchOrdering, ByteBoundedQueue, HeapSize, InstrumentationLevel, Ordered, QueueSpec,
    ReorderStage, Sequenced,
};

thread_local! {
    static DRAIN_CONSUMER: Cell<bool> = const { Cell::new(false) };
}

/// Pause the consumer after a transport pop but before its stash insertion.
struct DrainPause {
    reached: mpsc::Sender<()>,
    resume: Mutex<mpsc::Receiver<()>>,
}

struct PausedByte(Arc<DrainPause>);

impl HeapSize for PausedByte {
    fn heap_size(&self) -> usize {
        if DRAIN_CONSUMER.with(Cell::get) {
            self.0.reached.send(()).unwrap();
            self.0.resume.lock().unwrap().recv_timeout(Duration::from_secs(5)).unwrap();
        }
        1
    }
}

#[test]
fn moving_transport_items_keeps_stashed_bytes_visible() {
    let (reached_tx, reached_rx) = mpsc::channel();
    let (resume_tx, resume_rx) = mpsc::channel();
    let pause = Arc::new(DrainPause { reached: reached_tx, resume: Mutex::new(resume_rx) });
    let transport = Arc::new(ByteBoundedQueue::<Sequenced<PausedByte>>::new(1));
    let stage = Arc::new(ReorderStage::with_admission(
        Arc::clone(&transport) as _,
        EdgeBound::Bytes(transport),
        1,
    ));
    stage.try_push(1, PausedByte(Arc::clone(&pause))).ok().unwrap();
    let consumer = {
        let stage = Arc::clone(&stage);
        std::thread::spawn(move || {
            DRAIN_CONSUMER.with(|active| active.set(true));
            stage.try_pop_in_order()
        })
    };

    reached_rx.recv_timeout(Duration::from_secs(5)).unwrap();
    // A previously started producer completes while the consumer moves item 1.
    stage.try_push(2, PausedByte(pause)).ok().unwrap();
    resume_tx.send(()).unwrap();
    reached_rx.recv_timeout(Duration::from_secs(5)).unwrap();
    let refused_new_work = stage.admission().is_over();
    resume_tx.send(()).unwrap();
    assert!(consumer.join().unwrap().is_none(), "ordinal 0 is still missing");
    assert!(refused_new_work, "moving item 2 must not hide the already-stashed item 1");
}

#[derive(Debug, PartialEq, Eq)]
struct OrdinalWord(u64);

impl HeapSize for OrdinalWord {}

impl Ordered for OrdinalWord {
    fn ordinal(&self) -> u64 {
        self.0
    }
}

#[rstest]
#[case::allocated_budgeted(QueueSpec::ByteBounded { limit_bytes: 1 }, BranchOrdering::ByOrdinal)]
#[case::carried_budgeted(QueueSpec::ByteBounded { limit_bytes: 1 }, BranchOrdering::ByItemOrdinal)]
#[case::allocated_fixed(QueueSpec::FixedByteBounded { limit_bytes: 1 }, BranchOrdering::ByOrdinal)]
#[case::carried_fixed(QueueSpec::FixedByteBounded { limit_bytes: 1 }, BranchOrdering::ByItemOrdinal)]
#[case::allocated_unbounded(QueueSpec::Unbounded, BranchOrdering::ByOrdinal)]
#[case::carried_unbounded(QueueSpec::Unbounded, BranchOrdering::ByItemOrdinal)]
fn zero_heap_items_close_admission(#[case] spec: QueueSpec, #[case] ordering: BranchOrdering) {
    let branch =
        build_branch_ordered_bytes::<OrdinalWord>(spec, ordering, InstrumentationLevel::Off);
    let gate = branch.admission.as_ref().unwrap();
    gate.set_item_floor(8);
    let mut produced = 0;
    while produced < 4096 && gate.admits_as(0) {
        branch.output.push(OrdinalWord(produced)).unwrap();
        produced += 1;
    }
    assert_eq!(produced, 1024, "zero-heap items must retain the configured slot bound");
    let actual: Vec<_> = (0..produced).map(|_| branch.input.pop().unwrap().0).collect();
    assert_eq!(actual, (0..produced).collect::<Vec<_>>());
    assert!(gate.admits_as(0), "in-order draining must reopen admission");
}

#[test]
fn a_zero_heap_head_in_the_stash_does_not_admit_unbounded_fresh_work() {
    let branch = build_branch_ordered_bytes::<OrdinalWord>(
        QueueSpec::ByteBounded { limit_bytes: 1 },
        BranchOrdering::ByItemOrdinal,
        InstrumentationLevel::Off,
    );
    let gate = branch.admission.as_ref().unwrap();
    for ordinal in 1..=1024 {
        branch.output.push(OrdinalWord(ordinal)).unwrap();
    }
    // Completion is unrefused, including a head that arrives after the transport fills.
    branch.output.push(OrdinalWord(0)).unwrap();
    assert!(!gate.admits_as(0), "a buffered head does not make retained zero-heap items free");
    let actual: Vec<_> = (0..=1024).map(|_| branch.input.pop().unwrap().0).collect();
    assert_eq!(actual, (0..=1024).collect::<Vec<_>>());
}

use std::io;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

use crate::outputs::{OrderedBytesSingle, Single};
use crate::step::{
    OutputHandles, Step, Step2, StepCtx, StepCtx2, StepCtxK, StepK, StepKind, StepOutcome,
    StepProfile,
};
use crate::{PipelineBuilder, PipelineConfig, Unpushed};

#[derive(Debug)]
struct SizedOrdinal {
    serial: u64,
    bytes: usize,
}

impl HeapSize for SizedOrdinal {
    fn heap_size(&self) -> usize {
        self.bytes
    }
}

impl Ordered for SizedOrdinal {
    fn ordinal(&self) -> u64 {
        self.serial
    }
}

struct DelayedOrdinalSource {
    item: Option<u32>,
    ready: Arc<AtomicBool>,
    wait: bool,
}

impl Step for DelayedOrdinalSource {
    type Input = ();
    type Outputs = Single<u32>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "DelayedOrdinalSource",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![QueueSpec::CountBounded { capacity: 2 }],
            branch_ordering: vec![BranchOrdering::None],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if self.wait && !self.ready.load(Ordering::Acquire) {
            return Ok(StepOutcome::NoProgress);
        }
        if let Some(item) = self.item.take() {
            ctx.outputs.push(item).unwrap();
            Ok(StepOutcome::Progress)
        } else {
            Ok(StepOutcome::Finished)
        }
    }
}

struct OrdinalMerge {
    ready: Arc<AtomicBool>,
    kind: StepKind,
    spec: QueueSpec,
}

impl OrdinalMerge {
    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "OrdinalMerge",
            kind: self.kind,
            sticky: false,
            output_queues: vec![self.spec],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn emit(
        &self,
        item: Option<u32>,
        drained: bool,
        outputs: &OutputHandles<OrderedBytesSingle<SizedOrdinal>>,
    ) -> StepOutcome {
        if let Some(serial) = item {
            outputs
                .push(SizedOrdinal { serial: u64::from(serial), bytes: 2 * 1024 * 1024 })
                .unwrap();
            self.ready.store(true, Ordering::Release);
            StepOutcome::Progress
        } else if drained {
            StepOutcome::Finished
        } else {
            StepOutcome::NoProgress
        }
    }
}

impl Step2 for OrdinalMerge {
    type InputA = u32;
    type InputB = u32;
    type Outputs = OrderedBytesSingle<SizedOrdinal>;

    fn profile(&self) -> StepProfile {
        self.profile()
    }

    fn try_run(&mut self, ctx: &mut StepCtx2<'_, Self>) -> io::Result<StepOutcome> {
        let item = ctx.a.pop().or_else(|| ctx.b.pop());
        Ok(self.emit(item, ctx.a.is_drained() && ctx.b.is_drained(), ctx.outputs))
    }
}

impl StepK for OrdinalMerge {
    type Input = u32;
    type Outputs = OrderedBytesSingle<SizedOrdinal>;

    fn profile(&self) -> StepProfile {
        self.profile()
    }

    fn input_count(&self) -> usize {
        2
    }

    fn try_run(&mut self, ctx: &mut StepCtxK<'_, Self>) -> io::Result<StepOutcome> {
        let item = ctx.inputs.iter().find_map(|input| input.pop());
        Ok(self.emit(item, ctx.inputs.iter().all(|input| input.is_drained()), ctx.outputs))
    }
}

struct OrdinalSink(Arc<Mutex<Vec<u64>>>);

impl Step for OrdinalSink {
    type Input = SizedOrdinal;
    type Outputs = ();

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "OrdinalSink",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![],
            branch_ordering: vec![],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(item) = ctx.input.pop() {
            self.0.lock().unwrap().push(item.serial);
            Ok(StepOutcome::Progress)
        } else if ctx.input.is_drained() {
            Ok(StepOutcome::Finished)
        } else {
            Ok(StepOutcome::NoProgress)
        }
    }
}

/// Cancel a regressed graph promptly without delaying successful executions.
fn run_bounded(pipeline: crate::Pipeline, config: PipelineConfig) {
    let cancel = pipeline.cancel_handle();
    let (done_tx, done_rx) = mpsc::channel();
    let watchdog = std::thread::spawn(move || {
        if matches!(
            done_rx.recv_timeout(Duration::from_secs(5)),
            Err(mpsc::RecvTimeoutError::Timeout)
        ) {
            cancel.cancel();
        }
    });
    let result = pipeline.run(config);
    let _ = done_tx.send(());
    watchdog.join().unwrap();
    result.expect("the bounded graph must finish without watchdog cancellation");
}

#[rstest]
#[case::step2_count(false, QueueSpec::CountBounded { capacity: 1 }, &[0, 1])]
#[case::step_k_count(true, QueueSpec::CountBounded { capacity: 1 }, &[0, 1])]
#[case::step2_bytes(false, QueueSpec::ByteBounded { limit_bytes: 1 }, &[0, 1])]
#[case::step_k_bytes(true, QueueSpec::ByteBounded { limit_bytes: 1 }, &[0, 1])]
fn a_multi_input_merge_can_consume_its_missing_head(
    #[case] homogeneous: bool,
    #[case] spec: QueueSpec,
    #[case] expected: &[u64],
    #[values(StepKind::Serial, StepKind::Exclusive, StepKind::Detached)] kind: StepKind,
) {
    let builder = PipelineBuilder::new();
    let ready = Arc::new(AtomicBool::new(false));
    let a = builder.append_source(DelayedOrdinalSource {
        item: Some(1),
        ready: Arc::clone(&ready),
        wait: false,
    });
    let b = builder.append_source(DelayedOrdinalSource {
        item: Some(0),
        ready: Arc::clone(&ready),
        wait: true,
    });
    let merge = OrdinalMerge { ready, kind, spec };
    let merged = if homogeneous {
        builder.append_step_k(merge, &[a, b])
    } else {
        builder.append_step2(merge, a, b)
    };
    let received = Arc::new(Mutex::new(Vec::new()));
    builder.append_step(OrdinalSink(Arc::clone(&received)), merged);
    run_bounded(
        builder.build().unwrap(),
        PipelineConfig {
            threads: 2,
            queue_memory_total: Some(1),
            deadlock_timeout_secs: 0,
            ..PipelineConfig::default()
        },
    );
    assert_eq!(received.lock().unwrap().as_slice(), expected);
}

struct ParallelOrdinalSource {
    next: Arc<AtomicU64>,
    total: u64,
    ordering: BranchOrdering,
    held: Option<Unpushed<SizedOrdinal>>,
}

impl Step for ParallelOrdinalSource {
    type Input = ();
    type Outputs = OrderedBytesSingle<SizedOrdinal>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "ParallelOrdinalSource",
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![QueueSpec::CountBounded { capacity: 1 }],
            branch_ordering: vec![self.ordering],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(item) = self.held.take() {
            return Ok(match ctx.outputs.retry(item) {
                Ok(()) => StepOutcome::Progress,
                Err(item) => {
                    self.held = Some(item);
                    StepOutcome::NoProgress
                }
            });
        }
        let serial = self.next.fetch_add(1, Ordering::Relaxed);
        if serial >= self.total {
            return Ok(StepOutcome::Finished);
        }
        match ctx.outputs.push(SizedOrdinal { serial, bytes: 8 }) {
            Ok(()) => Ok(StepOutcome::Progress),
            Err(item) => {
                self.held = Some(item);
                Ok(StepOutcome::NoProgress)
            }
        }
    }

    fn new_worker_copy(&self) -> Self {
        Self {
            next: Arc::clone(&self.next),
            total: self.total,
            ordering: self.ordering,
            held: None,
        }
    }
}

#[rstest]
#[case::allocated(BranchOrdering::ByOrdinal)]
#[case::carried(BranchOrdering::ByItemOrdinal)]
fn an_ordered_parallel_source_retains_exact_once_delivery(#[case] ordering: BranchOrdering) {
    let builder = PipelineBuilder::new();
    let output = builder.append_source(ParallelOrdinalSource {
        next: Arc::new(AtomicU64::new(0)),
        total: 32,
        ordering,
        held: None,
    });
    let received = Arc::new(Mutex::new(Vec::new()));
    builder.append_step(OrdinalSink(Arc::clone(&received)), output);
    run_bounded(
        builder.build().unwrap(),
        PipelineConfig { threads: 2, deadlock_timeout_secs: 0, ..PipelineConfig::default() },
    );
    let mut actual = received.lock().unwrap().clone();
    if ordering == BranchOrdering::ByOrdinal {
        // Allocated ordinals order publication, not the source's private claims.
        actual.sort_unstable();
    }
    assert_eq!(actual, (0..32).collect::<Vec<_>>());
}

#[rstest]
#[case::byte_bounded(true)]
#[case::count_bounded(false)]
fn publication_retry_wakes_for_a_new_head_while_occupancy_is_still_over(#[case] bytes: bool) {
    use crate::queues::{CountBoundedQueue, ItemQueue};
    use crate::runtime::wake_slot::SlotGuard;

    let (transport, bound): (Arc<dyn ItemQueue<Sequenced<SizedOrdinal>>>, EdgeBound) = if bytes {
        let queue = Arc::new(ByteBoundedQueue::<Sequenced<SizedOrdinal>>::new(1));
        (Arc::clone(&queue) as _, EdgeBound::Bytes(queue))
    } else {
        (Arc::new(CountBoundedQueue::<Sequenced<SizedOrdinal>>::new(1)), EdgeBound::Count(1))
    };
    let stage = ReorderStage::with_admission(transport, bound, 1);
    let gate = Arc::clone(stage.admission());
    gate.use_publication_backpressure();
    let woken = Arc::new(Mutex::new(Vec::new()));
    let delivered = Arc::clone(&woken);
    gate.bind(2, Arc::new(move |slot| delivered.lock().unwrap().push(slot)));
    stage.try_push(2, SizedOrdinal { serial: 2, bytes: 8 }).unwrap();
    stage.try_push(0, SizedOrdinal { serial: 0, bytes: 8 }).unwrap();
    let _slot = SlotGuard::enter(1);
    let refused = stage.try_push(1, SizedOrdinal { serial: 1, bytes: 8 }).unwrap_err();
    assert_eq!(refused.0, 1, "the retry must preserve its original ordinal");
    assert_eq!(stage.try_pop_in_order().unwrap().serial, 0);
    assert!(gate.is_over(), "ordinal 2 remains queued above the bound");
    assert_eq!(woken.lock().unwrap().as_slice(), &[Some(1)]);
    stage.try_push(refused.0, refused.1).unwrap();
    let actual: Vec<_> =
        std::iter::from_fn(|| stage.try_pop_in_order()).map(|item| item.serial).collect();
    assert_eq!(actual, [1, 2]);
}

#[test]
fn publication_backpressure_bounds_zero_heap_overflow_but_accepts_the_head() {
    use crate::queues::CountBoundedQueue;

    let transport = Arc::new(CountBoundedQueue::<Sequenced<OrdinalWord>>::new(1));
    let stage = ReorderStage::with_admission(transport, EdgeBound::Count(1), u64::MAX);
    stage.admission().use_publication_backpressure();
    let mut next = 1;
    while next < 4096 && stage.try_push(next, OrdinalWord(next)).is_ok() {
        next += 1;
    }
    assert_eq!(next, 1026, "one transport item plus the finite stash allowance");
    stage.try_push(0, OrdinalWord(0)).unwrap();
    let actual: Vec<_> =
        std::iter::from_fn(|| stage.try_pop_in_order()).map(|item| item.0).collect();
    assert_eq!(actual, (0..1026).collect::<Vec<_>>());
}

// Force both an initial refusal and a refused retry through the handle layer.
#[rstest]
#[case::count(QueueSpec::CountBounded { capacity: 1 })]
#[case::bytes(QueueSpec::ByteBounded { limit_bytes: 1 })]
fn publication_handle_retries_preserve_the_saved_ordinal(
    #[case] spec: QueueSpec,
    #[values(BranchOrdering::ByOrdinal, BranchOrdering::ByItemOrdinal)] ordering: BranchOrdering,
) {
    let branch =
        build_branch_ordered_bytes::<SizedOrdinal>(spec, ordering, InstrumentationLevel::Off);
    let gate = branch.admission.as_ref().unwrap();
    gate.use_publication_backpressure();
    gate.set_byte_ceiling(1);
    branch.output.push(SizedOrdinal { serial: 0, bytes: 8 }).unwrap();
    branch.output.push(SizedOrdinal { serial: 1, bytes: 8 }).unwrap();
    let refused = branch.output.push(SizedOrdinal { serial: 2, bytes: 8 }).unwrap_err();
    assert_eq!(refused.item().serial, 2);
    let refused = branch.output.retry(refused).unwrap_err();
    assert_eq!(branch.input.pop().map(|item| item.serial), Some(0));
    branch.output.retry(refused).unwrap();
    assert_eq!(branch.input.pop().map(|item| item.serial), Some(1));
    assert_eq!(branch.input.pop().map(|item| item.serial), Some(2));
    assert_eq!(branch.input.pop().map(|item| item.serial), None);
}

/// Emits `0..total` on one direct edge.
struct CountingSource {
    next: u32,
    total: u32,
}

impl Step for CountingSource {
    type Input = ();
    type Outputs = Single<u32>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "CountingSource",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![QueueSpec::CountBounded { capacity: 4 }],
            branch_ordering: vec![BranchOrdering::None],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if self.next >= self.total {
            return Ok(StepOutcome::Finished);
        }
        Ok(match ctx.outputs.push(self.next) {
            Ok(()) => {
                self.next += 1;
                StepOutcome::Progress
            }
            Err(_) => StepOutcome::NoProgress,
        })
    }
}

/// A parallel fan-out: even inputs go to ordered branch A only, odd inputs to
/// ordered branch B only.
struct EvenOddSplit {
    held: Option<(bool, Unpushed<u32>)>,
}

impl Step for EvenOddSplit {
    type Input = u32;
    type Outputs = (u32, u32);

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "EvenOddSplit",
            kind: StepKind::Parallel,
            sticky: false,
            output_queues: vec![QueueSpec::CountBounded { capacity: 1 }; 2],
            branch_ordering: vec![BranchOrdering::ByOrdinal; 2],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let view = ctx.outputs.view();
        if let Some((to_a, item)) = self.held.take() {
            let branch = if to_a { view.a } else { view.b };
            return Ok(match branch.retry(item) {
                Ok(()) => StepOutcome::Progress,
                Err(item) => {
                    self.held = Some((to_a, item));
                    StepOutcome::NoProgress
                }
            });
        }
        let Some(v) = ctx.input.pop() else {
            return Ok(if ctx.input.is_drained() {
                StepOutcome::Finished
            } else {
                StepOutcome::NoProgress
            });
        };
        let to_a = v % 2 == 0;
        let branch = if to_a { view.a } else { view.b };
        if let Err(item) = branch.push(v) {
            self.held = Some((to_a, item));
        }
        Ok(StepOutcome::Progress)
    }

    fn new_worker_copy(&self) -> Self {
        Self { held: None }
    }
}

/// One joined pair: an item from branch A and one from branch B.
#[derive(Clone, Copy, Debug)]
struct Pair(u32, u32);

impl HeapSize for Pair {}

/// A join that waits for an item on B before it pops A.
#[derive(Default)]
struct BFirstJoin {
    b: Option<u32>,
}

impl Step2 for BFirstJoin {
    type InputA = u32;
    type InputB = u32;
    type Outputs = Single<Pair>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "BFirstJoin",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![QueueSpec::Unbounded],
            branch_ordering: vec![BranchOrdering::None],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx2<'_, Self>) -> io::Result<StepOutcome> {
        if self.b.is_none() {
            self.b = ctx.b.pop();
        }
        if let Some(b) = self.b
            && let Some(a) = ctx.a.pop()
        {
            self.b = None;
            ctx.outputs.push(Pair(a, b)).expect("an unbounded edge accepts every push");
            return Ok(StepOutcome::Progress);
        }
        Ok(if self.b.is_none() && ctx.a.is_drained() && ctx.b.is_drained() {
            StepOutcome::Finished
        } else {
            StepOutcome::NoProgress
        })
    }
}

struct PairSink(Arc<Mutex<Vec<Pair>>>);

impl Step for PairSink {
    type Input = Pair;
    type Outputs = ();

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "PairSink",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![],
            branch_ordering: vec![],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(pair) = ctx.input.pop() {
            self.0.lock().unwrap().push(pair);
            Ok(StepOutcome::Progress)
        } else if ctx.input.is_drained() {
            Ok(StepOutcome::Finished)
        } else {
            Ok(StepOutcome::NoProgress)
        }
    }
}

/// A fan-out whose ordered branches rejoin at one merge must not be
/// input-gated: with branch A full, gating the producer's pops would also stop
/// the input that feeds branch B, which the merge waits for before it drains A.
#[test]
fn a_fan_out_whose_branches_rejoin_keeps_taking_input() {
    const TOTAL: u32 = 64;
    let builder = PipelineBuilder::new();
    let source = builder.append_source(CountingSource { next: 0, total: TOTAL });
    let (split, _) = builder.append_step(EvenOddSplit { held: None }, source);
    let joined = builder.append_step2(
        BFirstJoin::default(),
        (split, crate::topology::BranchIdx(0)),
        (split, crate::topology::BranchIdx(1)),
    );
    let received = Arc::new(Mutex::new(Vec::new()));
    builder.append_step(PairSink(Arc::clone(&received)), joined);
    run_bounded(
        builder.build().unwrap(),
        PipelineConfig { threads: 2, deadlock_timeout_secs: 0, ..PipelineConfig::default() },
    );
    let pairs = received.lock().unwrap().clone();
    let mut evens: Vec<u32> = pairs.iter().map(|p| p.0).collect();
    let mut odds: Vec<u32> = pairs.iter().map(|p| p.1).collect();
    evens.sort_unstable();
    odds.sort_unstable();
    assert_eq!(evens, (0..TOTAL).step_by(2).collect::<Vec<_>>());
    assert_eq!(odds, (1..TOTAL).step_by(2).collect::<Vec<_>>());
}

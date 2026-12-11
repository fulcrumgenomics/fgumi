//! The memory hand-off gate through whole sort chains: a gated main sort
//! spills its last run before a multi-run serial merge and publishes its
//! hold, and its output is the ungated sort's.

use super::*;
use crate::sort::{GateMain, MemoryGate};
use std::sync::atomic::{AtomicUsize, Ordering};

const KIB: u64 = 1 << 10;
const MIB: u64 = 1 << 20;

/// Queue byte limit of the gated test chains.
const OUTPUT_BYTE_LIMIT: u64 = 4 * 1024 * 1024;

/// A gate whose budget (1 GiB) is far above the test sorts' own limits, so
/// a resident run publishes the whole budget and an all-on-disk serial merge
/// its read-ahead ceiling ([`serial_hold`]): the two outcomes differ.
fn big_gate() -> (Arc<MemoryGate>, GateMain) {
    let gate = MemoryGate::new(1 << 30);
    let main = GateMain::new(&gate, 1 << 30);
    (gate, main)
}

/// The hold of an all-on-disk serial merge of `runs` runs at a 1 GiB merge
/// budget: `R = clamp(1 GiB / 16, 64 MiB, 512 MiB) = 64 MiB`; up to eight
/// runs each take the 2 MiB cold allowance and the pool the rest of `R`
/// (at least the 48 MiB hot reserve), so read-ahead is `R`; each run adds a
/// carried 64 KiB frame and 8 decoded 64 KiB blocks.
fn serial_hold(runs: usize) -> u64 {
    assert!(runs <= 8, "{runs} runs: the cold allowances would shrink the pool");
    64 * MIB + runs as u64 * (64 + 8 * 64) * KIB
}

/// [`drive_buffer_chain`] with `caps` (whose `gate_main`, when set, also
/// makes the `SortBuffer` the gate's main front) and a `Serial` batch sink.
fn gated_buffer_chain(
    config: SortBufferConfig,
    header: &Header,
    batches: Vec<RecordBatch>,
    threads: usize,
    caps: &ChainCaps,
) -> Result<ChainRun> {
    let qn_keys = fgumi_sort::QnSortState::new(false);
    let builder = Pipeline::builder();
    let mut buffer =
        SortBuffer::new(config, header, OUTPUT_BYTE_LIMIT)?.with_queryname_keys(qn_keys.clone());
    if let Some(main) = &caps.gate_main {
        buffer = buffer.with_memory_gate_main(main);
    }
    let front = builder.chain(VecSource::new(batches, OUTPUT_BYTE_LIMIT)).chain(buffer);
    let taps = attach_spill_and_merge(
        front,
        &qn_keys.table,
        config.sort_order,
        OUTPUT_BYTE_LIMIT,
        threads,
        MergeSink::Batches(StepKind::Serial),
        SupplyTuning::default(),
        ZSTD_1,
        caps,
    )?;
    builder.build()?.run(PipelineConfig { threads, ..Default::default() })?;
    Ok(taps.collect())
}

/// [`drive_arena_chain`] over the production arena front with `caps` (whose
/// `gate_main`, when set, also makes `ReadBlocks` the gate's main front) and
/// a `Serial` batch sink.
fn gated_arena_chain(
    config: SortBufferConfig,
    header: &Header,
    blocks: Vec<crate::types::BgzfBlock>,
    threads: usize,
    caps: &ChainCaps,
) -> Result<ChainRun> {
    let ledger = run_ledger_for(config, header);
    let qn_keys = fgumi_sort::QnSortState::new(false);
    let builder = Pipeline::builder();
    let mut read = ReadBlocks::new(config.memory_limit, OUTPUT_BYTE_LIMIT, Arc::clone(&ledger));
    if let Some(main) = &caps.gate_main {
        read = read.with_memory_gate_main(main);
    }
    let head = builder
        .chain(BgzfBlockSource::new(blocks, OUTPUT_BYTE_LIMIT).reader(caps.reader_source))
        .chain(read)
        .chain(InflateToArena::new(OUTPUT_BYTE_LIMIT).with_phase_cap(caps.phase1.clone()));
    let front = production_arena_front(config.sort_order);
    let taps = attach_spill_and_merge(
        arena_front(head, front, config, header, OUTPUT_BYTE_LIMIT, caps, &ledger, &qn_keys),
        &qn_keys.table,
        config.sort_order,
        OUTPUT_BYTE_LIMIT,
        threads,
        MergeSink::Batches(StepKind::Serial),
        SupplyTuning::default(),
        ZSTD_1,
        caps,
    )?;
    builder.build()?.run(PipelineConfig { threads, ..Default::default() })?;
    Ok(taps.collect())
}

/// Sort `records` through `front` with `memory_limit`, gated by `main` when
/// given.
fn sort_through(
    front: Front,
    order: SortOrder,
    memory_limit: usize,
    (header, records): (&Header, &[RawRecord]),
    threads: usize,
    main: Option<&GateMain>,
) -> ChainRun {
    let config = buffer_config(order, memory_limit, threads);
    let caps = ChainCaps { gate_main: main.cloned(), ..ChainCaps::default() };
    match front {
        Front::SortBuffer => {
            gated_buffer_chain(config, header, pack_batches(records, 256), threads, &caps)
        }
        Front::Arena => {
            let n_ref = u32::try_from(header.reference_sequences().len()).expect("n_ref fits u32");
            gated_arena_chain(config, header, bgzf_blocks_for(records, n_ref, 4096), threads, &caps)
        }
    }
    .expect("the sort runs")
}

/// A gated main sort with runs on disk also spills its last run, so the
/// serial merge (the test chains wire no range eligibility) reads every run
/// from disk, holds its read-ahead ceiling (not the 1 GiB budget) and then
/// releases; it writes one run more than the ungated sort and the same
/// records, which are the oracle's.
#[rstest]
fn a_gated_multi_run_serial_merge_reads_every_run_from_disk(
    #[values(
        SortOrder::Coordinate,
        SortOrder::TemplateCoordinate,
        SortOrder::Queryname(QuerynameComparator::Lexicographic)
    )]
    order: SortOrder,
    #[values(Front::SortBuffer, Front::Arena)] front: Front,
    #[values(1usize, 4)] threads: usize,
) {
    let (header, records) = synthesize_records(6_000, 23);
    let input = (&header, records.as_slice());
    let ungated = sort_through(front, order, 96 * 1024, input, threads, None);
    assert!(ungated.runs >= 2, "{order:?}: at least two runs ungated (got {})", ungated.runs);
    let (gate, main) = big_gate();
    let gated = sort_through(front, order, 96 * 1024, input, threads, Some(&main));
    assert_eq!(gated.records, ungated.records, "{order:?}: the gate changed the output");
    assert_eq!(gated.records, reference_sort(order, &header, &records, None));
    assert_eq!(gate.published_for_test(), vec![serial_hold(gated.runs), 0]);
    assert_eq!(gated.runs, ungated.runs + 1, "{order:?}: the last run is spilled too");
    assert_eq!(gated.merge_sources, gated.runs as u64, "{order:?}: no residual is merged");
}

/// A gated main sort of one run keeps it in memory: no run is written, the
/// merge holds the whole budget until it ends, and the output is unchanged.
#[rstest]
fn a_gated_single_run_sort_stays_in_memory(
    #[values(
        SortOrder::Coordinate,
        SortOrder::TemplateCoordinate,
        SortOrder::Queryname(QuerynameComparator::Lexicographic)
    )]
    order: SortOrder,
    #[values(Front::SortBuffer, Front::Arena)] front: Front,
    #[values(1usize, 4)] threads: usize,
) {
    let (header, records) = synthesize_records(2_000, 29);
    let input = (&header, records.as_slice());
    let ungated = sort_through(front, order, 64 << 20, input, threads, None);
    let (gate, main) = big_gate();
    let gated = sort_through(front, order, 64 << 20, input, threads, Some(&main));
    assert_eq!(gated.records, ungated.records, "{order:?}: the gate changed the output");
    assert_eq!(gated.records, reference_sort(order, &header, &records, None));
    assert_eq!(gated.runs, 0, "{order:?}: one run, kept in memory");
    assert_eq!(gate.published_for_test(), vec![1 << 30, 0]);
}

/// The `Spill` and `Residual` record counts a `SortBuffer` emits over
/// `records` alone, in order (`(true, n)` a spill, `(false, n)` a residual),
/// and the spills' key kind.
fn buffer_shape(
    config: SortBufferConfig,
    header: &Header,
    records: &[RawRecord],
) -> (Vec<(bool, usize)>, Option<fgumi_sort::SpillKeyKind>) {
    use fgumi_pipeline_core::step::InputHandle as _;
    use fgumi_pipeline_core::testing::StepProbe;
    let mut step = SortBuffer::new(config, header, 1 << 30).expect("SortBuffer");
    let mut probe = StepProbe::new(&step);
    let out = probe.take_output::<SortChunkEvent>(0);
    for batch in pack_batches(records, 256) {
        probe.push_input(batch);
    }
    probe.close_input();
    let mut shape = Vec::new();
    let mut kind = None;
    for _ in 0..10_000 {
        let outcome = probe.try_run(&mut step).expect("try_run");
        while let Some(event) = out.pop() {
            match event {
                SortChunkEvent::Spill { chunk, .. } => {
                    kind = Some(chunk.key_kind());
                    shape.push((true, chunk.len()));
                }
                SortChunkEvent::Residual { chunk, .. } => shape.push((false, chunk.len())),
                SortChunkEvent::AllAnnounced { .. } => {}
            }
        }
        if outcome == StepOutcome::Finished {
            return (shape, kind);
        }
    }
    panic!("SortBuffer never finished");
}

/// A template-coordinate input whose last record fills the last run exactly
/// leaves an empty final run. Ungated, its empty residual chunk carries the
/// narrowed key variant to the merge; a gated main front spills nothing for
/// it and announces no chunk, so the merge takes the variant from the
/// spilled slots. The output is still the oracle's.
#[test]
fn template_lanes_survive_a_forced_spill_with_an_empty_final_run() {
    const MEMORY_LIMIT: usize = 16 * 1024;
    let config = buffer_config(SortOrder::TemplateCoordinate, MEMORY_LIMIT, 1);
    let (header, all) = synthesize_records(2_000, 31);
    // The shortest prefix of the input whose final run is empty: its only
    // residual is the empty variant carrier.
    let n = (200..all.len())
        .find(|&n| {
            let (shape, _) = buffer_shape(config, &header, &all[..n]);
            shape.iter().filter(|(spill, _)| *spill).count() >= 2
                && shape.last() == Some(&(false, 0))
        })
        .expect("some prefix fills its last run exactly");
    let records = &all[..n];
    // The spills' lanes are narrowed, so a merge defaulting to the full key
    // would misread them: the variant must reach the merge.
    let (_, kind) = buffer_shape(config, &header, records);
    assert!(
        kind.is_some_and(|k| k != fgumi_sort::SpillKeyKind::TemplateK40),
        "narrowed lanes: {kind:?}"
    );
    let (gate, main) = big_gate();
    let caps = ChainCaps { gate_main: Some(main), ..ChainCaps::default() };
    let gated = gated_buffer_chain(config, &header, pack_batches(records, 256), 1, &caps)
        .expect("the gated sort runs");
    assert_eq!(
        gated.records,
        reference_sort(SortOrder::TemplateCoordinate, &header, records, None)
    );
    assert_eq!(gate.published_for_test(), vec![serial_hold(gated.runs), 0]);
    assert_eq!(gated.merge_sources, gated.runs as u64, "no residual is merged");
}

/// How the main sort of a two-sort gate case runs.
#[derive(Clone, Copy, Debug)]
enum MainSort {
    /// Its input fits one run.
    FitsInMemory,
    /// Its input spills several runs.
    Spills,
}

/// What two chained sorts wrote: the downstream sort's output, and the runs
/// the main sort's merge read.
struct TwoSorts {
    records: RecordBytes,
    main_runs: usize,
}

/// `VecSource → SortBuffer` (main: template-coordinate, gated main) `→` its
/// spill and merge steps `→ SortBuffer` (downstream: coordinate, gate reader)
/// `→` its spill and merge steps `→ VecSink`. Both buffers sort at
/// `memory_limit`; `gate` is `None` for the ungated pipeline.
fn two_sorts(
    (header, records): (&Header, &[RawRecord]),
    memory_limit: usize,
    threads: usize,
    gate: Option<(&GateMain, &crate::sort::GateReader)>,
) -> TwoSorts {
    let main_config = buffer_config(SortOrder::TemplateCoordinate, memory_limit, threads);
    let down_config = buffer_config(SortOrder::Coordinate, memory_limit, threads);
    let main_keys = fgumi_sort::QnSortState::new(false);
    let down_keys = fgumi_sort::QnSortState::new(false);
    let main_caps = ChainCaps { gate_main: gate.map(|(m, _)| m.clone()), ..ChainCaps::default() };
    let builder = Pipeline::builder();
    let mut main = SortBuffer::new(main_config, header, OUTPUT_BYTE_LIMIT)
        .expect("main SortBuffer")
        .with_queryname_keys(main_keys.clone());
    if let Some((m, _)) = gate {
        main = main.with_memory_gate_main(m);
    }
    let front =
        builder.chain(VecSource::new(pack_batches(records, 256), OUTPUT_BYTE_LIMIT)).chain(main);
    let SortStage { out: main_out, merge_stats: main_stats, .. } = sort_stage::<RecordBatchOutput>(
        front,
        &main_keys.table,
        SortOrder::TemplateCoordinate,
        OUTPUT_BYTE_LIMIT,
        threads,
        SupplyTuning::default(),
        ZSTD_1,
        &main_caps,
    )
    .expect("main sort stage");
    let mut down = SortBuffer::new(down_config, header, OUTPUT_BYTE_LIMIT)
        .expect("downstream SortBuffer")
        .with_queryname_keys(down_keys.clone());
    if let Some((_, reader)) = gate {
        down = down.with_memory_gate_reader(reader.clone());
    }
    let taps = attach_spill_and_merge(
        main_out.chain(down),
        &down_keys.table,
        SortOrder::Coordinate,
        OUTPUT_BYTE_LIMIT,
        threads,
        MergeSink::Batches(StepKind::Serial),
        SupplyTuning::default(),
        ZSTD_1,
        &ChainCaps::default(),
    )
    .expect("downstream sort");
    builder
        .build()
        .expect("build")
        .run(PipelineConfig { threads, ..Default::default() })
        .expect("the two sorts run");
    let main_runs = main_stats.lock().take().map_or(0, |s| s.runs_written);
    TwoSorts { records: taps.collect().records, main_runs }
}

/// Two sorts chained through one gate on the pipeline runtime: the output is
/// the oracle's and the ungated pipeline's, main publishes its hold and then
/// releases, and the downstream sort's reads only see published values,
/// follow the rule and only rise. When each read lands relative to the
/// release is up to the scheduler, so this test asserts only what holds at
/// any timing; `a_downstream_sort_sees_each_hand_off` (`merge/tests.rs`)
/// steps a gated merge and a downstream sort to pin each hand-off.
///
/// `main_fits_in_memory`: both sorts at 1 MiB and a gate over `M = 1 MiB`, so
/// main's single resident run holds `M` and the downstream sort runs at
/// `E = M / 16 = 64 KiB` until main releases. `main_spills`: both sorts at
/// 96 KiB, so main spills, and a gate over `M = 1 GiB`, so main's
/// all-on-disk serial merge holds its read-ahead ceiling ([`serial_hold`]),
/// not `M` (at a gate of 96 KiB the two would both be `M`); the downstream
/// sort's own 96 KiB limit is then the ceiling of every run limit, as
/// `E = 64 MiB` is above it. Columns: main's regime, sort limit, gate
/// budget.
#[rstest]
#[case::main_fits_in_memory(MainSort::FitsInMemory, 1 << 20, 1 << 20)]
#[case::main_spills(MainSort::Spills, 96 * 1024, 1 << 30)]
fn two_sorts_hand_memory_through_the_gate(
    #[case] regime: MainSort,
    #[case] memory_limit: usize,
    #[case] budget: u64,
    #[values(1usize, 4)] threads: usize,
) {
    let (header, records) = synthesize_records(3_000, 37);
    let input = (&header, records.as_slice());
    let gate = MemoryGate::new(budget);
    let main = GateMain::new(&gate, budget);
    let early = MemoryGate::default_early_limit(budget);
    let reader = crate::sort::GateReader::new(
        &gate,
        std::num::NonZeroU32::new(1).expect("one downstream sort"),
        early,
        "downstream",
    );
    let gated = two_sorts(input, memory_limit, threads, Some((&main, &reader)));
    let ungated = two_sorts(input, memory_limit, threads, None);
    let history = match regime {
        MainSort::FitsInMemory => {
            assert_eq!(gated.main_runs, 0, "main fits one run");
            vec![budget, 0]
        }
        MainSort::Spills => {
            assert!(gated.main_runs >= 3, "main spills: {}", gated.main_runs);
            vec![serial_hold(gated.main_runs), 0]
        }
    };
    // 1. The oracle: the downstream order's stable sort of the main order's.
    let main_sorted: Vec<RawRecord> =
        reference_sort(SortOrder::TemplateCoordinate, &header, &records, None)
            .into_iter()
            .map(RawRecord::from)
            .collect();
    assert_eq!(gated.records, reference_sort(SortOrder::Coordinate, &header, &main_sorted, None));
    // 2. The same output as without a gate.
    assert_eq!(gated.records, ungated.records);
    // 3. Main published its hold, then released.
    assert_eq!(gate.published_for_test(), history);
    // 4. Every read saw a published value and kept the rule and its bound.
    let reads = reader.reads_for_test();
    let one = std::num::NonZeroU32::new(1).expect("one");
    for &(held, limit) in &reads {
        assert!(history.contains(&held), "read held {held}, not in {history:?}");
        let rule = crate::sort::run_limit_for(budget, held, one, early);
        assert_eq!(limit, rule.min(memory_limit as u64), "held {held}");
        assert!(held + limit <= budget.max(held + early), "held {held}, limit {limit}");
    }
    // 5. Limits only rise, and the downstream sort read at least once.
    assert!(!reads.is_empty(), "the downstream sort read the gate");
    assert!(reads.windows(2).all(|w| w[0].1 <= w[1].1), "limits fell: {reads:?}");
    // 6. Main's merge released everything.
    assert_eq!(gate.held(), 0);
}

// ── A side sort beside the main sort's output ───────────────────────────────

/// The byte limit of [`Fork`]'s side queue: below one batch, so the queue
/// holds one batch at a time and a second push is refused until the side
/// pops the first.
const SIDE_QUEUE_LIMIT: u64 = 1;

/// What [`Fork`]'s side branch refused, and how many of those copies a
/// later retry delivered.
#[derive(Default)]
struct SideRefusals {
    refused: AtomicUsize,
    retried: AtomicUsize,
}

impl SideRefusals {
    /// `(refused, retried)`.
    fn counts(&self) -> (usize, usize) {
        (self.refused.load(Ordering::Acquire), self.retried.load(Ordering::Acquire))
    }
}

/// Sends each batch on branch 0 and a copy on branch 1, whose queue is
/// fixed-limit (at [`SIDE_QUEUE_LIMIT`]): a stage tee's shape. Counts the
/// side copies the queue refused and the retries that delivered them.
struct Fork {
    held_main: HeldSlot<Unpushed<RecordBatch>>,
    held_side: HeldSlot<Unpushed<RecordBatch>>,
    side: Arc<SideRefusals>,
}

impl Fork {
    fn new(side: Arc<SideRefusals>) -> Self {
        Self { held_main: HeldSlot::new(), held_side: HeldSlot::new(), side }
    }
}

/// A copy of `batch`, with its ordinal.
fn copy_batch(batch: &RecordBatch) -> RecordBatch {
    let mut copy = crate::types::RecordBatchBuilder::with_capacity(
        batch.batch_serial(),
        batch.total_bytes(),
        batch.len(),
    );
    for record in batch.iter_record_bytes() {
        copy.push_record_bytes(record);
    }
    copy.build()
}

impl Step for Fork {
    type Input = RecordBatch;
    type Outputs = fgumi_pipeline_core::outputs::OrderedBytesTuple2<RecordBatch, RecordBatch>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "Fork",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![
                QueueSpec::ByteBounded { limit_bytes: OUTPUT_BYTE_LIMIT },
                QueueSpec::FixedByteBounded { limit_bytes: SIDE_QUEUE_LIMIT },
            ],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal, BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        let view = ctx.outputs.view();
        if let Some(unpushed) = self.held_main.take()
            && let Err(again) = view.a.retry(unpushed)
        {
            self.held_main.put(again);
            return Ok(StepOutcome::Contention);
        }
        if let Some(unpushed) = self.held_side.take() {
            if let Err(again) = view.b.retry(unpushed) {
                self.held_side.put(again);
                return Ok(StepOutcome::Contention);
            }
            self.side.retried.fetch_add(1, Ordering::AcqRel);
        }
        let Some(batch) = ctx.input.pop() else {
            return Ok(if ctx.input.is_drained() {
                StepOutcome::Finished
            } else {
                StepOutcome::NoProgress
            });
        };
        let copy = copy_batch(&batch);
        if let Err(unpushed) = view.a.push(batch) {
            self.held_main.put(unpushed);
        }
        if let Err(unpushed) = view.b.push(copy) {
            self.side.refused.fetch_add(1, Ordering::AcqRel);
            self.held_side.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }
}

/// Holds each batch for three dispatches before passing it on, reporting
/// `NoProgress` while it holds: a slow consumer, with no sleep. Built with
/// [`Self::after_refusal`], it pops nothing until [`Fork`] has had a side
/// copy refused (or [`Self::AWAIT_POLLS`] dispatches pass with a batch
/// waiting, so a fork that never refuses fails the test's refusal check
/// instead of hanging), so the fork's retry path runs on every schedule.
struct Trickle {
    holding: Option<(RecordBatch, u8)>,
    held: HeldSlot<Unpushed<RecordBatch>>,
    await_refusal: Option<(Arc<SideRefusals>, u32)>,
}

impl Trickle {
    /// Dispatches each batch waits.
    const WAITS: u8 = 3;
    /// Dispatches with a batch waiting that an [`Self::after_refusal`]
    /// intake waits for a refusal before it pops anyway.
    const AWAIT_POLLS: u32 = 200;

    fn new() -> Self {
        Self { holding: None, held: HeldSlot::new(), await_refusal: None }
    }

    /// A `Trickle` that pops its first batch only once `side` counts a
    /// refusal (with the side queue holding one batch, the fork's next
    /// copy is refused while this pops nothing).
    fn after_refusal(side: Arc<SideRefusals>) -> Self {
        Self { await_refusal: Some((side, 0)), ..Self::new() }
    }
}

impl Step for Trickle {
    type Input = RecordBatch;
    type Outputs = OrderedBytesSingle<RecordBatch>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "Trickle",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![QueueSpec::FixedByteBounded { limit_bytes: OUTPUT_BYTE_LIMIT }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if let Some(unpushed) = self.held.take()
            && let Err(again) = ctx.outputs.retry(unpushed)
        {
            self.held.put(again);
            return Ok(StepOutcome::Contention);
        }
        match self.holding.take() {
            Some((batch, waits)) if waits < Self::WAITS => {
                self.holding = Some((batch, waits + 1));
                return Ok(StepOutcome::NoProgress);
            }
            Some((batch, _)) => {
                if let Err(unpushed) = ctx.outputs.push(batch) {
                    self.held.put(unpushed);
                }
                return Ok(StepOutcome::Progress);
            }
            None => {}
        }
        if let Some((side, polls)) = &mut self.await_refusal {
            if side.refused.load(Ordering::Acquire) == 0 && *polls < Self::AWAIT_POLLS {
                if !ctx.input.is_empty() {
                    *polls += 1;
                }
                return Ok(StepOutcome::NoProgress);
            }
            self.await_refusal = None;
        }
        match ctx.input.pop() {
            Some(batch) => {
                self.holding = Some((batch, 0));
                Ok(StepOutcome::Progress)
            }
            None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
            None => Ok(StepOutcome::NoProgress),
        }
    }
}

/// How the main sort merges.
#[derive(Clone, Copy, Debug)]
enum MainMerge {
    /// By key range, when its pool is wide enough (else serial).
    Range,
    /// Serially (no range eligibility).
    Serial,
}

/// Which side step is slow.
#[derive(Clone, Copy, Debug)]
enum SlowSide {
    /// The side sort's intake, before its `SortBuffer`.
    Intake,
    /// The side sort's sink, after its merge.
    Sink,
}

/// What a main sort with an optional side sort wrote, and how many chunks
/// each sort spilled (a spilled chunk that continues the open run in order
/// extends it, so these can exceed the runs written).
struct SideSortRun {
    main: RecordBytes,
    side: RecordBytes,
    main_spills: usize,
    side_spills: usize,
    /// The side copies [`Fork`]'s queue refused, and those a retry delivered.
    side_refusals: (usize, usize),
}

/// The records a `VecSink` received, in batch order.
fn received_records(out: &Arc<Mutex<Vec<RecordBatch>>>) -> RecordBytes {
    let mut batches = std::mem::take(&mut *out.lock());
    batches.sort_by_key(RecordBatch::batch_serial);
    batches.iter().flat_map(|b| b.iter_record_bytes().map(<[u8]>::to_vec)).collect()
}

/// `VecSource → SortBuffer` (main: template-coordinate, the gate's main) `→`
/// its spill and merge `→` (with `side`) `Fork`: branch 0 `→ VecSink`;
/// branch 1, fixed-limit throughout, `→ [Trickle] → SortBuffer` (coordinate,
/// the gate's reader) `→` its spill and merge `→ [Trickle] → VecSink`. The
/// buffers sort at `(main, side)` bytes (a coordinate run holds more records
/// in the same bytes than a template-coordinate one); `slow` puts the
/// `Trickle`. An intake `Trickle` waits for the fork's first refused side
/// copy before it pops.
#[allow(clippy::too_many_arguments)]
fn main_with_side_sort(
    (header, records): (&Header, &[RawRecord]),
    (main_limit, side_limit): (usize, usize),
    merge: MainMerge,
    threads: usize,
    instrumentation: fgumi_pipeline_core::builder::InstrumentationLevel,
    side: Option<(SlowSide, &GateMain, &crate::sort::GateReader)>,
) -> SideSortRun {
    let main_config = buffer_config(SortOrder::TemplateCoordinate, main_limit, threads);
    let side_config = buffer_config(SortOrder::Coordinate, side_limit, threads);
    let main_keys = fgumi_sort::QnSortState::new(false);
    let side_keys = fgumi_sort::QnSortState::new(false);
    let range = match merge {
        MainMerge::Range => {
            Some(crate::sort::RangeEligibility::for_test(threads, 256 << 20, 256 << 20))
        }
        MainMerge::Serial => None,
    };
    let main_caps = ChainCaps {
        gate_main: side.map(|(_, main, _)| main.clone()),
        range,
        ..ChainCaps::default()
    };
    let builder = Pipeline::builder();
    let mut main = SortBuffer::new(main_config, header, OUTPUT_BYTE_LIMIT)
        .expect("main SortBuffer")
        .with_queryname_keys(main_keys.clone());
    if let Some(elig) = range {
        main = main.with_range_eligibility(elig);
    }
    if let Some((_, gate_main, _)) = side {
        main = main.with_memory_gate_main(gate_main);
    }
    let front =
        builder.chain(VecSource::new(pack_batches(records, 256), OUTPUT_BYTE_LIMIT)).chain(main);
    let SortStage { out, boundaries: main_spills, .. } = sort_stage::<RecordBatchOutput>(
        front,
        &main_keys.table,
        SortOrder::TemplateCoordinate,
        OUTPUT_BYTE_LIMIT,
        threads,
        SupplyTuning::default(),
        ZSTD_1,
        &main_caps,
    )
    .expect("main sort stage");
    let main_out: Arc<Mutex<Vec<RecordBatch>>> = Arc::default();
    let side_out: Arc<Mutex<Vec<RecordBatch>>> = Arc::default();
    let mut side_spills = None;
    let refusals: Arc<SideRefusals> = Arc::default();
    let sink = |received: &Arc<Mutex<Vec<RecordBatch>>>| VecSink {
        received: Arc::clone(received),
        kind: StepKind::Serial,
        progress: None,
    };
    match side {
        None => out.chain(sink(&main_out)).into_sink_marker(),
        Some((slow, _, reader)) => {
            let fan = out.chain(Fork::new(Arc::clone(&refusals))).into_multi();
            fan.b0.chain(sink(&main_out)).into_sink_marker();
            let side_buffer = SortBuffer::new(side_config, header, OUTPUT_BYTE_LIMIT)
                .expect("side SortBuffer")
                .with_queryname_keys(side_keys.clone())
                .with_memory_gate_reader(reader.clone())
                .with_fixed_output_limit(true);
            let intake = match slow {
                SlowSide::Intake => {
                    fan.b1.chain(Trickle::after_refusal(Arc::clone(&refusals))).chain(side_buffer)
                }
                SlowSide::Sink => fan.b1.chain(side_buffer),
            };
            let side_caps = ChainCaps { fixed_queues: true, ..ChainCaps::default() };
            let stage = sort_stage::<RecordBatchOutput>(
                intake,
                &side_keys.table,
                SortOrder::Coordinate,
                OUTPUT_BYTE_LIMIT,
                threads,
                SupplyTuning::default(),
                ZSTD_1,
                &side_caps,
            )
            .expect("side sort stage");
            side_spills = Some(stage.boundaries);
            match slow {
                SlowSide::Intake => stage.out.chain(sink(&side_out)).into_sink_marker(),
                SlowSide::Sink => {
                    stage.out.chain(Trickle::new()).chain(sink(&side_out)).into_sink_marker();
                }
            }
        }
    }
    builder
        .build()
        .expect("build")
        .run(PipelineConfig { threads, instrumentation, ..Default::default() })
        .expect("the sorts run");
    let spills = |boundaries: &Arc<Mutex<Vec<u64>>>| boundaries.lock().len();
    SideSortRun {
        main: received_records(&main_out),
        side: received_records(&side_out),
        main_spills: spills(&main_spills),
        side_spills: side_spills.as_ref().map_or(0, spills),
        side_refusals: refusals.counts(),
    }
}

/// A side sort beside the main sort's output, on fixed-limit queues and the
/// drivers the main sort uses, with its intake or its sink slow: the run
/// completes; the main output is the one without the side sort; the side
/// output is the main order's stable coordinate sort; the main sort releases
/// the gate, and every run limit the side sort read keeps the gate's bound.
/// Both sorts spill at least three chunks. The fork's side queue holds one
/// batch; with a slow intake it refuses a copy (the intake waits for that)
/// and a later retry delivers every refused copy, and the side output proves
/// none was lost or duplicated. One worker runs with instrumentation on
/// (instrumented queues).
#[rstest]
fn a_side_sort_shares_the_drivers_with_a_slow_side(
    #[values(MainMerge::Range, MainMerge::Serial)] merge: MainMerge,
    #[values(SlowSide::Intake, SlowSide::Sink)] slow: SlowSide,
    #[values(1usize, 4)] threads: usize,
) {
    use fgumi_pipeline_core::builder::InstrumentationLevel;
    let limits = (96 * 1024, 32 * 1024);
    let budget = 1 << 30;
    let (header, records) = synthesize_records(3_000, 41);
    let input = (&header, records.as_slice());
    let instrumentation =
        if threads == 1 { InstrumentationLevel::Summary } else { InstrumentationLevel::Off };
    let gate = MemoryGate::new(budget);
    let main = GateMain::new(&gate, budget);
    let early = MemoryGate::default_early_limit(budget);
    let one = std::num::NonZeroU32::new(1).expect("one downstream sort");
    let reader = crate::sort::GateReader::new(&gate, one, early, "group-output-sort");
    let with_side = main_with_side_sort(
        input,
        limits,
        merge,
        threads,
        instrumentation,
        Some((slow, &main, &reader)),
    );
    let alone = main_with_side_sort(input, limits, merge, threads, instrumentation, None);
    assert!(with_side.main_spills >= 3, "main spills: {}", with_side.main_spills);
    assert!(with_side.side_spills >= 3, "the side sort spills: {}", with_side.side_spills);
    let (refused, retried) = with_side.side_refusals;
    if matches!(slow, SlowSide::Intake) {
        assert!(refused > 0, "the side queue refused a copy");
    }
    assert_eq!(retried, refused, "a retry delivered every refused copy");
    // 1. The main output is the one without the side sort.
    assert_eq!(with_side.main, alone.main);
    // 2. The side output is the main order's stable coordinate sort.
    let main_sorted: Vec<RawRecord> =
        reference_sort(SortOrder::TemplateCoordinate, &header, &records, None)
            .into_iter()
            .map(RawRecord::from)
            .collect();
    assert_eq!(with_side.side, reference_sort(SortOrder::Coordinate, &header, &main_sorted, None));
    // 3. The main sort released the gate.
    assert_eq!(gate.held(), 0);
    // 4. Every read kept the rule and its bound.
    let reads = reader.reads_for_test();
    assert!(!reads.is_empty(), "the side sort read the gate");
    for &(held, limit) in &reads {
        let rule = crate::sort::run_limit_for(budget, held, one, early);
        assert_eq!(limit, rule.min(limits.1 as u64), "held {held}");
        assert!(held + limit <= budget.max(held + early), "held {held}, limit {limit}");
    }
}

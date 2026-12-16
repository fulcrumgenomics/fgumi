use std::collections::VecDeque;
use std::sync::Arc;
use std::sync::atomic::Ordering;

use fgumi_bam_io::pread::test_sources::{FaultySource, MemSource, ShortSource};
use fgumi_bam_io::pread::{PositionalSource, SliceBufferPool};
use fgumi_pipeline_core::builder::{Pipeline, PipelineConfig};
use fgumi_pipeline_core::testing::{StepProbe, assert_admission_contract};
use fgumi_pipeline_core::{
    BranchOrdering, HeldSlot, PhaseCap, PipelineError, PoolPlacement, Unpushed,
    outputs::OrderedBytesSingle,
    queues::QueueSpec,
    step::{Step, StepCtx, StepKind, StepOutcome, StepProfile},
};
use rstest::rstest;

use super::*;

/// `Serial` source that emits prepared requests in order.
struct RequestSource {
    reqs: VecDeque<ReadRequest>,
    held: HeldSlot<Unpushed<ReadRequest>>,
}

impl Step for RequestSource {
    type Input = ();
    type Outputs = OrderedBytesSingle<ReadRequest>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "RequestSource",
            kind: StepKind::Serial,
            sticky: true,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: 1 << 20 }],
            branch_ordering: vec![BranchOrdering::ByItemOrdinal],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        if matches!(
            ctx.outputs.retry_held(&mut self.held),
            fgumi_pipeline_core::HeldRetry::StillHeld
        ) {
            return Ok(StepOutcome::Contention);
        }
        let Some(req) = self.reqs.pop_front() else { return Ok(StepOutcome::Finished) };
        if let Err(unpushed) = ctx.outputs.push(req) {
            self.held.put(unpushed);
        }
        Ok(StepOutcome::Progress)
    }
}

/// `Serial` sink recording slices in arrival order.
struct SliceSink {
    got: Arc<parking_lot::Mutex<Vec<ReadSlice>>>,
}

impl Step for SliceSink {
    type Input = ReadSlice;
    type Outputs = ();

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "SliceSink",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![],
            branch_ordering: vec![],
        }
    }

    fn try_run(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<StepOutcome> {
        match ctx.input.pop() {
            Some(s) => {
                self.got.lock().push(s);
                Ok(StepOutcome::Progress)
            }
            None if ctx.input.is_drained() => Ok(StepOutcome::Finished),
            None => Ok(StepOutcome::NoProgress),
        }
    }
}

/// Requests covering `[0, len)` of `src` in `slice`-byte reads: dense ordinals
/// and seqs, `last` on the final one.
fn requests_over(src: &Arc<dyn PositionalSource>, len: usize, slice: usize) -> Vec<ReadRequest> {
    let n = len.div_ceil(slice);
    (0..n)
        .map(|i| {
            let off = i * slice;
            let this = slice.min(len - off);
            ReadRequest {
                ordinal: i as u64,
                stream: 0,
                seq: u32::try_from(i).unwrap(),
                source: Arc::clone(src),
                offset: off as u64,
                len: u32::try_from(this).unwrap(),
                last: i + 1 == n,
                sequential: false,
                target: ReadTarget::Input,
            }
        })
        .collect()
}

fn run_step(
    reqs: Vec<ReadRequest>,
    step: PreadSlices,
    threads: usize,
) -> Result<Vec<ReadSlice>, PipelineError> {
    let got = Arc::new(parking_lot::Mutex::new(Vec::new()));
    let builder = Pipeline::builder();
    builder
        .chain(RequestSource { reqs: reqs.into(), held: HeldSlot::new() })
        .chain(step)
        .chain(SliceSink { got: Arc::clone(&got) })
        .into_sink_marker();
    let pipeline = builder.build().expect("build");
    pipeline.run(PipelineConfig { threads, ..Default::default() })?;
    Ok(std::mem::take(&mut *got.lock()))
}

fn instance(input: bool, pool: Arc<SliceBufferPool>) -> PreadSlices {
    if input {
        PreadSlices::input(pool, Arc::new(InputLedger::default()), 4 << 20)
    } else {
        PreadSlices::spill(pool, 4 << 20)
    }
}

fn run_pread(reqs: Vec<ReadRequest>, input: bool, threads: usize) -> Vec<ReadSlice> {
    run_step(reqs, instance(input, SliceBufferPool::new(8)), threads).expect("run")
}

fn run_pread_expect_err(reqs: Vec<ReadRequest>, input: bool, threads: usize) -> PipelineError {
    match run_step(reqs, instance(input, SliceBufferPool::new(8)), threads) {
        Ok(_) => panic!("the run must fail"),
        Err(e) => e,
    }
}

#[rstest]
#[case::input_ordered(true)]
#[case::spill_unordered(false)]
fn every_slice_is_delivered_once_with_its_bytes(#[case] input: bool) {
    let data: Vec<u8> = (0..(3 << 20)).map(|i| u8::try_from(i % 251).unwrap()).collect();
    let src: Arc<dyn PositionalSource> = Arc::new(MemSource::new(data.clone()));
    let reqs = requests_over(&src, data.len(), 512 << 10);
    let want_offsets: Vec<u64> = reqs.iter().map(|r| r.offset).collect();
    let slices = run_pread(reqs, input, 4);
    let mut got_offsets: Vec<u64> = slices.iter().map(|s| s.offset).collect();
    got_offsets.sort_unstable();
    assert_eq!(got_offsets, want_offsets, "every request delivered exactly once");
    for s in &slices {
        let off = usize::try_from(s.offset).unwrap();
        assert_eq!(&*s.bytes, &data[off..off + s.bytes.len()]);
    }
    assert_eq!(slices.iter().filter(|s| s.last).count(), 1);
    if input {
        assert!(
            slices.windows(2).all(|w| w[0].ordinal < w[1].ordinal),
            "the input edge is ordinal-ordered"
        );
    }
}

/// A source shorter than its reported length fails the run.
#[test]
fn pread_slices_short_read_fails_closed() {
    let src: Arc<dyn PositionalSource> = Arc::new(ShortSource::new(vec![0u8; 100_000], 1 << 20));
    let err = run_pread_expect_err(requests_over(&src, 1 << 20, 256 << 10), true, 2);
    assert!(err.to_string().contains("EOF"), "{err}");
}

#[test]
fn pread_error_surfaces() {
    let src: Arc<dyn PositionalSource> = Arc::new(FaultySource::new(vec![0u8; 1 << 20], 300 << 10));
    let err = run_pread_expect_err(requests_over(&src, 1 << 20, 256 << 10), false, 2);
    assert!(err.to_string().contains("injected"), "{err}");
}

#[test]
fn input_instance_bumps_landed_per_slice() {
    let ledger = Arc::new(InputLedger::default());
    let src: Arc<dyn PositionalSource> = Arc::new(MemSource::new(vec![1u8; 2 << 20]));
    let step = PreadSlices::input(SliceBufferPool::new(4), Arc::clone(&ledger), 4 << 20);
    let _ = run_step(requests_over(&src, 2 << 20, 1 << 20), step, 2).expect("run");
    assert_eq!(ledger.landed.load(Ordering::Relaxed), 2 << 20);
}

#[test]
fn buffers_are_recycled_through_the_pool() {
    let pool = SliceBufferPool::new(8);
    let src: Arc<dyn PositionalSource> = Arc::new(MemSource::new(vec![0u8; 8 << 20]));
    let slices =
        run_step(requests_over(&src, 8 << 20, 1 << 20), instance(false, Arc::clone(&pool)), 2)
            .expect("run");
    assert_eq!(pool.resident_bytes(), 8 << 20, "every collected slice is a live lease");
    drop(slices);
    assert_eq!(pool.resident_bytes(), 0);
    assert!(pool.free_len() >= 1);
}

#[test]
fn profile_and_placement() {
    let pool = SliceBufferPool::new(1);
    let i = PreadSlices::input(Arc::clone(&pool), Arc::new(InputLedger::default()), 1 << 20);
    let s = PreadSlices::spill(pool, 1 << 20);
    assert_eq!(i.profile().name, "PreadInputSlices");
    assert_eq!(s.profile().name, "PreadSpillSlices");
    assert_eq!(i.profile().kind, StepKind::Parallel);
    assert_eq!(i.pool_placement(), PoolPlacement::ExcludeReader);
    assert_eq!(s.pool_placement(), PoolPlacement::AllWorkers);
    assert_eq!(i.profile().branch_ordering, vec![BranchOrdering::ByItemOrdinal]);
    assert_eq!(s.profile().branch_ordering, vec![BranchOrdering::None]);
    assert!(i.step_cap().is_none() && s.step_cap().is_none(), "uncapped unless given a cap");
}

/// A refused permit leaves the request queued (the oracle is the input queue,
/// not the cap's counters).
#[test]
fn refused_permit_leaves_the_request_queued() {
    let cap = PhaseCap::new("sort-phase1", 1);
    let held = cap.try_acquire().expect("the test holds the only permit");
    let src: Arc<dyn PositionalSource> = Arc::new(MemSource::new(vec![7u8; 1 << 20]));
    let mut step = PreadSlices::spill(SliceBufferPool::new(2), 1 << 20)
        .with_step_cap(fgumi_pipeline_core::StepCap::from(Arc::clone(&cap)));
    let mut probe = StepProbe::new(&step);
    probe.push_input(requests_over(&src, 1 << 20, 1 << 20).remove(0));
    assert_eq!(probe.try_run(&mut step).unwrap(), StepOutcome::Capped);
    assert!(!probe.input_is_empty(), "the refused step must not pop its request");
    drop(held);
    assert_eq!(probe.try_run(&mut step).unwrap(), StepOutcome::Progress);
    let out = probe.take_output::<ReadSlice>(0);
    let slice = fgumi_pipeline_core::InputHandle::pop(&out).expect("one slice");
    assert!(slice.bytes.len() == 1 << 20 && slice.bytes.iter().all(|&b| b == 7));
}

/// No permit is taken without input: with the only permit held elsewhere and
/// an empty, open input the step reports `NoProgress`, never `Capped`.
#[test]
fn pread_does_not_take_a_permit_without_input() {
    let cap = PhaseCap::new("sort-phase1", 1);
    let _held = cap.try_acquire().unwrap();
    let mut step = PreadSlices::spill(SliceBufferPool::new(2), 1 << 20)
        .with_step_cap(fgumi_pipeline_core::StepCap::from(Arc::clone(&cap)));
    let probe = StepProbe::new(&step);
    let refused_before = cap.refused();
    assert_eq!(probe.try_run(&mut step).unwrap(), StepOutcome::NoProgress);
    assert_eq!(cap.refused(), refused_before, "an idle poll is not a refusal");
}

/// The full admission contract every capped pool step owes.
#[rstest]
#[case::input(true)]
#[case::spill(false)]
fn pread_slices_meets_the_admission_contract(#[case] input: bool) {
    let src: Arc<dyn PositionalSource> = Arc::new(MemSource::new(vec![3u8; 4096]));
    let item = requests_over(&src, 4096, 4096).remove(0);
    assert_admission_contract(
        "sort-phase1",
        |cap| {
            instance(input, SliceBufferPool::new(2))
                .with_step_cap(cap.map(fgumi_pipeline_core::StepCap::from))
        },
        item,
    );
}

/// The histogram is optional and, when present, sees every request.
#[test]
fn hist_records_every_request() {
    let hist = Arc::new(RequestSizeHist::default());
    let src: Arc<dyn PositionalSource> = Arc::new(MemSource::new(vec![0u8; 3 << 20]));
    let step = PreadSlices::spill(SliceBufferPool::new(4), 4 << 20).with_hist(Arc::clone(&hist));
    let _ = run_step(requests_over(&src, 3 << 20, 1 << 20), step, 2).expect("run");
    assert_eq!(hist.count(), 3);
    assert_eq!(hist.p50_p90_min(), (1 << 20, 1 << 20, 1 << 20));
    let (mean, max) = hist.inflight_mean_max();
    assert!(mean >= 1.0 && max >= 1, "{mean} {max}");
}

#[rstest]
#[case::empty(&[], (0, 0, 0))]
#[case::one_small(&[100], (1 << 10, 1 << 10, 100))]
#[case::mixed(&[512 << 10, 512 << 10, 1 << 20, 1 << 20, 4 << 20], (1 << 20, 4 << 20, 512 << 10))]
fn hist_percentiles_are_bucket_lower_bounds(#[case] lens: &[u32], #[case] want: (u64, u64, u64)) {
    let h = RequestSizeHist::default();
    for &l in lens {
        h.record(l);
    }
    assert_eq!(h.p50_p90_min(), want);
}

// ── Sequential (stream) reads ───────────────────────────────────────────────

/// One request through `PreadSlices`; returns the slice's (bytes, last).
fn pread_one(
    src: Arc<dyn PositionalSource>,
    offset: u64,
    len: u32,
    sequential: bool,
) -> io::Result<(Vec<u8>, bool)> {
    let slot = Arc::new(fgumi_sort::SortMergeSlot::new_sequential(
        0,
        Arc::clone(&src),
        fgumi_sort::SpillCodec::Bgzf,
    ));
    pread_one_into(src, offset, len, sequential, &slot).map(|s| (s.bytes.to_vec(), s.last))
}

/// [`pread_one`] into `slot`, returning the whole slice.
fn pread_one_into(
    src: Arc<dyn PositionalSource>,
    offset: u64,
    len: u32,
    sequential: bool,
    slot: &Arc<fgumi_sort::SortMergeSlot>,
) -> io::Result<ReadSlice> {
    let slot = Arc::clone(slot);
    slot.bp_note_issued(u64::from(len));
    let mut step = PreadSlices::spill(SliceBufferPool::new(2), 1 << 20);
    let mut probe = StepProbe::new(&step);
    let out = probe.take_output::<ReadSlice>(0);
    probe.push_input(ReadRequest {
        ordinal: 0,
        stream: 0,
        seq: 0,
        source: src,
        offset,
        len,
        last: false,
        sequential,
        target: ReadTarget::Spill { slot, class: SpillClass::Cold },
    });
    probe.try_run(&mut step)?;
    Ok(fgumi_pipeline_core::step::InputHandle::pop(&out).expect("one slice"))
}

/// A stream of `data` that then waits for `release` before its EOF, as a pipe
/// whose producer has not closed it yet; returned once its pump holds `data`.
fn stalled_stream(data: Vec<u8>) -> (Arc<dyn PositionalSource>, std::sync::mpsc::Sender<()>) {
    struct Stalls(std::io::Cursor<Vec<u8>>, std::sync::mpsc::Receiver<()>);
    impl std::io::Read for Stalls {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = self.0.read(buf)?;
            if n == 0 {
                let _ = self.1.recv();
            }
            Ok(n)
        }
    }
    let (tx, rx) = std::sync::mpsc::channel();
    let src: Arc<dyn PositionalSource> = Arc::new(fgumi_bam_io::pread::SequentialSource::new(
        std::path::Path::new("p"),
        Box::new(Stalls(std::io::Cursor::new(data), rx)),
    ));
    wait_ready(&*src, 0);
    (src, tx)
}

/// Spin (up to 10 s) until `src` is ready at `offset`.
pub(crate) fn wait_ready(src: &dyn PositionalSource, offset: u64) {
    let deadline = std::time::Instant::now() + std::time::Duration::from_secs(10);
    while !src.ready_at(offset) {
        assert!(std::time::Instant::now() < deadline, "the stream never became ready");
        std::thread::sleep(std::time::Duration::from_millis(1));
    }
}

/// A stream read is one read: what the stream has buffered, which may be
/// short of the request, and a short slice is not EOF. The bytes it did not
/// deliver are its shortfall, withdrawn from the slot's issued count and added
/// to the total the planner resumes the stream by. Catches: a partial read
/// taken as EOF (truncating every pipe input), and a read that waits to fill
/// its request (a pool worker held by one stream's producer).
#[test]
fn sequential_partial_reads_are_short_slices_not_eof() {
    let (src, release) = stalled_stream(vec![9u8; 100]);
    let slot = Arc::new(fgumi_sort::SortMergeSlot::new_sequential(
        0,
        Arc::clone(&src),
        fgumi_sort::SpillCodec::Bgzf,
    ));
    let s = pread_one_into(Arc::clone(&src), 0, 64, true, &slot).unwrap();
    assert_eq!((s.bytes.to_vec(), s.last, s.shortfall), (vec![9u8; 64], false, 0));
    // The stream is still open (`release` is held), so a read that waits to
    // fill its request would never return: run it on a thread under a
    // deadline, so that regression fails here rather than hanging the run.
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn({
        let (src, slot) = (Arc::clone(&src), Arc::clone(&slot));
        move || {
            let _ = tx.send(
                pread_one_into(src, 64, 64, true, &slot)
                    .map(|s| (s.bytes.to_vec(), s.last, s.shortfall)),
            );
        }
    });
    let short = rx
        .recv_timeout(std::time::Duration::from_secs(10))
        .expect("a stream read waited for more than the stream had")
        .unwrap();
    assert_eq!(short, (vec![9u8; 36], false, 28));
    assert_eq!(slot.unissued_total(), 28);
    drop(release);
    wait_ready(&*src, 100);
    let s = pread_one_into(src, 100, 64, true, &slot).unwrap();
    assert_eq!((s.bytes.len(), s.last, s.shortfall), (0, true, 64), "a zero read is EOF");
}

/// Catches: EOF on a stream reported as `UnexpectedEof` (every pipe merge fails
/// at its end), and EOF not marked `last` (the slot never finalizes).
#[test]
fn sequential_slot_zero_read_is_eof_not_error() {
    use fgumi_bam_io::pread::SequentialSource;
    let src: Arc<dyn PositionalSource> = Arc::new(SequentialSource::new(
        std::path::Path::new("p"),
        Box::new(std::io::Cursor::new(vec![5u8; 100])),
    ));
    wait_ready(&*src, 0);
    assert_eq!(pread_one(Arc::clone(&src), 0, 64, true).unwrap(), (vec![5u8; 64], false));
    assert_eq!(
        pread_one(Arc::clone(&src), 64, 64, true).unwrap(),
        (vec![5u8; 36], false),
        "a short read is not EOF"
    );
    assert_eq!(pread_one(src, 100, 64, true).unwrap(), (vec![], true), "a zero read is");
}

/// Files still fail closed. Catches: the sequential relaxation leaking into
/// file reads (a truncated spill read as a short EOF).
#[test]
fn a_file_short_read_still_fails_closed() {
    use std::io::Write;
    let mut f = tempfile::tempfile().unwrap();
    f.write_all(&[1u8; 10]).unwrap();
    let err = pread_one(Arc::new(f), 0, 64, false).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
}

/// `with_fixed_output_limit` moves the output queue out of the queue budget;
/// the default keeps today's budgeted queue, nothing else in the profile
/// moves, and every worker copy carries the flag.
#[rstest]
#[case::budgeted(false, QueueSpec::ByteBounded { limit_bytes: 4096 })]
#[case::fixed(true, QueueSpec::FixedByteBounded { limit_bytes: 4096 })]
fn with_fixed_output_limit_sets_the_output_queues(
    #[case] fixed: bool,
    #[case] expected: QueueSpec,
) {
    let build = || PreadSlices::spill(SliceBufferPool::new(0), 4096);
    let step = build().with_fixed_output_limit(fixed);
    let (profile, default) = (step.profile(), build().profile());
    assert_eq!(profile.output_queues, vec![expected]);
    assert_eq!(
        (profile.name, profile.kind, profile.sticky, profile.branch_ordering),
        (default.name, default.kind, default.sticky, default.branch_ordering)
    );
    assert_eq!(step.new_worker_copy().profile().output_queues, vec![expected]);
}

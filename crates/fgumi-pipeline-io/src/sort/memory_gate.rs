//! The memory hand-off gate between sequential sorts of one chain.
//!
//! When one chain runs two sorts in sequence (an upstream, *main* sort whose
//! merge output feeds one or more *downstream* sorts), both draw on one
//! budget `M` (the resolved `--sort::max-memory`). The gate is that budget
//! and one shared value, `held`: the bytes of `M` the main sort still holds.
//! It starts at `M` (main is ingesting and may fill its whole buffer) and
//! only ever falls: main's merge publishes what it holds when it leaves setup
//! ([`GateMain`], `merge_hold_for`) and `0` when it finishes. A publish
//! is a `fetch_min`, so no publish, in any order, raises it.
//!
//! A downstream sort ([`GateReader`]) reads `held` when each of its runs
//! starts and sizes that run by [`run_limit_for`]:
//!
//! ```text
//! L(h) = max(E', (M - h) / n),   E' = max(1, min(E, M / n))
//! ```
//!
//! with `n` the downstream sorts sharing the gate (each takes an equal share)
//! and `E` the early limit ([`MemoryGate::default_early_limit`]:
//! `clamp(M / 16, 1, 512 MiB)`), so a downstream sort always makes progress
//! while main holds everything. The subtraction saturates and the division
//! rounds down. A sort's own `memory_limit` caps the result.
//!
//! **What it bounds.** Since `held` only falls, a stale read sees a larger
//! `h` and so a limit no larger than a fresh one. Every downstream run limit
//! is at most `max(E', (M - h) / n)`, so main's hold plus every downstream run
//! limit is at most `max(M, h + n × E')`: at most `M` once main has released
//! at least `n × E'`, and at most `M + n × E'` while main holds everything
//! (its single run resident through a serial merge). The hold main publishes
//! is its merge's worst case (`merge_hold_for`) unless that worst case is
//! above `M`, as `held` never exceeds `M`: a serial merge whose read-ahead
//! ceiling is above `M` (a small `M`, or very many runs), or a range fit
//! above `M` when `M` is under the serial read-ahead floor. The gate does not
//! count, and does not change, what each sort already holds beyond its run
//! limit: a sealed run still being framed and written, the block front's
//! one-block overshoot, and the pipeline queues.
//!
//! **Nothing waits on it.** A reader is one atomic load at a run boundary;
//! no step blocks, parks or retries on the gate, so it adds no edge to the
//! pipeline's wait graph. A main sort that never publishes (an error, a
//! cancelled run) leaves `held` where it was, and the downstream sorts keep
//! their current limits.
//!
//! **Orderings.** No data is published through `held`: it is a number read
//! on its own, so `Relaxed` would be sound. The code uses `AcqRel` for the
//! `fetch_min` and `Acquire` for the load, the convention of
//! [`RunLedger`](super::RunLedger), so a reader that sees a publish also
//! sees whatever main did before it.
//!
//! The upstream sort takes a [`GateMain`] on its front
//! (`SortBuffer::with_memory_gate_main` / `ReadBlocks::with_memory_gate_main`,
//! which spill the final run whenever a run is on disk, so a multi-run merge
//! holds its read-ahead ceiling, not the buffer) and on its merge
//! (`SortMerge::with_memory_gate_main`, which publishes); a downstream sort
//! takes a [`GateReader`] on its `SortBuffer`
//! (`SortBuffer::with_memory_gate_reader`). The chain builder creates a gate only for a chain
//! with a coordinate-sorted grouped output (a `runall` side output whose side sort is a
//! downstream sort) and another sort: the sort before `group` is the main sort, and the side
//! sort and `--realign`'s trailing sort are the downstream sorts.

use std::num::NonZeroU32;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use super::merge_mode::MergeMode;
use super::read_ahead_budget::ReadAheadBudget;

/// The largest early limit [`MemoryGate::default_early_limit`] returns.
const EARLY_LIMIT_CEIL: u64 = 512 << 20;

/// The early limit's share of the budget (`M / 16`).
const EARLY_LIMIT_DIVISOR: u64 = 16;

/// One per chain: the bytes the upstream sort still holds of the budget.
#[derive(Debug)]
pub struct MemoryGate {
    /// `M`, the budget the sorts share (bytes).
    budget: u64,
    /// `h`, what the upstream sort holds of it (bytes); only ever lowered.
    held: AtomicU64,
    /// Every publish's result, in order.
    #[cfg(test)]
    published: parking_lot::Mutex<Vec<u64>>,
}

impl MemoryGate {
    /// A gate over `budget` bytes, all of them held by the upstream sort.
    /// `budget` must be non-zero (a resolved `--sort::max-memory` always is).
    #[must_use]
    pub fn new(budget: u64) -> Arc<Self> {
        debug_assert!(budget > 0, "a memory gate needs a non-zero budget");
        Arc::new(Self {
            budget,
            held: AtomicU64::new(budget),
            #[cfg(test)]
            published: parking_lot::Mutex::new(Vec::new()),
        })
    }

    /// The budget the sorts share (bytes).
    #[must_use]
    pub fn budget(&self) -> u64 {
        self.budget
    }

    /// What the upstream sort holds now (bytes).
    #[must_use]
    pub fn held(&self) -> u64 {
        self.held.load(Ordering::Acquire)
    }

    /// Lower `held` to `bytes`; a value above the current one changes nothing.
    /// Returns what is held afterwards.
    pub fn publish(&self, bytes: u64) -> u64 {
        let after = self.held.fetch_min(bytes, Ordering::AcqRel).min(bytes);
        #[cfg(test)]
        self.published.lock().push(after);
        after
    }

    /// The early limit for a gate over `budget` bytes:
    /// `clamp(budget / 16, 1, 512 MiB)`, so a downstream sort writes at most
    /// about 16 runs per buffer while the upstream sort holds everything.
    #[must_use]
    pub fn default_early_limit(budget: u64) -> u64 {
        (budget / EARLY_LIMIT_DIVISOR).clamp(1, EARLY_LIMIT_CEIL)
    }

    /// What every publish left `held` at, in order.
    #[cfg(test)]
    pub(crate) fn published_for_test(&self) -> Vec<u64> {
        self.published.lock().clone()
    }
}

/// The upstream sort's handle: its fronts spill the last run, its merge
/// publishes.
#[derive(Clone, Debug)]
pub struct GateMain {
    gate: Arc<MemoryGate>,
    /// The sort's merge budget, from which the serial merge's read-ahead is
    /// derived.
    merge_memory: u64,
}

impl GateMain {
    /// The upstream sort's handle on `gate`. `merge_memory` is the sort's
    /// merge budget; the serial merge's read-ahead is derived from it. It must
    /// equal the merge memory the sort's `SpillReadPlanner` sizes that
    /// read-ahead from (`SpillReadPlanner::with_merge_memory`, else its
    /// `total_memory`), or the published hold is not the merge's ceiling:
    /// derive both from one value. Neither step sees the other's, so nothing
    /// checks it here.
    #[must_use]
    pub fn new(gate: &Arc<MemoryGate>, merge_memory: u64) -> Self {
        Self { gate: Arc::clone(gate), merge_memory }
    }

    /// Publish what the merge of `runs` spill runs and `resident_chunks`
    /// in-memory chunks holds as it leaves setup ([`merge_hold_for`]);
    /// returns what is held afterwards.
    pub(crate) fn publish_merge_hold(
        &self,
        mode: Option<&MergeMode>,
        resident_chunks: usize,
        runs: usize,
    ) -> u64 {
        let hold =
            merge_hold_for(mode, resident_chunks, runs, self.gate.budget(), self.merge_memory);
        self.gate.publish(hold)
    }

    /// Publish `0`: the merge has finished and holds nothing.
    pub(crate) fn release(&self) {
        self.gate.publish(0);
    }
}

/// A downstream sort's handle: sizes each of its runs from the gate.
#[derive(Clone, Debug)]
pub struct GateReader {
    gate: Arc<MemoryGate>,
    /// `n`, the downstream sorts sharing the gate.
    downstream: NonZeroU32,
    /// `E`, the early limit (bytes).
    early: u64,
    /// Names the sort in the log line.
    label: &'static str,
    /// Log a limit change at `info` (`--sort-stats`), else `debug`.
    info: bool,
    /// The last limit returned (logged only when it changes).
    last: Option<u64>,
    /// Every read's `(held, limit)`, shared by every clone.
    #[cfg(test)]
    reads: Arc<parking_lot::Mutex<Vec<(u64, u64)>>>,
}

impl GateReader {
    /// A downstream sort's handle on `gate`, one of `downstream` sorts
    /// sharing it, with early limit `early`; `label` names it in the log.
    #[must_use]
    pub fn new(
        gate: &Arc<MemoryGate>,
        downstream: NonZeroU32,
        early: u64,
        label: &'static str,
    ) -> Self {
        Self {
            gate: Arc::clone(gate),
            downstream,
            early,
            label,
            info: false,
            last: None,
            #[cfg(test)]
            reads: Arc::default(),
        }
    }

    /// Log each limit change at `info` (`--sort-stats`) instead of `debug`.
    #[must_use]
    pub fn with_sort_stats(mut self, on: bool) -> Self {
        self.info = on;
        self
    }

    /// The limit of a run starting now, at most `ceiling` (the sort's own
    /// `memory_limit`): one load of `held`, then [`run_limit_for`].
    pub fn run_limit(&mut self, ceiling: usize) -> usize {
        let held = self.gate.held();
        let rule = run_limit_for(self.gate.budget(), held, self.downstream, self.early);
        let limit = usize::try_from(rule).unwrap_or(usize::MAX).min(ceiling);
        #[cfg(test)]
        self.reads.lock().push((held, limit as u64));
        if let Some(line) = self.limit_line(held, limit as u64) {
            if self.info {
                log::info!("{line}");
            } else {
                log::debug!("{line}");
            }
        }
        limit
    }

    /// The log line for a run limit of `limit` read at `held`, or `None` when
    /// the limit did not change since the last read.
    fn limit_line(&mut self, held: u64, limit: u64) -> Option<String> {
        if self.last == Some(limit) {
            return None;
        }
        self.last = Some(limit);
        Some(format!(
            "Sort run limit ({}): {limit} bytes (upstream holds {held} of {})",
            self.label,
            self.gate.budget()
        ))
    }

    /// Every read's `(held, limit)`, across every clone of this reader.
    #[cfg(test)]
    pub(crate) fn reads_for_test(&self) -> Vec<(u64, u64)> {
        self.reads.lock().clone()
    }
}

/// The run limit of a downstream sort that is one of `downstream` sorts
/// sharing a gate over `budget` bytes, of which the upstream sort holds
/// `held`, with early limit `early`:
/// `max(max(1, min(early, budget / downstream)), (budget - held) / downstream)`,
/// the subtraction saturating and each division rounding down.
#[must_use]
pub fn run_limit_for(budget: u64, held: u64, downstream: NonZeroU32, early: u64) -> u64 {
    let n = u64::from(downstream.get());
    let floor = early.min(budget / n).max(1);
    floor.max(budget.saturating_sub(held) / n)
}

/// What the upstream sort's merge of `runs` spill runs holds as it leaves
/// setup, by its mode:
///
/// - with any resident chunk (a serial merge over an in-memory final run),
///   the whole `budget`: the run's arena stays live through the merge (a
///   gated main front keeps a resident chunk only when no run is on disk, so
///   no read-ahead adds to it; any that did would be above the budget,
///   which `held` never exceeds);
/// - a range merge, the fit's memory `fit.mem` plus any excess of the run
///   indexes' actual heap bytes over the fit's estimate of them (a range
///   merge spends no serial read-ahead: its reads are inside `fit.mem`);
/// - otherwise (a serial merge with every run on disk, or no run at all),
///   the serial merge's worst case above the buffer at `merge_memory` over
///   `runs` slots, [`ReadAheadBudget::ceiling`] (read-ahead plus each slot's
///   carried frame and cold decoded blocks), at most `budget`.
///
/// The range figure is not clamped here; [`MemoryGate::publish`] never
/// raises `held` above the budget.
#[must_use]
pub(crate) fn merge_hold_for(
    mode: Option<&MergeMode>,
    resident_chunks: usize,
    runs: usize,
    budget: u64,
    merge_memory: u64,
) -> u64 {
    if let Some(MergeMode::Range { inputs, fit, index_bytes, .. }) = mode {
        return fit.mem.saturating_add(index_bytes.saturating_sub(inputs.index_bytes(fit.stride)));
    }
    if resident_chunks > 0 {
        budget
    } else {
        ReadAheadBudget::resolve(merge_memory, runs).ceiling().min(budget)
    }
}

#[cfg(test)]
mod tests {
    use std::num::NonZeroU32;
    use std::sync::{Arc, Barrier};

    use rstest::rstest;

    use super::*;
    use crate::sort::{FitInputs, MergeMode, RangeBudget, RangeFit, SerialReason};

    const KIB: u64 = 1 << 10;
    const MIB: u64 = 1 << 20;

    fn n(v: u32) -> NonZeroU32 {
        NonZeroU32::new(v).expect("non-zero")
    }

    /// `max(max(1, min(E, M/n)), (M - h)/n)`, computed by hand per case.
    #[rstest]
    #[case::main_holds_everything(768 * MIB, 768 * MIB, 1, 48 * MIB, 48 * MIB)]
    // 768 - 200 = 568
    #[case::range_merge(768 * MIB, 200 * MIB, 1, 48 * MIB, 568 * MIB)]
    // 768 - 64 = 704
    #[case::serial_on_disk(768 * MIB, 64 * MIB, 1, 48 * MIB, 704 * MIB)]
    #[case::released(768 * MIB, 0, 1, 48 * MIB, 768 * MIB)]
    #[case::two_sorts_early(768 * MIB, 768 * MIB, 2, 48 * MIB, 48 * MIB)]
    // (768 - 200) / 2 = 284
    #[case::two_sorts_range(768 * MIB, 200 * MIB, 2, 48 * MIB, 284 * MIB)]
    // 768 / 2 = 384
    #[case::two_sorts_released(768 * MIB, 0, 2, 48 * MIB, 384 * MIB)]
    // min(600, 768 / 2) = 384
    #[case::early_above_the_share(768 * MIB, 768 * MIB, 2, 600 * MIB, 384 * MIB)]
    // 768 - 740 = 28 < 48
    #[case::free_below_early(768 * MIB, 740 * MIB, 1, 48 * MIB, 48 * MIB)]
    // 768 - 900 saturates to 0
    #[case::held_above_budget(768 * MIB, 900 * MIB, 1, 48 * MIB, 48 * MIB)]
    #[case::tiny_budget(30_000, 30_000, 1, 1_875, 1_875)]
    // (1_000_003 - 1) / 2 = 500_001
    #[case::rounds_down(1_000_003, 1, 2, 10, 500_001)]
    // max(1, min(0, 100)) = 1
    #[case::zero_early_still_progresses(100, 100, 1, 0, 1)]
    fn run_limit_follows_the_rule(
        #[case] budget: u64,
        #[case] held: u64,
        #[case] downstream: u32,
        #[case] early: u64,
        #[case] expected: u64,
    ) {
        assert_eq!(run_limit_for(budget, held, n(downstream), early), expected);
    }

    #[rstest]
    #[case::default_budget(768 * MIB, 48 * MIB)]
    #[case::tiny(30_000, 1_875)]
    // 8 / 16 = 0, raised to 1
    #[case::below_sixteen(8, 1)]
    // 16 GiB / 16 = 1 GiB, capped at 512 MiB
    #[case::capped(16 << 30, 512 * MIB)]
    fn default_early_limit_is_a_sixteenth(#[case] budget: u64, #[case] expected: u64) {
        assert_eq!(MemoryGate::default_early_limit(budget), expected);
    }

    /// What a mode case builds.
    #[derive(Clone, Copy, Debug)]
    enum Mode {
        /// `Range` with this `fit.mem` and the actual index bytes this much
        /// above the fit's estimate.
        Range {
            mem: u64,
            index_over: u64,
        },
        Serial(fn() -> SerialReason),
        Unset,
    }

    fn range_mode(mem: u64, index_over: u64) -> MergeMode {
        let inputs = FitInputs {
            k: 3,
            frames: 1_000,
            key_width: 8,
            raw_bytes: 64 * MIB,
            comp_bytes: 32 * MIB,
            max_frame_raw: 0,
        };
        let fit =
            RangeFit { stride: 4, window: 4, target_range_bytes: 8 * MIB, boundary_bytes: 0, mem };
        MergeMode::Range {
            budget: default_budget(),
            inputs,
            fit,
            index_bytes: inputs.index_bytes(fit.stride) + index_over,
        }
    }

    /// The range budget a serial reason names (unread by the rule).
    fn default_budget() -> RangeBudget {
        RangeBudget::new(768 * MIB, 64 * MIB)
    }

    /// Columns: the mode, resident chunks, spill runs, the budget `M`, the
    /// expected hold. The merge budget is 768 MiB, so `R = 64 MiB`; over
    /// three runs the serial ceiling is `R` (3 x 2 MiB cold + a 58 MiB pool)
    /// plus 3 carried 64 KiB frames plus 3 x 8 decoded 64 KiB blocks =
    /// 67,264 KiB.
    #[rstest]
    #[case::range(Mode::Range { mem: 200 * MIB, index_over: 0 }, 0, 3, 768 * MIB, 200 * MIB)]
    // 200 + 5
    #[case::range_index_over_its_estimate(
        Mode::Range { mem: 200 * MIB, index_over: 5 * MIB }, 0, 3, 768 * MIB, 205 * MIB
    )]
    // Unclamped here: `publish` clamps it to the budget.
    #[case::range_above_the_budget(
        Mode::Range { mem: 900 * MIB, index_over: 0 }, 0, 3, 768 * MIB, 900 * MIB
    )]
    #[case::forced_serial_on_disk(
        Mode::Serial(|| SerialReason::ForcedByEnv), 0, 3, 768 * MIB, 67_264 * KIB
    )]
    #[case::indexes_dropped(
        Mode::Serial(|| SerialReason::IndexesDropped { k: 3, budget: default_budget() }),
        0, 3, 768 * MIB, 67_264 * KIB
    )]
    #[case::unindexed_codec(
        Mode::Serial(|| SerialReason::SlotNotIndexed { file_id: 0 }), 0, 3, 768 * MIB, 67_264 * KIB
    )]
    #[case::range_did_not_fit(
        Mode::Serial(|| SerialReason::RangeDoesNotFit { k: 3, budget: default_budget() }),
        0, 3, 768 * MIB, 67_264 * KIB
    )]
    #[case::one_run_in_memory(Mode::Serial(|| SerialReason::NoSpill), 1, 0, 768 * MIB, 768 * MIB)]
    #[case::residual_pieces(
        Mode::Serial(|| SerialReason::ResidualInMemory { chunks: 4 }), 4, 3, 768 * MIB, 768 * MIB
    )]
    // No slot: the pool alone, `R`.
    #[case::empty_input(Mode::Serial(|| SerialReason::NoSpill), 0, 0, 768 * MIB, 64 * MIB)]
    #[case::no_planner_resident(Mode::Unset, 1, 0, 768 * MIB, 768 * MIB)]
    #[case::no_planner_on_disk(Mode::Unset, 0, 3, 768 * MIB, 67_264 * KIB)]
    // min(67,264 KiB, M = 32 MiB)
    #[case::read_ahead_above_the_budget(
        Mode::Serial(|| SerialReason::ForcedByEnv), 0, 3, 32 * MIB, 32 * MIB
    )]
    fn merge_hold_follows_the_mode(
        #[case] mode: Mode,
        #[case] resident_chunks: usize,
        #[case] runs: usize,
        #[case] budget: u64,
        #[case] expected: u64,
    ) {
        let mode = match mode {
            Mode::Range { mem, index_over } => Some(range_mode(mem, index_over)),
            Mode::Serial(reason) => Some(MergeMode::Serial(reason())),
            Mode::Unset => None,
        };
        assert_eq!(
            merge_hold_for(mode.as_ref(), resident_chunks, runs, budget, 768 * MIB),
            expected
        );
    }

    /// An all-on-disk serial merge holds its whole worst case above the
    /// buffer, [`ReadAheadBudget::ceiling`], however many runs it reads, unless
    /// that is above the budget. Columns: runs `k`, merge budget, gate budget
    /// `M`, expected hold in KiB; each as `k x cold + P` (read-ahead) `+ k x
    /// 64 KiB` (carried frames) `+ k x 512 KiB` (decoded blocks).
    #[rstest]
    // 64 MiB + 192 KiB + 1,536 KiB
    #[case::three_runs(3, 768 * MIB, 768 * MIB, 67_264)]
    // cold 256 KiB (the IOP floor), P = 48 MiB: 73 MiB + 6,400 KiB + 51,200 KiB
    #[case::a_hundred_runs(100, 768 * MIB, 768 * MIB, 132_352)]
    // 480 x 256 KiB + 48 MiB = 168 MiB, + 30,720 KiB + 245,760 KiB = 438 MiB
    #[case::four_hundred_eighty_runs(480, 768 * MIB, 768 * MIB, 448_512)]
    // R = 512 MiB, cold 2 MiB, P = 312 MiB: 512 MiB + 6,400 KiB + 51,200 KiB
    #[case::a_hundred_runs_at_the_r_cap(100, 8 << 30, 16 << 30, 581_888)]
    // 438 MiB, clamped to M
    #[case::above_the_budget(480, 768 * MIB, 256 * MIB, 262_144)]
    fn the_serial_hold_covers_the_read_ahead_ceiling(
        #[case] runs: usize,
        #[case] merge_memory: u64,
        #[case] budget: u64,
        #[case] expected_kib: u64,
    ) {
        let mode = MergeMode::Serial(SerialReason::ForcedByEnv);
        let hold = merge_hold_for(Some(&mode), 0, runs, budget, merge_memory);
        assert_eq!(hold, expected_kib * KIB);
        let ceiling = ReadAheadBudget::resolve(merge_memory, runs).ceiling();
        assert!(hold >= ceiling || hold == budget, "hold {hold} under the ceiling {ceiling}");
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "a memory gate needs a non-zero budget")]
    fn a_zero_budget_is_rejected() {
        let _ = MemoryGate::new(0);
    }

    /// Publishes in MiB, and `held` after each.
    #[rstest]
    #[case::decision_then_release(vec![200, 0], vec![200, 0])]
    #[case::above_the_budget(vec![900], vec![768])]
    #[case::release_then_late_decision(vec![0, 200], vec![0, 0])]
    #[case::repeated(vec![200, 200], vec![200, 200])]
    #[case::raise_refused(vec![64, 200], vec![64, 64])]
    fn publish_only_lowers(#[case] publishes: Vec<u64>, #[case] expected: Vec<u64>) {
        let gate = MemoryGate::new(768 * MIB);
        assert_eq!(gate.held(), 768 * MIB);
        let after: Vec<u64> = publishes.iter().map(|&p| gate.publish(p * MIB) / MIB).collect();
        assert_eq!(after, expected);
        let expected_bytes: Vec<u64> = expected.iter().map(|&e| e * MIB).collect();
        assert_eq!(gate.published_for_test(), expected_bytes);
        assert_eq!(gate.held(), *expected_bytes.last().expect("one publish at least"));
    }

    /// One operation of a linearization.
    #[derive(Clone, Copy, Debug)]
    enum Op {
        /// The reader starts a run.
        R,
        /// Main's decision: `publish(200 MiB)`.
        W1,
        /// Main's release.
        W2,
    }

    /// Every order of main's two writes (in program order) against a
    /// reader's two reads (in program order): `C(4, 2) = 6` linearizations.
    /// Limits in MiB at `n = 1`, `E = 48 MiB`, `M = 768 MiB`.
    #[rstest]
    #[case::both_reads_first([Op::R, Op::R, Op::W1, Op::W2], (48, 48))]
    #[case::read_decision_read([Op::R, Op::W1, Op::R, Op::W2], (48, 568))]
    #[case::read_then_both_writes([Op::R, Op::W1, Op::W2, Op::R], (48, 768))]
    #[case::decision_first([Op::W1, Op::R, Op::R, Op::W2], (568, 568))]
    #[case::reads_straddle_the_release([Op::W1, Op::R, Op::W2, Op::R], (568, 768))]
    #[case::both_writes_first([Op::W1, Op::W2, Op::R, Op::R], (768, 768))]
    fn every_order_of_two_writes_and_two_reads(#[case] order: [Op; 4], #[case] limits: (u64, u64)) {
        let gate = MemoryGate::new(768 * MIB);
        let main = GateMain::new(&gate, 768 * MIB);
        let mut reader = GateReader::new(&gate, n(1), 48 * MIB, "test");
        let mut read = Vec::new();
        for op in order {
            match op {
                Op::R => read.push(reader.run_limit(usize::MAX) as u64 / MIB),
                Op::W1 => {
                    gate.publish(200 * MIB);
                }
                Op::W2 => main.release(),
            }
        }
        assert_eq!((read[0], read[1]), limits);
        assert_eq!(gate.held(), 0);
    }

    /// A writer lowers `held` one byte at a time to 0 while two readers
    /// start runs: every reader sees `held` fall and its limit rise, whatever
    /// the interleaving. All three start at one barrier; the readers stop at
    /// `held == 0`, which the writer always reaches.
    #[test]
    fn concurrent_readers_see_held_fall_and_limits_rise() {
        const BUDGET: u64 = 10_000;
        let gate = MemoryGate::new(BUDGET);
        let start = Arc::new(Barrier::new(3));
        let writer = {
            let gate = Arc::clone(&gate);
            let start = Arc::clone(&start);
            std::thread::spawn(move || {
                start.wait();
                for held in (0..BUDGET).rev() {
                    gate.publish(held);
                }
            })
        };
        let readers: Vec<_> = (0..2)
            .map(|_| {
                let mut reader =
                    GateReader::new(&gate, n(1), MemoryGate::default_early_limit(BUDGET), "test");
                let start = Arc::clone(&start);
                std::thread::spawn(move || {
                    start.wait();
                    let (mut last_held, mut last_limit) = (u64::MAX, 0);
                    loop {
                        let held = reader.gate.held();
                        let limit = reader.run_limit(usize::MAX) as u64;
                        assert!(held <= last_held, "held rose: {last_held} -> {held}");
                        assert!(limit >= last_limit, "limit fell: {last_limit} -> {limit}");
                        (last_held, last_limit) = (held, limit);
                        if held == 0 {
                            break;
                        }
                    }
                    reader.reads_for_test()
                })
            })
            .collect();
        writer.join().expect("writer");
        for reader in readers {
            let reads = reader.join().expect("reader");
            assert!(reads.windows(2).all(|w| w[0].0 >= w[1].0 && w[0].1 <= w[1].1), "{reads:?}");
            assert_eq!(reads.last().expect("one read at least"), &(0, BUDGET));
        }
    }

    // 768 - 200 = 568 MiB, under or over the ceiling.
    #[rstest]
    #[case::ceiling_below(100 * MIB, 100 * MIB)]
    #[case::ceiling_above(1 << 40, 568 * MIB)]
    fn the_reader_honours_its_ceiling(#[case] ceiling: u64, #[case] expected: u64) {
        let gate = MemoryGate::new(768 * MIB);
        gate.publish(200 * MIB);
        let mut reader = GateReader::new(&gate, n(1), 48 * MIB, "test");
        let ceiling = usize::try_from(ceiling).expect("64-bit");
        assert_eq!(reader.run_limit(ceiling) as u64, expected);
        assert_eq!(reader.reads_for_test(), vec![(200 * MIB, expected)]);
    }

    #[test]
    fn limit_line_names_the_gate() {
        let gate = MemoryGate::new(1_000);
        gate.publish(400);
        let mut reader = GateReader::new(&gate, n(1), 62, "side sort");
        assert_eq!(
            reader.limit_line(400, 600),
            Some("Sort run limit (side sort): 600 bytes (upstream holds 400 of 1000)".to_string())
        );
        assert_eq!(reader.limit_line(400, 600), None, "an unchanged limit logs nothing");
        assert_eq!(
            reader.limit_line(0, 1_000),
            Some("Sort run limit (side sort): 1000 bytes (upstream holds 0 of 1000)".to_string())
        );
    }
}

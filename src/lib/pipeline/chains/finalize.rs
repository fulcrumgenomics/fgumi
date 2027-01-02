//! Post-pipeline cleanup hooks.

use std::sync::Arc;

use anyhow::Result;

use crate::pipeline::core::PipelineError;
use crate::pipeline::core::builder::{Pipeline, PipelineConfig};
use crate::pipeline::core::runtime::stats::PipelineStats;
use crate::termination;

// The bare `FinalizeHook` trait lives in `fgumi-pipeline-core` so CLI crates
// built directly on the pipeline core (e.g. `fgumi-sort-cli`) can implement it
// without redefining a parallel trait (X1-005). It is re-exported here so the
// canonical `crate::pipeline::chains::FinalizeHook` path — used by every
// in-crate `impl FinalizeHook` and by `BuiltPipeline` below — is unchanged.
pub use crate::pipeline::core::FinalizeHook;

/// Logs [`PipelineStats`] after the pipeline finishes, when
/// `--pipeline-stats` was requested. Builders construct this and push
/// it onto [`BuiltPipeline::finalize`] as the first hook (so it logs
/// before command-specific finalize hooks).
pub struct PipelineStatsFinalizeHook {
    pub stats: Arc<PipelineStats>,
}

impl FinalizeHook for PipelineStatsFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        crate::commands::common::log_new_pipeline_stats(Some(self.stats));
        Ok(())
    }
}

/// Logs wall-time elapsed since the hook was constructed. One instance is
/// registered per chain — by `ChainBuilder::build`, not by individual
/// `add_<stage>` methods — so for a fused multi-stage chain like
/// `[Group, Simplex]` a single line is logged rather than two lines each
/// reporting the full pipeline duration.
///
/// The `chain_label` identifies the chain shape in the log line, e.g.
/// `"dedup"` for a single-stage dedup chain or `"group→simplex"` for a
/// fused group+simplex chain.
pub struct StageTimingFinalizeHook {
    pub chain_label: String,
    pub start: std::time::Instant,
}

impl StageTimingFinalizeHook {
    /// Construct the hook with a static stage name and `start` captured now.
    ///
    /// Kept for unit tests and any call site that still uses static names;
    /// production code should prefer [`Self::new_with_label`].
    #[must_use]
    pub fn new(stage_name: &'static str) -> Self {
        Self { chain_label: stage_name.to_owned(), start: std::time::Instant::now() }
    }

    /// Construct the hook with an owned `chain_label` string and `start`
    /// captured at call time. `ChainBuilder::build` uses this form,
    /// generating the label from `spec.stages` (e.g. `"dedup"` or
    /// `"group→simplex"`).
    #[must_use]
    pub fn new_with_label(chain_label: String) -> Self {
        Self { chain_label, start: std::time::Instant::now() }
    }
}

impl FinalizeHook for StageTimingFinalizeHook {
    fn finalize(self: Box<Self>) -> Result<()> {
        let elapsed = self.start.elapsed();
        log::info!("Pipeline `{}` ran in {:.2}s", self.chain_label, elapsed.as_secs_f64());
        Ok(())
    }
}

/// Output of [`crate::pipeline::chains::build_for`]. The
/// caller calls [`BuiltPipeline::run`] which executes the pipeline and
/// drains the finalize hooks in order.
/// The slot a standalone sort's merge fills with its counts.
pub(crate) type SortStatsSlot = std::sync::Arc<parking_lot::Mutex<Option<fgumi_sort::SortStats>>>;

pub struct BuiltPipeline {
    pub pipeline: Pipeline,
    pub config: PipelineConfig,
    pub finalize: Vec<Box<dyn FinalizeHook>>,
    /// Hooks that run **only after a fully successful run** — the pipeline
    /// completed and every always-drain `finalize` hook succeeded.
    ///
    /// Use this for actions that publish a derived artifact from the output
    /// the run produced (e.g. a post-run summary computed from stats the run
    /// collected). On the error path the output is incomplete, so running
    /// these would publish a stale/partial artifact — the footgun the
    /// standalone `fgumi sort` flow guards against by gating such publication
    /// behind `run_result?`. A `.bai` sidecar for `SinkSpec::BamWithIndex` is
    /// NOT an example of this: it is written inline by the `WriteBgzfFile`
    /// sink as part of the run itself, not by a finalize hook.
    pub finalize_on_success: Vec<Box<dyn FinalizeHook>>,
    /// A standalone sort's summary counts, filled when its merge completes
    /// (`None` for any other chain).
    pub(crate) sort_stats_slot: Option<SortStatsSlot>,
    /// Per sort stage, the sort's queryname class table and the one its
    /// `SortMerge` merges against (test support: compared by pointer).
    #[cfg(test)]
    pub(crate) merge_class_tables: Vec<(
        std::sync::Arc<fgumi_sort::QnClassTable>,
        Option<std::sync::Arc<fgumi_sort::QnClassTable>>,
    )>,
    /// The class table the sort's `ConsolidateRuns` merges queryname jobs
    /// against (`None` without a consolidation tail; test support).
    #[cfg(test)]
    pub(crate) consolidation_class_table: Option<std::sync::Arc<fgumi_sort::QnClassTable>>,
    /// The sort's phase caps, `[phase1, phase2]` (test support).
    #[cfg(test)]
    pub(crate) sort_caps: [Option<std::sync::Arc<fgumi_pipeline_core::PhaseCap>>; 2],
    /// The `PreadSpillSlices` clone count the chain's spill read planner was
    /// built for (`None` without one; test support).
    #[cfg(test)]
    pub(crate) spill_eligible_clones: Option<usize>,
    /// Keeps a termination signal cancelling (rather than killing) the process
    /// while this pipeline, its steps and their temp state exist; its target is
    /// the pipeline's cancel handle. Declared last so a pipeline dropped unrun
    /// releases its steps (the aligner, sort temp directories) first.
    pub(crate) termination_scope: termination::Scope,
}

impl BuiltPipeline {
    /// Make `scope` this pipeline's termination scope, attaching the
    /// pipeline's cancel handle to it (invoked at once if a termination
    /// request is already pending), and drop the scope it replaces.
    ///
    /// Builders open `scope` before creating anything that needs cleanup, so a
    /// signal during the build is held until the pipeline exists to cancel.
    pub(crate) fn adopt_termination_scope(&mut self, scope: termination::Scope) {
        cancel_on_termination(&scope, &self.pipeline);
        self.termination_scope = scope;
    }

    /// Convenience: run the pipeline and drain finalize hooks in order.
    ///
    /// `finalize` hooks are *always* drained in a finally-style path, even
    /// when `Pipeline::run` fails: the hooks own the summary logging and
    /// checks that must happen regardless of how the run ended. They may log
    /// partial counts, but must not write a file or say a stage completed.
    /// Every hook is run even if an earlier hook errors, so one failing
    /// hook cannot prevent later cleanup. The first error encountered
    /// (pipeline run first, then hooks in registration order) is
    /// returned.
    ///
    /// `finalize_on_success` hooks run only once the run and every
    /// always-drain hook have succeeded — see the field docs. Metrics files and
    /// completion lines belong there. A termination request stops the hooks that
    /// have not started yet.
    ///
    /// # Errors
    ///
    /// Returns the first pipeline-run error or, if the pipeline
    /// succeeded, the first finalize-hook error.
    pub fn run(self) -> Result<()> {
        let BuiltPipeline {
            pipeline,
            config,
            finalize,
            finalize_on_success,
            sort_stats_slot: _,
            #[cfg(test)]
                merge_class_tables: _,
            #[cfg(test)]
                consolidation_class_table: _,
            #[cfg(test)]
                sort_caps: _,
            #[cfg(test)]
                spill_eligible_clones: _,
            termination_scope,
        } = self;
        // Held until the finalize hooks have drained.
        let _termination_scope = termination_scope;

        // Capture the run result but do not short-circuit: the finalize
        // hooks must still drain on the error path.
        // Format the error with Display (`{e}`), not Debug: `PipelineError`
        // carries hand-written, user-facing Display messages that a `{e:?}`
        // derived-struct dump would discard.
        let run_result = pipeline.run(config).map_err(run_error);

        drain_finalize(run_result, finalize, finalize_on_success)
    }
}

/// Make a termination request cancel `pipeline`: attach its cancel handle as
/// `scope`'s target (invoked at once if a request is already pending).
pub(crate) fn cancel_on_termination(scope: &termination::Scope, pipeline: &Pipeline) {
    let cancel = pipeline.cancel_handle();
    scope.on_cancel(move || cancel.cancel());
}

/// The command error for a failed `Pipeline::run`: `Pipeline::run: <e>`.
///
/// A cancellation keeps a typed [`termination::Cancelled`] source under the
/// same message, so `termination::conclude` can tell it from a real failure.
fn run_error(e: PipelineError) -> anyhow::Error {
    match e {
        PipelineError::Cancelled => {
            anyhow::Error::new(termination::Cancelled).context(format!("Pipeline::run: {e}"))
        }
        e => anyhow::anyhow!("Pipeline::run: {e}"),
    }
}

/// Drains every always-run finalize hook in registration order, then — only
/// if the run and all of those hooks succeeded — runs the success-gated hooks.
///
/// Always-run hooks are drained even on the `run_result == Err` path, and a
/// failing hook does not prevent later always-run hooks from running. The
/// pipeline-run error takes precedence over any hook error. Success-gated
/// hooks are skipped entirely unless everything above succeeded; once running,
/// the first of them to error short-circuits the rest (they publish derived
/// artifacts, so there is no "drain everything" obligation on their path). A
/// termination request that arrives in the meantime stops them too, but only
/// between hooks: one that is already running finishes.
fn drain_finalize(
    run_result: Result<()>,
    finalize: Vec<Box<dyn FinalizeHook>>,
    finalize_on_success: Vec<Box<dyn FinalizeHook>>,
) -> Result<()> {
    // Drain every always-run hook, keeping the first hook error.
    let mut first_hook_error: Option<anyhow::Error> = None;
    for hook in finalize {
        if let Err(e) = hook.finalize()
            && first_hook_error.is_none()
        {
            first_hook_error = Some(e);
        }
    }

    // The always-run hooks above log their summaries even when the run failed,
    // so say plainly that it did not complete. Logged last so it is the final word before the error, for a
    // reader of a log from a shell pipeline without `pipefail` (#1068).
    if let Err(e) = &run_result {
        if termination::is_cancellation(e) {
            log::warn!("Run cancelled; its output is incomplete");
        } else {
            log::error!("Run aborted ({e}); its output is incomplete");
        }
    }

    // The pipeline-run error takes precedence over hook errors. Resolve the
    // combined result of the run plus the always-run hooks first.
    run_result.and_then(|()| first_hook_error.map_or(Ok(()), Err))?;

    // Reached only on full success: now safe to publish derived artifacts.
    for hook in finalize_on_success {
        termination::check()?;
        hook.finalize()?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use std::sync::atomic::{AtomicUsize, Ordering};

    use super::*;

    /// Test hook that bumps a shared counter on finalize and optionally
    /// returns an error, so tests can assert every hook ran.
    struct CountingHook {
        ran: Arc<AtomicUsize>,
        fail: bool,
    }

    impl FinalizeHook for CountingHook {
        fn finalize(self: Box<Self>) -> Result<()> {
            self.ran.fetch_add(1, Ordering::SeqCst);
            if self.fail { Err(anyhow::anyhow!("hook failed")) } else { Ok(()) }
        }
    }

    fn counting_hook(ran: &Arc<AtomicUsize>, fail: bool) -> Box<dyn FinalizeHook> {
        Box::new(CountingHook { ran: Arc::clone(ran), fail })
    }

    /// A cancelled run keeps its message and is recognisable as a
    /// cancellation; any other failure is not. Either way the always-run hooks
    /// drain and no success hook runs.
    #[rstest::rstest]
    #[case::cancelled(PipelineError::Cancelled, true)]
    #[case::step_failure(
        PipelineError::Io { step: "S", source: std::io::Error::other("boom") },
        false
    )]
    fn run_error_classifies_cancellation(#[case] error: PipelineError, #[case] cancelled: bool) {
        let message = format!("Pipeline::run: {error}");
        let err = run_error(error);
        assert_eq!(err.to_string(), message);
        assert_eq!(termination::is_cancellation(&err), cancelled);

        let ran = Arc::new(AtomicUsize::new(0));
        let on_success = Arc::new(AtomicUsize::new(0));
        let result = drain_finalize(
            Err(err),
            vec![counting_hook(&ran, false)],
            vec![counting_hook(&on_success, false)],
        );
        assert_eq!(ran.load(Ordering::SeqCst), 1, "hooks drain on every error path");
        assert_eq!(on_success.load(Ordering::SeqCst), 0, "no success hook runs");
        assert_eq!(result.map_err(|e| termination::is_cancellation(&e)), Err(cancelled));
    }

    /// Makes [`termination::check`] report a request on this thread until dropped.
    struct TestRequest;

    impl TestRequest {
        fn raise() {
            termination::set_test_request_on_this_thread(true);
        }
    }

    impl Drop for TestRequest {
        fn drop(&mut self) {
            termination::set_test_request_on_this_thread(false);
        }
    }

    /// A termination request stops the success hooks that have not started: all
    /// of them when it arrives before the first, the rest when it arrives during
    /// one. The always-run hooks still drain.
    #[rstest::rstest]
    #[case::before_the_first(true, 0)]
    #[case::during_the_first(false, 1)]
    fn drain_finalize_stops_success_hooks_on_a_termination_request(
        #[case] before: bool,
        #[case] expected_runs: usize,
    ) {
        struct RequestingHook(Arc<AtomicUsize>);
        impl FinalizeHook for RequestingHook {
            fn finalize(self: Box<Self>) -> Result<()> {
                self.0.fetch_add(1, Ordering::SeqCst);
                TestRequest::raise();
                Ok(())
            }
        }

        let _reset = TestRequest;
        if before {
            TestRequest::raise();
        }
        let (always, first, second) = <(Arc<AtomicUsize>, Arc<_>, Arc<_>)>::default();
        let result = drain_finalize(
            Ok(()),
            vec![counting_hook(&always, false)],
            vec![Box::new(RequestingHook(Arc::clone(&first))), counting_hook(&second, false)],
        );
        assert!(termination::is_cancellation(&result.unwrap_err()));
        assert_eq!(always.load(Ordering::SeqCst), 1);
        assert_eq!(first.load(Ordering::SeqCst), expected_runs);
        assert_eq!(second.load(Ordering::SeqCst), 0);
    }

    /// The run's own error is reported, not that of an always-run hook which fails too
    /// (such as dedup's `tc` check).
    #[test]
    fn drain_finalize_reports_the_run_error_over_a_hook_error() {
        let ran = Arc::new(AtomicUsize::new(0));
        let result = drain_finalize(
            Err(anyhow::anyhow!("pipeline boom")),
            vec![counting_hook(&ran, true)],
            vec![],
        );
        assert_eq!(ran.load(Ordering::SeqCst), 1);
        assert_eq!(result.unwrap_err().to_string(), "pipeline boom");
    }

    #[test]
    fn drain_finalize_runs_all_hooks_when_pipeline_fails() {
        // Even though the pipeline "failed", all hooks must still run so
        // metrics drains / rejects finalization are not skipped.
        let ran = Arc::new(AtomicUsize::new(0));
        let hooks = vec![counting_hook(&ran, false), counting_hook(&ran, false)];
        let result = drain_finalize(Err(anyhow::anyhow!("pipeline boom")), hooks, vec![]);
        assert_eq!(ran.load(Ordering::SeqCst), 2, "all hooks should run on the error path");
        // The pipeline error takes precedence and is propagated.
        assert!(result.is_err());
        assert!(result.unwrap_err().to_string().contains("pipeline boom"));
    }

    #[test]
    fn drain_finalize_runs_later_hooks_after_a_failing_hook() {
        // A failing hook must not prevent later cleanup hooks from running.
        let ran = Arc::new(AtomicUsize::new(0));
        let hooks =
            vec![counting_hook(&ran, true), counting_hook(&ran, false), counting_hook(&ran, false)];
        let result = drain_finalize(Ok(()), hooks, vec![]);
        assert_eq!(ran.load(Ordering::SeqCst), 3, "all hooks should run despite an early failure");
        // With a successful run, the first hook error is surfaced.
        assert!(result.is_err());
        assert!(result.unwrap_err().to_string().contains("hook failed"));
    }

    #[test]
    fn drain_finalize_ok_when_run_and_hooks_succeed() {
        let ran = Arc::new(AtomicUsize::new(0));
        let hooks = vec![counting_hook(&ran, false)];
        let result = drain_finalize(Ok(()), hooks, vec![]);
        assert_eq!(ran.load(Ordering::SeqCst), 1);
        assert!(result.is_ok());
    }

    #[test]
    fn drain_finalize_runs_success_hooks_only_on_full_success() {
        // Success-gated hooks run once the pipeline and all always-run hooks
        // succeed.
        let always = Arc::new(AtomicUsize::new(0));
        let on_success = Arc::new(AtomicUsize::new(0));
        let result = drain_finalize(
            Ok(()),
            vec![counting_hook(&always, false)],
            vec![counting_hook(&on_success, false)],
        );
        assert!(result.is_ok());
        assert_eq!(always.load(Ordering::SeqCst), 1);
        assert_eq!(on_success.load(Ordering::SeqCst), 1, "success hook should run on full success");
    }

    #[test]
    fn drain_finalize_skips_success_hooks_when_pipeline_fails() {
        // A failed run must not run success-gated hooks — the output is
        // incomplete, so e.g. a `.bai` sidecar would be stale. The always-run
        // hooks still drain.
        let always = Arc::new(AtomicUsize::new(0));
        let on_success = Arc::new(AtomicUsize::new(0));
        let result = drain_finalize(
            Err(anyhow::anyhow!("pipeline boom")),
            vec![counting_hook(&always, false)],
            vec![counting_hook(&on_success, false)],
        );
        assert!(result.is_err());
        assert!(result.unwrap_err().to_string().contains("pipeline boom"));
        assert_eq!(always.load(Ordering::SeqCst), 1, "always-run hook still drains on failure");
        assert_eq!(on_success.load(Ordering::SeqCst), 0, "success hook must not run on failure");
    }

    #[test]
    fn drain_finalize_skips_success_hooks_when_an_always_hook_fails() {
        // If an always-run hook fails (even with a successful pipeline run),
        // the output is not trustworthy, so success-gated hooks are skipped.
        let always = Arc::new(AtomicUsize::new(0));
        let on_success = Arc::new(AtomicUsize::new(0));
        let result = drain_finalize(
            Ok(()),
            vec![counting_hook(&always, true)],
            vec![counting_hook(&on_success, false)],
        );
        assert!(result.is_err());
        assert!(result.unwrap_err().to_string().contains("hook failed"));
        assert_eq!(
            on_success.load(Ordering::SeqCst),
            0,
            "success hook must not run after a failure"
        );
    }

    #[test]
    fn drain_finalize_short_circuits_success_hooks_on_first_failure() {
        // Unlike the always-run list (which drains fully), the success-gated
        // hooks short-circuit: the first to error stops the rest. Pin that, so a
        // change to `?` semantics (e.g. draining all success hooks) is caught —
        // the second hook must NOT run, and the first hook's error propagates.
        let first = Arc::new(AtomicUsize::new(0));
        let second = Arc::new(AtomicUsize::new(0));
        let result = drain_finalize(
            Ok(()),
            vec![],
            vec![counting_hook(&first, true), counting_hook(&second, false)],
        );
        assert!(result.is_err());
        assert!(result.unwrap_err().to_string().contains("hook failed"));
        assert_eq!(first.load(Ordering::SeqCst), 1, "the first success hook ran");
        assert_eq!(
            second.load(Ordering::SeqCst),
            0,
            "the second success hook must be short-circuited by the first's failure"
        );
    }

    /// Issue #1068: the always-run hooks still log their partial counts and
    /// warnings after a failed run, so a pipeline run without
    /// `pipefail` could read the log as a success. A failed run must end with
    /// an explicit error saying it was aborted and its output is incomplete —
    /// logged after the hooks, so it is the last word.
    #[test]
    fn drain_finalize_logs_an_abort_after_the_hooks_on_a_failed_run() {
        use crate::commands::common::test_log_capture::{capture_logs, captured_with_level};

        struct LoggingHook;
        impl FinalizeHook for LoggingHook {
            fn finalize(self: Box<Self>) -> Result<()> {
                log::info!("Stage: 3 records written so far");
                Ok(())
            }
        }

        let _session = capture_logs();
        let result = drain_finalize(
            Err(anyhow::anyhow!("pipeline deadlock")),
            vec![Box::new(LoggingHook)],
            vec![],
        );
        assert!(result.is_err());

        let logs = captured_with_level();
        let counts = logs.iter().position(|(_, m)| m.contains("3 records written so far"));
        // Match this run's own cause: under plain `cargo test`, sibling tests that
        // drain a failed run log their own abort lines into the shared buffer.
        let aborted = logs.iter().position(|(level, m)| {
            *level == log::Level::Error
                && m.contains("aborted")
                && m.contains("incomplete")
                && m.contains("pipeline deadlock")
        });
        let (Some(counts), Some(aborted)) = (counts, aborted) else {
            panic!("expected a hook line and an abort error, got {logs:?}");
        };
        assert!(aborted > counts, "the abort must follow the hooks' lines: {logs:?}");
    }

    #[test]
    fn stage_timing_hook_finalize_succeeds() {
        // Construct the hook with a test stage name and immediately
        // finalize. Verifies the hook is wired correctly and produces
        // no error. The "Pipeline `X` ran in Ys" log line is emitted via
        // log::info!; the call path is exercised by this test.
        let hook = StageTimingFinalizeHook::new("test_stage");
        assert_eq!(hook.chain_label, "test_stage");
        let result = Box::new(hook).finalize();
        assert!(result.is_ok(), "StageTimingFinalizeHook::finalize should succeed: {result:?}");
    }

    #[test]
    fn stage_timing_hook_new_with_label() {
        // Verify that new_with_label stores the label correctly.
        let hook = StageTimingFinalizeHook::new_with_label("group→simplex".to_owned());
        assert_eq!(hook.chain_label, "group→simplex");
        let result = Box::new(hook).finalize();
        assert!(
            result.is_ok(),
            "StageTimingFinalizeHook::finalize (new_with_label) should succeed: {result:?}"
        );
    }

    #[test]
    fn pipeline_stats_hook_finalize_succeeds() {
        // Construct a PipelineStatsFinalizeHook with minimal stats
        // and finalize it. Verifies the hook wiring and that
        // finalize() succeeds without error.
        let stats: Arc<PipelineStats> = Arc::new(PipelineStats::new(vec!["test_step"]));
        let hook = PipelineStatsFinalizeHook { stats };
        let result = Box::new(hook).finalize();
        assert!(result.is_ok(), "PipelineStatsFinalizeHook::finalize should succeed: {result:?}");
    }
}

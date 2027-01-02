//! What the two half-mapped join steps share: `group`'s `JoinHalfMapped`
//! ([`super::group::join`]) and `dedup`'s `DedupJoin` ([`super::dedup_join`]).

use std::io;

use fgumi_bam_io::GroupKey;
use noodles::sam::Header;

use crate::half_mapped::block::{HeldBlock, JoinCounts};
use crate::half_mapped::output::{
    has_tc, is_lone_mate_keyed_first, is_resolved_by_earlier_join, set_unstamped_tc,
};
use crate::half_mapped::spill::is_cancellation;
use crate::half_mapped::{HalfMappedMode, is_half_mapped, is_lone_mate};
use crate::pipeline::core::PipelineSignal;
use crate::pipeline::core::step::StepOutcome;
use crate::template::Template;

/// Input batches a join step (`group`'s `JoinHalfMapped`, `dedup`'s `DedupJoin`) takes in one
/// dispatch. Taking several per dispatch saves the scheduling round trip on the step that every
/// group passes through in order.
pub(crate) const MAX_BATCHES_PER_CALL: usize = 8;

/// Where a contig's stream is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Phase {
    /// No full pair of the contig yet: half-mapped templates with the "first" `tc` are held.
    Head,
    /// Groups of pairs across contigs in the "cross-first" form, which the sort puts after the
    /// contig's half-mapped templates and before its pairs on one contig: no half-mapped template
    /// with the "first" `tc` may follow.
    Cross,
    /// Groups of full pairs on one contig.
    Pairs,
    /// A pair across contigs has been seen: every pair on one contig is behind.
    Tail,
}

/// Counts the half-mapped `templates` of a group of the tail keyed `key` late in `block`, leaving
/// them in place, and writes each as unstamped input is: one whose primary records carry a `tc`
/// fgumi does not read (as `fgumi clip` can leave) loses it there, and its secondary and
/// supplementary records grouped with it get the one-primary form at `key`, its mapped end
/// ([`set_unstamped_tc`]), as `fgumi zipper --no-half-mapped-join` writes them; one without is
/// left as it is. So running `group` or `dedup` again on the output, or `dedup` on `group`'s, takes
/// the template as unstamped again, with the fragments at its end, as this run did: the
/// one-primary form on its primaries would instead read as resolved by an earlier join, kept apart
/// from them. One that already has the one-primary form (resolved by an earlier join) is passed
/// through uncounted. A lone mate that kept the "first" `tc` (or an unmapped lone read that kept
/// it, which is not counted) is not unstamped: it is written as both joins write one wherever it
/// sits ([`HeldBlock::settle_lone_mate`]), so its form does not depend on what shares its group.
/// Any other lone mate is counted in `late_lone` too.
pub(crate) fn mark_late(
    block: &mut HeldBlock,
    key: &GroupKey,
    templates: &mut [Template],
) -> io::Result<()> {
    for template in templates {
        if is_lone_mate_keyed_first(template) {
            block.settle_lone_mate(key, template)?;
        } else if !is_resolved_by_earlier_join(template) && is_half_mapped(template) {
            block.count_late(is_lone_mate(template));
            if template.primary_reads().any(has_tc) {
                set_unstamped_tc(template, key)?;
            }
        }
    }
    Ok(())
}

/// A command with a half-mapped join, named in that join's warnings: the mix of stamped and
/// unstamped templates, and the templates that came too late to be joined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum JoinCommand {
    Group,
    Dedup,
}

impl JoinCommand {
    /// The command's name.
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Group => "group",
            Self::Dedup => "dedup",
        }
    }

    /// Where the command's metrics count the late templates: only `group`'s metrics have the
    /// half-mapped columns.
    fn late_column(self) -> &'static str {
        match self {
            Self::Group => " (column half_mapped_late)",
            Self::Dedup => "",
        }
    }

    /// `mode`, or [`HalfMappedMode::Separate`], with a warning, when `header` has both read groups
    /// with no `LB` and read groups with `LB:unknown`. The two are one library to the command but
    /// two to the sort, so at a position where both have reads the grouper has to gather every
    /// group, which the join cannot take.
    pub(crate) fn mode_for_libraries(
        self,
        mode: HalfMappedMode,
        header: &Header,
    ) -> HalfMappedMode {
        if mode != HalfMappedMode::Join || !fgumi_bam_io::mixes_unknown_and_missing_library(header)
        {
            return mode;
        }
        let processed = match self {
            Self::Group => "grouped",
            Self::Dedup => "deduplicated",
        };
        log::warn!(
            "The input has both read groups with no LB and read groups with LB:unknown, which are \
             one library but are sorted as two: half-mapped pairs are {processed} as with \
             --no-half-mapped-join. To join them, give every read group an LB"
        );
        HalfMappedMode::Separate
    }
}

/// Warns once for each cause of the half-mapped templates of `counts` that came too late to be
/// joined: lone mates ([`lone_mate_warning`]), and unstamped templates
/// ([`unstamped_input_warning`]; `mixed` when the input also has stamped ones and the run warned
/// about that), each with its own count.
pub(crate) fn warn_late(command: JoinCommand, counts: &JoinCounts, mixed: bool) {
    let lone = counts.late_lone;
    if lone > 0 {
        log::warn!("{}", lone_mate_warning(command, lone));
    }
    let unstamped = counts.late - lone;
    if unstamped > 0 {
        log::warn!("{}", unstamped_input_warning(command, unstamped, mixed));
    }
}

/// The one warning `command` gives for `lone` lone mates, which are never joined, whether they
/// kept the "first" stamp or not.
fn lone_mate_warning(command: JoinCommand, lone: u64) -> String {
    format!(
        "{lone} half-mapped templates came too late to be joined{column}: lone mates, whose other \
         primary read is missing, are never joined",
        column = command.late_column(),
    )
}

/// The one warning `command` gives for `late` half-mapped templates that are not lone mates: they
/// carry no stamp, so they were processed as with `--no-half-mapped-join`. When the input is
/// `mixed` (the run already warned that it mixes stamped and unstamped half-mapped templates,
/// with the causes and the remedy), it gives the count and refers to that warning.
fn unstamped_input_warning(command: JoinCommand, late: u64, mixed: bool) -> String {
    let (name, column) = (command.name(), command.late_column());
    if mixed {
        return format!(
            "{late} half-mapped templates were not joined{column}: they are the unstamped ones \
             of the input that mixes stamped and unstamped half-mapped templates (see the \
             warning above), so '{name}' processed them as with --no-half-mapped-join"
        );
    }
    format!(
        "{late} half-mapped templates were not joined{column}: they are not \
         stamped (no tc form from 'fgumi zipper' on them, as in output of 'fgumi zipper \
         --no-half-mapped-join' or '--skip-tc-tags', an older fgumi, or another tool), so \
         '{name}' processed them as with --no-half-mapped-join. To join them, re-run \
         'fgumi zipper' (without those options), then 'fgumi sort --order template-coordinate'"
    )
}

/// A join step's result, with a cancellation turned into the pipeline's own: the pipeline is
/// cancelled and the step reports no progress, so the run ends as cancelled rather than failed
/// (a step's error reaches the command as text, without its source).
pub(crate) fn settle_cancellation(
    signal: &PipelineSignal,
    result: io::Result<StepOutcome>,
) -> io::Result<StepOutcome> {
    match result {
        Err(error) if is_cancellation(&error) => {
            signal.cancel();
            Ok(StepOutcome::NoProgress)
        }
        result => result,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rstest::rstest;

    /// The end-of-run warning for unstamped half-mapped templates gives the count (and `group`'s
    /// column) and, unless the run already warned that the input mixes stamping, the causes and
    /// the fix; after that warning it refers to it instead of repeating them.
    #[rstest]
    #[case::group(
        JoinCommand::Group,
        false,
        "3 half-mapped templates were not joined (column half_mapped_late): they are not stamped \
         (no tc form from 'fgumi zipper' on them, as in output of 'fgumi zipper \
         --no-half-mapped-join' or '--skip-tc-tags', an older fgumi, or another tool), so 'group' \
         processed them as with --no-half-mapped-join. To join them, re-run 'fgumi zipper' \
         (without those options), then 'fgumi sort --order template-coordinate'"
    )]
    #[case::group_mixed(
        JoinCommand::Group,
        true,
        "3 half-mapped templates were not joined (column half_mapped_late): they are the \
         unstamped ones of the input that mixes stamped and unstamped half-mapped templates (see \
         the warning above), so 'group' processed them as with --no-half-mapped-join"
    )]
    #[case::dedup_mixed(
        JoinCommand::Dedup,
        true,
        "3 half-mapped templates were not joined: they are the unstamped ones of the input that \
         mixes stamped and unstamped half-mapped templates (see the warning above), so 'dedup' \
         processed them as with --no-half-mapped-join"
    )]
    fn unstamped_input_warning_text(
        #[case] command: JoinCommand,
        #[case] mixed: bool,
        #[case] expected: &str,
    ) {
        assert_eq!(unstamped_input_warning(command, 3, mixed), expected);
    }

    /// The lone-mate warning gives the count, and `group`'s column.
    #[rstest]
    #[case::group(
        JoinCommand::Group,
        "2 half-mapped templates came too late to be joined (column half_mapped_late): lone \
         mates, whose other primary read is missing, are never joined"
    )]
    #[case::dedup(
        JoinCommand::Dedup,
        "2 half-mapped templates came too late to be joined: lone mates, whose other primary \
         read is missing, are never joined"
    )]
    fn lone_mate_warning_text(#[case] command: JoinCommand, #[case] expected: &str) {
        assert_eq!(lone_mate_warning(command, 2), expected);
    }

    /// A cancellation from the join cancels the pipeline and reports no progress; any other
    /// result passes through, leaving the pipeline running.
    #[test]
    fn a_cancellation_cancels_the_pipeline() {
        let signal = PipelineSignal::new();
        let cancelled = io::Error::new(io::ErrorKind::Interrupted, crate::termination::Cancelled);
        assert_eq!(settle_cancellation(&signal, Err(cancelled)).unwrap(), StepOutcome::NoProgress);
        assert!(signal.is_cancelled());
        let other = PipelineSignal::new();
        let error = settle_cancellation(&other, Err(io::Error::other("boom"))).unwrap_err();
        assert_eq!(error.to_string(), "boom");
        assert_eq!(
            settle_cancellation(&other, Ok(StepOutcome::Progress)).unwrap(),
            StepOutcome::Progress
        );
        assert!(!other.is_cancelled());
    }
}

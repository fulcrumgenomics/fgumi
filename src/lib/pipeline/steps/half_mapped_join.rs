//! What the two half-mapped join steps share: `group`'s `JoinHalfMapped`
//! ([`super::group::join`]) and `dedup`'s `DedupJoin` ([`super::dedup_join`]).

use std::io;

use fgumi_bam_io::GroupKey;

use crate::half_mapped::block::{HeldBlock, JoinCounts};
use crate::half_mapped::output::{
    TailKey, has_tc, is_cross_first_form, is_first_form, is_lone_mate_keyed_first,
    is_resolved_by_earlier_join, set_unstamped_tc,
};
use crate::half_mapped::spill::{Codec, is_cancellation};
use crate::half_mapped::{is_half_mapped, is_lone_mate};
use crate::pipeline::core::PipelineSignal;
use crate::pipeline::core::step::StepOutcome;
use crate::template::Template;

/// Input batches a join step (`group`'s `JoinHalfMapped`, `dedup`'s `DedupJoin`) takes in one
/// dispatch. Taking several per dispatch saves the scheduling round trip on the step that every
/// group passes through in order.
pub(crate) const MAX_BATCHES_PER_CALL: usize = 8;

/// Held templates are resolved at most this many at a time, so resolving a whole contig never
/// reads every spilled template back at once.
pub(crate) const RESOLVE_CHUNK: usize = 4096;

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

/// Where on its contig a stamped record is out of place: what it comes after.
const AFTER_PAIRS: &str = "full pairs";
const AFTER_CROSS: &str = "pairs across contigs";
const AFTER_TAIL: &str = "reads keyed by one end";

/// Where on its far contig a molecule carried there is out of place: what it comes before or
/// after.
const BEFORE_PAIRS: &str = "before full pairs or pairs across contigs of its far contig";
const AFTER_FAR_TAIL: &str = "after reads keyed by one end of its far contig";
const BEFORE_LOWER: &str = "before reads of an earlier contig";
const AFTER_LATER_CARRIED: &str = "after a molecule carried to its far contig that sorts after it";

/// The error for stamped input not in the order it was stamped for, as after a sort by another
/// tool, which ignores `tc`: `template` (a `what`, stamped by `fgumi zipper`) comes after the
/// `after` of its contig. Joining it anyway would silently leave such templates unjoined.
/// `command` is the joining command.
fn misplaced(command: JoinCommand, what: &str, template: &Template, after: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "the {what} '{name}', stamped by 'fgumi zipper' to sort first on its contig, comes \
             after {after} of its contig: the records are not in the order they were stamped \
             for, as after a sort by another tool (such as samtools or fgbio), which ignores \
             the tc tag. Sort the input with 'fgumi sort --order template-coordinate' before \
             'fgumi {command}', or pass --no-half-mapped-join (under 'fgumi runall', \
             --{command}::no-half-mapped-join)",
            command = command.name(),
            name = String::from_utf8_lossy(template.name()),
        ),
    )
}

/// The error for input whose molecule carried to its far contig by an earlier `group` join, of
/// which `name` is a read, is not where `group` wrote it (after its far contig's pairs, before
/// its tail): it comes `place`, as after a sort by another tool, which ignores `tc`. `command`
/// is the joining command.
fn misplaced_carried(command: JoinCommand, name: &[u8], place: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "the molecule across contigs '{name}', written on its far contig by 'fgumi group' \
             with the carried tc form, comes {place}: the records are not in the order they \
             were written in, as after a sort by another tool (such as samtools or fgbio), which \
             ignores the tc tag. Sort the input with 'fgumi sort --order template-coordinate' \
             before 'fgumi {command}', or pass --no-half-mapped-join (under 'fgumi runall', \
             --{command}::no-half-mapped-join)",
            command = command.name(),
            name = String::from_utf8_lossy(name),
        ),
    )
}

/// What a join has seen of the current contig of stamped input, to fail at the first record out of
/// the order it was stamped for. Per contig, in order: the half-mapped templates with the "first"
/// `tc`, the pairs across contigs with the "cross-first" `tc`, the pairs on one contig (and pairs
/// across contigs without a form), the molecules an earlier `group` join carried to the contig (the
/// "carried" `tc`, in the order of their keys), then the groups keyed by one end. Shared by
/// `group`'s and `dedup`'s joins; the join keeps the [`Phase`] and calls the `saw_` methods as it
/// takes each kind of group.
#[derive(Debug, Default)]
pub(crate) struct StampedOrder {
    /// A group of pairs on one contig has been seen on the contig.
    pairs_seen: bool,
    /// A group keyed by one end that is not a head group has been seen on the contig: no pair
    /// across contigs in the "cross-first" form may follow.
    tail_seen: bool,
    /// The name of a read of the first molecule carried to the contig that the input has there:
    /// no pair and no head template may follow it.
    carried_seen: Option<Vec<u8>>,
    /// The key of the last molecule carried to the contig that the input has there: the next one
    /// must not sort before it.
    last_carried: Option<TailKey>,
}

impl StampedOrder {
    /// Records a group of pairs on one contig.
    pub(crate) fn saw_pairs(&mut self) {
        self.pairs_seen = true;
    }

    /// Records a group keyed by one end that is not a head group.
    pub(crate) fn saw_tail(&mut self) {
        self.tail_seen = true;
    }

    /// Records a molecule carried to the contig, of which `name` is a read, at the key `key`.
    pub(crate) fn saw_carried(&mut self, name: &[u8], key: TailKey) {
        if self.carried_seen.is_none() {
            self.carried_seen = Some(name.to_vec());
        }
        self.last_carried = Some(key);
    }

    /// Starts a new contig.
    pub(crate) fn reset(&mut self) {
        *self = Self::default();
    }

    /// Fails if the stream moves from contig `current` to `next`, a contig before it, after a
    /// molecule carried to `current`: that molecule sat on its lower contig.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] naming a read of the carried molecule.
    pub(crate) fn check_contig(
        &self,
        command: JoinCommand,
        current: Option<i32>,
        next: i32,
    ) -> io::Result<()> {
        match (&self.carried_seen, current) {
            (Some(name), Some(current)) if (0..current).contains(&next) => {
                Err(misplaced_carried(command, name, BEFORE_LOWER))
            }
            _ => Ok(()),
        }
    }

    /// Fails at the first template of `templates`, a group keyed `key` read in `phase`, that
    /// stamped input has out of place: a half-mapped template with the "first" `tc` after a full
    /// pair of its contig (a pair across contigs in the "cross-first" form included), or a pair
    /// across contigs in the "cross-first" form after a pair on one contig, after a pair across
    /// contigs not in that form, or after a group keyed by one end of its contig; a carried
    /// molecule out of place on its far contig. `carried` is the [`TailKey`] of the group if it is
    /// in the "carried" form
    /// ([`is_carried_group`](crate::half_mapped::output::is_carried_group)); `command` is named in
    /// the message.
    ///
    /// # Errors
    ///
    /// Returns [`io::ErrorKind::InvalidData`] naming the first such template.
    pub(crate) fn check(
        &self,
        command: JoinCommand,
        phase: Phase,
        key: &GroupKey,
        templates: &[Template],
        carried: Option<TailKey>,
    ) -> io::Result<()> {
        // Molecules carried to the contig by an earlier join come after its pairs and before its
        // tail, in the order of their keys; every pair of the contig (on one contig, cross-first,
        // or across contigs without a form) and every half-mapped template with the "first" `tc`
        // comes before them.
        if let Some(carried) = carried {
            let name = templates[0].name();
            if self.tail_seen {
                return Err(misplaced_carried(command, name, AFTER_FAR_TAIL));
            }
            if self.last_carried.is_some_and(|last| carried < last) {
                return Err(misplaced_carried(command, name, AFTER_LATER_CARRIED));
            }
        } else if let Some(name) = &self.carried_seen
            && (key.has_mate_position() || templates.iter().any(is_first_form))
        {
            return Err(misplaced_carried(command, name, BEFORE_PAIRS));
        }
        // Past the head, the pairs passed are pairs on one contig, or only pairs across contigs.
        let after_pairs = if self.pairs_seen { AFTER_PAIRS } else { AFTER_CROSS };
        if phase != Phase::Head
            && let Some(template) = templates.iter().find(|t| is_first_form(t))
        {
            return Err(misplaced(command, "half-mapped template", template, after_pairs));
        }
        // A group keyed by one end ends the pairs when molecules are carried to the contig: past
        // it, a pair across contigs comes after it.
        let after = match phase {
            Phase::Pairs => Some(after_pairs),
            Phase::Tail => Some(if self.tail_seen { AFTER_TAIL } else { after_pairs }),
            Phase::Head | Phase::Cross => self.tail_seen.then_some(AFTER_TAIL),
        };
        if let Some(after) = after
            && key.has_mate_position()
            && key.ref_id2 != key.ref_id1
            && let Some(template) = templates.iter().find(|t| is_cross_first_form(t))
        {
            return Err(misplaced(command, "pair across contigs", template, after));
        }
        Ok(())
    }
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
pub(crate) fn mark_late<T: Codec>(
    block: &mut HeldBlock<T>,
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

/// A command with a half-mapped join, named in that join's warnings (the mix of stamped and
/// unstamped templates, the templates that came too late to be joined) and in its errors on input
/// out of the order it was stamped for.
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

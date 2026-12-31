//! Holding a contig's half-mapped templates until every full pair that could share their end has
//! been seen.
//!
//! On stamped input (`fgumi zipper`, then `fgumi sort`), each contig's half-mapped templates arrive
//! before its full pairs, whose position groups then follow in template-coordinate order (lower end
//! ascending). A held template's end can be a full pair's lower end or its upper end. Once the
//! stream's lower position is past the held templates' end, every full pair with that end at either
//! position has been offered, so the templates there can be decided, all at once
//! ([`EndCopies::decide`]).
//!
//! The held ends and the distinct UMIs at each are kept in memory, whatever the budget; the
//! templates' records are parked in a [`RecordSpill`], which writes them to disk past its budget.
//! So memory decides only where records are kept, never what is written.

use std::collections::BTreeMap;
use std::io;

use fgumi_bam_io::GroupKey;
use fgumi_raw_bam::RawRecord;
use fgumi_umi::MoleculeId;

use super::copies::{EndCopies, Outcome};
use super::output::{is_lone_mate_keyed_first, set_one_primary_tc};
use super::set_aside::is_set_aside_id;
use super::spill::{Parked, RecordSpill, SpillDir};
use super::{EndEntries, EndReader, PairEnd, is_half_mapped};
use crate::template::Template;

/// Where a held end sorts: contig, position and strand, then library and cell.
type EndKey = (i32, i32, u8, u16, u64);

/// The templates held at one end.
struct HeldEnd {
    /// The key of the position group they were held from: their end, library and cell.
    key: GroupKey,
    copies: EndCopies,
    /// Their records, in the order they arrived, which is that of the outcomes.
    templates: Vec<Parked<Template>>,
    /// About the bytes it takes in memory, apart from the records parked.
    bytes: usize,
}

/// A held template whose molecule has been decided.
pub(crate) struct Resolved {
    /// The half-mapped template, its `MI` and `tc` not yet rewritten, parked: take it back with
    /// [`RecordSpill::take_all`] (through [`HeldBlock::records`]).
    pub(crate) template: Parked<Template>,
    /// The key of the position group it was held from (see [`HeldBlock::hold`]).
    pub(crate) key: GroupKey,
    /// The ordinal of the offered group the template joins and the molecule (with the strand
    /// suffix the template takes) it joins there, or `None` if it joins nothing.
    pub(crate) joined: Option<(u64, MoleculeId)>,
    /// Whether it is a copy of a pair: a molecule as close as any, whether it joins it or is as
    /// close to another, has a pair on its strand. `dedup` marks those.
    pub(crate) copies_pair: bool,
}

/// What became of the half-mapped templates, summed over every contig.
///
/// Every [`HeldBlock::hold`] and [`HeldBlock::count_late`] call counts once in `seen` and, once
/// resolved (at once for `count_late`), once in exactly one of `joined_lower`, `joined_upper`,
/// `ambiguous`, `no_match` and `late`, so `seen` is their sum when nothing is held. `joined_cross`
/// and `joined_chained` count again some of those joined.
#[derive(Default, Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) struct JoinCounts {
    /// Every template passed to [`HeldBlock::hold`] or counted by [`HeldBlock::count_late`].
    pub(crate) seen: u64,
    /// Joined to a group whose lower end is the template's end.
    pub(crate) joined_lower: u64,
    /// Joined to a group whose upper end is the template's end.
    pub(crate) joined_upper: u64,
    /// A copy, but as close to two molecules as to any ([`Outcome::Ambiguous`]).
    pub(crate) ambiguous: u64,
    /// Copies nothing (no group with its end, no UMI that links it, an unreadable UMI).
    pub(crate) no_match: u64,
    /// Counted by [`HeldBlock::count_late`]: never held (unstamped, a lone mate, one deferred from
    /// the head included, or otherwise not at the head of its contig).
    pub(crate) late: u64,
    /// Of `late`, the lone mates (a mapped read whose other primary read is missing), which no
    /// stamping would let a join match. The rest of `late` are unstamped. Not a metric.
    pub(crate) late_lone: u64,
    /// Of `joined_lower` and `joined_upper`, those joined to a group of pairs across contigs (one
    /// offered with an id of [`super::set_aside::SetAside`]).
    pub(crate) joined_cross: u64,
    /// Of `joined_lower` and `joined_upper`, those reached through another half-mapped template's
    /// UMI rather than a pair's.
    pub(crate) joined_chained: u64,
}

/// One contig's half-mapped templates, held until the input passes their end.
pub(crate) struct HeldBlock {
    reader: EndReader,
    ends: BTreeMap<EndKey, HeldEnd>,
    records: RecordSpill,
    counts: JoinCounts,
    /// About the bytes of the held ends in memory, apart from the records, and the most there were.
    key_bytes: usize,
    peak_key_bytes: usize,
}

impl HeldBlock {
    /// A block that reads and compares ends with `reader`, and keeps at most `record_budget` bytes
    /// of the held templates' records in memory.
    pub(crate) fn new(reader: EndReader, dir: &SpillDir, record_budget: usize) -> Self {
        Self {
            reader,
            ends: BTreeMap::new(),
            records: RecordSpill::new(dir.clone(), record_budget),
            counts: JoinCounts::default(),
            key_bytes: 0,
            peak_key_bytes: 0,
        }
    }

    /// Counts a half-mapped template the caller writes unjoined, without holding it: one that did
    /// not arrive at the head of its contig, or a lone mate deferred from there to the tail. It is
    /// counted in `seen` and `late`, and in `late_lone` if it is a lone mate.
    pub(crate) fn count_late(&mut self, lone: bool) {
        self.counts.seen += 1;
        self.counts.late += 1;
        self.counts.late_lone += u64::from(lone);
    }

    /// Writes `template`, a lone mate keyed "first" ([`is_lone_mate_keyed_first`]), as both joins
    /// write one wherever it sits (deferred by `group`, or in a group of the tail beside
    /// fragments at its end; `dedup` counts one held with a head group late the same way, and
    /// writes it with the one-primary form when it finishes the group): with the one-primary form
    /// of `tc` at `key`, its end, which sorts it there, and counted late once
    /// ([`Self::count_lone_mate_late`]) if it is half-mapped. An unmapped lone read is not
    /// half-mapped, so it is not counted, as without the stamp. The one-primary form also makes it resolved by an earlier join, so neither this run
    /// nor a later one on the output counts it again.
    ///
    /// # Errors
    ///
    /// Returns an error if a record's `tc` cannot be rewritten.
    pub(crate) fn settle_lone_mate(
        &mut self,
        key: &GroupKey,
        template: &mut Template,
    ) -> io::Result<()> {
        debug_assert!(is_lone_mate_keyed_first(template), "only lone mates keyed first");
        self.count_lone_mate_late(template);
        set_one_primary_tc(template, key)
    }

    /// Counts `template`, a lone mate keyed "first", late ([`Self::count_late`], as a lone mate)
    /// if it is half-mapped; an unmapped lone read is not, so it is not counted. The one place
    /// this rule lives, for [`Self::settle_lone_mate`] and a joiner that holds the lone mate with
    /// its head group and writes its `tc` later.
    pub(crate) fn count_lone_mate_late(&mut self, template: &Template) {
        if is_half_mapped(template) {
            self.count_late(true);
        }
    }

    /// Holds a half-mapped template of `contig`, of the position group keyed `key` (which gives its
    /// library and cell). Counts it in `seen`. The caller holds only templates at the head of
    /// their contig, before any full-pair group of it is offered; one found later is counted with
    /// [`HeldBlock::count_late`] instead.
    ///
    /// The template is held at its mapped read's end, read from the template, which is also the end
    /// its key records once resolved: the group's key is that end too, but the template is the
    /// authority. A template whose UMI cannot be read is held and resolves unjoined.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written.
    pub(crate) fn hold(
        &mut self,
        contig: i32,
        template: Template,
        key: &GroupKey,
    ) -> io::Result<()> {
        self.counts.seen += 1;
        let half = self.reader.read_half(&template, key);
        let (pos, strand) = match &half {
            Some(half) => (half.pos, u8::from(half.is_reverse())),
            None => mapped_end(&template),
        };
        let key =
            if pos == i32::MAX { *key } else { GroupKey { pos1: pos, strand1: strand, ..*key } };
        let template = self.records.park(template)?;
        let reader = self.reader;
        let slot = (contig, pos, strand, key.library_idx, key.cell_hash);
        let end = self.ends.entry(slot).or_insert_with(|| HeldEnd {
            key,
            copies: EndCopies::new(reader),
            templates: Vec::with_capacity(1),
            bytes: 0,
        });
        let fixed = if end.templates.is_empty() { size_of::<(EndKey, HeldEnd)>() } else { 0 };
        let bytes = fixed + size_of::<Parked<Template>>() + end.copies.push(half.as_ref());
        end.templates.push(template);
        end.bytes += bytes;
        self.key_bytes += bytes;
        self.peak_key_bytes = self.peak_key_bytes.max(self.key_bytes);
        Ok(())
    }

    /// Offers a full-pair position group keyed `key`, of ordinal `ordinal`, made of `templates`
    /// with their molecules assigned, to the templates held at either of its ends
    /// ([`EndCopies::offer`]). A group whose two ends are on different contigs, or that has no
    /// mate position, is not offered.
    ///
    /// Returns the position of the farthest end of the group where it links a held template (its
    /// upper end's position for an upper-end match, else its lower end's), or `None` when it links
    /// none, so the group may be written at once. Otherwise a template may join it, so the caller
    /// must keep the group's output until [`HeldBlock::resolve_through`] is called with a position
    /// past it.
    pub(crate) fn offer_reach(
        &mut self,
        ordinal: u64,
        key: &GroupKey,
        templates: &[Template],
    ) -> Option<i32> {
        if !key.has_mate_position() || key.ref_id1 != key.ref_id2 {
            return None;
        }
        let reader = self.reader;
        let mut reach = None;
        for second in [false, true] {
            // A pair whose two ends coincide has both at its first.
            if second && end_of(key, true) == end_of(key, false) {
                continue;
            }
            if self
                .offer_end(ordinal, key, second, || PairEnd::read(templates, key, reader, second))
            {
                reach = reach.max(Some(if second { key.pos2 } else { key.pos1 }));
            }
        }
        reach
    }

    /// Offers the lower end of `templates`, a group of pairs across contigs keyed `key`, of
    /// ordinal `ordinal`, as [`HeldBlock::offer_reach`] offers a group of pairs on one contig, so
    /// the two compete at that end. Returns whether it links any held template.
    pub(crate) fn offer_lower_end(
        &mut self,
        ordinal: u64,
        key: &GroupKey,
        templates: &[Template],
    ) -> bool {
        let reader = self.reader;
        self.offer_end(ordinal, key, false, || PairEnd::read(templates, key, reader, false))
    }

    /// Whether any template is held at the upper end of `key`.
    pub(crate) fn holds_upper_end(&self, key: &GroupKey) -> bool {
        key.has_mate_position() && self.ends.contains_key(&end_of(key, true))
    }

    /// Offers the far end of a group of pairs across contigs keyed `key`, of ordinal `ordinal`,
    /// whose far-end UMIs are `entries`, as [`HeldBlock::offer_lower_end`] offers its lower end.
    pub(crate) fn offer_far_end(&mut self, ordinal: u64, key: &GroupKey, entries: &EndEntries) {
        let reader = self.reader;
        self.offer_end(ordinal, key, true, || PairEnd::from_entries(entries, reader));
    }

    /// Offers the UMIs `read` reads at one end of the group keyed `key` (its upper end if
    /// `second`), of ordinal `ordinal`, to the templates held there, if any are. Returns whether
    /// it links any.
    fn offer_end(
        &mut self,
        ordinal: u64,
        key: &GroupKey,
        second: bool,
        read: impl FnOnce() -> PairEnd,
    ) -> bool {
        key.has_mate_position()
            && self
                .ends
                .get_mut(&end_of(key, second))
                .is_some_and(|held| held.copies.offer(&read(), ordinal, second))
    }

    /// Resolves the templates held at the first end strictly before `(contig, lower_pos)`, in the
    /// order they arrived; call it again until it gives `None`. Ends come in the order of their
    /// position, strand, library and cell. Call it with the lower position of each new position
    /// group before offering it: every full pair with an end before that position at either end has
    /// then been offered.
    pub(crate) fn resolve_through(&mut self, contig: i32, lower_pos: i32) -> Option<Vec<Resolved>> {
        let first = self.ends.first_entry()?;
        (*first.key() < (contig, lower_pos, 0, 0, 0))
            .then(|| first.remove())
            .map(|end| self.resolve(end))
    }

    /// Resolves the templates held at the first end left, as [`HeldBlock::resolve_through`]; call
    /// it again until it gives `None`. The block is then ready for the next contig; the counts
    /// carry on.
    pub(crate) fn finish_contig(&mut self) -> Option<Vec<Resolved>> {
        let (_, end) = self.ends.pop_first()?;
        Some(self.resolve(end))
    }

    /// Parks `template` with the block's held records, to take back through
    /// [`HeldBlock::records`].
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written.
    pub(crate) fn park(&mut self, template: Template) -> io::Result<Parked<Template>> {
        self.records.park(template)
    }

    /// The block's parked records, for the caller's own parked values.
    pub(crate) fn records(&mut self) -> &mut RecordSpill {
        &mut self.records
    }

    /// The counts so far, over every contig.
    pub(crate) fn counts(&self) -> JoinCounts {
        self.counts
    }

    /// About the most bytes the held ends took in memory at once, apart from the records.
    pub(crate) fn peak_key_bytes(&self) -> usize {
        self.peak_key_bytes
    }

    /// Decides the templates of `end`, and counts them.
    fn resolve(&mut self, end: HeldEnd) -> Vec<Resolved> {
        let HeldEnd { key, copies, templates, bytes } = end;
        self.key_bytes -= bytes;
        let counts = &mut self.counts;
        let resolved = copies.decide().zip(templates).map(|(outcome, template)| {
            let copies_pair = match outcome {
                Outcome::Joined { strand_has_pair, .. }
                | Outcome::Ambiguous { strand_has_pair } => strand_has_pair,
                Outcome::NoMatch => false,
            };
            let joined = match outcome {
                Outcome::Joined { ordinal, via_upper_end, molecule, chained, .. } => {
                    counts.joined_lower += u64::from(!via_upper_end);
                    counts.joined_upper += u64::from(via_upper_end);
                    counts.joined_cross += u64::from(is_set_aside_id(ordinal));
                    counts.joined_chained += u64::from(chained);
                    Some((ordinal, molecule))
                }
                Outcome::Ambiguous { .. } => {
                    counts.ambiguous += 1;
                    None
                }
                Outcome::NoMatch => {
                    counts.no_match += 1;
                    None
                }
            };
            Resolved { template, key, joined, copies_pair }
        });
        resolved.collect()
    }
}

/// Where templates held at one end of `key`, its upper end if `second`, sort.
fn end_of(key: &GroupKey, second: bool) -> EndKey {
    let (contig, pos, strand) = if second {
        (key.ref_id2, key.pos2, key.strand2)
    } else {
        (key.ref_id1, key.pos1, key.strand1)
    };
    (contig, pos, strand, key.library_idx, key.cell_hash)
}

/// The position and strand of the mapped primary read of `template`, for one whose UMI cannot be
/// read; `(i32::MAX, 0)` if it has no mapped primary read, so it resolves only at the end of the
/// contig.
fn mapped_end(template: &Template) -> (i32, u8) {
    template.r1().into_iter().chain(template.r2()).find(|read| !read.is_unmapped()).map_or(
        (i32::MAX, 0),
        |read: &RawRecord| {
            (fgumi_raw_bam::unclipped_5prime_from_raw_bam(read), u8::from(read.is_reverse()))
        },
    )
}
#[cfg(test)]
mod tests {
    use super::*;

    use crate::assigner::Strategy;
    use crate::half_mapped::tests::{
        cross_pair_template, half_template, half_template_on, pair_template_at, reader_within,
    };
    use fgumi_raw_bam::SamTag;
    use rstest::rstest;

    use MoleculeId::Single;

    /// One call on the block and what it should give.
    enum Step {
        /// `hold` on contig 0.
        Hold(Template),
        /// `offer_reach` of a group with ordinal, key and templates; whether it found a candidate.
        Offer(u64, GroupKey, Vec<Template>, bool),
        /// `resolve_through(0, lower_pos)`; the templates it resolves.
        Through(i32, Vec<Outcome>),
        /// `finish_contig`; the templates it resolves.
        Finish(Vec<Outcome>),
    }

    /// A resolved template: its name and the group and molecule it joins (whether at the lower
    /// or the upper end, the counts say).
    type Outcome = (&'static str, Option<(u64, MoleculeId)>);

    /// An [`Outcome`] with the name owned, as read off a [`Resolved`].
    type Got = (String, Option<(u64, MoleculeId)>);

    use Step::{Finish, Hold, Offer, Through};

    /// How much the block may keep in memory.
    #[derive(Debug, Clone, Copy)]
    enum Budget {
        /// Everything in memory.
        Unlimited,
        /// Every template's records on disk.
        RecordsOnDisk,
    }

    /// A half-mapped template `name` with R1 mapped forward at 501.
    fn at_501(name: &str, umi: Option<&str>) -> Template {
        half_template(name, umi, 500, false, false)
    }

    /// A half-mapped template `name` with R2 mapped reverse with its 5' end at 710.
    fn at_710(name: &str, umi: Option<&str>) -> Template {
        half_template(name, umi, 700, true, true)
    }

    /// The key of the group of pairs with R1 forward at `lower` and R2 reverse ending at `upper`.
    fn group(lower: i32, upper: i32) -> GroupKey {
        GroupKey::paired(0, lower, 0, 0, upper, 1, 0, 0, 0)
    }

    /// A pair of that group with UMI `umi` and molecule `mi`.
    fn pair(name: &str, umi: &str, mi: MoleculeId, lower: i32, upper: i32) -> Template {
        pair_template_at(name, umi, mi, lower, upper)
    }

    fn block_with(reader: EndReader, budget: Budget) -> HeldBlock {
        let records = match budget {
            Budget::Unlimited => usize::MAX,
            Budget::RecordsOnDisk => 0,
        };
        HeldBlock::new(reader, &SpillDir::new(Vec::new()), records)
    }

    fn block(edits: u32, budget: Budget) -> HeldBlock {
        block_with(reader_within(Strategy::Adjacency, edits), budget)
    }

    /// The counts `[seen, joined_lower, joined_upper, ambiguous, no_match, late]`.
    fn counts(values: [u64; 6]) -> JoinCounts {
        let [seen, joined_lower, joined_upper, ambiguous, no_match, late] = values;
        JoinCounts {
            seen,
            joined_lower,
            joined_upper,
            ambiguous,
            no_match,
            late,
            joined_cross: 0,
            joined_chained: 0,
            late_lone: 0,
        }
    }

    /// Holds `template`.
    fn hold(block: &mut HeldBlock, contig: i32, template: Template, key: &GroupKey) {
        block.hold(contig, template, key).unwrap();
    }

    /// The names and joins of `resolved`, reading each template back.
    fn outcomes(block: &mut HeldBlock, resolved: Vec<Resolved>) -> Vec<Got> {
        resolved
            .into_iter()
            .map(|r| {
                let template = block.records().take(r.template).unwrap();
                (String::from_utf8_lossy(template.name()).into_owned(), r.joined)
            })
            .collect()
    }

    /// Every template still held, resolved.
    fn finish(block: &mut HeldBlock) -> Vec<Resolved> {
        std::iter::from_fn(|| block.finish_contig()).flatten().collect()
    }

    /// Every template resolved through `lower_pos`.
    fn through(block: &mut HeldBlock, lower_pos: i32) -> Vec<Resolved> {
        std::iter::from_fn(|| block.resolve_through(0, lower_pos)).flatten().collect()
    }

    fn expected(outcomes: &[Outcome]) -> Vec<Got> {
        outcomes.iter().map(|&(name, joined)| (name.to_owned(), joined)).collect()
    }

    /// Runs `script` on a block, checking each step, then checks the counts; the same whether
    /// the block keeps everything in memory or spills it.
    #[rstest]
    #[case::lower_end(1, vec![
        Hold(at_501("h", Some("AAA-CCG"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], true),
        Through(502, vec![("h", Some((1, Single(7))))]),
    ], counts([1, 1, 0, 0, 0, 0]))]
    #[case::upper_end(1, vec![
        Hold(at_710("h", Some("AAA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], true),
        Through(600, vec![]),
        Through(711, vec![("h", Some((1, Single(7))))]),
    ], counts([1, 0, 1, 0, 0, 0]))]
    #[case::lower_and_upper_end_of_one_group(1, vec![
        Hold(at_710("u", Some("AAA-CCC"))),
        Hold(at_501("l", Some("AAA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], true),
        Through(502, vec![("l", Some((1, Single(7))))]),
        Through(711, vec![("u", Some((1, Single(7))))]),
    ], counts([2, 1, 1, 0, 0, 0]))]
    #[case::two_groups_same_end_tie(1, vec![
        Hold(at_710("h", Some("AAA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(1), 501, 710)], true),
        Offer(2, group(520, 710), vec![pair("b", "AAA-CCC", Single(2), 520, 710)], true),
        Through(711, vec![("h", None)]),
    ], counts([1, 0, 0, 1, 0, 0]))]
    #[case::two_groups_tie_with_the_same_local_id(1, vec![
        Hold(at_710("h", Some("AAA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(0), 501, 710)], true),
        Offer(2, group(520, 710), vec![pair("b", "AAA-CCC", Single(0), 520, 710)], true),
        Through(711, vec![("h", None)]),
    ], counts([1, 0, 0, 1, 0, 0]))]
    #[case::two_groups_closer_wins(1, vec![
        Hold(at_710("h", Some("AAA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAT-CCC", Single(1), 501, 710)], true),
        Offer(2, group(520, 710), vec![pair("b", "AAA-CCC", Single(2), 520, 710)], true),
        Through(711, vec![("h", Some((2, Single(2))))]),
    ], counts([1, 0, 1, 0, 0, 0]))]
    #[case::out_of_edits(1, vec![
        Hold(at_501("h", Some("AGG-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], false),
        Through(502, vec![("h", None)]),
    ], counts([1, 0, 0, 0, 1, 0]))]
    #[case::two_contig_pair_ignored(1, vec![
        Hold(at_501("h", Some("AAA-CCC"))),
        Offer(
            1,
            GroupKey::paired(0, 501, 0, 1, 710, 1, 0, 0, 0),
            vec![pair("a", "AAA-CCC", Single(7), 501, 710)],
            false,
        ),
        Finish(vec![("h", None)]),
    ], counts([1, 0, 0, 0, 1, 0]))]
    #[case::other_lane_ignored(1, vec![
        Hold(at_501("h", Some("AAA-CCC"))),
        Offer(
            1,
            GroupKey::paired(0, 501, 0, 0, 710, 1, 1, 0, 0),
            vec![pair("a", "AAA-CCC", Single(7), 501, 710)],
            false,
        ),
        Through(502, vec![("h", None)]),
    ], counts([1, 0, 0, 0, 1, 0]))]
    #[case::missing_umi(4, vec![
        Hold(at_501("h", None)),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], false),
        Through(502, vec![("h", None)]),
    ], counts([1, 0, 0, 0, 1, 0]))]
    #[case::n_in_umi(4, vec![
        Hold(at_501("h", Some("ANA-CCC"))),
        Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], false),
        Through(502, vec![("h", None)]),
    ], counts([1, 0, 0, 0, 1, 0]))]
    #[case::finish_in_position_then_arrival_order(1, vec![
        Hold(at_710("x", Some("AAA-CCC"))),
        Hold(at_501("y", Some("AAA-CCC"))),
        Hold(at_501("z", None)),
        Hold(at_710("w", Some("AAA-CCC"))),
        Hold(at_501("v", Some("AAA-CCC"))),
        Finish(vec![("y", None), ("z", None), ("v", None), ("x", None), ("w", None)]),
    ], counts([5, 0, 0, 0, 5, 0]))]
    fn runs_script(
        #[case] edits: u32,
        #[case] steps: Vec<Step>,
        #[case] expected_counts: JoinCounts,
        #[values(Budget::Unlimited, Budget::RecordsOnDisk)] budget: Budget,
    ) {
        run(block(edits, budget), steps, expected_counts);
    }

    /// Runs `steps` on `block`, checking each, then checks the counts.
    fn run(mut block: HeldBlock, steps: Vec<Step>, expected_counts: JoinCounts) {
        let half_key = GroupKey::single(0, 0, 0, 0, 0, 0);
        for (i, step) in steps.into_iter().enumerate() {
            match step {
                Hold(template) => hold(&mut block, 0, template, &half_key),
                Offer(ordinal, key, templates, kept) => {
                    let reach = block.offer_reach(ordinal, &key, &templates);
                    assert_eq!(reach.is_some(), kept, "step {i}");
                }
                Through(lower_pos, want) => {
                    let got = through(&mut block, lower_pos);
                    assert_eq!(outcomes(&mut block, got), expected(&want), "step {i}");
                }
                Finish(want) => {
                    let got = finish(&mut block);
                    assert_eq!(outcomes(&mut block, got), expected(&want), "step {i}");
                }
            }
        }
        assert_eq!(block.counts(), expected_counts);
    }

    /// Across groups as within one, a copy joins under `paired` the molecule closer in the segment
    /// of its end, then in the whole UMI, and under any other strategy the one closer in the whole
    /// UMI, one as close leaving it unjoined. The copy reads `CCC-AAA` at 710 (R2 there); group 1's
    /// molecule is (1, 1) from it, and group 2's (0, 2) or (0, 1).
    #[rstest]
    #[case::paired_segment_closer_wins(
        Strategy::Paired,
        "AGG-CCC",
        Some((2, Single(2))),
        [1, 0, 1, 0, 0, 0]
    )]
    #[case::edit_whole_closer_wins(
        Strategy::Edit,
        "AGG-CCC",
        Some((1, Single(1))),
        [1, 0, 1, 0, 0, 0]
    )]
    #[case::adjacency_whole_closer_wins(
        Strategy::Adjacency,
        "AGG-CCC",
        Some((1, Single(1))),
        [1, 0, 1, 0, 0, 0]
    )]
    #[case::paired_same_whole_segment_closer_wins(
        Strategy::Paired,
        "AAG-CCC",
        Some((2, Single(2))),
        [1, 0, 1, 0, 0, 0]
    )]
    #[case::edit_same_whole_unjoined(Strategy::Edit, "AAG-CCC", None, [1, 0, 0, 1, 0, 0])]
    #[case::adjacency_same_whole_unjoined(Strategy::Adjacency, "AAG-CCC", None, [1, 0, 0, 1, 0, 0])]
    fn two_groups_rank_by_the_end_segment_only_under_paired(
        #[case] strategy: Strategy,
        #[case] second: &str,
        #[case] joined: Option<(u64, MoleculeId)>,
        #[case] expected_counts: [u64; 6],
        #[values(Budget::Unlimited, Budget::RecordsOnDisk)] budget: Budget,
    ) {
        let steps = vec![
            Hold(at_710("h", Some("AAA-CCC"))),
            Offer(1, group(501, 710), vec![pair("a", "AAA-CCT", Single(1), 501, 710)], true),
            Offer(2, group(520, 710), vec![pair("b", second, Single(2), 520, 710)], true),
            Through(711, vec![("h", joined)]),
        ];
        run(block_with(reader_within(strategy, 2), budget), steps, counts(expected_counts));
    }

    /// Resolving the end of a contig empties the block and starts a new contig; the counts carry
    /// on.
    #[rstest]
    fn counts_carry_across_contigs(
        #[values(Budget::Unlimited, Budget::RecordsOnDisk)] budget: Budget,
    ) {
        let mut block = block(1, budget);
        let key = GroupKey::single(0, 0, 0, 0, 0, 0);
        hold(&mut block, 0, at_501("a", Some("AAA-CCC")), &key);
        assert_eq!(block.offer_reach(1, &group(900, 950), &[]), None);
        assert_eq!(finish(&mut block).len(), 1);
        hold(&mut block, 1, at_501("b", Some("AAA-CCC")), &key);
        assert_eq!(finish(&mut block).len(), 1);
        assert_eq!(block.counts(), counts([2, 0, 0, 0, 2, 0]));
    }

    /// `offer_reach` gives the position of the farthest end of the group with a candidate, which
    /// is how long the group's output must be kept; and a resolved template carries the key it
    /// was held with, at its mapped end, and its records unchanged.
    #[rstest]
    #[case::lower_end(vec![at_501("l", Some("AAA-CCC"))], Some(501))]
    #[case::upper_end(vec![at_710("u", Some("AAA-CCC"))], Some(710))]
    #[case::both_ends(vec![at_501("l", Some("AAA-CCC")), at_710("u", Some("AAA-CCC"))], Some(710))]
    #[case::no_candidate(vec![at_501("l", Some("GGG-CCC"))], None)]
    fn offer_reach_is_the_farthest_matched_end(
        #[case] held: Vec<Template>,
        #[case] expected: Option<i32>,
        #[values(Budget::Unlimited, Budget::RecordsOnDisk)] budget: Budget,
    ) {
        let key = GroupKey::single(0, 501, 0, 0, 0, 7);
        let mut block = block(1, budget);
        let records: Vec<Vec<Vec<u8>>> = held
            .iter()
            .map(|t| t.records().iter().map(|r| r.as_ref().to_vec()).collect())
            .collect();
        for template in held {
            hold(&mut block, 0, template, &key);
        }
        let pairs = [pair("p", "AAA-CCC", Single(7), 501, 710)];
        assert_eq!(block.offer_reach(1, &group(501, 710), &pairs), expected);
        for resolved in finish(&mut block) {
            let template = block.records().take(resolved.template).unwrap();
            let (pos, strand) = mapped_end(&template);
            assert_eq!(resolved.key, GroupKey { pos1: pos, strand1: strand, ..key });
            let got: Vec<Vec<u8>> =
                template.records().iter().map(|r| r.as_ref().to_vec()).collect();
            assert!(records.contains(&got), "the records come back unchanged");
        }
    }

    /// A group of pairs across contigs is offered at its lower end and at its far end, each to
    /// the templates held on that end's contig; a template joins it at either end.
    #[rstest]
    fn a_pair_across_contigs_is_offered_at_either_end(
        #[values(Budget::Unlimited, Budget::RecordsOnDisk)] budget: Budget,
    ) {
        let key = GroupKey::paired(0, 501, 0, 2, 710, 1, 0, 0, 0);
        let pairs = [cross_pair_template("a", "AAA-CCC", Single(7), (0, 501), (2, 710))];
        let mut block = block(1, budget);
        hold(&mut block, 0, at_501("l", Some("AAA-CCC")), &GroupKey::single(0, 501, 0, 0, 0, 7));
        let far = half_template_on("f", Some("AAA-CCC"), (2, 700), true, true);
        hold(&mut block, 2, far, &GroupKey::single(2, 710, 1, 0, 0, 7));
        hold(&mut block, 0, at_710("o", Some("AAA-CCC")), &GroupKey::single(0, 710, 1, 0, 0, 7));
        assert!(block.offer_lower_end(1, &key, &pairs));
        let ends = EndEntries::read(&pairs, &key, block.reader, true);
        assert!(block.holds_upper_end(&key));
        block.offer_far_end(1, &key, &ends);
        let resolved = finish(&mut block);
        let got = outcomes(&mut block, resolved);
        let joined = Some((1, Single(7)));
        assert_eq!(got, expected(&[("l", joined), ("o", None), ("f", joined)]));
        assert_eq!(block.counts(), counts([3, 1, 1, 0, 1, 0]));
    }

    /// Under `--no-umi` every UMI is the same: a template copies the one molecule at its end, and
    /// is as close to each of several.
    #[rstest]
    #[case::one_molecule(1, Some((1, Single(0))), [1, 1, 0, 0, 0, 0])]
    #[case::many_molecules(100, None, [1, 0, 0, 1, 0, 0])]
    fn without_umis_a_copy_joins_only_a_lone_molecule(
        #[case] molecules: u64,
        #[case] joined: Option<(u64, MoleculeId)>,
        #[case] expected_counts: [u64; 6],
    ) {
        let key = GroupKey::single(0, 501, 0, 0, 0, 7);
        let reader = EndReader::for_strategy(*SamTag::RX, true, Strategy::Identity, 0, None);
        let mut block = block_with(reader, Budget::Unlimited);
        hold(&mut block, 0, at_501("h", None), &key);
        let pairs: Vec<Template> = (0..molecules)
            .map(|id| pair(&format!("p{id}"), "AAA-CCC", Single(id), 501, 710))
            .collect();
        assert_eq!(block.offer_reach(1, &group(501, 710), &pairs), Some(501));
        assert_eq!(finish(&mut block)[0].joined, joined);
        assert_eq!(block.counts(), counts(expected_counts));
    }

    /// A template linked only through another half-mapped one joins where that one does, and is
    /// counted as chained.
    #[rstest]
    fn a_chained_copy_joins_and_is_counted(
        #[values(Budget::Unlimited, Budget::RecordsOnDisk)] budget: Budget,
    ) {
        let steps = vec![
            Hold(at_501("far", Some("AAA-CGG"))),
            Hold(at_501("near", Some("AAA-CCG"))),
            Offer(1, group(501, 710), vec![pair("a", "AAA-CCC", Single(7), 501, 710)], true),
            Through(502, vec![("far", Some((1, Single(7)))), ("near", Some((1, Single(7))))]),
        ];
        let expected = JoinCounts { joined_chained: 1, ..counts([2, 2, 0, 0, 0, 0]) };
        run(block(1, budget), steps, expected);
    }

    /// The bytes of the held ends grow with them and are given back as they are resolved.
    #[test]
    fn key_bytes_follow_what_is_held() {
        let key = GroupKey::single(0, 0, 0, 0, 0, 0);
        let mut block = block(1, Budget::RecordsOnDisk);
        hold(&mut block, 0, at_501("a", Some("AAA-CCC")), &key);
        let one = block.peak_key_bytes();
        hold(&mut block, 0, at_710("b", Some("AAA-CCC")), &key);
        assert_eq!((one > 0, block.peak_key_bytes()), (true, 2 * one));
        assert_eq!(finish(&mut block).len(), 2);
        assert_eq!((block.key_bytes, block.peak_key_bytes()), (0, 2 * one));
    }

    /// The copy `AAA-CCC` (R1 mapped at 501) is offered a molecule of each of several groups in
    /// turn; it joins the closest, and two groups as close leave it unjoined. Under `paired`,
    /// `AAA-CCT` (0, 1) is closer than `AAT-CCC` (1, 1); under any other strategy the two are as
    /// close.
    #[rstest]
    #[case::tie_then_better(
        Strategy::Adjacency,
        &["AAT-CCC", "AAT-CCC", "AAA-CCC"],
        Some((2, Single(9))),
        [1, 1, 0, 0, 0, 0],
    )]
    #[case::better_then_tie(
        Strategy::Adjacency,
        &["AAA-CCC", "AAT-CCC", "AAA-CCC"],
        None,
        [1, 0, 0, 1, 0, 0],
    )]
    #[case::first_best_survives(
        Strategy::Adjacency,
        &["AAA-CCC", "AAT-CCC", "AAA-CCT"],
        Some((0, Single(9))),
        [1, 1, 0, 0, 0, 0],
    )]
    #[case::paired_segment_before_whole(
        Strategy::Paired,
        &["AAT-CCC", "AAA-CCT"],
        Some((1, Single(9))),
        [1, 1, 0, 0, 0, 0],
    )]
    #[case::adjacency_whole_only_tie(
        Strategy::Adjacency,
        &["AAT-CCC", "AAA-CCT"],
        None,
        [1, 0, 0, 1, 0, 0],
    )]
    fn the_closest_of_several_groups_wins(
        #[case] strategy: Strategy,
        #[case] umis: &[&str],
        #[case] expected: Option<(u64, MoleculeId)>,
        #[case] expected_counts: [u64; 6],
        #[values(Budget::Unlimited, Budget::RecordsOnDisk)] budget: Budget,
    ) {
        let mut block = block_with(reader_within(strategy, 1), budget);
        let template = at_501("h", Some("AAA-CCC"));
        hold(&mut block, 0, template, &GroupKey::single(0, 501, 0, 0, 0, 0));
        for (ordinal, umi) in (0u64..).zip(umis) {
            let pairs = [pair("p", umi, Single(9), 501, 710)];
            assert_eq!(block.offer_reach(ordinal, &group(501, 710), &pairs), Some(501));
        }
        let done = finish(&mut block);
        assert_eq!(done.iter().map(|r| r.joined).collect::<Vec<_>>(), [expected]);
        assert_eq!(block.counts(), counts(expected_counts));
    }

    /// With every record on disk, many templates at many ends resolve exactly as in memory: same
    /// joins, same order, same records.
    #[test]
    fn many_spilled_templates_resolve_as_in_memory() {
        let key = GroupKey::single(0, 0, 0, 0, 0, 0);
        let script = |budget: Budget| {
            let mut block = block(1, budget);
            // Arrival order is not end order: the ends cycle over 40 positions.
            for i in 0..600u32 {
                let pos = 500 + i32::try_from(i * 7 % 40).unwrap();
                let umi = ["AAA-CCC", "GGG-TTT", "ACG-TGC"][(i % 3) as usize];
                let name = format!("h{i}");
                let template = if i % 2 == 0 {
                    half_template(&name, Some(umi), pos, false, false)
                } else {
                    half_template(&name, Some(umi), pos - 9, true, true)
                };
                hold(&mut block, 0, template, &key);
            }
            let mut got = Vec::new();
            for lower in 501..560 {
                let resolved = through(&mut block, lower);
                got.extend(outcomes(&mut block, resolved));
                let pairs = [pair("p", "AAA-CCC", Single(1), lower, lower + 9)];
                block.offer_reach(u64::try_from(lower).unwrap(), &group(lower, lower + 9), &pairs);
            }
            let resolved = finish(&mut block);
            got.extend(outcomes(&mut block, resolved));
            (got, block.counts())
        };
        let (in_memory, counts) = script(Budget::Unlimited);
        assert_eq!(in_memory.len(), 600);
        assert!(counts.joined_lower > 0 && counts.joined_upper > 0, "{counts:?}");
        assert_eq!(script(Budget::RecordsOnDisk), (in_memory, counts));
    }
}

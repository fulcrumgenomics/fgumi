//! The ends of a sort's half-mapped templates, and what a template-coordinate sort or merge writes
//! about them on the pairs across contigs.
//!
//! `fgumi group` joins a half-mapped template to a pair with an end where its mapped read is. A pair
//! across contigs is keyed at its lower end, so the template at its far end comes later in the file,
//! and `group` would have to hold every such pair until then. The sort reads the whole file before
//! it writes any of it, so it can say which pairs have no half-mapped template at their far end: it
//! collects the mapped end of every template it keys in the "first" form of `tc`, and sets
//! [`TemplateCoordinateTag::NO_HALF_MAPPED_FAR`] on the pairs whose far end is not among them. Only
//! the reference, position and strand count, so the bit holds whatever makes two reads copies. The bit
//! only saves `group` work: left clear, it says nothing.

use std::sync::{Arc, OnceLock};

use ahash::AHashSet;
use fgumi_raw_bam::{RawRecordView, TemplateCoordinateTag, flags, mark_half_mapped_far_end};
use parking_lot::Mutex;

/// A mapped end: its reference ID, 1-based unclipped 5' position and strand, in one word.
fn pack((tid, pos, reverse): (i32, i32, bool)) -> u64 {
    (u64::from(tid.cast_unsigned()) << 33)
        | (u64::from(pos.cast_unsigned()) << 1)
        | u64::from(reverse)
}

/// The mapped end of the template `body` is a primary of, when it is half-mapped and stamped with
/// the "first" form of `tc`; see [`HalfMappedEnds`].
#[inline]
pub(crate) fn half_mapped_end(body: &[u8]) -> Option<u64> {
    let flag = RawRecordView::new(body).flags();
    let one_mapped = (flag & flags::UNMAPPED != 0) != (flag & flags::MATE_UNMAPPED != 0);
    if flag & flags::PAIRED == 0 || !one_mapped || !flags::is_primary(flag) {
        return None;
    }
    TemplateCoordinateTag::from_aux_data(fgumi_raw_bam::aux_data_slice(body))
        .filter(TemplateCoordinateTag::is_first)
        .map(|tc| pack((tc.tid1, tc.pos1, tc.neg1)))
}

/// The most distinct ends [`HalfMappedEnds`] keeps: as many as a hash table of 2^24 slots holds, which
/// is 151 MB, and half as much again while it grows to that size.
const MAX_ENDS: usize = (1 << 24) / 8 * 7;

/// The distinct mapped ends of one sort's stamped half-mapped templates: collected while its
/// records are keyed, then read while they are written.
///
/// Its memory is not part of the sort's `--max-memory`, but it is bounded: past `MAX_ENDS` distinct
/// ends it drops them all, and every pair across contigs is written as one that may have a
/// half-mapped template at its far end. `group` then holds more pairs, and joins the same ones. The
/// limit is a constant so that what a sort writes does not depend on its memory or threads.
#[derive(Debug)]
pub struct HalfMappedEnds {
    limit: usize,
    /// `None` once there were more than `limit`.
    collecting: Mutex<Option<AHashSet<u64>>>,
    /// The whole set, moved here by the first lookup.
    collected: OnceLock<Option<AHashSet<u64>>>,
}

impl Default for HalfMappedEnds {
    fn default() -> Self {
        Self::with_limit(MAX_ENDS)
    }
}

impl HalfMappedEnds {
    fn with_limit(limit: usize) -> Self {
        Self { limit, collecting: Mutex::new(Some(AHashSet::new())), collected: OnceLock::new() }
    }

    /// Adds `ends`.
    ///
    /// # Panics
    ///
    /// Panics after the first lookup: a record written before then could carry a wrong bit.
    pub(crate) fn extend(&self, ends: impl IntoIterator<Item = u64>) {
        let mut collecting = self.collecting.lock();
        assert!(self.collected.get().is_none(), "a record was keyed after the sort began writing");
        let Some(set) = collecting.as_mut() else { return };
        // One at a time: `AHashSet::extend` makes room for repeated ends too.
        for end in ends {
            if set.len() == self.limit && !set.contains(&end) {
                log::info!(
                    "More than {} distinct half-mapped ends: pairs across contigs are not marked as \
                     having none at their far end, so `fgumi group` will hold more of them",
                    self.limit
                );
                *collecting = None;
                return;
            }
            set.insert(end);
        }
    }

    /// Whether a half-mapped template is, or may be, at `end`.
    fn may_contain(&self, end: (i32, i32, bool)) -> bool {
        self.collected
            .get_or_init(|| self.collecting.lock().take())
            .as_ref()
            .is_none_or(|ends| ends.contains(&pack(end)))
    }
}

/// What a writer of sorted records does with [`TemplateCoordinateTag::NO_HALF_MAPPED_FAR`].
#[derive(Clone, Debug, Default)]
pub enum FarEndMark {
    /// Leave records as they are.
    #[default]
    Keep,
    /// Clear the bit: the inputs were sorted apart, so each one's bit says nothing of the others.
    Clear,
    /// Set the bit on the pairs whose far end is known not to be in the set, and clear it on the
    /// others.
    From(Arc<HalfMappedEnds>),
}

impl FarEndMark {
    /// Whether [`Self::apply`] may change a record.
    #[must_use]
    pub fn rewrites(&self) -> bool {
        !matches!(self, Self::Keep)
    }

    /// Applies this to `record`, a whole BAM record without its `block_size`.
    #[inline]
    pub fn apply(&self, record: &mut [u8]) {
        match self {
            Self::Keep => {}
            Self::Clear => mark_half_mapped_far_end(record, |_| false),
            Self::From(ends) => {
                mark_half_mapped_far_end(record, |tc| {
                    !ends.may_contain((tc.tid2, tc.pos2, tc.neg2))
                });
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use rstest::rstest;

    use super::*;

    const fn end(pos: i32) -> (i32, i32, bool) {
        (1, pos, false)
    }

    /// An end that was not collected is ruled out only while the distinct ends fit the limit,
    /// however they are split into batches and whatever their order.
    #[rstest]
    #[case::none(&[], true)]
    #[case::at_the_limit(&[1, 2, 3], true)]
    #[case::repeats_do_not_count(&[1, 2, 3, 3, 1, 2], true)]
    #[case::past_the_limit(&[1, 2, 3, 4], false)]
    #[case::repeats_then_past_the_limit(&[1, 1, 2, 3, 3, 4, 1], false)]
    fn ends_are_ruled_out_up_to_the_limit(
        #[case] positions: &[i32],
        #[case] rules_out: bool,
        #[values(1, 2, 7)] batch: usize,
        #[values(false, true)] reversed: bool,
    ) {
        let mut positions = positions.to_vec();
        if reversed {
            positions.reverse();
        }
        let ends = HalfMappedEnds::with_limit(3);
        for chunk in positions.chunks(batch) {
            ends.extend(chunk.iter().map(|&pos| pack(end(pos))));
        }
        for pos in positions {
            assert!(ends.may_contain(end(pos)), "a collected end is never ruled out");
        }
        assert_eq!(!ends.may_contain(end(9)), rules_out);
    }
}

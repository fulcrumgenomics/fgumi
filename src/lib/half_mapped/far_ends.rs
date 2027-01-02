//! The far ends of pairs across contigs, kept until the stream reaches their contig.
//!
//! A pair whose mates map to two contigs has a lower end, on the contig whose head it is read at,
//! and a far end, on a later contig. A half-mapped copy may share either. [`FarEnds`] keeps what
//! matching a copy at the far end needs, the key of the pairs' position group and their UMIs and
//! molecules at that end ([`EndEntries`]), and gives it back as the stream passes that position,
//! so those pairs compete with the far contig's own at the same end. `group` keeps the pairs
//! themselves until then too ([`super::set_aside`]); `dedup` writes them where they come.
//!
//! The keys and places are kept in memory; the UMIs are parked in the caller's [`RecordSpill`].

use std::collections::BTreeMap;
use std::io;

use fgumi_bam_io::GroupKey;

use super::spill::{Parked, RecordSpill};
use super::{EndEntries, EndReader};
use crate::template::Template;

/// Where a far end sorts: its contig, its position, then the id of its group.
type FarSlot = (i32, i32, u64);

/// The far ends of the groups of pairs across contigs read so far that the stream has not passed.
#[derive(Default)]
pub(crate) struct FarEnds {
    ends: BTreeMap<FarSlot, (GroupKey, Parked<EndEntries>)>,
}

impl FarEnds {
    /// Keeps the far end of `templates`, the group `id` of pairs across contigs keyed `key`, read
    /// with `reader`, its UMIs parked in `records`.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be written.
    pub(crate) fn insert(
        &mut self,
        records: &mut RecordSpill,
        id: u64,
        key: &GroupKey,
        templates: &[Template],
        reader: EndReader,
    ) -> io::Result<()> {
        let ends = records.park(EndEntries::read(templates, key, reader, true))?;
        self.ends.insert((key.ref_id2, key.pos2, id), (*key, ends));
        Ok(())
    }

    /// Takes the far ends on contig `tid` at positions up to `through`, each once, and calls
    /// `offer` with the id, key and UMIs of each whose key `wanted` accepts. Those of the others
    /// are dropped without being read back.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn pass(
        &mut self,
        records: &mut RecordSpill,
        tid: i32,
        through: i32,
        wanted: impl Fn(&GroupKey) -> bool,
        mut offer: impl FnMut(u64, &GroupKey, &EndEntries),
    ) -> io::Result<()> {
        let (first, last) = ((tid, i32::MIN, u64::MIN), (tid, through, u64::MAX));
        while let Some((&slot, _)) = self.ends.range(first..=last).next() {
            let (key, ends) = self.ends.remove(&slot).expect("found above");
            if wanted(&key) {
                let (_, _, id) = slot;
                offer(id, &key, &records.take(ends)?);
            } else {
                records.discard(&ends)?;
            }
        }
        Ok(())
    }

    /// Drops the far ends on the contigs before `tid`.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn drop_before(&mut self, records: &mut RecordSpill, tid: i32) -> io::Result<()> {
        while let Some(first) = self.ends.first_entry().filter(|first| first.key().0 < tid) {
            let (_, ends) = first.remove();
            records.discard(&ends)?;
        }
        Ok(())
    }

    /// Drops the far end of the group `id` keyed `key`, if it is still kept.
    ///
    /// # Errors
    ///
    /// Returns an error if a spill file cannot be read.
    pub(crate) fn discard(
        &mut self,
        records: &mut RecordSpill,
        id: u64,
        key: &GroupKey,
    ) -> io::Result<()> {
        match self.ends.remove(&(key.ref_id2, key.pos2, id)) {
            Some((_, ends)) => records.discard(&ends),
            None => Ok(()),
        }
    }

    /// Whether no far end is kept.
    #[cfg(test)]
    pub(crate) fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }

    /// The ids of the groups whose far ends are kept, in the order the stream reaches them.
    #[cfg(test)]
    pub(crate) fn ids(&self) -> Vec<u64> {
        self.ends.keys().map(|&(_, _, id)| id).collect()
    }

    /// The UMIs of the first far end kept.
    #[cfg(test)]
    pub(crate) fn first(&self) -> Option<&Parked<EndEntries>> {
        self.ends.values().next().map(|(_, ends)| ends)
    }
}

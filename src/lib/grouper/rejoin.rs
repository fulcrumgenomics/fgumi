//! The half-mapped templates (one primary mapped, its mate unmapped) of a
//! [`RecordPositionGrouper`](super::RecordPositionGrouper)'s input whose two primaries are apart,
//! and the groups held back while one waits for its other primary, so that each is grouped at its
//! mapped end as if its records had been next to each other.
//!
//! The two reads of such a template come apart only without `MC` on its unmapped read: without
//! it, `fgumi sort` places the unmapped read at its mate's leftmost position (its own `POS`), not
//! at the mate's unclipped 5' end, where it places the mapped read, and any template whose key
//! falls between the two sorts between them. Either read may come first:
//!
//! - **Unmapped read first** (the mate reverse, or clipped at its end): the unmapped read waits in
//!   a slot of its own, in its place among the groups, and the groups after it are held. When its
//!   mate comes it leaves the slot for the mate's group. The mate's unclipped 5' end lies at most
//!   its read length plus its deletions, skips and clipping past that position, so the read waits
//!   until the input passes its position plus [`UNMAPPED_FIRST_WINDOW_READS`] times the longest
//!   read seen so far.
//! - **Mapped read first** (the mate forward: clipped at its start, or with other templates at
//!   its position sorting between): the mapped read's group is held, with every group after it,
//!   until its unmapped mate joins it, next to its template's records, with the secondary and
//!   supplementary records of the template that follow the mate. The mate sorts at the mapped
//!   read's leftmost position, so it waits until the input passes that position, at most its
//!   leading clip past its group. Only a mapped read keyed from its own fields waits: one keyed
//!   by its `tc` tag shares that key with its mate, which the sort therefore places next to it.
//!
//! A read takes its waiting mate before the input's position is compared with any wait, so a mate
//! that comes next is always joined, however far past the window its own 5' end lies (a long
//! deletion or skip, hard clips, a read longer than twice the longest seen). Which read comes
//! first is decided by the primaries: a secondary or supplementary record keyed by its `tc` tag
//! ties with its template's mapped read and may come before both primaries, under `dedup`, which
//! keeps such records; it neither starts a wait nor ends its template's.
//!
//! **Blocks.** Positions rise through the input only within a block of template-coordinate order:
//! on each contig, the stamped half-mapped templates ("first" `tc`), the pairs with a stamped far
//! end on each other contig ("cross-first"), the pairs with their far end on each contig in turn,
//! the molecules carried from each lower contig, and the templates with one mapped primary, and
//! after every contig the unmapped templates. A position falls back to the contig's start where
//! one block ends and the next begins. The sort keys a template's two primaries alike apart from
//! their position, so it places them in one block, and a wait ends when the input leaves the
//! block it began in, as well as when the input passes its position within the block. The block
//! and position of a record are those of its `fgumi sort` key ([`Place`]).
//!
//! A read whose other primary does not come in time (missing from the input, or past the window,
//! as after a deletion longer than a read with other templates between) is grouped on its own:
//! the unmapped read in its place, where the template filter counts it as unmapped, and the mapped
//! read without it. Such reads are counted ([`PartedCounts`]) and reported in one warning per
//! kind at the end of the input.
//!
//! **What is held.** While a read waits, the groups after it are held; the oldest wait ends once
//! the input leaves its block or passes its window, so what is held at any time is the groups
//! whose sort position lies in one block within one window of the oldest waiting read: twice the
//! longest read for an unmapped read, the leading clip for a mapped read. That depends on the
//! read length and the depth there, not on the input's size, and it is not charged to
//! `--max-memory`.
//!
//! An unmapped read without `MC` grouped with its mate (joined, or next to it in the input) gets
//! the `MC` tag of its mate's CIGAR, as `fgumi zipper` would have given it, so that the output,
//! which has it beside its mate (first, when it is R1), stays in template-coordinate order.

use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};
use std::io;

use ahash::AHashMap;
use fgumi_bam_io::{DecodedRecord, GroupKey};
use fgumi_sort::{
    LibraryLookup, TidLayout, cb_hasher, extract_template_key_inline, is_keyed_by_tc,
};

use super::RawPositionGroup;

/// How far past the position of an unmapped read without `MC` its reverse mapped mate may sort,
/// in multiples of the longest read seen so far.
const UNMAPPED_FIRST_WINDOW_READS: i32 = 2;

/// What a [`RecordPositionGrouper`](super::RecordPositionGrouper) did with the half-mapped
/// templates whose primaries the input had apart.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub(super) struct PartedCounts {
    /// Templates whose primaries were joined.
    joined: u64,
    /// Unmapped reads without `MC` whose mapped mate did not come within their window.
    unmapped_left: u64,
    /// Forward mapped reads, keyed from their own fields, whose unmapped mate did not come by
    /// their leftmost position (where the sort places it). A reverse mapped read, or one keyed by
    /// its `tc` tag, never waits, so is never counted.
    mapped_left: u64,
}

/// Where a record sorts in template-coordinate order: its block (see the module docs), within
/// which positions only rise, and its 0-based position in it, those of its `fgumi sort` key
/// ([`fgumi_sort::TemplateKey::wide_block_and_pos1`]); every layout orders the blocks alike.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Place {
    block: u64,
    pos: i32,
}

/// Computes the [`Place`] of records.
struct Placer {
    libraries: LibraryLookup,
    hasher: ahash::RandomState,
}

impl Placer {
    fn new() -> Self {
        Self {
            libraries: LibraryLookup::from_header(&noodles::sam::Header::default()),
            hasher: cb_hasher(),
        }
    }

    /// The place of the record `raw`.
    ///
    /// This extracts the record's sort key again, though decode keyed it for grouping: its
    /// [`GroupKey`] has neither the sort's block nor the sort's position (which, for a record
    /// keyed by its `tc` tag or a half-mapped primary, is not its own `pos1`), and keeping the sort
    /// key from decode would grow every record of every command. [`Rejoin`] extracts it at most
    /// once per record, and only while a read waits or when a read may start to wait.
    fn place(&self, raw: &[u8]) -> Place {
        let (block, pos) =
            extract_template_key_inline(raw, &self.libraries, None, &self.hasher, TidLayout::Wide)
                .wide_block_and_pos1();
        Place { block, pos }
    }

    /// A hash of a template's name, to find its wait by.
    fn name_hash(&self, name: &[u8]) -> u64 {
        self.hasher.hash_one(name)
    }
}

/// A group, or the slot of an unmapped read waiting for its mate, held back in [`Rejoin`].
struct Held {
    serial: u64,
    key: GroupKey,
    records: Vec<DecodedRecord>,
    /// Records joined to the group, each after its template's record at the index given.
    joined: Vec<(usize, DecodedRecord)>,
    /// How many reads wait on it: the mapped reads of a group waiting for (or being joined by)
    /// their unmapped mates, or 1 for a slot whose read waits.
    waits: u32,
}

impl Held {
    /// The group to emit, if it has records.
    fn into_group(self) -> Option<RawPositionGroup> {
        let records = with_joined(self.records, self.joined);
        (!records.is_empty()).then_some(RawPositionGroup { group_key: self.key, records })
    }
}

/// `records` with each of `joined` right after the record at its index, records joined after one
/// record in the order they were joined.
fn with_joined(
    records: Vec<DecodedRecord>,
    mut joined: Vec<(usize, DecodedRecord)>,
) -> Vec<DecodedRecord> {
    if joined.is_empty() {
        return records;
    }
    joined.sort_by_key(|(after, _)| *after);
    let mut out = Vec::with_capacity(records.len() + joined.len());
    let mut joined = joined.into_iter().peekable();
    for (i, record) in records.into_iter().enumerate() {
        out.push(record);
        while let Some((_, record)) = joined.next_if(|(after, _)| *after == i) {
            out.push(record);
        }
    }
    out.extend(joined.map(|(_, record)| record));
    out
}

/// What a read waits for in [`Rejoin`].
#[derive(Debug, Clone, Copy)]
pub(super) enum Waiter {
    /// An unmapped read in the slot `slot`, waiting for its mapped mate.
    Unmapped { slot: u64 },
    /// A mapped read, at index `mate` of the group `group`, waiting for its unmapped mate, which
    /// goes after index `anchor`, its template's last record there.
    Mapped { group: u64, mate: usize, anchor: usize },
}

/// A read's wait in [`Rejoin`].
struct Wait {
    id: u64,
    name: Vec<u8>,
    waiter: Waiter,
}

/// The mapped read placed last, which waits for its unmapped mate once its template has passed.
struct Candidate {
    place: Place,
    /// Its 0-based leftmost position, where the sort places its mate.
    leftmost: i32,
    /// Its index in the current group.
    mate: usize,
}

/// Where the secondary and supplementary records that follow a read of the template placed last
/// go.
#[derive(Debug, Clone, Copy)]
enum Follow {
    /// Into the slot of its waiting unmapped read.
    Slot(u64),
    /// Into `group`, after index `anchor`, with the template's `key`: its unmapped read was just
    /// joined there, and the group is held until the template ends.
    Join { group: u64, anchor: usize, key: GroupKey },
}

/// The groups held back while half-mapped reads wait for their other primary (see the module
/// docs). The grouper keeps the current group; this keeps every group completed after a waiting
/// read, and the waits.
pub(super) struct Rejoin {
    /// Groups and unmapped-read slots completed while an earlier one waits, in input order. The
    /// front is emitted as soon as nothing waits on it. Serials are consecutive from the front.
    queue: VecDeque<Held>,
    /// Slots of unmapped reads that came while the current group was open: they follow it.
    /// Serials are consecutive, after the current group's.
    after_current: Vec<Held>,
    /// The serial of the current group, and whether one is open.
    current_serial: u64,
    current_open: bool,
    /// How many mapped reads of the current group wait for (or are being joined by) their
    /// unmapped mate.
    current_waits: u32,
    /// Records joined to the current group (see [`Held::joined`]).
    current_joined: Vec<(usize, DecodedRecord)>,
    /// The next serial to give a group or slot.
    next_serial: u64,
    /// The waits, by the hash of their template's name.
    waits: AHashMap<u64, Vec<Wait>>,
    /// The block every wait is in.
    block: Option<u64>,
    /// When each wait ends: the position in [`Self::block`] past which its other primary cannot
    /// come, the wait's id, and its name's hash. Entries of waits already ended are skipped.
    deadlines: BinaryHeap<Reverse<(i32, u64, u64)>>,
    /// The next id of a wait.
    next_wait: u64,
    candidate: Option<Candidate>,
    follow: Option<Follow>,
    /// The name of the record placed last: its template's.
    last_name: Vec<u8>,
    /// Whether a primary of the template placed last has been placed.
    primary_placed: bool,
    /// The [`Place`] of the record being placed, once computed.
    arriving: Option<Place>,
    /// The address of the raw bytes of the record being placed, to check that only it is
    /// placed through [`Self::arriving`].
    arriving_addr: usize,
    /// The longest read (`l_seq`) seen so far.
    max_read_len: i32,
    /// The widest window an unmapped read waited within.
    widest_window: i32,
    /// What was joined, and what was left without its mate.
    counts: PartedCounts,
    /// Whether the end-of-input warnings were logged.
    reported: bool,
    placer: Placer,
    /// A buffer for a mate's CIGAR.
    mate_cigar: Vec<u8>,
}

impl Rejoin {
    pub(super) fn new() -> Self {
        Self {
            queue: VecDeque::new(),
            after_current: Vec::new(),
            current_serial: 0,
            current_open: false,
            current_waits: 0,
            current_joined: Vec::new(),
            next_serial: 0,
            waits: AHashMap::new(),
            block: None,
            deadlines: BinaryHeap::new(),
            next_wait: 0,
            candidate: None,
            follow: None,
            last_name: Vec::new(),
            primary_placed: false,
            arriving: None,
            arriving_addr: 0,
            max_read_len: 0,
            widest_window: 0,
            counts: PartedCounts::default(),
            reported: false,
            placer: Placer::new(),
            mate_cigar: Vec::new(),
        }
    }

    /// What was joined, and what was left without its mate.
    #[cfg(test)]
    pub(super) fn counts(&self) -> PartedCounts {
        self.counts
    }

    /// Notes a read of `l_seq` bases.
    pub(super) fn see_read(&mut self, l_seq: u32) {
        self.max_read_len = self.max_read_len.max(i32::try_from(l_seq).unwrap_or(i32::MAX));
    }

    /// Whether any read waits.
    pub(super) fn is_waiting(&self) -> bool {
        !self.waits.is_empty()
    }

    /// Notes the arrival of a record (raw bytes `raw`, flags `flag`, a primary of a half-mapped
    /// template if `half_mapped`), before it is placed: if it starts a template, the template
    /// placed last has ended, its last record at index `current_len - 1` of the current group
    /// ([`Self::end_template`]); a half-mapped primary of the template placed last ends what the
    /// records that follow its other primary go into ([`Self::settle`]).
    pub(super) fn arrive(
        &mut self,
        raw: &[u8],
        flag: u16,
        half_mapped: bool,
        current_len: usize,
        completed: &mut Vec<RawPositionGroup>,
    ) -> Arrival {
        self.arriving = None;
        self.arriving_addr = raw.as_ptr().addr();
        let name = fgumi_raw_bam::read_name(raw);
        let new_template = self.last_name != name;
        let following_slot = match self.follow {
            Some(Follow::Slot(slot)) if !new_template => Some(slot),
            _ => None,
        };
        if new_template {
            self.end_template(current_len, completed);
            self.last_name.clear();
            self.last_name.extend_from_slice(name);
            self.primary_placed = false;
        } else if half_mapped {
            self.settle(completed);
        }
        let primary = fgumi_raw_bam::flags::is_primary(flag);
        let first_primary = primary && !self.primary_placed;
        self.primary_placed |= primary;
        Arrival { new_template, first_primary, following_slot }
    }

    /// Whether a read of the template placed last waits.
    pub(super) fn template_waits(&self) -> bool {
        let name = self.last_name.as_slice();
        self.waits
            .get(&self.placer.name_hash(name))
            .is_some_and(|waits| waits.iter().any(|wait| wait.name == name))
    }

    /// The [`Place`] of the record being placed, computed once from `raw`, its raw bytes: the
    /// bytes given to [`Self::arrive`] (the record may have moved since, its bytes have not). The
    /// [`Place`] is cached for the record, so `raw` must be those bytes and no other record's.
    fn arriving_place(&mut self, raw: &[u8]) -> Place {
        debug_assert_eq!(
            raw.as_ptr().addr(),
            self.arriving_addr,
            "only the record being placed is placed"
        );
        *self.arriving.get_or_insert_with(|| self.placer.place(raw))
    }

    /// Whether any group is held.
    pub(super) fn has_pending(&self) -> bool {
        !self.queue.is_empty() || !self.after_current.is_empty()
    }

    /// The template placed last (named [`Self::last_name`]) has ended, its last record at index
    /// `current_len - 1` of the current group: ends the join of its unmapped read, if any, and
    /// makes its mapped read wait for its unmapped mate if it is the candidate.
    fn end_template(&mut self, current_len: usize, completed: &mut Vec<RawPositionGroup>) {
        self.settle(completed);
        if let Some(candidate) = self.candidate.take() {
            debug_assert!(self.current_open, "the candidate is in the current group");
            self.current_waits += 1;
            let waiter = Waiter::Mapped {
                group: self.current_serial,
                mate: candidate.mate,
                anchor: current_len.saturating_sub(1),
            };
            self.add_wait(waiter, candidate.place.block, candidate.leftmost);
        }
        self.flush(completed);
    }

    /// Ends what the records that follow the template placed last go into: a join's group is no
    /// longer held for them.
    fn settle(&mut self, completed: &mut Vec<RawPositionGroup>) {
        if let Some(Follow::Join { group, .. }) = self.follow.take() {
            self.release_group(group);
            self.flush(completed);
        }
    }

    /// Takes the wait of the other primary of the template placed last, when a read of it
    /// arrives: an unmapped read (`unmapped`) takes a waiting mapped read, a mapped read a waiting
    /// unmapped one.
    pub(super) fn claim(&mut self, unmapped: bool) -> Option<Waiter> {
        if self.waits.is_empty() {
            return None;
        }
        let name = self.last_name.as_slice();
        let waiter = remove_wait(&mut self.waits, self.placer.name_hash(name), |wait| {
            wait.name == name && matches!(wait.waiter, Waiter::Mapped { .. }) == unmapped
        })?;
        if self.waits.is_empty() {
            self.clear_deadlines();
        }
        Some(waiter)
    }

    /// The mapped read `mapped`, the record being placed, placed at index `index` of the current
    /// group as the first primary of its template, may sort before its unmapped mate with other
    /// templates between: forward (the mate sorts at its leftmost position, not before its
    /// unclipped 5' end) and keyed from its own fields (a `tc` key it shares with its mate, which
    /// sorts next to it).
    pub(super) fn consider_candidate(&mut self, mapped: &DecodedRecord, index: usize) {
        if mapped.record().is_reverse() || is_keyed_by_tc(mapped.raw_bytes()) {
            return;
        }
        self.candidate = Some(Candidate {
            place: self.arriving_place(mapped.raw_bytes()),
            leftmost: fgumi_raw_bam::pos(mapped.raw_bytes()),
            mate: index,
        });
    }

    /// The mapped read placed last is followed by its unmapped mate, so does not wait.
    pub(super) fn drop_candidate(&mut self) {
        self.candidate = None;
    }

    /// Ends every wait that the input, now at the record being placed, `raw`, has left the block
    /// of or passed the window of: the read is left without its mate, and counted.
    pub(super) fn expire(&mut self, raw: &[u8], completed: &mut Vec<RawPositionGroup>) {
        let place = self.arriving_place(raw);
        if self.block == Some(place.block) {
            while let Some(&Reverse((deadline, id, hash))) = self.deadlines.peek()
                && place.pos > deadline
            {
                self.deadlines.pop();
                if let Some(waiter) = remove_wait(&mut self.waits, hash, |wait| wait.id == id) {
                    self.end_wait(waiter);
                }
            }
            if self.waits.is_empty() {
                self.clear_deadlines();
            }
        } else {
            self.end_all();
        }
        self.flush(completed);
    }

    /// Puts `unmapped`, the record being placed, an unmapped read without `MC` that may come
    /// before its mapped mate, in a slot of its own after the current group, to wait for the
    /// mate; the records of its template that follow it go into the slot too.
    pub(super) fn open_slot(&mut self, unmapped: DecodedRecord) {
        let place = self.arriving_place(unmapped.raw_bytes());
        let window = self.max_read_len.saturating_mul(UNMAPPED_FIRST_WINDOW_READS);
        self.widest_window = self.widest_window.max(window);
        let serial = self.next_serial;
        self.next_serial += 1;
        let held = Held {
            serial,
            key: unmapped.key,
            records: vec![unmapped],
            joined: Vec::new(),
            waits: 1,
        };
        if self.current_open {
            self.after_current.push(held);
        } else {
            self.queue.push_back(held);
        }
        self.add_wait(
            Waiter::Unmapped { slot: serial },
            place.block,
            place.pos.saturating_add(window),
        );
        self.follow = Some(Follow::Slot(serial));
    }

    /// Takes the records of the slot `slot`, whose read's mapped mate has come (`adjacent`: right
    /// after the slot's records), for the mate's group. A join counts unless they were adjacent.
    pub(super) fn take_slot(&mut self, slot: u64, adjacent: bool) -> Vec<DecodedRecord> {
        if !adjacent {
            self.counts.joined += 1;
        }
        self.held_mut(slot).map_or_else(Vec::new, |held| {
            held.waits = 0;
            std::mem::take(&mut held.records)
        })
    }

    /// Joins `unmapped`, the unmapped read of a template whose mapped read waits (`waiter`), to
    /// the mapped read's group (the current group's records are `current`): after its template's
    /// records, with the mapped read's key and `MC`. The group stays held for the template's
    /// records that follow, until the template ends. Gives `unmapped` back if the group is gone.
    ///
    /// # Errors
    /// Returns an error if `unmapped` has no `MC` and the mapped read's CIGAR has an operation of
    /// an invalid type ([`give_mate_cigar`]).
    pub(super) fn join_mapped_first(
        &mut self,
        waiter: Waiter,
        mut unmapped: DecodedRecord,
        current: &[DecodedRecord],
    ) -> io::Result<Option<DecodedRecord>> {
        let Waiter::Mapped { group, mate, anchor } = waiter else { return Ok(Some(unmapped)) };
        let in_current = self.current_open && group == self.current_serial;
        let mut cigar = std::mem::take(&mut self.mate_cigar);
        let mate = if in_current {
            current.get(mate)
        } else {
            self.held(group).and_then(|held| held.records.get(mate))
        };
        let Some(mate) = mate else {
            // A group with a read waiting in it is held until the wait ends, so this cannot
            // happen; if it did, keep the read rather than lose it.
            debug_assert!(false, "the group of a waiting mapped read was emitted");
            self.mate_cigar = cigar;
            return Ok(Some(unmapped));
        };
        let key = mate.key;
        let given = give_mate_cigar(&mut cigar, &mut unmapped, mate.raw_bytes());
        self.mate_cigar = cigar;
        given?;
        unmapped.key = key;
        self.counts.joined += 1;
        self.joined_into(group, in_current).push((anchor, unmapped));
        self.follow = Some(Follow::Join { group, anchor, key });
        Ok(None)
    }

    /// Routes `record`, a secondary or supplementary record of the template placed last, to where
    /// its template's waiting or joined read went; gives it back if it goes with the template's
    /// other records.
    pub(super) fn follow(&mut self, mut record: DecodedRecord) -> Result<(), DecodedRecord> {
        match self.follow {
            Some(Follow::Slot(slot)) => match self.held_mut(slot) {
                Some(held) => {
                    held.records.push(record);
                    Ok(())
                }
                None => Err(record),
            },
            Some(Follow::Join { group, anchor, key }) => {
                record.key = key;
                let in_current = self.current_open && group == self.current_serial;
                self.joined_into(group, in_current).push((anchor, record));
                Ok(())
            }
            None => Err(record),
        }
    }

    /// Gives `unmapped`, the unmapped read of a half-mapped template, the `MC` tag of `mate`'s
    /// CIGAR unless it has one ([`give_mate_cigar`]).
    ///
    /// # Errors
    /// Returns an error if `unmapped` has no `MC` and `mate`'s CIGAR has an operation of an
    /// invalid type.
    pub(super) fn give_mate_cigar(
        &mut self,
        unmapped: &mut DecodedRecord,
        mate: &[u8],
    ) -> io::Result<()> {
        let mut cigar = std::mem::take(&mut self.mate_cigar);
        let given = give_mate_cigar(&mut cigar, unmapped, mate);
        self.mate_cigar = cigar;
        given
    }

    /// A new current group opens.
    pub(super) fn open_current(&mut self) {
        debug_assert!(self.current_joined.is_empty(), "the last current group was held");
        self.current_serial = self.next_serial;
        self.next_serial += 1;
        self.current_open = true;
        self.current_waits = 0;
    }

    /// Holds the current group (`key`, `records`) behind any earlier group or slot still waiting.
    pub(super) fn hold_current(&mut self, key: GroupKey, records: Vec<DecodedRecord>) {
        self.queue.push_back(Held {
            serial: self.current_serial,
            key,
            records,
            joined: std::mem::take(&mut self.current_joined),
            waits: std::mem::take(&mut self.current_waits),
        });
        self.current_open = false;
    }

    /// After the current group is held (or when there is none), holds the slots that came while it
    /// was open, and emits what nothing waits on.
    pub(super) fn close_current(&mut self, completed: &mut Vec<RawPositionGroup>) {
        self.queue.extend(self.after_current.drain(..));
        self.flush(completed);
    }

    /// Ends every wait at the end of the input.
    pub(super) fn end_input(&mut self, completed: &mut Vec<RawPositionGroup>) {
        self.settle(completed);
        if self.candidate.take().is_some() {
            // Its template was the last: its unmapped mate never came.
            self.counts.mapped_left += 1;
        }
        self.end_all();
        self.flush(completed);
    }

    /// Emits every held group, once nothing waits (after [`Self::end_input`] and the current group
    /// is held).
    pub(super) fn drain(&mut self, completed: &mut Vec<RawPositionGroup>) {
        debug_assert!(
            self.queue.iter().all(|held| held.waits == 0),
            "nothing waits at the end of the input"
        );
        completed.extend(self.queue.drain(..).filter_map(Held::into_group));
    }

    /// Logs, once, what was joined and one warning per kind of read left without its mate.
    pub(super) fn report(&mut self) {
        if self.reported {
            return;
        }
        self.reported = true;
        let counts = self.counts;
        if counts.joined > 0 {
            log::info!(
                "Joined {} half-mapped template(s) whose two primaries the input had apart (its \
                 unmapped read without an MC tag); each unmapped read without an MC tag was given \
                 its mate's",
                counts.joined
            );
        }
        if counts.unmapped_left > 0 {
            log::warn!(
                "{} unmapped read(s) of half-mapped templates, without an MC tag, were not \
                 followed by their mapped mate within the window each waited (up to {} bases past \
                 its position, twice the longest read seen by then): each was grouped on its own, \
                 where the template filter counts it as unmapped. Add MC tags (as 'fgumi zipper' \
                 does) and sort again to group them with their mates",
                counts.unmapped_left,
                self.widest_window
            );
        }
        if counts.mapped_left > 0 {
            log::warn!(
                "{} mapped read(s) of half-mapped templates were not followed by their unmapped \
                 mate by their alignment start, where a template-coordinate sort places it: each \
                 was grouped without it. If their mates are in the input, add MC tags to them (as \
                 'fgumi zipper' does) and sort again to group them with their mapped reads",
                counts.mapped_left
            );
        }
    }

    /// Emits the held groups at the front of the queue that nothing waits on.
    pub(super) fn flush(&mut self, completed: &mut Vec<RawPositionGroup>) {
        while self.queue.front().is_some_and(|held| held.waits == 0) {
            let held = self.queue.pop_front().expect("front exists");
            completed.extend(held.into_group());
        }
    }

    /// Registers `waiter` for the template placed last ([`Self::last_name`]), in `block`, ending
    /// past `deadline`. Every wait is in one block: the waits of another block (which the input
    /// has left) end. So does an earlier wait of the same name (a duplicate name), whose slot or
    /// group would otherwise be held to the end of the input.
    fn add_wait(&mut self, waiter: Waiter, block: u64, deadline: i32) {
        if self.block != Some(block) {
            self.end_all();
        }
        self.block = Some(block);
        let name = self.last_name.as_slice();
        let hash = self.placer.name_hash(name);
        if let Some(previous) = remove_wait(&mut self.waits, hash, |wait| wait.name == name) {
            self.end_wait(previous);
        }
        let id = self.next_wait;
        self.next_wait += 1;
        self.deadlines.push(Reverse((deadline, id, hash)));
        let wait = Wait { id, name: self.last_name.clone(), waiter };
        self.waits.entry(hash).or_default().push(wait);
    }

    /// Ends every wait.
    fn end_all(&mut self) {
        let waiters: Vec<Waiter> =
            self.waits.drain().flat_map(|(_, waits)| waits).map(|wait| wait.waiter).collect();
        self.clear_deadlines();
        for waiter in waiters {
            self.end_wait(waiter);
        }
    }

    /// Forgets the deadlines once nothing waits.
    fn clear_deadlines(&mut self) {
        self.deadlines.clear();
        self.block = None;
    }

    /// Ends `waiter`'s wait without its mate.
    fn end_wait(&mut self, waiter: Waiter) {
        match waiter {
            Waiter::Unmapped { slot } => {
                self.counts.unmapped_left += 1;
                if let Some(held) = self.held_mut(slot) {
                    held.waits = 0;
                }
            }
            Waiter::Mapped { group, .. } => {
                self.counts.mapped_left += 1;
                self.release_group(group);
            }
        }
    }

    /// One fewer read of the group `group` waits.
    fn release_group(&mut self, group: u64) {
        if self.current_open && group == self.current_serial {
            self.current_waits = self.current_waits.saturating_sub(1);
        } else if let Some(held) = self.held_mut(group) {
            held.waits = held.waits.saturating_sub(1);
        }
    }

    /// Where records joined to `group` go: the current group's, or the held group's.
    fn joined_into(&mut self, group: u64, in_current: bool) -> &mut Vec<(usize, DecodedRecord)> {
        if in_current {
            return &mut self.current_joined;
        }
        &mut self.held_mut(group).expect("a joined group is held until its template ends").joined
    }

    /// The index of the held group or slot `serial` in the queue (`Ok`) or in the slots after the
    /// current group (`Err`), if it is held: each is consecutive by serial.
    fn index(&self, serial: u64) -> Option<Result<usize, usize>> {
        let at = |first: Option<u64>| {
            serial.checked_sub(first?).and_then(|offset| usize::try_from(offset).ok())
        };
        if let Some(i) = at(self.queue.front().map(|held| held.serial))
            && self.queue.get(i).is_some_and(|held| held.serial == serial)
        {
            return Some(Ok(i));
        }
        if let Some(i) = at(self.after_current.first().map(|held| held.serial))
            && self.after_current.get(i).is_some_and(|held| held.serial == serial)
        {
            return Some(Err(i));
        }
        debug_assert!(
            !self.queue.iter().chain(&self.after_current).any(|held| held.serial == serial),
            "held serials are consecutive"
        );
        None
    }

    /// The held group or slot `serial`, if it is held.
    fn held(&self, serial: u64) -> Option<&Held> {
        match self.index(serial)? {
            Ok(i) => self.queue.get(i),
            Err(i) => self.after_current.get(i),
        }
    }

    /// The held group or slot `serial`, if it is held.
    fn held_mut(&mut self, serial: u64) -> Option<&mut Held> {
        match self.index(serial)? {
            Ok(i) => self.queue.get_mut(i),
            Err(i) => self.after_current.get_mut(i),
        }
    }
}

/// The result of a record's arrival in [`Rejoin`] ([`Rejoin::arrive`]).
#[derive(Debug, Clone, Copy)]
pub(super) struct Arrival {
    /// Whether it starts a template: its name is not that of the record placed last.
    pub(super) new_template: bool,
    /// Whether it is its template's first primary: only secondary or supplementary records of
    /// the template, if any, came before it.
    pub(super) first_primary: bool,
    /// The slot of a waiting unmapped read of its template, if the records placed last went into
    /// it: a mapped mate that takes the slot comes right after them.
    pub(super) following_slot: Option<u64>,
}

/// Removes from `waits` the wait with name hash `hash` that `matches`, returning its waiter.
fn remove_wait(
    waits: &mut AHashMap<u64, Vec<Wait>>,
    hash: u64,
    matches: impl Fn(&Wait) -> bool,
) -> Option<Waiter> {
    let of_hash = waits.get_mut(&hash)?;
    let i = of_hash.iter().position(matches)?;
    let wait = of_hash.swap_remove(i);
    if of_hash.is_empty() {
        waits.remove(&hash);
    }
    Some(wait.waiter)
}

/// Gives `unmapped`, the unmapped read of a half-mapped template, the `MC` tag of `mate`'s
/// CIGAR (written into `cigar`, a buffer) unless it has one: the one way both orders of a
/// template's reads give it, so that an unmapped read with `MC` is never failed on its mate's
/// CIGAR.
///
/// A CIGAR that runs past the end of `mate` (or a `mate` shorter than its fixed fields) is not an
/// error: `unmapped` is left without `MC`, and the template filter, which rejects such a record as
/// malformed (`MalformedRecord`, or `MissingUmi` as its aux block reads as empty), handles the
/// template as it does without the join. Nor is a CIGAR with an operation of length zero, which
/// would make an `MC` no reader has to accept: `unmapped` is left without `MC`.
///
/// # Errors
/// Returns an error naming `mate` if `unmapped` has no `MC` and `mate`'s CIGAR has an operation
/// of an invalid type.
fn give_mate_cigar(
    cigar: &mut Vec<u8>,
    unmapped: &mut DecodedRecord,
    mate: &[u8],
) -> io::Result<()> {
    if fgumi_raw_bam::find_mc_tag_in_record(unmapped.raw_bytes()).is_some() {
        return Ok(());
    }
    match fgumi_raw_bam::try_cigar_to_bytes_into(cigar, mate) {
        Ok(()) => set_mate_cigar(unmapped, cigar),
        // No `MC` to give; the template filter handles the malformed record. In the grouper a
        // `mate` shorter than its fixed fields never gets here: its name (from byte 32) is read to
        // match it with its template first, so `ShorterThanFixedFields` is handled only to keep
        // this function total.
        Err(
            fgumi_raw_bam::InvalidCigar::ZeroLength(_)
            | fgumi_raw_bam::InvalidCigar::Truncated { .. }
            | fgumi_raw_bam::InvalidCigar::ShorterThanFixedFields { .. },
        ) => {}
        Err(invalid @ fgumi_raw_bam::InvalidCigar::OpType(_)) => {
            return Err(invalid_mate_cigar(fgumi_raw_bam::read_name(mate), invalid));
        }
    }
    Ok(())
}

/// The error for read `name`, whose CIGAR has an operation of an invalid type (`invalid`), so that
/// its unmapped mate, without `MC`, cannot be given one.
fn invalid_mate_cigar(name: &[u8], invalid: fgumi_raw_bam::InvalidCigar) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "read '{}' has {invalid}, so its unmapped mate, which has no MC tag, cannot be given \
             one; the input has a malformed record: check it with 'samtools view' and re-align \
             the reads, or add MC tags to the unmapped reads (as 'fgumi zipper' does)",
            String::from_utf8_lossy(name)
        ),
    )
}

/// Gives `unmapped`, which has no `MC`, the `MC` tag `cigar` (its mate's CIGAR) unless `cigar` is
/// empty or `*`. Its cached UMI position is cleared, so its UMI is read from its tags again: the
/// write moves the tags after an `MC` that is not a string, which it replaces.
fn set_mate_cigar(unmapped: &mut DecodedRecord, cigar: &[u8]) {
    if cigar.is_empty() || cigar == b"*" {
        return;
    }
    fgumi_raw_bam::tags::update_string_tag(
        unmapped.raw_bytes_mut().as_mut_vec(),
        fgumi_raw_bam::SamTag::MC,
        cigar,
    );
}

#[cfg(test)]
mod tests {
    use fgumi_bam_io::{DecodedRecord, Grouper, compute_group_key_from_raw};
    use fgumi_raw_bam::{
        SamBuilder, SamTag, flags, parse_cigar_string_ops, query_length_from_cigar,
    };
    use rstest::rstest;

    use super::super::{RawPositionGroup, RecordPositionGrouper};
    use super::PartedCounts;
    use crate::read_info::LibraryIndex;

    /// A record of a test stream, built by the `const` functions below.
    #[derive(Debug, Clone, Copy)]
    struct Read {
        name: &'static str,
        contig: i32,
        /// 0-based.
        pos: i32,
        flags: u16,
        /// Empty for none.
        cigar: &'static str,
        mate_contig: i32,
        mate_pos: i32,
        mc: Option<&'static str>,
        tc: Option<[i32; 6]>,
    }

    impl Read {
        /// The mapped R1 of half-mapped template `name` at 0-based `pos` on contig 0, forward,
        /// `10M`.
        const fn mapped(name: &'static str, pos: i32) -> Self {
            Self {
                name,
                contig: 0,
                pos,
                flags: flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_UNMAPPED,
                cigar: "10M",
                mate_contig: 0,
                mate_pos: pos,
                mc: None,
                tc: None,
            }
        }

        /// The unmapped R2 of half-mapped template `name`, placed with its mate (forward) at
        /// 0-based `pos` on contig 0, without `MC`.
        const fn unmapped(name: &'static str, pos: i32) -> Self {
            Self {
                flags: flags::PAIRED | flags::LAST_SEGMENT | flags::UNMAPPED,
                cigar: "",
                ..Self::mapped(name, pos)
            }
        }

        /// R1 of a pair, forward `10M` at 0-based `pos` on contig 0, its mate reverse at `pos +
        /// 100`, with `MC`.
        const fn pair(name: &'static str, pos: i32) -> Self {
            Self {
                flags: flags::PAIRED | flags::FIRST_SEGMENT | flags::MATE_REVERSE,
                mate_pos: pos + 100,
                mc: Some("10M"),
                ..Self::mapped(name, pos)
            }
        }

        /// An unpaired forward `10M` read at 0-based `pos` on contig 0.
        const fn fragment(name: &'static str, pos: i32) -> Self {
            Self { flags: 0, mate_contig: -1, mate_pos: -1, ..Self::mapped(name, pos) }
        }

        /// A supplementary record of the mapped R1 of half-mapped template `name`, at `pos`.
        const fn supplementary(name: &'static str, pos: i32) -> Self {
            let mut read = Self::mapped(name, pos);
            read.flags |= flags::SUPPLEMENTARY;
            read
        }

        /// This read reverse, or for an unmapped read its mate.
        const fn reverse(mut self) -> Self {
            self.flags |= if self.flags & flags::UNMAPPED != 0 {
                flags::MATE_REVERSE
            } else {
                flags::REVERSE
            };
            self
        }

        /// This read with the other segment: R1 for R2, R2 for R1.
        const fn other_segment(mut self) -> Self {
            self.flags ^= flags::FIRST_SEGMENT | flags::LAST_SEGMENT;
            self
        }

        const fn cigar(mut self, cigar: &'static str) -> Self {
            self.cigar = cigar;
            self
        }

        const fn mc(mut self, mc: &'static str) -> Self {
            self.mc = Some(mc);
            self
        }

        const fn tc(mut self, tc: [i32; 6]) -> Self {
            self.tc = Some(tc);
            self
        }

        /// This read, and its mate, on `contig`.
        const fn on(mut self, contig: i32) -> Self {
            self.contig = contig;
            if self.mate_contig >= 0 {
                self.mate_contig = contig;
            }
            self
        }

        /// This (unmapped) read without a placement of its own: `RNAME` `*`, `POS` 0.
        const fn unplaced(mut self) -> Self {
            self.contig = -1;
            self.pos = -1;
            self
        }

        /// The record as decode produces it: its key computed from its bytes.
        fn decoded(self) -> DecodedRecord {
            let ops = if self.cigar.is_empty() {
                Vec::new()
            } else {
                parse_cigar_string_ops(self.cigar).expect("a valid CIGAR")
            };
            let query_len = if ops.is_empty() { 10 } else { query_length_from_cigar(&ops) };
            let mut b = SamBuilder::new();
            b.read_name(self.name.as_bytes())
                .flags(self.flags)
                .ref_id(self.contig)
                .pos(self.pos)
                .mate_ref_id(self.mate_contig)
                .mate_pos(self.mate_pos)
                .cigar_ops(&ops)
                .sequence(&vec![b'A'; query_len])
                .qualities(&vec![30; query_len]);
            if let Some(mc) = self.mc {
                b.add_string_tag(SamTag::MC, mc.as_bytes());
            }
            if let Some(tc) = self.tc {
                b.add_array_i32(SamTag::TC, &tc);
            }
            let raw = b.build();
            let key = compute_group_key_from_raw(&raw, &LibraryIndex::default(), None);
            DecodedRecord::from_raw_bytes(raw, key)
        }
    }

    /// A record of a stream of half-mapped templates on contig 0, every mapped read 10 bases long,
    /// or any other [`Read`].
    #[derive(Debug, Clone, Copy)]
    enum Rec {
        /// The mapped R1 of half-mapped template `name` at 0-based `pos`, reverse if `.2`, with
        /// two bases soft-clipped at each end if `.3`.
        Mapped(&'static str, i32, bool, bool),
        /// The unmapped R2 of half-mapped template `name`, placed with its mate at 0-based `pos`,
        /// that mate reverse if `.2`, with `MC` (the mate's CIGAR) if given.
        Unmapped(&'static str, i32, bool, Option<&'static str>),
        /// A supplementary record of the mapped R1 of half-mapped template `name`, at `pos`.
        Supplementary(&'static str, i32),
        /// An unpaired, mapped forward read `name` at 0-based `pos`.
        Fragment(&'static str, i32),
        /// Any other record.
        Of(Read),
    }

    impl Rec {
        fn read(self) -> Read {
            match self {
                Self::Mapped(name, pos, reverse, clipped) => {
                    let read =
                        Read::mapped(name, pos).cigar(if clipped { "2S6M2S" } else { "10M" });
                    if reverse { read.reverse() } else { read }
                }
                Self::Unmapped(name, pos, mate_reverse, mc) => {
                    let read = Read { mc, ..Read::unmapped(name, pos) };
                    if mate_reverse { read.reverse() } else { read }
                }
                Self::Supplementary(name, pos) => Read::supplementary(name, pos),
                Self::Fragment(name, pos) => Read::fragment(name, pos),
                Self::Of(read) => read,
            }
        }
    }

    /// The "first" `tc` of a half-mapped template whose mapped read is forward on contig 0 with
    /// its unclipped 5' end at 1-based 901.
    const FIRST_901: [i32; 6] = [0, 901, 0, -1, 0, 0];

    /// The one-primary `tc` (on a supplementary record) of a half-mapped template whose mapped
    /// read is on contig 0 with its unclipped 5' end at 1-based 499, forward.
    const ONE_PRIMARY_499: [i32; 6] = [0, 499, 0, i32::MAX, i32::MAX, 0];

    /// As [`ONE_PRIMARY_499`], at 1-based 501.
    const ONE_PRIMARY_501: [i32; 6] = [0, 501, 0, i32::MAX, i32::MAX, 0];

    /// As [`ONE_PRIMARY_499`], at 1-based 510, reverse.
    const ONE_PRIMARY_510_REVERSE: [i32; 6] = [0, 510, 1, i32::MAX, i32::MAX, 0];

    /// As [`ONE_PRIMARY_499`], at 1-based 610, reverse.
    const ONE_PRIMARY_610_REVERSE: [i32; 6] = [0, 610, 1, i32::MAX, i32::MAX, 0];

    /// Each group's key's 1-based position and the names of its records.
    type Groups = Vec<(i32, Vec<String>)>;

    /// What grouping a stream gave: the groups `add_record` returned for each record, those
    /// `finish` returned, and the [`PartedCounts`].
    struct Grouped {
        per_record: Vec<Vec<RawPositionGroup>>,
        at_finish: Vec<RawPositionGroup>,
        counts: PartedCounts,
    }

    impl Grouped {
        /// Every group, in output order.
        fn groups(&self) -> impl Iterator<Item = &RawPositionGroup> {
            self.per_record.iter().flatten().chain(&self.at_finish)
        }

        /// Each group's key's 1-based position and the names of its records.
        fn summary(&self) -> Groups {
            self.groups()
                .map(|group| {
                    let names = group
                        .records
                        .iter()
                        .map(|r| {
                            String::from_utf8_lossy(fgumi_raw_bam::read_name(r.raw_bytes()))
                                .into_owned()
                        })
                        .collect();
                    (group.group_key.pos1, names)
                })
                .collect()
        }

        /// For each record grouped, in output order, its `MC`.
        fn mc(&self) -> Vec<Option<String>> {
            self.groups()
                .flat_map(|group| &group.records)
                .map(|r| {
                    fgumi_raw_bam::find_mc_tag_in_record(r.raw_bytes())
                        .map(|mc| String::from_utf8_lossy(mc).into_owned())
                })
                .collect()
        }
    }

    /// Groups `stream` record by record (with secondary and supplementary records if
    /// `with_supplementary`), then finishes, checking that nothing is left pending.
    fn group(stream: &[Rec], with_supplementary: bool) -> Grouped {
        let mut grouper = if with_supplementary {
            RecordPositionGrouper::with_secondary_supplementary()
        } else {
            RecordPositionGrouper::new()
        };
        let per_record = stream
            .iter()
            .map(|rec| grouper.add_record(rec.read().decoded()).expect("no error"))
            .collect();
        let mut at_finish = Vec::new();
        while let Some(group) = grouper.finish().expect("no error") {
            at_finish.push(group);
        }
        assert!(!grouper.has_pending());
        Grouped { per_record, at_finish, counts: grouper.parted_counts() }
    }

    /// `expected` as [`Groups`].
    fn groups_of(expected: &[(i32, &[&str])]) -> Groups {
        expected
            .iter()
            .map(|(pos, names)| (*pos, names.iter().map(|n| (*n).to_string()).collect()))
            .collect()
    }

    /// A half-mapped template is grouped at its mapped end (the unclipped 5' end of its mapped
    /// read: 510 for a reverse read at 0-based 500, 501 forward) whichever of its primaries comes
    /// first, with `MC` on its unmapped read or without: without, its unmapped read is held until
    /// its mate gives it its key (with the supplementary records between them, under dedup). An
    /// unmapped read whose mate is missing is grouped alone under its own key (position 0), its
    /// template dropped by the template filter as unmapped; one held at the end of the input
    /// makes a group of its own after the last. No record is lost.
    #[rstest]
    #[case::unmapped_first_without_mc(
        &[Rec::Unmapped("u", 500, true, None), Rec::Mapped("u", 500, true, false)],
        false,
        &[(510, &["u", "u"][..])],
    )]
    #[case::unmapped_first_with_mc(
        &[Rec::Unmapped("u", 500, true, Some("10M")), Rec::Mapped("u", 500, true, false)],
        false,
        &[(510, &["u", "u"][..])],
    )]
    #[case::mapped_first_without_mc(
        &[Rec::Mapped("x", 500, true, false), Rec::Unmapped("x", 500, true, None)],
        false,
        &[(510, &["x", "x"][..])],
    )]
    #[case::unmapped_first_after_a_mapped_first_template_at_its_end(
        &[
            Rec::Mapped("x", 500, true, false),
            Rec::Unmapped("x", 500, true, None),
            Rec::Unmapped("u", 500, true, None),
            Rec::Mapped("u", 500, true, false),
        ],
        false,
        &[(510, &["x", "x", "u", "u"][..])],
    )]
    #[case::unmapped_first_before_a_mapped_first_template_at_its_end(
        &[
            Rec::Unmapped("u", 500, true, None),
            Rec::Mapped("u", 500, true, false),
            Rec::Mapped("x", 500, true, false),
            Rec::Unmapped("x", 500, true, None),
        ],
        false,
        &[(510, &["u", "u", "x", "x"][..])],
    )]
    #[case::unmapped_first_at_two_ends(
        &[
            Rec::Unmapped("u1", 500, true, None),
            Rec::Mapped("u1", 500, true, false),
            Rec::Unmapped("u2", 600, true, None),
            Rec::Mapped("u2", 600, true, false),
        ],
        false,
        &[(510, &["u1", "u1"][..]), (610, &["u2", "u2"][..])],
    )]
    #[case::supplementary_between(
        &[
            Rec::Unmapped("u", 500, true, None),
            Rec::Supplementary("u", 900),
            Rec::Mapped("u", 500, true, false),
        ],
        true,
        &[(510, &["u", "u", "u"][..])],
    )]
    #[case::mate_missing(
        &[Rec::Unmapped("o", 500, true, None), Rec::Fragment("f", 600)],
        false,
        &[(0, &["o"][..]), (601, &["f"][..])],
    )]
    #[case::mate_missing_at_the_end(
        &[
            Rec::Mapped("x", 500, true, false),
            Rec::Unmapped("x", 500, true, None),
            Rec::Unmapped("o", 600, true, None),
        ],
        false,
        &[(510, &["x", "x"][..]), (0, &["o"][..])],
    )]
    #[case::clipped_mapped_read_alone(
        &[Rec::Mapped("c", 500, false, true), Rec::Fragment("f", 600)],
        false,
        &[(499, &["c"][..]), (601, &["f"][..])],
    )]
    fn a_half_mapped_template_is_grouped_at_its_mapped_end(
        #[case] stream: &[Rec],
        #[case] with_supplementary: bool,
        #[case] expected: &[(i32, &[&str])],
    ) {
        assert_eq!(group(stream, with_supplementary).summary(), groups_of(expected));
    }

    /// A half-mapped template whose two primaries other templates separate is grouped at its
    /// mapped end as if they were next to each other, its unmapped read given its mate's `MC`:
    /// without `MC`, a template-coordinate sort places the unmapped read at its mate's leftmost
    /// position, before a reverse mate's end (`b`, 510) and after the start of a forward mate
    /// clipped at its start (`c`, unclipped 5' end 499, leftmost 501). The groups between are
    /// held until then, and the secondary and supplementary records that follow the joined read
    /// go with it (dedup keeps them). A mate that comes is always taken, however far its own 5'
    /// end lies past the window (`b` across a 100-base deletion), even with no position on the
    /// contig of its own (`RNAME` `*`). A read whose other primary does not come in time (the
    /// input passes twice the longest read, 20 bases, past an unmapped read's position, or a
    /// mapped read's leftmost position, or leaves the contig) is grouped on its own, and counted;
    /// so is a wait whose template's name comes again (a duplicate name) before its mate. An
    /// unmapped read next to its mate gets its `MC` too, uncounted. A supplementary record of
    /// the mapped read, keyed by its `tc` at the mapped read's position, may come before the
    /// mapped read: which read comes first is decided by the primaries, the supplementary record
    /// does not end the unmapped read's wait (even past its window: `b` across a 100-base
    /// deletion), and the join counts though the mapped read follows a record of its template.
    /// `mc` is the `MC` of each record, in output order.
    #[rstest]
    #[case::unmapped_read_first(
        &[
            Rec::Unmapped("b", 500, true, None),
            Rec::Mapped("between", 505, false, false),
            Rec::Unmapped("between", 505, false, Some("10M")),
            Rec::Mapped("b", 500, true, false),
        ],
        &[(506, &["between", "between"][..]), (510, &["b", "b"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("10M"), Some("10M"), None],
    )]
    #[case::unmapped_read_first_r2_mapped(
        &[
            Rec::Of(Read::unmapped("b", 500).reverse().other_segment()),
            Rec::Mapped("between", 505, false, false),
            Rec::Unmapped("between", 505, false, Some("10M")),
            Rec::Of(Read::mapped("b", 500).reverse().other_segment()),
        ],
        &[(506, &["between", "between"][..]), (510, &["b", "b"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("10M"), Some("10M"), None],
    )]
    #[case::unmapped_read_first_on_another_contig(
        &[
            Rec::Of(Read::unmapped("b", 500).reverse().on(1)),
            Rec::Of(Read::mapped("between", 505).on(1)),
            Rec::Of(Read::unmapped("between", 505).mc("10M").on(1)),
            Rec::Of(Read::mapped("b", 500).reverse().on(1)),
        ],
        &[(506, &["between", "between"][..]), (510, &["b", "b"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("10M"), Some("10M"), None],
    )]
    #[case::unmapped_read_first_its_mate_past_the_window(
        &[
            Rec::Unmapped("b", 500, true, None),
            Rec::Mapped("between", 505, false, false),
            Rec::Unmapped("between", 505, false, Some("10M")),
            Rec::Of(Read::mapped("b", 500).reverse().cigar("5M100D5M")),
        ],
        &[(506, &["between", "between"][..]), (610, &["b", "b"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("10M"), Some("5M100D5M"), None],
    )]
    #[case::two_unmapped_reads_first_at_one_end(
        &[
            Rec::Unmapped("a", 500, true, None),
            Rec::Unmapped("b", 500, true, None),
            Rec::Mapped("a", 500, true, false),
            Rec::Mapped("b", 500, true, false),
        ],
        &[(510, &["a", "a", "b", "b"][..])],
        PartedCounts { joined: 2, unmapped_left: 0, mapped_left: 0 },
        &[Some("10M"), None, Some("10M"), None],
    )]
    #[case::mapped_read_first(
        &[
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("mid", 499),
            Rec::Unmapped("c", 500, false, None),
        ],
        &[(499, &["c", "c"][..]), (500, &["mid"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("2S6M2S"), None],
    )]
    #[case::mapped_read_first_its_supplementary_after_its_mate(
        &[
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("mid", 499),
            Rec::Unmapped("c", 500, false, None),
            Rec::Supplementary("c", 900),
        ],
        &[(499, &["c", "c", "c"][..]), (500, &["mid"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("2S6M2S"), None, None],
    )]
    #[case::mapped_read_first_its_supplementary_before_it(
        &[
            Rec::Of(Read::supplementary("c", 500).cigar("2S6M2S").tc(ONE_PRIMARY_499)),
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("mid", 499),
            Rec::Unmapped("c", 500, false, None),
        ],
        &[(499, &["c", "c", "c"][..]), (500, &["mid"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, None, Some("2S6M2S"), None],
    )]
    #[case::unmapped_read_first_its_mates_supplementary_before_the_mate(
        &[
            Rec::Unmapped("b", 500, true, None),
            Rec::Mapped("between", 505, false, false),
            Rec::Unmapped("between", 505, false, Some("10M")),
            Rec::Of(Read::supplementary("b", 500).reverse().tc(ONE_PRIMARY_510_REVERSE)),
            Rec::Mapped("b", 500, true, false),
        ],
        &[(506, &["between", "between"][..]), (510, &["b", "b", "b"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("10M"), None, Some("10M"), None],
    )]
    #[case::unmapped_read_first_its_mates_supplementary_before_the_mate_past_the_window(
        &[
            Rec::Unmapped("b", 500, true, None),
            Rec::Mapped("between", 505, false, false),
            Rec::Unmapped("between", 505, false, Some("10M")),
            Rec::Of(
                Read::supplementary("b", 500).reverse().cigar("5M100D5M").tc(ONE_PRIMARY_610_REVERSE),
            ),
            Rec::Of(Read::mapped("b", 500).reverse().cigar("5M100D5M")),
        ],
        &[(506, &["between", "between"][..]), (610, &["b", "b", "b"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("10M"), None, Some("5M100D5M"), None],
    )]
    #[case::mapped_read_first_its_mate_unplaced(
        &[
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("mid", 499),
            Rec::Of(Read::unmapped("c", 500).unplaced()),
        ],
        &[(499, &["c", "c"][..]), (500, &["mid"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("2S6M2S"), None],
    )]
    #[case::mapped_read_first_with_a_template_at_its_position_between(
        &[
            Rec::Mapped("m", 500, false, false),
            Rec::Fragment("f", 500),
            Rec::Unmapped("m", 500, false, None),
        ],
        &[(501, &["m", "m", "f"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("10M"), None],
    )]
    #[case::three_mapped_reads_first_at_one_end(
        &[
            Rec::Mapped("a", 500, false, true),
            Rec::Mapped("b", 500, false, true),
            Rec::Mapped("c", 500, false, true),
            Rec::Unmapped("a", 500, false, None),
            Rec::Unmapped("b", 500, false, None),
            Rec::Unmapped("c", 500, false, None),
        ],
        &[(499, &["a", "a", "b", "b", "c", "c"][..])],
        PartedCounts { joined: 3, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("2S6M2S"), None, Some("2S6M2S"), None, Some("2S6M2S")],
    )]
    #[case::unmapped_read_next_to_its_mate(
        &[Rec::Unmapped("u", 500, true, None), Rec::Mapped("u", 500, true, false)],
        &[(510, &["u", "u"][..])],
        PartedCounts::default(),
        &[Some("10M"), None],
    )]
    #[case::unmapped_read_next_to_its_mate_past_the_window(
        &[
            Rec::Unmapped("b", 5000, true, None),
            Rec::Of(Read::mapped("b", 5000).reverse().cigar("5M100D5M")),
        ],
        &[(5110, &["b", "b"][..])],
        PartedCounts::default(),
        &[Some("5M100D5M"), None],
    )]
    #[case::unplaced_unmapped_read_next_to_its_mate(
        &[
            Rec::Of(Read::unmapped("u", 500).reverse().unplaced()),
            Rec::Mapped("u", 500, true, false),
        ],
        &[(510, &["u", "u"][..])],
        PartedCounts::default(),
        &[Some("10M"), None],
    )]
    #[case::mapped_read_next_to_its_mate(
        &[Rec::Mapped("x", 500, false, true), Rec::Unmapped("x", 500, false, None)],
        &[(499, &["x", "x"][..])],
        PartedCounts::default(),
        &[None, Some("2S6M2S")],
    )]
    #[case::mapped_read_next_to_its_mate_its_supplementary_between(
        &[
            Rec::Mapped("x", 500, false, true),
            Rec::Of(Read::supplementary("x", 500).cigar("4S6M").tc(ONE_PRIMARY_499)),
            Rec::Unmapped("x", 500, false, None),
        ],
        &[(499, &["x", "x", "x"][..])],
        PartedCounts::default(),
        &[None, None, Some("2S6M2S")],
    )]
    #[case::mapped_read_next_to_its_mate_its_untagged_supplementary_elsewhere_between(
        &[
            Rec::Mapped("x", 500, false, true),
            Rec::Of(Read::supplementary("x", 900).cigar("4S6M")),
            Rec::Unmapped("x", 500, false, None),
        ],
        &[(499, &["x", "x", "x"][..])],
        PartedCounts::default(),
        &[None, None, Some("2S6M2S")],
    )]
    #[case::unmapped_read_next_to_its_mate_its_mates_supplementary_before_it(
        &[
            Rec::Of(Read::supplementary("b", 500).reverse().tc(ONE_PRIMARY_510_REVERSE)),
            Rec::Unmapped("b", 500, true, None),
            Rec::Mapped("b", 500, true, false),
        ],
        &[(510, &["b", "b", "b"][..])],
        PartedCounts::default(),
        &[None, Some("10M"), None],
    )]
    #[case::mapped_read_first_its_supplementary_before_its_mate(
        &[
            Rec::Mapped("m", 500, false, false),
            Rec::Fragment("f", 500),
            Rec::Of(Read::supplementary("m", 500).tc(ONE_PRIMARY_501)),
            Rec::Unmapped("m", 500, false, None),
        ],
        &[(501, &["m", "m", "f", "m"][..])],
        PartedCounts { joined: 1, unmapped_left: 0, mapped_left: 0 },
        &[None, Some("10M"), None, None],
    )]
    #[case::unmapped_read_past_its_window(
        &[
            Rec::Unmapped("o", 500, true, None),
            Rec::Fragment("f", 600),
            Rec::Mapped("o", 500, true, false),
        ],
        &[(0, &["o"][..]), (601, &["f"][..]), (510, &["o"][..])],
        PartedCounts { joined: 0, unmapped_left: 1, mapped_left: 0 },
        &[None, None, None],
    )]
    #[case::unmapped_read_whose_mate_is_missing(
        &[Rec::Unmapped("o", 500, true, None), Rec::Fragment("f", 505)],
        &[(0, &["o"][..]), (506, &["f"][..])],
        PartedCounts { joined: 0, unmapped_left: 1, mapped_left: 0 },
        &[None, None],
    )]
    #[case::unmapped_read_whose_contig_ends(
        &[Rec::Unmapped("o", 500, true, None), Rec::Of(Read::fragment("f", 100).on(1))],
        &[(0, &["o"][..]), (101, &["f"][..])],
        PartedCounts { joined: 0, unmapped_left: 1, mapped_left: 0 },
        &[None, None],
    )]
    #[case::mapped_read_whose_mate_is_missing(
        &[Rec::Mapped("c", 500, false, true), Rec::Fragment("mid", 499), Rec::Fragment("f", 600)],
        &[(499, &["c"][..]), (500, &["mid"][..]), (601, &["f"][..])],
        PartedCounts { joined: 0, unmapped_left: 0, mapped_left: 1 },
        &[None, None, None],
    )]
    #[case::mapped_read_whose_contig_ends(
        &[Rec::Mapped("c", 500, false, true), Rec::Of(Read::fragment("f", 100).on(1))],
        &[(499, &["c"][..]), (101, &["f"][..])],
        PartedCounts { joined: 0, unmapped_left: 0, mapped_left: 1 },
        &[None, None],
    )]
    #[case::mapped_read_whose_mate_is_missing_at_the_end(
        &[Rec::Fragment("mid", 497), Rec::Mapped("c", 500, false, true)],
        &[(498, &["mid"][..]), (499, &["c"][..])],
        PartedCounts { joined: 0, unmapped_left: 0, mapped_left: 1 },
        &[None, None],
    )]
    #[case::an_unmapped_read_whose_name_comes_again(
        &[
            Rec::Unmapped("d", 500, true, None),
            Rec::Fragment("f", 505),
            Rec::Unmapped("d", 500, true, None),
            Rec::Mapped("d", 500, true, false),
        ],
        &[(0, &["d"][..]), (506, &["f"][..]), (510, &["d", "d"][..])],
        PartedCounts { joined: 0, unmapped_left: 1, mapped_left: 0 },
        &[None, None, Some("10M"), None],
    )]
    #[case::a_mapped_read_whose_name_comes_again(
        &[
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("mid", 499),
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("f", 600),
        ],
        &[(499, &["c"][..]), (500, &["mid"][..]), (499, &["c"][..]), (601, &["f"][..])],
        PartedCounts { joined: 0, unmapped_left: 0, mapped_left: 2 },
        &[None, None, None, None],
    )]
    fn a_half_mapped_template_whose_reads_are_apart_is_joined(
        #[case] stream: &[Rec],
        #[case] expected: &[(i32, &[&str])],
        #[case] counts: PartedCounts,
        #[case] mc: &[Option<&str>],
    ) {
        let grouped = group(stream, true);
        // A joined read takes its mate's key (its name hash with it), so that its template's
        // records are one template downstream.
        for group in grouped.groups() {
            for pair in group.records.windows(2) {
                if fgumi_raw_bam::read_name(pair[0].raw_bytes())
                    == fgumi_raw_bam::read_name(pair[1].raw_bytes())
                {
                    assert_eq!(pair[0].key.name_hash, pair[1].key.name_hash);
                }
            }
        }
        let mc: Vec<Option<String>> = mc.iter().map(|mc| mc.map(str::to_string)).collect();
        assert_eq!(
            (grouped.summary(), grouped.counts, grouped.mc()),
            (groups_of(expected), counts, mc)
        );
    }

    /// A wait ends where the input leaves the block of template-coordinate order the read waits
    /// in, though positions in the next block fall back below its window: the groups after it
    /// are released as the next block starts, not held to the end of the input. Here an unmapped
    /// read without `MC` stamped with the "first" `tc` (its mate missing) at the head of contig
    /// 0, before the contig's pairs; a forward mapped read (its mate missing) at the end of contig
    /// 0, before a record at a lower position on contig 1; and an unmapped read on contig 1
    /// before the molecules carried to contig 2 from contig 0. A stamped mapped read (its mate
    /// missing) does not wait:
    /// its mate, stamped alike, would sort next to it. `emitted` is how many groups each record
    /// completes, `at_finish` how many are left at the end.
    #[rstest]
    #[case::stamped_unmapped_read_in_the_head_block(
        &[
            Rec::Of(Read::unmapped("u", 900).tc(FIRST_901)),
            Rec::Of(Read::pair("a", 100)),
            Rec::Of(Read::pair("b", 200)),
            Rec::Of(Read::pair("c", 300)),
        ],
        &[0, 1, 1, 1],
        1,
        PartedCounts { joined: 0, unmapped_left: 1, mapped_left: 0 },
    )]
    #[case::stamped_mapped_read_in_the_head_block(
        &[
            Rec::Of(Read::mapped("h", 900).tc(FIRST_901)),
            Rec::Of(Read::pair("a", 100)),
            Rec::Of(Read::pair("b", 200)),
            Rec::Of(Read::pair("c", 300)),
        ],
        &[0, 1, 1, 1],
        1,
        PartedCounts::default(),
    )]
    #[case::mapped_read_before_the_next_contig(
        &[
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("mid", 499),
            Rec::Of(Read::fragment("f", 100).on(1)),
        ],
        &[0, 0, 2],
        1,
        PartedCounts { joined: 0, unmapped_left: 0, mapped_left: 1 },
    )]
    #[case::unmapped_read_before_a_carried_block(
        &[
            Rec::Of(Read::unmapped("u", 900).reverse().on(1)),
            Rec::Of(Read {
                contig: 2,
                mate_contig: 0,
                mate_pos: 100,
                tc: Some([0, 101, 0, 2, 501, 8]),
                ..Read::pair("x", 500)
            }),
            Rec::Of(Read {
                contig: 2,
                mate_contig: 0,
                mate_pos: 200,
                tc: Some([0, 201, 0, 2, 601, 8]),
                ..Read::pair("y", 600)
            }),
        ],
        &[0, 1, 1],
        1,
        PartedCounts { joined: 0, unmapped_left: 1, mapped_left: 0 },
    )]
    fn a_wait_ends_with_its_block(
        #[case] stream: &[Rec],
        #[case] emitted: &[usize],
        #[case] at_finish: usize,
        #[case] counts: PartedCounts,
    ) {
        let grouped = group(stream, false);
        let per_record: Vec<usize> = grouped.per_record.iter().map(Vec::len).collect();
        assert_eq!(
            (per_record.as_slice(), grouped.at_finish.len(), grouped.counts),
            (emitted, at_finish, counts)
        );
    }

    /// How a mapped read's CIGAR is malformed.
    #[derive(Debug, Clone, Copy)]
    enum Malformed {
        /// One operation, of type 10, which no CIGAR has.
        OpType,
        /// 100 operations declared, past the end of the record.
        Truncated,
    }

    impl Malformed {
        /// `record` with its CIGAR malformed so.
        fn apply(self, mut record: DecodedRecord) -> DecodedRecord {
            match self {
                Self::OpType => {
                    record.raw_bytes_mut().set_cigar_ops(&[fgumi_raw_bam::encode_op(10, 10)]);
                    record.key = compute_group_key_from_raw(
                        record.raw_bytes(),
                        &LibraryIndex::default(),
                        None,
                    );
                }
                Self::Truncated => {
                    // `n_cigar_op`, the fixed field at bytes 12-13, past the record's end. The
                    // key stays as decode gave it, from the record before.
                    record.raw_bytes_mut().as_mut_vec()[12..14]
                        .copy_from_slice(&100_u16.to_le_bytes());
                }
            }
            record
        }

        /// What the error says of the CIGAR.
        const fn cause(self) -> &'static str {
            match self {
                Self::OpType => "a CIGAR operation of invalid type 10",
                Self::Truncated => {
                    "a CIGAR of 100 operation(s) that runs past the end of the record"
                }
            }
        }
    }

    /// The streams of [`a_malformed_mate_cigar_is_an_error`] and
    /// [`a_truncated_mate_cigar_leaves_the_unmapped_read_without_mc`]: a half-mapped template's
    /// reads, with the index of the record that would join them (`failing`) if the unmapped read
    /// has no `MC`.
    ///
    /// A mapped read whose CIGAR has an operation of an invalid type cannot give its unmapped
    /// mate, without `MC`, an `MC` tag: grouping fails with an error naming the read and what to
    /// do at the record that would join them (`failing`, its index), rather than panicking or
    /// leaving the read without `MC`, whichever read comes first and whether they are next to each
    /// other. An unmapped read with `MC` needs none, and is grouped as usual, in either order.
    #[rstest]
    #[case::unmapped_read_first(
        &[Rec::Unmapped("u", 500, true, None), Rec::Mapped("u", 500, true, false)],
        Some(1),
    )]
    #[case::unmapped_read_first_apart(
        &[
            Rec::Unmapped("b", 500, true, None),
            Rec::Fragment("between", 505),
            Rec::Mapped("b", 500, true, false),
        ],
        Some(2),
    )]
    #[case::mapped_read_first(
        &[Rec::Mapped("x", 500, false, true), Rec::Unmapped("x", 500, false, None)],
        Some(1),
    )]
    #[case::mapped_read_first_apart(
        &[
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("mid", 499),
            Rec::Unmapped("c", 500, false, None),
        ],
        Some(2),
    )]
    #[case::unmapped_read_with_mc(
        &[Rec::Unmapped("u", 500, true, Some("10M")), Rec::Mapped("u", 500, true, false)],
        None,
    )]
    #[case::unmapped_read_with_mc_apart(
        &[
            Rec::Unmapped("b", 500, true, Some("10M")),
            Rec::Fragment("between", 505),
            Rec::Mapped("b", 500, true, false),
        ],
        None,
    )]
    #[case::mapped_read_first_its_mate_with_mc(
        &[Rec::Mapped("x", 500, false, true), Rec::Unmapped("x", 500, false, Some("2S6M2S"))],
        None,
    )]
    #[case::mapped_read_first_apart_its_mate_with_mc(
        &[
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("mid", 499),
            Rec::Unmapped("c", 500, false, Some("2S6M2S")),
        ],
        None,
    )]
    fn a_malformed_mate_cigar_is_an_error(#[case] stream: &[Rec], #[case] failing: Option<usize>) {
        let malformed = Malformed::OpType;
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
        let mut errors = Vec::new();
        for (i, rec) in stream.iter().enumerate() {
            let read = rec.read();
            let mut decoded = read.decoded();
            if read.flags & flags::UNMAPPED == 0 && read.flags & flags::PAIRED != 0 {
                decoded = malformed.apply(decoded);
            }
            if let Err(error) = grouper.add_record(decoded) {
                errors.push((i, error.kind(), error.to_string()));
            }
        }
        let expected: Vec<_> = failing
            .map(|i| {
                let name = stream[i].read().name;
                (
                    i,
                    std::io::ErrorKind::InvalidData,
                    format!(
                        "read '{name}' has {}, so its unmapped mate, which has no MC tag, cannot \
                         be given one; the input has a malformed record: check it with 'samtools \
                         view' and re-align the reads, or add MC tags to the unmapped reads (as \
                         'fgumi zipper' does)",
                        malformed.cause()
                    ),
                )
            })
            .into_iter()
            .collect();
        assert_eq!(errors, expected);
    }

    /// A mapped read whose CIGAR runs past the end of its record is not failed on: the unmapped
    /// mate is left without `MC` (what an unmapped read with `MC` keeps), every record is still
    /// written, and the template filter then decides the template (see
    /// `a_truncated_record_is_rejected_by_the_template_filter` in `commands::dedup`), as it does
    /// without the join, whichever read comes first and whether they are next to each other.
    #[rstest]
    #[case::unmapped_read_first(
        &[Rec::Unmapped("u", 500, true, None), Rec::Mapped("u", 500, true, false)],
        vec![None, None],
    )]
    #[case::unmapped_read_first_apart(
        &[
            Rec::Unmapped("b", 500, true, None),
            Rec::Fragment("between", 505),
            Rec::Mapped("b", 500, true, false),
        ],
        vec![None, None, None],
    )]
    #[case::mapped_read_first(
        &[Rec::Mapped("x", 500, false, true), Rec::Unmapped("x", 500, false, None)],
        vec![None, None],
    )]
    #[case::mapped_read_first_apart(
        &[
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("mid", 499),
            Rec::Unmapped("c", 500, false, None),
        ],
        vec![None, None, None],
    )]
    #[case::unmapped_read_with_mc(
        &[Rec::Unmapped("u", 500, true, Some("10M")), Rec::Mapped("u", 500, true, false)],
        vec![None, Some("10M".to_string())],
    )]
    #[case::mapped_read_first_its_mate_with_mc_apart(
        &[
            Rec::Mapped("c", 500, false, true),
            Rec::Fragment("mid", 499),
            Rec::Unmapped("c", 500, false, Some("2S6M2S")),
        ],
        vec![None, None, Some("2S6M2S".to_string())],
    )]
    fn a_truncated_mate_cigar_leaves_the_unmapped_read_without_mc(
        #[case] stream: &[Rec],
        #[case] expected_mc: Vec<Option<String>>,
    ) {
        let mut grouper = RecordPositionGrouper::with_secondary_supplementary();
        let mut groups = Vec::new();
        for rec in stream {
            let read = rec.read();
            let mut decoded = read.decoded();
            if read.flags & flags::UNMAPPED == 0 && read.flags & flags::PAIRED != 0 {
                decoded = Malformed::Truncated.apply(decoded);
            }
            groups.extend(grouper.add_record(decoded).expect("a truncated CIGAR is not an error"));
        }
        while let Some(group) = grouper.finish().expect("no error") {
            groups.push(group);
        }
        assert!(!grouper.has_pending());
        let mut mc: Vec<Option<String>> = groups
            .iter()
            .flat_map(|group| &group.records)
            .map(|r| {
                fgumi_raw_bam::find_mc_tag_in_record(r.raw_bytes())
                    .map(|mc| String::from_utf8_lossy(mc).into_owned())
            })
            .collect();
        let mut expected_mc = expected_mc;
        mc.sort();
        expected_mc.sort();
        assert_eq!(mc, expected_mc);
    }

    /// A mate too short for its fixed fields (which the grouper never passes, having read its name
    /// first) or one whose CIGAR runs past its end leaves the unmapped read without `MC`, as the
    /// template filter then handles the malformed record; a mate with a valid CIGAR gives it.
    #[rstest]
    #[case::shorter_than_fixed_fields(Some(20), None)]
    #[case::truncated(None, None)]
    #[case::valid(Some(usize::MAX), Some("10M"))]
    fn give_mate_cigar_leaves_mc_off_for_a_malformed_mate(
        #[case] mate_len: Option<usize>,
        #[case] expected: Option<&str>,
    ) {
        let mut unmapped = Read::unmapped("x", 500).decoded();
        let mut mate = Read::mapped("x", 500).decoded();
        match mate_len {
            None => mate = Malformed::Truncated.apply(mate),
            Some(len) => mate.raw_bytes_mut().as_mut_vec().truncate(len),
        }
        let mut cigar = Vec::new();
        super::give_mate_cigar(&mut cigar, &mut unmapped, mate.raw_bytes()).expect("no error");
        let mc = fgumi_raw_bam::find_mc_tag_in_record(unmapped.raw_bytes())
            .map(|mc| String::from_utf8_lossy(mc).into_owned());
        assert_eq!(mc.as_deref(), expected);
    }

    /// A mate whose CIGAR has an operation of length zero gives its unmapped read no `MC`.
    #[rstest]
    #[case::only(&[(0, 0)])]
    #[case::last(&[(0, 5), (6, 0)])]
    fn give_mate_cigar_leaves_mc_off_for_a_zero_length_operation(#[case] ops: &[(u32, usize)]) {
        let ops: Vec<u32> =
            ops.iter().map(|&(op, len)| fgumi_raw_bam::encode_op(op, len)).collect();
        let mut unmapped = Read::unmapped("x", 500).decoded();
        let mut mate = Read::mapped("x", 500).decoded();
        mate.raw_bytes_mut().set_cigar_ops(&ops);
        super::give_mate_cigar(&mut Vec::new(), &mut unmapped, mate.raw_bytes()).expect("no error");
        assert_eq!(fgumi_raw_bam::find_mc_tag_in_record(unmapped.raw_bytes()), None);
    }

    /// Giving an unmapped read its mate's `MC` keeps no UMI position the write made stale: one
    /// replacing an `MC` of another type before the `RX` moves the `RX`.
    #[rstest]
    #[case::no_mc(false)]
    #[case::integer_mc_before_the_umi(true)]
    fn give_mate_cigar_leaves_no_stale_umi_position(#[case] integer_mc: bool) {
        const UMI: &[u8] = b"ACGTTTGA";
        let mut unmapped = Read::unmapped("x", 500).decoded();
        let mut tags = Vec::new();
        if integer_mc {
            tags.extend_from_slice(b"MCi\x01\x00\x00\x00");
        }
        tags.extend_from_slice(b"RXZ");
        tags.extend_from_slice(UMI);
        tags.push(0);
        let raw = unmapped.raw_bytes_mut().as_mut_vec();
        raw.extend_from_slice(&tags);
        let offset = raw.len() - UMI.len() - 1;
        unmapped.set_cached_umi(u32::try_from(offset).unwrap(), 8);
        let mut mate = Read::mapped("x", 500).decoded();
        mate.raw_bytes_mut()
            .set_cigar_ops(&[fgumi_raw_bam::encode_op(4, 2), fgumi_raw_bam::encode_op(0, 8)]);
        super::give_mate_cigar(&mut Vec::new(), &mut unmapped, mate.raw_bytes()).expect("no error");
        let raw = unmapped.raw_bytes();
        assert_eq!(fgumi_raw_bam::find_mc_tag_in_record(raw), Some(&b"2S8M"[..]));
        let aux = fgumi_raw_bam::aux_data_slice(raw);
        assert_eq!(fgumi_raw_bam::find_string_tag(aux, SamTag::RX), Some(UMI));
        if let Some((offset, len)) = unmapped.cached_umi_position_opt() {
            let at = usize::try_from(offset).unwrap();
            assert_eq!(&raw[at..at + usize::from(len)], UMI, "a position kept is the UMI's");
        }
    }
}

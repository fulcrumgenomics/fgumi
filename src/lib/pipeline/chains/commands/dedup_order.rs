//! Template-coordinate output order for `fgumi dedup`.
//!
//! Dedup emits each position group's records together, but a group's key need
//! not match its records' sort keys. Read groups in `LB:unknown` and with no `LB`
//! share a position group but not a sort key, and a template whose cell barcode
//! is on one mate only has two sort keys, the later of which can equal the next
//! group's. Molecule order within a group, and groups written one after another,
//! can then contradict template-coordinate order.
//!
//! The order is repaired by streaming, not by sorting the whole output:
//!
//! - The position grouper emits groups in order of their first record, so the
//!   first input record of the group after `g` sorts no later than any record
//!   of that group or of any group after it. Of a record read in place, dedup
//!   changes only the duplicate flag and `MI`, so its coordinate prefix (every key lane before
//!   `MI`) is the same in the output as in the input. That first record's prefix is
//!   therefore a lower bound — `g`'s [`ReleaseBound`] — on every output record
//!   still to come. (Fully unmapped reads that will be rejected come in parts
//!   that are not contiguous, but nothing of them is written.)
//!   The half-mapped join also moves templates: it writes those it held at the
//!   end of their contig, with a new `tc`. It holds every bound back to the first
//!   of them not yet written, so the bound still holds.
//! - The serialize step gives a molecule's records one prefix (see below) and
//!   orders each group's records by (prefix, molecule), a duplex molecule's
//!   strands by their own smallest prefix.
//! - [`DedupOrder`] emits a record as soon as its prefix is below the current
//!   bound and carries the rest. At an equal prefix, MI-free records come
//!   first and assigned records in molecule order; `MI` blocks grow from group to
//!   group, so each carried prefix keeps an append-only MI-free list and an
//!   append-only assigned list.
//!
//! # Molecules stay whole
//!
//! Consensus callers read a molecule as consecutive records, but its records can
//! have different prefixes, and prefix order could then put other records
//! between them. So every assigned record is ordered at its molecule's anchor:
//! the smallest prefix among the molecule's written records. An anchor is the
//! prefix of a record in the same group, so the bound holds for it too, and a
//! molecule's records are emitted together or carried in one list.
//!
//! The output is in template-coordinate order exactly when that order keeps
//! every molecule, and each strand of a duplex molecule, whole. Otherwise only
//! molecules with several prefixes are out of order, each written where its first
//! record belongs.
//!
//! # Cost and unsorted input
//!
//! On ordinary input every record is below its group's bound and batches pass
//! through untouched. Carried bytes past [`CARRY_MEMORY_BUDGET`] go to an
//! anonymous temporary file, so the carry stays bounded. The last group's
//! bound is [`ReleaseBound::EndOfInput`], so nothing is carried past the end.
//!
//! Most records need no key extraction: when every primary of a group has one
//! resolved `GroupKey` position key, they all share one prefix (see
//! [`OrderKeys::shares_prefix`]), and an assigned record's `MI` lane follows
//! from its [`MoleculeId`]. Every other record is keyed from its bytes.
//!
//! The bound is only valid for a template-coordinate sorted input. The process
//! step rejects an input whose positions go backwards, so carried records never
//! outlast their position. Tools order the strands, libraries and cell barcodes
//! at one position differently, and there every record is still written exactly
//! once and molecules stay whole; only the order within the position is
//! unconstrained, as the input's was.
//!
//! `fgumi group` needs only [`OrderKeys`]. It writes no MI-free record, and `MI`
//! grows from group to group, so ordering each group on its own
//! ([`OrderKeys::sort_group`]) orders the whole output, with the same exception.
//! Groups gathered from one position (`RawPositionGroup::gathered`) are not
//! contiguous runs, so it orders those together.

use std::collections::{BTreeMap, VecDeque};
use std::fs::File;
use std::io;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

use fgumi_bam_io::{DecodedRecord, GroupKey, named_unknown_read_groups};
use fgumi_raw_bam::{RawRecordView, flags};
use fgumi_sort::{
    LibraryLookup, StampedKind, TemplateKey, TidLayout, cb_hasher, extract_template_key_inline,
};
use fgumi_umi::MoleculeId;
use noodles::sam::Header;

use crate::commands::sort::{TMP_DIRS_ENV, resolve_tmp_dirs};
use crate::grouper::ORDER_CELL_TAG;
use crate::pipeline::core::Unpushed;
use crate::pipeline::core::header::HeaderHandle;
use crate::pipeline::core::held::HeldSlot;
use crate::pipeline::core::item::{HeapSize, Ordered};
use crate::pipeline::core::outputs::OrderedBytesSingle;
use crate::pipeline::core::queues::QueueSpec;
use crate::pipeline::core::reorder::BranchOrdering;
use crate::pipeline::core::step::{Step, StepCtx, StepKind, StepOutcome, StepProfile};
use crate::pipeline::steps::types::{DecompressedBlock, walk_framed_records};

/// The template-coordinate key lanes compared before `MI`: `primary`,
/// `secondary` and `cb_hash`, packed per [`TidLayout`].
pub(crate) type OrderPrefix = (u64, u64, u64);

/// Bytes of carried records held in memory before they spill.
const CARRY_MEMORY_BUDGET: usize = 64 * 1024 * 1024;

/// Target size of an emitted block when several carried pieces are joined.
const TARGET_BLOCK_BYTES: usize = 1024 * 1024;

/// A lower bound on the prefix of every record emitted after a group.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum ReleaseBound {
    /// The prefix of the first input record of the next group.
    Before(OrderPrefix),
    /// No record follows the group. Sorts after every `Before`.
    EndOfInput,
}

impl ReleaseBound {
    /// Whether a record with `prefix` can no longer be preceded by a later one.
    fn admits(self, prefix: OrderPrefix) -> bool {
        ReleaseBound::Before(prefix) < self
    }
}

/// A position group's output-order facts, read from its input records.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct GroupOrder {
    /// The coordinate prefix of the next group's first input record, which no
    /// later output record precedes.
    pub(crate) release_bound: ReleaseBound,
    /// The prefix all of the group's primary records share, if they do;
    /// otherwise each record is keyed on its own.
    pub(crate) primary_prefix: Option<OrderPrefix>,
}

/// Extracts output-order keys with the same library ordinals, cell-barcode
/// hash and tag as template-coordinate verification.
pub(crate) struct OrderKeys {
    header: HeaderHandle,
    libraries: OnceLock<Libraries>,
    cells: ahash::RandomState,
}

/// The header-derived part of [`OrderKeys`].
struct Libraries {
    lookup: LibraryLookup,
    /// How the header's reference count packs positions into the key lanes.
    layout: TidLayout,
    /// Whether equal `GroupKey::library_idx` values imply equal sort ordinals.
    index_implies_ordinal: bool,
}

impl Libraries {
    fn from_header(header: &Header) -> Self {
        // `LibraryIndex` files a read group without `LB` under the unknown
        // library's name, so an explicit `LB` of that name shares its index;
        // the sort's `LibraryLookup` keeps the two apart.
        let names_unknown = named_unknown_read_groups(header).next().is_some();
        Self {
            lookup: LibraryLookup::from_header(header),
            layout: TidLayout::for_header(header),
            index_implies_ordinal: !names_unknown,
        }
    }
}

impl OrderKeys {
    pub(crate) fn new(header: HeaderHandle) -> Self {
        Self { header, libraries: OnceLock::new(), cells: cb_hasher() }
    }

    fn libraries(&self) -> io::Result<&Libraries> {
        if let Some(libraries) = self.libraries.get() {
            return Ok(libraries);
        }
        // Decode publishes records only after this header resolves, including
        // the completed header of a fused align chain.
        let header = self.header.try_get().ok_or_else(|| {
            io::Error::other("grouped records arrived before their header resolved")
        })??;
        Ok(self.libraries.get_or_init(|| Libraries::from_header(header)))
    }

    /// The prefix and `MI` lane (zero when absent) of one raw record.
    fn key(&self, raw: &[u8]) -> io::Result<(OrderPrefix, u64)> {
        let Libraries { lookup, layout, .. } = self.libraries()?;
        let key =
            extract_template_key_inline(raw, lookup, Some(ORDER_CELL_TAG), &self.cells, *layout);
        Ok(((key.primary, key.secondary, key.cb_hash), key.tertiary))
    }

    /// Order the framed records of one position group, or of all those gathered from one
    /// position (see [`order_group`]).
    pub(crate) fn sort_group(&self, framed: &mut [u8]) -> io::Result<()> {
        let mut records = Vec::new();
        let mut end = 0;
        walk_framed_records(framed, |raw| {
            let start = end;
            end += size_of::<u32>() + raw.len();
            let (prefix, mi_lane) = self.key(raw)?;
            records.push(RecordMeta { start, end, prefix, mi_lane });
            Ok(())
        })?;
        order_group(framed, &mut records);
        Ok(())
    }

    /// The coordinate prefix of one raw record.
    pub(crate) fn prefix(&self, raw: &[u8]) -> io::Result<OrderPrefix> {
        Ok(self.key(raw)?.0)
    }

    /// The references and positions of a template's two ends, in sort order,
    /// without the strands, library or cell barcode that `prefix` also holds.
    pub(crate) fn position(&self, prefix: OrderPrefix) -> io::Result<(u64, u64)> {
        let (primary, secondary, _) = prefix;
        Ok(match self.libraries()?.layout {
            // The strands and library are the low 18 bits of `secondary`, below `pos2`, in the
            // forms that sort at the head of a contig, which leave the second tid lane 0 (see
            // `TemplateKey::with_form`).
            TidLayout::Narrow if primary & 0xFFFF_0000_0000 == 0 => (primary, secondary >> 18),
            // They are its low half in every other key.
            TidLayout::Narrow => (primary, secondary >> 32),
            TidLayout::Wide => (primary, secondary),
        })
    }

    /// Whether all of a group's primary records have the same prefix, judged
    /// from the position keys decode gave them.
    ///
    /// Decode and the sort derive a primary's coordinates from the same fields
    /// by the same rules, so equal resolved position keys imply equal prefixes.
    /// That needs a resolved key (one without a reference holds no coordinates), the
    /// mate position the grouper requires of a mapped pair, and a header whose
    /// library indexes determine the sort's library ordinals. It also needs a group
    /// of templates `fgumi zipper` does not stamp: the sort keys a half-mapped or
    /// cross-contig primary by its `tc` when it has one, and decode ignores that, so
    /// a stamped and an unstamped one can share a position key but not a prefix.
    /// Secondary and supplementary records are ignored; key those from their bytes.
    pub(crate) fn shares_prefix(&self, records: &[DecodedRecord]) -> io::Result<bool> {
        let mut primaries = records.iter().filter(|r| is_primary(r.raw_bytes()));
        let Some(first) = primaries.clone().next().map(|r| r.key.position_key()) else {
            return Ok(false);
        };
        let (ref_id, ..) = first;
        Ok(ref_id != GroupKey::UNKNOWN_REF
            && self.libraries()?.index_implies_ordinal
            && primaries.all(|r| r.key.position_key() == first && !may_be_stamped(r.raw_bytes())))
    }
}

impl std::fmt::Debug for OrderKeys {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("OrderKeys").finish_non_exhaustive()
    }
}

/// Whether a raw record is a primary of a template that `fgumi zipper` stamps with a `tc` form
/// that the sort keys it by.
fn may_be_stamped(raw: &[u8]) -> bool {
    let view = RawRecordView::new(raw);
    StampedKind::of_primary(view.flags(), view.ref_id(), view.mate_ref_id()).is_some()
}

/// Whether a raw record is neither secondary nor supplementary.
pub(crate) fn is_primary(raw: &[u8]) -> bool {
    RawRecordView::new(raw).flags() & (flags::SECONDARY | flags::SUPPLEMENTARY) == 0
}

/// The `MI` lane of a record tagged with `mi`, or `None` when unassigned.
pub(crate) fn assigned_mi_lane(mi: MoleculeId) -> Option<u64> {
    mi.id().map(|id| TemplateKey::mi_lane(Some((id, !matches!(mi, MoleculeId::PairedB(_))))))
}

/// One serialized record of a [`DedupSerializedBatch`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct RecordMeta {
    /// Byte range of the framed record in the batch.
    start: usize,
    end: usize,
    /// The prefix the record is ordered at: its own until its group is
    /// finished, then its molecule's anchor.
    prefix: OrderPrefix,
    /// The `MI` lane: zero for an MI-free record.
    mi_lane: u64,
}

impl RecordMeta {
    /// The output sort key: (prefix, `MI` lane).
    fn order(&self) -> (OrderPrefix, u64) {
        (self.prefix, self.mi_lane)
    }

    /// The molecule number of an assigned record, shared by both strands: the
    /// `MI` lane holds it above one strand bit.
    fn molecule(&self) -> u64 {
        self.mi_lane >> 1
    }
}

/// Order the `records` of one group, or of several gathered from one position, which are
/// contiguous in `bytes`, and move their bytes to match: by (prefix, `MI` lane), with each
/// molecule whole at its anchor.
fn order_group(bytes: &mut [u8], records: &mut [RecordMeta]) {
    if records.iter().any(|meta| meta.prefix != records[0].prefix) {
        order_mixed_group(bytes, records);
    } else if !records.is_sorted_by_key(RecordMeta::order) {
        permute_records(bytes, records, |records| records.sort_by_key(RecordMeta::order));
    }
}

/// [`order_group`] for a group whose records have several prefixes.
#[cold]
fn order_mixed_group(bytes: &mut [u8], records: &mut [RecordMeta]) {
    permute_records(bytes, records, |records| {
        // Bring each molecule together, its strands in order of their smallest
        // prefix. The sorts are stable, so ties keep their input order.
        records.sort_by_key(|meta| (meta.mi_lane, meta.prefix));
        let assigned = records.partition_point(|meta| meta.mi_lane == 0);
        for molecule in records[assigned..].chunk_by_mut(|a, b| a.molecule() == b.molecule()) {
            let second = molecule.partition_point(|meta| meta.mi_lane == molecule[0].mi_lane);
            if molecule.get(second).is_some_and(|meta| meta.prefix < molecule[0].prefix) {
                molecule.rotate_left(second);
            }
            let anchor = molecule[0].prefix;
            for meta in molecule {
                meta.prefix = anchor;
            }
        }
        records.sort_by_key(|meta| (meta.prefix, meta.molecule()));
    });
}

/// Reorder `records`, which are contiguous in `bytes`, and move their bytes to
/// match.
fn permute_records(
    bytes: &mut [u8],
    records: &mut [RecordMeta],
    reorder: impl FnOnce(&mut [RecordMeta]),
) {
    let (Some(first), Some(last)) = (records.first(), records.last()) else { return };
    let start = first.start;
    let region = bytes[start..last.end].to_vec();
    reorder(records);
    let mut at = start;
    for meta in records {
        let len = meta.end - meta.start;
        bytes[at..at + len].copy_from_slice(&region[meta.start - start..meta.end - start]);
        *meta = RecordMeta { start: at, end: at + len, ..*meta };
        at += len;
    }
}

/// One position group of a [`DedupSerializedBatch`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct SerializedGroup {
    /// End (exclusive) of this group's records in `records`.
    record_end: usize,
    bound: ReleaseBound,
}

/// The dedup serialize step's output: framed records with their order keys,
/// each group's records already in output order.
#[derive(Debug, Default)]
pub(crate) struct DedupSerializedBatch {
    batch_serial: u64,
    bytes: Vec<u8>,
    records: Vec<RecordMeta>,
    groups: Vec<SerializedGroup>,
}

impl DedupSerializedBatch {
    pub(crate) fn new(batch_serial: u64, capacity: usize, records: usize) -> Self {
        Self {
            batch_serial,
            bytes: Vec::with_capacity(capacity),
            records: Vec::with_capacity(records),
            groups: Vec::new(),
        }
    }

    /// Append one framed record and its key to the open group. `known` is the
    /// key when the caller has it; otherwise it is extracted from `raw`.
    pub(crate) fn push_record(
        &mut self,
        raw: &[u8],
        known: Option<(OrderPrefix, u64)>,
        keys: &OrderKeys,
    ) -> io::Result<()> {
        let (prefix, mi_lane) = match known {
            Some(key) => {
                debug_assert_eq!(key, keys.key(raw)?, "known dedup order key");
                key
            }
            None => keys.key(raw)?,
        };
        let start = self.bytes.len();
        fgumi_raw_bam::write_framed_record(&mut self.bytes, raw)?;
        self.records.push(RecordMeta { start, end: self.bytes.len(), prefix, mi_lane });
        Ok(())
    }

    /// Close the open group and order its records (see [`order_group`]).
    pub(crate) fn finish_group(&mut self, bound: ReleaseBound) {
        let first = self.groups.last().map_or(0, |group| group.record_end);
        order_group(&mut self.bytes, &mut self.records[first..]);
        self.groups.push(SerializedGroup { record_end: self.records.len(), bound });
    }

    /// Whether every group's records are below its bound, so that with nothing
    /// carried the batch's bytes are already in output order.
    fn self_contained(&self) -> bool {
        let mut first = 0;
        self.groups.iter().all(|group| {
            let records = &self.records[first..group.record_end];
            first = group.record_end;
            records.last().is_none_or(|last| group.bound.admits(last.prefix))
        })
    }
}

impl HeapSize for DedupSerializedBatch {
    fn heap_size(&self) -> usize {
        self.bytes.capacity()
            + self.records.capacity() * std::mem::size_of::<RecordMeta>()
            + self.groups.capacity() * std::mem::size_of::<SerializedGroup>()
    }
}

impl Ordered for DedupSerializedBatch {
    fn ordinal(&self) -> u64 {
        self.batch_serial
    }
}

/// An anonymous temporary file of spilled carried bytes. Segments are appended
/// and read back once each; the file is truncated whenever none is pending.
struct SpillFile {
    file: File,
    dir: PathBuf,
    len: u64,
    pending: u64,
}

impl SpillFile {
    /// Create the file in the first `FGUMI_TMP_DIRS` entry, else the system
    /// temporary directory (`TMPDIR`).
    fn new() -> io::Result<Self> {
        let roots = resolve_tmp_dirs(&[], std::env::var(TMP_DIRS_ENV).ok().as_deref());
        Self::new_in(roots.first().cloned().unwrap_or_else(std::env::temp_dir))
    }

    fn new_in(dir: PathBuf) -> io::Result<Self> {
        let file = std::fs::create_dir_all(&dir)
            .and_then(|()| tempfile::tempfile_in(&dir))
            .map_err(|e| spill_error(&dir, "create", &e))?;
        Ok(Self { file, dir, len: 0, pending: 0 })
    }

    fn append(&mut self, bytes: &[u8]) -> io::Result<Segment> {
        let segment = Segment { offset: self.len, len: bytes.len() as u64 };
        self.file
            .write_all_at(bytes, segment.offset)
            .map_err(|e| spill_error(&self.dir, "write", &e))?;
        self.len += segment.len;
        self.pending += segment.len;
        Ok(segment)
    }

    fn take(&mut self, segment: Segment) -> io::Result<Vec<u8>> {
        let len = usize::try_from(segment.len).map_err(io::Error::other)?;
        let mut bytes = vec![0; len];
        self.file
            .read_exact_at(&mut bytes, segment.offset)
            .map_err(|e| spill_error(&self.dir, "read", &e))?;
        self.pending -= segment.len;
        if self.pending == 0 {
            self.file.set_len(0).map_err(|e| spill_error(&self.dir, "truncate", &e))?;
            self.len = 0;
        }
        Ok(bytes)
    }
}

/// Name the spill file and its directory in an error, keeping the error's kind.
fn spill_error(dir: &Path, action: &str, error: &io::Error) -> io::Error {
    io::Error::new(
        error.kind(),
        format!(
            "failed to {action} dedup's temporary output-ordering file in {}: {error} \
             (set {TMP_DIRS_ENV} or TMPDIR to move it)",
            dir.display()
        ),
    )
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Segment {
    offset: u64,
    len: u64,
}

/// An append-only list of framed records: spilled segments, then memory.
#[derive(Default)]
struct Fifo {
    spilled: Vec<Segment>,
    memory: Vec<u8>,
}

impl Fifo {
    fn drain_into(&mut self, out: &mut VecDeque<Piece>) {
        out.extend(self.spilled.drain(..).map(Piece::Spilled));
        if !self.memory.is_empty() {
            out.push_back(Piece::Bytes(std::mem::take(&mut self.memory)));
        }
    }
}

/// The carried records of one prefix.
#[derive(Default)]
struct Run {
    mi_free: Fifo,
    assigned: Fifo,
    /// The last `MI` lane appended to `assigned`.
    last_mi_lane: u64,
}

/// Output waiting to be emitted, in order.
enum Piece {
    Bytes(Vec<u8>),
    Spilled(Segment),
}

/// Carried records by prefix, and the output they are released into.
struct Carry {
    runs: BTreeMap<OrderPrefix, Run>,
    memory: usize,
    budget: usize,
    spill: Option<SpillFile>,
    out: VecDeque<Piece>,
}

impl Carry {
    fn new(budget: usize) -> Self {
        Self { runs: BTreeMap::new(), memory: 0, budget, spill: None, out: VecDeque::new() }
    }

    fn push_bytes(&mut self, bytes: &[u8]) {
        if bytes.is_empty() {
            return;
        }
        match self.out.back_mut() {
            Some(Piece::Bytes(last)) if last.len() < TARGET_BLOCK_BYTES => {
                last.extend_from_slice(bytes);
            }
            _ => self.out.push_back(Piece::Bytes(bytes.to_vec())),
        }
    }

    /// Order one serialized batch into the output.
    fn accept(&mut self, batch: DedupSerializedBatch) -> io::Result<()> {
        if self.runs.is_empty() && batch.self_contained() {
            if !batch.bytes.is_empty() {
                self.out.push_back(Piece::Bytes(batch.bytes));
            }
            return Ok(());
        }
        let mut first = 0;
        for group in &batch.groups {
            let records = &batch.records[first..group.record_end];
            first = group.record_end;
            let contained = records.last().is_none_or(|last| group.bound.admits(last.prefix));
            if self.runs.is_empty() && contained {
                if let (Some(head), Some(tail)) = (records.first(), records.last()) {
                    self.push_bytes(&batch.bytes[head.start..tail.end]);
                }
            } else {
                self.carry(&batch.bytes, records)?;
            }
            self.release(group.bound);
        }
        Ok(())
    }

    /// Append one group's ordered records to the runs of their prefixes.
    fn carry(&mut self, bytes: &[u8], records: &[RecordMeta]) -> io::Result<()> {
        for chunk in records.chunk_by(|a, b| a.prefix == b.prefix) {
            let run = self.runs.entry(chunk[0].prefix).or_default();
            let split = chunk.partition_point(|meta| meta.mi_lane == 0);
            let (mi_free, assigned) = chunk.split_at(split);
            if let (Some(head), Some(tail)) = (mi_free.first(), mi_free.last()) {
                run.mi_free.memory.extend_from_slice(&bytes[head.start..tail.end]);
                self.memory += tail.end - head.start;
            }
            if let (Some(head), Some(tail)) = (assigned.first(), assigned.last()) {
                // Each group's MI block follows the previous group's, so a run's
                // assigned records arrive in MI order.
                if head.mi_lane < run.last_mi_lane {
                    return Err(io::Error::other(
                        "dedup output order: molecule IDs decreased at one coordinate",
                    ));
                }
                run.last_mi_lane = tail.mi_lane;
                run.assigned.memory.extend_from_slice(&bytes[head.start..tail.end]);
                self.memory += tail.end - head.start;
            }
        }
        if self.memory > self.budget {
            self.spill_all()?;
        }
        Ok(())
    }

    /// Move every in-memory list to the spill file. Spilling them all in one
    /// pass costs one scan of the runs per budget's worth of records, however
    /// many small runs an unsorted input leaves carried.
    fn spill_all(&mut self) -> io::Result<()> {
        let spill = match &mut self.spill {
            Some(spill) => spill,
            empty => empty.insert(SpillFile::new()?),
        };
        for fifo in self.runs.values_mut().flat_map(|run| [&mut run.mi_free, &mut run.assigned]) {
            if !fifo.memory.is_empty() {
                fifo.spilled.push(spill.append(&fifo.memory)?);
                fifo.memory = Vec::new();
            }
        }
        self.memory = 0;
        Ok(())
    }

    /// Release every run below `bound`, in prefix order.
    fn release(&mut self, bound: ReleaseBound) {
        let released = match bound {
            ReleaseBound::EndOfInput => std::mem::take(&mut self.runs),
            ReleaseBound::Before(prefix) => {
                let rest = self.runs.split_off(&prefix);
                std::mem::replace(&mut self.runs, rest)
            }
        };
        for (_, mut run) in released {
            self.memory -= run.mi_free.memory.len() + run.assigned.memory.len();
            run.mi_free.drain_into(&mut self.out);
            run.assigned.drain_into(&mut self.out);
        }
    }

    /// The next output block, joining pieces up to [`TARGET_BLOCK_BYTES`].
    fn next_block(&mut self) -> io::Result<Option<Vec<u8>>> {
        let mut block: Option<Vec<u8>> = None;
        while let Some(piece) = self.out.pop_front() {
            let bytes = match piece {
                Piece::Bytes(bytes) => bytes,
                Piece::Spilled(segment) => self
                    .spill
                    .as_mut()
                    .ok_or_else(|| io::Error::other("spilled dedup records without a spill file"))?
                    .take(segment)?,
            };
            match &mut block {
                None => block = Some(bytes),
                Some(block) => block.extend_from_slice(&bytes),
            }
            if block.as_ref().is_some_and(|block| block.len() >= TARGET_BLOCK_BYTES) {
                break;
            }
        }
        Ok(block)
    }
}

/// `Serial` step that streams dedup's serialized batches into
/// template-coordinate order (see the module docs).
pub(crate) struct DedupOrder {
    carry: Carry,
    held: HeldSlot<Unpushed<DecompressedBlock>>,
    next_ordinal: u64,
    limit_bytes: u64,
}

impl DedupOrder {
    pub(crate) fn new(limit_bytes: u64) -> Self {
        Self::with_budget(limit_bytes, CARRY_MEMORY_BUDGET)
    }

    fn with_budget(limit_bytes: u64, budget: usize) -> Self {
        Self { carry: Carry::new(budget), held: HeldSlot::new(), next_ordinal: 0, limit_bytes }
    }

    /// Push the next ready block, if any, holding it when the queue is full.
    /// The held slot must be empty.
    fn emit(&mut self, ctx: &mut StepCtx<'_, Self>) -> io::Result<bool> {
        let Some(bytes) = self.carry.next_block()? else { return Ok(false) };
        let block = DecompressedBlock { batch_serial: self.next_ordinal, bytes };
        self.next_ordinal += 1;
        if let Err(unpushed) = ctx.outputs.push(block) {
            self.held.put(unpushed);
        }
        Ok(true)
    }
}

impl Step for DedupOrder {
    type Input = DedupSerializedBatch;
    type Outputs = OrderedBytesSingle<DecompressedBlock>;

    fn profile(&self) -> StepProfile {
        StepProfile {
            name: "DedupOrder",
            kind: StepKind::Serial,
            sticky: false,
            output_queues: vec![QueueSpec::ByteBounded { limit_bytes: self.limit_bytes }],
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
        if self.emit(ctx)? {
            return Ok(StepOutcome::Progress);
        }
        let Some(batch) = ctx.input.pop() else {
            if !ctx.input.is_drained() {
                return Ok(StepOutcome::NoProgress);
            }
            if self.carry.runs.is_empty() {
                return Ok(StepOutcome::Finished);
            }
            // The last group's bound releases everything; this is a backstop.
            self.carry.release(ReleaseBound::EndOfInput);
            return Ok(StepOutcome::Progress);
        };
        self.carry.accept(batch)?;
        self.emit(ctx)?;
        Ok(StepOutcome::Progress)
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::sam::SamTag;
    use fgumi_pipeline_core::InputHandle;
    use fgumi_sort::TemplateKeyForm;
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
    use proptest::prelude::*;
    use rstest::rstest;

    /// One test record: `(primary lane, MI lane)`; its payload is its index.
    type Rec = (u64, u64);

    /// A group's records and the primary lane its bound sits before (`None`
    /// for the end of input).
    type Group<'a> = (&'a [Rec], Option<u64>);

    fn prefix(primary: u64) -> OrderPrefix {
        (primary, 0, 0)
    }

    /// Serialize `groups` into batches of `per_batch` groups, numbering records
    /// in input order.
    fn batches(groups: &[Group], per_batch: usize) -> Vec<DedupSerializedBatch> {
        let mut id = 0u32;
        groups
            .chunks(per_batch)
            .enumerate()
            .map(|(serial, chunk)| {
                let mut batch = DedupSerializedBatch::new(serial as u64, 0, 0);
                for (records, bound) in chunk {
                    for &(primary, mi_lane) in *records {
                        let start = batch.bytes.len();
                        fgumi_raw_bam::write_framed_record(&mut batch.bytes, &id.to_le_bytes())
                            .unwrap();
                        id += 1;
                        let end = batch.bytes.len();
                        batch.records.push(RecordMeta {
                            start,
                            end,
                            prefix: prefix(primary),
                            mi_lane,
                        });
                    }
                    batch.finish_group(bound.map_or(ReleaseBound::EndOfInput, |primary| {
                        ReleaseBound::Before(prefix(primary))
                    }));
                }
                batch
            })
            .collect()
    }

    /// Order `groups` through a carry and return the emitted record ids.
    fn order(groups: &[Group], per_batch: usize, budget: usize) -> io::Result<Vec<u32>> {
        let mut carry = Carry::new(budget);
        let mut bytes = Vec::new();
        for batch in batches(groups, per_batch) {
            carry.accept(batch)?;
            while let Some(block) = carry.next_block()? {
                bytes.extend(block);
            }
        }
        assert!(carry.runs.is_empty(), "the end-of-input bound releases every run");
        assert_eq!(carry.memory, 0);
        Ok(bytes
            .chunks_exact(8)
            .map(|framed| u32::from_le_bytes(framed[4..].try_into().unwrap()))
            .collect())
    }

    /// Group-crossing equal prefixes and records ahead of their group are
    /// released in (prefix, MI lane) order, through memory or the spill file.
    #[rstest]
    #[case::disjoint_groups_pass_through(
        &[(&[(1, 2), (1, 4)][..], Some(2)), (&[(2, 6)][..], None)],
        &[0, 1, 2]
    )]
    #[case::mi_free_in_a_later_group_precedes(
        &[(&[(5, 2)][..], Some(5)), (&[(5, 0)][..], None)],
        &[1, 0]
    )]
    #[case::record_ahead_of_its_group(
        &[(&[(5, 0), (7, 2)][..], Some(6)), (&[(6, 4)][..], Some(7)), (&[(7, 0), (7, 6)][..], None)],
        &[0, 2, 3, 1, 4]
    )]
    #[case::within_group_order(
        &[(&[(3, 4), (3, 0), (2, 2)][..], Some(4)), (&[(4, 6)][..], None)],
        &[2, 1, 0, 3]
    )]
    #[case::run_spans_many_groups(
        &[(&[(5, 2)][..], Some(5)), (&[(5, 0)][..], Some(5)), (&[(5, 4)][..], Some(5)), (&[(5, 0)][..], None)],
        &[1, 3, 0, 2]
    )]
    #[case::later_molecule_at_an_equal_prefix(
        &[(&[(5, 2), (7, 2)][..], Some(7)), (&[(7, 4)][..], None)],
        &[0, 1, 2]
    )]
    #[case::bottom_strand_sorts_first(&[(&[(7, 2), (5, 3)][..], None)], &[1, 0])]
    #[case::one_list_grows_past_a_spill(
        &[(&[(5, 2)][..], Some(5)), (&[(5, 4)][..], Some(5)), (&[(5, 6)][..], None)],
        &[0, 1, 2]
    )]
    fn carry_releases_in_canonical_order(
        #[case] groups: &[Group],
        #[case] expected: &[u32],
        #[values(1, 2, 64)] per_batch: usize,
        // Each framed record is 8 bytes, so 8 spills on every second one and
        // leaves lists that are part spilled, part in memory.
        #[values(usize::MAX, 8, 0)] budget: usize,
    ) {
        assert_eq!(order(groups, per_batch, budget).unwrap(), expected);
    }

    /// A molecule with several prefixes is written whole, at its smallest one,
    /// whether its own group or a later one holds the records in between.
    #[rstest]
    #[case::molecule_in_its_group(&[(&[(5, 2), (5, 4), (7, 2)][..], None)], &[0, 2, 1])]
    #[case::mi_free_in_its_group(&[(&[(5, 2), (7, 0), (7, 2)][..], None)], &[0, 2, 1])]
    #[case::duplex_strands_around_a_molecule(&[(&[(5, 2), (5, 4), (7, 3)][..], None)], &[0, 2, 1])]
    #[case::strand_around_a_strand(&[(&[(5, 2), (5, 3), (7, 2)][..], None)], &[0, 2, 1])]
    #[case::mi_free_in_a_later_group(
        &[(&[(5, 2), (7, 2)][..], Some(7)), (&[(7, 0)][..], None)],
        &[0, 1, 2]
    )]
    #[case::unsorted_later_group(
        &[(&[(5, 2), (9, 2)][..], Some(6)), (&[(6, 4)][..], None)],
        &[0, 1, 2]
    )]
    #[case::carried_molecule(
        &[(&[(7, 2), (9, 2)][..], Some(7)), (&[(7, 0), (8, 4)][..], None)],
        &[2, 0, 1, 3]
    )]
    fn carry_keeps_molecules_whole(
        #[case] groups: &[Group],
        #[case] expected: &[u32],
        #[values(1, 64)] per_batch: usize,
        #[values(usize::MAX, 8, 0)] budget: usize,
    ) {
        assert_eq!(order(groups, per_batch, budget).unwrap(), expected);
    }

    /// Whether each molecule and each of its strands is one run of records.
    fn molecules_are_whole(records: &[Rec]) -> bool {
        [0, 1].into_iter().all(|strand_bits| {
            let id = |record: &Rec| record.1 >> strand_bits;
            let mut seen = std::collections::HashSet::new();
            records
                .chunk_by(|a, b| id(a) == id(b))
                .filter(|run| run[0].1 != 0)
                .all(|run| seen.insert(id(&run[0])))
        })
    }

    proptest! {
        /// On sorted input every record is written once, every molecule is whole,
        /// and the output is in canonical order whenever that keeps them whole.
        /// Otherwise only molecules with several prefixes are out of order.
        #[test]
        fn carry_is_canonical_unless_that_splits_a_molecule(
            // Prefix step, whether a new group starts, and the MI lane in the group.
            input in prop::collection::vec(
                (0u64..2, prop::bool::weighted(0.3), prop_oneof![Just(0u64), 2u64..8]),
                1..24,
            ),
            per_batch in 1usize..4,
            budget in prop::sample::select(vec![usize::MAX, 8, 0]),
        ) {
            const LANES_PER_GROUP: u64 = 6;
            let mut groups: Vec<Vec<Rec>> = vec![Vec::new()];
            let mut primary = 1;
            for (step, new_group, lane) in input {
                primary += step;
                if new_group && !groups.last().unwrap().is_empty() {
                    groups.push(Vec::new());
                }
                let base = (groups.len() as u64 - 1) * LANES_PER_GROUP;
                let lane = if lane == 0 { 0 } else { base + lane };
                groups.last_mut().unwrap().push((primary, lane));
            }
            let bounds: Vec<_> =
                groups.iter().skip(1).map(|group| Some(group[0].0)).chain([None]).collect();
            // Dedup serializes a group's templates by molecule.
            for group in &mut groups {
                group.sort_by_key(|record| record.1);
            }
            let records = groups.concat();
            let groups: Vec<Group> = groups.iter().map(Vec::as_slice).zip(bounds).collect();

            let ids = order(&groups, per_batch, budget).unwrap();
            let output: Vec<Rec> = ids.iter().map(|&id| records[id as usize]).collect();
            let mut canonical = records.clone();
            canonical.sort_unstable();
            prop_assert!(molecules_are_whole(&output), "{output:?}");
            if molecules_are_whole(&canonical) {
                prop_assert_eq!(output, canonical);
            } else {
                let one_prefix = |record: &Rec| {
                    let mut molecule = records.iter().filter(|r| r.1 >> 1 == record.1 >> 1);
                    record.1 == 0 || molecule.all(|r| r.0 == record.0)
                };
                let in_place: Vec<Rec> = output.iter().copied().filter(one_prefix).collect();
                prop_assert!(in_place.is_sorted(), "{output:?}");
                let mut written = output;
                written.sort_unstable();
                prop_assert_eq!(written, canonical);
            }
        }
    }

    /// An input that breaks the bound's premise still writes every record once.
    #[rstest]
    fn carry_keeps_every_record_of_unsorted_input(#[values(usize::MAX, 8, 0)] budget: usize) {
        let groups: &[Group] =
            &[(&[(9, 2)][..], Some(1)), (&[(1, 4)][..], Some(9)), (&[(3, 0)][..], None)];
        let mut ids = order(groups, 1, budget).unwrap();
        ids.sort_unstable();
        assert_eq!(ids, [0, 1, 2]);
    }

    /// Molecule IDs that decrease at one carried prefix are an error, not a
    /// silently misordered output.
    #[test]
    fn carry_rejects_decreasing_molecule_ids() {
        let groups: &[Group] = &[(&[(5, 4)][..], Some(5)), (&[(5, 2)][..], None)];
        let error = order(groups, 1, usize::MAX).unwrap_err();
        assert!(error.to_string().contains("molecule IDs decreased"), "{error}");
    }

    /// A drained spill file is truncated for reuse.
    #[test]
    fn spill_file_truncates_once_drained() {
        let mut spill = SpillFile::new().unwrap();
        let first = spill.append(b"abc").unwrap();
        let second = spill.append(b"defg").unwrap();
        assert_eq!(spill.take(first).unwrap(), b"abc");
        assert_eq!(spill.len, 7);
        assert_eq!(spill.take(second).unwrap(), b"defg");
        assert_eq!((spill.len, spill.file.metadata().unwrap().len()), (0, 0));
        assert_eq!(spill.append(b"f").unwrap(), Segment { offset: 0, len: 1 });
    }

    /// The spill directory is created when missing, and named when unusable.
    #[test]
    fn spill_file_creates_or_names_its_directory() {
        let dir = tempfile::tempdir().unwrap();
        let missing = dir.path().join("not/yet");
        SpillFile::new_in(missing.clone()).unwrap();
        assert!(missing.is_dir());

        let file = dir.path().join("file");
        std::fs::write(&file, b"").unwrap();
        let error = SpillFile::new_in(file.clone()).err().unwrap().to_string();
        assert!(error.contains(file.to_str().unwrap()) && error.contains(TMP_DIRS_ENV), "{error}");
    }

    /// Under backpressure the step holds each refused block and still emits every
    /// byte once, in contiguous batches; what a last bound leaves carried is
    /// released when the input ends.
    #[test]
    fn step_retries_refused_blocks_and_drains_the_carry() {
        let groups: &[Group] = &[
            (&[(1, 2)][..], Some(2)),
            (&[][..], Some(2)),
            (&[(2, 4)][..], Some(3)),
            (&[(9, 6)][..], Some(4)),
        ];
        let mut step = DedupOrder::with_budget(1, usize::MAX);
        let mut probe = fgumi_pipeline_core::testing::StepProbe::new(&step);
        let output = probe.take_output::<DecompressedBlock>(0);
        let input = batches(groups, 1);
        let expected: Vec<u8> = input.iter().flat_map(|batch| batch.bytes.clone()).collect();
        for batch in input {
            probe.push_input(batch);
        }
        probe.close_input();

        // The one-byte queue takes a block only while empty.
        let outcomes = [(); 5].map(|()| probe.try_run(&mut step).unwrap());
        assert_eq!(outcomes.last(), Some(&StepOutcome::Contention), "{outcomes:?}");

        let mut blocks = Vec::new();
        loop {
            let outcome = probe.try_run(&mut step).unwrap();
            blocks.extend(output.pop());
            if outcome == StepOutcome::Finished {
                break;
            }
        }
        assert_eq!(blocks.iter().map(|b| b.batch_serial).collect::<Vec<_>>(), [0, 1, 2]);
        assert_eq!(blocks.into_iter().flat_map(|b| b.bytes).collect::<Vec<_>>(), expected);
    }

    /// A header with one `@RG` per `(id, library)`.
    pub(crate) fn header_with_libraries(groups: &[(&str, Option<&str>)]) -> Header {
        use noodles::sam::header::record::value::{Map, map::ReadGroup};
        groups
            .iter()
            .fold(Header::builder(), |header, (id, library)| {
                let mut rg = Map::<ReadGroup>::builder();
                if let Some(library) = library {
                    rg = rg.insert(rg_tag::LIBRARY, *library);
                }
                header.add_read_group(*id, rg.build().unwrap())
            })
            .build()
    }

    /// A header with `n` reference sequences.
    fn header_with_references(n: usize) -> Header {
        use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
        let mut header = Header::default();
        for i in 0..n {
            let reference = Map::<ReferenceSequence>::new(std::num::NonZero::new(1000).unwrap());
            header.reference_sequences_mut().insert(format!("c{i}").into(), reference);
        }
        header
    }

    /// A paired record at 100/200 on one reference, keyed as decode keys it.
    pub(crate) fn decoded(
        header: &Header,
        flag: u16,
        cigar: &[u32],
        cell: &[u8],
        rg: &[u8],
    ) -> DecodedRecord {
        let first = flag & flags::FIRST_SEGMENT != 0;
        let mut builder = fgumi_raw_bam::SamBuilder::new();
        builder
            .read_name(b"pair")
            .sequence(&[b'A'; 20])
            .qualities(&[40; 20])
            .flags(flags::PAIRED | flag)
            .ref_id(0)
            .pos(if first { 99 } else { 199 })
            .cigar_ops(cigar)
            .mate_ref_id(0)
            .mate_pos(if first { 199 } else { 99 })
            .add_string_tag(SamTag::MC, b"20M")
            .add_string_tag(SamTag::RG, rg);
        if !cell.is_empty() {
            builder.add_string_tag(SamTag::CB, cell);
        }
        let raw = builder.build();
        let index = fgumi_bam_io::LibraryIndex::from_header(header).unwrap();
        let key =
            fgumi_bam_io::compute_group_key_from_raw(raw.as_ref(), &index, Some(SamTag::CB.into()));
        DecodedRecord::from_raw_bytes(raw, key)
    }

    pub(crate) const R1: u16 = flags::FIRST_SEGMENT | flags::MATE_REVERSE;
    pub(crate) const R2: u16 = flags::LAST_SEGMENT | flags::REVERSE;
    pub(crate) const M20: &[u32] = &[20 << 4];
    const NO_CIGAR: &[u32] = &[];
    const UNMAPPED: u16 = flags::FIRST_SEGMENT | flags::UNMAPPED | flags::MATE_UNMAPPED;

    /// A group shares one prefix only when its primaries' keys say so, and then
    /// their extracted prefixes really are equal.
    #[rstest]
    #[case::uniform_pair(&[(R1, M20, "AC", "a"), (R2, M20, "AC", "a")], Some("x"), true)]
    #[case::supplementary_is_ignored(
        &[(R1, M20, "AC", "a"), (R1 | flags::SUPPLEMENTARY, M20, "", "a"), (R2, M20, "AC", "a")],
        Some("x"),
        true
    )]
    #[case::one_mate_cell(&[(R1, M20, "AC", "a"), (R2, M20, "", "a")], Some("x"), false)]
    #[case::two_libraries(&[(R1, M20, "AC", "a"), (R2, M20, "AC", "b")], Some("x"), false)]
    #[case::empty_cigar_mate(&[(R1, M20, "AC", "a"), (R2, NO_CIGAR, "AC", "a")], Some("x"), false)]
    #[case::all_unresolved(&[(R1, NO_CIGAR, "AC", "a"), (R1, NO_CIGAR, "AC", "a")], Some("x"), false)]
    #[case::fully_unmapped(&[(UNMAPPED, NO_CIGAR, "AC", "a"), (UNMAPPED, NO_CIGAR, "AC", "a")], Some("x"), false)]
    #[case::no_primary(&[(R1 | flags::SECONDARY, M20, "AC", "a")], Some("x"), false)]
    #[case::library_named_unknown(
        &[(R1, M20, "AC", "a"), (R2, M20, "AC", "b")],
        Some("unknown"),
        false
    )]
    fn shares_prefix_requires_uniform_primaries(
        #[case] records: &[(u16, &[u32], &str, &str)],
        #[case] library_a: Option<&str>,
        #[case] expected: bool,
    ) {
        let header = header_with_libraries(&[("a", library_a), ("b", None)]);
        let keys = OrderKeys::new(HeaderHandle::from_header(header.clone()));
        let records: Vec<_> = records
            .iter()
            .map(|(flag, cigar, cell, rg)| {
                decoded(&header, *flag, cigar, cell.as_bytes(), rg.as_bytes())
            })
            .collect();
        assert_eq!(keys.shares_prefix(&records).unwrap(), expected);
        if expected {
            let mut prefixes = records
                .iter()
                .filter(|record| is_primary(record.raw_bytes()))
                .map(|record| keys.prefix(record.raw_bytes()).unwrap());
            let first = prefixes.next().unwrap();
            assert!(prefixes.all(|prefix| prefix == first));
        }
    }

    /// Pairs across contigs share a position key whether or not they are stamped, but a stamped
    /// one is keyed at the head of its contig, so such a group never shares one prefix.
    #[rstest]
    fn cross_contig_pairs_do_not_share_a_prefix(
        #[values(false, true)] first_stamped: bool,
        #[values(false, true)] second_stamped: bool,
    ) {
        let header = header_with_references(3);
        let keys = OrderKeys::new(HeaderHandle::from_header(header.clone()));
        let index = fgumi_bam_io::LibraryIndex::from_header(&header).unwrap();
        let record = |name: &[u8], stamped: bool| {
            let mut builder = fgumi_raw_bam::SamBuilder::new();
            builder
                .read_name(name)
                .sequence(&[b'A'; 20])
                .qualities(&[40; 20])
                .flags(flags::PAIRED | R1)
                .ref_id(0)
                .pos(99)
                .cigar_ops(M20)
                .mate_ref_id(2)
                .mate_pos(199)
                .add_string_tag(SamTag::MC, b"20M");
            let mut raw = builder.build();
            if stamped {
                let tc = fgumi_raw_bam::TemplateCoordinateTag::cross_first(
                    (0, 100, false),
                    (2, 219, true),
                );
                fgumi_raw_bam::append_i32_array_tag(raw.as_mut_vec(), SamTag::TC, &tc.to_values());
            }
            let key = fgumi_bam_io::compute_group_key_from_raw(raw.as_ref(), &index, None);
            DecodedRecord::from_raw_bytes(raw, key)
        };
        let records = [record(b"a", first_stamped), record(b"b", second_stamped)];
        assert_eq!(records[0].key.position_key(), records[1].key.position_key());
        let [a, b] = [0, 1].map(|i| keys.prefix(records[i].raw_bytes()).unwrap());
        assert_eq!(a == b, first_stamped == second_stamped);
        assert!(!keys.shares_prefix(&records).unwrap());
    }

    /// `position` keeps every bit of both ends' positions and drops the strands and library, for
    /// every key form in both layouts.
    #[rstest]
    #[case::same_contig(TemplateKeyForm::Plain, 1)]
    #[case::cross_contig(TemplateKeyForm::Plain, 2)]
    #[case::cross_first(TemplateKeyForm::CrossFirst, 2)]
    #[case::carried(TemplateKeyForm::Carried, 2)]
    fn position_is_exact_in_every_form(
        #[case] form: TemplateKeyForm,
        #[case] tid2: i32,
        #[values(1, TidLayout::NARROW_MAX_REFS + 1)] references: usize,
    ) {
        let layout = TidLayout::for_refs(references);
        let keys = OrderKeys::new(HeaderHandle::from_header(header_with_references(references)));
        let position = |pos1: i32, pos2: i32, strand: bool, library: u32| {
            let key = TemplateKey::with_form(
                form,
                layout,
                1,
                pos1,
                strand,
                tid2,
                pos2,
                strand,
                0,
                library,
                (0, true),
                0,
                false,
            );
            keys.position((key.primary, key.secondary, key.cb_hash)).unwrap()
        };
        let base = position(100, 200, false, 0);
        assert_eq!(base, position(100, 200, true, 0xFFFF));
        assert!(base < position(100, 201, true, 0));
        assert!(base < position(101, 200, true, 0));
    }

    /// The lane computed from a molecule ID is the one extracted from its tag.
    #[rstest]
    #[case::unassigned(MoleculeId::None, None)]
    #[case::single_zero(MoleculeId::Single(0), Some(2))]
    #[case::top_strand(MoleculeId::PairedA(3), Some(8))]
    #[case::bottom_strand(MoleculeId::PairedB(3), Some(9))]
    fn assigned_mi_lane_packs_the_molecule_id(
        #[case] mi: MoleculeId,
        #[case] expected: Option<u64>,
    ) {
        assert_eq!(assigned_mi_lane(mi), expected);
        let header = header_with_libraries(&[("a", None)]);
        let mut raw = decoded(&header, R1, M20, b"", b"a").raw_bytes().to_vec();
        if mi.is_assigned() {
            fgumi_raw_bam::update_string_tag(&mut raw, SamTag::MI, mi.to_string().as_bytes());
        }
        let keys = OrderKeys::new(HeaderHandle::from_header(header));
        assert_eq!(keys.key(&raw).unwrap().1, expected.unwrap_or(0));
    }

    #[rstest]
    #[case::before_a_larger_prefix(ReleaseBound::Before(prefix(2)), prefix(1), true)]
    #[case::not_at_an_equal_prefix(ReleaseBound::Before(prefix(2)), prefix(2), false)]
    #[case::end_admits_everything(ReleaseBound::EndOfInput, (u64::MAX, u64::MAX, u64::MAX), true)]
    fn release_bound_admits(
        #[case] bound: ReleaseBound,
        #[case] record: OrderPrefix,
        #[case] expected: bool,
    ) {
        assert_eq!(bound.admits(record), expected);
    }
}

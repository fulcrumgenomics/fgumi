//! Matching a half-mapped pair to the molecule of the fully mapped pairs it copies.
//!
//! A half-mapped pair (paired, exactly one primary mapped) has only one end, so it is keyed apart
//! from the fully mapped pairs it may be a copy of. Unless `--no-half-mapped-join`, `fgumi group`
//! offers it the position groups of full pairs that have an end where its mapped read is, and gives
//! it the molecule whose UMI is closest ([`GroupEnds`], [`Closest`] per group, and across groups
//! [`block::HeldBlock`]'s tie rule). The rule UMIs are matched by is in [`matcher`]. A joined pair
//! is then written within that molecule with the molecule's coordinate in `tc`, so when that
//! output is grouped again it is in the molecule's position group, where [`split_off_placed`] and
//! [`attach`] (which picks with [`Closest`]) find it again.

use std::borrow::Cow;
use std::cell::RefCell;

use fgumi_bam_io::GroupKey;
use fgumi_raw_bam::RawRecord;
use fgumi_umi::MoleculeId;

use crate::assigner::Strategy;
use crate::template::Template;

pub(crate) mod block;
pub(crate) mod far_ends;
pub(crate) mod matcher;
pub(crate) mod output;
pub(crate) mod set_aside;
pub(crate) mod spill;

pub(crate) use matcher::Distance;
use matcher::{EndUmis, Tolerance};

/// What `fgumi group` and `fgumi dedup` do with a half-mapped pair, from their
/// `--no-half-mapped-join` flag (see [`Self::from_opt_out`]).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum HalfMappedMode {
    /// Group or deduplicate half-mapped pairs by their mapped end, with the other templates keyed
    /// by that one end (other half-mapped pairs and unpaired fragments): `--no-half-mapped-join`.
    Separate,
    /// Match a half-mapped pair with the full pairs that have its end (the default): `group`
    /// writes it inside the closest molecule, `dedup` marks it a duplicate of that molecule.
    /// Joins the templates `fgumi zipper` stamped (its default), sorted with `fgumi sort`; an
    /// unstamped one is left as `Separate` leaves it.
    Join,
}

impl HalfMappedMode {
    /// The mode `--no-half-mapped-join` selects: [`Self::Separate`] when `no_join`, else
    /// [`Self::Join`].
    pub(crate) fn from_opt_out(no_join: bool) -> Self {
        if no_join { Self::Separate } else { Self::Join }
    }
}

/// Whether the join ranks the molecules a half-mapped template matches by the segment of its end
/// first under `strategy`: only `paired` says a two-segment UMI's segments are those read with R1
/// and R2. Under any other strategy the segments may come from anywhere (index reads, say), so
/// only the whole UMI ranks, and two molecules as close in it leave the template unjoined.
pub(crate) fn segment_first(strategy: Strategy) -> bool {
    strategy == Strategy::Paired
}

/// Whether `base` is A, C, G or T, in either case.
fn is_base(base: u8) -> bool {
    matches!(base.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

/// The segments of a UMI tag value as read by one read: the segment of a two-segment UMI (one
/// dash) read with that read (R1 the first, R2 the second) and the other segment, or else the whole
/// UMI and `None`.
fn segments(umi: &[u8], is_r2: bool) -> (&[u8], Option<&[u8]>) {
    if let Some(dash) = memchr::memchr(b'-', umi) {
        let (r1_umi, r2_umi) = (&umi[..dash], &umi[dash + 1..]);
        if memchr::memchr(b'-', r2_umi).is_none() {
            return if is_r2 { (r2_umi, Some(r1_umi)) } else { (r1_umi, Some(r2_umi)) };
        }
    }
    (umi, None)
}

/// The UMI of one end of a template.
#[derive(Clone)]
struct EndUmi<'a> {
    /// The segment of a two-segment UMI read with this end's read, or else the whole UMI.
    bases: Cow<'a, [u8]>,
    /// The segment of a two-segment UMI read with the other read.
    other: Option<Cow<'a, [u8]>>,
}

impl<'a> EndUmi<'a> {
    fn new(bases: impl Into<Cow<'a, [u8]>>, other: Option<&'a [u8]>) -> Option<Self> {
        let bases = bases.into();
        (!bases.is_empty() || other.is_some_and(|other| !other.is_empty()))
            .then(|| Self { bases, other: other.map(Cow::Borrowed) })
    }

    /// Writes the whole UMI as this end's read reads it ([`matcher::write_whole`]).
    fn write_whole(&self, out: &mut Vec<u8>) {
        matcher::write_whole(&self.bases, self.other.as_deref(), out);
    }
}

/// A library and cell barcode hash, as in [`GroupKey`].
type Lane = (u16, u64);

/// The mapped end of a half-mapped template.
#[derive(Debug)]
pub(crate) struct HalfMapped {
    pub(crate) lane: Lane,
    pub(crate) contig: i32,
    /// The 1-based unclipped 5' position of the mapped read.
    pub(crate) pos: i32,
    /// Whether the mapped read is on the reverse strand.
    pub(crate) reverse: bool,
    /// Whether the mapped read is R2, whether or not ends are matched by segment.
    pub(crate) is_r2: bool,
    /// The whole UMI as the mapped read reads it ([`matcher::write_whole`]).
    umi: Box<[u8]>,
}

impl HalfMapped {
    /// Whether the mapped read is on the reverse strand.
    pub(crate) fn is_reverse(&self) -> bool {
        self.reverse
    }
}

/// Reads the mapped ends and their UMIs off templates.
#[derive(Debug, Clone, Copy)]
pub(crate) struct EndReader {
    pub(crate) umi_tag: [u8; 2],
    pub(crate) no_umi: bool,
    /// Match an R1 end only with R1 ends and an R2 end only with R2 ends (in `group`, every
    /// strategy but `paired`).
    pub(crate) by_segment: bool,
    /// Rank the molecules a template matches by the segment of its end first, then by the whole
    /// UMI; otherwise by the whole UMI alone (see [`segment_first`]).
    pub(crate) segment_first: bool,
    /// `--min-umi-length`: UMIs are read whole, without dashes, and compared over the length of
    /// the shorter one.
    pub(crate) min_umi_length: Option<usize>,
}

impl EndReader {
    pub(crate) fn new(
        umi_tag: [u8; 2],
        no_umi: bool,
        by_segment: bool,
        segment_first: bool,
        min_umi_length: Option<usize>,
    ) -> Self {
        Self { umi_tag, no_umi, by_segment, segment_first, min_umi_length }
    }

    /// The reader `group` uses under `strategy` within `edits`: matching an end only with ends of
    /// its read number when the strategy's assigner splits templates by pair orientation (every
    /// strategy but `paired`), and ranking by the segment of the end first only under `paired`
    /// ([`segment_first`]).
    pub(crate) fn for_strategy(
        umi_tag: [u8; 2],
        no_umi: bool,
        strategy: Strategy,
        edits: u32,
        min_umi_length: Option<usize>,
    ) -> Self {
        let by_segment = strategy.new_assigner(edits).split_templates_by_pair_orientation();
        Self::new(umi_tag, no_umi, by_segment, segment_first(strategy), min_umi_length)
    }

    /// How the UMIs this reader reads are compared, within `edits`.
    pub(crate) fn tolerance(self, edits: u32) -> Tolerance {
        Tolerance { edits, min_len: self.min_umi_length, segment_first: self.segment_first }
    }

    /// The mapped end of `template`, of the group keyed `key`, if it is a pair with one mapped
    /// primary read and that end has a UMI of A, C, G and T only (and the dashes of a UMI of
    /// three or more segments, read whole). A pair whose UMI is missing or has another character
    /// stays on its own.
    pub(crate) fn read_half(self, template: &Template, key: &GroupKey) -> Option<HalfMapped> {
        let mapped = |read: Option<&RawRecord>| read.is_some_and(|read| !read.is_unmapped());
        let is_r1 = mapped(template.r1());
        if is_r1 == mapped(template.r2()) {
            return None;
        }
        let read = if is_r1 { template.r1() } else { template.r2() }?;
        if !read.is_paired() || !read.is_mate_unmapped() {
            return None;
        }
        let (r1_umi, r2_umi) = self.end_umis(template)?;
        let umi = if is_r1 { r1_umi } else { r2_umi }?;
        let mut whole = Vec::new();
        umi.write_whole(&mut whole);
        if !self.no_umi && !crate::umi::is_bases_and_dashes(&whole) {
            return None;
        }
        let contig = fgumi_raw_bam::ref_id(read);
        let pos = fgumi_raw_bam::unclipped_5prime_from_raw_bam(read);
        (contig >= 0 && pos != i32::MAX).then(|| HalfMapped {
            lane: (key.library_idx, key.cell_hash),
            contig,
            pos,
            reverse: read.is_reverse(),
            is_r2: !is_r1,
            umi: whole.into_boxed_slice(),
        })
    }

    /// The ends of `template`, of the group keyed `key`, if both its primary reads are mapped: the
    /// UMI, whether it is the key's second position, and whether it is R2 (if matched by segment).
    /// A read whose record is missing has the end of the key that its mate does not.
    fn pair_ends<'a>(
        self,
        template: &'a Template,
        key: &GroupKey,
    ) -> [Option<(EndUmi<'a>, bool, bool)>; 2] {
        let pair = |read: &RawRecord| !read.is_unmapped() && !read.is_mate_unmapped();
        let (r1, r2) = (template.r1(), template.r2());
        let Some((read, is_r1)) = r1.map(|r1| (r1, true)).or_else(|| r2.map(|r2| (r2, false)))
        else {
            return [None, None];
        };
        if !key.has_mate_position() || !pair(read) || r1.into_iter().chain(r2).any(|r| !pair(r)) {
            return [None, None];
        }
        let Some((r1_umi, r2_umi)) = self.end_umis(template) else { return [None, None] };
        let is_second = if key.strand1 == key.strand2 {
            let pos = fgumi_raw_bam::unclipped_5prime_from_raw_bam(read);
            (fgumi_raw_bam::ref_id(read), pos) != (key.ref_id1, key.pos1)
        } else {
            u8::from(read.is_reverse()) != key.strand1
        };
        // A pair whose two ends coincide (same contig, position and strand) has both at the key's
        // first position, where `slot_of` looks for a half-mapped template's end there.
        let coincide = (key.ref_id1, key.pos1, key.strand1) == (key.ref_id2, key.pos2, key.strand2);
        let r1_is_second = !coincide && is_second == is_r1;
        let r2_is_second = !coincide && is_second != is_r1;
        [
            r1_umi.map(|umi| (umi, r1_is_second, false)),
            r2_umi.map(|umi| (umi, r2_is_second, self.by_segment)),
        ]
    }

    /// The UMI tag of `template` as it is in the record.
    fn raw_umi(self, template: &Template) -> Option<&[u8]> {
        template.cached_umi().or_else(|| {
            let read = template.r1().or_else(|| template.r2())?;
            fgumi_raw_bam::find_string_tag(fgumi_raw_bam::aux_data_slice(read), self.umi_tag)
        })
    }

    /// The UMIs of the R1 and R2 ends: the segment of a two-segment UMI read with each, and the
    /// other, or else the whole UMI. Only an entirely empty UMI is `None`. Under
    /// `--min-umi-length`, every UMI is whole, without its dashes, as the assigners compare it.
    fn end_umis(self, template: &Template) -> Option<(Option<EndUmi<'_>>, Option<EndUmi<'_>>)> {
        if self.no_umi {
            let umi = EndUmi { bases: Cow::Borrowed(b""), other: None };
            return Some((Some(umi.clone()), Some(umi)));
        }
        let umi = self.raw_umi(template)?;
        if self.min_umi_length.is_some() {
            let whole =
                EndUmi::new(umi.iter().copied().filter(|&b| is_base(b)).collect::<Vec<u8>>(), None);
            return Some((whole.clone(), whole));
        }
        let (r1_umi, r1_other) = segments(umi, false);
        let (r2_umi, r2_other) = segments(umi, true);
        Some((EndUmi::new(r1_umi, r1_other), EndUmi::new(r2_umi, r2_other)))
    }
}

/// Whether exactly one primary read of a pair is mapped, as its own flags say.
pub(crate) fn is_half_mapped(template: &Template) -> bool {
    let mapped = |read: Option<&RawRecord>| {
        read.is_some_and(|read| !read.is_unmapped() && read.is_paired() && read.is_mate_unmapped())
    };
    let unmapped = |read: Option<&RawRecord>| read.is_none_or(RawRecord::is_unmapped);
    (mapped(template.r1()) && unmapped(template.r2()))
        || (mapped(template.r2()) && unmapped(template.r1()))
}

/// Whether `template` is a lone mate: a paired read whose mate's primary record is missing from
/// the input. A stamp may survive removal of the other primary after `fgumi zipper`.
pub(crate) fn is_lone_mate(template: &Template) -> bool {
    let paired = template.primary_reads().next().is_some_and(RawRecord::is_paired);
    paired && (template.r1().is_none() || template.r2().is_none())
}

/// Removes and returns the half-mapped templates that are in a group of pairs by their `tc` tag.
pub(crate) fn split_off_placed(templates: &mut Vec<Template>, key: &GroupKey) -> Vec<Template> {
    if !key.has_mate_position() || !templates.iter().any(is_half_mapped) {
        return Vec::new();
    }
    let (placed, rest) = std::mem::take(templates).into_iter().partition(is_half_mapped);
    *templates = rest;
    placed
}

/// A molecule a half-mapped pair may join: an end of a fully mapped pair with the pair's end,
/// whose UMI is within the edits, and the molecule (with the strand suffix the pair takes) of the
/// template the end was read from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Candidate {
    pub(crate) distance: Distance,
    pub(crate) molecule: MoleculeId,
}

/// The molecule id and strand suffix of `mi`: 0 for none, 1 for `/A`, 2 for `/B`.
fn id_and_strand(mi: MoleculeId) -> Option<(u64, u8)> {
    match mi {
        MoleculeId::Single(id) => Some((id, 0)),
        MoleculeId::PairedA(id) => Some((id, 1)),
        MoleculeId::PairedB(id) => Some((id, 2)),
        MoleculeId::None => None,
    }
}

/// The other strand suffix of a molecule: 0 for none, 1 for `/A`, 2 for `/B`.
fn opposite(strand: u8) -> u8 {
    match strand {
        1 => 2,
        2 => 1,
        _ => 0,
    }
}

fn molecule(id: u64, strand: u8) -> MoleculeId {
    match strand {
        1 => MoleculeId::PairedA(id),
        2 => MoleculeId::PairedB(id),
        _ => MoleculeId::Single(id),
    }
}

/// Whether `half`'s end is the second end of `key` (`Some(false)` for the first), or `None` if it
/// is neither or the group is of another library or cell.
fn slot_of(key: &GroupKey, half: &HalfMapped) -> Option<bool> {
    if !key.has_mate_position() || (key.library_idx, key.cell_hash) != half.lane {
        return None;
    }
    let end = (half.contig, half.pos, u8::from(half.is_reverse()));
    if end == (key.ref_id1, key.pos1, key.strand1) {
        Some(false)
    } else if end == (key.ref_id2, key.pos2, key.strand2) {
        Some(true)
    } else {
        None
    }
}

/// The distinct whole UMIs of the ends of the fully mapped pairs of one position group, each with
/// the molecule and strand suffix of the template it was read from, read once for every
/// half-mapped template matched to the group.
pub(crate) struct GroupEnds {
    /// Match an R1 end only with R1 ends and an R2 end only with R2 ends.
    by_segment: bool,
    /// By whether the end is the group's second position, then whether R2 read it.
    ends: [[EndUmis<(u64, u8)>; 2]; 2],
    /// Working space for [`GroupEnds::closest_candidate`], reused across the held templates
    /// matched.
    scratch: RefCell<Scratch>,
}

/// [`GroupEnds::closest_candidate`]'s working space.
#[derive(Default)]
struct Scratch {
    matches: Vec<(Distance, (u64, u8))>,
    sharing: Vec<u32>,
}

/// Calls `visit` with each end of the fully mapped pairs among `templates`, of the position group
/// keyed `key`, read with `reader`: whether it is the group's second position, whether R2 read it,
/// its whole UMI, and the molecule id and strand suffix of its template. Templates without a
/// molecule are skipped, and with `only`, the ends at the other position (their UMIs not built).
fn each_end(
    templates: &[Template],
    key: &GroupKey,
    reader: EndReader,
    only: Option<bool>,
    mut visit: impl FnMut(bool, bool, &[u8], (u64, u8)),
) {
    let segments = EndReader { by_segment: true, ..reader };
    let mut whole = Vec::new();
    for template in templates {
        let Some(payload) = id_and_strand(template.mi) else { continue };
        for (umi, second, is_r2) in segments.pair_ends(template, key).into_iter().flatten() {
            if only.is_some_and(|only| only != second) {
                continue;
            }
            whole.clear();
            umi.write_whole(&mut whole);
            visit(second, is_r2, &whole, payload);
        }
    }
}

/// The UMIs of the ends of one position group's fully mapped pairs, as [`GroupEnds`] reads them,
/// in a compact form that can be kept or written to disk and read back into a [`GroupEnds`]
/// ([`GroupEnds::from_entries`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct EndEntries {
    /// Each end, in the order it was read.
    entries: Vec<EndEntry>,
}

/// One end in [`EndEntries`]: whether it is the group's second position, whether R2 read it, its
/// whole UMI, and the molecule id and strand suffix of its template.
type EndEntry = (bool, bool, Box<[u8]>, u64, u8);

impl EndEntries {
    /// The ends of the fully mapped pairs among `templates`, of the position group keyed `key`,
    /// read with `reader`, at the group's second position if `second`, else at its first.
    /// Templates without a molecule are skipped.
    pub(crate) fn read(
        templates: &[Template],
        key: &GroupKey,
        reader: EndReader,
        second: bool,
    ) -> Self {
        let mut entries = Vec::new();
        each_end(templates, key, reader, Some(second), |is_second, is_r2, umi, payload| {
            entries.push((is_second, is_r2, umi.into(), payload.0, payload.1));
        });
        Self { entries }
    }

    /// The bytes they take in memory.
    pub(crate) fn heap_size(&self) -> usize {
        self.entries.capacity() * size_of::<EndEntry>()
            + self.entries.iter().map(|(_, _, umi, _, _)| umi.len()).sum::<usize>()
    }
}

impl spill::Codec for EndEntries {
    fn encode(&self, out: &mut Vec<u8>) {
        self.entries.len().encode(out);
        for (second, is_r2, umi, id, strand) in &self.entries {
            (*second, *is_r2, *id, *strand).encode(out);
            umi.encode(out);
        }
    }
    fn encoded_len(&self) -> usize {
        let entries = self.entries.iter().map(|(second, is_r2, umi, id, strand)| {
            (*second, *is_r2, *id, *strand).encoded_len() + umi.encoded_len()
        });
        self.entries.len().encoded_len() + entries.sum::<usize>()
    }
    fn decode(input: &mut &[u8]) -> std::io::Result<Self> {
        let len = usize::decode(input)?;
        let mut entries = Vec::with_capacity(len.min(input.len()));
        for _ in 0..len {
            let (second, is_r2, id, strand) = <(bool, bool, u64, u8)>::decode(input)?;
            entries.push((second, is_r2, Box::decode(input)?, id, strand));
        }
        Ok(Self { entries })
    }
}

impl GroupEnds {
    /// The ends of the fully mapped pairs among `templates`, of the position group keyed `key`,
    /// read with `reader` and matched within `edits`. Templates without a molecule are skipped.
    pub(crate) fn new(
        templates: &[Template],
        key: &GroupKey,
        reader: EndReader,
        edits: u32,
    ) -> Self {
        let mut ends = Self::empty(reader, edits);
        each_end(templates, key, reader, None, |second, is_r2, umi, payload| {
            ends[usize::from(second)][usize::from(is_r2)].push(umi, payload);
        });
        Self::finish(reader, ends)
    }

    /// The ends `entries`, read with `reader` and matched within `edits`.
    pub(crate) fn from_entries(entries: &EndEntries, reader: EndReader, edits: u32) -> Self {
        let mut ends = Self::empty(reader, edits);
        for (second, is_r2, umi, id, strand) in &entries.entries {
            ends[usize::from(*second)][usize::from(*is_r2)].push(umi, (*id, *strand));
        }
        Self::finish(reader, ends)
    }

    /// No ends yet, matched within `edits` as `reader` reads them.
    fn empty(reader: EndReader, edits: u32) -> [[EndUmis<(u64, u8)>; 2]; 2] {
        let tolerance = reader.tolerance(edits);
        [0, 1].map(|_| [0, 1].map(|_| EndUmis::new(tolerance)))
    }

    /// The ends `ends`, once every one is pushed.
    fn finish(reader: EndReader, mut ends: [[EndUmis<(u64, u8)>; 2]; 2]) -> Self {
        ends.iter_mut().flatten().for_each(EndUmis::finish);
        Self { by_segment: reader.by_segment, ends, scratch: RefCell::default() }
    }

    /// Every entry [`Self::each_candidate`] visits, collected.
    #[cfg(test)]
    pub(crate) fn candidates(&self, key: &GroupKey, half: &HalfMapped) -> Vec<Candidate> {
        let mut found = Vec::new();
        self.each_candidate(key, half, |candidate| found.push(candidate));
        found
    }

    /// The distance of the closest of the entries `half` may join ([`Self::each_candidate`]), and
    /// the molecule it joins among them ([`Closest`]), without collecting them; `None` with no
    /// candidates.
    pub(crate) fn closest_candidate(
        &self,
        key: &GroupKey,
        half: &HalfMapped,
    ) -> Option<(Distance, Option<MoleculeId>)> {
        let mut closest = Closest::default();
        self.each_candidate(key, half, |candidate| closest.push(candidate));
        closest.finish()
    }

    /// Calls `visit` with every entry `half` may join in the group keyed `key`, in order: those
    /// with `half`'s end whose whole UMI, read the way `half`'s mapped read reads it (the segment
    /// of that end first), is within the edits of its own. With `by_segment`, only ends of the
    /// same read number are entries; otherwise an entry of the other read number gives the other
    /// strand suffix.
    fn each_candidate(&self, key: &GroupKey, half: &HalfMapped, mut visit: impl FnMut(Candidate)) {
        let Some(second) = slot_of(key, half) else { return };
        let Scratch { matches, sharing } = &mut *self.scratch.borrow_mut();
        for is_r2 in [false, true] {
            if self.by_segment && is_r2 != half.is_r2 {
                continue;
            }
            matches.clear();
            self.ends[usize::from(second)][usize::from(is_r2)].matches(&half.umi, matches, sharing);
            for &(distance, (id, strand)) in matches.iter() {
                let strand = if is_r2 == half.is_r2 { strand } else { opposite(strand) };
                visit(Candidate { distance, molecule: molecule(id, strand) });
            }
        }
    }
}

/// The rule that picks the molecule a half-mapped pair joins among its candidates, fed one
/// candidate at a time: that of the closest (under `paired` closest in the segment of its end,
/// then in the whole UMI, and otherwise in the whole UMI: [`Distance`]), unless an entry of
/// another molecule is as close. Entries of one molecule (both strands of a duplex molecule
/// included) are not a tie; the first of them at the closest distance is the one picked. Both
/// join paths, [`attach`] and the held templates' ([`GroupEnds::closest_candidate`]), use it.
#[derive(Debug, Default)]
struct Closest {
    /// The closest distance so far, the first molecule at it, and whether every entry at it is
    /// of that molecule.
    best: Option<(Distance, MoleculeId, bool)>,
}

impl Closest {
    /// Takes one more candidate.
    fn push(&mut self, Candidate { distance, molecule }: Candidate) {
        match self.best {
            Some((closest, _, _)) if distance > closest => {}
            Some((closest, first, alone)) if distance == closest => {
                self.best = Some((closest, first, alone && molecule.id() == first.id()));
            }
            _ => self.best = Some((distance, molecule, true)),
        }
    }

    /// The distance of the closest candidate, and the molecule picked (`None` if an entry of
    /// another molecule is as close); `None` with no candidates.
    fn finish(self) -> Option<(Distance, Option<MoleculeId>)> {
        self.best.map(|(distance, molecule, alone)| (distance, alone.then_some(molecule)))
    }
}

/// The molecule a half-mapped pair joins among `cands`, taken in order ([`Closest`]); `None`
/// with no candidates.
#[cfg(test)]
pub(crate) fn choose(cands: &[Candidate]) -> Option<MoleculeId> {
    let mut closest = Closest::default();
    for &candidate in cands {
        closest.push(candidate);
    }
    closest.finish().and_then(|(_, molecule)| molecule)
}

/// Gives each of `placed` the molecule [`Closest`] picks among its candidates ([`GroupEnds`]) in
/// `templates`, its position group, and returns those given one and those not, each in their
/// order. A template as close to two molecules as to any gets neither. The molecules of
/// `templates` do not change.
pub(crate) fn attach(
    templates: &[Template],
    placed: Vec<Template>,
    key: &GroupKey,
    reader: EndReader,
    edits: u32,
) -> (Vec<Template>, Vec<Template>) {
    let ends = GroupEnds::new(templates, key, reader, edits);
    let (mut attached, mut alone) = (Vec::new(), Vec::new());
    for mut template in placed {
        let mi = reader
            .read_half(&template, key)
            .and_then(|half| ends.closest_candidate(key, &half))
            .and_then(|(_, molecule)| molecule);
        if let Some(mi) = mi {
            template.mi = mi;
            attached.push(template);
        } else {
            alone.push(template);
        }
    }
    (attached, alone)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use fgumi_raw_bam::{SamBuilder, SamTag};
    use rstest::rstest;

    /// A half-mapped end at `pos` of contig `contig`, of R2 if `is_r2`, with a two-segment UMI.
    pub(crate) fn half(contig: i32, pos: i32, reverse: bool, umi: &str, is_r2: bool) -> HalfMapped {
        HalfMapped {
            lane: (0, 0),
            contig,
            pos,
            reverse,
            is_r2,
            umi: whole(umi, is_r2).into_boxed_slice(),
        }
    }

    /// The whole UMI of the tag value `umi` as R2 reads it if `is_r2`, else as R1 does.
    fn whole(umi: &str, is_r2: bool) -> Vec<u8> {
        let (own, other) = segments(umi.as_bytes(), is_r2);
        let mut whole = Vec::new();
        matcher::write_whole(own, other, &mut whole);
        whole
    }

    /// The candidates of `half` among the fully mapped pairs of `templates`.
    fn candidates(
        templates: &[Template],
        key: &GroupKey,
        half: &HalfMapped,
        reader: EndReader,
        edits: u32,
    ) -> Vec<Candidate> {
        GroupEnds::new(templates, key, reader, edits).candidates(key, half)
    }

    /// A record of template `name` with `flags` at 0-based `pos` (`10M` unless unmapped) on contig
    /// 0, its mate at `mate_pos`, with the UMI `umi` if any.
    pub(crate) fn read(
        name: &str,
        flags: u16,
        pos: i32,
        mate_pos: i32,
        umi: Option<&str>,
    ) -> RawRecord {
        read_on(name, flags, (0, pos), (0, mate_pos), umi)
    }

    /// A record of template `name` with `flags` at 0-based `(contig, pos)` (`10M` unless
    /// unmapped), its mate at `(mate_contig, mate_pos)`, with the UMI `umi` if any.
    pub(crate) fn read_on(
        name: &str,
        flags: u16,
        (contig, pos): (i32, i32),
        (mate_contig, mate_pos): (i32, i32),
        umi: Option<&str>,
    ) -> RawRecord {
        let mut builder = SamBuilder::new();
        builder.read_name(name.as_bytes()).flags(flags).ref_id(contig).pos(pos);
        builder.mate_ref_id(mate_contig).mate_pos(mate_pos);
        if flags & fgumi_raw_bam::flags::UNMAPPED == 0 {
            builder.cigar_ops(&[10 << 4]);
        }
        builder.sequence(&[b'A'; 10]).qualities(&[30; 10]);
        if let Some(umi) = umi {
            builder.add_string_tag(SamTag::RX, umi.as_bytes());
        }
        if flags & fgumi_raw_bam::flags::MATE_UNMAPPED == 0 {
            builder.add_string_tag(SamTag::MC, b"10M");
        }
        builder.build()
    }

    /// A pair named `name` with R1 forward at 101 and R2 reverse with its 5' end at 400, both
    /// `10M` on contig 0, the UMI `umi` and the molecule `mi`.
    pub(crate) fn pair_template(name: &str, umi: &str, mi: MoleculeId) -> Template {
        pair_template_at(name, umi, mi, 101, 400)
    }

    /// A pair named `name` with R1 forward with its 5' end at 1-based `r1_start` and R2 reverse
    /// with its 5' end at 1-based `r2_end`, both `10M` on contig 0, the UMI `umi` and the molecule
    /// `mi`. Its position group is `GroupKey::paired(0, r1_start, 0, 0, r2_end, 1, ..)`.
    pub(crate) fn pair_template_at(
        name: &str,
        umi: &str,
        mi: MoleculeId,
        r1_start: i32,
        r2_end: i32,
    ) -> Template {
        let (r1_pos, r2_pos) = (r1_start - 1, r2_end - 10);
        let mut template = Template::from_records(vec![
            read(name, 0x63, r1_pos, r2_pos, Some(umi)),
            read(name, 0x93, r2_pos, r1_pos, Some(umi)),
        ])
        .unwrap();
        template.mi = mi;
        template
    }

    /// A pair across contigs named `name`: R1 forward with its 5' end at 1-based `lower.1` on
    /// contig `lower.0`, R2 reverse with its 5' end at 1-based `far.1` on contig `far.0`, both
    /// `10M`, with the UMI `umi` and the molecule `mi`. Its position group is
    /// `GroupKey::paired(lower.0, lower.1, 0, far.0, far.1, 1, ..)`.
    pub(crate) fn cross_pair_template(
        name: &str,
        umi: &str,
        mi: MoleculeId,
        lower: (i32, i32),
        far: (i32, i32),
    ) -> Template {
        let (r1, r2) = ((lower.0, lower.1 - 1), (far.0, far.1 - 10));
        let mut template = Template::from_records(vec![
            read_on(name, 0x63, r1, r2, Some(umi)),
            read_on(name, 0x93, r2, r1, Some(umi)),
        ])
        .unwrap();
        template.mi = mi;
        template
    }

    /// A half-mapped pair named `name` whose R1 (or R2 if `r2_mapped`) is mapped at 0-based `pos`,
    /// reverse if `reverse`, and whose other read is unmapped and placed with it.
    pub(crate) fn half_template(
        name: &str,
        umi: Option<&str>,
        pos: i32,
        reverse: bool,
        r2_mapped: bool,
    ) -> Template {
        half_template_on(name, umi, (0, pos), reverse, r2_mapped)
    }

    /// [`half_template`] mapped at 0-based `(contig, pos)`.
    pub(crate) fn half_template_on(
        name: &str,
        umi: Option<&str>,
        (contig, pos): (i32, i32),
        reverse: bool,
        r2_mapped: bool,
    ) -> Template {
        use fgumi_raw_bam::flags::{
            FIRST_SEGMENT, LAST_SEGMENT, MATE_REVERSE, MATE_UNMAPPED, PAIRED, REVERSE, UNMAPPED,
        };
        let (mapped_segment, unmapped_segment) =
            if r2_mapped { (LAST_SEGMENT, FIRST_SEGMENT) } else { (FIRST_SEGMENT, LAST_SEGMENT) };
        let strand = if reverse { REVERSE } else { 0 };
        let mate_strand = if reverse { MATE_REVERSE } else { 0 };
        let at = (contig, pos);
        let mapped = read_on(name, PAIRED | mapped_segment | MATE_UNMAPPED | strand, at, at, umi);
        let unmapped =
            read_on(name, PAIRED | unmapped_segment | UNMAPPED | mate_strand, at, at, umi);
        let records = if r2_mapped { vec![unmapped, mapped] } else { vec![mapped, unmapped] };
        Template::from_records(records).unwrap()
    }

    /// The reader `group` uses under `strategy`, as its chain builds it: matching ends by read
    /// number, and ranking by the whole UMI alone, under every strategy but `paired`.
    pub(crate) fn reader_under(strategy: Strategy) -> EndReader {
        EndReader::for_strategy(*SamTag::RX, false, strategy, 1, None)
    }

    /// The reader `group` uses under `paired` if not `by_segment`, else under `adjacency`.
    fn reader(by_segment: bool) -> EndReader {
        reader_under(if by_segment { Strategy::Adjacency } else { Strategy::Paired })
    }

    /// The key of [`pair_template`]'s position group.
    fn key() -> GroupKey {
        GroupKey::paired(0, 101, 0, 0, 400, 1, 0, 0, 0)
    }

    /// The distance from a full pair's R1 end with UMI `full` to a half-mapped pair's R1 end with
    /// UMI `half`, under `paired`: the edits bound the whole UMI, both segments together; the
    /// segment of the end is R1's.
    #[rstest]
    #[case::exact("AAA-CCC", "AAA-CCC", 1, Some((0, 0)))]
    #[case::other_segment_differs("AAA-CCC", "AAA-GTG", 1, None)]
    #[case::other_segment_within_edits("AAA-CCC", "AAA-CCG", 1, Some((0, 1)))]
    #[case::end_segment_too_far("AAA-CCC", "TTT-CCC", 1, None)]
    #[case::both_segments_within_edits("AAA-CCC", "AAT-CCG", 2, Some((1, 2)))]
    #[case::both_segments_beyond_edits("AAA-CCC", "AAT-CCG", 1, None)]
    #[case::dash_layout_differs("AAACCC", "AAA-CCC", 1, None)]
    #[case::no_dash("AAAA", "AAAT", 1, Some((1, 1)))]
    #[case::other_segment_length_differs("AAA-CCC", "AAA-CCCC", 1, None)]
    fn end_distance_cases(
        #[case] full: &str,
        #[case] half: &str,
        #[case] edits: u32,
        #[case] expected: Option<(u32, u32)>,
    ) {
        let tolerance = Tolerance { edits, min_len: None, segment_first: true };
        let distance = |a: &str, b: &str| tolerance.distance(&whole(a, false), &whole(b, false));
        let expected = expected.map(|(segment, whole)| Distance { segment, whole });
        assert_eq!(distance(full, half), expected);
        assert_eq!(distance(half, full), expected, "symmetric");
    }

    /// The tie rule: the smallest distance wins, closest in the segment of the end first and then
    /// in the whole UMI; two molecules at the smallest distance in both give none.
    #[rstest]
    #[case::none(&[], None)]
    #[case::one(&[((0, 0), MoleculeId::Single(7))], Some(MoleculeId::Single(7)))]
    #[case::closer_first(
        &[((0, 0), MoleculeId::Single(7)), ((1, 1), MoleculeId::Single(8))],
        Some(MoleculeId::Single(7))
    )]
    #[case::closer_last(
        &[((1, 1), MoleculeId::Single(7)), ((0, 0), MoleculeId::Single(8))],
        Some(MoleculeId::Single(8))
    )]
    #[case::tie(&[((1, 1), MoleculeId::Single(7)), ((1, 1), MoleculeId::Single(8))], None)]
    #[case::same_molecule_twice(
        &[((1, 1), MoleculeId::Single(7)), ((1, 1), MoleculeId::Single(7))],
        Some(MoleculeId::Single(7))
    )]
    #[case::both_strands_of_one_molecule(
        &[((1, 1), MoleculeId::PairedA(4)), ((1, 1), MoleculeId::PairedB(4))],
        Some(MoleculeId::PairedA(4))
    )]
    #[case::tie_beyond_the_closest(
        &[
            ((1, 1), MoleculeId::Single(7)),
            ((1, 1), MoleculeId::Single(8)),
            ((0, 0), MoleculeId::Single(9)),
        ],
        Some(MoleculeId::Single(9))
    )]
    #[case::closer_segment_over_closer_whole(
        &[((1, 1), MoleculeId::Single(7)), ((0, 2), MoleculeId::Single(8))],
        Some(MoleculeId::Single(8))
    )]
    #[case::same_segment_closer_whole(
        &[((0, 2), MoleculeId::Single(7)), ((0, 1), MoleculeId::Single(8))],
        Some(MoleculeId::Single(8))
    )]
    #[case::same_whole_other_segment_no_tie(
        &[((1, 2), MoleculeId::Single(7)), ((0, 2), MoleculeId::Single(8))],
        Some(MoleculeId::Single(8))
    )]
    fn choose_cases(
        #[case] cands: &[((u32, u32), MoleculeId)],
        #[case] expected: Option<MoleculeId>,
    ) {
        let cands: Vec<Candidate> = cands
            .iter()
            .map(|&((segment, whole), molecule)| Candidate {
                distance: Distance { segment, whole },
                molecule,
            })
            .collect();
        assert_eq!(choose(&cands), expected);
    }

    /// The half-mapped pair's end must be one of the group's ends, of its library and cell.
    #[rstest]
    #[case::lower_end(half(0, 101, false, "AAAA-CCCC", false), 1)]
    #[case::upper_end(half(0, 400, true, "AAAA-CCCC", true), 1)]
    #[case::other_position(half(0, 102, false, "AAAA-CCCC", false), 0)]
    #[case::other_strand(half(0, 101, true, "AAAA-CCCC", false), 0)]
    #[case::other_lane(HalfMapped { lane: (1, 0), ..half(0, 101, false, "AAAA-CCCC", false) }, 0)]
    fn candidates_are_at_the_ends_of_the_group(#[case] half: HalfMapped, #[case] expected: usize) {
        let templates = [pair_template("p", "AAAA-CCCC", MoleculeId::Single(7))];
        assert_eq!(candidates(&templates, &key(), &half, reader(true), 0).len(), expected);
    }

    /// [`GroupEnds::closest_candidate`] picks the closest molecule among the entries of pairs
    /// with `entries` (UMI, molecule id), matched within one edit of the half-mapped pair's UMI
    /// `umi`: none on a tie between two molecules, the molecule on a tie between two entries of
    /// one molecule (two UMIs at the same distance; identical ones are one entry), and nothing
    /// with no candidate. `expected` is the edits to the closest entry and the molecule picked.
    /// The entries are visited in UMI order, not the table's: the half's UMI decides whether the
    /// closer entry is visited before or after the entries it beats (`AAAT-CCCC` sorts after its
    /// neighbours `AAAA-CCCC` and `AAAG-CCCC`, `AAAA-CCCC` before them).
    #[rstest]
    #[case::one("AAAA-CCCC", &[("AAAA-CCCC", 0)], Some((0, Some(0))))]
    #[case::tie("AAAA-CCCC", &[("AAAA-CCCC", 0), ("AAAA-CCCC", 1)], Some((0, None)))]
    #[case::tie_of_one_molecule(
        "AAAA-CCCC",
        &[("AAAT-CCCC", 3), ("AAAG-CCCC", 3)],
        Some((1, Some(3)))
    )]
    #[case::tie_of_two_molecules(
        "AAAA-CCCC",
        &[("AAAT-CCCC", 3), ("AAAG-CCCC", 4)],
        Some((1, None))
    )]
    #[case::tie_visited_after_a_closer_one(
        "AAAA-CCCC",
        &[("AAAA-CCCC", 5), ("AAAT-CCCC", 3), ("AAAG-CCCC", 4)],
        Some((0, Some(5)))
    )]
    #[case::closer_visited_after_a_tie(
        "AAAT-CCCC",
        &[("AAAA-CCCC", 3), ("AAAG-CCCC", 4), ("AAAT-CCCC", 5)],
        Some((0, Some(5)))
    )]
    #[case::closer_visited_second(
        "AAAT-CCCC",
        &[("AAAA-CCCC", 0), ("AAAT-CCCC", 1)],
        Some((0, Some(1)))
    )]
    #[case::closer_visited_first(
        "AAAA-CCCC",
        &[("AAAA-CCCC", 0), ("AAAT-CCCC", 1)],
        Some((0, Some(0)))
    )]
    #[case::none("AAAA-CCCC", &[("GGGG-GGGG", 0)], None)]
    fn the_closest_candidate_is_the_closest_molecule(
        #[case] umi: &str,
        #[case] entries: &[(&str, u64)],
        #[case] expected: Option<(u32, Option<u64>)>,
    ) {
        let templates: Vec<Template> = entries
            .iter()
            .enumerate()
            .map(|(i, &(umi, id))| pair_template(&format!("p{i}"), umi, MoleculeId::Single(id)))
            .collect();
        let half = half(0, 101, false, umi, false);
        let ends = GroupEnds::new(&templates, &key(), reader(true), 1);
        // Not `paired`, so the segment is the whole UMI.
        let expected = expected
            .map(|(whole, id)| (Distance { segment: whole, whole }, id.map(MoleculeId::Single)));
        assert_eq!(ends.closest_candidate(&key(), &half), expected);
    }

    /// With `paired`, the pair takes the entry's strand suffix if its mapped read is the entry's
    /// read number, and the other suffix if not; other strategies need the same read number.
    #[rstest]
    #[case::same_read_paired(false, false, Some(MoleculeId::PairedB(7)))]
    #[case::other_read_paired(false, true, Some(MoleculeId::PairedA(7)))]
    #[case::same_read_by_segment(true, false, Some(MoleculeId::PairedB(7)))]
    #[case::other_read_by_segment(true, true, None)]
    fn the_matched_template_gives_the_strand_suffix(
        #[case] by_segment: bool,
        #[case] half_is_r2: bool,
        #[case] expected: Option<MoleculeId>,
    ) {
        let templates = [pair_template("p", "AAAA-AAAA", MoleculeId::PairedB(7))];
        // R1 of the full pair is at the lower end (forward at 101).
        let half = half(0, 101, false, "AAAA-AAAA", half_is_r2);
        let found = candidates(&templates, &key(), &half, reader(by_segment), 0);
        assert_eq!(choose(&found), expected);
    }

    /// A pair whose two reads share their contig, 5' position and strand has both ends at the
    /// group's first position: a half-mapped pair mapped there by either read finds the entry of
    /// its own read number.
    #[rstest]
    #[case::r1_by_segment(false, true)]
    #[case::r2_by_segment(true, true)]
    #[case::r1_paired(false, false)]
    #[case::r2_paired(true, false)]
    fn a_pair_with_coinciding_ends_offers_both_reads(
        #[case] half_is_r2: bool,
        #[case] by_segment: bool,
    ) {
        use fgumi_raw_bam::flags::{FIRST_SEGMENT, LAST_SEGMENT, PAIRED};
        let mut pair = Template::from_records(vec![
            read("p", PAIRED | FIRST_SEGMENT, 100, 100, Some("AAAA-CCCC")),
            read("p", PAIRED | LAST_SEGMENT, 100, 100, Some("AAAA-CCCC")),
        ])
        .unwrap();
        pair.mi = MoleculeId::Single(7);
        let key = GroupKey::paired(0, 101, 0, 0, 101, 0, 0, 0, 0);
        let half = half(0, 101, false, "AAAA-CCCC", half_is_r2);
        let found = candidates(&[pair], &key, &half, reader(by_segment), 0);
        let distance = Distance { segment: 0, whole: 0 };
        assert!(found.contains(&Candidate { distance, molecule: MoleculeId::Single(7) }));
    }

    /// Every member UMI of a molecule is a candidate, not one representative.
    #[test]
    fn every_member_umi_of_a_molecule_is_a_candidate() {
        let templates = [
            pair_template("a", "GGGG-CCCC", MoleculeId::Single(7)),
            pair_template("b", "AATT-CCCC", MoleculeId::Single(7)),
            pair_template("c", "TTTT-CCCC", MoleculeId::Single(8)),
        ];
        let half = half(0, 101, false, "AATA-CCCC", false);
        let found = candidates(&templates, &key(), &half, reader(true), 1);
        let distance = Distance { segment: 1, whole: 1 };
        assert_eq!(found, [Candidate { distance, molecule: MoleculeId::Single(7) }]);
        assert_eq!(choose(&found), Some(MoleculeId::Single(7)));
    }

    /// `attach` gives each placed half-mapped template the molecule `choose` picks.
    #[rstest]
    #[case::exact("AAAA-CCCC", 0, Some(MoleculeId::Single(7)))]
    #[case::within_edits("AAAT-CCCC", 1, Some(MoleculeId::Single(7)))]
    #[case::beyond_edits("AATT-CCCC", 1, None)]
    #[case::tied("ACAA-CCCC", 1, None)]
    fn attach_cases(#[case] umi: &str, #[case] edits: u32, #[case] expected: Option<MoleculeId>) {
        let templates = [
            pair_template("a", "AAAA-CCCC", MoleculeId::Single(7)),
            pair_template("b", "CCAA-CCCC", MoleculeId::Single(8)),
        ];
        let placed = vec![half_template("h", Some(umi), 100, false, false)];
        let (attached, alone) = attach(&templates, placed, &key(), reader(true), edits);
        assert_eq!((attached.len(), alone.len()), if expected.is_some() { (1, 0) } else { (0, 1) });
        assert_eq!(
            attached.iter().chain(&alone).next().unwrap().mi,
            expected.unwrap_or(MoleculeId::None)
        );
    }

    /// A half-mapped pair joins when its whole UMI, read the way its mapped read reads it, is
    /// within the edits of a full pair's. With `paired` (`by_segment` false), a pair whose mapped
    /// read is the other read number than the full pair's at that end is from the other strand: its
    /// UMI is compared swapped, as the full pairs of the two strands are, and takes the other
    /// strand suffix. The full pair has R1 forward at 101 and R2 reverse ending at 400.
    #[rstest]
    #[case::other_segment_within_edits(
        true,
        pair_template("p", "AAAA-CCCC", MoleculeId::Single(7)),
        half_template("h", Some("AAAA-CCCG"), 100, false, false),
        1,
        Some(MoleculeId::Single(7))
    )]
    #[case::other_segment_beyond_edits(
        true,
        pair_template("p", "AAAA-CCCC", MoleculeId::Single(7)),
        half_template("h", Some("AAAA-GGCC"), 100, false, false),
        1,
        None
    )]
    #[case::edits_over_both_segments(
        true,
        pair_template("p", "AAAA-CCCC", MoleculeId::Single(7)),
        half_template("h", Some("AAAT-CCCG"), 100, false, false),
        2,
        Some(MoleculeId::Single(7))
    )]
    #[case::edits_over_both_segments_beyond(
        true,
        pair_template("p", "AAAA-CCCC", MoleculeId::Single(7)),
        half_template("h", Some("AAAT-CCCG"), 100, false, false),
        1,
        None
    )]
    #[case::duplex_same_strand_lower_end(
        false,
        pair_template("p", "AAAA-CCCC", MoleculeId::PairedB(7)),
        half_template("h", Some("AAAA-CCCC"), 100, false, false),
        1,
        Some(MoleculeId::PairedB(7))
    )]
    #[case::duplex_other_strand_lower_end(
        false,
        pair_template("p", "AAAA-CCCC", MoleculeId::PairedB(7)),
        half_template("h", Some("CCCC-AAAA"), 100, false, true),
        1,
        Some(MoleculeId::PairedA(7))
    )]
    #[case::duplex_other_strand_unswapped(
        false,
        pair_template("p", "AAAA-CCCC", MoleculeId::PairedB(7)),
        half_template("h", Some("AAAA-CCCC"), 100, false, true),
        1,
        None
    )]
    #[case::duplex_same_strand_upper_end(
        false,
        pair_template("p", "AAAA-CCCC", MoleculeId::PairedB(7)),
        half_template("h", Some("AAAA-CCCC"), 390, true, true),
        1,
        Some(MoleculeId::PairedB(7))
    )]
    #[case::duplex_other_strand_upper_end(
        false,
        pair_template("p", "AAAA-CCCC", MoleculeId::PairedB(7)),
        half_template("h", Some("CCCC-AAAA"), 390, true, false),
        1,
        Some(MoleculeId::PairedA(7))
    )]
    #[case::duplex_other_strand_other_segment_beyond_edits(
        false,
        pair_template("p", "AAAA-CCCC", MoleculeId::PairedB(7)),
        half_template("h", Some("GGCC-AAAA"), 100, false, true),
        1,
        None
    )]
    #[case::n_in_umi(
        true,
        pair_template("p", "AAAA-CCCC", MoleculeId::Single(7)),
        half_template("h", Some("AAAA-CCNC"), 100, false, false),
        4,
        None
    )]
    #[case::three_segments_within_edits(
        true,
        pair_template("p", "AA-CC-GG", MoleculeId::Single(7)),
        half_template("h", Some("AA-CC-GT"), 100, false, false),
        1,
        Some(MoleculeId::Single(7))
    )]
    #[case::three_segments_beyond_edits(
        true,
        pair_template("p", "AA-CC-GG", MoleculeId::Single(7)),
        half_template("h", Some("AT-CC-GT"), 100, false, false),
        1,
        None
    )]
    fn the_whole_umi_is_within_the_edits(
        #[case] by_segment: bool,
        #[case] pair: Template,
        #[case] half: Template,
        #[case] edits: u32,
        #[case] expected: Option<MoleculeId>,
    ) {
        let (attached, alone) = attach(&[pair], vec![half], &key(), reader(by_segment), edits);
        assert_eq!((attached.len(), alone.len()), if expected.is_some() { (1, 0) } else { (0, 1) });
        assert_eq!(
            attached.iter().chain(&alone).next().unwrap().mi,
            expected.unwrap_or(MoleculeId::None)
        );
    }

    /// With two molecules within the edits, the copy joins under `paired` the one closer in the
    /// segment of its mapped end, then in the whole UMI, and under any other strategy the one
    /// closer in the whole UMI; one as close leaves it on its own. The copy's UMI is `AAAA-CCCC`
    /// read by its mapped read at the lower end (`AAAA` its segment), with 2 edits. Under `paired`
    /// the copy is of the other strand (R2 mapped, its tag `CCCC-AAAA`) and the full pairs `/A`,
    /// so it takes `/B`. `m1` is (0, 2) or (0, 1) from the copy and `m2` (1, 1): the winner flips
    /// between the strategies, or the tie in the whole UMI leaves the copy unjoined.
    #[rstest]
    #[case::paired_segment_closer_wins(Strategy::Paired, "AAAA-CCGG", Some("AAAT-CCCC"), Some(1))]
    #[case::edit_segment_closer_loses(Strategy::Edit, "AAAA-CCGG", Some("AAAT-CCCC"), Some(2))]
    #[case::adjacency_segment_closer_loses(
        Strategy::Adjacency,
        "AAAA-CCGG",
        Some("AAAT-CCCC"),
        Some(2)
    )]
    #[case::paired_same_whole_segment_closer_wins(
        Strategy::Paired,
        "AAAA-CCCG",
        Some("AAAT-CCCC"),
        Some(1)
    )]
    #[case::edit_same_whole_unjoined(Strategy::Edit, "AAAA-CCCG", Some("AAAT-CCCC"), None)]
    #[case::adjacency_same_whole_unjoined(
        Strategy::Adjacency,
        "AAAA-CCCG",
        Some("AAAT-CCCC"),
        None
    )]
    #[case::paired_equal_segment_whole_decides(
        Strategy::Paired,
        "AAAA-CCCG",
        Some("AAAA-CCGG"),
        Some(1)
    )]
    #[case::edit_whole_decides(Strategy::Edit, "AAAA-CCCG", Some("AAAA-CCGG"), Some(1))]
    #[case::paired_exact_tie_unjoined(Strategy::Paired, "AAAT-CCCC", Some("AAAG-CCCC"), None)]
    #[case::edit_exact_tie_unjoined(Strategy::Edit, "AAAT-CCCC", Some("AAAG-CCCC"), None)]
    #[case::paired_whole_over_edits_excluded(Strategy::Paired, "AAAA-GGGC", None, None)]
    #[case::edit_whole_over_edits_excluded(Strategy::Edit, "AAAA-GGGC", None, None)]
    fn ties_rank_by_mapped_end_segment_first_only_under_paired(
        #[case] strategy: Strategy,
        #[case] m1: &str,
        #[case] m2: Option<&str>,
        #[case] expected: Option<u64>,
    ) {
        let duplex = strategy == Strategy::Paired;
        let mi = |id| if duplex { MoleculeId::PairedA(id) } else { MoleculeId::Single(id) };
        let mut pairs = vec![pair_template("m1", m1, mi(1))];
        pairs.extend(m2.map(|m2| pair_template("m2", m2, mi(2))));
        let half = if duplex {
            half_template("h", Some("CCCC-AAAA"), 100, false, true)
        } else {
            half_template("h", Some("AAAA-CCCC"), 100, false, false)
        };
        let (attached, alone) = attach(&pairs, vec![half], &key(), reader_under(strategy), 2);
        let expected = expected.map_or(MoleculeId::None, |id| {
            if duplex { MoleculeId::PairedB(id) } else { MoleculeId::Single(id) }
        });
        assert_eq!(
            (attached.len(), alone.len()),
            if expected == MoleculeId::None { (0, 1) } else { (1, 0) }
        );
        assert_eq!(attached.iter().chain(&alone).next().unwrap().mi, expected);
    }

    /// A half-mapped pair with no UMI, or a UMI with `N`, stays on its own.
    #[rstest]
    #[case::missing_umi(None)]
    #[case::empty_umi(Some(""))]
    #[case::empty_segments(Some("-"))]
    #[case::n_in_partial_umi(Some("-CCNC"))]
    #[case::n_in_mapped_segment(Some("AANA-CCCC"))]
    #[case::n_in_other_segment(Some("AAAA-CCNC"))]
    fn umi_with_n_or_missing_umi_yields_no_candidates(#[case] umi: Option<&str>) {
        let templates = [pair_template("a", "AAAA-CCCC", MoleculeId::Single(7))];
        let placed = vec![half_template("h", umi, 100, false, false)];
        assert!(reader(true).read_half(&placed[0], &key()).is_none());
        let (attached, alone) = attach(&templates, placed, &key(), reader(true), 4);
        assert!(attached.is_empty());
        assert_eq!(alone[0].mi, MoleculeId::None);
    }

    #[rstest]
    #[case::r1_mapped_forward(100, false, false, (0, 101, false, false))]
    #[case::r2_mapped_reverse(390, true, true, (0, 400, true, true))]
    fn read_half_reads_the_mapped_end(
        #[case] pos: i32,
        #[case] reverse: bool,
        #[case] r2_mapped: bool,
        #[case] expected: (i32, i32, bool, bool),
    ) {
        let template = half_template("h", Some("AAAA-CCCC"), pos, reverse, r2_mapped);
        let half = reader(false).read_half(&template, &key()).expect("a half-mapped pair");
        assert_eq!((half.contig, half.pos, half.reverse, half.is_r2), expected);
    }

    /// A UMI of three or more segments is read whole, its dashes kept to compare it by; an `N`
    /// anywhere in it still leaves the pair on its own.
    #[rstest]
    #[case::three_segments("AA-CC-GG", Some(b"AA-CC-GG".as_slice()))]
    #[case::three_segments_with_n("AA-CN-GG", None)]
    fn read_half_reads_a_umi_of_three_segments_whole(
        #[case] umi: &str,
        #[case] expected: Option<&[u8]>,
    ) {
        let template = half_template("h", Some(umi), 100, false, false);
        let half = reader(true).read_half(&template, &key());
        assert_eq!(half.as_ref().map(|half| half.umi.to_vec()), expected.map(<[u8]>::to_vec));
    }

    #[rstest]
    #[case::full_pair(pair_template("p", "AAAA-CCCC", MoleculeId::None), false)]
    #[case::half_mapped(half_template("h", Some("AAAA-CCCC"), 100, false, false), true)]
    #[case::half_mapped_r2(half_template("h", Some("AAAA-CCCC"), 100, false, true), true)]
    fn is_half_mapped_cases(#[case] template: Template, #[case] expected: bool) {
        assert_eq!(is_half_mapped(&template), expected);
    }

    /// Only a paired read without its mate's primary record is a lone mate; an unpaired read is
    /// not.
    #[rstest]
    #[case::full_pair(pair_template("p", "AAAA-CCCC", MoleculeId::None), false)]
    #[case::half_mapped(half_template("h", Some("AAAA-CCCC"), 100, false, false), false)]
    #[case::mapped_r1_alone(lone(false, false), true)]
    #[case::mapped_r2_alone(lone(true, false), true)]
    #[case::unmapped_r2_alone(lone(true, true), true)]
    #[case::fragment(
        Template::from_records(vec![read("f", 0, 100, 0, Some("AAAA-CCCC"))]).unwrap(),
        false
    )]
    fn is_lone_mate_cases(#[case] template: Template, #[case] expected: bool) {
        assert_eq!(is_lone_mate(&template), expected);
    }

    /// One primary record of [`half_template`]: its R2 if `r2`, the mapped read unless `unmapped`.
    fn lone(r2: bool, unmapped: bool) -> Template {
        let pair = half_template("h", Some("AAAA-CCCC"), 100, false, r2 != unmapped);
        let record = if r2 { pair.r2() } else { pair.r1() };
        Template::from_records(vec![record.unwrap().clone()]).unwrap()
    }

    #[rstest]
    #[case::pair_group(key(), 1, 1)]
    #[case::single_group(GroupKey::single(0, 101, 0, 0, 0, 0), 0, 2)]
    fn split_off_placed_cases(#[case] key: GroupKey, #[case] placed: usize, #[case] rest: usize) {
        let mut templates = vec![
            pair_template("p", "AAAA-CCCC", MoleculeId::None),
            half_template("h", Some("AAAA-CCCC"), 100, false, false),
        ];
        let split = split_off_placed(&mut templates, &key);
        assert_eq!((split.len(), templates.len()), (placed, rest));
    }
}

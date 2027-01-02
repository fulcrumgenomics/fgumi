//! Matching a half-mapped pair to the molecule of the fully mapped pairs it copies.
//!
//! A half-mapped pair (paired, exactly one primary mapped) has only one end, so it is keyed apart
//! from the fully mapped pairs it may be a copy of. Unless `--no-half-mapped-join`, `fgumi group`
//! holds the half-mapped pairs of each end ([`block::HeldBlock`]) until it has seen the position
//! groups of every full pair with that end, and gives each the molecule it copies, if any. Which
//! one that is, is decided in one place, [`copies::EndCopies`], by the UMIs at the end
//! ([`matcher`]). A joined pair is then written within that molecule with the molecule's
//! coordinate in `tc`, so when that output is grouped again it is in the molecule's position group,
//! where [`split_off_placed`] and [`attach`] find it again.

use std::borrow::Cow;

use fgumi_bam_io::GroupKey;
use fgumi_raw_bam::RawRecord;
use fgumi_umi::MoleculeId;

use crate::assigner::Strategy;
use crate::template::Template;

pub(crate) mod block;
pub(crate) mod copies;
pub(crate) mod far_ends;
pub(crate) mod matcher;
pub(crate) mod output;
pub(crate) mod set_aside;
pub(crate) mod spill;

use copies::{EndCopies, Outcome};
use matcher::{EndUmis, Tolerance};

/// What `fgumi group` does with a half-mapped pair, from its `--no-half-mapped-join` flag (see
/// [`Self::from_opt_out`]).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum HalfMappedMode {
    /// Group half-mapped pairs by their mapped end, with the other templates keyed by that one end
    /// (other half-mapped pairs and unpaired fragments): `--no-half-mapped-join`.
    Separate,
    /// Match a half-mapped pair with the full pairs that have its end and write it inside the
    /// closest molecule (the default). Joins the templates `fgumi zipper` stamped (its default),
    /// sorted with `fgumi sort`; an unstamped one is left as `Separate` leaves it.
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

/// Reads the mapped ends and their UMIs off templates, and says how they are compared.
#[derive(Debug, Clone, Copy)]
pub(crate) struct EndReader {
    pub(crate) umi_tag: [u8; 2],
    pub(crate) no_umi: bool,
    /// Match an R1 end only with R1 ends and an R2 end only with R2 ends (in `group`, every
    /// strategy but `paired`).
    pub(crate) by_segment: bool,
    /// How the UMIs are compared.
    pub(crate) tolerance: Tolerance,
}

impl EndReader {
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
        Self {
            umi_tag,
            no_umi,
            by_segment,
            tolerance: Tolerance {
                edits,
                min_len: min_umi_length,
                segment_first: segment_first(strategy),
                counted: matches!(strategy, Strategy::Adjacency | Strategy::Paired),
            },
        }
    }

    /// Which of the two tables of an end's UMIs one read by R2 (`is_r2`) or R1 is in: that of its
    /// read number if the two are matched apart, else one for both.
    fn table(self, is_r2: bool) -> usize {
        usize::from(self.by_segment && is_r2)
    }

    /// Whether `whole`, a UMI as an end's read reads it, can be compared: only A, C, G and T (and
    /// the dashes between segments), or any with `--no-umi`, which reads none.
    fn is_readable(self, whole: &[u8]) -> bool {
        self.no_umi || crate::umi::is_bases_and_dashes(whole)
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
        if !self.is_readable(&whole) {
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

    /// The ends of `template`, of the group keyed `key`, if it is a pair with both primary records
    /// and both reads mapped: for R1 then R2, the UMI and whether the end is the key's second
    /// position. A read whose mate's record is missing is no pair to copy.
    fn pair_ends<'a>(
        self,
        template: &'a Template,
        key: &GroupKey,
    ) -> [Option<(EndUmi<'a>, bool)>; 2] {
        let pair = |read: &RawRecord| !read.is_unmapped() && !read.is_mate_unmapped();
        let (Some(r1), Some(r2)) = (template.r1(), template.r2()) else { return [None, None] };
        if !key.has_mate_position() || !pair(r1) || !pair(r2) {
            return [None, None];
        }
        let Some((r1_umi, r2_umi)) = self.end_umis(template) else { return [None, None] };
        let r1_is_second = if key.strand1 == key.strand2 {
            let pos = fgumi_raw_bam::unclipped_5prime_from_raw_bam(r1);
            (fgumi_raw_bam::ref_id(r1), pos) != (key.ref_id1, key.pos1)
        } else {
            u8::from(r1.is_reverse()) != key.strand1
        };
        // A pair whose two ends coincide (same contig, position and strand) has both at the key's
        // first position, where `slot_of` looks for a half-mapped template's end there.
        let coincide = (key.ref_id1, key.pos1, key.strand1) == (key.ref_id2, key.pos2, key.strand2);
        [
            r1_umi.map(|umi| (umi, !coincide && r1_is_second)),
            r2_umi.map(|umi| (umi, !coincide && !r1_is_second)),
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
        if self.tolerance.min_len.is_some() {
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

/// Calls `visit` with each end of the fully mapped pairs among `templates`, of the position group
/// keyed `key`, that is at its second position if `second`, else at its first, read with `reader`:
/// whether it is R2's, its whole UMI, and the molecule id of its template with the
/// strand suffix a template of the molecule with R1 at the end takes (so both strands of a duplex
/// molecule have one). Templates without a molecule and ends whose UMI cannot be compared are
/// skipped.
fn each_end(
    templates: &[Template],
    key: &GroupKey,
    reader: EndReader,
    second: bool,
    mut visit: impl FnMut(bool, &[u8], (u64, u8)),
) {
    let mut whole = Vec::new();
    for template in templates {
        let Some((id, strand)) = id_and_strand(template.mi) else { continue };
        let ends = reader.pair_ends(template, key).into_iter().zip([false, true]);
        for (end, is_r2) in ends {
            let Some((umi, _)) = end.filter(|&(_, is_second)| is_second == second) else {
                continue;
            };
            whole.clear();
            umi.write_whole(&mut whole);
            if reader.is_readable(&whole) {
                let r1_strand = if is_r2 { opposite(strand) } else { strand };
                visit(is_r2, &whole, (id, r1_strand));
            }
        }
    }
}

/// The UMIs at one end of one position group's fully mapped pairs, as [`PairEnd`] reads them, in a
/// compact form that can be kept or written to disk and read back into a [`PairEnd`]
/// ([`PairEnd::from_entries`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct EndEntries {
    /// Each pair's end, in the order it was read.
    entries: Vec<EndEntry>,
}

/// One end in [`EndEntries`]: whether it is R2's, its whole UMI, and its molecule
/// ([`each_end`]).
type EndEntry = (bool, Box<[u8]>, u64, u8);

impl EndEntries {
    /// The ends of the fully mapped pairs among `templates` at the second position of the group
    /// keyed `key` if `second`, else at its first, as [`each_end`] reads them.
    pub(crate) fn read(
        templates: &[Template],
        key: &GroupKey,
        reader: EndReader,
        second: bool,
    ) -> Self {
        let mut entries = Vec::with_capacity(templates.len());
        each_end(templates, key, reader, second, |is_r2, umi, (id, strand)| {
            entries.push((is_r2, umi.into(), id, strand));
        });
        Self { entries }
    }
}

impl spill::Weighed for EndEntries {
    fn weight(&self) -> usize {
        size_of::<Self>()
            + self.entries.capacity() * size_of::<EndEntry>()
            + self.entries.iter().map(|(_, umi, _, _)| umi.len()).sum::<usize>()
    }
}

impl spill::Codec for EndEntries {
    fn encode(&self, out: &mut Vec<u8>) {
        self.entries.len().encode(out);
        for (is_r2, umi, id, strand) in &self.entries {
            (*is_r2, *id, *strand).encode(out);
            umi.encode(out);
        }
    }
    fn encoded_len(&self) -> usize {
        let entries = self.entries.iter().map(|(is_r2, umi, id, strand)| {
            (*is_r2, *id, *strand).encoded_len() + umi.encoded_len()
        });
        self.entries.len().encoded_len() + entries.sum::<usize>()
    }
    fn decode(input: &mut &[u8]) -> std::io::Result<Self> {
        let len = usize::decode(input)?;
        let mut entries = Vec::with_capacity(len.min(input.len()));
        for _ in 0..len {
            let (is_r2, id, strand) = <(bool, u64, u8)>::decode(input)?;
            entries.push((is_r2, Box::decode(input)?, id, strand));
        }
        Ok(Self { entries })
    }
}

impl spill::DecodedSize for EndEntries {
    fn decoded_bound(encoded: usize) -> usize {
        use spill::Codec;
        // The shortest entry has an empty UMI.
        let shortest: EndEntry = (false, Box::default(), 0, 0);
        let entry = (shortest.0, shortest.2, shortest.3).encoded_len() + shortest.1.encoded_len();
        size_of::<Self>()
            .saturating_add(spill::decoded_vec_bytes::<EndEntry>(encoded / entry))
            .saturating_add(encoded)
    }
}

/// The distinct whole UMIs at one end of the fully mapped pairs of one position group, each with
/// its molecule and the number of the molecule's pairs that carry it ([`each_end`]).
pub(crate) struct PairEnd {
    /// The UMIs, by [`EndReader::table`].
    tables: [EndUmis<(u64, u8)>; 2],
    /// Of the molecules that have strands (`--strategy paired`), each with the strand a template of
    /// it with R1 at the end takes, as [`each_end`] gives it, and whether the read of a pair that
    /// gave it is R2 (`true`) or R1 (`false`), in order. Only a pair with both ends here gives its
    /// molecule two such strands.
    reads: Vec<(u64, u8, bool)>,
}

impl PairEnd {
    /// The end of the fully mapped pairs among `templates` at the second position of the group
    /// keyed `key` if `second`, else at its first.
    pub(crate) fn read(
        templates: &[Template],
        key: &GroupKey,
        reader: EndReader,
        second: bool,
    ) -> Self {
        Self::build(reader, |add| each_end(templates, key, reader, second, add))
    }

    /// The end `entries` holds, read with `reader`.
    pub(crate) fn from_entries(entries: &EndEntries, reader: EndReader) -> Self {
        Self::build(reader, |add| {
            for (is_r2, umi, id, strand) in &entries.entries {
                add(*is_r2, umi, (*id, *strand));
            }
        })
    }

    /// The end whose UMIs `fill` adds, each as [`each_end`] gives it.
    fn build(reader: EndReader, fill: impl FnOnce(&mut dyn FnMut(bool, &[u8], (u64, u8)))) -> Self {
        let mut tables = [0, 1].map(|_| EndUmis::new(reader.tolerance));
        let mut reads = Vec::new();
        fill(&mut |is_r2, umi, (id, strand)| {
            tables[reader.table(is_r2)].push(umi, (id, strand));
            if strand != 0 {
                reads.push((id, strand, is_r2));
            }
        });
        tables.iter_mut().for_each(EndUmis::finish);
        reads.sort_unstable();
        reads.dedup();
        Self { tables, reads }
    }

    /// Whether the molecule `id` has a pair on the strand of a template whose read at the end is
    /// R1, and on that of one whose read there is R2. Both are true of a molecule without strands.
    fn strands_with_pairs(&self, (id, r1_strand): (u64, u8)) -> [bool; 2] {
        [false, true].map(|is_r2| {
            r1_strand == 0 || self.reads.binary_search(&(id, r1_strand, is_r2)).is_ok()
        })
    }

    /// The UMIs of one table ([`EndReader::table`]).
    fn table(&self, table: usize) -> &EndUmis<(u64, u8)> {
        &self.tables[table]
    }
}

/// Whether the mapped end of `template`, in the position group keyed `key`, is the group's second
/// (`Some(false)` for the first), or `None` if it cannot be read or is neither.
pub(crate) fn at_second_end(
    template: &Template,
    key: &GroupKey,
    reader: EndReader,
) -> Option<bool> {
    slot_of(key, &reader.read_half(template, key)?)
}

/// What each of `placed`, half-mapped templates in the position group keyed `key`, copies among
/// `templates`, the group's others ([`EndCopies`]), in their order.
pub(crate) fn outcomes_of_placed(
    templates: &[Template],
    placed: &[Template],
    key: &GroupKey,
    reader: EndReader,
) -> Vec<Outcome> {
    // By whether the end is the group's second.
    let mut ends = [false, true].map(|_| EndCopies::new(reader));
    let slots: Vec<Option<usize>> = placed
        .iter()
        .map(|template| {
            let half = reader.read_half(template, key)?;
            let second = usize::from(slot_of(key, &half)?);
            ends[second].push(Some(&half));
            Some(second)
        })
        .collect();
    let mut second = false;
    let mut outcomes = ends.map(|mut copies| {
        copies.offer(&PairEnd::read(templates, key, reader, second), 0, second);
        second = true;
        copies.decide()
    });
    let outcome = |slot: Option<usize>| slot.and_then(|second| outcomes[second].next());
    slots.into_iter().map(outcome).map(|o| o.unwrap_or(Outcome::NoMatch)).collect()
}

/// Gives each of `placed`, half-mapped templates in the position group keyed `key`, the molecule it
/// copies among those of `templates`, the group's others ([`outcomes_of_placed`]), and returns
/// those given one and those not, each in their order. The molecules of `templates` do not change.
pub(crate) fn attach(
    templates: &[Template],
    placed: Vec<Template>,
    key: &GroupKey,
    reader: EndReader,
) -> (Vec<Template>, Vec<Template>) {
    let outcomes = outcomes_of_placed(templates, &placed, key, reader);
    let (mut attached, mut alone) = (Vec::new(), Vec::new());
    for (mut template, outcome) in placed.into_iter().zip(outcomes) {
        if let Outcome::Joined { molecule, .. } = outcome {
            template.mi = molecule;
            attached.push(template);
        } else {
            alone.push(template);
        }
    }
    (attached, alone)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::matcher::{Distance, Tolerance};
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

    /// What becomes of a template with the end `half` offered the fully mapped pairs of
    /// `templates`: the molecule it joins, or `Err(true)` if it is as close to two molecules, or
    /// `Err(false)` if it copies nothing.
    fn outcome(
        templates: &[Template],
        key: &GroupKey,
        half: &HalfMapped,
        reader: EndReader,
    ) -> Result<MoleculeId, bool> {
        let Some(second) = slot_of(key, half) else { return Err(false) };
        let mut copies = EndCopies::new(reader);
        copies.push(Some(half));
        copies.offer(&PairEnd::read(templates, key, reader, second), 0, second);
        match copies.decide().next().expect("one template") {
            Outcome::Joined { molecule, .. } => Ok(molecule),
            Outcome::Ambiguous { .. } => Err(true),
            Outcome::NoMatch => Err(false),
        }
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

    /// The reader `group` uses under `strategy` with `--edits 1`, as its chain builds it.
    pub(crate) fn reader_under(strategy: Strategy) -> EndReader {
        reader_within(strategy, 1)
    }

    /// The reader `group` uses under `strategy` with `--edits` `edits`.
    pub(crate) fn reader_within(strategy: Strategy, edits: u32) -> EndReader {
        EndReader::for_strategy(*SamTag::RX, false, strategy, edits, None)
    }

    /// The reader `group` uses under `paired` if not `by_segment`, else under `adjacency`.
    fn reader(by_segment: bool, edits: u32) -> EndReader {
        reader_within(if by_segment { Strategy::Adjacency } else { Strategy::Paired }, edits)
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
        let tolerance = Tolerance { edits, min_len: None, segment_first: true, counted: false };
        let distance = |a: &str, b: &str| tolerance.distance(&whole(a, false), &whole(b, false));
        let expected = expected.map(|(segment, whole)| Distance { segment, whole });
        assert_eq!(distance(full, half), expected);
        assert_eq!(distance(half, full), expected, "symmetric");
    }

    /// The half-mapped pair's end must be one of the group's ends, of its library and cell.
    #[rstest]
    #[case::lower_end(half(0, 101, false, "AAAA-CCCC", false), true)]
    #[case::upper_end(half(0, 400, true, "AAAA-CCCC", true), true)]
    #[case::other_position(half(0, 102, false, "AAAA-CCCC", false), false)]
    #[case::other_strand(half(0, 101, true, "AAAA-CCCC", false), false)]
    #[case::other_lane(
        HalfMapped { lane: (1, 0), ..half(0, 101, false, "AAAA-CCCC", false) },
        false
    )]
    fn copies_are_at_the_ends_of_the_group(#[case] half: HalfMapped, #[case] joins: bool) {
        let templates = [pair_template("p", "AAAA-CCCC", MoleculeId::Single(7))];
        let expected = if joins { Ok(MoleculeId::Single(7)) } else { Err(false) };
        assert_eq!(outcome(&templates, &key(), &half, reader(true, 0)), expected);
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
        assert_eq!(
            outcome(&templates, &key(), &half, reader(by_segment, 0)),
            expected.ok_or(false)
        );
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
        let joined = outcome(&[pair], &key, &half, reader(by_segment, 0));
        assert_eq!(joined, Ok(MoleculeId::Single(7)));
    }

    /// Every member UMI of a molecule links its copies, not one representative.
    #[test]
    fn every_member_umi_of_a_molecule_links_its_copies() {
        let templates = [
            pair_template("a", "GGGG-CCCC", MoleculeId::Single(7)),
            pair_template("b", "AATT-CCCC", MoleculeId::Single(7)),
            pair_template("c", "TTTT-CCCC", MoleculeId::Single(8)),
        ];
        let half = half(0, 101, false, "AATA-CCCC", false);
        let joined = outcome(&templates, &key(), &half, reader(true, 1));
        assert_eq!(joined, Ok(MoleculeId::Single(7)));
    }

    /// A pair whose mate's primary record is missing is no pair to copy.
    #[rstest]
    #[case::both_records(false, Ok(MoleculeId::Single(7)))]
    #[case::mate_record_missing(true, Err(false))]
    fn a_lone_mate_is_never_copied(#[case] lone: bool, #[case] expected: Result<MoleculeId, bool>) {
        let mut pair = pair_template("p", "AAAA-CCCC", MoleculeId::Single(7));
        if lone {
            pair = Template::from_records(vec![pair.r1().unwrap().clone()]).unwrap();
            pair.mi = MoleculeId::Single(7);
        }
        let half = half(0, 101, false, "AAAA-CCCC", false);
        assert_eq!(outcome(&[pair], &key(), &half, reader(true, 1)), expected);
    }

    /// `attach` gives each placed half-mapped template the molecule it copies.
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
        let (attached, alone) = attach(&templates, placed, &key(), reader(true, edits));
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
        let (attached, alone) = attach(&[pair], vec![half], &key(), reader(by_segment, edits));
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
        let (attached, alone) = attach(&pairs, vec![half], &key(), reader_within(strategy, 2));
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
    fn a_umi_with_n_or_missing_copies_nothing(#[case] umi: Option<&str>) {
        let templates = [pair_template("a", "AAAA-CCCC", MoleculeId::Single(7))];
        let placed = vec![half_template("h", umi, 100, false, false)];
        assert!(reader(true, 4).read_half(&placed[0], &key()).is_none());
        let (attached, alone) = attach(&templates, placed, &key(), reader(true, 4));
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
        let half = reader(false, 1).read_half(&template, &key()).expect("a half-mapped pair");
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
        let half = reader(true, 1).read_half(&template, &key());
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

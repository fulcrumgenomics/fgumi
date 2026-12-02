//! Half-mapped templates that are copies of a fully mapped pair.
//!
//! A pair with one unmapped read has only one position, so it is in another position group than the
//! pairs it is a copy of. It sorts by the alignment start of its mapped read, so the pairs with an
//! end where it is mapped come before it, or soon after. `dedup` keeps their ends in [`pair_ends`],
//! and `fgumi group` keeps a window of them ([`window`]) and writes the template into its molecule,
//! with the molecule's coordinate in `tc`. It is then in their position group if that output is
//! sorted and grouped again, where [`attach`] finds its molecule.

use std::borrow::Cow;

use fgumi_bam_io::GroupKey;
use fgumi_raw_bam::RawRecord;
use fgumi_umi::MoleculeId;

use crate::template::Template;

pub(crate) mod order;
pub(crate) mod pair_ends;
pub(crate) mod window;

/// Longest UMI that fits in a [`UmiCode`]; longer UMIs are kept as text.
const MAX_PACKED_BASES: usize = 15;

/// A UMI's bases, two bits each, below a marker bit that gives their number.
type UmiCode = u32;

/// The code of the empty UMI, which stands for every UMI under `--no-umi`.
const NO_UMI: UmiCode = 1;

/// Packs `umi`, or returns `None` if it is too long or has a character other than A, C, G, T.
fn pack(umi: &[u8]) -> Option<UmiCode> {
    if umi.len() > MAX_PACKED_BASES {
        return None;
    }
    let (packed, codes) = umi.iter().fold((1, 0), |(packed, codes), &base| {
        let code = BASE_CODES[usize::from(base)];
        (packed << 2 | UmiCode::from(code & 3), codes | code)
    });
    (codes & NOT_A_BASE == 0).then_some(packed)
}

/// Set in the code of a character other than A, C, G, T.
const NOT_A_BASE: u8 = 4;

/// The code of each character.
const BASE_CODES: [u8; 256] = {
    let mut codes = [NOT_A_BASE; 256];
    let mut code = 0;
    while code < 4 {
        let base = b"ACGT"[code as usize];
        codes[base as usize] = code;
        codes[base.to_ascii_lowercase() as usize] = code;
        code += 1;
    }
    codes
};

fn packed_len(packed: UmiCode) -> u32 {
    packed.ilog2() / 2
}

fn unpack(packed: UmiCode) -> ([u8; MAX_PACKED_BASES], usize) {
    let mut bases = [0u8; MAX_PACKED_BASES];
    let len = packed_len(packed) as usize;
    for (i, base) in bases[..len].iter_mut().enumerate() {
        *base = b"ACGT"[((packed >> (2 * (len - 1 - i))) & 3) as usize];
    }
    (bases, len)
}

/// Which side of a position an end is on: bit 0 for the reverse strand, and bit 1 for R2 (always
/// clear unless ends are matched by segment).
fn side(reverse: bool, is_r2: bool) -> u32 {
    u32::from(reverse) | (u32::from(is_r2) << 1)
}

/// A UMI's code, or its text if it has none.
type Umi = Result<UmiCode, Box<[u8]>>;

fn umi_of(bases: &[u8]) -> Umi {
    pack(bases).ok_or_else(|| bases.to_ascii_uppercase().into_boxed_slice())
}

fn upper(bases: Cow<'_, [u8]>) -> Cow<'_, [u8]> {
    if bases.iter().any(u8::is_ascii_lowercase) {
        Cow::Owned(bases.to_ascii_uppercase())
    } else {
        bases
    }
}

/// The UMI of one end of a template.
#[derive(Clone)]
struct EndUmi<'a> {
    /// The segment of a two-segment UMI read with this end's read, or else the whole UMI.
    bases: Cow<'a, [u8]>,
    packed: Option<UmiCode>,
    /// The segment of a two-segment UMI read with the other read.
    other: Option<Cow<'a, [u8]>>,
}

impl<'a> EndUmi<'a> {
    fn new(bases: impl Into<Cow<'a, [u8]>>, other: Option<&'a [u8]>) -> Option<Self> {
        let bases = bases.into();
        let packed = pack(&bases);
        (!bases.is_empty()).then(|| Self { bases, packed, other: other.map(Cow::Borrowed) })
    }

    fn text(&self) -> Box<[u8]> {
        self.bases.to_ascii_uppercase().into_boxed_slice()
    }
}

/// How far apart the UMIs of two ends are: the bases that differ in the segment of the end, and
/// in the whole UMI.
type Distance = (u32, u32);

/// How two UMIs are compared.
#[derive(Debug, Clone, Copy)]
struct UmiTolerance {
    edits: u32,
    /// Compare only as many bases as the shorter UMI has.
    truncate: bool,
}

impl UmiTolerance {
    /// The distance of two UMIs, if it is tolerated.
    fn packed_distance(self, a: UmiCode, b: UmiCode) -> Option<u32> {
        let (len_a, len_b) = (packed_len(a), packed_len(b));
        if len_a != len_b && !self.truncate {
            return None;
        }
        let len = len_a.min(len_b);
        let diff = (a >> (2 * (len_a - len))) ^ (b >> (2 * (len_b - len)));
        let distance = ((diff | (diff >> 1)) & 0x5555_5555).count_ones();
        (distance <= self.edits).then_some(distance)
    }

    /// The distance of two UMIs, if it is tolerated and their dashes are in the same places.
    fn text_distance(self, a: &[u8], b: &[u8]) -> Option<u32> {
        if a.len() != b.len() && !self.truncate {
            return None;
        }
        let mut distance = 0;
        for (x, y) in a.iter().zip(b) {
            if (*x == b'-') != (*y == b'-') {
                return None;
            }
            distance += u32::from(x != y);
        }
        (distance <= self.edits).then_some(distance)
    }

    /// The distance of the UMIs of two ends, each its segment of the end and its other segment
    /// (if it has two), if both have the same segments and are within the edits in all.
    fn end_distance(
        self,
        a: (&[u8], Option<&[u8]>),
        b: (&[u8], Option<&[u8]>),
    ) -> Option<Distance> {
        let end = self.text_distance(a.0, b.0)?;
        let other = match (a.1, b.1) {
            (None, None) => 0,
            (Some(a), Some(b)) => self.rest(end).text_distance(a, b)?,
            _ => return None,
        };
        Some((end, end + other))
    }

    fn umi_distance(self, a: &Umi, b: &Umi) -> Option<u32> {
        match (a, b) {
            (Ok(a), Ok(b)) => self.packed_distance(*a, *b),
            _ => self.text_distance(&umi_text(a), &umi_text(b)),
        }
    }

    /// The distance of the UMIs of two ends, each its segment of the end and its other segment
    /// (if it has two), if both have the same segments and are within the edits in all.
    fn distance(self, a: (&Umi, Option<&Umi>), b: (&Umi, Option<&Umi>)) -> Option<Distance> {
        let end = self.umi_distance(a.0, b.0)?;
        let other = match (a.1, b.1) {
            (None, None) => 0,
            (Some(a), Some(b)) => self.rest(end).umi_distance(a, b)?,
            _ => return None,
        };
        Some((end, end + other))
    }

    /// The tolerance of the other segments of two UMIs whose segments of the end differ by `end`.
    fn rest(self, end: u32) -> Self {
        Self { edits: self.edits - end, truncate: false }
    }
}

/// The mapped end of a half-mapped template.
#[derive(Debug)]
pub(crate) struct HalfMapped {
    lane: Lane,
    contig: i32,
    pos: i32,
    side: u32,
    /// Whether the mapped read is R2, whether or not ends are matched by segment.
    is_r2: bool,
    /// The UMI segment read with the mapped read, or else the whole UMI.
    umi: Umi,
    /// The UMI segment read with the unmapped read.
    other: Option<Umi>,
    truncate: bool,
}

fn umi_text(umi: &Umi) -> Cow<'_, [u8]> {
    match umi {
        Ok(packed) => {
            let (bases, len) = unpack(*packed);
            Cow::Owned(bases[..len].to_vec())
        }
        Err(text) => Cow::Borrowed(text),
    }
}

/// Reads the mapped ends and their UMIs off templates.
#[derive(Debug, Clone, Copy)]
pub(crate) struct EndReader {
    pub(crate) umi_tag: [u8; 2],
    pub(crate) no_umi: bool,
    /// Match an R1 end only with R1 ends and an R2 end only with R2 ends.
    pub(crate) by_segment: bool,
    /// Compare single UMIs over the length of the shorter one (`--min-umi-length`).
    pub(crate) truncate_umis: bool,
}

impl EndReader {
    pub(crate) fn new(
        umi_tag: [u8; 2],
        no_umi: bool,
        by_segment: bool,
        min_umi_length: Option<usize>,
    ) -> Self {
        Self { umi_tag, no_umi, by_segment, truncate_umis: min_umi_length.is_some() }
    }

    /// The mapped end of `template`, of the group keyed `key`, if it is a pair with
    /// one mapped primary read and that end has a UMI.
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
        let contig = fgumi_raw_bam::ref_id(read);
        let pos = fgumi_raw_bam::unclipped_5prime_from_raw_bam(read);
        (contig >= 0 && pos != i32::MAX).then(|| HalfMapped {
            lane: (key.library_idx, key.cell_hash),
            contig,
            pos,
            side: side(read.is_reverse(), self.by_segment && !is_r1),
            is_r2: !is_r1,
            truncate: self.truncate_umis,
            other: umi.other.as_deref().map(umi_of),
            umi: umi.packed.ok_or_else(|| umi.text()),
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
        let r1_is_second = is_second == is_r1;
        [
            r1_umi.map(|umi| (umi, r1_is_second, false)),
            r2_umi.map(|umi| (umi, !r1_is_second, self.by_segment)),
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
    /// other, or else the whole UMI. One whose own segment is empty is `None`. Under
    /// `--min-umi-length`, every UMI is whole, without its dashes, as the assigners compare it.
    fn end_umis(self, template: &Template) -> Option<(Option<EndUmi<'_>>, Option<EndUmi<'_>>)> {
        if self.no_umi {
            let umi = EndUmi { bases: Cow::Borrowed(b""), packed: Some(NO_UMI), other: None };
            return Some((Some(umi.clone()), Some(umi)));
        }
        let umi = self.raw_umi(template)?;
        if self.truncate_umis {
            let is_base = |b: &u8| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T');
            let whole = EndUmi::new(umi.iter().copied().filter(is_base).collect::<Vec<u8>>(), None);
            return Some((whole.clone(), whole));
        }
        if let Some(dash) = umi.iter().position(|&b| b == b'-') {
            let (r1_umi, r2_umi) = (&umi[..dash], &umi[dash + 1..]);
            if !r2_umi.contains(&b'-') {
                return Some((
                    EndUmi::new(r1_umi, Some(r2_umi)),
                    EndUmi::new(r2_umi, Some(r1_umi)),
                ));
            }
        }
        let whole = EndUmi::new(umi, None);
        Some((whole.clone(), whole))
    }
}

/// The end of the mapped read of a half-mapped template: its library and cell barcode, contig,
/// unclipped 5' position and strand.
pub(crate) type MappedEnd = (u16, u64, i32, i32, bool);

/// The end and 1-based alignment start of the mapped primary read of a half-mapped template.
pub(crate) fn mapped_end(template: &Template, key: &GroupKey) -> Option<(MappedEnd, i32)> {
    let read = [template.r1(), template.r2()].into_iter().flatten().find(|r| !r.is_unmapped())?;
    let pos = fgumi_raw_bam::unclipped_5prime_from_raw_bam(read);
    let contig = fgumi_raw_bam::ref_id(read);
    let start = fgumi_raw_bam::pos(read).saturating_add(1);
    let lane = (key.library_idx, key.cell_hash);
    (contig >= 0 && pos != i32::MAX)
        .then_some(((lane.0, lane.1, contig, pos, read.is_reverse()), start))
}

/// Where the input is, in template-coordinate order: the first lane of the sort key (contigs and
/// lower position), and whether the half-mapped templates there have been reached.
pub(crate) type StreamKey = (u64, bool);

/// The first lane of the template-coordinate sort key of a position, whose contigs keep their low
/// 16 bits.
#[allow(clippy::cast_sign_loss, clippy::cast_possible_truncation)]
pub(crate) fn primary(tid1: i32, tid2: i32, pos: i32) -> u64 {
    let rank =
        |tid: i32| if tid == GroupKey::UNKNOWN_REF { 0xFFFF } else { u64::from(tid.max(0) as u16) };
    rank(tid1) << 48 | rank(tid2) << 32 | u64::from((pos as u32) ^ 0x8000_0000)
}

/// Where the group keyed `key` is in the input; `copies` for a group of half-mapped templates.
pub(crate) fn stream_key(key: &GroupKey, copies: bool) -> StreamKey {
    if key.ref_id1 < 0 || key.ref_id1 == GroupKey::UNKNOWN_REF {
        (u64::MAX, true)
    } else if copies {
        (primary(key.ref_id1, key.ref_id1, key.pos1), true)
    } else {
        (primary(key.ref_id1, key.ref_id2, key.pos1), false)
    }
}

/// The stream key past which no more pairs or half-mapped templates can have the end `pos` on
/// `contig`, allowing `reach` bases of soft clipping before a forward read's alignment start.
pub(crate) fn past(contig: i32, pos: i32, reach: i32) -> StreamKey {
    (primary(contig, contig, pos.saturating_add(reach)), true)
}

/// Writes a half-mapped template whose family spans several alignment starts with the family's
/// first group, keyed `key`, by giving all its records that group's start in `tc`, so that it
/// sorts and groups there.
pub(crate) fn place_family(template: &mut Template, key: &GroupKey) {
    let tc = fgumi_raw_bam::TemplateCoordinateTag::family(key.ref_id1, key.pos1, key.strand1 != 0);
    for record in template.records_mut() {
        let record = record.as_mut_vec();
        fgumi_raw_bam::remove_tag(record, fgumi_raw_bam::SamTag::TC);
        fgumi_raw_bam::append_i32_array_tag(record, fgumi_raw_bam::SamTag::TC, &tc.to_values());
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

/// Removes and returns the half-mapped templates that are in a group of pairs by their `tc` tag.
pub(crate) fn split_off_placed(templates: &mut Vec<Template>, key: &GroupKey) -> Vec<Template> {
    if !key.has_mate_position() || !templates.iter().any(is_half_mapped) {
        return Vec::new();
    }
    let (placed, rest) = std::mem::take(templates).into_iter().partition(is_half_mapped);
    *templates = rest;
    placed
}

/// The fully mapped pairs of its position group that a half-mapped template matches.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Placement {
    /// Whether the template has been given their molecule, which is the only one as close.
    pub(crate) attached: bool,
    /// Whether one of them has the same end as the same segment, so that the two would be in one
    /// family if the template's other read were mapped.
    pub(crate) same_strand: bool,
}

/// An end of a fully mapped pair: whether it is the key's second, whether it is R2, its UMI
/// segments, and its molecule id and strand suffix (0 for none, 1 for `/A`, 2 for `/B`).
type KnownEnd<'a> = (bool, bool, Cow<'a, [u8]>, Option<Cow<'a, [u8]>>, u64, u8);

/// Gives each of `placed` the molecule of the fully mapped pairs in `templates` with the same end
/// whose UMI is within `edits` of its own, and closest in the segment of that end, then in all. A
/// template as close to two molecules as to any gets neither. The molecules of `templates` do not
/// change.
pub(crate) fn attach(
    templates: &[Template],
    placed: &mut [Template],
    key: &GroupKey,
    reader: EndReader,
    edits: u32,
) -> Vec<Placement> {
    let segments = EndReader { by_segment: true, ..reader };
    let mut ends: Vec<KnownEnd<'_>> = Vec::new();
    for template in templates {
        let (id, strand) = match template.mi {
            MoleculeId::Single(id) => (id, 0),
            MoleculeId::PairedA(id) => (id, 1),
            MoleculeId::PairedB(id) => (id, 2),
            MoleculeId::None => continue,
        };
        for (umi, second, is_r2) in segments.pair_ends(template, key).into_iter().flatten() {
            ends.push((second, is_r2, upper(umi.bases), umi.other.map(upper), id, strand));
        }
    }
    ends.sort_unstable();
    ends.dedup();

    let place = |template: &mut Template| {
        let mut placement = Placement::default();
        let Some(half) = segments.read_half(template, key) else { return placement };
        let end = (half.contig, half.pos, half.side & 1);
        let second = end != (key.ref_id1, key.pos1, u32::from(key.strand1));
        if second && end != (key.ref_id2, key.pos2, u32::from(key.strand2)) {
            return placement;
        }
        let is_r2 = half.side & 2 != 0;
        let (umi, other) = (umi_text(&half.umi), half.other.as_ref().map(umi_text));
        let tolerance = UmiTolerance { edits, truncate: half.truncate };
        let mut closest: Option<(Distance, u64, u8)> = None;
        let mut tied = false;
        for (known_second, known_is_r2, known, known_other, id, strand) in &ends {
            if *known_second != second {
                continue;
            }
            let Some(distance) =
                tolerance.end_distance((&umi, other.as_deref()), (known, known_other.as_deref()))
            else {
                continue;
            };
            placement.same_strand |= *known_is_r2 == is_r2;
            if reader.by_segment && *known_is_r2 != is_r2 {
                continue;
            }
            match closest {
                Some((best, ..)) if distance > best => {}
                Some((best, closest_id, _)) if distance == best => tied |= closest_id != *id,
                _ => {
                    let strand = if *known_is_r2 == is_r2 { *strand } else { opposite(*strand) };
                    closest = Some((distance, *id, strand));
                    tied = false;
                }
            }
        }
        if let Some((_, id, strand)) = closest.filter(|_| !tied) {
            template.mi = match strand {
                1 => MoleculeId::PairedA(id),
                2 => MoleculeId::PairedB(id),
                _ => MoleculeId::Single(id),
            };
            placement.attached = true;
        }
        placement
    };
    placed.iter_mut().map(place).collect()
}

/// The other strand suffix of a molecule: 0 for none, 1 for `/A`, 2 for `/B`.
fn opposite(strand: u8) -> u8 {
    match strand {
        1 => 2,
        2 => 1,
        _ => 0,
    }
}

/// A library and cell barcode hash, as in [`GroupKey`].
type Lane = (u16, u64);

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use fgumi_raw_bam::{SamBuilder, SamTag};

    /// A half-mapped end at `pos` of contig `contig`, of R2 if `is_r2`, with a two-segment UMI.
    pub(crate) fn half(contig: i32, pos: i32, reverse: bool, umi: &str, is_r2: bool) -> HalfMapped {
        let (r1, r2) = umi.split_once('-').expect("a two-segment UMI");
        let (own, other) = if is_r2 { (r2, r1) } else { (r1, r2) };
        HalfMapped {
            lane: (0, 0),
            contig,
            pos,
            side: side(reverse, is_r2),
            is_r2,
            umi: umi_of(own.as_bytes()),
            other: Some(umi_of(other.as_bytes())),
            truncate: false,
        }
    }

    /// A pair named `name` with R1 forward at 101 and R2 reverse with its 5' end at 400, both
    /// `10M` on contig 0, the UMI `umi` and the molecule `mi`.
    pub(crate) fn pair_template(name: &str, umi: &str, mi: MoleculeId) -> Template {
        let read = |flags: u16, pos: i32, mate_pos: i32| {
            let mut builder = SamBuilder::new();
            builder.read_name(name.as_bytes()).flags(flags).ref_id(0).pos(pos);
            builder.mate_ref_id(0).mate_pos(mate_pos).cigar_ops(&[10 << 4]);
            builder.sequence(&[b'A'; 10]).qualities(&[30; 10]);
            builder.add_string_tag(SamTag::RX, umi.as_bytes());
            builder.add_string_tag(SamTag::MC, b"10M");
            builder.build()
        };
        let mut template =
            Template::from_records(vec![read(0x63, 100, 390), read(0x93, 390, 100)]).unwrap();
        template.mi = mi;
        template
    }
}

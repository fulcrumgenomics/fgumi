//! Half-mapped templates that are copies of a fully mapped pair.
//!
//! A pair with one unmapped read has only one position, so it is in another position group than the
//! pairs it is a copy of. Their ends are kept in [`pair_ends`] until it is reached.

use std::borrow::Cow;

use fgumi_bam_io::GroupKey;
use fgumi_raw_bam::RawRecord;

use crate::template::Template;

pub(crate) mod order;
pub(crate) mod pair_ends;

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

    /// The tolerance of the other segments of two UMIs whose segments of the end differ by `end`.
    fn rest(self, end: u32) -> Self {
        Self { edits: self.edits - end, truncate: false }
    }
}

/// The mapped end of a half-mapped template.
#[derive(Debug)]
pub(crate) struct HalfMapped {
    /// The template's index in its position group.
    pub(crate) index: usize,
    lane: Lane,
    contig: i32,
    pos: i32,
    side: u32,
    /// The UMI segment read with the mapped read, or else the whole UMI.
    umi: Umi,
    /// The UMI segment read with the unmapped read.
    other: Option<Umi>,
    truncate: bool,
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

    /// The mapped end of the template at `index` of the group keyed `key`, if it is a pair with
    /// one mapped primary read and that end has a UMI.
    pub(crate) fn read_half(
        self,
        template: &Template,
        index: usize,
        key: &GroupKey,
    ) -> Option<HalfMapped> {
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
            index,
            lane: (key.library_idx, key.cell_hash),
            contig,
            pos,
            side: side(read.is_reverse(), self.by_segment && !is_r1),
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

    /// The UMIs of the R1 and R2 ends: the segment of a two-segment UMI read with each, and the
    /// other, or else the whole UMI. One whose own segment is empty is `None`. Under
    /// `--min-umi-length`, every UMI is whole, without its dashes, as the assigners compare it.
    fn end_umis(self, template: &Template) -> Option<(Option<EndUmi<'_>>, Option<EndUmi<'_>>)> {
        if self.no_umi {
            let umi = EndUmi { bases: Cow::Borrowed(b""), packed: Some(NO_UMI), other: None };
            return Some((Some(umi.clone()), Some(umi)));
        }
        let umi = template.cached_umi().or_else(|| {
            let read = template.r1().or_else(|| template.r2())?;
            fgumi_raw_bam::find_string_tag(fgumi_raw_bam::aux_data_slice(read), self.umi_tag)
        })?;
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

/// A library and cell barcode hash, as in [`GroupKey`].
type Lane = (u16, u64);

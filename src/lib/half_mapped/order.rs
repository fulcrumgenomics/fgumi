//! Detects half-mapped templates that have been separated from their molecule.
//!
//! `fgumi group` writes a half-mapped template within its molecule, and `fgumi sort` keeps it there
//! by its `tc` tag. Other tools sort it by its own position, after the molecule, and a reader of
//! consecutive records with one `MI` would then take it for a molecule of its own.

use std::io;

use fgumi_raw_bam::{RawRecord, RawRecordView, SamTag, TemplateCoordinateTag};
use fgumi_sort::{LibraryLookup, cb_hasher, extract_template_key_inline};
use noodles::sam::Header;

/// Keys records as `fgumi sort --order template-coordinate` does, from the header's libraries and
/// the cell barcode tag, and keeps the highest key of the molecules read so far.
pub(crate) struct CopyOrder {
    libraries: LibraryLookup,
    cell_tag: Option<SamTag>,
    cb_hasher: ahash::RandomState,
    highest: Option<(u64, u64, u64, u64)>,
}

impl CopyOrder {
    pub(crate) fn new(header: &Header, cell_tag: Option<SamTag>) -> Self {
        let libraries = LibraryLookup::from_header(header);
        Self { libraries, cell_tag, cb_hasher: cb_hasher(), highest: None }
    }

    /// Keys records by the cell barcode tag `cell_tag`.
    pub(crate) fn set_cell_tag(&mut self, cell_tag: SamTag) {
        self.cell_tag = Some(cell_tag);
    }

    /// Checks the records of the molecule `mi`, read after those of every molecule given before.
    ///
    /// # Errors
    ///
    /// Returns an error if they are of half-mapped templates that belong before a molecule
    /// already read (see [`check_copies`]).
    pub(crate) fn check(&mut self, mi: &str, records: &[RawRecord]) -> io::Result<()> {
        check_copies(self, mi, records)?;
        if let Some(last) = records.last() {
            let position = self.position(last);
            self.highest = self.highest.max(Some(position));
        }
        Ok(())
    }

    /// The sort key of `record` up to its name: position, strands, library, cell barcode and `MI`.
    fn position(&self, record: &RawRecord) -> (u64, u64, u64, u64) {
        let key =
            extract_template_key_inline(record, &self.libraries, self.cell_tag, &self.cb_hasher);
        (key.primary, key.secondary, key.cb_hash, key.tertiary)
    }
}

impl Default for CopyOrder {
    fn default() -> Self {
        Self::new(&Header::default(), Some(SamTag::CB))
    }
}

/// Checks a molecule whose `records` are all of half-mapped templates that share it with a fully
/// mapped pair, read after every molecule `order` has seen.
///
/// Such a molecule is valid where its template coordinate is in order: the input is then a subset
/// that its pairs are not part of.
///
/// # Errors
///
/// Returns an error if the molecule's template coordinate and `MI` come before those of a molecule
/// read before it.
fn check_copies(order: &CopyOrder, mi: &str, records: &[RawRecord]) -> io::Result<()> {
    let is_copy =
        |record: &RawRecord| record.is_unmapped() || RawRecordView::new(record).is_half_mapped();
    if !records.iter().all(is_copy) {
        return Ok(());
    }
    let copy = records.iter().find(|r| TemplateCoordinateTag::from_half_mapped(r).is_some());
    let (Some(copy), Some(highest)) = (copy, order.highest) else { return Ok(()) };
    if order.position(copy) >= highest {
        return Ok(());
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "the half-mapped reads of MI {} are separate from its fully mapped pairs, because \
             the input is not in `fgumi sort` template-coordinate order. Run `fgumi sort --order \
             template-coordinate` on it",
            mi.split('\t').next().unwrap_or(mi),
        ),
    ))
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use fgumi_raw_bam::SamBuilder;
    use rstest::rstest;

    /// R1 of a pair with ends at `pos` and 1000 bases on. If `half`, only R1 is mapped, and it is in
    /// the molecule of such a pair.
    pub(crate) fn read(mi: &str, pos: i32, half: bool) -> RawRecord {
        read_in(mi, pos, half, &[])
    }

    /// As [`read`], with string tags.
    fn read_in(mi: &str, pos: i32, half: bool, tags: &[(SamTag, &str)]) -> RawRecord {
        let mut record = SamBuilder::new();
        for (tag, value) in tags {
            record.add_string_tag(*tag, value.as_bytes());
        }
        record.read_name(b"read").ref_id(0).pos(pos).mate_ref_id(0);
        record.cigar_ops(&[10 << 4]).sequence(&[b'A'; 10]).qualities(&[30; 10]);
        record.add_string_tag(SamTag::MI, mi.as_bytes());
        if half {
            record.flags(0x49).mate_pos(pos);
            record.add_array_i32(SamTag::TC, &[0, pos + 1, 0, 0, pos + 1001, 0]);
        } else {
            record.flags(0x41).mate_pos(pos + 1000).add_string_tag(SamTag::MC, b"10M");
        }
        record.build()
    }

    #[rstest]
    #[case::first(&[(5, 100, true)], None, true)]
    #[case::after_a_lower_position(&[(5, 100, true)], Some((7, 50, false)), true)]
    #[case::after_a_higher_position(&[(5, 100, true)], Some((4, 150, false)), false)]
    #[case::after_a_lower_molecule(&[(5, 100, true)], Some((4, 100, false)), true)]
    #[case::after_a_higher_molecule(&[(5, 100, true)], Some((6, 100, false)), false)]
    #[case::after_higher_copies(&[(5, 100, true)], Some((6, 150, true)), false)]
    #[case::several(&[(5, 100, true), (5, 100, true)], Some((6, 150, false)), false)]
    #[case::with_a_pair(&[(5, 100, true), (5, 100, false)], Some((6, 150, false)), true)]
    #[case::pair(&[(5, 100, false)], Some((6, 150, false)), true)]
    fn copies_have_to_be_in_order(
        #[case] records: &[(u32, i32, bool)],
        #[case] previous: Option<(u32, i32, bool)>,
        #[case] expected: bool,
    ) {
        let read = |(mi, pos, half): (u32, i32, bool)| read(&mi.to_string(), pos, half);
        let records: Vec<_> = records.iter().copied().map(read).collect();
        let mut order = CopyOrder::default();
        if let Some(previous) = previous {
            order.check("previous", &[read(previous)]).unwrap();
        }
        let found = order.check("5\tACGT", &records);
        assert_eq!(found.is_ok(), expected);
        if let Err(e) = found {
            assert!(e.to_string().contains("of MI 5 are separate"), "{e}");
        }
    }

    /// Inputs grouped apart and merged start their molecule ids again, so a copy is in place after
    /// a molecule of an earlier library or cell barcode with a higher id.
    #[rstest]
    #[case::library(SamTag::RG, "B")]
    #[case::cell(SamTag::CB, "TTTT")]
    fn copies_after_another_library_or_cell_are_in_place(#[case] tag: SamTag, #[case] value: &str) {
        let header = "@HD\tVN:1.6\n@RG\tID:A\tLB:l1\n@RG\tID:B\tLB:l2\n";
        let header: Header = header.parse().unwrap();
        let lanes = [(SamTag::RG, "A"), (SamTag::CB, "AAAA")];
        let other: Vec<_> = lanes
            .iter()
            .map(|&(known, own)| (known, if known == tag { value } else { own }))
            .collect();
        for (copy, expected) in [(&other[..], true), (&lanes[..], false)] {
            let mut order = CopyOrder::new(&header, Some(SamTag::CB));
            order.check("9", &[read_in("9", 100, false, &lanes)]).unwrap();
            assert_eq!(order.check("5", &[read_in("5", 100, true, copy)]).is_ok(), expected);
        }
    }

    /// A copy is checked against every molecule read before it, not only the last: here a
    /// molecule further on is read before one at the copy's position.
    #[test]
    fn copies_are_checked_against_every_molecule_before() {
        let mut order = CopyOrder::default();
        for (mi, pos) in [("1", 100), ("1", 100), ("2", 5_000), ("3", 150)] {
            order.check(mi, &[read(mi, pos, false)]).unwrap();
        }
        let copy = read("1", 100, true);
        assert!(order.check("1", &[copy]).is_err());
    }

    /// The cell barcode is read from the tag the input was sorted by.
    #[test]
    fn the_cell_barcode_is_read_from_the_configured_tag() {
        let lanes = |cell: &str| [(SamTag::new(b'X', b'C'), cell.to_string())];
        let record = |mi: &str, pos: i32, half: bool, cell: &str| {
            let tags = lanes(cell);
            let tags: Vec<_> = tags.iter().map(|(tag, value)| (*tag, value.as_str())).collect();
            read_in(mi, pos, half, &tags)
        };
        for (tag, expected) in [(SamTag::CB, true), (SamTag::new(b'X', b'C'), false)] {
            let mut order = CopyOrder::default();
            order.set_cell_tag(tag);
            order.check("9", &[record("9", 100, false, "AAAA")]).unwrap();
            assert_eq!(order.check("5", &[record("5", 100, true, "TTTT")]).is_err(), expected);
        }
    }
}

//! Writing half-mapped templates back into template-coordinate order: reading and rewriting their
//! `tc` tag, and ordering the groups keyed by one end that sort at the end of a contig.
//!
//! Shared by the half-mapped joins of `fgumi group` and `fgumi dedup`.

use std::io;

use fgumi_bam_io::GroupKey;
use fgumi_raw_bam::{RawRecord, SamTag, TemplateCoordinateTag};
use fgumi_sort::{LibraryLookup, TemplateKey, TidLayout, cb_hasher, extract_template_key_inline};
use noodles::sam::Header;

use super::{is_half_mapped, is_lone_mate};
use crate::template::Template;

/// Where a group keyed by one end sorts in the tail of its contig: the template-coordinate sort
/// key's position lanes (contigs, positions, strands, library) and its cell-barcode lane, as
/// `fgumi sort --order template-coordinate` computes them. The lanes after these (MI, name)
/// only order templates within one position group.
pub(crate) type TailKey = (u64, u64, u64);

/// Computes [`TailKey`]s with the sort's own library ordinals and cell-barcode hash.
///
/// [`GroupKey`] cannot order the tail: its library index and cell hash are the grouper's
/// (`LibraryIndex`), not the sort's (`LibraryLookup`, [`cb_hasher`]), so two cells at one
/// position could come out in the other order than the sort's.
///
/// It keys records as `fgumi sort` does (half-mapped templates without `tc` are not keyed
/// "first"): every half-mapped template written in the tail carries the one-primary `tc` or none,
/// and the output is sorted that way.
pub(crate) struct TailOrder {
    lib_lookup: LibraryLookup,
    cb_hasher: ahash::RandomState,
    /// How the sort packs tids, from the header's reference count.
    layout: TidLayout,
}

impl TailOrder {
    /// The cell-barcode tag the sort keys on by default, as `--verify` does.
    const CELL_TAG: SamTag = SamTag::CB;

    pub(crate) fn new(header: &Header) -> Self {
        Self::with_layout(header, TidLayout::for_refs(header.reference_sequences().len()))
    }

    /// Orders as the sort orders records of `header` packed in `layout`.
    fn with_layout(header: &Header, layout: TidLayout) -> Self {
        Self { lib_lookup: LibraryLookup::from_header(header), cb_hasher: cb_hasher(), layout }
    }

    /// The key of `template`, from its first primary read (every record of a template keyed by
    /// one end has the same position lanes).
    pub(crate) fn key(&self, template: &Template) -> TailKey {
        let key = self.full_key(template);
        (key.primary, key.secondary, key.cb_hash)
    }

    /// Sorts the templates of one group of the tail as the sort orders them: by the lanes after
    /// the [`TailKey`] (MI, then name).
    pub(crate) fn sort(&self, templates: &mut [Template]) {
        templates.sort_by_cached_key(|template| {
            let key = self.full_key(template);
            (key.primary, key.secondary, key.cb_hash, key.tertiary, key.name_hash_upper)
        });
    }

    /// The key of `template`, a pair across contigs whose ends `tc` holds, as it sorts once
    /// written with the "carried" form of `tc` on its far contig: after that contig's pairs on one
    /// contig and its pairs across contigs without a form, before its tail; among the molecules
    /// carried there, by lower contig, lower position, far position and the rest.
    ///
    /// # Errors
    ///
    /// Returns an error if the template's first primary record's aux data cannot be read.
    pub(crate) fn carried_key(
        &self,
        template: &Template,
        tc: &TemplateCoordinateTag,
    ) -> io::Result<TailKey> {
        let mut record = Self::first_primary(template).as_ref().to_vec();
        update_tc(&mut record, &tc.to_carried_values())?;
        let key = self.record_key(&record);
        Ok((key.primary, key.secondary, key.cb_hash))
    }

    fn first_primary(template: &Template) -> &RawRecord {
        template.primary_reads().next().unwrap_or(&template.records()[0])
    }

    fn full_key(&self, template: &Template) -> TemplateKey {
        self.record_key(Self::first_primary(template).as_ref())
    }

    fn record_key(&self, record: &[u8]) -> TemplateKey {
        extract_template_key_inline(
            record,
            &self.lib_lookup,
            Some(Self::CELL_TAG),
            &self.cb_hasher,
            self.layout,
        )
    }
}

/// Whether `template` is a half-mapped template the sort placed at the head of its contig: one
/// stamped with the "first" `tc` (`fgumi zipper`'s default). One without it (unstamped input)
/// sorts after the contig's pairs and is not joined.
pub(crate) fn is_first_form(template: &Template) -> bool {
    is_half_mapped(template) && mapped_tc(template).is_some_and(|tc| tc.is_first())
}

/// Whether a primary record of `template` carries the "first" form of `tc`, which `fgumi zipper`
/// stamps on a half-mapped template to sort it at the head of its contig: true of every template
/// [`is_first_form`] is true of, and also of a lone read whose mate record was removed after
/// stamping, mapped or not (with `--allow-unmapped` or `--include-unmapped`, an unmapped one is
/// kept), which still sorts at the head.
fn has_first_stamp(template: &Template) -> bool {
    template.primary_reads().any(|read| {
        TemplateCoordinateTag::from_aux_data(fgumi_raw_bam::aux_data_slice(read))
            .is_some_and(|tc| tc.is_first())
    })
}

/// Whether `template` is a lone mate (its other primary is missing) that still carries the
/// "first" `tc` ([`has_first_stamp`]), as when its unmapped primary was removed after stamping,
/// or its mapped one (the unmapped read then kept by `--allow-unmapped` or `--include-unmapped`).
/// It sorts at the head of its contig but is not a copy to match: both joins write it at its end
/// ([`HeldBlock::settle_lone_mate`](super::block::HeldBlock::settle_lone_mate)).
pub(crate) fn is_lone_mate_keyed_first(template: &Template) -> bool {
    is_lone_mate(template) && has_first_stamp(template)
}

/// Whether `template`, a pair whose mates map to two contigs, is one the sort placed at the head
/// of its lower contig, after the half-mapped templates there and before the pairs on one contig:
/// one stamped with the "cross-first" `tc` (`fgumi zipper`'s default).
pub(crate) fn is_cross_first_form(template: &Template) -> bool {
    cross_contig_tc(template).is_some_and(|tc| tc.is_cross_first())
}

/// The `tc` of a pair across contigs, from its first primary, if it is in the "cross-first" or
/// "carried" form; the sort reads no other form on such a pair.
pub(crate) fn cross_contig_tc(template: &Template) -> Option<TemplateCoordinateTag> {
    let read = template.primary_reads().next()?;
    TemplateCoordinateTag::from_aux_data(fgumi_raw_bam::aux_data_slice(read))
        .filter(|tc| tc.is_cross_first() || tc.is_carried())
}

/// Whether `templates`, a group keyed `key`, is a group of pairs across contigs that an earlier
/// `group` join carried to their far contig (their `tc` in the "carried" form): on input, block 4
/// of that contig.
pub(crate) fn is_carried_group(key: &GroupKey, templates: &[Template]) -> bool {
    key.has_mate_position()
        && key.ref_id2 != key.ref_id1
        && templates.iter().any(|t| cross_contig_tc(t).is_some_and(|tc| tc.is_carried()))
}

/// Sets `tc` on every record of `template`, a pair across contigs, to the "cross-first" form of
/// its two ends, from `key`, the key of its group, as `fgumi zipper` stamps it.
#[cfg(test)]
pub(crate) fn set_cross_first_tc(template: &mut Template, key: &GroupKey) -> io::Result<()> {
    set_tc(
        template,
        &TemplateCoordinateTag::cross_first(
            (key.ref_id1, key.pos1, key.strand1 != 0),
            (key.ref_id2, key.pos2, key.strand2 != 0),
        ),
    )
}

/// Whether `template` is a half-mapped template already resolved by an earlier join: its mapped
/// read carries the one-primary (`i32::MAX`) form of `tc`, which only the half-mapped joins write
/// on a primary: `group`'s on the templates it held that joined nothing (leftovers), `dedup`'s on
/// the templates it held (so a second `dedup` run does not match them again), and both on every
/// lone mate that kept the "first" `tc`, wherever it sits
/// ([`HeldBlock::settle_lone_mate`](super::block::HeldBlock::settle_lone_mate)). A late template
/// is written without it ([`set_unstamped_tc`]). It is passed through where it is, not counted
/// late.
///
/// It is true of such a lone mate too, which no join matched: a caller that must tell a copy an
/// earlier join resolved from the templates deduplicated again with the fragments at their end
/// excludes lone mates (as `dedup`'s `is_resolved_copy` does).
pub(crate) fn is_resolved_by_earlier_join(template: &Template) -> bool {
    is_half_mapped(template)
        && mapped_tc(template).is_some_and(|tc| tc.has_one_primary() && !tc.is_first())
}

/// The `tc` of a half-mapped template's mapped read, if it has one in a form fgumi writes on a
/// half-mapped primary (see [`TemplateCoordinateTag::from_half_mapped_aux`]); the sort reads no
/// other.
pub(crate) fn mapped_tc(template: &Template) -> Option<TemplateCoordinateTag> {
    let read = template.primary_reads().find(|read| !read.is_unmapped())?;
    TemplateCoordinateTag::from_half_mapped_aux(fgumi_raw_bam::aux_data_slice(read))
}

/// Whether `record` carries a `tc` tag.
pub(crate) fn has_tc(record: &RawRecord) -> bool {
    fgumi_raw_bam::read_tc_template_coordinate(fgumi_raw_bam::aux_data_slice(record)).is_some()
}

/// Sets `tc` on every record of `template` to the one-primary (`i32::MAX`) form of its end,
/// from `key`, the key of a group keyed by that end.
pub(crate) fn set_one_primary_tc(template: &mut Template, key: &GroupKey) -> io::Result<()> {
    set_tc(template, &TemplateCoordinateTag::one_primary((key.ref_id1, key.pos1, key.strand1 != 0)))
}

/// Writes `template`, a half-mapped template, as `fgumi zipper --no-half-mapped-join` writes one:
/// no `tc` on its primary records, and the one-primary (`i32::MAX`) form of its end, from `key`,
/// on its secondary and supplementary records, so they sort with the primaries. The primaries
/// sort at their mapped end with or without that form, so the template's place is unchanged.
pub(crate) fn set_unstamped_tc(template: &mut Template, key: &GroupKey) -> io::Result<()> {
    set_one_primary_tc(template, key)?;
    for record in template.records_mut() {
        if !record.is_secondary() && !record.is_supplementary() {
            fgumi_raw_bam::remove_tag(record.as_mut_vec(), SamTag::TC);
        }
    }
    Ok(())
}

/// Sets `tc` on every record of `template` (secondary and supplementary records included), a
/// molecule across contigs whose two ends are those of `key`, the key of its group, to the
/// "carried" form of its coordinate, which sorts it on its far contig; with `joined`, a copy
/// joined to it, to that form with the "joined" marker too.
pub(crate) fn set_carried_tc(
    template: &mut Template,
    key: &GroupKey,
    joined: bool,
) -> io::Result<()> {
    let mut values = pair_tc(key).to_carried_values();
    if joined {
        values[5] |= TemplateCoordinateTag::JOINED;
    }
    set_tc_values(template, &values)
}

/// The plain coordinate of the two ends of `key`, the key of a group of pairs.
pub(crate) fn pair_tc(key: &GroupKey) -> TemplateCoordinateTag {
    TemplateCoordinateTag::from_primaries(
        (key.ref_id1, key.pos1, key.strand1 != 0),
        (key.ref_id2, key.pos2, key.strand2 != 0),
    )
}

/// Sets `tc` on every record of `template` (secondary and supplementary records included).
pub(crate) fn set_tc(template: &mut Template, tc: &TemplateCoordinateTag) -> io::Result<()> {
    set_tc_values(template, &tc.to_values())
}

/// Sets `tc` on every record of `template` (secondary and supplementary records included) to the
/// "joined" form of `tc`, the coordinate of the molecule it joined (see
/// [`TemplateCoordinateTag::to_joined_values`]).
pub(crate) fn set_joined_tc(template: &mut Template, tc: &TemplateCoordinateTag) -> io::Result<()> {
    set_tc_values(template, &tc.to_joined_values())
}

/// Sets `tc` on every record of `template` to the six `values`.
///
/// A record whose aux data cannot be read fails the run rather than keeping its old `tc`, which
/// would place it elsewhere in the output.
fn set_tc_values(template: &mut Template, values: &[i32; 6]) -> io::Result<()> {
    for record in template.records_mut() {
        update_tc(record.as_mut_vec(), values)?;
    }
    Ok(())
}

/// Sets the `tc` of `record` to `values`, naming the read in the error if its aux data cannot be
/// read.
fn update_tc(record: &mut Vec<u8>, values: &[i32; 6]) -> io::Result<()> {
    fgumi_raw_bam::update_i32_array_tag(record, SamTag::TC, values).map_err(|e| {
        io::Error::new(
            e.kind(),
            format!("read '{}': {e}", String::from_utf8_lossy(fgumi_raw_bam::read_name(record))),
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::half_mapped::tests::cross_pair_template;
    use fgumi_umi::MoleculeId;

    use fgumi_sort::TemplateKeyForm;
    use rstest::rstest;

    /// The layouts the sort packs keys in.
    const LAYOUTS: [TidLayout; 2] = [TidLayout::Narrow, TidLayout::Wide];

    /// Molecules across contigs `(lower contig, lower 5' end, far 5' end)`, all with far contig 5.
    const ON_FAR_5: [(i32, i32, i32); 6] =
        [(0, 900, 100), (0, 100, 900), (0, 100, 50), (2, 50, 50), (2, 50, 7_000), (4, 1, 1)];

    fn template((lower_tid, lower, far_tid, far): (i32, i32, i32, i32)) -> Template {
        cross_pair_template("p", "AAAA", MoleculeId::Single(0), (lower_tid, lower), (far_tid, far))
    }

    /// A record whose aux data cannot be read (here a `tc` whose count runs past the record's
    /// end) fails the stamp, naming the read, and is left as it was rather than keeping a `tc`
    /// that would place it elsewhere.
    #[test]
    fn stamping_a_record_with_unreadable_aux_data_fails() {
        let mut template = template((0, 100, 5, 50));
        let record = template.records_mut()[0].as_mut_vec();
        record.extend_from_slice(b"tcBi\x06\x00\x00\x00");
        let before = template.records()[0].as_ref().to_vec();
        let error = set_tc(&mut template, &TemplateCoordinateTag::one_primary((0, 100, false)))
            .expect_err("an unreadable record must not be stamped");
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(error.to_string().contains("read 'p'"), "{error}");
        assert_eq!(template.records()[0].as_ref(), before.as_slice());
    }

    /// [`set_unstamped_tc`] removes a `tc` from the primary records of a half-mapped template and
    /// gives each secondary and supplementary record the one-primary form of the key's end,
    /// whatever `tc` they had (on every record): a two-primary one fgumi does not read on a
    /// half-mapped primary (`fgumi clip` leaves the pair's own), zipper 0.9.0's one-primary form
    /// (the mapped end in both slots), or none.
    #[rstest]
    #[case::two_primary(Some([0, 501, 0, 0, 720, 1]))]
    #[case::equal_slots(Some([0, 501, 0, 0, 501, 0]))]
    #[case::none(None)]
    fn an_unstamped_template_keeps_tc_on_its_secondary_and_supplementary_records_only(
        #[case] stale: Option<[i32; 6]>,
    ) {
        use crate::half_mapped::tests::read_on;
        use fgumi_raw_bam::flags::{
            FIRST_SEGMENT, LAST_SEGMENT, MATE_UNMAPPED, PAIRED, SECONDARY, SUPPLEMENTARY, UNMAPPED,
        };
        let at = (0, 500);
        let mapped = PAIRED | FIRST_SEGMENT | MATE_UNMAPPED;
        let mut template = Template::from_records(vec![
            read_on("t", mapped, at, at, Some("AAAA-CCCC")),
            read_on("t", PAIRED | LAST_SEGMENT | UNMAPPED, at, at, Some("AAAA-CCCC")),
            read_on("t", mapped | SECONDARY, (0, 900), at, Some("AAAA-CCCC")),
            read_on("t", mapped | SUPPLEMENTARY, (0, 700), at, Some("AAAA-CCCC")),
        ])
        .unwrap();
        if let Some(stale) = stale {
            set_tc_values(&mut template, &stale).unwrap();
        }
        let key = GroupKey::single(0, 501, 0, 0, 0, 0);
        set_unstamped_tc(&mut template, &key).unwrap();
        let tcs: Vec<(bool, Option<TemplateCoordinateTag>)> = template
            .records()
            .iter()
            .map(|record| {
                let tc =
                    TemplateCoordinateTag::from_aux_data(fgumi_raw_bam::aux_data_slice(record));
                (record.is_secondary() || record.is_supplementary(), tc)
            })
            .collect();
        let one_primary = TemplateCoordinateTag::one_primary((0, 501, false));
        assert_eq!(
            tcs,
            vec![
                (false, None),
                (false, None),
                (true, Some(one_primary)),
                (true, Some(one_primary))
            ]
        );
    }

    fn order(keys: &[TailKey]) -> Vec<usize> {
        let mut order: Vec<usize> = (0..keys.len()).collect();
        order.sort_by_key(|&i| keys[i]);
        order
    }

    /// The [`TailKey`] of a template keyed by `fgumi sort` in `layout` with `form`, from its two
    /// ends (1-based) and no library or cell.
    fn sort_key(
        layout: TidLayout,
        form: TemplateKeyForm,
        (tid1, pos1, neg1): (i32, i32, bool),
        (tid2, pos2, neg2): (i32, i32, bool),
    ) -> TailKey {
        let key = TemplateKey::with_form(
            form,
            layout,
            tid1,
            pos1 - 1,
            neg1,
            tid2,
            if tid2 == i32::MAX { pos2 } else { pos2 - 1 },
            neg2,
            0,
            0,
            (0, false),
            0,
            false,
        );
        (key.primary, key.secondary, key.cb_hash)
    }

    /// Among molecules carried to one far contig, the "carried" key orders them by lower contig,
    /// lower position, then far position, in either layout.
    #[rstest]
    fn carried_keys_order_one_far_contig_by_their_lower_end(
        #[values(LAYOUTS[0], LAYOUTS[1])] layout: TidLayout,
    ) {
        let tail_order = TailOrder::with_layout(&Header::default(), layout);
        let keys: Vec<TailKey> = ON_FAR_5
            .iter()
            .map(|&(tid, lower, far)| {
                let tc = TemplateCoordinateTag::from_primaries((tid, lower, false), (5, far, true));
                tail_order.carried_key(&template((tid, lower, 5, far)), &tc).unwrap()
            })
            .collect();
        assert_eq!(order(&keys), [2, 1, 0, 3, 4, 5]);
    }

    /// On its far contig, a carried molecule sorts after the contig's pairs on one contig and its
    /// pairs across contigs without a form (whatever their far contig), and before its tail and
    /// the next contig; in either layout.
    #[rstest]
    fn a_carried_key_sorts_after_the_far_contigs_pairs_and_before_its_tail(
        #[values(LAYOUTS[0], LAYOUTS[1])] layout: TidLayout,
    ) {
        let tail_order = TailOrder::with_layout(&Header::default(), layout);
        let tc = TemplateCoordinateTag::from_primaries((0, 100, false), (5, 50, true));
        let carried = tail_order.carried_key(&template((0, 100, 5, 50)), &tc).unwrap();
        let plain = TemplateKeyForm::Plain;
        let before = [
            sort_key(layout, plain, (5, 9_000, false), (5, 9_500, true)),
            sort_key(layout, plain, (5, 9_000, false), (9, 10, true)),
            sort_key(layout, plain, (5, 9_000, false), (6, 10, true)),
        ];
        let after = [
            sort_key(layout, plain, (5, 1, false), (i32::MAX, i32::MAX, false)),
            sort_key(layout, plain, (6, 1, false), (6, 2, true)),
            sort_key(layout, TemplateKeyForm::First, (6, 1, false), (-1, 0, false)),
        ];
        for key in before {
            assert!(key < carried, "{key:?} vs {carried:?}");
        }
        for key in after {
            assert!(carried < key, "{key:?} vs {carried:?}");
        }
    }
}

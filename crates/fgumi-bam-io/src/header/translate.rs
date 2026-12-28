//! Immutable raw BAM tag translation with caller-owned diagnostics and counters.
//!
//! Translation never logs; callers decide how to identify inputs and report warnings.

use std::collections::{HashMap, HashSet};
use std::ops::Range;

use bstr::{BStr, BString};
use fgumi_raw_bam::SamTag;

use super::reconcile::InputIdRenames;

/// A read tag that names no record in its own input's header.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct UndeclaredTag {
    /// Zero-based input index.
    pub input: usize,
    /// The read's RG or PG tag.
    pub tag: SamTag,
    /// The undeclared value, left unchanged on the read.
    pub value: BString,
    /// Whether the value is an output ID minted for a renamed record.
    pub fresh_id_collision: bool,
}

/// Diagnostic counts independent of immutable translation state.
#[derive(Debug, Default)]
pub struct TagTranslationCounts {
    /// Undeclared tag values, counted per `(input, tag)`.
    pub undeclared: HashMap<(usize, SamTag), u64>,
    /// Undeclared values equal to a minted output ID, per `(input, tag)`.
    pub fresh_id_collisions: HashMap<(usize, SamTag), u64>,
}

impl TagTranslationCounts {
    /// Counts a report, returning whether this is the first undeclared value and
    /// first fresh-ID collision, respectively, for this input and tag.
    pub fn observe(&mut self, report: &UndeclaredTag) -> (bool, bool) {
        let key = (report.input, report.tag);
        let first_collision = if report.fresh_id_collision {
            let count = self.fresh_id_collisions.entry(key).or_default();
            *count += 1;
            *count == 1
        } else {
            false
        };
        let count = self.undeclared.entry(key).or_default();
        *count += 1;
        (*count == 1, first_collision)
    }
}

/// Shared, immutable translation for raw BAM record RG/PG tags.
///
/// Like merge's historical fast path, when *all* inputs have empty translations,
/// records pass through untouched without checking undeclared tags. Otherwise all
/// inputs are checked, including those whose own translation is empty. Callers that
/// transcode only renamed inputs can skip [`Self::rewrite`] and [`Self::translate`] for other inputs.
#[derive(Debug)]
pub struct TagTranslation {
    input_renames: Vec<InputIdRenames>,
    any_renames: bool,
    fresh_read_group_ids: HashSet<BString>,
    fresh_program_ids: HashSet<BString>,
}

impl TagTranslation {
    /// Builds translation state once, without paths, logging, or counters.
    #[must_use]
    pub fn new(input_renames: Vec<InputIdRenames>) -> Self {
        let any_renames = input_renames.iter().any(|renames| !renames.is_empty());
        let fresh_read_group_ids = input_renames
            .iter()
            .flat_map(|renames| renames.read_groups.values().cloned())
            .collect();
        let fresh_program_ids =
            input_renames.iter().flat_map(|renames| renames.programs.values().cloned()).collect();
        Self { input_renames, any_renames, fresh_read_group_ids, fresh_program_ids }
    }

    /// Whether every input passes through without tag inspection or rewriting.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        !self.any_renames
    }

    /// `record` with its RG/PG strings renamed, borrowing every byte rather than
    /// editing in place: for a caller that copies the record elsewhere anyway.
    /// Same preconditions, reports and resulting bytes as [`Self::rewrite`].
    ///
    /// # Panics
    /// Panics if `input` is out of bounds when any input has renames.
    pub fn translate<'a, F>(
        &'a self,
        input: usize,
        record: &'a [u8],
        report: F,
    ) -> TranslatedRecord<'a>
    where
        F: FnMut(UndeclaredTag),
    {
        let mut edits: [Option<(Range<usize>, &'a [u8])>; 2] = [None, None];
        self.for_each_rename(input, record, report, |tag, value, renamed| {
            // `value` borrows from `record`, so this is its offset there.
            let start = value.as_ptr().addr() - record.as_ptr().addr();
            edits[usize::from(tag == SamTag::PG)] = Some((start..start + value.len(), renamed));
        });
        // Aux tags may come in either order.
        if let [Some((rg, _)), Some((pg, _))] = &edits
            && pg.start < rg.start
        {
            edits.swap(0, 1);
        }
        let mut segments: [&'a [u8]; 5] = [&[]; 5];
        let mut copied = 0;
        for (i, (range, renamed)) in edits.into_iter().flatten().enumerate() {
            segments[2 * i] = &record[copied..range.start];
            segments[2 * i + 1] = renamed;
            copied = range.end;
        }
        segments[4] = &record[copied..];
        TranslatedRecord { segments }
    }

    /// Rewrites RG/PG strings, reporting undeclared values without changing them.
    ///
    /// `record` must be a valid unframed raw BAM body with well-formed auxiliary
    /// fields. Callers accepting untrusted bytes must validate the fixed and variable
    /// field layout and auxiliary encoding before mutation; this helper does not
    /// validate records. `report` receives at most one event per tag, in RG then PG
    /// order; it owns any counting or warning policy.
    ///
    /// # Panics
    /// Panics if `input` is out of bounds when any input has renames.
    pub fn rewrite<F>(&self, input: usize, record: &mut Vec<u8>, report: F)
    where
        F: FnMut(UndeclaredTag),
    {
        let mut renames: [Option<&BString>; 2] = [None, None];
        self.for_each_rename(input, record, report, |tag, _, renamed| {
            renames[usize::from(tag == SamTag::PG)] = Some(renamed);
        });
        for (tag, renamed) in [SamTag::RG, SamTag::PG].into_iter().zip(renames) {
            if let Some(renamed) = renamed {
                fgumi_raw_bam::update_string_tag(record, tag, renamed);
            }
        }
    }

    /// Calls `rename` with the tag, current value and new ID of each of
    /// `record`'s RG and PG (in that order) that is renamed, and `report` with
    /// each that `input`'s header does not declare.
    fn for_each_rename<'t, 'r, F, R>(
        &'t self,
        input: usize,
        record: &'r [u8],
        mut report: F,
        mut rename: R,
    ) where
        F: FnMut(UndeclaredTag),
        R: FnMut(SamTag, &'r [u8], &'t BString),
    {
        if !self.any_renames {
            return;
        }
        let renames = &self.input_renames[input];
        let aux = fgumi_raw_bam::aux_data_slice(record);
        for (tag, ids, declared, fresh) in [
            (
                SamTag::RG,
                &renames.read_groups,
                &renames.declared_read_groups,
                &self.fresh_read_group_ids,
            ),
            (SamTag::PG, &renames.programs, &renames.declared_programs, &self.fresh_program_ids),
        ] {
            let Some(bytes) = fgumi_raw_bam::find_string_tag(aux, tag) else { continue };
            let value = BStr::new(bytes);
            if let Some(renamed) = ids.get(value) {
                rename(tag, bytes, renamed);
            } else if !declared.contains(value) {
                report(UndeclaredTag {
                    input,
                    tag,
                    value: BString::from(value),
                    fresh_id_collision: fresh.contains(value),
                });
            }
        }
    }
}

/// A raw BAM record body with its tags renamed, as the byte runs that make it
/// up: kept record bytes and new IDs (see [`TagTranslation::translate`]).
#[derive(Clone, Copy, Debug)]
pub struct TranslatedRecord<'a> {
    segments: [&'a [u8]; 5],
}

impl<'a> TranslatedRecord<'a> {
    /// The record body's length in bytes.
    #[must_use]
    pub fn byte_len(&self) -> usize {
        self.segments.iter().map(|segment| segment.len()).sum()
    }

    /// The byte runs whose concatenation is the record body; some may be empty.
    pub fn segments(&self) -> impl Iterator<Item = &'a [u8]> {
        self.segments.into_iter()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fgumi_raw_bam::{SamBuilder, aux_data_slice, find_string_tag};

    /// What `translate` makes of `record`, checked against `rewrite`: the same
    /// bytes, length and reports.
    fn translated(
        translation: &TagTranslation,
        input: usize,
        record: &[u8],
    ) -> (Vec<u8>, Vec<UndeclaredTag>) {
        let mut reports = Vec::new();
        let out = translation.translate(input, record, |report| reports.push(report));
        let bytes = out.segments().collect::<Vec<_>>().concat();
        assert_eq!(out.byte_len(), bytes.len());
        let (mut rewritten, mut rewrite_reports) = (record.to_vec(), Vec::new());
        translation.rewrite(input, &mut rewritten, |report| rewrite_reports.push(report));
        assert_eq!((&bytes, &reports), (&rewritten, &rewrite_reports));
        (bytes, reports)
    }

    /// An RG or PG that is not a string holds no ID: it is neither renamed nor
    /// reported, and a string tag after it is still found.
    #[rstest::rstest]
    fn translate_leaves_tags_that_are_not_strings(input_renames: Vec<InputIdRenames>) {
        let build = |program: &[u8]| {
            SamBuilder::new()
                .add_int_tag(SamTag::RG, 65)
                .add_string_tag(SamTag::PG, program)
                .build()
                .into_inner()
        };
        let translation = TagTranslation::new(input_renames);
        assert_eq!(translated(&translation, 1, &build(b"P")), (build(b"P.1"), Vec::new()));
    }

    /// `translate` splices at the right place wherever the tags sit, including
    /// last, reversed or absent.
    #[rstest::rstest]
    #[case::rg_then_pg(&[(SamTag::RG, "A"), (SamTag::RX, "ACGT"), (SamTag::PG, "P")], "RG:A.1 RX:ACGT PG:P.1")]
    #[case::pg_then_rg(&[(SamTag::PG, "P"), (SamTag::RX, "ACGT"), (SamTag::RG, "A")], "PG:P.1 RX:ACGT RG:A.1")]
    #[case::adjacent_and_last(&[(SamTag::RX, "A"), (SamTag::PG, "P"), (SamTag::RG, "A")], "RX:A PG:P.1 RG:A.1")]
    #[case::rg_only(&[(SamTag::RG, "A")], "RG:A.1")]
    #[case::pg_only(&[(SamTag::RX, "P"), (SamTag::PG, "P")], "RX:P PG:P.1")]
    #[case::neither(&[(SamTag::RX, "A")], "RX:A")]
    #[case::undeclared_rg(&[(SamTag::RG, "B"), (SamTag::PG, "P")], "RG:B PG:P.1")]
    #[case::no_tags(&[], "")]
    fn translate_renames_tags_in_any_position(
        input_renames: Vec<InputIdRenames>,
        #[case] tags: &[(SamTag, &str)],
        #[case] expected: &str,
    ) {
        let mut builder = SamBuilder::new();
        for (tag, value) in tags {
            builder.add_string_tag(*tag, value.as_bytes());
        }
        let record = builder.build().into_inner();
        let (bytes, _) = translated(&TagTranslation::new(input_renames), 1, &record);
        let aux: Vec<String> = fgumi_raw_bam::RawTagsView::new(aux_data_slice(&bytes))
            .iter()
            .map(|entry| {
                let value = entry.value_bytes.strip_suffix(&[0]).expect("a Z tag");
                format!("{}:{}", entry.tag.escape_ascii(), value.escape_ascii())
            })
            .collect();
        assert_eq!(aux.join(" "), expected);
    }

    #[rstest::fixture]
    fn input_renames() -> Vec<InputIdRenames> {
        vec![
            InputIdRenames {
                declared_read_groups: HashSet::from([BString::from("A")]),
                declared_programs: HashSet::from([BString::from("P")]),
                ..InputIdRenames::default()
            },
            InputIdRenames {
                read_groups: HashMap::from([(BString::from("A"), BString::from("A.1"))]),
                programs: HashMap::from([(BString::from("P"), BString::from("P.1"))]),
                declared_read_groups: HashSet::from([BString::from("A")]),
                declared_programs: HashSet::from([BString::from("P")]),
            },
        ]
    }

    #[rstest::rstest]
    #[case::rg_other_inputs_fresh_id(0, SamTag::RG, b"A.1", true)]
    #[case::pg_other_inputs_fresh_id(0, SamTag::PG, b"P.1", true)]
    #[case::rg_own_fresh_id(1, SamTag::RG, b"A.1", true)]
    #[case::pg_own_fresh_id(1, SamTag::PG, b"P.1", true)]
    #[case::rg_unrelated(0, SamTag::RG, b"B", false)]
    #[case::pg_unrelated(0, SamTag::PG, b"Q", false)]
    fn translation_reports_undeclared(
        input_renames: Vec<InputIdRenames>,
        #[case] input: usize,
        #[case] tag: SamTag,
        #[case] value: &[u8],
        #[case] collision: bool,
    ) {
        let translation = TagTranslation::new(input_renames);
        let mut record = SamBuilder::new().add_string_tag(tag, value).build().into_inner();
        let original = record.clone();
        let mut reports = Vec::new();
        translation.rewrite(input, &mut record, |report| reports.push(report));
        assert_eq!(record, original);
        assert_eq!(translated(&translation, input, &original), (original, reports.clone()));
        assert_eq!(
            reports,
            vec![UndeclaredTag { input, tag, value: value.into(), fresh_id_collision: collision }]
        );
    }

    #[rstest::rstest]
    #[case::both_grow("A", "A.100", "P", "P.100")]
    #[case::both_shrink("long-group", "A", "long-program", "P")]
    #[case::mixed_lengths("A", "long-group", "long-program", "P")]
    #[case::same_length("A", "B", "P", "Q")]
    fn translation_rewrites_both_tags(
        #[case] from_rg: &str,
        #[case] to_rg: &str,
        #[case] from_pg: &str,
        #[case] to_pg: &str,
    ) {
        let translation = TagTranslation::new(vec![InputIdRenames {
            read_groups: HashMap::from([(from_rg.into(), to_rg.into())]),
            programs: HashMap::from([(from_pg.into(), to_pg.into())]),
            declared_read_groups: HashSet::from([from_rg.into()]),
            declared_programs: HashSet::from([from_pg.into()]),
        }]);
        let mut record = SamBuilder::new()
            .add_string_tag(SamTag::RG, from_rg.as_bytes())
            .add_string_tag(SamTag::RX, b"ACGT")
            .add_string_tag(SamTag::PG, from_pg.as_bytes())
            .build()
            .into_inner();
        let (bytes, reports) = translated(&translation, 0, &record);
        assert!(reports.is_empty(), "{reports:?}");
        translation.rewrite(0, &mut record, |_| panic!("declared IDs must not report"));
        assert_eq!(bytes, record);
        let aux = aux_data_slice(&record);
        assert_eq!(find_string_tag(aux, SamTag::RG), Some(to_rg.as_bytes()));
        assert_eq!(find_string_tag(aux, SamTag::PG), Some(to_pg.as_bytes()));
        assert_eq!(find_string_tag(aux, SamTag::RX), Some(b"ACGT".as_slice()));
    }

    #[rstest::rstest]
    #[case::declared_tags(false)]
    #[case::absent_tags(true)]
    fn translation_leaves_unrenamed_input_untouched(
        input_renames: Vec<InputIdRenames>,
        #[case] absent: bool,
    ) {
        let translation = TagTranslation::new(input_renames);
        let mut builder = SamBuilder::new();
        if !absent {
            builder.add_string_tag(SamTag::RG, b"A").add_string_tag(SamTag::PG, b"P");
        }
        let mut record = builder.build().into_inner();
        let original = record.clone();
        translation.rewrite(0, &mut record, |_| panic!("no undeclared tags"));
        assert_eq!(record, original);
    }

    #[test]
    fn translation_without_any_renames_does_not_report_undeclared() {
        let translation = TagTranslation::new(vec![InputIdRenames::default()]);
        let mut record =
            SamBuilder::new().add_string_tag(SamTag::PG, b"fgumi").build().into_inner();
        let original = record.clone();
        translation.rewrite(0, &mut record, |_| panic!("fast path must not inspect tags"));
        assert_eq!(record, original);
    }

    #[rstest::rstest]
    #[case::first_undeclared(false, 0, 0, (true, false), 1, 0)]
    #[case::repeat_undeclared(false, 1, 0, (false, false), 2, 0)]
    #[case::first_collision(true, 0, 0, (true, true), 1, 1)]
    #[case::first_collision_after_undeclared(true, 1, 0, (false, true), 2, 1)]
    #[case::repeat_collision(true, 1, 1, (false, false), 2, 2)]
    fn translation_counts_first_occurrences(
        #[case] collision: bool,
        #[case] before_undeclared: u64,
        #[case] before_collision: u64,
        #[case] firsts: (bool, bool),
        #[case] after_undeclared: u64,
        #[case] after_collision: u64,
    ) {
        let key = (1, SamTag::RG);
        let mut counts = TagTranslationCounts::default();
        if before_undeclared > 0 {
            counts.undeclared.insert(key, before_undeclared);
        }
        if before_collision > 0 {
            counts.fresh_id_collisions.insert(key, before_collision);
        }
        let report = UndeclaredTag {
            input: 1,
            tag: SamTag::RG,
            value: "A.1".into(),
            fresh_id_collision: collision,
        };
        assert_eq!(counts.observe(&report), firsts);
        assert_eq!(counts.undeclared.get(&key), Some(&after_undeclared));
        assert_eq!(
            counts.fresh_id_collisions.get(&key).copied().unwrap_or_default(),
            after_collision
        );
        assert!(!counts.undeclared.contains_key(&(0, SamTag::RG)));
        assert!(!counts.undeclared.contains_key(&(1, SamTag::PG)));
    }
}

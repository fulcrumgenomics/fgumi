//! Immutable raw BAM tag translation with caller-owned diagnostics and counters.
//!
//! Translation never logs; callers decide how to identify inputs and report warnings.

use std::collections::{HashMap, HashSet};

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
/// transcode only renamed inputs can skip [`Self::rewrite`] for other inputs.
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
    pub fn rewrite<F>(&self, input: usize, record: &mut Vec<u8>, mut report: F)
    where
        F: FnMut(UndeclaredTag),
    {
        if !self.any_renames {
            return;
        }
        let renames = &self.input_renames[input];
        for (tag, ids, declared, fresh) in [
            (
                SamTag::RG,
                &renames.read_groups,
                &renames.declared_read_groups,
                &self.fresh_read_group_ids,
            ),
            (SamTag::PG, &renames.programs, &renames.declared_programs, &self.fresh_program_ids),
        ] {
            let aux = fgumi_raw_bam::aux_data_slice(record);
            let Some(value) = fgumi_raw_bam::find_string_tag(aux, tag) else { continue };
            let value = BStr::new(value);
            if let Some(renamed) = ids.get(value) {
                fgumi_raw_bam::update_string_tag(record, tag, renamed);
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

#[cfg(test)]
mod tests {
    use super::*;
    use fgumi_raw_bam::{SamBuilder, aux_data_slice, find_string_tag};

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
        translation.rewrite(0, &mut record, |_| panic!("declared IDs must not report"));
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

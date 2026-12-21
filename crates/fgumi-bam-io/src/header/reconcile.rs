//! Pure reconciliation of parsed SAM headers.

use std::collections::{HashMap, HashSet};

use anyhow::{Result, bail};
use bstr::BString;
use noodles::sam::Header;
use noodles::sam::header::record::value::Map;
use noodles::sam::header::record::value::map::program::tag as program_tag;
use noodles::sam::header::record::value::map::read_group::tag as read_group_tag;
use noodles::sam::header::record::value::map::{Program, ReadGroup};

use super::{suffixed_id, with_renamed_reference};

/// How colliding program records are compared after translating their references.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum ProgramCollisions {
    /// Combine only identical records; rename any differing record.
    #[default]
    Rename,
    /// Combine records that differ only in their command line, keeping the first.
    CombineIgnoringCommandLine,
}

/// Fields required to match in an input's ordered sequence dictionary.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum DictionaryValidation {
    /// Compare sequence names and order (the historical merge policy).
    NamesOnly,
    /// Also compare sequence lengths.
    NamesAndLengths,
}

/// The reconciled header and each input's translation, in input order.
#[derive(Debug)]
pub struct ReconciledHeader {
    /// First input's header metadata, with reconciled read groups and programs.
    pub header: Header,
    /// One translation per input, including its declared IDs.
    pub input_renames: Vec<InputIdRenames>,
    /// Program IDs combined despite differing command lines, in first-combination order.
    pub combined_program_ids: Vec<BString>,
}

/// One input's renamed IDs and the IDs its own header declares.
///
/// These are immutable translation data: no counters, logging, or record state.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct InputIdRenames {
    /// Only read group IDs that changed, mapped to their output IDs.
    pub read_groups: HashMap<BString, BString>,
    /// Only program IDs that changed, mapped to their output IDs.
    pub programs: HashMap<BString, BString>,
    /// Read group IDs declared in this input's header.
    pub declared_read_groups: HashSet<BString>,
    /// Program IDs declared in this input's header.
    pub declared_programs: HashSet<BString>,
}

impl InputIdRenames {
    /// Whether this input's records need no ID rewriting.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.read_groups.is_empty() && self.programs.is_empty()
    }
}

/// Validates an input's dictionary against the first input's dictionary.
///
/// `input_index` is zero-based; diagnostics use one-based input and sequence numbers.
/// This is separate from reconciliation so callers can validate and discard large
/// dictionaries before passing slim headers to [`reconcile_headers`].
///
/// # Errors
/// Returns the input index and first mismatching sequence (or count mismatch).
pub fn validate_dictionary(
    first: &Header,
    other: &Header,
    input_index: usize,
    validation: DictionaryValidation,
) -> Result<()> {
    let first_refs = first.reference_sequences();
    let other_refs = other.reference_sequences();
    for (sequence_index, ((name1, seq1), (name2, seq2))) in
        first_refs.iter().zip(other_refs.iter()).enumerate()
    {
        if name1 != name2 {
            bail!(
                "Reference sequence mismatch at input {}, sequence {}: expected '{}', found '{}'",
                input_index + 1,
                sequence_index + 1,
                String::from_utf8_lossy(name1),
                String::from_utf8_lossy(name2),
            );
        }
        if validation == DictionaryValidation::NamesAndLengths && seq1.length() != seq2.length() {
            bail!(
                "Reference sequence length mismatch at input {}, sequence {} ('{}'): expected {}, found {}",
                input_index + 1,
                sequence_index + 1,
                String::from_utf8_lossy(name1),
                seq1.length(),
                seq2.length(),
            );
        }
    }
    let sequence_index = first_refs.len().min(other_refs.len());
    if first_refs.len() != other_refs.len()
        && let Some((name, _)) =
            first_refs.get_index(sequence_index).or_else(|| other_refs.get_index(sequence_index))
    {
        bail!(
            "Reference sequence count mismatch at input {}, sequence {} ('{}'): expected {} references, found {}",
            input_index + 1,
            sequence_index + 1,
            String::from_utf8_lossy(name),
            first_refs.len(),
            other_refs.len(),
        );
    }
    Ok(())
}

/// Reconciles read groups and programs from parsed headers in input order.
///
/// Preserves the first header (including its dictionary, header line and comments),
/// replacing only its read groups and programs. Identical records combine; conflicting
/// records receive deterministic suffixes avoiding every input's declared IDs. Program
/// `PP` references settle iteratively before read group `PG` references are translated.
/// No dictionary or sort-order validation is performed here. Later headers may contain
/// only read groups and programs after their dictionaries have been validated separately.
///
/// # Errors
/// Returns an error when no headers are supplied.
pub fn reconcile_headers(
    headers: &[Header],
    program_collisions: ProgramCollisions,
) -> Result<ReconciledHeader> {
    let Some(first_header) = headers.first() else {
        bail!("No input headers to reconcile");
    };

    // Reserve declared IDs from every input before minting any new IDs.
    let mut reserved_read_group_ids: HashSet<BString> =
        headers.iter().flat_map(|h| h.read_groups().keys().cloned()).collect();
    let mut reserved_program_ids: HashSet<BString> =
        headers.iter().flat_map(|h| h.programs().as_ref().keys().cloned()).collect();

    let mut read_groups = Records::<ReadGroup>::new();
    let mut programs = Records::<Program>::new();
    let mut minted_read_group_ids = MintedIds::new();
    let mut minted_program_ids = MintedIds::new();
    let mut input_renames = Vec::with_capacity(headers.len());
    let mut combined_program_ids = Vec::new();
    let mut reported_program_ids = HashSet::new();
    for header in headers {
        let input_programs: Vec<(&BString, &Map<Program>)> =
            header.programs().as_ref().iter().collect();
        let program_renames = merge_records(
            &input_programs,
            &mut programs,
            &mut minted_program_ids,
            &mut reserved_program_ids,
            |pg, renames| with_renamed_reference(pg, program_tag::PREVIOUS_PROGRAM_ID, renames),
            |a, b| programs_equivalent(a, b, program_collisions),
        );
        // Report only combinations that discarded a different CL, not identical records.
        for (id, pg) in &input_programs {
            let translated =
                with_renamed_reference(pg, program_tag::PREVIOUS_PROGRAM_ID, &program_renames);
            let target = program_renames.get(*id).unwrap_or(id);
            if programs.get(target).is_some_and(|existing| *existing != translated)
                && reported_program_ids.insert(target.clone())
            {
                combined_program_ids.push(target.clone());
            }
        }
        let input_read_groups: Vec<(&BString, &Map<ReadGroup>)> =
            header.read_groups().iter().collect();
        let read_group_renames = merge_records(
            &input_read_groups,
            &mut read_groups,
            &mut minted_read_group_ids,
            &mut reserved_read_group_ids,
            |rg, _| with_renamed_reference(rg, read_group_tag::PROGRAM, &program_renames),
            PartialEq::eq,
        );
        input_renames.push(InputIdRenames {
            read_groups: read_group_renames,
            programs: program_renames,
            declared_read_groups: header.read_groups().keys().cloned().collect(),
            declared_programs: header.programs().as_ref().keys().cloned().collect(),
        });
    }

    let mut header = first_header.clone();
    header.read_groups_mut().clear();
    header.programs_mut().as_mut().clear();
    header.read_groups_mut().extend(read_groups.into_records());
    header.programs_mut().as_mut().extend(programs.into_records());
    Ok(ReconciledHeader { header, input_renames, combined_program_ids })
}

/// Compares all program fields except CL when the caller requests it.
fn programs_equivalent(a: &Map<Program>, b: &Map<Program>, policy: ProgramCollisions) -> bool {
    if policy == ProgramCollisions::Rename {
        return a == b;
    }
    let fields_match = |a: &Map<Program>, b: &Map<Program>| {
        a.other_fields().iter().all(|(tag, value)| {
            *tag == program_tag::COMMAND_LINE || b.other_fields().get(tag) == Some(value)
        })
    };
    fields_match(a, b) && fields_match(b, a)
}

/// Header-order storage with ID lookup, without adding an ordered-map dependency.
struct Records<T: noodles::sam::header::record::value::map::Inner> {
    by_id: HashMap<BString, usize>,
    ordered: Vec<(BString, Map<T>)>,
}

impl<T: noodles::sam::header::record::value::map::Inner> Records<T> {
    fn new() -> Self {
        Self { by_id: HashMap::new(), ordered: Vec::new() }
    }

    fn get(&self, id: &BString) -> Option<&Map<T>> {
        self.by_id.get(id).map(|&i| &self.ordered[i].1)
    }

    fn contains_key(&self, id: &BString) -> bool {
        self.by_id.contains_key(id)
    }

    fn insert(&mut self, id: BString, record: Map<T>) {
        assert!(!self.contains_key(&id), "reconciliation must never replace a record");
        self.by_id.insert(id.clone(), self.ordered.len());
        self.ordered.push((id, record));
    }

    fn into_records(self) -> impl Iterator<Item = (BString, Map<T>)> {
        self.ordered.into_iter()
    }
}

/// For each original @RG/@PG ID, the fresh IDs earlier inputs' records were written
/// under, so a later input holding the same record can reuse one instead of minting
/// another.
type MintedIds = HashMap<BString, Vec<BString>>;

/// Adds one input's @RG or @PG records to the merged `output` records, and returns the
/// IDs it renamed.
///
/// `translate` rewrites a record's cross-references (`PP` for @PG, `PG` for @RG) through
/// this input's renames. A record whose translated content is equivalent to the output record with
/// its ID is combined with it. Otherwise, if its ID is already used in `output`, it is
/// combined with an identical record an earlier input wrote under a fresh ID minted from
/// the same original ID (`minted`), or written under a new fresh `{id}.{n}` not in
/// `reserved`. A record whose ID is not yet used keeps it.
///
/// Renaming a @PG changes the translation of a record whose `PP` names it, which can
/// change that record's decision in turn, so every decision is recomputed from the
/// previous pass's renames until they stop changing. Records are written only after
/// that, so nothing written by an earlier input is ever replaced. A `PP` cycle can keep
/// the decisions from settling; then every record whose ID is used is written under a
/// fresh ID, which is always consistent. Records are appended in input order.
fn merge_records<T>(
    records: &[(&BString, &Map<T>)],
    output: &mut Records<T>,
    minted: &mut MintedIds,
    reserved: &mut HashSet<BString>,
    translate: impl Fn(&Map<T>, &HashMap<BString, BString>) -> Map<T>,
    equivalent: impl Fn(&Map<T>, &Map<T>) -> bool,
) -> HashMap<BString, BString>
where
    T: noodles::sam::header::record::value::map::Inner,
{
    // Fresh IDs are only reserved once used, so this is stable across passes, and
    // distinct original IDs never share one (see `suffixed_id`).
    let fresh = |id: &BString| suffixed_id(id, |candidate| reserved.contains(candidate));

    let mut renames: HashMap<BString, BString> = HashMap::new();
    let mut settled = false;
    for _ in 0..=records.len() {
        let mut next: HashMap<BString, BString> = HashMap::new();
        for (id, record) in records {
            let Some(existing) = output.get(id) else { continue };
            let translated = translate(record, &renames);
            if equivalent(&translated, existing) {
                continue;
            }
            let reused = minted.get(*id).and_then(|ids| {
                ids.iter().find(|m| {
                    output.get(m).is_some_and(|existing| equivalent(&translated, existing))
                })
            });
            next.insert((*id).clone(), reused.cloned().unwrap_or_else(|| fresh(id)));
        }
        if next == renames {
            settled = true;
            break;
        }
        renames = next;
    }
    if !settled {
        renames = records
            .iter()
            .filter(|(id, _)| output.contains_key(id))
            .map(|(id, _)| ((*id).clone(), fresh(id)))
            .collect();
    }

    for (id, record) in records {
        let translated = translate(record, &renames);
        let target = renames.get(*id).unwrap_or(id);
        if let Some(existing) = output.get(target) {
            // Compare the final translated PP, not an intermediate settling pass.
            debug_assert!(equivalent(existing, &translated), "combined records must be equivalent");
            continue;
        }
        if renames.contains_key(*id) {
            reserved.insert(target.clone());
            minted.entry((*id).clone()).or_default().push(target.clone());
        }
        output.insert(target.clone(), translated);
    }
    renames
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

    #[rstest::rstest]
    #[case::cl_only_combines(ProgramCollisions::CombineIgnoringCommandLine, "@PG\tID:P\tPN:align\tVN:1\tCL:second", false, vec!["P"])]
    #[case::rename_policy_keeps_cl_significant(ProgramCollisions::Rename, "@PG\tID:P\tPN:align\tVN:1\tCL:second", true, vec![])]
    #[case::identical_is_not_reported(ProgramCollisions::CombineIgnoringCommandLine, "@PG\tID:P\tPN:align\tVN:1\tCL:first", false, vec![])]
    #[case::missing_cl_combines(ProgramCollisions::CombineIgnoringCommandLine, "@PG\tID:P\tPN:align\tVN:1", false, vec!["P"])]
    #[case::pn_difference_renames(ProgramCollisions::CombineIgnoringCommandLine, "@PG\tID:P\tPN:other\tVN:1\tCL:second", true, vec![])]
    #[case::vn_difference_renames(ProgramCollisions::CombineIgnoringCommandLine, "@PG\tID:P\tPN:align\tVN:2\tCL:second", true, vec![])]
    #[case::pp_difference_renames(ProgramCollisions::CombineIgnoringCommandLine, "@PG\tID:P\tPN:align\tVN:1\tCL:second\tPP:other", true, vec![])]
    #[case::custom_field_difference_renames(ProgramCollisions::CombineIgnoringCommandLine, "@PG\tID:P\tPN:align\tVN:1\tCL:second\tDS:other", true, vec![])]
    #[case::self_referencing_pp_is_translated(ProgramCollisions::CombineIgnoringCommandLine, "@PG\tID:P\tPN:align\tVN:1\tCL:second\tPP:P", true, vec![])]
    fn reconcile_program_collision_policy(
        #[case] policy: ProgramCollisions,
        #[case] second: &str,
        #[case] renamed: bool,
        #[case] combined: Vec<&str>,
    ) {
        let first = parse_header(&["@PG\tID:P\tPN:align\tVN:1\tCL:first"]);
        let second = parse_header(&[second]);
        let result = reconcile_headers(&[first.clone(), second.clone()], policy).unwrap();
        assert_eq!(result.header.programs().as_ref().len(), if renamed { 2 } else { 1 });
        assert_eq!(
            result.header.programs().as_ref().get(b"P".as_slice()),
            first.programs().as_ref().get(b"P".as_slice())
        );
        let expected = if renamed {
            HashMap::from([(BString::from("P"), BString::from("P.1"))])
        } else {
            HashMap::new()
        };
        assert_eq!(result.input_renames[1].programs, expected);
        if renamed {
            let mut definition = second.programs().as_ref().get(b"P".as_slice()).unwrap().clone();
            if let Some(parent) =
                definition.other_fields_mut().get_mut(&program_tag::PREVIOUS_PROGRAM_ID)
                && let Some(translated) = expected.get(parent)
            {
                *parent = translated.clone();
            }
            assert_eq!(result.header.programs().as_ref().get(b"P.1".as_slice()), Some(&definition));
        }
        assert_eq!(
            result.combined_program_ids,
            combined.into_iter().map(BString::from).collect::<Vec<_>>()
        );
        assert_eq!(result.input_renames[1].declared_programs, HashSet::from([BString::from("P")]));
    }

    #[rstest::rstest]
    #[case::root_cl_only(
        vec!["@PG\tID:bwa\tCL:first", "@PG\tID:zipper\tPP:bwa", "@PG\tID:sort\tPP:zipper", "@RG\tID:A\tPG:sort"],
        vec!["@PG\tID:sort\tPP:zipper", "@PG\tID:zipper\tPP:bwa", "@PG\tID:bwa\tCL:second", "@RG\tID:A\tPG:sort"],
        vec!["bwa"],
    )]
    #[case::every_cl_differs(
        vec!["@PG\tID:bwa\tCL:first", "@PG\tID:zipper\tPP:bwa\tCL:first", "@PG\tID:sort\tPP:zipper\tCL:first", "@RG\tID:A\tPG:sort"],
        vec!["@PG\tID:sort\tPP:zipper\tCL:second", "@PG\tID:zipper\tPP:bwa\tCL:second", "@PG\tID:bwa\tCL:second", "@RG\tID:A\tPG:sort"],
        vec!["sort", "zipper", "bwa"],
    )]
    fn reconcile_combines_chain_and_read_group(
        #[case] first_lines: Vec<&str>,
        #[case] second_lines: Vec<&str>,
        #[case] combined: Vec<&str>,
    ) {
        let first = parse_header(&first_lines);
        let result = reconcile_headers(
            &[first.clone(), parse_header(&second_lines)],
            ProgramCollisions::CombineIgnoringCommandLine,
        )
        .unwrap();
        assert_eq!(result.header, first);
        assert!(result.input_renames.iter().all(InputIdRenames::is_empty));
        assert_eq!(
            result.combined_program_ids,
            combined.into_iter().map(BString::from).collect::<Vec<_>>()
        );
    }

    #[rstest::rstest]
    #[case::two_chunks(2, vec!["zipper", "sort"])]
    #[case::eight_chunks(8, vec!["zipper", "sort"])]
    #[case::thirty_two_chunks(32, vec!["zipper", "sort"])]
    fn reconcile_scatter_headers(#[case] count: usize, #[case] combined: Vec<&str>) {
        let headers: Vec<Header> = (0..count)
            .map(|i| {
                parse_header(&[
                    "@PG\tID:bwa-mem3\tPN:bwa-mem3\tVN:1\tCL:bwa-mem3 mem ref.fa reads.fq",
                    &format!(
                        "@PG\tID:zipper\tPN:fgumi\tPP:bwa-mem3\tCL:fgumi zipper -u chunk{i}.bam"
                    ),
                    &format!("@PG\tID:sort\tPN:fgumi\tPP:zipper\tCL:fgumi sort -i chunk{i}.bam"),
                    "@RG\tID:A\tLB:library\tPG:sort",
                ])
            })
            .collect();
        let result =
            reconcile_headers(&headers, ProgramCollisions::CombineIgnoringCommandLine).unwrap();
        assert_eq!(result.header, headers[0]);
        assert!(result.input_renames.iter().all(InputIdRenames::is_empty));
        assert_eq!(
            result.combined_program_ids,
            combined.into_iter().map(BString::from).collect::<Vec<_>>()
        );
    }

    #[rstest::rstest]
    #[case::strict_match(
        DictionaryValidation::NamesAndLengths,
        "@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:2000\n",
        None
    )]
    #[case::names_match(
        DictionaryValidation::NamesOnly,
        "@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:2000\n",
        None
    )]
    #[case::merge_ignores_lengths(
        DictionaryValidation::NamesOnly,
        "@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:3000\n",
        None
    )]
    #[case::sort_checks_lengths(
        DictionaryValidation::NamesAndLengths,
        "@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:3000\n",
        Some("length mismatch")
    )]
    #[case::missing_sequence(
        DictionaryValidation::NamesAndLengths,
        "@SQ\tSN:chr1\tLN:1000\n",
        Some("count mismatch")
    )]
    #[case::different_name(
        DictionaryValidation::NamesAndLengths,
        "@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chrX\tLN:2000\n",
        Some("sequence mismatch")
    )]
    #[case::different_order(
        DictionaryValidation::NamesAndLengths,
        "@SQ\tSN:chr2\tLN:2000\n@SQ\tSN:chr1\tLN:1000\n",
        Some("sequence mismatch")
    )]
    fn reconcile_dictionary_policy(
        #[case] policy: DictionaryValidation,
        #[case] other: &str,
        #[case] error: Option<&str>,
    ) {
        let first: Header = "@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:2000\n".parse().unwrap();
        let result = validate_dictionary(&first, &other.parse().unwrap(), 2, policy);
        match error {
            None => assert!(result.is_ok(), "{result:?}"),
            Some(error) => {
                let message = result.unwrap_err().to_string();
                assert!(message.contains(error), "{message}");
                assert!(message.contains("input 3"), "{message}");
                assert!(
                    message.contains("chr"),
                    "first mismatching sequence must be named: {message}"
                );
            }
        }
    }

    #[rstest::rstest]
    #[case::slim_later_header(true)]
    #[case::full_later_header(false)]
    fn reconcile_preserves_first_metadata(#[case] slim: bool) {
        let first: Header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@CO\tfirst comment\n@CO\tsecond comment\n@RG\tID:A\tLB:x\n".parse().unwrap();
        let second: Header = if slim { "@RG\tID:B\tLB:y\n" } else { "@HD\tVN:1.5\tSO:queryname\n@SQ\tSN:ignored\tLN:500\n@CO\tignored comment\n@RG\tID:B\tLB:y\n" }.parse().unwrap();
        let result =
            reconcile_headers(&[first.clone(), second], ProgramCollisions::Rename).unwrap();
        let mut expected = first;
        expected.read_groups_mut().insert(
            BString::from("B"),
            Map::<ReadGroup>::builder().insert(rg_tag::LIBRARY, "y").build().unwrap(),
        );
        assert_eq!(result.header, expected);
    }

    #[test]
    fn reconcile_reuses_renamed_chain_ignoring_cl() {
        let headers = [
            parse_header(&[
                "@PG\tID:P\tVN:1\tCL:first",
                "@PG\tID:Q\tPP:P\tCL:first",
                "@RG\tID:A\tPG:Q",
            ]),
            parse_header(&[
                "@PG\tID:P\tVN:2\tCL:second",
                "@PG\tID:Q\tPP:P\tCL:second",
                "@RG\tID:A\tPG:Q",
            ]),
            parse_header(&[
                "@PG\tID:Q\tPP:P\tCL:third",
                "@PG\tID:P\tVN:2\tCL:third",
                "@RG\tID:A\tPG:Q",
            ]),
        ];
        let result =
            reconcile_headers(&headers, ProgramCollisions::CombineIgnoringCommandLine).unwrap();
        assert_eq!(
            read_group_and_program_lines(&result.header),
            [
                "@RG\tID:A\tPG:Q",
                "@RG\tID:A.1\tPG:Q.1",
                "@PG\tID:P\tVN:1\tCL:first",
                "@PG\tID:Q\tPP:P\tCL:first",
                "@PG\tID:P.1\tVN:2\tCL:second",
                "@PG\tID:Q.1\tPP:P.1\tCL:second",
            ]
        );
        assert_eq!(
            renamed_ids(&result.input_renames[1]),
            (
                vec![("A".into(), "A.1".into())],
                vec![("P".into(), "P.1".into()), ("Q".into(), "Q.1".into())],
            )
        );
        assert_eq!(result.input_renames[1], result.input_renames[2]);
        assert_eq!(result.combined_program_ids, vec![BString::from("Q.1"), BString::from("P.1")]);
    }

    #[test]
    fn reconcile_program_suffix_avoids_later_declared_ids() {
        let headers = [
            parse_header(&["@PG\tID:P\tVN:1"]),
            parse_header(&["@PG\tID:P\tVN:2"]),
            parse_header(&["@PG\tID:P.1\tVN:3"]),
        ];
        let result =
            reconcile_headers(&headers, ProgramCollisions::CombineIgnoringCommandLine).unwrap();
        assert_eq!(
            read_group_and_program_lines(&result.header),
            ["@PG\tID:P\tVN:1", "@PG\tID:P.2\tVN:2", "@PG\tID:P.1\tVN:3",]
        );
        assert_eq!(
            result.input_renames[1].programs,
            HashMap::from([(BString::from("P"), BString::from("P.2"))])
        );
        assert!(result.combined_program_ids.is_empty());
    }

    #[test]
    fn reconcile_rejects_no_headers() {
        assert!(reconcile_headers(&[], ProgramCollisions::Rename).is_err());
    }

    fn parse_header(lines: &[&str]) -> Header {
        let mut text = String::from("@SQ\tSN:chr1\tLN:1000\n");
        for line in lines {
            text.push_str(line);
            text.push('\n');
        }
        text.parse().expect("valid SAM header")
    }

    /// The @RG and @PG lines of `header`, in header order, as SAM text.
    fn read_group_and_program_lines(header: &Header) -> Vec<String> {
        let mut writer = noodles::sam::io::Writer::new(Vec::new());
        writer.write_header(header).expect("failed to write SAM header");
        String::from_utf8(writer.get_ref().clone())
            .expect("SAM header is UTF-8")
            .lines()
            .filter(|line| line.starts_with("@RG") || line.starts_with("@PG"))
            .map(str::to_string)
            .collect()
    }

    /// One input's expected renamed `(from, to)` @RG IDs, then @PG IDs.
    type RenamedIds = (Vec<(&'static str, &'static str)>, Vec<(&'static str, &'static str)>);

    /// Sorted `(from, to)` ID pairs.
    type IdPairs = Vec<(String, String)>;

    /// The renamed @RG and @PG IDs of one input, as sorted `(from, to)` pairs.
    fn renamed_ids(renames: &InputIdRenames) -> (IdPairs, IdPairs) {
        let sorted = |ids: &HashMap<BString, BString>| {
            let mut pairs: Vec<(String, String)> =
                ids.iter().map(|(from, to)| (from.to_string(), to.to_string())).collect();
            pairs.sort();
            pairs
        };
        (sorted(&renames.read_groups), sorted(&renames.programs))
    }

    /// Inputs that reuse an @RG/@PG ID: identical records are written once, and a record
    /// whose ID is already used for different content gets a fresh `{id}.{n}` ID, with
    /// its input's `PP` (@PG) and `PG` (@RG) references rewritten to follow it.
    /// `expected_renames` lists, per input, the renamed `(from, to)` @RG and @PG IDs.
    #[rstest::rstest]
    #[case::identical_records_combined(
        vec![
            vec!["@RG\tID:A\tLB:x", "@PG\tID:bwa\tCL:bwa ref.fa"],
            vec!["@RG\tID:A\tLB:x", "@PG\tID:bwa\tCL:bwa ref.fa"],
        ],
        vec!["@RG\tID:A\tLB:x", "@PG\tID:bwa\tCL:bwa ref.fa"],
        vec![(vec![], vec![]), (vec![], vec![])],
    )]
    #[case::conflicting_read_group_renamed(
        vec![vec!["@RG\tID:A\tLB:x"], vec!["@RG\tID:A\tLB:y", "@RG\tID:B\tLB:z"]],
        vec!["@RG\tID:A\tLB:x", "@RG\tID:A.1\tLB:y", "@RG\tID:B\tLB:z"],
        vec![(vec![], vec![]), (vec![("A", "A.1")], vec![])],
    )]
    #[case::fresh_id_skips_ids_of_the_same_input(
        vec![vec!["@RG\tID:A\tLB:x"], vec!["@RG\tID:A\tLB:y", "@RG\tID:A.1\tLB:z"]],
        vec!["@RG\tID:A\tLB:x", "@RG\tID:A.2\tLB:y", "@RG\tID:A.1\tLB:z"],
        vec![(vec![], vec![]), (vec![("A", "A.2")], vec![])],
    )]
    #[case::fresh_id_skips_ids_of_later_inputs(
        vec![vec!["@RG\tID:A\tLB:x"], vec!["@RG\tID:A\tLB:y"], vec!["@RG\tID:A.1\tLB:z"]],
        vec!["@RG\tID:A\tLB:x", "@RG\tID:A.2\tLB:y", "@RG\tID:A.1\tLB:z"],
        vec![(vec![], vec![]), (vec![("A", "A.2")], vec![]), (vec![], vec![])],
    )]
    #[case::program_rename_rewrites_pp(
        vec![
            vec!["@PG\tID:bwa\tCL:bwa ref1.fa"],
            vec!["@PG\tID:bwa\tCL:bwa ref2.fa", "@PG\tID:fgumi\tPP:bwa\tCL:fgumi zipper"],
        ],
        vec![
            "@PG\tID:bwa\tCL:bwa ref1.fa",
            "@PG\tID:bwa.1\tCL:bwa ref2.fa",
            "@PG\tID:fgumi\tPP:bwa.1\tCL:fgumi zipper",
        ],
        vec![(vec![], vec![]), (vec![], vec![("bwa", "bwa.1")])],
    )]
    // `samtools` is listed before the `bwa` it follows, so a single pass in header order
    // would compare it before `bwa` is renamed and wrongly combine it.
    #[case::program_rename_cascades_through_pp(
        vec![
            vec!["@PG\tID:bwa\tCL:bwa ref1.fa", "@PG\tID:samtools\tPP:bwa\tCL:samtools view"],
            vec!["@PG\tID:samtools\tPP:bwa\tCL:samtools view", "@PG\tID:bwa\tCL:bwa ref2.fa"],
        ],
        vec![
            "@PG\tID:bwa\tCL:bwa ref1.fa",
            "@PG\tID:samtools\tPP:bwa\tCL:samtools view",
            "@PG\tID:samtools.1\tPP:bwa.1\tCL:samtools view",
            "@PG\tID:bwa.1\tCL:bwa ref2.fa",
        ],
        vec![(vec![], vec![]), (vec![], vec![("bwa", "bwa.1"), ("samtools", "samtools.1")])],
    )]
    #[case::read_group_follows_renamed_program(
        vec![
            vec!["@RG\tID:A\tLB:x\tPG:bwa", "@PG\tID:bwa\tCL:bwa ref1.fa"],
            vec!["@RG\tID:A\tLB:x\tPG:bwa", "@PG\tID:bwa\tCL:bwa ref2.fa"],
        ],
        vec![
            "@RG\tID:A\tLB:x\tPG:bwa",
            "@RG\tID:A.1\tLB:x\tPG:bwa.1",
            "@PG\tID:bwa\tCL:bwa ref1.fa",
            "@PG\tID:bwa.1\tCL:bwa ref2.fa",
        ],
        vec![(vec![], vec![]), (vec![("A", "A.1")], vec![("bwa", "bwa.1")])],
    )]
    // Later inputs that share a definition conflicting with the first input's reuse one
    // fresh ID rather than each minting their own.
    #[case::later_inputs_share_a_fresh_id(
        vec![vec!["@RG\tID:A\tLB:x"], vec!["@RG\tID:A\tLB:y"], vec!["@RG\tID:A\tLB:y"]],
        vec!["@RG\tID:A\tLB:x", "@RG\tID:A.1\tLB:y"],
        vec![(vec![], vec![]), (vec![("A", "A.1")], vec![]), (vec![("A", "A.1")], vec![])],
    )]
    #[case::third_definition_gets_its_own_fresh_id(
        vec![vec!["@RG\tID:A\tLB:x"], vec!["@RG\tID:A\tLB:y"], vec!["@RG\tID:A\tLB:z"]],
        vec!["@RG\tID:A\tLB:x", "@RG\tID:A.1\tLB:y", "@RG\tID:A.2\tLB:z"],
        vec![(vec![], vec![]), (vec![("A", "A.1")], vec![]), (vec![("A", "A.2")], vec![])],
    )]
    // The third input repeats the second's renamed chain, `samtools` listed before the
    // `bwa` it follows: `samtools` matches `samtools.1` only once `bwa` resolves to
    // `bwa.1`, so the reuse must be decided after the cascade, not before it.
    #[case::later_inputs_share_a_renamed_pp_chain(
        vec![
            vec!["@PG\tID:bwa\tCL:bwa ref1.fa", "@PG\tID:samtools\tPP:bwa\tCL:samtools view"],
            vec!["@PG\tID:bwa\tCL:bwa ref2.fa", "@PG\tID:samtools\tPP:bwa\tCL:samtools view"],
            vec!["@PG\tID:samtools\tPP:bwa\tCL:samtools view", "@PG\tID:bwa\tCL:bwa ref2.fa"],
        ],
        vec![
            "@PG\tID:bwa\tCL:bwa ref1.fa",
            "@PG\tID:samtools\tPP:bwa\tCL:samtools view",
            "@PG\tID:bwa.1\tCL:bwa ref2.fa",
            "@PG\tID:samtools.1\tPP:bwa.1\tCL:samtools view",
        ],
        vec![
            (vec![], vec![]),
            (vec![], vec![("bwa", "bwa.1"), ("samtools", "samtools.1")]),
            (vec![], vec![("bwa", "bwa.1"), ("samtools", "samtools.1")]),
        ],
    )]
    fn test_merge_headers_renames_conflicting_ids(
        #[case] inputs: Vec<Vec<&str>>,
        #[case] expected_lines: Vec<&str>,
        #[case] expected_renames: Vec<RenamedIds>,
    ) {
        let headers: Vec<Header> = inputs.iter().map(|lines| parse_header(lines)).collect();
        let merged = reconcile_headers(&headers, ProgramCollisions::Rename)
            .expect("reconciliation should succeed");

        assert_eq!(read_group_and_program_lines(&merged.header), expected_lines);
        let owned = |pairs: &[(&str, &str)]| -> Vec<(String, String)> {
            pairs.iter().map(|(from, to)| ((*from).to_string(), (*to).to_string())).collect()
        };
        let actual: Vec<_> = merged.input_renames.iter().map(renamed_ids).collect();
        let expected: Vec<_> =
            expected_renames.iter().map(|(rg, pg)| (owned(rg), owned(pg))).collect();
        assert_eq!(actual, expected);
    }

    /// When the rename decisions never settle (as a `PP` cycle could make them), every
    /// record whose ID is taken is written under a fresh ID, with the content translated
    /// through those renames, rather than combined with a record it may not match.
    #[test]
    fn test_merge_records_falls_back_to_fresh_ids_when_decisions_do_not_settle() {
        let record = |library: &str| {
            Map::<ReadGroup>::builder().insert(rg_tag::LIBRARY, library).build().expect("valid RG")
        };
        let id = BString::from("A");
        let mut output = Records::<ReadGroup>::new();
        output.insert(id.clone(), record("x"));
        let mut minted = MintedIds::new();
        let mut reserved: HashSet<BString> = HashSet::from([id.clone()]);
        let input = record("in");
        // Differs from the output record with no renames and matches it with any, so
        // every pass flips the previous pass's decision.
        let translate = |_: &Map<ReadGroup>, renames: &HashMap<BString, BString>| {
            if renames.is_empty() { record("y") } else { record("x") }
        };

        let renames = merge_records(
            &[(&id, &input)],
            &mut output,
            &mut minted,
            &mut reserved,
            translate,
            PartialEq::eq,
        );

        assert_eq!(renames, HashMap::from([(id.clone(), BString::from("A.1"))]));
        let ids: Vec<&BString> = output.ordered.iter().map(|(id, _)| id).collect();
        assert_eq!(ids, [&id, &BString::from("A.1")]);
        assert_eq!(output.get(&BString::from("A.1")), Some(&record("x")));
        assert!(reserved.contains(&BString::from("A.1")));
    }
}

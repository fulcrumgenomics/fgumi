//! What the half-mapped join tests of `group` and `dedup` share: the header, option sets, read
//! sites, the forms of `tc` they expect, and readers of the records and metrics written.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

use fgoxide::io::DelimFile;
use fgumi_lib::sam::SamTag;
use fgumi_metrics::UmiGroupingHalfMappedMetrics;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::data::field::value::Array;

pub const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n\
                          @SQ\tSN:chr1\tLN:1000000\n\
                          @SQ\tSN:chr2\tLN:1000000\n\
                          @SQ\tSN:chr3\tLN:1000000\n\
                          @RG\tID:A\tSM:s\tLB:l1\n\
                          @RG\tID:B\tSM:s\tLB:l2\n";

pub const PAIRED: &[&str] = &["--strategy", "paired"];
pub const IDENTITY: &[&str] = &["--strategy", "identity"];
pub const ADJACENCY: &[&str] = &["--strategy", "adjacency"];
pub const EDIT: &[&str] = &["--strategy", "edit"];
pub const NO_UMI: &[&str] = &["--strategy", "identity", "--no-umi"];

/// Opts out of the half-mapped join, which `group` and `dedup` do by default.
pub const OPT_OUT: &[&str] = &["--no-half-mapped-join"];

/// The one-primary form's second slot.
pub const MAX: i32 = i32::MAX;

/// Where a read maps: contig, 1-based position, and whether it is on the reverse strand. Reads
/// are 10 bases long, so a reverse read's unclipped 5' position is 9 bases to the right.
pub type Site = (&'static str, u32, bool);

pub const LOWER: Site = ("chr1", 501, false);
pub const UPPER: Site = ("chr1", 701, true);

/// The ends of the pair across contigs the tests copy: from chr1:1000 to chr3:5000.
pub const CROSS_LOWER: Site = ("chr1", 1_000, false);
pub const CROSS_FAR: Site = ("chr3", 5_000, true);

pub fn tid(contig: &str) -> i32 {
    ["chr1", "chr2", "chr3", "chr4"]
        .iter()
        .position(|c| *c == contig)
        .map(|i| i32::try_from(i).unwrap())
        .expect("a known contig")
}

/// A site's 1-based unclipped 5' position.
pub fn five_prime((_, pos, reverse): Site) -> i32 {
    i32::try_from(pos).unwrap() + if reverse { 9 } else { 0 }
}

/// The "first" form of `tc` for a half-mapped pair mapped at `site`.
pub fn first_tc(site: Site) -> [i32; 6] {
    [tid(site.0), five_prime(site), i32::from(site.2), -1, 0, 0]
}

/// The one-primary (`i32::MAX`) form of `tc` for a half-mapped pair mapped at `site`.
pub fn max_tc(site: Site) -> [i32; 6] {
    [tid(site.0), five_prime(site), i32::from(site.2), MAX, MAX, 0]
}

/// The SAM text of the `tc` values `tc` (as in `tc:B:i,{text}`).
pub fn tc_text(tc: [i32; 6]) -> String {
    tc.map(|v| v.to_string()).join(",")
}

/// The SAM line of an unmapped read `lone` whose mapped mate (at `site`) was removed after
/// stamping: it is placed at its mate's position, with the mate-reverse flag (0x20) if `site` is
/// on the reverse strand, and keeps the "first" `tc` of a stamped pair mapped there, with `MC`,
/// and UMI `umi`.
pub fn lone_unmapped_line(site: Site, umi: &str) -> String {
    let (contig, pos, reverse) = site;
    let flag = 133 + if reverse { 0x20 } else { 0 };
    format!(
        "lone\t{flag}\t{contig}\t{pos}\t0\t*\t=\t{pos}\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\t\
         RX:Z:{umi}\tMC:Z:10M\ttc:B:i,{}\n",
        tc_text(first_tc(site))
    )
}

pub fn name_of(record: &RecordBuf) -> String {
    record.name().expect("named record").to_string()
}

pub fn mi_of(record: &RecordBuf) -> Option<String> {
    match record.data().get(&SamTag::MI.to_noodles_tag())? {
        Value::String(mi) => Some(mi.to_string()),
        other => panic!("MI is not a string: {other:?}"),
    }
}

pub fn tc_of(record: &RecordBuf) -> Option<[i32; 6]> {
    match record.data().get(&SamTag::TC.to_noodles_tag())? {
        Value::Array(Array::Int32(values)) => Some(values.clone().try_into().expect("6 values")),
        other => panic!("tc is not a B:i array: {other:?}"),
    }
}

/// Complete record multiplicities, ignoring only the MI and tc a join assigns. Aux order and
/// integer storage widths are not alignment-record content.
pub fn record_inventory(records: &[RecordBuf]) -> BTreeMap<String, usize> {
    let mut inventory = BTreeMap::new();
    for mut record in records.iter().cloned() {
        let mut tags: Vec<_> = record
            .data()
            .iter()
            .filter(|(tag, _)| {
                ![SamTag::MI.to_noodles_tag(), SamTag::TC.to_noodles_tag()].contains(tag)
            })
            .map(|(tag, value)| {
                let value = value
                    .as_int()
                    .and_then(|v| i32::try_from(v).ok())
                    .map_or_else(|| value.clone(), Value::Int32);
                (tag, value)
            })
            .collect();
        tags.sort_by_key(|(tag, _)| *tag);
        *record.data_mut() = tags.into_iter().collect();
        *inventory.entry(format!("{record:?}")).or_default() += 1;
    }
    inventory
}

/// [`record_inventory`] with the duplicate bit (0x400) cleared: what `dedup` sets and clears is
/// the only change it makes to a record besides its MI and tc.
pub fn record_inventory_unmarked(records: &[RecordBuf]) -> BTreeMap<String, usize> {
    let unmarked: Vec<RecordBuf> = records
        .iter()
        .cloned()
        .map(|mut record| {
            *record.flags_mut() -= noodles::sam::alignment::record::Flags::DUPLICATE;
            record
        })
        .collect();
    record_inventory(&unmarked)
}

/// Requires every record of a template to have one molecule: the same base `MI`, or none has one.
fn assert_templates_have_one_molecule(records: &[RecordBuf]) {
    let mut molecules: BTreeMap<String, Option<String>> = BTreeMap::new();
    for record in records {
        let name = name_of(record);
        let mi = mi_of(record).map(|mi| base(&mi).to_string());
        let first = molecules.entry(name.clone()).or_insert_with(|| mi.clone());
        assert_eq!(*first, mi, "{name}: its records are in two molecules");
    }
}

/// Complete record multiplicities, keeping every field (`tc` and the flags too), with each `MI`
/// replaced by its molecule's first template name (and any strand suffix), so outputs that number
/// molecules differently compare equal. A template's records must have one base `MI`, since that
/// name would hide a mate in another molecule.
pub fn molecule_inventory(records: &[RecordBuf]) -> BTreeMap<String, usize> {
    assert_templates_have_one_molecule(records);
    let base = |mi: &str| mi.split('/').next().unwrap().to_string();
    let mut first: BTreeMap<String, String> = BTreeMap::new();
    for record in records {
        let Some(mi) = mi_of(record) else { continue };
        let name = name_of(record);
        let entry = first.entry(base(&mi)).or_insert_with(|| name.clone());
        if name < *entry {
            *entry = name;
        }
    }
    let mi_tag = SamTag::MI.to_noodles_tag();
    let mut inventory = BTreeMap::new();
    for mut record in records.iter().cloned() {
        let canonical =
            mi_of(&record).map(|mi| format!("{}{}", first[&base(&mi)], &mi[base(&mi).len()..]));
        let mut tags: Vec<_> = record
            .data()
            .iter()
            .map(|(tag, value)| {
                let value = match &canonical {
                    Some(mi) if tag == mi_tag => Value::String(mi.clone().into()),
                    _ => value
                        .as_int()
                        .and_then(|v| i32::try_from(v).ok())
                        .map_or_else(|| value.clone(), Value::Int32),
                };
                (tag, value)
            })
            .collect();
        tags.sort_by_key(|(tag, _)| *tag);
        *record.data_mut() = tags.into_iter().collect();
        *inventory.entry(format!("{record:?}")).or_default() += 1;
    }
    inventory
}

/// Asserts `logs` count `unstamped` half-mapped templates with `mixed_warning` (the command's
/// end-of-run warning when the run already warned that the input mixes stamped and unstamped
/// ones, after the count) once, and never give its full `unstamped_warning`.
pub fn assert_mixed_unstamped_count(
    logs: &str,
    unstamped: usize,
    mixed_warning: &str,
    unstamped_warning: &str,
) {
    assert_eq!(logs.matches(&format!("] {unstamped} {mixed_warning}")).count(), 1, "{logs}");
    assert!(!logs.contains(unstamped_warning), "{logs}");
}

/// The base (without strand suffix) of an MI.
pub fn base(mi: &str) -> &str {
    mi.split('/').next().unwrap()
}

/// The set of `names`.
pub fn names(names: &[&str]) -> BTreeSet<String> {
    names.iter().map(ToString::to_string).collect()
}

/// The templates of each molecule, both strands together, requiring its records to be adjacent and
/// every template's records to be in one molecule.
pub fn molecules(records: &[RecordBuf]) -> BTreeSet<BTreeSet<String>> {
    assert_templates_have_one_molecule(records);
    let mut molecules: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    let mut last: Option<String> = None;
    for record in records {
        let mi = base(&mi_of(record).expect("an MI")).to_string();
        if last.as_ref() != Some(&mi) {
            assert!(!molecules.contains_key(&mi), "molecule {mi} is not contiguous");
        }
        molecules.entry(mi.clone()).or_default().insert(name_of(record));
        last = Some(mi);
    }
    molecules.into_values().collect()
}

/// Reads the one row of the grouping metrics file at `path`, with its half-mapped columns.
pub fn grouping_metrics(path: &Path) -> UmiGroupingHalfMappedMetrics {
    let rows: Vec<UmiGroupingHalfMappedMetrics> =
        DelimFile::default().read_tsv(path).expect("a readable grouping metrics file");
    assert_eq!(rows.len(), 1, "one metrics row");
    rows.into_iter().next().unwrap()
}

/// What a `dedup` run logged of its half-mapped templates.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DedupHalfMapped {
    pub seen: u64,
    pub marked: u64,
    /// Of `marked`, those as close to two molecules as to any.
    pub ambiguous: u64,
    pub late: u64,
}

/// The counts of half-mapped templates a `dedup` run logged, or `None` if it logged none: `dedup`
/// logs them only when its join is on, so a run with `--no-half-mapped-join` has none.
pub fn dedup_half_mapped(logs: &str) -> Option<DedupHalfMapped> {
    let mut lines = logs.lines().filter_map(|line| line.split_once("Half-mapped templates: "));
    let (_, counts) = lines.next()?;
    assert!(lines.next().is_none(), "the counts are logged once: {logs}");
    let numbers: Vec<u64> = counts
        .split(|c: char| !c.is_ascii_digit())
        .filter(|digits| !digits.is_empty())
        .map(|digits| digits.parse().unwrap())
        .collect();
    let [seen, marked, ambiguous, late] = numbers.try_into().expect("four counts");
    Some(DedupHalfMapped { seen, marked, ambiguous, late })
}

/// The count of half-mapped templates a `dedup` run logged as late (see [`dedup_half_mapped`]). A
/// caller whose join is on requires one (`expect`); one that may opt out reads `None` as 0.
pub fn late_logged(logs: &str) -> Option<u64> {
    dedup_half_mapped(logs).map(|counts| counts.late)
}

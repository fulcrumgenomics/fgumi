//! `fgumi dedup`'s half-mapped join, its default: a half-mapped pair (one read mapped, its mate
//! not) that is a copy of a fully mapped pair (same end and, with UMIs, a matching UMI) is marked
//! as a duplicate.
//!
//! Every input is written as SAM and sorted with `fgumi sort --order template-coordinate`. The
//! join works on input stamped as `fgumi zipper` writes it by default (half-mapped pairs ahead of
//! the full pairs, held until the pairs that could share their end have gone by). Unstamped input
//! is deduplicated as with `--no-half-mapped-join`, with one warning.

use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsStr;
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use fgoxide::io::DelimFile;
use fgumi_lib::sam::SamTag;
use fgumi_metrics::{DeduplicationMetrics, DuplicationLadderMetrics, FamilySizeMetrics};
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record_buf::data::field::Value;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_bam_sorted;
use crate::helpers::bam_generator::write_bam;
use crate::helpers::cli::{
    Spilled, clipped_mixed_input, half_mapped_spilled as spilled, run_and_capture_logs,
    run_args_and_capture_logs, run_cell, utf8_path as p,
};
use crate::helpers::cutover::{decompressed_records_without_pg, fnv1a};
use crate::helpers::half_mapped::{
    ADJACENCY, CROSS_FAR, CROSS_LOWER, DedupHalfMapped, EDIT, HEADER, IDENTITY, LOWER, NO_UMI,
    OPT_OUT, PAIRED, Site, UPPER, assert_mixed_unstamped_count, dedup_half_mapped, first_tc,
    five_prime, grouping_metrics, late_logged, lone_unmapped_line, max_tc, mi_of,
    molecule_inventory, molecules, name_of, names, record_inventory_unmarked, tc_of, tc_text, tid,
};
use crate::helpers::read_bam_output;

#[derive(Clone)]
struct Pair {
    name: String,
    r1: Option<Site>,
    r2: Option<Site>,
    umi: String,
    cell: Option<&'static str>,
    read_group: &'static str,
    mapq: u8,
    quality: char,
    extra_flags: u16,
    mate_cigar: bool,
    /// A supplementary record of the mapped read of a half-mapped pair, at this site.
    supplementary: Option<Site>,
    /// A half-mapped pair that an earlier join left unmatched: every record carries the
    /// one-primary `tc`, stamped or not.
    leftover: bool,
}

impl Pair {
    fn new(name: &str, r1: Option<Site>, r2: Option<Site>, umi: &str) -> Self {
        Self {
            name: name.to_string(),
            r1,
            r2,
            umi: umi.to_string(),
            cell: None,
            read_group: "A",
            mapq: 60,
            quality: 'I',
            extra_flags: 0,
            mate_cigar: true,
            supplementary: None,
            leftover: false,
        }
    }

    /// A fully mapped pair with R1 at `LOWER` and R2 at `UPPER`.
    fn full(umi: &str) -> Self {
        Self::new("full", Some(LOWER), Some(UPPER), umi)
    }

    /// A fully mapped pair with R1 at `UPPER` and R2 at `LOWER`.
    fn flipped(umi: &str) -> Self {
        Self::new("full", Some(UPPER), Some(LOWER), umi)
    }

    /// A pair with only R1 mapped.
    fn r1_only(site: Site, umi: &str) -> Self {
        Self::new("half", Some(site), None, umi)
    }

    /// A pair with only R2 mapped.
    fn r2_only(site: Site, umi: &str) -> Self {
        Self::new("half", None, Some(site), umi)
    }

    fn named(mut self, name: &str) -> Self {
        self.name = name.to_string();
        self
    }

    fn cell(mut self, cell: &'static str) -> Self {
        self.cell = Some(cell);
        self
    }

    fn read_group(mut self, read_group: &'static str) -> Self {
        self.read_group = read_group;
        self
    }

    fn mapq(mut self, mapq: u8) -> Self {
        self.mapq = mapq;
        self
    }

    fn quality(mut self, quality: char) -> Self {
        self.quality = quality;
        self
    }

    fn extra_flags(mut self, flags: u16) -> Self {
        self.extra_flags = flags;
        self
    }

    fn without_mate_cigar(mut self) -> Self {
        self.mate_cigar = false;
        self
    }

    fn leftover(mut self) -> Self {
        assert!(self.half_site().is_some(), "only a half-mapped pair is a leftover");
        self.leftover = true;
        self
    }

    fn with_supplementary(mut self, site: Site) -> Self {
        assert!(self.half_site().is_some(), "only a half-mapped pair gets a supplementary");
        self.supplementary = Some(site);
        self
    }

    /// The mapped site of a half-mapped pair.
    fn half_site(&self) -> Option<Site> {
        match (self.r1, self.r2) {
            (Some(site), None) | (None, Some(site)) => Some(site),
            _ => None,
        }
    }

    /// The `tc` every record of a half-mapped pair carries: the "first" form if `stamp`. Only a
    /// supplementary record carries the one-primary form otherwise, as `fgumi zipper` writes it.
    fn tc(&self, stamp: bool, supplementary: bool) -> Option<[i32; 6]> {
        let site = self.half_site()?;
        if self.leftover {
            Some(max_tc(site))
        } else if stamp {
            Some(first_tc(site))
        } else if supplementary {
            Some(max_tc(site))
        } else {
            None
        }
    }

    /// The "cross-first" form of `tc` of a pair whose reads map to two contigs, as `fgumi zipper`
    /// stamps it on each of its records; `None` for any other pair.
    fn cross_tc(&self) -> Option<[i32; 6]> {
        let (Some(a), Some(b)) = (self.r1, self.r2) else { return None };
        if a.0 == b.0 {
            return None;
        }
        let (lower, far) = if tid(a.0) < tid(b.0) { (a, b) } else { (b, a) };
        Some([
            tid(lower.0),
            five_prime(lower),
            i32::from(lower.2),
            tid(far.0),
            five_prime(far),
            i32::from(far.2) | 4,
        ])
    }

    /// The tags every record carries.
    fn tags(&self) -> String {
        let mut tags = format!("RG:Z:{}\tRX:Z:{}", self.read_group, self.umi);
        if let Some(cell) = self.cell {
            write!(tags, "\tCB:Z:{cell}").unwrap();
        }
        tags
    }

    /// Writes every record; a half-mapped pair gets the "first" form of `tc` if `stamp`, and a
    /// pair across contigs the "cross-first" form.
    fn write_sam(&self, sam: &mut String, stamp: bool) {
        let tc_field = |tc: [i32; 6]| format!("\ttc:B:i,{}", tc_text(tc));
        for (own, mate, segment) in [(self.r1, self.r2, 0x40), (self.r2, self.r1, 0x80)] {
            let mut flags = 0x1 | segment | self.extra_flags;
            if own.is_none() {
                flags |= 0x4;
            }
            if mate.is_none() {
                flags |= 0x8;
            }
            if own.is_some_and(|(_, _, reverse)| reverse) {
                flags |= 0x10;
            }
            if mate.is_some_and(|(_, _, reverse)| reverse) {
                flags |= 0x20;
            }
            let place = own.or(mate).map_or(("*", 0), |(contig, pos, _)| (contig, pos));
            let mate_place = mate.or(own).map_or(("*", 0), |(contig, pos, _)| (contig, pos));
            let (mapq, cigar) = if own.is_some() { (self.mapq, "10M") } else { (0, "*") };
            write!(
                sam,
                "{}\t{flags}\t{}\t{}\t{mapq}\t{cigar}\t{}\t{}\t0\tACGTACGTAC\t{}\t{}",
                self.name,
                place.0,
                place.1,
                mate_place.0,
                mate_place.1,
                self.quality.to_string().repeat(10),
                self.tags(),
            )
            .unwrap();
            if mate.is_some() {
                if self.mate_cigar {
                    sam.push_str("\tMC:Z:10M");
                }
                write!(sam, "\tMQ:i:{}", self.mapq).unwrap();
            }
            if let Some(tc) = self.tc(stamp, false) {
                sam.push_str(&tc_field(tc));
            }
            if stamp && let Some(tc) = self.cross_tc() {
                sam.push_str(&tc_field(tc));
            }
            sam.push('\n');
        }
        if let (Some((contig, pos, reverse)), Some(mapped)) = (self.supplementary, self.half_site())
        {
            let segment = if self.r1.is_some() { 0x40 } else { 0x80 };
            let flags = 0x800 | 0x1 | 0x8 | segment | if reverse { 0x10 } else { 0 };
            writeln!(
                sam,
                "{}\t{flags}\t{contig}\t{pos}\t60\t10M\t{}\t{}\t0\tACGTACGTAC\t{}\t{}{}",
                self.name,
                mapped.0,
                mapped.1,
                self.quality.to_string().repeat(10),
                self.tags(),
                tc_field(self.tc(stamp, true).expect("a half-mapped pair")),
            )
            .unwrap();
        }
    }
}

fn run(args: &[&str]) -> String {
    run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>())
}

fn sort(input: &Path, output: &Path, args: &[&str]) -> String {
    let mut all = vec!["sort", "-i", p(input), "-o", p(output), "--order", "template-coordinate"];
    all.extend(args);
    run(&all)
}

fn sort_sam(dir: &TempDir, sam: &str) -> PathBuf {
    let (unsorted, sorted) = (dir.path().join("in.sam"), dir.path().join("in.bam"));
    fs::write(&unsorted, sam).unwrap();
    sort(&unsorted, &sorted, &[]);
    sorted
}

/// The SAM text of `pairs`, stamped (half-mapped pairs carry the "first" `tc`, pairs across
/// contigs the "cross-first" one) if `stamp`.
fn sam_of(pairs: &[Pair], stamp: bool) -> String {
    let mut sam = HEADER.to_string();
    for pair in pairs {
        pair.write_sam(&mut sam, stamp);
    }
    sam
}

/// Runs `dedup` on `input` with `args` and `--verify`, requiring of its output what
/// [`assert_templates_written_whole`] does, and returns its stderr.
fn run_dedup(input: &Path, output: &Path, args: &[&str]) -> String {
    let logs = run_and_capture_logs("dedup", input, output, &[args, &["--verify"]].concat());
    let given = if input.extension().is_some_and(|extension| extension == "sam") {
        sam_records(&fs::read_to_string(input).unwrap())
    } else {
        read_bam_output(input).1
    };
    let written = read_bam_output(output).1;
    assert_templates_written_whole(&given, &written, args);
    logs
}

/// Requires each template of `written` to have every record it has in `given`, once, as it was
/// apart from its `MI`, its `tc` and its duplicate bit, and each template not written to be one
/// `dedup` filters under `args` (unmapped or without a UMI of bases only, unless it is to include
/// those, failing QC, or of mapping quality 0), or any with `--remove-duplicates`.
fn assert_templates_written_whole(given: &[RecordBuf], written: &[RecordBuf], args: &[&str]) {
    let kept: BTreeSet<String> = written.iter().map(name_of).collect();
    let (of_kept, dropped): (Vec<RecordBuf>, Vec<RecordBuf>) =
        given.iter().cloned().partition(|record| kept.contains(&name_of(record)));
    assert_every_record_written(&of_kept, written);
    if args.contains(&"--remove-duplicates") {
        return;
    }
    let (include_unmapped, include_invalid_umis) =
        (args.contains(&"--include-unmapped"), args.contains(&"--include-invalid-umis"));
    let primary = |r: &&RecordBuf| !r.flags().is_secondary() && !r.flags().is_supplementary();
    let filterable = |r: &RecordBuf| {
        let flags = r.flags();
        let bases_only = match r.data().get(&SamTag::RX.to_noodles_tag()) {
            Some(Value::String(umi)) => umi.iter().all(|b| b"ACGT-".contains(b)),
            _ => false,
        };
        let fully_unmapped =
            flags.is_unmapped() && (!flags.is_segmented() || flags.is_mate_unmapped());
        let mapq = r.mapping_quality().map_or(0, u8::from);
        (fully_unmapped && !include_unmapped)
            || flags.is_qc_fail()
            || (!flags.is_unmapped() && mapq == 0)
            || (!bases_only && !include_invalid_umis)
    };
    let filtered: BTreeSet<String> =
        dropped.iter().filter(primary).filter(|r| filterable(r)).map(name_of).collect();
    let dropped: BTreeSet<String> = dropped.iter().map(name_of).collect();
    assert_eq!(dropped, filtered, "a template was dropped that no filter drops");
}

/// A `dedup` run of [`dedup_file`]: its output and the records in it, its log, and its
/// `--metrics` file.
struct Deduped {
    output: PathBuf,
    records: Vec<RecordBuf>,
    logs: String,
    metrics: PathBuf,
}

/// Runs `dedup` (which joins by default) with `args` and `--metrics` on `input`, sorted, with one
/// and four threads, writing `{name}.*` in `dir`; requires the same bytes and the same metrics
/// from both and a template-coordinate order, and returns the one-thread run.
fn dedup_file(dir: &Path, name: &str, input: &Path, args: &[&str]) -> Deduped {
    let deduped = dedup_threads(dir, name, input, args);
    assert_bam_sorted(&deduped.output, "template-coordinate", Some("mi"));
    deduped
}

/// [`dedup_file`] without its check of the output's order, for a caller that checks it its own
/// way.
fn dedup_threads(dir: &Path, name: &str, input: &Path, args: &[&str]) -> Deduped {
    let runs = ["1", "4"].map(|threads| {
        let output = dir.join(format!("{name}.{threads}.bam"));
        let metrics = dir.join(format!("{name}.{threads}.metrics.txt"));
        let more = ["--threads", threads, "--metrics", p(&metrics)];
        let logs = run_dedup(input, &output, &[args, &more].concat());
        (output, logs, metrics)
    });
    let [(output, logs, metrics), (other, _, other_metrics)] = runs;
    assert_eq!(
        decompressed_records_without_pg(&output),
        decompressed_records_without_pg(&other),
        "the output must not depend on --threads"
    );
    assert_eq!(
        fs::read_to_string(&metrics).unwrap(),
        fs::read_to_string(&other_metrics).unwrap(),
        "the metrics must not depend on --threads"
    );
    let records = read_bam_output(&output).1;
    Deduped { output, records, logs, metrics }
}

/// Sorts `sam`, runs `dedup` on it with `args` ([`dedup_file`]: one and four threads give the same
/// bytes and metrics, and the output is in template-coordinate order), and returns the records
/// written.
fn dedup(sam: &str, args: &[&str]) -> Vec<RecordBuf> {
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, sam);
    dedup_file(dir.path(), "out", &input, args).records
}

/// `records` without their `tc` tags, the one field the two input orders write differently.
fn without_tc(records: Vec<RecordBuf>) -> Vec<RecordBuf> {
    let tc = SamTag::TC.to_noodles_tag();
    records
        .into_iter()
        .map(|mut record| {
            record.data_mut().remove(&tc);
            record
        })
        .collect()
}

/// The records `sam` holds, as written, before any sort or dedup.
fn sam_records(sam: &str) -> Vec<RecordBuf> {
    let mut reader = noodles::sam::io::Reader::new(sam.as_bytes());
    let header = reader.read_header().unwrap();
    reader.record_bufs(&header).map(Result::unwrap).collect()
}

/// Requires `output` to hold every record of `input`, once, and nothing else, each as it was
/// apart from its `MI`, its `tc` and its duplicate bit: a record dropped, written twice or
/// altered fails, which a count of the records cannot show.
fn assert_every_record_written(input: &[RecordBuf], output: &[RecordBuf]) {
    assert_eq!(
        record_inventory_unmarked(output),
        record_inventory_unmarked(input),
        "every record is written, unchanged"
    );
}

/// Asserts that `logs` give these counts of half-mapped templates.
fn assert_half_mapped(logs: &str, [seen, marked, ambiguous, late]: [u64; 4]) {
    let expected = DedupHalfMapped { seen, marked, ambiguous, late };
    assert_eq!(dedup_half_mapped(logs), Some(expected), "{logs}");
}

/// The number of times `logs` give `warning` with the count `n`, the whole message (the log
/// format puts `] ` before it): a count with an extra digit does not match.
fn warned(logs: &str, n: impl std::fmt::Display, warning: &str) -> usize {
    logs.matches(&format!("] {n} {warning}")).count()
}

/// [`dedup`] on `pairs`, stamped.
fn dedup_pairs(pairs: &[Pair], args: &[&str]) -> Vec<RecordBuf> {
    dedup(&sam_of(pairs, true), args)
}

/// The names of the templates marked as duplicates, all records of which must be marked.
fn marked(records: &[RecordBuf]) -> BTreeSet<String> {
    let names = |duplicate: bool| -> BTreeSet<String> {
        records.iter().filter(|r| r.flags().is_duplicate() == duplicate).map(name_of).collect()
    };
    assert!(names(true).is_disjoint(&names(false)), "a template is marked in part");
    names(true)
}

/// Whether the template called `half` is marked, which must be the only one marked, when every
/// record of `pairs` is written.
fn is_marked(pairs: &[Pair], args: &[&str]) -> bool {
    is_marked_writing(pairs, pairs, args)
}

/// [`is_marked`], when the records of `written` alone are, the filter dropping the rest of `pairs`.
fn is_marked_writing(pairs: &[Pair], written: &[Pair], args: &[&str]) -> bool {
    let records = dedup_pairs(pairs, args);
    assert_every_record_written(&sam_records(&sam_of(written, false)), &records);
    assert!(records.iter().all(|r| mi_of(r).is_some()));
    let marked = marked(&records);
    assert!(marked.iter().all(|name| name == "half"), "{marked:?}");
    !marked.is_empty()
}

// ---------------------------------------------------------------------------------------------
// Which half-mapped templates are copies
// ---------------------------------------------------------------------------------------------

#[rstest]
fn copies_of_either_end_are_marked(
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY, NO_UMI)] args: &[&str],
) {
    let full = Pair::full("AAAA-CCCC");
    assert!(is_marked(&[full.clone(), Pair::r1_only(LOWER, "AAAA-CCCC")], args), "lower end");
    assert!(is_marked(&[full, Pair::r2_only(UPPER, "AAAA-CCCC")], args), "upper end");
}

/// A held group of several families (`a`, `c`, `g`), each with a representative and some with a
/// duplicate, none a copy of the full pair beside them (another UMI): each representative is
/// written back at its place among its group's other templates, so the output stays in
/// template-coordinate order (which [`dedup`] requires), and only the families' own duplicates
/// are marked.
#[rstest]
fn a_held_group_of_several_families_is_written_in_order(
    #[values(IDENTITY, ADJACENCY, PAIRED)] args: &[&str],
) {
    let mut pairs = vec![Pair::full("TTTT-TTTT")];
    for (name, umi, quality) in [
        ("a1", "AAAA-CCCC", 'I'),
        ("a2", "AAAA-CCCC", '5'),
        ("g1", "GGGG-TTTT", 'I'),
        ("g2", "GGGG-TTTT", '5'),
        ("c1", "CCCC-GGGG", 'I'),
    ] {
        pairs.push(Pair::r1_only(LOWER, umi).named(name).quality(quality));
    }
    let records = dedup_pairs(&pairs, args);
    assert_every_record_written(&sam_records(&sam_of(&pairs, false)), &records);
    assert_eq!(marked(&records), BTreeSet::from(["a2".to_string(), "g2".to_string()]));
}

/// Five full pairs and three half-mapped templates at each end leave one template unmarked.
#[rstest]
fn a_deep_family_keeps_one_full_pair(
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY, NO_UMI)] args: &[&str],
) {
    let mut pairs: Vec<Pair> =
        (0..5).map(|i| Pair::full("ACGTACGTA-TTGCAAGCT").named(&format!("full{i}"))).collect();
    for i in 0..3 {
        let lower = Pair::r1_only(LOWER, "ACGTACGTA-TTGCAAGCT");
        let upper = Pair::r2_only(UPPER, "ACGTACGTA-TTGCAAGCT");
        pairs.extend([lower.named(&format!("lower{i}")), upper.named(&format!("upper{i}"))]);
    }
    let records = dedup_pairs(&pairs, args);
    assert_eq!(records.len(), 22);
    assert_every_record_written(&sam_records(&sam_of(&pairs, false)), &records);
    // `marked` requires a template's records to agree, so the one left is unmarked in both.
    let marked = marked(&records);
    let written: BTreeSet<String> = records.iter().map(name_of).collect();
    let unmarked: BTreeSet<&String> = written.difference(&marked).collect();
    assert_eq!(unmarked.len(), 1, "{unmarked:?}");
    assert!(unmarked.iter().all(|name| name.starts_with("full")));
}

/// A pair is never marked because of a half-mapped template, whatever their scores.
#[rstest]
fn a_pair_is_kept_over_a_better_half_mapped_template(
    #[values(PAIRED, IDENTITY, NO_UMI)] args: &[&str],
) {
    let pairs = [Pair::full("AAAA-CCCC").quality('#'), Pair::r1_only(LOWER, "AAAA-CCCC")];
    assert!(is_marked(&pairs, args));
}

/// The duplicate bit of a record's flags.
const DUPLICATE: u16 = 0x400;

/// The `(name, flags)` of every record, sorted.
fn flag_inventory(records: &[RecordBuf]) -> Vec<(String, u16)> {
    let mut all: Vec<_> = records.iter().map(|r| (name_of(r), u16::from(r.flags()))).collect();
    all.sort();
    all
}

/// `expected` as a sorted inventory.
fn sorted_inventory(expected: &[(&str, u16)]) -> Vec<(String, u16)> {
    let mut all: Vec<_> = expected.iter().map(|&(name, flags)| (name.to_string(), flags)).collect();
    all.sort();
    all
}

/// The text of the tag `tag` of `record`.
fn tag_text(record: &RecordBuf, tag: SamTag) -> Option<String> {
    record.data().get(&tag.to_noodles_tag()).map(|value| match value {
        noodles::sam::alignment::record_buf::data::field::Value::String(text) => text.to_string(),
        other => panic!("{tag:?} is not a string: {other:?}"),
    })
}

/// Requires that `records` hold exactly `expected` (every record's name and flags) and that
/// every record still has what it was written with: the read group `A`, the UMI, and, if its mate
/// is mapped, the mate's mapping quality 60 and CIGAR `10M` (and neither if it is not). Every
/// record has a molecule ID, and the two records of a template share it. Returns the molecule ID of
/// each template, for the caller to compare.
fn assert_inventory(
    records: &[RecordBuf],
    expected: &[(&str, u16)],
    umi: &str,
) -> BTreeMap<String, String> {
    assert_eq!(flag_inventory(records), sorted_inventory(expected));
    let mut molecules: BTreeMap<String, BTreeSet<String>> = BTreeMap::new();
    for record in records {
        let name = name_of(record);
        assert_eq!(tag_text(record, SamTag::RX).as_deref(), Some(umi), "{name}");
        assert_eq!(tag_text(record, SamTag::RG).as_deref(), Some("A"), "{name}");
        let mate_mapped = u16::from(record.flags()) & 0x8 == 0;
        let mapq = record
            .data()
            .get(&SamTag::MQ.to_noodles_tag())
            .map(noodles::sam::alignment::record_buf::data::field::Value::as_int);
        let cigar = tag_text(record, SamTag::MC);
        assert_eq!(mapq, mate_mapped.then_some(Some(60)), "MQ of {name}");
        assert_eq!(cigar.as_deref(), mate_mapped.then_some("10M"), "MC of {name}");
        molecules.entry(name).or_default().insert(mi_of(record).expect("a molecule ID"));
    }
    assert!(molecules.values().all(|mis| mis.len() == 1), "a template spans molecules");
    molecules.into_iter().map(|(name, mis)| (name, mis.into_iter().next().unwrap())).collect()
}

/// A half-mapped copy whose mapped end has an empty own segment still matches a pair whose other
/// segment is the same, at either end, whatever the input order: exactly the copy's two records
/// are marked, every other record keeps its flags, and no record is added or lost.
#[rstest]
#[case::r1_without_own_segment(
    Pair::r1_only(LOWER, "-CCCC"),
    "-CCCC",
    &[("full", 0x61), ("full", 0x91), ("half", 0x49 | DUPLICATE), ("half", 0x85 | DUPLICATE)],
)]
#[case::r2_without_own_segment(
    Pair::r2_only(UPPER, "AAAA-"),
    "AAAA-",
    &[("full", 0x61), ("full", 0x91), ("half", 0x65 | DUPLICATE), ("half", 0x99 | DUPLICATE)],
)]
fn a_copy_with_an_empty_own_segment_is_marked(
    #[case] half: Pair,
    #[case] umi: &str,
    #[case] expected: &[(&str, u16)],
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY)] args: &[&str],
) {
    let pairs = [Pair::full(umi), half];
    let joined = assert_inventory(&dedup_pairs(&pairs, args), expected, umi);
    // Without the join the copy is marked by nothing, and no record differs but that mark.
    let unjoined = dedup(&sam_of(&pairs, false), &[args, OPT_OUT].concat());
    let unmarked: Vec<_> =
        expected.iter().map(|&(name, flags)| (name, flags & !DUPLICATE)).collect();
    let unjoined = assert_inventory(&unjoined, &unmarked, umi);
    // The join marks the copy and assigns no molecule: every template keeps its molecule ID.
    assert_eq!(joined, unjoined, "the join changed a molecule ID");
}

/// The same at the far end of a pair across contigs, which `dedup` holds apart from the pairs on
/// one contig: the copy at the lower end or at the far end is marked, nothing else changes.
#[rstest]
#[case::r1_at_the_lower_end_without_own_segment(
    Pair::r1_only(LOWER, "-CCCC"),
    "-CCCC",
    &[("full", 0x61), ("full", 0x91), ("half", 0x49 | DUPLICATE), ("half", 0x85 | DUPLICATE)],
)]
#[case::r2_at_the_far_end_without_own_segment(
    Pair::r2_only(("chr3", 701, true), "AAAA-"),
    "AAAA-",
    &[("full", 0x61), ("full", 0x91), ("half", 0x65 | DUPLICATE), ("half", 0x99 | DUPLICATE)],
)]
fn a_copy_with_an_empty_own_segment_is_marked_across_contigs(
    #[case] half: Pair,
    #[case] umi: &str,
    #[case] expected: &[(&str, u16)],
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY)] args: &[&str],
) {
    let full = Pair::new("full", Some(LOWER), Some(("chr3", 701, true)), umi);
    let (records, _) = dedup_cross(&[full, half], args);
    assert_inventory(&records, expected, umi);
}

#[rstest]
#[case::other_umi(Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "GGGG-CCCC"))]
#[case::umi_of_the_other_end(Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "CCCC-AAAA"))]
#[case::empty_mapped_segment_other_segment_differs(
    Pair::full("-CCCC"),
    Pair::r1_only(LOWER, "-GGGG")
)]
#[case::n_in_the_other_segment(Pair::full("-CCCC"), Pair::r1_only(LOWER, "-CCNC"))]
#[case::no_bases_in_either_segment(Pair::full("-"), Pair::r1_only(LOWER, "-"))]
#[case::r1_without_own_segment_is_no_wildcard(
    Pair::full("AAAA-CCCC"),
    Pair::r1_only(LOWER, "-CCCC")
)]
#[case::r2_without_own_segment_is_no_wildcard(
    Pair::full("AAAA-CCCC"),
    Pair::r2_only(UPPER, "AAAA-")
)]
#[case::pair_without_own_segment_is_no_wildcard(
    Pair::full("-CCCC"),
    Pair::r1_only(LOWER, "AAAA-CCCC")
)]
#[case::other_position(Pair::full("AAAA-CCCC"), Pair::r1_only(("chr1", 502, false), "AAAA-CCCC"))]
#[case::other_strand(Pair::full("AAAA-CCCC"), Pair::r1_only(("chr1", 492, true), "AAAA-CCCC"))]
#[case::other_contig(Pair::full("AAAA-CCCC"), Pair::r1_only(("chr2", 501, false), "AAAA-CCCC"))]
#[case::other_library(
    Pair::full("AAAA-CCCC"),
    Pair::r1_only(LOWER, "AAAA-CCCC").read_group("B")
)]
#[case::other_cell(
    Pair::full("AAAA-CCCC").cell("ACGT"),
    Pair::r1_only(LOWER, "AAAA-CCCC").cell("TTTT")
)]
#[case::no_cell(Pair::full("AAAA-CCCC").cell("ACGT"), Pair::r1_only(LOWER, "AAAA-CCCC"))]
fn a_half_mapped_template_with_a_different_end_is_not_marked(
    #[case] full: Pair,
    #[case] half: Pair,
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY)] args: &[&str],
) {
    let pairs = [full, half];
    // The filter drops a template with an N in its UMI.
    let written: Vec<Pair> = pairs.iter().filter(|pair| !pair.umi.contains('N')).cloned().collect();
    assert!(!is_marked_writing(&pairs, &written, args));
}

#[rstest]
#[case::library(Pair::read_group, "A", "B")]
#[case::cell(Pair::cell, "AAAA", "ACGT")]
fn copies_are_found_within_a_library_and_cell(
    #[case] set: fn(Pair, &'static str) -> Pair,
    #[case] other: &'static str,
    #[case] own: &'static str,
    #[values(PAIRED, NO_UMI)] args: &[&str],
) {
    let pairs = [
        set(Pair::full("AAAA-CCCC").named("elsewhere"), other),
        set(Pair::full("AAAA-CCCC"), own),
        set(Pair::r1_only(LOWER, "AAAA-CCCC"), own),
    ];
    assert!(is_marked(&pairs, args));
}

/// Read groups with no `LB` and with `LB:unknown` are one library, which the sort splits in two, so
/// with both `dedup` warns and processes the file as with `--no-half-mapped-join`: each cell's
/// pairs of the two are copies of each other. With `LB:unknown` alone it joins, without the warning.
#[rstest]
fn read_groups_with_no_library_and_library_unknown_are_not_joined(
    #[values(true, false)] missing: bool,
) {
    let header = HEADER
        .replace("LB:l1", "LB:unknown")
        .replace("\tLB:l2", if missing { "" } else { "\tLB:unknown" });
    let mut pairs = vec![Pair::r1_only(LOWER, "AAAA-CCCC").cell("ACGT")];
    for (i, cell) in ["ACGT", "TTTT", "GGCC"].into_iter().enumerate() {
        pairs.push(Pair::full("AAAA-CCCC").cell(cell).named(&format!("a{i}")));
        pairs.push(Pair::full("AAAA-CCCC").cell(cell).named(&format!("b{i}")).read_group("B"));
    }
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, true).replace(HEADER, &header));

    // A molecule of both read groups has two sort keys, so the output's order is not checked.
    let joining = dedup_threads(dir.path(), "join", &input, IDENTITY);
    assert_eq!(joining.logs.contains("read groups with LB:unknown"), missing, "{}", joining.logs);
    let marked = marked(&joining.records);
    for i in 0..3 {
        let copies = [format!("a{i}"), format!("b{i}")];
        assert_eq!(copies.iter().filter(|name| marked.contains(*name)).count(), 1, "{marked:?}");
    }
    assert_eq!(marked.contains("half"), !missing, "{marked:?}");

    let opted_out = dedup_threads(dir.path(), "opt_out", &input, &[IDENTITY, OPT_OUT].concat());
    assert!(!opted_out.logs.contains("read groups with LB:unknown"), "{}", opted_out.logs);
    assert_eq!(joining.records == opted_out.records, missing);
}

#[rstest]
#[case::low_mapping_quality(Pair::full("AAAA-CCCC").mapq(0))]
#[case::qc_fail(Pair::full("AAAA-CCCC").extra_flags(0x200))]
#[case::n_in_umi(Pair::full("AAAA-CCNC"))]
fn a_filtered_pair_marks_nothing(#[case] filtered: Pair) {
    let args = [PAIRED, &["--min-map-q", "1"]].concat();
    let half = Pair::r1_only(LOWER, "AAAA-CCCC");
    assert!(!is_marked_writing(&[filtered, half.clone()], &[half], &args));
}

/// The warning `dedup` gives, after the count, for half-mapped templates that carry no stamp and
/// are not lone mates.
const UNSTAMPED_WARNING: &str = "half-mapped templates were not joined: they are not stamped (no \
     tc form from 'fgumi zipper' on them";

/// The fix the [`UNSTAMPED_WARNING`] names.
const UNSTAMPED_FIX: &str = "re-run 'fgumi zipper' (without those options), then 'fgumi sort \
     --order template-coordinate'";

/// Runs `dedup` on `input` with `args` and `extra`, `threads` threads and `--metrics`, returning
/// the decompressed output without `@PG`, the metrics text and the log.
fn dedup_bytes(
    dir: &TempDir,
    input: &Path,
    name: &str,
    args: &[&str],
    threads: &str,
) -> (Vec<u8>, String, String) {
    let (output, counts) =
        (dir.path().join(format!("{name}.bam")), dir.path().join(format!("{name}.txt")));
    let more = ["--threads", threads, "--metrics", p(&counts)];
    let logs = run_dedup(input, &output, &[args, &more].concat());
    (decompressed_records_without_pg(&output), fs::read_to_string(&counts).unwrap(), logs)
}

/// Unstamped input (no `tc` form from `fgumi zipper` on its half-mapped templates or pairs across
/// contigs) is deduplicated exactly as with `--no-half-mapped-join`: the same records, flags and
/// metrics, and one warning at the end that gives the count of half-mapped templates and the fix,
/// whatever the thread count. Input with no half-mapped template gives no warning.
#[rstest]
#[case::many_templates(many_templates(true), 225)]
#[case::across_contigs(cross_contig_copies(true), 10)]
#[case::no_half_mapped(vec![Pair::full("AAAA-CCCC")], 0)]
fn unstamped_input_is_deduplicated_as_with_the_opt_out(
    #[case] pairs: Vec<Pair>,
    #[case] half_mapped: u64,
    #[values(PAIRED, ADJACENCY, NO_UMI)] args: &[&str],
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, false));
    let (joined, joined_metrics, logs) = dedup_bytes(&dir, &input, "joined", args, threads);
    let (opt_out, opt_out_metrics, opt_out_logs) =
        dedup_bytes(&dir, &input, "opt_out", &[args, OPT_OUT].concat(), threads);
    assert!(joined == opt_out, "the records differ from the opt-out's");
    assert_eq!(joined_metrics, opt_out_metrics, "the metrics differ from the opt-out's");
    assert_eq!(
        warned(&logs, half_mapped, UNSTAMPED_WARNING),
        usize::from(half_mapped > 0),
        "{logs}"
    );
    assert_eq!(logs.matches(UNSTAMPED_FIX).count(), usize::from(half_mapped > 0), "{logs}");
    assert!(!opt_out_logs.contains(UNSTAMPED_WARNING), "{opt_out_logs}");
}

/// The stamped and the unstamped read the mixed-stamping warning for `noun` names in `logs`,
/// requiring exactly one such warning, with the fix.
fn mixed_stamping_warned(logs: &str, noun: &str) -> (String, String) {
    let start = format!("fgumi dedup: the input mixes stamped and unstamped {noun}: '");
    assert_eq!(logs.matches(&start).count(), 1, "{logs}");
    let rest = &logs[logs.find(&start).unwrap() + start.len()..];
    let (stamped, rest) = rest.split_once('\'').unwrap();
    let middle = " has a tc form that fgumi writes on such templates, '";
    let rest = rest.strip_prefix(middle).unwrap_or_else(|| panic!("{rest}"));
    let (unstamped, rest) = rest.split_once('\'').unwrap();
    assert!(rest.starts_with(" has none"), "{rest}");
    for text in [
        "so they are not joined to those copies",
        "run 'fgumi zipper' without those options before sorting to stamp them",
    ] {
        assert!(rest.contains(text), "missing {text}: {rest}");
    }
    (stamped.to_string(), unstamped.to_string())
}

/// The end-of-run warning for unstamped half-mapped templates, after the count, when the run
/// already warned that the input mixes stamped and unstamped ones: it refers to that warning
/// instead of repeating the causes and the fix ([`UNSTAMPED_WARNING`]).
const MIXED_UNSTAMPED_WARNING: &str = "half-mapped templates were not joined: they are the \
     unstamped ones of the input that mixes stamped and unstamped half-mapped templates (see the \
     warning above)";

/// [`assert_mixed_unstamped_count`] with this command's warnings.
fn assert_mixed_count(logs: &str, unstamped: usize) {
    assert_mixed_unstamped_count(logs, unstamped, MIXED_UNSTAMPED_WARNING, UNSTAMPED_WARNING);
}

/// A stream with one stamped and one unstamped half-mapped template, or pair across contigs, is
/// deduplicated, not refused, with `--no-half-mapped-join` too. Joining, it gets one warning
/// naming the stamped and the unstamped read; with `--no-half-mapped-join` (nothing marked as a
/// copy, so the mix changes nothing) it gets none.
#[rstest]
#[case::half_mapped(
    Pair::r1_only(("chr1", 900, false), "GGGG-TTTT").named("unstamped"),
    "half-mapped templates"
)]
#[case::across_contigs(
    Pair::new("unstamped", Some(("chr1", 900, false)), Some(("chr2", 701, true)), "GGGG-TTTT"),
    "pairs across contigs"
)]
fn a_stream_mixing_stamped_and_unstamped_templates_warns(
    #[case] unstamped: Pair,
    #[case] noun: &str,
    #[values(false, true)] opt_out: bool,
) {
    let extra = if opt_out { OPT_OUT } else { &[][..] };
    let stamped = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("stamped"),
        Pair::new("stamped", Some(LOWER), Some(("chr3", 701, true)), "AAAA-CCCC"),
    ];
    // One stamped template of the kind, beside the unstamped one.
    let stamped = if noun == "pairs across contigs" { &stamped[2..] } else { &stamped[..2] };
    let mut sam = sam_of(stamped, true);
    unstamped.write_sam(&mut sam, false);
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam);
    let logs = run_dedup(&input, &dir.path().join("out.bam"), &[PAIRED, extra].concat());
    if opt_out {
        assert!(!logs.contains("mixes stamped and unstamped"), "{logs}");
    } else {
        assert_eq!(
            mixed_stamping_warned(&logs, noun),
            ("stamped".to_string(), "unstamped".to_string())
        );
    }
}

/// The stamped and the unstamped templates of [`a_mixed_stream_marks_only_its_stamped_copies`],
/// as `fgumi clip` leaves them when it unmaps a read of a pair in stamped output: copies of the
/// pair `full` both stamped (`scopy`, and 300 more to force a spill under a small budget) and
/// not (`ucopy`); an unstamped copy of another molecule (`uother`); a stamped pair across contigs
/// with a stamped copy (`cross`, `xcopy`); an unstamped pair across contigs with an unstamped copy
/// (`ucross`, `ucrosscopy`) and a stamped one (`sxcopy`), whose only match is unstamped.
fn mixed_stream() -> (Vec<Pair>, Vec<Pair>) {
    let (cross_lower, cross_far) = (("chr1", 1_000, false), ("chr3", 5_000, true));
    let mut stamped = vec![
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("scopy"),
        Pair::new("cross", Some(cross_lower), Some(cross_far), "GGGG-TTTT"),
        Pair::r1_only(cross_lower, "GGGG-TTTT").named("xcopy"),
        Pair::r1_only(("chr2", 301, false), "CCCC-GGGG").named("sxcopy"),
    ];
    for i in 0..300 {
        stamped.push(Pair::r1_only(LOWER, "AAAA-CCCC").named(&format!("scopy{i:03}")));
    }
    let unstamped = vec![
        Pair::r1_only(LOWER, "AAAA-CCCC").named("ucopy"),
        Pair::r2_only(("chr1", 901, true), "TTTT-GGGG").named("uother"),
        Pair::new("ucross", Some(("chr2", 301, false)), Some(("chr3", 801, true)), "CCCC-GGGG"),
        Pair::r1_only(("chr2", 301, false), "CCCC-GGGG").named("ucrosscopy"),
    ];
    (stamped, unstamped)
}

/// A stream that mixes stamped and unstamped templates of both kinds is deduplicated, not
/// refused: the stamped templates are marked exactly as in the stamped templates alone, and the
/// unstamped ones exactly as `--no-half-mapped-join` marks them alone (records, flags, `tc` and
/// molecules; only molecule numbering differs). A stamped copy is not marked as a copy of an
/// unstamped pair. The output is the same whatever the threads and memory budget (one that
/// spills), is in sort order, and one warning per kind names a stamped and an unstamped read of
/// it; the end-of-run count of the unstamped half-mapped templates refers to that warning.
#[rstest]
fn a_mixed_stream_marks_only_its_stamped_copies(#[values(PAIRED, NO_UMI)] args: &[&str]) {
    let (stamped, unstamped) = mixed_stream();
    let expected = {
        let (stamped_dir, unstamped_dir) = (TempDir::new().unwrap(), TempDir::new().unwrap());
        let stamped_in = sort_sam(&stamped_dir, &sam_of(&stamped, true));
        let stamped_out = stamped_dir.path().join("out.bam");
        run_dedup(&stamped_in, &stamped_out, args);
        let unstamped_in = sort_sam(&unstamped_dir, &sam_of(&unstamped, false));
        let unstamped_out = unstamped_dir.path().join("out.bam");
        run_dedup(&unstamped_in, &unstamped_out, &[args, OPT_OUT].concat());
        let mut expected = molecule_inventory(&read_bam_output(&stamped_out).1);
        for (record, count) in molecule_inventory(&read_bam_output(&unstamped_out).1) {
            *expected.entry(record).or_default() += count;
        }
        expected
    };
    let mut sam = sam_of(&stamped, true);
    for pair in &unstamped {
        pair.write_sam(&mut sam, false);
    }
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam);
    let names = |pairs: &[Pair]| -> BTreeSet<String> {
        pairs.iter().map(|pair| pair.name.clone()).collect()
    };
    let outputs = [("1", "4GiB"), ("4", "4GiB"), ("1", "256KiB"), ("4", "256KiB")].map(
        |(threads, memory)| {
            let output = dir.path().join(format!("out.{threads}.{memory}.bam"));
            let more = ["--threads", threads, "--max-memory", memory];
            let logs = run_dedup(&input, &output, &[args, &more[..]].concat());
            assert_eq!(spilled(&logs).records > 0, memory == "256KiB", "{logs}");
            for noun in ["half-mapped templates", "pairs across contigs"] {
                let (s, u) = mixed_stamping_warned(&logs, noun);
                assert!(names(&stamped).contains(&s), "{s} is not stamped");
                assert!(names(&unstamped).contains(&u), "{u} is stamped");
            }
            // `ucopy`, `uother` and `ucrosscopy`.
            assert_mixed_count(&logs, 3);
            output
        },
    );
    let bytes = decompressed_records_without_pg(&outputs[0]);
    for output in &outputs[1..] {
        assert!(decompressed_records_without_pg(output) == bytes, "{output:?} differs");
    }
    assert_bam_sorted(&outputs[0], "template-coordinate", Some("mi"));
    let records = read_bam_output(&outputs[0]).1;
    assert_eq!(molecule_inventory(&records), expected);
    let marked = marked(&records);
    assert!(marked.contains("scopy") && marked.contains("xcopy"), "{marked:?}");
    for name in ["sxcopy", "ucopy", "uother", "ucross", "full", "cross"] {
        assert!(!marked.contains(name), "{name} is marked: {marked:?}");
    }
}

/// A stamped and an unstamped pair across contigs at the same two ends, next to each other in the
/// sorted input, are two position groups: only the stamped one marks a stamped half-mapped
/// template at their shared end. With `--no-half-mapped-join` nothing is marked, and the two pairs
/// are one position group, written in molecule order; that order is not checked here, since it can
/// differ from template-coordinate order when the group's records have different sort keys.
#[rstest]
#[case::the_unstamped_pair_matches("CCCC", "AAAA", false)]
#[case::the_stamped_pair_matches("AAAA", "CCCC", true)]
fn an_unstamped_pair_beside_a_stamped_one_marks_no_copy(
    #[case] stamped_umi: &str,
    #[case] unstamped_umi: &str,
    #[case] expected: bool,
    #[values(false, true)] opt_out: bool,
) {
    let cross = |name, umi| Pair::new(name, Some(CROSS_LOWER), Some(CROSS_FAR), umi);
    let half = Pair::r1_only(CROSS_LOWER, "AAAA");
    let pairs = [cross("stamped", stamped_umi), half, cross("unstamped", unstamped_umi)];
    let mut sam = sam_of(&pairs[..2], true);
    pairs[2].write_sam(&mut sam, false);
    let records = if opt_out {
        let dir = TempDir::new().unwrap();
        let args = [IDENTITY, OPT_OUT].concat();
        dedup_threads(dir.path(), "out", &sort_sam(&dir, &sam), &args).records
    } else {
        dedup(&sam, IDENTITY)
    };
    assert_every_record_written(&sam_records(&sam), &records);
    let marks = if expected && !opt_out { names(&["half"]) } else { BTreeSet::new() };
    assert_eq!(marked(&records), marks);
}

/// Stamped output in which `fgumi clip` unmapped a fully clipped read of a pair (`victim`) mixes
/// stamped and unstamped half-mapped templates. `dedup` deduplicates it, whatever the threads,
/// with one warning naming the stamped `scopy` and the unstamped `victim`: `scopy` is marked as a
/// copy of `full`; `victim`, a copy of `full` too, is deduplicated as with `--no-half-mapped-join`,
/// alone at its end, and left unmarked.
#[test]
fn clip_output_mixing_stamping_is_deduplicated_with_a_warning() {
    let dir = TempDir::new().unwrap();
    let input = clipped_mixed_input(dir.path());
    let outputs = ["1", "4"].map(|threads| {
        let output = dir.path().join(format!("out.{threads}.bam"));
        let logs = run_dedup(&input, &output, &[PAIRED, &["--threads", threads]].concat());
        assert_eq!(
            mixed_stamping_warned(&logs, "half-mapped templates"),
            ("scopy".to_string(), "victim".to_string())
        );
        assert_mixed_count(&logs, 1);
        output
    });
    assert!(
        decompressed_records_without_pg(&outputs[0])
            == decompressed_records_without_pg(&outputs[1]),
        "the output must not depend on --threads"
    );
    let records = read_bam_output(&outputs[0]).1;
    assert!(records.iter().any(|r| name_of(r) == "victim" && r.flags().is_unmapped()));
    assert_eq!(marked(&records), BTreeSet::from(["scopy".to_string()]));
}

/// A half-mapped R2 is where the pair has its R1, so they are from opposite strands. With UMIs,
/// strands are deduplicated separately whatever the strategy. Without, like Picard, they are not.
#[rstest]
#[case::paired(PAIRED, false)]
#[case::identity(IDENTITY, false)]
#[case::edit(EDIT, false)]
#[case::adjacency(ADJACENCY, false)]
#[case::no_umi(NO_UMI, true)]
fn opposite_strands_are_separate_only_with_umis(
    #[case] args: &[&str],
    #[case] strands_together: bool,
) {
    let other_strand = [Pair::full("AAAA-CCCC"), Pair::r2_only(LOWER, "CCCC-AAAA")];
    assert_eq!(is_marked(&other_strand, args), strands_together);

    let same_strand = [Pair::flipped("CCCC-AAAA"), Pair::r2_only(LOWER, "CCCC-AAAA")];
    assert!(is_marked(&same_strand, args));

    let both_mapped = [Pair::full("AAAA-CCCC"), Pair::flipped("CCCC-AAAA").named("half")];
    // Two full pairs from opposite strands are duplicates only without UMIs, where the equal
    // scores leave the first by name unmarked.
    let expected: BTreeSet<String> =
        if strands_together { BTreeSet::from(["half".to_string()]) } else { BTreeSet::new() };
    assert_eq!(marked(&dedup_pairs(&both_mapped, args)), expected);
}

#[rstest]
#[case::exact("AAAACC", 0, true)]
#[case::one_mismatch_not_allowed("AAAACT", 0, false)]
#[case::one_mismatch_allowed("AAAACT", 1, true)]
#[case::two_mismatches_not_allowed("AAAATT", 1, false)]
#[case::two_mismatches_allowed("AAAATT", 2, true)]
#[case::longer("AAAACCG", 1, false)]
#[case::lower_case("aaaacc", 0, true)]
fn umis_are_compared_within_the_edits(
    #[case] umi: &str,
    #[case] edits: u32,
    #[case] expected: bool,
    #[values("paired", "edit", "adjacency")] strategy: &str,
) {
    let edits = edits.to_string();
    let half = Pair::r1_only(LOWER, &format!("{umi}-GGGGGG"));
    let full = Pair::full("AAAACC-GGGGGG");
    assert_eq!(is_marked(&[full, half], &["--strategy", strategy, "--edits", &edits]), expected);
}

#[rstest]
#[case::same("AAAACCCC", true)]
#[case::lower_case("aaaacccc", true)]
#[case::one_mismatch("AAAACCCT", false)]
#[case::shorter("AAAACCC", false)]
#[case::long("ACGTTACGTTACGTTACGTT", true)]
fn a_single_umi_is_compared_whole(#[case] umi: &str, #[case] expected: bool) {
    let full = if umi.len() > 8 { umi } else { "AAAACCCC" };
    assert_eq!(is_marked(&[Pair::full(full), Pair::r1_only(LOWER, umi)], IDENTITY), expected);
}

#[rstest]
#[case::identity(IDENTITY, false)]
#[case::adjacency(ADJACENCY, true)]
fn long_umis_are_compared_base_by_base(#[case] args: &[&str], #[case] expected: bool) {
    let pairs = [Pair::full("ACGTTACGTTACGTTACGTT"), Pair::r1_only(LOWER, "ACGTTACGTTACGTTACGTA")];
    assert_eq!(is_marked(&pairs, args), expected);
}

/// With `--min-umi-length`, single UMIs are compared over the length of the shorter one.
#[rstest]
#[case::shorter("ACGTAC", true)]
#[case::longer("ACGTACGTAC", true)]
#[case::shorter_and_different("ACGTCC", false)]
fn single_umis_are_truncated_under_min_umi_length(
    #[case] umi: &str,
    #[case] expected: bool,
    #[values("identity", "adjacency")] strategy: &str,
) {
    let args = ["--strategy", strategy, "--edits", "0", "--min-umi-length", "6"];
    assert_eq!(is_marked(&[Pair::full("ACGTACGT"), Pair::r1_only(LOWER, umi)], &args), expected);
}

/// UMIs are compared only with UMIs whose dash-delimited segments have the same lengths, except
/// under `--min-umi-length`, which compares their bases.
#[rstest]
#[case::whole_and_segments("ACGTCCCC", &[], false)]
#[case::other_segment_lengths("ACG-TCCCC", &[], false)]
#[case::same_bases("ACGTCCCC", &["--min-umi-length", "8"], true)]
#[case::segment_bases_only("ACGTTTTT", &["--min-umi-length", "4"], false)]
fn umis_are_compared_with_the_same_dash_layout(
    #[case] umi: &str,
    #[case] extra: &[&str],
    #[case] expected: bool,
    #[values("edit", "adjacency")] strategy: &str,
) {
    let args = [&["--strategy", strategy, "--edits", "1"], extra].concat();
    assert_eq!(is_marked(&[Pair::full("ACGT-CCCC"), Pair::r1_only(LOWER, umi)], &args), expected);
}

/// A UMI of three or more segments is compared whole, with its dashes in the same places.
#[rstest]
#[case::same("AA-CC-GG", true)]
#[case::two_mismatches("AA-CC-TT", true)]
#[case::dash_moved("AAC-C-GG", false)]
fn umis_of_more_than_two_segments_are_compared_whole(#[case] umi: &str, #[case] expected: bool) {
    let args = ["--strategy", "edit", "--edits", "2"];
    assert_eq!(is_marked(&[Pair::full("AA-CC-GG"), Pair::r1_only(LOWER, umi)], &args), expected);
}

/// The ends of a pair whose reads are on one strand are told apart by position.
#[rstest]
#[case::r1_at_its_end(Pair::r1_only(("chr1", 501, false), "AAAACCCC"), true)]
#[case::r2_at_its_end(Pair::r2_only(("chr1", 701, false), "AAAACCCC"), true)]
#[case::r1_at_the_r2_end(Pair::r1_only(("chr1", 701, false), "AAAACCCC"), false)]
fn the_ends_of_a_pair_on_one_strand_are_told_apart(#[case] half: Pair, #[case] expected: bool) {
    let full =
        Pair::new("full", Some(("chr1", 501, false)), Some(("chr1", 701, false)), "AAAACCCC");
    assert_eq!(is_marked(&[full, half], IDENTITY), expected);
}

/// A template whose UMI is an error on a copy's is a copy too, as `group` joins it.
#[test]
fn a_copy_is_reached_through_another_copy() {
    let args = ["--strategy", "edit", "--edits", "1"];
    let pairs = [
        Pair::full("AAAAAA-CCCCCC"),
        Pair::r1_only(LOWER, "AAAAAT-CCCCCC").named("near").quality('5'),
        Pair::r1_only(LOWER, "AAAATT-CCCCCC").named("far"),
    ];
    assert_eq!(marked(&dedup_pairs(&pairs, &args)), names(&["far", "near"]));
}

/// Families of half-mapped templates that match no pair keep their best template.
#[rstest]
fn half_mapped_templates_without_a_pair_are_deduplicated_with_each_other(
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY, NO_UMI)] args: &[&str],
    #[values(true, false)] elsewhere: bool,
) {
    let mut pairs = vec![
        Pair::r1_only(LOWER, "GGGG-TTTT").named("worse").quality('5'),
        Pair::r1_only(LOWER, "GGGG-TTTT").named("better"),
    ];
    if elsewhere {
        let (r1, r2) = (Some(("chr1", 502, false)), Some(UPPER));
        pairs.push(Pair::new("full", r1, r2, "GGGG-TTTT"));
    }
    let records = dedup_pairs(&pairs, args);
    assert_eq!(marked(&records), BTreeSet::from(["worse".to_string()]));
    let mis: BTreeSet<_> = records.iter().filter(|r| name_of(r) != "full").map(mi_of).collect();
    assert_eq!(mis.len(), 1, "one family");
}

/// A family that is a copy of a pair is marked whole.
#[test]
fn a_family_of_copies_is_marked_whole() {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("worse").quality('5'),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("better"),
    ];
    let both = BTreeSet::from(["better", "worse"].map(String::from));
    assert_eq!(marked(&dedup_pairs(&pairs, IDENTITY)), both);
}

#[test]
fn unpaired_and_unmapped_templates_are_not_marked() {
    let mut sam =
        sam_of(&[Pair::full("AAAA-CCCC"), Pair::new("unmapped", None, None, "AAAA-CCCC")], false);
    sam.push_str(
        "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC\n",
    );
    let records = dedup(&sam, &["--strategy", "identity", "--include-unmapped"]);
    assert_eq!(records.len(), 5);
    assert_every_record_written(&sam_records(&sam), &records);
    assert!(marked(&records).is_empty());
}

#[test]
fn a_pair_without_mc_is_still_an_error() {
    let dir = TempDir::new().unwrap();
    let no_mc = Pair::full("AAAA-CCCC").named("half").without_mate_cigar();
    let input = sort_sam(&dir, &sam_of(&[Pair::full("AAAA-CCCC"), no_mc], false));
    let output = dir.path().join("out.bam");
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["dedup", "-i", p(&input), "-o", p(&output), "--strategy", "identity"])
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("requires MC tags"));
}

/// The SAM line of a lone mate (a mapped read at `LOWER` whose unmapped mate is absent from the
/// input) with `umi`, carrying the "first" `tc` a stamped pair's mapped read has if `stamp`.
fn lone_mate_line(umi: &str, stamp: bool) -> String {
    let tc = if stamp { format!("\ttc:B:i,{}", tc_text(first_tc(LOWER))) } else { String::new() };
    format!(
        "lone\t73\tchr1\t501\t60\t10M\t=\t501\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:{umi}{tc}\n"
    )
}

/// A lone mate (a mapped read whose unmapped mate is absent from the input) is never matched with
/// the pairs, since zipper cannot stamp it, and is deduplicated with the unpaired fragments at its
/// end, so the input written stamped or not gives the same records and the same metrics (with one
/// and four threads alike, in template-coordinate order). One that kept the "first" `tc` of a
/// stamped pair (its unmapped mate was removed after zipper) is not matched with the pairs either.
/// A fragment the filter rejects at its end (an N in its UMI, or a mapping quality under
/// `--min-map-q`) is counted as rejected once, whether or not the lone mate is deduplicated again
/// with the fragments there.
#[rstest]
#[case::copy_of_a_pair(Some(Pair::full("AAAA-CCCC")), &[], false, PAIRED, &[])]
#[case::beside_a_fragment(None, &[("single", "AAAA-CCCC", 60)], false, IDENTITY, &["single"])]
#[case::copy_of_a_pair_with_a_stamp(Some(Pair::full("AAAA-CCCC")), &[], true, PAIRED, &[])]
#[case::beside_a_fragment_with_a_stamp(
    None, &[("single", "AAAA-CCCC", 60)], true, IDENTITY, &["single"],
)]
#[case::beside_a_rejected_fragment_with_a_stamp(
    None, &[("single", "AAAA-CCCC", 60), ("bad", "AANA-CCCC", 60)], true, IDENTITY, &["single"],
)]
#[case::beside_a_low_quality_fragment_with_a_stamp(
    None, &[("single", "AAAA-CCCC", 60), ("low", "AAAA-CCCC", 0)], true,
    &["--strategy", "identity", "--min-map-q", "1"], &["single"],
)]
#[case::beside_only_a_rejected_fragment_with_a_stamp(
    None, &[("bad", "AANA-CCCC", 60)], true, IDENTITY, &[],
)]
fn a_lone_mate_is_never_matched(
    #[case] pair: Option<Pair>,
    #[case] fragments: &[(&str, &str, u8)],
    #[case] lone_stamp: bool,
    #[case] args: &[&str],
    #[case] expected: &[&str],
) {
    let run_order = |stamp: bool| {
        let mut sam = sam_of(pair.as_slice(), stamp);
        sam.push_str(&lone_mate_line("AAAA-CCCC", stamp && lone_stamp));
        for (name, umi, mapq) in fragments {
            writeln!(
                sam,
                "{name}\t0\tchr1\t501\t{mapq}\t10M\t*\t0\t0\tACGTACGTAC\t5555555555\tRG:Z:A\t\
                 RX:Z:{umi}"
            )
            .unwrap();
        }
        let dir = TempDir::new().unwrap();
        let input = sort_sam(&dir, &sam);
        let Deduped { records, metrics, .. } = dedup_file(dir.path(), "out", &input, args);
        (without_tc(records), fs::read_to_string(metrics).unwrap())
    };
    let (unstamped, unstamped_metrics) = run_order(false);
    let (stamped, stamped_metrics) = run_order(true);
    assert_eq!(unstamped, stamped, "the two inputs write different records");
    assert_eq!(unstamped_metrics, stamped_metrics, "the two inputs give different metrics");
    let expected: BTreeSet<String> = expected.iter().map(ToString::to_string).collect();
    assert_eq!(marked(&unstamped), expected);
}

/// An unstamped half-mapped template whose primaries carry a `tc` fgumi does not read (a stale
/// two-primary one), at the end of a lone mate that kept the "first" `tc`, does not keep the lone
/// mate from being deduplicated with the fragments there: the group of the tail at that end is
/// read as the fragments' part of its position group before the late template's `tc` is
/// rewritten, so the fragment is marked as a copy of the lone mate, in its molecule.
#[test]
fn a_stale_tc_at_a_lone_mates_end_does_not_keep_it_from_the_fragments() {
    let mut sam = sam_of(
        &[Pair::new("full", Some(("chr1", 600, false)), Some(("chr1", 800, true)), "GGGG-GGGG")],
        true,
    );
    sam.push_str(&lone_mate_line("AAAA-CCCC", true));
    sam.push_str(
        "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\t5555555555\tRG:Z:A\tRX:Z:AAAA-CCCC\n",
    );
    for (flags, cigar, mapq) in [(73, "10M", 60), (133, "*", 0)] {
        writeln!(
            sam,
            "stale\t{flags}\tchr1\t501\t{mapq}\t{cigar}\t=\t501\t0\tACGTACGTAC\tIIIIIIIIII\t\
             RG:Z:A\tRX:Z:CCCC-CCCC\tMC:Z:10M\ttc:B:i,0,501,0,0,310,1"
        )
        .unwrap();
    }
    let records = dedup(&sam, IDENTITY);
    assert_eq!(marked(&records), BTreeSet::from(["single".to_string()]));
    let mi = |name: &str| records.iter().find(|r| name_of(r) == name).and_then(mi_of);
    assert_eq!(mi("single"), mi("lone"), "the fragment is in the lone mate's molecule");
}

/// A lone mate that kept the "first" `tc` is deduplicated with the unpaired fragments at its end
/// whatever lies between them in the stamped sort (the full pairs of its contig, which stamped
/// input puts between the head and the fragments), as one position group: a fragment marked as a
/// copy of the lone mate or not, and a lone mate with no fragment left alone.
#[rstest]
#[case::pair_between(
    &[Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")], Some("AAAA-CCCC"),
    &["half", "single"], true,
)]
#[case::no_pair_between(&[], Some("AAAA-CCCC"), &["single"], true)]
#[case::pair_without_a_copy(&[Pair::full("AAAA-CCCC")], Some("AAAA-CCCC"), &["single"], true)]
#[case::pair_between_other_umi(
    &[Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")], Some("GGGG-CCCC"), &["half"],
    false,
)]
#[case::no_fragment(
    &[Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")], None, &["half"], false,
)]
fn a_stamped_lone_mate_is_deduplicated_with_the_fragments_at_its_end(
    #[case] pairs: &[Pair],
    #[case] fragment_umi: Option<&str>,
    #[case] expected: &[&str],
    #[case] same_family: bool,
) {
    let run = || {
        let dir = TempDir::new().unwrap();
        let mut sam = sam_of(pairs, true);
        sam.push_str(&lone_mate_line("AAAA-CCCC", true));
        if let Some(umi) = fragment_umi {
            writeln!(
                sam,
                "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\t5555555555\tRG:Z:A\tRX:Z:{umi}"
            )
            .unwrap();
        }
        let input = sort_sam(&dir, &sam);
        let deduped = dedup_file(dir.path(), "out", &input, IDENTITY);
        (deduped.records, metrics(&deduped.metrics))
    };
    let (stamped, counts) = run();
    let expected: BTreeSet<String> = expected.iter().map(ToString::to_string).collect();
    assert_eq!(marked(&stamped), expected);
    assert_eq!(counts.duplicate_templates, expected.len() as u64, "{counts:?}");
    let mi = |name: &str| stamped.iter().find(|r| name_of(r) == name).and_then(mi_of);
    if fragment_umi.is_some() {
        assert_eq!(mi("lone") == mi("single"), same_family, "lone mate and fragment families");
    }
}

/// Lone mates that kept the "first" `tc` and fragments at several ends, some ends with both, some
/// with one kind only, around the full pairs of their contig: a fragment is marked only where a
/// lone mate with the same UMI scores higher at its end.
#[test]
fn stamped_lone_mates_and_fragments_at_several_ends_are_deduplicated_together() {
    let run = || {
        let stamp = true;
        let dir = TempDir::new().unwrap();
        let mut sam = sam_of(&[Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")], stamp);
        for (end, pos, lone, fragment) in [
            (0, 501, true, true),
            (1, 601, true, false),
            (2, 701, false, true),
            (3, 801, true, true),
            (4, 901, true, true),
        ] {
            if lone {
                let tc = if stamp {
                    let site = ("chr1", pos, false);
                    format!("\ttc:B:i,{}", tc_text(first_tc(site)))
                } else {
                    String::new()
                };
                // The last end's lone mate has another UMI than its fragment.
                let umi = if end == 4 { "GGGG-CCCC" } else { "AAAA-CCCC" };
                writeln!(
                    sam,
                    "lone{end}\t73\tchr1\t{pos}\t60\t10M\t=\t{pos}\t0\tACGTACGTAC\tIIIIIIIIII\t\
                     RG:Z:A\tRX:Z:{umi}{tc}"
                )
                .unwrap();
            }
            if fragment {
                writeln!(
                    sam,
                    "single{end}\t0\tchr1\t{pos}\t60\t10M\t*\t0\t0\tACGTACGTAC\t5555555555\t\
                     RG:Z:A\tRX:Z:AAAA-CCCC"
                )
                .unwrap();
            }
        }
        // A full pair after the head, between the stamped lone mates and the fragments.
        let input = sort_sam(&dir, &sam);
        let deduped = dedup_file(dir.path(), "out", &input, IDENTITY);
        (deduped.records, metrics(&deduped.metrics))
    };
    let (stamped, counts) = run();
    let expected: BTreeSet<String> =
        ["half", "single0", "single3"].iter().map(ToString::to_string).collect();
    assert_eq!(marked(&stamped), expected);
    assert_eq!(counts.duplicate_templates, 3, "{counts:?}");
}

/// A lone mate at chr1:100 with `umi` and base qualities `quality`, stamped with the "first" `tc`.
fn stamped_lone_mate(name: &str, umi: &str, quality: char) -> String {
    let tc = tc_text(first_tc(("chr1", 100, false)));
    let quals = quality.to_string().repeat(10);
    format!(
        "{name}\t73\tchr1\t100\t60\t10M\t=\t100\t0\tACGTACGTAC\t{quals}\tRG:Z:A\tRX:Z:{umi}\t\
         tc:B:i,{tc}\n"
    )
}

/// The SAM text of lone mates that kept the "first" `tc` at chr1:100 (`a1`..`a3` with one UMI,
/// `b1` one edit away with lower qualities), fragments `f1` and `f2` there with `b1`'s UMI and the
/// lowest qualities, and a pair `p1` after them.
fn lone_mates_with_fragments_input() -> String {
    let mut sam = sam_of(
        &[Pair::new("p1", Some(("chr1", 5_000, false)), Some(("chr1", 5_200, true)), "CCCC-CCCC")],
        true,
    );
    for name in ["a1", "a2", "a3"] {
        sam.push_str(&stamped_lone_mate(name, "AAAAAAAA", 'I'));
    }
    sam.push_str(&stamped_lone_mate("b1", "AAAAAAAT", '?'));
    for name in ["f1", "f2"] {
        writeln!(
            sam,
            "{name}\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\t++++++++++\tRG:Z:A\t\
             RX:Z:AAAAAAAT"
        )
        .unwrap();
    }
    sam
}

/// Lone mates that kept the "first" `tc`, deduplicated again with the fragments at their end, keep
/// one unmarked template in every family: a lone mate marked when its group was first
/// deduplicated alone is not taken for a copy an earlier join marked. Under `adjacency` the
/// fragments split the lone mates' family, so `b1`, a duplicate of `a1` alone, leads a family of
/// its own with the fragments. Every family keeps exactly one template, and
/// `--remove-duplicates` writes exactly the unmarked records.
#[rstest]
fn lone_mates_deduplicated_with_fragments_keep_one_template_per_family(
    #[values(ADJACENCY, IDENTITY, EDIT)] args: &[&str],
) {
    let sam = lone_mates_with_fragments_input();
    let records = dedup(&sam, args);
    let mut families: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    for record in records.iter().filter(|r| !r.flags().is_secondary()) {
        let mi = mi_of(record).expect("every template has a molecule");
        let family = families.entry(mi.split('/').next().unwrap().to_string()).or_default();
        if record.flags().is_duplicate() { family.1 += 1 } else { family.0 += 1 }
    }
    for (mi, (kept, _)) in &families {
        // p1 keeps its two records; every other template is one record.
        let expected =
            if records.iter().any(|r| name_of(r) == "p1" && mi_of(r).as_ref() == Some(mi)) {
                2
            } else {
                1
            };
        assert_eq!(*kept, expected, "family {mi} keeps one template: {families:?}");
    }
    let removed = dedup(&sam, &[args, &["--remove-duplicates"]].concat());
    let kept: Vec<RecordBuf> =
        records.iter().filter(|r| !r.flags().is_duplicate()).cloned().collect();
    assert_eq!(
        record_inventory_unmarked(&removed),
        record_inventory_unmarked(&kept),
        "--remove-duplicates writes the unmarked records"
    );
}

/// The SAM text of a full pair, a half-mapped copy `half` at its lower end, an unmapped read `lone`
/// at chr1:600 whose mapped mate was removed after stamping (it kept the "first" `tc`), and, if
/// `cross`, a stamped pair across contigs from chr1 to chr2.
fn lone_unmapped_read_input(cross: bool) -> String {
    let mut pairs = vec![Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")];
    if cross {
        pairs.push(Pair::new(
            "cross",
            Some(("chr1", 800, false)),
            Some(("chr2", 100, true)),
            "GGGG-TTTT",
        ));
    }
    let mut sam = sam_of(&pairs, true);
    sam.push_str(&lone_unmapped_line(("chr1", 600, false), "AAAA-CCCC"));
    sam
}

/// An unmapped read whose mapped mate was removed after stamping keeps the "first" `tc` and sorts
/// at the head of its contig; kept by `--include-unmapped`, it is held with the head (written in
/// the tail, not counted late, as it is not half-mapped), not taken for a group of the tail: the
/// half-mapped copy before it is still marked, and a stamped pair across contigs after it is in
/// its place.
#[rstest]
#[case::alone(false)]
#[case::before_a_pair_across_contigs(true)]
fn a_lone_unmapped_read_stamped_first_stays_in_the_head(#[case] cross: bool) {
    let sam = lone_unmapped_read_input(cross);
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam);
    let Deduped { records, logs, .. } =
        dedup_file(dir.path(), "out", &input, &[PAIRED, &["--include-unmapped"]].concat());
    assert_eq!(marked(&records), BTreeSet::from(["half".to_string()]));
    assert_every_record_written(&sam_records(&sam), &records);
    assert_half_mapped(&logs, [1, 1, 0, 0]);
    assert!(!logs.contains(LONE_WARNING), "{logs}");
}

/// An unmapped read whose mapped mate was removed after stamping (`lone`, kept by
/// `--include-unmapped`) still carries the "first" `tc`; on a contig without pairs it shares its
/// position group with a fragment at its mate's end (`single`), which is not a head template, so
/// the group is taken as a group of the tail. It is written there with the one-primary form at
/// that end, as `group` defers it, not with the "first" form, which sorts it at the head of its
/// contig, before `h`: every record is written, the same bytes and metrics with one and four
/// threads, and the output is in template-coordinate order by position. The order is checked
/// without the `MI` lane: `dedup --include-unmapped` writes the lone read, which is not
/// half-mapped and so not deduplicated, without an `MI`, after `single`, which has one at the same
/// key, while the sort puts a record without `MI` first, so `fgumi sort --verify` with the `MI`
/// lane fails on this output. That happens with `--no-half-mapped-join` and on unstamped input
/// too, so it is not the join's doing.
#[test]
fn a_lone_unmapped_read_stamped_first_beside_a_fragment_sorts_at_its_end() {
    let mut sam = sam_of(&[Pair::r1_only(("chr1", 300, false), "GGGG-TTTT").named("h")], true);
    let end = ("chr1", 501, false);
    sam.push_str(&lone_unmapped_line(end, "AAAA-CCCC"));
    sam.push_str(
        "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC\n",
    );
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam);
    let args = [IDENTITY, &["--include-unmapped"]].concat();
    let Deduped { output, records, .. } = dedup_threads(dir.path(), "out", &input, &args);
    assert_every_record_written(&sam_records(&sam), &records);
    let lone = records.iter().find(|r| name_of(r) == "lone").unwrap();
    assert_eq!(tc_of(lone), Some(max_tc(end)));
    let mi = SamTag::MI.to_noodles_tag();
    let without_mi = rewrite(&dir, &output, |records| {
        for record in records.iter_mut() {
            record.data_mut().remove(&mi);
        }
    });
    assert_bam_sorted(&without_mi, "template-coordinate", Some("none"));
}

/// Runs `group` with `args` and `--verify` on `input` into `{name}.bam` in `dir`, requiring a
/// template-coordinate order, and returns the records written, its `half_mapped_late` and the
/// output.
fn group_with(
    dir: &Path,
    name: &str,
    input: &Path,
    args: &[&str],
) -> (Vec<RecordBuf>, u64, PathBuf) {
    let (output, metrics) = (dir.join(format!("{name}.bam")), dir.join(format!("{name}.txt")));
    let args = [args, &["--verify", "--grouping-metrics", p(&metrics)]].concat();
    run_and_capture_logs("group", input, &output, &args);
    assert_bam_sorted(&output, "template-coordinate", Some("mi"));
    (read_bam_output(&output).1, grouping_metrics(&metrics).half_mapped_late, output)
}

/// A lone mate that kept the "first" `tc` (`lone`, its unmapped mate removed after stamping) is
/// written the same wherever it sits, by `group` and `dedup` alike: beside a fragment at its end
/// (`single`) or not, beside a stamped half-mapped template held at its end (`half`, another UMI,
/// so a head group that is not lone mates only) or not, on a contig with a pair (`p1`) or not.
/// Held with the head, deferred by `group`, or taken with the fragment as a group of the tail (on a
/// contig without pairs), it gets the one-primary form at its end and is counted late once, so the
/// output passes `fgumi sort --verify` with every record written; a second run on the output counts
/// nothing late, writes it the same, gives the same molecules (the lone mate and the fragment at
/// its end, when there is one, are one molecule; `half` and `p1` are their own) and (in `dedup`)
/// marks the same templates: the fragment, a copy of the lone mate, when there is one. `dedup` used
/// to remove its `tc` when a fragment shared its group on a contig without pairs, so a second run
/// counted it late again.
#[rstest]
fn a_lone_mate_keyed_first_is_written_the_same_wherever_it_sits(
    #[values("group", "dedup")] command: &str,
    #[values(false, true)] fragment: bool,
    #[values(false, true)] half: bool,
    #[values(false, true)] pair: bool,
) {
    let mut pairs: Vec<Pair> = Vec::new();
    if pair {
        pairs.push(Pair::new(
            "p1",
            Some(("chr1", 5_000, false)),
            Some(("chr1", 5_200, true)),
            "CCCC-CCCC",
        ));
    }
    if half {
        pairs.push(Pair::r1_only(LOWER, "GGTT-GGTT"));
    }
    let mut sam = sam_of(&pairs, true);
    sam.push_str(&lone_mate_line("AAAA-CCCC", true));
    if fragment {
        sam.push_str(
            "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\t5555555555\tRG:Z:A\t\
             RX:Z:AAAA-CCCC\n",
        );
    }
    if half {
        // The `half` axis stamps a template at the lone mate's site only by a shared constant.
        let mapped_site = |name: &str| {
            let sites: BTreeSet<_> = sam_records(&sam)
                .iter()
                .filter(|r| name_of(r) == name && !r.flags().is_unmapped())
                .map(|r| (r.reference_sequence_id(), r.alignment_start()))
                .collect();
            assert_eq!(sites.len(), 1, "{name}: {sites:?}");
            sites.into_iter().next().unwrap()
        };
        assert_eq!(mapped_site("half"), mapped_site("lone"), "half is at the lone mate's site");
    }
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam);
    let run = |name: &str, input: &Path| match command {
        "dedup" => {
            let deduped = dedup_file(dir.path(), name, input, IDENTITY);
            let late = late_logged(&deduped.logs).expect("a late count");
            (deduped.records, late, deduped.output)
        }
        _ => group_with(dir.path(), name, input, IDENTITY),
    };
    let (first, first_late, first_output) = run("first", &input);
    let (second, second_late, _) = run("second", &first_output);
    assert_every_record_written(&sam_records(&sam), &first);
    assert_eq!((first_late, second_late), (1, 0), "counted late once");
    for (label, records) in [("first", &first), ("second", &second)] {
        let lone = records.iter().find(|r| name_of(r) == "lone").expect("the lone mate");
        assert_eq!(tc_of(lone), Some(max_tc(LOWER)), "{label}");
    }
    let mut expected_molecules =
        vec![if fragment { names(&["lone", "single"]) } else { names(&["lone"]) }];
    if half {
        expected_molecules.push(names(&["half"]));
    }
    if pair {
        expected_molecules.push(names(&["p1"]));
    }
    let expected_molecules: BTreeSet<BTreeSet<String>> = expected_molecules.into_iter().collect();
    assert_eq!(molecules(&first), expected_molecules, "the first run's molecules");
    assert_eq!(molecules(&second), expected_molecules, "the second run's molecules");
    assert_eq!(molecule_inventory(&second), molecule_inventory(&first), "the records");
    let expected: BTreeSet<String> = if fragment && command == "dedup" {
        BTreeSet::from(["single".to_string()])
    } else {
        BTreeSet::new()
    };
    assert_eq!(marked(&first), expected, "the first run");
    assert_eq!(marked(&second), expected, "the second run");
}

/// A lone mate that kept the "first" `tc` shares the head of its contig with a half-mapped copy of
/// a pair, and sorts beside it: the copy is still marked and the lone mate is not, whatever the
/// lone mate's UMI.
#[rstest]
fn a_stamped_lone_mate_beside_a_half_mapped_copy_is_left_unmarked(
    #[values("AAAA-CCCC", "GGGG-CCCC")] lone_umi: &str,
) {
    let pairs = [Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")];
    let mut sam = sam_of(&pairs, true);
    sam.push_str(&lone_mate_line(lone_umi, true));
    assert_eq!(marked(&dedup(&sam, PAIRED)), BTreeSet::from(["half".to_string()]));
}

/// A half-mapped pair an earlier join left unmatched (one-primary `tc`) is passed through: the
/// pair it sits after is not the one it was matched against, so matching it again could only
/// change what the earlier run decided.
#[test]
fn a_leftover_of_an_earlier_join_is_passed_through() {
    let pairs = [Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC").leftover()];
    let records = dedup(&sam_of(&pairs, true), PAIRED);
    assert!(marked(&records).is_empty());
}

/// A half-mapped pair an earlier join resolved (one-primary `tc`) keeps the duplicate flag that
/// run gave it, every record of it, and is counted a duplicate; one without the flag stays
/// unmarked. `dedup` on its own output therefore marks the same templates.
#[rstest]
#[case::marked(true)]
#[case::unmarked(false)]
fn a_resolved_half_mapped_pair_keeps_its_duplicate_flag(
    #[case] duplicate: bool,
    #[values(PAIRED, IDENTITY, NO_UMI)] args: &[&str],
) {
    let resolved = Pair::r1_only(LOWER, "GGGG-TTTT").named("resolved").leftover();
    let resolved = if duplicate { resolved.extra_flags(0x400) } else { resolved };
    let pairs = [Pair::full("AAAA-CCCC"), resolved];
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, true));
    let (output, counts) = (dir.path().join("out.bam"), dir.path().join("m.txt"));
    run_dedup(&input, &output, &[args, &["--metrics", p(&counts)]].concat());
    let expected: BTreeSet<String> =
        duplicate.then(|| "resolved".to_string()).into_iter().collect();
    assert_eq!(marked(&read_bam_output(&output).1), expected);
    let counts = metrics(&counts);
    let columns = (counts.unique_templates, counts.duplicate_templates, counts.duplicate_reads);
    let duplicates = u64::from(duplicate);
    assert_eq!(columns, (2 - duplicates, duplicates, 2 * duplicates), "{counts:?}");
}

/// A half-mapped pair an earlier join left unmatched, an unpaired fragment (which scores lower)
/// and a lone mate share a pair's end, the leftover with the pair's UMI: the fragment and the lone
/// mate are deduplicated apart from the leftover (with each other, so the lower-scoring fragment
/// is marked as a duplicate of the lone mate, and by nothing else), so
/// a family that is marked whole holds no fragment. The leftover is passed through unmatched.
#[rstest]
#[case::fragment(true, false, &[])]
#[case::lone_mate(false, true, &[])]
#[case::both(true, true, &["single"])]
fn a_leftover_is_deduplicated_apart_from_fragments_and_lone_mates(
    #[case] fragment: bool,
    #[case] lone: bool,
    #[case] expected: &[&str],
    #[values(IDENTITY, PAIRED)] args: &[&str],
) {
    let pairs = [Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC").leftover()];
    let mut sam = sam_of(&pairs, true);
    if fragment {
        sam.push_str(
            "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\t5555555555\tRG:Z:A\t\
             RX:Z:AAAA-CCCC\n",
        );
    }
    if lone {
        sam.push_str(&lone_mate_line("AAAA-CCCC", false));
    }
    let expected: BTreeSet<String> = expected.iter().map(ToString::to_string).collect();
    assert_eq!(marked(&dedup(&sam, args)), expected);
}

/// The end is the unclipped 5' position, so a soft-clipped copy still matches, whichever its
/// strand and clip, and whether the full pair's own read is clipped (its mate's `MC` says so).
/// `half` is a half-mapped pair: its mapped read's flags, position and CIGAR, and the flags of its
/// unmapped mate (which carries the mapped read's CIGAR as `MC`).
#[rstest]
#[case::forward_leading_clip("10M", (73, 133, 504, "3S7M"))]
#[case::reverse_trailing_clip("10M", (153, 101, 701, "7M3S"))]
#[case::forward_copy_of_a_pair_clipped_at_its_mate("7M3S", (73, 133, 501, "10M"))]
#[case::reverse_copy_of_a_clipped_end("7M3S", (153, 101, 701, "10M"))]
#[case::reverse_clipped_copy_of_a_clipped_end("7M3S", (153, 101, 701, "7M3S"))]
fn clipped_ends_match_by_unclipped_position(
    #[case] r2_cigar: &str,
    #[case] half: (u16, u16, u32, &str),
) {
    let tail = "ACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC";
    let mut sam = HEADER.to_string();
    writeln!(sam, "full\t99\tchr1\t501\t60\t10M\t=\t701\t0\t{tail}\tMC:Z:{r2_cigar}\tMQ:i:60")
        .unwrap();
    writeln!(sam, "full\t147\tchr1\t701\t60\t{r2_cigar}\t=\t501\t0\t{tail}\tMC:Z:10M\tMQ:i:60")
        .unwrap();
    let (mapped, unmapped, pos, cigar) = half;
    // Stamped as `fgumi zipper` stamps it: the "first" form of `tc`, at the unclipped 5' end.
    let tc = if mapped & 0x10 == 0 { "0,501,0,-1,0,0" } else { "0,710,1,-1,0,0" };
    writeln!(sam, "half\t{mapped}\tchr1\t{pos}\t60\t{cigar}\t=\t{pos}\t0\t{tail}\ttc:B:i,{tc}")
        .unwrap();
    writeln!(
        sam,
        "half\t{unmapped}\tchr1\t{pos}\t0\t*\t=\t{pos}\t0\t{tail}\tMC:Z:{cigar}\ttc:B:i,{tc}"
    )
    .unwrap();
    assert_eq!(marked(&dedup(&sam, PAIRED)), BTreeSet::from(["half".to_string()]));
}

/// Secondary and supplementary records of a copy are marked and removed with it.
#[test]
fn all_records_of_a_copy_go_with_it() {
    let mut sam = sam_of(&[Pair::full("AAAA-CCCC")], false);
    let tail = "ACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC";
    // Stamped as `fgumi zipper` stamps it: every record with the "first" form of `tc`.
    let tc = "tc:B:i,0,501,0,-1,0,0";
    writeln!(sam, "half\t73\tchr1\t501\t60\t10M\t=\t501\t0\t{tail}\t{tc}").unwrap();
    writeln!(sam, "half\t133\tchr1\t501\t0\t*\t=\t501\t0\t{tail}\tMC:Z:10M\tMQ:i:60\t{tc}")
        .unwrap();
    writeln!(sam, "half\t2121\tchr2\t9001\t60\t10M\tchr1\t501\t0\t{tail}\t{tc}").unwrap();
    writeln!(sam, "half\t329\tchr3\t9001\t0\t10M\tchr1\t501\t0\t{tail}\t{tc}").unwrap();

    let records = dedup(&sam, PAIRED);
    assert_eq!(records.len(), 6);
    assert_every_record_written(&sam_records(&sam), &records);
    assert_eq!(marked(&records), BTreeSet::from(["half".to_string()]));

    let removed = dedup(&sam, &["--strategy", "paired", "--remove-duplicates"]);
    assert_eq!(removed.len(), 2);
    assert!(removed.iter().all(|r| name_of(r) == "full"));
}

/// Pairs and half-mapped templates at many positions, so that they fall in different batches.
#[rstest]
fn copies_in_other_batches_are_marked_at_any_thread_count() {
    let stamp = true;
    let mut pairs = Vec::new();
    for i in 0..600u32 {
        let contig = ["chr1", "chr2", "chr3"][(i % 3) as usize];
        let lower = Some((contig, 1_000 + 37 * i, false));
        let upper = Some((contig, 1_300 + 37 * i, true));
        pairs.push(Pair::new(&format!("full{i}"), lower, upper, "ACGTAC-TGCATG"));
        pairs.push(match i % 3 {
            0 => Pair::new(&format!("copy{i}"), lower, None, "ACGTAC-TGCATG"),
            1 => Pair::new(&format!("copy{i}"), None, upper, "ACGTAC-TGCATG"),
            _ => Pair::new(&format!("other{i}"), lower, None, "GTGTGT-TGCATG"),
        });
    }
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, stamp));
    let outputs = ["1", "2", "8"].map(|threads| {
        let output = dir.path().join(format!("{threads}.bam"));
        run_dedup(&input, &output, &[PAIRED, &["--threads", threads]].concat());
        output
    });
    let bytes = outputs.each_ref().map(|output| decompressed_records_without_pg(output));
    assert_eq!(bytes[0], bytes[1]);
    assert_eq!(bytes[0], bytes[2]);

    let marked = marked(&read_bam_output(&outputs[2]).1);
    assert_eq!(marked.len(), 400);
    assert!(marked.iter().all(|name| name.starts_with("copy")));
}

/// Reads the metrics file at `path` as its typed rows.
fn read_rows<T: serde::de::DeserializeOwned>(path: &Path) -> Vec<T> {
    DelimFile::default().read_tsv(path).expect("a readable metrics file")
}

/// Reads the aggregate metrics row.
fn metrics(path: &Path) -> DeduplicationMetrics {
    read_rows::<DeduplicationMetrics>(path)
        .into_iter()
        .find(|row| row.library == "All Reads")
        .expect("aggregate row")
}

#[rstest]
fn copies_are_counted_as_duplicate_orphans(
    #[values(false, true)] remove: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("copy"),
        Pair::r1_only(LOWER, "GGGG-CCCC").named("other"),
    ];
    let input = sort_sam(&dir, &sam_of(&pairs, true));
    let file = |name: &str| dir.path().join(name);
    let (output, counts, families) = (file("out.bam"), file("m.txt"), file("f.txt"));
    let mut args = vec!["--strategy", "identity", "--threads", threads];
    args.extend(["--metrics", p(&counts), "--family-size-histogram", p(&families)]);
    if remove {
        args.push("--remove-duplicates");
    }
    run_dedup(&input, &output, &args);

    let names: BTreeSet<String> = read_bam_output(&output).1.iter().map(name_of).collect();
    assert_eq!(names.contains("copy"), !remove);
    assert!(names.contains("full") && names.contains("other"));

    let counts = metrics(&counts);
    let columns = (
        counts.filtered_templates,
        counts.total_templates,
        counts.unique_templates,
        counts.duplicate_templates,
        counts.total_reads,
        counts.unique_reads,
        counts.duplicate_reads,
        counts.mapped_pairs,
        counts.duplicate_pairs,
        counts.mapped_orphans,
        counts.duplicate_orphans,
        counts.unmapped_pairs,
    );
    assert_eq!(columns, (0, 3, 2, 1, 6, 4, 2, 1, 0, 2, 1, 2), "{counts:?}");
    let families = read_rows::<FamilySizeMetrics>(&families);
    let first = families.first().expect("a family size row");
    assert_eq!((first.family_size, first.count), (1, 3), "{families:?}");
}

/// The metrics of marked copies: a family of two copies, a copy with a supplementary record (a
/// record of its template that is counted as a read and marked with it), and a copy beside an
/// unpaired fragment at its end (deduplicated apart from it and not marked). Each template is one
/// half-mapped pair of two records, except where it has a supplementary record.
#[rstest]
#[case::family_of_two_copies(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("copy1"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("copy2"),
    ],
    false,
    // templates, unique, duplicate; reads, unique, duplicate; supplementary; orphans, duplicate
    (3, 1, 2, 6, 2, 4, 0, 2, 2),
)]
#[case::copy_with_a_supplementary_record(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("copy").with_supplementary(("chr2", 9001, false)),
    ],
    false,
    (2, 1, 1, 5, 2, 3, 1, 1, 1),
)]
#[case::copy_beside_a_fragment(
    vec![Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC").named("copy")],
    true,
    (3, 2, 1, 5, 3, 2, 0, 2, 1),
)]
fn the_metrics_of_marked_copies_count_all_their_records(
    #[case] pairs: Vec<Pair>,
    #[case] fragment: bool,
    #[case] expected: (u64, u64, u64, u64, u64, u64, u64, u64, u64),
) {
    let dir = TempDir::new().unwrap();
    let mut sam = sam_of(&pairs, true);
    if fragment {
        sam.push_str(
            "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\t5555555555\tRG:Z:A\t\
             RX:Z:AAAA-CCCC\n",
        );
    }
    let input = sort_sam(&dir, &sam);
    let (output, counts) = (dir.path().join("out.bam"), dir.path().join("m.txt"));
    run_dedup(&input, &output, &[IDENTITY, &["--metrics", p(&counts)]].concat());
    let m = metrics(&counts);
    let columns = (
        m.total_templates,
        m.unique_templates,
        m.duplicate_templates,
        m.total_reads,
        m.unique_reads,
        m.duplicate_reads,
        m.supplementary_reads,
        m.mapped_orphans,
        m.duplicate_orphans,
    );
    assert_eq!(columns, expected, "{m:?}");
    let names = marked(&read_bam_output(&output).1);
    assert!(names.iter().all(|name| name.starts_with("copy")), "{names:?}");
}

/// Where the pairs of two duplicate sets have the template's end and UMI, it is a copy of one of
/// them, and marked.
#[rstest]
fn a_copy_of_either_of_two_sets_is_marked(#[values(PAIRED, IDENTITY, NO_UMI)] args: &[&str]) {
    let longer = Pair::new("longer", Some(LOWER), Some(("chr1", 801, true)), "AAAA-CCCC");
    let pairs = [Pair::full("AAAA-CCCC"), longer, Pair::r1_only(LOWER, "AAAA-CCCC")];
    assert!(is_marked(&pairs, args));
}

/// A template as close to the UMIs of two sets of pairs at one position is marked, and joins the
/// two no more than a closer one does: neither pair is marked.
#[rstest]
fn two_sets_as_close_are_not_bridged(#[values(PAIRED, ADJACENCY)] args: &[&str]) {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::full("GGTT-CCCC").named("other"),
        Pair::r2_only(UPPER, "AATT-CCCC"),
    ];
    assert!(is_marked(&pairs, &[args, &["--edits", "2"]].concat()));
    let closer = [Pair::full("AAAA-CCCC"), Pair::full("GGTT-CCCC").named("other")];
    let closer = [&closer[..], &[Pair::r2_only(UPPER, "AAAT-CCCC")]].concat();
    assert!(is_marked(&closer, &[args, &["--edits", "2"]].concat()));
}

/// What the pairs at a half-mapped template's end say of it.
#[derive(Debug, Clone, Copy)]
enum CopyOf {
    /// It is a copy of one molecule.
    One,
    /// It is as close to several.
    Several,
    /// It is within the edits of none.
    None,
}

/// With two molecules within the edits at the copy's mapped end, the copy is taken, under
/// `--strategy paired`, as one of the molecule closer in the segment of that end, then in the
/// whole UMI, and under any other strategy (whose UMI segments need not be those read with R1 and
/// R2) as one of the molecule closer in the whole UMI. As close to both, it is marked too, and
/// logged so. The copy's UMI is `AAAA-CCCC`, read by its mapped R1 at the lower end (`AAAA` its
/// segment), with 2 edits. `m1`, `m2` and `m3` are distinct molecules, since their upper ends
/// differ. The cases whose two columns differ tell the rankings apart:
/// `equal_whole_segment_decides` and `same_whole_segment_decides` are as close in the whole UMI,
/// so only the segment decides; in `segment_beats_a_whole_tie` (with `m3`, upper end at 901) `m2`
/// and `m3` are closer in the whole UMI but tie there.
#[rstest]
#[case::one_in_range("AAAA-CGGG", Some("AAAT-CCCC"), None, CopyOf::One, CopyOf::One)]
#[case::equal_segment_whole_decides("AAAA-CCCG", Some("AAAA-CCGG"), None, CopyOf::One, CopyOf::One)]
#[case::exact_tie("AAAT-CCCC", Some("AAAG-CCCC"), None, CopyOf::Several, CopyOf::Several)]
#[case::whole_over_edits_excluded("AAAA-GGGC", None, None, CopyOf::None, CopyOf::None)]
#[case::equal_whole_segment_decides(
    "AAAA-CCGG",
    Some("AATA-CCCG"),
    None,
    CopyOf::One,
    CopyOf::Several
)]
#[case::same_whole_segment_decides(
    "AAAA-CCCG",
    Some("AAAT-CCCC"),
    None,
    CopyOf::One,
    CopyOf::Several
)]
#[case::segment_beats_a_whole_tie(
    "AAAA-CCGG",
    Some("AAAT-CCCC"),
    Some("AAAG-CCCC"),
    CopyOf::One,
    CopyOf::Several
)]
fn molecules_rank_by_mapped_end_segment_first_only_under_paired(
    #[case] m1: &str,
    #[case] m2: Option<&str>,
    #[case] m3: Option<&str>,
    #[case] under_paired: CopyOf,
    #[case] under_others: CopyOf,
    #[values(PAIRED, ADJACENCY, EDIT)] strategy: &[&str],
) {
    let expected = if strategy == PAIRED { under_paired } else { under_others };
    let mut pairs = vec![Pair::full(m1).named("m1")];
    pairs.extend(m2.map(|m2| Pair::new("m2", Some(LOWER), Some(("chr1", 801, true)), m2)));
    pairs.extend(m3.map(|m3| Pair::new("m3", Some(LOWER), Some(("chr1", 901, true)), m3)));
    pairs.push(Pair::r1_only(LOWER, "AAAA-CCCC"));
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, true));
    let (output, counts) = (dir.path().join("out.bam"), dir.path().join("m.txt"));
    let args = [strategy, &["--edits", "2", "--metrics", p(&counts)]].concat();
    let logs = run_dedup(&input, &output, &args);
    let (copies, several) = match expected {
        CopyOf::One => (1, 0),
        CopyOf::Several => (1, 1),
        CopyOf::None => (0, 0),
    };
    let expected = if copies == 1 { names(&["half"]) } else { BTreeSet::new() };
    assert_eq!(marked(&read_bam_output(&output).1), expected);
    assert_half_mapped(&logs, [1, copies, several, 0]);
    assert_eq!(metrics(&counts).duplicate_orphans, copies);
}

/// `--edits` bounds the whole UMI, both segments together, as it does for pairs; the segments must
/// have the same lengths, and under `--strategy paired` the molecule closest in the segment of the
/// mapped end, then in the whole UMI, is the one copied (as close to two, it is a copy of either).
#[rstest]
#[case::other_segment_beyond_the_edits(
    Pair::r1_only(LOWER, "AATTAA-GGGGGG"),
    &["AAAAAA-CCCCCC"],
    false
)]
#[case::both_segments_within_the_edits(
    Pair::r1_only(LOWER, "AATAAA-CCCCCT"),
    &["AAAAAA-CCCCCC"],
    true
)]
#[case::exact_beside_one_beyond_the_edits(
    Pair::r1_only(LOWER, "AAAAAA-GGGGGG"),
    &["AAAAAA-CCCCCC", "AAAAAA-GGGGGG"],
    true
)]
#[case::closer_in_all(
    Pair::r1_only(LOWER, "AAAAAA-CCCCCT"),
    &["AAAAAA-CCCCCC", "AAAAAA-CCTTTT"],
    true
)]
#[case::as_close_in_all(
    Pair::r1_only(LOWER, "AAAAAA-CCCCTT"),
    &["AAAAAA-CCCCCC", "AAAAAA-CCTTTT"],
    true
)]
#[case::other_segment_length(Pair::r1_only(LOWER, "AAAAAA-CCCCC"), &["AAAAAA-CCCCCC"], false)]
#[case::beyond_the_edits_at_the_mapped_end(
    Pair::r1_only(LOWER, "ATTTAA-CCCCCC"),
    &["AAAAAA-CCCCCC"],
    false
)]
fn the_whole_umi_is_compared(
    #[case] half: Pair,
    #[case] molecules_at_end: &[&str],
    #[case] expected: bool,
) {
    let mut pairs: Vec<Pair> = molecules_at_end
        .iter()
        .enumerate()
        .map(|(i, known)| Pair::full(known).named(&format!("full{i}")))
        .collect();
    pairs.push(half);
    assert_eq!(is_marked(&pairs, &["--strategy", "paired", "--edits", "2"]), expected);
}

/// Input in template-coordinate order from another tool, unstamped, with half-mapped templates
/// after the pairs of their contig, is deduplicated as with `--no-half-mapped-join`: no copy is
/// marked, and one warning gives the count and the fix.
#[test]
fn input_sorted_by_another_tool_is_not_joined_and_warns() {
    let dir = TempDir::new().unwrap();
    let header = HEADER.replace("SO:unsorted", "SO:unsorted\tGO:query\tSS:template-coordinate");
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::new("later", Some(("chr1", 601, false)), Some(UPPER), "GGGG-TTTT"),
        Pair::r1_only(LOWER, "AAAA-CCCC"),
    ];
    let input = dir.path().join("other.sam");
    fs::write(&input, sam_of(&pairs, false).replace(HEADER, &header)).unwrap();
    let deduped = dir.path().join("dedup.bam");
    let logs = run_dedup(&input, &deduped, PAIRED);
    assert!(marked(&read_bam_output(&deduped).1).is_empty());
    assert_eq!(warned(&logs, 1, UNSTAMPED_WARNING), 1, "{logs}");
    assert!(logs.contains(UNSTAMPED_FIX), "{logs}");
}

/// `runall` ending at its dedup stage writes the same records as `sort` then `dedup`, with and
/// without cell barcodes, on stamped input.
#[rstest]
fn runall_dedup_marks_copies(
    #[values(false, true)] cells: bool,
    #[values("1", "4")] threads: &str,
) {
    let stamp = true;
    let dir = TempDir::new().unwrap();
    let file = |name: &str| dir.path().join(name);
    let mut pairs = Vec::new();
    for i in 0..300u32 {
        let contig = ["chr1", "chr2"][(i % 2) as usize];
        let lower = Some((contig, 1_000 + 37 * i, false));
        let upper = Some((contig, 1_300 + 37 * i, true));
        let umi = ["ACGTAC-TGCATG", "CATCAT-GGATCC"][(i / 5 % 2) as usize];
        let cell = ["AAAA", "CCCC"][(i % 3 % 2) as usize];
        let mut group = vec![Pair::new(&format!("full{i}"), lower, upper, umi)];
        match i % 3 {
            0 => group.push(Pair::new(&format!("copy{i}"), lower, None, umi)),
            1 => group.push(Pair::new(&format!("copy{i}"), None, upper, umi)),
            _ => group.push(Pair::new(&format!("other{i}"), lower, None, "GTGTGT-GTGTGT")),
        }
        pairs.extend(group.into_iter().map(|pair| if cells { pair.cell(cell) } else { pair }));
    }
    let unsorted = file("in.sam");
    fs::write(&unsorted, sam_of(&pairs, stamp)).unwrap();
    let (sorted, staged, fused) = (file("sorted.bam"), file("staged.bam"), file("fused.bam"));
    sort(&unsorted, &sorted, &[]);
    run_dedup(&sorted, &staged, &[PAIRED, &["--threads", threads]].concat());
    let mut args = vec!["runall", "--start-from", "sort", "--stop-after", "dedup"];
    args.extend(["-i", p(&unsorted), "-o", p(&fused), "--threads", threads]);
    args.extend(["--dedup::strategy", "paired"]);
    run(&args);
    let staged = read_bam_output(&staged).1;
    let expected = marked(&staged);
    assert_eq!(expected.len(), 200);
    assert!(expected.iter().all(|name| name.starts_with("copy")));
    assert_eq!(
        read_bam_output(&fused).1,
        staged,
        "runall and sort then dedup write the same records"
    );
}

/// A fully mapped pair whose other record is absent from the input marks nothing: its missing
/// read could not be told from one that was never sequenced, and `group` joins nothing to it.
#[rstest]
fn a_pair_without_its_mate_record_marks_nothing(
    #[values(0, 1)] kept: usize,
    #[values(true, false)] lower: bool,
    #[values(PAIRED, NO_UMI)] args: &[&str],
) {
    let stamp = true;
    let mut full = String::new();
    Pair::full("AAAA-CCCC").write_sam(&mut full, false);
    let half =
        if lower { Pair::r1_only(LOWER, "AAAA-CCCC") } else { Pair::r2_only(UPPER, "AAAA-CCCC") };
    let mut sam = sam_of(&[half], stamp);
    writeln!(sam, "{}", full.lines().nth(kept).unwrap()).unwrap();
    assert_eq!(marked(&dedup(&sam, args)), BTreeSet::new());
}

#[test]
fn the_duplication_ladder_counts_copies() {
    let stamp = true;
    let dir = TempDir::new().unwrap();
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("copy"),
        Pair::r1_only(LOWER, "GGGG-CCCC").named("other"),
    ];
    let input = sort_sam(&dir, &sam_of(&pairs, stamp));
    let (output, ladder) = (dir.path().join("out.bam"), dir.path().join("ladder.txt"));
    let args =
        ["--strategy", "paired", "--duplication-ladder", p(&ladder), "--ladder-interval", "1"];
    run_dedup(&input, &output, &args);
    let rows = read_rows::<DuplicationLadderMetrics>(&ladder);
    let last = rows.last().expect("a ladder row");
    assert_eq!(last.templates_seen, 3);
    assert!((last.duplicate_fraction - 1.0 / 3.0).abs() < 1e-6);
}

/// Templates passed through untouched neither mark copies nor are marked as copies.
#[rstest]
#[case::unmapped("--include-unmapped")]
#[case::invalid_umis("--include-invalid-umis")]
fn copies_are_marked_among_templates_passed_through(#[case] flag: &str) {
    let stamp = true;
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC"),
        Pair::new("unmapped", None, None, "AAAA-CCCC"),
        Pair::r1_only(LOWER, "AANA-CCCC").named("invalid"),
        Pair::new(
            "invalid_pair",
            Some(("chr2", 501, false)),
            Some(("chr2", 701, true)),
            "GGNG-TTTT",
        ),
        Pair::r2_only(("chr2", 701, true), "GGAG-TTTT").named("near_invalid"),
    ];
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, stamp));
    let output = dir.path().join("out.bam");
    run_dedup(&input, &output, &["--strategy", "paired", "--edits", "1", flag]);
    let records = read_bam_output(&output).1;
    let names: BTreeSet<String> = records.iter().map(name_of).collect();
    assert_eq!(names.contains("unmapped"), flag == "--include-unmapped");
    for invalid in ["invalid", "invalid_pair"] {
        assert_eq!(names.contains(invalid), flag == "--include-invalid-umis", "{invalid}");
    }
    assert_eq!(marked(&records), BTreeSet::from(["half".to_string()]));
}

/// Pairs of several libraries and cells at the same positions, in one batch, mark only copies of
/// their own library and cell.
#[test]
fn libraries_and_cells_at_one_position_mark_their_own_copies() {
    let mut pairs = Vec::new();
    for (i, (read_group, cell)) in
        [("A", "AAAA"), ("A", "CCCC"), ("B", "AAAA"), ("B", "CCCC")].into_iter().enumerate()
    {
        let umi = ["AAAA-CCCC", "GGGG-TTTT"][i % 2];
        let other = ["GGGG-TTTT", "AAAA-CCCC"][i % 2];
        let full = Pair::full(umi).named(&format!("full{i}"));
        let copy = Pair::r1_only(LOWER, umi).named(&format!("copy{i}"));
        let other = Pair::r2_only(UPPER, other).named(&format!("other{i}"));
        for pair in [full, copy, other] {
            pairs.push(pair.read_group(read_group).cell(cell));
        }
    }
    let marked = marked(&dedup_pairs(&pairs, PAIRED));
    let expected: BTreeSet<String> = (0..4).map(|i| format!("copy{i}")).collect();
    assert_eq!(marked, expected);
}

/// Copies before a long tail of unmapped templates are marked.
#[test]
fn copies_are_marked_before_a_long_unmapped_tail() {
    let mut pairs = vec![Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")];
    pairs.extend((0..5_000).map(|i| Pair::new(&format!("u{i}"), None, None, "AAAA-CCCC")));
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, true));
    let output = dir.path().join("out.bam");
    let args = [PAIRED, &["--include-unmapped", "--threads", "4"]].concat();
    let logs = run_and_capture_logs("dedup", &input, &output, &args);
    let records = read_bam_output(&output).1;
    assert_eq!(records.len(), 10_004);
    assert_every_record_written(&sam_records(&sam_of(&pairs, true)), &records);
    assert_eq!(marked(&records), BTreeSet::from(["half".to_string()]));
    assert_half_mapped(&logs, [1, 1, 0, 0]);
}

/// `--no-half-mapped-join` marks no copy and holds nothing.
#[rstest]
fn opt_out_leaves_copies_unmarked(#[values(false, true)] stamp: bool) {
    let pairs = [Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")];
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, stamp));
    let output = dir.path().join("out.bam");
    let logs = run_and_capture_logs("dedup", &input, &output, &[PAIRED, OPT_OUT].concat());
    assert!(marked(&read_bam_output(&output).1).is_empty());
    assert!(!logs.contains("Half-mapped families"), "{logs}");
    assert!(!logs.contains(UNSTAMPED_WARNING) && !logs.contains(LONE_WARNING), "{logs}");
}

// ---------------------------------------------------------------------------------------------
// Input orders, placement in the output, and memory
// ---------------------------------------------------------------------------------------------

/// Stamped input (half-mapped pairs first, held) marks the records expected.
#[rstest]
#[case::duplicate(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::full("AAAA-CCCC").named("full_dup").quality('5'),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("lower"),
        Pair::r2_only(UPPER, "AAAA-CCCC").named("upper"),
        Pair::r1_only(LOWER, "GGGG-CCCC").named("other"),
        Pair::r1_only(("chr2", 77, true), "AAAA-CCCC").named("alone"),
    ],
    PAIRED,
    &["full_dup", "lower", "upper"],
)]
#[case::tie(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::new("longer", Some(LOWER), Some(("chr1", 801, true)), "AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("tied"),
    ],
    PAIRED,
    &["tied"],
)]
#[case::no_umi(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::new("longer", Some(LOWER), Some(("chr1", 801, true)), "GGGG-TTTT"),
        Pair::r1_only(LOWER, "TTTT-GGGG").named("tied"),
        Pair::r2_only(("chr1", 900, true), "AAAA-CCCC").named("alone"),
    ],
    NO_UMI,
    &["tied"],
)]
#[case::inter_contig(
    vec![
        Pair::new("cross", Some(LOWER), Some(("chr2", 801, true)), "AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("lower"),
        Pair::r2_only(("chr2", 801, true), "AAAA-CCCC").named("far"),
        Pair::r2_only(("chr2", 801, true), "GGGG-CCCC").named("other"),
    ],
    PAIRED,
    &["far", "lower"],
)]
#[case::with_supplementary(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("copy").with_supplementary(("chr2", 9001, false)),
        Pair::r2_only(("chr1", 900, true), "AAAA-CCCC")
            .named("alone")
            .with_supplementary(("chr3", 501, true)),
    ],
    PAIRED,
    &["copy"],
)]
fn stamped_input_marks_the_expected_reads(
    #[case] pairs: Vec<Pair>,
    #[case] args: &[&str],
    #[case] expected: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, true));
    let (output, counts) = (dir.path().join("out.bam"), dir.path().join("m.txt"));
    run_dedup(&input, &output, &[args, &["--metrics", p(&counts)]].concat());
    let records = read_bam_output(&output).1;
    let expected: BTreeSet<String> = expected.iter().map(ToString::to_string).collect();
    assert_eq!(marked(&records), expected, "marked");
    assert_eq!(
        metrics(&counts).duplicate_orphans,
        expected.len() as u64 - u64::from(expected.contains("full_dup"))
    );
}

/// An unpaired fragment at the end of a half-mapped pair that copies nothing. On stamped input they
/// share a position group only on a contig without full pairs (where the last head template meets
/// the first tail template); with pairs, the stamped template is at the head and the fragment in
/// the tail. Either way the half-mapped pair is held (not late) and deduplicated apart from the
/// fragment.
#[rstest]
fn a_half_mapped_pair_is_deduplicated_apart_from_a_fragment_at_its_end(
    #[values(IDENTITY, PAIRED, NO_UMI)] args: &[&str],
    #[values(false, true)] pairs_on_contig: bool,
) {
    let mut pairs = vec![Pair::r1_only(LOWER, "AAAA-CCCC")];
    if pairs_on_contig {
        pairs.push(Pair::new(
            "full",
            Some(("chr1", 101, false)),
            Some(("chr1", 291, true)),
            "GGGG-TTTT",
        ));
    }
    let dir = TempDir::new().unwrap();
    let mut sam = sam_of(&pairs, true);
    sam.push_str(
        "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIII55555\tRG:Z:A\tRX:Z:AAAA-CCCC\n",
    );
    let input = sort_sam(&dir, &sam);
    let Deduped { records, logs, .. } = dedup_file(dir.path(), "out", &input, args);
    assert_half_mapped(&logs, [1, 0, 0, 0]);
    assert!(!logs.contains("were not joined"), "{logs}");
    assert!(
        marked(&records).is_empty(),
        "the fragment and the half-mapped pair are deduplicated apart"
    );
}

/// A lone mate (a mapped read whose unmapped mate record is missing, so never stamped by zipper)
/// on stamped input is left unmarked, counted late, and warned about once, whether it sorts after
/// the full pairs of its contig or kept the "first" `tc` and sits at the head. The warning does not
/// say the input is not stamped.
#[rstest]
#[case::without_a_stamp(false)]
#[case::with_a_stamp(true)]
fn a_lone_mate_on_stamped_input_is_late_with_one_warning(#[case] lone_stamp: bool) {
    let dir = TempDir::new().unwrap();
    // A stamped half-mapped pair elsewhere, so the input is stamped.
    let other = Pair::r1_only(("chr1", 900, false), "GGGG-TTTT").named("other");
    let mut sam = sam_of(&[Pair::full("AAAA-CCCC"), other], true);
    sam.push_str(&lone_mate_line("AAAA-CCCC", lone_stamp));
    let input = sort_sam(&dir, &sam);
    let Deduped { records, logs, .. } = dedup_file(dir.path(), "out", &input, PAIRED);
    assert_half_mapped(&logs, [2, 0, 0, 1]);
    assert_eq!(warned(&logs, 1, LONE_WARNING), 1, "{logs}");
    assert!(!logs.contains(UNSTAMPED_WARNING), "{logs}");
    assert!(marked(&records).is_empty());
}

/// The warning `dedup` gives, after the count, for lone mates it could not match.
const LONE_WARNING: &str = "half-mapped templates came too late to be joined: lone mates, whose \
     other primary read is missing, are never joined";

/// Each late half-mapped template is warned about for its own cause, with its own count: a lone
/// mate (which re-running zipper would not help) apart from an unstamped template (which it
/// would), whether or not the input has stamped pairs across contigs. The pairs are written
/// stamped (`true`) or not (`false`); the lone mate, if any, is written without a `tc`.
#[rstest]
#[case::lone_mate_only(vec![], true, 1, 0)]
#[case::lone_mate_beside_a_stamped_cross_pair(vec![(stamped_cross_pair(), true)], true, 1, 0)]
#[case::unstamped_half_beside_a_stamped_cross_pair(
    vec![(stamped_cross_pair(), true), (Pair::r1_only(LOWER, "AAAA-CCCC").named("half"), false)],
    false,
    0,
    1,
)]
#[case::lone_mate_and_unstamped_half(
    vec![(Pair::r1_only(("chr1", 900, false), "GGGG-TTTT").named("half"), false)],
    true,
    1,
    1,
)]
fn each_late_template_is_warned_about_for_its_cause(
    #[case] pairs: Vec<(Pair, bool)>,
    #[case] with_lone_mate: bool,
    #[case] lone: usize,
    #[case] unstamped: usize,
) {
    let mut sam = HEADER.to_string();
    Pair::full("AAAA-CCCC").write_sam(&mut sam, false);
    for (pair, stamp) in &pairs {
        pair.write_sam(&mut sam, *stamp);
    }
    if with_lone_mate {
        sam.push_str(&lone_mate_line("AAAA-CCCC", false));
    }
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam);
    let logs = run_dedup(&input, &dir.path().join("out.bam"), PAIRED);
    let count = |n: usize, warning: &str| warned(&logs, n, warning);
    assert_eq!(count(lone, LONE_WARNING), usize::from(lone > 0), "{logs}");
    assert_eq!(count(unstamped, UNSTAMPED_WARNING), usize::from(unstamped > 0), "{logs}");
    assert_eq!(logs.matches(LONE_WARNING).count(), usize::from(lone > 0), "{logs}");
    assert_eq!(logs.matches(UNSTAMPED_WARNING).count(), usize::from(unstamped > 0), "{logs}");
}

/// A pair across contigs from chr1 to chr3, apart from the other templates' ends.
fn stamped_cross_pair() -> Pair {
    Pair::new("cross", Some(("chr1", 900, false)), Some(("chr3", 401, true)), "GGGG-TTTT")
}

/// The records of a marked half-mapped pair are all flagged, its supplementary record too, and
/// `--remove-duplicates` drops every one of them.
#[rstest]
fn a_marked_pair_with_a_supplementary_is_flagged_and_removed_whole(
    #[values(false, true)] remove: bool,
) {
    let stamp = true;
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("copy").with_supplementary(("chr2", 9001, false)),
        Pair::r1_only(LOWER, "GGGG-CCCC").named("other").with_supplementary(("chr3", 501, true)),
    ];
    let mut args = PAIRED.to_vec();
    if remove {
        args.push("--remove-duplicates");
    }
    let records = dedup(&sam_of(&pairs, stamp), &args);
    let count = |name: &str| records.iter().filter(|r| name_of(r) == name).count();
    if remove {
        assert_eq!((count("full"), count("copy"), count("other")), (2, 0, 3));
        assert!(marked(&records).is_empty());
    } else {
        assert_eq!((count("full"), count("copy"), count("other")), (2, 3, 3));
        assert_eq!(marked(&records), BTreeSet::from(["copy".to_string()]));
    }
}

/// On stamped input, every record of a half-mapped template (its supplementary records too) is
/// written with the one-primary form of `tc`, after the full pairs of its contig and before the
/// next contig, marked or not.
#[test]
fn stamped_half_mapped_templates_are_written_at_the_contig_end_with_max_form_tc() {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::new("next", Some(("chr2", 100, false)), Some(("chr2", 300, true)), "AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("copy").with_supplementary(("chr3", 9001, false)),
        Pair::r1_only(("chr1", 50, true), "GGGG-TTTT").named("alone"),
    ];
    let records = dedup(&sam_of(&pairs, true), PAIRED);
    let order: Vec<String> = records.iter().map(name_of).collect();
    let first = |name: &str| order.iter().position(|n| n == name).unwrap();
    let last = |name: &str| order.iter().rposition(|n| n == name).unwrap();
    for half in ["copy", "alone"] {
        assert!(first(half) > last("full"), "{half} is written before the full pair: {order:?}");
        assert!(last(half) < first("next"), "{half} is written after chr2: {order:?}");
    }
    assert!(last("alone") < first("copy"), "in position order: {order:?}");
    for (name, site) in [("copy", LOWER), ("alone", ("chr1", 50, true))] {
        let tcs: BTreeSet<_> = records.iter().filter(|r| name_of(r) == name).map(tc_of).collect();
        assert_eq!(tcs, BTreeSet::from([Some(max_tc(site))]), "{name}");
    }
    assert_eq!(marked(&records), BTreeSet::from(["copy".to_string()]));
}

/// Pairs at many positions on three contigs, with half-mapped pairs that copy a molecule at its
/// lower or upper end, and others that copy nothing; with a supplementary record on some
/// half-mapped pairs if `supplementary`.
fn many_templates(supplementary: bool) -> Vec<Pair> {
    let mut pairs = Vec::new();
    for i in 0..300u32 {
        let contig = ["chr1", "chr2", "chr3"][(i % 3) as usize];
        let lower = Some((contig, 1_000 + 37 * (i / 2), false));
        let upper = Some((contig, 1_300 + 37 * i, true));
        let umi = ["ACGTAC-TGCATG", "CATCAT-GGATCC"][(i / 5 % 2) as usize];
        for j in 0..=(i % 2) {
            let quality = if j == 0 { 'I' } else { '5' };
            pairs.push(Pair::new(&format!("full{i}.{j}"), lower, upper, umi).quality(quality));
        }
        let half = match i % 4 {
            0 => Some(Pair::new(&format!("half{i}"), lower, None, umi)),
            1 => Some(Pair::new(&format!("half{i}"), None, upper, umi)),
            2 => Some(Pair::new(&format!("half{i}"), lower, None, "GTGTGT-GTGTGT")),
            _ => None,
        };
        if let Some(half) = half {
            if supplementary && i % 8 < 4 {
                pairs.push(half.with_supplementary(("chr3", 900_000 - i, i % 3 == 0)));
            } else {
                pairs.push(half);
            }
        }
    }
    pairs
}

/// With `--no-half-mapped-join`, `dedup`'s output (records and header, without `@PG`) and metrics
/// are byte-identical to those from before the half-mapped join was added (`fa142b46f`), on
/// unstamped input with supplementary records and on stamped input. The expected digests and
/// metrics were produced once by a `fa142b46f` build of `fgumi dedup` on these exact inputs, as
/// this branch's `fgumi sort` writes them (the input of the stamped case changes with the sort
/// order of stamped templates, so its expected values were produced again when that changed).
#[rstest]
#[case::unstamped_with_supplementary(false, true, MAIN_STANDARD_DIGEST, MAIN_STANDARD_METRICS)]
#[case::stamped(true, false, MAIN_STAMPED_DIGEST, MAIN_STAMPED_METRICS)]
fn opt_out_output_is_byte_identical_to_main_fixture(
    #[case] stamp: bool,
    #[case] supplementary: bool,
    #[case] digest: (usize, u64),
    #[case] expected_metrics: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&many_templates(supplementary), stamp));
    let (output, counts) = (dir.path().join("out.bam"), dir.path().join("m.txt"));
    let args = ["--strategy", "paired", "--threads", "2", "--metrics", p(&counts)];
    run_and_capture_logs("dedup", &input, &output, &[&args, OPT_OUT].concat());
    let bytes = decompressed_records_without_pg(&output);
    assert_eq!(
        (bytes.len(), fnv1a(&bytes)),
        digest,
        "output differs from the output before the half-mapped join was added (fa142b46f)"
    );
    assert_eq!(fs::read_to_string(&counts).unwrap(), expected_metrics, "metrics differ");
}

/// `(length, FNV-1a)` of `fa142b46f`'s decompressed output (without `@PG`) on unstamped
/// input with supplementary records.
const MAIN_STANDARD_DIGEST: (usize, u64) = (157_268, 0xbc39_e40a_7378_baba);

/// `fa142b46f`'s `--metrics` on unstamped input with supplementary records.
const MAIN_STANDARD_METRICS: &str = "sample\tlibrary\tfiltered_templates\t\
     filtered_malformed_record\t\
     filtered_no_primary_reads\tfiltered_unmapped\tfiltered_not_passing_filter\t\
     filtered_low_mapping_quality\tfiltered_low_mate_mapping_quality\t\
     filtered_missing_umi\tfiltered_ns_in_umi\tfiltered_umi_too_short\t\
     passthrough_templates\ttotal_templates\tunique_templates\tduplicate_templates\t\
     duplicate_rate\ttotal_reads\tunique_reads\tduplicate_reads\tsecondary_reads\t\
     supplementary_reads\tmissing_tc_tag\tmapped_pairs\tduplicate_pairs\t\
     mapped_orphans\tduplicate_orphans\tunmapped_pairs\tunmapped_orphans\t\
     unmated_templates\tpercent_duplication\testimated_library_size\t\
     passthrough_unmapped\tpassthrough_missing_umi\tpassthrough_ns_in_umi\t\
     passthrough_umi_too_short\n\
     s\tl1\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t675\t525\t150\t0.2222222222222222\t\
     1464\t1164\t300\t0\t114\t0\t450\t150\t225\t0\t225\t0\t0\t0.26666666666666666\t\
     514\t0\t0\t0\t0\n\
     s\tAll Reads\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t675\t525\t150\t\
     0.2222222222222222\t1464\t1164\t300\t0\t114\t0\t450\t150\t225\t0\t225\t0\t0\t\
     0.26666666666666666\t514\t0\t0\t0\t0\n";

/// `(length, FNV-1a)` of `fa142b46f`'s decompressed output (without `@PG`) on stamped input.
const MAIN_STAMPED_DIGEST: (usize, u64) = (157_434, 0x2583_af36_b275_61f2);

/// `fa142b46f`'s `--metrics` on stamped input.
const MAIN_STAMPED_METRICS: &str = "sample\tlibrary\tfiltered_templates\t\
     filtered_malformed_record\t\
     filtered_no_primary_reads\tfiltered_unmapped\tfiltered_not_passing_filter\t\
     filtered_low_mapping_quality\tfiltered_low_mate_mapping_quality\t\
     filtered_missing_umi\tfiltered_ns_in_umi\tfiltered_umi_too_short\t\
     passthrough_templates\ttotal_templates\tunique_templates\tduplicate_templates\t\
     duplicate_rate\ttotal_reads\tunique_reads\tduplicate_reads\tsecondary_reads\t\
     supplementary_reads\tmissing_tc_tag\tmapped_pairs\tduplicate_pairs\t\
     mapped_orphans\tduplicate_orphans\tunmapped_pairs\tunmapped_orphans\t\
     unmated_templates\tpercent_duplication\testimated_library_size\t\
     passthrough_unmapped\tpassthrough_missing_umi\tpassthrough_ns_in_umi\t\
     passthrough_umi_too_short\n\
     s\tl1\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t675\t525\t150\t0.2222222222222222\t\
     1350\t1050\t300\t0\t0\t0\t450\t150\t225\t0\t225\t0\t0\t0.26666666666666666\t\
     514\t0\t0\t0\t0\n\
     s\tAll Reads\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t675\t525\t150\t\
     0.2222222222222222\t1350\t1050\t300\t0\t0\t0\t450\t150\t225\t0\t225\t0\t0\t\
     0.26666666666666666\t514\t0\t0\t0\t0\n";

/// The join's output on stamped input is in template-coordinate order (`fgumi sort --verify`
/// accepts it), and sorting it again moves no molecule: every record keeps its place up to the
/// order within one molecule.
#[rstest]
fn join_output_resorts_unchanged(#[values(PAIRED, ADJACENCY)] args: &[&str]) {
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&many_templates(true), true));
    let (deduped, resorted) = (dir.path().join("d.bam"), dir.path().join("rs.bam"));
    run_dedup(&input, &deduped, args);
    assert_bam_sorted(&deduped, "template-coordinate", Some("mi"));
    sort(&deduped, &resorted, &["--key-types", "mi"]);
    let records = read_bam_output(&deduped).1;
    assert!(!marked(&records).is_empty());
    assert_eq!(molecule_runs(&read_bam_output(&resorted).1), molecule_runs(&records));
}

/// The runs of consecutive records with one `MI`, each as its complete records in a fixed order:
/// what sorting a file again must keep, up to the order within one molecule.
fn molecule_runs(records: &[RecordBuf]) -> Vec<(Option<String>, Vec<String>)> {
    let mut runs: Vec<(Option<String>, Vec<String>)> = Vec::new();
    for record in records {
        let mi = mi_of(record);
        let entry = format!("{record:?}");
        match runs.last_mut() {
            Some((last, entries)) if *last == mi => entries.push(entry),
            _ => runs.push((mi, vec![entry])),
        }
    }
    for (_, entries) in &mut runs {
        entries.sort();
    }
    runs
}

/// Reads `path`, then writes its records to a new BAM in the order `reorder` leaves them.
fn rewrite(dir: &TempDir, path: &Path, reorder: impl FnOnce(&mut Vec<RecordBuf>)) -> PathBuf {
    let (header, mut records) = read_bam_output(path);
    reorder(&mut records);
    let rewritten = dir.path().join("rewritten.bam");
    let raw: Vec<_> = records
        .iter()
        .map(|r| fgumi_raw_bam::encode_record_buf_to_raw(r, &header).unwrap())
        .collect();
    write_bam(&rewritten, &header, &raw);
    rewritten
}

/// A stamped file whose half-mapped pairs were moved among the pairs of their contig (as another
/// tool's sort does) makes `dedup` fail, naming the first such template and telling the
/// user to sort with `fgumi sort`; sorted again with `fgumi sort`, every copy is marked.
#[test]
fn stamped_input_in_another_order_fails_with_a_clear_message() {
    let far = |pos: u32, reverse: bool| -> Site { ("chr1", pos, reverse) };
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::new("full2", Some(far(2001, false)), Some(far(2201, true)), "GGGG-TTTT"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("held"),
        Pair::r1_only(far(2001, false), "GGGG-TTTT").named("late0"),
        Pair::r2_only(far(2201, true), "GGGG-TTTT").named("late1"),
    ];
    let dir = TempDir::new().unwrap();
    let sorted = sort_sam(&dir, &sam_of(&pairs, true));
    // Move the late pairs from the head of the contig to just before `full2`.
    let input = rewrite(&dir, &sorted, |records| {
        let (late, mut rest): (Vec<_>, Vec<_>) =
            std::mem::take(records).into_iter().partition(|r| name_of(r).starts_with("late"));
        let at = rest.iter().position(|r| name_of(r) == "full2").unwrap();
        rest.splice(at..at, late);
        *records = rest;
    });
    let first_late = read_bam_output(&input)
        .1
        .iter()
        .map(name_of)
        .find(|name| name.starts_with("late"))
        .unwrap();
    let output = dir.path().join("out.bam");
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["dedup", "-i", p(&input), "-o", p(&output)])
        .args(PAIRED)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success(), "dedup must fail: {stderr}");
    let expected = format!(
        "record '{first_late}' sorts before the earlier record 'full'. Sort the input first with \
         `fgumi sort --order template-coordinate`."
    );
    assert!(stderr.contains(&expected), "{stderr}");

    let fixed = dir.path().join("fixed.bam");
    sort(&input, &fixed, &[]);
    run_dedup(&fixed, &output, PAIRED);
    let expected = BTreeSet::from(["held", "late0", "late1"].map(String::from));
    assert_eq!(marked(&read_bam_output(&output).1), expected);
}

/// The `--max-memory` settings of the determinism tests: per thread, one so small that the join
/// spills everything it parks, one where it spills some of it, a moderate one, the default
/// (`auto`), and one far larger than the input.
const TINY: &str = "16KiB";
const PARTIAL: &str = "1MiB";
/// The cells of the matrix, as (threads, `--max-memory`): the tiny budget with eight threads and
/// with one (the spills it must cause are asserted), the partial one with one thread, the default
/// budget with two threads, and 64MiB with four threads. Each is compared with the reference run
/// (one thread, 4GiB); the output depends on none of the settings, so they are not crossed.
const CELLS: [(&str, Option<&str>); 5] =
    [("8", Some(TINY)), ("1", Some(TINY)), ("1", Some(PARTIAL)), ("2", None), ("4", Some("64MiB"))];

/// The pairs across contigs of [`spill_fixture`], each with a copy.
const CROSS_PAIRS: u32 = 24;

/// Families of half-mapped pairs (two copies each) at many ends ahead of many full pairs, on two
/// contigs: some copy a pair at its lower end, some at its upper end, and some copy nothing. Pairs
/// across contigs, from chr1 to chr2, have copies at their lower end (`xlo`) or their far end
/// (`xfar`). At a tiny `--max-memory` the join spills the held templates, the rest of their groups
/// and the UMIs of the far ends of the pairs across contigs.
fn spill_fixture() -> Vec<Pair> {
    let mut pairs = Vec::new();
    for i in 0..CROSS_PAIRS {
        let lower = ("chr1", 20_000 + 50 * i, false);
        // Among chr2's pairs, off their ends, so the far ends are taken a chunk at a time
        // mid-contig.
        let far = ("chr2", 1_163 + 70 * i, true);
        let umi = ["AAAA-CCCC", "ACGT-TGCA"][(i % 2) as usize];
        pairs.push(Pair::new(&format!("cross{i}"), Some(lower), Some(far), umi));
        let copy = if i % 2 == 0 {
            Pair::r1_only(lower, umi).named(&format!("xlo{i}"))
        } else {
            Pair::r2_only(far, umi).named(&format!("xfar{i}"))
        };
        pairs.push(copy);
    }
    for contig in ["chr1", "chr2"] {
        for i in 0..90u32 {
            let lower = (contig, 1_100 + 50 * i, false);
            let upper = (contig, 1_400 + 50 * i, true);
            let umi = ["AAAA-CCCC", "ACGT-TGCA", "GGGG-TTTT"][(i % 3) as usize];
            pairs.push(Pair::new(&format!("full{i}.{contig}"), Some(lower), Some(upper), umi));
            for copy in 0..2 {
                let half = match i % 4 {
                    0 => Pair::r1_only(lower, umi),
                    1 => Pair::r2_only(upper, umi),
                    2 => Pair::r1_only(lower, "CATC-ATCA"),
                    _ => Pair::r2_only(upper, "AAAA-CCCT"),
                };
                let quality = if copy == 0 { 'I' } else { '5' };
                pairs.push(half.named(&format!("half{i}.{copy}.{contig}")).quality(quality));
            }
        }
    }
    pairs
}

/// `dedup`'s half-mapped join output (records and header without `@PG`) and metrics do not
/// depend on `--threads` or `--max-memory`: every cell of [`CELLS`] (thread counts 1 to 8, a tiny,
/// a partial, a moderate and the default budget) equals one reference run (one thread, a large
/// budget), run once per strategy, on stamped input. The two
/// smallest budgets spill, which the run's log says. Every copy at either end of a pair across
/// contigs is marked. Every cell is checked, a
/// failed run included, and each failing cell is named.
#[rstest]
fn the_output_does_not_depend_on_threads_or_memory(#[values(PAIRED, ADJACENCY)] strategy: &[&str]) {
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&spill_fixture(), true));
    let run = |name: &str, threads: &str, memory: Option<&str>| {
        let file = |suffix: &str| dir.path().join(format!("{name}{suffix}"));
        let (output, counts, families) = (file(".bam"), file(".txt"), file(".families.txt"));
        let mut args = vec!["--threads", threads, "--metrics", p(&counts)];
        args.extend(["--family-size-histogram", p(&families)]);
        if let Some(memory) = memory {
            args.extend(["--max-memory", memory]);
        }
        let logs = run_dedup(&input, &output, &[strategy, &args].concat());
        assert_bam_sorted(&output, "template-coordinate", Some("mi"));
        let metrics = [counts, families].map(|path| fs::read_to_string(path).unwrap());
        let records = read_bam_output(&output).1;
        (decompressed_records_without_pg(&output), metrics, spilled(&logs), records)
    };
    let (expected, expected_metrics, _, _) = run("reference", "1", Some("4GiB"));
    let mut failures = Vec::new();
    for (threads, memory) in CELLS {
        let label = format!("threads {threads}, memory {}", memory.unwrap_or("default"));
        let name = format!("cell-{threads}-{}", memory.unwrap_or("default"));
        let mut fail = |what: String| failures.push(format!("{label}: {what}"));
        let (got, got_metrics, spilled, records) = match run_cell(|| run(&name, threads, memory)) {
            Ok(cell) => cell,
            Err(message) => {
                fail(format!("the run failed: {message}"));
                continue;
            }
        };
        if got != expected {
            fail("the output differs from the reference run".to_owned());
        }
        if got_metrics != expected_metrics {
            fail("the metrics differ from the reference run".to_owned());
        }
        let marked = marked(&records);
        // The representative (`.0`, the better quality) of each family that copies a pair at its
        // lower end (`i % 4 == 0`) or its upper end (1): the other template of the family is
        // marked with or without a match.
        for contig in ["chr1", "chr2"] {
            for i in (0..90).filter(|i| i % 4 < 2) {
                let name = format!("half{i}.0.{contig}");
                if !marked.contains(&name) {
                    fail(format!("the copy {name} is not marked"));
                }
            }
        }
        for i in 0..CROSS_PAIRS {
            let name = if i % 2 == 0 { format!("xlo{i}") } else { format!("xfar{i}") };
            if !marked.contains(&name) {
                fail(format!("the copy {name} is not marked"));
            }
        }
        if memory == Some(TINY) || memory == Some(PARTIAL) {
            if spilled.records == 0 {
                fail(format!("nothing spills: {spilled:?}"));
            }
        } else if spilled != Spilled::default() {
            fail(format!("something spills: {spilled:?}"));
        }
    }
    assert!(failures.is_empty(), "failing cells:\n{}", failures.join("\n"));
}

/// On stamped input, a group of half-mapped pairs far larger than a quarter of `--max-memory` is
/// still held: it spills, and is marked and written exactly as with room to spare (after the full
/// pair, with the one-primary `tc`), as is a small group before it.
#[test]
fn a_head_group_larger_than_the_budget_is_held() {
    let mut pairs = vec![Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC").named("held")];
    for i in 0..400 {
        pairs.push(Pair::r2_only(UPPER, "AAAA-CCCC").named(&format!("big{i:03}")));
    }
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, true));
    let outputs = ["256KiB", "4GiB"].map(|memory| {
        let output = dir.path().join(format!("{memory}.bam"));
        let args = [PAIRED, &["--threads", "1", "--max-memory", memory]].concat();
        let logs = run_dedup(&input, &output, &args);
        assert_eq!(spilled(&logs).records > 0, memory == "256KiB", "{logs}");
        output
    });
    assert!(
        decompressed_records_without_pg(&outputs[0])
            == decompressed_records_without_pg(&outputs[1]),
        "the output depends on the memory"
    );
    let records = read_bam_output(&outputs[0]).1;
    assert_every_record_written(&sam_records(&sam_of(&pairs, true)), &records);
    let first_full = records.iter().position(|r| name_of(r) == "full").unwrap();
    for (i, record) in records.iter().enumerate() {
        let name = name_of(record);
        if name.starts_with("big") || name == "held" {
            assert!(i > first_full, "{name} is written before the full pair");
            let site = if name == "held" { LOWER } else { UPPER };
            assert_eq!(tc_of(record), Some(max_tc(site)), "{name}");
            assert!(record.flags().is_duplicate(), "{name} is marked");
        }
    }
}

/// A two-segment UMI with a segment too long to pack (16 bases or more) is matched base by base,
/// at either end: the long segment is the R2 end's own and the R1 end's
/// other segment.
#[rstest]
#[case::r1_copy(Pair::r1_only(LOWER, "ACGT-ACGTACGTACGTACGTA"), "1", true)]
#[case::r2_copy(Pair::r2_only(UPPER, "ACGT-ACGTACGTACGTACGTA"), "1", true)]
#[case::r1_one_off_in_the_long_segment(Pair::r1_only(LOWER, "ACGT-ACGTACGTACGTACGTT"), "1", true)]
#[case::r2_one_off_in_the_long_segment(Pair::r2_only(UPPER, "ACGT-ACGTACGTACGTACGTT"), "1", true)]
#[case::r1_one_off_without_edits(Pair::r1_only(LOWER, "ACGT-ACGTACGTACGTACGTT"), "0", false)]
#[case::r2_one_off_without_edits(Pair::r2_only(UPPER, "ACGT-ACGTACGTACGTACGTT"), "0", false)]
fn a_long_umi_segment_is_matched_base_by_base(
    #[case] half: Pair,
    #[case] edits: &str,
    #[case] expected: bool,
) {
    let pairs = [Pair::full("ACGT-ACGTACGTACGTACGTA"), half];
    assert_eq!(is_marked(&pairs, &[PAIRED, &["--edits", edits]].concat()), expected);
}

/// `--strategy paired` with `--include-unmapped`.
const INCLUDE_UNMAPPED: &[&str] = &["--strategy", "paired", "--include-unmapped"];

/// The SAM text of an input for [`running_dedup_again_on_its_output_marks_the_same_copies`]:
/// copies of a full pair at both its ends, and a half-mapped template `alone` with an unpaired
/// fragment `single` at its end, stamped or not.
fn rerun_input(stamp: bool) -> String {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("lower"),
        Pair::r2_only(UPPER, "AAAA-CCCC").named("upper"),
        Pair::r1_only(("chr1", 900, false), "GGGG-TTTT").named("alone"),
    ];
    let mut sam = sam_of(&pairs, stamp);
    sam.push_str(
        "single\t0\tchr1\t900\t60\t10M\t*\t0\t0\tACGTACGTAC\t5555555555\tRG:Z:A\tRX:Z:GGGG-TTTT\n",
    );
    sam
}

/// The SAM text of a half-mapped template `clipped` whose primaries carry a `tc` fgumi does not
/// read (a two-primary coordinate, which fgumi never writes on a half-mapped primary), with a
/// fragment `single` at its end with its UMI and lower qualities, beside a full pair. With
/// `supplementary`, `clipped` also has a supplementary record of its mapped read at chr1:801
/// whose `tc` has its mapped end in both slots, the one-primary form `fgumi zipper` 0.9.0 and
/// earlier wrote, which sorts it with its primaries.
fn stale_tc_input(supplementary: bool) -> String {
    let mut sam = sam_of(&[Pair::full("TTTT-GGGG")], true);
    let records: &[(u16, u32, &str, u8, &str)] = &[
        (73, 501, "10M", 60, "tc:B:i,0,501,0,0,720,1"),
        (133, 501, "*", 0, "MC:Z:10M\ttc:B:i,0,501,0,0,720,1"),
        (0x849, 801, "10M", 60, "tc:B:i,0,501,0,0,501,0"),
    ];
    let records = if supplementary { records } else { &records[..2] };
    for &(flags, pos, cigar, mapq, tags) in records {
        writeln!(
            sam,
            "clipped\t{flags}\tchr1\t{pos}\t{mapq}\t{cigar}\t=\t501\t0\tACGTACGTAC\tIIIIIIIIII\t\
             RG:Z:A\tRX:Z:AAAA-CCCC\t{tags}"
        )
        .unwrap();
    }
    sam.push_str(
        "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\t##########\tRG:Z:A\tRX:Z:AAAA-CCCC\n",
    );
    sam
}

/// Writes, under `dir`, input in which `fgumi clip` turned a pair into an unstamped half-mapped
/// template, and returns it sorted in template-coordinate order. `clipped` maps R1 forward at
/// chr1:501 and R2 (10 bases) reverse at chr1:701; `fgumi clip --read-two-five-prime 10` clips
/// every R2's first 10 bases, which unmaps its R2 and leaves a half-mapped template at chr1:501.
/// Beside it are `copy`, another unstamped half-mapped template at chr1:501 with its UMI and lower
/// qualities, `single`, a fragment there with that UMI and the lowest qualities, and `full`, a
/// pair with another UMI.
fn clip_output(dir: &Path) -> PathBuf {
    let bases = "ACGT".repeat(2_500);
    let mut fasta = String::new();
    writeln!(fasta, ">chr1\n{bases}").unwrap();
    let reference = dir.join("ref.fa");
    fs::write(&reference, fasta).unwrap();
    let mut sam =
        String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:10000\n@RG\tID:A\tSM:s\tLB:l\n");
    let seq = |pos: usize, len: usize| &bases[pos - 1..pos - 1 + len];
    let r2 = 701;
    writeln!(
        sam,
        "clipped\t99\tchr1\t501\t60\t20M\t=\t{r2}\t210\t{}\t{}\tRG:Z:A\tRX:Z:AAAA-CCCC\t\
         MC:Z:10M",
        seq(501, 20),
        "I".repeat(20)
    )
    .unwrap();
    writeln!(
        sam,
        "clipped\t147\tchr1\t{r2}\t60\t10M\t=\t501\t-210\t{}\t{}\tRG:Z:A\tRX:Z:AAAA-CCCC\t\
         MC:Z:20M",
        seq(r2, 10),
        "I".repeat(10)
    )
    .unwrap();
    for (flag, cigar, mapq, len) in [(73, "20M", 60, 20), (133, "*", 0, 20)] {
        let mc = if flag == 133 { "\tMC:Z:20M" } else { "" };
        writeln!(
            sam,
            "copy\t{flag}\tchr1\t501\t{mapq}\t{cigar}\t=\t501\t0\t{}\t{}\tRG:Z:A\t\
             RX:Z:AAAA-CCCC{mc}",
            seq(501, len),
            "5".repeat(len)
        )
        .unwrap();
    }
    writeln!(
        sam,
        "single\t0\tchr1\t501\t60\t20M\t*\t0\t0\t{}\t{}\tRG:Z:A\tRX:Z:AAAA-CCCC",
        seq(501, 20),
        "#".repeat(20)
    )
    .unwrap();
    for (flag, pos, mate, tlen) in [(99, 1_001, 1_201, 220), (147, 1_201, 1_001, -220)] {
        writeln!(
            sam,
            "full\t{flag}\tchr1\t{pos}\t60\t20M\t=\t{mate}\t{tlen}\t{}\t{}\tRG:Z:A\t\
             RX:Z:TTTT-GGGG\tMC:Z:20M",
            seq(pos, 20),
            "I".repeat(20)
        )
        .unwrap();
    }
    let [unsorted, queryname, clipped, sorted] =
        ["clip.sam", "clip.queryname.bam", "clip.bam", "clip.sorted.bam"].map(|f| dir.join(f));
    fs::write(&unsorted, sam).unwrap();
    run(&["sort", "-i", p(&unsorted), "-o", p(&queryname), "--order", "queryname"]);
    run_and_capture_logs(
        "clip",
        &queryname,
        &clipped,
        &["-r", p(&reference), "--read-two-five-prime", "10"],
    );
    sort(&clipped, &sorted, &[]);
    let records = read_bam_output(&sorted).1;
    let clipped: Vec<&RecordBuf> = records.iter().filter(|r| name_of(r) == "clipped").collect();
    assert_eq!(clipped.len(), 2);
    assert_eq!(clipped.iter().filter(|r| r.flags().is_unmapped()).count(), 1, "R2 unmapped");
    assert!(clipped.iter().all(|r| tc_of(r).is_none()), "zipper stamps no pair on one contig");
    sorted
}

/// Running dedup again on its own output marks the same templates, and gives them the same
/// molecules, whatever the input; both runs write the same bytes and metrics with one and four
/// threads, in template-coordinate order, and the second warns about unstamped templates only if
/// the first did. On stamped input the copies the first run resolved (one-primary `tc`) keep their
/// duplicate flag, and a leftover of the first run is still deduplicated apart from an unpaired
/// fragment at its end, so the fragment is not marked. On unstamped input every half-mapped
/// template is deduplicated with the fragments at its end both times. A half-mapped template whose
/// primaries carry a `tc` fgumi does not read (the "cross-first" `tc` `fgumi clip` leaves on a
/// pair across contigs whose read it unmapped, or a two-primary one) is deduplicated with the
/// templates at its end, and marks the lower-scoring ones; the first run removes that `tc` from
/// its primaries, and gives a supplementary record that sorted with them the one-primary form at
/// its mapped end, so the second run takes it as unstamped again and marks the same. Lone mates
/// that kept the "first" `tc`, written by the first run with the one-primary form, are
/// deduplicated again with the fragments at their end, their duplicate flags not kept. An
/// unmapped read that kept it (`--include-unmapped`) is written with that form too and is passed
/// through again.
#[rstest]
#[case::stamped(
    |d: &TempDir| sort_sam(d, &rerun_input(true)),
    IDENTITY,
    &["lower", "upper"],
    &[&["full"][..], &["lower"], &["upper"], &["alone"], &["single"]]
)]
#[case::unstamped(
    |d: &TempDir| sort_sam(d, &rerun_input(false)),
    IDENTITY,
    &["single"],
    &[&["full"][..], &["lower"], &["upper"], &["alone", "single"]]
)]
#[case::clip_output(
    |d: &TempDir| clip_output(d.path()),
    IDENTITY,
    &["copy", "single"],
    &[&["clipped", "copy", "single"][..], &["full"]]
)]
#[case::stale_tc(
    |d: &TempDir| sort_sam(d, &stale_tc_input(false)),
    IDENTITY,
    &["single"],
    &[&["clipped", "single"][..], &["full"]]
)]
#[case::stale_tc_with_a_supplementary(
    |d: &TempDir| sort_sam(d, &stale_tc_input(true)),
    IDENTITY,
    &["single"],
    &[&["clipped", "single"][..], &["full"]]
)]
#[case::lone_mates_with_fragments(
    |d: &TempDir| sort_sam(d, &lone_mates_with_fragments_input()),
    ADJACENCY,
    &["a2", "a3", "f1", "f2"],
    &[&["a1", "a2", "a3"][..], &["b1", "f1", "f2"], &["p1"]]
)]
#[case::lone_unmapped_read(
    |d: &TempDir| sort_sam(d, &lone_unmapped_read_input(true)),
    INCLUDE_UNMAPPED,
    &["half"],
    &[&["cross"][..], &["full"], &["half"]]
)]
fn running_dedup_again_on_its_output_marks_the_same_copies(
    #[case] input: fn(&TempDir) -> PathBuf,
    #[case] args: &[&str],
    #[case] expected: &[&str],
    #[case] expected_molecules: &[&[&str]],
) {
    let dir = TempDir::new().unwrap();
    let input = input(&dir);
    let first = dedup_file(dir.path(), "first", &input, args);
    let second = dedup_file(dir.path(), "second", &first.output, args);
    let expected: BTreeSet<String> = expected.iter().map(ToString::to_string).collect();
    assert_eq!(marked(&first.records), expected, "the first run");
    assert_eq!(marked(&second.records), expected, "the second run");
    // `dedup --include-unmapped` writes a lone unmapped read without an `MI`: it is no molecule.
    let expected_molecules: BTreeSet<BTreeSet<String>> =
        expected_molecules.iter().map(|molecule| names(molecule)).collect();
    for (label, run) in [("first", &first), ("second", &second)] {
        let with_mi: Vec<RecordBuf> =
            run.records.iter().filter(|r| mi_of(r).is_some()).cloned().collect();
        assert_eq!(molecules(&with_mi), expected_molecules, "the {label} run's molecules");
    }
    assert_eq!(
        molecule_inventory(&second.records),
        molecule_inventory(&first.records),
        "the molecules"
    );
    assert_eq!(
        record_inventory_unmarked(&second.records),
        record_inventory_unmarked(&read_bam_output(&input).1),
        "every record is written by both runs (a supplementary record included)"
    );
    assert_eq!(
        second.logs.contains(UNSTAMPED_WARNING),
        first.logs.contains(UNSTAMPED_WARNING),
        "{}",
        second.logs
    );
    // A `tc` fgumi does not read is gone from the primaries; a supplementary record has the
    // one-primary form of the mapped end, with the primaries.
    for record in first.records.iter().filter(|r| ["clipped", "copy"].contains(&&*name_of(r))) {
        let expected = record.flags().is_supplementary().then(|| max_tc(LOWER));
        assert_eq!(tc_of(record), expected, "{} {:?}", name_of(record), record.flags());
    }
}

/// A group split in two earlier in a batch (a half-mapped pair and a fragment at one end, on chr1)
/// does not move the molecules of later groups. On chr2, the half-mapped
/// pair is a copy of `fy`, of which it has the end and UMI, beside the molecule of `fx1`/`fx2`:
/// it is marked, and each template keeps a molecule of its own.
#[test]
fn a_split_group_does_not_move_later_molecules() {
    let at = |pos| ("chr2", pos, false);
    let pairs = [
        Pair::r1_only(LOWER, "CCCC-GGGG").named("split"),
        Pair::new("fx1", Some(at(501)), Some(("chr2", 701, true)), "AAAA-AAAA"),
        Pair::new("fx2", Some(at(501)), Some(("chr2", 701, true)), "AAAA-AAAA").quality('5'),
        Pair::new("fy", Some(at(501)), Some(("chr2", 701, true)), "AAAA-CCCC"),
        Pair::r1_only(at(501), "AAAA-CCCC"),
    ];
    let mut sam = sam_of(&pairs, true);
    sam.push_str(
        "single\t0\tchr1\t501\t60\t10M\t*\t0\t0\tACGTACGTAC\t5555555555\tRG:Z:A\tRX:Z:CCCC-GGGG\n",
    );
    let records = dedup(&sam, IDENTITY);
    assert_eq!(marked(&records), names(&["fx2", "half"]));
    let expected = [&["fx1", "fx2"][..], &["fy"], &["half"], &["single"], &["split"]];
    assert_eq!(molecules(&records), expected.into_iter().map(names).collect());
}

// ---------------------------------------------------------------------------------------------
// Pairs across contigs
// ---------------------------------------------------------------------------------------------

/// Which end of a pair across contigs a copy shares.
#[derive(Debug, Clone, Copy)]
enum CrossEnd {
    Lower,
    Far,
}

impl CrossEnd {
    /// The half-mapped copy `copy` of the pair across contigs at this end, with UMI `umi`.
    fn copy(self, umi: &str) -> Pair {
        match self {
            Self::Lower => Pair::r1_only(CROSS_LOWER, umi).named("copy"),
            Self::Far => Pair::r2_only(CROSS_FAR, umi).named("copy"),
        }
    }
}

/// A pair on one contig, `rival`, one of whose ends is an end of the pair across contigs.
#[derive(Debug, Clone, Copy)]
enum Rival {
    /// R1 forward at [`CROSS_LOWER`], its lower end.
    StartingAtTheLower,
    /// R2 reverse at [`CROSS_FAR`], its upper end.
    EndingAtTheFar,
    /// R2 reverse at [`CROSS_FAR`], its lower end, with R1 forward after it.
    StartingAtTheFar,
}

impl Rival {
    /// The pair, with UMI `umi`.
    fn pair(self, umi: &str) -> Pair {
        let (r1, r2) = match self {
            Self::StartingAtTheLower => (CROSS_LOWER, ("chr1", 1_200, true)),
            Self::EndingAtTheFar => (("chr3", 4_000, false), CROSS_FAR),
            Self::StartingAtTheFar => (("chr3", 6_000, false), CROSS_FAR),
        };
        Pair::new("rival", Some(r1), Some(r2), umi)
    }
}

/// A pair across contigs `cross` (UMI `AAAA-CCCC`) from [`CROSS_LOWER`] on chr1 to [`CROSS_FAR`]
/// on chr3, with pairs on one contig on every contig around it, a half-mapped pair `other` that
/// copies nothing, and `extra`.
fn cross_contig_pairs(extra: Vec<Pair>) -> Vec<Pair> {
    let mut pairs = vec![
        Pair::new("cross", Some(CROSS_LOWER), Some(CROSS_FAR), "AAAA-CCCC"),
        Pair::new("p1", Some(("chr1", 900, false)), Some(("chr1", 1_100, true)), "GGGG-TTTT"),
        Pair::new("p2", Some(("chr2", 900, false)), Some(("chr2", 1_100, true)), "GGGG-TTTT"),
        Pair::new("p3", Some(("chr3", 4_500, false)), Some(("chr3", 5_500, true)), "GGGG-TTTT"),
        Pair::r1_only(("chr2", 1_500, false), "AAAA-CCCC").named("other"),
    ];
    pairs.extend(extra);
    pairs
}

/// Sorts `pairs` written stamped, runs `dedup` on them with `args` ([`dedup_file`]: one and four
/// threads give the same bytes and metrics, in template-coordinate order), and returns the records
/// and aggregate metrics.
fn dedup_cross(pairs: &[Pair], args: &[&str]) -> (Vec<RecordBuf>, DeduplicationMetrics) {
    let dir = TempDir::new().unwrap();
    let sorted = sort_sam(&dir, &sam_of(pairs, true));
    let deduped = dedup_file(dir.path(), "out", &sorted, args);
    (deduped.records, metrics(&deduped.metrics))
}

/// A half-mapped pair that copies a pair across contigs, at its lower or its far end, is marked
/// (every record), counted as a duplicate orphan, and the pair is kept.
#[rstest]
fn copies_of_cross_contig_pairs_are_marked(
    #[values(CrossEnd::Lower, CrossEnd::Far)] end: CrossEnd,
) {
    let (records, counts) = dedup_cross(&cross_contig_pairs(vec![end.copy("AAAA-CCCC")]), PAIRED);
    assert_eq!(marked(&records), BTreeSet::from(["copy".to_string()]));
    assert!(records.iter().any(|r| name_of(r) == "cross"), "the pair is written");
    assert_eq!((counts.duplicate_orphans, counts.duplicate_pairs), (1, 0), "{counts:?}");
}

/// A copy as close to the pair across contigs as to a pair on one contig of another molecule at
/// the same end (whether that end is the lower or the upper end of the pair on one contig) is
/// marked, and logged as close to several; one closer to the pair across contigs is marked as its
/// copy.
#[rstest]
#[case::tie_at_the_lower_end(CrossEnd::Lower, Rival::StartingAtTheLower, "AAAA-CCCC", true)]
#[case::tie_at_the_far_end(CrossEnd::Far, Rival::EndingAtTheFar, "AAAA-CCCC", true)]
#[case::tie_with_a_pair_starting_at_the_far_end(
    CrossEnd::Far,
    Rival::StartingAtTheFar,
    "AAAA-CCCC",
    true
)]
#[case::closer_at_the_lower_end(CrossEnd::Lower, Rival::StartingAtTheLower, "AAAA-CCCG", false)]
#[case::closer_at_the_far_end(CrossEnd::Far, Rival::EndingAtTheFar, "AAAA-CCCG", false)]
fn a_copy_tied_with_a_cross_contig_pair_is_marked(
    #[case] end: CrossEnd,
    #[case] rival: Rival,
    #[case] rival_umi: &str,
    #[case] tied: bool,
) {
    let pairs = cross_contig_pairs(vec![end.copy("AAAA-CCCC"), rival.pair(rival_umi)]);
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, true));
    let Deduped { records, logs, .. } = dedup_file(dir.path(), "out", &input, PAIRED);
    assert_eq!(marked(&records), names(&["copy"]));
    let counts = dedup_half_mapped(&logs).expect("the counts");
    assert_eq!((counts.marked, counts.ambiguous), (1, u64::from(tied)), "{logs}");
}

/// A pair across contigs (chr1 to chr3) does not hide a pair on chr2 between its ends: the copy
/// `half` at an end of the pair across contigs (its lower end on chr1, or its far end on chr3) and
/// the copy `copy` at the lower end of the pair on chr2 are each marked.
#[rstest]
#[case::r1_at_the_lower_end(Pair::r1_only(LOWER, "AAAA-CCCC"))]
#[case::r2_at_the_far_end_on_a_later_contig(Pair::r2_only(("chr3", 801, true), "AAAA-CCCC"))]
fn copies_of_a_pair_across_contigs_and_of_a_pair_between_its_ends_are_marked(#[case] half: Pair) {
    let full = Pair::new("full", Some(LOWER), Some(("chr3", 801, true)), "AAAA-CCCC");
    let between =
        Pair::new("between", Some(("chr2", 501, false)), Some(("chr2", 701, true)), "AAAA-CCCC");
    let copy = Pair::r1_only(("chr2", 501, false), "AAAA-CCCC").named("copy");
    let (records, _) = dedup_cross(&[full, between, half.named("half"), copy], PAIRED);
    assert_eq!(marked(&records), BTreeSet::from(["copy".to_string(), "half".to_string()]));
}

/// Pairs across contigs with copies at both ends: to chr2, which has no pairs on it alone, and to
/// chr3, the last contig, where one far end lies past every other record and one is tied with a
/// pair on chr3 at the same end. A family of two copies, copies with other UMIs, a pair on chr3
/// and its copy, and an unmapped pair after them. Without `chr2`, the pairs with a read on chr2 and
/// their copies are left out, but `x2b`, so its far end is on a contig with no records.
fn cross_contig_copies(chr2: bool) -> Vec<Pair> {
    let to_chr2 = ("chr2", 5_000, true);
    let past_all = ("chr3", 900_000, true);
    let tied = ("chr3", 8_000, true);
    let mut pairs = vec![
        Pair::new("p1", Some(("chr1", 900, false)), Some(("chr1", 1_100, true)), "GGGG-TTTT"),
        Pair::new("x2", Some(("chr1", 1_000, false)), Some(to_chr2), "AAAA-CCCC"),
        Pair::new("x2b", Some(("chr1", 1_500, false)), Some(("chr2", 7_000, false)), "ACGT-TGCA"),
        Pair::new("x3", Some(("chr1", 2_000, false)), Some(past_all), "ACGT-TGCA"),
        Pair::new("x23", Some(("chr2", 3_000, false)), Some(("chr3", 600, true)), "AAAA-CCCC"),
        Pair::new("xtie", Some(("chr1", 3_000, false)), Some(tied), "AAAA-CCCC"),
        Pair::new("rival", Some(("chr3", 7_000, false)), Some(tied), "AAAA-CCCC"),
        Pair::new("p3", Some(("chr3", 500, false)), Some(("chr3", 700, true)), "GGGG-TTTT"),
        Pair::r1_only(("chr1", 1_000, false), "AAAA-CCCC").named("x2_lower"),
        Pair::r2_only(to_chr2, "AAAA-CCCC").named("x2_far.0"),
        Pair::r2_only(to_chr2, "AAAA-CCCC").named("x2_far.1").quality('5'),
        Pair::r2_only(to_chr2, "TTTT-GGGG").named("x2_other"),
        Pair::r1_only(("chr1", 2_000, false), "ACGT-TGCA").named("x3_lower"),
        Pair::r2_only(past_all, "ACGT-TGCA").named("x3_far"),
        Pair::r1_only(("chr2", 3_000, false), "AAAA-CCCC").named("x23_lower"),
        Pair::r2_only(("chr3", 600, true), "AAAA-CCCC").named("x23_far"),
        Pair::r2_only(tied, "AAAA-CCCC").named("tied"),
        Pair::r1_only(("chr3", 500, false), "GGGG-TTTT").named("p3_lower"),
        Pair::new("unmapped", None, None, "AAAA-CCCC"),
    ];
    let on_chr2 = |pair: &Pair| pair.r1.into_iter().chain(pair.r2).any(|site| site.0 == "chr2");
    // `x2` and `x23` and their copies, whose names start with theirs.
    pairs.retain(|pair| {
        chr2 || pair.name == "x2b" || !(on_chr2(pair) || pair.name.starts_with("x2"))
    });
    pairs
}

/// Stamped input marks the copies of pairs across contigs, at their lower and their far ends,
/// with chr2 holding records or none. `expected` lists the templates marked when chr2 holds
/// records.
#[rstest]
#[case::paired(
    PAIRED,
    &[
        "p3_lower", "tied", "x23_far", "x23_lower", "x2_far.0", "x2_far.1", "x2_lower", "x3_far",
        "x3_lower",
    ]
)]
#[case::adjacency(
    ADJACENCY,
    &[
        "p3_lower", "tied", "x23_far", "x23_lower", "x2_far.0", "x2_far.1", "x2_lower", "x3_far",
        "x3_lower",
    ]
)]
#[case::no_umi(
    NO_UMI,
    &[
        "p3_lower", "tied", "x23_far", "x23_lower", "x2_far.0", "x2_far.1", "x2_lower",
        "x2_other", "x3_far", "x3_lower",
    ]
)]
fn copies_across_contigs_are_marked_at_either_end(
    #[case] args: &[&str],
    #[case] expected: &[&str],
    #[values(true, false)] chr2: bool,
) {
    let pairs = cross_contig_copies(chr2);
    let (stamped, _) = dedup_cross(&pairs, args);
    let names: BTreeSet<String> = pairs.iter().map(|pair| pair.name.clone()).collect();
    let expected: BTreeSet<String> =
        expected.iter().map(ToString::to_string).filter(|name| names.contains(name)).collect();
    assert_eq!(marked(&stamped), expected, "marked");
}

/// `fgumi group`'s join output, with a molecule carried to its far contig (and the copy at its far
/// end joined to it) and one copy left unjoined, given to `dedup`, with or without the join: it
/// takes the carried molecule as an ordinary group where it sits, passes `--verify`, fails on no
/// order and writes every record.
#[rstest]
fn dedup_accepts_group_join_output(#[values(&[][..], OPT_OUT)] options: &[&str]) {
    let dir = TempDir::new().unwrap();
    let extra = vec![
        CrossEnd::Far.copy("AAAA-CCCC"),
        Pair::r1_only(("chr3", 7_001, false), "CATC-ATCA").named("alone"),
    ];
    let pairs = cross_contig_pairs(extra);
    let sorted = sort_sam(&dir, &sam_of(&pairs, true));
    let grouped = dir.path().join("grouped.bam");
    run_and_capture_logs("group", &sorted, &grouped, PAIRED);
    let (_, group_records) = read_bam_output(&grouped);
    assert!(
        group_records.iter().any(|r| tc_of(r).is_some_and(|tc| tc[5] & 8 != 0)),
        "group carries the pair across contigs to its far contig"
    );
    let output = dir.path().join("out.bam");
    run_dedup(&grouped, &output, &[PAIRED, options].concat());
    assert_bam_sorted(&output, "template-coordinate", Some("mi"));
    assert_every_record_written(&group_records, &read_bam_output(&output).1);
}

/// A half-mapped pair `group` found no molecule for (its UMI is far from the pair's) is written
/// with the one-primary `tc`, and `dedup` on that output does not match it against the pairs again,
/// so it stays unmarked even when dedup's own options would match it (`--no-umi`, or more
/// `--edits`); `dedup` on the sorted input before `group` marks it.
#[rstest]
#[case::no_umi(NO_UMI)]
#[case::more_edits(&["--strategy", "paired", "--edits", "8"])]
fn a_leftover_of_group_is_not_marked_under_other_matching_options(#[case] args: &[&str]) {
    let dir = TempDir::new().unwrap();
    let pairs = [Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "GGGG-TTTT").named("leftover")];
    let sorted = sort_sam(&dir, &sam_of(&pairs, true));
    let grouped = dir.path().join("grouped.bam");
    run_and_capture_logs("group", &sorted, &grouped, PAIRED);
    let (_, group_records) = read_bam_output(&grouped);
    let leftover = group_records.iter().find(|r| name_of(r) == "leftover").unwrap();
    assert_eq!(tc_of(leftover).map(|tc| tc[3]), Some(i32::MAX), "group left it unjoined");
    let after_group = dir.path().join("after_group.bam");
    run_dedup(&grouped, &after_group, args);
    assert!(marked(&read_bam_output(&after_group).1).is_empty(), "the leftover is not marked");
    let before_group = dir.path().join("before_group.bam");
    run_dedup(&sorted, &before_group, args);
    let expected: BTreeSet<String> = ["leftover".to_string()].into();
    assert_eq!(marked(&read_bam_output(&before_group).1), expected);
}

/// `fgumi clip` output ([`clip_output`]) with an unstamped half-mapped template (`clipped`),
/// another with its end and UMI and lower qualities (`copy`) and a fragment (`single`) there:
/// `group` counts both half-mapped templates late and writes them as unstamped input is, without a
/// `tc` on their primaries, so `dedup` on `group`'s output deduplicates them as `dedup` on the
/// input does: both mark the same templates and give the same molecules, and every record is
/// written. Under `identity` the three are one molecule and `copy` and `single` are marked; under
/// `paired`, which keeps a fragment and a pair's R1 apart, `clipped` and `copy` are one molecule,
/// `single` another, and `copy` is marked. Had `group` written `clipped` with the one-primary form,
/// `dedup` on its output would take it as resolved by an earlier join and deduplicate it apart
/// from `copy` and `single`: it would mark only `single` under `identity` and nothing under
/// `paired`. `group` drops secondary and supplementary records, so the input has none.
#[rstest]
fn dedup_on_group_output_marks_late_templates_as_dedup_on_the_input_does(
    #[values(IDENTITY, PAIRED)] args: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let sorted = clip_output(dir.path());
    let (group_records, group_late, grouped) = group_with(dir.path(), "grouped", &sorted, args);
    assert_eq!(
        record_inventory_unmarked(&group_records),
        record_inventory_unmarked(&read_bam_output(&sorted).1),
        "group writes every record"
    );
    assert_eq!(group_late, 2, "group counts `clipped` and `copy` late");
    for record in group_records.iter().filter(|r| ["clipped", "copy"].contains(&&*name_of(r))) {
        assert_eq!(tc_of(record), None, "{} is written as unstamped input is", name_of(record));
    }
    let identity = args == IDENTITY;
    let expected_molecules: BTreeSet<BTreeSet<String>> = if identity {
        BTreeSet::from([names(&["clipped", "copy", "single"]), names(&["full"])])
    } else {
        BTreeSet::from([names(&["clipped", "copy"]), names(&["single"]), names(&["full"])])
    };
    assert_eq!(molecules(&group_records), expected_molecules, "group's molecules");
    let after_group = dedup_file(dir.path(), "after_group", &grouped, args);
    let direct = dedup_file(dir.path(), "direct", &sorted, args);
    let expected = if identity { names(&["copy", "single"]) } else { names(&["copy"]) };
    assert_eq!(marked(&direct.records), expected, "dedup on the input");
    assert_eq!(marked(&after_group.records), expected, "dedup on group's output");
    assert_eq!(molecules(&direct.records), expected_molecules, "dedup's molecules on the input");
    assert_eq!(
        molecules(&after_group.records),
        expected_molecules,
        "dedup's molecules on group's output"
    );
}

/// `dedup` on `group`'s own output reads a molecule carried to its far contig as the pair it is
/// there: its lower end, on a contig the stream has left, is offered to no half-mapped template, so
/// what is marked and what is warned about does not depend on where the fixed-size batches of
/// position groups fall. `half` has the end and UMI of the pair `rival`, but `group` left it
/// unjoined (the carried pair ties with `rival`) and wrote it resolved, with the one-primary
/// `tc`, so `dedup` keeps it as it is, unmarked, and nothing is out of order.
#[rstest]
fn carried_molecules_give_the_same_marks_at_any_batch_boundary(
    #[values(60, 61, 62, 63, 64, 125, 126, 127, 128, 191)] fillers: u32,
) {
    let dir = TempDir::new().unwrap();
    let mut pairs: Vec<Pair> = (0..fillers)
        .map(|i| {
            let (lower, upper) = (1_000 + 37 * i, 1_300 + 37 * i);
            Pair::new(
                &format!("fill{i}"),
                Some(("chr1", lower, false)),
                Some(("chr1", upper, true)),
                "GGGG-TTTT",
            )
        })
        .collect();
    let start = ("chr1", 100_001, false);
    pairs.extend([
        Pair::new("rival", Some(start), Some(("chr1", 100_301, true)), "AAAA-CCCC"),
        Pair::new("carried", Some(start), Some(("chr2", 701, true)), "AAAA-CCCC"),
        Pair::r1_only(start, "AAAA-CCCC").named("half"),
    ]);
    for i in 0..3u32 {
        let (lower, upper) = (2_000 + 400 * i, 2_300 + 400 * i);
        pairs.push(Pair::new(
            &format!("far{i}"),
            Some(("chr2", lower, false)),
            Some(("chr2", upper, true)),
            "GGGG-TTTT",
        ));
    }
    let sorted = sort_sam(&dir, &sam_of(&pairs, true));
    let grouped = dir.path().join("grouped.bam");
    run_and_capture_logs("group", &sorted, &grouped, PAIRED);
    let (_, group_records) = read_bam_output(&grouped);
    assert!(
        group_records.iter().any(|r| tc_of(r).is_some_and(|tc| tc[5] & 8 != 0)),
        "group carries the pair across contigs to its far contig"
    );
    let output = dir.path().join("out.bam");
    let logs = run_dedup(&grouped, &output, PAIRED);
    assert!(!logs.contains(UNSTAMPED_WARNING) && !logs.contains(LONE_WARNING), "{logs}");
    assert_half_mapped(&logs, [0, 0, 0, 0]);
    let records = read_bam_output(&output).1;
    assert_every_record_written(&group_records, &records);
    assert!(marked(&records).is_empty(), "{:?}", marked(&records));
}

/// How a stamped file's pair across contigs `cross` was moved out of the head of its contig, as a
/// sort by another tool that ignores `tc` would.
#[derive(Debug, Clone, Copy)]
enum MovedCross {
    /// After the full pairs of its contig.
    AfterThePairs,
    /// After a half-mapped pair an earlier join left unjoined (keyed by one end, at the end of
    /// its contig).
    AfterATailTemplate,
}

/// A stamped file whose pair across contigs was moved out of the head of its contig makes `dedup`
/// fail at that pair, naming it, a read it should come before, and the remedy.
#[rstest]
fn stamped_file_resorted_by_another_tool_fails_naming_the_read(
    #[values(MovedCross::AfterThePairs, MovedCross::AfterATailTemplate)] how: MovedCross,
) {
    let dir = TempDir::new().unwrap();
    let tail = Pair::r1_only(("chr1", 3_000, false), "CATC-ATCA").named("tail").leftover();
    let mut pairs = cross_contig_pairs(vec![tail]);
    if matches!(how, MovedCross::AfterATailTemplate) {
        // Without a pair on one contig of chr1, so the tail template is all `cross` comes after.
        pairs.retain(|pair| pair.name != "p1");
    }
    let before = match how {
        MovedCross::AfterThePairs => "p1",
        MovedCross::AfterATailTemplate => "tail",
    };
    let sorted = sort_sam(&dir, &sam_of(&pairs, true));
    let input = rewrite(&dir, &sorted, |records| {
        let (moved, mut rest): (Vec<_>, Vec<_>) =
            std::mem::take(records).into_iter().partition(|r| name_of(r) == "cross");
        let at = rest.iter().rposition(|r| name_of(r) == before).unwrap() + 1;
        rest.splice(at..at, moved);
        *records = rest;
    });
    let output = dir.path().join("out.bam");
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["dedup", "-i", p(&input), "-o", p(&output)])
        .args(PAIRED)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success(), "dedup must fail: {stderr}");
    let named = format!("record 'cross' sorts before the earlier record '{before}'");
    for expected in [named.as_str(), "`fgumi sort --order template-coordinate`"] {
        assert!(stderr.contains(expected), "{expected:?} not in: {stderr}");
    }
}

/// Pairs across contigs (from chr1 to chr2 and from chr2 to chr3), some sharing an end and UMI,
/// beside pairs on one contig and half-mapped pairs on their lower contigs.
fn cross_contig_templates() -> Vec<Pair> {
    let mut pairs = Vec::new();
    for i in 0..40u32 {
        let (lower, far) = if i % 2 == 0 { ("chr1", "chr2") } else { ("chr2", "chr3") };
        let umi = ["ACGT-TGCA", "CATC-GGAT"][(i / 3 % 2) as usize];
        let at = (lower, 1_000 + 20 * (i / 2), false);
        pairs.push(Pair::new(
            &format!("cross{i}"),
            Some(at),
            Some((far, 5_000 + 30 * i, true)),
            umi,
        ));
        pairs.push(Pair::new(
            &format!("full{i}"),
            Some(at),
            Some((lower, 1_300 + 20 * i, true)),
            umi,
        ));
        if i % 3 == 0 {
            pairs.push(Pair::r1_only(at, umi).named(&format!("half{i}")));
        }
    }
    pairs
}

/// With `--no-half-mapped-join`, `dedup` takes stamped input (pairs across contigs and half-mapped
/// pairs at the head of their contig) as ordinary groups where they sit: it succeeds with
/// `--verify`, marks no copy, writes every record, its output is in template-coordinate order, and
/// sorting it again moves no molecule.
#[rstest]
#[case::with_cross_contig_pairs(cross_contig_templates())]
#[case::with_half_mapped(many_templates(true))]
fn opt_out_on_stamped_input_keeps_output_sorted(#[case] pairs: Vec<Pair>) {
    let dir = TempDir::new().unwrap();
    let input = sort_sam(&dir, &sam_of(&pairs, true));
    let (deduped, resorted) = (dir.path().join("d.bam"), dir.path().join("rs.bam"));
    run_dedup(&input, &deduped, &[PAIRED, OPT_OUT].concat());
    assert_bam_sorted(&deduped, "template-coordinate", Some("mi"));
    sort(&deduped, &resorted, &["--key-types", "mi"]);
    let records = read_bam_output(&deduped).1;
    assert_every_record_written(&read_bam_output(&input).1, &records);
    let halves: BTreeSet<String> =
        records.iter().map(name_of).filter(|n| n.starts_with("half")).collect();
    assert!(marked(&records).is_disjoint(&halves), "no copy is marked");
    assert_eq!(molecule_runs(&read_bam_output(&resorted).1), molecule_runs(&records));
}

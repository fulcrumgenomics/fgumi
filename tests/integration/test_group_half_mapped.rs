//! `fgumi group`'s half-mapped join: a half-mapped pair (one read mapped, its mate not) stamped
//! with the "first" form of `tc` by `fgumi zipper` (its default) and sorted ahead of its
//! contig's full pairs is given the molecule of a full pair that shares its end, and written inside
//! that molecule with the molecule's template coordinate in `tc`. One that joins nothing is written
//! at the end of its contig with the one-primary (`i32::MAX`) form of `tc`.
//!
//! Every input is written as SAM, with the "first" form of `tc` stamped directly on the
//! half-mapped pairs and the "cross-first" form on pairs across contigs (as zipper writes them),
//! and sorted with `fgumi sort --order template-coordinate`. Input without them (unstamped) is
//! not joined: it is grouped as with `--no-half-mapped-join`, with one warning.

use std::collections::{BTreeMap, BTreeSet};
use std::ffi::OsStr;
use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::BufReader;
use std::path::{Path, PathBuf};

use fgumi_lib::sam::SamTag;
use fgumi_raw_bam::TemplateCoordinateTag;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::data::field::value::Array;
use rstest::rstest;
use tempfile::TempDir;

use crate::helpers::assertions::assert_bam_sorted;
use crate::helpers::bam_generator::write_bam;
use crate::helpers::cli::{
    Spilled, clipped_mixed_input, half_mapped_spilled as spilled, run_and_capture_logs,
    run_args_and_capture_logs, run_cell, utf8_path as p,
};
use crate::helpers::cutover::{decompressed_records_without_pg, fnv1a};
use crate::helpers::read_bam_output;

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n\
                      @SQ\tSN:chr1\tLN:1000000\n\
                      @SQ\tSN:chr2\tLN:1000000\n\
                      @SQ\tSN:chr3\tLN:1000000\n\
                      @RG\tID:A\tSM:s\tLB:l1\n\
                      @RG\tID:B\tSM:s\tLB:l2\n";

/// [`HEADER`] with a fourth contig, chr4.
const HEADER_WITH_CHR4: &str = "@HD\tVN:1.6\tSO:unsorted\n\
                                @SQ\tSN:chr1\tLN:1000000\n\
                                @SQ\tSN:chr2\tLN:1000000\n\
                                @SQ\tSN:chr3\tLN:1000000\n\
                                @SQ\tSN:chr4\tLN:1000000\n\
                                @RG\tID:A\tSM:s\tLB:l1\n\
                                @RG\tID:B\tSM:s\tLB:l2\n";

const PAIRED: &[&str] = &["--strategy", "paired"];
const IDENTITY: &[&str] = &["--strategy", "identity"];
const ADJACENCY: &[&str] = &["--strategy", "adjacency"];
const EDIT: &[&str] = &["--strategy", "edit"];
const NO_UMI: &[&str] = &["--strategy", "identity", "--no-umi"];

/// Opts out of the half-mapped join, which `group` does by default.
const OPT_OUT: &[&str] = &["--no-half-mapped-join"];

/// The one-primary form's second slot.
const MAX: i32 = i32::MAX;

/// Where a read maps: contig, 1-based position, and whether it is on the reverse strand. Reads
/// are 10 bases long, so a reverse read's unclipped 5' position is 9 bases to the right.
type Site = (&'static str, u32, bool);

const LOWER: Site = ("chr1", 501, false);
const UPPER: Site = ("chr1", 701, true);

/// The `tc` a half-mapped pair joined to the molecule of a full pair with R1 at [`LOWER`] and R2
/// at [`UPPER`] carries: that pair's coordinate `[0, 501, 0, 0, 710, 1]` in the "joined" form,
/// the joined bit (2) set in the second slot's strand value.
const JOINED_TC: [i32; 6] = [0, 501, 0, 0, 710, 3];

fn tid(contig: &str) -> i32 {
    ["chr1", "chr2", "chr3", "chr4"]
        .iter()
        .position(|c| *c == contig)
        .map(|i| i32::try_from(i).unwrap())
        .expect("a known contig")
}

/// A site's 1-based unclipped 5' position.
fn five_prime((_, pos, reverse): Site) -> i32 {
    i32::try_from(pos).unwrap() + if reverse { 9 } else { 0 }
}

/// The "first" form of `tc` for a half-mapped pair mapped at `site`.
fn first_tc(site: Site) -> [i32; 6] {
    [tid(site.0), five_prime(site), i32::from(site.2), -1, 0, 0]
}

/// The one-primary (`i32::MAX`) form of `tc` for a half-mapped pair mapped at `site`.
fn max_tc(site: Site) -> [i32; 6] {
    [tid(site.0), five_prime(site), i32::from(site.2), MAX, MAX, 0]
}

/// The "carried" form of `tc` (marker 8) of a molecule from `lower` to `far` on a later contig,
/// with the "joined" marker (2) too if `joined`, as `group` writes it on the molecule's records
/// and on the copies joined to it.
fn carried_tc(lower: Site, far: Site, joined: bool) -> [i32; 6] {
    let marker = if joined { 8 | 2 } else { 8 };
    [
        tid(lower.0),
        five_prime(lower),
        i32::from(lower.2),
        tid(far.0),
        five_prime(far),
        i32::from(far.2) | marker,
    ]
}

#[derive(Clone)]
struct Pair {
    name: String,
    r1: Option<Site>,
    r2: Option<Site>,
    umi: Option<String>,
    cell: Option<&'static str>,
    read_group: &'static str,
    /// A pair written with its first mapped read only (a lone mate).
    lone: bool,
    /// An unpaired read at `r1`.
    fragment: bool,
    /// A pair across contigs stamped with the "carried" form of `tc` (as `group` writes a
    /// molecule carried to its far contig), not the "cross-first" form zipper stamps.
    carried: bool,
    /// The mapping quality of its mapped reads.
    mapq: u8,
}

impl Pair {
    fn new(name: &str, r1: Option<Site>, r2: Option<Site>, umi: &str) -> Self {
        Self {
            name: name.to_string(),
            r1,
            r2,
            umi: Some(umi.to_string()),
            cell: None,
            read_group: "A",
            lone: false,
            fragment: false,
            carried: false,
            mapq: 60,
        }
    }

    /// A full pair with R1 at `LOWER` and R2 at `UPPER`.
    fn full(umi: &str) -> Self {
        Self::new("full", Some(LOWER), Some(UPPER), umi)
    }

    /// A full pair with R1 at `UPPER` and R2 at `LOWER`.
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

    /// An unpaired read mapped at `site`.
    fn fragment(site: Site, umi: &str) -> Self {
        Self { fragment: true, ..Self::new("fragment", Some(site), None, umi) }
    }

    /// This pair with mapping quality `mapq` on its mapped reads (and their `MQ`).
    fn mapq(mut self, mapq: u8) -> Self {
        self.mapq = mapq;
        self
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

    fn without_umi(mut self) -> Self {
        self.umi = None;
        self
    }

    /// This pair as a lone mate: its first mapped read alone, its mate (unmapped, or mapped to
    /// another contig) absent. Zipper stamps no `tc` on it.
    fn lone(mut self) -> Self {
        self.lone = true;
        self
    }

    /// This pair across contigs, stamped with the "carried" form of `tc`.
    fn carried(mut self) -> Self {
        self.carried = true;
        self
    }

    /// The `tc` of a pair across contigs, stamped: its two ends, the one on the lower contig
    /// first, with the "cross-first" marker (4), or the "carried" one (8), on the second strand.
    fn cross_tc(&self) -> Option<[i32; 6]> {
        let (Some(a), Some(b)) = (self.r1, self.r2) else { return None };
        if a.0 == b.0 {
            return None;
        }
        let (lower, far) = if tid(a.0) < tid(b.0) { (a, b) } else { (b, a) };
        let marker = if self.carried { 8 } else { 4 };
        Some([
            tid(lower.0),
            five_prime(lower),
            i32::from(lower.2),
            tid(far.0),
            five_prime(far),
            i32::from(far.2) | marker,
        ])
    }

    /// The mapped site of a half-mapped pair.
    fn half_site(&self) -> Option<Site> {
        match (self.r1, self.r2) {
            (Some(site), None) | (None, Some(site)) => Some(site),
            _ => None,
        }
    }

    /// Writes both records (a lone mate only its mapped read); a half-mapped pair that is not a
    /// lone mate gets the "first" form of `tc` if `stamp`, and a pair across contigs its
    /// "cross-first" (or "carried") form.
    fn write_sam(&self, sam: &mut String, stamp: bool) {
        if self.fragment {
            let (contig, pos, reverse) = self.r1.expect("a fragment's site");
            let flags = if reverse { 0x10 } else { 0 };
            write!(
                sam,
                "{}\t{flags}\t{contig}\t{pos}\t60\t10M\t*\t0\t0\tACGTACGTAC\t{}\tRG:Z:{}",
                self.name,
                "I".repeat(10),
                self.read_group,
            )
            .unwrap();
            if let Some(umi) = &self.umi {
                write!(sam, "\tRX:Z:{umi}").unwrap();
            }
            sam.push('\n');
            return;
        }
        for (own, mate, segment) in [(self.r1, self.r2, 0x40), (self.r2, self.r1, 0x80)] {
            // A lone mate is its first mapped read alone.
            if self.lone && (own.is_none() || (segment == 0x80 && self.r1.is_some())) {
                continue;
            }
            let mut flags = 0x1 | segment;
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
            let mate_contig = if mate_place.0 == place.0 { "=" } else { mate_place.0 };
            let (mapq, cigar) = if own.is_some() { (self.mapq, "10M") } else { (0, "*") };
            write!(
                sam,
                "{}\t{flags}\t{}\t{}\t{mapq}\t{cigar}\t{mate_contig}\t{}\t0\tACGTACGTAC\t{}\t\
                 RG:Z:{}",
                self.name,
                place.0,
                place.1,
                mate_place.1,
                "I".repeat(10),
                self.read_group,
            )
            .unwrap();
            if let Some(umi) = &self.umi {
                write!(sam, "\tRX:Z:{umi}").unwrap();
            }
            if let Some(cell) = self.cell {
                write!(sam, "\tCB:Z:{cell}").unwrap();
            }
            if mate.is_some() {
                write!(sam, "\tMC:Z:10M\tMQ:i:{}", self.mapq).unwrap();
            }
            if let (true, false, Some(site)) = (stamp, self.lone, self.half_site()) {
                let tc = first_tc(site).map(|v| v.to_string()).join(",");
                write!(sam, "\ttc:B:i,{tc}").unwrap();
            }
            if let (true, false, Some(tc)) = (stamp, self.lone, self.cross_tc()) {
                let tc = tc.map(|v| v.to_string()).join(",");
                write!(sam, "\ttc:B:i,{tc}").unwrap();
            }
            sam.push('\n');
        }
    }
}

fn run(args: &[&str]) -> String {
    run_args_and_capture_logs(&args.iter().map(OsStr::new).collect::<Vec<_>>())
}

/// The SAM text of `pairs`, stamped (half-mapped pairs carry the "first" `tc`, pairs across
/// contigs the "cross-first" one) if `stamp`.
fn sam_of(pairs: &[Pair], stamp: bool) -> String {
    sam_with_header(HEADER, pairs, stamp)
}

/// [`sam_of`] with `header` in place of [`HEADER`].
fn sam_with_header(header: &str, pairs: &[Pair], stamp: bool) -> String {
    let mut sam = header.to_string();
    for pair in pairs {
        pair.write_sam(&mut sam, stamp);
    }
    sam
}

/// Writes `pairs` (stamped) and sorts them by template coordinate.
fn sorted_input(dir: &TempDir, pairs: &[Pair]) -> PathBuf {
    let (unsorted, sorted) = (dir.path().join("in.sam"), dir.path().join("in.bam"));
    fs::write(&unsorted, sam_of(pairs, true)).unwrap();
    run(&["sort", "-i", p(&unsorted), "-o", p(&sorted), "--order", "template-coordinate"]);
    sorted
}

/// Runs `group` on `input` with `args`, requiring every record it does not filter to be written
/// once and unchanged ([`unfiltered_records`]), and returns its stderr.
fn group_file(input: &Path, output: &Path, args: &[&str]) -> String {
    let logs = run_and_capture_logs("group", input, output, args);
    let mut written = read_bam_output(output).1;
    if args.contains(&"--realign-window") {
        written = records_without(&written, SamTag::RW);
    }
    assert!(
        record_inventory(&written) == record_inventory(&unfiltered_records(input)),
        "the records of {} are not those of {}",
        p(output),
        p(input)
    );
    logs
}

/// The records of `input` (BAM, or SAM by its extension) that `group` keeps by default: the primary
/// records of each template whose mapped reads have mapping quality 1 or more and whose UMI is there
/// and has no `N`.
fn unfiltered_records(input: &Path) -> Vec<RecordBuf> {
    let records = if input.extension().is_some_and(|extension| extension == "sam") {
        let mut reader = noodles::sam::io::Reader::new(BufReader::new(File::open(input).unwrap()));
        let header = reader.read_header().unwrap();
        reader.record_bufs(&header).map(Result::unwrap).collect()
    } else {
        read_bam_output(input).1
    };
    let usable = |record: &RecordBuf| {
        let umi = match record.data().get(&SamTag::RX.to_noodles_tag()) {
            Some(Value::String(umi)) => !umi.contains(&b'N'),
            _ => false,
        };
        let mapq = record.mapping_quality().map_or(0, u8::from);
        umi && (record.flags().is_unmapped() || mapq >= 1)
    };
    let primary =
        |record: &RecordBuf| !record.flags().is_secondary() && !record.flags().is_supplementary();
    let filtered: BTreeSet<String> =
        records.iter().filter(|r| primary(r) && !usable(r)).map(name_of).collect();
    records.into_iter().filter(|r| primary(r) && !filtered.contains(&name_of(r))).collect()
}

/// Sorts `pairs`, groups them with `args` (joining, the default) with one and four threads,
/// requires the same bytes from both and a template-coordinate order `fgumi sort --verify`
/// accepts, and returns the records written.
fn join(pairs: &[Pair], args: &[&str]) -> Vec<RecordBuf> {
    join_with_metrics(pairs, args).0
}

/// [`join`], also returning the half-mapped columns of the grouping metrics, which must be the
/// same from both runs, with `half_mapped_seen` the sum of the five outcome columns.
fn join_with_metrics(pairs: &[Pair], args: &[&str]) -> (Vec<RecordBuf>, BTreeMap<String, u64>) {
    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, pairs);
    let outputs = ["1", "4"].map(|threads| {
        let output = dir.path().join(format!("out.{threads}.bam"));
        let metrics = dir.path().join(format!("metrics.{threads}.txt"));
        group_file(
            &input,
            &output,
            &[args, &["--verify", "--threads", threads, "--grouping-metrics", p(&metrics)]]
                .concat(),
        );
        (output, half_mapped_counts(&grouping_metrics(&metrics)))
    });
    assert_eq!(
        decompressed_records_without_pg(&outputs[0].0),
        decompressed_records_without_pg(&outputs[1].0),
        "the output must not depend on --threads"
    );
    assert_eq!(outputs[0].1, outputs[1].1, "the metrics must not depend on --threads");
    assert_bam_sorted(&outputs[0].0, "template-coordinate", Some("mi"));
    let records = read_bam_output(&outputs[0].0).1;
    check_records(&records);
    let [(_, counts), _] = outputs;
    (records, counts)
}

/// The half-mapped columns of grouping metrics `metrics`, checking that `half_mapped_seen` is the
/// sum of the five outcome columns and that `half_mapped_joined_cross` is at most the joins at
/// either end.
fn half_mapped_counts(metrics: &BTreeMap<String, String>) -> BTreeMap<String, u64> {
    let counts: BTreeMap<String, u64> = metrics
        .iter()
        .filter(|(column, _)| column.starts_with("half_mapped_"))
        .map(|(column, value)| (column.clone(), value.parse().unwrap()))
        .collect();
    let outcomes = ["joined_lower", "joined_upper", "ambiguous", "no_match", "late"]
        .map(|outcome| counts[&format!("half_mapped_{outcome}")]);
    assert_eq!(counts["half_mapped_seen"], outcomes.iter().sum::<u64>(), "{counts:?}");
    assert!(
        counts["half_mapped_joined_cross"]
            <= counts["half_mapped_joined_lower"] + counts["half_mapped_joined_upper"],
        "{counts:?}"
    );
    assert!(
        counts["half_mapped_joined_chained"]
            <= counts["half_mapped_joined_lower"] + counts["half_mapped_joined_upper"],
        "{counts:?}"
    );
    counts
}

fn name_of(record: &RecordBuf) -> String {
    record.name().expect("named record").to_string()
}

/// Complete record multiplicities, ignoring only the MI and tc assigned by group.
/// Aux order and integer storage widths are not alignment-record content.
fn record_inventory(records: &[RecordBuf]) -> BTreeMap<String, usize> {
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

/// Decode the generated SAM directly, without running sort or group.
fn generated_records(pairs: &[Pair]) -> Vec<RecordBuf> {
    let sam = sam_of(pairs, false);
    let mut reader = noodles::sam::io::Reader::new(sam.as_bytes());
    let header = reader.read_header().unwrap();
    reader.record_bufs(&header).map(Result::unwrap).collect()
}

#[rstest]
#[case::unchanged("unchanged", true)]
#[case::dropped_template("template", false)]
#[case::dropped_segment("segment", false)]
#[case::duplicated_mate("mate", false)]
#[case::changed_mapq("mapq", false)]
#[case::changed_status("status", false)]
#[case::changed_duplicate_flag("duplicate", false)]
fn record_inventory_detects_loss_and_corruption(#[case] change: &str, #[case] equal: bool) {
    let input = generated_records(&[Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")]);
    let mut output = input.clone();
    match change {
        "template" => output.truncate(2),
        "segment" => {
            output.pop();
        }
        "mate" => output[3] = output[2].clone(),
        "mapq" => *output[0].mapping_quality_mut() = None,
        "status" => *output[0].flags_mut() |= noodles::sam::alignment::record::Flags::SECONDARY,
        "duplicate" => *output[3].flags_mut() |= noodles::sam::alignment::record::Flags::DUPLICATE,
        "unchanged" => {}
        _ => unreachable!(),
    }
    assert_eq!(record_inventory(&output) == record_inventory(&input), equal);
}

fn mi_of(record: &RecordBuf) -> Option<String> {
    match record.data().get(&SamTag::MI.to_noodles_tag())? {
        Value::String(mi) => Some(mi.to_string()),
        other => panic!("MI is not a string: {other:?}"),
    }
}

/// The `tc` of `record`, if it has one.
pub(crate) fn tc_of(record: &RecordBuf) -> Option<[i32; 6]> {
    match record.data().get(&SamTag::TC.to_noodles_tag())? {
        Value::Array(Array::Int32(values)) => Some(values.clone().try_into().expect("6 values")),
        other => panic!("tc is not a B:i array: {other:?}"),
    }
}

/// The base (without strand suffix) of an MI.
fn base(mi: &str) -> &str {
    mi.split('/').next().unwrap()
}

/// Checks every record of a joined output: all records of one molecule (both strands) are
/// adjacent, the records of one template share their `MI` and `tc`, no full pair on one contig
/// carries `tc`, every pair of a molecule across contigs carries the "carried" form of its
/// coordinate (it is written on its far contig), and every half-mapped template carries either the
/// "joined" form of its molecule's full pairs' coordinate (if it shares its molecule with a full
/// pair; "carried" too for a molecule across contigs) or the one-primary `i32::MAX` form. Fully
/// unmapped templates carry no `tc`.
fn check_records(records: &[RecordBuf]) {
    /// A record's `MI` and `tc`.
    type Tags = (Option<String>, Option<[i32; 6]>);
    let _ = molecules(records);
    let mut templates: BTreeMap<String, BTreeSet<Tags>> = BTreeMap::new();
    for record in records {
        templates.entry(name_of(record)).or_default().insert((mi_of(record), tc_of(record)));
    }
    for (name, tags) in &templates {
        assert_eq!(tags.len(), 1, "{name}: its records disagree on MI/tc: {tags:?}");
    }
    let is_unmapped =
        |record: &RecordBuf| record.flags().is_unmapped() && record.flags().is_mate_unmapped();
    let is_half = |record: &RecordBuf| {
        !is_unmapped(record) && (record.flags().is_unmapped() || record.flags().is_mate_unmapped())
    };
    let mut primaries: BTreeMap<String, usize> = BTreeMap::new();
    for record in records {
        *primaries.entry(name_of(record)).or_default() += 1;
    }
    // Each full-pair molecule's coordinate, from its primaries' contig, unclipped 5' position
    // (reads are 10 bases long) and strand, lower end first, in the "joined" form.
    let mut ends: BTreeMap<String, BTreeSet<(i32, i32, i32)>> = BTreeMap::new();
    for record in records.iter().filter(|r| !is_half(r) && !is_unmapped(r)) {
        let tid = i32::try_from(record.reference_sequence_id().expect("mapped")).unwrap();
        let start = i32::try_from(usize::from(record.alignment_start().expect("mapped"))).unwrap();
        let reverse = record.flags().is_reverse_complemented();
        let end = (tid, start + if reverse { 9 } else { 0 }, i32::from(reverse));
        ends.entry(base(&mi_of(record).expect("an MI")).to_string()).or_default().insert(end);
    }
    // A molecule's coordinate, with `marker` added to the last value, and the "carried" marker
    // too if its ends are on two contigs.
    let molecule_tc = |molecule: &str, marker: i32| -> Option<[i32; 6]> {
        let ends: Vec<_> = ends.get(molecule)?.iter().copied().collect();
        let ((t1, p1, n1), (t2, p2, n2)) = (ends[0], *ends.last().unwrap());
        let carried = if t1 == t2 { 0 } else { 8 };
        Some([t1, p1, n1, t2, p2, n2 | marker | carried])
    };
    let joined_tc = |molecule: &str| molecule_tc(molecule, 2);
    for record in records {
        let tc = tc_of(record);
        if is_unmapped(record) {
            assert_eq!(tc, None, "{}: an unmapped template carries tc", name_of(record));
            continue;
        }
        if !is_half(record) {
            let molecule = base(&mi_of(record).expect("an MI")).to_string();
            // A pair across contigs with both its records is carried, or left in place with the
            // mark of `fgumi sort` that no copy can join its far end; a lone mate has no `tc`.
            let mut expected = molecule_tc(&molecule, 0)
                .filter(|tc| tc[0] != tc[3] && primaries[&name_of(record)] > 1);
            if tc.is_some_and(|tc| tc[5] & TemplateCoordinateTag::NO_HALF_MAPPED_FAR != 0) {
                let in_place =
                    TemplateCoordinateTag::CROSS_FIRST | TemplateCoordinateTag::NO_HALF_MAPPED_FAR;
                expected =
                    expected.map(|tc| [tc[0], tc[1], tc[2], tc[3], tc[4], tc[5] & 1 | in_place]);
            }
            assert_eq!(tc, expected, "{}: a full pair with the wrong tc", name_of(record));
            continue;
        }
        let tc = tc.unwrap_or_else(|| panic!("{}: a half-mapped pair has no tc", name_of(record)));
        if let Some(expected) = joined_tc(base(&mi_of(record).expect("an MI"))) {
            assert_eq!(tc, expected, "{}: joined with the wrong tc", name_of(record));
        } else {
            assert_eq!(
                (tc[3], tc[4]),
                (MAX, MAX),
                "{}: unjoined but tc is {tc:?}",
                name_of(record)
            );
        }
    }
}

/// The templates of each molecule, both strands together, requiring its records to be adjacent.
fn molecules(records: &[RecordBuf]) -> BTreeSet<BTreeSet<String>> {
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

fn names(names: &[&str]) -> BTreeSet<String> {
    names.iter().map(ToString::to_string).collect()
}

/// The `MI` of template `name`, which all its records must have.
fn mi_of_template(records: &[RecordBuf], name: &str) -> String {
    let mis: BTreeSet<_> =
        records.iter().filter(|r| name_of(r) == name).map(|r| mi_of(r).expect("an MI")).collect();
    assert_eq!(mis.len(), 1, "{name}: {mis:?}");
    mis.into_iter().next().unwrap()
}

/// The `tc` of template `name`, which all its records must have.
fn tc_of_template(records: &[RecordBuf], name: &str) -> Option<[i32; 6]> {
    let tcs: BTreeSet<_> = records.iter().filter(|r| name_of(r) == name).map(tc_of).collect();
    assert_eq!(tcs.len(), 1, "{name}: {tcs:?}");
    tcs.into_iter().next().unwrap()
}

// ---------------------------------------------------------------------------------------------
// Which molecule a half-mapped pair joins
// ---------------------------------------------------------------------------------------------

/// A half-mapped pair with a full pair's lower or upper end and its UMI joins the full pair's
/// molecule, and takes its template coordinate, under every strategy.
#[rstest]
#[case::lower_end(Pair::r1_only(LOWER, "AAAA-CCCC"))]
#[case::upper_end(Pair::r2_only(UPPER, "AAAA-CCCC"))]
fn joins_the_molecule_at_either_end(
    #[case] half: Pair,
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY, NO_UMI)] args: &[&str],
) {
    let records = join(&[Pair::full("AAAA-CCCC"), half], args);
    assert_eq!(records.len(), 4, "both records of the half-mapped pair are kept");
    assert_eq!(mi_of_template(&records, "half"), mi_of_template(&records, "full"));
    assert_eq!(tc_of_template(&records, "half"), Some(JOINED_TC));
    assert_eq!(tc_of_template(&records, "full"), None);
}

/// The group tee writes the join's final MI/tc and order, including a molecule carried
/// behind ordinary pairs on its far contig, without perturbing downstream consensus.
#[rstest]
#[case::joined_on_one_contig(Pair::full("AAAA-CCCC"), JOINED_TC, None)]
#[case::carried_to_far_contig(
    Pair::new("full", Some(LOWER), Some(("chr2", 701, true)), "AAAA-CCCC"),
    carried_tc(LOWER, ("chr2", 701, true), true),
    Some(carried_tc(LOWER, ("chr2", 701, true), false)),
)]
fn group_side_output_keeps_joined_and_carried_templates(
    #[case] full: Pair,
    #[case] expected_half_tc: [i32; 6],
    #[case] expected_full_tc: Option<[i32; 6]>,
    #[values(
        crate::test_runall_group_output::Runtime::OneThread,
        crate::test_runall_group_output::Runtime::OneThreadTraced,
        crate::test_runall_group_output::Runtime::FourThreads
    )]
    runtime: crate::test_runall_group_output::Runtime,
) {
    use crate::helpers::assertions::assert_has_bgzf_eof;
    use crate::test_runall_command::run_ok_with_env;
    use crate::test_runall_group_output::assert_headers_match;

    let dir = TempDir::new().unwrap();
    let far = full.r2.expect("full pair's second end").0;
    let control =
        Pair::new("control", Some((far, 101, false)), Some((far, 301, true)), "GGGG-TTTT");
    let pairs = [full, control, Pair::r1_only(LOWER, "AAAA-CCCC")];
    let input = sorted_input(&dir, &pairs);
    let [side, main, plain, expected] =
        ["side.bam", "main.bam", "plain.bam", "expected.bam"].map(|f| dir.path().join(f));
    let run = |output: &Path, stop: &str, extra: &[&str]| {
        let args = [
            "runall",
            "--start-from",
            "group",
            "--stop-after",
            stop,
            "--group::strategy",
            "adjacency",
            "--group::verify",
            "--threads",
            runtime.threads(),
            "-i",
            p(&input),
            "-o",
            p(output),
        ];
        run_ok_with_env([args.as_slice(), extra].concat(), runtime.envs(), "joined group tee");
    };
    let consensus = &["--consensus", "simplex", "--simplex::min-reads", "1"];
    run(&main, "consensus", &[consensus.as_slice(), &["--group::output", p(&side)]].concat());
    run(&plain, "consensus", consensus);
    run(&expected, "group", &[]);

    let (side_header, side_records) = read_bam_output(&side);
    let (expected_header, expected_records) = read_bam_output(&expected);
    assert_eq!(side_records, expected_records, "tee vs terminal group record identity and order");
    assert_eq!(
        record_inventory(&side_records),
        record_inventory(&generated_records(&pairs)),
        "every input record survives unchanged except for MI and tc",
    );
    assert_headers_match(&side_header, &expected_header);
    assert_eq!(
        side_records.iter().map(name_of).collect::<Vec<_>>(),
        ["control", "control", "full", "full", "half", "half"],
        "a carried molecule sorts after the ordinary pairs on its far contig",
    );
    assert_eq!(mi_of_template(&side_records, "half"), mi_of_template(&side_records, "full"));
    assert_ne!(mi_of_template(&side_records, "control"), mi_of_template(&side_records, "full"));
    assert_eq!(tc_of_template(&side_records, "half"), Some(expected_half_tc));
    assert_eq!(tc_of_template(&side_records, "full"), expected_full_tc);
    assert_eq!(tc_of_template(&side_records, "control"), None);
    check_records(&side_records);
    assert_has_bgzf_eof(&side);
    assert_bam_sorted(&side, "template-coordinate", Some("mi"));

    let (main_header, main_records) = read_bam_output(&main);
    let (plain_header, plain_records) = read_bam_output(&plain);
    assert!(!main_records.is_empty(), "the joined molecules reach consensus");
    assert_eq!(main_records, plain_records, "the tee must not change downstream consensus");
    assert_headers_match(&main_header, &plain_header);
}

/// A half-mapped pair that differs from the full pair in UMI, position, strand, contig, library
/// or cell stays on its own, with the one-primary form of `tc`.
#[rstest]
#[case::other_umi(Pair::r1_only(LOWER, "GGGG-CCCC"))]
#[case::other_position(Pair::r1_only(("chr1", 502, false), "AAAA-CCCC"))]
#[case::other_strand(Pair::r1_only(("chr1", 492, true), "AAAA-CCCC"))]
#[case::other_contig(Pair::r1_only(("chr2", 501, false), "AAAA-CCCC"))]
#[case::two_libraries(Pair::r1_only(LOWER, "AAAA-CCCC").read_group("B"))]
#[case::other_cell(Pair::r1_only(LOWER, "AAAA-CCCC").cell("TTTT"))]
fn other_half_mapped_pairs_stay_apart(
    #[case] half: Pair,
    #[values(PAIRED, IDENTITY, EDIT, ADJACENCY)] args: &[&str],
) {
    let site = half.half_site().unwrap();
    let records = join(&[Pair::full("AAAA-CCCC").cell("ACGT"), half.cell_or("ACGT")], args);
    assert_eq!(molecules(&records), BTreeSet::from([names(&["full"]), names(&["half"])]));
    assert_eq!(tc_of_template(&records, "half"), Some(max_tc(site)));
}

impl Pair {
    /// Sets the cell barcode to `cell` unless the pair has one.
    fn cell_or(self, cell: &'static str) -> Self {
        if self.cell.is_some() { self } else { self.cell(cell) }
    }
}

/// Cell barcodes: a half-mapped pair joins only a molecule of its own cell.
#[rstest]
#[case::same_cell("TTTT", true)]
#[case::other_cell("ACGT", false)]
fn cell_barcodes_are_kept_apart(#[case] full_cell: &'static str, #[case] joined: bool) {
    let pairs =
        [Pair::full("AAAA-CCCC").cell(full_cell), Pair::r1_only(LOWER, "AAAA-CCCC").cell("TTTT")];
    let records = join(&pairs, PAIRED);
    assert_eq!(mi_of_template(&records, "half") == mi_of_template(&records, "full"), joined);
}

/// Two libraries: a pair of the other library does not make the end ambiguous.
#[test]
fn a_pair_of_another_library_does_not_make_an_end_ambiguous() {
    let elsewhere = Pair::new("elsewhere", Some(LOWER), Some(("chr1", 801, true)), "AAAA-CCCC");
    let pairs =
        [elsewhere.read_group("B"), Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")];
    assert_eq!(
        molecules(&join(&pairs, PAIRED)),
        BTreeSet::from([names(&["elsewhere"]), names(&["full", "half"])])
    );
}

/// Ties: two molecules as close as each other get nothing.
#[rstest]
#[case::two_second_ends(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::new("longer", Some(LOWER), Some(("chr1", 801, true)), "AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC"),
    ],
    &["--edits", "1"],
    &["full", "longer", "half"]
)]
#[case::two_molecules_of_one_group(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::full("GGTT-CCCC").named("longer"),
        Pair::r2_only(UPPER, "AATT-CCCC"),
    ],
    &["--edits", "2"],
    &["full", "longer", "half"]
)]
fn a_tie_joins_nothing(
    #[case] pairs: Vec<Pair>,
    #[case] edits: &[&str],
    #[case] alone: &[&str],
    #[values(PAIRED, ADJACENCY)] args: &[&str],
) {
    let (records, counts) = join_with_metrics(&pairs, &[args, edits].concat());
    let expected: BTreeSet<_> = alone.iter().map(|name| names(&[name])).collect();
    assert_eq!(molecules(&records), expected);
    assert_eq!((counts["half_mapped_ambiguous"], counts["half_mapped_no_match"]), (1, 0));
}

/// The molecule with the closest UMI gets the template, whatever its second end is; one out of
/// the edits joins nothing.
#[rstest]
#[case::exact_over_close("AAAACC", &["AAAACC", "AAAACT"], Some(0))]
#[case::exact_over_close_in_any_order("AAAACT", &["AAAACC", "AAAACT"], Some(1))]
#[case::close_over_far("AAAAGT", &["AACCGT", "AAACGT"], Some(1))]
#[case::one_error("AAAACG", &["AAAACC", "TTTTTT"], Some(0))]
#[case::two_as_close("AAAACC", &["AAAACG", "AAAACT"], None)]
#[case::out_of_edits("AAAAGG", &["AAAACC", "TTTTTT"], None)]
fn the_closest_molecule_wins(
    #[case] umi: &str,
    #[case] molecules_at_end: &[&str],
    #[case] expected: Option<usize>,
    #[values("paired", "adjacency", "edit")] strategy: &str,
) {
    let mut pairs = Vec::new();
    for (i, known) in molecules_at_end.iter().enumerate() {
        let far = 701 + 100 * u32::try_from(i).unwrap();
        for j in 0..3 {
            let name = format!("full{i}.{j}");
            let umi = format!("{known}-CCCCCC");
            pairs.push(Pair::new(&name, Some(LOWER), Some(("chr1", far, true)), &umi));
        }
    }
    pairs.push(Pair::r1_only(LOWER, &format!("{umi}-CCCCCC")));
    let records = join(&pairs, &["--strategy", strategy, "--edits", "1"]);
    let half = mi_of_template(&records, "half");
    for i in 0..molecules_at_end.len() {
        let full = mi_of_template(&records, &format!("full{i}.0"));
        assert_eq!(half == full, expected == Some(i), "{i}: {half} {full}");
    }
}

/// `--edits`: a UMI error on the mapped end joins within the edits only.
#[rstest]
#[case::no_edits("0", false)]
#[case::one_edit("1", true)]
fn an_umi_error_joins_within_the_edits(#[case] edits: &str, #[case] joined: bool) {
    let pairs = [Pair::full("AAAACC-CCCCCC"), Pair::r1_only(LOWER, "AAAACT-CCCCCC")];
    let records = join(&pairs, &["--strategy", "paired", "--edits", edits]);
    assert_eq!(mi_of_template(&records, "half") == mi_of_template(&records, "full"), joined);
}

/// Dashed UMIs under `--strategy paired`: `--edits` bounds the whole UMI, both segments together,
/// read the way the mapped read reads it, and the molecule closest in the segment of the mapped
/// end, then in the whole UMI, is joined.
#[rstest]
#[case::other_segment_beyond_edits(
    Pair::r1_only(LOWER, "AATTAA-GGGGGG"),
    &["AAAAAA-CCCCCC"],
    None
)]
#[case::both_segments_within_edits(
    Pair::r1_only(LOWER, "AATAAA-CCCCCT"),
    &["AAAAAA-CCCCCC"],
    Some(0)
)]
#[case::mapped_segment_beyond_edits(
    Pair::r1_only(LOWER, "ATTTAA-CCCCCC"),
    &["AAAAAA-CCCCCC"],
    None
)]
#[case::exact_beside_one_beyond_edits(
    Pair::r1_only(LOWER, "AAAAAA-GGGGGG"),
    &["AAAAAA-CCCCCC", "AAAAAA-GGGGGG"],
    Some(1)
)]
#[case::closer_in_all(
    Pair::r1_only(LOWER, "AAAAAA-CCCCCT"),
    &["AAAAAA-CCCCCC", "AAAAAA-CCTTTT"],
    Some(0)
)]
#[case::as_close_in_all(
    Pair::r1_only(LOWER, "AAAAAA-CCCCTT"),
    &["AAAAAA-CCCCCC", "AAAAAA-CCTTTT"],
    None
)]
#[case::closer_in_the_end_segment_over_closer_in_all(
    Pair::r1_only(LOWER, "AAAAAA-CCCCCC"),
    &["AAAAAT-CCCCCC", "AAAAAA-CCCCGG"],
    Some(1)
)]
#[case::as_close_in_the_end_segment_closer_in_all(
    Pair::r1_only(LOWER, "AAAAAA-CCCCCC"),
    &["AAAAAA-CGGCCC", "AAAAAA-CCCCCG"],
    Some(1)
)]
#[case::other_strand(
    Pair::r2_only(LOWER, "GGGGGG-AAAAAA"),
    &["AAAAAA-GGGGGG", "AAAAAA-CCCCCC"],
    Some(0)
)]
#[case::other_strand_other_segment_beyond_edits(
    Pair::r2_only(LOWER, "TTTTGG-AAAAAA"),
    &["AAAAAA-GGGGGG"],
    None
)]
fn dashed_umis_compare_the_whole_umi(
    #[case] half: Pair,
    #[case] molecules_at_end: &[&str],
    #[case] expected: Option<usize>,
) {
    let mut pairs: Vec<Pair> = molecules_at_end
        .iter()
        .enumerate()
        .map(|(i, known)| Pair::full(known).named(&format!("full{i}")))
        .collect();
    pairs.push(half);
    let records = join(&pairs, &["--strategy", "paired", "--edits", "2"]);
    let half = mi_of_template(&records, "half");
    for i in 0..molecules_at_end.len() {
        let full = mi_of_template(&records, &format!("full{i}"));
        assert_eq!(base(&half) == base(&full), expected == Some(i), "{i}: {half} {full}");
    }
}

/// Of two molecules within the edits, `--strategy paired` joins the one closer in the segment of
/// the mapped end, then in the whole UMI. Any other strategy, whose UMI segments need not be those
/// read with R1 and R2, joins the one closer in the whole UMI, and two as close in it leave the
/// template unjoined. Molecule 0 is (1, 1) from the template's `AAAAAA-CCCCCC` (end segment,
/// whole), and molecule 1 is (0, 2) or (0, 1); each is in its own position group.
#[rstest]
#[case::paired_segment_closer_wins(PAIRED, "AAAAAA-CCCCGG", Some(1))]
#[case::edit_whole_closer_wins(EDIT, "AAAAAA-CCCCGG", Some(0))]
#[case::adjacency_whole_closer_wins(ADJACENCY, "AAAAAA-CCCCGG", Some(0))]
#[case::paired_same_whole_segment_closer_wins(PAIRED, "AAAAAA-CCCCCG", Some(1))]
#[case::edit_same_whole_unjoined(EDIT, "AAAAAA-CCCCCG", None)]
#[case::adjacency_same_whole_unjoined(ADJACENCY, "AAAAAA-CCCCCG", None)]
fn the_end_segment_ranks_first_only_under_paired(
    #[case] strategy: &[&str],
    #[case] second: &str,
    #[case] expected: Option<usize>,
) {
    let mut pairs = Vec::new();
    for (i, known) in ["AAAAAT-CCCCCC", second].iter().enumerate() {
        let far = 701 + 100 * u32::try_from(i).unwrap();
        pairs.push(Pair::new(&format!("full{i}"), Some(LOWER), Some(("chr1", far, true)), known));
    }
    pairs.push(Pair::r1_only(LOWER, "AAAAAA-CCCCCC"));
    let (records, counts) = join_with_metrics(&pairs, &[strategy, &["--edits", "2"]].concat());
    let half = mi_of_template(&records, "half");
    for i in 0..2 {
        let full = mi_of_template(&records, &format!("full{i}"));
        assert_eq!(base(&half) == base(&full), expected == Some(i), "{i}: {half} {full}");
    }
    assert_eq!(counts["half_mapped_ambiguous"], u64::from(expected.is_none()));
}

/// A UMI of three or more segments is compared whole, its dashes in the same places, within
/// `--edits` over all its bases.
#[rstest]
#[case::same("AA-CC-GG", true)]
#[case::one_mismatch("AA-CC-GT", true)]
#[case::two_mismatches("AA-CC-TT", false)]
#[case::dash_moved("AAC-C-GG", false)]
fn umis_of_more_than_two_segments_are_compared_whole(#[case] umi: &str, #[case] joined: bool) {
    let pairs = [Pair::full("AA-CC-GG"), Pair::r1_only(LOWER, umi)];
    let records = join(&pairs, &["--strategy", "edit", "--edits", "1"]);
    assert_eq!(mi_of_template(&records, "half") == mi_of_template(&records, "full"), joined);
}

/// `--strategy paired`: the strand suffix follows the half-mapped pair's own orientation, so a
/// pair of the other strand takes the other suffix. Other strategies never join the other strand.
#[rstest]
#[case::r2_at_lower(Pair::full("AAAA-CCCC"), Pair::r2_only(LOWER, "CCCC-AAAA"))]
#[case::r1_at_upper(Pair::full("AAAA-CCCC"), Pair::r1_only(UPPER, "CCCC-AAAA"))]
#[case::flipped_r1_at_lower(Pair::flipped("CCCC-AAAA"), Pair::r1_only(LOWER, "AAAA-CCCC"))]
fn the_strand_suffix_follows_the_mapped_read(#[case] full: Pair, #[case] half: Pair) {
    let alone = mi_of_template(&join(std::slice::from_ref(&full), PAIRED), "full");
    let both = join(&[full, half], PAIRED);
    assert_eq!(mi_of_template(&both, "full"), alone);
    let other = if alone.ends_with("/A") { "0/B" } else { "0/A" };
    assert_eq!(mi_of_template(&both, "half"), other);
}

#[rstest]
fn other_strategies_never_join_the_other_strand(
    #[values(IDENTITY, EDIT, ADJACENCY)] args: &[&str],
) {
    let pairs = [Pair::full("AAAA-CCCC"), Pair::r2_only(LOWER, "CCCC-AAAA")];
    assert_eq!(molecules(&join(&pairs, args)).len(), 2);
}

/// `--min-umi-length` compares UMIs over the shorter length.
#[rstest]
#[case::without(&[], false)]
#[case::with(&["--min-umi-length", "6"], true)]
fn min_umi_length_compares_the_shorter_length(#[case] extra: &[&str], #[case] joined: bool) {
    let pairs = [Pair::full("AAAAAAGG"), Pair::r1_only(LOWER, "AAAAAA")];
    let records = join(&pairs, &[&["--strategy", "adjacency", "--edits", "0"], extra].concat());
    assert_eq!(mi_of_template(&records, "half") == mi_of_template(&records, "full"), joined);
}

/// A half-mapped pair joins as `--strategy adjacency` and `paired` would put it with the full pair
/// if both its reads were mapped: through another half-mapped pair whose UMI is an error away from
/// the full pair's, but not if more pairs have its UMI than an error would give. Neither the order
/// of the input nor grouping the output again changes that. `halves` are the UMIs of the
/// half-mapped pairs, and `expected` those joined, those of them through another half-mapped pair,
/// and those with no match.
#[rstest]
#[case::an_error_on_an_error(&["AAAT-CCCC", "AATT-CCCC"], (2, 1, 0))]
#[case::the_link_is_missing(&["AATT-CCCC"], (0, 0, 1))]
#[case::more_than_an_error_gives(&["AAAT-CCCC", "AAAT-CCCC"], (0, 0, 2))]
#[case::a_large_family(
    &["AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC", "AAAA-CCCC", "AAAT-CCCC", "AAAT-CCCC"], (6, 2, 0)
)]
fn copies_are_joined_as_the_strategy_groups_pairs(
    #[case] halves: &[&str],
    #[case] expected: (u64, u64, u64),
    #[values(PAIRED, ADJACENCY)] args: &[&str],
    #[values(LOWER, UPPER)] at: Site,
    #[values(false, true)] reversed: bool,
) {
    let mut pairs: Vec<Pair> = halves
        .iter()
        .enumerate()
        .map(|(i, umi)| {
            let half = if at == LOWER { Pair::r1_only(at, umi) } else { Pair::r2_only(at, umi) };
            // Names in the other order too, as the sort breaks ties by name.
            half.named(&format!("half{}", if reversed { 9 - i } else { i }))
        })
        .collect();
    pairs.push(Pair::full("AAAA-CCCC"));
    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, &pairs);
    let [once, twice, metrics] =
        ["once.bam", "twice.bam", "metrics.txt"].map(|name| dir.path().join(name));
    let args = [args, &["--grouping-metrics", p(&metrics)]].concat();
    join_file(&input, &once, &args);
    let counts = half_mapped_counts(&grouping_metrics(&metrics));
    let joined = counts["half_mapped_joined_lower"] + counts["half_mapped_joined_upper"];
    assert_eq!(
        (joined, counts["half_mapped_joined_chained"], counts["half_mapped_no_match"]),
        expected,
        "{counts:?}"
    );
    join_file(&once, &twice, &args);
    let [once, twice] = [once, twice].map(|path| read_bam_output(&path).1);
    let full = mi_of_template(&once, "full");
    let with_full: BTreeSet<_> =
        once.iter().filter(|r| mi_of(r) == Some(full.clone())).map(name_of).collect();
    assert_eq!(with_full.len(), usize::try_from(joined).unwrap() + 1);
    assert_eq!(molecules(&twice), molecules(&once), "grouping the output again changes nothing");
}

/// Every one of 4,096 UMIs at one end is linked to the full pair's by a chain of single errors, so
/// all join, whatever the threads and memory.
#[test]
fn an_end_with_thousands_of_umis_does_not_depend_on_threads_or_memory() {
    let umi_of = |i: usize| -> String {
        (0..6).map(|base| ['A', 'C', 'G', 'T'][(i >> (2 * base)) & 3]).collect()
    };
    let mut pairs = vec![Pair::full("AAAAAA")];
    pairs.extend((0..4_096).map(|i| Pair::r1_only(LOWER, &umi_of(i)).named(&format!("h{i}"))));
    let dir = TempDir::new().unwrap();
    let input = sorted_sam(&dir, &sam_of(&pairs, true), &[]);
    let outputs =
        [("1", LARGE), ("8", LARGE), ("1", TINY), ("8", TINY)].map(|(threads, memory)| {
            let output = dir.path().join(format!("{threads}.{memory}.bam"));
            let metrics = dir.path().join(format!("{threads}.{memory}.txt"));
            let options = ["--threads", threads, "--max-memory", memory];
            let logs = join_file(
                &input,
                &output,
                &[ADJACENCY, &options, &["--grouping-metrics", p(&metrics)]].concat(),
            );
            assert_eq!(spilled(&logs).records > 0, memory == TINY, "{logs}");
            (
                decompressed_records_without_pg(&output),
                half_mapped_counts(&grouping_metrics(&metrics)),
            )
        });
    let counts = &outputs[0].1;
    // One UMI is the pair's and 18 are one error from it; the rest are reached through others.
    assert_eq!(
        (counts["half_mapped_joined_lower"], counts["half_mapped_joined_chained"]),
        (4_096, 4_077)
    );
    let records = read_bam_output(&dir.path().join(format!("1.{LARGE}.bam"))).1;
    let everything: BTreeSet<String> = pairs.iter().map(|pair| pair.name.clone()).collect();
    assert_eq!(molecules(&records), BTreeSet::from([everything]), "all are in the pair's molecule");
    for output in &outputs[1..] {
        assert!(output == &outputs[0], "the output depends on the threads or the memory");
    }
}

// ---------------------------------------------------------------------------------------------
// Copies of pairs across contigs
// ---------------------------------------------------------------------------------------------

/// `fgumi sort` marks a pair across contigs that no half-mapped pair could join at its far end,
/// and `group` then need not hold it. The mark saves memory and changes nothing else: without it
/// (`fgumi merge` clears it) the molecules and the metrics are the same.
#[rstest]
#[case::no_copy(&[], 0)]
#[case::copy_at_the_lower_end(&[(CROSS_LOWER, true, "AAAA-CCCC")], 1)]
#[case::copy_at_the_far_end(&[(CROSS_FAR, false, "AAAA-CCCC")], 1)]
#[case::copies_at_both(
    &[(CROSS_LOWER, true, "AAAA-CCCC"), (CROSS_FAR, false, "AAAA-CCCC")], 2
)]
#[case::copies_of_the_other_strand(
    &[(CROSS_LOWER, false, "CCCC-AAAA"), (CROSS_FAR, true, "CCCC-AAAA")], 2
)]
#[case::a_chain_at_the_lower_end(
    &[(CROSS_LOWER, true, "AAAT-CCCC"), (CROSS_LOWER, true, "AATT-CCCC")], 2
)]
#[case::a_chain_at_the_far_end(
    &[(CROSS_FAR, false, "AAAT-CCCC"), (CROSS_FAR, false, "AATT-CCCC")], 2
)]
#[case::a_tie_at_the_far_end(&[(CROSS_FAR, false, "GGGC-TTTT")], 0)]
fn the_far_end_mark_of_sort_changes_no_molecule(
    #[case] copies: &[(Site, bool, &str)],
    #[case] joined: u64,
) {
    let mut pairs = vec![
        Pair::new("cross", Some(CROSS_LOWER), Some(CROSS_FAR), "AAAA-CCCC"),
        // Two that tie for a copy at the far end, one of them on one contig.
        Pair::new("tied", Some(CROSS_LOWER), Some(CROSS_FAR), "GGGG-TTTT"),
        Pair::new("near", Some(("chr3", 4_000, false)), Some(CROSS_FAR), "GGCC-TTTT"),
        // One no half-mapped pair has either end of.
        Pair::new("apart", Some(("chr1", 1_500, false)), Some(("chr3", 6_000, true)), "ACGT-ACGT"),
    ];
    pairs.extend(copies.iter().enumerate().map(|(i, &(site, r1, umi))| {
        let half = if r1 { Pair::r1_only(site, umi) } else { Pair::r2_only(site, umi) };
        half.named(&format!("copy{i}"))
    }));
    let dir = TempDir::new().unwrap();
    let marked = sorted_input(&dir, &pairs);
    let unmarked = unmarked(&marked);
    let marks = |path: &Path| {
        let records = read_bam_output(path).1;
        records
            .iter()
            .filter(|r| {
                tc_of(r).is_some_and(|tc| tc[5] & TemplateCoordinateTag::NO_HALF_MAPPED_FAR != 0)
            })
            .map(name_of)
            .collect::<BTreeSet<_>>()
    };
    assert!(marks(&marked).contains("apart"));
    assert_eq!(marks(&unmarked), BTreeSet::new());
    let [with, without] = [marked, unmarked].map(|input| {
        let prefix = input.with_extension("metrics");
        let output = input.with_extension("grouped.bam");
        join_file(&input, &output, &[PAIRED, &["--metrics", p(&prefix)]].concat());
        let metrics = ["family_sizes", "grouping_metrics", "position_group_sizes"]
            .map(|name| fs::read_to_string(input.with_extension(format!("metrics.{name}.txt"))));
        let counts = half_mapped_counts(&grouping_metrics(
            &input.with_extension("metrics.grouping_metrics.txt"),
        ));
        let records = read_bam_output(&output).1;
        check_records(&records);
        (molecules(&records), metrics.map(Result::unwrap), counts)
    });
    assert_eq!(with, without);
    assert_eq!(with.2["half_mapped_joined_cross"], joined, "{:?}", with.2);
}

/// Copies joined at both ends of a pair across contigs are evidence for the event it spans: each
/// molecule here gives a consensus pair only with those at its far end.
#[rstest]
#[case::one_pair_and_a_copy_at_each_end(
    vec![
        Pair::new("cross", Some(CROSS_LOWER), Some(FUSION_FAR), "AAAA-CCCC"),
        Pair::r1_only(CROSS_LOWER, "AAAA-CCCC").named("lower"),
        Pair::r2_only(FUSION_FAR, "AAAA-CCCC").named("far"),
    ],
    None, "2", "2,2,0", None
)]
#[case::two_pairs_whose_far_reads_align_differently(
    vec![
        Pair::new("cross", Some(CROSS_LOWER), Some(FUSION_FAR), "AAAA-CCCC"),
        Pair::new("gapped", Some(CROSS_LOWER), Some(FUSION_FAR), "AAAA-CCCC"),
        Pair::r2_only(FUSION_FAR, "AAAA-CCCC").named("far"),
    ],
    Some("gapped"), "2", "2,2,0", None
)]
#[case::copies_of_the_other_strand(
    vec![
        Pair::new("cross", Some(CROSS_LOWER), Some(FUSION_FAR), "AAAA-CCCC"),
        Pair::r2_only(CROSS_LOWER, "CCCC-AAAA").named("lower"),
        Pair::r1_only(FUSION_FAR, "CCCC-AAAA").named("far"),
    ],
    None, "1", "1", Some("2,1,1")
)]
fn joined_copies_give_a_fusion_its_consensus(
    #[case] pairs: Vec<Pair>,
    #[case] gapped: Option<&str>,
    #[case] simplex: &str,
    #[case] duplex: &str,
    #[case] filter: Option<&str>,
    #[values("simplex", "duplex")] caller: &str,
) {
    // Only a duplex consensus has two strands to filter on.
    if filter.is_some() && caller == "simplex" {
        return;
    }
    let consensus = |pairs: &[Pair]| -> Vec<RecordBuf> {
        let dir = TempDir::new().unwrap();
        let sam: String = sam_of(pairs, true)
            .lines()
            .map(|line| {
                // The far read of `gapped` has an insertion.
                let far = gapped.is_some_and(|name| line.starts_with(name))
                    && line.contains(&format!("\t{}\t{}\t60\t", FUSION_FAR.0, FUSION_FAR.1));
                let line =
                    if far { line.replacen("\t10M\t", "\t5M1I4M\t", 1) } else { line.into() };
                line + "\n"
            })
            .collect();
        let input = sorted_sam(&dir, &sam, &[]);
        let [grouped, called, filtered] =
            ["grouped.bam", "called.bam", "filtered.bam"].map(|name| dir.path().join(name));
        let strategy = if caller == "duplex" { PAIRED } else { ADJACENCY };
        join_file(&input, &grouped, strategy);
        let min_reads = if caller == "duplex" { duplex } else { simplex };
        run(&[caller, "-i", p(&grouped), "-o", p(&called), "--min-reads", min_reads]);
        let Some(filter) = filter else { return read_bam_output(&called).1 };
        run(&["filter", "-i", p(&called), "-o", p(&filtered), "--min-reads", filter]);
        read_bam_output(&filtered).1
    };
    let without_far: Vec<Pair> = pairs.iter().filter(|pair| pair.name != "far").cloned().collect();
    // The pair's read and a copy's at each end: both of one strand, or one of each.
    let depths: &[(SamTag, i64)] = match (caller, filter) {
        ("simplex", _) => &[(SamTag::CD, 2)],
        (_, None) => &[(SamTag::CD, 2), (SamTag::AD, 2), (SamTag::BD, 0)],
        (_, Some(_)) => &[(SamTag::CD, 2), (SamTag::AD, 1), (SamTag::BD, 1)],
    };
    let called = consensus(&pairs);
    let [r1, r2] = &called[..] else { panic!("{} records, not one pair", called.len()) };
    assert_eq!(name_of(r1), name_of(r2), "mates");
    assert!(r1.flags().is_first_segment() && r2.flags().is_last_segment(), "R1, then R2");
    for read in [r1, r2] {
        assert_eq!(read.sequence().as_ref(), b"ACGTACGTAC");
        for &(tag, depth) in depths {
            let value = read.data().get(&tag.to_noodles_tag()).and_then(Value::as_int);
            assert_eq!(value, Some(depth), "{tag:?} of {:?}", read.flags());
        }
    }
    assert!(consensus(&without_far).is_empty(), "no consensus without the copy at the far end");
}

/// A pair from chr1:1000 to chr3:5000.
const CROSS_LOWER: Site = ("chr1", 1_000, false);
const CROSS_FAR: Site = ("chr3", 5_000, true);

/// The far end of a pair on the forward strand, whose 5' end is its position whatever its CIGAR.
const FUSION_FAR: Site = ("chr3", 5_000, false);

/// Groups `pairs`, stamped, joining with `args` plus
/// the grouping metrics: the records written, in template-coordinate order, and the half-mapped
/// columns of the metrics.
fn join_stamped(pairs: &[Pair], args: &[&str]) -> (Vec<RecordBuf>, BTreeMap<String, u64>) {
    let dir = TempDir::new().unwrap();
    let input = sorted_sam(&dir, &sam_of(pairs, true), &[]);
    let (output, metrics) = (dir.path().join("out.bam"), dir.path().join("metrics.txt"));
    join_file(&input, &output, &[args, &["--grouping-metrics", p(&metrics)]].concat());
    let records = read_bam_output(&output).1;
    check_records(&records);
    (records, half_mapped_counts(&grouping_metrics(&metrics)))
}

/// A half-mapped copy at the lower end of a pair across contigs, with its UMI, joins its
/// molecule: it takes the molecule's `MI` and is written beside its records.
#[test]
fn copies_join_cross_contig_molecules_at_their_lower_end() {
    let pairs = [
        Pair::new("cross", Some(CROSS_LOWER), Some(CROSS_FAR), "AAAA-CCCC"),
        Pair::r1_only(CROSS_LOWER, "AAAA-CCCC").named("copy"),
    ];
    let (records, counts) = join_stamped(&pairs, PAIRED);
    assert_eq!(records.len(), 4, "every record is written");
    assert_eq!(mi_of_template(&records, "copy"), mi_of_template(&records, "cross"));
    assert_eq!(molecules(&records), BTreeSet::from([names(&["cross", "copy"])]));
    assert_eq!(counts["half_mapped_joined_lower"], 1, "{counts:?}");
}

/// A copy as close to a pair across contigs set aside as to a pair on one contig at the same end
/// (its whole UMI one base from each, in the same segment) joins neither and is counted
/// ambiguous: at the lower end of
/// the pair across contigs (chr1), and at its far end (chr3), where a chr3 pair's upper end is.
#[rstest]
#[case::lower_end(
    Pair::new("full", Some(CROSS_LOWER), Some(("chr1", 1_200, true)), "AAAA-CCCT"),
    Pair::r1_only(CROSS_LOWER, "AAAA-CCCC"),
    CROSS_LOWER
)]
#[case::far_end(
    Pair::new("full", Some(("chr3", 4_000, false)), Some(CROSS_FAR), "AAAA-CCCT"),
    Pair::r2_only(CROSS_FAR, "AAAA-CCCC"),
    CROSS_FAR
)]
fn a_tie_with_a_set_aside_molecule_leaves_the_copy_unjoined(
    #[case] full: Pair,
    #[case] copy: Pair,
    #[case] copy_at: Site,
) {
    let pairs = [
        Pair::new("cross", Some(CROSS_LOWER), Some(CROSS_FAR), "AAAA-CCCA"),
        full,
        copy.named("copy"),
    ];
    let (records, counts) = join_stamped(&pairs, &["--strategy", "paired", "--edits", "1"]);
    assert_eq!(
        molecules(&records),
        BTreeSet::from([names(&["cross"]), names(&["full"]), names(&["copy"])])
    );
    assert_eq!(tc_of_template(&records, "copy"), Some(max_tc(copy_at)));
    assert_eq!(counts["half_mapped_ambiguous"], 1, "{counts:?}");
    assert_eq!(
        (counts["half_mapped_joined_lower"], counts["half_mapped_joined_upper"]),
        (0, 0),
        "{counts:?}"
    );
}

/// A copy at the lower end of a pair across contigs set aside and of a pair on one contig joins
/// the closer of the two, ranked under `--strategy paired` as between any two groups at its end:
/// first by the distance in the segment of its end (R1's, the first), then by the distance over
/// the whole UMI. So a set-aside molecule exact in the segment beats a pair on one contig one base
/// off there, though that pair is closer over the whole UMI, and the other way round.
#[rstest]
#[case::set_aside_closer_in_segment("AAAA-CCGG", "AAAT-CCCC", "cross")]
#[case::same_contig_closer_in_segment("AAAT-CCCC", "AAAA-CCGG", "full")]
#[case::set_aside_closer_in_whole("AAAA-CCCG", "AAAA-CCGG", "cross")]
#[case::same_contig_closer_in_whole("AAAA-CCGG", "AAAA-CCCG", "full")]
fn a_copy_joins_the_closer_of_a_set_aside_and_a_same_contig_molecule(
    #[case] cross_umi: &str,
    #[case] full_umi: &str,
    #[case] joins: &str,
) {
    let pairs = [
        Pair::new("cross", Some(CROSS_LOWER), Some(CROSS_FAR), cross_umi),
        Pair::new("full", Some(CROSS_LOWER), Some(("chr1", 1_200, true)), full_umi),
        Pair::r1_only(CROSS_LOWER, "AAAA-CCCC").named("copy"),
    ];
    let (records, counts) = join_stamped(&pairs, &["--strategy", "paired", "--edits", "2"]);
    let other = if joins == "cross" { "full" } else { "cross" };
    assert_eq!(molecules(&records), BTreeSet::from([names(&[joins, "copy"]), names(&[other])]));
    assert_eq!(mi_of_template(&records, "copy"), mi_of_template(&records, joins));
    assert_eq!(counts["half_mapped_joined_lower"], 1, "{counts:?}");
    assert_eq!(counts["half_mapped_ambiguous"], 0, "{counts:?}");
}

/// `sorted` without the marks `fgumi sort` puts on the pairs across contigs that no half-mapped
/// pair could join at their far end, as `fgumi merge` writes it: `group` carries every such pair.
fn unmarked(sorted: &Path) -> PathBuf {
    let output = sorted.with_extension("unmarked.bam");
    run(&["merge", "-o", p(&output), "--order", "template-coordinate", p(sorted)]);
    output
}

/// [`join_stamped`] on [`unmarked`] input of SAM written with `header`, also requiring the output, sorted again
/// by `fgumi sort`, to hold the same molecules in the same order ([`assert_same_records`]).
fn join_and_resort(
    header: &str,
    pairs: &[Pair],
    args: &[&str],
) -> (Vec<RecordBuf>, BTreeMap<String, u64>) {
    let dir = TempDir::new().unwrap();
    let input = sorted_sam(&dir, &sam_with_header(header, pairs, true), &[]);
    let input = unmarked(&input);
    let (output, metrics) = (dir.path().join("out.bam"), dir.path().join("metrics.txt"));
    join_file(&input, &output, &[args, &["--grouping-metrics", p(&metrics)]].concat());
    let records = read_bam_output(&output).1;
    check_records(&records);
    let resorted = dir.path().join("resorted.bam");
    run(&[
        "sort",
        "-i",
        p(&output),
        "-o",
        p(&resorted),
        "--order",
        "template-coordinate",
        "--key-types",
        "mi",
    ]);
    assert_same_records(&read_bam_output(&resorted).1, &records);
    (records, half_mapped_counts(&grouping_metrics(&metrics)))
}

/// The position in `records` of the first and the last record of template `name`.
fn span(records: &[RecordBuf], name: &str) -> (usize, usize) {
    let first = records.iter().position(|r| name_of(r) == name).expect("written");
    let last = records.iter().rposition(|r| name_of(r) == name).expect("written");
    (first, last)
}

/// All three groups fit in one 64-group input batch. A skipped contig's queued carried
/// molecule must not consume the FIFO slot of a later pair across contigs without a form: a lone
/// mate (which zipper never stamps), or a full pair zipper did not stamp, in a stream that then
/// mixes stamped and unstamped pairs across contigs (warned about once).
#[rstest]
fn a_skipped_contig_keeps_a_later_standard_cross_pair(
    #[values("1GiB", "1B")] memory: &str,
    #[values(true, false)] lone: bool,
) {
    let dir = TempDir::new().unwrap();
    let mut sam = sam_with_header(
        HEADER_WITH_CHR4,
        &[
            Pair::new("x0", Some(("chr1", 501, false)), Some(("chr2", 891, true)), "CCCC"),
            Pair::new("h", None, Some(("chr3", 701, true)), "AAAA"),
        ],
        true,
    );
    let y0 = Pair::new("y0", Some(("chr3", 501, false)), Some(("chr4", 891, true)), "GGGG");
    if lone {
        y0.lone().write_sam(&mut sam, true);
    } else {
        y0.write_sam(&mut sam, false);
    }
    let input = sorted_sam(&dir, &sam, &[]);
    let output = dir.path().join("out.bam");
    let metrics = dir.path().join("metrics.txt");
    let logs = group_file(
        &input,
        &output,
        &[
            "--strategy",
            "identity",
            "--verify",
            "--threads",
            "1",
            "--max-memory",
            memory,
            "--grouping-metrics",
            p(&metrics),
        ],
    );
    let records = read_bam_output(&output).1;
    assert_eq!(records.len(), if lone { 5 } else { 6 });
    assert_eq!(
        molecules(&records),
        BTreeSet::from([names(&["x0"]), names(&["h"]), names(&["y0"])])
    );
    assert!(span(&records, "x0").1 < span(&records, "y0").0);
    assert!(span(&records, "y0").1 < span(&records, "h").0);
    let counts = half_mapped_counts(&grouping_metrics(&metrics));
    assert_eq!(counts["half_mapped_no_match"], 1);
    assert_eq!(counts["half_mapped_joined_upper"], 0);
    assert_eq!(counts["half_mapped_late"], 0);
    if !lone {
        assert_eq!(
            mixed_stamping_warned(&logs, "pairs across contigs"),
            ("x0".to_string(), "y0".to_string())
        );
    }
    assert_bam_sorted(&output, "template-coordinate", Some("mi"));
}

/// A half-mapped copy at the far end of a pair across contigs (chr1:1000 to chr3:5000), with its
/// UMI, joins its molecule there: the molecule is carried to chr3 and written after chr3's pairs
/// and before its leftovers, with the copy beside it, every record in the "carried" form of `tc`
/// (the copy's with the "joined" marker too). Counted as joined at the upper end, and across
/// contigs.
#[test]
fn copies_join_cross_contig_molecules_at_their_far_end() {
    let pairs = [
        Pair::new("cross", Some(CROSS_LOWER), Some(CROSS_FAR), "AAAA-CCCC"),
        Pair::r2_only(CROSS_FAR, "AAAA-CCCC").named("copy"),
        Pair::new(
            "chr3pair",
            Some(("chr3", 4_000, false)),
            Some(("chr3", 6_000, true)),
            "GGGG-TTTT",
        ),
        Pair::r1_only(("chr3", 4_500, false), "TTTT-TTTT").named("leftover"),
        Pair::new("chr1pair", Some(("chr1", 900, false)), Some(("chr1", 1_100, true)), "GGGG-TTTT"),
    ];
    let (records, counts) = join_and_resort(HEADER, &pairs, PAIRED);
    assert_eq!(records.len(), 10, "every record is written");
    assert_eq!(mi_of_template(&records, "copy"), mi_of_template(&records, "cross"));
    assert!(molecules(&records).contains(&names(&["cross", "copy"])));
    assert_eq!(tc_of_template(&records, "cross"), Some(carried_tc(CROSS_LOWER, CROSS_FAR, false)));
    assert_eq!(tc_of_template(&records, "copy"), Some(carried_tc(CROSS_LOWER, CROSS_FAR, true)));
    let (first, last) = (span(&records, "cross").0.min(span(&records, "copy").0), {
        span(&records, "cross").1.max(span(&records, "copy").1)
    });
    assert!(span(&records, "chr3pair").1 < first, "after chr3's pairs");
    assert!(last < span(&records, "leftover").0, "before chr3's leftovers");
    assert_eq!(
        (counts["half_mapped_joined_upper"], counts["half_mapped_joined_cross"]),
        (1, 1),
        "{counts:?}"
    );
}

/// A pair from chr1 to chr2, with no other chr2 record, is written where the stream passes chr2:
/// after chr1's records and before chr3's, in the "carried" form of `tc`.
#[test]
fn a_carried_molecule_whose_far_contig_is_empty_is_written() {
    let (lower, far) = (("chr1", 2_000, false), ("chr2", 7_000, true));
    let pairs = [
        Pair::new("cross", Some(lower), Some(far), "AAAA-CCCC"),
        Pair::new(
            "chr1pair",
            Some(("chr1", 3_000, false)),
            Some(("chr1", 3_300, true)),
            "GGGG-TTTT",
        ),
        Pair::r1_only(("chr1", 9_000, false), "TTTT-TTTT").named("chr1left"),
        Pair::new("chr3pair", Some(("chr3", 100, false)), Some(("chr3", 300, true)), "GGGG-TTTT"),
    ];
    let (records, _) = join_and_resort(HEADER, &pairs, PAIRED);
    assert_eq!(records.len(), 8, "every record is written");
    assert_eq!(tc_of_template(&records, "cross"), Some(carried_tc(lower, far, false)));
    let cross = span(&records, "cross");
    assert!(span(&records, "chr1left").1 < cross.0, "after chr1's records");
    assert!(cross.1 < span(&records, "chr3pair").0, "before chr3's records");
}

/// A molecule carried to the last contig, its far end past every other record, is written at the
/// end of the input after that contig's pairs, and before the fully unmapped templates (kept with
/// `--allow-unmapped`).
#[test]
fn a_carried_molecule_on_the_last_contig_is_written_before_unmapped_reads() {
    let (lower, far) = (("chr2", 2_000, false), ("chr3", 900_000, true));
    let pairs = [
        Pair::new("cross", Some(lower), Some(far), "AAAA-CCCC"),
        Pair::new("chr3pair", Some(("chr3", 100, false)), Some(("chr3", 300, true)), "GGGG-TTTT"),
        Pair::new("unmapped", None, None, "CCCC-GGGG"),
    ];
    let args = [PAIRED, &["--allow-unmapped"]].concat();
    let (records, _) = join_and_resort(HEADER, &pairs, &args);
    assert_eq!(tc_of_template(&records, "cross"), Some(carried_tc(lower, far, false)));
    let cross = span(&records, "cross");
    assert!(span(&records, "chr3pair").1 < cross.0, "after chr3's pairs");
    assert!(cross.1 < span(&records, "unmapped").0, "before the unmapped templates");
    assert_eq!(cross.1 - cross.0, 1, "both records of the molecule, together");
}

/// Three molecules carried to chr4, from chr1 and chr2, are written there in the order of their
/// lower end (contig, then position), whatever order they were set aside in, after chr4's pairs
/// and before its leftovers.
#[test]
fn several_carried_molecules_on_one_far_contig_keep_block_order() {
    let pairs = [
        Pair::new("c", Some(("chr2", 100, false)), Some(("chr4", 500, true)), "AAAA-CCCC"),
        Pair::new("b", Some(("chr1", 800, false)), Some(("chr4", 300, true)), "CCCC-AAAA"),
        Pair::new("a", Some(("chr1", 200, false)), Some(("chr4", 900, true)), "GGGG-AAAA"),
        Pair::new("chr4pair", Some(("chr4", 50, false)), Some(("chr4", 950, true)), "GGGG-TTTT"),
        Pair::r1_only(("chr4", 60, false), "TTTT-TTTT").named("chr4left"),
        Pair::new("chr3pair", Some(("chr3", 100, false)), Some(("chr3", 300, true)), "GGGG-TTTT"),
    ];
    let (records, _) = join_and_resort(HEADER_WITH_CHR4, &pairs, PAIRED);
    let order: Vec<usize> =
        ["chr4pair", "a", "b", "c", "chr4left"].iter().map(|name| span(&records, name).0).collect();
    assert!(order.windows(2).all(|w| w[0] < w[1]), "{order:?}");
    for name in ["a", "b", "c"] {
        let (first, last) = span(&records, name);
        assert_eq!(last - first, 1, "{name}: its records are together");
        assert!(span(&records, "chr3pair").1 < first, "{name}: on chr4");
    }
}

/// Group join output with molecules carried to their far contig, copies joined at both ends,
/// lone mates across contigs and pairs across contigs from the far contig on to the next, sorted
/// again by `fgumi sort`, holds the same molecules in the same order, and passes
/// `fgumi sort --verify`.
#[rstest]
fn group_join_output_resorts_unchanged(#[values(PAIRED, ADJACENCY)] args: &[&str]) {
    let (records, counts) = join_and_resort(HEADER_WITH_CHR4, &carried_fixture(), args);
    assert!(counts["half_mapped_joined_cross"] > 0, "{counts:?}");
    assert!(records.iter().any(|r| tc_of(r).is_some_and(|tc| tc[5] & 8 != 0)));
}

/// A molecule carried to chr3 beside the pairs across contigs whose lower end is on chr3: a lone
/// mate (no `tc`, sorted after chr3's pairs on one contig and before the carried molecules) and a
/// pair to chr4 (stamped "cross-first", and carried on to chr4). Group writes
/// the lone mate before the carried molecule, as `fgumi sort` orders them.
#[test]
fn a_carried_molecule_follows_the_far_contigs_lone_mates_across_contigs() {
    let far = ("chr3", 5_000, true);
    let pairs = [
        Pair::new("cross", Some(("chr1", 1_000, false)), Some(far), "AAAA-CCCC"),
        Pair::new("lone", Some(("chr3", 9_000, false)), Some(("chr4", 100, true)), "GGGG-CCCC")
            .lone(),
        Pair::new("onward", Some(("chr3", 2_000, false)), Some(("chr4", 200, true)), "TTTT-CCCC"),
        Pair::new("chr3pair", Some(("chr3", 100, false)), Some(("chr3", 300, true)), "GGGG-TTTT"),
    ];
    let (records, _) = join_and_resort(HEADER_WITH_CHR4, &pairs, PAIRED);
    let positions: Vec<usize> =
        ["chr3pair", "lone", "cross", "onward"].iter().map(|n| span(&records, n).0).collect();
    assert!(positions.windows(2).all(|w| w[0] < w[1]), "{positions:?}");
    assert_eq!(tc_of_template(&records, "lone"), None);
}

/// A pair across contigs from chr1 to chr3 with a supplementary record of R1 on chr2 and a
/// secondary record of R2 on chr1, stamped as zipper stamps them. `group` drops secondary and
/// supplementary records, as it does with `--no-half-mapped-join`; the molecule's primaries are
/// carried to chr3 together, and the output is in sort order (its input passing `--verify` too).
#[test]
fn a_carried_molecule_with_secondary_and_supplementary_records_stays_sorted() {
    let dir = TempDir::new().unwrap();
    let mut sam = sam_of(
        &[
            Pair::new("cross", Some(CROSS_LOWER), Some(CROSS_FAR), "AAAA-CCCC"),
            Pair::new(
                "chr2pair",
                Some(("chr2", 100, false)),
                Some(("chr2", 900, true)),
                "GGGG-TTTT",
            ),
        ],
        true,
    );
    let tc =
        Pair::new("cross", Some(CROSS_LOWER), Some(CROSS_FAR), "AAAA-CCCC").cross_tc().unwrap();
    let tc = tc.map(|v| v.to_string()).join(",");
    for (flags, contig, pos, mate) in [
        (0x800 | 0x41 | 0x20, "chr2", 300, "chr3\t5000"),
        (0x100 | 0x81 | 0x10, "chr1", 700, "=\t1000"),
    ] {
        writeln!(
            sam,
            "cross\t{flags}\t{contig}\t{pos}\t60\t10M\t{mate}\t0\tACGTACGTAC\t{}\tRG:Z:A\t\
             RX:Z:AAAA-CCCC\t\
             MC:Z:10M\tMQ:i:60\ttc:B:i,{tc}",
            "I".repeat(10)
        )
        .unwrap();
    }
    let input = unmarked(&sorted_sam(&dir, &sam, &[]));
    let output = dir.path().join("out.bam");
    join_file(&input, &output, PAIRED);
    let records = read_bam_output(&output).1;
    check_records(&records);
    assert!(records.iter().all(|r| !r.flags().is_secondary() && !r.flags().is_supplementary()));
    assert_eq!(tc_of_template(&records, "cross"), Some(carried_tc(CROSS_LOWER, CROSS_FAR, false)));
    let cross = span(&records, "cross");
    assert_eq!(cross.1 - cross.0, 1, "its primaries are together");
    assert!(span(&records, "chr2pair").1 < cross.0, "on chr3");
}

/// An unstamped half-mapped pair whose supplementary record carries the one-primary `tc` (as
/// `fgumi zipper --no-half-mapped-join` stamps one, its primaries left without) is written as with
/// `--no-half-mapped-join`: its primaries without `tc` and its supplementary dropped, counted late.
/// Only a `tc` on a primary record gives a late template the one-primary form.
#[test]
fn a_late_template_with_a_stamped_supplementary_keeps_its_primaries_without_tc() {
    let dir = TempDir::new().unwrap();
    let pairs = [Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "GGGG-TTTT").named("half")];
    let mut sam = sam_of(&pairs, false);
    let tc = max_tc(LOWER).map(|v| v.to_string()).join(",");
    writeln!(
        sam,
        "half\t{}\tchr1\t300\t60\t10M\t=\t{}\t0\tACGTACGTAC\t{}\tRG:Z:A\tRX:Z:GGGG-TTTT\t\
         tc:B:i,{tc}",
        0x800 | 0x41 | 0x8,
        LOWER.1,
        "I".repeat(10)
    )
    .unwrap();
    let input = sorted_sam(&dir, &sam, &[]);
    for args in [PAIRED.to_vec(), [PAIRED, OPT_OUT].concat()] {
        let args = args.as_slice();
        let output = dir.path().join("out.bam");
        let metrics = dir.path().join("metrics");
        join_file(&input, &output, &[args, &["--metrics", p(&metrics)]].concat());
        let records = read_bam_output(&output).1;
        assert!(records.iter().all(|r| !r.flags().is_supplementary()), "{args:?}");
        assert_eq!(tc_of_template(&records, "half"), None, "{args:?}");
        if args == PAIRED {
            let metrics = grouping_metrics(&dir.path().join("metrics.grouping_metrics.txt"));
            assert_eq!(half_mapped_counts(&metrics)["half_mapped_late"], 1);
        }
    }
}

/// Molecules carried from chr1 and chr2 to chr3 and chr4, with copies at both ends, lone mates
/// across contigs at the far contig, pairs across contigs from chr3 on to chr4, pairs on one
/// contig and leftovers on each contig.
fn carried_fixture() -> Vec<Pair> {
    let mut pairs = Vec::new();
    for i in 0..24u32 {
        let lower_contig = ["chr1", "chr2"][(i % 2) as usize];
        let far_contig = ["chr3", "chr4"][(i / 2 % 2) as usize];
        let umi = ["ACGT-TGCA", "CATC-GGAT", "GGAT-CATC"][(i % 3) as usize];
        let lower = (lower_contig, 1_000 + 40 * i, false);
        let far = (far_contig, 3_000 + 30 * i, true);
        pairs.push(Pair::new(&format!("cross{i}"), Some(lower), Some(far), umi));
        pairs.push(Pair::new(
            &format!("full{i}"),
            Some((far_contig, 2_000 + 50 * i, false)),
            Some((far_contig, 2_600 + 50 * i, true)),
            umi,
        ));
        match i % 4 {
            0 => pairs.push(Pair::r1_only(lower, umi).named(&format!("lowcopy{i}"))),
            1 => pairs.push(Pair::r2_only(far, umi).named(&format!("farcopy{i}"))),
            2 => pairs.push(
                Pair::new(
                    &format!("lone{i}"),
                    Some(("chr3", 8_000 + i, false)),
                    Some(("chr4", 50, true)),
                    umi,
                )
                .lone(),
            ),
            _ => pairs.push(Pair::new(
                &format!("onward{i}"),
                Some(("chr3", 4_000 + 10 * i, false)),
                Some(("chr4", 7_000 + i, true)),
                umi,
            )),
        }
        pairs.push(
            Pair::r1_only((far_contig, 9_500 + i, false), "TTTT-TTTT").named(&format!("left{i}")),
        );
    }
    pairs
}

// ---------------------------------------------------------------------------------------------
// Fixtures for the whole-file cases
// ---------------------------------------------------------------------------------------------

/// Pairs at many positions on three contigs, with half-mapped pairs that join a molecule at its
/// lower or upper end, and others that join nothing.
fn many_templates() -> Vec<Pair> {
    let mut pairs = Vec::new();
    for i in 0..300u32 {
        let contig = ["chr1", "chr2", "chr3"][(i % 3) as usize];
        let lower = Some((contig, 1_000 + 37 * (i / 2), false));
        let upper = Some((contig, 1_300 + 37 * i, true));
        let umi = ["ACGTAC-TGCATG", "CATCAT-GGATCC"][(i / 5 % 2) as usize];
        for j in 0..=(i % 2) {
            pairs.push(Pair::new(&format!("full{i}.{j}"), lower, upper, umi));
        }
        match i % 4 {
            0 | 1 => {
                let (r1, r2) = if i % 4 == 0 { (lower, None) } else { (None, upper) };
                pairs.push(Pair::new(&format!("half{i}"), r1, r2, umi));
            }
            2 => pairs.push(Pair::new(&format!("half{i}"), lower, None, "GTGTGT-GTGTGT")),
            _ => {}
        }
    }
    pairs
}

/// [`many_templates`] with lone mates (half-mapped pairs without their unmapped read): some
/// with the UMI and end of a molecule, some beside a half-mapped pair at one end, some at an end
/// of their own, and some sharing their end with a fragment.
fn many_templates_with_lone_mates() -> Vec<Pair> {
    let mut pairs = many_templates();
    for i in 0..60u32 {
        let contig = ["chr1", "chr2", "chr3"][(i % 3) as usize];
        let lower = (contig, 1_000 + 37 * (i / 2), false);
        let umi = ["ACGTAC-TGCATG", "CATCAT-GGATCC"][(i / 5 % 2) as usize];
        let name = format!("lone{i}");
        match i % 4 {
            0 => pairs.push(Pair::r1_only(lower, umi).named(&name).lone()),
            1 => pairs.push(Pair::r2_only((contig, 1_300 + 37 * i, true), umi).named(&name).lone()),
            2 => {
                let site = (contig, 50_000 + 11 * i, false);
                pairs.push(Pair::r1_only(site, "GTGTGT-GTGTGT").named(&name).lone());
                pairs.push(Pair::fragment(site, "GTGTGT-GTGTGT").named(&format!("frag{i}")));
            }
            _ => pairs.push(Pair::r1_only((contig, 60_000 + 7 * i, true), umi).named(&name).lone()),
        }
    }
    pairs
}

// ---------------------------------------------------------------------------------------------
// Whole-file output, metrics, order and memory
// ---------------------------------------------------------------------------------------------

/// With `--no-half-mapped-join`, `group`'s output on a stamped input is byte-identical (records
/// and header, without `@PG`) to that from before the half-mapped join was added (`fa142b46f`),
/// and so are its metrics. The expected digest and metrics were produced once by a `fa142b46f`
/// build of `fgumi group` on this exact input, as this branch's `fgumi sort` writes it (the input
/// changes with the sort order of stamped templates, so they were produced again when that
/// changed).
#[test]
fn opt_out_output_is_byte_identical_to_main_fixture() {
    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, &many_templates());
    let output = dir.path().join("out.bam");
    let metrics = dir.path().join("metrics");
    group_file(
        &input,
        &output,
        &[
            "--strategy",
            "adjacency",
            "--no-half-mapped-join",
            "--threads",
            "2",
            "--metrics",
            p(&metrics),
        ],
    );
    let bytes = decompressed_records_without_pg(&output);
    assert_eq!(
        (bytes.len(), fnv1a(&bytes)),
        MAIN_OUTPUT_DIGEST,
        "output differs from the output before the half-mapped join was added (fa142b46f)"
    );
    for (suffix, expected) in MAIN_METRICS {
        let path = dir.path().join(format!("metrics{suffix}"));
        assert_eq!(
            fs::read_to_string(&path).unwrap(),
            *expected,
            "{suffix} differs from the output before the half-mapped join was added (fa142b46f)"
        );
    }
}

/// `(length, FNV-1a)` of `fa142b46f`'s decompressed output (without `@PG`) for the fixture above.
const MAIN_OUTPUT_DIGEST: (usize, u64) = (154_734, 0x6281_385c_67a6_0c2a);

/// `fa142b46f`'s `--metrics` files for the fixture above.
const MAIN_METRICS: &[(&str, &str)] = &[
    (
        ".family_sizes.txt",
        "family_size\tcount\tfraction\tfraction_gt_or_eq_family_size\n\
         1\t375\t0.7142857142857143\t1\n\
         2\t150\t0.2857142857142857\t0.2857142857142857\n",
    ),
    (
        ".grouping_metrics.txt",
        "accepted_sam_records\tdiscarded_non_pf\tdiscarded_poor_alignment\tdiscarded_ns_in_umi\t\
         discarded_umis_to_short\n\
         1350\t0\t0\t0\t0\n",
    ),
    (
        ".position_group_sizes.txt",
        "position_group_size\tcount\tfraction\tfraction_gt_or_eq_position_group_size\n\
         1\t525\t1\t1\n",
    ),
];

/// The joined output is in template-coordinate order (`group --verify` reads it), and sorting it
/// again changes no molecule or record (see [`assert_same_records`]).
#[rstest]
fn output_passes_group_verify_and_resorts_unchanged(#[values(PAIRED, ADJACENCY)] args: &[&str]) {
    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, &many_templates());
    let (grouped, regrouped, resorted) =
        (dir.path().join("g.bam"), dir.path().join("rg.bam"), dir.path().join("rs.bam"));
    group_file(&input, &grouped, args);
    group_file(&grouped, &regrouped, &[args, OPT_OUT, &["--verify"]].concat());
    assert_bam_sorted(&grouped, "template-coordinate", Some("mi"));
    run(&[
        "sort",
        "-i",
        p(&grouped),
        "-o",
        p(&resorted),
        "--order",
        "template-coordinate",
        "--key-types",
        "mi",
    ]);
    let records = read_bam_output(&grouped).1;
    check_records(&records);
    assert_same_records(&read_bam_output(&resorted).1, &records);
}

/// A half-mapped pair that joins nothing is written at the end of its contig, after every full
/// pair of it and before the next contig, with the one-primary form of `tc`.
#[test]
fn leftovers_are_written_at_the_contig_end_with_max_form_tc() {
    let mut pairs = Vec::new();
    for i in 0..5u32 {
        let lower = ("chr1", 1_000 + 100 * i, false);
        let upper = ("chr1", 1_200 + 100 * i, true);
        pairs.push(Pair::new(&format!("full{i}"), Some(lower), Some(upper), "AAAA-CCCC"));
    }
    pairs.push(Pair::new(
        "next",
        Some(("chr2", 100, false)),
        Some(("chr2", 300, true)),
        "AAAA-CCCC",
    ));
    pairs.push(Pair::r1_only(("chr1", 1_000, false), "GGGG-TTTT").named("half0"));
    pairs.push(Pair::r1_only(("chr1", 50, true), "GGGG-TTTT").named("half1"));
    let (records, counts) = join_with_metrics(&pairs, PAIRED);
    assert_eq!((counts["half_mapped_no_match"], counts["half_mapped_ambiguous"]), (2, 0));
    let order: Vec<String> = records.iter().map(name_of).collect();
    let position = |name: &str| order.iter().position(|n| n == name).unwrap();
    let last_full = (0..5).map(|i| position(&format!("full{i}"))).max().unwrap();
    for half in ["half0", "half1"] {
        assert!(position(half) > last_full, "{half} is written before a full pair: {order:?}");
        assert!(position(half) < position("next"), "{half} is written after chr2: {order:?}");
    }
    assert!(position("half1") < position("half0"), "leftovers are in position order: {order:?}");
    assert_eq!(tc_of_template(&records, "half0"), Some(max_tc(("chr1", 1_000, false))));
    assert_eq!(tc_of_template(&records, "half1"), Some(max_tc(("chr1", 50, true))));
}

/// Reads the grouping metrics file at `path` as a map from column to value.
fn grouping_metrics(path: &Path) -> BTreeMap<String, String> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let values: Vec<&str> = lines.next().unwrap().split('\t').collect();
    header.iter().zip(values).map(|(k, v)| ((*k).to_string(), v.to_string())).collect()
}

/// Half-mapped pairs far past a quarter of `--max-memory` are all held: the join spills them and
/// joins every one, exactly as with room to spare.
#[test]
fn pairs_past_the_memory_budget_are_held_and_joined() {
    let mut pairs = vec![Pair::full("AAAA-CCCC")];
    for i in 0..400 {
        pairs.push(Pair::r1_only(LOWER, "AAAA-CCCC").named(&format!("half{i:03}")));
    }
    let dir = TempDir::new().unwrap();
    let expected = record_inventory(&generated_records(&pairs));
    let input = sorted_input(&dir, &pairs);
    let outputs = ["256KiB", "4GiB"].map(|memory| {
        let (output, metrics) =
            (dir.path().join(format!("{memory}.bam")), dir.path().join(format!("{memory}.txt")));
        let args = ["--strategy", "paired", "--threads", "1", "--max-memory", memory];
        let logs = group_file(
            &input,
            &output,
            &[&args[..], &["--grouping-metrics", p(&metrics)]].concat(),
        );
        assert_eq!(spilled(&logs).records > 0, memory == "256KiB", "{logs}");
        let metrics = grouping_metrics(&metrics);
        assert_eq!(metrics["half_mapped_joined_lower"], "400");
        assert_eq!(metrics["half_mapped_seen"], "400");
        assert_eq!(record_inventory(&read_bam_output(&output).1), expected, "{memory}");
        output
    });
    assert!(
        decompressed_records_without_pg(&outputs[0])
            == decompressed_records_without_pg(&outputs[1]),
        "the output depends on the memory"
    );
    assert_bam_sorted(&outputs[0], "template-coordinate", Some("mi"));
    let records = read_bam_output(&outputs[0]).1;
    let full = mi_of_template(&records, "full");
    for record in records.iter().filter(|record| name_of(record) != "full") {
        assert_eq!(tc_of(record), Some(JOINED_TC), "{}", name_of(record));
        assert_eq!(mi_of(record).unwrap(), full, "{}", name_of(record));
    }
}

/// A half-mapped pair matching the upper end of a group of pairs far past the memory budget is
/// joined to it: the pending groups spill, and the output is as with room to spare.
#[test]
fn an_upper_end_match_past_the_memory_budget_is_joined() {
    let mut pairs = vec![Pair::r2_only(UPPER, "AAAA-CCCC").named("half")];
    for i in 0..400 {
        pairs.push(Pair::full("AAAA-CCCC").named(&format!("full{i:03}")));
    }
    for i in 0..400 {
        let lower = ("chr1", 502 + i, false);
        pairs.push(Pair::new(&format!("next{i:03}"), Some(lower), Some(UPPER), "GGGG-TTTT"));
    }
    let dir = TempDir::new().unwrap();
    let expected = record_inventory(&generated_records(&pairs));
    let input = sorted_input(&dir, &pairs);
    let outputs = ["64KiB", "4GiB"].map(|memory| {
        let (output, metrics) =
            (dir.path().join(format!("{memory}.bam")), dir.path().join(format!("{memory}.txt")));
        let args = ["--strategy", "paired", "--threads", "1", "--max-memory", memory];
        let logs = group_file(
            &input,
            &output,
            &[&args[..], &["--grouping-metrics", p(&metrics)]].concat(),
        );
        assert_eq!(spilled(&logs).groups > 0, memory == "64KiB", "{logs}");
        let metrics = grouping_metrics(&metrics);
        assert_eq!(
            (metrics["half_mapped_seen"].as_str(), metrics["half_mapped_joined_upper"].as_str()),
            ("1", "1"),
        );
        assert_eq!(record_inventory(&read_bam_output(&output).1), expected, "{memory}");
        output
    });
    assert!(
        decompressed_records_without_pg(&outputs[0])
            == decompressed_records_without_pg(&outputs[1]),
        "the output depends on the memory"
    );
    let records = read_bam_output(&outputs[0]).1;
    assert_eq!(mi_of_template(&records, "half"), mi_of_template(&records, "full000"));
    assert_eq!(tc_of_template(&records, "half"), Some(JOINED_TC));
}

/// Running `group`'s half-mapped join again on its own output keeps every molecule: a joined pair
/// is matched to its molecule again, and a leftover, which carries the one-primary `tc`, is passed
/// through as already resolved, neither counted late nor warned about.
#[test]
fn regrouping_join_output_keeps_the_molecules_without_a_late_warning() {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("joined"),
        Pair::r2_only(("chr1", 900, true), "GGGG-TTTT").named("leftover"),
        Pair::new("other", Some(("chr2", 100, false)), Some(("chr2", 300, true)), "AAAA-CCCC"),
    ];
    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, &pairs);
    let (first, second) = (dir.path().join("first.bam"), dir.path().join("second.bam"));
    let metrics = dir.path().join("metrics.txt");
    group_file(&input, &first, PAIRED);
    let logs =
        group_file(&first, &second, &[PAIRED, &["--grouping-metrics", p(&metrics)]].concat());

    assert!(!logs.contains("came too late to be joined"), "{logs}");
    let (before, after) = (read_bam_output(&first).1, read_bam_output(&second).1);
    assert_eq!(molecules(&after), molecules(&before));
    assert_eq!(molecules(&after).len(), 3);
    assert_eq!(tc_of_template(&after, "leftover"), Some(max_tc(("chr1", 900, true))));
    let metrics = grouping_metrics(&metrics);
    assert_eq!(
        (metrics["half_mapped_late"].as_str(), metrics["half_mapped_seen"].as_str()),
        ("0", "0")
    );
}

/// The records of `records`, in order, each without `tag`, for comparing outputs that may differ
/// only in it.
fn records_without(records: &[RecordBuf], tag: SamTag) -> Vec<RecordBuf> {
    records
        .iter()
        .cloned()
        .map(|mut record| {
            record.data_mut().remove(&tag.to_noodles_tag());
            record
        })
        .collect()
}

/// Requires `output` to be in template-coordinate order, and sorting it again by `fgumi sort` to
/// change nothing ([`assert_same_records`]).
fn assert_resorts_unchanged(output: &Path) {
    assert_bam_sorted(output, "template-coordinate", Some("mi"));
    let resorted = output.with_extension("resorted.bam");
    run(&[
        "sort",
        "-i",
        p(output),
        "-o",
        p(&resorted),
        "--order",
        "template-coordinate",
        "--key-types",
        "mi",
    ]);
    assert_same_records(&read_bam_output(&resorted).1, &read_bam_output(output).1);
}

/// Running `group` again on its own join output with molecules carried to their far contig
/// (copies joined at both ends, pairs on one contig on the far contigs, lone mates, leftovers)
/// changes nothing but molecule ids: the same records in the same order (`MI` aside), so the same
/// molecules, with no late template counted or warned of; the output re-sorts unchanged and, with
/// `--verify`, its input passes the order check. `group` reads it as it is, its carried molecules
/// after their far contig's pairs. (This input has no held template and nothing new to carry, so
/// it pins that re-grouping is idempotent; a carried molecule read beside new ones is in
/// [`new_molecules_are_carried_beside_regrouped_carried_molecules`].)
#[rstest]
#[case::default(&[])]
#[case::verify(&["--verify"])]
fn regrouping_join_output_with_carried_molecules(
    #[case] extra: &[&str],
    #[values(false, true)] marked: bool,
) {
    let dir = TempDir::new().unwrap();
    let input = sorted_sam(&dir, &sam_with_header(HEADER_WITH_CHR4, &carried_fixture(), true), &[]);
    let input = if marked { input } else { unmarked(&input) };
    let first = dir.path().join("first.bam");
    group_file(&input, &first, PAIRED);
    let before = read_bam_output(&first).1;
    assert!(before.iter().any(|r| tc_of(r).is_some_and(|tc| tc[5] & 8 != 0)), "carried");
    let (second, metrics) = (dir.path().join("second.bam"), dir.path().join("metrics.txt"));
    let logs = group_file(
        &first,
        &second,
        &[PAIRED, extra, &["--grouping-metrics", p(&metrics)]].concat(),
    );
    assert!(!logs.contains("were not joined"), "{logs}");
    assert!(!logs.contains("came too late to be joined"), "{logs}");
    let after = read_bam_output(&second).1;
    check_records(&after);
    assert_eq!(molecules(&after), molecules(&before));
    assert_eq!(
        records_without(&after, SamTag::MI),
        records_without(&before, SamTag::MI),
        "re-grouping changes no record but its MI"
    );
    let counts = half_mapped_counts(&grouping_metrics(&metrics));
    assert_eq!((counts["half_mapped_late"], counts["half_mapped_seen"]), (0, 0), "{counts:?}");
    assert_resorts_unchanged(&second);
}

/// Group join output with a molecule carried from chr1 to chr3 (`a`) merged with new reads (a
/// pair from chr1 to chr3, `b`, and a copy at `b`'s far end), stamped if `stamp`, and sorted: the
/// input for [`new_molecules_are_carried_beside_regrouped_carried_molecules`].
fn regrouped_beside_new_molecules_input(dir: &TempDir, stamp: bool) -> PathBuf {
    let old = [
        Pair::new("a", Some(("chr1", 200, false)), Some(("chr3", 5_000, true)), "AAAA-CCCC"),
        Pair::new("chr3pair", Some(("chr3", 100, false)), Some(("chr3", 300, true)), "GGGG-TTTT"),
        Pair::r1_only(("chr3", 9_000, false), "TTTT-TTTT").named("left"),
    ];
    let old_input = unmarked(&sorted_sam(dir, &sam_of(&old, true), &[]));
    let grouped = dir.path().join("grouped.bam");
    group_file(&old_input, &grouped, PAIRED);
    let new_dir = TempDir::new().unwrap();
    let new = [
        Pair::new("b", Some(("chr1", 800, false)), Some(("chr3", 6_000, true)), "CCCC-AAAA"),
        Pair::r2_only(("chr3", 6_000, true), "CCCC-AAAA").named("bcopy"),
    ];
    let new_records = read_bam_output(&sorted_sam(&new_dir, &sam_of(&new, stamp), &[])).1;
    let (header, records) = read_bam_output(&grouped);
    // Every record without `MI`, so the sort keys them all alike.
    let mut records = records_without(&records, SamTag::MI);
    records.extend(new_records);
    let raw: Vec<_> = records
        .iter()
        .map(|r| fgumi_raw_bam::encode_record_buf_to_raw(r, &header).unwrap())
        .collect();
    let merged = dir.path().join("merged.bam");
    write_bam(&merged, &header, &raw);
    let input = dir.path().join("input.bam");
    run(&["sort", "-i", p(&merged), "-o", p(&input), "--order", "template-coordinate"]);
    input
}

/// Group join output with a molecule carried from chr1 to chr3 (`a`), merged with new stamped
/// reads (a pair from chr1 to chr3, `b`, whose carried key sorts after `a`'s, and a copy at `b`'s
/// far end), sorted and grouped again: `a` is read as an ordinary group after chr3's pairs, which
/// does not end chr3 early, so `b` is carried to chr3, joins its copy there and is written after
/// `a`, before chr3's tail, and the output is in sort order and passes `--verify`.
#[test]
fn new_molecules_are_carried_beside_regrouped_carried_molecules() {
    let dir = TempDir::new().unwrap();
    let input = regrouped_beside_new_molecules_input(&dir, true);
    let (output, metrics) = (dir.path().join("out.bam"), dir.path().join("metrics.txt"));
    join_file(&input, &output, &[PAIRED, &["--grouping-metrics", p(&metrics)]].concat());
    let records = read_bam_output(&output).1;
    check_records(&records);
    assert_eq!(mi_of_template(&records, "bcopy"), mi_of_template(&records, "b"));
    let order: Vec<usize> =
        ["chr3pair", "a", "b", "left"].iter().map(|name| span(&records, name).0).collect();
    assert!(order.windows(2).all(|w| w[0] < w[1]), "{order:?}");
    let counts = half_mapped_counts(&grouping_metrics(&metrics));
    assert_eq!(
        (counts["half_mapped_joined_upper"], counts["half_mapped_joined_cross"]),
        (1, 1),
        "{counts:?}"
    );
    assert_resorts_unchanged(&output);
}

/// The stamped and the unstamped read the mixed-stamping warning for `noun` names in `logs`,
/// requiring exactly one such warning.
fn mixed_stamping_warned(logs: &str, noun: &str) -> (String, String) {
    let start = format!("fgumi group: the input mixes stamped and unstamped {noun}: '");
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
const MIXED_UNSTAMPED_WARNING: &str = "half-mapped templates were not joined (column \
                                       half_mapped_late): they are the unstamped ones of the \
                                       input that mixes stamped and unstamped half-mapped \
                                       templates (see the warning above)";

/// Asserts `logs` count `unstamped` half-mapped templates with [`MIXED_UNSTAMPED_WARNING`], once,
/// and never give the full [`UNSTAMPED_WARNING`].
fn assert_mixed_unstamped_count(logs: &str, unstamped: usize) {
    let warning = format!("{unstamped} {MIXED_UNSTAMPED_WARNING}");
    assert_eq!(logs.matches(&warning).count(), 1, "{logs}");
    assert!(!logs.contains(UNSTAMPED_WARNING), "{logs}");
}

/// Group join output with a molecule carried to its far contig (`a`, stamped with the carried
/// form), merged with unstamped new reads (a pair across contigs with no `tc`, `b`, and a copy at
/// its far end), is a stream that mixes stamped and unstamped pairs across contigs. `group`
/// groups it, whether or not it joins; joining, it warns once, naming `a` as stamped and `b` as
/// unstamped, and with `--no-half-mapped-join` (nothing joined, so the mix changes nothing) it
/// does not warn. The unstamped copy is not joined to `b`.
#[rstest]
#[case::join(&[][..], true)]
#[case::opt_out(OPT_OUT, false)]
fn a_stream_mixing_stamped_and_unstamped_pairs_across_contigs_warns(
    #[case] extra: &[&str],
    #[case] warns: bool,
) {
    let dir = TempDir::new().unwrap();
    let input = regrouped_beside_new_molecules_input(&dir, false);
    let output = dir.path().join("out.bam");
    let logs = join_file(&input, &output, &[PAIRED, extra].concat());
    if warns {
        assert_eq!(
            mixed_stamping_warned(&logs, "pairs across contigs"),
            ("a".to_string(), "b".to_string())
        );
    } else {
        assert!(!logs.contains("mixes stamped and unstamped"), "{logs}");
    }
    let records = read_bam_output(&output).1;
    assert_eq!(record_inventory(&records), record_inventory(&read_bam_output(&input).1));
    assert_ne!(mi_of_template(&records, "bcopy"), mi_of_template(&records, "b"));
}

/// [`record_inventory`] keeping `tc`, with each `MI` replaced by its molecule's first template
/// name (and the strand suffix), so outputs that number molecules differently compare equal.
fn molecule_inventory(records: &[RecordBuf]) -> BTreeMap<String, usize> {
    let mut first: BTreeMap<String, String> = BTreeMap::new();
    for record in records {
        let (mi, name) = (mi_of(record).expect("an MI"), name_of(record));
        let entry = first.entry(base(&mi).to_string()).or_insert_with(|| name.clone());
        if name < *entry {
            *entry = name;
        }
    }
    let mut inventory = BTreeMap::new();
    for mut record in records.iter().cloned() {
        let mi = mi_of(&record).expect("an MI");
        let canonical = format!("{}{}", first[base(&mi)], &mi[base(&mi).len()..]);
        let mut tags: Vec<_> = record
            .data()
            .iter()
            .map(|(tag, value)| {
                let value = if tag == SamTag::MI.to_noodles_tag() {
                    Value::String(canonical.clone().into())
                } else {
                    value
                        .as_int()
                        .and_then(|v| i32::try_from(v).ok())
                        .map_or_else(|| value.clone(), Value::Int32)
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

/// The stamped and the unstamped templates of [`a_mixed_stream_joins_only_its_stamped_templates`],
/// as `fgumi clip` leaves them when it unmaps a read of a pair in stamped output: copies of the
/// molecule `full` both stamped (`scopy`, and 300 more to force a spill under a small budget)
/// and not (`ucopy`); an unstamped copy of another molecule (`uother`); a stamped pair across
/// contigs with a stamped copy (`cross`, `xcopy`); an unstamped pair across contigs with an
/// unstamped copy (`ucross`, `ucrosscopy`) and a stamped one (`sxcopy`), whose only match is
/// unstamped.
fn mixed_stream() -> (Vec<Pair>, Vec<Pair>) {
    let mut stamped = vec![
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("scopy"),
        Pair::new("cross", Some(CROSS_LOWER), Some(CROSS_FAR), "GGGG-TTTT"),
        Pair::r1_only(CROSS_LOWER, "GGGG-TTTT").named("xcopy"),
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

/// A stream that mixes stamped and unstamped templates of both kinds is grouped, not refused: the
/// stamped templates are joined exactly as in the stamped templates alone, and the unstamped ones
/// grouped exactly as `--no-half-mapped-join` groups them alone (records, `tc` and molecules;
/// only molecule numbering differs). A stamped copy is not joined to an unstamped pair. The output
/// is the same whatever the threads and memory budget (one that spills), is in sort order, and
/// one warning per kind names a stamped and an unstamped read of it; the end-of-run count of the
/// unstamped half-mapped templates refers to that warning.
#[rstest]
fn a_mixed_stream_joins_only_its_stamped_templates(#[values(PAIRED, ADJACENCY)] args: &[&str]) {
    let (stamped, unstamped) = mixed_stream();
    let dir = TempDir::new().unwrap();
    let expected = {
        let (stamped_dir, unstamped_dir) = (TempDir::new().unwrap(), TempDir::new().unwrap());
        let stamped_in = sorted_sam(&stamped_dir, &sam_of(&stamped, true), &[]);
        let stamped_out = stamped_dir.path().join("out.bam");
        join_file(&stamped_in, &stamped_out, args);
        let unstamped_in = sorted_sam(&unstamped_dir, &sam_of(&unstamped, false), &[]);
        let unstamped_out = unstamped_dir.path().join("out.bam");
        group_file(&unstamped_in, &unstamped_out, &[args, OPT_OUT].concat());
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
    let input = sorted_sam(&dir, &sam, &[]);
    let names = |pairs: &[Pair]| -> BTreeSet<String> {
        pairs.iter().map(|pair| pair.name.clone()).collect()
    };
    let outputs = [("1", "4GiB"), ("4", "4GiB"), ("1", "256KiB"), ("4", "256KiB")].map(
        |(threads, memory)| {
            let output = dir.path().join(format!("out.{threads}.{memory}.bam"));
            let more = ["--threads", threads, "--max-memory", memory];
            let logs = join_file(&input, &output, &[args, &more[..]].concat());
            assert_eq!(spilled(&logs).records > 0, memory == "256KiB", "{logs}");
            for noun in ["half-mapped templates", "pairs across contigs"] {
                let (s, u) = mixed_stamping_warned(&logs, noun);
                assert!(names(&stamped).contains(&s), "{s} is not stamped");
                assert!(names(&unstamped).contains(&u), "{u} is stamped");
            }
            // `ucopy`, `uother` and `ucrosscopy`.
            assert_mixed_unstamped_count(&logs, 3);
            output
        },
    );
    let bytes = decompressed_records_without_pg(&outputs[0]);
    for output in &outputs[1..] {
        assert!(decompressed_records_without_pg(output) == bytes, "{output:?} differs");
    }
    let records = read_bam_output(&outputs[0]).1;
    assert_eq!(molecule_inventory(&records), expected);
    assert_ne!(mi_of_template(&records, "sxcopy"), mi_of_template(&records, "ucross"));
    assert_eq!(mi_of_template(&records, "scopy"), mi_of_template(&records, "full"));
    assert_ne!(mi_of_template(&records, "ucopy"), mi_of_template(&records, "full"));
    assert_resorts_unchanged(&outputs[0]);
}

/// Stamped output in which `fgumi clip` unmapped a fully clipped read of a pair (`victim`) mixes
/// stamped and unstamped half-mapped templates. `group` groups it, whatever the threads, with one
/// warning naming the stamped `scopy` and the unstamped `victim`, to which the end-of-run count of
/// unstamped templates (`victim`) refers: `scopy` joins `full`'s molecule;
/// `victim`, a copy of `full` too, is grouped as with `--no-half-mapped-join`, apart from it.
#[test]
fn clip_output_mixing_stamping_is_grouped_with_a_warning() {
    let dir = TempDir::new().unwrap();
    let input = clipped_mixed_input(dir.path());
    let outputs = ["1", "4"].map(|threads| {
        let output = dir.path().join(format!("out.{threads}.bam"));
        let logs = join_file(&input, &output, &[PAIRED, &["--threads", threads]].concat());
        assert_eq!(
            mixed_stamping_warned(&logs, "half-mapped templates"),
            ("scopy".to_string(), "victim".to_string())
        );
        assert_mixed_unstamped_count(&logs, 1);
        output
    });
    assert!(
        decompressed_records_without_pg(&outputs[0])
            == decompressed_records_without_pg(&outputs[1]),
        "the output must not depend on --threads"
    );
    let records = read_bam_output(&outputs[0]).1;
    assert!(records.iter().any(|r| name_of(r) == "victim" && r.flags().is_unmapped()));
    assert_eq!(mi_of_template(&records, "scopy"), mi_of_template(&records, "full"));
    assert_ne!(mi_of_template(&records, "victim"), mi_of_template(&records, "full"));
}

/// A pair across contigs whose reads have mapping quality 0 (a chimera, filtered by the default
/// `--min-map-q 1`) at the head of chr1, ahead of a pair across contigs at the same contig head
/// and a copy at its lower end, does not end chr1's head: it is no misplaced record. The copy
/// joins that pair, which is carried to chr2 after its pairs; the output re-sorts unchanged and
/// passes `--verify`.
#[test]
fn a_filtered_cross_contig_pair_at_the_contig_head_does_not_end_it() {
    let lower = ("chr1", 500, false);
    let far = ("chr2", 6_000, true);
    let pairs = [
        Pair::new("chimera", Some(("chr1", 400, false)), Some(("chr2", 5_000, true)), "GGGG-AAAA")
            .mapq(0),
        Pair::new("cross", Some(lower), Some(far), "AAAA-CCCC"),
        Pair::r1_only(lower, "AAAA-CCCC").named("copy"),
        Pair::new("chr1pair", Some(("chr1", 900, false)), Some(("chr1", 1_100, true)), "GGGG-TTTT"),
        Pair::new("chr2pair", Some(("chr2", 100, false)), Some(("chr2", 300, true)), "GGGG-TTTT"),
    ];
    let (records, counts) = join_and_resort(HEADER, &pairs, PAIRED);
    assert!(records.iter().all(|r| name_of(r) != "chimera"), "the chimera is filtered");
    assert_eq!(mi_of_template(&records, "copy"), mi_of_template(&records, "cross"));
    assert_eq!(tc_of_template(&records, "cross"), Some(carried_tc(lower, far, false)));
    assert!(span(&records, "chr2pair").1 < span(&records, "cross").0, "carried to chr2");
    assert_eq!(
        (counts["half_mapped_joined_lower"], counts["half_mapped_joined_cross"]),
        (1, 1),
        "{counts:?}"
    );
}

/// Where a stamped file sorted again by another tool puts its half-mapped pairs.
#[derive(Debug, Clone, Copy)]
enum Resorted {
    /// Every half-mapped pair at the end of its contig, after its full pairs, as a plain
    /// template-coordinate sort that ignores `tc` keys them (`i32::MAX` second slot).
    AfterThePairs,
    /// One half-mapped pair among the full pairs of its contig; the others stay at the head.
    AmongThePairs,
}

/// A stamped file whose records were sorted again by another tool, which ignores `tc` and so
/// moves half-mapped pairs among or after the full pairs of their contig. Its half-mapped pairs,
/// and the read named in the error.
fn resorted_input(dir: &TempDir, how: Resorted) -> (PathBuf, &'static str) {
    let far = |pos: u32, reverse: bool| -> Site { ("chr1", pos, reverse) };
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::new("full2", Some(far(2001, false)), Some(far(2201, true)), "GGGG-TTTT"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("half0"),
        Pair::r2_only(UPPER, "AAAA-CCCC").named("half1"),
        Pair::r1_only(far(2001, false), "GGGG-TTTT").named("half2"),
        Pair::new("other", Some(("chr2", 100, false)), Some(("chr2", 300, true)), "AAAA-CCCC"),
        Pair::r1_only(("chr2", 100, false), "AAAA-CCCC").named("half3"),
    ];
    let sorted = sorted_input(dir, &pairs);
    let (header, records) = read_bam_output(&sorted);
    let (moved, mut rest): (Vec<_>, Vec<_>) = match how {
        Resorted::AfterThePairs => {
            records.into_iter().partition(|r| name_of(r).starts_with("half"))
        }
        Resorted::AmongThePairs => records.into_iter().partition(|r| name_of(r) == "half2"),
    };
    let named = match how {
        Resorted::AfterThePairs => "half0",
        Resorted::AmongThePairs => "half2",
    };
    match how {
        Resorted::AfterThePairs => {
            for contig in [0, 1] {
                let at =
                    rest.iter().rposition(|r| r.reference_sequence_id() == Some(contig)).unwrap()
                        + 1;
                let here: Vec<RecordBuf> = moved
                    .iter()
                    .filter(|r| r.reference_sequence_id() == Some(contig))
                    .cloned()
                    .collect();
                rest.splice(at..at, here);
            }
        }
        Resorted::AmongThePairs => {
            let at = rest.iter().position(|r| name_of(r) == "full2").unwrap();
            rest.splice(at..at, moved);
        }
    }
    let resorted = dir.path().join("resorted.bam");
    let raw: Vec<_> =
        rest.iter().map(|r| fgumi_raw_bam::encode_record_buf_to_raw(r, &header).unwrap()).collect();
    write_bam(&resorted, &header, &raw);
    (resorted, named)
}

/// Stamped input whose half-mapped pairs are not where their stamp sorts them (among or after the
/// full pairs of their contig, as after another tool's sort) makes `group`'s half-mapped join
/// fail with a message naming the read and the remedies, instead of leaving them unjoined.
/// Sorted again with `fgumi sort`, the same file joins every half-mapped pair.
#[rstest]
#[case::after_the_pairs(Resorted::AfterThePairs)]
#[case::among_the_pairs(Resorted::AmongThePairs)]
fn stamped_input_in_another_order_fails_with_a_clear_message(#[case] how: Resorted) {
    let dir = TempDir::new().unwrap();
    let (resorted, named) = resorted_input(&dir, how);
    let output = dir.path().join("out.bam");
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["group", "-i", p(&resorted), "-o", p(&output)])
        .args(PAIRED)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success(), "group must fail: {stderr}");
    let expected = format!(
        "the half-mapped template '{named}', stamped by 'fgumi zipper' to sort first on its \
         contig, comes after full pairs of its contig: the records are not in the order they \
         were stamped for, as after a sort by another tool (such as samtools or fgbio), which \
         ignores the tc tag. Sort the input with 'fgumi sort --order template-coordinate' before \
         'fgumi group', or pass --no-half-mapped-join (under 'fgumi runall', \
         --group::no-half-mapped-join)"
    );
    assert!(stderr.contains(&expected), "{stderr}");

    let fixed = dir.path().join("fixed.bam");
    run(&["sort", "-i", p(&resorted), "-o", p(&fixed), "--order", "template-coordinate"]);
    let records = join_records(&fixed, PAIRED);
    let mi = |name: &str| base(&mi_of_template(&records, name)).to_string();
    for (half, full) in
        [("half0", "full"), ("half1", "full"), ("half2", "full2"), ("half3", "other")]
    {
        assert_eq!(mi(half), mi(full), "{half}");
    }
}

/// A half-mapped pair with no UMI, or with an `N` in it, is filtered (counted in the column the
/// same filter counts it in without the join, both its records) and never joins a molecule; the
/// full pair's molecule is unchanged.
#[rstest]
#[case::no_umi(Pair::r1_only(LOWER, "").without_umi(), "discarded_poor_alignment")]
#[case::n_in_umi(Pair::r1_only(LOWER, "AANA-CCCC"), "discarded_ns_in_umi")]
fn pair_without_usable_umi_is_filtered_and_never_joins(#[case] half: Pair, #[case] column: &str) {
    let pairs = [Pair::full("AAAA-CCCC"), half];
    let records = join(&pairs, PAIRED);
    assert_eq!(molecules(&records), BTreeSet::from([names(&["full"])]));

    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, &pairs);
    let (output, metrics) = (dir.path().join("out.bam"), dir.path().join("metrics.txt"));
    group_file(&input, &output, &[PAIRED, &["--grouping-metrics", p(&metrics)]].concat());
    let metrics = grouping_metrics(&metrics);
    assert_eq!((metrics[column].as_str(), metrics["half_mapped_seen"].as_str()), ("2", "0"));
}

/// `group` output fed back into `group` keeps every full pair's molecule: with
/// `--no-half-mapped-join` the joined pairs inside a molecule form molecules of their own and the
/// pairs' molecules are unchanged, and joining (the default) they join the same molecules again.
#[rstest]
fn regrouping_group_output_keeps_full_pair_molecule_count(
    #[values(PAIRED, ADJACENCY)] args: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, &many_templates());
    let (once, separate, joined) =
        (dir.path().join("1.bam"), dir.path().join("2s.bam"), dir.path().join("2j.bam"));
    group_file(&input, &once, args);
    group_file(&once, &separate, &[args, OPT_OUT].concat());
    group_file(&once, &joined, args);
    let full_molecules = |records: &[RecordBuf]| -> BTreeSet<BTreeSet<String>> {
        molecules(records)
            .into_iter()
            .map(|m| m.into_iter().filter(|n| n.starts_with("full")).collect::<BTreeSet<_>>())
            .filter(|m| !m.is_empty())
            .collect()
    };
    let first = read_bam_output(&once).1;
    let again = read_bam_output(&separate).1;
    assert_eq!(full_molecules(&again), full_molecules(&first));
    for molecule in molecules(&again) {
        let fulls = molecule.iter().filter(|n| n.starts_with("full")).count();
        assert!(fulls == 0 || fulls == molecule.len(), "separate mixed a half into {molecule:?}");
    }
    assert_eq!(molecules(&read_bam_output(&joined).1), molecules(&first));
}

/// The join never changes how full pairs are grouped: same molecules, same order.
#[rstest]
fn full_pair_mi_assignment_is_identical_with_join_on_and_off(
    #[values(PAIRED, ADJACENCY, IDENTITY)] args: &[&str],
) {
    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, &many_templates());
    let (off, on) = (dir.path().join("off.bam"), dir.path().join("on.bam"));
    group_file(&input, &off, &[args, OPT_OUT].concat());
    group_file(&input, &on, args);
    let fulls = |path: &Path| -> (Vec<String>, BTreeSet<BTreeSet<String>>) {
        let records: Vec<RecordBuf> = read_bam_output(path)
            .1
            .into_iter()
            .filter(|r| name_of(r).starts_with("full"))
            .collect();
        (records.iter().map(name_of).collect(), molecules(&records))
    };
    assert_eq!(fulls(&on), fulls(&off));
}

/// Reads a family-size histogram as a map from family size to count.
fn family_sizes(path: &Path) -> BTreeMap<u64, u64> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|line| {
            let fields: Vec<&str> = line.split('\t').collect();
            (fields[0].parse().unwrap(), fields[1].parse().unwrap())
        })
        .collect()
}

/// A joined pair is counted once, in its molecule's family; it has no family of its own.
#[test]
fn family_size_histogram_counts_a_joined_pair_in_its_molecule() {
    let mut pairs: Vec<Pair> =
        (0..3).map(|i| Pair::full("AAAA-CCCC").named(&format!("full{i}"))).collect();
    pairs.push(Pair::r1_only(LOWER, "AAAA-CCCC"));
    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, &pairs);
    let (output, sizes) = (dir.path().join("out.bam"), dir.path().join("sizes.txt"));
    let args = [PAIRED, &["--family-size-histogram", p(&sizes)]].concat();
    group_file(&input, &output, &args);
    assert_eq!(family_sizes(&sizes), BTreeMap::from([(4, 1)]));
}

/// The molecule ids of the output are consecutive from 0, with no gap where a joined pair's own
/// family would have been.
#[test]
fn mi_values_stay_consecutive_after_a_join() {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::full("GGGG-TTTT").named("full2"),
        Pair::r1_only(LOWER, "AAAA-CCCC"),
        Pair::r1_only(("chr1", 300, false), "AAAA-CCCC").named("alone"),
        Pair::new("next", Some(("chr2", 100, false)), Some(("chr2", 300, true)), "AAAA-CCCC"),
    ];
    let records = join(&pairs, IDENTITY);
    let ids: BTreeSet<u64> =
        records.iter().map(|r| base(&mi_of(r).unwrap()).parse().unwrap()).collect();
    assert_eq!(ids, (0..4).collect());
    assert_eq!(mi_of(&records[0]).as_deref(), Some("0"), "the first molecule is 0");
}

/// `--realign-window` gives a joined pair's mapped read the window of its molecule's segment.
#[test]
fn realign_window_covers_a_joined_pair() {
    let pairs = [Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")];
    let records = join(&pairs, &["--strategy", "paired", "--realign-window"]);
    let window = |name: &str, first: bool| {
        let record = records
            .iter()
            .find(|r| name_of(r) == name && r.flags().is_first_segment() == first)
            .unwrap();
        record.data().get(&SamTag::RW.to_noodles_tag()).map(|rw| format!("{rw:?}"))
    };
    assert!(window("full", true).is_some());
    assert_eq!(window("half", true), window("full", true));
    assert_eq!(window("half", false), None, "the unmapped read has no window");
}

/// Writes `sam` and sorts it by template coordinate, with `extra` arguments to `sort`.
fn sorted_sam(dir: &TempDir, sam: &str, extra: &[&str]) -> PathBuf {
    let (unsorted, sorted) = (dir.path().join("in.sam"), dir.path().join("in.bam"));
    fs::write(&unsorted, sam).unwrap();
    let sort = ["sort", "-i", p(&unsorted), "-o", p(&sorted), "--order", "template-coordinate"];
    run(&[&sort[..], extra].concat());
    sorted
}

/// The start of the warning `group` gives, after the count, for half-mapped templates that carry
/// no stamp and are not lone mates.
const UNSTAMPED_WARNING: &str = "half-mapped templates were not joined (column half_mapped_late): \
                                 they are not stamped";

/// The fix the [`UNSTAMPED_WARNING`] names.
const UNSTAMPED_FIX: &str = "re-run 'fgumi zipper' (without those options), then 'fgumi sort \
                             --order template-coordinate'";

/// Groups `input` with `args` plus `--verify`, joining (the default), requiring the output to be
/// in template-coordinate order, and returns the logs.
fn join_file(input: &Path, output: &Path, args: &[&str]) -> String {
    let logs = group_file(input, output, &[args, &["--verify"]].concat());
    assert_bam_sorted(output, "template-coordinate", Some("mi"));
    logs
}

/// Groups `input` with `args` plus `--verify`, joining (the default), and returns the records
/// written.
fn join_records(input: &Path, args: &[&str]) -> Vec<RecordBuf> {
    let output = input.with_extension("joined.bam");
    join_file(input, &output, args);
    read_bam_output(&output).1
}

/// Unstamped input (the same reads, without `tc`, in the standard template-coordinate order) is
/// not joined: with the join on (the default), `group` writes the same records as with
/// `--no-half-mapped-join`, and the same family-size and position-group metrics; the grouping
/// metrics differ only in the half-mapped columns, where every half-mapped template is counted
/// late. One warning names that count and the fix, when there is any; none otherwise.
#[rstest]
#[case::lower_end(vec![Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC")], PAIRED)]
#[case::upper_end(vec![Pair::full("AAAA-CCCC"), Pair::r2_only(UPPER, "AAAA-CCCC")], PAIRED)]
#[case::tie(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::new("longer", Some(LOWER), Some(("chr1", 801, true)), "AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC"),
    ],
    &["--strategy", "paired", "--edits", "1"],
)]
#[case::leftover(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "GGGG-TTTT").named("half0"),
        Pair::r1_only(("chr1", 50, true), "AAAA-CCCC").named("half1"),
        Pair::new("next", Some(("chr2", 100, false)), Some(("chr2", 300, true)), "AAAA-CCCC"),
    ],
    PAIRED,
)]
#[case::many(many_templates(), ADJACENCY)]
#[case::lone_mate_at_the_lower_end(
    vec![Pair::full("AAAA-CCCC"), Pair::r1_only(LOWER, "AAAA-CCCC").lone()],
    PAIRED,
)]
#[case::lone_mate_at_the_upper_end(
    vec![Pair::full("AAAA-CCCC"), Pair::r2_only(UPPER, "AAAA-CCCC").lone()],
    PAIRED,
)]
#[case::lone_mate_beside_a_half_mapped_pair(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("half0"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("lone").lone(),
    ],
    PAIRED,
)]
#[case::lone_mate_beside_a_leftover(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(("chr1", 50, true), "GGGG-TTTT").named("half0"),
        Pair::r1_only(("chr1", 50, true), "GGGG-TTTT").named("lone").lone(),
    ],
    PAIRED,
)]
#[case::lone_mate_beside_a_fragment(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("lone").lone(),
        Pair::fragment(LOWER, "AAAA-CCCC"),
    ],
    PAIRED,
)]
#[case::lone_mate_on_a_contig_without_pairs(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(("chr2", 100, false), "AAAA-CCCC").named("half0"),
        Pair::r1_only(("chr2", 100, false), "AAAA-CCCC").named("lone").lone(),
        Pair::fragment(("chr2", 100, false), "AAAA-CCCC"),
    ],
    PAIRED,
)]
#[case::many_with_lone_mates(many_templates_with_lone_mates(), ADJACENCY)]
#[case::cross_contig_pair_at_the_contig_head(cross_before_pairs(), PAIRED)]
#[case::cross_contig_pairs(cross_contig_templates(false), ADJACENCY)]
#[case::lone_cross_contig_mates_around_a_fragment(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::new(
            "lone2",
            Some(("chr1", 650, false)),
            Some(("chr2", 701, true)),
            "AAAA-CCCC",
        )
        .lone(),
        Pair::new(
            "lone3",
            Some(("chr1", 300, true)),
            Some(("chr3", 101, false)),
            "GGGG-TTTT",
        )
        .lone(),
        Pair::fragment(("chr1", 400, false), "TTTT-GGGG"),
    ],
    PAIRED,
)]
#[case::lone_cross_contig_mate(
    vec![
        Pair::full("AAAA-CCCC"),
        Pair::new(
            "lone",
            Some(("chr1", 300, false)),
            Some(("chr2", 701, true)),
            "AAAA-CCCC",
        )
        .lone(),
    ],
    PAIRED,
)]
#[case::lone_cross_contig_mate_before_a_carried_molecule(
    vec![
        Pair::new("cross", Some(("chr1", 900, false)), Some(("chr2", 5_001, true)), "GGGG-TTTT"),
        Pair::r2_only(("chr2", 5_001, true), "GGGG-TTTT").named("farcopy"),
        Pair::new(
            "lone",
            Some(("chr2", 300, false)),
            Some(("chr3", 701, true)),
            "AAAA-CCCC",
        )
        .lone(),
        Pair::new("chr2pair", Some(("chr2", 100, false)), Some(("chr2", 400, true)), "AAAA-CCCC"),
        Pair::fragment(("chr2", 200, false), "TTTT-GGGG"),
    ],
    PAIRED,
)]
fn unstamped_input_is_grouped_as_with_the_opt_out(
    #[case] reads: Vec<Pair>,
    #[case] args: &[&str],
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let input = sorted_sam(&dir, &sam_of(&reads, false), &[]);
    let (joined, opted_out) = (dir.path().join("joined.bam"), dir.path().join("opted_out.bam"));
    let prefix = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
    let (joined_prefix, opted_out_prefix) = (prefix("joined"), prefix("opted_out"));
    let logs =
        join_file(&input, &joined, &[args, &["--threads", threads, "-M", &joined_prefix]].concat());
    let opt_out_logs = join_file(
        &input,
        &opted_out,
        &[args, OPT_OUT, &["--threads", threads, "-M", &opted_out_prefix]].concat(),
    );
    assert!(!opt_out_logs.contains(UNSTAMPED_WARNING), "{opt_out_logs}");
    if decompressed_records_without_pg(&joined) != decompressed_records_without_pg(&opted_out) {
        let (_, j_records) = read_bam_output(&joined);
        let (_, o_records) = read_bam_output(&opted_out);
        let first = j_records.iter().zip(&o_records).position(|(a, b)| a != b);
        panic!(
            "the outputs differ ({} vs {} records); first difference at {first:?}:\n\
             joined: {:?}\nopted out: {:?}",
            j_records.len(),
            o_records.len(),
            first.map(|i| &j_records[i]),
            first.map(|i| &o_records[i]),
        );
    }
    for metric in ["family_sizes", "position_group_sizes"] {
        let read = |prefix: &str| fs::read_to_string(format!("{prefix}.{metric}.txt")).unwrap();
        assert_eq!(read(&joined_prefix), read(&opted_out_prefix), "the {metric} metrics differ");
    }
    let joined_metrics =
        grouping_metrics(Path::new(&format!("{joined_prefix}.grouping_metrics.txt")));
    let opt_out_metrics =
        grouping_metrics(Path::new(&format!("{opted_out_prefix}.grouping_metrics.txt")));
    let without_half_mapped = |metrics: &BTreeMap<String, String>| -> BTreeMap<String, String> {
        metrics
            .iter()
            .filter(|(column, _)| !column.starts_with("half_mapped_"))
            .map(|(column, value)| (column.clone(), value.clone()))
            .collect()
    };
    assert_eq!(without_half_mapped(&joined_metrics), without_half_mapped(&opt_out_metrics));
    let counts = half_mapped_counts(&joined_metrics);
    assert_eq!(counts["half_mapped_seen"], counts["half_mapped_late"], "{counts:?}");
    // Lone mates are warned about apart, with their own count.
    let lone: u64 = logs.lines().find(|line| line.contains(LONE_WARNING)).map_or(0, |line| {
        let message = line.split("] ").nth(1).expect("a log message");
        message.split_whitespace().next().unwrap().parse().unwrap()
    });
    let unstamped = counts["half_mapped_late"] - lone;
    let warning = format!("{unstamped} {UNSTAMPED_WARNING}");
    assert_eq!(logs.matches(&warning).count(), usize::from(unstamped > 0), "{logs}");
    assert_eq!(logs.matches(UNSTAMPED_FIX).count(), usize::from(unstamped > 0), "{logs}");
}

/// A lone mate is never joined, whether the input is stamped or not: it is
/// counted late, keeps a molecule apart from the full pair whose end and UMI it has, and carries
/// no `tc`.
#[rstest]
#[case::lower_end(Pair::r1_only(LOWER, "AAAA-CCCC"))]
#[case::upper_end(Pair::r2_only(UPPER, "AAAA-CCCC"))]
fn a_lone_mate_is_never_joined(#[case] half: Pair, #[values(false, true)] stamp: bool) {
    let pairs = [Pair::full("AAAA-CCCC"), half.named("lone").lone()];
    let dir = TempDir::new().unwrap();
    let input = sorted_sam(&dir, &sam_of(&pairs, stamp), &[]);
    let (output, metrics) = (dir.path().join("out.bam"), dir.path().join("metrics.txt"));
    join_file(&input, &output, &[PAIRED, &["--grouping-metrics", p(&metrics)]].concat());
    let records = read_bam_output(&output).1;
    let mi = |name: &str| base(&mi_of_template(&records, name)).to_string();
    assert_ne!(mi("lone"), mi("full"));
    assert_eq!(tc_of_template(&records, "lone"), None);
    let counts = half_mapped_counts(&grouping_metrics(&metrics));
    assert_eq!(counts["half_mapped_late"], 1, "{counts:?}");
    assert_eq!(counts["half_mapped_seen"], 1, "{counts:?}");
}

/// The warning `group` gives, after the count, for lone mates it could not join.
const LONE_WARNING: &str = "half-mapped templates came too late to be joined (column \
     half_mapped_late): lone mates, whose other primary read is missing, are never joined";

/// Each late half-mapped template is warned about for its own cause, with its own count: a lone
/// mate (which re-running zipper would not help) apart from an unstamped template (which it
/// would), whether or not the input has stamped pairs across contigs. Each pair is written stamped
/// (`true`) or not (`false`).
#[rstest]
#[case::lone_mates_only(vec![(lone_mate("lone"), true)], 1, 0)]
#[case::lone_mate_beside_a_stamped_cross_pair(
    vec![(cross_pair(), true), (lone_mate("lone"), true)],
    1,
    0,
)]
#[case::unstamped_half_beside_a_stamped_cross_pair(
    vec![(cross_pair(), true), (Pair::r1_only(LOWER, "AAAA-CCCC").named("half"), false)],
    0,
    1,
)]
#[case::lone_mate_and_unstamped_half(
    vec![(lone_mate("lone"), false), (Pair::r1_only(LOWER, "AAAA-CCCC").named("half"), false)],
    1,
    1,
)]
fn each_late_template_is_warned_about_for_its_cause(
    #[case] pairs: Vec<(Pair, bool)>,
    #[case] lone: usize,
    #[case] unstamped: usize,
) {
    let mut sam = HEADER.to_string();
    Pair::full("AAAA-CCCC").write_sam(&mut sam, false);
    for (pair, stamp) in &pairs {
        pair.write_sam(&mut sam, *stamp);
    }
    let dir = TempDir::new().unwrap();
    let input = sorted_sam(&dir, &sam, &[]);
    let logs = join_file(&input, &dir.path().join("out.bam"), PAIRED);
    let count = |n: usize, warning: &str| logs.matches(&format!("{n} {warning}")).count();
    assert_eq!(count(lone, LONE_WARNING), usize::from(lone > 0), "{logs}");
    assert_eq!(count(unstamped, UNSTAMPED_WARNING), usize::from(unstamped > 0), "{logs}");
    assert_eq!(logs.matches(LONE_WARNING).count(), usize::from(lone > 0), "{logs}");
    assert_eq!(logs.matches(UNSTAMPED_WARNING).count(), usize::from(unstamped > 0), "{logs}");
}

/// A lone mate named `name` at the lower end of [`Pair::full`], with its UMI.
fn lone_mate(name: &str) -> Pair {
    Pair::r1_only(LOWER, "AAAA-CCCC").named(name).lone()
}

/// A pair across contigs from chr1 to chr3, apart from the other templates' ends.
fn cross_pair() -> Pair {
    Pair::new("cross", Some(("chr1", 900, false)), Some(("chr3", 401, true)), "GGGG-TTTT")
}

/// Unstamped input with half-mapped pairs at the end of full pairs, on two contigs, and a pair
/// across contigs: nothing is joined, every half-mapped pair is counted late and keeps a molecule
/// apart from the full pair whose end and UMI it has, and one warning names the count and the
/// fix. The output passes `--verify` and the template-coordinate order check.
#[rstest]
fn unstamped_input_joins_nothing_and_warns_once(#[values("1", "4")] threads: &str) {
    let pairs = [
        Pair::new("cross", Some(("chr1", 900, false)), Some(("chr3", 401, true)), "GGGG-TTTT"),
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("half0"),
        Pair::new("full2", Some(("chr2", 501, false)), Some(("chr2", 701, true)), "AAAA-CCCC"),
        Pair::r1_only(("chr2", 501, false), "AAAA-CCCC").named("half1"),
    ];
    let dir = TempDir::new().unwrap();
    let input = sorted_sam(&dir, &sam_of(&pairs, false), &[]);
    let (output, metrics) = (dir.path().join("out.bam"), dir.path().join("metrics.txt"));
    let logs = join_file(
        &input,
        &output,
        &[PAIRED, &["--threads", threads, "--grouping-metrics", p(&metrics)]].concat(),
    );
    assert_eq!(logs.matches(&format!("2 {UNSTAMPED_WARNING}")).count(), 1, "{logs}");
    assert!(logs.contains(UNSTAMPED_FIX), "{logs}");
    assert!(!logs.contains("came too late to be joined"), "{logs}");
    let records = read_bam_output(&output).1;
    assert_eq!(records.len(), 10, "every record is written");
    assert!(records.iter().all(|r| tc_of(r).is_none()), "no tc is added");
    let mi = |name: &str| base(&mi_of_template(&records, name)).to_string();
    assert_ne!(mi("half0"), mi("full"));
    assert_ne!(mi("half1"), mi("full2"));
    let counts = half_mapped_counts(&grouping_metrics(&metrics));
    assert_eq!((counts["half_mapped_seen"], counts["half_mapped_late"]), (2, 2), "{counts:?}");
}

/// Leftovers of several cells at one end are written in the order the template-coordinate sort
/// gives their cell barcodes (its own cell hash), so the output stays sorted with every key lane.
#[test]
fn leftovers_of_several_cells_at_one_end_stay_in_sort_order() {
    const CELLS: [&str; 8] =
        ["AAAAAA", "CCCCCC", "GGGGGG", "TTTTTT", "ACGTAC", "CATGCA", "GTACGT", "TGCATG"];
    let site = ("chr1", 901, false);
    let mut pairs = vec![Pair::full("AAAA-CCCC")];
    pairs.extend(
        CELLS.iter().enumerate().map(|(i, &cell)| {
            Pair::r1_only(site, "GGGG-TTTT").named(&format!("left{i}")).cell(cell)
        }),
    );
    let dir = TempDir::new().unwrap();
    // The first record has no cell barcode, so the sort must keep the cell lane explicitly.
    let input = sorted_sam(&dir, &sam_of(&pairs, true), &["--key-types", "full"]);
    let output = dir.path().join("out.bam");
    group_file(&input, &output, &[PAIRED, &["--verify"]].concat());
    assert_bam_sorted(&output, "template-coordinate", Some("full"));
    let records = read_bam_output(&output).1;
    for i in 0..CELLS.len() {
        assert_eq!(tc_of_template(&records, &format!("left{i}")), Some(max_tc(site)));
    }
}

/// A template keyed by one end that is not a head pair.
#[derive(Debug, Clone, Copy)]
enum Extra {
    /// An unpaired read.
    Fragment,
    /// The mapped read of a pair whose unmapped mate is absent (zipper does not stamp it).
    LoneMate,
}

impl Extra {
    /// Its SAM records, named `extra`, mapped forward at chr1:301, and the half-mapped templates
    /// among them (counted late).
    fn sam(self) -> (String, u64) {
        let pair = Pair::r1_only(("chr1", 301, false), "TTTT-GGGG").named("extra");
        let mut sam = String::new();
        let late = match self {
            Self::Fragment => {
                sam.push_str(
                    "extra\t0\tchr1\t301\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\t\
                     RX:Z:TTTT-GGGG\n",
                );
                0
            }
            Self::LoneMate => {
                pair.write_sam(&mut sam, false);
                sam.truncate(sam.find('\n').unwrap() + 1);
                1
            }
        };
        (sam, late)
    }
}

/// Moves the records named `extra` of the sorted `sorted` to just before the first record named
/// `full` (input in another order), in a new file under `dir`.
fn splice_extra_before_full(dir: &TempDir, sorted: &Path) -> PathBuf {
    let (header, records) = read_bam_output(sorted);
    let (extras, mut rest): (Vec<_>, Vec<_>) =
        records.into_iter().partition(|r| name_of(r) == "extra");
    let at = rest.iter().position(|r| name_of(r) == "full").unwrap();
    rest.splice(at..at, extras);
    let spliced = dir.path().join("spliced.bam");
    let raw: Vec<_> =
        rest.iter().map(|r| fgumi_raw_bam::encode_record_buf_to_raw(r, &header).unwrap()).collect();
    write_bam(&spliced, &header, &raw);
    spliced
}

/// A fragment or a lone mate between the head pairs and the first
/// full pair, at a position before every held end, neither ends the head nor stops the joins.
/// Sorted, the template-coordinate sort puts it after the contig's pairs (its second slot is
/// `i32::MAX`), and the output stays sorted. Spliced in by hand right after the head (input in
/// another order), it is written where it came, and the held pairs still join their molecule at
/// both ends.
#[rstest]
#[case::fragment(Extra::Fragment)]
#[case::lone_mate(Extra::LoneMate)]
fn a_template_keyed_by_one_end_does_not_end_the_head(
    #[case] extra: Extra,
    #[values(false, true)] spliced: bool,
) {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("half0"),
        Pair::r2_only(UPPER, "AAAA-CCCC").named("half1"),
    ];
    let (extra_sam, late) = extra.sam();
    let dir = TempDir::new().unwrap();
    let sorted = sorted_sam(&dir, &(sam_of(&pairs, true) + &extra_sam), &[]);
    let input = if spliced { splice_extra_before_full(&dir, &sorted) } else { sorted };
    let (output, metrics) = (dir.path().join("out.bam"), dir.path().join("metrics.txt"));
    let verify: &[&str] = if spliced { &[] } else { &["--verify"] };
    group_file(&input, &output, &[PAIRED, verify, &["--grouping-metrics", p(&metrics)]].concat());
    if !spliced {
        assert_bam_sorted(&output, "template-coordinate", Some("mi"));
    }
    let records = read_bam_output(&output).1;
    if spliced {
        // Written where it came: just before the full pair's group, as in the input.
        let last_extra = records.iter().rposition(|r| name_of(r) == "extra").unwrap();
        let first_full = records.iter().position(|r| name_of(r) == "full").unwrap();
        assert_eq!(last_extra + 1, first_full);
    }
    let mi = |name: &str| base(&mi_of_template(&records, name)).to_string();
    assert_eq!((mi("half0"), mi("half1")), (mi("full"), mi("full")));
    assert_ne!(mi("extra"), mi("full"));
    assert!(records.iter().filter(|r| name_of(r) == "extra").all(|r| tc_of(r).is_none()));
    let metrics = grouping_metrics(&metrics);
    let count = |column: &str| metrics[column].parse::<u64>().unwrap();
    assert_eq!(
        (count("half_mapped_joined_lower"), count("half_mapped_joined_upper")),
        (1, 1),
        "{metrics:?}"
    );
    assert_eq!(count("half_mapped_late"), late, "{metrics:?}");
}

/// A fragment spliced in by hand right after the head (input in another order) at a position
/// past one held end and before the other: the held pair at or before it is resolved there,
/// unjoined, and written as a leftover ahead of it, since the output keeps the sort's order;
/// the held pair past it still joins the full pair that comes after.
#[test]
fn a_template_spliced_past_a_held_end_resolves_it_unjoined() {
    let pairs = [
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC").named("half0"),
        Pair::r2_only(UPPER, "AAAA-CCCC").named("half1"),
    ];
    let fragment = "extra\t0\tchr1\t600\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\t\
                    RX:Z:TTTT-GGGG\n";
    let dir = TempDir::new().unwrap();
    let sorted = sorted_sam(&dir, &(sam_of(&pairs, true) + fragment), &[]);
    let input = splice_extra_before_full(&dir, &sorted);
    let (output, metrics) = (dir.path().join("out.bam"), dir.path().join("metrics.txt"));
    group_file(&input, &output, &[PAIRED, &["--grouping-metrics", p(&metrics)]].concat());
    let records = read_bam_output(&output).1;
    let order: Vec<String> = records.iter().map(name_of).collect();
    let position = |name: &str| order.iter().position(|n| n == name).unwrap();
    assert!(position("half0") < position("extra"), "{order:?}");
    let mi = |name: &str| base(&mi_of_template(&records, name)).to_string();
    assert_ne!(mi("half0"), mi("full"));
    assert_eq!(mi("half1"), mi("full"));
    let counts = half_mapped_counts(&grouping_metrics(&metrics));
    assert_eq!(
        (counts["half_mapped_no_match"], counts["half_mapped_joined_upper"]),
        (1, 1),
        "{counts:?}"
    );
}

/// `fgumi dedup` on group's joined output keys a joined half by its joined `tc`, so it lands in
/// its molecule's position group, where dedup's own rules decide its molecule: joined at the
/// upper end (unmapped R1 counted forward, R2 reverse) it is in the full pair's orientation class
/// and is marked a duplicate of it; joined at the lower end (R1 forward, unmapped R2 counted
/// forward) it is not, and stays a molecule of its own.
#[rstest]
#[case::upper_end(Pair::r2_only(UPPER, "AAAA-CCCC"), true)]
#[case::lower_end(Pair::r1_only(LOWER, "AAAA-CCCC"), false)]
fn dedup_on_joined_output_keys_a_half_with_its_molecule(
    #[case] half: Pair,
    #[case] duplicate: bool,
) {
    let pairs = [Pair::full("AAAA-CCCC"), half];
    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, &pairs);
    let (grouped, deduped) = (dir.path().join("grouped.bam"), dir.path().join("deduped.bam"));
    group_file(&input, &grouped, PAIRED);
    let joined = read_bam_output(&grouped).1;
    assert_eq!(mi_of_template(&joined, "half"), mi_of_template(&joined, "full"));
    run_and_capture_logs("dedup", &grouped, &deduped, &[]);
    let mut expected = generated_records(&pairs);
    for record in &mut expected {
        if name_of(record) == "half" && duplicate {
            *record.flags_mut() |= noodles::sam::alignment::record::Flags::DUPLICATE;
        }
    }
    assert_eq!(expected.len(), 4);
    assert_eq!(record_inventory(&read_bam_output(&deduped).1), record_inventory(&expected));
}

// ---------------------------------------------------------------------------------------------
// Output independent of threads and memory
// ---------------------------------------------------------------------------------------------

/// Half-mapped pairs at many ends ahead of many full pairs, on two contigs. One full pair's upper
/// end is matched far down its contig, so the pairs after it wait behind it; some half-mapped
/// pairs join at a lower end, some at an upper end, and some join nothing. A few lone mates, at a
/// molecule's end with its UMI, never join; they wait with the leftovers. At
/// a tiny `--max-memory` the join spills every part it holds: the held templates' keys and
/// records, the pending groups, the leftovers, and the pairs across contigs set aside, which
/// copies join at their lower end.
fn spill_fixture() -> Vec<Pair> {
    let mut pairs = Vec::new();
    for contig in ["chr1", "chr2"] {
        let far = (contig, 90_001, true);
        pairs.push(Pair::new(
            &format!("far.{contig}"),
            Some((contig, 1_000, false)),
            Some(far),
            "TTTT-GGGG",
        ));
        pairs.push(Pair::r2_only(far, "TTTT-GGGG").named(&format!("farhalf.{contig}")));
        for i in 0..400u32 {
            let lower = (contig, 1_100 + 50 * i, false);
            let upper = (contig, 1_400 + 50 * i, true);
            let umi = ["AAAA-CCCC", "ACGT-TGCA", "GGGG-TTTT"][(i % 3) as usize];
            pairs.push(Pair::new(&format!("full{i}.{contig}"), Some(lower), Some(upper), umi));
            let half = match i % 4 {
                0 => Pair::r1_only(lower, umi),
                1 => Pair::r2_only(upper, umi),
                2 => Pair::r1_only(lower, "CATC-ATCA"),
                _ => Pair::r2_only(upper, "AAAA-CCCT"),
            };
            pairs.push(half.named(&format!("half{i}.{contig}")));
            if i % 8 == 5 {
                // A lone mate with the molecule's end and UMI: never joined, on either input.
                pairs.push(Pair::r1_only(lower, umi).named(&format!("lone{i}.{contig}")).lone());
            }
            if i % 10 == 3 {
                // A pair across contigs set aside, and a copy that joins it at its lower end; some
                // have a copy at their far end too.
                let at = (contig, 1_125 + 50 * i, false);
                // Each contig's molecules end at their own places on chr3, so a copy there is
                // closest to one molecule.
                let shift = if contig == "chr1" { 0 } else { 5 };
                let far = ("chr3", 2_000 + 10 * i + shift, true);
                let name = format!("cross{i}.{contig}");
                pairs.push(Pair::new(&name, Some(at), Some(far), "CATG-GTAC"));
                pairs.push(Pair::r1_only(at, "CATG-GTAC").named(&format!("copy{i}.{contig}")));
                if i % 20 == 3 {
                    // A copy at its far end, on chr3, where the molecule is carried.
                    let copy =
                        Pair::r2_only(far, "CATG-GTAC").named(&format!("farcopy{i}.{contig}"));
                    pairs.push(copy);
                }
            }
        }
    }
    pairs
}

/// The `--max-memory` settings of the determinism matrix: per thread, one so small that the join
/// spills every part, one whose share for the pending groups holds part of their backlog, a
/// moderate one, the default (`auto`), and one far larger than the input. Nothing spills at the
/// moderate, default and large ones.
const TINY: &str = "16KiB";
const PARTIAL: &str = "64KiB";
const MODERATE: &str = "64MiB";
const LARGE: &str = "4GiB";
const MEMORY: [Option<&str>; 5] = [Some(TINY), Some(PARTIAL), Some(MODERATE), None, Some(LARGE)];

/// `group`'s joined output (records and header without `@PG`) and metrics do not depend on
/// `--threads` or `--max-memory`: every cell of the matrix (threads {1, 2, 8} x memory {16KiB,
/// 64KiB, 64MiB, default, 4GiB}), on stamped input sorted once, equals one reference run (one
/// thread, a large budget), run once per strategy. The tiny budget spills every part of the join,
/// the pending groups to their file and the groups of pairs across contigs set aside to theirs
/// (carried to chr3, with copies joined at both ends); the partial one keeps some pending groups in
/// memory behind those on disk while it reads the disk part back from its file; the run's log says
/// so; nothing spills at the other three. Every cell is checked, a failed run included, and each
/// failing cell is named.
#[rstest]
fn the_output_does_not_depend_on_threads_or_memory(#[values(PAIRED, ADJACENCY)] strategy: &[&str]) {
    let dir = TempDir::new().unwrap();
    let pairs = spill_fixture();
    let inventory = record_inventory(&generated_records(&pairs));
    // The input is sorted once, here, and every cell reads it.
    let sub = TempDir::new_in(dir.path()).unwrap();
    let input = sorted_sam(&sub, &sam_of(&pairs, true), &[]);
    let run = |name: &str, threads: &str, memory: Option<&str>| {
        let output = dir.path().join(format!("{name}.bam"));
        let metrics = dir.path().join(format!("{name}.metrics"));
        let mut args = vec!["--threads", threads, "--metrics", p(&metrics)];
        if let Some(memory) = memory {
            args.extend(["--max-memory", memory]);
        }
        let logs = join_file(&input, &output, &[strategy, &args].concat());
        let metrics: Vec<String> =
            [".family_sizes.txt", ".grouping_metrics.txt", ".position_group_sizes.txt"]
                .iter()
                .map(|suffix| {
                    fs::read_to_string(dir.path().join(format!("{name}.metrics{suffix}"))).unwrap()
                })
                .collect();
        assert_eq!(record_inventory(&read_bam_output(&output).1), inventory, "{name}");
        let joined =
            grouping_metrics(&dir.path().join(format!("{name}.metrics.grouping_metrics.txt")));
        (decompressed_records_without_pg(&output), metrics, spilled(&logs), joined)
    };
    let (expected, expected_metrics, _, _) = run("reference", "1", Some(LARGE));
    // Copies at the far end join their molecule there, not only those at its lower end; every
    // cell equals this run.
    let reference = read_bam_output(&dir.path().join("reference.bam")).1;
    let far_copies: Vec<String> = pairs
        .iter()
        .map(|pair| pair.name.clone())
        .filter(|name| name.starts_with("farcopy"))
        .collect();
    assert!(!far_copies.is_empty());
    for far_copy in &far_copies {
        let cross = far_copy.replacen("farcopy", "cross", 1);
        assert_eq!(
            mi_of_template(&reference, far_copy),
            mi_of_template(&reference, &cross),
            "{far_copy} joins {cross} at its far end"
        );
    }
    let mut failures = Vec::new();
    for threads in ["1", "2", "8"] {
        for memory in MEMORY {
            let label = format!("threads {threads}, memory {}", memory.unwrap_or("default"));
            let name = format!("cell-{threads}-{}", memory.unwrap_or("default"));
            let mut fail = |what: String| failures.push(format!("{label}: {what}"));
            let (got, got_metrics, spilled, joined) = match run_cell(|| run(&name, threads, memory))
            {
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
            if joined["half_mapped_joined_lower"] == "0"
                || joined["half_mapped_joined_upper"] == "0"
            {
                fail("nothing was joined at one end".to_owned());
            }
            if joined["half_mapped_joined_cross"] == "0" {
                fail("nothing was joined to a molecule across contigs".to_owned());
            }
            let Spilled { records, groups, queue_file_bytes, set_aside, .. } = spilled;
            let every_part = records > 0 && groups > 0 && set_aside > 0;
            if memory == Some(TINY) && !(every_part && queue_file_bytes > 0) {
                fail(format!("not every part spills to a file: {spilled:?}"));
            } else if memory == Some(PARTIAL)
                && !(queue_file_bytes > 0 && spilled.queued_behind > 0 && spilled.read_behind > 0)
            {
                fail(format!(
                    "the pending groups are not read back from a file while others wait in \
                     memory behind them: {spilled:?}"
                ));
            } else if (memory.is_none() || memory == Some(MODERATE) || memory == Some(LARGE))
                && spilled != Spilled::default()
            {
                fail(format!("something spills with room to spare: {spilled:?}"));
            }
        }
    }
    assert!(failures.is_empty(), "failing cells:\n{}", failures.join("\n"));
}

// ---------------------------------------------------------------------------------------------
// Pairs across contigs at the head of their lower contig
// ---------------------------------------------------------------------------------------------

/// A pair from chr1 to chr3, and a full pair on chr1 with a half-mapped pair at its lower end:
/// sorted, the pair across contigs comes between the half-mapped pair and the full pair.
fn cross_before_pairs() -> Vec<Pair> {
    vec![
        Pair::new("cross", Some(("chr1", 900, false)), Some(("chr3", 401, true)), "GGGG-TTTT"),
        Pair::full("AAAA-CCCC"),
        Pair::r1_only(LOWER, "AAAA-CCCC"),
    ]
}

/// A pair across contigs sorted at the head of its lower contig, between the half-mapped pairs
/// and the full pairs there (stamped "cross-first"), does not end the full pairs: the
/// half-mapped pair still joins the full pair after it.
#[test]
fn a_cross_contig_pair_at_the_contig_head_does_not_end_the_pairs() {
    let dir = TempDir::new().unwrap();
    let input = sorted_sam(&dir, &sam_of(&cross_before_pairs(), true), &[]);
    let names_in_order: Vec<String> = read_bam_output(&input).1.iter().map(name_of).collect();
    assert_eq!(names_in_order, ["half", "half", "cross", "cross", "full", "full"]);
    let records = join_records(&input, PAIRED);
    assert_eq!(records.len(), 6, "every record is written");
    let mi = |name: &str| base(&mi_of_template(&records, name)).to_string();
    assert_eq!(mi("half"), mi("full"), "the half-mapped pair joins the full pair");
    assert_ne!(mi("cross"), mi("full"));
}

/// How a stamped file's pair across contigs `cross` was moved out of the head of its contig, as a
/// sort by another tool that ignores `tc` would.
#[derive(Debug, Clone, Copy)]
enum MovedCross {
    /// After the full pairs of its contig.
    AfterThePairs,
    /// After a fragment of its contig. A fragment on an earlier contig, and a pair across contigs
    /// in place ahead of the fragment, are accepted: the check starts again on each contig.
    AfterAFragment,
}

impl MovedCross {
    /// The pairs, sorted by `fgumi sort`, and the name of the template moved before `cross`.
    fn pairs(self) -> (Vec<Pair>, &'static str) {
        match self {
            Self::AfterThePairs => (cross_before_pairs(), "full"),
            Self::AfterAFragment => (
                vec![
                    Pair::fragment(("chr1", 300, false), "AAAA-CCCC").named("f1"),
                    Pair::new(
                        "ok",
                        Some(("chr2", 100, false)),
                        Some(("chr3", 401, true)),
                        "GGGG-TTTT",
                    ),
                    Pair::new(
                        "cross",
                        Some(("chr2", 500, false)),
                        Some(("chr3", 801, true)),
                        "GGGG-TTTT",
                    ),
                    Pair::fragment(("chr2", 300, false), "TTTT-GGGG").named("f2"),
                ],
                "f2",
            ),
        }
    }
}

/// A stamped file whose pair across contigs was moved out of the head of its contig makes `group`
/// fail at that pair, naming it, what it comes after, and the remedies.
#[rstest]
#[case::after_the_pairs(MovedCross::AfterThePairs, "full pairs")]
#[case::after_a_fragment(MovedCross::AfterAFragment, "reads keyed by one end")]
fn stamped_file_resorted_by_another_tool_fails_naming_the_read(
    #[case] how: MovedCross,
    #[case] after: &str,
) {
    let dir = TempDir::new().unwrap();
    let (pairs, before) = how.pairs();
    let sorted = sorted_input(&dir, &pairs);
    let (header, records) = read_bam_output(&sorted);
    let (moved, mut rest): (Vec<_>, Vec<_>) = match how {
        MovedCross::AfterThePairs => records.into_iter().partition(|r| name_of(r) == "cross"),
        MovedCross::AfterAFragment => records.into_iter().partition(|r| name_of(r) == before),
    };
    let at = match how {
        MovedCross::AfterThePairs => rest.iter().rposition(|r| name_of(r) == before).unwrap() + 1,
        MovedCross::AfterAFragment => rest.iter().position(|r| name_of(r) == "cross").unwrap(),
    };
    rest.splice(at..at, moved);
    let resorted = dir.path().join("resorted.bam");
    let raw: Vec<_> =
        rest.iter().map(|r| fgumi_raw_bam::encode_record_buf_to_raw(r, &header).unwrap()).collect();
    write_bam(&resorted, &header, &raw);

    let output = dir.path().join("out.bam");
    let result = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["group", "-i", p(&resorted), "-o", p(&output)])
        .args(PAIRED)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success(), "group must fail: {stderr}");
    let named = format!(
        "the pair across contigs 'cross', stamped by 'fgumi zipper' to sort first on its contig, \
         comes after {after} of its contig"
    );
    for expected in
        [named.as_str(), "'fgumi sort --order template-coordinate'", "--no-half-mapped-join"]
    {
        assert!(stderr.contains(expected), "{expected:?} not in: {stderr}");
    }
}

/// Requires `resorted` (the output sorted again) to hold `records` (the output) unchanged: the same
/// molecules in the same order, each with exactly the same records (every field and tag). Only
/// the order within one molecule may differ: the sort orders the templates of a molecule by a
/// hash of their names, and their records by segment, while `group` writes a molecule's templates
/// in its own order. `fgumi sort --verify` checks the rest of that order.
fn assert_same_records(resorted: &[RecordBuf], records: &[RecordBuf]) {
    let runs = |records: &[RecordBuf]| -> Vec<(Option<String>, Vec<String>)> {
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
    };
    assert_eq!(resorted.len(), records.len(), "the sort changed the record count");
    let (resorted, records) = (runs(resorted), runs(records));
    if let Some(i) = resorted.iter().zip(&records).position(|(a, b)| a != b) {
        panic!(
            "sorting the output again changed molecule run {i}:\noutput: {:?}\nsorted: {:?}",
            records[i], resorted[i]
        );
    }
}

/// Pairs across contigs (from chr1 to chr2 and from chr2 to chr3), some sharing an end and UMI,
/// beside full pairs and half-mapped pairs on their lower contigs; carried (stamped with the
/// "carried" form, as `group` writes a molecule it carries to its far contig) if `carried`.
fn cross_contig_templates(carried: bool) -> Vec<Pair> {
    let mut pairs = Vec::new();
    for i in 0..40u32 {
        let (lower, far) = if i % 2 == 0 { ("chr1", "chr2") } else { ("chr2", "chr3") };
        let umi = ["ACGT-TGCA", "CATC-GGAT"][(i / 3 % 2) as usize];
        let at = (lower, 1_000 + 20 * (i / 2), false);
        let mut cross =
            Pair::new(&format!("cross{i}"), Some(at), Some((far, 5_000 + 30 * i, true)), umi);
        if carried {
            cross = cross.carried();
        }
        pairs.push(cross);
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

/// With `--no-half-mapped-join`, `group` takes stamped input (pairs across contigs at the head of
/// their lower contig, molecules carried to their far contig, half-mapped pairs at the head of
/// theirs) as ordinary groups: it succeeds with `--verify`, its output is in template-coordinate
/// order, and sorting it again changes no molecule or record.
#[rstest]
#[case::with_cross_contig_pairs(cross_contig_templates(false))]
#[case::with_carried_molecules(cross_contig_templates(true))]
#[case::with_half_mapped(many_templates())]
fn opt_out_on_stamped_input_keeps_output_sorted(#[case] pairs: Vec<Pair>) {
    let dir = TempDir::new().unwrap();
    let input = sorted_input(&dir, &pairs);
    let (grouped, resorted) = (dir.path().join("g.bam"), dir.path().join("rs.bam"));
    group_file(&input, &grouped, &[PAIRED, OPT_OUT, &["--verify"]].concat());
    assert_bam_sorted(&grouped, "template-coordinate", Some("mi"));
    run(&[
        "sort",
        "-i",
        p(&grouped),
        "-o",
        p(&resorted),
        "--order",
        "template-coordinate",
        "--key-types",
        "mi",
    ]);
    let records = read_bam_output(&grouped).1;
    assert_eq!(
        record_inventory(&records),
        record_inventory(&read_bam_output(&input).1),
        "each record is written once, unchanged"
    );
    assert_same_records(&read_bam_output(&resorted).1, &records);
}

/// Compares every input record, including multiplicity, apart from assigned MI and placement tc.
fn assert_join_inventory(input: &[RecordBuf], output: &[RecordBuf]) {
    let inventory = |records: &[RecordBuf]| {
        let records = records_without(&records_without(records, SamTag::MI), SamTag::TC);
        let mut entries: Vec<_> = records.iter().map(|record| format!("{record:?}")).collect();
        entries.sort();
        entries
    };
    assert_eq!(inventory(input), inventory(output));
}

/// Substantial complete carried families survive small readback batches without changing ids,
/// placement, contents, metrics or molecule contiguity across memory and thread settings.
#[rstest]
fn carried_readback_preserves_complete_families(
    #[values("1", "4")] threads: &str,
    #[values(TINY, LARGE)] memory: &str,
) {
    let dir = TempDir::new().unwrap();
    let mut pairs = Vec::new();
    for i in 0..72 {
        let lower = ("chr1", 1_000 + i * 100, false);
        let far = ("chr3", 10_000 + i * 100, true);
        for j in 0..2 {
            pairs.push(Pair::new(&format!("original{i}_{j}"), Some(lower), Some(far), "AAAA-CCCC"));
            pairs.push(Pair::r1_only(lower, "AAAA-CCCC").named(&format!("lower{i}_{j}")));
        }
        pairs.push(Pair::r2_only(far, "AAAA-CCCC").named(&format!("far{i}")));
    }
    let payload = "G".repeat(4096);
    let sam: String = sam_of(&pairs, true)
        .lines()
        .map(|line| {
            if line.starts_with('@') {
                format!("{line}\n")
            } else {
                format!("{line}\tZZ:Z:{payload}\n")
            }
        })
        .collect();
    let input = sorted_sam(&dir, &sam, &[]);
    let source = read_bam_output(&input).1;
    let output = dir.path().join(format!("joined-{memory}.bam"));
    let metrics = dir.path().join(format!("metrics-{memory}"));
    join_file(
        &input,
        &output,
        &[PAIRED, &["--threads", threads, "--max-memory", memory, "--metrics", p(&metrics)]]
            .concat(),
    );
    let records = read_bam_output(&output).1;
    assert_join_inventory(&source, &records);
    assert_eq!(records.len(), 720);
    check_records(&records);
    let expected: BTreeSet<BTreeSet<String>> = (0..72)
        .map(|i| {
            [
                format!("original{i}_0"),
                format!("original{i}_1"),
                format!("lower{i}_0"),
                format!("lower{i}_1"),
                format!("far{i}"),
            ]
            .into_iter()
            .collect()
        })
        .collect();
    assert_eq!(molecules(&records), expected);
    for i in 0..72 {
        let lower = ("chr1", 1_000 + i * 100, false);
        let far = ("chr3", 10_000 + i * 100, true);
        for name in [
            format!("original{i}_0"),
            format!("original{i}_1"),
            format!("lower{i}_0"),
            format!("lower{i}_1"),
            format!("far{i}"),
        ] {
            assert_eq!(mi_of_template(&records, &name), format!("{i}/A"));
            assert_eq!(
                tc_of_template(&records, &name),
                Some(carried_tc(lower, far, !name.starts_with("original")))
            );
        }
    }
    let counts =
        grouping_metrics(&dir.path().join(format!("metrics-{memory}.grouping_metrics.txt")));
    for (column, value) in [
        ("half_mapped_seen", "216"),
        ("half_mapped_joined_lower", "144"),
        ("half_mapped_joined_upper", "72"),
        ("half_mapped_joined_cross", "216"),
        ("half_mapped_no_match", "0"),
        ("half_mapped_ambiguous", "0"),
        ("half_mapped_late", "0"),
    ] {
        assert_eq!(counts[column], value, "{column}");
    }
    assert_resorts_unchanged(&output);
}

/// Adjacent coordinate-equal pairs across contigs retain their distinct placement and candidate
/// eligibility: a cross-first pair beside one carried by an earlier join, or beside a lone mate
/// (which zipper never stamps).
#[rstest]
#[case::carried(true)]
#[case::lone_mate(false)]
fn adjacent_cross_placement_forms_stay_separate(
    #[case] carried: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let far = ("chr3", 701, true);
    let fresh = Pair::new("fresh", Some(LOWER), Some(far), "AAAA-CCCC");
    let sibling = Pair::new("sibling", Some(LOWER), Some(far), "GGGG-TTTT");
    let mut sam = sam_of(&[Pair::r1_only(LOWER, "AAAA-CCCC"), fresh], true);
    if carried {
        sibling.carried().write_sam(&mut sam, true);
    } else {
        sibling.lone().write_sam(&mut sam, true);
    }
    let input = sorted_sam(&dir, &sam, &["--key-types", "full"]);
    let output = dir.path().join("joined.bam");
    let metrics = dir.path().join("metrics.txt");
    group_file(
        &input,
        &output,
        &[
            "--strategy",
            "paired",
            "--edits",
            "0",
            "--verify",
            "--threads",
            threads,
            "--grouping-metrics",
            p(&metrics),
        ],
    );
    let records = read_bam_output(&output).1;
    assert_join_inventory(&read_bam_output(&input).1, &records);
    assert_eq!(records.len(), if carried { 6 } else { 5 });
    assert_eq!(
        molecules(&records),
        BTreeSet::from([names(&["fresh", "half"]), names(&["sibling"])])
    );
    assert_eq!(tc_of_template(&records, "fresh"), Some(carried_tc(LOWER, far, false)));
    assert_eq!(tc_of_template(&records, "half"), Some(carried_tc(LOWER, far, true)));
    assert_eq!(tc_of_template(&records, "sibling"), carried.then(|| carried_tc(LOWER, far, false)));
    let counts = half_mapped_counts(&grouping_metrics(&metrics));
    assert_eq!(counts["half_mapped_joined_lower"], 1);
    assert_eq!(counts["half_mapped_joined_cross"], 1);
    assert_resorts_unchanged(&output);
    let regrouped = dir.path().join("regrouped.bam");
    group_file(&output, &regrouped, &["--strategy", "paired", "--edits", "0", "--verify"]);
    let again = read_bam_output(&regrouped).1;
    assert_join_inventory(&records, &again);
    assert_eq!(molecules(&again), molecules(&records));
    assert_resorts_unchanged(&regrouped);
}

/// Writes the SAM text `sam` as a BAM at `path`, its records in the order they are in.
fn write_as_bam(sam: &str, path: &Path) {
    let mut reader = noodles::sam::io::Reader::new(sam.as_bytes());
    let header = reader.read_header().unwrap();
    let records: Vec<RecordBuf> = reader.record_bufs(&header).map(Result::unwrap).collect();
    let mut writer = noodles::bam::io::Writer::new(fs::File::create(path).unwrap());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_alignment_record(&header, record).unwrap();
    }
    writer.try_finish().unwrap();
}

/// Optional sort lanes on a later record (cell barcode, molecule id) are kept and checked by
/// `--verify` even when the first record has neither tag: two pairs at the same positions, whose
/// names sort the other way round, are in order by that lane alone, so `--verify` accepts them in
/// that order and rejects them in the other.
#[rstest]
#[case::cell("CB:Z:ACGT")]
#[case::molecule("MI:Z:123")]
fn later_optional_sort_lanes_are_preserved(
    #[case] tag: &str,
    #[values(false, true)] bam: bool,
    #[values(false, true)] opt_out: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let header = HEADER.replace("SO:unsorted", "SO:unsorted\tGO:query\tSS:template-coordinate");
    let (mut untagged, mut tagged) = (String::new(), String::new());
    Pair::full("AAAA-CCCC").named("z").write_sam(&mut untagged, false);
    let mut later = String::new();
    Pair::full("GGGG-TTTT").named("a").write_sam(&mut later, false);
    for line in later.lines() {
        writeln!(tagged, "{line}\t{tag}").unwrap();
    }
    let in_order = format!("{header}{untagged}{tagged}");
    let inverted = format!("{header}{tagged}{untagged}");
    // The sort puts them in that order from the other, by the lane.
    let sorted = read_bam_output(&sorted_sam(&dir, &inverted, &["--key-types", "full"])).1;
    assert_eq!(sorted.iter().map(name_of).collect::<Vec<_>>(), ["z", "z", "a", "a"]);

    let output = dir.path().join("joined.bam");
    let extra = if opt_out { OPT_OUT } else { &[] };
    let args = [&["--strategy", "paired", "--verify", "--threads", threads][..], extra].concat();
    let write = |name: &str, sam: &str| {
        let path = dir.path().join(format!("{name}.{}", if bam { "bam" } else { "sam" }));
        if bam {
            write_as_bam(sam, &path);
        } else {
            fs::write(&path, sam).unwrap();
        }
        path
    };
    let ordered = write("ordered", &in_order);
    group_file(&ordered, &output, &args);
    let records = read_bam_output(&output).1;
    assert_eq!(records.len(), 4);
    // The integer tags of a BAM keep their width, which differs from the one SAM text is given.
    let given = if bam { read_bam_output(&ordered).1 } else { sorted };
    assert_join_inventory(&given, &records);
    assert_eq!(molecules(&records), BTreeSet::from([names(&["z"]), names(&["a"])]));
    assert_bam_sorted(&output, "template-coordinate", Some("full"));

    let rejected = std::process::Command::new(env!("CARGO_BIN_EXE_fgumi"))
        .args(["group", "-i", p(&write("inverted", &inverted)), "-o", p(&output)])
        .args(&args)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&rejected.stderr);
    assert!(!rejected.status.success(), "--verify must reject the inversion: {stderr}");
    assert!(stderr.contains("template-coordinate"), "{stderr}");
}

/// Query-grouped input, which `--allow-unmapped` accepts, is not in the order the join reads, so
/// `group` processes it as with `--no-half-mapped-join`, stamped or not, whatever order its pairs
/// come in, rather than failing on a stamped pair out of place. Template-coordinate input is still
/// joined under `--allow-unmapped`.
#[rstest]
#[case::queryname("SO:queryname", false)]
#[case::query_grouped("SO:unsorted\tGO:query", false)]
#[case::template_coordinate("SO:unsorted\tGO:query\tSS:template-coordinate", true)]
fn query_grouped_input_is_grouped_without_the_join(
    #[case] order: &str,
    #[case] joined: bool,
    #[values(false, true)] stamped: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let half = Pair::r1_only(LOWER, "AAAA-CCCC");
    let far = Pair::new("far", Some(LOWER), Some(("chr3", 701, true)), "GGGG-TTTT");
    let full = Pair::full("AAAA-CCCC");
    // Template-coordinate order has the stamped half-mapped pair first and the pair across contigs
    // next; query-grouped input here has them after the full pair.
    let pairs = if joined { [half, far, full] } else { [full, half, far] };
    let input = dir.path().join("in.sam");
    fs::write(&input, sam_of(&pairs, stamped).replace("SO:unsorted", order)).unwrap();
    let run = |label: &str, extra: &[&str]| {
        let output = dir.path().join(format!("{label}.bam"));
        let metrics = dir.path().join(format!("{label}.txt"));
        let args = ["--allow-unmapped", "--threads", threads, "--grouping-metrics", p(&metrics)];
        let log = group_file(&input, &output, &[PAIRED, &args, extra].concat());
        (read_bam_output(&output).1, fs::read_to_string(&metrics).unwrap(), log)
    };
    let (records, metrics, log) = run("default", &[]);
    let (opt_out, opt_out_metrics, _) = run("opt_out", OPT_OUT);
    assert_eq!(log.contains("Input is query-grouped, not template-coordinate sorted"), !joined);
    if joined {
        let one = mi_of_template(&records, "full") == mi_of_template(&records, "half");
        assert_eq!(one, stamped, "a stamped pair joins its molecule");
    } else {
        assert_eq!(records.len(), 6);
        assert_eq!(records, opt_out);
        assert_eq!(metrics, opt_out_metrics);
    }
}

/// Removing an unmapped primary after stamping must not make its remaining mate a new copy; an
/// unstamped half-mapped pair is not joined either.
#[rstest]
#[case::r1(false)]
#[case::r2(true)]
fn first_form_lone_primary_never_joins(
    #[case] r2: bool,
    #[values(false, true)] cross: bool,
    #[values(false, true)] stamped: bool,
    #[values(false, true)] lone: bool,
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let upper = if cross { ("chr3", 701, true) } else { UPPER };
    let full = Pair::new("full", Some(LOWER), Some(upper), "AAAA-CCCC");
    let half =
        if r2 { Pair::r2_only(upper, "AAAA-CCCC") } else { Pair::r1_only(LOWER, "AAAA-CCCC") };
    let mut sam = sam_of(&[full], true);
    let mut half_sam = String::new();
    half.write_sam(&mut half_sam, stamped);
    for line in half_sam.lines() {
        let flags: u16 = line.split('\t').nth(1).unwrap().parse().unwrap();
        if !lone || flags & 4 == 0 {
            writeln!(sam, "{line}").unwrap();
        }
    }
    let input = sorted_sam(&dir, &sam, &["--key-types", "full"]);
    let output = dir.path().join("joined.bam");
    let metrics = dir.path().join("metrics.txt");
    group_file(
        &input,
        &output,
        &[
            "--strategy",
            "paired",
            "--edits",
            "0",
            "--verify",
            "--threads",
            threads,
            "--grouping-metrics",
            p(&metrics),
        ],
    );
    let records = read_bam_output(&output).1;
    assert_eq!(records.len(), if lone { 3 } else { 4 });
    assert_join_inventory(&read_bam_output(&input).1, &records);
    let joins = !lone && stamped;
    assert_eq!(mi_of_template(&records, "half") == mi_of_template(&records, "full"), joins);
    let counts = half_mapped_counts(&grouping_metrics(&metrics));
    assert_eq!(counts["half_mapped_seen"], 1);
    assert_eq!(counts["half_mapped_late"], u64::from(!joins));
    assert_eq!(
        counts["half_mapped_joined_lower"] + counts["half_mapped_joined_upper"],
        u64::from(joins)
    );
    assert_resorts_unchanged(&output);
}

/// A lone primary already bearing a joined coordinate keeps its existing reattachment behavior.
#[rstest]
#[case::r1(false)]
#[case::r2(true)]
fn earlier_joined_lone_primary_keeps_its_molecule(#[case] r2: bool) {
    let dir = TempDir::new().unwrap();
    let half =
        if r2 { Pair::r2_only(UPPER, "AAAA-CCCC") } else { Pair::r1_only(LOWER, "AAAA-CCCC") };
    let mut sam = sam_of(&[Pair::full("AAAA-CCCC")], true);
    let mut half_sam = String::new();
    half.lone().write_sam(&mut half_sam, false);
    let tc = JOINED_TC.map(|v| v.to_string()).join(",");
    for line in half_sam.lines() {
        writeln!(sam, "{line}\ttc:B:i,{tc}").unwrap();
    }
    let input = sorted_sam(&dir, &sam, &[]);
    let output = dir.path().join("joined.bam");
    let metrics = dir.path().join("metrics.txt");
    group_file(
        &input,
        &output,
        &["--strategy", "paired", "--verify", "--grouping-metrics", p(&metrics)],
    );
    let records = read_bam_output(&output).1;
    assert_eq!(records.len(), 3);
    assert_join_inventory(&read_bam_output(&input).1, &records);
    assert_eq!(molecules(&records), BTreeSet::from([names(&["full", "half"])]));
    assert_eq!(tc_of_template(&records, "half"), Some(JOINED_TC));
    assert_eq!(half_mapped_counts(&grouping_metrics(&metrics))["half_mapped_seen"], 0);
    assert_resorts_unchanged(&output);
}

/// An unmapped read whose mapped mate was removed after stamping (`lone`, kept with
/// `--allow-unmapped`) still carries the "first" `tc`, so the sort puts it at the head of its
/// contig; on a contig without pairs it shares its position group with a fragment at its mate's
/// end (`single`), the first group of the tail. `group` defers it to that end with the
/// one-primary form, so the output is in template-coordinate order and keeps every record, and
/// `h`, a stamped half-mapped pair before it, is written in its place.
#[rstest]
fn a_lone_unmapped_read_stamped_first_beside_a_fragment_is_written_in_order(
    #[values("1", "4")] threads: &str,
) {
    let dir = TempDir::new().unwrap();
    let (head, end) = (("chr2", 300, false), ("chr2", 501, false));
    let mut sam = sam_of(
        &[
            Pair::r1_only(head, "GGGG-TTTT").named("h"),
            Pair::fragment(end, "AAAA-CCCC").named("single"),
        ],
        true,
    );
    let tc = first_tc(end).map(|v| v.to_string()).join(",");
    writeln!(
        sam,
        "lone\t133\tchr2\t501\t0\t*\t=\t501\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:A\tRX:Z:AAAA-CCCC\t\
         MC:Z:10M\ttc:B:i,{tc}"
    )
    .unwrap();
    let input = sorted_sam(&dir, &sam, &[]);
    let output = dir.path().join("joined.bam");
    join_file(&input, &output, &[PAIRED, &["--allow-unmapped", "--threads", threads]].concat());
    let records = read_bam_output(&output).1;
    assert_eq!(records.len(), 4);
    assert_join_inventory(&read_bam_output(&input).1, &records);
    assert_eq!(tc_of_template(&records, "lone"), Some(max_tc(end)));
    assert!(span(&records, "h").1 < span(&records, "single").0, "h before the tail");
    assert_resorts_unchanged(&output);
}

/// Either supported partial paired UMI matches through its whole value, even at an empty end.
#[rstest]
#[case::r1_empty(false, "-CCCC")]
#[case::r2_empty(true, "AAAA-")]
#[case::r1_present(false, "AAAA-")]
#[case::r2_present(true, "-CCCC")]
#[case::r1_full(false, "AAAA-CCCC")]
#[case::r2_full(true, "AAAA-CCCC")]
fn partial_paired_umis_join_at_either_end(
    #[case] r2: bool,
    #[case] umi: &str,
    #[values(false, true)] cross: bool,
) {
    let dir = TempDir::new().unwrap();
    let upper = if cross { ("chr3", 701, true) } else { UPPER };
    let half = if r2 { Pair::r2_only(upper, umi) } else { Pair::r1_only(LOWER, umi) };
    let full = Pair::new("full", Some(LOWER), Some(upper), umi);
    let input = sorted_sam(&dir, &sam_of(&[full, half], true), &[]);
    let output = dir.path().join("joined.bam");
    let metrics = dir.path().join("metrics.txt");
    group_file(
        &input,
        &output,
        &["--strategy", "paired", "--edits", "0", "--verify", "--grouping-metrics", p(&metrics)],
    );
    let records = read_bam_output(&output).1;
    assert_eq!(records.len(), 4);
    assert_join_inventory(&read_bam_output(&input).1, &records);
    assert_eq!(mi_of_template(&records, "half"), mi_of_template(&records, "full"));
    let counts = half_mapped_counts(&grouping_metrics(&metrics));
    assert_eq!(counts["half_mapped_joined_lower"] + counts["half_mapped_joined_upper"], 1);
    assert_eq!(counts["half_mapped_joined_cross"], u64::from(cross));
    assert_resorts_unchanged(&output);
}
